//! bcftools query: vcfquery.c, with the format expressions of convert.c.

use super::cmd::*;
use super::filter::*;
use super::hdr::*;
use super::rec::*;
use super::text::{fmt_array, format_gt};
use super::baq::fmac;
use crate::numfmt::{put_i64, put_kputd};
use std::io::Write;

/// What an element prints (convert.c's T_*).
#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    Chrom,
    Pos,
    Pos0,
    End,
    End0,
    Id,
    Ref,
    Alt,
    FirstAlt,
    Qual,
    Type,
    Filter,
    IsTs,
    /// Prints nothing: query never gives convert.c the readers it would look at.
    Mask,
    Line,
    /// %_CHROM_POS_ID
    ChromPosId,
    Rsx,
    /// INFO/key, or without a key the whole column.
    Info,
    /// FORMAT/key of the sample, or without a key the FORMAT column and every sample's.
    Format,
    Sample,
    Gt,
    Tgt,
    IupacGt,
    Tbcsq,
    Pbinom,
    /// The text between the tags; without a key the "]".
    Sep,
}

/// fmt_t.
struct Elem {
    kind: Kind,
    key: Option<Vec<u8>>,
    /// Inside square brackets.
    gt: bool,
    subscript: i32,
    /// The tag's number in the header, -1 when it is not there.
    id: i32,
    /// Whether `at` has been looked up for the record (fmt_t's ready).
    ready: bool,
    /// The tag's place among the record's FORMAT fields.
    at: Option<usize>,
}

/// convert_t.
struct Convert {
    fmt: Vec<Elem>,
    format: Vec<u8>,
    /// The samples to print, in their order.
    samples: Vec<usize>,
    /// -s ^... left none of the file's samples.
    none_left: bool,
    max_unpack: u8,
    undef_info: Option<Vec<u8>>,
    allow_undef: bool,
    header_samples: bool,
    no_hdr_indices: bool,
    print_filtered: Option<Vec<u8>>,
    /// %TBCSQ: the record's INFO/BCSQ, split at the commas.
    csq: Vec<Vec<u8>>,
}

fn s(b: &[u8]) -> std::borrow::Cow<'_, str> {
    String::from_utf8_lossy(b)
}

/// _SET_NON_FORMAT_TAGS
fn site_tag(key: &[u8]) -> Option<Kind> {
    Some(match key {
        b"CHROM" => Kind::Chrom,
        b"POS" => Kind::Pos,
        b"POS0" => Kind::Pos0,
        b"END" => Kind::End,
        b"END0" => Kind::End0,
        b"ID" => Kind::Id,
        b"REF" => Kind::Ref,
        b"FIRST_ALT" => Kind::FirstAlt,
        b"QUAL" => Kind::Qual,
        b"TYPE" => Kind::Type,
        b"FILTER" => Kind::Filter,
        b"IS_TS" => Kind::IsTs,
        b"MASK" => Kind::Mask,
        b"LINE" => Kind::Line,
        _ => return None,
    })
}

/// _SET_FILTER_EXPR: the functions of -i/-e that C's query prints too.
fn is_function(p: &[u8]) -> bool {
    const PLAIN: [&str; 12] = ["MAX", "MIN", "MEAN", "MEDIAN", "AVG", "SUM", "ABS", "COUNT", "STDEV", "STRLEN", "BINOM", "PHRED"];
    const SAMPLE: [&str; 8] = ["MAX", "MIN", "MEAN", "MEDIAN", "AVG", "STDEV", "SUM", "COUNT"];
    let Some(n) = p.iter().position(|&c| c == b'(') else { return false };
    let name = s(&p[..n]).to_ascii_uppercase();
    let of = |list: &[&str], name: &str| list.contains(&name);
    of(&PLAIN, &name) || ["SMPL_", "S"].iter().any(|x| name.strip_prefix(x).is_some_and(|n| of(&SAMPLE, n)))
}

fn not_ported(what: &[u8]) -> String {
    format!("Error: %{} is not supported by this port\n", s(what))
}

impl Convert {
    /// convert_init: `samples` empty for all of the header's.
    fn new(h: &Header, samples: Vec<usize>, format: &[u8]) -> Result<Convert, String> {
        let mut c = Convert {
            fmt: Vec::new(),
            format: format.to_vec(),
            samples: if samples.is_empty() { (0..h.n_samples()).collect() } else { samples },
            none_left: false,
            max_unpack: 1,
            undef_info: None,
            allow_undef: false,
            header_samples: false,
            no_hdr_indices: false,
            print_filtered: None,
            csq: Vec::new(),
        };
        let (mut p, mut gt) = (0, false);
        while p < format.len() {
            match format[p] {
                b'[' => {
                    gt = true;
                    p += 1;
                }
                b']' => {
                    gt = false;
                    c.add(h, Kind::Sep, None, false)?;
                    p += 1;
                }
                b'%' => p = c.tag(h, format, p, gt)?,
                _ => p = c.text(h, format, p, gt)?,
            }
        }
        if gt {
            return Err(format!("Could not parse the format string, missing the square bracket \"]\": {}\n", s(format)));
        }
        Ok(c)
    }

    fn bad(&self) -> String {
        format!("Could not parse format string: {}\n", s(&self.format))
    }

    /// register_tag
    fn add(&mut self, h: &Header, kind: Kind, key: Option<&[u8]>, gt: bool) -> Result<&mut Elem, String> {
        let mut e = Elem { kind, key: key.map(|k| k.to_vec()), gt, subscript: -1, id: -1, ready: false, at: None };
        if let Some(key) = key {
            let id = h.id(key);
            // Tags that are not FORMAT's may stand inside the brackets.
            if kind == Kind::Format && h.id_info(id, HL_FMT) == INFO_UNDEF {
                match key {
                    b"ALT" => e.kind = Kind::Alt,
                    b"_CHROM_POS_ID" => e.kind = Kind::ChromPosId,
                    b"RSX" => e.kind = Kind::Rsx,
                    b"VKX" => return Err(not_ported(key)),
                    _ => match site_tag(key) {
                        Some(k) => e.kind = k,
                        None if h.id_info(id, HL_INFO) != INFO_UNDEF => e.kind = Kind::Info,
                        None => {}
                    },
                }
            } else if kind == Kind::Pbinom {
                if h.id_info(id, HL_FMT) == INFO_UNDEF {
                    return Err(format!("No such FORMAT tag defined in the header: {}\n", s(key)));
                }
                e.id = id;
            }
            if e.kind == Kind::Info {
                if h.id_info(id, HL_INFO) == INFO_UNDEF {
                    self.undef_info = Some(key.to_vec());
                } else {
                    e.id = id;
                }
            }
        }
        self.max_unpack |= match e.kind {
            Kind::Filter => 2,
            Kind::End | Kind::End0 | Kind::Info => 4,
            Kind::Format | Kind::Gt | Kind::Tgt | Kind::IupacGt | Kind::Tbcsq | Kind::Line | Kind::Pbinom => 8,
            _ => 0,
        };
        self.fmt.push(e);
        Ok(self.fmt.last_mut().unwrap())
    }

    /// parse_subscript: the number in "{N}" at `q` and what follows it, or -1.
    fn subscript(f: &[u8], q: usize) -> (i32, usize) {
        if f.get(q) != Some(&b'{') {
            return (-1, q);
        }
        let n = f[q + 1..].iter().take_while(|c| c.is_ascii_digit()).count();
        if f.get(q + 1 + n) != Some(&b'}') {
            return (-1, q);
        }
        (crate::getopt::strtol(&f[q + 1..q + 1 + n], 10).0 as i32, q + n + 2)
    }

    /// parse_tag: the tag whose % is at `p`; returns where the next element starts.
    fn tag(&mut self, h: &Header, f: &[u8], mut p: usize, gt: bool) -> Result<usize, String> {
        let name_end = |p: usize| p + f[p..].iter().take_while(|c| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'.')).count();
        let column = f.get(p + 1) == Some(&b'/');
        p += 1 + column as usize;
        let mut q = name_end(p);
        if q == p {
            return Err(self.bad());
        }
        let key = &f[p..q];
        if gt && column {
            if key == b"ALT" {
                let (n, next) = Self::subscript(f, q);
                self.add(h, Kind::Alt, Some(key), gt)?.subscript = n;
                return Ok(next);
            }
            let Some(k) = site_tag(key) else { return Err(format!("Could not parse tag: {} .. {}\n", s(key), s(f))) };
            self.add(h, k, Some(key), gt)?;
            return Ok(q);
        }
        if !gt && let Some(k) = site_tag(key) {
            self.add(h, k, Some(key), gt)?;
            return Ok(q);
        }
        if is_function(&f[p..]) {
            // set_filter_expr
            if !f[p..].contains(&b')') {
                return Err(self.bad());
            }
            return Err(not_ported(&[key, &b"()"[..]].concat()));
        }
        if gt {
            let (kind, key): (Kind, &[u8]) = match key {
                b"SAMPLE" => (Kind::Sample, key),
                b"GT" => (Kind::Gt, b"GT"),
                b"TGT" => (Kind::Tgt, b"GT"),
                b"IUPACGT" => (Kind::IupacGt, b"GT"),
                b"TBCSQ" => {
                    let (mut n, mut next) = Self::subscript(f, q);
                    if n != -1 {
                        n = n.wrapping_add(1);
                    } else if f[q..].starts_with(b"{*}") {
                        (n, next) = (0, q + 3);
                    }
                    self.add(h, Kind::Tbcsq, Some(b"BCSQ"), gt)?.subscript = n;
                    return Ok(next);
                }
                b"INFO" => {
                    if f.get(q) != Some(&b'/') {
                        if h.id_info(h.id(key), HL_INFO) != INFO_UNDEF {
                            return Err(format!("Could not parse format string \"{}\". Did you mean %INFO/INFO?\n", s(f)));
                        }
                        return Err(self.bad());
                    }
                    return self.info(h, f, q + 1, gt);
                }
                b"PBINOM" => {
                    if f.get(q) != Some(&b'(') {
                        return Err(format!("Could not parse the expression: {}\n", s(f)));
                    }
                    p = q + 1;
                    q = p + f[p..].iter().take_while(|&&c| c != b')').count();
                    if q == p {
                        return Err(self.bad());
                    }
                    self.add(h, Kind::Pbinom, Some(&f[p..q]), gt)?;
                    return Ok(q + 1);
                }
                b"N_PASS" => return Err("N_PASS() must be placed outside the square brackets\n".into()),
                _ => {
                    let (n, next) = Self::subscript(f, q);
                    self.add(h, Kind::Format, Some(key), gt)?.subscript = n;
                    return Ok(next);
                }
            };
            self.add(h, kind, Some(key), gt)?;
            return Ok(q);
        }
        match key {
            b"ALT" => {
                let (n, next) = Self::subscript(f, q);
                self.add(h, Kind::Alt, Some(key), gt)?.subscript = n;
                return Ok(next);
            }
            b"_CHROM_POS_ID" => self.add(h, Kind::ChromPosId, Some(key), gt)?,
            b"RSX" => self.add(h, Kind::Rsx, Some(key), gt)?,
            b"_GT_TO_PROB3" | b"_PL_TO_PROB3" | b"_GP_TO_PROB3" | b"_GT_TO_HAP" | b"_GT_TO_HAP2" | b"VKX" => return Err(not_ported(key)),
            b"PBINOM" => return Err("Error: PBINOM() is currently supported only with FORMAT tags. (todo)\n".into()),
            b"INFO" => {
                if f.get(q) == Some(&b'/') {
                    return self.info(h, f, q + 1, gt);
                }
                self.add(h, Kind::Info, None, gt)?
            }
            b"FORMAT" => self.add(h, Kind::Format, None, false)?,
            b"N_PASS" => {
                if f.get(q) != Some(&b'(') {
                    return Err(format!("Could not parse the expression: {}\n", s(f)));
                }
                let mut open = 1;
                for &c in &f[q + 1..] {
                    match c {
                        b'(' => open += 1,
                        b')' => open -= 1,
                        _ => {}
                    }
                    if open == 0 {
                        return Err(not_ported(b"N_PASS()"));
                    }
                }
                return Err(self.bad());
            }
            _ => {
                let (n, next) = Self::subscript(f, q);
                self.add(h, Kind::Info, Some(key), gt)?.subscript = n;
                return Ok(next);
            }
        };
        Ok(q)
    }

    /// "%INFO/" has been read up to `p`.
    fn info(&mut self, h: &Header, f: &[u8], p: usize, gt: bool) -> Result<usize, String> {
        let q = p + f[p..].iter().take_while(|c| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'.')).count();
        if q == p {
            return Err(self.bad());
        }
        let (n, next) = Self::subscript(f, q);
        self.add(h, Kind::Info, Some(&f[p..q]), gt)?.subscript = n;
        Ok(next)
    }

    /// parse_sep. A backslash at the very end is dropped (the C reads on past the string's end).
    fn text(&mut self, h: &Header, f: &[u8], mut p: usize, gt: bool) -> Result<usize, String> {
        let mut t = Vec::new();
        while p < f.len() && !matches!(f[p], b'[' | b']' | b'%') {
            if f[p] == b'\\' {
                p += 1;
                match f.get(p) {
                    Some(b'n') => t.push(b'\n'),
                    Some(b't') => t.push(b'\t'),
                    Some(&c) => t.push(c),
                    None => break,
                }
            } else {
                t.push(f[p]);
            }
            p += 1;
        }
        self.add(h, Kind::Sep, Some(&t), gt)?;
        Ok(p)
    }

    /// force_newline_: one at the end when the format has none anywhere.
    fn force_newline(&mut self, h: &Header) {
        if !self.fmt.iter().any(|e| e.key.as_ref().is_some_and(|k| k.contains(&b'\n'))) {
            let _ = self.add(h, Kind::Sep, Some(b"\n"), false);
        }
    }

    /// convert_header
    fn header(&mut self, h: &Header) -> Vec<u8> {
        let mut b = Vec::new();
        if self.fmt.iter().any(|e| e.kind == Kind::Line) {
            return b;
        }
        let (mut col, mut newline) = (0, false);
        // printf of a tag without a name: %INFO, %FORMAT
        let name = |e: &Elem| e.key.clone().unwrap_or_else(|| b"(null)".to_vec());
        let mut number = |b: &mut Vec<u8>, no: bool| {
            col += 1;
            if !no {
                b.extend_from_slice(format!("[{col}]").as_bytes());
            }
        };
        b.push(b'#');
        let mut i = 0;
        while i < self.fmt.len() {
            let e = &self.fmt[i];
            if !e.gt {
                if e.kind == Kind::Sep {
                    b.extend_from_slice(e.key.as_deref().unwrap_or(b""));
                } else {
                    number(&mut b, self.no_hdr_indices);
                    b.extend_from_slice(&name(e));
                }
                i += 1;
                continue;
            }
            let j = i + self.fmt[i..].iter().take_while(|e| e.gt).count();
            for &ks in &self.samples {
                for e in &self.fmt[i..j] {
                    if e.kind == Kind::Sep {
                        for &c in e.key.as_deref().unwrap_or(b"") {
                            if c == b'\n' {
                                newline = true;
                            } else {
                                b.push(c);
                            }
                        }
                        continue;
                    }
                    number(&mut b, self.no_hdr_indices);
                    if self.header_samples {
                        b.extend_from_slice(&h.samples[ks]);
                        b.push(b':');
                    }
                    b.extend_from_slice(&name(e));
                }
                if newline {
                    if !self.header_samples {
                        break;
                    }
                    // one line per sample: the names of the samples make no sense above it
                    self.header_samples = false;
                    return self.header(h);
                }
            }
            i = j;
        }
        if newline {
            b.push(b'\n');
        }
        b
    }

    /// convert_line: the record's text into `b`. `pass`: the samples that passed -i/-e.
    fn line(&mut self, h: &Header, r: &mut Record, pass: Option<&[bool]>, b: &mut Vec<u8>) -> Result<(), String> {
        if let Some(t) = self.undef_info.as_ref().filter(|_| !self.allow_undef) {
            let mut m = format!("Error: no such tag defined in the VCF header: INFO/{}", s(t));
            if h.id_info(h.id(t), HL_FMT) != INFO_UNDEF {
                m += &format!(". FORMAT fields must be enclosed in square brackets, e.g. \"[ %{}]\"", s(t));
            }
            return Err(m + "\n");
        }
        r.unpack();
        let samples = std::mem::take(&mut self.samples);
        let res = self.elems(h, r, pass, &samples, b);
        self.samples = samples;
        res
    }

    fn elems(&mut self, h: &Header, r: &mut Record, pass: Option<&[bool]>, samples: &[usize], b: &mut Vec<u8>) -> Result<(), String> {
        let mut i = 0;
        while i < self.fmt.len() {
            let e = &self.fmt[i];
            if !e.gt {
                match (e.kind, &e.key) {
                    (Kind::Sep, Some(t)) => b.extend_from_slice(t),
                    _ => self.print(h, r, i, 0, samples, b)?,
                }
                i += 1;
                continue;
            }
            let mut j = i;
            while j < self.fmt.len() && self.fmt[j].gt {
                self.fmt[j].ready = false;
                j += 1;
            }
            for &ks in samples {
                if pass.is_some_and(|p| !p.get(ks).is_some_and(|&x| x)) {
                    let Some(text) = &self.print_filtered else { continue };
                    for e in &self.fmt[i..j] {
                        b.extend_from_slice(if e.kind == Kind::Sep { e.key.as_deref().unwrap_or(b"") } else { text });
                    }
                    continue;
                }
                let start = b.len();
                for k in i..j {
                    let e = &self.fmt[k];
                    if let (Kind::Sep, Some(t)) = (e.kind, &e.key) {
                        b.extend_from_slice(t);
                        if t.is_empty() {
                            b.truncate(start);
                            break;
                        }
                        continue;
                    }
                    let l = b.len();
                    self.print(h, r, k, ks, samples, b)?;
                    // Made for %TBCSQ: a sample for which a tag prints nothing is left out.
                    if b.len() == l && self.fmt[k].kind != Kind::Mask {
                        b.truncate(start);
                        break;
                    }
                }
            }
            i = j;
        }
        Ok(())
    }

    /// init_format
    fn find(&mut self, h: &Header, r: &Record, k: usize) -> Result<Option<usize>, String> {
        let e = &mut self.fmt[k];
        if !e.ready {
            let key = e.key.as_deref().unwrap_or(b"");
            // reading a record may have added the tag to the header
            if e.id < 0 {
                e.id = h.id(key);
                if h.id_info(e.id, HL_FMT) == INFO_UNDEF {
                    e.id = -1;
                }
            }
            if e.id < 0 && !self.allow_undef {
                return Err(format!("Error: no such tag defined in the VCF header: FORMAT/{}\n", s(key)));
            }
            e.at = if e.id < 0 { None } else { r.fmt.iter().position(|f| f.id == e.id) };
            e.ready = true;
        }
        Ok(e.at)
    }

    /// The handler of element `k` for sample `ks`.
    fn print(&mut self, h: &Header, r: &mut Record, k: usize, ks: usize, samples: &[usize], b: &mut Vec<u8>) -> Result<(), String> {
        let e = &self.fmt[k];
        match e.kind {
            Kind::Sep => b.extend_from_slice(e.key.as_deref().unwrap_or(b"")),
            Kind::Chrom => b.extend_from_slice(h.ctg_name(r.rid)),
            Kind::Pos => put_i64(b, r.pos + 1),
            Kind::Pos0 => put_i64(b, r.pos),
            Kind::End => put_i64(b, r.pos + r.rlen),
            Kind::End0 => put_i64(b, r.pos + r.rlen - 1),
            Kind::Id => b.extend_from_slice(&r.id),
            Kind::Ref => b.extend_from_slice(r.alleles.first().map_or(b"", |a| a)),
            Kind::Alt => {
                if r.n_allele == 1 {
                    b.push(b'.');
                } else if e.subscript >= 0 {
                    b.extend_from_slice(r.alleles.get(e.subscript as usize + 1).map_or(b".", |a| a));
                } else {
                    for (i, a) in r.alleles.iter().enumerate().skip(1) {
                        if i > 1 {
                            b.push(b',');
                        }
                        b.extend_from_slice(a);
                    }
                }
            }
            Kind::FirstAlt => b.extend_from_slice(r.alleles.get(1).map_or(b".", |a| a)),
            Kind::Qual => {
                if r.qual == FLOAT_MISSING {
                    b.push(b'.');
                } else {
                    put_kputd(b, r.qual_f() as f64);
                }
            }
            Kind::Filter => {
                if r.flt.is_empty() {
                    b.push(b'.');
                }
                for (i, &f) in r.flt.iter().enumerate() {
                    if i > 0 {
                        b.push(b';');
                    }
                    b.extend_from_slice(&h.ids[f as usize]);
                }
            }
            Kind::IsTs => {
                let code = |a: Option<&Vec<u8>>| match a.and_then(|a| a.first()).copied().unwrap_or(0) & !32 {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => -1i32,
                };
                let snp = variant_types(r) & (VAR_SNP | VAR_MNP) != 0;
                b.push(if snp && (code(r.alleles.first()) - code(r.alleles.get(1))).abs() == 2 { b'1' } else { b'0' });
            }
            Kind::Type => {
                let t = variant_types(r);
                if t == 0 {
                    b.extend_from_slice(b"REF");
                }
                let names = [(VAR_SNP, "SNP"), (VAR_MNP, "MNP"), (VAR_INDEL, "INDEL"), (VAR_OTHER, "OTHER"), (VAR_BND, "BND"), (VAR_OVERLAP, "OVERLAP")];
                for (i, (_, n)) in names.iter().filter(|(m, _)| t & m != 0).enumerate() {
                    if i > 0 {
                        b.push(b',');
                    }
                    b.extend_from_slice(n.as_bytes());
                }
            }
            Kind::Mask => {}
            Kind::Line => {
                let _ = h.format_line(b, r);
                if b.last() == Some(&b'\n') {
                    b.pop();
                }
            }
            Kind::ChromPosId => {
                if r.id != b"." {
                    b.extend_from_slice(&r.id);
                } else {
                    b.extend_from_slice(h.ctg_name(r.rid));
                    b.push(b':');
                    // as an int
                    put_i64(b, (r.pos + 1) as i32 as i64);
                }
            }
            Kind::Rsx => {
                // the ID without its "rs"; 0 for an ID shorter than that
                let n = crate::getopt::strtol(r.id.get(2..).unwrap_or(b""), 10).0;
                b.extend_from_slice(format!("{:08x}", n as u32).as_bytes());
            }
            Kind::Info if e.key.is_none() => info_column(b, h, r),
            Kind::Info => info_tag(b, r, e),
            Kind::Format if e.key.is_none() => format_columns(b, h, r, samples, self.none_left),
            Kind::Sample => b.extend_from_slice(&h.samples[ks]),
            Kind::Pbinom => {
                if h.id_info(h.id(b"GT"), HL_FMT) == INFO_UNDEF {
                    return Err("Error: FORMAT/GT is not defined in the header\n".into());
                }
                pbinom(b, r, r.find_fmt(e.id), r.find_fmt(h.id(b"GT")), ks);
            }
            Kind::Tbcsq => {
                if !e.ready {
                    self.csq.clear();
                    let id = h.id(b"BCSQ");
                    let at = self.find(h, r, k)?;
                    if type_of(h.id_info(id, HL_INFO)) == HT_STR
                        && let Some(inf) = r.find_info(id)
                        && at.is_some()
                    {
                        let end = inf.data.iter().position(|&c| c == 0).unwrap_or(inf.data.len());
                        self.csq.extend(inf.data[..end].split(|&c| c == b',').map(|t| t.to_vec()));
                    }
                }
                if let (Some(at), false) = (self.fmt[k].at, self.csq.is_empty()) {
                    tbcsq(b, &r.fmt[at], ks, &self.csq, self.fmt[k].subscript)?;
                }
            }
            Kind::Format | Kind::Gt | Kind::Tgt | Kind::IupacGt => {
                let Some(at) = self.find(h, r, k)? else {
                    b.push(b'.');
                    return Ok(());
                };
                let f = &r.fmt[at];
                let (kind, sub) = (self.fmt[k].kind, self.fmt[k].subscript);
                if kind == Kind::Gt {
                    format_gt(b, None, f, ks);
                } else if kind != Kind::Format {
                    bases(b, h, r, f, ks, kind == Kind::IupacGt);
                } else {
                    let d = &f.data[ks * f.size()..(ks + 1) * f.size()];
                    if sub >= 0 { one_of(b, f.n, f.typ, d, sub as usize) } else { fmt_array(b, f.n, f.typ, d) }
                }
            }
        }
        Ok(())
    }
}

/// An INFO value alone: the end-of-vector mark is printed as the number it is, as the C prints it.
fn info_value(b: &mut Vec<u8>, f: &InfoField) {
    match f.typ {
        BT_CHAR => b.push(f.data[0]),
        BT_FLOAT => {
            let v = get_float_bits(&f.data, 0);
            if v == FLOAT_MISSING { b.push(b'.') } else { put_kputd(b, f32::from_bits(v) as f64) }
        }
        _ => match get_int(f.typ, &f.data, 0) {
            v if v == INT32_MISSING as i64 => b.push(b'.'),
            v if v == INT32_VEC_END as i64 => put_i64(b, raw_miss(f.typ) + 1),
            v => put_i64(b, v),
        },
    }
}

/// process_info without a key: the whole column.
fn info_column(b: &mut Vec<u8>, h: &Header, r: &Record) {
    for (i, f) in r.info.iter().enumerate() {
        if i > 0 {
            b.push(b';');
        }
        let Some(name) = h.ids.get(f.key as usize) else { continue };
        b.extend_from_slice(name);
        if f.len == 0 {
            continue;
        }
        b.push(b'=');
        if f.len == 1 { info_value(b, f) } else { fmt_array(b, f.len, f.typ, &f.data) }
    }
    if r.info.is_empty() {
        b.push(b'.');
    }
}

/// process_info with a key. A value that is alone is printed whatever the subscript.
fn info_tag(b: &mut Vec<u8>, r: &Record, e: &Elem) {
    let Some(f) = r.find_info(e.id).filter(|_| e.id >= 0) else {
        b.push(b'.');
        return;
    };
    match f.len {
        0 => b.push(b'1'),
        1 => info_value(b, f),
        n if e.subscript >= 0 => one_of(b, n, f.typ, &f.data, e.subscript as usize),
        n => fmt_array(b, n, f.typ, &f.data),
    }
}

/// Value `i` of an array of `n`, or field `i` of a comma-separated string of up to `n` characters.
fn one_of(b: &mut Vec<u8>, n: usize, typ: u8, d: &[u8], i: usize) {
    if i >= n {
        return b.push(b'.');
    }
    match typ {
        BT_CHAR => {
            // _copy_field
            let d = &d[..d.iter().position(|&c| c == 0).unwrap_or(d.len())];
            match d.split(|&c| c == b',').nth(i) {
                Some(t) if !t.is_empty() => b.extend_from_slice(t),
                _ => b.push(b'.'),
            }
        }
        BT_FLOAT => match get_float_bits(d, i) {
            FLOAT_MISSING | FLOAT_VEC_END => b.push(b'.'),
            v => put_kputd(b, f32::from_bits(v) as f64),
        },
        _ => match get_int(typ, d, i) {
            v if v == INT32_MISSING as i64 || v == INT32_VEC_END as i64 => b.push(b'.'),
            v => put_i64(b, v),
        },
    }
}

/// process_complete_format
fn format_columns(b: &mut Vec<u8>, h: &Header, r: &Record, samples: &[usize], none_left: bool) {
    // with none left by -s ^... the C's count of them is negative, which is not 0 either
    if samples.is_empty() && !none_left {
        return b.push(b'.');
    }
    if r.n_fmt == 0 {
        for _ in 0..=r.n_sample {
            b.extend_from_slice(b"\t.");
        }
        return;
    }
    let is_gt = |f: &FmtField| h.ids[f.id as usize] == b"GT";
    for (i, f) in r.fmt.iter().enumerate() {
        if i > 0 {
            b.push(b':');
        }
        b.extend_from_slice(&h.ids[f.id as usize]);
    }
    for &ks in samples {
        b.push(b'\t');
        for (i, f) in r.fmt.iter().enumerate() {
            if i > 0 {
                b.push(b':');
            }
            if is_gt(f) {
                format_gt(b, None, f, ks);
            } else { fmt_array(b, f.n, f.typ, &f.data[ks * f.size()..]) }
        }
    }
}

/// process_tgt and process_iupac_gt: the genotype in bases, two of them as one IUPAC code.
fn bases(b: &mut Vec<u8>, h: &Header, r: &Record, f: &FmtField, ks: usize, iupac: bool) {
    let site = || format!("{}:{}", s(h.ctg_name(r.rid)), r.pos + 1);
    if f.typ != BT_INT8 {
        eprintln!("Warning: skipping GT field with unexpected type {} at {}", f.typ, site());
        return b.push(b'.');
    }
    let x = &f.data[ks * f.n..(ks + 1) * f.n];
    if iupac {
        let code = |a: u8| {
            let base = usize::from(a >> 1).checked_sub(1).and_then(|i| r.alleles.get(i)).filter(|a| a.len() == 1)?;
            b"ACGT".iter().position(|&c| c == base[0].to_ascii_uppercase())
        };
        let n = x.iter().take_while(|&&a| a != INT8_VEC_END as u8 && a != INT8_MISSING as u8).count();
        if n == 2 && let (Some(i), Some(j)) = (code(x[0]), code(x[1])) {
            return b.push([b"AMRW", b"MCSY", b"RSGK", b"WYKT"][i][j]);
        }
    }
    for (i, &a) in x.iter().take_while(|&&a| a != INT8_VEC_END as u8).enumerate() {
        if i > 0 {
            b.push(b"/|"[a as usize & 1]);
        }
        let allele = (a as i8 >> 1) as i32 - 1;
        if allele >= r.n_allele as i32 {
            eprintln!("Warning: allele index {allele} >= n_allele {} at {}", r.n_allele, site());
        }
        b.extend_from_slice(usize::try_from(allele).ok().and_then(|i| r.alleles.get(i)).map_or(b".", |a| a));
    }
    if x.is_empty() || x[0] == INT8_VEC_END as u8 {
        b.push(b'.');
    }
}

/// process_tbcsq: the consequences whose bits are set for the sample's haplotypes; nothing when none is.
fn tbcsq(b: &mut Vec<u8>, f: &FmtField, ks: usize, csq: &[Vec<u8>], subscript: i32) -> Result<(), String> {
    let (size, nbits) = match f.typ {
        BT_INT8 => (1, 8),
        BT_INT16 => (2, 16),
        BT_INT32 => (4, 30),
        t => return Err(format!("Unexpected type: {t}\n")),
    };
    let x = &f.data[ks * f.size()..(ks + 1) * f.size()];
    let names = |mask: u32, first: usize| {
        let mut t: Vec<&[u8]> = Vec::new();
        for (j, v) in x.chunks(size).enumerate() {
            let v = v.iter().rev().fold(0u32, |v, &c| v << 8 | c as u32);
            t.extend((first..nbits).step_by(2).filter(|i| v & mask << i != 0).filter_map(|i| csq.get((j * 30 + i) / 2)).map(|c| &c[..]));
        }
        t
    };
    let one = if subscript <= 1 { names(if subscript == 0 { 3 } else { 1 }, 0) } else { Vec::new() };
    let two = if subscript < 0 || subscript == 2 { names(1, 1) } else { Vec::new() };
    if one.is_empty() && two.is_empty() {
        return Ok(());
    }
    let mut put = |t: &[&[u8]]| b.extend_from_slice(&if t.is_empty() { b".".to_vec() } else { t.join(&b',') });
    if subscript < 2 {
        put(&one);
    }
    if subscript < 0 {
        put(&[b"\t"]);
    }
    if subscript < 0 || subscript == 2 {
        put(&two);
    }
    Ok(())
}

/// process_pbinom: how far the counts of a heterozygote's two alleles are from even (Phred).
fn pbinom(b: &mut Vec<u8>, r: &Record, counts: Option<&FmtField>, gt: Option<&FmtField>, ks: usize) {
    let n = |f: &FmtField, a: u8| {
        if a >> 1 == 0 || a == INT8_VEC_END as u8 {
            return None;
        }
        let al = usize::try_from((a as i8 >> 1) as i32 - 1).ok().filter(|&al| al < r.n_allele && al < f.n)?;
        if !matches!(f.typ, BT_INT8 | BT_INT16 | BT_INT32) {
            return None;
        }
        Some(get_int(f.typ, &f.data, al + ks * f.n)).filter(|&v| v != INT32_MISSING as i64 && v != INT32_VEC_END as i64)
    };
    let both = match (counts, gt) {
        (Some(f), Some(gt)) if gt.typ == BT_INT8 && gt.n == 2 => n(f, gt.data[ks * 2]).zip(n(f, gt.data[ks * 2 + 1])),
        _ => None,
    };
    match both {
        None | Some((0, 0)) => b.push(b'.'),
        Some((m, n)) if m == n => b.push(b'0'),
        Some((m, n)) => {
            // calc_binom_two_sided
            let p = 2.0 * kf_betai(m.max(n) as f64, (m.min(n) + 1) as f64, 0.5);
            put_kputd(b, if p >= 1.0 { 0.0 } else { -4.34294481903 * p.ln() });
        }
    }
}

fn kf_lgamma(z: f64) -> f64 {
    let mut x = 0.0;
    x += 0.1659470187408462e-06 / (z + 7.0);
    x += 0.9934937113930748e-05 / (z + 6.0);
    x -= 0.1385710331296526 / (z + 5.0);
    x += 12.50734324009056 / (z + 4.0);
    x -= 176.6150291498386 / (z + 3.0);
    x += 771.3234287757674 / (z + 2.0);
    x -= 1259.139216722289 / (z + 1.0);
    x += 676.5203681218835 / z;
    x += 0.9999999999995183;
    fmac(z - 0.5, (z + 6.5).ln(), x.ln() - 5.58106146679532777 - z)
}

/// kfunc.c's regularized incomplete beta function (Lentz's continued fraction).
fn kf_betai(a: f64, b: f64, x: f64) -> f64 {
    fn aux(a: f64, b: f64, x: f64) -> f64 {
        const TINY: f64 = 1e-290;
        if x == 0.0 || x == 1.0 {
            return x;
        }
        let (mut f, mut c, mut d) = (1.0f64, 1.0f64, 0.0f64);
        for j in 1..200 {
            let m = (j >> 1) as f64;
            let aa = if j & 1 == 1 {
                -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0))
            } else {
                m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m))
            };
            d = fmac(aa, d, 1.0).max(TINY);
            c = (1.0 + aa / c).max(TINY);
            d = 1.0 / d;
            f *= c * d;
            if (c * d - 1.0).abs() < 1e-14 {
                break;
            }
        }
        let gamma = kf_lgamma(a + b) - kf_lgamma(a) - kf_lgamma(b);
        fmac(b, (1.0 - x).ln(), fmac(a, x.ln(), gamma)).exp() / a / f
    }
    if x < (a + 1.0) / (a + b + 2.0) { aux(a, b, x) } else { 1.0 - aux(b, a, 1.0 - x) }
}

/// The output, with stdio's failures: one that the first buffer already meets is fwrite's, one that only the last
/// flush meets is fclose's.
struct Out {
    w: Box<dyn Write>,
    /// -o's argument, "standard output" without.
    name: Option<String>,
    buf: Vec<u8>,
    /// How much to hold back: stdio's buffer size until the first write.
    hold: usize,
}

impl Out {
    fn open(name: Option<String>) -> Result<Out, String> {
        use std::os::{fd::AsFd, unix::fs::MetadataExt};
        let (w, f): (Box<dyn Write>, std::io::Result<std::fs::File>) = match &name {
            Some(n) => {
                let f = std::fs::File::create(n).map_err(|e| format!("{n}: {}\n", super::convert::strerror(&e)))?;
                let same = f.try_clone();
                (Box::new(f), same)
            }
            None => (Box::new(crate::out::RawStdout::new()), std::io::stdout().as_fd().try_clone_to_owned().map(|f| f.into())),
        };
        let hold = f.and_then(|f| f.metadata()).map_or(4096, |m| m.blksize() as usize);
        Ok(Out { w, name, buf: Vec::with_capacity(1 << 16), hold })
    }

    /// The buffer's new bytes are complete. Err: query_vcf's message.
    fn put(&mut self) -> Result<(), String> {
        if self.buf.len() <= self.hold {
            return Ok(());
        }
        self.hold = (1 << 16) - (1 << 12);
        let r = self.w.write_all(&self.buf);
        self.buf.clear();
        r.map_err(|_| format!("[query_vcf] Error: cannot write to {}\n", self.name.as_deref().unwrap_or("standard output")))
    }

    fn close(mut self) -> Result<(), String> {
        self.w
            .write_all(&self.buf)
            .and_then(|_| self.w.flush())
            .map_err(|_| format!("[main_vcfquery] Error: close failed .. {}\n", self.name.as_deref().unwrap_or("(null)")))
    }
}

#[derive(Default)]
struct Args {
    format: Option<String>,
    filter: Option<String>,
    exclude: bool,
    print_filtered: Option<String>,
    samples: Option<String>,
    samples_file: bool,
    force_samples: bool,
    newline: bool,
    header: u32,
    allow_undef: bool,
}

const NO_SAMPLE: &str = "not found in the header, user --force-samples to proceed anyway";

/// init_data's samples: the header keeps those asked for; their places in it in the order of the list, or none for all.
fn take_samples(h: &mut Header, list: &str, a: &Args) -> Result<Vec<usize>, String> {
    if list == "-" {
        return Ok(Vec::new());
    }
    let (names, negate) = match list.strip_prefix('^') {
        Some(l) => (l, true),
        None => (list, false),
    };
    let names = read_list(names, a.samples_file).ok_or("Error parsing the sample list\n")?;
    let missing = h.set_samples(&names, negate);
    if missing > 0 && !a.force_samples {
        return Err(format!("Error: sample #{missing} {NO_SAMPLE}\n"));
    }
    if negate {
        return Ok(Vec::new());
    }
    // smpl_ilist_init: a name ends at the first space without a backslash before it
    let word = |n: &[u8]| {
        let space = |i: &usize| is_space(n[*i]) && n[..*i].iter().rev().take_while(|&&c| c == b'\\').count() % 2 == 0;
        (0..n.len()).find(space).unwrap_or(n.len())
    };
    Ok(names.iter().filter_map(|n| usize::try_from(h.sample_index(&n[..word(n)])).ok()).collect())
}

/// init_data and query_vcf for one input.
fn query(src: &mut Source, a: &Args, out: &mut Out) -> Result<i32, String> {
    let h = &mut src.r.header;
    let n = h.n_samples();
    let samples = match &a.samples {
        Some(l) => take_samples(h, l, a)?,
        None => Vec::new(),
    };
    let mut c = Convert::new(h, samples, a.format.as_deref().unwrap_or("").as_bytes())?;
    if a.newline {
        c.force_newline(h);
    }
    c.none_left = n > 0 && h.n_samples() == 0 && a.samples.as_ref().is_some_and(|l| l.starts_with('^'));
    c.allow_undef = a.allow_undef;
    c.no_hdr_indices = a.header > 1;
    let mut filter = match &a.filter {
        Some(e) => Some(Filter::new(h, e.as_bytes()).map_err(|e| e + "\n")?),
        None => None,
    };
    let filter_unpack = filter.as_ref().map_or(0, |f| f.max_unpack(h));
    c.header_samples = filter.is_none() || a.print_filtered.is_some() || filter_unpack & 8 == 0;
    c.print_filtered = a.print_filtered.as_ref().map(|t| t.as_bytes().to_vec());
    if a.header > 0 {
        let t = c.header(h);
        if t.is_empty() {
            // fwrite of nothing returns 0, which the C takes for a failure
            return Err(format!("[query_vcf] Error: cannot write to {}\n", out.name.as_deref().unwrap_or("standard output")));
        }
        out.buf.extend_from_slice(&t);
        out.put()?;
    }
    src.r.max_unpack = c.max_unpack | filter_unpack;
    let mut rec = Record::default();
    while src.next(&mut rec) {
        let h = &src.r.header;
        let mut pass = None;
        if let Some(f) = filter.as_mut() {
            let ok = f.test(h, &mut rec);
            // filter_test: without an answer for each sample they all get the site's
            pass = if filter_unpack & 8 != 0 { f.smpl_pass.take().or_else(|| Some(vec![ok; h.n_samples()])) } else { None };
            // a line that ends before its samples has none
            let n = rec.n_sample;
            if !a.exclude {
                if !ok {
                    continue;
                }
            } else if ok {
                // a site is excluded, but not the samples for which the expression is false
                let Some(p) = pass.as_mut() else { continue };
                p.iter_mut().take(n).for_each(|x| *x = !*x);
                if !p.iter().take(n).any(|&x| x) {
                    continue;
                }
            } else if let Some(p) = pass.as_mut() {
                p.iter_mut().take(n).for_each(|x| *x = true);
            }
        }
        let start = out.buf.len();
        if let Err(e) = c.line(h, &mut rec, pass.as_deref(), &mut out.buf) {
            out.buf.truncate(start);
            return Err(e);
        }
        out.put()?;
    }
    Ok(src.finish(false))
}

/// list_columns
fn list_samples(h: &Header, a: &Args) -> Result<(), String> {
    let mut names = None;
    let mut negate = false;
    if let Some(l) = &a.samples {
        negate = l.starts_with('^');
        let l = &l[negate as usize..];
        let list = read_list(l, a.samples_file).ok_or_else(|| format!("Error: failed to read {l}\n"))?;
        if let Some(i) = list.iter().position(|n| h.sample_index(n) < 0).filter(|_| !a.force_samples) {
            return Err(format!("Error: sample #{} {NO_SAMPLE}\n", i + 1));
        }
        names = Some(list.into_iter().collect::<std::collections::HashSet<_>>());
    }
    let mut t = Vec::new();
    for n in h.samples.iter().filter(|n| names.as_ref().is_none_or(|l| l.contains(*n) != negate)) {
        t.extend_from_slice(n);
        t.push(b'\n');
    }
    // stdout is flushed at exit, where a failure no longer counts
    let _ = crate::out::RawStdout::new().write_all(&t);
    Ok(())
}

pub fn main_query(args: &[String]) -> i32 {
    match run(args) {
        Ok(r) => r,
        Err(e) => fail(&e),
    }
}

fn run(args: &[String]) -> Result<i32, String> {
    const OPTS: &[Opt] = &[
        o(b'h', "help", false),
        o(b'l', "list-samples", false),
        o(b'N', "", false),
        // the C's table says that the long form takes an argument
        o(0, "disable-automatic-newline", true),
        o(b'i', "include", true),
        o(b'e', "exclude", true),
        o(b'F', "print-filtered", true),
        o(b'f', "format", true),
        o(0, "force-samples", false),
        o(b'o', "output-file", true),
        o(b'o', "output", true),
        o(b'r', "regions", true),
        o(b'R', "regions-file", true),
        o(0, "regions-overlap", true),
        o(b't', "targets", true),
        o(b'T', "targets-file", true),
        o(0, "targets-overlap", true),
        o(b'a', "annots", true),
        o(b's', "samples", true),
        o(b'S', "samples-file", true),
        o(b'H', "print-header", false),
        o(b'c', "collapse", true),
        o(b'v', "vcf-list", true),
        o(b'u', "allow-undef-tags", false),
        o(0, "verbosity", true),
    ];
    let usage = |m: &str| Ok(super::usage::fail(m, super::usage::QUERY, 1));
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return usage(&e),
    };
    let mut a = Args { newline: true, ..Default::default() };
    let (mut list, mut out, mut vcf_list) = (false, None, None);
    let (mut regions, mut targets, mut reg_file, mut tgt_file) = (String::new(), String::new(), false, false);
    let (mut reg_ov, mut tgt_ov) = (1, 0);
    for (n, v) in ps {
        match n.as_str() {
            "f" => a.format = Some(v),
            "a" => a.format = Some(format!("%CHROM\t%POS\t%MASK\t%REF\t%ALT\t%{}\n", v.replace(',', "\t%"))),
            "N" | "disable-automatic-newline" => a.newline = false,
            "H" => a.header += 1,
            "l" => list = true,
            "u" => a.allow_undef = true,
            "i" | "e" => {
                if a.filter.is_some() {
                    return Err("Error: only one -i or -e expression can be given, and they cannot be combined\n".into());
                }
                (a.filter, a.exclude) = (Some(v), n == "e");
            }
            "F" => a.print_filtered = Some(v),
            "r" => regions = v,
            "R" => (regions, reg_file) = (v, true),
            "t" => targets = v,
            "T" => (targets, tgt_file) = (v, true),
            "regions-overlap" => reg_ov = parse_overlap(&n, &v)?,
            "targets-overlap" => tgt_ov = parse_overlap(&n, &v)?,
            "s" => a.samples = Some(v),
            "S" => (a.samples, a.samples_file) = (Some(v), true),
            "force-samples" => a.force_samples = true,
            "o" => out = Some(v),
            "v" => vcf_list = Some(v),
            "c" => return Err("The --collapse option is obsolete, pipe through `bcftools norm -c` instead.\n".into()),
            "verbosity" => apply_verbosity(&v)?,
            _ => return usage(""),
        }
    }
    let fname = rest.first().cloned().or_else(|| (!super::usage::stdin_is_tty()).then(|| "-".to_string()));
    if list {
        let f = fname.ok_or("Missing the VCF file name\n")?;
        let src = Source::open(&f, "", false, "", false).map_err(|e| e + "\n")?;
        return list_samples(&src.r.header, &a).map(|_| 0);
    }
    if a.format.is_none() {
        if args.len() == 1 && fname.is_none() {
            return usage("");
        }
        return Err("Error: Missing the --format option\n".into());
    }
    let mut out = Out::open(out)?;
    if rest.len() > 1 || (vcf_list.is_some() && !rest.is_empty()) {
        return Err("Error: query of several files at once is not supported by this port\n".into());
    }
    let mut open = |f: &str| Source::open(f, &regions, reg_file, &targets, tgt_file).map_err(|e| e + "\n");
    let status = match vcf_list {
        None => {
            let Some(f) = fname else { return usage("") };
            let mut src = open(&f)?;
            (src.reg_overlap, src.tgt_overlap) = (reg_ov, tgt_ov);
            query(&mut src, &a, &mut out)
        }
        Some(l) => files(&l, &mut a, &mut out, &mut open),
    };
    // error() ends in exit(), which writes what stdio still holds
    match status {
        Ok(0) => out.close().map(|_| 0),
        r => {
            let _ = out.close();
            r
        }
    }
}

/// -v: one file after the other (--regions-overlap and --targets-overlap have no effect here, as in the C).
fn files(list: &str, a: &mut Args, out: &mut Out, open: &mut dyn FnMut(&str) -> Result<Source, String>) -> Result<i32, String> {
    let names = read_list(list, true).ok_or_else(|| format!("Error: failed to read {list}\n"))?;
    if names.is_empty() {
        return Err(format!("No files in {list}?\n"));
    }
    let mut samples = None;
    for (i, n) in names.iter().enumerate() {
        let n = s(n);
        let mut src = open(&n).map_err(|e| match e.strip_prefix("Failed to read from ") {
            Some(m) => format!("Failed to open {m}"),
            None => e,
        })?;
        if i > 0 {
            a.header = 0;
            // the C compares the samples once it has taken those of -s, and read the format and the filter
            let mut h = src.r.header.clone();
            if let Some(l) = &a.samples {
                take_samples(&mut h, l, a)?;
            }
            if samples.as_ref() != Some(&h.samples) {
                return Err(format!("Different samples in {} and {n}\n", s(&names[i - 1])));
            }
        }
        let r = query(&mut src, a, out)?;
        if r != 0 {
            return Ok(r);
        }
        samples.get_or_insert(src.r.header.samples);
    }
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    const VCF: &str = "\
        ##fileformat=VCFv4.2\n\
        ##contig=<ID=1>\n\
        ##contig=<ID=2>\n\
        ##FILTER=<ID=q10,Description=\"\">\n\
        ##FILTER=<ID=s50,Description=\"\">\n\
        ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"\">\n\
        ##INFO=<ID=AF,Number=A,Type=Float,Description=\"\">\n\
        ##INFO=<ID=DB,Number=0,Type=Flag,Description=\"\">\n\
        ##INFO=<ID=STR,Number=.,Type=String,Description=\"\">\n\
        ##INFO=<ID=BCSQ,Number=.,Type=String,Description=\"\">\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">\n\
        ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"\">\n\
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"\">\n\
        ##FORMAT=<ID=FS,Number=.,Type=String,Description=\"\">\n\
        ##FORMAT=<ID=BCSQ,Number=.,Type=Integer,Description=\"\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n\
        1\t10\trs123\tA\tG\t30.5\tPASS\tDP=10;AF=0.5;DB;STR=a,b,c;BCSQ=one,two,three\tGT:AD:DP:FS:BCSQ\t0/1:10,5:15:a,b:1\t1|1:0,12:12:zz:3\t./.:.:.:.:0\n\
        1\t20\t.\tAC\tA,ACT\t.\tq10;s50\tAF=0.1,.;STR=q\tGT:AD\t1/2:5,5,5\t./1:1,.,70000\t2:3,4,300\n\
        2\t5\trs7\tT\tC\t1e10\t.\t.\t.\t.\t.\t.\n\
        ";

    /// Arguments of bcftools query and what the C prints, its output or its error.
    fn cases() -> Vec<(&'static [&'static str], Result<&'static str, &'static str>)> {
        vec![
            (&["-f", "%POS"], Ok("10\n20\n5\n")),
            (&["-f", "%POS", "-N"], Ok("10205")),
            (&["-f", "[%POS\\n]%ID"], Ok("10\n10\n10\nrs12320\n20\n20\n.5\n5\n5\nrs7")),
            (&["-f", "%POS\\n%ID"], Ok("10\nrs12320\n.5\nrs7")),
            (&["-f", "[ %GT]"], Ok(" 0/1 1|1 ./.\n 1/2 ./1 2\n . . .\n")),
            (&["-f", "[%GT", "-N"], Err("Could not parse the format string, missing the square bracket \"]\": [%GT\n")),
            (&["-f", "%CHROM %POS0 %END %END0 %ID %REF %ALT %ALT{1} %FIRST_ALT %QUAL %TYPE %FILTER %IS_TS"], Ok("1 9 10 9 rs123 A G . G 30.5 SNP PASS 1\n1 19 21 20 . AC A,ACT ACT A . INDEL q10;s50 0\n2 4 5 4 rs7 T C . C 1e+10 SNP . 1\n")),
            (&["-f", "%INFO", "-H"], Ok("#[1](null)\nDP=10;AF=0.5;DB;STR=a,b,c;BCSQ=one,two,three\nAF=0.1,.;STR=q\n.\n")),
            (&["-f", "%INFO/DP %AF %AF{1} %DB %STR %STR{1} %STR{7} %AF{x}"], Ok("10 0.5 0.5 1 a,b,c b . 0.5{x}\n. 0.1,. . . q q q 0.1,.{x}\n. . . . . . . .{x}\n")),
            (&["-f", "[%SAMPLE:%GT:%TGT:%IUPACGT:%AD:%AD{1}:%FS{1};]"], Ok("s1:0/1:A/G:R:10,5:5:b;s2:1|1:G|G:G:0,12:12:.;s3:./.:./.:./.:.:.:.;\ns1:1/2:A/ACT:A/ACT:5,5,5:5:.;s2:./1:./A:./A:1,.,70000:.:.;s3:2:ACT:ACT:3,4,300:4:.;\ns1:.:.:.:.:.:.;s2:.:.:.:.:.:.;s3:.:.:.:.:.:.;\n")),
            (&["-f", "[%TBCSQ;][%TBCSQ{1};][%TBCSQ{*}]"], Ok("one\t.;one\tone;one;oneone\n\n\n")),
            (&["-f", "[%PBINOM(AD) ]"], Ok("5.20341 0 . \n0 . . \n. . . \n")),
            (&["-f", "%FORMAT"], Ok("GT:AD:DP:FS:BCSQ\t0/1:10,5:15:a,b:1\t1|1:0,12:12:zz:3\t./.:.:.:.:0\nGT:AD\t1/2:5,5,5\t./1:1,.,70000\t2:3,4,300\n\t.\t.\t.\t.\n")),
            (&["-f", "%LINE!"], Ok("1\t10\trs123\tA\tG\t30.5\tPASS\tDP=10;AF=0.5;DB;STR=a,b,c;BCSQ=one,two,three\tGT:AD:DP:FS:BCSQ\t0/1:10,5:15:a,b:1\t1|1:0,12:12:zz:3\t./.:.:.:.:0!\n1\t20\t.\tAC\tA,ACT\t.\tq10;s50\tAF=0.1,.;STR=q\tGT:AD\t1/2:5,5,5\t./1:1,.,70000\t2:3,4,300!\n2\t5\trs7\tT\tC\t1e+10\t.\t.\t.\t.\t.\t.!\n")),
            (&["-f", "%_CHROM_POS_ID[ %POS %DB %INFO/DP %/ALT{0}]"], Ok("rs123 10 1 10 G 10 1 10 G 10 1 10 G\n1:20 20 . . A 20 . . A 20 . . A\nrs7 5 . . C 5 . . C 5 . . C\n")),
            (&["-f", "\\x\\t%POS\\\\n"], Ok("x\t10\\n\nx\t20\\n\nx\t5\\n\n")),
            (&["-f", ""], Ok("\n\n\n")),
            (&["-f", "%POS[ %GT]", "-H"], Ok("#[1]POS [2]s1:GT [3]s2:GT [4]s3:GT\n10 0/1 1|1 ./.\n20 1/2 ./1 2\n5 . . .\n")),
            (&["-f", "%POS[ %GT %TGT\\n]", "-H", "-H"], Ok("#POS GT GT\n10 0/1 A/G\n 1|1 G|G\n ./. ./.\n20 1/2 A/ACT\n ./1 ./A\n 2 ACT\n5 . .\n . .\n . .\n")),
            (&["-f", "%POS[ %GT]", "-H", "-i", "GT=\"alt\""], Ok("#[1]POS [2]GT [3]GT [4]GT\n10 0/1 1|1\n20 1/2 2\n")),
            (&["-a", "AF,DP"], Ok("1\t10\t\tA\tG\t0.5\t10\n1\t20\t\tAC\tA,ACT\t0.1,.\t.\n2\t5\t\tT\tC\t.\t.\n")),
            (&["-f", "%POS[ %SAMPLE %GT]", "-s", "s3,s1,s3"], Ok("10 s3 ./. s1 0/1 s3 ./.\n20 s3 2 s1 1/2 s3 2\n5 s3 . s1 . s3 .\n")),
            (&["-f", "%POS[ %SAMPLE %GT]", "-s", "^s2"], Ok("10 s1 0/1 s3 ./.\n20 s1 1/2 s3 2\n5 s1 . s3 .\n")),
            (&["-f", "%POS[ %SAMPLE %GT]", "-s", "s2,x", "--force-samples"], Ok("10 s2 1|1\n20 s2 ./1\n5 s2 .\n")),
            (&["-f", "%POS[ %SAMPLE %GT]", "-s", "s1,x"], Err("Error: sample #2 not found in the header, user --force-samples to proceed anyway\n")),
            (&["-f", "%POS %FORMAT", "-s", "s2"], Ok("10 GT:AD:DP:FS:BCSQ\t1|1:0,12:12:zz:3\n20 GT:AD\t./1:1,.,70000\n5 \t.\t.\n")),
            (&["-f", "%POS[ %GT]", "-i", "GT=\"alt\""], Ok("10 0/1 1|1\n20 1/2 2\n")),
            (&["-f", "%POS[ %GT]", "-e", "GT=\"alt\""], Ok("10 ./.\n20 ./1\n5 . . .\n")),
            (&["-f", "%POS[ %GT]", "-i", "GT=\"alt\"", "-F", "no"], Ok("10 0/1 1|1 no\n20 1/2 no 2\n")),
            (&["-f", "%POS[ %GT]", "-i", "GT=\"mis\""], Ok("10 ./.\n20 ./1\n")),
            (&["-f", "%POS[ %GT]", "-i", "GT=\"aA\""], Ok("20 1/2\n")),
            (&["-f", "%POS[ %GT]", "-i", "GT=\"het\" && AD>11"], Ok("10 0/1 1|1\n20 1/2 ./1 2\n")),
            (&["-f", "%POS[ %GT]", "-i", "GT=\"het\" & AD>11"], Ok("")),
            (&["-f", "%POS[ %GT]", "-i", "GT=\"aa\" || QUAL>20"], Ok("10 0/1 1|1 ./.\n5 . . .\n")),
            (&["-f", "%POS", "-i", "AF>0.1"], Ok("10\n")),
            (&["-f", "%POS", "-i", "STR!=\"a\""], Ok("10\n20\n5\n")),
            (&["-f", "%POS", "-i", "AF[1]=0.5"], Ok("10\n")),
            (&["-f", "%POS", "-i", "DP>1"], Err("Error: ambiguous filtering expression, both INFO/DP and FORMAT/DP are defined in the VCF header.\n")),
            (&["-f", "%POS", "-i", "AD[0]>1"], Err("The FORMAT tag AD can have multiple subfields, run as AD[sample:subfield]\n")),
            (&["-f", "%POS", "-i", "POS>1", "-e", "POS>1"], Err("Error: only one -i or -e expression can be given, and they cannot be combined\n")),
            (&["-f", "%XX"], Err("Error: no such tag defined in the VCF header: INFO/XX\n")),
            (&["-f", "%XX", "-u"], Ok(".\n.\n.\n")),
            (&["-f", "%AD"], Err("Error: no such tag defined in the VCF header: INFO/AD. FORMAT fields must be enclosed in square brackets, e.g. \"[ %AD]\"\n")),
            (&["-f", "[%XX]"], Err("Error: no such tag defined in the VCF header: FORMAT/XX\n")),
            (&["-f", "[%XX]", "-u"], Ok("...\n...\n...\n")),
            (&["-f", "[%POS"], Err("Could not parse the format string, missing the square bracket \"]\": [%POS\n")),
            (&["-f", "%POS %"], Err("Could not parse format string: %POS %\n")),
            (&["-f", "[%INFO]"], Err("Could not parse format string: [%INFO]\n")),
            (&["-f", "[%/XX]"], Err("Could not parse tag: XX .. [%/XX]\n")),
            (&["-f", "%PBINOM(AD)"], Err("Error: PBINOM() is currently supported only with FORMAT tags. (todo)\n")),
            (&["-f", "[%PBINOM(XX)]"], Err("No such FORMAT tag defined in the header: XX\n")),
            (&["-f", "[%PBINOM AD]"], Err("Could not parse the expression: [%PBINOM AD]\n")),
            (&["-f", "[%N_PASS(1)]"], Err("N_PASS() must be placed outside the square brackets\n")),
            (&["-c", "all", "-f", "%POS"], Err("The --collapse option is obsolete, pipe through `bcftools norm -c` instead.\n")),
        ]
    }

    #[test]
    fn prints_what_the_c_prints() {
        let dir = std::env::temp_dir().join(format!("samtools-rs-query-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = |n: &str| dir.join(n).to_str().unwrap().to_string();
        let (vcf, bcf, out) = (path("t.vcf"), path("t.bcf"), path("out"));
        std::fs::write(&vcf, VCF).unwrap();
        let strings = |a: &[&str]| a.iter().map(|x| x.to_string()).collect::<Vec<_>>();
        assert_eq!(crate::vcf::cmd::main_view(&strings(&["view", "-Ob", "-o", &bcf, &vcf])), 0);
        for (a, want) in cases() {
            for input in [&vcf, &bcf] {
                let r = run(&strings(&[&["query"], a, &["-o", &out, input]].concat()));
                let got = r.map(|r| (r, std::fs::read_to_string(&out).unwrap()));
                assert_eq!(got, want.map(|t| (0, t.to_string())).map_err(|e| e.to_string()), "{a:?} {input}");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// The C's two messages: a write that fails before the end is query_vcf's, one at the end main_vcfquery's.
    #[test]
    fn failing_output_is_reported() {
        struct Full;
        impl Write for Full {
            fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
                Err(std::io::ErrorKind::StorageFull.into())
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        let out = |n: usize| Out { w: Box::new(Full), name: None, buf: vec![b'x'; n], hold: 4096 };
        let mut small = out(4096);
        assert_eq!(small.put(), Ok(()));
        assert_eq!(small.close(), Err("[main_vcfquery] Error: close failed .. (null)\n".to_string()));
        assert_eq!(out(4097).put(), Err("[query_vcf] Error: cannot write to standard output\n".to_string()));
    }
}
