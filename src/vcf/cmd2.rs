//! bcftools query, index, sort, concat and filter (the Go port's cmd/bcftools query.go and other.go).

use super::cmd::*;
use super::csi::{build_index, find_index, write_index_file, Loaded};
use super::filter::*;
use super::hdr::*;
use super::io::*;
use super::rec::*;
use super::text::{fmt_array, format_gt};
use crate::numfmt::{put_i64, put_kputd};
use std::collections::HashSet;
use std::io::Write;

#[derive(Clone, Debug, Default)]
struct Elem {
    lit: Vec<u8>,
    kind: &'static str,
    tag: Vec<u8>,
    id: i32,
    is_fmt: bool,
    idx: i64,
}

fn unescape(s: &[u8]) -> Vec<u8> {
    let mut o = Vec::new();
    let mut i = 0;
    while i < s.len() {
        if s[i] == b'\\' && i + 1 < s.len() {
            match s[i + 1] {
                b't' => {
                    o.push(b'\t');
                    i += 2;
                    continue;
                }
                b'n' => {
                    o.push(b'\n');
                    i += 2;
                    continue;
                }
                b'\\' => {
                    o.push(b'\\');
                    i += 2;
                    continue;
                }
                _ => {}
            }
        }
        o.push(s[i]);
        i += 1;
    }
    o
}

fn parse_query_format(h: &Header, f: &[u8]) -> Vec<Elem> {
    let mut out: Vec<Elem> = Vec::new();
    let mut in_smpl = false;
    let mut lit: Vec<u8> = Vec::new();
    let flush = |out: &mut Vec<Elem>, lit: &mut Vec<u8>| {
        if !lit.is_empty() {
            out.push(Elem { lit: unescape(lit), ..Default::default() });
            lit.clear();
        }
    };
    let mut i = 0;
    while i < f.len() {
        let c = f[i];
        if c == b'[' {
            flush(&mut out, &mut lit);
            out.push(Elem { kind: "[", ..Default::default() });
            in_smpl = true;
        } else if c == b']' {
            flush(&mut out, &mut lit);
            out.push(Elem { kind: "]", ..Default::default() });
            in_smpl = false;
        } else if c == b'%' {
            flush(&mut out, &mut lit);
            let mut j = i + 1;
            while j < f.len() && (f[j].is_ascii_alphanumeric() || f[j] == b'_' || f[j] == b'/' || f[j] == b'.') {
                j += 1;
            }
            let name = &f[i + 1..j];
            let mut idx = -1i64;
            if j < f.len() && f[j] == b'{' {
                if let Some(k) = f[j..].iter().position(|&x| x == b'}') {
                    if k > 0 {
                        idx = std::str::from_utf8(&f[j + 1..j + k]).ok().and_then(|x| x.parse().ok()).unwrap_or(0);
                        j += k + 1;
                    }
                }
            }
            let mut e = Elem { idx, ..Default::default() };
            let fixed = match name {
                b"CHROM" => Some("CHROM"),
                b"POS" => Some("POS"),
                b"POS0" => Some("POS0"),
                b"END" => Some("END"),
                b"END0" => Some("END0"),
                b"ID" => Some("ID"),
                b"REF" => Some("REF"),
                b"ALT" => Some("ALT"),
                b"QUAL" => Some("QUAL"),
                b"FILTER" => Some("FILTER"),
                b"TYPE" => Some("TYPE"),
                b"SAMPLE" => Some("SAMPLE"),
                b"INFO" => Some("INFO"),
                _ => None,
            };
            if let Some(k) = fixed {
                e.kind = k;
            } else if name == b"GT" {
                e.kind = "TAG";
                e.tag = b"GT".to_vec();
                e.id = h.id(b"GT");
                e.is_fmt = true;
                if e.id < 0 || h.id_info(e.id, HL_FMT) == INFO_UNDEF {
                    e.kind = "UNDEF";
                }
            } else {
                let (tag, mut is_fmt): (&[u8], bool) = if name.starts_with(b"INFO/") {
                    (&name[5..], false)
                } else if name.starts_with(b"FMT/") {
                    (&name[4..], true)
                } else if name.starts_with(b"FORMAT/") {
                    (&name[7..], true)
                } else {
                    (name, in_smpl)
                };
                let id = h.id(tag);
                let explicit = name.contains(&b'/');
                if is_fmt && !explicit && id >= 0 && h.id_info(id, HL_FMT) == INFO_UNDEF && h.id_info(id, HL_INFO) != INFO_UNDEF {
                    is_fmt = false;
                }
                let hl = if is_fmt { HL_FMT } else { HL_INFO };
                e.tag = tag.to_vec();
                e.is_fmt = is_fmt;
                if id < 0 || h.id_info(id, hl) == INFO_UNDEF {
                    e.kind = "UNDEF";
                } else {
                    e.kind = "TAG";
                    e.id = id;
                }
            }
            out.push(e);
            i = j;
            continue;
        } else if c == b'\\' && i + 1 < f.len() {
            lit.extend_from_slice(&f[i..i + 2]);
            i += 2;
            continue;
        } else {
            lit.push(c);
        }
        i += 1;
    }
    flush(&mut out, &mut lit);
    out
}

fn query_header(h: &Header, elems: &[Elem], imap: &[usize]) -> Vec<u8> {
    let mut b = vec![b'#'];
    let mut col = 1;
    let name = |e: &Elem| -> Vec<u8> {
        match e.kind {
            "TAG" | "UNDEF" => e.tag.clone(),
            k => k.as_bytes().to_vec(),
        }
    };
    let mut i = 0;
    while i < elems.len() {
        let e = &elems[i];
        if e.kind == "[" {
            let mut j = i + 1;
            while j < elems.len() && elems[j].kind != "]" {
                j += 1;
            }
            for &s in imap {
                for x in &elems[i + 1..j] {
                    if x.kind.is_empty() {
                        b.extend_from_slice(&x.lit);
                        continue;
                    }
                    b.extend_from_slice(format!("[{}]", col).as_bytes());
                    b.extend_from_slice(&h.samples[s]);
                    b.push(b':');
                    b.extend_from_slice(&name(x));
                    col += 1;
                }
            }
            i = j + 1;
            continue;
        }
        if e.kind.is_empty() {
            b.extend_from_slice(&e.lit);
        } else {
            b.extend_from_slice(format!("[{}]", col).as_bytes());
            b.extend_from_slice(&name(e));
            col += 1;
        }
        i += 1;
    }
    if b.last() != Some(&b'\n') {
        b.push(b'\n');
    }
    b
}

enum QErr {
    Undef(String),
}

fn elem_out(b: &mut Vec<u8>, h: &Header, r: &mut Record, e: &Elem, s: i64) -> Result<(), QErr> {
    match e.kind {
        "" => b.extend_from_slice(&e.lit),
        "UNDEF" => {
            if e.is_fmt && s >= 0 {
                return Err(QErr::Undef(format!(
                    "Error: no such tag defined in the VCF header: FORMAT/{}",
                    String::from_utf8_lossy(&e.tag)
                )));
            }
            b.push(b'.');
        }
        "CHROM" => b.extend_from_slice(h.ctg_name(r.rid)),
        "POS" => put_i64(b, r.pos + 1),
        "POS0" => put_i64(b, r.pos),
        "END" => put_i64(b, r.pos + r.rlen),
        "END0" => put_i64(b, r.pos + r.rlen - 1),
        "ID" => b.extend_from_slice(&r.id),
        "REF" => b.extend_from_slice(&r.alleles[0]),
        "ALT" => {
            if r.n_allele < 2 {
                b.push(b'.');
            } else if e.idx >= 0 {
                if (e.idx as usize) + 1 < r.n_allele {
                    b.extend_from_slice(&r.alleles[e.idx as usize + 1]);
                } else {
                    b.push(b'.');
                }
            } else {
                for k in 1..r.n_allele {
                    if k > 1 {
                        b.push(b',');
                    }
                    b.extend_from_slice(&r.alleles[k]);
                }
            }
        }
        "QUAL" => {
            if r.qual == FLOAT_MISSING {
                b.push(b'.');
            } else {
                put_kputd(b, r.qual_f() as f64);
            }
        }
        "FILTER" => {
            if r.flt.is_empty() {
                b.push(b'.');
            } else {
                for (k, &f) in r.flt.iter().enumerate() {
                    if k > 0 {
                        b.push(b';');
                    }
                    b.extend_from_slice(&h.ids[f as usize]);
                }
            }
        }
        "TYPE" => {
            let t = variant_types(r);
            if t == 0 {
                b.extend_from_slice(b"REF");
            } else {
                let mut names: Vec<&str> = Vec::new();
                for (m, n) in [(VAR_SNP, "SNP"), (VAR_MNP, "MNP"), (VAR_INDEL, "INDEL"), (VAR_OTHER, "OTHER"), (VAR_BND, "BND"), (VAR_OVERLAP, "OVERLAP")] {
                    if t & m != 0 {
                        names.push(n);
                    }
                }
                b.extend_from_slice(names.join(",").as_bytes());
            }
        }
        "SAMPLE" => {
            if s >= 0 {
                b.extend_from_slice(&h.samples[s as usize]);
            }
        }
        "INFO" => {
            let mut line = Vec::new();
            let _ = h.format_line(&mut line, r);
            let cols: Vec<&[u8]> = line.splitn(9, |&c| c == b'\t').collect();
            if cols.len() >= 8 {
                let mut c = cols[7];
                while c.last() == Some(&b'\n') {
                    c = &c[..c.len() - 1];
                }
                b.extend_from_slice(c);
            }
        }
        "TAG" => {
            if !e.is_fmt {
                let inf = r.find_info(e.id);
                if type_of(h.id_info(e.id, HL_INFO)) == HT_FLAG {
                    b.push(if inf.is_some() { b'1' } else { b'0' });
                    return Ok(());
                }
                let Some(inf) = inf else {
                    b.push(b'.');
                    return Ok(());
                };
                if e.idx >= 0 {
                    if (e.idx as usize) < inf.len {
                        fmt_array(b, 1, inf.typ, &inf.data[e.idx as usize * size_of(inf.typ)..]);
                    } else {
                        b.push(b'.');
                    }
                    return Ok(());
                }
                fmt_array(b, inf.len, inf.typ, &inf.data);
                return Ok(());
            }
            let f = r.find_fmt(e.id);
            let (Some(f), true) = (f, s >= 0) else {
                b.push(b'.');
                return Ok(());
            };
            if e.tag == b"GT" {
                format_gt(b, None, f, s as usize);
                return Ok(());
            }
            let sz = f.size();
            let d = &f.data[s as usize * sz..(s as usize + 1) * sz];
            if e.idx >= 0 {
                if (e.idx as usize) < f.n {
                    fmt_array(b, 1, f.typ, &d[e.idx as usize * size_of(f.typ)..]);
                } else {
                    b.push(b'.');
                }
                return Ok(());
            }
            fmt_array(b, f.n, f.typ, d);
        }
        _ => {}
    }
    Ok(())
}

fn format_query(b: &mut Vec<u8>, h: &Header, r: &mut Record, elems: &[Elem], imap: &[usize], spass: Option<&[bool]>) -> Result<(), QErr> {
    for e in elems {
        if e.kind == "UNDEF" && !e.is_fmt {
            let mut msg = format!("Error: no such tag defined in the VCF header: INFO/{}", String::from_utf8_lossy(&e.tag));
            let id = h.id(&e.tag);
            if id >= 0 && h.id_info(id, HL_FMT) != INFO_UNDEF {
                let t = String::from_utf8_lossy(&e.tag);
                msg += &format!(". FORMAT fields must be enclosed in square brackets, e.g. \"[ %{}]\"", t);
            }
            return Err(QErr::Undef(msg));
        }
    }
    r.unpack();
    let mut i = 0;
    while i < elems.len() {
        let e = &elems[i];
        if e.kind == "[" {
            let mut j = i + 1;
            while j < elems.len() && elems[j].kind != "]" {
                j += 1;
            }
            for &s in imap {
                if let Some(sp) = spass {
                    if s < sp.len() && !sp[s] {
                        continue;
                    }
                }
                for x in &elems[i + 1..j] {
                    elem_out(b, h, r, x, s as i64)?;
                }
            }
            i = j + 1;
            continue;
        }
        elem_out(b, h, r, e, -1)?;
        i += 1;
    }
    Ok(())
}

pub fn main_query(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'f', "format", true),
        o(b'H', "print-header", false),
        o(b'l', "list-samples", false),
        o(b'i', "include", true),
        o(b'e', "exclude", true),
        o(b'r', "regions", true),
        o(b'R', "regions-file", true),
        o(b't', "targets", true),
        o(b'T', "targets-file", true),
        o(0, "regions-overlap", true),
        o(0, "targets-overlap", true),
        o(b's', "samples", true),
        o(b'S', "samples-file", true),
        o(b'o', "output", true),
        o(b'u', "allow-undef-tags", false),
        o(0, "verbosity", true),
        o(b'h', "help", false),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return super::usage::fail(&e, super::usage::QUERY, 1),
    };
    let (mut format, mut incl, mut excl, mut regions, mut targets, mut samples, mut out) =
        (String::new(), String::new(), String::new(), String::new(), String::new(), String::new(), String::new());
    let (mut header, mut list, mut reg_file, mut tgt_file, mut smpl_file) = (false, false, false, false, false);
    let (mut reg_ov, mut tgt_ov) = (1, 0);
    for (n, a) in ps {
        match n.as_str() {
            "f" => format = a,
            "H" => header = true,
            "l" => list = true,
            "i" => incl = a,
            "e" => excl = a,
            "r" => (regions, reg_file) = (a, false),
            "R" => (regions, reg_file) = (a, true),
            "t" => (targets, tgt_file) = (a, false),
            "T" => (targets, tgt_file) = (a, true),
            "regions-overlap" | "targets-overlap" => match super::cmd::parse_overlap(&n, &a) {
                Ok(x) if n == "regions-overlap" => reg_ov = x,
                Ok(x) => tgt_ov = x,
                Err(e) => return fail(&e),
            },
            "s" => (samples, smpl_file) = (a, false),
            "S" => (samples, smpl_file) = (a, true),
            "o" => out = a,
            "verbosity" => {
                if let Err(m) = super::cmd::apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            "h" => return super::usage::fail("", super::usage::QUERY, 1),
            _ => {}
        }
    }
    // vcfquery.c checks the format before it opens anything: with no argument at all and the standard input a
    // terminal, the usage
    if !list && format.is_empty() {
        if args.len() == 1 && rest.is_empty() && super::usage::stdin_is_tty() {
            return super::usage::fail("", super::usage::QUERY, 1);
        }
        return fail("Error: Missing the --format option\n");
    }
    let fname = rest.first().cloned().unwrap_or_else(|| "-".into());
    let mut src = match Source::open(&fname, &regions, reg_file, &targets, tgt_file) {
        Ok(s) => s,
        Err(e) => return fail(&format!("{}\n", e)),
    };
    (src.reg_overlap, src.tgt_overlap) = (reg_ov, tgt_ov);
    let dst = match crate::out::open_out(if out.is_empty() { None } else { Some(&out) }) {
        Ok(d) => d,
        Err(e) => return fail(&format!("{}: {}\n", out, e)),
    };
    let mut bw = std::io::BufWriter::with_capacity(1 << 16, dst);
    if list {
        for s in &src.r.header.samples {
            let _ = bw.write_all(s);
            let _ = bw.write_all(b"\n");
        }
        let _ = bw.flush();
        return 0;
    }
    let h = &src.r.header;
    let mut imap: Vec<usize> = (0..h.n_samples()).collect();
    if !samples.is_empty() {
        let plain = samples.trim_start_matches('^');
        let Some(lst) = read_list(plain, smpl_file) else { return fail("Could not read the list\n") };
        imap.clear();
        if samples.starts_with('^') {
            let ex: HashSet<&Vec<u8>> = lst.iter().collect();
            for (i, s) in h.samples.iter().enumerate() {
                if !ex.contains(s) {
                    imap.push(i);
                }
            }
        } else {
            for s in &lst {
                let i = h.sample_index(s);
                if i >= 0 {
                    imap.push(i as usize);
                }
            }
            imap.sort();
        }
    }
    let elems = parse_query_format(h, format.as_bytes());
    let mut filt = None;
    if !incl.is_empty() || !excl.is_empty() {
        let e = if incl.is_empty() { &excl } else { &incl };
        match Filter::new(h, e.as_bytes()) {
            Ok(f) => filt = Some(f),
            Err(e) => {
                let _ = bw.flush();
                return fail(&format!("{}\n", e));
            }
        }
    }
    // convert_max_unpack (BCF_UN_STR to start with, more per element) | filter_max_unpack: what vcf_parse reads.
    let mut mu: u8 = 1;
    for e in &elems {
        mu |= match e.kind {
            "FILTER" => 2,
            "INFO" | "END" | "END0" => 4,
            "TAG" | "UNDEF" => {
                if e.is_fmt {
                    8
                } else {
                    4
                }
            }
            _ => 0,
        };
    }
    if let Some(f) = &filt {
        mu |= f.max_unpack(h);
    }
    if header {
        let _ = bw.write_all(&query_header(h, &elems, &imap));
    }
    src.r.max_unpack = mu;
    let mut rec = Record::default();
    let mut buf = Vec::new();
    while src.next(&mut rec) {
        let h = &src.r.header;
        let mut spass: Option<Vec<bool>> = None;
        if let Some(f) = filt.as_mut() {
            let pass = f.test(h, &mut rec);
            if (!incl.is_empty() && !pass) || (!excl.is_empty() && pass) {
                continue;
            }
            if let Some(sp) = &f.smpl_pass {
                spass = Some(if !excl.is_empty() { sp.iter().map(|v| !v).collect() } else { sp.clone() });
            }
        }
        buf.clear();
        if let Err(QErr::Undef(msg)) = format_query(&mut buf, h, &mut rec, &elems, &imap, spass.as_deref()) {
            let _ = bw.flush();
            eprintln!("{}", msg);
            return 255;
        }
        let _ = bw.write_all(&buf);
    }
    let _ = bw.flush();
    src.finish(false)
}

pub fn main_index(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'c', "csi", false),
        o(b't', "tbi", false),
        o(b'f', "force", false),
        o(b'm', "min-shift", true),
        o(b's', "stats", false),
        o(b'n', "nrecords", false),
        o(b'a', "all", false),
        o(0, "threads", true),
        o(b'v', "verbosity", true),
        o(b'o', "output", true),
        o(0, "output-file", true),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return super::usage::fail(&e, super::usage::INDEX, 1),
    };
    let (mut force, mut tbi) = (false, false);
    let mut min_shift = 14;
    let mut stats = 0;
    let mut out = String::new();
    let mut n_threads = 0i32;
    for (n, a) in ps {
        match n.as_str() {
            "c" => tbi = false,
            "t" => {
                tbi = true;
                min_shift = 0;
            }
            "f" => force = true,
            "m" => match a.parse() {
                Ok(v) => min_shift = v,
                Err(_) => return fail(&format!("Could not parse argument: --min-shift {}\n", a)),
            },
            "s" => stats |= 1,
            "n" => stats |= 2,
            "a" => stats |= 4,
            "o" | "output-file" => out = a,
            "threads" => n_threads = crate::getopt::strtol(a.as_bytes(), 10).0 as i32,
            "v" => {
                if let Err(m) = super::cmd::apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            _ => {}
        }
    }
    if min_shift == 0 {
        tbi = true;
    }
    if stats > 2 && stats & 1 != 0 && stats & 2 != 0 {
        return fail1("[E::main_vcfindex] expected only one of --stats or --nrecords options\n");
    }
    if tbi && min_shift > 0 {
        return fail1("[E::main_vcfindex] min-shift option only expected for CSI indices \n");
    }
    if !(0..=30).contains(&min_shift) {
        return fail1(&format!("[E::main_vcfindex] expected min_shift in range [0,30] ({})\n", min_shift));
    }
    // no file: the standard input, unless it is a terminal
    let fname = match rest.first() {
        Some(f) => f.clone(),
        None if super::usage::stdin_is_tty() => return super::usage::fail("", super::usage::INDEX, 1),
        None => "-".to_string(),
    };
    if stats != 0 {
        return index_stats(&fname, stats);
    }
    let mut idx_fn = out;
    if idx_fn.is_empty() {
        if fname == "-" {
            return fail1("[E::main_vcfindex] must specify an output path for index file when reading VCF/BCF from stdin\n");
        }
        idx_fn = format!("{}{}", fname, if tbi { ".tbi" } else { ".csi" });
    }
    if !force {
        if let (Ok(st), Ok(sf)) = (std::fs::metadata(&idx_fn), std::fs::metadata(&fname)) {
            if let (Ok(ti), Ok(tf)) = (st.modified(), sf.modified()) {
                if tf <= ti {
                    return fail1(&format!(
                        "[E::main_vcfindex] the index file exists. Please use '-f' to overwrite {}\n",
                        idx_fn
                    ));
                }
            }
        }
        // bgzf_open + bgzf_compression: the first bytes only, so that nothing is read (or reported) at the end of
        // the data before the check below.
        let head = crate::hts::open_src(&fname).and_then(|mut s| s.peek(18).map(|h| h.to_vec()));
        let Ok(head) = head else { return fail(&format!("index: failed to open {}\n", fname)) };
        if !(head.len() >= 18 && head[0] == 0x1f && head[1] == 0x8b && head[3] & 4 != 0 && &head[12..16] == b"BC\x02\x00") {
            return fail(&format!("index: the file is not BGZF compressed, cannot index: {}\n", fname));
        }
        if crate::hts::check_eof_path(&fname) != 1 {
            return fail(&format!("index: the input is probably truncated, use -f to index anyway: {}\n", fname));
        }
    }
    match build_index(&fname, min_shift, n_threads) {
        Err(-2) => fail(&format!("index: failed to open \"{}\"\n", fname)),
        Err(-3) => fail(&format!("index: \"{}\" is in a format that cannot be usefully indexed\n", fname)),
        Err(_) => fail(&format!("index: failed to create index for \"{}\"\n", fname)),
        Ok(data) => {
            if write_index_file(&idx_fn, &data).is_err() {
                return fail(&format!("index: failed to create index for \"{}\"\n", fname));
            }
            0
        }
    }
}

fn index_stats(fname: &str, stats: i32) -> i32 {
    let r = match Reader::open(fname) {
        Ok(r) => Some(r),
        Err((r, _)) => {
            if stats & 1 != 0 {
                return fail(&format!("Could not read {}\n", fname));
            }
            r
        }
    };
    // vcf_index_stats: bcf_index_load for a name ending in .bcf, tbx_index_load for one in .vcf.gz (both exact
    // case), else bcf_index_load and, when it fails, tbx_index_load; each finds its index as hts_idx_check_local
    // does and warns when it is older than the file (hts_idx_load3).
    let load = |tbi: bool| {
        let p = crate::index::idx_check_local(fname, if tbi { Some(".tbi") } else { None })?;
        crate::index::idx_stale_check(fname, &p);
        Loaded::load(&p)
    };
    let ext = fname.rfind('.');
    let (l, tbx) = if fname.ends_with(".bcf") {
        (load(false), false)
    } else if fname.ends_with(".vcf.gz") && ext.is_some_and(|e| e > 4) {
        (load(true), true)
    } else {
        match load(false) {
            Some(l) => (Some(l), false),
            None => (load(true), true),
        }
    };
    let Some(l) = l else {
        return fail(&format!("No index file could be found for '{}'. Use 'bcftools index' to create one\n", fname));
    };
    // the header is read only for -s: an index from bcf_index_load names no contigs without it
    if !tbx && stats & 1 == 0 {
        eprintln!("Warning: cannot determine contig names given the .csi index alone");
    }
    let names = l.tbx_names();
    let nseq = names.as_ref().map(|n| n.len()).unwrap_or(l.refs.len());
    let stdout = crate::out::open_out(None).unwrap();
    let mut w = std::io::BufWriter::new(stdout);
    let mut sum = 0u64;
    // vcf_index_stats reads the header only for -s: without it no contig is named from it, nor has a length
    let hdr = if stats & 1 != 0 { r.as_ref().map(|r| &r.header) } else { None };
    for tid in 0..nseq {
        let (recs, _, ok) = l.meta_bin_stats(tid as i32);
        sum += recs;
        if stats & 2 != 0 || (recs == 0 && stats & 4 == 0) {
            continue;
        }
        let name: Vec<u8> = match (&names, hdr) {
            (Some(ns), _) => ns[tid].clone(),
            (None, Some(h)) if tid < h.ctgs.len() => h.ctgs[tid].clone(),
            _ => b"n/a".to_vec(),
        };
        let mut length = b".".to_vec();
        if let Some(h) = hdr {
            for hr in &h.hrecs {
                if hr.typ == HL_CTG as i32 {
                    if let Some(k) = hr.find_key(b"ID") {
                        if hr.vals[k] == name {
                            if let Some(lk) = hr.find_key(b"length") {
                                length = hr.vals[lk].clone();
                            }
                        }
                    }
                }
            }
        }
        let _ = w.write_all(&name);
        let _ = w.write_all(b"\t");
        let _ = w.write_all(&length);
        if ok {
            let _ = writeln!(w, "\t{}", recs);
        } else {
            let _ = w.write_all(b"\t.\n");
        }
    }
    if stats & 2 != 0 {
        let _ = writeln!(w, "{}", sum);
    }
    let _ = w.flush();
    0
}


/// vcfsort.c's key: the alleles as htslib's d.allele strings (an empty allele is ""), joined by tabs.
fn sort_key(r: &Record) -> Vec<u8> {
    let mut k = Vec::new();
    for i in 0..r.n_allele {
        if i > 0 {
            k.push(b'\t');
        }
        if r.al_len[i] > 0 {
            k.extend_from_slice(&r.alleles[i]);
        }
    }
    k
}

pub fn main_sort(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'm', "max-mem", true),
        o(b'o', "output", true),
        o(b'O', "output-type", true),
        o(b'T', "temp-dir", true),
        o(0, "write-index", true),
        o(0, "threads", true),
        o(b'v', "verbosity", true),
        o(b'W', "", false),
        o(b'h', "help", false),
        o(b'?', "", false),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return super::usage::fail(&e, super::usage::SORT, 1),
    };
    let (mut out, mut otype) = (String::new(), String::new());
    for (n, a) in ps {
        match n.as_str() {
            "o" => out = a,
            "O" => otype = a,
            "v" => {
                if let Err(m) = super::cmd::apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            "h" | "?" => return super::usage::fail("", super::usage::SORT, 1),
            _ => {}
        }
    }
    if rest.is_empty() && super::usage::stdin_is_tty() {
        return super::usage::fail("", super::usage::SORT, 1);
    }
    let fname = rest.first().cloned().unwrap_or_else(|| "-".into());
    let mut r = match Reader::open(&fname) {
        Ok(r) => r,
        Err(_) => return fail(&format!("Could not read: {}\n", fname)),
    };
    let mut recs: Vec<Record> = Vec::new();
    loop {
        let mut rec = Record::default();
        match r.read(&mut rec) {
            Err(()) => return fail("Error encountered while parsing the input\n"),
            Ok(false) => break,
            Ok(true) => {}
        }
        if rec.is_64bit {
            // buf_push's assertion: htslib marks the record (unpacked |= BCF_IS_64BIT), so it no longer equals
            // BCF_UN_STR, and bcftools sort aborts.
            eprintln!(
                "Assertion failed: (rec->unpacked==BCF_UN_STR && !rec->d.flt && !rec->d.info && !rec->d.fmt && !rec->d.var), function buf_push, file vcfsort.c, line 477."
            );
            std::process::abort();
        }
        if rec.errcode != 0 {
            return fail(&format!(
                "Error encountered while parsing the input at {}:{}\n",
                String::from_utf8_lossy(r.header.ctg_name(rec.rid)),
                rec.pos + 1
            ));
        }
        // vcfsort.c packs the record (pack_bcf_data): its errcode does not travel with it.
        let mut c = rec.clone_packed();
        c.errcode = 0;
        c.unpack();
        recs.push(c);
    }
    // cmp_packed_bcf_pos_ref_alt_stable: rid, pos, then strcmp of the tab-joined alleles, then input order.
    let keys: Vec<Vec<u8>> = recs.iter().map(sort_key).collect();
    let mut order: Vec<usize> = (0..recs.len()).collect();
    order.sort_by(|&i, &j| {
        let (a, b) = (&recs[i], &recs[j]);
        a.rid.cmp(&b.rid).then(a.pos.cmp(&b.pos)).then_with(|| keys[i].cmp(&keys[j]))
    });
    let mut recs: Vec<Record> = {
        let mut slots: Vec<Option<Record>> = recs.into_iter().map(Some).collect();
        order.iter().map(|&i| slots[i].take().unwrap()).collect()
    };
    let (mode, level) = match out_mode(&otype, &out) {
        Ok(x) => x,
        Err(e) => return fail(&e),
    };
    let mut w = match Writer::create(&out, mode, level) {
        Ok(w) => w,
        Err(e) => return fail(&format!("{}: {}\n", out, e)),
    };
    let _ = w.write_header(&r.header);
    for rec in recs.iter_mut() {
        if w.write(&r.header, rec).is_err() {
            std::mem::forget(w);
            return 1;
        }
    }
    if w.close().is_err() {
        return 1;
    }
    0
}

/// bcf_translate for headers with the same lines (ids may differ).
fn translate(src: &Header, dst: &Header, r: &mut Record) {
    if src.ids == dst.ids && src.ctgs == dst.ctgs {
        return;
    }
    r.rid = dst.rid(src.ctg_name(r.rid));
    for f in r.flt.iter_mut() {
        *f = dst.id(&src.ids[*f as usize]);
    }
    for f in r.info.iter_mut() {
        f.key = dst.id(&src.ids[f.key as usize]);
    }
    for f in r.fmt.iter_mut() {
        f.id = dst.id(&src.ids[f.id as usize]);
    }
    r.repack();
}

pub fn main_concat(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'a', "allow-overlaps", false),
        o(b'D', "remove-duplicates", false),
        o(b'd', "rm-dups", true),
        o(b'f', "file-list", true),
        o(b'n', "naive", false),
        o(0, "naive-force", false),
        o(b'o', "output", true),
        o(b'O', "output-type", true),
        o(0, "no-version", false),
        o(0, "threads", true),
        o(b'v', "verbose", true),
        o(b'v', "verbosity", true),
        o(b'h', "", true),
        o(b'?', "", false),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return super::usage::fail(&e, super::usage::CONCAT, 1),
    };
    let (mut out, mut otype, mut flist) = (String::new(), String::new(), String::new());
    let (mut naive, mut no_version, mut trust, mut overlaps) = (false, false, false, false);
    // --naive's view of -O: whether one was given, and the type it last named (FT_VCF by default).
    let (mut explicit, mut naive_type) = (false, 'v');
    let mut verbose = true;
    let (mut remove_dups, mut n_threads) = (None::<String>, 0i32);
    for (n, a) in ps {
        match n.as_str() {
            "o" => out = a,
            "O" => {
                match parse_otype(&a) {
                    Ok((Some(c), _)) => naive_type = c,
                    Ok(_) => {}
                    Err(e) => return fail(&e),
                }
                explicit = true;
                otype = a
            }
            "f" => flist = a,
            "n" => naive = true,
            "naive-force" => (naive, trust) = (true, true),
            "a" => overlaps = true,
            "no-version" => no_version = true,
            "d" => remove_dups = Some(a),
            "D" => remove_dups = Some("exact".into()),
            "threads" => n_threads = crate::getopt::strtol(a.as_bytes(), 0).0 as i32,
            // args->verbose (strtol base 0): 0 or 1 only; 1 prints the progress lines (concat_files).
            "v" => {
                let (v, k) = crate::getopt::strtol(a.as_bytes(), 0);
                if (k == 0 && !a.is_empty()) || (k != 0 && k != a.len()) || !(0..=1).contains(&v) {
                    return fail("Error: currently only --verbose 0 or --verbose 1 is supported\n");
                }
                verbose = v != 0;
            }
            "h" | "?" => return super::usage::fail("", super::usage::CONCAT, 1),
            _ => {}
        }
    }
    let mut files: Vec<String> = rest;
    if !flist.is_empty() {
        let Some(l) = read_list(&flist, true) else { return fail(&format!("Could not read the file: {}\n", flist)) };
        files = l.into_iter().map(|x| String::from_utf8_lossy(&x).into_owned()).collect();
    }
    if files.is_empty() {
        return super::usage::fail("", super::usage::CONCAT, 1);
    }
    if remove_dups.is_some() && !overlaps {
        return fail("The -D option is supported only with -a\n");
    }
    if naive {
        if overlaps {
            return fail("The option --naive cannot be combined with --allow-overlaps\n");
        }
        let ot = explicit.then_some((naive_type == 'v' || naive_type == 'z', naive_type == 'z' || naive_type == 'b'));
        return concat_naive(&files, &out, trust, ot, verbose);
    }
    let o = ConcatOpts { out, otype, no_version, verbose, allow_overlaps: overlaps, remove_dups, n_threads };
    concat_files(args, &files, &o)
}

/// hts_open + bcf_hdr_read for concat, with htslib's messages; Err is the start of concat's own.
fn concat_open(f: &str) -> Result<Reader, &'static str> {
    match Reader::open(f) {
        Ok(r) => Ok(r),
        Err((None, OpenErr::Io(e))) => {
            crate::hts::perror(&format!("[E::hts_open_format] Failed to open file \"{f}\" "), e.raw_os_error().unwrap_or(0));
            Err("Failed to open: ")
        }
        Err((None, _)) => Err("Failed to open: "),
        Err((Some(r), OpenErr::Format | OpenErr::Empty)) if !r.detected => {
            warn("[E::bcf_hdr_read] Input is not detected as bcf or vcf format");
            Err("Failed to parse header: ")
        }
        Err((Some(_), _)) => Err("Failed to parse header: "),
    }
}

struct ConcatOpts {
    out: String,
    otype: String,
    no_version: bool,
    verbose: bool,
    allow_overlaps: bool,
    remove_dups: Option<String>,
    n_threads: i32,
}

/// vcfconcat.c init_data and concat() without --naive. The headers are read first ("Checking the headers ..."):
/// merged (bcf_hdr_merge), with the same samples in each. Each file is then copied as it is, its lines verbatim when
/// VCF goes to VCF, else as records translated to the merged header, and a chromosome met again after another one
/// stops it (error(), so what htslib still buffered of the output is lost). A read error ends a file quietly, as
/// hts_getline/bcf_read loops do. --verbose 1 (the default) names each file with the time it took.
fn concat_files(args: &[String], files: &[String], o: &ConcatOpts) -> i32 {
    if o.verbose {
        eprintln!("Checking the headers and starting positions of {} files", files.len());
    }
    let mut oh: Option<Header> = None;
    for f in files {
        let r = match concat_open(f) {
            Ok(r) => r,
            Err(m) => return fail(&format!("{m}{}\n", f)),
        };
        match oh.as_mut() {
            None => oh = Some(Header::parse(&r.header.format(false)).unwrap_or_else(|| r.header.dup())),
            Some(h) => h.merge(&r.header),
        }
        let h = oh.as_ref().unwrap();
        if r.header.n_samples() != h.n_samples() {
            return fail(&format!(
                "Different number of samples in {}. Perhaps \"bcftools merge\" is what you are looking for?\n",
                f
            ));
        }
        if r.header.samples != h.samples {
            return fail(&format!(
                "Different sample names in {}. Perhaps \"bcftools merge\" is what you are looking for?\n",
                f
            ));
        }
    }
    let mut h = oh.unwrap();
    if !o.no_version {
        append_version(&mut h, args, "concat");
    }
    let (mode, level) = match out_mode(&o.otype, &o.out) {
        Ok(x) => x,
        Err(e) => return fail(&e),
    };
    let mut w = match Writer::create(&o.out, mode, level) {
        Ok(w) => w,
        Err(e) => return fail(&format!("{}: {}\n", o.out, e)),
    };
    let _ = w.write_header(&h);
    if o.allow_overlaps {
        if let Some(d) = &o.remove_dups
            && !matches!(d.as_str(), "snps" | "indels" | "both" | "any" | "all" | "none" | "exact")
        {
            w.abandon();
            return fail(&format!("The -D string \"{}\" not recognised.\n", d));
        }
        // bcf_sr_add_reader with require_index.
        for f in files {
            let why = match Reader::open_sr(f) {
                Err(_) => "unknown file type",
                Ok(r) if r.comp != Comp::Bgzf => "not compressed with bgzip",
                Ok(r) if find_index(f, r.is_bcf).is_none() => "could not load index",
                Ok(_) => continue,
            };
            w.abandon();
            return fail(&format!("Failed to open {}: {}\n", f, why));
        }
        w.abandon();
        return fail("concat: --allow-overlaps (-a) is not supported by this port\n");
    }
    let mut seen = vec![false; h.n_ctg()];
    let mut prev_chr = -1i32;
    let mut rec = Record::default();
    for f in files {
        let t0 = std::time::Instant::now();
        if o.verbose {
            eprint!("Concatenating {}", f);
        }
        let mut r = match concat_open(f) {
            Ok(r) => r,
            Err(m) => {
                w.abandon();
                return fail(&format!("\n{m}{}\n", f));
            }
        };
        r.set_threads(o.n_threads);
        if !r.is_bcf && matches!(mode, 'v' | 'z') {
            // VCF to VCF: each line as it is (hts_getline), checked by its CHROM and POS only.
            while let Ok(Some(line)) = r.read_raw_line() {
                let tab = line.iter().position(|&c| c == b'\t').unwrap_or(line.len());
                let name = &line[..tab];
                let chr = h.rid(name);
                if chr < 0 {
                    w.abandon();
                    return fail(&format!(
                        "\nThe sequence \"{}\" not defined in the header: {}\n(Quick workaround: index the file.)\n",
                        String::from_utf8_lossy(name),
                        f
                    ));
                }
                if prev_chr != chr && seen[chr as usize] {
                    w.abandon();
                    return fail(&format!(
                        "\nThe chromosome block {} is not contiguous, consider running with -a.\n",
                        String::from_utf8_lossy(name)
                    ));
                }
                let (pos, used) = crate::getopt::strtol(line.get(tab + 1..).unwrap_or(&[]), 10);
                if used == 0 {
                    w.abandon();
                    return fail(&format!("Could not parse line: {}\n", String::from_utf8_lossy(&line)));
                }
                // The C means to check the order here, but never sets prev_pos, which stays -1, and its pos is an int:
                // what stops is a position below zero, as one past 2^31 becomes.
                if ((pos as i32).wrapping_sub(1)) < -1 {
                    w.abandon();
                    return fail(&format!(
                        "\nThe chromosome block {} is not sorted, consider running with -a.\n",
                        String::from_utf8_lossy(name)
                    ));
                }
                seen[chr as usize] = true;
                prev_chr = chr;
                let mut l = line;
                l.push(b'\n');
                if w.write_raw(&l).is_err() {
                    w.abandon();
                    return fail(&format!("\nFailed to write {} bytes\n", l.len() - 1));
                }
            }
        } else {
            while let Ok(true) = r.read(&mut rec) {
                rec.unpack();
                translate(&r.header, &h, &mut rec);
                if rec.rid >= 0 && (rec.rid as usize) < seen.len() {
                    if prev_chr != rec.rid && seen[rec.rid as usize] {
                        w.abandon();
                        return fail(&format!(
                            "\nThe chromosome block {} is not contiguous, consider running with -a.\n",
                            String::from_utf8_lossy(h.ctg_name(rec.rid))
                        ));
                    }
                    if rec.pos < -1 {
                        // as above, with the record's 64-bit position
                        w.abandon();
                        return fail(&format!(
                            "\nThe chromosome block {} is not sorted, consider running with -a.\n",
                            String::from_utf8_lossy(h.ctg_name(rec.rid))
                        ));
                    }
                    seen[rec.rid as usize] = true;
                }
                prev_chr = rec.rid;
                if w.write(&h, &mut rec).is_err() {
                    w.abandon();
                    return fail("\nFailed to write\n");
                }
            }
        }
        if o.verbose {
            eprintln!("\t{:.6} seconds", t0.elapsed().as_secs_f64());
        }
    }
    if w.close().is_err() {
        return 1;
    }
    0
}

/// hts_open's message for a file it cannot open, as htslib prints it.
fn hts_open_error(fname: &str, e: &std::io::Error) {
    let m = e.to_string();
    let m = match m.find(" (os error ") {
        Some(i) => m[..i].to_string(),
        None => m,
    };
    warn(&format!("[E::hts_open_format] Failed to open file \"{}\" : {}", fname, m));
}

/// _check_hrecs (vcfconcat.c): each FILTER/INFO/FORMAT/contig line of hdr0 must be in hdr at the same IDX.
fn naive_check_hrecs(hdr0: &Header, hdr: &Header, fname0: &str, fname: &str) -> Result<(), String> {
    for hrec0 in &hdr0.hrecs {
        let hl = hrec0.typ as usize;
        if hrec0.typ < 0 || !matches!(hl, HL_FLT | HL_INFO | HL_FMT | HL_CTG) {
            continue;
        }
        let Some(itag) = hrec0.find_key(b"ID") else { continue };
        let id = &hrec0.vals[itag];
        let typ = match hl {
            HL_FLT => "FILTER",
            HL_INFO => "INFO",
            HL_FMT => "FORMAT",
            _ => "contig",
        };
        let ids = String::from_utf8_lossy(id);
        let Some(hrec) = hdr.get_hrec_by_id(hl, id) else {
            return Err(format!("Cannot use --naive, incompatible headers, the tag {}/{} not present in {}\n", typ, ids, fname));
        };
        let (Some(idx0), Some(idx)) = (hrec0.find_key(b"IDX"), hrec.find_key(b"IDX")) else {
            return Err(format!("fixme: unexpected IDX<0 for {}/{} in {} or {}\n", typ, ids, fname0, fname));
        };
        if hrec0.vals[idx0] != hrec.vals[idx] {
            return Err(format!(
                "Cannot use --naive, use --naive-force instead: different order the tag {}/{} in {} vs {}\n",
                typ, ids, fname0, fname
            ));
        }
    }
    Ok(())
}

/// naive_concat_check_headers (vcfconcat.c): the same samples in the same order, every file BGZF-compressed, and the
/// FILTER/INFO/FORMAT/contig lines at the same dictionary index both ways, so the records need no translation.
fn naive_check_headers(files: &[String]) -> Result<(), String> {
    eprint!("Checking the headers of {} files.\n", files.len());
    let mut hdr0: Option<Header> = None;
    for fname in files {
        let r = match Reader::open(fname) {
            Ok(r) => r,
            Err((None, OpenErr::Io(e))) => {
                hts_open_error(fname, &e);
                return Err(format!("Failed to open: {}\n", fname));
            }
            Err((_, OpenErr::Empty)) | Err((_, OpenErr::Format)) => {
                warn("[E::bcf_hdr_read] Input is not detected as bcf or vcf format");
                return Err(format!("Failed to parse header: {}\n", fname));
            }
            Err(_) => return Err(format!("Failed to parse header: {}\n", fname)),
        };
        let Some(h0) = &hdr0 else {
            hdr0 = Some(r.header);
            continue;
        };
        let hdr = &r.header;
        if h0.n_samples() != hdr.n_samples() {
            return Err(format!(
                "Cannot concatenate, different number of samples: {} vs {} in {} vs {}\n",
                h0.n_samples(),
                hdr.n_samples(),
                files[0],
                fname
            ));
        }
        if h0.samples != hdr.samples {
            return Err(format!("Cannot concatenate, different samples in {} vs {}\n", files[0], fname));
        }
        if r.comp != Comp::Bgzf {
            return Err("The --naive option works only for compressed BCFs or VCFs, sorry :-/\n".into());
        }
        naive_check_hrecs(h0, hdr, &files[0], fname)?;
        naive_check_hrecs(hdr, h0, fname, &files[0])?;
    }
    eprint!("Done, the headers are compatible.\n");
    Ok(())
}

/// One input read as bgzf_read_block and bgzf_raw_read read it.
struct NaiveIn {
    f: std::io::BufReader<std::fs::File>,
    dec: libdeflater::Decompressor,
}

impl NaiveIn {
    /// The next block whole (None at the end of the file), as bgzf_raw_read takes it: the 18-byte header checked,
    /// then BSIZE+1 bytes. Err is the message (without its file name) of naive_concat's loop.
    fn raw_block(&mut self, buf: &mut Vec<u8>) -> Result<bool, String> {
        buf.clear();
        buf.resize(18, 0);
        let n = read_up_to(&mut self.f, &mut buf[..18]);
        if n == 0 {
            return Ok(false);
        }
        let h = &buf[..];
        let ok = n == 18
            && h[0] == 31
            && h[1] == 139
            && h[2] == 8
            && (h[3] & 4) != 0
            && u16::from_le_bytes([h[10], h[11]]) == 6
            && h[12] == b'B'
            && h[13] == b'C'
            && u16::from_le_bytes([h[14], h[15]]) == 2;
        if !ok {
            return Err("Could not parse the header of a bgzf block".into());
        }
        let nblock = u16::from_le_bytes([h[16], h[17]]) as usize + 1;
        if nblock < 18 {
            return Err(format!("malformed:{}", nblock));
        }
        buf.resize(nblock, 0);
        let k = read_up_to(&mut self.f, &mut buf[18..]);
        if 18 + k != nblock {
            return Err(format!("short:{}", nblock));
        }
        Ok(true)
    }

    /// bgzf_read_block: the next block decompressed (empty at the end of the file); None on an error.
    fn read_block(&mut self, raw: &mut Vec<u8>, out: &mut Vec<u8>) -> Option<()> {
        out.clear();
        if !self.raw_block(raw).ok()? {
            return Some(());
        }
        let n = raw.len();
        if n < 26 {
            return None;
        }
        let isize = u32::from_le_bytes([raw[n - 4], raw[n - 3], raw[n - 2], raw[n - 1]]) as usize;
        if isize > 65536 {
            return None;
        }
        let xlen = u16::from_le_bytes([raw[10], raw[11]]) as usize;
        let start = 12 + xlen;
        if start > n - 8 {
            return None;
        }
        out.resize(isize, 0);
        let k = self.dec.deflate_decompress(&raw[start..n - 8], out).ok()?;
        if k != isize || libdeflater::crc32(out) != u32::from_le_bytes([raw[n - 8], raw[n - 7], raw[n - 6], raw[n - 5]]) {
            return None;
        }
        Some(())
    }
}

fn read_up_to(f: &mut impl std::io::Read, buf: &mut [u8]) -> usize {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(_) => break,
        }
    }
    n
}

/// --naive and --naive-force (naive_concat, vcfconcat.c): after the header check (not with --naive-force), the first
/// file's header and the data each file's header block shares are compressed anew; the rest of every file is copied
/// block by block as it is, without its EOF blocks. `otype` is -O's (VCF, compressed) when one was given.
fn concat_naive(files: &[String], out: &str, trust: bool, otype: Option<(bool, bool)>, verbose: bool) -> i32 {
    if !trust && let Err(e) = naive_check_headers(files) {
        return fail(&e);
    }
    let path = if out.is_empty() || out == "-" { None } else { Some(out) };
    let sink: Box<dyn Write + Send> = match path {
        None => Box::new(crate::out::RawStdout::new()),
        Some(p) => match std::fs::File::create(p) {
            Ok(f) => Box::new(f),
            Err(e) => return fail(&format!("{}: {}\n", out, e)),
        },
    };
    let mut bw = crate::out::BgzfOut::new(Box::new(HFile::new(sink, path)), None, 0);
    // error(): bcftools exits without closing its output, so what hFILE still buffers is lost.
    let die = |bw: crate::out::BgzfOut, m: String| {
        std::mem::forget(bw);
        fail(&m)
    };
    let (mut raw, mut blk) = (Vec::new(), Vec::new());
    let mut file_types = 0;
    for (i, fname) in files.iter().enumerate() {
        let t0 = std::time::Instant::now();
        if verbose {
            eprint!("Concatenating {}", fname);
        }
        let f = match std::fs::File::open(fname) {
            Ok(f) => f,
            Err(e) => {
                hts_open_error(fname, &e);
                return die(bw, format!("\nFailed to open: {}\n", fname));
            }
        };
        let mut inp = NaiveIn { f: std::io::BufReader::with_capacity(1 << 16, f), dec: libdeflater::Decompressor::new() };
        // hts_open's detection: BGZF by the block header, VCF by the decompressed text, anything else is "BCF" here.
        let mut head = [0u8; 18];
        let n = read_up_to(&mut inp.f, &mut head);
        let bgzf = n >= 18 && head[0] == 0x1f && head[1] == 0x8b && head[3] & 4 != 0 && &head[12..16] == b"BC\x02\x00";
        if !bgzf {
            return die(bw, "\nThe --naive option works only for compressed BCFs or VCFs\n".into());
        }
        {
            use std::io::Seek;
            let _ = inp.f.seek(std::io::SeekFrom::Start(0));
        }
        let first = inp.read_block(&mut raw, &mut blk);
        let is_vcf = blk.starts_with(b"##fileformat=VCF");
        file_types |= if is_vcf { 1 } else { 2 };
        if file_types == 3 {
            return die(bw, "\nThe --naive option works only for compressed files of the same type, all BCFs or all VCFs\n".into());
        }
        if let Some((ovcf, ogz)) = otype {
            if ovcf != is_vcf {
                return die(bw, "\nThe --naive option works only for the output of the same type, all BCFs or all VCFs\n".into());
            }
            if !ogz {
                return die(bw, "\nThe --naive option works only for the output of the same compression type\n".into());
            }
        }
        if first.is_none() || blk.is_empty() {
            return die(bw, format!("\nFailed to read {}: Undefined error: 0\n", fname));
        }
        // nskip: where the data start in the current block (blk); blk empties where bgzf resets a block read to its end.
        let mut nskip;
        if !is_vcf {
            // bgzf_read of the magic and length, then of the header text, across blocks.
            let mut hdr: Vec<u8> = Vec::new();
            let mut pos = 0usize;
            let take = |want: usize, inp: &mut NaiveIn, raw: &mut Vec<u8>, blk: &mut Vec<u8>, pos: &mut usize, dst: &mut Vec<u8>| -> bool {
                let mut need = want;
                while need > 0 {
                    if *pos >= blk.len() {
                        if inp.read_block(raw, blk).is_none() || blk.is_empty() {
                            return false;
                        }
                        *pos = 0;
                    }
                    let k = need.min(blk.len() - *pos);
                    dst.extend_from_slice(&blk[*pos..*pos + k]);
                    *pos += k;
                    need -= k;
                }
                true
            };
            if !take(9, &mut inp, &mut raw, &mut blk, &mut pos, &mut hdr) {
                return die(bw, format!("\nFailed to read the BCF header in {}\n", fname));
            }
            if &hdr[..5] != b"BCF\x02\x02" {
                return die(bw, format!("\nInvalid BCF magic string in {}\n", fname));
            }
            let l = u32::from_le_bytes([hdr[5], hdr[6], hdr[7], hdr[8]]) as usize;
            if !take(l, &mut inp, &mut raw, &mut blk, &mut pos, &mut hdr) {
                return die(bw, format!("\nFailed to read the BCF header in {}\n", fname));
            }
            if i == 0 && bw.write_all(&hdr).is_err() {
                return die(bw, format!("\nFailed to write {} bytes to {}\n", 9, out));
            }
            if pos >= blk.len() {
                blk.clear();
                pos = 0;
            }
            nskip = pos;
        } else {
            // print_vcf_gz_header: up to the first line that does not start with '#'.
            let mut tmp: Vec<u8> = Vec::new();
            if blk[0] != b'#' {
                return die(bw, format!("Could not parse the header, expected '#', found '{}'\n", blk[0] as char));
            }
            nskip = 1;
            let mut err = false;
            loop {
                if blk[nskip] == b'\n' {
                    nskip += 1;
                    if nskip >= blk.len() {
                        tmp.extend_from_slice(&blk[..nskip]);
                        if inp.read_block(&mut raw, &mut blk).is_none() {
                            err = true;
                            break;
                        }
                        if blk.is_empty() {
                            break;
                        }
                        nskip = 0;
                    }
                    if blk[nskip] != b'#' {
                        tmp.extend_from_slice(&blk[..nskip]);
                        break;
                    }
                }
                nskip += 1;
                if nskip >= blk.len() {
                    tmp.extend_from_slice(&blk);
                    if inp.read_block(&mut raw, &mut blk).is_none() {
                        err = true;
                        break;
                    }
                    if blk.is_empty() {
                        break;
                    }
                    nskip = 0;
                }
            }
            if err {
                return die(bw, format!("\nError reading {}\n", fname));
            }
            if i == 0 && bw.write_all(&tmp).is_err() {
                return die(bw, format!("Failed to write {} bytes\n", tmp.len()));
            }
        }
        if blk.len() > nskip && bw.write_all(&blk[nskip..]).is_err() {
            return die(bw, "\nError: -1\n".into());
        }
        if bw.flush_block().is_err() {
            return die(bw, "\nError: -1\n".into());
        }
        loop {
            match inp.raw_block(&mut raw) {
                Ok(false) => break,
                Ok(true) => {}
                Err(e) => {
                    let m = if let Some(n) = e.strip_prefix("malformed:") {
                        format!(
                            "\nError: malformed bgzf block in {}: block size {} out of valid range [18,{}]\n",
                            fname, n, 0x10000
                        )
                    } else if let Some(n) = e.strip_prefix("short:") {
                        format!("\nCould not read {} bytes: {}\n", n, fname)
                    } else {
                        format!("\nCould not parse the header of a bgzf block: {}\n", fname)
                    };
                    return die(bw, m);
                }
            }
            if raw.len() == 28 && raw[..] == crate::hts::BGZF_EOF {
                continue;
            }
            if bw.write_raw(&raw).is_err() {
                return die(bw, format!("\nWrite failed, wrote -1 instead of {} bytes.\n", raw.len()));
            }
        }
        if verbose {
            eprint!("\t{:.6} seconds\n", t0.elapsed().as_secs_f64());
        }
    }
    if bw.finish().is_err() {
        return fail(&format!("Error: {}\n", "Input/output error"));
    }
    0
}

pub fn main_filter(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'e', "exclude", true),
        o(b'i', "include", true),
        o(b'S', "set-GTs", true),
        o(b's', "soft-filter", true),
        o(b'm', "mode", true),
        o(b'o', "output", true),
        o(b'O', "output-type", true),
        o(0, "no-version", false),
        o(b'r', "regions", true),
        o(b'R', "regions-file", true),
        o(b't', "targets", true),
        o(b'T', "targets-file", true),
        o(0, "regions-overlap", true),
        o(0, "targets-overlap", true),
        o(0, "threads", true),
        o(b'v', "verbosity", true),
        o(b'h', "", false),
        o(b'?', "", false),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return super::usage::fail(&e, super::usage::FILTER, 1),
    };
    let (mut incl, mut excl, mut set_gt, mut soft, mut mode, mut out, mut otype, mut regions, mut targets) = (
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
    );
    let (mut reg_file, mut tgt_file, mut no_version) = (false, false, false);
    let (mut reg_ov, mut tgt_ov) = (1, 0);
    for (n, a) in ps {
        match n.as_str() {
            "e" => excl = a,
            "i" => incl = a,
            "S" => set_gt = a,
            "s" => soft = a,
            "m" => mode = a,
            "o" => out = a,
            "O" => otype = a,
            "no-version" => no_version = true,
            "r" => (regions, reg_file) = (a, false),
            "R" => (regions, reg_file) = (a, true),
            "t" => (targets, tgt_file) = (a, false),
            "T" => (targets, tgt_file) = (a, true),
            "regions-overlap" | "targets-overlap" => match super::cmd::parse_overlap(&n, &a) {
                Ok(x) if n == "regions-overlap" => reg_ov = x,
                Ok(x) => tgt_ov = x,
                Err(e) => return fail(&e),
            },
            "v" => {
                if let Err(m) = super::cmd::apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            "h" | "?" => return super::usage::fail("", super::usage::FILTER, 1),
            _ => {}
        }
    }
    if rest.is_empty() && super::usage::stdin_is_tty() {
        return super::usage::fail("", super::usage::FILTER, 1);
    }
    let fname = rest.first().cloned().unwrap_or_else(|| "-".into());
    let mut src = match Source::open(&fname, &regions, reg_file, &targets, tgt_file) {
        Ok(s) => s,
        Err(e) => return fail(&format!("{}\n", e)),
    };
    (src.reg_overlap, src.tgt_overlap) = (reg_ov, tgt_ov);
    let expr = if incl.is_empty() { excl.clone() } else { incl.clone() };
    let mut filt = None;
    if !expr.is_empty() {
        match Filter::new(&src.r.header, expr.as_bytes()) {
            Ok(f) => filt = Some(f),
            Err(e) => return fail(&format!("{}\n", e)),
        }
    }
    let mut fail_id = -1;
    if !soft.is_empty() && filt.is_some() {
        let h = &mut src.r.header;
        let mut name = soft.clone();
        if name == "+" {
            let mut i = 1;
            loop {
                name = format!("Filter{}", i);
                let id = h.id(name.as_bytes());
                if id < 0 || h.id_hrec(id, HL_FLT).is_none() {
                    break;
                }
                i += 1;
            }
        }
        let id = h.id(name.as_bytes());
        if id < 0 || h.id_hrec(id, HL_FLT).is_none() {
            let line = format!(
                "##FILTER=<ID={},Description=\"Set if {}: {}\">",
                name,
                if !excl.is_empty() { "true" } else { "not true" },
                expr
            );
            h.append(line.as_bytes());
        }
        fail_id = h.id(name.as_bytes());
    }
    if !no_version {
        append_version(&mut src.r.header, args, "filter");
    }
    let (md, level) = match out_mode(&otype, &out) {
        Ok(x) => x,
        Err(e) => return fail(&e),
    };
    let mut w = match Writer::create(&out, md, level) {
        Ok(w) => w,
        Err(e) => return fail(&format!("{}: {}\n", out, e)),
    };
    let _ = w.write_header(&src.r.header);
    let mut rec = Record::default();
    while src.next(&mut rec) {
        let h = &src.r.header;
        let mut pass = true;
        let mut spass: Option<Vec<bool>> = None;
        if let Some(f) = filt.as_mut() {
            pass = f.test(h, &mut rec);
            spass = f.smpl_pass.clone();
            if !excl.is_empty() {
                pass = !pass;
            }
        }
        if !soft.is_empty() || !set_gt.is_empty() || pass {
            rec.unpack();
            if pass {
                if rec.flt.is_empty() {
                    rec.flt = vec![0];
                    rec.repack();
                }
            } else if !soft.is_empty() {
                if mode == "+" {
                    if !rec.flt.contains(&fail_id) {
                        let mut nf: Vec<i32> = rec.flt.iter().copied().filter(|&f| f != 0).collect();
                        nf.push(fail_id);
                        rec.flt = nf;
                    }
                } else {
                    rec.flt = vec![fail_id];
                }
                rec.repack();
            }
            if !set_gt.is_empty() {
                set_genotypes(h, &mut rec, pass, spass.as_deref(), !excl.is_empty(), &set_gt);
            }
            if w.write(h, &mut rec).is_err() {
                // error() exits before the output is closed
                std::mem::forget(w);
                eprintln!("[main_vcffilter] Error: cannot write to {}", if out.is_empty() { "-" } else { &out });
                return 255;
            }
        }
    }
    if src.err {
        // error() exits before the output is closed: what htslib still had buffered never reaches it.
        w.abandon();
        return src.finish(false);
    }
    if w.close().is_err() {
        return 255;
    }
    src.finish(false)
}

/// vcffilter.c set_genotypes.
fn set_genotypes(h: &Header, r: &mut Record, pass_site: bool, spass: Option<&[bool]>, exclude: bool, mode: &str) {
    if h.n_samples() == 0 {
        return;
    }
    if let Some(sp) = spass {
        let np = sp.iter().filter(|&&p| p).count();
        if np == h.n_samples() && !exclude {
            return;
        }
        if np == 0 && exclude {
            return;
        }
    } else if pass_site {
        return;
    }
    r.unpack();
    let gt_id = h.id(b"GT");
    let Some(gi) = r.fmt.iter().position(|f| f.id == gt_id) else { return };
    let an_id = h.id(b"AN");
    let ac_id = h.id(b"AC");
    let mut an = 0i64;
    let mut has_an = false;
    if let Some(f) = r.info.iter().find(|f| f.key == an_id) {
        if f.len == 1 && f.typ != BT_FLOAT && f.typ != BT_CHAR {
            an = get_int(f.typ, &f.data, 0);
            has_an = an != INT32_MISSING as i64;
        }
    }
    let mut ac: Vec<i64> = Vec::new();
    let mut has_ac = false;
    if let Some(acf) = r.info.iter().find(|f| f.key == ac_id) {
        if acf.typ != BT_FLOAT && acf.typ != BT_CHAR && acf.len == r.n_allele - 1 {
            has_ac = true;
            ac = (0..acf.len).map(|k| get_int(acf.typ, &acf.data, k)).collect();
        }
    }
    let gt = &r.fmt[gi];
    let mut vals: Vec<i32> = (0..r.n_sample * gt.n)
        .map(|k| {
            let v = get_int(gt.typ, &gt.data, k) as i32;
            if gt.typ == BT_INT8 && v == INT32_MISSING { -128 } else { v }
        })
        .collect();
    let gn = gt.n;
    for s in 0..r.n_sample {
        if let Some(sp) = spass {
            let mut p = sp[s];
            if exclude {
                p = !p;
            }
            if p {
                continue;
            }
        }
        for j in 0..gn {
            let v = vals[s * gn + j];
            if v == INT32_VEC_END {
                break;
            }
            if mode == "." {
                if v >> 1 != 0 {
                    let ial = (v >> 1) - 1;
                    if has_ac && ial > 0 && (ial as usize) < r.n_allele {
                        ac[ial as usize - 1] -= 1;
                    }
                    an -= 1;
                }
                vals[s * gn + j] = 0;
            } else {
                let ial = (v >> 1) - 1;
                if v >> 1 == 0 {
                    an += 1;
                } else if has_ac && ial > 0 && (ial as usize) < r.n_allele {
                    ac[ial as usize - 1] -= 1;
                }
                vals[s * gn + j] = 2;
            }
        }
    }
    let (d, t) = enc_ints(&vals);
    r.fmt[gi].data = d;
    r.fmt[gi].typ = t;
    if has_an {
        let (d, t) = enc_ints(&[an as i32]);
        if let Some(f) = r.info.iter_mut().find(|f| f.key == an_id) {
            f.data = d;
            f.typ = t;
            f.len = 1;
        }
    }
    if has_ac {
        let a: Vec<i32> = ac.iter().map(|&v| v as i32).collect();
        let (d, t) = enc_ints(&a);
        if let Some(f) = r.info.iter_mut().find(|f| f.key == ac_id) {
            f.data = d;
            f.typ = t;
            f.len = a.len();
        }
    }
    r.repack();
}
