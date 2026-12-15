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
        o(b's', "samples", true),
        o(b'S', "samples-file", true),
        o(b'o', "output", true),
        o(b'u', "allow-undef-tags", false),
        o(0, "verbosity", true),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return fail1(&format!("query: {}\n", e)),
    };
    let (mut format, mut incl, mut excl, mut regions, mut targets, mut samples, mut out) =
        (String::new(), String::new(), String::new(), String::new(), String::new(), String::new(), String::new());
    let (mut header, mut list, mut reg_file, mut tgt_file, mut smpl_file) = (false, false, false, false, false);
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
            "s" => (samples, smpl_file) = (a, false),
            "S" => (samples, smpl_file) = (a, true),
            "o" => out = a,
            "verbosity" => {
                if let Err(m) = super::cmd::apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            _ => {}
        }
    }
    let fname = rest.first().cloned().unwrap_or_else(|| "-".into());
    let mut src = match Source::open(&fname, &regions, reg_file, &targets, tgt_file) {
        Ok(s) => s,
        Err(e) => return fail(&format!("{}\n", e)),
    };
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
    if format.is_empty() {
        let _ = bw.flush();
        return fail("Error: Missing the --format option\n");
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
        Err(e) => return fail1(&format!("index: {}\n", e)),
    };
    let (mut force, mut tbi) = (false, false);
    let mut min_shift = 14;
    let mut stats = 0;
    let mut out = String::new();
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
    let Some(fname) = rest.first().cloned() else {
        return fail1("Usage: bcftools index [options] <in.bcf>|<in.vcf.gz>\n");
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
    match build_index(&fname, min_shift) {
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
    let is_bcf = r.as_ref().map(|r| r.is_bcf).unwrap_or(false);
    let low = fname.to_ascii_lowercase();
    let path = if low.ends_with(".bcf") {
        format!("{}.csi", fname)
    } else if low.ends_with(".vcf.gz") {
        let p = format!("{}.tbi", fname);
        if std::fs::metadata(&p).is_ok() { p } else { format!("{}.csi", fname) }
    } else {
        find_index(fname, is_bcf).unwrap_or_default()
    };
    let Some(l) = Loaded::load(&path) else {
        return fail(&format!("No index file could be found for '{}'. Use 'bcftools index' to create one\n", fname));
    };
    let names = l.tbx_names();
    let nseq = names.as_ref().map(|n| n.len()).unwrap_or(l.refs.len());
    let stdout = crate::out::open_out(None).unwrap();
    let mut w = std::io::BufWriter::new(stdout);
    let mut sum = 0u64;
    let hdr = r.as_ref().map(|r| &r.header);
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
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return fail1(&format!("sort: {}\n", e)),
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
            _ => {}
        }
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
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return fail1(&format!("concat: {}\n", e)),
    };
    let (mut out, mut otype, mut flist) = (String::new(), String::new(), String::new());
    let (mut naive, mut no_version) = (false, false);
    for (n, a) in ps {
        match n.as_str() {
            "o" => out = a,
            "O" => otype = a,
            "f" => flist = a,
            "n" | "naive-force" => naive = true,
            "no-version" => no_version = true,
            // args->verbose (strtol base 0): 0 or 1 only. Its progress lines (file names and timings) are not
            // printed by the port either way.
            "v" => {
                let (v, k) = crate::getopt::strtol(a.as_bytes(), 0);
                if (k == 0 && !a.is_empty()) || (k != 0 && k != a.len()) || !(0..=1).contains(&v) {
                    return fail("Error: currently only --verbose 0 or --verbose 1 is supported\n");
                }
            }
            _ => {}
        }
    }
    let mut files: Vec<String> = rest;
    if !flist.is_empty() {
        let Some(l) = read_list(&flist, true) else { return fail(&format!("Could not read the file: {}\n", flist)) };
        files = l.into_iter().map(|x| String::from_utf8_lossy(&x).into_owned()).collect();
    }
    if files.is_empty() {
        return fail1("Usage: bcftools concat [options] <A.vcf.gz> [<B.vcf.gz> [...]]\n");
    }
    if naive {
        return concat_naive(&files, &out);
    }
    let mut h: Option<Header> = None;
    let mut w: Option<Writer> = None;
    for (i, fname) in files.iter().enumerate() {
        let mut r = match Reader::open(fname) {
            Ok(r) => r,
            Err(_) => return fail(&format!("Failed to open {}: unknown file type\n", fname)),
        };
        if i == 0 {
            let mut nh = r.header.dup();
            if !no_version {
                append_version(&mut nh, args, "concat");
            }
            let (mode, level) = match out_mode(&otype, &out) {
        Ok(x) => x,
        Err(e) => return fail(&e),
    };
            let mut nw = match Writer::create(&out, mode, level) {
                Ok(w) => w,
                Err(e) => return fail(&format!("{}: {}\n", out, e)),
            };
            let _ = nw.write_header(&nh);
            h = Some(nh);
            w = Some(nw);
        }
        let hh = h.as_ref().unwrap();
        let ww = w.as_mut().unwrap();
        let mut rec = Record::default();
        loop {
            match r.read(&mut rec) {
                Err(()) => {
                    std::mem::forget(w.take());
                    return fail("Error: VCF parse error\n");
                }
                Ok(false) => break,
                Ok(true) => {}
            }
            rec.unpack();
            translate(&r.header, hh, &mut rec);
            if ww.write(hh, &mut rec).is_err() {
                std::mem::forget(w.take());
                return 1;
            }
        }
    }
    if w.take().unwrap().close().is_err() {
        return 1;
    }
    0
}

/// --naive: the compressed data of each file after the first's header, copied as it is.
fn concat_naive(files: &[String], out: &str) -> i32 {
    let dst = match crate::out::open_out(if out.is_empty() || out == "-" { None } else { Some(out) }) {
        Ok(d) => d,
        Err(e) => return fail(&format!("{}: {}\n", out, e)),
    };
    let mut bw = std::io::BufWriter::with_capacity(1 << 20, dst);
    let mut first_hdr: Option<Vec<u8>> = None;
    for (i, fname) in files.iter().enumerate() {
        let r = match Reader::open(fname) {
            Ok(r) => r,
            Err(_) => return fail(&format!("Failed to open {}\n", fname)),
        };
        if r.comp != Comp::Bgzf {
            return fail(&format!("The file is not BGZF compressed: {}\n", fname));
        }
        let hdr = r.header.format(r.is_bcf);
        let off = r.header_end();
        if off & 0xffff != 0 {
            return fail(&format!(
                "[naive_concat] Error: the header is not terminated at the BGZF block boundary in {}\n",
                fname
            ));
        }
        let Ok(raw) = std::fs::read(fname) else { return fail(&format!("Failed to read {}\n", fname)) };
        let hstart = (off >> 16) as usize;
        match &first_hdr {
            None => {
                let _ = bw.write_all(&raw[..hstart.min(raw.len())]);
                first_hdr = Some(hdr);
            }
            Some(fh) => {
                if *fh != hdr {
                    return fail(&format!("Different headers in {} and {}\n", files[0], fname));
                }
            }
        }
        let _ = i;
        let mut body = &raw[hstart.min(raw.len())..];
        if body.len() >= 28 && body[body.len() - 28..] == crate::hts::BGZF_EOF {
            body = &body[..body.len() - 28];
        }
        let _ = bw.write_all(body);
    }
    let _ = bw.write_all(&crate::hts::BGZF_EOF);
    let _ = bw.flush();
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
        o(0, "threads", true),
        o(b'v', "verbosity", true),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return fail1(&format!("filter: {}\n", e)),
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
            "v" => {
                if let Err(m) = super::cmd::apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            _ => {}
        }
    }
    let fname = rest.first().cloned().unwrap_or_else(|| "-".into());
    let mut src = match Source::open(&fname, &regions, reg_file, &targets, tgt_file) {
        Ok(s) => s,
        Err(e) => return fail(&format!("{}\n", e)),
    };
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
                std::mem::forget(w);
                return 1;
            }
        }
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
