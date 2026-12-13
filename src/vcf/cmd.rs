//! bcftools 1.25 commands (view, query, index, sort, concat, filter): the Rust side of the Go port's
//! cmd/bcftools. This file: dispatch, option parsing, shared pieces, the input source and view.

use super::csi::{find_index, Loaded};
use super::filter::*;
use super::hdr::*;
use super::io::*;
use super::rec::*;
use super::regions::*;
use super::text::fmt_array;
use std::collections::{HashMap, HashSet};


pub fn main(args: Vec<String>) -> i32 {
    if args.is_empty() {
        eprint!("\nProgram: bcftools (Tools for variant calling and manipulating VCFs and BCFs)\nVersion: 1.25 (Rust port)\n\nUsage:   bcftools [--version|--version-only] [--help] <command> <argument>\n\nCommands: view query index sort concat filter\n\n");
        return 1;
    }
    match args[0].as_str() {
        "view" => main_view(&args),
        "query" => super::cmd2::main_query(&args),
        "index" => super::cmd2::main_index(&args),
        "sort" => super::cmd2::main_sort(&args),
        "concat" => super::cmd2::main_concat(&args),
        "filter" => super::cmd2::main_filter(&args),
        "--version" => {
            println!("bcftools 1.25\nUsing htslib 1.25\nCopyright (C) 2026 Genome Research Ltd.");
            0
        }
        c => {
            eprintln!("[main] unrecognized command '{}'", c);
            1
        }
    }
}

/// bcftools' error(): message and exit status 255.
pub fn fail(msg: &str) -> i32 {
    eprint!("{}", msg);
    255
}

/// A message and status 1 (usage errors).
pub fn fail1(msg: &str) -> i32 {
    eprint!("{}", msg);
    1
}

pub struct Opt {
    pub short: u8,
    pub long: &'static str,
    pub has_arg: bool,
}

pub const fn o(short: u8, long: &'static str, has_arg: bool) -> Opt {
    Opt { short, long, has_arg }
}

/// A getopt_long subset: (name, arg) pairs and the remaining arguments.
pub fn getopt(args: &[String], opts: &[Opt]) -> Result<(Vec<(String, String)>, Vec<String>), String> {
    let mut out = Vec::new();
    let mut rest = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        if a == "--" {
            rest.extend_from_slice(&args[i + 1..]);
            break;
        }
        if a.starts_with("--") && a.len() > 2 {
            let (name, val, has) = match a[2..].split_once('=') {
                Some((n, v)) => (n.to_string(), v.to_string(), true),
                None => (a[2..].to_string(), String::new(), false),
            };
            let Some(found) = opts.iter().rev().find(|x| x.long == name) else {
                return Err(format!("unrecognized option '{}'", a));
            };
            let key = if found.short != 0 { (found.short as char).to_string() } else { found.long.to_string() };
            let mut val = val;
            if found.has_arg && !has {
                if i + 1 >= args.len() {
                    return Err(format!("option '{}' requires an argument", a));
                }
                i += 1;
                val = args[i].clone();
            }
            out.push((key, val));
            i += 1;
            continue;
        }
        if a.starts_with('-') && a.len() > 1 {
            let b = a.as_bytes();
            let mut j = 1;
            while j < b.len() {
                let Some(found) = opts.iter().rev().find(|x| x.short == b[j] && x.short != 0) else {
                    return Err(format!("invalid option -- '{}'", b[j] as char));
                };
                if found.has_arg {
                    let mut val = a[j + 1..].to_string();
                    if val.is_empty() {
                        if i + 1 >= args.len() {
                            return Err(format!("option requires an argument -- '{}'", b[j] as char));
                        }
                        i += 1;
                        val = args[i].clone();
                    }
                    out.push(((found.short as char).to_string(), val));
                    break;
                }
                out.push(((found.short as char).to_string(), String::new()));
                j += 1;
            }
            i += 1;
            continue;
        }
        rest.push(a.clone());
        i += 1;
    }
    Ok((out, rest))
}

unsafe extern "C" {
    fn time(t: *mut i64) -> i64;
    fn ctime_r(t: *const i64, buf: *mut u8) -> *mut u8;
}

fn ctime_now() -> String {
    let mut b = [0u8; 64];
    // SAFETY: ctime_r writes at most 26 bytes into the 64-byte buffer.
    unsafe {
        let t = time(std::ptr::null_mut());
        ctime_r(&t, b.as_mut_ptr());
    }
    let n = b.iter().position(|&c| c == 0).unwrap_or(0);
    String::from_utf8_lossy(&b[..n]).trim_end_matches('\n').to_string()
}

/// bcf_hdr_append_version.
pub fn append_version(h: &mut Header, args: &[String], cmd: &str) {
    h.append(format!("##bcftools_{}Version=1.25+htslib-1.25", cmd).as_bytes());
    let line = format!("##bcftools_{}Command={}; Date={}", cmd, args.join(" "), ctime_now());
    h.append(line.as_bytes());
}

/// set_wmode: the -O type (and level) or the type the file name implies.
pub fn out_mode(otype: &str, fname: &str) -> (char, i32) {
    let mut level = -1;
    if !otype.is_empty() {
        let m = otype.chars().next().unwrap();
        if otype.len() > 1 {
            if let Ok(v) = otype[1..].parse() {
                level = v;
            }
        }
        return (m, level);
    }
    let l = fname.to_ascii_lowercase();
    if l.ends_with(".bcf") {
        return ('b', level);
    }
    if l.ends_with(".vcf.gz") || l.ends_with(".vcf.bgz") || l.ends_with(".gz") {
        return ('z', level);
    }
    ('v', level)
}

pub fn read_list(s: &str, is_file: bool) -> Option<Vec<Vec<u8>>> {
    if !is_file {
        return Some(s.split(',').map(|x| x.as_bytes().to_vec()).collect());
    }
    let data = std::fs::read(s).ok()?;
    let mut out = Vec::new();
    for l in data.split(|&c| c == b'\n') {
        let mut l = l;
        while l.last() == Some(&b'\r') {
            l = &l[..l.len() - 1];
        }
        if l.is_empty() {
            continue;
        }
        out.push(l.to_vec());
    }
    Some(out)
}

/// One input with -r/-R (index jumps) or -t/-T (streaming filter).
pub struct Source {
    pub r: Reader,
    regions: Option<Regions>,
    targets: Option<Regions>,
    t_exclude: bool,
    pub err: bool,
    ri: i64,
    in_region: bool,
    idx: Option<(Loaded, Option<Vec<Vec<u8>>>)>,
}

impl Source {
    pub fn open(fname: &str, regions: &str, reg_is_file: bool, targets: &str, tgt_is_file: bool) -> Result<Source, String> {
        let r = match Reader::open(fname) {
            Ok(r) => r,
            Err((_, OpenErr::Empty)) | Err((_, OpenErr::Format)) => {
                return Err(format!("Failed to read from {}: unknown file type", fname));
            }
            Err((_, OpenErr::Io(e))) => {
                let m = match e.kind() {
                    std::io::ErrorKind::NotFound => "No such file or directory".to_string(),
                    _ => e.to_string(),
                };
                return Err(format!("Failed to read from {}: {}", fname, m));
            }
        };
        let mut s = Source { r, regions: None, targets: None, t_exclude: false, err: false, ri: -1, in_region: false, idx: None };
        if s.r.comp == Comp::Bgzf && !s.r.is_bcf {
            if let Some(ip) = find_index(fname, false) {
                if let Some(l) = Loaded::load(&ip) {
                    for n in l.tbx_names().unwrap_or_default() {
                        if s.r.header.rid(&n) < 0 {
                            let mut line = b"##contig=<ID=".to_vec();
                            line.extend_from_slice(&n);
                            line.push(b'>');
                            s.r.header.append(&line);
                        }
                    }
                }
            }
        }
        if !regions.is_empty() {
            if s.r.comp != Comp::Bgzf {
                return Err(format!("Failed to read from {}: not compressed with bgzip", fname));
            }
            let rs = if reg_is_file { read_region_file(regions) } else { parse_region_string(regions.as_bytes()) };
            let Some(rs) = rs else { return Err(format!("Failed to read the regions: {}", regions)) };
            let Some(ip) = find_index(fname, s.r.is_bcf) else {
                return Err(format!("Failed to read from {}: could not load index", fname));
            };
            let Some(l) = Loaded::load(&ip) else {
                return Err(format!("Failed to read from {}: could not load index", fname));
            };
            let names = l.tbx_names();
            s.idx = Some((l, names));
            s.regions = Some(rs);
        }
        if !targets.is_empty() {
            let mut t = targets;
            if let Some(x) = t.strip_prefix('^') {
                s.t_exclude = true;
                t = x;
            }
            let ts = if tgt_is_file { read_region_file(t) } else { parse_region_string(t.as_bytes()) };
            let Some(ts) = ts else { return Err(format!("Failed to read the targets: {}", t)) };
            s.targets = Some(ts);
        }
        Ok(s)
    }

    fn first_offset(&self, name: &[u8]) -> Option<u64> {
        let (l, names) = self.idx.as_ref()?;
        let tid = match names {
            Some(ns) => ns.iter().rposition(|n| n == name).map(|i| i as i32).unwrap_or(-1),
            None => self.r.header.rid(name),
        };
        if tid < 0 {
            return None;
        }
        l.first_offset(tid)
    }

    /// The next record passing regions/targets.
    pub fn next(&mut self, rec: &mut Record) -> bool {
        loop {
            if self.regions.is_some() {
                while !self.in_region {
                    self.ri += 1;
                    let n = self.regions.as_ref().unwrap().names.len() as i64;
                    if self.ri >= n {
                        return false;
                    }
                    let name = self.regions.as_ref().unwrap().names[self.ri as usize].clone();
                    let Some(off) = self.first_offset(&name) else { continue };
                    if self.r.seek(off).is_err() {
                        self.err = true;
                        return false;
                    }
                    self.in_region = true;
                }
                match self.r.read(rec) {
                    Err(()) => {
                        self.err = true;
                        return false;
                    }
                    Ok(ok) => {
                        let rs = self.regions.as_ref().unwrap();
                        let name = &rs.names[self.ri as usize];
                        if !ok || self.r.header.ctg_name(rec.rid) != name.as_slice() {
                            self.in_region = false;
                            continue;
                        }
                        if rec.pos > rs.last_end(name) {
                            self.in_region = false;
                            continue;
                        }
                        let end = (rec.pos + rec.rlen - 1).max(rec.pos);
                        if !rs.overlaps(name, rec.pos, end) {
                            continue;
                        }
                    }
                }
            } else {
                match self.r.read(rec) {
                    Err(()) => {
                        self.err = true;
                        return false;
                    }
                    Ok(false) => return false,
                    Ok(true) => {}
                }
            }
            if let Some(t) = &self.targets {
                let inside = t.overlaps(self.r.header.ctg_name(rec.rid), rec.pos, rec.pos);
                if inside == self.t_exclude {
                    continue;
                }
            }
            return true;
        }
    }

    /// The reader's state at the end as bcftools reports it: view returns the synced reader's errnum
    /// (vcf_parse_error 8, bcf_read_error 9, no_eof 6), the other commands call error() (255).
    pub fn finish(&self, is_view: bool) -> i32 {
        let (code, msg) = if self.err && self.r.read_err {
            (9, "BCF read error")
        } else if self.err {
            (8, "VCF parse error")
        } else if self.r.no_eof {
            (6, "no BGZF EOF marker; file may be truncated")
        } else {
            (0, "")
        };
        if code == 0 {
            return 0;
        }
        eprintln!("Error: {}", msg);
        if is_view { code } else { 255 }
    }
}

/// bcf_subset: keep samples imap (old indexes) in FORMAT data.
pub fn subset_fmt(rec: &mut Record, imap: &[usize]) {
    rec.unpack();
    if imap.is_empty() {
        rec.fmt.clear();
        rec.n_sample = 0;
        rec.repack();
        rec.n_sample = 0;
        return;
    }
    for f in rec.fmt.iter_mut() {
        let sz = f.size();
        let mut d = Vec::with_capacity(sz * imap.len());
        for &j in imap {
            d.extend_from_slice(&f.data[j * sz..(j + 1) * sz]);
        }
        f.data = d;
    }
    rec.n_sample = imap.len();
    rec.repack();
}

#[derive(Default, Clone, Copy)]
struct Vtype {
    mask: i32,
    rf: bool,
}

fn parse_vtypes(s: &str) -> Vtype {
    let mut v = Vtype::default();
    for t in s.split(',') {
        match t {
            "snps" | "snp" => v.mask |= VAR_SNP,
            "mnps" | "mnp" => v.mask |= VAR_MNP,
            "indels" | "indel" => v.mask |= VAR_INDEL,
            "other" => v.mask |= VAR_OTHER,
            "bnd" => v.mask |= VAR_BND,
            "ref" => v.rf = true,
            "overlap" => v.mask |= VAR_OVERLAP,
            _ => {
                eprintln!("[E::{}] unknown type. Accepted types are snps, indels, mnps, ref, bnd, other, overlap", t);
                std::process::exit(1);
            }
        }
    }
    v
}

fn has_vtype(r: &mut Record, v: Vtype) -> bool {
    let t = variant_types(r);
    if v.rf && t == 0 {
        return true;
    }
    v.mask != 0 && t & v.mask != 0
}

pub fn raw_miss(t: u8) -> i64 {
    match t {
        BT_INT8 => -128,
        BT_INT16 => -32768,
        _ => INT32_MISSING as i64,
    }
}

/// An int32 array typed as bcf_enc_vint would (the smallest type).
pub fn enc_ints(a: &[i32]) -> (Vec<u8>, u8) {
    let mut max = i32::MIN;
    let mut min = i32::MAX;
    for &v in a {
        if max < v {
            max = v;
        }
        if min > v && v > i32::MIN + 1 {
            min = v;
        }
    }
    let mut out = Vec::new();
    if max <= 127 && min >= -120 {
        for &v in a {
            out.push(match v {
                INT32_VEC_END => 0x81,
                INT32_MISSING => 0x80,
                _ => v as i8 as u8,
            });
        }
        return (out, BT_INT8);
    }
    if max <= 32767 && min >= -32760 {
        for &v in a {
            let x: i16 = match v {
                INT32_VEC_END => -32767,
                INT32_MISSING => -32768,
                _ => v as i16,
            };
            out.extend_from_slice(&x.to_le_bytes());
        }
        return (out, BT_INT16);
    }
    for &v in a {
        out.extend_from_slice(&v.to_le_bytes());
    }
    (out, BT_INT32)
}

fn is_vec_end(t: u8, d: &[u8]) -> bool {
    match t {
        BT_FLOAT => get_float_bits(d, 0) == FLOAT_VEC_END,
        BT_CHAR => d[0] == 0,
        _ => get_int(t, d, 0) == INT32_VEC_END as i64,
    }
}

fn is_missing_val(t: u8, d: &[u8]) -> bool {
    if t == BT_FLOAT {
        return get_float_bits(d, 0) == FLOAT_MISSING;
    }
    get_int(t, d, 0) == INT32_MISSING as i64
}

fn vec_end_bytes(t: u8) -> &'static [u8] {
    match t {
        BT_INT8 => &[0x81],
        BT_INT16 => &[0x01, 0x80],
        BT_INT32 => &[0x01, 0x00, 0x00, 0x80],
        BT_FLOAT => &[0x02, 0x00, 0x80, 0x7f],
        _ => &[0],
    }
}

pub fn size_of(t: u8) -> usize {
    match t {
        BT_INT16 => 2,
        BT_INT32 | BT_FLOAT => 4,
        BT_INT64 => 8,
        _ => 1,
    }
}

/// bcf_trim_alleles: remove ALT alleles no GT uses.
fn trim_alleles(h: &Header, r: &mut Record) -> Result<(), ()> {
    r.unpack();
    let gt_id = h.id(b"GT");
    let Some(gt) = r.find_fmt(gt_id) else { return Ok(()) };
    let mut ac = vec![0usize; r.n_allele];
    for s in 0..r.n_sample {
        for k in 0..gt.n {
            let mut v = get_int(gt.typ, &gt.data, s * gt.n + k);
            if v == INT32_VEC_END as i64 {
                break;
            }
            if v == INT32_MISSING as i64 {
                v = raw_miss(gt.typ);
            }
            if v >> 1 == 0 {
                continue;
            }
            let a = (v >> 1) - 1;
            if a >= r.n_allele as i64 {
                return Err(());
            }
            if a >= 0 {
                ac[a as usize] += 1;
            }
        }
    }
    let mut rm = vec![false; r.n_allele];
    let mut n = 0;
    for i in 1..r.n_allele {
        if ac[i] == 0 {
            rm[i] = true;
            n += 1;
        }
    }
    if n == 0 {
        return Ok(());
    }
    remove_alleles(h, r, &rm)
}

/// bcf_remove_allele_set for INFO/FORMAT Number=A/R/G and GT.
fn remove_alleles(h: &Header, r: &mut Record, rm: &[bool]) -> Result<(), ()> {
    let n_r = r.n_allele;
    let mut mp = vec![-1i64; n_r];
    let mut al = Vec::new();
    let mut j = 0;
    for i in 0..n_r {
        if rm[i] {
            continue;
        }
        mp[i] = j;
        j += 1;
        al.push(r.alleles[i].clone());
    }
    let n_g = n_r * (n_r + 1) / 2;
    let keep_idx = |vl: u32| -> Vec<usize> {
        let mut k = Vec::new();
        match vl {
            VL_A => {
                for i in 1..n_r {
                    if !rm[i] {
                        k.push(i - 1);
                    }
                }
            }
            VL_R => {
                for i in 0..n_r {
                    if !rm[i] {
                        k.push(i);
                    }
                }
            }
            VL_G => {
                let mut n = 0;
                for a in 0..n_r {
                    for b in 0..=a {
                        if !rm[a] && !rm[b] {
                            k.push(n);
                        }
                        n += 1;
                    }
                }
            }
            _ => {}
        }
        k
    };
    r.alleles = al;
    let mut drop_info = HashSet::new();
    for i in 0..r.info.len() {
        let info = h.id_info(r.info[i].key, HL_INFO);
        let vl = length_of(info);
        if vl != VL_A && vl != VL_R && vl != VL_G {
            continue;
        }
        if type_of(info) == HT_FLAG {
            continue;
        }
        let f = &mut r.info[i];
        if f.typ == BT_CHAR {
            let mut s = Vec::new();
            fmt_array(&mut s, f.len, f.typ, &f.data);
            let parts: Vec<&[u8]> = s.split(|&c| c == b',').collect();
            if parts.len() == 1 && s == b"." {
                continue;
            }
            let mut keep: Vec<&[u8]> = Vec::new();
            for k in keep_idx(vl) {
                if k < parts.len() {
                    keep.push(parts[k]);
                }
            }
            let ns = keep.join(&b","[..]);
            f.typ = BT_CHAR;
            f.len = ns.len();
            f.data = ns;
            if f.len == 0 {
                drop_info.insert(i);
            }
            continue;
        }
        if f.len == 1 {
            let v = get_int(f.typ, &f.data, 0);
            if (f.typ == BT_FLOAT && v as u32 == FLOAT_MISSING) || (f.typ != BT_FLOAT && v == INT32_MISSING as i64) {
                continue;
            }
        }
        let exp = match vl {
            VL_A => n_r - 1,
            VL_R => n_r,
            _ => n_g,
        };
        if f.len != exp {
            return Err(());
        }
        let sh = size_of(f.typ);
        let n = f.data.len() / sh;
        let mut out = Vec::new();
        for k in keep_idx(vl) {
            if k < n {
                out.extend_from_slice(&f.data[k * sh..(k + 1) * sh]);
            }
        }
        f.len = out.len() / sh;
        f.data = out;
        if f.len == 0 {
            drop_info.insert(i);
        }
    }
    let mut i = 0;
    r.info.retain(|_| {
        let keep = !drop_info.contains(&i);
        i += 1;
        keep
    });
    let mut drop_fmt = HashSet::new();
    let n_sample = r.n_sample;
    for i in 0..r.fmt.len() {
        let f = &mut r.fmt[i];
        let info = h.id_info(f.id, HL_FMT);
        if f.n == 0 || f.typ == BT_NULL {
            continue;
        }
        if h.ids.get(f.id as usize).map(|x| x.as_slice()) == Some(b"GT") {
            let mut d = vec![0i32; n_sample * f.n];
            for (k, dv) in d.iter_mut().enumerate() {
                let v = get_int(f.typ, &f.data, k);
                if v == INT32_VEC_END as i64 || v == INT32_MISSING as i64 || v >> 1 == 0 {
                    *dv = v as i32;
                    continue;
                }
                let a = (v >> 1) - 1;
                let na = mp[a as usize];
                *dv = (((na + 1) << 1) | (v & 1)) as i32;
            }
            let (data, t) = enc_ints(&d);
            f.data = data;
            f.typ = t;
            continue;
        }
        let vl = length_of(info);
        if vl != VL_A && vl != VL_R && vl != VL_G {
            continue;
        }
        if type_of(info) == HT_STR {
            let sz = f.size();
            let mut per: Vec<Vec<u8>> = Vec::new();
            let mut w = 0;
            for smp in 0..n_sample {
                let d = &f.data[smp * sz..(smp + 1) * sz];
                let mut st = Vec::new();
                if f.n != 0 {
                    fmt_array(&mut st, f.n, f.typ, d);
                }
                let parts: Vec<&[u8]> = st.split(|&c| c == b',').collect();
                let keep = if vl == VL_G && parts.len() == n_r && n_r != n_g { keep_idx(VL_R) } else { keep_idx(vl) };
                let mut kept: Vec<&[u8]> = Vec::new();
                for k in keep {
                    if k < parts.len() {
                        kept.push(parts[k]);
                    }
                }
                if parts.len() == 1 && parts[0] == b"." {
                    kept = vec![b"."];
                }
                let ns = kept.join(&b","[..]);
                w = w.max(ns.len());
                per.push(ns);
            }
            let mut all = Vec::new();
            for ns in &per {
                all.extend_from_slice(ns);
                all.resize(all.len() + (w - ns.len()), 0);
            }
            f.data = all;
            f.n = w;
            continue;
        }
        if f.n == 1 {
            let sz = f.size();
            let all_miss = (0..n_sample).all(|smp| {
                let d = &f.data[smp * sz..];
                is_missing_val(f.typ, d) || is_vec_end(f.typ, d)
            });
            if all_miss {
                continue;
            }
        }
        if keep_idx(vl).is_empty() {
            drop_fmt.insert(i);
            continue;
        }
        let sz = f.size();
        let el = size_of(f.typ);
        let mut per: Vec<Vec<u8>> = Vec::new();
        let mut new_n = 0;
        for smp in 0..n_sample {
            let d = &f.data[smp * sz..(smp + 1) * sz];
            let mut cnt = 0;
            while cnt < f.n && !is_vec_end(f.typ, &d[cnt * el..]) {
                cnt += 1;
            }
            let keep = if vl == VL_G && cnt == n_r && n_r != n_g {
                keep_idx(VL_R)
            } else if cnt == 1 && is_missing_val(f.typ, d) {
                vec![0]
            } else {
                keep_idx(vl)
            };
            let mut nd = Vec::new();
            for k in keep {
                if k < cnt {
                    nd.extend_from_slice(&d[k * el..(k + 1) * el]);
                }
            }
            new_n = new_n.max(nd.len() / el);
            per.push(nd);
        }
        let mut all = Vec::new();
        for nd in &per {
            all.extend_from_slice(nd);
            for _ in nd.len() / el..new_n {
                all.extend_from_slice(vec_end_bytes(f.typ));
            }
        }
        f.data = all;
        f.n = new_n;
        if f.typ != BT_FLOAT {
            let n = n_sample * new_n;
            let vals: Vec<i32> = (0..n).map(|k| get_int(f.typ, &f.data, k) as i32).collect();
            let (data, t) = enc_ints(&vals);
            f.data = data;
            f.typ = t;
        }
    }
    let mut i = 0;
    r.fmt.retain(|_| {
        let keep = !drop_fmt.contains(&i);
        i += 1;
        keep
    });
    r.repack();
    Ok(())
}

/// bcf_calc_ac: from INFO AC/AN when asked and present, else from GT.
fn calc_acs(h: &Header, r: &mut Record, use_info: bool, use_fmt: bool) -> Vec<i64> {
    r.unpack();
    let mut ac = vec![0i64; r.n_allele];
    if use_info {
        let an_id = h.id(b"AN");
        let ac_id = h.id(b"AC");
        let mut an = -1i64;
        let mut acf: Option<&InfoField> = None;
        if an_id >= 0 && ac_id >= 0 {
            for z in &r.info {
                if z.key == an_id {
                    an = 0;
                    if z.len == 1 {
                        an = get_int(z.typ, &z.data, 0);
                        if z.typ == BT_INT8 && an == INT32_MISSING as i64 {
                            an = -128;
                        }
                    }
                } else if z.key == ac_id {
                    acf = Some(z);
                }
            }
        }
        if let (true, Some(acf)) = (an >= 0, acf) {
            if acf.len != r.n_allele - 1 {
                return ac;
            }
            let mut nac = 0;
            for i in 0..acf.len {
                let v = get_int(acf.typ, &acf.data, i);
                ac[i + 1] = v;
                nac += v;
            }
            if an < nac {
                eprintln!(
                    "[E::bcf_calc_ac] Incorrect AN/AC counts at {}:{}",
                    String::from_utf8_lossy(h.ctg_name(r.rid)),
                    r.pos + 1
                );
                std::process::exit(1);
            }
            ac[0] = an - nac;
            return ac;
        }
    }
    if use_fmt {
        let gt_id = h.id(b"GT");
        if gt_id < 0 {
            return ac;
        }
        let Some(gt) = r.find_fmt(gt_id) else { return ac };
        for s in 0..r.n_sample {
            for k in 0..gt.n {
                let mut v = get_int(gt.typ, &gt.data, s * gt.n + k);
                if v == INT32_VEC_END as i64 {
                    break;
                }
                if v == INT32_MISSING as i64 {
                    v = raw_miss(gt.typ);
                }
                if v >> 1 == 0 {
                    continue;
                }
                if (v as u32) >> 1 > r.n_allele as u32 {
                    eprintln!(
                        "[E::bcf_calc_ac] Incorrect allele (\"{}\") in ? at {}:{}",
                        (v >> 1) - 1,
                        String::from_utf8_lossy(h.ctg_name(r.rid)),
                        r.pos + 1
                    );
                    std::process::exit(1);
                }
                if v >> 1 >= 1 {
                    ac[((v >> 1) - 1) as usize] += 1;
                }
            }
        }
    }
    ac
}

/// bcf_update_info_int32: replace in place, append, or remove (no values).
pub fn update_info_int(h: &Header, r: &mut Record, tag: &[u8], vals: &[i32]) {
    let id = h.id(tag);
    if id < 0 {
        return;
    }
    r.unpack();
    let idx = r.info.iter().rposition(|f| f.key == id);
    if vals.is_empty() {
        if let Some(i) = idx {
            r.info.remove(i);
            r.repack();
        }
        return;
    }
    let (d, t) = enc_ints(vals);
    let f = InfoField { key: id, typ: t, len: vals.len(), data: d };
    match idx {
        Some(i) => r.info[i] = f,
        None => r.info.push(f),
    }
    r.repack();
}

fn subset_header(h: &Header, keep: &[Vec<u8>]) -> (Header, Vec<usize>) {
    let (mut n, _) = h.subset(&[]);
    let mut imap = Vec::new();
    for s in keep {
        n.add_sample(s);
        imap.push(h.sample_index(s) as usize);
    }
    (n, imap)
}

fn main_view(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'O', "output-type", true),
        o(b'o', "output", true),
        o(b'h', "header-only", false),
        o(b'H', "no-header", false),
        o(0, "no-version", false),
        o(b'r', "regions", true),
        o(b'R', "regions-file", true),
        o(b't', "targets", true),
        o(b'T', "targets-file", true),
        o(b's', "samples", true),
        o(b'S', "samples-file", true),
        o(b'G', "drop-genotypes", false),
        o(b'v', "types", true),
        o(b'V', "exclude-types", true),
        o(b'm', "min-alleles", true),
        o(b'M', "max-alleles", true),
        o(b'f', "apply-filters", true),
        o(b'a', "trim-alt-alleles", false),
        o(b'i', "include", true),
        o(b'e', "exclude", true),
        o(0, "threads", true),
        o(b'l', "compression-level", true),
        o(0, "force-samples", false),
        o(b'@', "", true),
        o(0, "regions-overlap", true),
        o(0, "targets-overlap", true),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return fail1(&format!("view: {}\n", e)),
    };
    let (mut otype, mut out, mut regions, mut targets, mut samples) = (String::new(), String::new(), String::new(), String::new(), String::new());
    let (mut types, mut xtypes, mut apply_f, mut incl, mut excl) = (String::new(), String::new(), String::new(), String::new(), String::new());
    let (mut reg_file, mut tgt_file, mut smpl_file, mut header_only, mut no_header, mut no_version, mut drop_gt, mut trim, mut force) =
        (false, false, false, false, false, false, false, false, false);
    let (mut min_al, mut max_al) = (0usize, 0usize);
    for (n, a) in ps {
        match n.as_str() {
            "O" => otype = a,
            "o" => out = a,
            "h" => header_only = true,
            "H" => no_header = true,
            "no-version" => no_version = true,
            "r" => (regions, reg_file) = (a, false),
            "R" => (regions, reg_file) = (a, true),
            "t" => (targets, tgt_file) = (a, false),
            "T" => (targets, tgt_file) = (a, true),
            "s" => (samples, smpl_file) = (a, false),
            "S" => (samples, smpl_file) = (a, true),
            "G" => drop_gt = true,
            "v" => types = a,
            "V" => xtypes = a,
            "m" => min_al = a.parse().unwrap_or(0),
            "M" => max_al = a.parse().unwrap_or(0),
            "f" => apply_f = a,
            "a" => trim = true,
            "i" => incl = a,
            "e" => excl = a,
            "force-samples" => force = true,
            _ => {}
        }
    }
    let fname = rest.first().cloned().unwrap_or_else(|| "-".into());
    let mut src = match Source::open(&fname, &regions, reg_file, &targets, tgt_file) {
        Ok(s) => s,
        Err(e) => return fail(&format!("{}\n", e)),
    };
    let calc_ac = trim || !samples.is_empty();
    if calc_ac {
        src.r.header.append(b"##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">");
        src.r.header.append(b"##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">");
    }
    if !no_version {
        append_version(&mut src.r.header, args, "view");
    }
    let mut filt = None;
    if !incl.is_empty() || !excl.is_empty() {
        let e = if incl.is_empty() { &excl } else { &incl };
        match Filter::new(&src.r.header, e.as_bytes()) {
            Ok(f) => filt = Some(f),
            Err(e) => return fail(&format!("{}\n", e)),
        }
    }
    let mut out_h: Option<Header> = None;
    let mut imap = Vec::new();
    let mut subset = false;
    if !samples.is_empty() {
        let plain = samples.trim_start_matches('^');
        let Some(list) = read_list(plain, smpl_file) else {
            return fail(&format!("Could not read the list: \"{}\"\n", plain));
        };
        let h = &src.r.header;
        let mut keep: Vec<Vec<u8>> = Vec::new();
        if samples.starts_with('^') {
            let mut ex = HashSet::new();
            for s in &list {
                if h.sample_index(s) < 0 && !force {
                    return fail(&format!(
                        "Error: exclude called for sample that does not exist in header: \"{}\". Use \"--force-samples\" to ignore this error.\n",
                        String::from_utf8_lossy(s)
                    ));
                }
                ex.insert(s.clone());
            }
            for s in &h.samples {
                if !ex.contains(s) {
                    keep.push(s.clone());
                }
            }
        } else {
            for s in &list {
                if h.sample_index(s) < 0 {
                    if force {
                        eprintln!(
                            "Warn: subset called for sample that does not exist in header: \"{}\"... skipping",
                            String::from_utf8_lossy(s)
                        );
                        continue;
                    }
                    return fail(&format!(
                        "Error: subset called for sample that does not exist in header: \"{}\". Use \"--force-samples\" to ignore this error.\n",
                        String::from_utf8_lossy(s)
                    ));
                }
                keep.push(s.clone());
            }
        }
        if !keep.is_empty() {
            let (nh, m) = subset_header(h, &keep);
            out_h = Some(nh);
            imap = m;
            subset = true;
        } else {
            eprintln!("Warn: subsetting has removed all samples");
            drop_gt = true;
        }
    }
    if drop_gt {
        let mut nh = src.r.header.remove_samples();
        nh.hrecs.retain(|r| r.typ != HL_FMT as i32);
        out_h = Some(nh);
    }
    let inc = if types.is_empty() { Vtype::default() } else { parse_vtypes(&types) };
    let exc = if xtypes.is_empty() { Vtype::default() } else { parse_vtypes(&xtypes) };
    let (mode, level) = out_mode(&otype, &out);
    let mut w = match Writer::create(&out, mode, level) {
        Ok(w) => w,
        Err(e) => return fail(&format!("{}: {}\n", out, e)),
    };
    if !no_header {
        let hh = out_h.as_ref().unwrap_or(&src.r.header);
        let _ = w.write_header(hh);
    }
    if header_only {
        let _ = w.close();
        return 0;
    }
    let mut flt_set: Option<HashSet<i32>> = None;
    let mut flt_dot = false;
    if !apply_f.is_empty() {
        let mut set = HashSet::new();
        for f in apply_f.split(',') {
            if f == "." {
                flt_dot = true;
                continue;
            }
            let id = src.r.header.id(f.as_bytes());
            if id < 0 {
                eprintln!("The filter \"{}\" not present in the VCF header", f);
                continue;
            }
            set.insert(id);
        }
        flt_set = Some(set);
    }
    let mut rec = Record::default();
    while src.next(&mut rec) {
        if rec.errcode != 0 && out_h.is_some() {
            std::mem::forget(w);
            return fail("Undefined tags in the header, cannot proceed in the sample subset mode.\n");
        }
        if (min_al > 0 && rec.n_allele < min_al) || (max_al > 0 && rec.n_allele > max_al) {
            continue;
        }
        if let Some(set) = &flt_set {
            rec.unpack();
            let ok = (rec.flt.is_empty() && flt_dot) || rec.flt.iter().any(|f| set.contains(f));
            if !ok {
                continue;
            }
        }
        if (inc.mask != 0 || inc.rf) && !has_vtype(&mut rec, inc) {
            continue;
        }
        if (exc.mask != 0 || exc.rf) && has_vtype(&mut rec, exc) {
            continue;
        }
        if let Some(f) = filt.as_mut() {
            let pass = f.test(&src.r.header, &mut rec);
            if (!incl.is_empty() && !pass) || (!excl.is_empty() && pass) {
                continue;
            }
        }
        let h = &src.r.header;
        let mut ac = Vec::new();
        let mut update_ac = calc_ac;
        if calc_ac {
            ac = calc_acs(h, &mut rec, true, true);
        }
        if subset {
            subset_fmt(&mut rec, &imap);
            let oh = out_h.as_ref().unwrap();
            if calc_ac && rec.find_fmt(h.id(b"GT")).is_none() {
                update_ac = false;
            }
            if update_ac {
                ac = calc_acs(oh, &mut rec, false, true);
            }
        }
        let oh = out_h.as_ref().unwrap_or(h);
        if update_ac {
            let an: i64 = ac.iter().sum();
            let a: Vec<i32> = ac[1..].iter().map(|&v| v as i32).collect();
            update_info_int(oh, &mut rec, b"AC", &a);
            update_info_int(oh, &mut rec, b"AN", &[an as i32]);
        }
        if trim && trim_alleles(oh, &mut rec).is_err() {
            std::mem::forget(w);
            return fail(&format!(
                "Error: Could not trim alleles at {}:{}\n",
                String::from_utf8_lossy(oh.ctg_name(rec.rid)),
                rec.pos + 1
            ));
        }
        if drop_gt {
            subset_fmt(&mut rec, &[]);
        }
        if w.write(oh, &mut rec).is_err() {
            // error() exits without hts_close: what htslib still had buffered never reaches the output.
            std::mem::forget(w);
            eprintln!("[main_vcfview] Error: cannot write to (null)");
            return 255;
        }
    }
    let cerr = w.close();
    let c = src.finish(true);
    if c != 0 {
        return c;
    }
    if cerr.is_err() {
        return 255;
    }
    0
}

pub type StrMap = HashMap<Vec<u8>, usize>;
