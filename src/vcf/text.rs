//! vcf_parse and vcf_format: VCF text lines to and from BCF-typed records (htslib 1.25 vcf.c),
//! following the Go port's internal/vcf/text.go.

use super::hdr::*;
use super::rec::*;
use crate::cram::find_byte;
use crate::numfmt::{c_strtod, put_i64, put_kputd};
use std::cell::RefCell;
use std::collections::HashSet;

thread_local! {
    static WARNED: RefCell<HashSet<&'static str>> = RefCell::new(HashSet::new());
}

pub fn warn_once(key: &'static str, msg: &str) {
    let first = WARNED.with(|w| w.borrow_mut().insert(key));
    if first {
        warn(msg);
    }
}

fn at(s: &[u8], i: usize) -> u8 {
    if i < s.len() { s[i] } else { 0 }
}

/// hts_str2int with 64 bits: value, end, overflow.
pub fn str2int(s: &[u8], i: usize) -> (i64, usize, bool) {
    let mut v = i;
    let mut neg = false;
    if at(s, v) == b'-' {
        neg = true;
        v += 1;
    } else if at(s, v) == b'+' {
        v += 1;
    }
    let start = v;
    let limit: u64 = if neg { 1u64 << 63 } else { (1u64 << 63) - 1 };
    let mut n: u64 = 0;
    let mut over = false;
    while at(s, v).is_ascii_digit() {
        let d = (at(s, v) - b'0') as u64;
        if n < limit / 10 || (n == limit / 10 && d <= limit % 10) {
            n = n * 10 + d;
            v += 1;
        } else {
            while at(s, v).is_ascii_digit() {
                v += 1;
            }
            n = limit;
            over = true;
            break;
        }
    }
    if v == start {
        return (0, i, false);
    }
    if neg { ((n as i64).wrapping_neg(), v, over) } else { (n as i64, v, over) }
}

/// hts_str2uint with the given bits.
pub fn str2uint(s: &[u8], i: usize, bits: u32) -> (u64, usize, bool) {
    let mut v = i;
    if at(s, v) == b'+' {
        v += 1;
    }
    let limit: u64 = if bits >= 64 { u64::MAX } else { (1u64 << bits) - 1 };
    let mut n: u64 = 0;
    let mut over = false;
    while at(s, v).is_ascii_digit() {
        let d = (at(s, v) - b'0') as u64;
        if n < limit / 10 || (n == limit / 10 && d <= limit % 10) {
            n = n * 10 + d;
            v += 1;
        } else {
            while at(s, v).is_ascii_digit() {
                v += 1;
            }
            n = limit;
            over = true;
            break;
        }
    }
    (n, v, over)
}

/// strtod on s[i..] bounded by the field delimiters: value and end index.
fn strtod_at(s: &[u8], i: usize) -> (f64, usize) {
    let mut e = i;
    while e < s.len() && !matches!(s[e], b'\t' | b':' | b',' | b';' | 0) {
        e += 1;
    }
    let (v, n) = c_strtod(&s[i..e]);
    (v, i + n)
}

fn f32bits(d: f64) -> u32 {
    (d as f32).to_bits()
}

fn lossy(s: &[u8]) -> String {
    String::from_utf8_lossy(s).into_owned()
}

#[derive(Clone, Default)]
struct FmtAux {
    key: i32,
    max_m: usize,
    max_l: usize,
    max_g: usize,
    is_gt: bool,
    y: u32,
    size: i64,
    buf: Vec<u8>,
}

/// A field of a packed record, as get_rlen looks at it.
struct Packed<'a> {
    typ: u8,
    len: usize,
    data: &'a [u8],
}

/// The typed value at the start of p (its length and bytes); p moves past it.
fn skip_typed<'a>(p: &mut &'a [u8]) -> (usize, &'a [u8]) {
    let (n, t, m) = dec_size(p);
    let (d, rest) = p[m..].split_at(n << TYPE_SHIFT[t as usize]);
    *p = rest;
    (n, d)
}

/// The first of n packed INFO or FORMAT fields with this key, its values for ns samples.
fn find_packed(mut p: &[u8], n: usize, ns: usize, id: i32) -> Option<Packed<'_>> {
    for _ in 0..n {
        if p.is_empty() {
            break;
        }
        let (key, m) = dec_typed_int1(p);
        let (len, typ, k) = dec_size(&p[m..]);
        let (data, rest) = p[m + k..].split_at(ns * (len << TYPE_SHIFT[typ as usize]));
        if key == id {
            return Some(Packed { typ, len, data });
        }
        p = rest;
    }
    None
}

/// The parser's per-FORMAT-key scratch, kept with its buffers from line to line.
#[derive(Default)]
struct FmtScratch {
    v: Vec<FmtAux>,
    n: usize,
    ints: Vec<i32>,
}
thread_local!(static FMT: std::cell::RefCell<FmtScratch> = const { std::cell::RefCell::new(FmtScratch { v: Vec::new(), n: 0, ints: Vec::new() }) });
struct FmtGuard(FmtScratch);
impl FmtScratch {
    fn take() -> FmtGuard {
        let mut f = FMT.with(|c| std::mem::take(&mut *c.borrow_mut()));
        f.n = 0;
        FmtGuard(f)
    }
    fn add(&mut self, key: i32, is_gt: bool, y: u32) {
        if self.n == self.v.len() {
            self.v.push(FmtAux::default());
        }
        let f = &mut self.v[self.n];
        (f.key, f.is_gt, f.y, f.max_m, f.max_l, f.max_g, f.size) = (key, is_gt, y, 0, 0, 0, 0);
        self.n += 1;
    }
}
impl Drop for FmtGuard {
    fn drop(&mut self) {
        let f = std::mem::take(&mut self.0);
        FMT.with(|c| *c.borrow_mut() = f);
    }
}
impl std::ops::Deref for FmtGuard {
    type Target = FmtScratch;
    fn deref(&self) -> &FmtScratch {
        &self.0
    }
}
impl std::ops::DerefMut for FmtGuard {
    fn deref_mut(&mut self) -> &mut FmtScratch {
        &mut self.0
    }
}
impl std::ops::Deref for FmtScratch {
    type Target = [FmtAux];
    fn deref(&self) -> &[FmtAux] {
        &self.v[..self.n]
    }
}
impl std::ops::DerefMut for FmtScratch {
    fn deref_mut(&mut self) -> &mut [FmtAux] {
        &mut self.v[..self.n]
    }
}
/// Up to 16 values without an allocation.
struct Small<T> {
    a: [T; 16],
    v: Vec<T>,
    n: usize,
}
impl<T: Copy + Default> Small<T> {
    fn new() -> Self {
        Small { a: [T::default(); 16], v: Vec::new(), n: 0 }
    }
    fn zeros(n: usize) -> Self {
        Small { a: [T::default(); 16], v: if n > 16 { vec![T::default(); n] } else { Vec::new() }, n }
    }
    fn push(&mut self, x: T) {
        if self.n < 16 {
            self.a[self.n] = x;
        } else {
            if self.n == 16 {
                self.v = self.a.to_vec();
            }
            self.v.push(x);
        }
        self.n += 1;
    }
    fn as_slice(&self) -> &[T] {
        if self.n > 16 { &self.v } else { &self.a[..self.n] }
    }
    fn as_mut(&mut self) -> &mut [T] {
        if self.n > 16 { &mut self.v } else { &mut self.a[..self.n] }
    }
}

fn put_u32(x: &mut [u8], i: usize, v: u32) {
    x[4 * i..4 * i + 4].copy_from_slice(&v.to_le_bytes());
}
fn get_u32(x: &[u8], i: usize) -> u32 {
    u32::from_le_bytes(x[4 * i..4 * i + 4].try_into().unwrap())
}

impl Header {
    /// vcf_parse: one data line (no newline) into r. The header may gain dummy lines for undefined contigs/tags.
    /// `max_unpack` is bcf1_t's: 0 parses everything, otherwise parsing stops after the last part it asks for
    /// (BCF_UN_STR 1: up to QUAL, BCF_UN_FLT 2: FILTER, BCF_UN_INFO 4: INFO, BCF_UN_FMT 8: the samples), and the
    /// record's rlen then comes from what was parsed.
    pub fn parse_vcf_line(&mut self, line: &[u8], r: &mut Record, max_unpack: u8) -> Result<(), ()> {
        r.reset();
        if line.is_empty() {
            return Err(());
        }
        let next = |p: usize| -> (usize, usize) {
            match find_byte(&line[p..], b'\t') {
                Some(q) => (p, p + q),
                None => (p, line.len()),
            }
        };
        let (mut b, mut e) = next(0);
        let chrom = &line[b..e];
        let mut rid = self.rid(chrom);
        if rid < 0 {
            warn(&format!(
                "[W::vcf_parse] Contig '{}' is not defined in the header. (Quick workaround: index the file with tabix.)",
                lossy(chrom)
            ));
            if r.errcode & (ERR_TAG_UNDEF | ERR_CTG_UNDEF) == 0 {
                warn("[W::vcf_parse] Missing headers may cause later processing to fail");
            }
            r.errcode = ERR_CTG_UNDEF;
            let mut l = b"##contig=<ID=".to_vec();
            l.extend_from_slice(chrom);
            l.push(b'>');
            let hr = parse_line(&l).0;
            let ok = match hr {
                Some(hr) => self.add_hrec(hr) >= 0 && self.rid(chrom) >= 0,
                None => false,
            };
            if !ok {
                warn(&format!("[E::vcf_parse] Could not add dummy header for contig '{}'", lossy(chrom)));
                r.errcode |= ERR_CTG_INVALID;
                return Err(());
            }
            rid = self.rid(chrom);
        }
        r.rid = rid;
        macro_rules! need {
            () => {{
                if e >= line.len() {
                    return Err(());
                }
                let (nb, ne) = next(e + 1);
                b = nb;
                e = ne;
            }};
        }
        // POS
        need!();
        let (pv, pe, over) = str2uint(&line[..e], b, 62);
        if over {
            warn(&format!("[E::vcf_parse] Position value '{}' is too large", lossy(&line[b..e])));
            return Err(());
        } else if pe != e {
            warn(&format!("[E::vcf_parse] Could not parse the position '{}'", lossy(&line[b..e])));
            return Err(());
        }
        r.pos = pv as i64 - 1;
        if r.pos >= i32::MAX as i64 {
            r.is_64bit = true;
        }
        let mut s = std::mem::take(&mut r.shared);
        // ID
        need!();
        if !(e - b == 1 && line[b] == b'.') {
            enc_vchar(&mut s, &line[b..e]);
        } else {
            enc_size(&mut s, 0, BT_CHAR);
        }
        // REF
        need!();
        enc_vchar(&mut s, &line[b..e]);
        r.n_allele = 1;
        r.rlen = (e - b) as i64;
        // ALT
        need!();
        if !(e - b == 1 && line[b] == b'.') {
            let mut t = b;
            let mut q = b;
            loop {
                if q == e || line[q] == b',' {
                    if r.n_allele == 65535 {
                        warn(&format!("[E::vcf_parse] Too many ALT alleles at {}:{}", lossy(chrom), r.pos + 1));
                        r.errcode |= ERR_LIMITS;
                        return Err(());
                    }
                    enc_vchar(&mut s, &line[t..q]);
                    t = q + 1;
                    r.n_allele += 1;
                }
                if q == e {
                    break;
                }
                q += 1;
            }
        }
        // QUAL
        need!();
        if !(e - b == 1 && line[b] == b'.') {
            let (d, _) = strtod_at(&line[..e], b);
            r.qual = f32bits(d);
        } else {
            r.qual = FLOAT_MISSING;
        }
        let stop = |s: &mut Vec<u8>, r: &mut Record, with_filter: bool, h: &Header| {
            if !with_filter {
                enc_size(s, 0, BT_NULL);
            }
            r.shared = std::mem::take(s);
            r.rlen = h.get_rlen(r);
        };
        if max_unpack != 0 && max_unpack >> 1 == 0 {
            stop(&mut s, r, false, self);
            return Ok(());
        }
        // FILTER
        need!();
        if !(e - b == 1 && line[b] == b'.') {
            let f = &line[b..e];
            if self.parse_filter(&mut s, r, chrom, f).is_err() {
                r.shared = s;
                return Err(());
            }
        } else {
            enc_vint(&mut s, &[], -1);
        }
        if max_unpack != 0 && max_unpack >> 2 == 0 {
            stop(&mut s, r, true, self);
            return Ok(());
        }
        // INFO
        need!();
        if !(e - b == 1 && line[b] == b'.') {
            let f = &line[b..e];
            if self.parse_info(&mut s, r, chrom, f).is_err() {
                r.shared = s;
                return Err(());
            }
        }
        r.shared = s;
        if max_unpack != 0 && max_unpack >> 3 == 0 {
            r.rlen = self.get_rlen(r);
            return Ok(());
        }
        // FORMAT
        if e < line.len() {
            let (nb, ne) = next(e + 1);
            self.parse_format(line, nb, ne, r, chrom)?;
        }
        r.rlen = self.get_rlen(r);
        Ok(())
    }

    fn dummy(&mut self, kind: &str, key: &[u8], r: &mut Record) -> Option<i32> {
        let mut l = Vec::new();
        match kind {
            "INFO" | "FORMAT" => {
                l.extend_from_slice(format!("##{}=<ID=", kind).as_bytes());
                l.extend_from_slice(key);
                l.extend_from_slice(b",Number=1,Type=String,Description=\"Dummy\">");
            }
            _ => {
                l.extend_from_slice(b"##FILTER=<ID=");
                l.extend_from_slice(key);
                l.extend_from_slice(b",Description=\"Dummy\">");
            }
        }
        let res = match parse_line(&l).0 {
            Some(hr) => self.add_hrec(hr),
            None => -1,
        };
        r.errcode |= ERR_TAG_UNDEF;
        let id = self.id(key);
        if res < 0 || id < 0 { None } else { Some(id) }
    }

    fn parse_filter(&mut self, s: &mut Vec<u8>, r: &mut Record, chrom: &[u8], f: &[u8]) -> Result<(), ()> {
        let mut f = f;
        if f.last() == Some(&b';') {
            f = &f[..f.len() - 1];
        }
        let mut ids: Small<i32> = Small::new();
        for t in f.split(|&c| c == b';') {
            if t.is_empty() {
                continue;
            }
            let mut id = self.id(t);
            if id < 0 || (self.id_info(id, HL_FLT) == INFO_UNDEF && self.id_hrec(id, HL_FLT).is_none()) {
                warn(&format!("[W::vcf_parse_filter] FILTER '{}' is not defined in the header", lossy(t)));
                if r.errcode & (ERR_TAG_UNDEF | ERR_CTG_UNDEF) == 0 {
                    warn("[W::vcf_parse_filter] Missing headers may cause later processing to fail");
                }
                if id < 0 || self.id_hrec(id, HL_FLT).is_none() {
                    match self.dummy("FILTER", t, r) {
                        Some(x) => id = x,
                        None => {
                            warn(&format!(
                                "[E::vcf_parse_filter] Could not add dummy header for FILTER '{}' at {}:{}",
                                lossy(t),
                                lossy(chrom),
                                r.pos + 1
                            ));
                            r.errcode |= ERR_TAG_INVALID;
                            return Err(());
                        }
                    }
                }
            }
            ids.push(id);
        }
        enc_vint(s, ids.as_slice(), -1);
        Ok(())
    }

    fn parse_info(&mut self, s: &mut Vec<u8>, r: &mut Record, chrom: &[u8], f: &[u8]) -> Result<(), ()> {
        let mut f = f;
        if f.last() == Some(&b';') {
            f = &f[..f.len() - 1];
        }
        r.n_info = 0;
        let mut i = 0;
        while i <= f.len() {
            let mut k = i;
            while k < f.len() && f[k] != b';' && f[k] != b'=' {
                k += 1;
            }
            let key = &f[i..k];
            let mut val: &[u8] = &[];
            let mut has_val = false;
            let mut end = k;
            if k < f.len() && f[k] == b'=' {
                has_val = true;
                end = k + 1;
                while end < f.len() && f[end] != b';' {
                    end += 1;
                }
                val = &f[k + 1..end];
            }
            if key.is_empty() {
                if end >= f.len() {
                    break;
                }
                i = end + 1;
                continue;
            }
            if r.n_info == 65535 {
                warn(&format!("[E::vcf_parse_info] Too many INFO entries at {}:{}", lossy(chrom), r.pos + 1));
                r.errcode |= ERR_LIMITS;
                return Err(());
            }
            let mut id = self.id(key);
            if id < 0 || self.id_info(id, HL_INFO) == INFO_UNDEF {
                warn(&format!(
                    "[W::vcf_parse_info] INFO '{}' at {}:{} is not defined in the header, assuming Type=String",
                    lossy(key),
                    lossy(chrom),
                    r.pos + 1
                ));
                if r.errcode & (ERR_TAG_UNDEF | ERR_CTG_UNDEF) == 0 {
                    warn("[W::vcf_parse_info] Missing headers may cause later processing to fail");
                }
                match self.dummy("INFO", key, r) {
                    Some(x) if self.id_info(x, HL_INFO) != INFO_UNDEF => id = x,
                    _ => {
                        warn(&format!(
                            "[E::vcf_parse_info] Could not add dummy header for INFO '{}' at {}:{}",
                            lossy(key),
                            lossy(chrom),
                            r.pos + 1
                        ));
                        r.errcode |= ERR_TAG_INVALID;
                        return Err(());
                    }
                }
            }
            let y = self.id_info(id, HL_INFO);
            r.n_info += 1;
            enc_int1(s, id);
            let typ = type_of(y);
            if !has_val {
                enc_size(s, 0, BT_NULL);
            } else if typ == HT_FLAG || typ == HT_STR {
                enc_vchar(s, val);
            } else {
                let nval = 1 + val.iter().filter(|&&c| c == b',').count();
                if typ == HT_INT {
                    let mut sm = Small::<i32>::zeros(nval);
                    let a = sm.as_mut();
                    let mut t = 0;
                    for j in 0..nval {
                        let (mut v, te, over) = str2int(val, t);
                        if te == t {
                            v = INT32_MISSING as i64;
                        } else if over || v < -2147483640 || v > 0x7fffffff {
                            warn_once(
                                "extint",
                                &format!(
                                    "[W::vcf_parse_info] Extreme INFO/{} value encountered and set to missing at {}:{}",
                                    lossy(key),
                                    lossy(chrom),
                                    r.pos + 1
                                ),
                            );
                            v = INT32_MISSING as i64;
                        }
                        a[j] = v as i32;
                        t = te;
                        while t < val.len() && val[t] != b',' {
                            t += 1;
                        }
                        t += 1;
                    }
                    if nval == 1 {
                        enc_int1(s, a[0]);
                    } else {
                        enc_vint(s, a, -1);
                    }
                    if nval == 1 && a[0] != INT32_MISSING && key == b"END" && (a[0] as i64) <= r.pos {
                        warn_once(
                            "negrlen",
                            &format!(
                                "[W::vcf_parse_info] INFO/END={} is smaller than POS at {}:{}",
                                a[0],
                                lossy(chrom),
                                r.pos + 1
                            ),
                        );
                    }
                } else if typ == HT_REAL {
                    let mut sm = Small::<u32>::zeros(nval);
                    let a = sm.as_mut();
                    let mut t = 0;
                    for j in 0..nval {
                        let (d, te) = strtod_at(val, t.min(val.len()));
                        if te == t {
                            a[j] = FLOAT_MISSING;
                        } else {
                            a[j] = f32bits(d);
                            if d.is_infinite() && !is_inf_text(&val[t..te]) {
                                a[j] = FLOAT_MISSING;
                            }
                        }
                        t = te;
                        while t < val.len() && val[t] != b',' {
                            t += 1;
                        }
                        t += 1;
                    }
                    enc_vfloat(s, a);
                }
            }
            if end >= f.len() {
                break;
            }
            i = end + 1;
        }
        Ok(())
    }

    fn parse_format(&mut self, line: &[u8], b: usize, e: usize, r: &mut Record, chrom: &[u8]) -> Result<(), ()> {
        if self.n_samples() == 0 {
            return Ok(());
        }
        let q = e;
        if q >= line.len() {
            r.errcode |= ERR_NCOLS;
            return Ok(());
        }
        r.n_fmt = 0;
        if e - b == 1 && line[b] == b'.' {
            r.n_sample = self.n_samples();
            return Ok(());
        }
        let mut fmts = FmtScratch::take();
        for t in line[b..e].split(|&c| c == b':') {
            if t.is_empty() {
                continue;
            }
            if fmts.len() >= 255 {
                r.errcode |= ERR_LIMITS;
                warn(&format!(
                    "[E::vcf_parse_format_dict2] FORMAT column at {}:{} lists more identifiers than htslib can handle",
                    lossy(chrom),
                    r.pos + 1
                ));
                return Err(());
            }
            let mut id = self.id(t);
            if id < 0 || self.id_info(id, HL_FMT) == INFO_UNDEF {
                if t == b"." {
                    warn(&format!(
                        "[E::vcf_parse_format_dict2] Invalid FORMAT tag name '.' at {}:{}",
                        lossy(chrom),
                        r.pos + 1
                    ));
                    r.errcode |= ERR_TAG_INVALID;
                    return Err(());
                }
                warn(&format!(
                    "[W::vcf_parse_format_dict2] FORMAT '{}' at {}:{} is not defined in the header, assuming Type=String",
                    lossy(t),
                    lossy(chrom),
                    r.pos + 1
                ));
                if r.errcode & (ERR_TAG_UNDEF | ERR_CTG_UNDEF) == 0 {
                    warn("[W::vcf_parse_format_dict2] Missing headers may cause later processing to fail");
                }
                match self.dummy("FORMAT", t, r) {
                    Some(x) if self.id_info(x, HL_FMT) != INFO_UNDEF => id = x,
                    _ => {
                        warn(&format!(
                            "[E::vcf_parse_format_dict2] Could not add dummy header for FORMAT '{}' at {}:{}",
                            lossy(t),
                            lossy(chrom),
                            r.pos + 1
                        ));
                        r.errcode |= ERR_TAG_INVALID;
                        return Err(());
                    }
                }
            }
            fmts.add(id, t == b"GT", self.id_info(id, HL_FMT));
        }
        r.n_fmt = fmts.len();
        let nsamp = self.n_samples();
        // max3
        let mut rr = q + 1;
        r.n_sample = 0;
        let tab = |t: usize| line.get(t..).unwrap_or(&[]).iter().position(|&c| c == b'\t').map_or(line.len(), |n| t + n);
        // the samples left out (set_samples)
        let keep = self.keep.as_deref();
        let skip = |col: &mut usize| {
            *col += 1;
            keep.is_some_and(|k| !k.get(*col - 1).copied().unwrap_or(false))
        };
        let mut col = 0;
        while rr <= line.len() {
            if skip(&mut col) {
                rr = tab(rr) + 1;
                continue;
            }
            let mut j = 0;
            let mut start = rr;
            let (mut m, mut g) = (1usize, 1usize);
            loop {
                let c = at(line, rr);
                if c == b',' {
                    m += 1;
                } else if (c == b'|' || c == b'/') && fmts[j].is_gt {
                    g += 1;
                } else if c == 0 || c == b'\t' || c == b':' {
                    let l = rr - start;
                    start = rr;
                    let f = &mut fmts[j];
                    if f.max_m < m {
                        f.max_m = m;
                    }
                    if f.max_l < l {
                        f.max_l = l;
                    }
                    if f.is_gt && f.max_g < g {
                        f.max_g = g;
                    }
                    m = 1;
                    g = 1;
                    if c == b':' {
                        j += 1;
                        if j >= r.n_fmt {
                            warn(&format!(
                                "[E::vcf_parse_format_max3] Incorrect number of FORMAT fields at {}:{}",
                                lossy(chrom),
                                r.pos + 1
                            ));
                            r.errcode |= ERR_NCOLS;
                            return Err(());
                        }
                    } else {
                        break;
                    }
                }
                rr += 1;
            }
            r.n_sample += 1;
            if r.n_sample == nsamp {
                break;
            }
            rr += 1;
        }
        // alloc4
        for f in fmts.iter_mut() {
            if f.max_m == 0 {
                f.max_m = 1;
            }
            match type_of(f.y) {
                HT_STR => f.size = if f.is_gt { (f.max_g << 2) as i64 } else { f.max_l as i64 },
                HT_REAL | HT_INT => f.size = (f.max_m << 2) as i64,
                t => {
                    warn(&format!(
                        "[E::vcf_parse_format_alloc4] The format type {} at {}:{} is currently not supported",
                        t,
                        lossy(chrom),
                        r.pos + 1
                    ));
                    r.errcode |= ERR_TAG_INVALID;
                    return Err(());
                }
            }
            f.buf.clear();
            f.buf.resize(r.n_sample * f.size as usize, 0);
        }
        for i in 1..fmts.len() {
            if fmts[i].size == -1 {
                continue;
            }
            for j in 0..i {
                if fmts[j].size == -1 || fmts[i].key != fmts[j].key {
                    continue;
                }
                warn_once(
                    "dupfmt",
                    &format!(
                        "[W::vcf_parse_format_alloc4] Duplicate FORMAT tag {} at {}:{}",
                        lossy(&self.ids[fmts[i].key as usize]),
                        lossy(chrom),
                        r.pos + 1
                    ),
                );
                r.errcode |= ERR_TAG_INVALID;
                fmts[i].size = -1;
                break;
            }
        }
        // fill5
        let mut t = q + 1;
        let ver = self.version;
        let mut m = 0;
        let mut col = 0;
        while t < line.len() && m < nsamp {
            if skip(&mut col) {
                t = tab(t) + 1;
                continue;
            }
            let mut j = 0;
            while t < line.len() || j == 0 {
                let zi = j;
                j += 1;
                let htype = type_of(fmts[zi].y);
                let z = &mut fmts[zi];
                if z.size == -1 {
                    while at(line, t) != b':' && at(line, t) != b'\t' && at(line, t) != 0 {
                        t += 1;
                    }
                } else if htype == HT_STR {
                    let size = z.size as usize;
                    let x = &mut z.buf[size * m..size * (m + 1)];
                    if z.is_gt {
                        let mut is_phased = 0u32;
                        let mut max = 0u32;
                        let (mut unreadable, mut overflow) = (false, false);
                        let (mut ploidy, mut any_unphased, mut prefix, mut unknown1) = (0, false, false, false);
                        if ver >= VCF44 && (at(line, t) == b'|' || at(line, t) == b'/') {
                            if at(line, t) == b'|' {
                                is_phased = 1;
                            }
                            t += 1;
                            prefix = true;
                        }
                        let mut l = 0usize;
                        loop {
                            ploidy += 1;
                            if at(line, t) == b'.' {
                                t += 1;
                                put_u32(x, l, is_phased);
                                l += 1;
                                if l == 1 {
                                    unknown1 = true;
                                }
                            } else {
                                let tt = t;
                                let val: u32;
                                if at(line, t).is_ascii_digit() && !at(line, t + 1).is_ascii_digit() {
                                    val = (at(line, t) - b'0') as u32;
                                    t += 1;
                                } else {
                                    let (v, te, ov) = str2uint(line, t, 4 * 127 - 2);
                                    if ov || v > u32::MAX as u64 {
                                        overflow = true;
                                    }
                                    val = v as u32;
                                    t = te;
                                    if tt == t {
                                        unreadable = true;
                                    }
                                }
                                if max < val {
                                    max = val;
                                }
                                put_u32(x, l, (val.wrapping_add(1)) << 1 | is_phased);
                                l += 1;
                            }
                            any_unphased = any_unphased || (ploidy != 1 && is_phased == 0);
                            is_phased = if at(line, t) == b'|' { 1 } else { 0 };
                            if at(line, t) != b'|' && at(line, t) != b'/' {
                                break;
                            }
                            t += 1;
                        }
                        if !prefix {
                            if ploidy == 1 {
                                if !unknown1 {
                                    let v = get_u32(x, 0);
                                    put_u32(x, 0, v | 1);
                                }
                            } else if !any_unphased {
                                let v = get_u32(x, 0);
                                put_u32(x, 0, v | 1);
                            }
                        }
                        if overflow || max > (i32::MAX as u32 >> 1) - 1 {
                            warn(&format!(
                                "[E::vcf_parse_format_fill5] Couldn't read GT data: value too large at {}:{}",
                                lossy(chrom),
                                r.pos + 1
                            ));
                            return Err(());
                        }
                        if unreadable {
                            warn(&format!(
                                "[E::vcf_parse_format_fill5] Couldn't read GT data: value not a number or '.' at {}:{}",
                                lossy(chrom),
                                r.pos + 1
                            ));
                            return Err(());
                        }
                        if l == 0 {
                            put_u32(x, 0, 0);
                            l += 1;
                        }
                        while l < size >> 2 {
                            put_u32(x, l, INT32_VEC_END as u32);
                            l += 1;
                        }
                    } else {
                        let mut l = 0;
                        while at(line, t) != b':' && at(line, t) != b'\t' && at(line, t) != 0 {
                            x[l] = at(line, t);
                            l += 1;
                            t += 1;
                        }
                        while l < size {
                            x[l] = 0;
                            l += 1;
                        }
                    }
                } else if htype == HT_INT {
                    let size = z.size as usize;
                    let x = &mut z.buf[size * m..size * (m + 1)];
                    let mut l = 0;
                    loop {
                        if at(line, t) == b'.' {
                            put_u32(x, l, INT32_MISSING as u32);
                            l += 1;
                            t += 1;
                        } else {
                            let (mut v, te, over) = str2int(line, t);
                            if te == t || over || v < -2147483640 || v > 0x7fffffff {
                                warn_once(
                                    "extfmt",
                                    &format!(
                                        "[W::vcf_parse_format_fill5] Extreme FORMAT/{} value encountered and set to missing at {}:{}",
                                        lossy(&self.ids[z.key as usize]),
                                        lossy(chrom),
                                        r.pos + 1
                                    ),
                                );
                                v = INT32_MISSING as i64;
                            }
                            put_u32(x, l, v as i32 as u32);
                            l += 1;
                            t = te;
                        }
                        if at(line, t) != b',' {
                            break;
                        }
                        t += 1;
                    }
                    if l == 0 {
                        put_u32(x, 0, INT32_MISSING as u32);
                        l += 1;
                    }
                    while l < size >> 2 {
                        put_u32(x, l, INT32_VEC_END as u32);
                        l += 1;
                    }
                } else if htype == HT_REAL {
                    let size = z.size as usize;
                    let x = &mut z.buf[size * m..size * (m + 1)];
                    let mut l = 0;
                    loop {
                        if at(line, t) == b'.' && !at(line, t + 1).is_ascii_digit() {
                            put_u32(x, l, FLOAT_MISSING);
                            l += 1;
                            t += 1;
                        } else {
                            let (d, te) = strtod_at(line, t);
                            if te == t {
                                warn_once(
                                    "extflt",
                                    &format!(
                                        "[W::vcf_parse_format_fill5] Invalid float value '?' in FORMAT/{} at {}:{}",
                                        lossy(&self.ids[z.key as usize]),
                                        lossy(chrom),
                                        r.pos + 1
                                    ),
                                );
                            }
                            put_u32(x, l, f32bits(d));
                            l += 1;
                            t = te;
                        }
                        if at(line, t) != b',' {
                            break;
                        }
                        t += 1;
                    }
                    if l == 0 {
                        put_u32(x, 0, FLOAT_MISSING);
                        l += 1;
                    }
                    while l < size >> 2 {
                        put_u32(x, l, FLOAT_VEC_END);
                        l += 1;
                    }
                }
                let c = at(line, t);
                if c == 0 && t >= line.len() {
                    break;
                } else if c == b'\t' {
                    break;
                } else if c == b':' {
                    t += 1;
                } else {
                    warn(&format!(
                        "[E::vcf_parse_format_fill5] Invalid character '{}' in '{}' FORMAT field at {}:{}",
                        c as char,
                        lossy(&self.ids[fmts[zi].key as usize]),
                        lossy(chrom),
                        r.pos + 1
                    ));
                    r.errcode |= ERR_CHAR;
                    return Err(());
                }
                if j >= fmts.len() {
                    warn(&format!(
                        "[E::vcf_parse_format_max3] Incorrect number of FORMAT fields at {}:{}",
                        lossy(chrom),
                        r.pos + 1
                    ));
                    r.errcode |= ERR_NCOLS;
                    return Err(());
                }
            }
            while j < fmts.len() {
                let z = &mut fmts[j];
                j += 1;
                if z.size == -1 {
                    continue;
                }
                let size = z.size as usize;
                let x = &mut z.buf[size * m..size * (m + 1)];
                match type_of(z.y) {
                    HT_STR => {
                        if z.is_gt {
                            if size > 0 {
                                put_u32(x, 0, INT32_MISSING as u32);
                            }
                            for l in 1..size >> 2 {
                                put_u32(x, l, INT32_VEC_END as u32);
                            }
                        } else if size > 0 {
                            x[0] = b'.';
                            for v in x.iter_mut().skip(1) {
                                *v = 0;
                            }
                        }
                    }
                    HT_INT => {
                        put_u32(x, 0, INT32_MISSING as u32);
                        for l in 1..size >> 2 {
                            put_u32(x, l, INT32_VEC_END as u32);
                        }
                    }
                    HT_REAL => {
                        put_u32(x, 0, FLOAT_MISSING);
                        for l in 1..size >> 2 {
                            put_u32(x, l, FLOAT_VEC_END);
                        }
                    }
                    _ => {}
                }
            }
            t += 1;
            m += 1;
        }
        // gt6
        let mut d = std::mem::take(&mut r.indiv);
        d.clear();
        if r.n_sample > 0 {
            let mut a = std::mem::take(&mut fmts.ints);
            for z in fmts.iter() {
                if z.size == -1 {
                    continue;
                }
                let size = z.size as usize;
                enc_int1(&mut d, z.key);
                if type_of(z.y) == HT_STR && !z.is_gt {
                    enc_size(&mut d, size, BT_CHAR);
                    d.extend_from_slice(&z.buf[..size * r.n_sample]);
                } else if type_of(z.y) == HT_INT || z.is_gt {
                    let n = (size >> 2) * r.n_sample;
                    a.clear();
                    a.extend(z.buf[..4 * n].chunks_exact(4).map(|c| i32::from_le_bytes(c.try_into().unwrap())));
                    enc_vint(&mut d, &a, (size >> 2) as i64);
                } else {
                    enc_size(&mut d, size >> 2, BT_FLOAT);
                    d.extend_from_slice(&z.buf[..size * r.n_sample]);
                }
            }
            fmts.ints = a;
        }
        r.n_fmt = fmts.iter().filter(|f| f.size != -1).count();
        r.indiv = d;
        if r.n_sample != nsamp {
            warn(&format!(
                "[E::vcf_parse_format_check7] Number of columns at {}:{} does not match the number of samples ({} vs {})",
                lossy(chrom),
                r.pos + 1,
                r.n_sample,
                nsamp
            ));
            r.errcode |= ERR_NCOLS;
            return Err(());
        }
        Ok(())
    }

    /// get_rlen, from the packed record as the C reads it: nothing is unpacked for it.
    pub fn get_rlen(&self, r: &Record) -> i64 {
        let mut p: &[u8] = &r.shared;
        skip_typed(&mut p); // ID
        let mut len_ref = 0i64;
        let mut use_svlen = false;
        let mut gvcf = false;
        let mut svl: Vec<bool> = Vec::new();
        for i in 0..r.n_allele {
            let (n, a) = skip_typed(&mut p);
            if i == 0 {
                len_ref = n as i64;
                continue;
            }
            if a.first() != Some(&b'<') {
                continue;
            }
            let a = &a[..find_byte(a, 0).unwrap_or(a.len())];
            if svlen_on_ref(a) {
                svl.resize(r.n_allele, false);
                svl[i] = true;
                use_svlen = true;
            } else if a == b"<*>" || a == b"<NON_REF>" {
                gvcf = true;
            }
        }
        let is_int = |t: u8| matches!(t, BT_INT8 | BT_INT16 | BT_INT32 | BT_INT64);
        let mut end: i64 = 0;
        let mut lenv: i64 = 0;
        skip_typed(&mut p); // FILTER
        let info = p;
        let end_id = if r.n_info > 0 { self.id(b"END") } else { -1 };
        if end_id >= 0 {
            if let Some(f) = find_packed(info, r.n_info, 1, end_id) {
                if f.len == 1 && is_int(f.typ) {
                    let v = get_int(f.typ, f.data, 0);
                    end = if v == INT32_MISSING as i64 { 0 } else { v };
                }
            }
        }
        if use_svlen {
            let id = self.id(b"SVLEN");
            if id >= 0 {
                if let Some(f) = find_packed(info, r.n_info, 1, id) {
                    if f.len > 0 {
                        let mut i = 0;
                        while i < f.len && i + 1 < r.n_allele {
                            if svl[i + 1] {
                                if !is_int(f.typ) {
                                    lenv = 0;
                                    break;
                                }
                                let mut tmp = get_int(f.typ, f.data, i);
                                if tmp == INT32_MISSING as i64 || tmp == INT32_VEC_END as i64 {
                                    tmp = 0;
                                }
                                if tmp < 0 {
                                    tmp = -tmp;
                                }
                                if lenv < tmp {
                                    lenv = tmp;
                                }
                            }
                            i += 1;
                        }
                    }
                }
            }
        }
        if lenv == 0 && end != 0 {
            lenv = if end > r.pos { end - r.pos - 1 } else { 0 };
        }
        let end_svlen = r.pos + lenv + 1;
        lenv = 0;
        if gvcf {
            let id = self.id(b"LEN");
            if id >= 0 {
                if let Some(f) = find_packed(&r.indiv, r.n_fmt, r.n_sample, id) {
                    for i in 0..r.n_sample {
                        for j in 0..f.len {
                            let mut tmp = 0;
                            if is_int(f.typ) {
                                tmp = get_int(f.typ, f.data, i * f.len + j);
                                if tmp == INT32_MISSING as i64 || tmp == INT32_VEC_END as i64 {
                                    tmp = 0;
                                }
                            }
                            if lenv < tmp {
                                lenv = tmp;
                            }
                        }
                    }
                }
            }
        }
        if lenv == 0 && end != 0 {
            lenv = if end > r.pos { end - r.pos } else { 0 };
        }
        let end_fmt = r.pos + lenv;
        let hpos = if end < end_svlen { end_svlen.max(end_fmt) } else { end.max(end_fmt) };
        let l = hpos - r.pos;
        if l < len_ref { len_ref } else { l }
    }

    /// vcf_format (with the newline).
    pub fn format_line(&self, s: &mut Vec<u8>, r: &mut Record) -> Result<(), ()> {
        r.unpack();
        if r.rid < 0 || r.rid as usize >= self.ctgs.len() || self.ctgs[r.rid as usize].is_empty() {
            warn(&format!("[E::vcf_format] Invalid BCF, CONTIG id={} not present in the header", r.rid));
            return Err(());
        }
        let ctg = &self.ctgs[r.rid as usize];
        s.extend_from_slice(ctg);
        s.push(b'\t');
        put_i64(s, r.pos + 1);
        s.push(b'\t');
        s.extend_from_slice(&r.id);
        s.push(b'\t');
        if r.n_allele > 0 {
            s.extend_from_slice(&r.alleles[0]);
        } else {
            s.push(b'.');
        }
        s.push(b'\t');
        if r.n_allele > 1 {
            for i in 1..r.n_allele {
                if i > 1 {
                    s.push(b',');
                }
                s.extend_from_slice(&r.alleles[i]);
            }
        } else {
            s.push(b'.');
        }
        s.push(b'\t');
        if r.qual == FLOAT_MISSING {
            s.push(b'.');
        } else {
            put_kputd(s, r.qual_f() as f64);
        }
        s.push(b'\t');
        if !r.flt.is_empty() {
            for (i, &id) in r.flt.iter().enumerate() {
                if id < 0 || id as usize >= self.ids.len() || self.ids[id as usize].is_empty() {
                    warn(&format!(
                        "[E::vcf_format] Invalid BCF, the FILTER tag id={} at {}:{} not present in the header",
                        id,
                        lossy(ctg),
                        r.pos + 1
                    ));
                    return Err(());
                }
                if i > 0 {
                    s.push(b';');
                }
                s.extend_from_slice(&self.ids[id as usize]);
            }
        } else {
            s.push(b'.');
        }
        s.push(b'\t');
        if r.n_info > 0 {
            let mut first = true;
            for z in &r.info {
                if z.key < 0 || z.key as usize >= self.ids.len() || self.ids[z.key as usize].is_empty() {
                    let what = if z.key < 0 {
                        "negative"
                    } else if z.key as usize >= self.ids.len() {
                        "too large"
                    } else {
                        "not present in the header"
                    };
                    warn(&format!(
                        "[E::vcf_format] Invalid BCF, the INFO tag id={} is {} at {}:{}",
                        z.key,
                        what,
                        lossy(ctg),
                        r.pos + 1
                    ));
                    return Err(());
                }
                if !first {
                    s.push(b';');
                }
                first = false;
                s.extend_from_slice(&self.ids[z.key as usize]);
                if z.len == 0 {
                    continue;
                }
                s.push(b'=');
                fmt_array(s, z.len, z.typ, &z.data);
            }
            if first {
                s.push(b'.');
            }
        } else {
            s.push(b'.');
        }
        if r.n_sample > 0 {
            if r.n_fmt > 0 {
                let mut gt_i: Option<usize> = None;
                let mut first = true;
                for (i, z) in r.fmt.iter().enumerate() {
                    s.push(if first { b'\t' } else { b':' });
                    first = false;
                    if z.id < 0 || z.id as usize >= self.ids.len() || self.ids[z.id as usize].is_empty() {
                        warn(&format!(
                            "[E::vcf_format] Invalid BCF, the FORMAT tag id={} at {}:{} not present in the header",
                            z.id,
                            lossy(ctg),
                            r.pos + 1
                        ));
                        return Err(());
                    }
                    s.extend_from_slice(&self.ids[z.id as usize]);
                    if self.ids[z.id as usize] == b"GT" {
                        gt_i = Some(i);
                    }
                }
                if first {
                    s.extend_from_slice(b"\t.");
                }
                for j in 0..r.n_sample {
                    s.push(b'\t');
                    let mut first = true;
                    for (i, f) in r.fmt.iter().enumerate() {
                        if !first {
                            s.push(b':');
                        }
                        first = false;
                        let sz = f.size();
                        if gt_i == Some(i) {
                            if !format_gt(s, Some(self), f, j) {
                                // the C names the field's place among the FORMAT fields as the sample
                                warn(&format!("[E::vcf_format] Failed to format GT value for sample {i}, returned -2"));
                                return Err(());
                            }
                        } else if f.n == 1 {
                            fmt_array1(s, f.typ, &f.data[j * sz..]);
                        } else {
                            fmt_array(s, f.n, f.typ, &f.data[j * sz..]);
                        }
                    }
                    if first {
                        s.push(b'.');
                    }
                }
            } else {
                for _ in 0..=r.n_sample {
                    s.extend_from_slice(b"\t.");
                }
            }
        }
        s.push(b'\n');
        Ok(())
    }
}

fn is_inf_text(b: &[u8]) -> bool {
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'+' | b'-') {
        i += 1;
    }
    b[i..].len() >= 3 && b[i..i + 3].eq_ignore_ascii_case(b"inf")
}

fn svlen_on_ref(a: &[u8]) -> bool {
    if a.len() < 5 || a[0] != b'<' || (a[4] != b'>' && a[4] != b':') {
        return false;
    }
    matches!(&a[..4], b"<CNV" | b"<DEL" | b"<DUP" | b"<INV") && a[a.len() - 1] == b'>'
}

/// bcf_fmt_array.
pub fn fmt_array(s: &mut Vec<u8>, n: usize, typ: u8, d: &[u8]) {
    if n == 0 {
        s.push(b'.');
        return;
    }
    if typ == BT_CHAR {
        let k = d[..n].iter().position(|&c| c == 0).unwrap_or(n);
        s.extend_from_slice(&d[..k]);
        return;
    }
    for j in 0..n {
        match typ {
            BT_INT8 | BT_INT16 | BT_INT32 => {
                let v = get_int(typ, d, j);
                if v == INT32_VEC_END as i64 {
                    return;
                }
                if j > 0 {
                    s.push(b',');
                }
                if v == INT32_MISSING as i64 {
                    s.push(b'.');
                } else {
                    put_i64(s, v);
                }
            }
            BT_FLOAT => {
                let v = get_float_bits(d, j);
                if v == FLOAT_VEC_END {
                    return;
                }
                if j > 0 {
                    s.push(b',');
                }
                if v == FLOAT_MISSING {
                    s.push(b'.');
                } else {
                    put_kputd(s, f32::from_bits(v) as f64);
                }
            }
            _ => {
                warn(&format!("[E::bcf_fmt_array] Unexpected type {}", typ));
                std::process::exit(1);
            }
        }
    }
}

/// bcf_fmt_array1 (one value).
pub fn fmt_array1(s: &mut Vec<u8>, typ: u8, d: &[u8]) {
    match typ {
        BT_CHAR => {
            if d[0] == BT_CHAR {
                s.push(b'.');
            } else {
                s.push(d[0]);
            }
        }
        BT_INT8 | BT_INT16 | BT_INT32 => {
            let v = get_int(typ, d, 0);
            if v == INT32_VEC_END as i64 {
                return;
            }
            if v == INT32_MISSING as i64 {
                s.push(b'.');
            } else {
                put_i64(s, v);
            }
        }
        BT_FLOAT => {
            let v = get_float_bits(d, 0);
            if v == FLOAT_VEC_END {
                return;
            }
            if v == FLOAT_MISSING {
                s.push(b'.');
            } else {
                put_kputd(s, f32::from_bits(v) as f64);
            }
        }
        _ => warn(&format!("[E::bcf_fmt_array1] Unexpected type {}", typ)),
    }
}

fn raw_missing(t: u8) -> i64 {
    match t {
        BT_INT8 => INT8_MISSING as i64,
        BT_INT16 => INT16_MISSING as i64,
        _ => INT32_MISSING as i64,
    }
}

/// bcf_format_gt_v2. False for a type no genotype has, which is reported.
pub fn format_gt(s: &mut Vec<u8>, h: Option<&Header>, f: &FmtField, isample: usize) -> bool {
    if h.is_none()
        && f.typ == BT_INT8
        && f.n == 2
        && let &[a, b] = &f.data[isample * 2..isample * 2 + 2]
        && a < 22
        && b < 22
    {
        // the usual one: two alleles of one digit, or missing
        let digit = |v: u8| b".0123456789"[(v >> 1) as usize];
        s.extend_from_slice(&[digit(a), b"/|"[(b & 1) as usize], digit(b)]);
        return true;
    }
    let pos = s.len();
    let mut ploidy = 1usize;
    let mut any_unphased = false;
    let mut val0: i64 = 0;
    match f.typ {
        BT_INT8 | BT_INT16 | BT_INT32 => {
            let mut i = 0;
            while i < f.n {
                let mut v = get_int(f.typ, &f.data, isample * f.n + i);
                if v == INT32_VEC_END as i64 {
                    break;
                }
                if v == INT32_MISSING as i64 {
                    v = raw_missing(f.typ);
                }
                if i == 0 {
                    val0 = v;
                } else {
                    s.push(b"/|"[(v & 1) as usize]);
                    any_unphased = any_unphased || v & 1 == 0;
                }
                if v >> 1 == 0 {
                    s.push(b'.');
                } else {
                    put_i64(s, (v >> 1) - 1);
                }
                i += 1;
            }
            if i == 0 {
                s.push(b'.');
            }
            ploidy = i;
        }
        BT_NULL => s.push(b'.'),
        _ => {
            warn(&format!("[E::bcf_format_gt_v2] Unexpected type {}", f.typ));
            return false;
        }
    }
    if let Some(h) = h {
        if h.version >= VCF44 {
            let ins = |s: &mut Vec<u8>, c: u8| s.insert(pos, c);
            if val0 & 1 != 0 {
                if (ploidy > 1 && any_unphased) || (ploidy <= 1 && val0 >> 1 == 0) {
                    ins(s, b'|');
                }
            } else if (ploidy <= 1 && val0 != 0) || (ploidy > 1 && !any_unphased) {
                ins(s, b'/');
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    const HDR: &[u8] = b"##fileformat=VCFv4.5\n##contig=<ID=c,length=100000>\n##FILTER=<ID=q,Description=\"q\">\n\
##ALT=<ID=DEL,Description=\"d\">\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"l\">\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##INFO=<ID=S,Number=.,Type=String,Description=\"s\">\n##INFO=<ID=V,Number=.,Type=Integer,Description=\"v\">\n\
##INFO=<ID=F,Number=.,Type=Float,Description=\"f\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"l\">\n##FORMAT=<ID=FT,Number=1,Type=String,Description=\"t\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n";

    /// Lines with the rlen bcftools 1.25 writes for them in BCF (view -Ou).
    const LINES: [(&str, i64); 10] = [
        ("c\t10\trs1\tACG\tA\t3\tPASS\tDP=5;S=x,y\tGT\t0/1\t0/0", 3),
        ("c\t20\t.\tA\t<DEL>\t3\tq\tSVLEN=-40\tGT\t0/1\t0/0", 41),
        ("c\t30\t.\tA\tC,<DUP:TANDEM>\t3\tq\tDP=300;SVLEN=7,90\tGT\t0/1\t0/0", 91),
        ("c\t40\t.\tA\t<DEL>\t3\t.\tEND=55;SVLEN=.\tGT\t0/1\t0/0", 16),
        ("c\t50\t.\tAC\t<*>\t3\t.\tDP=70000;END=60\tGT:LEN\t0/1:25\t0/0:.", 25),
        ("c\t60\t.\tAC\t<NON_REF>\t3\t.\t.\tGT:LEN\t0/1:3\t0/0:400", 400),
        ("c\t70\t.\tACGTACGTACGTACGTA\tC\t3\t.\tEND=72\tGT\t0/1\t0/0", 17),
        ("c\t80\t.\tA\t<INS>\t3\t.\tSVLEN=50\tGT\t0/1\t0/0", 1),
        ("c\t90\t.\tA\t.\t3\t.\tEND=90000\tGT\t0/0\t0/0", 89911),
        ("c\t100\t.\tA\tT\t.\t.\tDP=3\tGT\t0/0\t0/0", 1),
    ];

    #[test]
    fn rlen_as_bcftools() {
        let mut h = Header::parse(HDR).unwrap();
        for (l, want) in LINES {
            let mut r = Record::default();
            h.parse_vcf_line(l.as_bytes(), &mut r, 0).unwrap();
            assert_eq!(r.rlen, want, "{l}");
        }
    }

    /// A record read into again holds what a new one would: nothing of the lines before it, whatever they had more of.
    #[test]
    fn a_reused_record_is_a_new_one() {
        let many: String = (0..40).map(|i| (i * 1000).to_string()).collect::<Vec<_>>().join(",");
        let mut lines: Vec<String> = LINES.iter().map(|l| l.0.to_string()).collect();
        lines.push(format!("c\t110\tx;y\tA\tC,G,T\t3\tq;PASS\tV={many};F={many};S=abc;DP=.;END=120\tGT:FT:LEN\t0/1:long:7\t1|1:s:."));
        lines.push("c\t120\t.\tA\t.\t.\t.\t.\tGT:FT\t./.\t0:x".into());
        lines.push("c\t121\t.\tA\t.\t.\t.\tV=1,2;F=.,3\tFT:GT\tab".into()); // a sample is missing: an error
        lines.push("c\t122\t.\tA\tC\t.\tq\tF=1.5\t.\t.\t.".into());
        let mut h = Header::parse(HDR).unwrap();
        let mut one = Record::default();
        let text = |h: &Header, r: &mut Record| {
            let mut s = Vec::new();
            h.format_line(&mut s, r).unwrap();
            String::from_utf8(s).unwrap()
        };
        for i in 0..lines.len() * 3 {
            let l = lines[i * 5 % lines.len()].as_bytes();
            let mut new = Record::default();
            let (a, b) = (h.parse_vcf_line(l, &mut one, 0), h.parse_vcf_line(l, &mut new, 0));
            assert_eq!(a, b);
            if a.is_err() {
                continue;
            }
            assert_eq!((&one.shared, &one.indiv), (&new.shared, &new.indiv), "{}", lossy(l));
            let counts = |r: &Record| (r.n_allele, r.n_info, r.n_fmt, r.n_sample, r.rlen, r.qual, r.errcode, r.is_64bit);
            assert_eq!(counts(&one), counts(&new), "{}", lossy(l));
            assert_eq!(text(&h, &mut one), text(&h, &mut new));
        }
    }

    /// view -s writes AC and AN into every record: the record's spare fields must not pile up.
    #[test]
    fn updated_info_keeps_no_spare_fields() {
        let mut h = Header::parse(HDR).unwrap();
        let mut r = Record::default();
        for _ in 0..100 {
            h.parse_vcf_line(LINES[0].0.as_bytes(), &mut r, 0).unwrap();
            super::super::cmd::update_info_int(&h, &mut r, b"V", &[1, 2]);
            super::super::cmd::update_info_int(&h, &mut r, b"END", &[12]);
            super::super::cmd::update_info_int(&h, &mut r, b"V", &[]);
        }
        assert!(r.info.len() + r.info_pool.len() <= 4, "{} fields kept", r.info.len() + r.info_pool.len());
    }
}
