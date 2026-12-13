//! htslib 1.25 vcf.c record accessors the callers of bcftools call use: bcf_get_{info,format}_values,
//! bcf_update_{info,format,alleles,genotypes}, on an unpacked Record (fields edited in place; repack before writing).
//! A removed tag is dropped from the list: htslib marks it (vptr/p NULL), which formats and syncs the same.

use super::hdr::*;
use super::rec::*;

/// cmd::enc_ints into a buffer (cleared first): bcf_enc_vint's choice of the smallest type; the type.
pub fn enc_ints_into(a: &[i32], out: &mut Vec<u8>) -> u8 {
    out.clear();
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
    if max <= 127 && min >= -120 {
        for &v in a {
            out.push(match v {
                INT32_VEC_END => 0x81,
                INT32_MISSING => 0x80,
                _ => v as i8 as u8,
            });
        }
        return BT_INT8;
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
        return BT_INT16;
    }
    for &v in a {
        out.extend_from_slice(&v.to_le_bytes());
    }
    BT_INT32
}

/// bcf_hdr_idinfo_exists.
pub fn idinfo_exists(h: &Header, hl: usize, id: i32) -> bool {
    id >= 0 && (h.id_info(id, hl) & 0xf) != 0xf
}

/// bcf_get_info_values as int32 (BCF_HT_INT), by the tag's header id: the values or the htslib error code (-1 no
/// header line, -2 another type, -3 not in the record).
pub fn get_info_i32_id(h: &Header, r: &Record, id: i32) -> Result<Vec<i32>, i32> {
    if !idinfo_exists(h, HL_INFO, id) {
        return Err(-1);
    }
    if type_of(h.id_info(id, HL_INFO)) != HT_INT {
        return Err(-2);
    }
    let Some(f) = r.info.iter().find(|f| f.key == id) else { return Err(-3) };
    let mut out = Vec::with_capacity(f.len);
    for j in 0..f.len {
        let v = match f.typ {
            BT_INT8 | BT_INT16 | BT_INT32 => get_int(f.typ, &f.data, j),
            _ => return Err(-2),
        };
        if v == INT32_VEC_END as i64 {
            break;
        }
        out.push(v as i32);
    }
    Ok(out)
}

/// bcf_get_info_values as float (BCF_HT_REAL), by the tag's header id (int-typed values come as their bits).
pub fn get_info_f32_id(h: &Header, r: &Record, id: i32) -> Result<Vec<f32>, i32> {
    if !idinfo_exists(h, HL_INFO, id) {
        return Err(-1);
    }
    if type_of(h.id_info(id, HL_INFO)) != HT_REAL {
        return Err(-2);
    }
    let Some(f) = r.info.iter().find(|f| f.key == id) else { return Err(-3) };
    let mut out = Vec::with_capacity(f.len);
    for j in 0..f.len {
        match f.typ {
            BT_FLOAT => {
                let b = get_float_bits(&f.data, j);
                if b == FLOAT_VEC_END {
                    break;
                }
                out.push(f32::from_bits(b));
            }
            BT_INT8 | BT_INT16 | BT_INT32 => {
                // htslib reads the integers as their bits reinterpreted (BRANCH with the int type, float out)
                let v = get_int(f.typ, &f.data, j);
                if v == INT32_VEC_END as i64 {
                    break;
                }
                out.push(f32::from_bits(v as i32 as u32));
            }
            _ => return Err(-2),
        }
    }
    Ok(out)
}

/// bcf_get_format_values as int32 (nsmpl * fmt->n values, padded with vector_end); GT allowed.
pub fn get_format_i32(h: &Header, r: &Record, tag: &[u8]) -> Result<Vec<i32>, i32> {
    get_format_i32_id(h, r, h.id(tag))
}

fn is_gt(h: &Header, id: i32) -> bool {
    id >= 0 && h.ids.get(id as usize).map(|n| n == b"GT").unwrap_or(false)
}

/// get_format_i32 by the tag's header id.
pub fn get_format_i32_id(h: &Header, r: &Record, id: i32) -> Result<Vec<i32>, i32> {
    let mut out = Vec::new();
    get_format_i32_into(h, r, id, &mut out)?;
    Ok(out)
}

/// get_format_i32 into a buffer the caller keeps (cleared first); Ok(number of values).
pub fn get_format_i32_into(h: &Header, r: &Record, id: i32, out: &mut Vec<i32>) -> Result<usize, i32> {
    out.clear();
    if !idinfo_exists(h, HL_FMT, id) {
        return Err(-1);
    }
    let t = type_of(h.id_info(id, HL_FMT));
    if is_gt(h, id) {
        if t != HT_STR {
            return Err(-2);
        }
    } else if t != HT_INT {
        return Err(-2);
    }
    let Some(f) = r.fmt.iter().find(|f| f.id == id) else { return Err(-3) };
    let nsmpl = h.n_samples();
    out.reserve(nsmpl * f.n);
    if !matches!(f.typ, BT_INT8 | BT_INT16 | BT_INT32) {
        eprintln!("[E::bcf_get_format_values] Unexpected type {}", f.typ);
        std::process::exit(1);
    }
    for i in 0..nsmpl {
        let mut j = 0;
        while j < f.n {
            let v = get_int(f.typ, &f.data, i * f.n + j);
            if v == INT32_MISSING as i64 {
                out.push(INT32_MISSING);
            } else if v == INT32_VEC_END as i64 {
                out.push(INT32_VEC_END);
                j += 1;
                break;
            } else {
                out.push(v as i32);
            }
            j += 1;
        }
        while j < f.n {
            out.push(INT32_VEC_END);
            j += 1;
        }
    }
    Ok(out.len())
}

/// bcf_update_info by the tag's header id: None removes the tag. Returns false when the header lacks it (-1).
pub fn update_info_id(h: &Header, r: &mut Record, id: i32, vals: Option<InfoVals>) -> bool {
    if !idinfo_exists(h, HL_INFO, id) {
        return false;
    }
    let pos = r.info.iter().position(|f| f.key == id);
    let empty = match &vals {
        None => true,
        Some(InfoVals::Int(a)) => a.is_empty(),
        Some(InfoVals::Float(a)) => a.is_empty(),
    };
    if empty {
        if let Some(i) = pos {
            r.remove_info_at(i);
        }
        return true;
    }
    let i = match pos {
        Some(i) => i,
        None => {
            let f = r.new_info();
            r.info.push(f);
            r.info.len() - 1
        }
    };
    let f = &mut r.info[i];
    f.key = id;
    match vals.unwrap() {
        InfoVals::Int(a) => {
            f.typ = enc_ints_into(a, &mut f.data);
            f.len = a.len();
        }
        InfoVals::Float(a) => {
            f.data.clear();
            for x in a {
                f.data.extend_from_slice(&x.to_bits().to_le_bytes());
            }
            f.typ = BT_FLOAT;
            f.len = a.len();
        }
    }
    r.n_info = r.info.len();
    true
}

pub enum InfoVals<'a> {
    Int(&'a [i32]),
    Float(&'a [f32]),
}

/// bcf_update_format_int32 (vals: nsmpl * per-sample values; empty removes the tag). GT goes first when added.
pub fn update_format_i32(h: &Header, r: &mut Record, tag: &[u8], vals: &[i32]) -> bool {
    update_format_i32_id(h, r, h.id(tag), vals)
}

/// update_format_i32 by the tag's header id.
pub fn update_format_i32_id(h: &Header, r: &mut Record, id: i32, vals: &[i32]) -> bool {
    if !idinfo_exists(h, HL_FMT, id) {
        return vals.is_empty();
    }
    let pos = r.fmt.iter().position(|f| f.id == id);
    if vals.is_empty() {
        if let Some(i) = pos {
            r.remove_fmt_at(i);
        }
        return true;
    }
    let nsmpl = h.n_samples();
    r.n_sample = nsmpl;
    let nps = vals.len() / nsmpl;
    let i = match pos {
        Some(i) => i,
        None => {
            let f = r.new_fmt();
            if !r.fmt.is_empty() && is_gt(h, id) {
                r.fmt.insert(0, f);
                0
            } else {
                r.fmt.push(f);
                r.fmt.len() - 1
            }
        }
    };
    let f = &mut r.fmt[i];
    f.id = id;
    f.n = nps;
    // bcf_enc_vint (n==1 goes through bcf_enc_int1: the same type choice)
    f.typ = enc_ints_into(vals, &mut f.data);
    r.n_fmt = r.fmt.len();
    true
}

/// bcf_update_format_float.
pub fn update_format_f32(h: &Header, r: &mut Record, tag: &[u8], vals: &[f32]) -> bool {
    update_format_f32_id(h, r, h.id(tag), vals)
}

/// update_format_f32 by the tag's header id.
pub fn update_format_f32_id(h: &Header, r: &mut Record, id: i32, vals: &[f32]) -> bool {
    if !idinfo_exists(h, HL_FMT, id) {
        return vals.is_empty();
    }
    let pos = r.fmt.iter().position(|f| f.id == id);
    if vals.is_empty() {
        if let Some(i) = pos {
            r.remove_fmt_at(i);
        }
        return true;
    }
    let nsmpl = h.n_samples();
    r.n_sample = nsmpl;
    let nps = vals.len() / nsmpl;
    let i = match pos {
        Some(i) => i,
        None => {
            let f = r.new_fmt();
            r.fmt.push(f);
            r.fmt.len() - 1
        }
    };
    let f = &mut r.fmt[i];
    f.id = id;
    f.n = nps;
    f.typ = BT_FLOAT;
    f.data.clear();
    for x in vals {
        f.data.extend_from_slice(&x.to_bits().to_le_bytes());
    }
    r.n_fmt = r.fmt.len();
    true
}

/// bcf_update_alleles (rlen is set by finish(), from the packed record, as get_rlen reads it).
pub fn update_alleles(r: &mut Record, als: Vec<Vec<u8>>) {
    r.al_len = als.iter().map(|a| a.len()).collect();
    r.n_allele = als.len();
    r.alleles = als;
}

/// update_alleles to a subset of the record's own alleles: keep[i] is the old index of new allele i (each old
/// allele used once, in increasing order, as mcall's trimming maps them), without copying the strings.
pub fn keep_alleles(r: &mut Record, keep: &[usize]) {
    for (i, &k) in keep.iter().enumerate() {
        if k != i {
            r.alleles.swap(i, k);
        }
    }
    while r.alleles.len() > keep.len() {
        let a = r.alleles.pop().unwrap();
        r.al_pool.push(a);
    }
    r.al_len.clear();
    for a in &r.alleles {
        r.al_len.push(a.len());
    }
    r.n_allele = r.alleles.len();
}

/// bcf1_sync and rlen (get_rlen on the record as it now is).
pub fn finish(h: &Header, r: &mut Record) {
    r.repack();
    r.rlen = h.get_rlen(r);
}

/// bcf_is_snp.
pub fn is_snp(r: &Record) -> bool {
    for a in &r.alleles {
        let c0 = a.first().copied().unwrap_or(0);
        let c1 = a.get(1).copied().unwrap_or(0);
        let c2 = a.get(2).copied().unwrap_or(0);
        if c1 == 0 && c0 != b'*' {
            continue;
        }
        if c0 == b'<' && c1 == b'X' && c2 == b'>' {
            continue;
        }
        if c0 == b'<' && c1 == b'*' && c2 == b'>' {
            continue;
        }
        return false;
    }
    true
}

/// The header ids of the tags call reads and writes (looked up once; -1 when absent).
#[derive(Clone, Copy, Debug)]
pub struct TagIds {
    pub pl: i32,
    pub qs: i32,
    pub ac: i32,
    pub an: i32,
    pub dp4: i32,
    pub mq: i32,
    pub gt: i32,
    pub dp: i32,
    pub end: i32,
    pub min_dp: i32,
    pub gq: i32,
    pub gp: i32,
}

impl TagIds {
    pub fn new(h: &Header) -> TagIds {
        TagIds {
            pl: h.id(b"PL"),
            qs: h.id(b"QS"),
            ac: h.id(b"AC"),
            an: h.id(b"AN"),
            dp4: h.id(b"DP4"),
            mq: h.id(b"MQ"),
            gt: h.id(b"GT"),
            dp: h.id(b"DP"),
            end: h.id(b"END"),
            min_dp: h.id(b"MIN_DP"),
            gq: h.id(b"GQ"),
            gp: h.id(b"GP"),
        }
    }
}
