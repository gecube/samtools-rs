//! htslib 1.25 vcf.c record accessors the callers of bcftools call use: bcf_get_{info,format}_values,
//! bcf_update_{info,format,alleles,genotypes}, on an unpacked Record (fields edited in place; repack before writing).
//! A removed tag is dropped from the list: htslib marks it (vptr/p NULL), which formats and syncs the same.

use super::hdr::*;
use super::rec::*;

/// bcf_hdr_idinfo_exists.
pub fn idinfo_exists(h: &Header, hl: usize, id: i32) -> bool {
    id >= 0 && (h.id_info(id, hl) & 0xf) != 0xf
}

/// bcf_get_info_values as int32 (BCF_HT_INT): the values or the htslib error code (-1 no header line,
/// -2 another type, -3 not in the record).
pub fn get_info_i32(h: &Header, r: &Record, tag: &[u8]) -> Result<Vec<i32>, i32> {
    let id = h.id(tag);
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

/// bcf_get_info_values as float (BCF_HT_REAL); the values' bits (an int-typed record value is an error, -2).
pub fn get_info_f32(h: &Header, r: &Record, tag: &[u8]) -> Result<Vec<f32>, i32> {
    let id = h.id(tag);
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
    let id = h.id(tag);
    if !idinfo_exists(h, HL_FMT, id) {
        return Err(-1);
    }
    let t = type_of(h.id_info(id, HL_FMT));
    if tag == b"GT" {
        if t != HT_STR {
            return Err(-2);
        }
    } else if t != HT_INT {
        return Err(-2);
    }
    let Some(f) = r.fmt.iter().find(|f| f.id == id) else { return Err(-3) };
    let nsmpl = h.n_samples();
    let mut out = Vec::with_capacity(nsmpl * f.n);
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
    Ok(out)
}

/// bcf_update_info: None removes the tag. Returns false when the header lacks it (-1).
pub fn update_info(h: &Header, r: &mut Record, tag: &[u8], vals: Option<InfoVals>) -> bool {
    let id = h.id(tag);
    if !idinfo_exists(h, HL_INFO, id) {
        return false;
    }
    let pos = r.info.iter().position(|f| f.key == id);
    let Some(v) = vals else {
        if let Some(i) = pos {
            r.info.remove(i);
            r.n_info = r.info.len();
        }
        return true;
    };
    let f = match v {
        InfoVals::Int(a) => {
            if a.is_empty() {
                if let Some(i) = pos {
                    r.info.remove(i);
                    r.n_info = r.info.len();
                }
                return true;
            }
            let (d, t) = super::cmd::enc_ints(a);
            InfoField { key: id, typ: t, len: a.len(), data: d }
        }
        InfoVals::Float(a) => {
            if a.is_empty() {
                if let Some(i) = pos {
                    r.info.remove(i);
                    r.n_info = r.info.len();
                }
                return true;
            }
            let mut d = Vec::with_capacity(4 * a.len());
            for x in a {
                d.extend_from_slice(&x.to_bits().to_le_bytes());
            }
            InfoField { key: id, typ: BT_FLOAT, len: a.len(), data: d }
        }
    };
    match pos {
        Some(i) => r.info[i] = f,
        None => r.info.push(f),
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
    let id = h.id(tag);
    if !idinfo_exists(h, HL_FMT, id) {
        return vals.is_empty();
    }
    let pos = r.fmt.iter().position(|f| f.id == id);
    if vals.is_empty() {
        if let Some(i) = pos {
            r.fmt.remove(i);
            r.n_fmt = r.fmt.len();
        }
        return true;
    }
    let nsmpl = h.n_samples();
    r.n_sample = nsmpl;
    let nps = vals.len() / nsmpl;
    let (d, t) = if vals.len() == 1 {
        // bcf_enc_vint with n==1 is bcf_enc_int1: the same type choice
        super::cmd::enc_ints(vals)
    } else {
        super::cmd::enc_ints(vals)
    };
    let f = FmtField { id, typ: t, n: nps, data: d };
    match pos {
        Some(i) => r.fmt[i] = f,
        None => {
            if !r.fmt.is_empty() && tag == b"GT" {
                r.fmt.insert(0, f);
            } else {
                r.fmt.push(f);
            }
        }
    }
    r.n_fmt = r.fmt.len();
    true
}

/// bcf_update_format_float.
pub fn update_format_f32(h: &Header, r: &mut Record, tag: &[u8], vals: &[f32]) -> bool {
    let id = h.id(tag);
    if !idinfo_exists(h, HL_FMT, id) {
        return vals.is_empty();
    }
    let pos = r.fmt.iter().position(|f| f.id == id);
    if vals.is_empty() {
        if let Some(i) = pos {
            r.fmt.remove(i);
            r.n_fmt = r.fmt.len();
        }
        return true;
    }
    let nsmpl = h.n_samples();
    r.n_sample = nsmpl;
    let nps = vals.len() / nsmpl;
    let mut d = Vec::with_capacity(4 * vals.len());
    for x in vals {
        d.extend_from_slice(&x.to_bits().to_le_bytes());
    }
    let f = FmtField { id, typ: BT_FLOAT, n: nps, data: d };
    match pos {
        Some(i) => r.fmt[i] = f,
        None => r.fmt.push(f),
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
