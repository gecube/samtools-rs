//! sam_format1_append and sam_format_aux1 (htslib sam.c / sam.h), byte for byte.
//! findings/noodles-sam-float-format.md: noodles-sam renders f/B:f values differently (and refuses
//! tag names outside [A-Za-z][A-Za-z0-9], CIGAR op 9 'B'; see findings/GAPS.md), so records are
//! formatted from the raw BAM bytes here.

use crate::bam::{Header, Record};
use crate::numfmt::{put_g, put_i64, put_kputd, put_u64};

const CIGAR_CHR: &[u8; 16] = b"MIDNSHP=XB??????";
const SEQ_NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

#[inline]
fn le16(d: &[u8], o: usize) -> u16 {
    u16::from_le_bytes([d[o], d[o + 1]])
}
#[inline]
fn le32(d: &[u8], o: usize) -> u32 {
    u32::from_le_bytes([d[o], d[o + 1], d[o + 2], d[o + 3]])
}

/// Appends one SAM line (without the newline) to `out`. On corrupt aux data returns Err and
/// leaves `out` truncated to its length on entry.
pub fn format1(h: &Header, b: &Record, out: &mut Vec<u8>) -> Result<(), ()> {
    let start = out.len();
    let d = &b.data;
    out.extend_from_slice(&d[..b.qname_len()]);
    out.push(b'\t');
    put_u64(out, b.flag as u64);
    out.push(b'\t');
    if b.tid >= 0 {
        out.extend_from_slice(&h.names[b.tid as usize]);
        out.push(b'\t');
    } else {
        out.extend_from_slice(b"*\t");
    }
    put_i64(out, b.pos + 1);
    out.push(b'\t');
    put_u64(out, b.qual as u64);
    out.push(b'\t');
    if b.n_cigar > 0 {
        let co = b.cigar_off();
        for i in 0..b.n_cigar as usize {
            let c = le32(d, co + 4 * i);
            put_u64(out, (c >> 4) as u64);
            out.push(CIGAR_CHR[(c & 0xf) as usize]);
        }
    } else {
        out.push(b'*');
    }
    out.push(b'\t');
    if b.mtid < 0 {
        out.extend_from_slice(b"*\t");
    } else if b.mtid == b.tid {
        out.extend_from_slice(b"=\t");
    } else {
        out.extend_from_slice(&h.names[b.mtid as usize]);
        out.push(b'\t');
    }
    put_i64(out, b.mpos + 1);
    out.push(b'\t');
    put_i64(out, b.isize);
    out.push(b'\t');
    if b.l_qseq > 0 {
        let n = b.l_qseq as usize;
        let so = b.seq_off();
        out.reserve(2 * n + 2);
        for i in 0..n {
            let byte = d[so + (i >> 1)];
            let v = if i & 1 == 0 { byte >> 4 } else { byte & 0xf };
            out.push(SEQ_NT16[v as usize]);
        }
        out.push(b'\t');
        let qo = b.qual_off();
        if d[qo] == 0xff {
            out.push(b'*');
        } else {
            out.extend(d[qo..qo + n].iter().map(|&q| q.wrapping_add(33)));
        }
    } else {
        out.extend_from_slice(b"*\t*");
    }
    let end = d.len();
    let mut s = b.aux_off();
    while end as isize - s as isize >= 4 {
        out.push(b'\t');
        match format_aux1(d, s, end, out) {
            Some(n) => s = n,
            None => {
                eprintln!(
                    "[E::sam_format1] Corrupted aux data for read {} flag {}",
                    String::from_utf8_lossy(&d[..b.qname_len()]),
                    b.flag
                );
                out.truncate(start);
                return Err(());
            }
        }
    }
    Ok(())
}

/// sam_format_aux1: `key` at d[k], type at d[k+2], value from d[k+3]. Returns the offset after
/// the value, None on bad aux.
pub fn format_aux1(d: &[u8], k: usize, end: usize, out: &mut Vec<u8>) -> Option<usize> {
    let ty = d[k + 2];
    let mut s = k + 3;
    out.extend_from_slice(&d[k..k + 2]);
    out.push(b':');
    let left = |s: usize| end as isize - s as isize;
    match ty {
        b'C' => {
            out.extend_from_slice(b"i:");
            put_u64(out, d[s] as u64);
            s += 1;
        }
        b'c' => {
            out.extend_from_slice(b"i:");
            put_i64(out, d[s] as i8 as i64);
            s += 1;
        }
        b'S' => {
            if left(s) < 2 {
                return None;
            }
            out.extend_from_slice(b"i:");
            put_u64(out, le16(d, s) as u64);
            s += 2;
        }
        b's' => {
            if left(s) < 2 {
                return None;
            }
            out.extend_from_slice(b"i:");
            put_i64(out, le16(d, s) as i16 as i64);
            s += 2;
        }
        b'I' => {
            if left(s) < 4 {
                return None;
            }
            out.extend_from_slice(b"i:");
            put_u64(out, le32(d, s) as u64);
            s += 4;
        }
        b'i' => {
            if left(s) < 4 {
                return None;
            }
            out.extend_from_slice(b"i:");
            put_i64(out, le32(d, s) as i32 as i64);
            s += 4;
        }
        b'A' => {
            out.extend_from_slice(b"A:");
            out.push(d[s]);
            s += 1;
        }
        b'f' => {
            if left(s) < 4 {
                return None;
            }
            out.extend_from_slice(b"f:");
            put_g(out, f32::from_bits(le32(d, s)) as f64);
            s += 4;
        }
        b'd' => {
            if left(s) < 8 {
                return None;
            }
            out.extend_from_slice(b"d:");
            let v = u64::from_le_bytes(d[s..s + 8].try_into().unwrap());
            put_g(out, f64::from_bits(v));
            s += 8;
        }
        b'Z' | b'H' => {
            out.push(ty);
            out.push(b':');
            let st = s;
            while s < end && d[s] != 0 {
                s += 1;
            }
            out.extend_from_slice(&d[st..s]);
            if s >= end {
                return None;
            }
            s += 1;
        }
        b'B' => {
            let sub = d[s];
            s += 1;
            let sz: usize = match sub {
                b'A' | b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => 0,
            };
            if sz == 0 || left(s) < 4 {
                return None;
            }
            let n = le32(d, s) as usize;
            s += 4;
            if (end - s) / sz < n {
                return None;
            }
            out.extend_from_slice(b"B:");
            out.push(sub);
            match sub {
                b'c' => {
                    for _ in 0..n {
                        out.push(b',');
                        put_i64(out, d[s] as i8 as i64);
                        s += 1;
                    }
                }
                b'C' => {
                    for _ in 0..n {
                        out.push(b',');
                        put_u64(out, d[s] as u64);
                        s += 1;
                    }
                }
                b's' => {
                    for _ in 0..n {
                        out.push(b',');
                        put_i64(out, le16(d, s) as i16 as i64);
                        s += 2;
                    }
                }
                b'S' => {
                    for _ in 0..n {
                        out.push(b',');
                        put_u64(out, le16(d, s) as u64);
                        s += 2;
                    }
                }
                b'i' => {
                    for _ in 0..n {
                        out.push(b',');
                        put_i64(out, le32(d, s) as i32 as i64);
                        s += 4;
                    }
                }
                b'I' => {
                    for _ in 0..n {
                        out.push(b',');
                        put_u64(out, le32(d, s) as u64);
                        s += 4;
                    }
                }
                b'f' => {
                    for _ in 0..n {
                        out.push(b',');
                        put_kputd(out, f32::from_bits(le32(d, s)) as f64);
                        s += 4;
                    }
                }
                // 'A' passes the size check but has no printer: bad aux.
                _ => return None,
            }
        }
        _ => return None,
    }
    Some(s)
}
