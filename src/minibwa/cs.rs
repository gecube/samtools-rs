//! cs.c: the cs:Z/ds:Z difference strings and MD:Z (map -b).

use crate::align::{CIGAR_DEL, CIGAR_EQ_MATCH, CIGAR_INS, CIGAR_MATCH, CIGAR_N_SKIP, CIGAR_X_MISMATCH};
use crate::format::put_d;
use crate::hit::Hit;

const LC: &[u8] = b"acgtn";
const UC: &[u8] = b"ACGTN";

fn write_indel_ds(s: &mut Vec<u8>, len: i64, seq: &[u8], ll: i64, lr: i64) {
    if ll + lr >= len {
        s.push(b'[');
        for i in 0..len as usize {
            s.push(LC[seq[i] as usize]);
        }
        s.push(b']');
    } else {
        let mut k = 0usize;
        if ll > 0 {
            s.push(b'[');
            for i in 0..ll as usize {
                s.push(LC[seq[k + i] as usize]);
            }
            s.push(b']');
            k += ll as usize;
        }
        for i in 0..(len - lr - ll) as usize {
            s.push(LC[seq[k + i] as usize]);
        }
        k += (len - lr - ll) as usize;
        if lr > 0 {
            s.push(b'[');
            for i in 0..lr as usize {
                s.push(LC[seq[k + i] as usize]);
            }
            s.push(b']');
        }
    }
}

/// mb_write_cs_ds
pub fn write_cs_ds(s: &mut Vec<u8>, tseq: &[u8], qseq: &[u8], r: &Hit, is_ds: bool) {
    let cigar = &r.p.as_ref().unwrap().cigar;
    s.extend_from_slice(if is_ds { b"ds:Z:" } else { b"cs:Z:" });
    let (mut q_len, mut t_len) = (0i32, 0i32);
    for &c in cigar {
        let (op, len) = (c & 0xf, (c >> 4) as i32);
        if op == CIGAR_MATCH || op == CIGAR_EQ_MATCH || op == CIGAR_X_MISMATCH {
            q_len += len;
            t_len += len;
        } else if op == CIGAR_INS {
            q_len += len;
        } else if op == CIGAR_DEL || op == CIGAR_N_SKIP {
            t_len += len;
        }
    }
    let (mut q_off, mut t_off) = (0usize, 0usize);
    for &c in cigar {
        let (op, len) = (c & 0xf, (c >> 4) as usize);
        if op == CIGAR_MATCH || op == CIGAR_EQ_MATCH || op == CIGAR_X_MISMATCH {
            let mut l_tmp = 0;
            for j in 0..len {
                if qseq[q_off + j] != tseq[t_off + j] {
                    if l_tmp > 0 {
                        s.push(b':');
                        put_d(s, l_tmp);
                        l_tmp = 0;
                    }
                    s.push(b'*');
                    s.push(LC[tseq[t_off + j] as usize]);
                    s.push(LC[qseq[q_off + j] as usize]);
                } else {
                    l_tmp += 1;
                }
            }
            if l_tmp > 0 {
                s.push(b':');
                put_d(s, l_tmp);
            }
            q_off += len;
            t_off += len;
        } else if op == CIGAR_INS {
            if is_ds {
                let y = q_off as i64;
                let lenl = len as i64;
                let mut z = 1i64;
                while z <= lenl {
                    if y - z < 0 || qseq[(y + lenl - z) as usize] != qseq[(y - z) as usize] {
                        break;
                    }
                    z += 1;
                }
                let lr = z - 1;
                let mut z = 0i64;
                while z < lenl {
                    if y + lenl + z >= q_len as i64 || qseq[(y + lenl + z) as usize] != qseq[(y + z) as usize] {
                        break;
                    }
                    z += 1;
                }
                let ll = z;
                s.push(b'+');
                write_indel_ds(s, lenl, &qseq[q_off..], ll, lr);
            } else {
                s.push(b'+');
                for j in 0..len {
                    s.push(LC[qseq[q_off + j] as usize]);
                }
            }
            q_off += len;
        } else if op == CIGAR_DEL {
            if is_ds {
                let x = t_off as i64;
                let lenl = len as i64;
                let mut z = 1i64;
                while z <= lenl {
                    if x - z < 0 || tseq[(x + lenl - z) as usize] != tseq[(x - z) as usize] {
                        break;
                    }
                    z += 1;
                }
                let lr = z - 1;
                let mut z = 0i64;
                while z < lenl {
                    if x + lenl + z >= t_len as i64 || tseq[(x + z) as usize] != tseq[(x + lenl + z) as usize] {
                        break;
                    }
                    z += 1;
                }
                let ll = z;
                s.push(b'-');
                write_indel_ds(s, lenl, &tseq[t_off..], ll, lr);
            } else {
                s.push(b'-');
                for j in 0..len {
                    s.push(LC[tseq[t_off + j] as usize]);
                }
            }
            t_off += len;
        } else {
            s.push(b'~');
            s.push(LC[tseq[t_off] as usize]);
            s.push(LC[tseq[t_off + 1] as usize]);
            put_d(s, len as i64);
            s.push(LC[tseq[t_off + len - 2] as usize]);
            s.push(LC[tseq[t_off + len - 1] as usize]);
            t_off += len;
        }
    }
}

/// mb_write_MD
pub fn write_md(s: &mut Vec<u8>, tseq: &[u8], qseq: &[u8], r: &Hit) {
    let cigar = &r.p.as_ref().unwrap().cigar;
    s.extend_from_slice(b"MD:Z:");
    let (mut q_off, mut t_off, mut l_md) = (0usize, 0usize, 0i64);
    for &c in cigar {
        let (op, len) = (c & 0xf, (c >> 4) as usize);
        if op == CIGAR_MATCH || op == CIGAR_EQ_MATCH || op == CIGAR_X_MISMATCH {
            for j in 0..len {
                if qseq[q_off + j] != tseq[t_off + j] {
                    put_d(s, l_md);
                    s.push(UC[tseq[t_off + j] as usize]);
                    l_md = 0;
                } else {
                    l_md += 1;
                }
            }
            q_off += len;
            t_off += len;
        } else if op == CIGAR_INS {
            q_off += len;
        } else if op == CIGAR_DEL {
            put_d(s, l_md);
            s.push(b'^');
            for j in 0..len {
                s.push(UC[tseq[t_off + j] as usize]);
            }
            l_md = 0;
            t_off += len;
        } else if op == CIGAR_N_SKIP {
            t_off += len;
        }
    }
    if l_md > 0 {
        put_d(s, l_md);
    }
}
