//! format.c: the SAM header (@SQ from the index, the escaped @RG line, @PG with the command line) and SAM records
//! (flags, mate fields, SA:Z, XA:Z, MC:Z/MQ:i).

use crate::hit::Hit;
use crate::kseq::BSeq;
use crate::l2b::L2b;
use crate::opt::{Opt, F_2ND_SEQ, F_COPY_COMMENT, F_SUPP_SOFT};
use crate::util::COMP;

const CIGAR_STR: &[u8] = b"MIDNSHP=XB";

/// Up to the first NUL: the C prints these with %s.
#[inline]
pub fn cs(s: &[u8]) -> &[u8] {
    match s.iter().position(|&c| c == 0) {
        Some(k) => &s[..k],
        None => s,
    }
}

#[inline]
pub fn put_i64(s: &mut Vec<u8>, x: i64) {
    let mut buf = [0u8; 24];
    let mut i = buf.len();
    let neg = x < 0;
    let mut u = if neg { (x as i128).unsigned_abs() as u64 } else { x as u64 };
    loop {
        i -= 1;
        buf[i] = b'0' + (u % 10) as u8;
        u /= 10;
        if u == 0 {
            break;
        }
    }
    if neg {
        i -= 1;
        buf[i] = b'-';
    }
    s.extend_from_slice(&buf[i..]);
}

/// %d of an int (the C passes some 64-bit values to %d: their low 32 bits are printed)
#[inline]
pub fn put_d(s: &mut Vec<u8>, x: i64) {
    put_i64(s, x as i32 as i64);
}

#[inline]
fn put_u(s: &mut Vec<u8>, x: u32) {
    put_i64(s, x as i64);
}

/// mb_escape: \t \n \r \\ unescaped; a backslash before anything else is dropped with it.
pub fn escape(s: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len());
    let mut i = 0;
    while i < s.len() && s[i] != 0 {
        if s[i] == b'\\' {
            i += 1;
            match s.get(i).copied().unwrap_or(0) {
                b't' => out.push(b'\t'),
                b'n' => out.push(b'\n'),
                b'r' => out.push(b'\r'),
                b'\\' => out.push(b'\\'),
                0 => break,
                _ => {}
            }
        } else {
            out.push(s[i]);
        }
        i += 1;
    }
    out
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    if n.is_empty() {
        return Some(0);
    }
    h.windows(n.len()).position(|w| w == n)
}

/// sam_write_rg_line: Ok(RG ID) or Err after the C's message.
fn write_rg_line(out: &mut Vec<u8>, s: &[u8]) -> Result<Vec<u8>, ()> {
    let s = cs(s);
    if find(s, b"@RG") != Some(0) {
        eprintln!("[ERROR] the read group line is not started with @RG");
        return Err(());
    }
    if s.contains(&b'\t') {
        eprintln!("[ERROR] the read group line contained literal <tab> characters -- replace with escaped tabs: \\t");
        return Err(());
    }
    let rg = escape(s);
    let p = match find(&rg, b"\tID:") {
        Some(p) => p + 4,
        None => {
            eprintln!("[ERROR] no ID within the read group line");
            return Err(());
        }
    };
    let mut q = p;
    while q < rg.len() && rg[q] != 0 && rg[q] != b'\t' && rg[q] != b'\n' {
        q += 1;
    }
    if q - p + 1 > 256 {
        eprintln!("[ERROR] @RG:ID is longer than 255 characters");
        return Err(());
    }
    let id = rg[p..q].to_vec();
    out.extend_from_slice(cs(&rg));
    out.push(b'\n');
    Ok(id)
}

/// mb_fmt_sam_hdr; the RG ID (empty without -R), or Err when the @RG line is bad.
pub fn sam_hdr(out: &mut Vec<u8>, l2b: &L2b, rg: Option<&[u8]>, ver: &str, argv: &[Vec<u8>]) -> Result<Vec<u8>, ()> {
    out.clear();
    out.extend_from_slice(b"@HD\tVN:1.6\tSO:unsorted\tGO:query\n");
    for c in &l2b.ctg {
        out.extend_from_slice(b"@SQ\tSN:");
        out.extend_from_slice(cs(&c.name));
        out.extend_from_slice(b"\tLN:");
        put_i64(out, c.len as i64);
        out.push(b'\n');
    }
    let mut ret = Ok(Vec::new());
    if let Some(r) = rg {
        ret = write_rg_line(out, r);
    }
    out.extend_from_slice(b"@PG\tID:minibwa\tPN:minibwa\tVN:");
    out.extend_from_slice(ver.as_bytes());
    if argv.len() > 1 {
        out.extend_from_slice(b"\tCL:minibwa");
        for a in argv {
            out.push(b' ');
            out.extend_from_slice(cs(a));
        }
    }
    out.push(b'\n');
    ret
}

fn write_sq(s: &mut Vec<u8>, seq: &[u8], rev: bool, comp: bool) {
    if rev {
        s.reserve(seq.len());
        for &c in seq.iter().rev() {
            s.push(if c < 128 && comp { COMP[c as usize] } else { c });
        }
    } else {
        s.extend_from_slice(seq);
    }
}

fn get_sam_pri(h: &[Hit]) -> Option<&Hit> {
    let r = h.iter().find(|x| x.sam_pri);
    if r.is_none() && !h.is_empty() {
        crate::util::die_abort();
    }
    r
}

fn write_sam_cigar(s: &mut Vec<u8>, sam_flag: i32, qlen: i32, r: &Hit, opt_flag: u64) {
    match &r.p {
        None => s.push(b'*'),
        Some(p) => {
            let c0 = (if r.rev { qlen - r.qe } else { r.qs }) as u32;
            let c1 = (if r.rev { r.qs } else { qlen - r.qe }) as u32;
            let hard = ((sam_flag & 0x800) != 0 || ((sam_flag & 0x100) != 0 && (opt_flag & F_2ND_SEQ) != 0)) && (opt_flag & F_SUPP_SOFT) == 0;
            let clip_char = if hard { b'H' } else { b'S' };
            if !(c0 < qlen as u32 && c1 < qlen as u32) {
                crate::util::die_abort();
            }
            if c0 != 0 {
                put_d(s, c0 as i64);
                s.push(clip_char);
            }
            for &c in &p.cigar {
                put_u(s, c >> 4);
                s.push(CIGAR_STR[(c & 0xf) as usize]);
            }
            if c1 != 0 {
                put_d(s, c1 as i64);
                s.push(clip_char);
            }
        }
    }
}

#[inline]
fn write_tags(s: &mut Vec<u8>, p: &Hit) {
    let x = p.p.as_ref().unwrap();
    let nm = p.blen - p.mlen + x.n_ambi as i32;
    s.extend_from_slice(b"\tNM:i:");
    put_d(s, nm as i64);
    s.extend_from_slice(b"\tAS:i:");
    put_d(s, x.dp_score as i64);
    s.extend_from_slice(b"\tms:i:");
    put_d(s, x.dp_max0 as i64);
    s.extend_from_slice(b"\tmd:i:");
    put_d(s, (x.dp_max - x.dp_max2) as i64);
}

/// mb_fmt_sam: one SAM line for hit `hit_idx` of segment seg_idx (or the read unmapped when hit_idx < 0).
#[allow(clippy::too_many_arguments)]
pub fn fmt_sam(s: &mut Vec<u8>, l2b: &L2b, t: &BSeq, hits: &[Vec<Hit>], hit_idx: i32, opt: &Opt, seg_idx: usize, mate_qlen: i32, rg_id: &[u8]) {
    let n_seg = hits.len();
    let h = &hits[seg_idx];
    let n_h = h.len();
    let r: Option<&Hit> = if n_h > 0 && hit_idx >= 0 && (hit_idx as usize) < n_h { Some(&h[hit_idx as usize]) } else { None };
    if !(n_seg == 1 || n_seg == 2) {
        crate::util::die_abort();
    }
    let r_next: Option<&Hit> = if n_seg > 1 { get_sam_pri(&hits[(seg_idx + 1) % n_seg]) } else { None };
    let r_prev = r_next;
    let l_seq = t.seq.len() as i32;
    s.extend_from_slice(cs(&t.name));
    let mut flag: i32 = if n_seg > 1 { 0x1 } else { 0 };
    match r {
        None => flag |= 0x4,
        Some(r) => {
            if r.rev {
                flag |= 0x10;
            }
            if r.parent != r.id {
                flag |= 0x100;
            } else if !r.sam_pri {
                flag |= 0x800;
            }
        }
    }
    if n_seg > 1 {
        if r.map(|x| x.proper_pair).unwrap_or(false) {
            flag |= 0x2;
        }
        if seg_idx == 0 {
            flag |= 0x40;
        } else if seg_idx == n_seg - 1 {
            flag |= 0x80;
        }
        match r_next {
            None => flag |= 0x8,
            Some(n) => {
                if n.rev {
                    flag |= 0x20;
                }
            }
        }
    }
    s.push(b'\t');
    put_d(s, flag as i64);
    let (mut this_tid, mut this_pos): (i64, i32) = (-1, -1);
    match r {
        None => {
            if let Some(p) = r_prev {
                this_tid = p.tid;
                this_pos = p.ts as i32;
                s.push(b'\t');
                s.extend_from_slice(cs(&l2b.ctg[this_tid as usize].name));
                s.push(b'\t');
                put_d(s, this_pos as i64 + 1);
                s.extend_from_slice(b"\t0\t*");
            } else {
                s.extend_from_slice(b"\t*\t0\t0\t*");
            }
        }
        Some(r) => {
            this_tid = r.tid;
            this_pos = r.ts as i32;
            s.push(b'\t');
            s.extend_from_slice(cs(&l2b.ctg[r.tid as usize].name));
            s.push(b'\t');
            put_d(s, r.ts + 1);
            s.push(b'\t');
            put_d(s, r.mapq as i64);
            s.push(b'\t');
            write_sam_cigar(s, flag, l_seq, r, opt.flag);
        }
    }
    if n_seg > 1 {
        let mut tlen: i32 = 0;
        if this_tid >= 0 && r_next.is_some() {
            let rn = r_next.unwrap();
            if this_tid == rn.tid {
                if let Some(r) = r {
                    let this_pos5 = if r.rev { (r.te - 1) as i32 } else { this_pos };
                    let next_pos5 = if rn.rev { (rn.te - 1) as i32 } else { rn.ts as i32 };
                    tlen = next_pos5.wrapping_sub(this_pos5);
                }
                s.extend_from_slice(b"\t=\t");
            } else {
                s.push(b'\t');
                s.extend_from_slice(cs(&l2b.ctg[rn.tid as usize].name));
                s.push(b'\t');
            }
            put_d(s, rn.ts + 1);
            s.push(b'\t');
        } else if let Some(rn) = r_next {
            s.push(b'\t');
            s.extend_from_slice(cs(&l2b.ctg[rn.tid as usize].name));
            s.push(b'\t');
            put_d(s, rn.ts + 1);
            s.push(b'\t');
        } else if this_tid >= 0 {
            let rp = get_sam_pri(h).unwrap();
            if r.unwrap().tid == rp.tid {
                s.extend_from_slice(b"\t=\t");
            } else {
                s.push(b'\t');
                s.extend_from_slice(cs(&l2b.ctg[rp.tid as usize].name));
                s.push(b'\t');
            }
            put_d(s, rp.ts + 1);
            s.push(b'\t');
        } else {
            s.extend_from_slice(b"\t*\t0\t");
        }
        if tlen > 0 {
            tlen += 1;
        } else if tlen < 0 {
            tlen -= 1;
        }
        put_d(s, tlen as i64);
        s.push(b'\t');
    } else {
        s.extend_from_slice(b"\t*\t0\t0\t");
    }
    let qual = t.qual.as_deref();
    match r {
        None => {
            write_sq(s, &t.seq, false, false);
            s.push(b'\t');
            match qual {
                Some(q) => write_sq(s, &q[..t.seq.len()], false, false),
                None => s.push(b'*'),
            }
        }
        Some(r) => {
            if flag & 0x900 == 0 || opt.flag & F_SUPP_SOFT != 0 {
                write_sq(s, &t.seq, r.rev, r.rev);
                s.push(b'\t');
                match qual {
                    Some(q) => write_sq(s, &q[..t.seq.len()], r.rev, false),
                    None => s.push(b'*'),
                }
            } else if flag & 0x100 != 0 && opt.flag & F_2ND_SEQ == 0 {
                s.extend_from_slice(b"*\t*");
            } else {
                let (a, b) = (r.qs as usize, r.qe as usize);
                write_sq(s, &t.seq[a..b], r.rev, r.rev);
                s.push(b'\t');
                match qual {
                    Some(q) => write_sq(s, &q[a..b], r.rev, false),
                    None => s.push(b'*'),
                }
            }
        }
    }
    if !rg_id.is_empty() {
        s.extend_from_slice(b"\tRG:Z:");
        s.extend_from_slice(rg_id);
    }
    if let Some(r) = r {
        write_tags(s, r);
        if n_seg > 1 && mate_qlen > 0 {
            if let Some(rn) = r_next {
                if rn.p.as_ref().map(|p| !p.cigar.is_empty()).unwrap_or(false) {
                    s.extend_from_slice(b"\tMC:Z:");
                    write_sam_cigar(s, 0, mate_qlen, rn, opt.flag);
                    s.extend_from_slice(b"\tMQ:i:");
                    put_d(s, rn.mapq as i64);
                }
            }
        }
        let rp = r.p.as_ref().unwrap();
        if rp.cs {
            s.push(b'\t');
            s.extend_from_slice(cs(&rp.cs_str));
        }
        let ri = hit_idx as usize;
        if r.parent == r.id && n_h > 1 {
            let n_sa = (0..n_h).filter(|&i| i != ri && h[i].parent == h[i].id && h[i].p.is_some()).count();
            if n_sa > 0 {
                s.extend_from_slice(b"\tSA:Z:");
                for (i, q) in h.iter().enumerate() {
                    if i == ri || q.parent != q.id || q.p.is_none() {
                        continue;
                    }
                    let (l_m, mut l_i, mut l_d);
                    (l_i, l_d) = (0i32, 0i32);
                    let (ql, tl) = (q.qe - q.qs, (q.te - q.ts) as i32);
                    if (ql as i64) < q.te - q.ts {
                        l_m = ql;
                        l_d = tl - l_m;
                    } else {
                        l_m = tl;
                        l_i = ql - l_m;
                    }
                    let clip5 = if q.rev { l_seq - q.qe } else { q.qs };
                    let clip3 = if q.rev { q.qs } else { l_seq - q.qe };
                    s.extend_from_slice(cs(&l2b.ctg[q.tid as usize].name));
                    s.push(b',');
                    put_d(s, q.ts + 1);
                    s.push(b',');
                    s.push(if q.rev { b'-' } else { b'+' });
                    s.push(b',');
                    for (v, c) in [(clip5, b'S'), (l_m, b'M'), (l_i, b'I'), (l_d, b'D'), (clip3, b'S')] {
                        if v != 0 {
                            put_d(s, v as i64);
                            s.push(c);
                        }
                    }
                    s.push(b',');
                    put_d(s, q.mapq as i64);
                    s.push(b',');
                    put_d(s, (q.blen - q.mlen + q.p.as_ref().unwrap().n_ambi as i32) as i64);
                    s.push(b';');
                }
            }
            if opt.xa_max > 0 {
                let thr = opt.out_s as f64 * rp.dp_max as f64;
                let ok = |i: usize| i != ri && h[i].parent == ri as i32 && h[i].p.as_ref().unwrap().dp_max as f64 >= thr;
                let n_xa = (0..n_h).filter(|&i| ok(i)).count() as i32;
                if n_xa > 0 {
                    s.extend_from_slice(b"\tn2:i:");
                    put_d(s, n_xa as i64);
                }
                if n_xa > 0 && n_xa <= opt.xa_max {
                    s.extend_from_slice(b"\tXA:Z:");
                    for i in 0..n_h {
                        if ok(i) {
                            let q = &h[i];
                            s.extend_from_slice(cs(&l2b.ctg[q.tid as usize].name));
                            s.push(b',');
                            s.push(if q.rev { b'-' } else { b'+' });
                            put_d(s, q.ts + 1);
                            s.push(b',');
                            write_sam_cigar(s, 0, l_seq, q, opt.flag);
                            s.push(b',');
                            put_d(s, (q.blen - q.mlen + q.p.as_ref().unwrap().n_ambi as i32) as i64);
                            s.push(b';');
                        }
                    }
                }
            }
        }
    }
    if opt.flag & F_COPY_COMMENT != 0 {
        if let Some(c) = &t.comment {
            s.push(b'\t');
            s.extend_from_slice(cs(c));
        }
    }
    s.push(b'\n');
}
