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

/// write_sam_cigar's clips: (5' clip, 3' clip, 'S' or 'H'), or None for "*" (no base alignment).
fn cigar_clips(sam_flag: i32, qlen: i32, r: &Hit, opt_flag: u64) -> Option<(u32, u32, u8)> {
    r.p.as_ref()?;
    let c0 = (if r.rev { qlen - r.qe } else { r.qs }) as u32;
    let c1 = (if r.rev { r.qs } else { qlen - r.qe }) as u32;
    let hard = ((sam_flag & 0x800) != 0 || ((sam_flag & 0x100) != 0 && (opt_flag & F_2ND_SEQ) != 0)) && (opt_flag & F_SUPP_SOFT) == 0;
    if !(c0 < qlen as u32 && c1 < qlen as u32) {
        crate::util::die_abort();
    }
    Some((c0, c1, if hard { b'H' } else { b'S' }))
}

fn write_sam_cigar(s: &mut Vec<u8>, sam_flag: i32, qlen: i32, r: &Hit, opt_flag: u64) {
    match cigar_clips(sam_flag, qlen, r, opt_flag) {
        None => s.push(b'*'),
        Some((c0, c1, clip)) => put_cigar(s, c0, &r.p.as_ref().unwrap().cigar, c1, clip),
    }
}

fn put_cigar(s: &mut Vec<u8>, c0: u32, ops: &[u32], c1: u32, clip: u8) {
    if c0 != 0 {
        put_d(s, c0 as i64);
        s.push(clip);
    }
    for &c in ops {
        put_u(s, c >> 4);
        s.push(CIGAR_STR[(c & 0xf) as usize]);
    }
    if c1 != 0 {
        put_d(s, c1 as i64);
        s.push(clip);
    }
}

/// Where fmt_rec puts a record's fields, in SAM's order: the SAM line (SamLine), or a BAM record built as samtools'
/// sam_parse1 builds it from that line (crate::bamrec::BamRecs, for `--rs-output-fmt bam`). Numbers come as the C
/// passes them to %d: the writer takes their low 32 bits.
pub trait RecOut {
    fn qname(&mut self, name: &[u8]);
    fn flag(&mut self, flag: i32);
    /// RNAME (tid < 0: "*"), POS as printed (1-based), MAPQ.
    fn place(&mut self, tid: i64, pos1: i64, mapq: i64);
    /// CIGAR: None for "*", else the clips and the alignment's operations.
    fn cigar(&mut self, c: Option<(u32, &[u32], u32, u8)>);
    /// RNEXT (mtid < 0: "*" with PNEXT 0; `same`: "="), PNEXT as printed, TLEN.
    fn mate(&mut self, mtid: i64, same: bool, mpos1: i64, tlen: i32);
    /// SEQ and QUAL: `seq` reversed when `rev` (complemented when `comp`), QUAL reversed alike or "*" when None.
    fn seq_qual(&mut self, seq: &[u8], rev: bool, comp: bool, qual: Option<&[u8]>);
    /// SEQ and QUAL both "*".
    fn seq_qual_star(&mut self);
    /// An XX:i: field.
    fn tag_i(&mut self, tag: &[u8; 2], v: i64);
    /// An XX:Z: field: its value is appended to the buffer returned, then tag_z_end.
    fn tag_z(&mut self, tag: &[u8; 2]) -> &mut Vec<u8>;
    fn tag_z_end(&mut self);
    /// Text the C appends after a tab as it is (the cs/ds/MD string, a FASTQ comment): SAM fields of their own.
    fn aux_text(&mut self, text: &[u8]);
    fn end(&mut self);
}

/// The SAM line, as mb_fmt_sam writes it.
pub struct SamLine<'a> {
    pub s: &'a mut Vec<u8>,
    pub l2b: &'a L2b,
}

impl RecOut for SamLine<'_> {
    #[inline]
    fn qname(&mut self, name: &[u8]) {
        self.s.extend_from_slice(name);
    }
    #[inline]
    fn flag(&mut self, flag: i32) {
        self.s.push(b'\t');
        put_d(self.s, flag as i64);
    }
    #[inline]
    fn place(&mut self, tid: i64, pos1: i64, mapq: i64) {
        if tid < 0 {
            self.s.extend_from_slice(b"\t*\t0\t0\t");
            return;
        }
        self.s.push(b'\t');
        self.s.extend_from_slice(cs(&self.l2b.ctg[tid as usize].name));
        self.s.push(b'\t');
        put_d(self.s, pos1);
        self.s.push(b'\t');
        put_d(self.s, mapq);
        self.s.push(b'\t');
    }
    #[inline]
    fn cigar(&mut self, c: Option<(u32, &[u32], u32, u8)>) {
        match c {
            None => self.s.push(b'*'),
            Some((c0, ops, c1, clip)) => put_cigar(self.s, c0, ops, c1, clip),
        }
    }
    #[inline]
    fn mate(&mut self, mtid: i64, same: bool, mpos1: i64, tlen: i32) {
        if mtid < 0 {
            self.s.extend_from_slice(b"\t*\t0\t");
        } else {
            if same {
                self.s.extend_from_slice(b"\t=\t");
            } else {
                self.s.push(b'\t');
                self.s.extend_from_slice(cs(&self.l2b.ctg[mtid as usize].name));
                self.s.push(b'\t');
            }
            put_d(self.s, mpos1);
            self.s.push(b'\t');
        }
        put_d(self.s, tlen as i64);
        self.s.push(b'\t');
    }
    #[inline]
    fn seq_qual(&mut self, seq: &[u8], rev: bool, comp: bool, qual: Option<&[u8]>) {
        write_sq(self.s, seq, rev, comp);
        self.s.push(b'\t');
        match qual {
            Some(q) => write_sq(self.s, q, rev, false),
            None => self.s.push(b'*'),
        }
    }
    #[inline]
    fn seq_qual_star(&mut self) {
        self.s.extend_from_slice(b"*\t*");
    }
    #[inline]
    fn tag_i(&mut self, tag: &[u8; 2], v: i64) {
        self.s.push(b'\t');
        self.s.extend_from_slice(tag);
        self.s.extend_from_slice(b":i:");
        put_d(self.s, v);
    }
    #[inline]
    fn tag_z(&mut self, tag: &[u8; 2]) -> &mut Vec<u8> {
        self.s.push(b'\t');
        self.s.extend_from_slice(tag);
        self.s.extend_from_slice(b":Z:");
        self.s
    }
    #[inline]
    fn tag_z_end(&mut self) {}
    #[inline]
    fn aux_text(&mut self, text: &[u8]) {
        self.s.push(b'\t');
        self.s.extend_from_slice(text);
    }
    #[inline]
    fn end(&mut self) {
        self.s.push(b'\n');
    }
}

#[inline]
fn write_tags<W: RecOut>(w: &mut W, p: &Hit) {
    let x = p.p.as_ref().unwrap();
    w.tag_i(b"NM", (p.blen - p.mlen + x.n_ambi as i32) as i64);
    w.tag_i(b"AS", x.dp_score as i64);
    w.tag_i(b"ms", x.dp_max0 as i64);
    w.tag_i(b"md", (x.dp_max - x.dp_max2) as i64);
}

/// mb_fmt_sam: the record for hit `hit_idx` of segment seg_idx (or the read unmapped when hit_idx < 0), field by
/// field into `w`: SamLine writes the C's SAM line, bamrec::BamRecs the BAM record samtools makes of it.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn fmt_rec<W: RecOut>(w: &mut W, l2b: &L2b, t: &BSeq, hits: &[Vec<Hit>], hit_idx: i32, opt: &Opt, seg_idx: usize, mate_qlen: i32, rg_id: &[u8]) {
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
    w.qname(cs(&t.name));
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
    w.flag(flag);
    let (mut this_tid, mut this_pos): (i64, i32) = (-1, -1);
    match r {
        None => {
            if let Some(p) = r_prev {
                this_tid = p.tid;
                this_pos = p.ts as i32;
                w.place(this_tid, this_pos as i64 + 1, 0);
            } else {
                w.place(-1, 0, 0);
            }
            w.cigar(None);
        }
        Some(r) => {
            this_tid = r.tid;
            this_pos = r.ts as i32;
            w.place(r.tid, r.ts + 1, r.mapq as i64);
            w.cigar(cigar_clips(flag, l_seq, r, opt.flag).map(|(c0, c1, clip)| (c0, r.p.as_ref().unwrap().cigar.as_slice(), c1, clip)));
        }
    }
    if n_seg > 1 {
        let mut tlen: i32 = 0;
        let (mtid, same, mpos1);
        if this_tid >= 0 && r_next.is_some() {
            let rn = r_next.unwrap();
            if this_tid == rn.tid {
                if let Some(r) = r {
                    let this_pos5 = if r.rev { (r.te - 1) as i32 } else { this_pos };
                    let next_pos5 = if rn.rev { (rn.te - 1) as i32 } else { rn.ts as i32 };
                    tlen = next_pos5.wrapping_sub(this_pos5);
                }
            }
            (mtid, same, mpos1) = (rn.tid, this_tid == rn.tid, rn.ts + 1);
        } else if let Some(rn) = r_next {
            (mtid, same, mpos1) = (rn.tid, false, rn.ts + 1);
        } else if this_tid >= 0 {
            let rp = get_sam_pri(h).unwrap();
            (mtid, same, mpos1) = (rp.tid, r.unwrap().tid == rp.tid, rp.ts + 1);
        } else {
            (mtid, same, mpos1) = (-1, false, 0);
        }
        if tlen > 0 {
            tlen += 1;
        } else if tlen < 0 {
            tlen -= 1;
        }
        w.mate(mtid, same, mpos1, tlen);
    } else {
        w.mate(-1, false, 0, 0);
    }
    let qual = t.qual.as_deref();
    match r {
        None => w.seq_qual(&t.seq, false, false, qual.map(|q| &q[..t.seq.len()])),
        Some(r) => {
            if flag & 0x900 == 0 || opt.flag & F_SUPP_SOFT != 0 {
                w.seq_qual(&t.seq, r.rev, r.rev, qual.map(|q| &q[..t.seq.len()]));
            } else if flag & 0x100 != 0 && opt.flag & F_2ND_SEQ == 0 {
                w.seq_qual_star();
            } else {
                let (a, b) = (r.qs as usize, r.qe as usize);
                w.seq_qual(&t.seq[a..b], r.rev, r.rev, qual.map(|q| &q[a..b]));
            }
        }
    }
    if !rg_id.is_empty() {
        w.tag_z(b"RG").extend_from_slice(rg_id);
        w.tag_z_end();
    }
    if let Some(r) = r {
        write_tags(w, r);
        if n_seg > 1 && mate_qlen > 0 {
            if let Some(rn) = r_next {
                if rn.p.as_ref().map(|p| !p.cigar.is_empty()).unwrap_or(false) {
                    write_sam_cigar(w.tag_z(b"MC"), 0, mate_qlen, rn, opt.flag);
                    w.tag_z_end();
                    w.tag_i(b"MQ", rn.mapq as i64);
                }
            }
        }
        let rp = r.p.as_ref().unwrap();
        if rp.cs {
            w.aux_text(cs(&rp.cs_str));
        }
        let ri = hit_idx as usize;
        if r.parent == r.id && n_h > 1 {
            let n_sa = (0..n_h).filter(|&i| i != ri && h[i].parent == h[i].id && h[i].p.is_some()).count();
            if n_sa > 0 {
                let s = w.tag_z(b"SA");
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
                w.tag_z_end();
            }
            if opt.xa_max > 0 {
                let thr = opt.out_s as f64 * rp.dp_max as f64;
                let ok = |i: usize| i != ri && h[i].parent == ri as i32 && h[i].p.as_ref().unwrap().dp_max as f64 >= thr;
                let n_xa = (0..n_h).filter(|&i| ok(i)).count() as i32;
                if n_xa > 0 {
                    w.tag_i(b"n2", n_xa as i64);
                }
                if n_xa > 0 && n_xa <= opt.xa_max {
                    let s = w.tag_z(b"XA");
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
                    w.tag_z_end();
                }
            }
        }
    }
    if opt.flag & F_COPY_COMMENT != 0 {
        if let Some(c) = &t.comment {
            w.aux_text(cs(c));
        }
    }
    w.end();
}
