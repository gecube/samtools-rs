//! The reference CRAM output builds from the reads when it has none (embed_ref=2): htslib's
//! cram_generate_reference and its helpers in cram_encode.c. MD:Z gives the reference bases directly; elsewhere the
//! majority base of the reads' SEQ (by CIGAR) is taken, capped at 255 reads a position.

use crate::bam::Record;

const MAX_HIST: u8 = u8::MAX;

/// The growing reference and its base histograms (hist[6] = {A C G T N total}), positions from `start`.
struct Gen {
    r: Vec<u8>,
    hist: Vec<[u8; 6]>,
    start: i64,
    end: i64,
    end_alloc: i64,
}

impl Gen {
    /// extend_ref: room up to `pos`; Err as htslib's negative returns.
    fn extend(&mut self, pos: i64) -> Result<(), ()> {
        if self.end < pos && pos < self.end_alloc {
            self.end = pos;
        }
        if pos < self.start {
            return Err(());
        }
        if pos < self.end_alloc {
            return Ok(());
        }
        if pos - self.start > u32::MAX as i64 {
            return Err(());
        }
        let new_end = self.start + (1000.0 + (pos - self.start) as f64 * 1.5) as i64;
        if new_end - self.start > (u32::MAX / 6 / 8) as i64 {
            return Err(());
        }
        // realloc(new_end-ref_start+1); the bytes past the old end are zeroed (the very last one by us too)
        self.r.resize((new_end - self.start + 1) as usize, 0);
        self.hist.resize((new_end - self.start) as usize, [0; 6]);
        self.end_alloc = new_end;
        if self.end < pos {
            self.end = pos;
        }
        Ok(())
    }
}

/// bam_cigar_type's query bit, for next_cigar_op's skip.
#[inline]
fn consumes_query(op: u32) -> bool {
    (0x3C1A7u32 >> (op << 1)) & 1 != 0
}

/// hts_str2uint(MD, &end, 31, &overflow): the number at `p` and the offset after it.
fn str2uint31(s: &[u8], mut p: usize) -> (u64, usize, bool) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let limit: u64 = (1 << 31) - 1;
    let mut n: u64 = 0;
    if at(p) == b'+' {
        p += 1;
    }
    let mut fast: u32 = 31 * 1000 / 3322 + 1;
    loop {
        fast -= 1;
        if fast == 0 || !at(p).is_ascii_digit() {
            break;
        }
        n = n * 10 + (at(p) - b'0') as u64;
        p += 1;
    }
    let mut failed = false;
    if at(p).is_ascii_digit() && fast == 0 {
        let (ld, lm) = (limit / 10, limit % 10);
        while at(p).is_ascii_digit() {
            let d = (at(p) - b'0') as u64;
            if n < ld || (n == ld && d <= lm) {
                n = n * 10 + d;
                p += 1;
            } else {
                while at(p).is_ascii_digit() {
                    p += 1;
                }
                n = limit;
                failed = true;
                break;
            }
        }
    }
    (n, p, failed)
}

struct CigWalk<'a> {
    b: &'a Record,
    ind: u32,
    op: u32,
    len: u32,
}

impl CigWalk<'_> {
    /// next_cigar_op with the skip set {I, N, S, H, P, and the unknown ops}: the next reference-and-query op.
    fn next(&mut self, iseq: &mut i64) -> Option<u32> {
        const SKIP: [bool; 16] = [false, true, false, true, true, true, true, false, false, true, true, true, true, true, true, true];
        loop {
            while self.len == 0 {
                if self.ind < self.b.n_cigar as u32 {
                    let c = self.b.cigar(self.ind as usize);
                    self.op = c & 15;
                    self.len = c >> 4;
                    self.ind += 1;
                } else {
                    return None;
                }
            }
            if SKIP[self.op as usize] {
                if consumes_query(self.op) {
                    *iseq += self.len as i64;
                }
                self.len = 0;
                continue;
            }
            self.len -= 1;
            return Some(self.op);
        }
    }
}

const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

#[inline]
fn seqi(b: &Record, i: i64) -> u8 {
    let c = b.data[b.seq_off() + (i as usize >> 1)];
    if i & 1 == 0 { c >> 4 } else { c & 15 }
}

/// cram_add_to_ref_MD: the reference straight from MD:Z (`md` from its first character). Err where MD and CIGAR
/// disagree; what it wrote before stays.
fn add_md(b: &Record, g: &mut Gen, md: &[u8]) -> Result<(), ()> {
    let lq = b.l_qseq as i64;
    let mut rlen: i64 = 0;
    for i in 0..b.n_cigar as usize {
        let c = b.cigar(i);
        if matches!(c & 15, 0 | 2 | 3 | 7 | 8) {
            rlen += (c >> 4) as i64;
        }
    }
    let rseq_end = b.pos + if rlen != 0 { rlen } else { lq };
    if lq == 0 {
        g.extend(rseq_end)?;
    }
    let mdc = |i: usize| md.get(i).copied().unwrap_or(0);
    let mut iseq: i64 = 0;
    let mut iref = b.pos - g.start;
    let mut w = CigWalk { b, ind: 0, op: 0, len: 0 };
    let mut m = 0usize;
    while iseq < lq && mdc(m) != 0 {
        let ch = mdc(m);
        if ch.is_ascii_digit() {
            let (n, e, overflow) = str2uint31(md, m);
            m = e;
            let mut len = n as i64;
            if overflow {
                return Err(());
            }
            g.extend(iref + g.start + len)?;
            while iseq < lq && len != 0 {
                let op = w.next(&mut iseq).ok_or(())?;
                if op != 0 && op != 7 {
                    return Err(());
                }
                w.len += 1;
                loop {
                    w.len -= 1;
                    g.r[iref as usize] = NT16[seqi(b, iseq) as usize];
                    iref += 1;
                    iseq += 1;
                    len -= 1;
                    if !(w.len != 0 && iseq < lq && len != 0) {
                        break;
                    }
                }
            }
            if len > 0 {
                return Err(());
            }
        } else if ch == b'^' {
            m += 1;
            while mdc(m).is_ascii_alphabetic() {
                g.extend(iref + g.start)?;
                let op = w.next(&mut iseq).ok_or(())?;
                if op != 2 {
                    return Err(());
                }
                g.r[iref as usize] = mdc(m) & !0x20;
                m += 1;
                iref += 1;
            }
        } else {
            g.extend(iref + g.start)?;
            let op = w.next(&mut iseq).ok_or(())?;
            if op != 0 && op != 8 {
                return Err(());
            }
            g.r[iref as usize] = ch & !0x20;
            m += 1;
            iref += 1;
            iseq += 1;
        }
    }
    Ok(())
}

/// cram_add_to_ref: MD:Z where it works, else the read's bases counted into the histograms.
fn add_read(b: &Record, g: &mut Gen) -> Result<(), ()> {
    if let Some(t) = b.aux_find(*b"MD")
        && b.data[t] == b'Z'
    {
        let end = b.data[t + 1..].iter().position(|&x| x == 0).map_or(b.data.len(), |e| t + 1 + e);
        if add_md(b, g, &b.data[t + 1..end]).is_ok() {
            return Ok(());
        }
    }
    // Maps an nt16 base to 0123 for ACGT, 4 for the rest
    const L16: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];
    let mut iseq: i64 = 0;
    let mut iref = b.pos - g.start;
    for i in 0..b.n_cigar as usize {
        let c = b.cigar(i);
        let len = (c >> 4) as i64;
        match c & 15 {
            4 | 1 => iseq += len,
            0 | 7 | 8 => {
                // int len: a CIGAR length over 2^31 wraps as in C
                let len = len as i32 as i64;
                g.extend(iref + g.start + len)?;
                if iseq + len <= b.l_qseq as i64 {
                    for _ in 0..len {
                        let h = &mut g.hist[iref as usize];
                        if h[5] < MAX_HIST {
                            h[5] += 1;
                            h[L16[seqi(b, iseq) as usize] as usize] += 1;
                        }
                        iref += 1;
                        iseq += 1;
                    }
                } else {
                    iseq += len;
                    iref += len;
                }
            }
            2 | 3 => {
                let l = len as i32 as i64;
                g.extend(iref + g.start + l)?;
                iref += len;
            }
            _ => {}
        }
    }
    Ok(())
}

/// A reference built from the reads: the bytes from position `start` (0-based; c->ref_start is start+1) and
/// c->ref_end (end+1, before the clip to the @SQ length).
pub struct Built {
    pub seq: Vec<u8>,
    pub start: i64,
    pub end: i64,
}

/// cram_generate_reference for the slice's records `bams`. None where htslib gives up (unmapped first record,
/// unsorted records, MD/CIGAR overflow, or bases over less than 1% of the span).
pub fn generate(bams: &[Record]) -> Option<Built> {
    let first = bams.first()?;
    let start = first.pos;
    if start < 0 {
        return None;
    }
    let mut g = Gen { r: Vec::new(), hist: Vec::new(), start, end: 0, end_alloc: 0 };
    let last = bams.last().unwrap();
    g.extend(last.pos + last.l_qseq as i64).ok()?;
    let mut nbase: usize = 0;
    let mut last_pos = -1i64;
    for b in bams {
        if b.pos < last_pos {
            hts_err!("[E::cram_generate_reference] Cannot build reference with unsorted data");
            return None;
        }
        last_pos = b.pos;
        nbase += b.l_qseq.max(0) as usize;
        add_read(b, &mut g).ok()?;
    }
    if (nbase as f64) < 0.01 * (g.end - g.start) as f64 {
        return None;
    }
    let n = (g.end - g.start).max(0) as usize;
    for i in 0..n {
        if g.r[i] == 0 {
            let (mut max_v, mut max_j) = (0u8, 4usize);
            for j in 0..4 {
                if max_v < g.hist[i][j] {
                    max_v = g.hist[i][j];
                    max_j = j;
                }
            }
            g.r[i] = b"ACGTN"[max_j];
        }
    }
    Some(Built { seq: g.r, start: g.start + 1, end: g.end + 1 })
}
