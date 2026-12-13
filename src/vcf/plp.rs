//! The pileup engine of htslib 1.25 sam.c as bcftools mpileup drives it: bam_plp_* (the read buffer, CIGAR
//! resolution, the max-depth cut), the overlapping-mate quality tweak (bam_plp_init_overlaps), and bam_mplp_*.
//! Reads live in one slab shared by all inputs; pileup entries refer to them by index, as C's point to lbnode_t.

use crate::bam::{BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FUNMAP, Record, cigar_type};
use std::collections::HashMap;

const NIL: usize = usize::MAX;

#[derive(Clone, Copy, Default)]
pub struct CState {
    pub k: i32,
    pub x: i64,
    pub y: i64,
    pub end: i64,
}

/// lbnode_t, with the client data (bcftools' plp_cd_t.i: sample<<3 | flags) inline.
#[derive(Default)]
pub struct Node {
    pub b: Record,
    pub beg: i64,
    pub end: i64,
    pub s: CState,
    pub cd: i64,
    next: usize,
}

/// bam_pileup1_t
#[derive(Clone, Copy, Default)]
pub struct Pileup1 {
    pub node: usize,
    pub qpos: i32,
    pub indel: i32,
    pub is_del: bool,
    pub is_head: bool,
    pub is_tail: bool,
    pub is_refskip: bool,
    pub aux: u32,
    pub cigar_ind: i32,
}

pub const CD_SOFT_CLIP: i64 = 1;
pub const CD_INDEL: i64 = 2;
pub const CD_REALN: i64 = 4;

#[inline]
pub fn cd_sample(cd: i64) -> usize {
    (cd >> 3) as usize
}

/// The read supplier and pileup constructor of one input (mpileup.c mplp_func and pileup_constructor).
pub trait Feeder {
    /// Fills b with the next read: >= 0 on success, -1 at the end, < -1 on error.
    fn read(&mut self, file: usize, b: &mut Record) -> i32;
    /// The client data of a read entering the buffer.
    fn construct(&mut self, file: usize, b: &Record) -> i64;
}

pub struct Slab {
    pub nodes: Vec<Node>,
    free: Vec<usize>,
}

impl Slab {
    fn alloc(&mut self) -> usize {
        if let Some(i) = self.free.pop() {
            return i;
        }
        self.nodes.push(Node { next: NIL, ..Default::default() });
        self.nodes.len() - 1
    }
    fn release(&mut self, i: usize) {
        self.nodes[i].next = NIL;
        self.free.push(i);
    }
}

/// bam_plp_s
pub struct Plp {
    head: usize,
    tail: usize,
    tid: i32,
    max_tid: i32,
    pos: i64,
    max_pos: i64,
    is_eof: bool,
    pub error: i32,
    maxcnt: i32,
    cnt: i32,
    pub plp: Vec<Pileup1>,
    overlaps: Option<HashMap<Vec<u8>, usize>>,
    b: Record,
}

#[inline]
fn x31_hash(s: &[u8]) -> u32 {
    let mut it = s.iter().take_while(|&&c| c != 0);
    let mut h: u32 = match it.next() {
        Some(&c) => c as i8 as i32 as u32,
        None => return 0,
    };
    for &c in it {
        h = (h << 5).wrapping_sub(h).wrapping_add(c as i8 as i32 as u32);
    }
    h
}

#[inline]
fn wang_hash(mut key: u32) -> u32 {
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key
}

const MEX: u32 = (1 << 0) | (1 << 7) | (1 << 8);
const MEXDN: u32 = MEX | (1 << 2) | (1 << 3);
const IS: u32 = (1 << 1) | (1 << 4);

/// resolve_cigar2; false on overflow.
fn resolve_cigar2(p: &mut Pileup1, pos: i64, s: &mut CState, b: &Record) -> bool {
    let n_cigar = b.n_cigar as i32;
    let cig = |k: i32| b.cigar(k as usize);
    let mut indel: i64;
    if s.k == -1 {
        p.qpos = 0;
        if n_cigar == 1 && MEX & (1 << (cig(0) & 0xf)) != 0 {
            s.k = 0;
            s.x = b.pos;
            s.y = 0;
        } else {
            s.x = b.pos;
            s.y = 0;
            let mut k = 0;
            while k < n_cigar {
                let op = cig(k) & 0xf;
                if cigar_type(op) & 2 != 0 {
                    break;
                } else if cigar_type(op) & 1 != 0 {
                    s.y += (cig(k) >> 4) as i64;
                }
                k += 1;
            }
            s.k = k;
        }
    } else {
        let l = (cig(s.k) >> 4) as i64;
        if pos - s.x >= l {
            if MEX & (1 << (cig(s.k) & 0xf)) != 0 {
                s.y += l;
            }
            s.x += l;
            if MEXDN & (1 << (cig(s.k + 1) & 0xf)) != 0 {
                s.k += 1;
            } else {
                let mut k = s.k + 1;
                while k < n_cigar {
                    let op = cig(k) & 0xf;
                    if MEXDN & (1 << op) != 0 {
                        break;
                    } else if IS & (1 << op) != 0 {
                        s.y += (cig(k) >> 4) as i64;
                    }
                    k += 1;
                }
                s.k = k;
            }
        }
    }
    {
        let op = cig(s.k) & 0xf;
        let l = (cig(s.k) >> 4) as i64;
        p.is_del = false;
        p.is_refskip = false;
        indel = 0;
        if s.x + l - 1 == pos && s.k + 1 < n_cigar {
            let op_next = cig(s.k + 1) & 0xf;
            let l_next = (cig(s.k + 1) >> 4) as i64;
            if op_next == 2 && op != 2 {
                indel = -l_next;
                let mut k = s.k + 2;
                while k < n_cigar {
                    if cig(k) & 0xf == 2 {
                        indel -= (cig(k) >> 4) as i64;
                    } else {
                        break;
                    }
                    k += 1;
                }
            } else if op_next == 1 {
                indel = l_next;
                let mut k = s.k + 2;
                while k < n_cigar {
                    let op2 = cig(k) & 0xf;
                    if op2 == 1 {
                        indel += (cig(k) >> 4) as i64;
                    } else if op2 != 6 {
                        break;
                    }
                    k += 1;
                }
            } else if op_next == 6 && s.k + 2 < n_cigar {
                let mut k = s.k + 2;
                while k < n_cigar {
                    let op2 = cig(k) & 0xf;
                    if op2 == 1 {
                        indel += (cig(k) >> 4) as i64;
                    } else if cigar_type(op2) & 2 != 0 {
                        break;
                    }
                    k += 1;
                }
            }
        }
        if MEX & (1 << op) != 0 {
            p.qpos = (s.y + (pos - s.x)) as i32;
        } else if op == 2 || op == 3 {
            p.is_del = true;
            p.qpos = s.y as i32;
            p.is_refskip = op == 3;
        }
        p.is_head = pos == b.pos;
        p.is_tail = pos == s.end;
    }
    p.cigar_ind = s.k;
    let mut ret = true;
    if s.y > i32::MAX as i64 {
        ret = false;
    }
    if indel >= i32::MIN as i64 && indel <= i32::MAX as i64 {
        p.indel = indel as i32;
    } else {
        ret = false;
    }
    ret
}

/// cigar_iref2iseq_set / _next state over one read.
struct CigIt {
    k: usize,
    icig: i64,
    iseq: i64,
    iref: i64,
}

fn iref2iseq_set(b: &Record, it: &mut CigIt) -> i32 {
    let mut pos = it.iref;
    if pos < 0 {
        return -1;
    }
    it.icig = 0;
    it.iseq = 0;
    it.iref = 0;
    let n = b.n_cigar as usize;
    while it.k < n {
        let c = b.cigar(it.k);
        let (cig, ncig) = (c & 0xf, (c >> 4) as i64);
        if cig == 4 {
            it.k += 1;
            it.iseq += ncig;
            it.icig = 0;
            continue;
        }
        if cig == 5 || cig == 6 {
            it.k += 1;
            it.icig = 0;
            continue;
        }
        if cig == 0 || cig == 7 || cig == 8 {
            pos -= ncig;
            if pos < 0 {
                it.icig = ncig + pos;
                it.iseq += it.icig;
                it.iref += it.icig;
                return 0;
            }
            it.k += 1;
            it.iseq += ncig;
            it.icig = 0;
            it.iref += ncig;
            continue;
        }
        if cig == 1 {
            it.k += 1;
            it.iseq += ncig;
            it.icig = 0;
            continue;
        }
        if cig == 2 || cig == 3 {
            pos -= ncig;
            if pos < 0 {
                pos = 0;
            }
            it.k += 1;
            it.icig = 0;
            it.iref += ncig;
            continue;
        }
        eprintln!("[E::cigar_iref2iseq_set] Unexpected cigar {cig}");
        return -2;
    }
    it.iseq = -1;
    -1
}

fn iref2iseq_next(b: &Record, it: &mut CigIt) -> i32 {
    let n = b.n_cigar as usize;
    while it.k < n {
        let c = b.cigar(it.k);
        let (cig, ncig) = (c & 0xf, (c >> 4) as i64);
        if cig == 0 || cig == 7 || cig == 8 {
            if it.icig >= ncig - 1 {
                it.icig = -1;
                it.k += 1;
                continue;
            }
            it.iseq += 1;
            it.icig += 1;
            it.iref += 1;
            return 0;
        }
        if cig == 2 || cig == 3 {
            it.k += 1;
            it.iref += ncig;
            it.icig = -1;
            continue;
        }
        if cig == 1 || cig == 4 {
            it.k += 1;
            it.iseq += ncig;
            it.icig = -1;
            continue;
        }
        if cig == 5 || cig == 6 {
            it.k += 1;
            it.icig = -1;
            continue;
        }
        eprintln!("[E::cigar_iref2iseq_next] Unexpected cigar {cig}");
        return -2;
    }
    it.iseq = -1;
    it.iref = -1;
    -1
}

#[inline]
fn seqi(b: &Record, i: i64) -> u8 {
    let d = b.data.get(b.seq_off() + (i as usize >> 1)).copied().unwrap_or(0);
    if i & 1 == 0 { d >> 4 } else { d & 0xf }
}

/// tweak_overlap_quality(a, b): a is the left read of the pair.
fn tweak_overlap_quality(a: &mut Record, b: &mut Record) -> i32 {
    let mut iref = b.pos;
    let mut ai = CigIt { k: 0, icig: 0, iseq: 0, iref: iref - a.pos };
    let mut bi = CigIt { k: 0, icig: 0, iseq: 0, iref: iref - b.pos };
    let mut a_ret = iref2iseq_set(a, &mut ai);
    if a_ret < 0 {
        return if a_ret < -1 { -1 } else { 0 };
    }
    let mut b_ret = iref2iseq_set(b, &mut bi);
    if b_ret < 0 {
        return if b_ret < -1 { -1 } else { 0 };
    }
    let (amul, bmul): (u8, u8) = if wang_hash(x31_hash(a.qname())) & 1 != 0 { (1, 0) } else { (0, 1) };
    let (aq, bq) = (a.qual_off(), b.qual_off());
    let err;
    loop {
        while a_ret >= 0 && ai.iref >= 0 && ai.iref < iref - a.pos {
            a_ret = iref2iseq_next(a, &mut ai);
        }
        if a_ret < 0 {
            err = if a_ret < -1 { -1 } else { 0 };
            break;
        }
        while b_ret >= 0 && bi.iref >= 0 && bi.iref < iref - b.pos {
            b_ret = iref2iseq_next(b, &mut bi);
        }
        if b_ret < 0 {
            err = if b_ret < -1 { -1 } else { 0 };
            break;
        }
        if iref < ai.iref + a.pos {
            iref = ai.iref + a.pos;
        }
        if iref < bi.iref + b.pos {
            iref = bi.iref + b.pos;
        }
        iref += 1;
        if ai.iref + a.pos != bi.iref + b.pos {
            if ai.iref + a.pos < bi.iref + b.pos && bi.k > 0 && b.cigar(bi.k - 1) & 0xf == 2 {
                loop {
                    if let Some(x) = a.data.get_mut(aq + ai.iseq as usize) {
                        *x = if amul != 0 { (*x as f64 * 0.8) as u8 } else { 0 };
                    }
                    a_ret = iref2iseq_next(a, &mut ai);
                    if a_ret < 0 {
                        return -((a_ret < -1) as i32);
                    }
                    if ai.iref + a.pos >= bi.iref + b.pos {
                        break;
                    }
                }
            } else if ai.k > 0 && a.cigar(ai.k - 1) & 0xf == 2 {
                loop {
                    if let Some(x) = b.data.get_mut(bq + bi.iseq as usize) {
                        *x = if bmul != 0 { (*x as f64 * 0.8) as u8 } else { 0 };
                    }
                    b_ret = iref2iseq_next(b, &mut bi);
                    if b_ret < 0 {
                        return -((b_ret < -1) as i32);
                    }
                    if bi.iref + b.pos >= ai.iref + a.pos {
                        break;
                    }
                }
            } else {
                continue;
            }
        }
        if ai.iseq > a.l_qseq as i64 || bi.iseq > b.l_qseq as i64 {
            return -1;
        }
        let (ia, ib) = (aq + ai.iseq as usize, bq + bi.iseq as usize);
        if ia >= a.data.len() || ib >= b.data.len() {
            // C would touch memory past the record here (QUAL shorter than the CIGAR)
            continue;
        }
        if seqi(a, ai.iseq) == seqi(b, bi.iseq) {
            let qual = a.data[ia] as i32 + b.data[ib] as i32;
            let qq = if qual > 200 { 200 } else { qual };
            a.data[ia] = (amul as i32 * qq) as u8;
            b.data[ib] = (bmul as i32 * qq) as u8;
        } else {
            let (qa, qb) = (a.data[ia], b.data[ib]);
            if qa > qb {
                a.data[ia] = (0.8 * qa as f64) as u8;
                b.data[ib] = 0;
            } else if qa < qb {
                b.data[ib] = (0.8 * qb as f64) as u8;
                a.data[ia] = 0;
            } else {
                a.data[ia] = (amul as f64 * 0.8 * qa as f64) as u8;
                b.data[ib] = (bmul as f64 * 0.8 * qb as f64) as u8;
            }
        }
    }
    err
}

/// Two distinct mutable records of the slab.
fn two_mut(nodes: &mut [Node], i: usize, j: usize) -> (&mut Record, &mut Record) {
    assert!(i != j);
    if i < j {
        let (l, r) = nodes.split_at_mut(j);
        (&mut l[i].b, &mut r[0].b)
    } else {
        let (l, r) = nodes.split_at_mut(i);
        (&mut r[0].b, &mut l[j].b)
    }
}

impl Plp {
    fn new(slab: &mut Slab) -> Plp {
        let t = slab.alloc();
        Plp {
            head: t,
            tail: t,
            tid: 0,
            max_tid: -1,
            pos: 0,
            max_pos: -1,
            is_eof: false,
            error: 0,
            maxcnt: 8000,
            cnt: 1,
            plp: Vec::new(),
            overlaps: None,
            b: Record::default(),
        }
    }

    fn overlap_remove(&mut self, b: Option<&Record>) {
        let Some(ov) = self.overlaps.as_mut() else { return };
        match b {
            Some(b) => {
                if b.flag & BAM_FUNMAP != 0 || b.flag & BAM_FPROPER_PAIR == 0 {
                    return;
                }
                ov.remove(b.qname());
            }
            None => ov.clear(),
        }
    }

    fn overlap_push(&mut self, slab: &mut Slab, node: usize) -> i32 {
        let Some(ov) = self.overlaps.as_mut() else { return 0 };
        let nb = &slab.nodes[node].b;
        if nb.flag & BAM_FMUNMAP != 0 || nb.flag & BAM_FPROPER_PAIR == 0 {
            return 0;
        }
        if (nb.mtid >= 0 && nb.tid != nb.mtid)
            || (nb.isize.abs() >= 2 * nb.l_qseq as i64 && nb.mpos >= slab.nodes[node].end)
        {
            return 0;
        }
        match ov.get(nb.qname()).copied() {
            None => {
                if nb.mpos >= nb.pos || (nb.flag & BAM_FPAIRED != 0 && nb.mpos == -1) {
                    ov.insert(nb.qname().to_vec(), node);
                }
                0
            }
            Some(a) => {
                let key = nb.qname().to_vec();
                let err = if a == node {
                    0
                } else {
                    let (ra, rb) = two_mut(&mut slab.nodes, a, node);
                    tweak_overlap_quality(ra, rb)
                };
                ov.remove(&key);
                err
            }
        }
    }

    /// bam_plp64_next: the column at (tid, pos) in self.plp[..n], or None.
    fn next(&mut self, slab: &mut Slab, out: &mut (i32, i64, i32), destruct: &mut dyn FnMut(usize)) -> bool {
        if self.error != 0 {
            out.2 = -1;
            return false;
        }
        out.2 = 0;
        if self.is_eof && self.head == self.tail {
            return false;
        }
        while self.is_eof || self.max_tid > self.tid || (self.max_tid == self.tid && self.max_pos > self.pos) {
            let mut n_plp = 0usize;
            let mut prev = NIL;
            let mut p = self.head;
            while p != self.tail {
                let (ptid, pend, pbeg) = {
                    let n = &slab.nodes[p];
                    (n.b.tid, n.end, n.beg)
                };
                let next = slab.nodes[p].next;
                if ptid < self.tid || (ptid == self.tid && pend <= self.pos) {
                    if self.overlaps.is_some() {
                        let b = std::mem::take(&mut slab.nodes[p].b);
                        self.overlap_remove(Some(&b));
                        slab.nodes[p].b = b;
                    }
                    destruct(p);
                    if prev == NIL {
                        self.head = next;
                    } else {
                        slab.nodes[prev].next = next;
                    }
                    slab.release(p);
                    self.cnt -= 1;
                    p = next;
                } else {
                    if ptid == self.tid && pbeg <= self.pos {
                        if n_plp == self.plp.len() {
                            self.plp.push(Pileup1::default());
                        }
                        let pos = self.pos;
                        let node = &mut slab.nodes[p];
                        let e = &mut self.plp[n_plp];
                        e.node = p;
                        let mut s = node.s;
                        let ok = resolve_cigar2(e, pos, &mut s, &node.b);
                        node.s = s;
                        if ok {
                            n_plp += 1;
                        } else {
                            eprintln!("[E::bam_plp_next] Excessive element size in CIGAR");
                            self.error = 1;
                            out.2 = -1;
                            return false;
                        }
                    }
                    prev = p;
                    p = next;
                }
            }
            *out = (self.tid, self.pos, n_plp as i32);
            if self.head != self.tail && self.tid > slab.nodes[self.head].b.tid {
                eprintln!("[E::bam_plp_next] Unsorted input. Pileup aborts");
                self.error = 1;
                out.2 = -1;
                return false;
            }
            let (htid, hbeg) = (slab.nodes[self.head].b.tid, slab.nodes[self.head].beg);
            if self.tid < htid {
                self.tid = htid;
                self.pos = hbeg;
            } else if self.pos < hbeg {
                self.pos = hbeg;
            } else {
                self.pos += 1;
            }
            if n_plp > 0 {
                return true;
            }
            if self.is_eof && self.head == self.tail {
                break;
            }
        }
        false
    }

    /// bam_plp_push (b = None: the end of the input).
    fn push(&mut self, slab: &mut Slab, b: Option<&Record>, feeder: &mut dyn Feeder, file: usize) -> i32 {
        if self.error != 0 {
            return -1;
        }
        let Some(b) = b else {
            self.is_eof = true;
            return 0;
        };
        if b.tid < 0 || b.flag & BAM_FUNMAP != 0 {
            self.overlap_remove(Some(b));
            return 0;
        }
        if self.tid == b.tid && self.pos == b.pos && self.cnt > self.maxcnt {
            self.overlap_remove(Some(b));
            return 0;
        }
        let t = self.tail;
        {
            let node = &mut slab.nodes[t];
            node.b.clone_from(b);
            node.beg = b.pos;
            node.end = b.pos + b.cigar2rlen();
            node.s = CState { k: -1, x: 0, y: 0, end: node.end - 1 };
        }
        if b.tid < self.max_tid {
            eprintln!("[E::bam_plp_push] The input is not sorted (chromosomes out of order)");
            self.error = 1;
            return -1;
        }
        if b.tid == self.max_tid && slab.nodes[t].beg < self.max_pos {
            eprintln!("[E::bam_plp_push] The input is not sorted (reads out of order)");
            self.error = 1;
            return -1;
        }
        self.max_tid = b.tid;
        self.max_pos = slab.nodes[t].beg;
        if slab.nodes[t].end > self.pos || b.tid > self.tid {
            let next = slab.alloc();
            self.cnt += 1;
            slab.nodes[t].cd = feeder.construct(file, &slab.nodes[t].b);
            if self.overlap_push(slab, t) < 0 {
                slab.release(next);
                self.cnt -= 1;
                self.error = 1;
                return -1;
            }
            slab.nodes[t].next = next;
            self.tail = next;
        }
        0
    }

    /// bam_plp64_auto
    fn auto(&mut self, slab: &mut Slab, feeder: &mut dyn Feeder, file: usize, out: &mut (i32, i64, i32)) -> bool {
        let mut destruct = |_: usize| {};
        if self.error != 0 {
            out.2 = -1;
            return false;
        }
        if self.next(slab, out, &mut destruct) {
            return true;
        }
        out.2 = 0;
        if self.is_eof {
            return false;
        }
        let mut b = std::mem::take(&mut self.b);
        let mut ret;
        loop {
            ret = feeder.read(file, &mut b);
            if ret < 0 {
                break;
            }
            if self.push(slab, Some(&b), feeder, file) < 0 {
                out.2 = -1;
                self.b = b;
                return false;
            }
            if self.next(slab, out, &mut destruct) {
                self.b = b;
                return true;
            }
        }
        self.b = b;
        if ret < -1 {
            self.error = ret;
            out.2 = -1;
            return false;
        }
        if self.push(slab, None, feeder, file) < 0 {
            out.2 = -1;
            return false;
        }
        self.next(slab, out, &mut destruct)
    }

    /// bam_plp_reset
    fn reset(&mut self, slab: &mut Slab) {
        self.overlap_remove(None);
        self.max_tid = -1;
        self.max_pos = -1;
        self.tid = 0;
        self.pos = 0;
        self.is_eof = false;
        while self.head != self.tail {
            let p = self.head;
            self.head = slab.nodes[p].next;
            slab.release(p);
            self.cnt -= 1;
        }
    }
}

/// bam_mplp_s
pub struct Mplp {
    pub slab: Slab,
    iters: Vec<Plp>,
    min_tid: u32,
    min_pos: i64,
    tid: Vec<u32>,
    pos: Vec<i64>,
    n_plp: Vec<i32>,
    has_plp: Vec<bool>,
}

const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

impl Mplp {
    pub fn new(n: usize) -> Mplp {
        let mut slab = Slab { nodes: Vec::new(), free: Vec::new() };
        let iters = (0..n).map(|_| Plp::new(&mut slab)).collect();
        Mplp {
            slab,
            iters,
            min_tid: u32::MAX,
            min_pos: HTS_POS_MAX,
            tid: vec![u32::MAX; n],
            pos: vec![HTS_POS_MAX; n],
            n_plp: vec![0; n],
            has_plp: vec![false; n],
        }
    }

    pub fn init_overlaps(&mut self) {
        for it in &mut self.iters {
            it.overlaps = Some(HashMap::new());
        }
    }

    pub fn set_maxcnt(&mut self, maxcnt: i32) {
        for it in &mut self.iters {
            it.maxcnt = maxcnt;
        }
    }

    /// bam_mplp64_auto: the number of inputs with a column at (tid, pos), 0 at the end, -1 on error.
    /// n_plp[i] gives the size of each input's column, read with `column(i)`.
    pub fn auto(&mut self, feeder: &mut dyn Feeder, tid_out: &mut i32, pos_out: &mut i64, n_plp: &mut [i32]) -> i32 {
        let n = self.iters.len();
        let mut new_min_pos = HTS_POS_MAX;
        let mut new_min_tid = u32::MAX;
        for i in 0..n {
            if self.pos[i] == self.min_pos && self.tid[i] == self.min_tid {
                let mut out = (0i32, 0i64, 0i32);
                let got = self.iters[i].auto(&mut self.slab, feeder, i, &mut out);
                if self.iters[i].error != 0 {
                    return -1;
                }
                self.has_plp[i] = got;
                self.n_plp[i] = out.2;
                if got {
                    self.tid[i] = out.0 as u32;
                    self.pos[i] = out.1;
                } else {
                    self.tid[i] = 0;
                    self.pos[i] = 0;
                }
            }
            if self.has_plp[i] {
                if self.tid[i] < new_min_tid {
                    new_min_tid = self.tid[i];
                    new_min_pos = self.pos[i];
                } else if self.tid[i] == new_min_tid && self.pos[i] < new_min_pos {
                    new_min_pos = self.pos[i];
                }
            }
        }
        self.min_pos = new_min_pos;
        self.min_tid = new_min_tid;
        if new_min_pos == HTS_POS_MAX {
            return 0;
        }
        *tid_out = new_min_tid as i32;
        *pos_out = new_min_pos;
        let mut ret = 0;
        for i in 0..n {
            if self.pos[i] == self.min_pos && self.tid[i] == self.min_tid {
                n_plp[i] = self.n_plp[i];
                ret += 1;
            } else {
                n_plp[i] = 0;
            }
        }
        ret
    }

    /// The column of input i (valid after `auto` reported it).
    pub fn column(&self, i: usize, n: usize) -> &[Pileup1] {
        &self.iters[i].plp[..n]
    }

    /// bam_mplp_reset
    pub fn reset(&mut self) {
        self.min_pos = HTS_POS_MAX;
        self.min_tid = u32::MAX;
        for i in 0..self.iters.len() {
            self.iters[i].reset(&mut self.slab);
            self.pos[i] = HTS_POS_MAX;
            self.tid[i] = u32::MAX;
            self.n_plp[i] = 0;
            self.has_plp[i] = false;
        }
    }
}
