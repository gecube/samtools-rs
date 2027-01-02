//! The pileup engine of htslib 1.25 sam.c as bcftools mpileup drives it: bam_plp_* (the read buffer, CIGAR
//! resolution, the max-depth cut), the overlapping-mate quality tweak (bam_plp_init_overlaps), and bam_mplp_*.
//! Reads live in one slab shared by all inputs; pileup entries refer to them by index, as C's point to lbnode_t.

use crate::bam::{BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FUNMAP, Record, cigar_type};
use std::collections::HashMap;

#[derive(Clone, Copy, Default)]
struct CState {
    k: i32,
    x: i64,
    y: i64,
    end: i64,
    /// Up to this position the read is inside the M/=/X operation k: no indel follows the base, and resolve_cigar2
    /// would only step qpos (see `next`). Not in htslib.
    plain_to: i64,
}

/// lbnode_t, with the client data (bcftools' plp_cd_t.i: sample<<3 | flags) inline. Its links and its CIGAR state are
/// in `Live`.
#[derive(Default)]
pub struct Node {
    pub b: Record,
    pub beg: i64,
    pub end: i64,
    pub cd: i64,
}

/// What `next` needs of a read in the buffer at every position. The C walks a list of its nodes; here the reads lie
/// side by side in the list's order, and the records are not touched until one is used.
#[derive(Clone, Copy)]
struct Live {
    node: usize,
    tid: i32,
    beg: i64,
    end: i64,
    s: CState,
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
        self.nodes.push(Node::default());
        self.nodes.len() - 1
    }
    fn release(&mut self, i: usize) {
        self.free.push(i);
    }
}

/// bam_plp_s
pub struct Plp {
    /// The reads from iter->head up to the tail.
    live: Vec<Live>,
    /// iter->tail: the node the next read is put into.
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
        // the operation's last base is where an indel is looked for
        s.plain_to = if MEX & (1 << op) != 0 { s.x + l - 2 } else { i64::MIN };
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
            live: Vec::new(),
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
        if self.is_eof && self.live.is_empty() {
            return false;
        }
        while self.is_eof || self.max_tid > self.tid || (self.max_tid == self.tid && self.max_pos > self.pos) {
            let (tid, pos) = (self.tid, self.pos);
            let mut n_plp = 0usize;
            // the reads before `kept` stay, those from there to `i` are gone
            let mut kept = 0;
            for i in 0..self.live.len() {
                let a = &mut self.live[i];
                if a.tid < tid || (a.tid == tid && a.end <= pos) {
                    let node = a.node;
                    if self.overlaps.is_some() {
                        self.overlap_remove(Some(&slab.nodes[node].b));
                    }
                    destruct(node);
                    slab.release(node);
                    self.cnt -= 1;
                    continue;
                }
                if a.tid == tid && a.beg <= pos {
                    if n_plp == self.plp.len() {
                        self.plp.push(Pileup1::default());
                    }
                    let e = &mut self.plp[n_plp];
                    e.node = a.node;
                    if pos <= a.s.plain_to {
                        // most bases: what resolve_cigar2 gives in an M/=/X operation before its last base, for a read
                        // it has been called for at an earlier position
                        e.qpos = (a.s.y + (pos - a.s.x)) as i32;
                        e.indel = 0;
                        e.is_del = false;
                        e.is_head = false;
                        e.is_tail = false;
                        e.is_refskip = false;
                        e.cigar_ind = a.s.k;
                    } else if !resolve_cigar2(e, pos, &mut a.s, &slab.nodes[a.node].b) {
                        eprintln!("[E::bam_plp_next] Excessive element size in CIGAR");
                        self.live.drain(kept..i);
                        self.error = 1;
                        out.2 = -1;
                        return false;
                    }
                    n_plp += 1;
                }
                if kept != i {
                    self.live[kept] = self.live[i];
                }
                kept += 1;
            }
            self.live.truncate(kept);
            *out = (tid, pos, n_plp as i32);
            if self.live.first().is_some_and(|a| tid > a.tid) {
                eprintln!("[E::bam_plp_next] Unsorted input. Pileup aborts");
                self.error = 1;
                out.2 = -1;
                return false;
            }
            // with no read left the C looks at the tail, which has what was last in that node
            let (htid, hbeg) = match self.live.first() {
                Some(a) => (a.tid, a.beg),
                None => (slab.nodes[self.tail].b.tid, slab.nodes[self.tail].beg),
            };
            if tid < htid {
                self.tid = htid;
                self.pos = hbeg;
            } else if pos < hbeg {
                self.pos = hbeg;
            } else {
                self.pos += 1;
            }
            if n_plp > 0 {
                return true;
            }
            if self.is_eof && self.live.is_empty() {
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
            let Node { beg, end, .. } = slab.nodes[t];
            let s = CState { k: -1, x: 0, y: 0, end: end - 1, plain_to: i64::MIN };
            self.live.push(Live { node: t, tid: b.tid, beg, end, s });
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
        for a in self.live.drain(..) {
            slab.release(a.node);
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

#[cfg(test)]
mod tests {
    use super::*;

    struct Reads(Vec<Record>);

    impl Feeder for Reads {
        fn read(&mut self, _: usize, b: &mut Record) -> i32 {
            let Some(r) = self.0.pop() else { return -1 };
            b.clone_from(&r);
            0
        }
        fn construct(&mut self, _: usize, b: &Record) -> i64 {
            b.pos
        }
    }

    fn read(pos: i64, cigar: &[u32]) -> Record {
        let mut b = Record { tid: 0, pos, mtid: -1, mpos: -1, l_qname: 4, n_cigar: cigar.len() as u32, ..Default::default() };
        b.data.extend_from_slice(b"r\0\0\0");
        cigar.iter().for_each(|c| b.data.extend_from_slice(&c.to_le_bytes()));
        b
    }

    /// Every entry of every column, in the input's order, is what resolve_cigar2 gives for the read at each position
    /// in turn, over reads with all the operations, of lengths 1 to 4, that start and end inside each other.
    #[test]
    fn columns_are_resolve_cigar2s() {
        let mut x = 1u32;
        let mut rnd = |n: u32| {
            x = x.wrapping_mul(1664525).wrapping_add(1013904223);
            (x >> 16) % n
        };
        let mut reads = Vec::new();
        for i in 0..2000 {
            let mut cigar = vec![rnd(3) << 4 | 4, (1 + rnd(4)) << 4];
            (0..rnd(8)).for_each(|_| cigar.push((1 + rnd(4)) << 4 | [0, 1, 2, 3, 6, 7, 8][rnd(7) as usize]));
            cigar.push((1 + rnd(4)) << 4 | 7);
            reads.push(read(i / 3, &cigar[rnd(2) as usize..]));
        }
        let mut want: Vec<Vec<Pileup1>> = Vec::new();
        for (i, b) in reads.iter().enumerate() {
            let end = b.pos + b.cigar2rlen();
            let mut s = CState { k: -1, x: 0, y: 0, end: end - 1, plain_to: 0 };
            for pos in b.pos..end {
                let mut e = Pileup1 { node: i, ..Default::default() };
                assert!(resolve_cigar2(&mut e, pos, &mut s, b));
                want.resize(want.len().max(pos as usize + 1), Vec::new());
                want[pos as usize].push(e);
            }
        }
        let show = |e: &Pileup1, b: &Record| {
            (b.pos, b.data.clone(), e.qpos, e.indel, e.is_del, e.is_head, e.is_tail, e.is_refskip, e.cigar_ind)
        };
        let mut feed = Reads(reads.iter().rev().cloned().collect());
        let mut m = Mplp::new(1);
        let (mut tid, mut pos, mut n) = (0, 0, [0]);
        for (at, want) in want.iter().enumerate().filter(|(_, w)| !w.is_empty()) {
            assert_eq!(m.auto(&mut feed, &mut tid, &mut pos, &mut n), 1);
            assert_eq!((tid, pos), (0, at as i64));
            let got: Vec<_> = m.column(0, n[0] as usize).iter().map(|e| show(e, &m.slab.nodes[e.node].b)).collect();
            assert_eq!(got, want.iter().map(|e| show(e, &reads[e.node])).collect::<Vec<_>>(), "position {at}");
        }
        assert_eq!(m.auto(&mut feed, &mut tid, &mut pos, &mut n), 0);
    }
}
