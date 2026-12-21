//! pe.c: insert-size statistics per batch, pairing of the two ends' hits, mate rescue by local alignment, and the
//! paired mapping quality.

use crate::align::{append_cigar, update_extra};
use crate::hit::{hit_sort, set_mapq, set_parent, set_sam_pri, sync_high_cov, Hit, PARENT_UNSET};
use crate::ksw2::{self, Ez, KswBuf};
use crate::l2b::L2b;
use crate::opt::{Opt, F_METH, F_PRIMARY5};
use crate::radix::{radix_sort, M128};
use crate::util::{c_erfc, fmadd, NT4};

/// mb_pestat_t
#[derive(Clone, Copy, Default, Debug)]
pub struct PeStat {
    pub lo: i32,
    pub hi: i32,
    pub failed: bool,
    pub avg: f64,
    pub std: f64,
}

#[inline]
fn insert_dir(h0: &Hit, h1: &Hit, dist: &mut i64) -> usize {
    let p0 = if h0.rev { h0.te } else { h0.ts };
    let p1 = if h1.rev { h1.te } else { h1.ts };
    *dist = if p0 > p1 { p0 - p1 } else { p1 - p0 };
    (((h0.rev as i32) << 1 | h1.rev as i32) ^ if p0 < p1 { 0 } else { 3 }) as usize
}

fn pair_score(h0: &Hit, h1: &Hit, pes: &[PeStat; 4], match_sc: i32) -> f64 {
    const SQRT1_2: f64 = std::f64::consts::FRAC_1_SQRT_2; // M_SQRT1_2
    let mut dist = 0i64;
    let dir = insert_dir(h0, h1, &mut dist);
    let ps = &pes[dir];
    if !ps.failed && dist >= ps.lo as i64 && dist <= ps.hi as i64 {
        let ns = (dist as f64 - ps.avg) / ps.std;
        let sum = h0.p.as_ref().unwrap().dp_max.wrapping_add(h1.p.as_ref().unwrap().dp_max);
        let l = 0.721 * (2.0 * c_erfc(ns.abs() * SQRT1_2)).ln();
        return fmadd(l, match_sc as f64, sum as f64);
    }
    -1.0
}

fn select_unique_se(hit: &[Hit]) -> Option<usize> {
    let (mut n_pri, mut mapq, mut k) = (0, 0, None);
    for (j, h) in hit.iter().enumerate() {
        if h.id == h.parent {
            n_pri += 1;
            mapq = h.mapq;
            k = Some(j);
        }
    }
    if n_pri == 1 && mapq >= 10 { k } else { None }
}

fn hit_sum_score(hit: &[Hit]) -> i32 {
    let mut n_pri = 0;
    let mut sc = 0i32;
    for h in hit {
        if h.id == h.parent && h.p.is_some() {
            n_pri += 1;
            sc = h.p.as_ref().unwrap().dp_max;
        }
    }
    if n_pri == 0 {
        return 0;
    }
    if n_pri == 1 {
        return sc;
    }
    let mut a: Vec<u64> = Vec::with_capacity(n_pri);
    for (i, h) in hit.iter().enumerate() {
        if h.id == h.parent && h.p.is_some() {
            a.push((h.qs as u64) << 32 | i as u64);
        }
    }
    radix_sort(a.as_mut_slice());
    let (mut sc, mut qe) = (0i32, 0i32);
    for &x in &a {
        let h = &hit[x as u32 as usize];
        if h.qe <= qe {
            continue;
        }
        let dp = h.p.as_ref().unwrap().dp_max;
        if h.qs < qe {
            sc += fmadd((h.qe - qe) as f64 / (h.qe - h.qs) as f64, dp as f64, 0.499) as i32;
        } else {
            sc += dp;
        }
        qe = h.qe;
    }
    sc
}

/// mb_pestat: insert sizes of unique pairs per orientation; percentiles to proper-pair bounds.
pub fn pestat(opt: &Opt, seg_off: &[i32], seg_cnt: &[i32], hits: &[Vec<Hit>]) -> [PeStat; 4] {
    const MIN_DIR_CNT: usize = 20;
    const MIN_DIR_RATIO: f64 = 0.05;
    const OUTLIER_BOUND: f64 = 2.0;
    const MAPPING_BOUND: f64 = 3.0;
    const MAX_STDDEV: f64 = 4.0;
    let mut is: [Vec<u64>; 4] = Default::default();
    let mut pes = [PeStat::default(); 4];
    for i in 0..seg_off.len() {
        if seg_cnt[i] != 2 {
            continue;
        }
        let off = seg_off[i] as usize;
        let r0 = select_unique_se(&hits[off]);
        let r1 = select_unique_se(&hits[off + 1]);
        let (r0, r1) = match (r0, r1) {
            (Some(a), Some(b)) => (&hits[off][a], &hits[off + 1][b]),
            _ => continue,
        };
        if r0.tid != r1.tid {
            continue;
        }
        let mut dist = 0i64;
        let dir = insert_dir(r0, r1, &mut dist);
        if dist < opt.max_pe_ins as i64 {
            is[dir].push(dist as u64);
        }
    }
    if crate::VERBOSE >= 3 {
        eprintln!("[M::mb_pestat] # candidate unique pairs for (FF, FR, RF, RR): ({}, {}, {}, {})", is[0].len(), is[1].len(), is[2].len(), is[3].len());
    }
    let max = is.iter().map(|x| x.len()).max().unwrap_or(0);
    for d in 0..4 {
        let r = &mut pes[d];
        let q = &mut is[d];
        if q.len() < MIN_DIR_CNT || (q.len() as f64) < max as f64 * MIN_DIR_RATIO {
            r.failed = true;
            continue;
        }
        radix_sort(q.as_mut_slice());
        let n = q.len() as f64;
        let p25 = q[fmadd(n, 0.25, 0.499) as i32 as usize] as i32;
        let p50 = q[fmadd(n, 0.50, 0.499) as i32 as usize] as i32;
        let p75 = q[fmadd(n, 0.75, 0.499) as i32 as usize] as i32;
        let d7525 = (p75 - p25) as f64;
        r.lo = (fmadd(d7525, -OUTLIER_BOUND, p25 as f64) + 0.499) as i32;
        if r.lo < 1 {
            r.lo = 1;
        }
        r.hi = (fmadd(d7525, OUTLIER_BOUND, p75 as f64) + 0.499) as i32;
        let mut x = 0i32;
        r.avg = 0.0;
        for &v in q.iter() {
            if v >= r.lo as i64 as u64 && v <= r.hi as i64 as u64 {
                r.avg += v as f64;
                x += 1;
            }
        }
        r.avg /= x as f64;
        r.std = 0.0;
        for &v in q.iter() {
            if v >= r.lo as i64 as u64 && v <= r.hi as i64 as u64 {
                let dv = v as f64 - r.avg;
                r.std = fmadd(dv, dv, r.std);
            }
        }
        r.std = (r.std / x as f64).sqrt();
        let fr = |b: usize| if b != 0 { 'R' } else { 'F' };
        if crate::VERBOSE >= 3 {
            eprintln!(
                "[M::mb_pestat::{}{}] (25, 50, 75) percentile: ({}, {}, {}); mean and std.dev: ({:.2}, {:.2})",
                fr(d >> 1 & 1),
                fr(d & 1),
                p25,
                p50,
                p75,
                r.avg,
                r.std
            );
        }
        r.lo = (fmadd(d7525, -MAPPING_BOUND, p25 as f64) + 0.499) as i32;
        r.hi = (fmadd(d7525, MAPPING_BOUND, p75 as f64) + 0.499) as i32;
        let lo4 = fmadd(r.std, -MAX_STDDEV, r.avg);
        if r.lo as f64 > lo4 {
            r.lo = (lo4 + 0.499) as i32;
        }
        let hi4 = fmadd(r.std, MAX_STDDEV, r.avg);
        if (r.hi as f64) < hi4 {
            r.hi = (hi4 + 0.499) as i32;
        }
        if r.lo < 1 {
            r.lo = 1;
        }
        if crate::VERBOSE >= 3 {
            let (mut n_lo, mut n_hi) = (0, 0);
            for &v in q.iter() {
                if v < r.lo as i64 as u64 {
                    n_lo += 1;
                } else if v > r.hi as i64 as u64 {
                    n_hi += 1;
                }
            }
            eprintln!(
                "[M::mb_pestat::{}{}] low and high boundaries for proper pairs: ({}, {}); {:.2}/{:.2}% pairs are below/above the boundaries",
                fr(d >> 1 & 1),
                fr(d & 1),
                r.lo,
                r.hi,
                100.0 * n_lo as f64 / q.len() as f64,
                100.0 * n_hi as f64 / q.len() as f64
            );
        }
    }
    pes
}

#[derive(Default, Clone, Copy)]
struct PairAux {
    score: i32,
    sub_sc: i32,
    n_sub: i32,
    n_pp: i32,
    i: [i32; 2],
}

fn pair_hits(opt: &Opt, l2b: &L2b, hit: &mut [Vec<Hit>; 2], pes: &[PeStat; 4], ret: &mut PairAux) {
    ret.i = [-1, -1];
    ret.score = -1;
    ret.sub_sc = -1;
    ret.n_sub = 0;
    ret.n_pp = 0;
    if hit[0].is_empty() || hit[1].is_empty() {
        return;
    }
    let mut pa: Vec<M128> = Vec::with_capacity(hit[0].len() + hit[1].len());
    for r in 0..2 {
        for (i, h) in hit[r].iter_mut().enumerate() {
            h.proper_pair = false;
            pa.push(M128 { x: l2b.ctg[h.tid as usize].off.wrapping_add((if h.rev { h.te } else { h.ts }) as u64), y: (i as u64) << 2 | (h.rev as u64) << 1 | r as u64 });
        }
    }
    radix_sort(pa.as_mut_slice());
    let mut y = [-1i64; 4];
    let mut pp: Vec<M128> = Vec::new();
    for i in 0..pa.len() {
        let pi = pa[i];
        let (ri, ii) = ((pi.y & 1) as usize, (pi.y >> 2) as usize);
        for r in 0..2usize {
            let dir = r << 1 | (pi.y >> 1 & 1) as usize;
            if pes[dir].failed {
                continue;
            }
            let which = r << 1 | ((pi.y & 1) ^ 1) as usize;
            if y[which] < 0 {
                continue;
            }
            let mut k = y[which];
            while k >= 0 {
                let pk = pa[k as usize];
                if (pk.y & 3) as usize != which {
                    k -= 1;
                    continue;
                }
                let (rk, ik) = ((pk.y & 1) as usize, (pk.y >> 2) as usize);
                if hit[ri][ii].tid != hit[rk][ik].tid {
                    break;
                }
                let dist = pi.x.wrapping_sub(pk.x) as i64;
                if dist > pes[dir].hi as i64 {
                    break;
                }
                if dist < pes[dir].lo as i64 {
                    k -= 1;
                    continue;
                }
                hit[rk][ik].proper_pair = true;
                hit[ri][ii].proper_pair = true;
                let mut s = pair_score(&hit[rk][ik], &hit[ri][ii], pes, opt.a);
                if s < 0.0 {
                    s = 0.0;
                }
                let qy = if pk.y & 1 == 0 { (pk.y >> 2) << 32 | (pi.y >> 2) } else { (pi.y >> 2) << 32 | (pk.y >> 2) };
                let qx = ((s + 0.499) as u64) << 32 | (hit[rk][ik].hash ^ hit[ri][ii].hash) as u64;
                pp.push(M128 { x: qx, y: qy });
                k -= 1;
            }
        }
        y[(pi.y & 3) as usize] = i as i64;
    }
    ret.n_pp = pp.len() as i32;
    if !pp.is_empty() {
        let (mut max, mut max2) = (0u64, 0u64);
        let tmp = if opt.a + opt.b > opt.q + opt.e { opt.a + opt.b } else { opt.q + opt.e };
        for q in &pp {
            if q.x > max {
                max2 = max;
                max = q.x;
                ret.i[0] = (q.y >> 32) as i32;
                ret.i[1] = q.y as u32 as i32;
            } else if q.x > max2 {
                max2 = q.x;
            }
        }
        ret.score = (max >> 32) as i32;
        ret.sub_sc = (max2 >> 32) as i32;
        for q in &pp {
            if (q.x >> 32) >= (ret.score - tmp) as i64 as u64 {
                ret.n_sub += 1;
            }
        }
    }
}

/// mb_ungap: a Hough-transform-like search for the best ungapped diagonal by k-mer hits.
/// ungap's scratch, one per pairing thread: the k-mer table, all zero between calls (a call clears the entries its
/// query set), and the diagonal counts. The C allocates and zeroes both per call.
#[derive(Default)]
pub struct UgBuf {
    h: Vec<u16>,
    a: Vec<i32>,
    refs: Vec<u8>,
}

#[allow(clippy::too_many_arguments)]
fn ungap(qseq: &[u8], tseq: &[u8], kmer: i32, mt: i32, max_i: &mut i32, n_good: &mut i32, n_kmer: &mut i32, ug: &mut UgBuf) -> i32 {
    const C2T: [u8; 4] = [0, 3, 2, 3];
    const G2A: [u8; 4] = [0, 1, 0, 3];
    let (qlen, tlen) = (qseq.len(), tseq.len());
    let cap = 1usize << (kmer * 2);
    let mask = (cap - 1) as u16;
    *max_i = -1;
    *n_good = 0;
    *n_kmer = 0;
    if qlen >= u16::MAX as usize {
        return 0;
    }
    if ug.h.len() != cap {
        ug.h.clear();
        ug.h.resize(cap, 0);
    }
    ug.a.clear();
    ug.a.resize(tlen, 0);
    let (h, a) = (&mut ug.h, &mut ug.a);
    let conv = |c: u8| -> u8 {
        match mt {
            1 => C2T[c as usize],
            2 => G2A[c as usize],
            _ => c,
        }
    };
    let (mut x, mut l) = (0u16, 0i32);
    for i in 0..qlen {
        if qseq[i] < 4 {
            x = ((x as u32) << 2 | conv(qseq[i]) as u32) as u16 & mask;
            l += 1;
            if l >= kmer {
                if h[x as usize] == 0 {
                    *n_kmer += 1;
                }
                h[x as usize] = i as u16;
            }
        } else {
            x = 0;
            l = 0;
        }
    }
    let (mut x, mut l) = (0u16, 0i32);
    for i in 0..tlen {
        if tseq[i] < 4 {
            x = ((x as u32) << 2 | conv(tseq[i]) as u32) as u16 & mask;
            l += 1;
            if l >= kmer && h[x as usize] > 0 && i >= h[x as usize] as usize {
                a[i - h[x as usize] as usize] += 1;
            }
        } else {
            x = 0;
            l = 0;
        }
    }
    let mut max = 0i32;
    for (i, &v) in a.iter().enumerate() {
        if max < v {
            max = v;
            *max_i = i as i32;
        }
    }
    *n_good = a.iter().filter(|&&v| v > max >> 1).count() as i32;
    // the table back to all zero: the entries the query set
    let (mut x, mut l) = (0u16, 0i32);
    for &c in qseq {
        if c < 4 {
            x = ((x as u32) << 2 | conv(c) as u32) as u16 & mask;
            l += 1;
            if l >= kmer {
                h[x as usize] = 0;
            }
        } else {
            x = 0;
            l = 0;
        }
    }
    max
}

#[allow(clippy::too_many_arguments)]
#[allow(clippy::too_many_arguments)]
fn matesw_align(opt: &Opt, qseq: &mut [u8], tseq: &mut [u8], h: &mut Hit, min_sc: i32, mt: i32, ez: &mut Ez, kb: &mut KswBuf, rc: &mut RescueCtx) {
    let (qlen, tlen) = (qseq.len() as i32, tseq.len() as i32);
    let max_sc = if qlen < tlen { qlen } else { tlen };
    let b_mm = (opt.b + opt.a - 1) / opt.a;
    let b_ts = (opt.b_ts + opt.a - 1) / opt.a;
    let b_ambi = (opt.b_ambi + opt.a - 1) / opt.a;
    let gapo = (opt.q + opt.a - 1) / opt.a;
    let gape = (opt.e + opt.a - 1) / opt.a;
    *h = Hit::default();
    if max_sc >= 32767 {
        return;
    }
    let mut mat = [0i8; 25];
    ksw2::gen_nt4_mat(&mut mat, 1, b_mm as i8, b_ts as i8, b_ambi as i8, mt);
    let sz = if max_sc < 255 - b_mm { 1 } else { 2 };
    let xtra = ksw2::LL_SUBO | opt.min_len;
    let gpu_ok = sz == 1 && qlen <= crate::gpu::QLEN_MAX && mt == 0;
    if rc.mode == RescueMode::Collect {
        // recorded for the GPU, aligned before the replay pass
        if gpu_ok {
            rc.add(qseq, tseq, xtra & 0xffff);
        }
        return;
    }
    let gpu_rst = if rc.mode == RescueMode::Replay && gpu_ok { rc.take() } else { None };
    let rst = match gpu_rst {
        Some(r) => r,
        None => {
            let mut qp = ksw2::ll_qinit(sz, qlen, qseq, 5, &mat);
            if sz == 1 { ksw2::ll_u8_core(&mut qp, tlen, tseq, gapo, gape, xtra) } else { ksw2::ll_i16_core(&mut qp, tlen, tseq, gapo, gape, xtra) }
        }
    };
    if rst.score >= opt.min_dp_max && rst.score >= min_sc {
        let (te, qe) = (rst.te + 1, rst.qe + 1);
        let mut ksw_flag = ksw2::EZ_EXTZ_ONLY | ksw2::EZ_RIGHT | ksw2::EZ_REV_CIGAR;
        qseq[..qe as usize].reverse();
        tseq[..te as usize].reverse();
        ksw2::gen_nt4_mat(&mut mat, opt.a as i8, opt.b as i8, opt.b_ts as i8, opt.b_ambi as i8, mt);
        if mt != 0 {
            ksw_flag |= ksw2::EZ_GENERIC_SC;
        }
        ksw2::extz2(kb, qe, qseq, te, tseq, 5, &mat, opt.q as i8, opt.e as i8, opt.bw, opt.zdrop, opt.end_bonus, ksw_flag, ez);
        qseq[..qe as usize].reverse();
        tseq[..te as usize].reverse();
        if !ez.cigar.is_empty() && ez.max as i32 >= opt.min_dp_max * opt.a {
            append_cigar(h, &ez.cigar);
            h.rescued = true;
            h.qe = qe;
            h.te = te as i64;
            h.ts = te as i64 - if ez.reach_end { ez.mqe_t as i64 + 1 } else { ez.max_t as i64 + 1 };
            h.qs = qe - if ez.reach_end { qe } else { ez.max_q + 1 };
            {
                let p = h.p.as_mut().unwrap();
                p.dp_max = ez.max as i32;
                p.dp_score = ez.max as i32;
                p.dp_max2 = fmadd(ez.max as f64 / rst.score as f64, rst.score2 as f64, 0.499) as i32;
                if p.dp_max2 < 0 {
                    p.dp_max2 = 0;
                }
            }
            h.score = rst.score;
            h.score0 = rst.score;
            h.subsc = rst.score2;
            h.cnt = 0;
            h.as_ = -1;
            h.parent = PARENT_UNSET;
            let (qs, ts) = (h.qs as usize, h.ts as usize);
            update_extra(h, &qseq[qs..], &tseq[ts..], &mat, opt.q as i8, opt.e as i8, opt.flag, false);
        }
    }
}

/// mb_matesw_core: the mate of h0 looked for in each permitted orientation's window; a rescued hit is appended to h1.
#[allow(clippy::too_many_arguments)]
fn matesw_core(opt: &Opt, l2b: &L2b, pes: &[PeStat; 4], h0: &Hit, r0: usize, seq: &mut [Vec<u8>; 2], mt0: i32, h1: &mut Vec<Hit>, min_sc: i32, ez: &mut Ez, kb: &mut KswBuf, ug: &mut UgBuf, rc: &mut RescueCtx) -> Option<usize> {
    let len = seq[0].len() as i64;
    let skip: [bool; 4] = [pes[0].failed, pes[1].failed, pes[2].failed, pes[3].failed];
    if skip.iter().all(|&s| s) {
        return None;
    }
    let mut ret = None;
    let pos5 = if h0.rev { h0.te } else { h0.ts };
    for dir in 0..4usize {
        if skip[dir] {
            continue;
        }
        let is_rev = ((dir >> 1 != (dir & 1)) as usize) ^ h0.rev as usize;
        let is_larger = if dir >> 1 != (dir & 1) { (dir >> 1) ^ is_rev } else { (dir >> 1) ^ r0 ^ h0.rev as usize };
        let mut ts = (if is_larger != 0 { pos5 + pes[dir].lo as i64 } else { pos5 - pes[dir].hi as i64 }) - if is_rev == 0 { 0 } else { len };
        let mut te = (if is_larger != 0 { pos5 + pes[dir].hi as i64 } else { pos5 - pes[dir].lo as i64 }) + if is_rev == 0 { len } else { 0 };
        if ts < 0 {
            ts = 0;
        }
        let clen = l2b.ctg[h0.tid as usize].len as i64;
        if te > clen {
            te = clen;
        }
        if te - ts > len {
            let (mut ts2, mut te2) = (ts, te);
            let (mut max_i, mut n_good, mut n_kmer) = (0, 0, 0);
            let mut refs = std::mem::take(&mut ug.refs);
            refs.clear();
            refs.resize((te - ts) as usize, 0);
            let mt = if is_rev != 0 { match mt0 { 0 => 0, 1 => 2, _ => 1 } } else { mt0 };
            l2b.getseq(h0.tid, ts, te, &mut refs);
            let max_ug = ungap(&seq[is_rev], &refs, 7, mt, &mut max_i, &mut n_good, &mut n_kmer, ug);
            if max_ug >= 10 && max_ug as i64 >= len >> 1 && n_good == 1 {
                ts2 = ts + max_i as i64 - len / 2;
                te2 = ts2 + len * 2;
                if ts2 < ts {
                    ts2 = ts;
                }
                if te2 > te {
                    te2 = te;
                }
            }
            let mut ht = Hit::default();
            rc.cur_dir = dir as i32;
            if max_ug >= 10 || max_ug as f64 >= n_kmer as f64 * 0.33 {
                let (a, b) = ((ts2 - ts) as usize, (te2 - ts) as usize);
                matesw_align(opt, &mut seq[is_rev], &mut refs[a..b], &mut ht, min_sc, mt, ez, kb, rc);
            }
            ug.refs = refs;
            if ht.p.is_some() {
                ht.tid = h0.tid;
                ht.ts += ts2;
                ht.te += ts2;
                ht.rev = is_rev != 0;
                if is_rev != 0 {
                    let qt = ht.qs;
                    ht.qs = len as i32 - ht.qe;
                    ht.qe = len as i32 - qt;
                }
                h1.push(ht);
                ret = Some(h1.len() - 1);
            }
        }
    }
    ret
}

#[allow(clippy::too_many_arguments)]
fn matesw(opt: &Opt, l2b: &L2b, hit: &mut [Vec<Hit>; 2], pes: &[PeStat; 4], paux0: &PairAux, qseq: [&[u8]; 2], is_meth: bool, ez: &mut Ez, kb: &mut KswBuf, ug: &mut UgBuf, rc: &mut RescueCtx) -> i32 {
    if opt.max_rescue == 0 {
        return 0;
    }
    let n_hit0 = [hit[0].len(), hit[1].len()];
    let mut a: Vec<M128> = Vec::new();
    for r in 0..2 {
        let h0 = &hit[r];
        let mut m = 0;
        let mut i = 0;
        while i < h0.len() && m < opt.max_rescue {
            let dp = h0[i].p.as_ref().unwrap().dp_max;
            if !h0[i].proper_pair && dp >= h0[0].p.as_ref().unwrap().dp_max - opt.pen_unpair * opt.a {
                a.push(M128 { x: (dp as u32 as u64) << 32 | h0[i].hash as u64, y: (i << 1 | r) as u64 });
                m += 1;
            }
            i += 1;
        }
    }
    if a.is_empty() {
        return 0;
    }
    radix_sort(a.as_mut_slice());
    let mut qs: [[Vec<u8>; 2]; 2] = Default::default();
    for r in 0..2 {
        let f: Vec<u8> = qseq[r].iter().map(|&c| NT4[c as usize]).collect();
        let rc: Vec<u8> = f.iter().rev().map(|&c| if c < 4 { 3 - c } else { 4 }).collect();
        qs[r] = [f, rc];
    }
    let min_sc = [hit_sum_score(&hit[0]) / opt.a - opt.pen_unpair, hit_sum_score(&hit[1]) / opt.a - opt.pen_unpair];
    let mut max = [paux0.score, paux0.score];
    let mut max2 = [paux0.sub_sc, paux0.sub_sc];
    let mut skip = [false, false];
    ez.reset();
    for i in (0..a.len()).rev() {
        let r = (a[i].y & 1) as usize;
        let j = (a[i].y >> 1) as usize;
        let mt = if !is_meth { 0 } else if r == 0 { 2 } else { 1 };
        if skip[r] {
            continue;
        }
        let (h0s, h1s) = if r == 0 {
            let (x, y) = hit.split_at_mut(1);
            (&x[0], &mut y[0])
        } else {
            let (x, y) = hit.split_at_mut(1);
            (&y[0], &mut x[0])
        };
        let h0 = &h0s[j];
        rc.cur_i = (a.len() - 1 - i) as i32;
        let res = matesw_core(opt, l2b, pes, h0, r, &mut qs[1 - r], mt, h1s, min_sc[1 - r], ez, kb, ug, rc);
        if let Some(k) = res {
            let sc = pair_score(h0, &h1s[k], pes, opt.a) as i32;
            if sc > max[r] {
                max2[r] = max[r];
                max[r] = sc;
            } else if sc > max2[r] {
                max2[r] = sc;
            }
            if max[r] == max2[r] {
                skip[r] = true;
            }
        }
    }
    ((hit[0].len() - n_hit0[0]) + (hit[1].len() - n_hit0[1])) as i32
}

/// Mate rescue on the GPU (SAMTOOLS_RS_ACCEL=gpu, crate::gpu). Pairing runs twice per batch (mapmain.rs): the
/// collect pass runs pair() up to mate rescue and records each local SW the rescue would do (the window after the
/// ungapped prefilter) without aligning; the GPU aligns them all, giving ll_u8_core's answers byte for byte; the
/// replay pass runs pair() as usual and matesw_align takes the GPU's answer for its call. A call is known by
/// (candidate, direction), so the calls replay skips after a rescue are just not read. pair_hits sets proper_pair
/// from the positions alone, so the collect pass leaves the hits as it found them.
#[derive(Default, Clone, Copy, PartialEq, Eq, Debug)]
pub enum RescueMode {
    #[default]
    Off,
    Collect,
    Replay,
}

/// One recorded call: the fragment, the call within it (candidate * 4 + direction), its task in the arena.
#[derive(Clone, Copy, Debug)]
pub struct RescueJob {
    pub frag: u32,
    pub key: i32,
    pub tix: u32,
}

/// The collect pass's crate::gpu::Fill, which outlives the pass.
#[derive(Clone, Copy)]
pub struct FillRef(pub *const crate::gpu::Fill);

// SAFETY: Fill is Sync, and the pointer is only read during the collect pass, which the Fill outlives.
unsafe impl Send for FillRef {}
unsafe impl Sync for FillRef {}

impl Default for FillRef {
    fn default() -> FillRef {
        FillRef(std::ptr::null())
    }
}

#[derive(Default)]
pub struct RescueCtx {
    pub mode: RescueMode,
    pub frag: u32,
    pub fill: FillRef,
    cur_i: i32,
    cur_dir: i32,
    pub jobs: Vec<RescueJob>,
    keys: Vec<i32>,
    res: Vec<[i32; 5]>,
    pos: usize,
}

impl RescueCtx {
    /// Replays a fragment with the GPU's answers for its calls: keys ascending, as recorded, each call's answer
    /// res[tix[k]].
    pub fn replay(&mut self, keys: &[i32], tix: &[u32], res: &[[i32; 5]]) {
        self.mode = RescueMode::Replay;
        self.keys.clear();
        self.keys.extend_from_slice(keys);
        self.res.clear();
        self.res.extend(tix.iter().map(|&t| res[t as usize]));
        self.pos = 0;
    }

    /// Records a call in the arena; one that does not fit is aligned by the replay on the CPU.
    fn add(&mut self, q: &[u8], t: &[u8], minsc: i32) {
        if self.fill.0.is_null() {
            return;
        }
        // SAFETY: the collect pass set fill, and the Fill outlives the pass.
        let fill = unsafe { &*self.fill.0 };
        if let Some(tix) = fill.add(q, t, minsc as u16) {
            self.jobs.push(RescueJob { frag: self.frag, key: self.cur_i * 4 + self.cur_dir, tix });
        }
    }

    /// The GPU's answer for the current call, if it made one.
    fn take(&mut self) -> Option<ksw2::LlRst> {
        let key = self.cur_i * 4 + self.cur_dir;
        while self.pos < self.keys.len() && self.keys[self.pos] < key {
            self.pos += 1; // calls the replay skipped
        }
        if self.pos < self.keys.len() && self.keys[self.pos] == key {
            let x = self.res[self.pos];
            self.pos += 1;
            return Some(ksw2::LlRst { score: x[0], te: x[1], qe: x[2], score2: x[3], te2: x[4] });
        }
        None
    }
}

/// The scoring matesw_align gives ll_u8_core without methylation, for the GPU.
pub fn matesw_scoring(opt: &Opt) -> ([i8; 25], i32, i32) {
    let b_mm = (opt.b + opt.a - 1) / opt.a;
    let b_ts = (opt.b_ts + opt.a - 1) / opt.a;
    let b_ambi = (opt.b_ambi + opt.a - 1) / opt.a;
    let mut mat = [0i8; 25];
    ksw2::gen_nt4_mat(&mut mat, 1, b_mm as i8, b_ts as i8, b_ambi as i8, 0);
    (mat, (opt.q + opt.a - 1) / opt.a, (opt.e + opt.a - 1) / opt.a)
}

/// Per-thread scratch for pairing.
#[derive(Default)]
pub struct PairBuf {
    ez: Ez,
    kb: KswBuf,
    cov: Vec<u64>,
    w: Vec<usize>,
    ug: UgBuf,
    pub rc: RescueCtx,
}

/// mb_pair: the best pair chosen (and mapping qualities set) for one read pair's hits.
pub fn pair(opt: &Opt, l2b: &L2b, hit: &mut [Vec<Hit>; 2], pes: &[PeStat; 4], qlen: [i32; 2], qseq: [&[u8]; 2], pb: &mut PairBuf) {
    const PE_BONUS: i32 = 4;
    let is_meth = opt.flag & F_METH != 0;
    let mut reset_sam_pri = true;
    if hit[0].is_empty() && hit[1].is_empty() {
        return;
    }
    let sr0 = if !hit[0].is_empty() { hit[0][0].seed_ratio as i32 } else { 255 };
    let sr1 = if !hit[1].is_empty() { hit[1][0].seed_ratio as i32 } else { 255 };
    let min_seed_ratio = if sr0 < sr1 { sr0 } else { sr1 };
    let mut paux = PairAux::default();
    pair_hits(opt, l2b, hit, pes, &mut paux);
    let do_matesw = !(paux.n_pp > 0 && paux.score == paux.sub_sc);
    if do_matesw && opt.max_rescue > 0 {
        let sub_diff = if opt.a + opt.b > opt.q + opt.e { opt.a + opt.b } else { opt.q + opt.e };
        let n_add = matesw(opt, l2b, hit, pes, &paux, qseq, is_meth, &mut pb.ez, &mut pb.kb, &mut pb.ug, &mut pb.rc);
        if pb.rc.mode == RescueMode::Collect {
            return; // nothing rescued, nothing changed
        }
        if n_add > 0 {
            for r in 0..2 {
                for h in hit[r].iter_mut() {
                    if !h.rescued {
                        h.n_sub = 0;
                        h.subsc = 0;
                        h.p.as_mut().unwrap().dp_max2 = 0;
                    }
                }
                hit_sort(&mut hit[r]);
                set_parent(opt.mask_level, opt.mask_len, &mut hit[r], sub_diff, false, &mut pb.cov, &mut pb.w);
                set_mapq(qlen[r], &mut hit[r], opt.min_chain_score, opt.a, opt.is_sr(qlen[r]), opt.max_sr_len);
            }
            pair_hits(opt, l2b, hit, pes, &mut paux);
        }
    }
    if pb.rc.mode == RescueMode::Collect {
        return; // no rescue for this pair
    }
    if paux.n_pp != 0 {
        let mut dp_max_se = [0i32; 2];
        let mut dp_max_se2 = [0i32; 2];
        for r in 0..2 {
            for h in hit[r].iter() {
                let d = h.p.as_ref().unwrap().dp_max;
                if dp_max_se[r] < d {
                    dp_max_se2[r] = dp_max_se[r];
                    dp_max_se[r] = d;
                } else if dp_max_se2[r] < d {
                    dp_max_se2[r] = d;
                }
            }
        }
        let score_se = dp_max_se[0] + dp_max_se[1];
        let score_se2 = dp_max_se2[0] + dp_max_se2[1];
        sync_high_cov(&mut hit[0]);
        sync_high_cov(&mut hit[1]);
        for r in 0..2 {
            for h in hit[r].iter_mut() {
                h.proper_pair = false;
            }
        }
        if paux.score >= score_se - opt.pen_unpair * opt.a {
            let mut score2 = paux.sub_sc;
            let hi = [paux.i[0] as usize, paux.i[1] as usize];
            assert!(!hit[0].is_empty() && !hit[1].is_empty());
            let (h0, h1) = (&hit[0][hi[0]], &hit[1][hi[1]]);
            let identity = (h0.mlen + h1.mlen) as f64 / (h0.blen + h1.blen) as f64;
            if (h0.id != h0.parent || h1.id != h1.parent) && score2 < score_se - opt.pen_unpair * opt.a {
                score2 = score_se - opt.pen_unpair * opt.a;
            }
            let mut diff = paux.score - score2;
            if diff > paux.score + PE_BONUS * opt.a - score_se2 {
                diff = paux.score + PE_BONUS * opt.a - score_se2;
            }
            let l = ((paux.n_sub + 1) as f64).ln();
            let t = 6.02 * identity * identity * diff as f64 / opt.a as f64;
            let mut mapq_pe = (fmadd(l, -4.343, t) + 0.499) as i32;
            if mapq_pe < 0 {
                mapq_pe = 0;
            }
            let fh = h0.frac_high as f64 / 255.0 + h1.frac_high as f64 / 255.0;
            mapq_pe = fmadd(mapq_pe as f64, fmadd(fh, -0.5, 1.0), 0.499) as i32;
            if min_seed_ratio < 50 {
                mapq_pe = (mapq_pe as f64 * (min_seed_ratio as f64 * min_seed_ratio as f64 / 2500.0)) as i32;
            }
            if mapq_pe > 60 {
                mapq_pe = 60;
            }
            if mapq_pe <= 0 && paux.score > score2 {
                mapq_pe = 1;
            }
            for r in 0..2 {
                let n = hit[r].len();
                let hr = hi[r];
                {
                    let h = &mut hit[r][hr];
                    if n == 1 {
                        h.mapq = if h.mapq > mapq_pe { h.mapq } else { mapq_pe };
                    } else {
                        h.mapq = if h.mapq > mapq_pe { mapq_pe } else { (fmadd(h.mapq as f64, 0.2, mapq_pe as f64 * 0.8) + 0.499) as i32 };
                    }
                }
                if hit[r][hr].id != hit[r][hr].parent {
                    let pidx = hit[r][hr].parent as usize;
                    let pid = hit[r][pidx].id;
                    let hid = hit[r][hr].id;
                    for x in hit[r].iter_mut() {
                        if x.parent == pid {
                            x.parent = hid;
                        }
                    }
                    hit[r][pidx].mapq = 0;
                }
                for i in 0..n {
                    if i != hr && hit[r][i].id == hit[r][i].parent {
                        let (pqs, pqe) = (hit[r][i].qs, hit[r][i].qe);
                        let (qqs, qqe) = (hit[r][hr].qs, hit[r][hr].qe);
                        let ol = if pqe <= qqs || pqs >= qqe { 0 } else { (if pqe < qqe { pqe } else { qqe }) - (if pqs > qqs { pqs } else { qqs }) };
                        if ol as f32 > opt.mask_level * (pqe - pqs) as f32 {
                            let pid = hit[r][i].id;
                            let qid = hit[r][hr].id;
                            for x in hit[r].iter_mut() {
                                if x.parent == pid {
                                    x.parent = qid;
                                }
                            }
                            hit[r][i].mapq = 0;
                        }
                    }
                }
                for x in hit[r].iter_mut() {
                    x.sam_pri = false;
                    x.proper_pair = x.id == x.parent;
                }
                hit[r][hr].sam_pri = true;
            }
            if opt.flag & F_PRIMARY5 != 0 {
                let p0 = set_sam_pri(&mut hit[0], true);
                let p1 = set_sam_pri(&mut hit[1], true);
                if p0 as usize != hi[0] || p1 as usize != hi[1] {
                    for r in 0..2 {
                        for x in hit[r].iter_mut() {
                            x.proper_pair = false;
                        }
                    }
                }
            }
            reset_sam_pri = false;
        } else {
            let diff = score_se - opt.pen_unpair * opt.a - paux.score;
            let mapq_pe = 6 * diff / opt.a;
            for r in 0..2 {
                for h in hit[r].iter_mut() {
                    h.mapq = if h.mapq < mapq_pe { h.mapq } else { mapq_pe };
                }
            }
        }
    }
    if reset_sam_pri {
        set_sam_pri(&mut hit[0], opt.flag & F_PRIMARY5 != 0);
        set_sam_pri(&mut hit[1], opt.flag & F_PRIMARY5 != 0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// ungap as the C has it, its tables allocated and zeroed per call: the reference.
    fn ungap_c(qseq: &[u8], tseq: &[u8], kmer: i32, mt: i32) -> (i32, i32, i32, i32) {
        const C2T: [u8; 4] = [0, 3, 2, 3];
        const G2A: [u8; 4] = [0, 1, 0, 3];
        let conv = |c: u8| -> u8 {
            match mt {
                1 => C2T[c as usize],
                2 => G2A[c as usize],
                _ => c,
            }
        };
        let cap = 1usize << (kmer * 2);
        let mask = (cap - 1) as u16;
        let (mut max_i, mut n_kmer) = (-1i32, 0i32);
        let mut a = vec![0i32; tseq.len()];
        let mut h = vec![0u16; cap];
        let (mut x, mut l) = (0u16, 0i32);
        for (i, &c) in qseq.iter().enumerate() {
            if c < 4 {
                x = ((x as u32) << 2 | conv(c) as u32) as u16 & mask;
                l += 1;
                if l >= kmer {
                    if h[x as usize] == 0 {
                        n_kmer += 1;
                    }
                    h[x as usize] = i as u16;
                }
            } else {
                (x, l) = (0, 0);
            }
        }
        let (mut x, mut l) = (0u16, 0i32);
        for (i, &c) in tseq.iter().enumerate() {
            if c < 4 {
                x = ((x as u32) << 2 | conv(c) as u32) as u16 & mask;
                l += 1;
                if l >= kmer && h[x as usize] > 0 && i >= h[x as usize] as usize {
                    a[i - h[x as usize] as usize] += 1;
                }
            } else {
                (x, l) = (0, 0);
            }
        }
        let mut max = 0i32;
        for (i, &v) in a.iter().enumerate() {
            if max < v {
                max = v;
                max_i = i as i32;
            }
        }
        (max, max_i, a.iter().filter(|&&v| v > max >> 1).count() as i32, n_kmer)
    }

    /// A run of calls through one UgBuf (its table cleared by each call) answers as the C's fresh tables do.
    #[test]
    fn ungap_reused_table_matches_c() {
        let mut s = 11u64;
        let mut ug = UgBuf::default();
        for it in 0..3000 {
            let base = |s: &mut u64| if crate::util::splitmix64(s) % 40 == 0 { 4 } else { (crate::util::splitmix64(s) % 4) as u8 };
            let ql = 1 + (crate::util::splitmix64(&mut s) % 300) as usize;
            let q: Vec<u8> = (0..ql).map(|_| base(&mut s)).collect();
            let tl = (crate::util::splitmix64(&mut s) % 1500) as usize;
            let mut t: Vec<u8> = (0..tl).map(|_| base(&mut s)).collect();
            if tl > ql && it % 2 == 0 {
                let at = (crate::util::splitmix64(&mut s) % (tl - ql) as u64) as usize;
                t[at..at + ql].copy_from_slice(&q);
            }
            let mt = (it % 3) as i32;
            let (mut max_i, mut n_good, mut n_kmer) = (0, 0, 0);
            let max = ungap(&q, &t, 7, mt, &mut max_i, &mut n_good, &mut n_kmer, &mut ug);
            assert_eq!((max, max_i, n_good, n_kmer), ungap_c(&q, &t, 7, mt), "it {it}");
            assert!(ug.h.iter().all(|&v| v == 0), "it {it}: the table is not back to zero");
        }
    }
}
