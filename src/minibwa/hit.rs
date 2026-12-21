//! map-algo.c: chains to hits, primary/secondary assignment, filtering, mapping quality, and mb_map_sai (one read
//! from its seed intervals to its final hits).

use crate::bwt::Sai;
use crate::l2b::L2b;
use crate::lchain::{lchain_dp, ChainBuf};
use crate::opt::{Opt, F_NO_ALN, F_PRIMARY5};
use crate::radix::{radix_sort, M128};
use crate::seed::{anchor, anchor_sort, Anchor, AnchorBuf};
use crate::util::{fmadd, fmsub, hash64, hash_str, NT4};

pub const PARENT_UNSET: i32 = -1;
pub const PARENT_TMP_PRI: i32 = -2;

/// mb_extra_t: the base alignment (CIGAR as BAM-style u32s; the cs/MD string, when asked for, kept beside it).
#[derive(Clone, Default, Debug)]
pub struct Extra {
    pub dp_score: i32,
    pub dp_max0: i32,
    pub dp_max: i32,
    pub dp_max2: i32,
    pub n_ambi: u32,
    pub cs: bool,
    pub cigar: Vec<u32>,
    pub cs_str: Vec<u8>,
}

/// mb_hit_t
#[derive(Clone, Default, Debug)]
pub struct Hit {
    pub tid: i64,
    pub ts: i64,
    pub te: i64,
    pub id: i32,
    pub cnt: i32,
    pub score: i32,
    pub score0: i32,
    pub as_: i32,
    pub qs: i32,
    pub qe: i32,
    pub parent: i32,
    pub n_sub: i32,
    pub subsc: i32,
    pub mlen: i32,
    pub blen: i32,
    pub mapq: i32,
    pub hash: u32,
    pub rev: bool,
    pub proper_pair: bool,
    pub sam_pri: bool,
    pub flt: bool,
    pub inv: bool,
    pub split: u8,
    pub split_inv: bool,
    pub rescued: bool,
    pub frac_high: u8,
    pub seed_ratio: u8,
    pub p: Option<Box<Extra>>,
}

/// mb_cal_mblen: matching and block lengths along a chain's anchors.
pub fn cal_mblen(a: &[Anchor], blen_: &mut i32) -> i32 {
    *blen_ = 0;
    if a.is_empty() {
        return 0;
    }
    let mut mlen = a[0].len as i64;
    let mut blen = a[0].len as i64;
    for i in 1..a.len() {
        let span = a[i].len;
        let tl = (a[i].tpos as i32).wrapping_sub(a[i - 1].tpos as i32);
        let ql = a[i].qpos - a[i - 1].qpos;
        blen += if tl > ql { tl } else { ql } as i64;
        mlen += if tl > span && ql > span { span } else if tl < ql { tl } else { ql } as i64;
    }
    *blen_ = blen as i32;
    mlen as i32
}

/// mb_hit_set_coor (r.as_ and r.cnt set)
pub fn hit_set_coor(r: &mut Hit, qlen: i32, a: &[Anchor]) {
    let k = r.as_ as usize;
    let ak0 = a[k];
    let ak1 = a[k + r.cnt as usize - 1];
    r.tid = (ak0.sid >> 1) as i64;
    r.rev = ak0.sid & 1 != 0;
    r.ts = ak0.tpos + 1 - ak0.len as i64;
    r.te = ak1.tpos + 1;
    if !r.rev {
        r.qs = ak0.qpos + 1 - ak0.len;
        r.qe = ak1.qpos + 1;
    } else {
        r.qs = qlen - (ak1.qpos + 1);
        r.qe = qlen - (ak0.qpos + 1 - ak0.len);
    }
    let mut blen = 0;
    r.mlen = cal_mblen(&a[k..k + r.cnt as usize], &mut blen);
    r.blen = blen;
}

/// mb_cal_high_cov: query bases covered by seeds with more than max_occ occurrences.
fn cal_high_cov(sai: &[Sai], max_occ: i32, b: &mut Vec<u64>) -> i32 {
    b.clear();
    for s in sai {
        if s.size > max_occ as i64 as u64 {
            b.push(s.info);
        }
    }
    if b.is_empty() {
        return 0;
    }
    radix_sort(b.as_mut_slice());
    let (mut hi_st, mut hi_en, mut hi_cov) = ((b[0] >> 32) as i32, b[0] as i32, 0i32);
    for &x in &b[1..] {
        let (st, en) = ((x >> 32) as i32, x as i32);
        if st > hi_en {
            hi_cov += hi_en - hi_st;
            hi_st = st;
            hi_en = en;
        } else {
            hi_en = if hi_en > en { hi_en } else { en };
        }
    }
    hi_cov + hi_en - hi_st
}

/// mb_sync_high_cov
pub fn sync_high_cov(h: &mut [Hit]) {
    let m = h.iter().map(|x| x.frac_high).max().unwrap_or(0);
    for x in h.iter_mut() {
        x.frac_high = m;
    }
}

/// mb_gen_hit: chains to hits, best score first (ties broken by a hash of the first anchor).
fn gen_hit(hash: u32, qlen: i32, u: &[u64], a: &[Anchor], z: &mut Vec<M128>) -> Vec<Hit> {
    let n_u = u.len();
    if n_u == 0 {
        return Vec::new();
    }
    z.clear();
    let mut k = 0usize;
    for &ui in u {
        let h = hash64((hash64(a[k].tpos as u64).wrapping_add(hash64(a[k].qpos as i64 as u64))) ^ hash as u64) as u32;
        z.push(M128 { x: ui ^ h as u64, y: (k as u64) << 32 | (ui as u32 as u64) });
        k += ui as u32 as usize;
    }
    radix_sort(z.as_mut_slice());
    z.reverse();
    let mut r = Vec::with_capacity(n_u);
    for (i, zi) in z.iter().enumerate() {
        let mut h = Hit {
            id: i as i32,
            parent: PARENT_UNSET,
            score: (zi.x >> 32) as i32,
            score0: (zi.x >> 32) as i32,
            hash: zi.x as u32,
            cnt: zi.y as i32,
            as_: (zi.y >> 32) as i32,
            ..Default::default()
        };
        hit_set_coor(&mut h, qlen, a);
        r.push(h);
    }
    r
}

/// mb_split_hit: r keeps its first n anchors, r2 gets the rest.
pub fn split_hit(r: &mut Hit, r2: &mut Hit, n: i32, qlen: i32, a: &[Anchor]) {
    if n <= 0 || n >= r.cnt {
        return;
    }
    *r2 = Hit { p: None, ..r.clone_shallow() };
    r2.id = -1;
    r2.sam_pri = false;
    r2.split_inv = false;
    r2.cnt = r.cnt - n;
    r2.score = ((r.score as f32 * (r2.cnt as f32 / r.cnt as f32)) as f64 + 0.499) as i32;
    r2.as_ = r.as_ + n;
    if r.parent == r.id {
        r2.parent = PARENT_TMP_PRI;
    }
    hit_set_coor(r2, qlen, a);
    r.cnt -= r2.cnt;
    r.score -= r2.score;
    hit_set_coor(r, qlen, a);
    r.split |= 1;
    r2.split |= 2;
}

impl Hit {
    /// A copy of every field but the alignment (the C copies the struct and then clears p).
    pub fn clone_shallow(&self) -> Hit {
        Hit { p: None, ..self.clone_fields() }
    }

    fn clone_fields(&self) -> Hit {
        Hit {
            tid: self.tid,
            ts: self.ts,
            te: self.te,
            id: self.id,
            cnt: self.cnt,
            score: self.score,
            score0: self.score0,
            as_: self.as_,
            qs: self.qs,
            qe: self.qe,
            parent: self.parent,
            n_sub: self.n_sub,
            subsc: self.subsc,
            mlen: self.mlen,
            blen: self.blen,
            mapq: self.mapq,
            hash: self.hash,
            rev: self.rev,
            proper_pair: self.proper_pair,
            sam_pri: self.sam_pri,
            flt: self.flt,
            inv: self.inv,
            split: self.split,
            split_inv: self.split_inv,
            rescued: self.rescued,
            frac_high: self.frac_high,
            seed_ratio: self.seed_ratio,
            p: None,
        }
    }
}

/// mb_sync_hits: ids and parents renumbered after hits were removed or inserted.
pub fn sync_hits(regs: &mut [Hit]) {
    let n = regs.len();
    if n == 0 {
        return;
    }
    let max_id = regs.iter().map(|r| r.id).max().unwrap_or(-1);
    let n_tmp = (max_id + 1).max(0) as usize;
    let mut tmp = vec![-1i32; n_tmp];
    for (i, r) in regs.iter().enumerate() {
        if r.id >= 0 {
            tmp[r.id as usize] = i as i32;
        }
    }
    for (i, r) in regs.iter_mut().enumerate() {
        r.id = i as i32;
        if r.parent == PARENT_TMP_PRI {
            r.parent = i as i32;
        } else if r.parent >= 0 && (r.parent as usize) < n_tmp && tmp[r.parent as usize] >= 0 {
            r.parent = tmp[r.parent as usize];
        } else {
            r.parent = PARENT_UNSET;
        }
    }
    set_sam_pri(regs, false);
}

fn update_sub(r: &mut [Hit], i: usize, pj: usize, mask_level: f32, mask_len: i32, sub_diff: i32, uncov_len: i32) -> i32 {
    let (si, ei, sj, ej) = (r[i].qs, r[i].qe, r[pj].qs, r[pj].qe);
    if ej <= si || sj >= ei {
        return 0;
    }
    let min = if ej - sj < ei - si { ej - sj } else { ei - si };
    let max = if ej - sj > ei - si { ej - sj } else { ei - si };
    let ol = if ej <= si || sj >= ei { 0 } else { (if ej < ei { ej } else { ei }) - (if sj > si { sj } else { si }) };
    if ol as f64 / min as f64 - uncov_len as f64 / max as f64 > mask_level as f64 && uncov_len <= mask_len {
        let mut cnt_sub = 0;
        let sci = r[i].score;
        r[i].parent = r[pj].parent;
        r[pj].subsc = if r[pj].subsc > sci { r[pj].subsc } else { sci };
        let differ = r[pj].tid != r[i].tid || r[pj].ts != r[i].ts || r[pj].te != r[i].te || ol != min;
        if r[pj].p.is_some() && r[i].p.is_some() && differ {
            let sci = r[i].p.as_ref().unwrap().dp_max;
            let rp = r[pj].p.as_mut().unwrap();
            rp.dp_max2 = if rp.dp_max2 > sci { rp.dp_max2 } else { sci };
            if rp.dp_max - sci <= sub_diff {
                cnt_sub = 1;
            }
        }
        if cnt_sub != 0 {
            r[pj].n_sub += 1;
        }
        1
    } else {
        0
    }
}

/// mb_set_parent: each hit becomes primary or the secondary of the primary it overlaps on the query.
pub fn set_parent(mask_level: f32, mask_len: i32, r: &mut [Hit], sub_diff: i32, hard_mask_level: bool, cov: &mut Vec<u64>, w: &mut Vec<usize>) {
    let n = r.len();
    if n == 0 {
        return;
    }
    for (i, x) in r.iter_mut().enumerate() {
        x.id = i as i32;
    }
    w.clear();
    w.push(0);
    r[0].parent = 0;
    for i in 1..n {
        let (si, ei) = (r[i].qs, r[i].qe);
        let mut uncov_len = 0i32;
        let mut n_par = 0;
        let mut add = false;
        if !hard_mask_level {
            cov.clear();
            for &wj in w.iter() {
                let (mut sj, mut ej) = (r[wj].qs, r[wj].qe);
                if ej <= si || sj >= ei {
                    continue;
                }
                if sj < si {
                    sj = si;
                }
                if ej > ei {
                    ej = ei;
                }
                cov.push((sj as u32 as u64) << 32 | ej as u32 as u64);
            }
            if cov.is_empty() {
                add = true;
            } else {
                let mut x = si;
                radix_sort(cov.as_mut_slice());
                for &c in cov.iter() {
                    if ((c >> 32) as i32) > x {
                        uncov_len += (c >> 32) as i32 - x;
                    }
                    x = if c as i32 > x { c as i32 } else { x };
                }
                if ei > x {
                    uncov_len += ei - x;
                }
            }
        }
        if !add {
            let (mut max_ol, mut max_j) = (0i32, -1i64);
            for (j, &wj) in w.iter().enumerate() {
                let (sj, ej) = (r[wj].qs, r[wj].qe);
                let ol = if ej <= si || sj >= ei { 0 } else { (if ej < ei { ej } else { ei }) - (if sj > si { sj } else { si }) };
                if max_ol < ol {
                    max_ol = ol;
                    max_j = j as i64;
                }
            }
            if max_j >= 0 {
                n_par += update_sub(r, i, w[max_j as usize], mask_level, mask_len, sub_diff, uncov_len);
                let mut j = 0;
                while j < w.len() && n_par == 0 {
                    n_par += update_sub(r, i, w[j], mask_level, mask_len, sub_diff, uncov_len);
                    j += 1;
                }
            }
        }
        if n_par == 0 {
            w.push(i);
            r[i].parent = i as i32;
            r[i].n_sub = 0;
        }
    }
}

/// mb_set_sam_pri: the SAM primary among the primaries (the first, or the leftmost on the query with -5).
pub fn set_sam_pri(r: &mut [Hit], is_primary5: bool) -> i32 {
    let n = r.len();
    if n == 0 {
        return -1;
    }
    let (mut n_pri, mut min_i, mut min_qs, mut first_i) = (0, -1i32, -1i32, -1i32);
    for (i, x) in r.iter_mut().enumerate() {
        x.sam_pri = false;
        if x.id != x.parent {
            continue;
        }
        n_pri += 1;
        if n_pri == 1 {
            first_i = i as i32;
        }
        if min_qs < 0 || x.qs < min_qs {
            min_i = i as i32;
            min_qs = x.qs;
        }
    }
    if n_pri == 0 {
        crate::util::die_abort();
    }
    let new_pri = if is_primary5 { min_i } else { first_i };
    r[new_pri as usize].sam_pri = true;
    new_pri
}

/// mb_select_sub: secondaries kept only when close enough to their primary, at most best_n of them.
pub fn select_sub(pri_ratio: f32, min_diff: i32, best_n: i32, r: &mut Vec<Hit>) {
    if pri_ratio > 0.0 && !r.is_empty() {
        let n = r.len();
        let mut keep = vec![false; n];
        let mut n_2nd = 0;
        for i in 0..n {
            let p = r[i].parent;
            if p == i as i32 || r[i].inv {
                keep[i] = true;
            } else {
                let rp = &r[p as usize];
                if ((r[i].score as f32) >= rp.score as f32 * pri_ratio || r[i].score + min_diff >= rp.score) && n_2nd < best_n {
                    if !(r[i].qs == rp.qs && r[i].qe == rp.qe && r[i].tid == rp.tid && r[i].ts == rp.ts && r[i].te == rp.te) {
                        keep[i] = true;
                        n_2nd += 1;
                    }
                }
            }
        }
        let mut k = 0;
        for i in 0..n {
            if keep[i] {
                r.swap(k, i);
                k += 1;
            }
        }
        r.truncate(k);
        if k != n {
            sync_hits(r);
        }
    }
}

/// mb_hit_sort: by alignment score (or chain score), then hash, descending; hits without anchors and not inversions
/// are dropped.
pub fn hit_sort(r: &mut Vec<Hit>) {
    let n = r.len();
    if n <= 1 {
        return;
    }
    let mut aux: Vec<M128> = Vec::with_capacity(n);
    for (i, h) in r.iter_mut().enumerate() {
        if h.inv || h.cnt >= 0 {
            let score = h.p.as_ref().map(|p| p.dp_max).unwrap_or(h.score);
            aux.push(M128 { x: (score as u32 as u64) << 32 | h.hash as u64, y: i as u64 });
        } else {
            h.p = None;
        }
    }
    radix_sort(aux.as_mut_slice());
    let mut old: Vec<Option<Hit>> = std::mem::take(r).into_iter().map(Some).collect();
    for a in aux.iter().rev() {
        r.push(old[a.y as usize].take().unwrap());
    }
}

/// mb_filter_hits: alignments too short or too poor are dropped.
pub fn filter_hits(opt: &Opt, regs: &mut Vec<Hit>) {
    regs.retain(|r| {
        let mut flt = r.flt;
        if let Some(p) = &r.p {
            if r.mlen < opt.min_chain_score || p.dp_max < opt.min_dp_max * opt.a {
                flt = true;
            }
        }
        !flt
    });
}

/// mb_squeeze_a: each hit's anchors moved to the front of a[], in order of their old offsets.
pub fn squeeze_a(regs: &mut [Hit], a: &mut [Anchor]) -> usize {
    let mut aux: Vec<u64> = regs.iter().enumerate().map(|(i, r)| (r.as_ as u32 as u64) << 32 | i as u64).collect();
    radix_sort(aux.as_mut_slice());
    let mut as_ = 0usize;
    for &x in &aux {
        let r = &mut regs[x as u32 as usize];
        if r.as_ as usize != as_ {
            a.copy_within(r.as_ as usize..r.as_ as usize + r.cnt as usize, as_);
            r.as_ = as_ as i32;
        }
        as_ += r.cnt as usize;
    }
    as_
}

fn set_inv_mapq(regs: &mut [Hit]) {
    let n = regs.len();
    if n < 3 {
        return;
    }
    if !regs.iter().any(|r| r.inv) {
        return;
    }
    let mut aux: Vec<M128> = Vec::with_capacity(n);
    for (i, r) in regs.iter().enumerate() {
        if r.parent == i as i32 || r.parent < 0 {
            aux.push(M128 { y: i as u64, x: (r.tid as u64) << 32 | r.ts as u64 });
        }
    }
    radix_sort(aux.as_mut_slice());
    for i in 1..aux.len().saturating_sub(1) {
        let ii = aux[i].y as usize;
        if regs[ii].inv {
            let l = regs[aux[i - 1].y as usize].mapq;
            let r = regs[aux[i + 1].y as usize].mapq;
            regs[ii].mapq = if l < r { l } else { r };
        }
    }
}

/// mb_set_mapq
pub fn set_mapq(qlen: i32, regs: &mut [Hit], min_chain_sc: i32, match_sc: i32, is_sr: bool, max_sr_len: i32) {
    const MAPQ_COEF_LEN: i32 = 50;
    const MAPQ_COEF_FAC: f64 = 3.0;
    const Q_COEF: f64 = 40.0;
    if regs.is_empty() {
        return;
    }
    let pw = (2.0f64).powf(1.0 - qlen as f64 / max_sr_len as f64);
    let c4343 = 4.343f32 as f64;
    let c499f = 0.499f32 as f64;
    for r in regs.iter_mut() {
        if r.inv {
            r.mapq = 0;
        } else if r.parent == r.id {
            let mut mapq: i32;
            let pen_chn = if r.score as f64 > qlen as f64 * 0.1 { 1.0 } else { 10.0 * r.score as f64 / qlen as f64 };
            let subsc = if r.subsc > min_chain_sc { r.subsc } else { min_chain_sc };
            let pp = r.p.as_ref().map(|p| (p.dp_max, p.dp_max2));
            if let Some((dp_max, dp_max2)) = pp.filter(|&(m, m2)| m2 > 0 && m > 0) {
                let identity = r.mlen as f64 / r.blen as f64;
                let mut x = if r.blen < MAPQ_COEF_LEN { 1.0 } else { MAPQ_COEF_FAC / (r.blen as f64).ln() };
                x *= identity * identity;
                let mapq_sr = (6.02 * x * x * (dp_max - dp_max2) as f64 / match_sc as f64 + c499f) as i32;
                let mut x = dp_max2 as f64 / dp_max as f64;
                if subsc > r.score0 {
                    x *= subsc as f64 / r.score0 as f64;
                }
                let mapq_lr = (pen_chn * identity * Q_COEF * fmsub(x, x, 1.0) * (dp_max as f64 / match_sc as f64).ln()) as i32;
                mapq = if is_sr {
                    mapq_sr
                } else if max_sr_len < 0 {
                    mapq_lr
                } else if qlen < max_sr_len {
                    mapq_sr
                } else {
                    (fmsub((mapq_lr - mapq_sr) as f64, pw, mapq_lr as f64) + 0.499) as i32
                };
            } else {
                let x = subsc as f64 / r.score0 as f64;
                if let Some(p) = &r.p {
                    let identity = r.mlen as f64 / r.blen as f64;
                    mapq = (pen_chn * identity * Q_COEF * (1.0 - x) * (p.dp_max as f64 / match_sc as f64).ln()) as i32;
                } else {
                    mapq = (pen_chn * Q_COEF * (1.0 - x) * (r.score as f64).ln()) as i32;
                }
            }
            mapq -= fmadd(((r.n_sub + 1) as f64).ln(), c4343, c499f) as i32;
            mapq = if mapq > 0 { mapq } else { 0 };
            if r.seed_ratio < 50 {
                mapq = (mapq as f64 * (r.seed_ratio as f64 * r.seed_ratio as f64 / 2500.0)) as i32;
            }
            r.mapq = if mapq < 60 { mapq } else { 60 };
            if let Some(p) = &r.p {
                if p.dp_max > p.dp_max2 && r.mapq == 0 {
                    r.mapq = 1;
                }
            }
        } else {
            r.mapq = 0;
        }
    }
    set_inv_mapq(regs);
}

/// Per-thread scratch for mb_map_sai.
#[derive(Default)]
pub struct MapBuf {
    pub seq: Vec<u8>,
    pub hb: Vec<u64>,
    pub ab: AnchorBuf,
    pub v: Vec<Anchor>,
    pub cb: ChainBuf,
    pub u: Vec<u64>,
    pub z: Vec<M128>,
    pub cov: Vec<u64>,
    pub w: Vec<usize>,
    pub al: crate::align::AlignBuf,
}

/// A read between map_sai_pre and map_sai_post: its hits before the base alignment, with their (squeezed) anchors.
#[derive(Default)]
pub struct ReadState {
    pub seeded: bool,
    pub hit: Vec<Hit>,
    pub a: Vec<Anchor>,
    pub seq: Vec<u8>,
    pub hi_cov: i32,
    pub seed_ratio: f64,
    /// The read's calls in the batch's extension-DP job (mapmain.rs), and the thread that recorded them.
    pub d2_st: u32,
    pub d2_en: u32,
    pub d2_tid: u32,
}

/// mb_map_sai_sa: one read from its seed intervals (u, consumed) to its hits; sa as in seed::anchor.
#[allow(clippy::too_many_arguments)]
pub fn map_sai(opt: &Opt, l2b: &L2b, bwt: &crate::bwt::Bwt, qlen: i64, seq0: &[u8], u: &mut Vec<Sai>, sa: Option<&[u64]>, b: &mut MapBuf, qname: &[u8]) -> Vec<Hit> {
    let mut st = ReadState { a: std::mem::take(&mut b.v), seq: std::mem::take(&mut b.seq), ..Default::default() };
    map_sai_pre(opt, l2b, bwt, qlen, seq0, u, sa, b, qname, &mut st);
    let hit = map_sai_post(opt, l2b, qlen, &mut st, b);
    st.a.clear();
    b.v = st.a;
    b.seq = st.seq;
    hit
}

/// The first part of map_sai: chains and hits, and their anchors squeezed, up to the base alignment; in
/// D2Mode::Collect, also the alignment run on copies to record its extension-DP calls (align_skeleton_collect).
#[allow(clippy::too_many_arguments)]
pub fn map_sai_pre(opt: &Opt, l2b: &L2b, bwt: &crate::bwt::Bwt, qlen: i64, seq0: &[u8], u: &mut Vec<Sai>, sa: Option<&[u64]>, b: &mut MapBuf, qname: &[u8], st: &mut ReadState) {
    const MIN_RECHAIN_LEN: i64 = 1000;
    const MIN_RECHAIN_RATIO: f64 = 0.1;
    let qlen32 = qlen as i32;
    let sub_diff = if opt.a + opt.b > opt.q + opt.e { opt.a + opt.b } else { opt.q + opt.e };
    st.seeded = !u.is_empty();
    st.hit.clear();
    if u.is_empty() {
        return;
    }
    let mut hash: u32 = hash_str(qname);
    hash = (hash as u64 ^ hash64(qlen as u64).wrapping_add(hash64(opt.seed as i64 as u64))) as u32;
    hash = hash64(hash as u64) as u32;
    st.seq.clear();
    st.seq.extend(seq0[..qlen as usize].iter().map(|&c| NT4[c as usize]));
    st.hi_cov = cal_high_cov(u, opt.max_occ, &mut b.hb);
    let is_sr = opt.is_sr(qlen32);
    let chn_pen_gap = (opt.chain_gap_scale as f64 * 0.01 * opt.min_len as f64) as f32;
    let mut a = std::mem::take(&mut st.a);
    st.seed_ratio = anchor(bwt, l2b, u, qlen32, opt.max_occ, sa, &mut a, &mut b.ab);
    u.clear();
    lchain_dp(l2b, opt.max_gap, opt.max_gap, opt.bw, opt.max_chain_skip, opt.max_chain_iter, opt.min_chain_score, chn_pen_gap, &mut a, &mut b.u, &mut b.cb);
    let mut n_hit = b.u.len();
    // re-chaining with the long bandwidth
    if opt.bw_long > opt.bw * 2 && !is_sr && n_hit > 0 {
        let w = &b.u;
        let mut best = 0usize;
        for i in 1..n_hit {
            if (w[i] >> 32) > (w[best] >> 32) {
                best = i;
            }
        }
        let mut as_ = 0usize;
        for x in &w[..best] {
            as_ += *x as u32 as usize;
        }
        let st_ = a[as_].qpos as i64 + 1 - a[as_].len as i64;
        let en = a[as_ + w[best] as u32 as usize - 1].qpos as i64 + 1;
        if qlen - (en - st_) > MIN_RECHAIN_LEN && (en - st_) as f64 > qlen as f64 * MIN_RECHAIN_RATIO {
            anchor_sort(l2b, &mut a);
            lchain_dp(l2b, opt.max_gap, opt.max_gap, opt.bw_long, opt.max_chain_skip, opt.max_chain_iter, opt.min_chain_score, chn_pen_gap, &mut a, &mut b.u, &mut b.cb);
            n_hit = b.u.len();
        }
    }
    let _ = n_hit;
    let mut hit = gen_hit(hash, qlen32, &b.u, &a, &mut b.z);
    set_parent(opt.mask_level, opt.mask_len, &mut hit, sub_diff, false, &mut b.cov, &mut b.w);
    select_sub(opt.pri_ratio, opt.min_len * 2, opt.best_n, &mut hit);
    if opt.flag & F_NO_ALN == 0 {
        squeeze_a(&mut hit, &mut a);
        crate::align::align_skeleton_collect(opt, l2b, qlen32, &st.seq, &hit, &a, &mut b.al);
    }
    st.hit = hit;
    st.a = a;
}

/// The rest of map_sai: the base alignment and what follows it.
pub fn map_sai_post(opt: &Opt, l2b: &L2b, qlen: i64, st: &mut ReadState, b: &mut MapBuf) -> Vec<Hit> {
    let qlen32 = qlen as i32;
    let sub_diff = if opt.a + opt.b > opt.q + opt.e { opt.a + opt.b } else { opt.q + opt.e };
    if !st.seeded {
        return Vec::new();
    }
    let is_sr = opt.is_sr(qlen32);
    let mut hit = std::mem::take(&mut st.hit);
    if opt.flag & F_NO_ALN == 0 {
        crate::align::align_skeleton_sq(opt, l2b, qlen32, &st.seq, &mut hit, &mut st.a, &mut b.al);
        set_parent(opt.mask_level, opt.mask_len, &mut hit, sub_diff, false, &mut b.cov, &mut b.w);
        select_sub(opt.pri_ratio, opt.min_len * 2, opt.best_n, &mut hit);
        set_sam_pri(&mut hit, opt.flag & F_PRIMARY5 != 0);
    }
    let fh = (255.0 * st.hi_cov as f64 / qlen as f64) as i32;
    let sr = fmadd(st.seed_ratio, 255.0, 0.499) as i32;
    for h in hit.iter_mut() {
        h.frac_high = fh as u8;
        h.seed_ratio = sr as u8;
        if h.seed_ratio == 0 {
            h.seed_ratio = 1;
        }
    }
    set_mapq(qlen32, &mut hit, opt.min_chain_score, opt.a, is_sr, opt.max_sr_len);
    hit
}
