//! seed.c: SMEM and sub-SMEM seeding in batches, seed deduplication, and seed intervals to anchors (batched SA
//! lookups), sorted by target position with contained anchors removed.

use crate::bwt::{Bwt, Sai, SmemEntry, SA_KNOWN};
use crate::l2b::L2b;
use crate::radix::{radix_sort, RKey};

/// mb_anchor_t
#[derive(Clone, Copy, Default, Debug)]
pub struct Anchor {
    pub sid: i32,  // tid<<1 | rev
    pub len: i32,  // anchor length
    pub qpos: i32, // query coordinate of the last base (on the hit's strand)
    pub flag: u32, // 31 bits in the C
    pub flt: bool,
    pub tpos: i64, // target coordinate of the last base
}

pub const SEED_LONG_JOIN: u32 = 0x1;
pub const SEED_IGNORE: u32 = 0x2;

impl RKey for Anchor {
    #[inline(always)]
    fn rkey(&self) -> u64 {
        self.tpos as u64
    }
}

#[derive(Clone, Copy)]
struct K0(Sai);
impl RKey for K0 {
    #[inline(always)]
    fn rkey(&self) -> u64 {
        self.0.x[0]
    }
}
#[derive(Clone, Copy)]
struct KS(Sai);
impl RKey for KS {
    #[inline(always)]
    fn rkey(&self) -> u64 {
        self.0.size
    }
}
#[derive(Clone, Copy)]
struct KI(Sai);
impl RKey for KI {
    #[inline(always)]
    fn rkey(&self) -> u64 {
        self.0.info
    }
}

fn as_k<T>(a: &mut [Sai]) -> &mut [T] {
    // SAFETY: K0/KS/KI are single-field wrappers of Sai with the same layout.
    unsafe { std::slice::from_raw_parts_mut(a.as_mut_ptr() as *mut T, a.len()) }
}

/// mb_seed_intv_batch: SMEMs, then sub-SMEMs inside the long ones with few occurrences, for a batch of queries; pac as
/// in Bwt::smem_batch.
pub fn seed_intv_batch(bwt: &Bwt, pac: Option<&[u64]>, seqs: &[&[u8]], min_len: i32, max_sub_occ: i32, v: &mut [Vec<Sai>], s: &mut Vec<SmemEntry>) {
    const MAX_BATCH: usize = 50;
    let n_seq = seqs.len();
    for x in v.iter_mut() {
        x.clear();
    }
    let mut i = 0;
    while i < n_seq {
        let en = (i + MAX_BATCH).min(n_seq);
        s.clear();
        for j in i..en {
            s.push(SmemEntry::new(min_len, 1, 0, seqs[j].len() as i32, seqs[j].as_ptr(), j));
        }
        bwt.smem_batch(pac, s, v);
        i = en;
    }
    let nv: Vec<usize> = v.iter().map(|x| x.len()).collect();
    s.clear();
    for i in 0..n_seq {
        for j in 0..nv[i] {
            let p = v[i][j];
            let st = (p.info >> 32) as u32;
            let en = p.info as u32;
            if en.wrapping_sub(st) < (min_len as u32).wrapping_mul(2) || p.size > max_sub_occ as i64 as u64 {
                continue;
            }
            let half = (en - st) / 2;
            let ml = if half as i64 > min_len as i64 { half as i32 } else { min_len };
            s.push(SmemEntry::new(ml, (p.size + 1) as i32, st as i32, en as i32, seqs[i].as_ptr(), i));
            if s.len() == MAX_BATCH {
                bwt.smem_batch(pac, s, v);
                s.clear();
            }
        }
    }
    if !s.is_empty() {
        bwt.smem_batch(pac, s, v);
        s.clear();
    }
}

/// mb_seed_sort_dedup: sorted by x[0], then size descending, then info; duplicates removed.
fn seed_sort_dedup(u: &mut Vec<Sai>) {
    let n = u.len();
    if n <= 1 {
        return;
    }
    radix_sort(as_k::<K0>(u));
    let mut i0 = 0;
    for i in 1..=n {
        if i == n || u[i].x[0] != u[i0].x[0] {
            if i - i0 > 1 {
                radix_sort(as_k::<KS>(&mut u[i0..i]));
                u[i0..i].reverse();
                let mut k0 = i0;
                for k in i0 + 1..=i {
                    if k == i || u[k0].size != u[k].size {
                        if k - k0 > 1 {
                            radix_sort(as_k::<KI>(&mut u[k0..k]));
                        }
                        k0 = k;
                    }
                }
            }
            i0 = i;
        }
    }
    let mut j = 0;
    for i in 1..n {
        if !(u[i].x[0] == u[j].x[0] && u[i].size == u[j].size && u[i].info == u[j].info) {
            j += 1;
            u[j] = u[i];
        }
    }
    u.truncate(j + 1);
}

/// mb_anchor_dedup: an anchor exactly inside a longer one on the same diagonal is dropped (v sorted by tpos).
fn anchor_dedup(v: &mut Vec<Anchor>) {
    const MAX_BACK: i64 = 100;
    let n = v.len();
    for i in 1..n {
        let (ai_tpos, ai_len, ai_qpos, ai_sid) = (v[i].tpos, v[i].len, v[i].qpos, v[i].sid);
        let tsi = ai_tpos + 1 - ai_len as i64;
        let qsi = ai_qpos + 1 - ai_len;
        let mut j = i as i64 - 1;
        let mut k = 0;
        while j >= 0 && k < MAX_BACK {
            let aj = &mut v[j as usize];
            if aj.sid != ai_sid {
                break;
            }
            if aj.tpos < tsi {
                break;
            }
            let tsj = aj.tpos + 1 - aj.len as i64;
            let qsj = aj.qpos + 1 - aj.len;
            if tsj >= tsi {
                if tsj - tsi == (qsj - qsi) as i64 {
                    aj.flt = true;
                }
            } else if ai_tpos == aj.tpos && ai_qpos == aj.qpos {
                v[i].flt = true;
            }
            j -= 1;
            k += 1;
        }
    }
    v.retain(|a| !a.flt);
}

/// Scratch reused across reads by one thread.
#[derive(Default)]
pub struct AnchorBuf {
    aux: Vec<(i64, i64)>,
    a: Vec<u64>,
    b: Vec<(i64, i64)>,
    z: Vec<(u64, u64)>,
}

/// process_batch; sa: the SA values looked up beforehand (mb_anchor_rows), taken m at a time, or None to look them up
/// here.
#[allow(clippy::too_many_arguments)]
fn process_batch(bwt: &Bwt, l2b: &L2b, aux: &[(i64, i64)], m: usize, b: &[(i64, i64)], a: &mut [u64], z: &mut Vec<(u64, u64)>, qlen: i32, u: &[Sai], v: &mut Vec<Anchor>, sa: &mut Option<&[u64]>) {
    if let Some(x) = sa {
        a[..m].copy_from_slice(&x[..m]);
        *x = &x[m..];
    } else {
        for k in 0..m {
            a[k] = b[k].0 as u64;
        }
        bwt.sa_batch(&mut a[..m], z);
    }
    for k in 0..m {
        let p = aux[b[k].1 as usize];
        for j in p.0..p.1 {
            let info = u[j as usize].info;
            let qs = (info >> 32) as i32;
            let qe = info as i32;
            let len = qe - qs;
            let mut cst = 0i64;
            let mut rev = 0i32;
            let tid = l2b.intv2cid(a[k], a[k].wrapping_add(len as i64 as u64), &mut cst, &mut rev);
            if tid < 0 {
                continue;
            }
            let ctg = &l2b.ctg[tid as usize];
            v.push(Anchor {
                sid: (tid as i32) << 1 | (rev != 0) as i32,
                len,
                qpos: if rev != 0 { qlen - 1 - qs } else { qs + len - 1 },
                flag: 0,
                flt: false,
                tpos: (ctg.off * 2 + ctg.len * rev as u64) as i64 + cst + len as i64 - 1,
            });
        }
    }
}

/// mb_anchor_rows (apple-speed 03ac5f6): the SA rows mb_anchor_sa looks up for u, in its order, appended to rows; an
/// SA value the batch SMEM search already found is given as SA_KNOWN | value (5f9eaa5).
/// It sorts and deduplicates u, which mb_anchor_sa then expects. The rows of a whole sub-batch go to one sa_batch
/// call, whose interleaved LF walks hide more memory latency than the few rows of one read.
pub fn anchor_rows(u: &mut Vec<Sai>, max_occ: i32, rows: &mut Vec<u64>) {
    if u.is_empty() {
        return;
    }
    seed_sort_dedup(u);
    let mut i0 = 0usize;
    for i in 1..=u.len() {
        if i == u.len() || u[i].x[0] != u[i0].x[0] || u[i].size != u[i0].size {
            let q = &u[i0];
            if q.size == 1 && q.x[1] & SA_KNOWN != 0 {
                rows.push(q.x[1]);
            } else if q.size <= max_occ as u64 {
                rows.extend((0..q.size).map(|j| q.x[0] + j));
            } else {
                let mut n = 0i32;
                let mut j = 0i64;
                while j < q.size as i64 && n < max_occ {
                    let step = (((q.size as i64 - j) / (max_occ - n) as i64) as i32).max(1);
                    rows.push((q.x[0] as i64 + j) as u64);
                    j += step as i64;
                    n += 1;
                }
            }
            i0 = i;
        }
    }
}

/// mb_anchor_sa: seed intervals to anchors (up to max_occ positions per interval, evenly sampled beyond); returns the
/// seed ratio (1 without methylation). sa: the values of the rows anchor_rows gave for u (which it has sorted and
/// deduplicated), or None to look them up here (mb_anchor).
#[allow(clippy::too_many_arguments)]
pub fn anchor(bwt: &Bwt, l2b: &L2b, u: &mut Vec<Sai>, qlen: i32, max_occ: i32, mut sa: Option<&[u64]>, v: &mut Vec<Anchor>, buf: &mut AnchorBuf) -> f64 {
    const BATCH: i64 = 20;
    v.clear();
    if u.is_empty() {
        return 1.0;
    }
    if sa.is_none() {
        seed_sort_dedup(u);
    }
    let mut k = 0u64;
    for x in u.iter() {
        k += if x.size < max_occ as u64 { x.size } else { max_occ as u64 };
    }
    v.reserve(k as usize);
    let aux = &mut buf.aux;
    aux.clear();
    let mut i0 = 0usize;
    for i in 1..=u.len() {
        if i == u.len() || u[i].x[0] != u[i0].x[0] || u[i].size != u[i0].size {
            aux.push((i0 as i64, i as i64));
            i0 = i;
        }
    }
    let m_a = (if max_occ as i64 > BATCH { max_occ as i64 } else { BATCH }) as usize;
    buf.a.clear();
    buf.a.resize(m_a, 0);
    buf.b.clear();
    buf.b.resize(m_a, (0, 0));
    let mut m = 0usize;
    for i in 0..aux.len() {
        let q = u[aux[i].0 as usize];
        if q.size as i64 + m as i64 > BATCH {
            process_batch(bwt, l2b, aux, m, &buf.b, &mut buf.a, &mut buf.z, qlen, u, v, &mut sa);
            m = 0;
        }
        if q.size <= max_occ as u64 {
            for j in 0..q.size {
                buf.b[m] = ((q.x[0] + j) as i64, i as i64);
                m += 1;
            }
        } else {
            let mut n = 0i32;
            let mut j = 0i64;
            while j < q.size as i64 && n < max_occ {
                let mut step = ((q.size as i64 - j) / (max_occ - n) as i64) as i32;
                if step < 1 {
                    step = 1;
                }
                buf.b[m] = ((q.x[0] as i64 + j), i as i64);
                m += 1;
                j += step as i64;
                n += 1;
            }
        }
        assert!(m <= m_a);
    }
    process_batch(bwt, l2b, aux, m, &buf.b, &mut buf.a, &mut buf.z, qlen, u, v, &mut sa);
    radix_sort(v.as_mut_slice());
    for q in v.iter_mut() {
        let ctg = &l2b.ctg[(q.sid >> 1) as usize];
        q.tpos -= (ctg.off * 2 + ctg.len * (q.sid & 1) as u64) as i64;
    }
    anchor_dedup(v);
    1.0
}

/// mb_anchor_sort: anchors sorted by concatenated target position, as the chaining wants them.
pub fn anchor_sort(l2b: &L2b, a: &mut [Anchor]) {
    if a.len() <= 1 {
        return;
    }
    for x in a.iter_mut() {
        let ctg = &l2b.ctg[(x.sid >> 1) as usize];
        x.tpos += (ctg.off * 2 + ctg.len * (x.sid & 1) as u64) as i64;
    }
    radix_sort(a);
    for x in a.iter_mut() {
        let ctg = &l2b.ctg[(x.sid >> 1) as usize];
        x.tpos -= (ctg.off * 2 + ctg.len * (x.sid & 1) as u64) as i64;
    }
}
