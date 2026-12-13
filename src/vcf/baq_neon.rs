//! BAQ's HMM (probaln_glocal with the backward pass and MAP) on NEON, 2N reads of one shape at a time: N vectors
//! of two f64 lanes per cell, one read per lane. Every lane performs exactly the scalar operations of
//! baq::probaln_glocal in the same order (fused multiply-adds where the scalar code fuses them), so each read's
//! state and q are the scalar ones bit for bit. The likelihood (forward-only result) is not computed: BAQ uses it
//! only to tell a failure (INT_MIN), which C's saturating (int) on arm64 gives only for a likelihood overflowing to
//! infinity, out of reach of the scaled forward pass (x86, where +inf also gives INT_MIN, takes the scalar path). Buffers are reused between calls; only the cells a row reads before writing them are zeroed (the guard
//! cell on each side of a row's band), except when the band spans the whole reference row, where the C code reads
//! across rows and everything is zeroed as calloc would.
//!
//! Selected at run time by SAMTOOLS_RS_ACCEL=neon (see crate::accel); aarch64 only.

use super::baq::{EI, EM, ProbalnPar, RealnJob, cond, fmac, probaln_glocal, qual2prob, set_u, shape};
use std::arch::aarch64::*;

/// The fused multiply-add of the oracle's compiler, as baq::fmac: fused on Apple's clang (arm64), not elsewhere.
const FUSED: bool = cfg!(target_vendor = "apple");

/// Reusable buffers of one width (N vectors per cell).
pub struct WsN<const N: usize> {
    f: Vec<[float64x2_t; N]>,
    b: Vec<[float64x2_t; N]>,
    s: Vec<[float64x2_t; N]>,
    qual: Vec<f64>,
}

impl<const N: usize> WsN<N> {
    pub fn new() -> Self {
        WsN { f: Vec::new(), b: Vec::new(), s: Vec::new(), qual: Vec::new() }
    }
}

#[inline(always)]
unsafe fn v2(a: f64, b: f64) -> float64x2_t {
    unsafe { vld1q_f64([a, b].as_ptr()) }
}

#[inline(always)]
unsafe fn lanes(v: float64x2_t) -> [f64; 2] {
    let mut o = [0f64; 2];
    unsafe { vst1q_f64(o.as_mut_ptr(), v) };
    o
}

/// acc + x*y, rounded as the scalar fmac(x, y, acc).
#[inline(always)]
unsafe fn fma(acc: float64x2_t, x: float64x2_t, y: float64x2_t) -> float64x2_t {
    unsafe { if FUSED { vfmaq_f64(acc, x, y) } else { vaddq_f64(acc, vmulq_f64(x, y)) } }
}

/// The HMM of 2N jobs of one shape (RealnJob::shape_key); q[r] and st[r] (at least l_query long) receive read r's
/// MAP quality and state.
pub fn probaln_multi<const N: usize>(ws: &mut WsN<N>, jobs: &[&RealnJob], q: &mut [Vec<u8>], st: &mut [Vec<i32>]) {
    assert!(jobs.len() == 2 * N && q.len() >= 2 * N && st.len() >= 2 * N);
    let lq = jobs[0].tseq.len();
    let l_ref = jobs[0].tref.len();
    for j in jobs {
        assert!(j.tseq.len() == lq && j.tref.len() == l_ref && j.qual.len() == lq);
    }
    assert!(lq > 0 && l_ref > 0 && lq < (i32::MAX - 2) as usize && l_ref < i32::MAX as usize);
    for r in 0..2 * N {
        assert!(q[r].len() >= lq && st[r].len() >= lq);
    }
    // SAFETY: NEON is part of the aarch64 baseline; the asserts above bound every index the kernel uses.
    unsafe { kernel::<N>(ws, jobs, q, st) }
}

#[target_feature(enable = "neon")]
unsafe fn kernel<const N: usize>(ws: &mut WsN<N>, jobs: &[&RealnJob], qo: &mut [Vec<u8>], so: &mut [Vec<i32>]) {
    unsafe {
        type V<const N: usize> = [float64x2_t; N];
        macro_rules! mk {
            ($e:expr) => {
                std::array::from_fn::<float64x2_t, N, _>(|_j| $e)
            };
        }
        macro_rules! map2 {
            ($f:ident, $a:expr, $b:expr) => {{
                let (a, b) = ($a, $b);
                std::array::from_fn::<float64x2_t, N, _>(|j| $f(a[j], b[j]))
            }};
        }
        macro_rules! fma3 {
            ($acc:expr, $x:expr, $y:expr) => {{
                let (c, x, y) = ($acc, $x, $y);
                std::array::from_fn::<float64x2_t, N, _>(|j| fma(c[j], x[j], y[j]))
            }};
        }
        let conf: ProbalnPar = jobs[0].conf;
        let lq = jobs[0].tseq.len() as i32;
        let l_ref = jobs[0].tref.len() as i32;
        let sh = shape(l_ref, lq, &conf);
        let (bw, i_dim, m) = (sh.bw, sh.i_dim, sh.m);
        let z0v = vdupq_n_f64(0.);
        let z: V<N> = mk!(z0v);
        let len = (lq as usize + 1) * i_dim;
        if ws.f.len() < len {
            ws.f.resize(len, z);
            ws.b.resize(len, z);
        }
        if ws.s.len() < lq as usize + 2 {
            ws.s.resize(lq as usize + 2, z);
        }
        if (bw * 2 + 1) >= l_ref {
            ws.f[..len].fill(z);
            ws.b[..len].fill(z);
        }
        let f = ws.f.as_mut_ptr();
        let b = ws.b.as_mut_ptr();
        let s = ws.s.as_mut_ptr();
        let band = |i: i32| (if i - bw > 1 { i - bw } else { 1 }, if i + bw < l_ref { i + bw } else { l_ref });
        let guard = |p: *mut V<N>, i: i32, beg: i32, end: i32| {
            for k in [beg - 1, end + 1] {
                let x = if i - bw > 0 { i - bw } else { 0 };
                let u = (k - x + 1) * 3;
                if k >= 0 && u >= 0 && (u as usize) + 3 <= i_dim {
                    let c = p.add(i as usize * i_dim + u as usize);
                    *c = z;
                    *c.add(1) = z;
                    *c.add(2) = z;
                }
            }
        };
        let nr = 2 * N;
        let t = qual2prob();
        let lqu = lq as usize;
        if ws.qual.len() < nr * lqu {
            ws.qual.resize(nr * lqu, 0.);
        }
        for (r, j) in jobs.iter().enumerate() {
            for (k, &x) in j.qual.iter().enumerate() {
                ws.qual[r * lqu + k] = t[x as usize] as f64;
            }
        }
        let qual = ws.qual.as_ptr();
        let ql = |r: usize, k: usize| *qual.add(r * lqu + k);
        let mut rf = [std::ptr::null::<u8>(); 16];
        let mut qy = [std::ptr::null::<u8>(); 16];
        for (r, j) in jobs.iter().enumerate() {
            rf[r] = j.tref.as_ptr();
            qy[r] = j.tseq.as_ptr();
        }
        let one = vdupq_n_f64(1.);
        let onev: V<N> = mk!(one);
        let ei = vdupq_n_f64(EI);
        let vm: [float64x2_t; 9] = std::array::from_fn(|j| vdupq_n_f64(m[j]));
        let bcast = |x: float64x2_t| -> V<N> { mk!(x) };
        let emis1 = |rr: u8, qq: u8, ql: f64| {
            if rr > 3 || qq > 3 {
                1.
            } else if rr == qq {
                1. - ql
            } else {
                ql * EM
            }
        };
        let mut ee = [[0f64; 4]; 16];
        // forward; row 0 is the start cell only (its neighbours, read by row 1, are zero)
        for jx in 0..i_dim.min(9) {
            *f.add(jx) = z;
        }
        *f.add(set_u(bw, 0, 0)) = onev;
        *s = onev;
        {
            let end = if l_ref < bw + 1 { l_ref } else { bw + 1 };
            guard(f, 1, 1, end);
            let mut sum = z;
            let bm = bcast(vdupq_n_f64(sh.b_m));
            let ebi = bcast(vdupq_n_f64(EI * sh.b_i));
            for k in 1..=end {
                let e: V<N> = std::array::from_fn(|j| {
                    v2(
                        emis1(*rf[2 * j].add((k - 1) as usize), *qy[2 * j], ql(2 * j, 0)),
                        emis1(*rf[2 * j + 1].add((k - 1) as usize), *qy[2 * j + 1], ql(2 * j + 1, 0)),
                    )
                });
                let u = i_dim + set_u(bw, 1, k);
                let fu = map2!(vmulq_f64, e, bm);
                *f.add(u) = fu;
                *f.add(u + 1) = ebi;
                *f.add(u + 2) = z;
                sum = map2!(vaddq_f64, sum, map2!(vaddq_f64, fu, ebi));
            }
            *s.add(1) = sum;
        }
        let vm2 = bcast(vm[2]);
        let vm8 = bcast(vm[8]);
        for i in 2..=lq {
            let (beg, end) = band(i);
            guard(f, i, beg, end);
            let mut qyi = [0u8; 16];
            for r in 0..nr {
                let qli = ql(r, (i - 1) as usize);
                ee[r] = [qli * EM, 1. - qli, 1., 1.];
                qyi[r] = *qy[r].add((i - 1) as usize);
            }
            let mm: V<N> = map2!(vdivq_f64, onev, *s.add((i - 1) as usize));
            let xm0 = map2!(vmulq_f64, mm, bcast(vm[0]));
            let xm1 = map2!(vmulq_f64, mm, bcast(vm[3]));
            let xm2 = map2!(vmulq_f64, mm, bcast(vm[6]));
            let eim = map2!(vmulq_f64, bcast(ei), mm);
            let xm3 = map2!(vmulq_f64, eim, bcast(vm[1]));
            let xm4 = map2!(vmulq_f64, eim, bcast(vm[4]));
            let mut xi = f.add(i as usize * i_dim + set_u(bw, i, beg));
            let mut yi = f.add((i - 1) as usize * i_dim + set_u(bw, i - 1, beg - 1)) as *const V<N>;
            // C: l_x0 = m[2]*xi[0], l_x2 = m[8]*xi[2] on the not yet written (zero) cell: +0.0
            let mut l_x0 = z;
            let mut l_x2 = z;
            let mut sum = z;
            for k in beg..=end {
                let e: V<N> = std::array::from_fn(|j| {
                    v2(
                        ee[2 * j][cond(*rf[2 * j].add((k - 1) as usize), qyi[2 * j])],
                        ee[2 * j + 1][cond(*rf[2 * j + 1].add((k - 1) as usize), qyi[2 * j + 1])],
                    )
                });
                let za = map2!(vmulq_f64, xm0, *yi);
                let zb = map2!(vmulq_f64, xm1, *yi.add(1));
                let zc = map2!(vmulq_f64, xm2, *yi.add(2));
                let zd = map2!(vmulq_f64, xm3, *yi.add(3));
                let ze = map2!(vmulq_f64, xm4, *yi.add(4));
                let x0 = map2!(vmulq_f64, e, map2!(vaddq_f64, map2!(vaddq_f64, za, zb), zc));
                let x1 = map2!(vaddq_f64, zd, ze);
                let x2 = map2!(vaddq_f64, l_x0, l_x2);
                *xi = x0;
                *xi.add(1) = x1;
                *xi.add(2) = x2;
                sum = map2!(vaddq_f64, sum, map2!(vaddq_f64, map2!(vaddq_f64, x0, x1), x2));
                l_x0 = map2!(vmulq_f64, vm2, x0);
                l_x2 = map2!(vmulq_f64, vm8, x2);
                xi = xi.add(3);
                yi = yi.add(3);
            }
            *s.add(i as usize) = sum;
        }
        {
            let mm = map2!(vdivq_f64, onev, *s.add(lq as usize));
            let (sm, si) = (bcast(vdupq_n_f64(sh.s_m)), bcast(vdupq_n_f64(sh.s_i)));
            let mut sum = z;
            let row = f.add(lq as usize * i_dim);
            for k in 1..=l_ref {
                let u = set_u(bw, lq, k);
                if u < 3 || u >= i_dim {
                    continue;
                }
                let a = map2!(vmulq_f64, mm, *row.add(u));
                let c = map2!(vmulq_f64, mm, *row.add(u + 1));
                // scalar: sum += fmac(a, sM, c*sI)
                sum = map2!(vaddq_f64, sum, fma3!(map2!(vmulq_f64, c, si), a, sm));
            }
            *s.add(lq as usize + 1) = sum;
        }
        // backward
        {
            let row = b.add(lq as usize * i_dim);
            let sl = *s.add(lq as usize);
            let sl1 = *s.add(lq as usize + 1);
            let bm = map2!(vdivq_f64, map2!(vdivq_f64, bcast(vdupq_n_f64(sh.s_m)), sl), sl1);
            let bi = map2!(vdivq_f64, map2!(vdivq_f64, bcast(vdupq_n_f64(sh.s_i)), sl), sl1);
            // the C code leaves the rest of this row zero (calloc), including state D
            for jx in 0..i_dim {
                *row.add(jx) = z;
            }
            for k in 1..=l_ref {
                let u = set_u(bw, lq, k);
                if u < 3 || u >= i_dim {
                    continue;
                }
                *row.add(u) = bm;
                *row.add(u + 1) = bi;
            }
        }
        let (e1, e4) = (bcast(vdupq_n_f64(EI * m[1])), bcast(vdupq_n_f64(EI * m[4])));
        let (vm0, vm3, vm6) = (bcast(vm[0]), bcast(vm[3]), bcast(vm[6]));
        for i in (1..lq).rev() {
            let (beg, end) = band(i);
            guard(b, i, beg, end);
            let y = bcast(vdupq_n_f64(if i > 1 { 1. } else { 0. }));
            let mut qyi = [0u8; 16];
            for r in 0..nr {
                let qli = ql(r, i as usize);
                ee[r] = [qli * EM, 1. - qli, 1., 1.];
                qyi[r] = *qy[r].add(i as usize);
            }
            let mut xi = b.add(i as usize * i_dim + set_u(bw, i, end));
            let mut yi = b.add((i + 1) as usize * i_dim + set_u(bw, i + 1, end)) as *const V<N>;
            let mut xi_5 = *xi.add(5);
            let n = map2!(vdivq_f64, onev, *s.add(i as usize));
            let mut k = end;
            while k >= beg {
                let e: V<N> = if k >= l_ref {
                    z
                } else {
                    let ev: V<N> = std::array::from_fn(|j| {
                        v2(
                            ee[2 * j][cond(*rf[2 * j].add(k as usize), qyi[2 * j])],
                            ee[2 * j + 1][cond(*rf[2 * j + 1].add(k as usize), qyi[2 * j + 1])],
                        )
                    });
                    map2!(vmulq_f64, ev, *yi.add(3))
                };
                let y1 = *yi.add(1);
                // scalar: v1 = fmac(e, m3, e4*y1); v0 = fmac(m2, xi_5, fmac(e, m0, e1*y1)); v2 = fmac(e, m6, m8*xi_5)*y
                let v1 = fma3!(map2!(vmulq_f64, e4, y1), e, vm3);
                let v0 = fma3!(fma3!(map2!(vmulq_f64, e1, y1), e, vm0), vm2, xi_5);
                let v2_ = map2!(vmulq_f64, fma3!(map2!(vmulq_f64, vm8, xi_5), e, vm6), y);
                xi_5 = v2_;
                *xi.add(1) = map2!(vmulq_f64, n, v1);
                *xi = map2!(vmulq_f64, n, v0);
                *xi.add(2) = map2!(vmulq_f64, n, v2_);
                xi = xi.wrapping_sub(3);
                yi = yi.wrapping_sub(3);
                k -= 1;
            }
        }
        // MAP
        for i in 1..=lq {
            let (beg, end) = band(i);
            let mm = map2!(vdivq_f64, onev, *s.add(i as usize));
            let row = i as usize * i_dim;
            let mut pf = f.add(row + set_u(bw, i, beg)) as *const V<N>;
            let mut pb = b.add(row + set_u(bw, i, beg)) as *const V<N>;
            let mut sum = z;
            let mut max = z;
            let mut max_k: [int64x2_t; N] = std::array::from_fn(|_| vdupq_n_s64(-1));
            for k in beg..=end {
                let z1 = map2!(vmulq_f64, map2!(vmulq_f64, mm, *pf), *pb);
                let z2 = map2!(vmulq_f64, map2!(vmulq_f64, mm, *pf.add(1)), *pb.add(1));
                let kk = vdupq_n_s64(((k - 1) << 2) as i64);
                for j in 0..N {
                    let which = vcgtq_f64(z2[j], z1[j]);
                    let zm = vbslq_f64(which, z2[j], z1[j]);
                    let upd = vcgtq_f64(zm, max[j]);
                    max[j] = vbslq_f64(upd, zm, max[j]);
                    let cand = vorrq_s64(kk, vreinterpretq_s64_u64(vshrq_n_u64::<63>(which)));
                    max_k[j] = vbslq_s64(upd, cand, max_k[j]);
                }
                sum = map2!(vaddq_f64, sum, map2!(vaddq_f64, z1, z2));
                pf = pf.add(3);
                pb = pb.add(3);
            }
            let iq = (i - 1) as usize;
            for j in 0..N {
                let (mx, sm) = (lanes(max[j]), lanes(sum[j]));
                let mut ks = [0i64; 2];
                vst1q_s64(ks.as_mut_ptr(), max_k[j]);
                for lane in 0..2 {
                    let r = 2 * j + lane;
                    let kq = fmac((1. - mx[lane] / sm[lane]).ln(), -4.343, 0.499) as i32;
                    *qo[r].get_unchecked_mut(iq) = if kq > 100 { 99 } else { kq as u8 };
                    *so[r].get_unchecked_mut(iq) = ks[lane] as i32;
                }
            }
        }
    }
}

/// The HMMs of many jobs (any shapes): same-shape jobs four at a time, then two, the last one alone through the
/// scalar code. Returns each job's (state, q) in the order given, or None where the scalar code would fail.
pub struct Batch {
    ws2: WsN<2>,
    ws1: WsN<1>,
    q: Vec<Vec<u8>>,
    st: Vec<Vec<i32>>,
}

impl Batch {
    pub fn new() -> Batch {
        Batch { ws2: WsN::new(), ws1: WsN::new(), q: vec![Vec::new(); 4], st: vec![Vec::new(); 4] }
    }

    pub fn run(&mut self, jobs: &[&RealnJob]) -> Vec<Option<(Vec<i32>, Vec<u8>)>> {
        let mut out: Vec<Option<(Vec<i32>, Vec<u8>)>> = vec![None; jobs.len()];
        let mut order: Vec<usize> = (0..jobs.len()).collect();
        order.sort_by_key(|&i| (jobs[i].shape_key(), i));
        let mut a = 0;
        while a < order.len() {
            let key = jobs[order[a]].shape_key();
            let mut e = a;
            while e < order.len() && jobs[order[e]].shape_key() == key {
                e += 1;
            }
            let (lq, l_ref) = (key.1, key.0);
            let mut g = &order[a..e];
            let simd = lq > 0 && l_ref > 0;
            while simd && g.len() >= 2 {
                let w = if g.len() >= 4 { 4 } else { 2 };
                for r in 0..w {
                    self.q[r].resize(lq, 0);
                    self.st[r].resize(lq, 0);
                }
                let js: Vec<&RealnJob> = g[..w].iter().map(|&i| jobs[i]).collect();
                if w == 4 {
                    probaln_multi::<2>(&mut self.ws2, &js, &mut self.q, &mut self.st);
                } else {
                    probaln_multi::<1>(&mut self.ws1, &js, &mut self.q, &mut self.st);
                }
                for (r, &i) in g[..w].iter().enumerate() {
                    out[i] = Some((self.st[r][..lq].to_vec(), self.q[r][..lq].to_vec()));
                }
                g = &g[w..];
            }
            for &i in g {
                let j = jobs[i];
                let mut state = vec![0i32; lq];
                let mut q = vec![0u8; lq];
                if probaln_glocal(&j.tref, &j.tseq, &j.qual, &j.conf, Some((&mut state, &mut q))) != i32::MIN {
                    out[i] = Some((state, q));
                }
            }
            a = e;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// BAQ_DUMP=dump200k.bin cargo test --release baq_dump: every read's (q, state) from the NEON kernels (and the
    /// scalar code) against the values htslib computed, dumped as (l_ref, l_query, bw, d, e, ref, query, qual, q,
    /// state) records.
    #[test]
    fn baq_dump() {
        let Ok(path) = std::env::var("BAQ_DUMP") else { return };
        let b = std::fs::read(path).unwrap();
        let i32_at = |p: usize| i32::from_le_bytes(b[p..p + 4].try_into().unwrap());
        let f32_at = |p: usize| f32::from_le_bytes(b[p..p + 4].try_into().unwrap());
        let mut p = 0;
        let mut jobs = Vec::new();
        let mut want: Vec<(Vec<u8>, Vec<i32>)> = Vec::new();
        while p + 20 <= b.len() {
            let (lr, lq, bw) = (i32_at(p) as usize, i32_at(p + 4) as usize, i32_at(p + 8));
            let conf = ProbalnPar { d: f32_at(p + 12), e: f32_at(p + 16), bw };
            p += 20;
            let rf = b[p..p + lr].to_vec();
            p += lr;
            let query = b[p..p + lq].to_vec();
            p += lq;
            let iqual = b[p..p + lq].to_vec();
            p += lq;
            let q = b[p..p + lq].to_vec();
            p += lq;
            let state = (0..lq).map(|i| i32_at(p + 4 * i)).collect();
            p += 4 * lq;
            jobs.push(RealnJob::for_hmm(rf, query, iqual, conf));
            want.push((q, state));
        }
        let refs: Vec<&RealnJob> = jobs.iter().collect();
        let mut batch = Batch::new();
        let t0 = std::time::Instant::now();
        let got = batch.run(&refs);
        let dt = t0.elapsed();
        let mut bad = 0;
        for (g, (q, st)) in got.iter().zip(&want) {
            let (gs, gq) = g.as_ref().unwrap();
            bad += (gq != q || gs != st) as usize;
        }
        let t1 = std::time::Instant::now();
        let mut bad_scalar = 0;
        for (j, (q, st)) in jobs.iter().zip(&want) {
            let mut s = vec![0i32; j.tseq.len()];
            let mut qq = vec![0u8; j.tseq.len()];
            probaln_glocal(&j.tref, &j.tseq, &j.qual, &j.conf, Some((&mut s, &mut qq)));
            bad_scalar += (&qq != q || &s != st) as usize;
        }
        let dt1 = t1.elapsed();
        eprintln!(
            "{} reads: NEON batch {} mismatches, {:.2} us/read; scalar {} mismatches, {:.2} us/read",
            jobs.len(),
            bad,
            dt.as_secs_f64() * 1e6 / jobs.len() as f64,
            bad_scalar,
            dt1.as_secs_f64() * 1e6 / jobs.len() as f64
        );
        assert_eq!(bad, 0);
        assert_eq!(bad_scalar, 0);
    }
}
