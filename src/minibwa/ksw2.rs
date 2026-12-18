//! ksw2: ksw_extz2_sse (affine gap), ksw_extd2_sse (dual affine gap) and ksw_ll (local, 8/16-bit, for mate rescue
//! and the inversion test), with ksw2.h's helpers. The kernels follow the C's vectors byte for byte, the 16-byte
//! blocks outside the band included (their values feed the band's edges), on the same buffer layout.

use crate::simd::V;

pub const NEG_INF: i32 = -0x40000000;

pub const EZ_SCORE_ONLY: i32 = 0x01;
pub const EZ_RIGHT: i32 = 0x02;
pub const EZ_GENERIC_SC: i32 = 0x04;
pub const EZ_APPROX_MAX: i32 = 0x08;
pub const EZ_APPROX_DROP: i32 = 0x10;
pub const EZ_EXTZ_ONLY: i32 = 0x40;
pub const EZ_REV_CIGAR: i32 = 0x80;
pub const LL_STOP: i32 = 0x20000;
pub const LL_SUBO: i32 = 0x40000;

pub const CIGAR_MATCH: u32 = 0;
pub const CIGAR_INS: u32 = 1;
pub const CIGAR_DEL: u32 = 2;

/// ksw_extz_t
#[derive(Default, Clone, Debug)]
pub struct Ez {
    pub max: u32, // 31 bits in the C
    pub zdropped: bool,
    pub max_q: i32,
    pub max_t: i32,
    pub mqe: i32,
    pub mqe_t: i32,
    pub mte: i32,
    pub mte_q: i32,
    pub score: i32,
    pub reach_end: bool,
    pub cigar: Vec<u32>,
}

impl Ez {
    /// ksw_reset_extz
    pub fn reset(&mut self) {
        self.max_q = -1;
        self.max_t = -1;
        self.mqe_t = -1;
        self.mte_q = -1;
        self.max = 0;
        self.score = NEG_INF;
        self.mqe = NEG_INF;
        self.mte = NEG_INF;
        self.cigar.clear();
        self.zdropped = false;
        self.reach_end = false;
    }
}

/// ksw_push_cigar
#[inline]
pub fn push_cigar(cigar: &mut Vec<u32>, op: u32, len: i32) {
    match cigar.last_mut() {
        Some(last) if *last & 0xf == op => *last = last.wrapping_add((len << 4) as u32),
        _ => cigar.push((len << 4) as u32 | op),
    }
}

/// ksw_gen_nt4_mat
pub fn gen_nt4_mat(mat: &mut [i8; 25], a: i8, b: i8, b_ts: i8, b_ambi: i8, mt: i32) {
    let m = 5usize;
    let a = if a < 0 { a.wrapping_neg() } else { a };
    let b = if b > 0 { b.wrapping_neg() } else { b };
    let b_ambi = if b_ambi > 0 { b_ambi.wrapping_neg() } else { b_ambi };
    for i in 0..m - 1 {
        for j in 0..m - 1 {
            mat[i * m + j] = if i == j { a } else { b };
        }
        mat[i * m + m - 1] = b_ambi;
    }
    for j in 0..m {
        mat[(m - 1) * m + j] = b_ambi;
    }
    if b_ts != 0 && b_ts != b {
        let b_ts = if b_ts > 0 { b_ts.wrapping_neg() } else { b_ts };
        mat[2] = b_ts;
        mat[m + 3] = b_ts;
        mat[2 * m] = b_ts;
        mat[3 * m + 1] = b_ts;
    }
    if mt == 1 {
        mat[m + 3] = a;
    } else if mt == 2 {
        mat[2 * m] = a;
    }
}

/// ksw_apply_zdrop (rotated coordinates)
#[inline(always)]
fn apply_zdrop(ez: &mut Ez, h: i32, a: i32, b: i32, zdrop: i32, e: i8) -> bool {
    let (r, t) = (a, b);
    if h > ez.max as i32 {
        ez.max = h as u32 & 0x7fffffff;
        ez.max_t = t;
        ez.max_q = r - t;
    } else if t >= ez.max_t && r - t >= ez.max_q {
        let tl = t - ez.max_t;
        let ql = (r - t) - ez.max_q;
        let l = if tl > ql { tl - ql } else { ql - tl };
        if zdrop >= 0 && ez.max as i32 - h > zdrop + l * e as i32 {
            ez.zdropped = true;
            return true;
        }
    }
    false
}

/// ksw_backtrack (rotated layout, no introns)
#[allow(clippy::too_many_arguments)]
fn backtrack(is_rev: bool, p: &[u8], off: &[i32], off_end: &[i32], n_col: usize, i0: i32, j0: i32, cigar: &mut Vec<u32>) {
    cigar.clear();
    let (mut i, mut j) = (i0, j0);
    let mut state: u32 = 0;
    while i >= 0 && j >= 0 {
        let r = (i + j) as usize;
        let mut force_state = -1i32;
        if i < off[r] {
            force_state = 2;
        }
        if i > off_end[r] {
            force_state = 1;
        }
        let tmp: u32 = if force_state < 0 { p[r * n_col + (i - off[r]) as usize] as u32 } else { 0 };
        if state == 0 {
            state = tmp & 7;
        } else if (tmp >> (state + 2)) & 1 == 0 {
            state = 0;
        }
        if state == 0 {
            state = tmp & 7;
        }
        if force_state >= 0 {
            state = force_state as u32;
        }
        if state == 0 {
            push_cigar(cigar, CIGAR_MATCH, 1);
            i -= 1;
            j -= 1;
        } else if state == 1 || state == 3 {
            push_cigar(cigar, CIGAR_DEL, 1);
            i -= 1;
        } else {
            push_cigar(cigar, CIGAR_INS, 1);
            j -= 1;
        }
    }
    if i >= 0 {
        push_cigar(cigar, CIGAR_DEL, i + 1);
    }
    if j >= 0 {
        push_cigar(cigar, CIGAR_INS, j + 1);
    }
    if !is_rev {
        cigar.reverse();
    }
}

/// Buffers reused across calls by one thread (the C mallocs them per call).
#[derive(Default)]
pub struct KswBuf {
    mem: Vec<u8>,
    h: Vec<i32>,
    p: Vec<u8>,
    off: Vec<i32>,
}

#[inline(always)]
fn ld<S: V>(base: *const u8, off: usize) -> S {
    // SAFETY: callers stay inside the buffer (see the layout in each kernel).
    unsafe { S::load(base.add(off)) }
}

#[inline(always)]
fn sv<S: V>(v: S, base: *mut u8, off: usize) {
    // SAFETY: as ld().
    unsafe { v.store(base.add(off)) }
}

/// ksw_extz2_sse
#[allow(clippy::too_many_arguments)]
pub fn extz2(buf: &mut KswBuf, qlen: i32, query: &[u8], tlen: i32, target: &[u8], m: i8, mat: &[i8], q: i8, e: i8, w: i32, zdrop: i32, end_bonus: i32, flag: i32, ez: &mut Ez) {
    #[cfg(target_arch = "aarch64")]
    {
        extz2_k::<crate::simd::neon::Neon>(buf, qlen, query, tlen, target, m, mat, q, e, w, zdrop, end_bonus, flag, ez)
    }
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("sse4.1") {
            // SAFETY: SSE4.1 is present.
            unsafe { extz2_sse41(buf, qlen, query, tlen, target, m, mat, q, e, w, zdrop, end_bonus, flag, ez) }
        } else {
            extz2_k::<crate::simd::Scalar>(buf, qlen, query, tlen, target, m, mat, q, e, w, zdrop, end_bonus, flag, ez)
        }
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    {
        extz2_k::<crate::simd::Scalar>(buf, qlen, query, tlen, target, m, mat, q, e, w, zdrop, end_bonus, flag, ez)
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse4.1")]
#[allow(clippy::too_many_arguments)]
unsafe fn extz2_sse41(buf: &mut KswBuf, qlen: i32, query: &[u8], tlen: i32, target: &[u8], m: i8, mat: &[i8], q: i8, e: i8, w: i32, zdrop: i32, end_bonus: i32, flag: i32, ez: &mut Ez) {
    extz2_k::<crate::simd::sse::Sse>(buf, qlen, query, tlen, target, m, mat, q, e, w, zdrop, end_bonus, flag, ez)
}

#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub fn extz2_k<S: V>(buf: &mut KswBuf, qlen: i32, query: &[u8], tlen: i32, target: &[u8], m: i8, mat: &[i8], q: i8, e: i8, mut w: i32, zdrop: i32, end_bonus: i32, flag: i32, ez: &mut Ez) {
    ez.reset();
    if m <= 0 || qlen <= 0 || tlen <= 0 {
        return;
    }
    let qe = q as i32 + e as i32;
    let with_cigar = flag & EZ_SCORE_ONLY == 0;
    let approx_max = flag & EZ_APPROX_MAX != 0;
    let zero_ = S::set1(0);
    let q_ = S::set1(q);
    let qe2_ = S::set1(((q as i32 + e as i32) * 2) as i8);
    let flag1_ = S::set1(1);
    let flag2_ = S::set1(2);
    let flag8_ = S::set1(0x08);
    let flag16_ = S::set1(0x10);
    let sc_mch_ = S::set1(mat[0]);
    let sc_mis_ = S::set1(mat[1]);
    let mm = m as usize;
    let sc_n_ = if mat[mm * mm - 1] == 0 { S::set1(e.wrapping_neg()) } else { S::set1(mat[mm * mm - 1]) };
    let m1_ = S::set1(m - 1);
    let max_sc_ = S::set1((mat[0] as i32 + (q as i32 + e as i32) * 2) as i8);

    if w < 0 {
        w = if tlen > qlen { tlen } else { qlen };
    }
    let (wl, wr) = (w, w);
    let tlen_ = ((tlen + 15) / 16) as usize;
    let mut n_col_ = if qlen < tlen { qlen } else { tlen };
    n_col_ = ((if n_col_ < w + 1 { n_col_ } else { w + 1 }) + 15) / 16 + 1;
    let n_col_ = n_col_ as usize;
    let qlen_ = ((qlen + 15) / 16) as usize;
    let (mut max_sc, mut min_sc) = (mat[0] as i32, mat[1] as i32);
    for &x in &mat[1..mm * mm] {
        max_sc = max_sc.max(x as i32);
        min_sc = min_sc.min(x as i32);
    }
    let _ = max_sc;
    if -min_sc > 2 * (q as i32 + e as i32) {
        return;
    }

    let memlen = (tlen_ * 6 + qlen_ + 1) * 16;
    buf.mem.clear();
    buf.mem.resize(memlen, 0);
    let mem = buf.mem.as_mut_ptr();
    let (uo, vo, xo, yo, so) = (0usize, tlen_ * 16, tlen_ * 32, tlen_ * 48, tlen_ * 64);
    let sfo = tlen_ * 80;
    let qro = tlen_ * 96;
    if !approx_max {
        buf.h.clear();
        buf.h.resize(tlen_ * 16, NEG_INF);
    }
    let nrow = (qlen + tlen - 1) as usize;
    if with_cigar {
        let need = (nrow * n_col_ + 1) * 16;
        if buf.p.len() < need {
            buf.p.resize(need, 0);
        }
        buf.off.clear();
        buf.off.resize(nrow * 2, 0);
    }
    // SAFETY: qlen + tlen bytes fit in the qr and sf regions.
    unsafe {
        for t in 0..qlen as usize {
            *mem.add(qro + t) = query[qlen as usize - 1 - t];
        }
        std::ptr::copy_nonoverlapping(target.as_ptr(), mem.add(sfo), tlen as usize);
    }
    let h = buf.h.as_mut_ptr();
    let pbase = buf.p.as_mut_ptr();
    let (mut last_st, mut last_en) = (-1i32, -1i32);
    let mut h0: i32 = 0;
    let mut last_h0_t: i32 = 0;
    // SAFETY (whole loop): every access below stays inside mem, h and p as laid out above, exactly as the C's.
    unsafe {
        let u8p = mem.add(uo);
        let v8p = mem.add(vo);
        let mut r: i32 = 0;
        while r < qlen + tlen - 1 {
            let mut st = 0i32;
            let mut en = tlen - 1;
            if st < r - qlen + 1 {
                st = r - qlen + 1;
            }
            if en > r {
                en = r;
            }
            if st < (r - wr + 1) >> 1 {
                st = (r - wr + 1) >> 1;
            }
            if en > (r + wl) >> 1 {
                en = (r + wl) >> 1;
            }
            if st > en {
                ez.zdropped = true;
                break;
            }
            let (st0, en0) = (st, en);
            st = st / 16 * 16;
            en = (en + 16) / 16 * 16 - 1;
            let (x1, v1): (i8, i8);
            if st > 0 {
                if st - 1 >= last_st && st - 1 <= last_en {
                    x1 = *mem.add(xo + (st - 1) as usize) as i8;
                    v1 = *v8p.add((st - 1) as usize) as i8;
                } else {
                    x1 = 0;
                    v1 = 0;
                }
            } else {
                x1 = 0;
                v1 = if r != 0 { q } else { 0 };
            }
            if en >= r {
                *mem.add(yo + r as usize) = 0;
                *u8p.add(r as usize) = if r != 0 { q as u8 } else { 0 };
            }
            let qrr = (qro as isize + (qlen - 1 - r) as isize) as usize;
            if flag & EZ_GENERIC_SC == 0 {
                let mut t = st0;
                while t <= en0 {
                    let sq: S = ld(mem, sfo + t as usize);
                    let stv: S = ld(mem, qrr + t as usize);
                    let mask = sq.cmpeq8(m1_).or(stv.cmpeq8(m1_));
                    let tmp = sq.cmpeq8(stv);
                    let tmp = S::blendv(sc_mis_, sc_mch_, tmp);
                    let tmp = S::blendv(tmp, sc_n_, mask);
                    sv(tmp, mem, so + t as usize);
                    t += 16;
                }
            } else {
                for t in st0..=en0 {
                    let a = *mem.add(sfo + t as usize) as usize;
                    let b = *mem.add(qrr + t as usize) as usize;
                    *mem.add(so + t as usize) = mat[a * mm + b] as u8;
                }
            }
            let mut x1_ = S::cvtsi32(x1 as i32);
            let mut v1_ = S::cvtsi32(v1 as i32);
            let st_ = (st / 16) as usize;
            let en_ = (en / 16) as usize;
            debug_assert!(en_ - st_ < n_col_);
            macro_rules! block1 {
                ($t:expr) => {{
                    let t16 = $t * 16;
                    let z = ld::<S>(mem, so + t16).add8(qe2_);
                    let xt1: S = ld(mem, xo + t16);
                    let tmp = xt1.shr15();
                    let xt1 = xt1.shl1().or(x1_);
                    x1_ = tmp;
                    let vt1: S = ld(mem, vo + t16);
                    let tmp = vt1.shr15();
                    let vt1 = vt1.shl1().or(v1_);
                    v1_ = tmp;
                    let a = xt1.add8(vt1);
                    let ut: S = ld(mem, uo + t16);
                    let b = ld::<S>(mem, yo + t16).add8(ut);
                    (z, a, b, vt1, ut)
                }};
            }
            macro_rules! block2 {
                ($t:expr, $z:ident, $a:ident, $b:ident, $vt1:ident, $ut:ident) => {{
                    let t16 = $t * 16;
                    let z = $z.max_u8($b);
                    let z = z.min_u8(max_sc_);
                    sv(z.sub8($vt1), mem, uo + t16);
                    sv(z.sub8($ut), mem, vo + t16);
                    let z = z.sub8(q_);
                    ($a.sub8(z), $b.sub8(z))
                }};
            }
            if !with_cigar {
                for t in st_..=en_ {
                    let (z, a, b, vt1, ut) = block1!(t);
                    let z = z.max_i8(a);
                    let (a, b) = block2!(t, z, a, b, vt1, ut);
                    sv(a.max_i8(zero_), mem, xo + t * 16);
                    sv(b.max_i8(zero_), mem, yo + t * 16);
                }
            } else if flag & EZ_RIGHT == 0 {
                let pr = pbase.add((r as usize * n_col_) * 16);
                buf.off[r as usize] = st;
                buf.off[nrow + r as usize] = en;
                for t in st_..=en_ {
                    let (z, a, b, vt1, ut) = block1!(t);
                    let d = a.cmpgt8(z).and(flag1_);
                    let z = z.max_i8(a);
                    let tmp = b.cmpgt8(z);
                    let d = S::blendv(d, flag2_, tmp);
                    let (a, b) = block2!(t, z, a, b, vt1, ut);
                    let tmp = a.cmpgt8(zero_);
                    sv(tmp.and(a), mem, xo + t * 16);
                    let d = d.or(tmp.and(flag8_));
                    let tmp = b.cmpgt8(zero_);
                    sv(tmp.and(b), mem, yo + t * 16);
                    let d = d.or(tmp.and(flag16_));
                    sv(d, pr, (t - st_) * 16);
                }
            } else {
                let pr = pbase.add((r as usize * n_col_) * 16);
                buf.off[r as usize] = st;
                buf.off[nrow + r as usize] = en;
                for t in st_..=en_ {
                    let (z, a, b, vt1, ut) = block1!(t);
                    let d = z.cmpgt8(a).andnot(flag1_);
                    let z = z.max_i8(a);
                    let tmp = z.cmpgt8(b);
                    let d = S::blendv(flag2_, d, tmp);
                    let (a, b) = block2!(t, z, a, b, vt1, ut);
                    let tmp = zero_.cmpgt8(a);
                    sv(tmp.andnot(a), mem, xo + t * 16);
                    let d = d.or(tmp.andnot(flag8_));
                    let tmp = zero_.cmpgt8(b);
                    sv(tmp.andnot(b), mem, yo + t * 16);
                    let d = d.or(tmp.andnot(flag16_));
                    sv(d, pr, (t - st_) * 16);
                }
            }
            if !approx_max {
                let (mut max_h, mut max_t): (i32, i32);
                if r > 0 {
                    let en1 = st0 + (en0 - st0) / 4 * 4;
                    let he = if en0 > 0 { *h.add((en0 - 1) as usize) + *u8p.add(en0 as usize) as i32 - qe } else { *h.add(en0 as usize) + *v8p.add(en0 as usize) as i32 - qe };
                    *h.add(en0 as usize) = he;
                    max_h = he;
                    max_t = en0;
                    (max_h, max_t) = S::exact_max::<true>(h, v8p, qe, st0, en1, max_h, max_t);
                    let mut t = en1;
                    while t < en0 {
                        let hp = h.add(t as usize);
                        *hp += *v8p.add(t as usize) as i32 - qe;
                        if *hp > max_h {
                            max_h = *hp;
                            max_t = t;
                        }
                        t += 1;
                    }
                } else {
                    *h = *v8p as i32 - qe - qe;
                    max_h = *h;
                    max_t = 0;
                }
                if en0 == tlen - 1 && *h.add(en0 as usize) > ez.mte {
                    ez.mte = *h.add(en0 as usize);
                    ez.mte_q = r - en0;
                }
                if r - st0 == qlen - 1 && *h.add(st0 as usize) > ez.mqe {
                    ez.mqe = *h.add(st0 as usize);
                    ez.mqe_t = st0;
                }
                if apply_zdrop(ez, max_h, r, max_t, zdrop, e) {
                    break;
                }
                if r == qlen + tlen - 2 && en0 == tlen - 1 {
                    ez.score = *h.add((tlen - 1) as usize);
                }
            } else {
                if r > 0 {
                    if last_h0_t >= st0 && last_h0_t <= en0 && last_h0_t + 1 >= st0 && last_h0_t + 1 <= en0 {
                        let d0 = *v8p.add(last_h0_t as usize) as i32 - qe;
                        let d1 = *u8p.add(last_h0_t as usize + 1) as i32 - qe;
                        if d0 > d1 {
                            h0 += d0;
                        } else {
                            h0 += d1;
                            last_h0_t += 1;
                        }
                    } else if last_h0_t >= st0 && last_h0_t <= en0 {
                        h0 += *v8p.add(last_h0_t as usize) as i32 - qe;
                    } else {
                        last_h0_t += 1;
                        h0 += *u8p.add(last_h0_t as usize) as i32 - qe;
                    }
                    if flag & EZ_APPROX_DROP != 0 && apply_zdrop(ez, h0, r, last_h0_t, zdrop, e) {
                        break;
                    }
                } else {
                    h0 = *v8p as i32 - qe - qe;
                    last_h0_t = 0;
                }
                if r == qlen + tlen - 2 && en0 == tlen - 1 {
                    ez.score = h0;
                }
            }
            last_st = st;
            last_en = en;
            r += 1;
        }
    }
    if with_cigar {
        let rev_cigar = flag & EZ_REV_CIGAR != 0;
        let (off, off_end) = buf.off.split_at(nrow);
        let p = &buf.p[..];
        if !ez.zdropped && flag & EZ_EXTZ_ONLY == 0 {
            backtrack(rev_cigar, p, off, off_end, n_col_ * 16, tlen - 1, qlen - 1, &mut ez.cigar);
        } else if flag & EZ_EXTZ_ONLY != 0 && ez.mqe + end_bonus > ez.max as i32 {
            ez.reach_end = true;
            backtrack(rev_cigar, p, off, off_end, n_col_ * 16, ez.mqe_t, qlen - 1, &mut ez.cigar);
        } else if ez.max_t >= 0 && ez.max_q >= 0 {
            backtrack(rev_cigar, p, off, off_end, n_col_ * 16, ez.max_t, ez.max_q, &mut ez.cigar);
        }
    }
}

/// ksw_extd2_sse
#[allow(clippy::too_many_arguments)]
pub fn extd2(buf: &mut KswBuf, qlen: i32, query: &[u8], tlen: i32, target: &[u8], m: i8, mat: &[i8], q: i8, e: i8, q2: i8, e2: i8, w: i32, zdrop: i32, end_bonus: i32, flag: i32, ez: &mut Ez) {
    #[cfg(target_arch = "aarch64")]
    {
        extd2_k::<crate::simd::neon::Neon>(buf, qlen, query, tlen, target, m, mat, q, e, q2, e2, w, zdrop, end_bonus, flag, ez)
    }
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("sse4.1") {
            // SAFETY: SSE4.1 is present.
            unsafe { extd2_sse41(buf, qlen, query, tlen, target, m, mat, q, e, q2, e2, w, zdrop, end_bonus, flag, ez) }
        } else {
            extd2_k::<crate::simd::Scalar>(buf, qlen, query, tlen, target, m, mat, q, e, q2, e2, w, zdrop, end_bonus, flag, ez)
        }
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    {
        extd2_k::<crate::simd::Scalar>(buf, qlen, query, tlen, target, m, mat, q, e, q2, e2, w, zdrop, end_bonus, flag, ez)
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sse4.1")]
#[allow(clippy::too_many_arguments)]
unsafe fn extd2_sse41(buf: &mut KswBuf, qlen: i32, query: &[u8], tlen: i32, target: &[u8], m: i8, mat: &[i8], q: i8, e: i8, q2: i8, e2: i8, w: i32, zdrop: i32, end_bonus: i32, flag: i32, ez: &mut Ez) {
    extd2_k::<crate::simd::sse::Sse>(buf, qlen, query, tlen, target, m, mat, q, e, q2, e2, w, zdrop, end_bonus, flag, ez)
}

#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub fn extd2_k<S: V>(buf: &mut KswBuf, qlen: i32, query: &[u8], tlen: i32, target: &[u8], m: i8, mat: &[i8], mut q: i8, mut e: i8, mut q2: i8, mut e2: i8, mut w: i32, zdrop: i32, end_bonus: i32, flag: i32, ez: &mut Ez) {
    ez.reset();
    if m <= 1 || qlen <= 0 || tlen <= 0 {
        return;
    }
    if (q2 as i32 + e2 as i32) < (q as i32 + e as i32) {
        std::mem::swap(&mut q, &mut q2);
        std::mem::swap(&mut e, &mut e2);
    }
    let qe = q as i32 + e as i32;
    let with_cigar = flag & EZ_SCORE_ONLY == 0;
    let approx_max = flag & EZ_APPROX_MAX != 0;
    let zero_ = S::set1(0);
    let q_ = S::set1(q);
    let q2_ = S::set1(q2);
    let qe_ = S::set1((q as i32 + e as i32) as i8);
    let qe2_ = S::set1((q2 as i32 + e2 as i32) as i8);
    let sc_mch_ = S::set1(mat[0]);
    let sc_mis_ = S::set1(mat[1]);
    let mm = m as usize;
    let sc_n_ = if mat[mm * mm - 1] == 0 { S::set1(e2.wrapping_neg()) } else { S::set1(mat[mm * mm - 1]) };
    let m1_ = S::set1(m - 1);
    let s1 = S::set1(1);
    let s2 = S::set1(2);
    let s3 = S::set1(3);
    let s4 = S::set1(4);
    let s08 = S::set1(0x08);
    let s10 = S::set1(0x10);
    let s20 = S::set1(0x20);
    let s40 = S::set1(0x40);

    if w < 0 {
        w = if tlen > qlen { tlen } else { qlen };
    }
    let (wl, wr) = (w, w);
    let tlen_ = ((tlen + 15) / 16) as usize;
    let mut n_col_ = if qlen < tlen { qlen } else { tlen };
    n_col_ = ((if n_col_ < w + 1 { n_col_ } else { w + 1 }) + 15) / 16 + 1;
    let n_col_ = n_col_ as usize;
    let qlen_ = ((qlen + 15) / 16) as usize;
    let (mut max_sc, mut min_sc) = (mat[0] as i32, mat[1] as i32);
    for &x in &mat[1..mm * mm] {
        max_sc = max_sc.max(x as i32);
        min_sc = min_sc.min(x as i32);
    }
    if -min_sc > 2 * (q as i32 + e as i32) {
        return;
    }
    let (qi, ei, q2i, e2i) = (q as i32, e as i32, q2 as i32, e2 as i32);
    let mut long_thres = if ei != e2i { (q2i - qi) / (ei - e2i) - 1 } else { 0 };
    if q2i + e2i + long_thres * e2i > qi + ei + long_thres * ei {
        long_thres += 1;
    }
    let long_diff = long_thres * (ei - e2i) - (q2i - qi) - e2i;

    let memlen = (tlen_ * 8 + qlen_ + 1) * 16;
    buf.mem.clear();
    buf.mem.resize(memlen, 0);
    let mem = buf.mem.as_mut_ptr();
    let (uo, vo, xo, yo, x2o, y2o, so) = (0usize, tlen_ * 16, tlen_ * 32, tlen_ * 48, tlen_ * 64, tlen_ * 80, tlen_ * 96);
    let sfo = tlen_ * 112;
    let qro = tlen_ * 128;
    let n16 = tlen_ * 16;
    // SAFETY: inside mem.
    unsafe {
        std::ptr::write_bytes(mem.add(uo), (-qi - ei) as u8, n16);
        std::ptr::write_bytes(mem.add(vo), (-qi - ei) as u8, n16);
        std::ptr::write_bytes(mem.add(xo), (-qi - ei) as u8, n16);
        std::ptr::write_bytes(mem.add(yo), (-qi - ei) as u8, n16);
        std::ptr::write_bytes(mem.add(x2o), (-q2i - e2i) as u8, n16);
        std::ptr::write_bytes(mem.add(y2o), (-q2i - e2i) as u8, n16);
    }
    if !approx_max {
        buf.h.clear();
        buf.h.resize(tlen_ * 16, NEG_INF);
    }
    let nrow = (qlen + tlen - 1) as usize;
    if with_cigar {
        let need = (nrow * n_col_ + 1) * 16;
        if buf.p.len() < need {
            buf.p.resize(need, 0);
        }
        buf.off.clear();
        buf.off.resize(nrow * 2, 0);
    }
    // SAFETY: inside the qr and sf regions.
    unsafe {
        for t in 0..qlen as usize {
            *mem.add(qro + t) = query[qlen as usize - 1 - t];
        }
        std::ptr::copy_nonoverlapping(target.as_ptr(), mem.add(sfo), tlen as usize);
    }
    let h = buf.h.as_mut_ptr();
    let pbase = buf.p.as_mut_ptr();
    let (mut last_st, mut last_en) = (-1i32, -1i32);
    let mut last_max_h = 0i32;
    let mut h0 = 0i32;
    let mut last_h0_t = 0i32;
    // SAFETY (whole loop): accesses stay inside mem, h and p as laid out above, exactly as the C's.
    unsafe {
        let u8p = mem.add(uo) as *mut i8;
        let v8p = mem.add(vo) as *mut i8;
        let x8p = mem.add(xo) as *mut i8;
        let x28p = mem.add(x2o) as *mut i8;
        let mut r: i32 = 0;
        while r < qlen + tlen - 1 {
            let mut st = 0i32;
            let mut en = tlen - 1;
            if st < r - qlen + 1 {
                st = r - qlen + 1;
            }
            if en > r {
                en = r;
            }
            if st < (r - wr + 1) >> 1 {
                st = (r - wr + 1) >> 1;
            }
            if en > (r + wl) >> 1 {
                en = (r + wl) >> 1;
            }
            if st > en {
                ez.zdropped = true;
                break;
            }
            let (st0, en0) = (st, en);
            st = st / 16 * 16;
            en = (en + 16) / 16 * 16 - 1;
            let (x1, x21, v1): (i8, i8, i8);
            if st > 0 {
                if st - 1 >= last_st && st - 1 <= last_en {
                    x1 = *x8p.add((st - 1) as usize);
                    x21 = *x28p.add((st - 1) as usize);
                    v1 = *v8p.add((st - 1) as usize);
                } else {
                    x1 = (-qi - ei) as i8;
                    x21 = (-q2i - e2i) as i8;
                    v1 = (-qi - ei) as i8;
                }
            } else {
                x1 = (-qi - ei) as i8;
                x21 = (-q2i - e2i) as i8;
                v1 = (if r == 0 {
                    -qi - ei
                } else if r < long_thres {
                    -ei
                } else if r == long_thres {
                    long_diff
                } else {
                    -e2i
                }) as i8;
            }
            if en >= r {
                *mem.add(yo + r as usize) = (-qi - ei) as u8;
                *mem.add(y2o + r as usize) = (-q2i - e2i) as u8;
                *u8p.add(r as usize) = (if r == 0 {
                    -qi - ei
                } else if r < long_thres {
                    -ei
                } else if r == long_thres {
                    long_diff
                } else {
                    -e2i
                }) as i8;
            }
            let qrr = (qro as isize + (qlen - 1 - r) as isize) as usize;
            if flag & EZ_GENERIC_SC == 0 {
                let mut t = st0;
                while t <= en0 {
                    let sq: S = ld(mem, sfo + t as usize);
                    let stv: S = ld(mem, qrr + t as usize);
                    let mask = sq.cmpeq8(m1_).or(stv.cmpeq8(m1_));
                    let tmp = sq.cmpeq8(stv);
                    let tmp = S::blendv(sc_mis_, sc_mch_, tmp);
                    let tmp = S::blendv(tmp, sc_n_, mask);
                    sv(tmp, mem, so + t as usize);
                    t += 16;
                }
            } else {
                for t in st0..=en0 {
                    let a = *mem.add(sfo + t as usize) as usize;
                    let b = *mem.add(qrr + t as usize) as usize;
                    *mem.add(so + t as usize) = mat[a * mm + b] as u8;
                }
            }
            let mut x1_ = S::cvtsi32(x1 as u8 as i32);
            let mut x21_ = S::cvtsi32(x21 as u8 as i32);
            let mut v1_ = S::cvtsi32(v1 as u8 as i32);
            let st_ = (st / 16) as usize;
            let en_ = (en / 16) as usize;
            debug_assert!(en_ - st_ < n_col_);
            macro_rules! block1 {
                ($t:expr) => {{
                    let t16 = $t * 16;
                    let z: S = ld(mem, so + t16);
                    let xt1: S = ld(mem, xo + t16);
                    let tmp = xt1.shr15();
                    let xt1 = xt1.shl1().or(x1_);
                    x1_ = tmp;
                    let vt1: S = ld(mem, vo + t16);
                    let tmp = vt1.shr15();
                    let vt1 = vt1.shl1().or(v1_);
                    v1_ = tmp;
                    let a = xt1.add8(vt1);
                    let ut: S = ld(mem, uo + t16);
                    let b = ld::<S>(mem, yo + t16).add8(ut);
                    let x2t1: S = ld(mem, x2o + t16);
                    let tmp = x2t1.shr15();
                    let x2t1 = x2t1.shl1().or(x21_);
                    x21_ = tmp;
                    let a2 = x2t1.add8(vt1);
                    let b2 = ld::<S>(mem, y2o + t16).add8(ut);
                    (z, a, b, a2, b2, vt1, ut)
                }};
            }
            macro_rules! block2 {
                ($t:expr, $z:ident, $a:ident, $b:ident, $a2:ident, $b2:ident, $vt1:ident, $ut:ident) => {{
                    let t16 = $t * 16;
                    sv($z.sub8($vt1), mem, uo + t16);
                    sv($z.sub8($ut), mem, vo + t16);
                    let tmp = $z.sub8(q_);
                    let a = $a.sub8(tmp);
                    let b = $b.sub8(tmp);
                    let tmp = $z.sub8(q2_);
                    let a2 = $a2.sub8(tmp);
                    let b2 = $b2.sub8(tmp);
                    (a, b, a2, b2)
                }};
            }
            if !with_cigar {
                for t in st_..=en_ {
                    let (z, a, b, a2, b2, vt1, ut) = block1!(t);
                    let z = z.max_i8(a).max_i8(b).max_i8(a2).max_i8(b2).min_i8(sc_mch_);
                    let (a, b, a2, b2) = block2!(t, z, a, b, a2, b2, vt1, ut);
                    sv(a.max_i8(zero_).sub8(qe_), mem, xo + t * 16);
                    sv(b.max_i8(zero_).sub8(qe_), mem, yo + t * 16);
                    sv(a2.max_i8(zero_).sub8(qe2_), mem, x2o + t * 16);
                    sv(b2.max_i8(zero_).sub8(qe2_), mem, y2o + t * 16);
                }
            } else if flag & EZ_RIGHT == 0 {
                let pr = pbase.add((r as usize * n_col_) * 16);
                buf.off[r as usize] = st;
                buf.off[nrow + r as usize] = en;
                for t in st_..=en_ {
                    let (z, a, b, a2, b2, vt1, ut) = block1!(t);
                    let d = a.cmpgt8(z).and(s1);
                    let z = z.max_i8(a);
                    let d = S::blendv(d, s2, b.cmpgt8(z));
                    let z = z.max_i8(b);
                    let d = S::blendv(d, s3, a2.cmpgt8(z));
                    let z = z.max_i8(a2);
                    let d = S::blendv(d, s4, b2.cmpgt8(z));
                    let z = z.max_i8(b2);
                    let z = z.min_i8(sc_mch_);
                    let (a, b, a2, b2) = block2!(t, z, a, b, a2, b2, vt1, ut);
                    let tmp = a.cmpgt8(zero_);
                    sv(tmp.and(a).sub8(qe_), mem, xo + t * 16);
                    let d = d.or(tmp.and(s08));
                    let tmp = b.cmpgt8(zero_);
                    sv(tmp.and(b).sub8(qe_), mem, yo + t * 16);
                    let d = d.or(tmp.and(s10));
                    let tmp = a2.cmpgt8(zero_);
                    sv(tmp.and(a2).sub8(qe2_), mem, x2o + t * 16);
                    let d = d.or(tmp.and(s20));
                    let tmp = b2.cmpgt8(zero_);
                    sv(tmp.and(b2).sub8(qe2_), mem, y2o + t * 16);
                    let d = d.or(tmp.and(s40));
                    sv(d, pr, (t - st_) * 16);
                }
            } else {
                let pr = pbase.add((r as usize * n_col_) * 16);
                buf.off[r as usize] = st;
                buf.off[nrow + r as usize] = en;
                for t in st_..=en_ {
                    let (z, a, b, a2, b2, vt1, ut) = block1!(t);
                    let d = z.cmpgt8(a).andnot(s1);
                    let z = z.max_i8(a);
                    let d = S::blendv(s2, d, z.cmpgt8(b));
                    let z = z.max_i8(b);
                    let d = S::blendv(s3, d, z.cmpgt8(a2));
                    let z = z.max_i8(a2);
                    let d = S::blendv(s4, d, z.cmpgt8(b2));
                    let z = z.max_i8(b2);
                    let z = z.min_i8(sc_mch_);
                    let (a, b, a2, b2) = block2!(t, z, a, b, a2, b2, vt1, ut);
                    let tmp = zero_.cmpgt8(a);
                    sv(tmp.andnot(a).sub8(qe_), mem, xo + t * 16);
                    let d = d.or(tmp.andnot(s08));
                    let tmp = zero_.cmpgt8(b);
                    sv(tmp.andnot(b).sub8(qe_), mem, yo + t * 16);
                    let d = d.or(tmp.andnot(s10));
                    let tmp = zero_.cmpgt8(a2);
                    sv(tmp.andnot(a2).sub8(qe2_), mem, x2o + t * 16);
                    let d = d.or(tmp.andnot(s20));
                    let tmp = zero_.cmpgt8(b2);
                    sv(tmp.andnot(b2).sub8(qe2_), mem, y2o + t * 16);
                    let d = d.or(tmp.andnot(s40));
                    sv(d, pr, (t - st_) * 16);
                }
            }
            if !approx_max {
                let (mut max_h, mut max_t): (i32, i32);
                if r > 0 {
                    let en1 = st0 + (en0 - st0) / 4 * 4;
                    let he = if en0 > 0 { *h.add((en0 - 1) as usize) + *u8p.add(en0 as usize) as i32 } else { *h.add(en0 as usize) + *v8p.add(en0 as usize) as i32 };
                    *h.add(en0 as usize) = he;
                    max_h = he;
                    max_t = en0;
                    (max_h, max_t) = S::exact_max::<false>(h, v8p as *const u8, 0, st0, en1, max_h, max_t);
                    let mut t = en1;
                    while t < en0 {
                        let hp = h.add(t as usize);
                        *hp += *v8p.add(t as usize) as i32;
                        if *hp > max_h {
                            max_h = *hp;
                            max_t = t;
                        }
                        t += 1;
                    }
                } else {
                    *h = *v8p as i32 - qe;
                    max_h = *h;
                    max_t = 0;
                }
                if en0 == tlen - 1 && *h.add(en0 as usize) > ez.mte {
                    ez.mte = *h.add(en0 as usize);
                    ez.mte_q = r - en0;
                }
                if r - st0 == qlen - 1 && *h.add(st0 as usize) > ez.mqe {
                    ez.mqe = *h.add(st0 as usize);
                    ez.mqe_t = st0;
                }
                if apply_zdrop(ez, max_h, r, max_t, zdrop, e2) {
                    break;
                }
                if r == qlen + tlen - 2 && en0 == tlen - 1 {
                    ez.score = *h.add((tlen - 1) as usize);
                }
                if flag & EZ_EXTZ_ONLY != 0 {
                    let rh = if last_max_h > max_h { last_max_h } else { max_h };
                    let rq = qlen - (r - st0);
                    let rt = tlen - en0;
                    let rm = if rq >= tlen - st0 {
                        tlen - st0
                    } else if rt >= qlen - (r - en0) {
                        qlen - (r - en0)
                    } else {
                        tlen + qlen - 1 - r
                    };
                    if rh + rm * max_sc + end_bonus < ez.max as i32 {
                        break;
                    }
                }
                last_max_h = max_h;
            } else {
                if r > 0 {
                    if last_h0_t >= st0 && last_h0_t <= en0 && last_h0_t + 1 >= st0 && last_h0_t + 1 <= en0 {
                        let d0 = *v8p.add(last_h0_t as usize) as i32;
                        let d1 = *u8p.add(last_h0_t as usize + 1) as i32;
                        if d0 > d1 {
                            h0 += d0;
                        } else {
                            h0 += d1;
                            last_h0_t += 1;
                        }
                    } else if last_h0_t >= st0 && last_h0_t <= en0 {
                        h0 += *v8p.add(last_h0_t as usize) as i32;
                    } else {
                        last_h0_t += 1;
                        h0 += *u8p.add(last_h0_t as usize) as i32;
                    }
                } else {
                    h0 = *v8p as i32 - qe;
                    last_h0_t = 0;
                }
                if flag & EZ_APPROX_DROP != 0 && apply_zdrop(ez, h0, r, last_h0_t, zdrop, e2) {
                    break;
                }
                if r == qlen + tlen - 2 && en0 == tlen - 1 {
                    ez.score = h0;
                }
            }
            last_st = st;
            last_en = en;
            r += 1;
        }
    }
    if with_cigar {
        let rev_cigar = flag & EZ_REV_CIGAR != 0;
        let (off, off_end) = buf.off.split_at(nrow);
        let p = &buf.p[..];
        if !ez.zdropped && flag & EZ_EXTZ_ONLY == 0 {
            backtrack(rev_cigar, p, off, off_end, n_col_ * 16, tlen - 1, qlen - 1, &mut ez.cigar);
        } else if flag & EZ_EXTZ_ONLY != 0 && ez.mqe + end_bonus > ez.max as i32 {
            ez.reach_end = true;
            backtrack(rev_cigar, p, off, off_end, n_col_ * 16, ez.mqe_t, qlen - 1, &mut ez.cigar);
        } else if ez.max_t >= 0 && ez.max_q >= 0 {
            backtrack(rev_cigar, p, off, off_end, n_col_ * 16, ez.max_t, ez.max_q, &mut ez.cigar);
        }
    }
}

/// The query profile of ksw_ll (kswq_t).
pub struct LlQuery {
    qlen: i32,
    slen: usize,
    shift: u8,
    max: u8,
    mem: Vec<u8>, // qp (slen*m vectors), then H0, H1, E, Hmax (slen vectors each)
    m: usize,
}

/// ksw_ll_qinit
pub fn ll_qinit(size: i32, qlen: i32, query: &[u8], m: i32, mat: &[i8]) -> LlQuery {
    let size = if size > 1 { 2 } else { 1 };
    let p = 8 * (3 - size) as usize;
    let slen = (qlen as usize).div_ceil(p);
    let m = m as usize;
    let mut q = LlQuery { qlen, slen, shift: 127, max: 0, mem: vec![0u8; 16 * slen * (m + 4)], m };
    let mut mdiff: u8 = 0;
    for &x in &mat[..m * m] {
        if x < q.shift as i8 {
            q.shift = x as u8;
        }
        if x > mdiff as i8 {
            mdiff = x as u8;
        }
    }
    q.max = mdiff;
    q.shift = 0u8.wrapping_sub(q.shift);
    let nlen = slen * p;
    if size == 1 {
        let mut k_out = 0usize;
        for a in 0..m {
            let ma = &mat[a * m..];
            for i in 0..slen {
                let mut k = i;
                while k < nlen {
                    let v = if k >= qlen as usize { -1i8 } else { ma[query[k] as usize] };
                    q.mem[k_out] = (v as u8).wrapping_add(q.shift);
                    k_out += 1;
                    k += slen;
                }
            }
        }
    } else {
        let mut k_out = 0usize;
        for a in 0..m {
            let ma = &mat[a * m..];
            for i in 0..slen {
                let mut k = i;
                while k < nlen {
                    let v: i16 = if k >= qlen as usize { -1 } else { ma[query[k] as usize] as i16 };
                    q.mem[k_out..k_out + 2].copy_from_slice(&v.to_le_bytes());
                    k_out += 2;
                    k += slen;
                }
            }
        }
    }
    let _ = q.qlen;
    q
}

/// ksw_llrst_t
#[derive(Clone, Copy, Debug)]
pub struct LlRst {
    pub score: i32,
    pub te: i32,
    pub qe: i32,
    pub score2: i32,
    pub te2: i32,
}

pub fn ll_u8_core(q: &mut LlQuery, tlen: i32, target: &[u8], gapo: i32, gape: i32, xtra: i32) -> LlRst {
    #[cfg(target_arch = "aarch64")]
    {
        ll_u8_k::<crate::simd::neon::Neon>(q, tlen, target, gapo, gape, xtra)
    }
    #[cfg(target_arch = "x86_64")]
    {
        ll_u8_k::<crate::simd::sse::Sse>(q, tlen, target, gapo, gape, xtra)
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    {
        ll_u8_k::<crate::simd::Scalar>(q, tlen, target, gapo, gape, xtra)
    }
}

pub fn ll_i16_core(q: &mut LlQuery, tlen: i32, target: &[u8], gapo: i32, gape: i32, xtra: i32) -> LlRst {
    #[cfg(target_arch = "aarch64")]
    {
        ll_i16_k::<crate::simd::neon::Neon>(q, tlen, target, gapo, gape, xtra)
    }
    #[cfg(target_arch = "x86_64")]
    {
        ll_i16_k::<crate::simd::sse::Sse>(q, tlen, target, gapo, gape, xtra)
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    {
        ll_i16_k::<crate::simd::Scalar>(q, tlen, target, gapo, gape, xtra)
    }
}

/// ksw_ll_i16: the best local score; qe and te its end on the query and target.
pub fn ll_i16(q: &mut LlQuery, tlen: i32, target: &[u8], gapo: i32, gape: i32, qe: &mut i32, te: &mut i32) -> i32 {
    let r = ll_i16_core(q, tlen, target, gapo, gape, 0);
    *qe = r.qe;
    *te = r.te;
    r.score
}

fn push_b(b: &mut Vec<u64>, imax: i32, i: i32) {
    let n_b = b.len();
    if n_b == 0 || (b[n_b - 1] as i32) + 1 != i {
        b.push((imax as u64) << 32 | i as u32 as u64);
    } else if ((b[n_b - 1] >> 32) as i32) < imax {
        b[n_b - 1] = (imax as u64) << 32 | i as u32 as u64;
    }
}

#[inline(always)]
fn ll_u8_k<S: V>(q: &mut LlQuery, tlen: i32, target: &[u8], gapo: i32, gape: i32, xtra: i32) -> LlRst {
    let slen = q.slen;
    let mut r = LlRst { score: 0, te: -1, qe: -1, score2: -1, te2: -1 };
    let minsc = if xtra & LL_SUBO != 0 { xtra & 0xffff } else { 0x10000 };
    let endsc = if xtra & LL_STOP != 0 { xtra & 0xffff } else { 0x10000 };
    let mut b: Vec<u64> = Vec::new();
    let mut gmax = 0i32;
    let mut te = -1i32;
    let gapoe = S::set1((gapo + gape) as i8);
    let gape_ = S::set1(gape as i8);
    let shift = S::set1(q.shift as i8);
    let base = q.mem.as_mut_ptr();
    let qp = 0usize;
    let mut h0o = 16 * slen * q.m;
    let mut h1o = h0o + 16 * slen;
    let eo = h1o + 16 * slen;
    let hmaxo = eo + 16 * slen;
    // SAFETY (whole function): accesses inside q.mem (qp, H0, H1, E, Hmax regions of slen vectors).
    unsafe {
        std::ptr::write_bytes(base.add(eo), 0, 16 * slen);
        std::ptr::write_bytes(base.add(h0o), 0, 16 * slen);
        std::ptr::write_bytes(base.add(hmaxo), 0, 16 * slen);
        for i in 0..tlen {
            let so = qp + target[i as usize] as usize * slen * 16;
            let mut f = S::zero();
            let mut max = S::zero();
            let mut h: S = ld(base, h0o + (slen - 1) * 16);
            h = h.shl1();
            for j in 0..slen {
                h = h.adds_u8(ld(base, so + j * 16));
                h = h.subs_u8(shift);
                let mut e: S = ld(base, eo + j * 16);
                h = h.max_u8(e);
                h = h.max_u8(f);
                max = max.max_u8(h);
                sv(h, base, h1o + j * 16);
                e = e.subs_u8(gape_);
                let t = h.subs_u8(gapoe);
                e = e.max_u8(t);
                sv(e, base, eo + j * 16);
                f = f.subs_u8(gape_);
                let t = h.subs_u8(gapoe);
                f = f.max_u8(t);
                h = ld(base, h0o + j * 16);
            }
            'lazy: for _k in 0..16 {
                f = f.shl1();
                for j in 0..slen {
                    let mut h: S = ld(base, h1o + j * 16);
                    h = h.max_u8(f);
                    sv(h, base, h1o + j * 16);
                    h = h.subs_u8(gapoe);
                    f = f.subs_u8(gape_);
                    if S::le_u8(f, h) {
                        break 'lazy;
                    }
                }
            }
            let imax = max.hmax_u8();
            if imax >= minsc {
                push_b(&mut b, imax, i);
            }
            if imax > gmax {
                gmax = imax;
                te = i;
                std::ptr::copy_nonoverlapping(base.add(h1o), base.add(hmaxo), 16 * slen);
                if gmax + q.shift as i32 >= 255 || gmax >= endsc {
                    break;
                }
            }
            std::mem::swap(&mut h0o, &mut h1o);
        }
        r.score = if gmax + (q.shift as i32) < 255 { gmax } else { 255 };
        r.te = te;
        if r.score != 255 {
            let mut max = -1i32;
            let qlen = slen * 16;
            for i in 0..qlen {
                let t = *base.add(hmaxo + i) as i32;
                let pos = (i / 16 + i % 16 * slen) as i32;
                if t > max {
                    max = t;
                    r.qe = pos;
                } else if t == max && pos < r.qe {
                    r.qe = pos;
                }
            }
            if !b.is_empty() {
                let i = (r.score + q.max as i32 - 1) / q.max as i32;
                let (low, high) = (te - i, te + i);
                for &x in &b {
                    let e = x as i32;
                    if (e < low || e > high) && ((x >> 32) as i32) > r.score2 {
                        r.score2 = (x >> 32) as i32;
                        r.te2 = e;
                    }
                }
            }
        }
    }
    r
}

#[inline(always)]
fn ll_i16_k<S: V>(q: &mut LlQuery, tlen: i32, target: &[u8], gapo: i32, gape: i32, xtra: i32) -> LlRst {
    let slen = q.slen;
    let mut r = LlRst { score: 0, te: -1, qe: -1, score2: -1, te2: -1 };
    let minsc = if xtra & LL_SUBO != 0 { xtra & 0xffff } else { 0x10000 };
    let endsc = if xtra & LL_STOP != 0 { xtra & 0xffff } else { 0x10000 };
    let mut b: Vec<u64> = Vec::new();
    let mut gmax = 0i32;
    let mut te = -1i32;
    let gapoe = S::set1_16((gapo + gape) as i16);
    let gape_ = S::set1_16(gape as i16);
    let base = q.mem.as_mut_ptr();
    let mut h0o = 16 * slen * q.m;
    let mut h1o = h0o + 16 * slen;
    let eo = h1o + 16 * slen;
    let hmaxo = eo + 16 * slen;
    // SAFETY (whole function): accesses inside q.mem.
    unsafe {
        std::ptr::write_bytes(base.add(eo), 0, 16 * slen);
        std::ptr::write_bytes(base.add(h0o), 0, 16 * slen);
        std::ptr::write_bytes(base.add(hmaxo), 0, 16 * slen);
        for i in 0..tlen {
            let mut so = target[i as usize] as usize * slen * 16;
            let mut f = S::zero();
            let mut max = S::zero();
            let mut h: S = ld(base, h0o + (slen - 1) * 16);
            h = h.shl2();
            for j in 0..slen {
                h = h.adds16(ld(base, so));
                so += 16;
                let mut e: S = ld(base, eo + j * 16);
                h = h.max16(e);
                h = h.max16(f);
                max = max.max16(h);
                sv(h, base, h1o + j * 16);
                e = e.subs_u16(gape_);
                let t = h.subs_u16(gapoe);
                e = e.max16(t);
                sv(e, base, eo + j * 16);
                f = f.subs_u16(gape_);
                let t = h.subs_u16(gapoe);
                f = f.max16(t);
                h = ld(base, h0o + j * 16);
            }
            'lazy: for _k in 0..16 {
                f = f.shl2();
                for j in 0..slen {
                    let mut h: S = ld(base, h1o + j * 16);
                    h = h.max16(f);
                    sv(h, base, h1o + j * 16);
                    h = h.subs_u16(gapoe);
                    f = f.subs_u16(gape_);
                    if S::le_i16(f, h) {
                        break 'lazy;
                    }
                }
            }
            let imax = max.hmax_i16();
            if imax >= minsc {
                push_b(&mut b, imax, i);
            }
            if imax > gmax {
                gmax = imax;
                te = i;
                std::ptr::copy_nonoverlapping(base.add(h1o), base.add(hmaxo), 16 * slen);
                if gmax >= endsc {
                    break;
                }
            }
            std::mem::swap(&mut h0o, &mut h1o);
        }
        r.score = gmax;
        r.te = te;
        let mut max = -1i32;
        let qlen = slen * 8;
        r.qe = -1;
        for i in 0..qlen {
            let t = u16::from_le_bytes([*base.add(hmaxo + i * 2), *base.add(hmaxo + i * 2 + 1)]) as i32;
            let pos = (i / 8 + i % 8 * slen) as i32;
            if t > max {
                max = t;
                r.qe = pos;
            } else if t == max && pos < r.qe {
                r.qe = pos;
            }
        }
        if !b.is_empty() {
            let i = (r.score + q.max as i32 - 1) / q.max as i32;
            let (low, high) = (te - i, te + i);
            for &x in &b {
                let e = x as i32;
                if (e < low || e > high) && ((x >> 32) as i32) > r.score2 {
                    r.score2 = (x >> 32) as i32;
                    r.te2 = e;
                }
            }
        }
    }
    r
}


#[cfg(all(test, target_arch = "aarch64"))]
mod tests {
    use super::*;
    use crate::simd::{neon::Neon, Scalar};

    fn rng(s: &mut u64) -> u64 {
        crate::util::splitmix64(s)
    }

    /// extd2 timed on a corpus of real calls, one thread, best of 5 (`cargo test --release --bin minibwa
    /// extd2_corpus_bench -- --ignored --nocapture`). MB_EXTD2_CORPUS: records of qlen, tlen, w, zdrop, end_bonus,
    /// flag (i32, little-endian), m, q, e, q2, e2 (i8), mat (m * m bytes), query, target. MB_EXTD2_EXPECT=FILE: every
    /// Ez compared with FILE's (written when it does not exist), to keep a change to the kernel byte for byte.
    #[test]
    #[ignore]
    fn extd2_corpus_bench() {
        let Some(path) = std::env::var_os("MB_EXTD2_CORPUS") else { return };
        let d = std::fs::read(path).unwrap();
        struct R { a: [i32; 6], g: [i8; 5], mat: Vec<i8>, q: Vec<u8>, t: Vec<u8> }
        let mut recs = Vec::new();
        let mut o = 0;
        let i32at = |o: usize| i32::from_le_bytes(d[o..o + 4].try_into().unwrap());
        while o + 29 <= d.len() {
            let a = [i32at(o), i32at(o + 4), i32at(o + 8), i32at(o + 12), i32at(o + 16), i32at(o + 20)];
            let g = [d[o + 24] as i8, d[o + 25] as i8, d[o + 26] as i8, d[o + 27] as i8, d[o + 28] as i8];
            o += 29;
            let mm = (g[0] as usize) * (g[0] as usize);
            let mat: Vec<i8> = d[o..o + mm].iter().map(|&x| x as i8).collect();
            o += mm;
            let q = d[o..o + a[0] as usize].to_vec();
            o += a[0] as usize;
            let t = d[o..o + a[1] as usize].to_vec();
            o += a[1] as usize;
            recs.push(R { a, g, mat, q, t });
        }
        let cells: f64 = recs.iter().map(|r| r.a[0] as f64 * r.a[1] as f64).sum();
        let cig = recs.iter().filter(|r| r.a[5] & EZ_SCORE_ONLY == 0).count();
        let amax = recs.iter().filter(|r| r.a[5] & EZ_APPROX_MAX != 0).count();
        let extz = recs.iter().filter(|r| r.a[5] & EZ_EXTZ_ONLY != 0).count();
        let mut ql: Vec<i32> = recs.iter().map(|r| r.a[0]).collect();
        let mut tl: Vec<i32> = recs.iter().map(|r| r.a[1]).collect();
        let mut ws: Vec<i32> = recs.iter().map(|r| r.a[2]).collect();
        ql.sort();
        tl.sort();
        ws.sort();
        let med = |v: &Vec<i32>| (v[v.len() / 10], v[v.len() / 2], v[v.len() * 9 / 10]);
        eprintln!("{} calls, {:.3e} cells (qlen x tlen); with CIGAR {cig}, APPROX_MAX {amax}, EXTZ_ONLY {extz}; qlen p10/50/90 {:?}, tlen {:?}, w {:?}", recs.len(), cells, med(&ql), med(&tl), med(&ws));
        let mut kb = KswBuf::default();
        let mut ez = Ez::default();
        let mut out: Vec<u8> = Vec::new();
        let mut best = f64::MAX;
        for round in 0..5 {
            let t0 = std::time::Instant::now();
            for r in &recs {
                extd2(&mut kb, r.a[0], &r.q, r.a[1], &r.t, r.g[0], &r.mat, r.g[1], r.g[2], r.g[3], r.g[4], r.a[2], r.a[3], r.a[4], r.a[5], &mut ez);
                if round == 0 {
                    out.extend_from_slice(format!("{:?}\n", ez).as_bytes());
                }
            }
            best = best.min(t0.elapsed().as_secs_f64());
        }
        eprintln!("extd2: best {:.3} s, {:.0} ns/call", best, best * 1e9 / recs.len() as f64);
        if let Some(e) = std::env::var_os("MB_EXTD2_EXPECT") {
            match std::fs::read(&e) {
                Ok(want) => {
                    let (a, b): (Vec<&[u8]>, Vec<&[u8]>) = (out.split(|&c| c == b'\n').collect(), want.split(|&c| c == b'\n').collect());
                    let bad = a.iter().zip(&b).filter(|(x, y)| x != y).count() + a.len().abs_diff(b.len());
                    eprintln!("compared with {:?}: {} of {} differ", e, bad, recs.len());
                    assert_eq!(bad, 0);
                }
                Err(_) => {
                    std::fs::write(&e, &out).unwrap();
                    eprintln!("wrote {:?}", e);
                }
            }
        }
    }

    /// The scalar lanes (the x86-64 fallback, and SSE's semantics) give NEON's results on random alignments.
    #[test]
    fn scalar_matches_neon() {
        let mut s = 7u64;
        let mut mat = [0i8; 25];
        gen_nt4_mat(&mut mat, 2, 8, 0, 1, 0);
        for it in 0..3000 {
            let ql = 1 + (rng(&mut s) % 300) as usize;
            let tl = 1 + (rng(&mut s) % 300) as usize;
            let q: Vec<u8> = (0..ql).map(|_| if rng(&mut s) % 50 == 0 { 4 } else { (rng(&mut s) % 4) as u8 }).collect();
            let mut t: Vec<u8> = q.iter().map(|&c| if rng(&mut s) % 10 == 0 { (rng(&mut s) % 5) as u8 } else { c }).collect();
            t.resize(tl, 1);
            let flags = [0, EZ_RIGHT, EZ_EXTZ_ONLY | EZ_RIGHT | EZ_REV_CIGAR, EZ_APPROX_MAX, EZ_EXTZ_ONLY, EZ_SCORE_ONLY];
            let flag = flags[it % flags.len()];
            let w = [-1, 10, 50, 151][it % 4];
            let (mut b1, mut b2) = (KswBuf::default(), KswBuf::default());
            let (mut e1, mut e2) = (Ez::default(), Ez::default());
            extz2_k::<Neon>(&mut b1, ql as i32, &q, tl as i32, &t, 5, &mat, 12, 2, w, 160, 10, flag, &mut e1);
            extz2_k::<Scalar>(&mut b2, ql as i32, &q, tl as i32, &t, 5, &mat, 12, 2, w, 160, 10, flag, &mut e2);
            assert_eq!(format!("{:?}", e1), format!("{:?}", e2), "extz2 it {it}");
            extd2_k::<Neon>(&mut b1, ql as i32, &q, tl as i32, &t, 5, &mat, 12, 2, 23, 1, w, 160, 10, flag, &mut e1);
            extd2_k::<Scalar>(&mut b2, ql as i32, &q, tl as i32, &t, 5, &mat, 12, 2, 23, 1, w, 160, 10, flag, &mut e2);
            assert_eq!(format!("{:?}", e1), format!("{:?}", e2), "extd2 it {it}");
            for sz in [1, 2] {
                let mut q1 = ll_qinit(sz, ql as i32, &q, 5, &mat);
                let mut q2 = ll_qinit(sz, ql as i32, &q, 5, &mat);
                let (r1, r2) = if sz == 1 {
                    (ll_u8_k::<Neon>(&mut q1, tl as i32, &t, 6, 1, LL_SUBO | 19), ll_u8_k::<Scalar>(&mut q2, tl as i32, &t, 6, 1, LL_SUBO | 19))
                } else {
                    (ll_i16_k::<Neon>(&mut q1, tl as i32, &t, 6, 1, 0), ll_i16_k::<Scalar>(&mut q2, tl as i32, &t, 6, 1, 0))
                };
                assert_eq!(format!("{:?}", r1), format!("{:?}", r2), "ll it {it}");
            }
        }
    }
}
