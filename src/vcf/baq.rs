//! BAQ and mapping-quality capping as bcftools mpileup uses them: htslib 1.25 probaln.c (probaln_glocal, the
//! compiled non-PROBALN_ORIG path) and realn.c (sam_prob_realn, sam_cap_mapq).
//!
//! Bit-exact with the C build: the same operations in the same order, f32 where C has float, and a fused
//! multiply-add exactly where Apple clang -O2 fused one (found in the disassembly of probaln.o and realn.o):
//! the backward pass, the last-row sum, the likelihood sum, the MAP quality and sam_cap_mapq's `q - 4.343*log(t)`.

use crate::bam::Record;

pub(crate) const EI: f64 = 0.25;
pub(crate) const EM: f64 = 0.33333333333;

/// C's `(int)` of a double as the oracle's CPU does it. x86 (cvttsd2si) gives INT_MIN for NaN and for anything whose
/// integer part does not fit; arm64 (fcvtzs) saturates and gives 0 for NaN, as Rust's `as` does. It matters where C
/// converts an infinity: BAQ's `(int)(-4.343 * log(1 - max) + .499)` when max is exactly 1, which happens after the
/// overlapping-mate tweak has set a base's quality to 200 (q 99 on arm64, 0 on x86).
#[inline(always)]
pub fn c_int(x: f64) -> i32 {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if x > -2147483649.0 && x < 2147483648.0 { x as i32 } else { i32::MIN }
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        x as i32
    }
}

/// `a*b + c` as the oracle's C compiler evaluates a contractible expression: one fused multiply-add where Apple
/// clang on arm64 (-ffp-contract=on) emits fmadd (the sites are read off the oracle objects' disassembly), and a
/// rounded multiply then add elsewhere (x86-64 builds have no FMA instruction at the baseline ISA).
#[inline(always)]
pub fn fmac(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(all(target_arch = "aarch64", target_vendor = "apple"))]
    {
        a.mul_add(b, c)
    }
    #[cfg(not(all(target_arch = "aarch64", target_vendor = "apple")))]
    {
        a * b + c
    }
}

/// `pow(10, x)` as the oracle calls it: clang on Apple platforms turns it into `__exp10(x)`; gcc keeps `pow`.
pub fn exp10(x: f64) -> f64 {
    #[cfg(target_vendor = "apple")]
    {
        unsafe extern "C" {
            fn __exp10(x: f64) -> f64;
        }
        // SAFETY: a libm function.
        unsafe { __exp10(x) }
    }
    #[cfg(not(target_vendor = "apple"))]
    {
        // the base hidden from the optimizer, which would otherwise rewrite pow(10, x) itself
        std::hint::black_box(10f64).powf(x)
    }
}

pub const BAQ_APPLY: i32 = 1;
pub const BAQ_EXTEND: i32 = 2;
pub const BAQ_REDO: i32 = 4;

/// probaln_par_t (d and e are float).
#[derive(Clone, Copy)]
pub struct ProbalnPar {
    pub d: f32,
    pub e: f32,
    pub bw: i32,
}

pub(crate) fn qual2prob() -> &'static [f32; 256] {
    use std::sync::OnceLock;
    static T: OnceLock<[f32; 256]> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = [0f32; 256];
        for (i, v) in t.iter_mut().enumerate() {
            *v = exp10(-(i as f64) / 10.) as f32; // g_qual2prob[i] = pow(10, -i/10.) into a float
        }
        t
    })
}

#[inline(always)]
pub(crate) fn set_u(b: i32, i: i32, k: i32) -> usize {
    let x = if i - b > 0 { i - b } else { 0 };
    ((k - x + 1) * 3) as usize
}

#[inline(always)]
pub(crate) fn cond(r: u8, qb: u8) -> usize {
    ((r > 3 || qb > 3) as usize) * 2 + (r == qb) as usize
}

/// What probaln_glocal derives from its arguments: the band, the row size and the transition probabilities
/// (d and e are float in probaln_par_t, so `1 - c->d - c->d` and `c->d / l_ref` are float operations in C).
#[derive(Clone, Copy)]
pub(crate) struct Shape {
    pub bw: i32,
    pub i_dim: usize,
    pub m: [f64; 9],
    pub s_m: f64,
    pub s_i: f64,
    pub b_m: f64,
    pub b_i: f64,
}

pub(crate) fn shape(l_ref: i32, lq: i32, c: &ProbalnPar) -> Shape {
    let mut bw = if l_ref > lq { l_ref } else { lq };
    if bw > c.bw {
        bw = c.bw;
    }
    if bw < (l_ref - lq).abs() {
        bw = (l_ref - lq).abs();
    }
    let bw2 = bw * 2 + 1;
    let i_dim = if bw2 < l_ref { (bw2 * 3 + 6) as usize } else { (l_ref * 3 + 6) as usize };
    let s_m = 1. / (2 * lq + 2) as f64;
    let s_i = s_m;
    let (d, e) = (c.d, c.e);
    let m = [
        ((1f32 - d - d) as f64) * (1. - s_m),
        (d as f64) * (1. - s_m),
        (d as f64) * (1. - s_m),
        ((1f32 - e) as f64) * (1. - s_i),
        (e as f64) * (1. - s_i),
        0.,
        (1f32 - e) as f64,
        0.,
        e as f64,
    ];
    let b_m = ((1f32 - d) / l_ref as f32) as f64;
    let b_i = (d / l_ref as f32) as f64;
    Shape { bw, i_dim, m, s_m, s_i, b_m, b_i }
}

/// probaln_glocal: the phred-scaled likelihood; with `out` (state, q) also the backward pass and MAP.
/// Returns i32::MIN on invalid input.
pub fn probaln_glocal(
    rf: &[u8],
    query: &[u8],
    iqual: &[u8],
    c: &ProbalnPar,
    out: Option<(&mut [i32], &mut [u8])>,
) -> i32 {
    let l_ref = rf.len() as i32;
    let lq = query.len() as i32;
    if lq >= i32::MAX - 2 {
        return i32::MIN;
    }
    if l_ref == 0 || lq == 0 {
        return 0;
    }
    SCRATCH.with(|sc| {
        let sc = &mut *sc.borrow_mut();
        let r = glocal(rf, query, iqual, c, out, sc);
        // a long read's matrices are not kept (C frees them too)
        if sc.f.len() + sc.b.len() > KEEP_CELLS {
            *sc = Scratch::default();
        }
        r
    })
}

/// The most matrix cells kept between calls (32 MB).
const KEEP_CELLS: usize = 1 << 22;

/// probaln_glocal's matrices, kept between calls: C callocs them per read, and an allocation of that size is a
/// fresh mapping each time (page faults and madvise, about a sixth of mpileup's time with BAQ). A row's band is
/// written before it is read; each row is zeroed outside its band before it is computed (and the band's first cell
/// where C reads it before writing it), so every cell read holds what it holds after calloc.
#[derive(Default)]
struct Scratch {
    qual: Vec<f64>,
    f: Vec<f64>,
    b: Vec<f64>,
    s: Vec<f64>,
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Scratch> = std::cell::RefCell::new(Scratch::default());
}

/// `v` with `n` cells, reusing its allocation; the cells hold whatever the last call left (in tests, POISON).
fn sized(v: &mut Vec<f64>, n: usize) -> &mut [f64] {
    #[cfg(test)]
    {
        v.clear();
        v.resize(n, POISON.get());
    }
    if v.len() < n {
        v.resize(n, 0.);
    }
    &mut v[..n]
}

#[cfg(test)]
thread_local! {
    static POISON: std::cell::Cell<f64> = const { std::cell::Cell::new(0.) };
}

/// Zeroes a row outside the cells lo..hi (its band).
#[inline]
fn clear_outside(row: &mut [f64], lo: usize, hi: usize) {
    row[..lo].fill(0.);
    row[hi..].fill(0.);
}

fn glocal(
    rf: &[u8],
    query: &[u8],
    iqual: &[u8],
    c: &ProbalnPar,
    out: Option<(&mut [i32], &mut [u8])>,
    sc: &mut Scratch,
) -> i32 {
    let l_ref = rf.len() as i32;
    let lq = query.len() as i32;
    let Shape { bw, i_dim, m, s_m, s_i, b_m, b_i, .. } = shape(l_ref, lq, c);
    let t = qual2prob();
    sc.qual.clear();
    sc.qual.extend(iqual.iter().map(|&x| t[x as usize] as f64));
    let qual = &sc.qual[..];
    let f = sized(&mut sc.f, (lq as usize + 1) * i_dim);
    let s = sized(&mut sc.s, lq as usize + 2);
    // forward (rows 0 and 1 zeroed whole: row 1 leaves its cells' third state unset)
    f[..2 * i_dim].fill(0.);
    f[set_u(bw, 0, 0)] = 1.;
    s[0] = 1.;
    {
        let end = if l_ref < bw + 1 { l_ref } else { bw + 1 };
        let mut sum = 0.;
        for k in 1..=end {
            let (rr, qb) = (rf[(k - 1) as usize], query[0]);
            let e = if rr > 3 || qb > 3 {
                1.
            } else if rr == qb {
                1. - qual[0]
            } else {
                qual[0] * EM
            };
            let u = i_dim + set_u(bw, 1, k);
            f[u] = e * b_m;
            f[u + 1] = EI * b_i;
            sum += f[u] + f[u + 1];
        }
        s[1] = sum;
    }
    for i in 2..=lq {
        let beg = if i - bw > 1 { i - bw } else { 1 };
        let end = if i + bw < l_ref { i + bw } else { l_ref };
        let qli = qual[(i - 1) as usize];
        let qyi = query[(i - 1) as usize];
        let ee = [qli * EM, 1. - qli, 1., 1.];
        let mm = 1. / s[(i - 1) as usize];
        let xm = [mm * m[0], mm * m[3], mm * m[6], EI * mm * m[1], EI * mm * m[4]];
        // rows i-1 and i apart, and the band's cells sliced out, so that the loop runs without bounds checks
        let n = (end - beg + 1) as usize;
        let (prev, cur) = f.split_at_mut(i as usize * i_dim);
        let ys = &prev[(i - 1) as usize * i_dim + set_u(bw, i - 1, beg - 1)..][..3 * n + 2];
        let lo = set_u(bw, i, beg);
        clear_outside(&mut cur[..i_dim], lo, lo + 3 * n);
        let xs = &mut cur[lo..][..3 * n];
        // read before the loop writes them
        xs[0] = 0.;
        xs[2] = 0.;
        let rs = &rf[(beg - 1) as usize..][..n];
        let mut l_x0 = m[2] * xs[0];
        let mut l_x2 = m[8] * xs[2];
        let mut sum = 0.;
        for ((x, y), &r) in xs.chunks_exact_mut(3).zip(ys.windows(5).step_by(3)).zip(rs) {
            let cd = cond(r, qyi);
            let z0 = xm[0] * y[0];
            let z1 = xm[1] * y[1];
            let z2 = xm[2] * y[2];
            let z3 = xm[3] * y[3];
            let z4 = xm[4] * y[4];
            x[0] = ee[cd] * (z0 + z1 + z2);
            x[1] = z3 + z4;
            x[2] = l_x0 + l_x2;
            sum += x[0] + x[1] + x[2];
            l_x0 = m[2] * x[0];
            l_x2 = m[8] * x[2];
        }
        s[i as usize] = sum;
    }
    {
        let mm = 1. / s[lq as usize];
        let mut sum = 0.;
        let row = lq as usize * i_dim;
        for k in 1..=l_ref {
            let u = set_u(bw, lq, k);
            if u < 3 || u >= i_dim {
                continue;
            }
            let a = mm * f[row + u];
            let cc = mm * f[row + u + 1];
            sum += fmac(a, s_m, cc * s_i);
        }
        s[lq as usize + 1] = sum;
    }
    // likelihood
    let pr = {
        let mut p = 1f64;
        let mut pr1 = 0f64;
        for i in 0..=(lq as usize + 1) {
            p *= s[i];
            if p < 1e-100 {
                pr1 = fmac(p.ln(), -4.343, pr1);
                p = 1.;
            }
        }
        pr1 = fmac((p * l_ref as f64 * lq as f64).ln(), -4.343, pr1);
        // When a forward row is exactly 0 (15 or more quality-0 bases, as the overlapping-mate tweak leaves them, in a
        // homopolymer), 1/s is inf and Pr1 NaN. C's (int) of it is INT_MIN on x86, which sam_prob_realn takes for a
        // failure (no BAQ for that read), and 0 on arm64 (BAQ applied from NaN: the read's qualities become 0).
        // htslib PR #2222 makes it INT_MIN everywhere.
        c_int(pr1 + 0.499)
    };
    let Some((state, q)) = out else {
        return pr;
    };
    // backward
    let b = sized(&mut sc.b, (lq as usize + 1) * i_dim);
    {
        let row = lq as usize * i_dim;
        b[row..].fill(0.);
        for k in 1..=l_ref {
            let u = set_u(bw, lq, k);
            if u < 3 || u >= i_dim {
                continue;
            }
            b[row + u] = s_m / s[lq as usize] / s[lq as usize + 1];
            b[row + u + 1] = s_i / s[lq as usize] / s[lq as usize + 1];
        }
    }
    let (e1, e4) = (EI * m[1], EI * m[4]);
    for i in (1..lq).rev() {
        let beg = if i - bw > 1 { i - bw } else { 1 };
        let end = if i + bw < l_ref { i + bw } else { l_ref };
        let y = if i > 1 { 1. } else { 0. };
        let qli1 = qual[i as usize];
        let qyi1 = query[i as usize];
        let ee = [qli1 * EM, 1. - qli1, 1., 1.];
        let x_hi = i as usize * i_dim + set_u(bw, i, end);
        let y_hi = (i + 1) as usize * i_dim + set_u(bw, i + 1, end);
        let n_k = (end - beg + 1) as usize;
        // every index the loop touches, checked once for the row (C's pointer walk, without a check per cell): the
        // cells x_hi-3j..+2 and y_hi-3j+1 for j < n_k, y_hi+3 when end < l_ref (k >= l_ref reads no reference cell)
        assert!(
            n_k >= 1
                && x_hi >= 3 * (n_k - 1)
                && y_hi >= 3 * (n_k - 1)
                && x_hi + 5 < b.len()
                && y_hi + 1 < b.len()
                && (end >= l_ref || y_hi + 3 < b.len())
                && (beg as usize) <= rf.len()
        );
        let lo = set_u(bw, i, beg);
        clear_outside(&mut b[i as usize * i_dim..][..i_dim], lo, lo + 3 * n_k);
        let mut xi_5 = b[x_hi + 5];
        let n = 1. / s[i as usize];
        let (mut x, mut yy) = (x_hi, y_hi);
        let mut k = end;
        while k >= beg {
            // SAFETY: x, yy and k stay within the ranges asserted above.
            unsafe {
                let e = if k >= l_ref {
                    0.
                } else {
                    ee[cond(*rf.get_unchecked(k as usize), qyi1)] * *b.get_unchecked(yy + 3)
                };
                let b1 = *b.get_unchecked(yy + 1);
                let v1 = fmac(e, m[3], e4 * b1);
                let v0 = fmac(m[2], xi_5, fmac(e, m[0], e1 * b1));
                let v2 = fmac(e, m[6], m[8] * xi_5) * y;
                xi_5 = v2;
                *b.get_unchecked_mut(x + 1) = n * v1;
                *b.get_unchecked_mut(x) = n * v0;
                *b.get_unchecked_mut(x + 2) = n * v2;
            }
            k -= 1;
            if k >= beg {
                x -= 3;
                yy -= 3;
            }
        }
    }
    // MAP
    for i in 1..=lq {
        let beg = if i - bw > 1 { i - bw } else { 1 };
        let end = if i + bw < l_ref { i + bw } else { l_ref };
        let mm = 1. / s[i as usize];
        let lo = i as usize * i_dim + set_u(bw, i, beg);
        let n_k = (end - beg + 1) as usize;
        let (fs, bs) = (&f[lo..][..3 * n_k], &b[lo..][..3 * n_k]);
        let (mut sum, mut max, mut max_k) = (0., 0., -1i32);
        for ((fc, bc), k) in fs.chunks_exact(3).zip(bs.chunks_exact(3)).zip(beg..=end) {
            let z1 = mm * fc[0] * bc[0];
            let z2 = mm * fc[1] * bc[1];
            let which = z2 > z1;
            let zm = if which { z2 } else { z1 };
            if zm > max {
                max = zm;
                max_k = ((k - 1) << 2) | which as i32;
            }
            sum += z1 + z2;
        }
        max /= sum;
        state[(i - 1) as usize] = max_k;
        let k = c_int(fmac((1. - max).ln(), -4.343, 0.499));
        q[(i - 1) as usize] = if k > 100 { 99 } else { k as u8 };
    }
    pr
}

#[inline]
pub fn seqi(b: &Record, i: usize) -> u8 {
    // past SEQ (a read with SEQ "*" or a CIGAR longer than SEQ) C reads on into the record: the bytes there,
    // or 0 beyond its end
    let d = b.data.get(b.seq_off() + (i >> 1)).copied().unwrap_or(0);
    if i & 1 == 0 { d >> 4 } else { d & 0xf }
}

/// `bam_get_qual(b)[i]`, read as C does past QUAL (0 beyond the record).
#[inline]
pub fn qat(b: &Record, i: usize) -> u8 {
    b.data.get(b.qual_off() + i).copied().unwrap_or(0)
}

pub const SEQ_NT16_INT: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];
pub const SEQ_NT16_TABLE: [u8; 256] = {
    let mut t = [15u8; 256];
    let rows: [&[u8; 16]; 6] = [
        b"\x01\x02\x04\x08\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x00\x0f\x0f",
        b"\x0f\x01\x0e\x02\x0d\x0f\x0f\x04\x0b\x0f\x0f\x0c\x0f\x03\x0f\x0f",
        b"\x0f\x0f\x05\x06\x08\x08\x07\x09\x0f\x0a\x0f\x0f\x0f\x0f\x0f\x0f",
        b"\x0f\x01\x0e\x02\x0d\x0f\x0f\x04\x0b\x0f\x0f\x0c\x0f\x03\x0f\x0f",
        b"\x0f\x0f\x05\x06\x08\x08\x07\x09\x0f\x0a\x0f\x0f\x0f\x0f\x0f\x0f",
        b"\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f\x0f",
    ];
    let mut r = 0;
    while r < 5 {
        let mut j = 0;
        while j < 16 {
            t[48 + r * 16 + j] = rows[r][j];
            j += 1;
        }
        r += 1;
    }
    t
};

/// The reference base at x as htslib reads `ref[x]` (a NUL past the end).
#[inline]
fn ref_at(rf: &[u8], x: i64) -> u8 {
    if x >= 0 && (x as usize) < rf.len() { rf[x as usize] } else { 0 }
}

/// sam_cap_mapq: the capped mapping quality, or -1 to skip the read.
pub fn sam_cap_mapq(b: &Record, rf: &[u8], ref_len: i64, mut thres: i32) -> i32 {
    let qo = b.qual_off();
    let _ = qo;
    let qual = |z: usize| qat(b, z);
    if thres < 0 {
        thres = 40;
    }
    let (mut mm, mut q, mut len, mut clip_l, mut clip_q) = (0i32, 0i32, 0i32, 0i32, 0i32);
    let mut y = 0usize;
    let mut x = b.pos;
    for i in 0..b.n_cigar as usize {
        let c = b.cigar(i);
        let (l, op) = ((c >> 4) as usize, c & 0xf);
        if op == 0 || op == 7 || op == 8 {
            let mut j = 0;
            while j < l {
                let z = y + j;
                let xr = x + j as i64;
                if xr >= ref_len || ref_at(rf, xr) == 0 {
                    break;
                }
                let c1 = seqi(b, z);
                let c2 = SEQ_NT16_TABLE[ref_at(rf, xr) as usize];
                if c2 != 15 && c1 != 15 && qual(z) >= 13 {
                    len += 1;
                    if c1 != 0 && c1 != c2 && qual(z) >= 13 {
                        mm += 1;
                        q += if qual(z) > 33 { 33 } else { qual(z) as i32 };
                    }
                }
                j += 1;
            }
            if j < l {
                break;
            }
            x += l as i64;
            y += l;
            len += l as i32;
        } else if op == 2 {
            let mut j = 0;
            while j < l {
                let xr = x + j as i64;
                if xr >= ref_len || ref_at(rf, xr) == 0 {
                    break;
                }
                j += 1;
            }
            if j < l {
                break;
            }
            x += l as i64;
        } else if op == 4 {
            for j in 0..l {
                clip_q += qual(y + j) as i32;
            }
            clip_l += l as i32;
            y += l;
        } else if op == 5 {
            clip_q += 13 * l as i32;
            clip_l += l as i32;
        } else if op == 1 {
            y += l;
        } else if op == 3 {
            x += l as i64;
        }
    }
    let _ = clip_l;
    let mut t = 1f64;
    for i in 0..mm {
        t *= len as f64 / (i + 1) as f64;
    }
    // t = q - 4.343 * log(t) + clip_q / 5.;  (q - 4.343*log(t) fused)
    t = fmac(t.ln(), -4.343, q as f64) + clip_q as f64 / 5.;
    if t > thres as f64 {
        return -1;
    }
    if t < 0. {
        t = 0.;
    }
    t = ((thres as f64 - t) / thres as f64).sqrt() * thres as f64;
    c_int(t + 0.499)
}

/// realn_check_tag: a Z tag whose string is exactly l_qseq long.
fn check_tag(b: &Record, t: usize) -> bool {
    if b.data[t] != b'Z' {
        return false;
    }
    let v = &b.data[t + 1..];
    let n = v.iter().position(|&c| c == 0).unwrap_or(v.len());
    n == b.l_qseq as usize
}

/// The HMM's inputs for one read and what sam_prob_realn needs to finish once it has run.
pub struct RealnJob {
    pub tref: Vec<u8>,
    pub tseq: Vec<u8>,
    pub qual: Vec<u8>,
    pub conf: ProbalnPar,
    xb: i64,
    apply_baq: bool,
    extend_baq: bool,
}

impl RealnJob {
    /// A job with the HMM inputs only (tests).
    #[cfg(test)]
    pub fn for_hmm(tref: Vec<u8>, tseq: Vec<u8>, qual: Vec<u8>, conf: ProbalnPar) -> RealnJob {
        RealnJob { tref, tseq, qual, conf, xb: 0, apply_baq: true, extend_baq: true }
    }

    /// Reads of one key run through the same HMM shape (the SIMD kernels take several of them at once).
    pub fn shape_key(&self) -> (usize, usize, i32, u32, u32) {
        (self.tref.len(), self.tseq.len(), self.conf.bw, self.conf.d.to_bits(), self.conf.e.to_bits())
    }
}

pub enum Realn {
    /// sam_prob_realn's return value, nothing left to compute
    Done(i32),
    Job(RealnJob),
}

/// sam_prob_realn. Returns 0 when BAQ was applied (or converted), negative otherwise, as htslib.
pub fn sam_prob_realn(b: &mut Record, rf: &[u8], ref_len: i64, flag: i32) -> i32 {
    match realn_prepare(b, rf, ref_len, flag) {
        Realn::Done(r) => r,
        Realn::Job(job) => {
            let lq = job.tseq.len();
            let mut state = vec![0i32; lq];
            let mut q = vec![0u8; lq];
            if probaln_glocal(&job.tref, &job.tseq, &job.qual, &job.conf, Some((&mut state, &mut q))) == i32::MIN {
                return -4;
            }
            realn_finish(b, &job, &state, &q)
        }
    }
}

/// sam_prob_realn up to the HMM: the tag checks and conversions (in place), or the HMM's inputs.
pub fn realn_prepare(b: &mut Record, rf: &[u8], ref_len: i64, flag: i32) -> Realn {
    let apply_baq = flag & BAQ_APPLY != 0;
    let extend_baq = flag & BAQ_EXTEND != 0;
    let redo_baq = flag & BAQ_REDO != 0;
    let system = flag & (0xff << 3);
    let mut conf = ProbalnPar { d: 0.001, e: 0.1, bw: 10 };
    if b.l_qseq > 1000 || system > (1 << 3) {
        conf.d = 1e-7;
        conf.e = 1e-1;
    }
    let lq = b.l_qseq as usize;
    let qo = b.qual_off();
    if b.flag & crate::bam::BAM_FUNMAP != 0 || lq == 0 || b.data[qo] == 0xff {
        return Realn::Done(-1);
    }
    let mut fix_bq = false;
    let mut bq = b.aux_find(*b"BQ");
    if let Some(t) = bq {
        if !redo_baq && !check_tag(b, t) {
            eprintln!("[W::realn_check_tag] Read {} BQ tag is wrong length", String::from_utf8_lossy(b.qname()));
            fix_bq = true;
        }
    }
    let mut zq = b.aux_find(*b"ZQ");
    if let Some(t) = zq {
        if !check_tag(b, t) {
            eprintln!("[E::realn_check_tag] Read {} ZQ tag is wrong length", String::from_utf8_lossy(b.qname()));
            return Realn::Done(-4);
        }
    }
    if let (Some(t), true) = (bq, redo_baq) {
        b.aux_del(t);
        bq = None;
        zq = b.aux_find(*b"ZQ");
    }
    if let (Some(_), Some(t)) = (bq, zq) {
        b.aux_del(t);
        zq = None;
        bq = b.aux_find(*b"BQ");
    }
    if zq.is_none() && fix_bq {
        if let Some(t) = bq {
            b.aux_del(t);
        }
        bq = None;
    }
    if bq.is_some() || zq.is_some() {
        if (apply_baq && zq.is_some()) || (!apply_baq && bq.is_some()) {
            return Realn::Done(-3);
        }
        if let (Some(t), true) = (bq, apply_baq) {
            for i in 0..lq {
                let q = b.data[qo + i];
                let v = b.data[t + 1 + i];
                b.data[qo + i] = if (q as i32) + 64 < v as i32 { 0 } else { (q as i32 - (v as i32 - 64)) as u8 };
            }
            b.data[t - 2] = b'Z';
        } else if let (Some(t), false) = (zq, apply_baq) {
            for i in 0..lq {
                let v = b.data[t + 1 + i] as i32;
                b.data[qo + i] = (b.data[qo + i] as i32 + (v - 64)) as u8;
            }
            b.data[t - 2] = b'B';
        }
        return Realn::Done(0);
    }
    // find the start and end of the alignment
    let (mut x, mut y) = (b.pos, 0i64);
    let (mut yb, mut ye, mut xb, mut xe) = (-1i64, -1i64, -1i64, -1i64);
    for k in 0..b.n_cigar as usize {
        let c = b.cigar(k);
        let (op, l) = (c & 0xf, (c >> 4) as i64);
        if op == 0 || op == 7 || op == 8 {
            if yb < 0 {
                yb = y;
            }
            if xb < 0 {
                xb = x;
            }
            ye = y + l;
            xe = x + l;
            x += l;
            y += l;
        } else if op == 4 || op == 1 {
            y += l;
        } else if op == 2 {
            x += l;
        } else if op == 3 {
            return Realn::Done(-1);
        }
    }
    if xb == -1 {
        return Realn::Done(-1);
    }
    let mut bw = 7i64;
    if ((xe - xb) - (ye - yb)).abs() > bw {
        bw = ((xe - xb) - (ye - yb)).abs() + 3;
    }
    conf.bw = bw as i32;
    let l_qseq = lq as i64;
    xb -= yb + bw / 2;
    if xb < 0 {
        xb = 0;
    }
    xe += l_qseq - ye + bw / 2;
    if xe - xb - l_qseq > bw {
        xb += (xe - xb - l_qseq - bw) / 2;
        xe -= (xe - xb - l_qseq - bw) / 2;
    }
    let tseq: Vec<u8> = (0..lq).map(|i| SEQ_NT16_INT[seqi(b, i) as usize]).collect();
    let mut tref = Vec::with_capacity((xe - xb).max(0) as usize);
    let mut i = xb;
    while i < xe {
        if i >= ref_len || ref_at(rf, i) == 0 {
            break; // C: xe = i (the window ends at the reference's end)
        }
        tref.push(SEQ_NT16_INT[SEQ_NT16_TABLE[ref_at(rf, i) as usize] as usize]);
        i += 1;
    }
    let qual: Vec<u8> = b.data[qo..qo + lq].to_vec();
    Realn::Job(RealnJob { tref, tseq, qual, conf, xb, apply_baq, extend_baq })
}

/// sam_prob_realn after the HMM: BAQ from its state and q, applied to the qualities with a ZQ tag (BQ unapplied).
pub fn realn_finish(b: &mut Record, job: &RealnJob, state: &[i32], q: &[u8]) -> i32 {
    let (qual, xb, extend_baq, apply_baq) = (&job.qual, job.xb, job.extend_baq, job.apply_baq);
    let lq = qual.len();
    let l_qseq = lq as i64;
    let qo = b.qual_off();
    let mut bq: Vec<u8> = qual.clone();
    if !extend_baq {
        let (mut x, mut y) = (b.pos, 0i64);
        for k in 0..b.n_cigar as usize {
            let c = b.cigar(k);
            let (op, mut l) = (c & 0xf, (c >> 4) as i64);
            if l == 0 {
                continue;
            }
            if op == 0 || op == 7 || op == 8 {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }
                for i in y..y + l {
                    let iu = i as usize;
                    if (state[iu] & 3) != 0 || (state[iu] >> 2) as i64 != x - xb + (i - y) {
                        bq[iu] = 0;
                    } else {
                        bq[iu] = if bq[iu] < q[iu] { bq[iu] } else { q[iu] };
                    }
                }
                x += l;
                y += l;
            } else if op == 4 || op == 1 {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }
                y += l;
            } else if op == 2 {
                x += l;
            }
        }
        for i in 0..lq {
            bq[i] = qual[i].wrapping_sub(bq[i]).wrapping_add(64);
        }
    } else {
        let mut left = vec![0u8; lq.max(1)];
        let mut rght = vec![0u8; lq.max(1)];
        let (mut x, mut y) = (b.pos, 0i64);
        let mut len = 0i64;
        let nc = b.n_cigar as usize;
        for k in 0..nc {
            let c = b.cigar(k);
            let (op, mut l) = (c & 0xf, (c >> 4) as i64);
            if op == 0 || op == 7 || op == 8 {
                if k + 1 < nc {
                    let nop = b.cigar(k + 1) & 0xf;
                    if nop == 0 || nop == 7 || nop == 8 {
                        len += l;
                        continue;
                    }
                }
                l += len;
                len = 0;
            }
            if l == 0 {
                continue;
            }
            if op == 0 || op == 7 || op == 8 {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }
                for i in y..y + l {
                    let iu = i as usize;
                    bq[iu] =
                        if (state[iu] & 3) != 0 || (state[iu] >> 2) as i64 != x - xb + (i - y) { 0 } else { q[iu] };
                }
                let (yu, lu) = (y as usize, l as usize);
                if lu > 0 {
                    left[yu] = bq[yu];
                    for i in yu + 1..yu + lu {
                        left[i] = if bq[i] > left[i - 1] { bq[i] } else { left[i - 1] };
                    }
                    rght[yu + lu - 1] = bq[yu + lu - 1];
                    let mut i = yu as i64 + lu as i64 - 2;
                    while i >= yu as i64 {
                        let iu = i as usize;
                        rght[iu] = if bq[iu] > rght[iu + 1] { bq[iu] } else { rght[iu + 1] };
                        i -= 1;
                    }
                    for i in yu..yu + lu {
                        bq[i] = if left[i] < rght[i] { left[i] } else { rght[i] };
                    }
                }
                x += l;
                y += l;
            } else if op == 4 || op == 1 {
                if l > l_qseq - y {
                    l = l_qseq - y;
                }
                y += l;
            } else if op == 2 {
                x += l;
            }
        }
        for i in 0..lq {
            bq[i] = 64u8.wrapping_add(if qual[i] <= bq[i] { 0 } else { qual[i] - bq[i] });
        }
    }
    let mut val = bq.clone();
    val.push(0);
    if apply_baq {
        for i in 0..lq {
            b.data[qo + i] = b.data[qo + i].wrapping_sub(bq[i].wrapping_sub(64));
        }
        b.aux_append(*b"ZQ", b'Z', &val);
    } else {
        b.aux_append(*b"BQ", b'Z', &val);
    }
    0
}

#[cfg(test)]
mod scratch_tests {
    use super::*;

    /// The matrices are not zeroed whole between calls: the results must not depend on what they held before.
    #[test]
    fn stale_cells_unread() {
        let mut seed = 0x2545f4914f6cdd1du64;
        let mut rnd = |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        for _ in 0..3000 {
            let lq = 1 + rnd(160) as usize;
            let l_ref = (lq as i64 + rnd(60) as i64 - 30).max(1) as usize;
            let rf: Vec<u8> = (0..l_ref).map(|_| rnd(5) as u8).collect();
            let query: Vec<u8> = (0..lq).map(|_| rnd(5) as u8).collect();
            let qual: Vec<u8> = (0..lq).map(|_| rnd(45) as u8).collect();
            let c = ProbalnPar { d: if rnd(4) == 0 { 1e-7 } else { 0.001 }, e: 0.1, bw: [3, 10, 50][rnd(3) as usize] };
            let run = |p: f64| {
                POISON.set(p);
                let (mut st, mut q) = (vec![0i32; lq], vec![0u8; lq]);
                let pr = probaln_glocal(&rf, &query, &qual, &c, Some((&mut st, &mut q)));
                let pr0 = probaln_glocal(&rf, &query, &qual, &c, None);
                (pr, pr0, st, q)
            };
            let want = run(0.);
            assert!(run(f64::NAN) == want && run(1e300) == want, "l_ref {l_ref} lq {lq} bw {}", c.bw);
        }
        POISON.set(0.);
    }
}
