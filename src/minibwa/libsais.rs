//! libsais (Ilya Grebnov, Apache-2.0; the copy minibwa r429 bundles): suffix array construction for an 8-bit text,
//! single-threaded, generic over the 32- and 64-bit index (libsais.c and libsais64.c). Ported are the 8-bit top
//! level and, of the 32-bit-symbol recursion, the "6k" and "1k" variants; where libsais would pick its 4k or 2k
//! variant this falls back to 1k (the same suffix array, a little slower). Functions keep libsais' names.
//!
//! Copyright (c) 2021-2025 Ilya Grebnov <ilya.grebnov@gmail.com>
//! Licensed under the Apache License, Version 2.0 (see THIRD_PARTY_NOTICES.md).

#![allow(clippy::too_many_arguments, non_snake_case, unused_assignments)]

use crate::util::prefetch;

pub trait SInt: Copy + PartialEq + Send + Sync + 'static {
    const MAX: isize;
    const MIN: isize;
    const LOCAL_BUFFER_SIZE: isize;
    fn w(x: isize) -> Self;
    fn r(self) -> isize;
    /// the value as unsigned, shifted right by one ((sa_uint_t)x >> 1)
    fn uh(self) -> isize;
}

impl SInt for i32 {
    const MAX: isize = i32::MAX as isize;
    const MIN: isize = i32::MIN as isize;
    const LOCAL_BUFFER_SIZE: isize = 2000;
    #[inline(always)]
    fn w(x: isize) -> i32 {
        x as i32
    }
    #[inline(always)]
    fn r(self) -> isize {
        self as isize
    }
    #[inline(always)]
    fn uh(self) -> isize {
        ((self as u32) >> 1) as isize
    }
}

impl SInt for i64 {
    const MAX: isize = i64::MAX as isize;
    const MIN: isize = i64::MIN as isize;
    const LOCAL_BUFFER_SIZE: isize = 1000;
    #[inline(always)]
    fn w(x: isize) -> i64 {
        x as i64
    }
    #[inline(always)]
    fn r(self) -> isize {
        self as isize
    }
    #[inline(always)]
    fn uh(self) -> isize {
        ((self as u64) >> 1) as isize
    }
}

const ALPHABET_SIZE: isize = 256;

// Raw access, as the C indexes its arrays.
macro_rules! g {
    ($p:expr, $i:expr) => {
        (*$p.offset($i as isize)).r()
    };
}
macro_rules! s {
    ($p:expr, $i:expr, $v:expr) => {
        *$p.offset($i as isize) = SInt::w($v as isize)
    };
}
macro_rules! tb {
    ($t:expr, $i:expr) => {
        (*$t.offset($i as isize)) as isize
    };
}

#[inline(always)]
fn bi2(c: isize, s: isize) -> isize {
    (c << 1) + s
}
#[inline(always)]
fn bi4(c: isize, s: isize) -> isize {
    (c << 2) + s
}
#[inline(always)]
fn pf<T>(p: *const T, i: isize) {
    prefetch(p.wrapping_offset(i));
}
#[inline(always)]
unsafe fn memset0<S: SInt>(p: *mut S, n: isize) {
    if n > 0 {
        // SAFETY: the caller's range.
        unsafe { std::ptr::write_bytes(p, 0, n as usize) }
    }
}
#[inline(always)]
unsafe fn memmove<S: SInt>(dst: *mut S, src: *const S, n: isize) {
    if n > 0 {
        // SAFETY: the caller's ranges.
        unsafe { std::ptr::copy(src, dst, n as usize) }
    }
}

/// libsais(T, SA, n, fs, NULL): the suffix array of t[0..n) into sa[0..n), with sa holding n + fs entries.
pub fn libsais<S: SInt>(t: &[u8], sa: &mut [S], fs: usize) {
    let n = t.len() as isize;
    assert!(sa.len() >= t.len() + fs);
    if n <= 1 {
        if n == 1 {
            sa[0] = S::w(0);
        }
        return;
    }
    let mut buckets: Vec<S> = vec![S::w(0); 8 * ALPHABET_SIZE as usize];
    // SAFETY: t has n bytes, sa n + fs entries, buckets 8 * 256: every access below stays inside them, as in libsais.
    unsafe { main_8u(t.as_ptr(), sa.as_mut_ptr(), n, buckets.as_mut_ptr(), fs as isize) };
}

unsafe fn count_and_gather_lms_suffixes_8u<S: SInt>(T: *const u8, SA: *mut S, n: isize, buckets: *mut S, start: isize, size: isize) -> isize {
    unsafe {
        memset0(buckets, 4 * ALPHABET_SIZE);
        let mut m = start + size - 1;
        if size > 0 {
            let pd = 256isize;
            let mut j = m + 1;
            let mut c0 = tb!(T, m);
            let mut c1: isize = -1;
            while j < n {
                c1 = tb!(T, j);
                if c1 != c0 {
                    break;
                }
                j += 1;
            }
            let mut f0 = (c0 >= c1) as isize;
            let mut f1: isize;
            let mut i = m - 1;
            j = start + 3;
            macro_rules! inc {
                ($c:expr, $s:expr) => {{
                    let p = buckets.offset(bi4($c, $s));
                    *p = S::w((*p).r() + 1);
                }};
            }
            while i >= j {
                pf(T, i - pd);
                c1 = tb!(T, i);
                f1 = (c1 > c0 - f0) as isize;
                s!(SA, m, i + 1);
                m -= f1 & !f0 & 1;
                inc!(c0, f0 + f0 + f1);
                c0 = tb!(T, i - 1);
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i);
                m -= f0 & !f1 & 1;
                inc!(c1, f1 + f1 + f0);
                c1 = tb!(T, i - 2);
                f1 = (c1 > c0 - f0) as isize;
                s!(SA, m, i - 1);
                m -= f1 & !f0 & 1;
                inc!(c0, f0 + f0 + f1);
                c0 = tb!(T, i - 3);
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i - 2);
                m -= f0 & !f1 & 1;
                inc!(c1, f1 + f1 + f0);
                i -= 4;
            }
            j -= 3;
            while i >= j {
                c1 = c0;
                c0 = tb!(T, i);
                f1 = f0;
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i + 1);
                m -= f0 & !f1 & 1;
                inc!(c1, f1 + f1 + f0);
                i -= 1;
            }
            c1 = if i >= 0 { tb!(T, i) } else { -1 };
            f1 = (c1 > c0 - f0) as isize;
            s!(SA, m, i + 1);
            m -= f1 & !f0 & 1;
            inc!(c0, f0 + f0 + f1);
        }
        start + size - 1 - m
    }
}

unsafe fn gather_lms_suffixes_8u<S: SInt>(T: *const u8, SA: *mut S, n: isize, mut m: isize, start: isize, size: isize) {
    unsafe {
        if size > 0 {
            let pd = 256isize;
            let mut j = start + size;
            let mut c0 = tb!(T, start + size - 1);
            let mut c1: isize = -1;
            while j < n {
                c1 = tb!(T, j);
                if c1 != c0 {
                    break;
                }
                j += 1;
            }
            let mut f0 = (c0 >= c1) as isize;
            let mut f1: isize;
            let mut i = start + size - 2;
            j = start + 3;
            while i >= j {
                pf(T, i - pd);
                c1 = tb!(T, i);
                f1 = (c1 > c0 - f0) as isize;
                s!(SA, m, i + 1);
                m -= f1 & !f0 & 1;
                c0 = tb!(T, i - 1);
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i);
                m -= f0 & !f1 & 1;
                c1 = tb!(T, i - 2);
                f1 = (c1 > c0 - f0) as isize;
                s!(SA, m, i - 1);
                m -= f1 & !f0 & 1;
                c0 = tb!(T, i - 3);
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i - 2);
                m -= f0 & !f1 & 1;
                i -= 4;
            }
            j -= 3;
            while i >= j {
                c1 = c0;
                c0 = tb!(T, i);
                f1 = f0;
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i + 1);
                m -= f0 & !f1 & 1;
                i -= 1;
            }
            s!(SA, m, i + 1);
        }
    }
}

unsafe fn initialize_buckets_start_and_end_8u<S: SInt>(buckets: *mut S) -> isize {
    unsafe {
        let bucket_start = buckets.offset(6 * ALPHABET_SIZE);
        let bucket_end = buckets.offset(7 * ALPHABET_SIZE);
        let mut k: isize = -1;
        let mut sum: isize = 0;
        let mut i = 0isize;
        let mut j = 0isize;
        while i <= bi4(ALPHABET_SIZE - 1, 0) {
            let total = g!(buckets, i) + g!(buckets, i + 1) + g!(buckets, i + 2) + g!(buckets, i + 3);
            s!(bucket_start, j, sum);
            sum += total;
            s!(bucket_end, j, sum);
            if total > 0 {
                k = j;
            }
            i += 4;
            j += 1;
        }
        k + 1
    }
}

unsafe fn initialize_buckets_for_lms_suffixes_radix_sort_8u<S: SInt>(T: *const u8, buckets: *mut S, mut first_lms_suffix: isize) -> isize {
    unsafe {
        let (mut f0, mut f1) = (0isize, 0isize);
        let mut c0 = tb!(T, first_lms_suffix);
        let mut c1;
        loop {
            first_lms_suffix -= 1;
            if first_lms_suffix < 0 {
                break;
            }
            c1 = c0;
            c0 = tb!(T, first_lms_suffix);
            f1 = f0;
            f0 = (c0 > c1 - f1) as isize;
            let p = buckets.offset(bi4(c1, f1 + f1 + f0));
            *p = S::w((*p).r() - 1);
        }
        let p = buckets.offset(bi4(c0, f0 + f0));
        *p = S::w((*p).r() - 1);
        let temp_bucket = buckets.offset(4 * ALPHABET_SIZE);
        let mut sum = 0isize;
        let (mut i, mut j) = (0isize, 0isize);
        while i <= bi4(ALPHABET_SIZE - 1, 0) {
            s!(temp_bucket, j + 1, sum);
            sum += g!(buckets, i + 1) + g!(buckets, i + 3);
            s!(temp_bucket, j, sum);
            i += 4;
            j += 2;
        }
        sum
    }
}

unsafe fn radix_sort_lms_suffixes_8u<S: SInt>(T: *const u8, SA: *mut S, ib: *mut S, start: isize, size: isize) {
    unsafe {
        let pd = 64isize;
        let mut i = start + size - 1;
        let mut j = start + pd + 3;
        macro_rules! one {
            ($k:expr) => {{
                let p = g!(SA, $k);
                let b = ib.offset(bi2(tb!(T, p), 0));
                let v = (*b).r() - 1;
                *b = S::w(v);
                s!(SA, v, p);
            }};
        }
        while i >= j {
            pf(SA, i - 2 * pd);
            pf(T, g!(SA, i - pd));
            pf(T, g!(SA, i - pd - 1));
            pf(T, g!(SA, i - pd - 2));
            pf(T, g!(SA, i - pd - 3));
            one!(i);
            one!(i - 1);
            one!(i - 2);
            one!(i - 3);
            i -= 4;
        }
        j -= pd + 3;
        while i >= j {
            one!(i);
            i -= 1;
        }
    }
}

unsafe fn initialize_buckets_for_partial_sorting_8u<S: SInt>(T: *const u8, buckets: *mut S, first_lms_suffix: isize, left_suffixes_count: isize) {
    unsafe {
        let temp_bucket = buckets.offset(4 * ALPHABET_SIZE);
        let p = buckets.offset(bi4(tb!(T, first_lms_suffix), 1));
        *p = S::w((*p).r() + 1);
        let (mut sum0, mut sum1) = (left_suffixes_count + 1, 0isize);
        let (mut i, mut j) = (0isize, 0isize);
        while i <= bi4(ALPHABET_SIZE - 1, 0) {
            s!(temp_bucket, j, sum0);
            sum0 += g!(buckets, i) + g!(buckets, i + 2);
            sum1 += g!(buckets, i + 1);
            s!(buckets, j, sum0);
            s!(buckets, j + 1, sum1);
            i += 4;
            j += 2;
        }
    }
}

#[inline(always)]
fn hb<S: SInt>(x: bool) -> isize {
    // (sa_sint_t)((sa_uint_t)x << (SAINT_BIT - 1))
    if x { S::MIN } else { 0 }
}

unsafe fn partial_sorting_scan_left_to_right_8u<S: SInt>(T: *const u8, SA: *mut S, buckets: *mut S, mut d: isize, start: isize, size: isize) -> isize {
    unsafe {
        let pd = 64isize;
        let ib = buckets.offset(4 * ALPHABET_SIZE);
        let dn = buckets.offset(2 * ALPHABET_SIZE);
        let mut i = start;
        let mut j = start + size - pd - 1;
        macro_rules! one {
            ($k:expr) => {{
                let mut p = g!(SA, $k);
                d += (p < 0) as isize;
                p &= S::MAX;
                let v = bi2(tb!(T, p - 1), (tb!(T, p - 2) >= tb!(T, p - 1)) as isize);
                let b = ib.offset(v);
                let bv = (*b).r();
                *b = S::w(bv + 1);
                s!(SA, bv, (p - 1) | hb::<S>(g!(dn, v) != d));
                s!(dn, v, d);
            }};
        }
        while i < j {
            pf(SA, i + 2 * pd);
            let a = g!(SA, i + pd) & S::MAX;
            pf(T, a - 1);
            pf(T, a - 2);
            let b = g!(SA, i + pd + 1) & S::MAX;
            pf(T, b - 1);
            pf(T, b - 2);
            one!(i);
            one!(i + 1);
            i += 2;
        }
        j += pd + 1;
        while i < j {
            one!(i);
            i += 1;
        }
        d
    }
}

unsafe fn partial_sorting_shift_markers_8u<S: SInt>(SA: *mut S, buckets: *const S) {
    unsafe {
        let pd = 64isize;
        let temp_bucket = buckets.offset(4 * ALPHABET_SIZE);
        let mut c = bi2(ALPHABET_SIZE - 1, 0);
        while c >= bi2(1, 0) {
            let mut s = S::MIN;
            let mut i = g!(temp_bucket, c) - 1;
            let mut j = g!(buckets, c - bi2(1, 0)) + 3;
            macro_rules! one {
                ($k:expr) => {{
                    let p = g!(SA, $k);
                    let q = (p & S::MIN) ^ s;
                    s ^= q;
                    s!(SA, $k, p ^ q);
                }};
            }
            while i >= j {
                pf(SA, i - pd);
                one!(i);
                one!(i - 1);
                one!(i - 2);
                one!(i - 3);
                i -= 4;
            }
            j -= 3;
            while i >= j {
                one!(i);
                i -= 1;
            }
            c -= bi2(1, 0);
        }
    }
}

unsafe fn partial_sorting_scan_right_to_left_8u<S: SInt>(T: *const u8, SA: *mut S, buckets: *mut S, mut d: isize, start: isize, size: isize) -> isize {
    unsafe {
        let pd = 64isize;
        let ib = buckets;
        let dn = buckets.offset(2 * ALPHABET_SIZE);
        let mut i = start + size - 1;
        let mut j = start + pd + 1;
        macro_rules! one {
            ($k:expr) => {{
                let mut p = g!(SA, $k);
                d += (p < 0) as isize;
                p &= S::MAX;
                let v = bi2(tb!(T, p - 1), (tb!(T, p - 2) > tb!(T, p - 1)) as isize);
                let b = ib.offset(v);
                let bv = (*b).r() - 1;
                *b = S::w(bv);
                s!(SA, bv, (p - 1) | hb::<S>(g!(dn, v) != d));
                s!(dn, v, d);
            }};
        }
        while i >= j {
            pf(SA, i - 2 * pd);
            let a = g!(SA, i - pd) & S::MAX;
            pf(T, a - 1);
            pf(T, a - 2);
            let b = g!(SA, i - pd - 1) & S::MAX;
            pf(T, b - 1);
            pf(T, b - 2);
            one!(i);
            one!(i - 1);
            i -= 2;
        }
        j -= pd + 1;
        while i >= j {
            one!(i);
            i -= 1;
        }
        d
    }
}

unsafe fn induce_partial_order_8u<S: SInt>(T: *const u8, SA: *mut S, n: isize, buckets: *mut S, first_lms_suffix: isize, left_suffixes_count: isize) {
    unsafe {
        memset0(buckets.offset(2 * ALPHABET_SIZE), 2 * ALPHABET_SIZE);
        // scan left to right (omp wrapper): n-1 first
        let ib = buckets.offset(4 * ALPHABET_SIZE);
        let dn = buckets.offset(2 * ALPHABET_SIZE);
        let v = bi2(tb!(T, n - 1), (tb!(T, n - 2) >= tb!(T, n - 1)) as isize);
        let bv = g!(ib, v);
        s!(ib, v, bv + 1);
        s!(SA, bv, (n - 1) | S::MIN);
        let mut d = 1isize;
        s!(dn, v, d);
        d = partial_sorting_scan_left_to_right_8u(T, SA, buckets, d, 0, left_suffixes_count);
        partial_sorting_shift_markers_8u(SA, buckets);
        let scan_start = left_suffixes_count + 1;
        let scan_end = n - first_lms_suffix;
        partial_sorting_scan_right_to_left_8u(T, SA, buckets, d, scan_start, scan_end - scan_start);
    }
}

unsafe fn renumber_lms_suffixes_8u<S: SInt>(SA: *mut S, m: isize, mut name: isize, start: isize, size: isize) -> isize {
    unsafe {
        let pd = 64isize;
        let SAm = SA.offset(m);
        let mut i = start;
        let mut j = start + size - pd - 3;
        macro_rules! one {
            ($k:expr) => {{
                let p = g!(SA, $k);
                s!(SAm, (p & S::MAX) >> 1, name | S::MIN);
                name += (p < 0) as isize;
            }};
        }
        while i < j {
            pf(SA, i + 2 * pd);
            pf(SAm, (g!(SA, i + pd) & S::MAX) >> 1);
            pf(SAm, (g!(SA, i + pd + 1) & S::MAX) >> 1);
            pf(SAm, (g!(SA, i + pd + 2) & S::MAX) >> 1);
            pf(SAm, (g!(SA, i + pd + 3) & S::MAX) >> 1);
            one!(i);
            one!(i + 1);
            one!(i + 2);
            one!(i + 3);
            i += 4;
        }
        j += pd + 3;
        while i < j {
            one!(i);
            i += 1;
        }
        name
    }
}

unsafe fn gather_marked_lms_suffixes<S: SInt>(SA: *mut S, m: isize, mut l: isize, start: isize, size: isize) -> isize {
    unsafe {
        let pd = 64isize;
        l -= 1;
        let mut i = m + start + size - 1;
        let mut j = m + start + 3;
        macro_rules! one {
            ($k:expr) => {{
                let s = g!(SA, $k);
                s!(SA, l, s & S::MAX);
                l -= (s < 0) as isize;
            }};
        }
        while i >= j {
            pf(SA, i - pd);
            one!(i);
            one!(i - 1);
            one!(i - 2);
            one!(i - 3);
            i -= 4;
        }
        j -= 3;
        while i >= j {
            one!(i);
            i -= 1;
        }
        l + 1
    }
}

unsafe fn renumber_and_gather_lms_suffixes<S: SInt>(SA: *mut S, n: isize, m: isize, fs: isize) -> isize {
    unsafe {
        memset0(SA.offset(m), n >> 1);
        let name = renumber_lms_suffixes_8u(SA, m, 0, 0, m);
        if name < m {
            gather_marked_lms_suffixes(SA, m, n + fs, 0, n >> 1);
        } else {
            for i in 0..m {
                s!(SA, i, g!(SA, i) & S::MAX);
            }
        }
        name
    }
}

unsafe fn reconstruct_lms_suffixes<S: SInt>(SA: *mut S, n: isize, m: isize, start: isize, size: isize) {
    unsafe {
        let pd = 64isize;
        let SAnm = SA.offset(n - m);
        let mut i = start;
        let mut j = start + size - pd - 3;
        while i < j {
            pf(SA, i + 2 * pd);
            pf(SAnm, g!(SA, i + pd));
            pf(SAnm, g!(SA, i + pd + 1));
            pf(SAnm, g!(SA, i + pd + 2));
            pf(SAnm, g!(SA, i + pd + 3));
            s!(SA, i, g!(SAnm, g!(SA, i)));
            s!(SA, i + 1, g!(SAnm, g!(SA, i + 1)));
            s!(SA, i + 2, g!(SAnm, g!(SA, i + 2)));
            s!(SA, i + 3, g!(SAnm, g!(SA, i + 3)));
            i += 4;
        }
        j += pd + 3;
        while i < j {
            s!(SA, i, g!(SAnm, g!(SA, i)));
            i += 1;
        }
    }
}

unsafe fn place_lms_suffixes_interval_8u<S: SInt>(SA: *mut S, n: isize, mut m: isize, buckets: *mut S) {
    unsafe {
        let bucket_end = buckets.offset(7 * ALPHABET_SIZE);
        let mut j = n;
        let mut c = ALPHABET_SIZE - 2;
        while c >= 0 {
            let l = g!(buckets, bi2(c, 1) + bi2(1, 0)) - g!(buckets, bi2(c, 1));
            if l > 0 {
                let i = g!(bucket_end, c);
                if j - i > 0 {
                    memset0(SA.offset(i), j - i);
                }
                j = i - l;
                m -= l;
                memmove(SA.offset(j), SA.offset(m), l);
            }
            c -= 1;
        }
        memset0(SA, j);
    }
}

unsafe fn final_sorting_scan_left_to_right_8u<S: SInt>(T: *const u8, SA: *mut S, ib: *mut S, start: isize, size: isize) {
    unsafe {
        let pd = 64isize;
        let mut i = start;
        let mut j = start + size - pd - 1;
        macro_rules! one {
            ($k:expr) => {{
                let mut p = g!(SA, $k);
                s!(SA, $k, p ^ S::MIN);
                if p > 0 {
                    p -= 1;
                    let b = ib.offset(tb!(T, p));
                    let bv = (*b).r();
                    *b = S::w(bv + 1);
                    s!(SA, bv, p | hb::<S>(tb!(T, p - (p > 0) as isize) < tb!(T, p)));
                }
            }};
        }
        while i < j {
            pf(SA, i + 2 * pd);
            let s0 = g!(SA, i + pd);
            let t0 = if s0 > 0 { s0 } else { 2 };
            pf(T, t0 - 1);
            pf(T, t0 - 2);
            let s1 = g!(SA, i + pd + 1);
            let t1 = if s1 > 0 { s1 } else { 2 };
            pf(T, t1 - 1);
            pf(T, t1 - 2);
            one!(i);
            one!(i + 1);
            i += 2;
        }
        j += pd + 1;
        while i < j {
            one!(i);
            i += 1;
        }
    }
}

unsafe fn final_sorting_scan_right_to_left_8u<S: SInt>(T: *const u8, SA: *mut S, ib: *mut S, start: isize, size: isize) {
    unsafe {
        let pd = 64isize;
        let mut i = start + size - 1;
        let mut j = start + pd + 1;
        macro_rules! one {
            ($k:expr) => {{
                let mut p = g!(SA, $k);
                s!(SA, $k, p & S::MAX);
                if p > 0 {
                    p -= 1;
                    let b = ib.offset(tb!(T, p));
                    let bv = (*b).r() - 1;
                    *b = S::w(bv);
                    s!(SA, bv, p | hb::<S>(tb!(T, p - (p > 0) as isize) > tb!(T, p)));
                }
            }};
        }
        while i >= j {
            pf(SA, i - 2 * pd);
            let s0 = g!(SA, i - pd);
            let t0 = if s0 > 0 { s0 } else { 2 };
            pf(T, t0 - 1);
            pf(T, t0 - 2);
            let s1 = g!(SA, i - pd - 1);
            let t1 = if s1 > 0 { s1 } else { 2 };
            pf(T, t1 - 1);
            pf(T, t1 - 2);
            one!(i);
            one!(i - 1);
            i -= 2;
        }
        j -= pd + 1;
        while i >= j {
            one!(i);
            i -= 1;
        }
    }
}

unsafe fn induce_final_order_8u<S: SInt>(T: *const u8, SA: *mut S, n: isize, buckets: *mut S) {
    unsafe {
        let ib = buckets.offset(6 * ALPHABET_SIZE);
        let b = ib.offset(tb!(T, n - 1));
        let bv = (*b).r();
        *b = S::w(bv + 1);
        s!(SA, bv, (n - 1) | hb::<S>(tb!(T, n - 2) < tb!(T, n - 1)));
        final_sorting_scan_left_to_right_8u(T, SA, ib, 0, n);
        final_sorting_scan_right_to_left_8u(T, SA, buckets.offset(7 * ALPHABET_SIZE), 0, n);
    }
}

unsafe fn main_8u<S: SInt>(T: *const u8, SA: *mut S, n: isize, buckets: *mut S, mut fs: isize) {
    unsafe {
        fs = if fs < S::MAX - n { fs } else { S::MAX - n };
        let m = count_and_gather_lms_suffixes_8u(T, SA, n, buckets, 0, n);
        let _k = initialize_buckets_start_and_end_8u(buckets);
        if m > 0 {
            let first_lms_suffix = g!(SA, n - m);
            let left_suffixes_count = initialize_buckets_for_lms_suffixes_radix_sort_8u(T, buckets, first_lms_suffix);
            radix_sort_lms_suffixes_8u(T, SA, buckets.offset(4 * ALPHABET_SIZE), n - m + 1, m - 1);
            initialize_buckets_for_partial_sorting_8u(T, buckets, first_lms_suffix, left_suffixes_count);
            induce_partial_order_8u(T, SA, n, buckets, first_lms_suffix, left_suffixes_count);
            let names = renumber_and_gather_lms_suffixes(SA, n, m, fs);
            if names < m {
                main_32s_entry(SA.offset(n + fs - m), SA, m, names, fs + n - 2 * m);
                gather_lms_suffixes_8u(T, SA, n, n - 1, 0, n);
                reconstruct_lms_suffixes(SA, n, m, 0, m);
            }
            place_lms_suffixes_interval_8u(SA, n, m, buckets);
        } else {
            memset0(SA, n);
        }
        induce_final_order_8u(T, SA, n, buckets);
    }
}

// ---------------------------------------------------------------- the 32-bit-symbol recursion

unsafe fn main_32s_entry<S: SInt>(T: *mut S, SA: *mut S, n: isize, k: isize, fs: isize) {
    let lb = S::LOCAL_BUFFER_SIZE;
    let mut local: Vec<S> = vec![S::w(0); 2 * lb as usize];
    // SAFETY: as main_8u's; the local buffer is libsais' stack array, the pointer in its middle.
    unsafe { main_32s_recursion(T, SA, n, k, fs, local.as_mut_ptr().offset(lb)) };
}

unsafe fn gather_lms_suffixes_32s<S: SInt>(T: *const S, SA: *mut S, n: isize) -> isize {
    unsafe {
        let pd = 64isize;
        let mut i = n - 2;
        let mut m = n - 1;
        let mut f0 = 1isize;
        let mut f1: isize;
        let mut c0 = g!(T, n - 1);
        let mut c1: isize;
        while i >= 3 {
            pf(T, i - pd);
            c1 = g!(T, i);
            f1 = (c1 > c0 - f0) as isize;
            s!(SA, m, i + 1);
            m -= f1 & !f0 & 1;
            c0 = g!(T, i - 1);
            f0 = (c0 > c1 - f1) as isize;
            s!(SA, m, i);
            m -= f0 & !f1 & 1;
            c1 = g!(T, i - 2);
            f1 = (c1 > c0 - f0) as isize;
            s!(SA, m, i - 1);
            m -= f1 & !f0 & 1;
            c0 = g!(T, i - 3);
            f0 = (c0 > c1 - f1) as isize;
            s!(SA, m, i - 2);
            m -= f0 & !f1 & 1;
            i -= 4;
        }
        while i >= 0 {
            c1 = c0;
            c0 = g!(T, i);
            f1 = f0;
            f0 = (c0 > c1 - f1) as isize;
            s!(SA, m, i + 1);
            m -= f0 & !f1 & 1;
            i -= 1;
        }
        n - 1 - m
    }
}

unsafe fn gather_compacted_lms_suffixes_32s<S: SInt>(T: *const S, SA: *mut S, n: isize) -> isize {
    unsafe {
        let pd = 64isize;
        let mut i = n - 2;
        let mut m = n - 1;
        let mut f0 = 1isize;
        let mut f1: isize;
        let mut c0 = g!(T, n - 1);
        let mut c1: isize;
        while i >= 3 {
            pf(T, i - pd);
            c1 = g!(T, i);
            f1 = (c1 > c0 - f0) as isize;
            s!(SA, m, i + 1);
            m -= f1 & !f0 & (c0 >= 0) as isize;
            c0 = g!(T, i - 1);
            f0 = (c0 > c1 - f1) as isize;
            s!(SA, m, i);
            m -= f0 & !f1 & (c1 >= 0) as isize;
            c1 = g!(T, i - 2);
            f1 = (c1 > c0 - f0) as isize;
            s!(SA, m, i - 1);
            m -= f1 & !f0 & (c0 >= 0) as isize;
            c0 = g!(T, i - 3);
            f0 = (c0 > c1 - f1) as isize;
            s!(SA, m, i - 2);
            m -= f0 & !f1 & (c1 >= 0) as isize;
            i -= 4;
        }
        while i >= 0 {
            c1 = c0;
            c0 = g!(T, i);
            f1 = f0;
            f0 = (c0 > c1 - f1) as isize;
            s!(SA, m, i + 1);
            m -= f0 & !f1 & (c1 >= 0) as isize;
            i -= 1;
        }
        n - 1 - m
    }
}

unsafe fn count_lms_suffixes_32s_2k<S: SInt>(T: *const S, n: isize, k: isize, buckets: *mut S) {
    unsafe {
        memset0(buckets, 2 * k);
        let mut i = n - 2;
        let mut f0 = 1isize;
        let mut f1: isize;
        let mut c0 = g!(T, n - 1);
        let mut c1: isize;
        macro_rules! inc {
            ($c:expr, $s:expr) => {{
                let p = buckets.offset(bi2($c, $s));
                *p = S::w((*p).r() + 1);
            }};
        }
        while i >= 0 {
            c1 = c0;
            c0 = g!(T, i);
            f1 = f0;
            f0 = (c0 > c1 - f1) as isize;
            inc!(c1, f0 & !f1 & 1);
            i -= 1;
        }
        inc!(c0, 0);
    }
}

unsafe fn count_and_gather_lms_suffixes_32s_4k<S: SInt>(T: *const S, SA: *mut S, n: isize, k: isize, buckets: *mut S, start: isize, size: isize) -> isize {
    unsafe {
        memset0(buckets, 4 * k);
        let mut m = start + size - 1;
        if size > 0 {
            let pd = 64isize;
            let mut j = m + 1;
            let mut c0 = g!(T, m);
            let mut c1: isize = -1;
            while j < n {
                c1 = g!(T, j);
                if c1 != c0 {
                    break;
                }
                j += 1;
            }
            let mut f0 = (c0 >= c1) as isize;
            let mut f1: isize;
            let mut i = m - 1;
            j = start + pd + 3;
            macro_rules! inc {
                ($c:expr, $s:expr) => {{
                    let p = buckets.offset(bi4($c, $s));
                    *p = S::w((*p).r() + 1);
                }};
            }
            while i >= j {
                pf(T, i - 2 * pd);
                pf(buckets, bi4(g!(T, i - pd), 0));
                pf(buckets, bi4(g!(T, i - pd - 1), 0));
                c1 = g!(T, i);
                f1 = (c1 > c0 - f0) as isize;
                s!(SA, m, i + 1);
                m -= f1 & !f0 & 1;
                inc!(c0, f0 + f0 + f1);
                c0 = g!(T, i - 1);
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i);
                m -= f0 & !f1 & 1;
                inc!(c1, f1 + f1 + f0);
                c1 = g!(T, i - 2);
                f1 = (c1 > c0 - f0) as isize;
                s!(SA, m, i - 1);
                m -= f1 & !f0 & 1;
                inc!(c0, f0 + f0 + f1);
                c0 = g!(T, i - 3);
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i - 2);
                m -= f0 & !f1 & 1;
                inc!(c1, f1 + f1 + f0);
                i -= 4;
            }
            j -= pd + 3;
            while i >= j {
                c1 = c0;
                c0 = g!(T, i);
                f1 = f0;
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i + 1);
                m -= f0 & !f1 & 1;
                inc!(c1, f1 + f1 + f0);
                i -= 1;
            }
            c1 = if i >= 0 { g!(T, i) } else { -1 };
            f1 = (c1 > c0 - f0) as isize;
            s!(SA, m, i + 1);
            m -= f1 & !f0 & 1;
            inc!(c0, f0 + f0 + f1);
        }
        start + size - 1 - m
    }
}

unsafe fn count_and_gather_lms_suffixes_32s_2k<S: SInt>(T: *const S, SA: *mut S, n: isize, k: isize, buckets: *mut S, start: isize, size: isize) -> isize {
    unsafe {
        memset0(buckets, 2 * k);
        let mut m = start + size - 1;
        if size > 0 {
            let mut j = m + 1;
            let mut c0 = g!(T, m);
            let mut c1: isize = -1;
            while j < n {
                c1 = g!(T, j);
                if c1 != c0 {
                    break;
                }
                j += 1;
            }
            let mut f0 = (c0 >= c1) as isize;
            let mut f1: isize;
            let mut i = m - 1;
            j = start;
            macro_rules! inc {
                ($c:expr, $s:expr) => {{
                    let p = buckets.offset(bi2($c, $s));
                    *p = S::w((*p).r() + 1);
                }};
            }
            while i >= j {
                c1 = c0;
                c0 = g!(T, i);
                f1 = f0;
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i + 1);
                m -= f0 & !f1 & 1;
                inc!(c1, f0 & !f1 & 1);
                i -= 1;
            }
            c1 = if i >= 0 { g!(T, i) } else { -1 };
            f1 = (c1 > c0 - f0) as isize;
            s!(SA, m, i + 1);
            m -= f1 & !f0 & 1;
            inc!(c0, f1 & !f0 & 1);
        }
        start + size - 1 - m
    }
}

unsafe fn count_and_gather_compacted_lms_suffixes_32s_2k<S: SInt>(T: *const S, SA: *mut S, n: isize, k: isize, buckets: *mut S, start: isize, size: isize) -> isize {
    unsafe {
        memset0(buckets, 2 * k);
        let mut m = start + size - 1;
        if size > 0 {
            let mut j = m + 1;
            let mut c0 = g!(T, m);
            let mut c1: isize = -1;
            while j < n {
                c1 = g!(T, j);
                if c1 != c0 {
                    break;
                }
                j += 1;
            }
            let mut f0 = (c0 >= c1) as isize;
            let mut f1: isize;
            let mut i = m - 1;
            j = start;
            macro_rules! inc {
                ($c:expr, $s:expr) => {{
                    let p = buckets.offset(bi2($c, $s));
                    *p = S::w((*p).r() + 1);
                }};
            }
            while i >= j {
                c1 = c0;
                c0 = g!(T, i);
                f1 = f0;
                f0 = (c0 > c1 - f1) as isize;
                s!(SA, m, i + 1);
                m -= f0 & !f1 & (c1 >= 0) as isize;
                c1 &= S::MAX;
                inc!(c1, f0 & !f1 & 1);
                i -= 1;
            }
            c1 = if i >= 0 { g!(T, i) } else { -1 };
            f1 = (c1 > c0 - f0) as isize;
            s!(SA, m, i + 1);
            m -= f1 & !f0 & (c0 >= 0) as isize;
            c0 &= S::MAX;
            inc!(c0, f1 & !f0 & 1);
        }
        start + size - 1 - m
    }
}

unsafe fn count_suffixes_32s<S: SInt>(T: *const S, n: isize, k: isize, buckets: *mut S) {
    unsafe {
        memset0(buckets, k);
        for i in 0..n {
            let p = buckets.offset(g!(T, i));
            *p = S::w((*p).r() + 1);
        }
    }
}

unsafe fn initialize_buckets_start_and_end_32s_6k<S: SInt>(k: isize, buckets: *mut S) {
    unsafe {
        let bs = buckets.offset(4 * k);
        let be = buckets.offset(5 * k);
        let mut sum = 0isize;
        let (mut i, mut j) = (0isize, 0isize);
        while i <= bi4(k - 1, 0) {
            s!(bs, j, sum);
            sum += g!(buckets, i) + g!(buckets, i + 1) + g!(buckets, i + 2) + g!(buckets, i + 3);
            s!(be, j, sum);
            i += 4;
            j += 1;
        }
    }
}

unsafe fn initialize_buckets_start_and_end_32s_4k<S: SInt>(k: isize, buckets: *mut S) {
    unsafe {
        let bs = buckets.offset(2 * k);
        let be = buckets.offset(3 * k);
        let mut sum = 0isize;
        let (mut i, mut j) = (0isize, 0isize);
        while i <= bi2(k - 1, 0) {
            s!(bs, j, sum);
            sum += g!(buckets, i) + g!(buckets, i + 1);
            s!(be, j, sum);
            i += 2;
            j += 1;
        }
    }
}

unsafe fn initialize_buckets_start_32s_1k<S: SInt>(k: isize, buckets: *mut S) {
    unsafe {
        let mut sum = 0isize;
        for i in 0..k {
            let tmp = g!(buckets, i);
            s!(buckets, i, sum);
            sum += tmp;
        }
    }
}

unsafe fn initialize_buckets_end_32s_1k<S: SInt>(k: isize, buckets: *mut S) {
    unsafe {
        let mut sum = 0isize;
        for i in 0..k {
            sum += g!(buckets, i);
            s!(buckets, i, sum);
        }
    }
}

unsafe fn initialize_buckets_for_lms_suffixes_radix_sort_32s_6k<S: SInt>(T: *const S, k: isize, buckets: *mut S, mut first_lms_suffix: isize) -> isize {
    unsafe {
        let (mut f0, mut f1) = (0isize, 0isize);
        let mut c0 = g!(T, first_lms_suffix);
        let mut c1;
        loop {
            first_lms_suffix -= 1;
            if first_lms_suffix < 0 {
                break;
            }
            c1 = c0;
            c0 = g!(T, first_lms_suffix);
            f1 = f0;
            f0 = (c0 > c1 - f1) as isize;
            let p = buckets.offset(bi4(c1, f1 + f1 + f0));
            *p = S::w((*p).r() - 1);
        }
        let p = buckets.offset(bi4(c0, f0 + f0));
        *p = S::w((*p).r() - 1);
        let tb_ = buckets.offset(4 * k);
        let mut sum = 0isize;
        let (mut i, mut j) = (0isize, 0isize);
        while i <= bi4(k - 1, 0) {
            sum += g!(buckets, i + 1) + g!(buckets, i + 3);
            s!(tb_, j, sum);
            i += 4;
            j += 1;
        }
        sum
    }
}

unsafe fn radix_sort_lms_suffixes_32s_6k<S: SInt>(T: *const S, SA: *mut S, ib: *mut S, start: isize, size: isize) {
    unsafe {
        let pd = 64isize;
        let mut i = start + size - 1;
        let mut j = start + 2 * pd + 3;
        macro_rules! one {
            ($k:expr) => {{
                let p = g!(SA, $k);
                let b = ib.offset(g!(T, p));
                let v = (*b).r() - 1;
                *b = S::w(v);
                s!(SA, v, p);
            }};
        }
        while i >= j {
            pf(SA, i - 3 * pd);
            pf(T, g!(SA, i - 2 * pd));
            pf(T, g!(SA, i - 2 * pd - 1));
            pf(ib, g!(T, g!(SA, i - pd)));
            pf(ib, g!(T, g!(SA, i - pd - 1)));
            one!(i);
            one!(i - 1);
            one!(i - 2);
            one!(i - 3);
            i -= 4;
        }
        j -= 2 * pd + 3;
        while i >= j {
            one!(i);
            i -= 1;
        }
    }
}

unsafe fn radix_sort_lms_suffixes_32s_1k<S: SInt>(T: *const S, SA: *mut S, n: isize, buckets: *mut S) -> isize {
    unsafe {
        let mut i = n - 2;
        let mut m = 0isize;
        let mut f0 = 1isize;
        let mut f1: isize;
        let mut c0 = g!(T, n - 1);
        let mut c1: isize;
        let mut c2: isize = 0;
        while i >= 0 {
            c1 = c0;
            c0 = g!(T, i);
            f1 = f0;
            f0 = (c0 > c1 - f1) as isize;
            if f0 & !f1 & 1 != 0 {
                c2 = c1;
                let b = buckets.offset(c2);
                let v = (*b).r() - 1;
                *b = S::w(v);
                s!(SA, v, i + 1);
                m += 1;
            }
            i -= 1;
        }
        if m > 1 {
            s!(SA, g!(buckets, c2), 0);
        }
        m
    }
}

unsafe fn radix_sort_set_markers_32s_6k<S: SInt>(SA: *mut S, ib: *mut S, start: isize, size: isize) {
    unsafe {
        for i in start..start + size {
            let k = g!(ib, i);
            s!(SA, k, g!(SA, k) | S::MIN);
        }
    }
}

unsafe fn initialize_buckets_for_partial_sorting_32s_6k<S: SInt>(T: *const S, k: isize, buckets: *mut S, first_lms_suffix: isize, left_suffixes_count: isize) {
    unsafe {
        let tb_ = buckets.offset(4 * k);
        let (mut sum0, mut sum1, mut sum2) = (left_suffixes_count + 1, 0isize, 0isize);
        let fls = g!(T, first_lms_suffix);
        let (mut i, mut j) = (0isize, 0isize);
        macro_rules! step {
            () => {{
                let ss = g!(buckets, i);
                let ls = g!(buckets, i + 1);
                let sl = g!(buckets, i + 2);
                let ll = g!(buckets, i + 3);
                s!(buckets, i, sum0);
                s!(buckets, i + 1, sum2);
                s!(buckets, i + 2, 0);
                s!(buckets, i + 3, 0);
                sum0 += ss + sl;
                sum1 += ls;
                sum2 += ls + ll;
                s!(tb_, j, sum0);
                s!(tb_, j + 1, sum1);
            }};
        }
        while i != bi4(fls, 0) {
            step!();
            i += 4;
            j += 2;
        }
        sum1 += 1;
        while i <= bi4(k - 1, 0) {
            step!();
            i += 4;
            j += 2;
        }
    }
}

unsafe fn partial_sorting_scan_left_to_right_32s_6k<S: SInt>(T: *const S, SA: *mut S, buckets: *mut S, mut d: isize, start: isize, size: isize) -> isize {
    unsafe {
        let pd = 64isize;
        let mut i = start;
        let mut j = start + size - 2 * pd - 1;
        macro_rules! one {
            ($k:expr) => {{
                let mut p = g!(SA, $k);
                d += (p < 0) as isize;
                p &= S::MAX;
                let v = bi4(g!(T, p - 1), (g!(T, p - 2) >= g!(T, p - 1)) as isize);
                let b = buckets.offset(v);
                let bv = (*b).r();
                *b = S::w(bv + 1);
                s!(SA, bv, (p - 1) | hb::<S>(g!(buckets, 2 + v) != d));
                s!(buckets, 2 + v, d);
            }};
        }
        while i < j {
            pf(SA, i + 3 * pd);
            let a = g!(SA, i + 2 * pd) & S::MAX;
            pf(T, a - 1);
            pf(T, a - 2);
            let b = g!(SA, i + 2 * pd + 1) & S::MAX;
            pf(T, b - 1);
            pf(T, b - 2);
            let p0 = g!(SA, i + pd) & S::MAX;
            pf(buckets, bi4(g!(T, p0 - (p0 > 0) as isize), 0));
            let p1 = g!(SA, i + pd + 1) & S::MAX;
            pf(buckets, bi4(g!(T, p1 - (p1 > 0) as isize), 0));
            one!(i);
            one!(i + 1);
            i += 2;
        }
        j += 2 * pd + 1;
        while i < j {
            one!(i);
            i += 1;
        }
        d
    }
}

unsafe fn partial_sorting_shift_markers_32s_6k<S: SInt>(SA: *mut S, k: isize, buckets: *const S) {
    unsafe {
        let tb_ = buckets.offset(4 * k);
        let mut c = k - 1;
        while c >= 1 {
            let mut s = S::MIN;
            let mut i = g!(buckets, bi4(c, 0)) - 1;
            let j = g!(tb_, bi2(c - 1, 0));
            while i >= j {
                let p = g!(SA, i);
                let q = (p & S::MIN) ^ s;
                s ^= q;
                s!(SA, i, p ^ q);
                i -= 1;
            }
            c -= 1;
        }
    }
}

unsafe fn partial_sorting_shift_buckets_32s_6k<S: SInt>(k: isize, buckets: *mut S) {
    unsafe {
        let tb_ = buckets.offset(4 * k);
        let mut i = 0isize;
        while i <= bi2(k - 1, 0) {
            s!(buckets, 2 * i, g!(tb_, i));
            s!(buckets, 2 * i + 1, g!(tb_, i + 1));
            i += 2;
        }
    }
}

unsafe fn partial_sorting_scan_right_to_left_32s_6k<S: SInt>(T: *const S, SA: *mut S, buckets: *mut S, mut d: isize, start: isize, size: isize) -> isize {
    unsafe {
        let pd = 64isize;
        let mut i = start + size - 1;
        let mut j = start + 2 * pd + 1;
        macro_rules! one {
            ($k:expr) => {{
                let mut p = g!(SA, $k);
                d += (p < 0) as isize;
                p &= S::MAX;
                let v = bi4(g!(T, p - 1), (g!(T, p - 2) > g!(T, p - 1)) as isize);
                let b = buckets.offset(v);
                let bv = (*b).r() - 1;
                *b = S::w(bv);
                s!(SA, bv, (p - 1) | hb::<S>(g!(buckets, 2 + v) != d));
                s!(buckets, 2 + v, d);
            }};
        }
        while i >= j {
            pf(SA, i - 3 * pd);
            let a = g!(SA, i - 2 * pd) & S::MAX;
            pf(T, a - 1);
            pf(T, a - 2);
            let b = g!(SA, i - 2 * pd - 1) & S::MAX;
            pf(T, b - 1);
            pf(T, b - 2);
            let p0 = g!(SA, i - pd) & S::MAX;
            pf(buckets, bi4(g!(T, p0 - (p0 > 0) as isize), 0));
            let p1 = g!(SA, i - pd - 1) & S::MAX;
            pf(buckets, bi4(g!(T, p1 - (p1 > 0) as isize), 0));
            one!(i);
            one!(i - 1);
            i -= 2;
        }
        j -= 2 * pd + 1;
        while i >= j {
            one!(i);
            i -= 1;
        }
        d
    }
}

unsafe fn induce_partial_order_32s_6k<S: SInt>(T: *const S, SA: *mut S, n: isize, k: isize, buckets: *mut S, first_lms_suffix: isize, left_suffixes_count: isize) {
    unsafe {
        let v = bi4(g!(T, n - 1), (g!(T, n - 2) >= g!(T, n - 1)) as isize);
        let bv = g!(buckets, v);
        s!(buckets, v, bv + 1);
        s!(SA, bv, (n - 1) | S::MIN);
        let mut d = 1isize;
        s!(buckets, 2 + v, d);
        d = partial_sorting_scan_left_to_right_32s_6k(T, SA, buckets, d, 0, left_suffixes_count);
        partial_sorting_shift_markers_32s_6k(SA, k, buckets);
        partial_sorting_shift_buckets_32s_6k(k, buckets);
        let scan_start = left_suffixes_count + 1;
        let scan_end = n - first_lms_suffix;
        partial_sorting_scan_right_to_left_32s_6k(T, SA, buckets, d, scan_start, scan_end - scan_start);
    }
}

unsafe fn partial_sorting_scan_left_to_right_32s_1k<S: SInt>(T: *const S, SA: *mut S, ib: *mut S, start: isize, size: isize) {
    unsafe {
        let pd = 64isize;
        let mut i = start;
        let mut j = start + size - 2 * pd - 1;
        macro_rules! one {
            ($k:expr) => {{
                let p = g!(SA, $k);
                s!(SA, $k, p & S::MAX);
                if p > 0 {
                    s!(SA, $k, 0);
                    let b = ib.offset(g!(T, p - 1));
                    let bv = (*b).r();
                    *b = S::w(bv + 1);
                    s!(SA, bv, (p - 1) | hb::<S>(g!(T, p - 2) < g!(T, p - 1)));
                }
            }};
        }
        while i < j {
            pf(SA, i + 3 * pd);
            let s0 = g!(SA, i + 2 * pd);
            pf(T, (if s0 > 0 { s0 } else { 1 }) - 1);
            let s1 = g!(SA, i + 2 * pd + 1);
            pf(T, (if s1 > 0 { s1 } else { 1 }) - 1);
            let s2 = g!(SA, i + pd);
            if s2 > 0 {
                pf(ib, g!(T, s2 - 1));
                pf(T, s2 - 2);
            }
            let s3 = g!(SA, i + pd + 1);
            if s3 > 0 {
                pf(ib, g!(T, s3 - 1));
                pf(T, s3 - 2);
            }
            one!(i);
            one!(i + 1);
            i += 2;
        }
        j += 2 * pd + 1;
        while i < j {
            one!(i);
            i += 1;
        }
    }
}

unsafe fn partial_sorting_scan_right_to_left_32s_1k<S: SInt>(T: *const S, SA: *mut S, ib: *mut S, start: isize, size: isize) {
    unsafe {
        let pd = 64isize;
        let mut i = start + size - 1;
        let mut j = start + 2 * pd + 1;
        macro_rules! one {
            ($k:expr) => {{
                let p = g!(SA, $k);
                if p > 0 {
                    s!(SA, $k, 0);
                    let b = ib.offset(g!(T, p - 1));
                    let bv = (*b).r() - 1;
                    *b = S::w(bv);
                    s!(SA, bv, (p - 1) | hb::<S>(g!(T, p - 2) > g!(T, p - 1)));
                }
            }};
        }
        while i >= j {
            pf(SA, i - 3 * pd);
            let s0 = g!(SA, i - 2 * pd);
            pf(T, (if s0 > 0 { s0 } else { 1 }) - 1);
            let s1 = g!(SA, i - 2 * pd - 1);
            pf(T, (if s1 > 0 { s1 } else { 1 }) - 1);
            let s2 = g!(SA, i - pd);
            if s2 > 0 {
                pf(ib, g!(T, s2 - 1));
                pf(T, s2 - 2);
            }
            let s3 = g!(SA, i - pd - 1);
            if s3 > 0 {
                pf(ib, g!(T, s3 - 1));
                pf(T, s3 - 2);
            }
            one!(i);
            one!(i - 1);
            i -= 2;
        }
        j -= 2 * pd + 1;
        while i >= j {
            one!(i);
            i -= 1;
        }
    }
}

unsafe fn partial_sorting_gather_lms_suffixes_32s_1k<S: SInt>(SA: *mut S, start: isize, size: isize) -> isize {
    unsafe {
        let mut l = start;
        for i in start..start + size {
            let s = g!(SA, i);
            s!(SA, l, s & S::MAX);
            l += (s < 0) as isize;
        }
        l
    }
}

unsafe fn induce_partial_order_32s_1k<S: SInt>(T: *const S, SA: *mut S, n: isize, k: isize, buckets: *mut S) {
    unsafe {
        count_suffixes_32s(T, n, k, buckets);
        initialize_buckets_start_32s_1k(k, buckets);
        let b = buckets.offset(g!(T, n - 1));
        let bv = (*b).r();
        *b = S::w(bv + 1);
        s!(SA, bv, (n - 1) | hb::<S>(g!(T, n - 2) < g!(T, n - 1)));
        partial_sorting_scan_left_to_right_32s_1k(T, SA, buckets, 0, n);
        count_suffixes_32s(T, n, k, buckets);
        initialize_buckets_end_32s_1k(k, buckets);
        partial_sorting_scan_right_to_left_32s_1k(T, SA, buckets, 0, n);
        partial_sorting_gather_lms_suffixes_32s_1k(SA, 0, n);
    }
}

unsafe fn renumber_distinct_lms_suffixes_32s_4k<S: SInt>(SA: *mut S, m: isize, mut name: isize, start: isize, size: isize) -> isize {
    unsafe {
        let SAm = SA.offset(m);
        let (mut p2, mut p3): (isize, isize) = (0, 0);
        let _ = p2;
        for i in start..start + size {
            p2 = p3;
            p3 = g!(SA, i);
            let v = p3 & S::MAX;
            s!(SA, i, v);
            s!(SAm, v >> 1, name | (p3 & p2 & S::MIN));
            name += (p3 < 0) as isize;
        }
        name
    }
}

unsafe fn mark_distinct_lms_suffixes_32s<S: SInt>(SA: *mut S, m: isize, start: isize, size: isize) {
    unsafe {
        let (mut p2, mut p3): (isize, isize) = (0, 0);
        let _ = p2;
        for i in m + start..m + start + size {
            p2 = p3;
            p3 = g!(SA, i);
            s!(SA, i, p3 & (p2 | S::MAX));
            if p3 == 0 {
                p3 = p2;
            }
        }
    }
}

unsafe fn clamp_lms_suffixes_length_32s<S: SInt>(SA: *mut S, m: isize, start: isize, size: isize) {
    unsafe {
        let SAm = SA.offset(m);
        for i in start..start + size {
            let v = g!(SAm, i);
            s!(SAm, i, (if v < 0 { v } else { 0 }) & S::MAX);
        }
    }
}

unsafe fn renumber_and_mark_distinct_lms_suffixes_32s_4k<S: SInt>(SA: *mut S, n: isize, m: isize) -> isize {
    unsafe {
        memset0(SA.offset(m), n >> 1);
        let name = renumber_distinct_lms_suffixes_32s_4k(SA, m, 1, 0, m) - 1;
        if name < m {
            mark_distinct_lms_suffixes_32s(SA, m, 0, n >> 1);
        }
        name
    }
}

unsafe fn renumber_and_mark_distinct_lms_suffixes_32s_1k<S: SInt>(T: *const S, SA: *mut S, n: isize, m: isize) -> isize {
    unsafe {
        let SAm = SA.offset(m);
        gather_lms_suffixes_32s(T, SA, n);
        memset0(SA.offset(m), n - m - m);
        for i in n - m..n - 1 {
            s!(SAm, (*SA.offset(i)).uh(), g!(SA, i + 1) - g!(SA, i) + 1 + S::MIN);
        }
        s!(SAm, (*SA.offset(n - 1)).uh(), 1 + S::MIN);
        clamp_lms_suffixes_length_32s(SA, m, 0, n >> 1);
        let mut name = 1isize;
        let mut p = g!(SA, 0);
        let mut plen = g!(SAm, p >> 1);
        let mut pdiff = S::MIN;
        for i in 1..m {
            let q = g!(SA, i);
            let qlen = g!(SAm, q >> 1);
            let mut qdiff = S::MIN;
            if plen == qlen {
                let mut l = 0isize;
                loop {
                    if g!(T, p + l) != g!(T, q + l) {
                        break;
                    }
                    l += 1;
                    if l >= plen {
                        break;
                    }
                }
                qdiff = (S::w(l - plen)).r() & S::MIN;
            }
            s!(SAm, p >> 1, name | (pdiff & qdiff));
            name += (S::w(qdiff).r() < 0) as isize;
            p = q;
            plen = qlen;
            pdiff = qdiff;
        }
        s!(SAm, p >> 1, name | pdiff);
        name += 1;
        if name <= m {
            mark_distinct_lms_suffixes_32s(SA, m, 0, n >> 1);
        }
        name - 1
    }
}

unsafe fn renumber_unique_and_nonunique_lms_suffixes_32s<S: SInt>(T: *mut S, SA: *mut S, m: isize, mut f: isize, start: isize, size: isize) -> isize {
    unsafe {
        let SAm = SA.offset(m);
        for i in start..start + size {
            let p = g!(SA, i);
            let mut s = g!(SAm, p >> 1);
            if s < 0 {
                s!(T, p, g!(T, p) | S::MIN);
                f += 1;
                s = i + S::MIN + f;
            }
            s!(SAm, p >> 1, s - f);
        }
        f
    }
}

unsafe fn compact_unique_and_nonunique_lms_suffixes_32s<S: SInt>(SA: *mut S, m: isize, pl: &mut isize, pr: &mut isize, start: isize, size: isize) {
    unsafe {
        let (mut l, mut r) = (*pl - 1, *pr - 1);
        let mut i = m + start + size - 1;
        while i >= m + start {
            let p = g!(SA, i);
            s!(SA, l, p & S::MAX);
            l -= (S::w(p).r() < 0) as isize;
            s!(SA, r, p - 1);
            r -= (S::w(p).r() > 0) as isize;
            i -= 1;
        }
        *pl = l + 1;
        *pr = r + 1;
    }
}

unsafe fn compact_lms_suffixes_32s<S: SInt>(T: *mut S, SA: *mut S, n: isize, m: isize, fs: isize) -> isize {
    unsafe {
        let f = renumber_unique_and_nonunique_lms_suffixes_32s(T, SA, m, 0, 0, m);
        let (mut l, mut r) = (m, n + fs);
        compact_unique_and_nonunique_lms_suffixes_32s(SA, m, &mut l, &mut r, 0, n >> 1);
        std::ptr::copy_nonoverlapping(SA.offset(m - f), SA.offset(n + fs - m), f as usize);
        f
    }
}

unsafe fn merge_unique_lms_suffixes_32s<S: SInt>(T: *mut S, SA: *mut S, n: isize, m: isize, l: isize, start: isize, size: isize) {
    unsafe {
        let mut SAnm = SA.offset(n - m - 1 + l) as *const S;
        let mut tmp = (*SAnm).r();
        SAnm = SAnm.offset(1);
        let mut i = start;
        let j = start + size;
        while i < j {
            let c = g!(T, i);
            if c < 0 {
                s!(T, i, c & S::MAX);
                s!(SA, tmp, i);
                tmp = (*SAnm).r();
                SAnm = SAnm.offset(1);
                // the C advances i once more after a hit: the next position is skipped
                i += 2;
                continue;
            }
            i += 1;
        }
    }
}

unsafe fn merge_nonunique_lms_suffixes_32s<S: SInt>(SA: *mut S, n: isize, m: isize, l: isize, start: isize, size: isize) {
    unsafe {
        let mut SAnm = SA.offset(n - m - 1 + l) as *const S;
        let mut tmp = (*SAnm).r();
        SAnm = SAnm.offset(1);
        for i in start..start + size {
            if g!(SA, i) == 0 {
                s!(SA, i, tmp);
                tmp = (*SAnm).r();
                SAnm = SAnm.offset(1);
            }
        }
    }
}

unsafe fn reconstruct_compacted_lms_suffixes_32s_2k<S: SInt>(T: *mut S, SA: *mut S, n: isize, k: isize, m: isize, fs: isize, f: isize, buckets: *mut S) {
    unsafe {
        if f > 0 {
            memmove(SA.offset(n - m - 1), SA.offset(n + fs - m), f);
            count_and_gather_compacted_lms_suffixes_32s_2k(T, SA, n, k, buckets, 0, n);
            reconstruct_lms_suffixes(SA, n, m - f, 0, m - f);
            std::ptr::copy_nonoverlapping(SA, SA.offset(n - m - 1 + f), (m - f) as usize);
            memset0(SA, m);
            merge_unique_lms_suffixes_32s(T, SA, n, m, 0, 0, n);
            merge_nonunique_lms_suffixes_32s(SA, n, m, f, 0, m);
        } else {
            count_and_gather_lms_suffixes_32s_2k(T, SA, n, k, buckets, 0, n);
            reconstruct_lms_suffixes(SA, n, m, 0, m);
        }
    }
}

unsafe fn reconstruct_compacted_lms_suffixes_32s_1k<S: SInt>(T: *mut S, SA: *mut S, n: isize, m: isize, fs: isize, f: isize) {
    unsafe {
        if f > 0 {
            memmove(SA.offset(n - m - 1), SA.offset(n + fs - m), f);
            gather_compacted_lms_suffixes_32s(T, SA, n);
            reconstruct_lms_suffixes(SA, n, m - f, 0, m - f);
            std::ptr::copy_nonoverlapping(SA, SA.offset(n - m - 1 + f), (m - f) as usize);
            memset0(SA, m);
            merge_unique_lms_suffixes_32s(T, SA, n, m, 0, 0, n);
            merge_nonunique_lms_suffixes_32s(SA, n, m, f, 0, m);
        } else {
            gather_lms_suffixes_32s(T, SA, n);
            reconstruct_lms_suffixes(SA, n, m, 0, m);
        }
    }
}

unsafe fn place_lms_suffixes_interval_32s_1k<S: SInt>(T: *const S, SA: *mut S, k: isize, m: isize, buckets: *mut S) {
    unsafe {
        let mut c = k - 1;
        let mut l = g!(buckets, c);
        let mut i = m - 1;
        while i >= 0 {
            let p = g!(SA, i);
            if g!(T, p) != c {
                c = g!(T, p);
                let bc = g!(buckets, c);
                memset0(SA.offset(bc), l - bc);
                l = bc;
            }
            l -= 1;
            s!(SA, l, p);
            i -= 1;
        }
        memset0(SA, l);
    }
}

unsafe fn place_lms_suffixes_histogram_32s_6k<S: SInt>(SA: *mut S, n: isize, k: isize, mut m: isize, buckets: *const S) {
    unsafe {
        let be = buckets.offset(5 * k);
        let mut j = n;
        let mut c = k - 2;
        while c >= 0 {
            let l = g!(buckets, bi4(c, 1));
            if l > 0 {
                let i = g!(be, c);
                if j - i > 0 {
                    memset0(SA.offset(i), j - i);
                }
                j = i - l;
                m -= l;
                memmove(SA.offset(j), SA.offset(m), l);
            }
            c -= 1;
        }
        memset0(SA, j);
    }
}

unsafe fn place_lms_suffixes_histogram_32s_4k<S: SInt>(SA: *mut S, n: isize, k: isize, mut m: isize, buckets: *const S) {
    unsafe {
        let be = buckets.offset(3 * k);
        let mut j = n;
        let mut c = k - 2;
        while c >= 0 {
            let l = g!(buckets, bi2(c, 1));
            if l > 0 {
                let i = g!(be, c);
                if j - i > 0 {
                    memset0(SA.offset(i), j - i);
                }
                j = i - l;
                m -= l;
                memmove(SA.offset(j), SA.offset(m), l);
            }
            c -= 1;
        }
        memset0(SA, j);
    }
}

unsafe fn final_sorting_scan_left_to_right_32s<S: SInt>(T: *const S, SA: *mut S, ib: *mut S, start: isize, size: isize) {
    unsafe {
        let pd = 64isize;
        let mut i = start;
        let mut j = start + size - 2 * pd - 1;
        macro_rules! one {
            ($k:expr) => {{
                let mut p = g!(SA, $k);
                s!(SA, $k, p ^ S::MIN);
                if p > 0 {
                    p -= 1;
                    let b = ib.offset(g!(T, p));
                    let bv = (*b).r();
                    *b = S::w(bv + 1);
                    s!(SA, bv, p | hb::<S>(g!(T, p - (p > 0) as isize) < g!(T, p)));
                }
            }};
        }
        while i < j {
            pf(SA, i + 3 * pd);
            let s0 = g!(SA, i + 2 * pd);
            pf(T, (if s0 > 0 { s0 } else { 1 }) - 1);
            let s1 = g!(SA, i + 2 * pd + 1);
            pf(T, (if s1 > 0 { s1 } else { 1 }) - 1);
            let s2 = g!(SA, i + pd);
            if s2 > 0 {
                pf(ib, g!(T, s2 - 1));
                pf(T, s2 - 2);
            }
            let s3 = g!(SA, i + pd + 1);
            if s3 > 0 {
                pf(ib, g!(T, s3 - 1));
                pf(T, s3 - 2);
            }
            one!(i);
            one!(i + 1);
            i += 2;
        }
        j += 2 * pd + 1;
        while i < j {
            one!(i);
            i += 1;
        }
    }
}

unsafe fn final_sorting_scan_right_to_left_32s<S: SInt>(T: *const S, SA: *mut S, ib: *mut S, start: isize, size: isize) {
    unsafe {
        let pd = 64isize;
        let mut i = start + size - 1;
        let mut j = start + 2 * pd + 1;
        macro_rules! one {
            ($k:expr) => {{
                let mut p = g!(SA, $k);
                s!(SA, $k, p & S::MAX);
                if p > 0 {
                    p -= 1;
                    let b = ib.offset(g!(T, p));
                    let bv = (*b).r() - 1;
                    *b = S::w(bv);
                    s!(SA, bv, p | hb::<S>(g!(T, p - (p > 0) as isize) > g!(T, p)));
                }
            }};
        }
        while i >= j {
            pf(SA, i - 3 * pd);
            let s0 = g!(SA, i - 2 * pd);
            pf(T, (if s0 > 0 { s0 } else { 1 }) - 1);
            let s1 = g!(SA, i - 2 * pd - 1);
            pf(T, (if s1 > 0 { s1 } else { 1 }) - 1);
            let s2 = g!(SA, i - pd);
            if s2 > 0 {
                pf(ib, g!(T, s2 - 1));
                pf(T, s2 - 2);
            }
            let s3 = g!(SA, i - pd - 1);
            if s3 > 0 {
                pf(ib, g!(T, s3 - 1));
                pf(T, s3 - 2);
            }
            one!(i);
            one!(i - 1);
            i -= 2;
        }
        j -= 2 * pd + 1;
        while i >= j {
            one!(i);
            i -= 1;
        }
    }
}

unsafe fn induce_final_order_32s<S: SInt>(T: *const S, SA: *mut S, n: isize, start_b: *mut S, end_b: *mut S) {
    unsafe {
        let b = start_b.offset(g!(T, n - 1));
        let bv = (*b).r();
        *b = S::w(bv + 1);
        s!(SA, bv, (n - 1) | hb::<S>(g!(T, n - 2) < g!(T, n - 1)));
        final_sorting_scan_left_to_right_32s(T, SA, start_b, 0, n);
        final_sorting_scan_right_to_left_32s(T, SA, end_b, 0, n);
    }
}

unsafe fn main_32s_recursion<S: SInt>(T: *mut S, SA: *mut S, n: isize, k: isize, mut fs: isize, local_buffer: *mut S) {
    unsafe {
        fs = if fs < S::MAX - n { fs } else { S::MAX - n };
        let lbs = S::LOCAL_BUFFER_SIZE;
        if k > 0 && (fs / k >= 6 || lbs / k >= 6) {
            let buckets: *mut S = if lbs > fs { local_buffer } else { SA.offset(n + fs - 6 * k) };
            let m = count_and_gather_lms_suffixes_32s_4k(T, SA, n, k, buckets, 0, n);
            if m > 1 {
                memset0(SA, n - m);
                let first_lms_suffix = g!(SA, n - m);
                let left_suffixes_count = initialize_buckets_for_lms_suffixes_radix_sort_32s_6k(T, k, buckets, first_lms_suffix);
                radix_sort_lms_suffixes_32s_6k(T, SA, buckets.offset(4 * k), n - m + 1, m - 1);
                if n / 8192 < k {
                    radix_sort_set_markers_32s_6k(SA, buckets.offset(4 * k), 0, k - 1);
                }
                initialize_buckets_for_partial_sorting_32s_6k(T, k, buckets, first_lms_suffix, left_suffixes_count);
                induce_partial_order_32s_6k(T, SA, n, k, buckets, first_lms_suffix, left_suffixes_count);
                let names = if n / 8192 < k { renumber_and_mark_distinct_lms_suffixes_32s_4k(SA, n, m) } else { renumber_and_gather_lms_suffixes(SA, n, m, fs) };
                if names < m {
                    let f = if n / 8192 < k { compact_lms_suffixes_32s(T, SA, n, m, fs) } else { 0 };
                    main_32s_recursion(SA.offset(n + fs - m + f), SA, m - f, names - f, fs + n - 2 * m + f, local_buffer);
                    reconstruct_compacted_lms_suffixes_32s_2k(T, SA, n, k, m, fs, f, buckets);
                } else {
                    count_lms_suffixes_32s_2k(T, n, k, buckets);
                }
                initialize_buckets_start_and_end_32s_4k(k, buckets);
                place_lms_suffixes_histogram_32s_4k(SA, n, k, m, buckets);
                induce_final_order_32s(T, SA, n, buckets.offset(2 * k), buckets.offset(3 * k));
            } else {
                s!(SA, 0, g!(SA, n - 1));
                initialize_buckets_start_and_end_32s_6k(k, buckets);
                place_lms_suffixes_histogram_32s_6k(SA, n, k, m, buckets);
                induce_final_order_32s(T, SA, n, buckets.offset(4 * k), buckets.offset(5 * k));
            }
            return;
        }
        // the 1k variant (libsais' last one; here also in place of its 4k and 2k)
        let mut buffer: Vec<S> = Vec::new();
        let mut buckets: *mut S = if fs >= k {
            SA.offset(n + fs - k)
        } else {
            buffer.resize(k as usize, S::w(0));
            buffer.as_mut_ptr()
        };
        memset0(SA, n);
        count_suffixes_32s(T, n, k, buckets);
        initialize_buckets_end_32s_1k(k, buckets);
        let m = radix_sort_lms_suffixes_32s_1k(T, SA, n, buckets);
        if m > 1 {
            induce_partial_order_32s_1k(T, SA, n, k, buckets);
            let names = renumber_and_mark_distinct_lms_suffixes_32s_1k(T, SA, n, m);
            if names < m {
                if !buffer.is_empty() {
                    buffer = Vec::new();
                    buckets = std::ptr::null_mut();
                }
                let f = compact_lms_suffixes_32s(T, SA, n, m, fs);
                main_32s_recursion(SA.offset(n + fs - m + f), SA, m - f, names - f, fs + n - 2 * m + f, local_buffer);
                reconstruct_compacted_lms_suffixes_32s_1k(T, SA, n, m, fs, f);
                if buckets.is_null() {
                    buffer.resize(k as usize, S::w(0));
                    buckets = buffer.as_mut_ptr();
                }
            }
            count_suffixes_32s(T, n, k, buckets);
            initialize_buckets_end_32s_1k(k, buckets);
            place_lms_suffixes_interval_32s_1k(T, SA, k, m, buckets);
        }
        count_suffixes_32s(T, n, k, buckets);
        initialize_buckets_start_32s_1k(k, buckets);
        let bstart = buckets;
        let b = bstart.offset(g!(T, n - 1));
        let bv = (*b).r();
        *b = S::w(bv + 1);
        s!(SA, bv, (n - 1) | hb::<S>(g!(T, n - 2) < g!(T, n - 1)));
        final_sorting_scan_left_to_right_32s(T, SA, bstart, 0, n);
        count_suffixes_32s(T, n, k, buckets);
        initialize_buckets_end_32s_1k(k, buckets);
        final_sorting_scan_right_to_left_32s(T, SA, buckets, 0, n);
        drop(buffer);
    }
}
