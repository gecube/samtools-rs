//! kommon.c/kommon.h and mbpriv.h helpers: nucleotide tables, kom_parse_num, the hash functions, mb_log2, and the
//! floating-point operations that Apple clang fused into FMAs when it built the C (the aarch64 build fuses them the
//! same way, so its arithmetic is the oracle's bit for bit; on x86-64 the C was built without FMA, and so is this).

use std::ffi::{c_char, c_double, c_int, c_long};

pub static NT4: [u8; 256] = {
    let mut t = [4u8; 256];
    t[0] = 0;
    t[1] = 1;
    t[2] = 2;
    t[3] = 3;
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b'a' as usize] = 0;
    t[b'c' as usize] = 1;
    t[b'g' as usize] = 2;
    t[b't' as usize] = 3;
    t
};

/// kom_comp_table: complement of IUPAC letters (case kept), 0..3 to 3..0, everything else unchanged.
pub static COMP: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = i as u8;
        i += 1;
    }
    t[0] = 3;
    t[1] = 2;
    t[2] = 1;
    t[3] = 0;
    let from = b"ABCDGHKMRSTUVWYabcdghkmrstuvwy";
    let to = b"TVGHCDMKYSAABWRtvghcdmkysaabwr";
    let mut k = 0;
    while k < from.len() {
        t[from[k] as usize] = to[k];
        k += 1;
    }
    t
};

unsafe extern "C" {
    fn strtod(s: *const c_char, end: *mut *mut c_char) -> c_double;
    fn strtol(s: *const c_char, end: *mut *mut c_char, base: c_int) -> c_long;
    fn atoi(s: *const c_char) -> c_int;
    fn atol(s: *const c_char) -> c_long;
    fn atof(s: *const c_char) -> c_double;
    fn erfc(x: c_double) -> c_double;
    fn signal(sig: c_int, handler: usize) -> usize;
    fn raise(sig: c_int) -> c_int;
}

fn cstr(s: &[u8]) -> Vec<u8> {
    let mut v = s.to_vec();
    v.push(0);
    v
}

/// C atoi() on a byte string (as the C option parsing calls it).
pub fn c_atoi(s: &[u8]) -> i32 {
    let v = cstr(s);
    // SAFETY: v is NUL-terminated.
    unsafe { atoi(v.as_ptr() as *const c_char) }
}

pub fn c_atol(s: &[u8]) -> i64 {
    let v = cstr(s);
    // SAFETY: v is NUL-terminated.
    unsafe { atol(v.as_ptr() as *const c_char) as i64 }
}

pub fn c_atof(s: &[u8]) -> f64 {
    let v = cstr(s);
    // SAFETY: v is NUL-terminated.
    unsafe { atof(v.as_ptr() as *const c_char) }
}

/// strtod: the value and the number of bytes consumed.
pub fn c_strtod(s: &[u8]) -> (f64, usize) {
    let v = cstr(s);
    let mut end: *mut c_char = std::ptr::null_mut();
    // SAFETY: v is NUL-terminated; end points into v.
    let x = unsafe { strtod(v.as_ptr() as *const c_char, &mut end) };
    (x, end as usize - v.as_ptr() as usize)
}

pub fn c_strtol(s: &[u8]) -> (i64, usize) {
    let v = cstr(s);
    let mut end: *mut c_char = std::ptr::null_mut();
    // SAFETY: v is NUL-terminated; end points into v.
    let x = unsafe { strtol(v.as_ptr() as *const c_char, &mut end, 10) };
    (x as i64, end as usize - v.as_ptr() as usize)
}

pub fn c_erfc(x: f64) -> f64 {
    // SAFETY: plain libm call.
    unsafe { erfc(x) }
}

/// kom_parse_num(): a number with an optional K/M/G suffix; returns the value and the bytes consumed.
pub fn parse_num(s: &[u8]) -> (i64, usize) {
    let (mut x, mut p) = c_strtod(s);
    match s.get(p) {
        Some(b'G') | Some(b'g') => {
            x *= 1e9;
            p += 1;
        }
        Some(b'M') | Some(b'm') => {
            x *= 1e6;
            p += 1;
        }
        Some(b'K') | Some(b'k') => {
            x *= 1e3;
            p += 1;
        }
        _ => {}
    }
    ((x + 0.499) as i64, p)
}

/// Dies the way the C dies on an assertion or kom_assert: SIGABRT.
pub fn die_abort() -> ! {
    std::process::abort()
}

/// Dies by SIGSEGV with the default disposition, as the C does where it crashes (bwtgen on 9 bases, --kalloc).
pub fn die_segv() -> ! {
    die_by(11)
}

/// Dies as the C does where it divides an integer by zero (bwtgen on an empty text): x86-64 traps the division
/// (SIGFPE); arm64 does not, and the C goes on to crash with SIGSEGV.
pub fn die_div_zero() -> ! {
    die_by(if cfg!(target_arch = "x86_64") { 8 } else { 11 })
}

fn die_by(sig: c_int) -> ! {
    // SAFETY: back to SIG_DFL for the signal, then raise it.
    unsafe {
        signal(sig, 0);
        raise(sig);
    }
    std::process::abort()
}

/// SIGPIPE back to the default, so `minibwa map | head` ends like the C tool.
pub fn sigpipe_default() {
    // SAFETY: SIGPIPE (13) to SIG_DFL before any thread exists.
    unsafe {
        signal(13, 0);
    }
}

#[inline(always)]
pub fn hash64(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^= x >> 31;
    x
}

pub fn hash_str(s: &[u8]) -> u32 {
    let mut h: u32 = 2166136261;
    for &c in s {
        h ^= c as u32;
        h = h.wrapping_mul(16777619);
    }
    h
}

#[inline(always)]
pub fn splitmix64(x: &mut u64) -> u64 {
    *x = x.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

// Fused multiply-adds where the C build fused them (see the module comment).
#[inline(always)]
pub fn fmadd(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(target_arch = "aarch64")]
    {
        a.mul_add(b, c)
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        a * b + c
    }
}

/// c - a*b, rounded once on aarch64.
#[inline(always)]
pub fn fmsub(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(target_arch = "aarch64")]
    {
        (-a).mul_add(b, c)
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        c - a * b
    }
}

#[inline(always)]
pub fn fmaddf(a: f32, b: f32, c: f32) -> f32 {
    #[cfg(target_arch = "aarch64")]
    {
        a.mul_add(b, c)
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        a * b + c
    }
}

/// mb_log2(): minimap2's fast log2 approximation (valid for x >= 2).
#[inline(always)]
pub fn mb_log2(x: f32) -> f32 {
    let mut zi = x.to_bits();
    let mut log2 = (((zi >> 23) & 255) as i32 - 128) as f32;
    zi &= !(255u32 << 23);
    zi = zi.wrapping_add(127 << 23);
    let zf = f32::from_bits(zi);
    let t = fmaddf(zf, -0.34484843f32, 2.02466578f32);
    let t = fmaddf(t, zf, -0.67487759f32);
    log2 += t;
    log2
}

/// Prefetch for reading (a hint; no effect on results).
#[inline(always)]
pub fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "aarch64")]
    // SAFETY: prfm is a hint and never faults.
    unsafe {
        std::arch::asm!("prfm pldl1keep, [{0}]", in(reg) p, options(nostack, readonly, preserves_flags));
    }
    #[cfg(target_arch = "x86_64")]
    // SAFETY: prefetch is a hint and never faults.
    unsafe {
        std::arch::x86_64::_mm_prefetch(p as *const i8, std::arch::x86_64::_MM_HINT_T0);
    }
}

/// kom_roundup32
#[inline]
pub fn roundup32(mut x: u32) -> u32 {
    x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

/// Seconds since the first call (kom_realtime) and the CPU time (kom_cputime), for the [M::] lines.
pub fn realtime() -> f64 {
    use std::sync::OnceLock;
    static T0: OnceLock<std::time::Instant> = OnceLock::new();
    T0.get_or_init(std::time::Instant::now).elapsed().as_secs_f64()
}

#[repr(C)]
struct Timeval {
    sec: i64,
    usec: i32,
}

#[repr(C)]
struct Rusage {
    utime: Timeval,
    stime: Timeval,
    rest: [i64; 14],
}

unsafe extern "C" {
    fn getrusage(who: c_int, r: *mut Rusage) -> c_int;
}

fn rusage() -> Rusage {
    let mut r = Rusage { utime: Timeval { sec: 0, usec: 0 }, stime: Timeval { sec: 0, usec: 0 }, rest: [0; 14] };
    // SAFETY: r is a struct rusage-sized buffer.
    unsafe {
        getrusage(0, &mut r);
    }
    r
}

pub fn cputime() -> f64 {
    let r = rusage();
    r.utime.sec as f64 + r.stime.sec as f64 + 1e-6 * (r.utime.usec as f64 + r.stime.usec as f64)
}

pub fn peakrss() -> i64 {
    let r = rusage();
    // ru_maxrss is the first of the 14 longs after the two timevals; bytes on macOS, KiB on Linux.
    if cfg!(target_os = "linux") { r.rest[0] * 1024 } else { r.rest[0] }
}

pub fn percent_cpu() -> f64 {
    (cputime() + 1e-6) / (realtime() + 1e-6)
}

/// A path given as bytes.
pub fn os(path: &[u8]) -> &std::ffi::OsStr {
    use std::os::unix::ffi::OsStrExt;
    std::ffi::OsStr::from_bytes(path)
}
