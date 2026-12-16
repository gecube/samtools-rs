//! Number formatting as htslib/libc print it: integers (kputw/kputuw/kputll), C printf "%g" and
//! htslib's kputd (used for B:f array elements).

#[inline]
pub fn put_u64(out: &mut Vec<u8>, mut v: u64) {
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    out.extend_from_slice(&buf[i..]);
}

#[inline]
pub fn put_i64(out: &mut Vec<u8>, v: i64) {
    if v < 0 {
        out.push(b'-');
        put_u64(out, v.unsigned_abs());
    } else {
        put_u64(out, v as u64);
    }
}

unsafe extern "C" {
    fn snprintf(buf: *mut u8, n: usize, fmt: *const u8, ...) -> i32;
}

/// findings/noodles-sam-float-format.md
/// C printf("%g", d), through the platform libc as htslib's ksprintf does: macOS libc (gdtoa)
/// keeps a trailing zero after a round-half-even tie ("%g" of 5312405 is "5.31240e+06"), which a
/// pure-Rust %g would not reproduce.
pub fn put_g(out: &mut Vec<u8>, d: f64) {
    let mut b = [0u8; 64];
    // SAFETY: the buffer is 64 bytes; "%g" of a double never needs more than ~16 bytes.
    let n = unsafe { snprintf(b.as_mut_ptr(), b.len(), c"%g".as_ptr().cast(), d) };
    out.extend_from_slice(&b[..(n.max(0) as usize).min(b.len() - 1)]);
}

/// C printf("%.2f", d) through libc (flagstat percentages).
pub fn fmt_2f(d: f64) -> String {
    let mut b = [0u8; 400];
    // SAFETY: "%.2f" of a double is at most ~312 bytes.
    let n = unsafe { snprintf(b.as_mut_ptr(), b.len(), c"%.2f".as_ptr().cast(), d) };
    String::from_utf8_lossy(&b[..(n.max(0) as usize).min(b.len() - 1)]).into_owned()
}

/// C printf of one double with the given format (one conversion: "%.3g", "%7.2f", ...) through libc.
pub fn c_fmt(fmt: &std::ffi::CStr, d: f64) -> String {
    let mut b = [0u8; 400];
    // SAFETY: the format takes exactly one double; a fixed-point double is at most ~312 bytes plus the width.
    let n = unsafe { snprintf(b.as_mut_ptr(), b.len(), fmt.as_ptr().cast(), d) };
    String::from_utf8_lossy(&b[..(n.max(0) as usize).min(b.len() - 1)]).into_owned()
}

/// htslib kstring.c kputd(): fast %g-like formatting with its own rounding.
pub fn put_kputd(out: &mut Vec<u8>, mut d: f64) {
    if d == 0.0 {
        out.extend_from_slice(if d.is_sign_negative() { b"-0" } else { b"0" });
        return;
    }
    if d < 0.0 {
        out.push(b'-');
        d = -d;
    }
    if !(d >= 0.0001 && d <= 999999.0) {
        put_g(out, d);
        return;
    }
    let mut buf = [0u8; 21];
    let mut cp: usize = 20;
    let i: u32;
    // C: uint32_t i = rint(x); rint rounds half to even in the default rounding mode.
    let r = |x: f64| x.round_ties_even() as u32;
    if d < 0.001 {
        i = r(d * 1000000000.0);
        cp -= 1;
    } else if d < 0.01 {
        i = r(d * 100000000.0);
        cp -= 2;
    } else if d < 0.1 {
        i = r(d * 10000000.0);
        cp -= 3;
    } else if d < 1.0 {
        i = r(d * 1000000.0);
        cp -= 4;
    } else if d < 10.0 {
        i = r(d * 100000.0);
        cp -= 5;
    } else if d < 100.0 {
        i = r(d * 10000.0);
        cp -= 6;
    } else if d < 1000.0 {
        i = r(d * 1000.0);
        cp -= 7;
    } else if d < 10000.0 {
        i = r(d * 100.0);
        cp -= 8;
    } else if d < 100000.0 {
        i = r(d * 10.0);
        cp -= 9;
    } else {
        i = r(d);
        cp -= 10;
    }
    let mut i = i;
    let dig2 = |v: u32| [b'0' + (v / 10) as u8, b'0' + (v % 10) as u8];
    cp -= 2;
    buf[cp..cp + 2].copy_from_slice(&dig2(i % 100));
    i /= 100;
    cp -= 2;
    buf[cp..cp + 2].copy_from_slice(&dig2(i % 100));
    i /= 100;
    cp -= 2;
    buf[cp..cp + 2].copy_from_slice(&dig2(i % 100));
    if i >= 100 {
        cp -= 1;
        buf[cp] = b'0' + (i / 100) as u8;
    }
    let mut p = 20 - cp as i32;
    let mut ep: usize;
    if p <= 10 {
        ep = cp + 5;
        while p < 10 {
            cp -= 1;
            buf[cp] = b'0';
            p += 1;
        }
        cp -= 1;
        buf[cp] = b'.';
        cp -= 1;
        buf[cp] = b'0';
    } else {
        cp -= 1;
        let mut xp = cp;
        ep = cp + 6;
        while p > 10 {
            buf[xp] = buf[xp + 1];
            xp += 1;
            p -= 1;
        }
        buf[xp] = b'.';
    }
    while buf[ep] == b'0' && ep > cp {
        ep -= 1;
    }
    if buf[ep] != 0 && buf[ep] != b'.' {
        ep += 1;
    }
    out.extend_from_slice(&buf[cp..ep]);
}



unsafe extern "C" {
    #[link_name = "strtod"]
    fn libc_strtod(s: *const std::ffi::c_char, end: *mut *mut std::ffi::c_char) -> f64;
}

/// C strtod on a byte slice (stops at the first byte it cannot use): the value and the bytes consumed.
pub fn c_strtod(s: &[u8]) -> (f64, usize) {
    let n = s.iter().take(400).position(|&c| c == b'\t' || c == 0).unwrap_or(s.len().min(400));
    let mut buf = Vec::with_capacity(n + 1);
    buf.extend_from_slice(&s[..n]);
    buf.push(0);
    let mut end: *mut std::ffi::c_char = std::ptr::null_mut();
    // SAFETY: buf is NUL-terminated; end points into it.
    let v = unsafe { libc_strtod(buf.as_ptr() as *const std::ffi::c_char, &mut end) };
    let used = (end as usize).wrapping_sub(buf.as_ptr() as usize);
    (v, used.min(n))
}
