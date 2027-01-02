//! htslib hts_expr.c (filter expressions) and sam.c bam_sym_lookup / sam_passes_filter.
//!
//! Values keep C's distinction between a NULL kstring and an empty one (`s: None` vs
//! `Some(empty)`), which decides truth and definedness. `=~` uses the platform's POSIX
//! regcomp/regexec (REG_EXTENDED | REG_NOSUB) through FFI: Rust regex engines are not POSIX
//! leftmost-longest and accept a different syntax.

use std::ffi::c_char;

use crate::bam::{BAM_FUNMAP, Header, ReadErr, Record, cigar_type};

#[derive(Clone, Default)]
pub struct Val {
    pub is_str: bool,
    pub is_true: i32,
    pub s: Option<Vec<u8>>,
    pub d: f64,
}

impl Val {
    fn exists(&self) -> bool {
        !(self.is_str && self.s.is_none()) && !(!self.is_str && self.d.is_nan())
    }
    fn exists_t(&self) -> bool {
        self.is_true != 0 || self.exists()
    }
    fn undef(&mut self) {
        if let Some(s) = self.s.as_mut() {
            s.clear();
        }
        self.is_true = 0;
        self.is_str = false;
        self.d = f64::NAN;
    }
    fn free(&mut self) {
        self.s = None;
    }
    /// ks_clear + kputs: the string becomes allocated.
    fn set_str(&mut self, v: &[u8]) {
        let s = self.s.get_or_insert_with(Vec::new);
        s.clear();
        s.extend_from_slice(v);
    }
    /// C string view (up to the first NUL), "" when NULL.
    fn cstr(&self) -> &[u8] {
        match &self.s {
            Some(s) => match s.iter().position(|&c| c == 0) {
                Some(p) => &s[..p],
                None => s,
            },
            None => b"",
        }
    }
}

#[repr(C, align(8))]
struct RegexT([u8; 256]);

unsafe extern "C" {
    fn regcomp(preg: *mut RegexT, pattern: *const c_char, cflags: i32) -> i32;
    fn regexec(preg: *const RegexT, s: *const c_char, nmatch: usize, pmatch: *mut u8, eflags: i32) -> i32;
    fn regerror(errcode: i32, preg: *const RegexT, buf: *mut c_char, size: usize) -> usize;
    fn regfree(preg: *mut RegexT);
    fn strtod(s: *const c_char, end: *mut *mut c_char) -> f64;
}

#[cfg(target_os = "macos")]
const REG_EXTENDED: i32 = 1;
#[cfg(target_os = "macos")]
const REG_NOSUB: i32 = 4;
#[cfg(not(target_os = "macos"))]
const REG_EXTENDED: i32 = 1;
#[cfg(not(target_os = "macos"))]
const REG_NOSUB: i32 = 8;
#[cfg(target_os = "macos")]
const REG_BADRPT: i32 = 13;
#[cfg(not(target_os = "macos"))]
const REG_BADRPT: i32 = 13;

const MAX_REGEX: usize = 10;

pub struct Filter {
    /// The expression, NUL-terminated and padded (htslib oversizes it for memcmp).
    s: Vec<u8>,
    curr_regex: usize,
    max_regex: usize,
    preg: Vec<Box<RegexT>>,
    depth: i32,
    /// The errno the last tag lookup that found nothing left (bam_aux_get: ENOENT, EINVAL for damaged tags), or 0: no
    /// other lookup sets it, and samtools' message about a failed read ends in it.
    pub errno: i32,
}

impl Drop for Filter {
    fn drop(&mut self) {
        for i in 0..self.max_regex {
            // SAFETY: the first max_regex entries were compiled by regcomp.
            unsafe { regfree(&mut *self.preg[i]) };
        }
    }
}

/// fp->filter (hts_set_filter_expression): the expression of `--input-fmt-option filter=EXPR`, which sam_read1, and
/// the iterators through it, apply to every record they read: a record it is not true for is passed over, and one it
/// cannot be evaluated for ends the reading with an error.
pub struct InFilter {
    f: Filter,
    /// The file's header, copied when the first record is tested (looking up a library parses it).
    h: Option<Header>,
}

impl InFilter {
    pub fn new(expr: &[u8]) -> Box<InFilter> {
        Box::new(InFilter { f: Filter::new(expr), h: None })
    }

    /// sam_read1's pass_filter for a record of a file whose header `h` gives.
    pub fn passes(&mut self, h: impl FnOnce() -> Header, b: &Record) -> Result<bool, ReadErr> {
        self.f.passes(self.h.get_or_insert_with(h), b).map_err(|()| ReadErr::Filter)
    }

    /// The errno the filter's tag lookups have left (0: none).
    pub fn errno(&self) -> i32 {
        self.f.errno
    }
}

struct Ctx<'a> {
    h: &'a mut Header,
    b: &'a Record,
    errno: i32,
}

impl Ctx<'_> {
    /// bam_aux_get, with the errno it leaves.
    fn aux_get(&mut self, tag: [u8; 2]) -> Result<Option<usize>, ()> {
        let r = self.b.aux_get(tag).map_err(|_| ());
        match r {
            Ok(Some(_)) => {}
            Ok(None) => self.errno = 2,
            Err(()) => self.errno = 22,
        }
        r
    }
}

#[inline]
fn is_valid(d: f64) -> bool {
    d.is_finite() && d > -((1i64 << 53) as f64) && d < (1i64 << 53) as f64
}

impl Filter {
    pub fn new(expr: &[u8]) -> Filter {
        let mut s = expr.to_vec();
        s.extend(std::iter::repeat_n(0u8, 101));
        Filter { s, curr_regex: 0, max_regex: 0, preg: (0..MAX_REGEX).map(|_| Box::new(RegexT([0; 256]))).collect(), depth: 0, errno: 0 }
    }

    #[inline]
    fn c(&self, i: usize) -> u8 {
        *self.s.get(i).unwrap_or(&0)
    }

    fn ws(&self, mut i: usize) -> usize {
        while self.c(i) == b' ' || self.c(i) == b'\t' {
            i += 1;
        }
        i
    }

    fn starts(&self, i: usize, lit: &[u8]) -> bool {
        self.s.get(i..i + lit.len()) == Some(lit)
    }

    /// sam_passes_filter: Ok(true/false), Err on evaluation error.
    pub fn passes(&mut self, h: &mut Header, b: &Record) -> Result<bool, ()> {
        let mut res = Val::default();
        let mut ctx = Ctx { h, b, errno: self.errno };
        let r = self.eval(&mut ctx, &mut res);
        self.errno = ctx.errno;
        if r.is_err() {
            hts_err!("[E::sam_passes_filter] Couldn't process filter expression");
            return Err(());
        }
        Ok(res.is_true != 0)
    }

    fn eval(&mut self, ctx: &mut Ctx, res: &mut Val) -> Result<(), ()> {
        self.curr_regex = 0;
        self.depth = 0;
        let mut end = 0usize;
        self.expression(ctx, 0, &mut end, res)?;
        if self.c(self.ws(end)) != 0 {
            eprintln!("Unable to parse expression at {}", String::from_utf8_lossy(&self.s[..self.s.len() - 101]));
            return Err(());
        }
        if res.is_str {
            res.is_true |= res.s.is_some() as i32;
            res.d = res.is_true as f64;
        } else if res.exists() {
            res.is_true |= (res.d != 0.0) as i32;
        }
        Ok(())
    }

    fn expression(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
        self.depth += 1;
        if self.depth > 100 {
            hts_err!("[E::expression] Expression depth too high");
            res.undef();
            return Err(());
        }
        let r = self.and_expr(ctx, str, end, res);
        self.depth -= 1;
        r
    }

    /// hts_str2dbl
    fn str2dbl(&self, start: usize, end: &mut usize, failed: &mut bool) -> f64 {
        let strtod_at = |end: &mut usize, failed: &mut bool| -> f64 {
            let p = self.s[start..].as_ptr() as *const c_char;
            let mut e: *mut c_char = std::ptr::null_mut();
            // SAFETY: self.s is NUL-terminated (101 zero bytes appended).
            let d = unsafe { strtod(p, &mut e) };
            let n = e as usize - p as usize;
            *end = start + n;
            if n == 0 {
                *failed = true;
            }
            d
        };
        let mut v = start;
        while matches!(self.c(v), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
            v += 1;
        }
        let mut neg = false;
        if self.c(v) == b'-' {
            neg = true;
            v += 1;
        } else if self.c(v) == b'+' {
            v += 1;
        }
        match self.c(v) {
            b'1'..=b'9' => {}
            b'0' if self.c(v + 1) != b'x' && self.c(v + 1) != b'X' => {}
            _ => return strtod_at(end, failed),
        }
        while self.c(v) == b'0' {
            v += 1;
        }
        let digits_start = v;
        let mut n: u64 = 0;
        let mut max_len = 15i32;
        let mut point: isize = -1;
        loop {
            max_len -= 1;
            if !(max_len != 0 && self.c(v).is_ascii_digit()) {
                break;
            }
            n = n.wrapping_mul(10).wrapping_add((self.c(v) - b'0') as u64);
            v += 1;
        }
        if max_len != 0 && self.c(v) == b'.' {
            point = (v - digits_start) as isize;
            v += 1;
            loop {
                max_len -= 1;
                if !(max_len != 0 && self.c(v).is_ascii_digit()) {
                    break;
                }
                n = n.wrapping_mul(10).wrapping_add((self.c(v) - b'0') as u64);
                v += 1;
            }
        }
        if point < 0 {
            point = (v - digits_start) as isize;
        }
        if max_len == 0 || self.c(v) == b'e' || self.c(v) == b'E' {
            return strtod_at(end, failed);
        }
        *end = v;
        const D: [f64; 22] =
            [1.0, 1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20];
        let d = n as f64 / D[(v - digits_start) as usize - point as usize];
        if neg { -d } else { d }
    }

    fn func_expr(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
        let mut func_ok: i32 = -1;
        let s = str;
        match self.c(s) {
            b'a' if self.starts(s, b"avg(") => {
                self.expression(ctx, s + 4, end, res)?;
                func_ok = if res.is_str {
                    let x = res.s.as_deref().unwrap_or(&[]);
                    let mut v = 0.0f64;
                    for &c in x {
                        v += c as f64;
                    }
                    if !x.is_empty() {
                        v /= x.len() as f64;
                    }
                    res.is_str = false;
                    res.d = v;
                    0
                } else {
                    -1
                };
            }
            b'd' if self.starts(s, b"default(") => {
                self.expression(ctx, s + 8, end, res)?;
                if self.c(*end) != b',' {
                    return Err(());
                }
                *end += 1;
                let mut val = Val::default();
                let st = self.ws(*end);
                if self.expression(ctx, st, end, &mut val).is_err() {
                    return Err(());
                }
                func_ok = 1;
                if !res.exists_t() {
                    let swap = res.s.take();
                    *res = val;
                    let _ = swap;
                }
            }
            b'e' if self.starts(s, b"exists(") => {
                self.expression(ctx, s + 7, end, res)?;
                func_ok = 1;
                let e = res.exists_t();
                res.is_true = e as i32;
                res.d = e as i32 as f64;
                res.is_str = false;
            }
            b'e' if self.starts(s, b"exp(") => {
                self.expression(ctx, s + 4, end, res)?;
                func_ok = 1;
                res.d = res.d.exp();
                res.is_str = false;
                if res.d.is_nan() {
                    res.undef();
                }
            }
            b'l' if self.starts(s, b"length(") => {
                self.expression(ctx, s + 7, end, res)?;
                func_ok = if res.is_str {
                    res.is_str = false;
                    res.d = res.s.as_ref().map(|x| x.len()).unwrap_or(0) as f64;
                    0
                } else {
                    -1
                };
            }
            b'l' if self.starts(s, b"log(") => {
                self.expression(ctx, s + 4, end, res)?;
                func_ok = 1;
                res.d = res.d.ln();
                res.is_str = false;
                if res.d.is_nan() {
                    res.undef();
                }
            }
            b'm' if self.starts(s, b"min(") || self.starts(s, b"max(") => {
                let is_min = self.starts(s, b"min(");
                self.expression(ctx, s + 4, end, res)?;
                func_ok = if res.is_str {
                    let x = res.s.as_deref().unwrap_or(&[]);
                    let v = if is_min { x.iter().min() } else { x.iter().max() };
                    res.is_str = false;
                    res.d = v.map(|&c| c as f64).unwrap_or(f64::NAN);
                    0
                } else {
                    -1
                };
            }
            b'p' if self.starts(s, b"pow(") => {
                self.expression(ctx, s + 4, end, res)?;
                func_ok = 1;
                if self.c(*end) != b',' {
                    return Err(());
                }
                *end += 1;
                let mut val = Val::default();
                let st = self.ws(*end);
                self.expression(ctx, st, end, &mut val)?;
                if !res.exists() || !val.exists() {
                    res.undef();
                } else if res.is_str || val.is_str {
                    return Err(());
                } else {
                    res.d = res.d.powf(val.d);
                    res.is_str = false;
                }
                if res.d.is_nan() {
                    res.undef();
                }
            }
            b's' if self.starts(s, b"sqrt(") => {
                self.expression(ctx, s + 5, end, res)?;
                func_ok = 1;
                res.d = res.d.sqrt();
                res.is_str = false;
                if res.d.is_nan() {
                    res.undef();
                }
            }
            _ => {}
        }
        if func_ok < 0 {
            return Err(());
        }
        let st = self.ws(*end);
        if self.c(st) != b')' {
            eprintln!("Missing ')'");
            return Err(());
        }
        *end = st + 1;
        Ok(())
    }

    fn simple_expr(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
        let str = self.ws(str);
        if self.c(str) == b'(' {
            self.expression(ctx, str + 1, end, res)?;
            let st = self.ws(*end);
            if self.c(st) != b')' {
                eprintln!("Missing ')'");
                return Err(());
            }
            *end = st + 1;
            return Ok(());
        }
        let mut fail = false;
        let d = self.str2dbl(str, end, &mut fail);
        if str != *end {
            res.is_str = false;
            res.d = d;
            return Ok(());
        }
        if self.c(str) == b'"' {
            res.is_str = true;
            let mut e = str + 1;
            let mut backslash = false;
            while self.c(e) != 0 && self.c(e) != b'"' {
                if self.c(e) == b'\\' {
                    backslash = true;
                    e += 1 + (self.c(e + 1) != 0) as usize;
                } else {
                    e += 1;
                }
            }
            let mut v = self.s[str + 1..e].to_vec();
            if backslash {
                let mut out = Vec::with_capacity(v.len());
                let mut i = 0;
                while i < v.len() {
                    let c = v[i];
                    out.push(c);
                    if c == b'\\' {
                        i += 1;
                        let n = *v.get(i).unwrap_or(&0);
                        match n {
                            b'"' => *out.last_mut().unwrap() = b'"',
                            b'\\' => *out.last_mut().unwrap() = b'\\',
                            b't' => *out.last_mut().unwrap() = b'\t',
                            b'n' => *out.last_mut().unwrap() = b'\n',
                            b'r' => *out.last_mut().unwrap() = b'\r',
                            _ => out.push(n),
                        }
                    }
                    i += 1;
                }
                v = out;
            }
            res.set_str(&v);
            if self.c(e) != b'"' {
                return Err(());
            }
            *end = e + 1;
            return Ok(());
        }
        if sym_lookup(self, ctx, str, end, res).is_ok() {
            return Ok(());
        }
        self.func_expr(ctx, str, end, res)
    }

    fn unary_expr(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
        let str = self.ws(str);
        let c = self.c(str);
        let mut err;
        if c == b'+' || c == b'-' {
            err = self.simple_expr(ctx, str + 1, end, res).is_err();
            if !res.exists() {
                res.undef();
            } else {
                err |= res.is_str;
                if c == b'-' {
                    res.d = -res.d;
                }
                res.is_true = (res.d != 0.0) as i32;
            }
        } else if c == b'!' {
            err = self.unary_expr(ctx, str + 1, end, res).is_err();
            if res.is_true != 0 {
                res.d = 0.0;
                res.is_true = 0;
            } else if !res.exists() {
                res.is_true = (res.is_true == 0) as i32;
                res.d = res.is_true as f64;
            } else if res.is_str {
                res.is_true = res.s.is_none() as i32;
                res.d = res.is_true as f64;
            } else if is_valid(res.d) {
                res.d = ((res.d as i64) == 0) as i32 as f64;
                res.is_true = (res.d != 0.0) as i32;
            } else {
                res.undef();
                err = true;
            }
            res.is_str = false;
        } else if c == b'~' {
            err = self.unary_expr(ctx, str + 1, end, res).is_err();
            if !res.exists() {
                res.undef();
            } else {
                err |= res.is_str;
                if !res.exists() {
                    res.undef();
                } else if is_valid(res.d) {
                    res.d = !(res.d as i64) as f64;
                    res.is_true = (res.d != 0.0) as i32;
                } else {
                    res.undef();
                }
            }
        } else {
            err = self.simple_expr(ctx, str, end, res).is_err();
        }
        if err { Err(()) } else { Ok(()) }
    }

    fn mul_expr(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
        self.unary_expr(ctx, str, end, res)?;
        let mut st = *end;
        let mut val = Val::default();
        while self.c(st) != 0 {
            st = self.ws(st);
            let op = self.c(st);
            if op == b'*' || op == b'/' || op == b'%' {
                self.unary_expr(ctx, st + 1, end, &mut val)?;
                if !val.exists() || !res.exists() {
                    res.undef();
                } else if val.is_str || res.is_str {
                    return Err(());
                }
            }
            if op == b'*' {
                res.d *= val.d;
            } else if op == b'/' {
                res.d /= val.d;
            } else if op == b'%' {
                if is_valid(res.d) && is_valid(val.d) && (val.d as i64) != 0 {
                    res.d = ((res.d as i64).wrapping_rem(val.d as i64)) as f64;
                } else {
                    res.undef();
                }
            } else {
                break;
            }
            res.is_true = (res.exists() && res.d != 0.0) as i32;
            st = *end;
        }
        Ok(())
    }

    fn add_expr(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
        self.mul_expr(ctx, str, end, res)?;
        let mut st = *end;
        let mut val = Val::default();
        while self.c(st) != 0 {
            st = self.ws(st);
            let op = self.c(st);
            let mut undef = false;
            if op == b'+' || op == b'-' {
                self.mul_expr(ctx, st + 1, end, &mut val)?;
                if !val.exists() || !res.exists() {
                    undef = true;
                } else if val.is_str || res.is_str {
                    return Err(());
                }
            }
            if op == b'+' {
                res.d += val.d;
            } else if op == b'-' {
                res.d -= val.d;
            } else {
                break;
            }
            if undef {
                res.undef();
            } else {
                res.is_true = (res.d != 0.0) as i32;
            }
            st = *end;
        }
        Ok(())
    }

    fn bit_expr(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val, level: u8) -> Result<(), ()> {
        // level 0: & over add_expr, 1: ^ over level 0, 2: | over level 1
        let sub = |me: &mut Self, ctx: &mut Ctx, s: usize, e: &mut usize, r: &mut Val| -> Result<(), ()> {
            if level == 0 { me.add_expr(ctx, s, e, r) } else { me.bit_expr(ctx, s, e, r, level - 1) }
        };
        sub(self, ctx, str, end, res)?;
        let mut val = Val::default();
        let mut undef = false;
        loop {
            let st = self.ws(*end);
            let c = self.c(st);
            let hit = match level {
                0 => c == b'&' && self.c(st + 1) != b'&',
                1 => c == b'^',
                _ => c == b'|' && self.c(st + 1) != b'|',
            };
            if !hit {
                break;
            }
            sub(self, ctx, st + 1, end, &mut val)?;
            if !val.exists() || !res.exists() {
                undef = true;
            } else if res.is_str || val.is_str {
                return Err(());
            } else if is_valid(res.d) && is_valid(val.d) {
                let (a, b) = (res.d as i64, val.d as i64);
                res.d = match level {
                    0 => a & b,
                    1 => a ^ b,
                    _ => a | b,
                } as f64;
                res.is_true = (res.d != 0.0) as i32;
            } else {
                res.undef();
                return Err(());
            }
        }
        if undef {
            res.undef();
        }
        Ok(())
    }

    fn cmp_expr(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
        self.bit_expr(ctx, str, end, res, 2)?;
        let st = self.ws(*end);
        let mut val = Val::default();
        let mut err = false;
        let mut done = false;
        let (c0, c1) = (self.c(st), self.c(st + 1));
        let op: Option<(usize, u8)> = if c0 == b'>' && c1 == b'=' {
            Some((2, b'g'))
        } else if c0 == b'>' {
            Some((1, b'>'))
        } else if c0 == b'<' && c1 == b'=' {
            Some((2, b'l'))
        } else if c0 == b'<' {
            Some((1, b'<'))
        } else {
            None
        };
        if let Some((n, k)) = op {
            done = true;
            err = self.cmp_expr(ctx, st + n, end, &mut val).is_err();
            if !res.exists() || !val.exists() {
                res.undef();
            } else {
                let r = if res.is_str && res.s.is_some() && val.is_str && val.s.is_some() {
                    let o = res.cstr().cmp(val.cstr());
                    match k {
                        b'g' => o.is_ge(),
                        b'>' => o.is_gt(),
                        b'l' => o.is_le(),
                        _ => o.is_lt(),
                    }
                } else {
                    !res.is_str
                        && !val.is_str
                        && match k {
                            b'g' => res.d >= val.d,
                            b'>' => res.d > val.d,
                            b'l' => res.d <= val.d,
                            _ => res.d < val.d,
                        }
                };
                res.is_true = r as i32;
                res.d = r as i32 as f64;
                res.is_str = false;
            }
        }
        if done && (!val.exists() || !res.exists()) {
            res.undef();
        }
        if err { Err(()) } else { Ok(()) }
    }

    fn eq_expr(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
        self.cmp_expr(ctx, str, end, res)?;
        let st = self.ws(*end);
        let mut err = false;
        let mut done = false;
        let mut val = Val::default();
        let (c0, c1) = (self.c(st), self.c(st + 1));
        if c0 == b'=' && c1 == b'=' || c0 == b'!' && c1 == b'=' {
            let eq = c0 == b'=';
            done = true;
            err = self.eq_expr(ctx, st + 2, end, &mut val).is_err();
            if err {
                res.is_true = 0;
                res.d = 0.0;
            } else if !res.exists() || !val.exists() {
                res.undef();
            } else {
                let r = if eq {
                    if res.is_str {
                        if res.s.is_some() && val.s.is_some() { res.cstr() == val.cstr() } else { false }
                    } else {
                        !res.is_str && !val.is_str && res.d == val.d
                    }
                } else if res.is_str {
                    if res.s.is_some() && val.s.is_some() { res.cstr() != val.cstr() } else { true }
                } else {
                    res.is_str != val.is_str || res.d != val.d
                };
                res.is_true = r as i32;
                res.d = r as i32 as f64;
            }
            res.is_str = false;
        } else if (c0 == b'=' || c0 == b'!') && c1 == b'~' {
            done = true;
            err = self.eq_expr(ctx, st + 2, end, &mut val).is_err();
            if !val.is_str || !res.is_str {
                return Err(());
            }
            if val.s.is_some() && res.s.is_some() && val.is_true >= 0 && res.is_true >= 0 {
                let mut tmp: Option<Box<RegexT>> = None;
                let use_tmp;
                if self.curr_regex >= self.max_regex {
                    let pat = val.cstr().to_vec();
                    let mut nquant = 0;
                    for &c in &pat {
                        if c == b'+' || c == b'*' || c == b'?' {
                            nquant += 1;
                            if nquant >= 5 {
                                break;
                            }
                        } else if c != b')' {
                            nquant = 0;
                        }
                    }
                    let mut cpat = pat.clone();
                    cpat.push(0);
                    use_tmp = self.curr_regex >= MAX_REGEX;
                    let preg: &mut RegexT = if use_tmp {
                        tmp = Some(Box::new(RegexT([0; 256])));
                        tmp.as_mut().unwrap()
                    } else {
                        self.max_regex += 1;
                        &mut self.preg[self.curr_regex]
                    };
                    let ec = if nquant < 5 {
                        // SAFETY: cpat is NUL-terminated; preg is a 256-byte aligned buffer.
                        unsafe { regcomp(preg, cpat.as_ptr() as *const c_char, REG_EXTENDED | REG_NOSUB) }
                    } else {
                        REG_BADRPT
                    };
                    if ec != 0 {
                        let mut eb = [0u8; 1024];
                        // SAFETY: eb has room for 1024 bytes.
                        unsafe { regerror(ec, preg, eb.as_mut_ptr() as *mut c_char, 1024) };
                        let n = eb.iter().position(|&c| c == 0).unwrap_or(1024);
                        eprintln!("Failed regex: {}", String::from_utf8_lossy(&eb[..n]));
                        if !use_tmp {
                            self.max_regex -= 1;
                        }
                        res.undef();
                        return Err(());
                    }
                } else {
                    use_tmp = false;
                }
                let mut subj = res.cstr().to_vec();
                subj.push(0);
                let preg: &RegexT = if use_tmp { tmp.as_ref().unwrap() } else { &self.preg[self.curr_regex] };
                // SAFETY: preg was compiled by regcomp; subj is NUL-terminated.
                let m = unsafe { regexec(preg, subj.as_ptr() as *const c_char, 0, std::ptr::null_mut(), 0) } == 0;
                let r = if m { c0 == b'=' } else { c0 == b'!' };
                res.is_true = r as i32;
                res.d = r as i32 as f64;
                if let Some(mut t) = tmp {
                    // SAFETY: compiled above.
                    unsafe { regfree(&mut *t) };
                }
                self.curr_regex += 1;
            } else {
                res.is_true = 0;
            }
            res.is_str = false;
        }
        if done && (!val.exists() || !res.exists()) {
            res.undef();
        }
        val.free();
        if err { Err(()) } else { Ok(()) }
    }

    fn truthy(v: &Val) -> bool {
        v.is_true != 0 || (v.is_str && v.s.is_some()) || v.d != 0.0
    }

    fn and_expr(&mut self, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
        self.eq_expr(ctx, str, end, res)?;
        loop {
            let mut val = Val::default();
            let st = self.ws(*end);
            let (c0, c1) = (self.c(st), self.c(st + 1));
            if c0 == b'&' && c1 == b'&' {
                self.eq_expr(ctx, st + 2, end, &mut val)?;
                if !res.exists_t() || !val.exists_t() {
                    res.undef();
                    res.d = 0.0;
                } else {
                    let r = Self::truthy(res) && Self::truthy(&val);
                    res.is_true = r as i32;
                    res.d = r as i32 as f64;
                    res.is_str = false;
                }
            } else if c0 == b'|' && c1 == b'|' {
                self.eq_expr(ctx, st + 2, end, &mut val)?;
                if !res.exists_t() && !val.exists_t() {
                    res.undef();
                    res.d = 0.0;
                } else if !res.exists_t() && !Self::truthy(&val) {
                    res.undef();
                    res.d = 0.0;
                } else if !val.exists_t() && !Self::truthy(res) {
                    res.undef();
                    res.d = 0.0;
                } else {
                    let r = Self::truthy(res) || Self::truthy(&val);
                    res.is_true = r as i32;
                    res.d = r as i32 as f64;
                    res.is_str = false;
                }
            } else {
                break;
            }
        }
        Ok(())
    }
}

const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// bam_sym_lookup: Err when `str` names no variable (the caller then tries functions).
fn sym_lookup(f: &Filter, ctx: &mut Ctx, str: usize, end: &mut usize, res: &mut Val) -> Result<(), ()> {
    let b = ctx.b;
    res.is_str = false;
    let m = |lit: &[u8]| f.starts(str, lit);
    let d = &b.data;
    let ncig = b.n_cigar as usize;
    let cig = |i: usize| b.cigar(i);
    match f.c(str) {
        b'c' if m(b"cigar") => {
            *end = str + 5;
            res.is_str = true;
            let mut s = Vec::new();
            if ncig > 0 {
                for i in 0..ncig {
                    crate::numfmt::put_u64(&mut s, (cig(i) >> 4) as u64);
                    s.push(b"MIDNSHP=XB??????"[(cig(i) & 0xf) as usize]);
                }
            } else {
                s.push(b'*');
            }
            res.set_str(&s);
            return Ok(());
        }
        b'e' if m(b"endpos") => {
            *end = str + 6;
            res.d = b.endpos() as f64;
            return Ok(());
        }
        b'f' if m(b"flag") => {
            let s = str + 4;
            *end = s;
            if f.c(s) != b'.' {
                res.d = b.flag as f64;
                return Ok(());
            }
            let s = s + 1;
            let names: [(&[u8], u16); 12] = [
                (b"paired", 1),
                (b"proper_pair", 2),
                (b"unmap", 4),
                (b"munmap", 8),
                (b"reverse", 16),
                (b"mreverse", 32),
                (b"read1", 64),
                (b"read2", 128),
                (b"secondary", 256),
                (b"qcfail", 512),
                (b"dup", 1024),
                (b"supplementary", 2048),
            ];
            for (n, bit) in names {
                if f.starts(s, n) {
                    *end = s + n.len();
                    res.d = (b.flag & bit) as f64;
                    return Ok(());
                }
            }
            hts_err!("[E::bam_sym_lookup] Unrecognised flag string");
            return Err(());
        }
        b'h' if m(b"hclen") => {
            let mut hclen = 0u32;
            if ncig > 0 && cig(0) & 0xf == 5 {
                hclen = cig(0) >> 4;
            }
            if ncig > 1 && cig(ncig - 1) & 0xf == 5 {
                hclen += cig(ncig - 1) >> 4;
            }
            *end = str + 5;
            res.d = hclen as f64;
            return Ok(());
        }
        b'l' if m(b"library") => {
            *end = str + 7;
            res.is_str = true;
            let lib = library(ctx);
            res.set_str(&lib);
            return Ok(());
        }
        b'm' => {
            if m(b"mapq") {
                *end = str + 4;
                res.d = b.qual as f64;
                return Ok(());
            } else if m(b"mpos") {
                *end = str + 4;
                res.d = (b.mpos + 1) as f64;
                return Ok(());
            } else if m(b"mrname") {
                *end = str + 6;
                res.is_str = true;
                let n = tid2name(ctx.h, b.mtid).unwrap_or(b"*".to_vec());
                res.set_str(&n);
                return Ok(());
            } else if m(b"mrefid") {
                *end = str + 6;
                res.d = b.mtid as f64;
                return Ok(());
            }
        }
        b'n' if m(b"ncigar") => {
            *end = str + 6;
            res.d = b.n_cigar as f64;
            return Ok(());
        }
        b'p' => {
            if m(b"pos") {
                *end = str + 3;
                res.d = (b.pos + 1) as f64;
                return Ok(());
            } else if m(b"pnext") {
                *end = str + 5;
                res.d = (b.mpos + 1) as f64;
                return Ok(());
            }
        }
        b'q' => {
            if m(b"qlen") {
                *end = str + 4;
                let mut q = 0i64;
                for i in 0..ncig {
                    if cigar_type(cig(i) & 0xf) & 1 != 0 {
                        q += (cig(i) >> 4) as i64;
                    }
                }
                res.d = q as f64;
                return Ok(());
            } else if m(b"qname") {
                *end = str + 5;
                res.is_str = true;
                let q = &d[..b.qname_len()];
                let q = match q.iter().position(|&c| c == 0) {
                    Some(p) => &q[..p],
                    None => q,
                };
                res.set_str(q);
                return Ok(());
            } else if m(b"qual") {
                *end = str + 4;
                let qo = b.qual_off();
                res.set_str(&d[qo..qo + b.l_qseq as usize]);
                res.is_str = true;
                return Ok(());
            }
        }
        b'r' => {
            if m(b"rlen") {
                *end = str + 4;
                res.d = b.cigar2rlen() as f64;
                return Ok(());
            } else if m(b"rname") {
                *end = str + 5;
                res.is_str = true;
                let n = tid2name(ctx.h, b.tid).unwrap_or(b"*".to_vec());
                res.set_str(&n);
                return Ok(());
            } else if m(b"rnext") {
                *end = str + 5;
                res.is_str = true;
                let n = tid2name(ctx.h, b.mtid).unwrap_or(b"*".to_vec());
                res.set_str(&n);
                return Ok(());
            } else if m(b"refid") {
                *end = str + 5;
                res.d = b.tid as f64;
                return Ok(());
            }
        }
        b's' => {
            if m(b"seq") {
                *end = str + 3;
                let so = b.seq_off();
                let n = b.l_qseq as usize;
                let mut s = Vec::with_capacity(n);
                for i in 0..n {
                    let byte = d[so + (i >> 1)];
                    s.push(NT16[(if i & 1 == 0 { byte >> 4 } else { byte & 0xf }) as usize]);
                }
                res.set_str(&s);
                res.is_str = true;
                return Ok(());
            } else if m(b"sclen") {
                let mut sclen = 0u32;
                let n = ncig as i64;
                let mut left = 0i64;
                if n > 0 && cig(0) & 0xf == 4 {
                    left = 0;
                    sclen += cig(0) >> 4;
                } else if n > 1 && cig(0) & 0xf == 5 && cig(1) & 0xf == 4 {
                    left = 1;
                    sclen += cig(1) >> 4;
                }
                if n - 1 > left && cig(ncig - 1) & 0xf == 4 {
                    sclen += cig(ncig - 1) >> 4;
                } else if n - 2 > left && cig(ncig - 1) & 0xf == 5 && cig(ncig - 2) & 0xf == 4 {
                    sclen += cig(ncig - 2) >> 4;
                }
                *end = str + 5;
                res.d = sclen as f64;
                return Ok(());
            }
        }
        b't' if m(b"tlen") => {
            *end = str + 4;
            res.d = b.isize as f64;
            return Ok(());
        }
        b'[' if f.c(str + 1) != 0 && f.c(str + 2) != 0 && f.c(str + 3) == b']' => {
            *end = str + 4;
            let tag = [f.c(str + 1), f.c(str + 2)];
            match ctx.aux_get(tag) {
                Ok(Some(o)) => {
                    res.is_true = 1;
                    let t = d[o];
                    let v = &d[o + 1..];
                    match t {
                        b'Z' | b'H' => {
                            res.is_str = true;
                            let n = v.iter().position(|&c| c == 0).unwrap_or(v.len());
                            res.set_str(&v[..n]);
                        }
                        b'A' => {
                            res.is_str = true;
                            res.set_str(&v[..1]);
                        }
                        b'c' => res.d = v[0] as i8 as f64,
                        b'C' => res.d = v[0] as f64,
                        b's' => res.d = i16::from_le_bytes([v[0], v[1]]) as f64,
                        b'S' => res.d = u16::from_le_bytes([v[0], v[1]]) as f64,
                        b'i' => res.d = i32::from_le_bytes([v[0], v[1], v[2], v[3]]) as f64,
                        b'I' => res.d = u32::from_le_bytes([v[0], v[1], v[2], v[3]]) as f64,
                        b'f' => res.d = f32::from_le_bytes([v[0], v[1], v[2], v[3]]) as f64,
                        b'd' => res.d = f64::from_le_bytes(v[..8].try_into().unwrap()),
                        _ => {
                            hts_err!("[E::bam_sym_lookup] Aux type '{} not yet supported by filters", t as char);
                            return Err(());
                        }
                    }
                    return Ok(());
                }
                _ => {
                    // Absent (or unreadable) tags are false strings.
                    res.is_str = true;
                    if let Some(s) = res.s.as_mut() {
                        s.clear();
                    }
                    res.d = 0.0;
                    res.is_true = 0;
                    return Ok(());
                }
            }
        }
        _ => {}
    }
    Err(())
}

/// sam_hdr_tid2name (hrecs names when parsed).
fn tid2name(h: &Header, tid: i32) -> Option<Vec<u8>> {
    if tid < 0 {
        return None;
    }
    if let Some(hr) = &h.hrecs
        && (tid as usize) < hr.refs.len()
    {
        return Some(hr.refs[tid as usize].name.clone());
    }
    h.names.get(tid as usize).cloned()
}

/// bam_get_library (sam.c): LB of the @RG whose ID is the record's RG, "" when none.
fn library(ctx: &mut Ctx) -> Vec<u8> {
    let Ok(Some(o)) = ctx.aux_get(*b"RG") else { return Vec::new() };
    let (h, b) = (&mut *ctx.h, ctx.b);
    let v = &b.data[o + 1..];
    let n = v.iter().position(|&c| c == 0).unwrap_or(v.len());
    let rg = v[..n].to_vec();
    let Ok(hr) = h.hrecs_mut() else { return Vec::new() };
    let Some(line) = hr.find_type_id(b"RG", Some(b"ID"), &rg) else { return Vec::new() };
    match hr.tag_value(line, b"LB") {
        Some(mut lb) => {
            lb.truncate(1023);
            if let Some(p) = lb.iter().position(|&c| c == 0) {
                lb.truncate(p);
            }
            lb
        }
        None => Vec::new(),
    }
}

#[allow(dead_code)]
fn _unused() {
    let _ = BAM_FUNMAP;
}
