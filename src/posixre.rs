//! POSIX extended regular expressions with submatches, through the platform's regcomp/regexec (as htslib and
//! samtools use them for read-name parsing).

use std::ffi::{CString, c_char};

#[repr(C, align(8))]
struct RegexT([u8; 256]);

// regoff_t is the platform's: off_t (64-bit) in macOS libc, int (32-bit) in glibc. With 64-bit fields on Linux,
// regexec's offsets landed in the wrong halves and markdup's barcodes and import's UMIs were cut wrong.
#[cfg(all(target_os = "linux", target_env = "gnu"))]
type RegOff = i32;
#[cfg(not(all(target_os = "linux", target_env = "gnu")))]
type RegOff = i64;

#[repr(C)]
#[derive(Clone, Copy)]
struct RegMatch {
    rm_so: RegOff,
    rm_eo: RegOff,
}

#[allow(clashing_extern_declarations)]
unsafe extern "C" {
    fn regcomp(preg: *mut RegexT, pattern: *const c_char, cflags: i32) -> i32;
    fn regexec(preg: *const RegexT, s: *const c_char, nmatch: usize, pmatch: *mut RegMatch, eflags: i32) -> i32;
    fn regfree(preg: *mut RegexT);
}

const REG_EXTENDED: i32 = 1;

pub struct Re(Box<RegexT>);

// SAFETY: a compiled regex_t is only read by regexec.
unsafe impl Send for Re {}
unsafe impl Sync for Re {}

impl Re {
    pub fn new(pattern: &[u8]) -> Option<Re> {
        let p = CString::new(pattern.to_vec()).ok()?;
        let mut r = Box::new(RegexT([0; 256]));
        // SAFETY: r is a buffer at least as large as regex_t; p is NUL-terminated.
        if unsafe { regcomp(&mut *r, p.as_ptr(), REG_EXTENDED) } != 0 {
            return None;
        }
        Some(Re(r))
    }

    /// Submatch offsets (start, end; -1 when unset) for groups 0..n, or None when there is no match.
    pub fn exec(&self, s: &[u8], n: usize) -> Option<Vec<(i64, i64)>> {
        let mut buf = Vec::with_capacity(s.len() + 1);
        buf.extend(s.iter().copied().take_while(|&c| c != 0));
        buf.push(0);
        let mut m = vec![RegMatch { rm_so: -1, rm_eo: -1 }; n.max(1)];
        // SAFETY: compiled regex; NUL-terminated subject; m holds n entries.
        let r = unsafe { regexec(&*self.0, buf.as_ptr() as *const c_char, n, m.as_mut_ptr(), 0) };
        if r != 0 {
            return None;
        }
        Some(m.iter().take(n).map(|x| (x.rm_so as i64, x.rm_eo as i64)).collect())
    }
}

impl Drop for Re {
    fn drop(&mut self) {
        // SAFETY: compiled by regcomp.
        unsafe { regfree(&mut *self.0) }
    }
}
