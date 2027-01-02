//! htslib's log level and its warning line (hts_verbose, hts_log): shared by the samtools tree and minibwa's
//! `--rs-fixmate` (which parses, fixes and writes BAM records with the samtools code), so it needs nothing else.

use std::cell::Cell;
use std::sync::atomic::{AtomicI32, Ordering};

/// htslib's hts_verbose: 3 (HTS_LOG_WARNING) by default, set by `--verbosity` (sam_global_opt) and by quickcheck (0).
static HTS_VERBOSE: AtomicI32 = AtomicI32::new(3);

thread_local! {
    /// Set while this thread is in `quietly`.
    static QUIET: Cell<bool> = const { Cell::new(false) };
}

pub fn set_log_level(level: i32) {
    HTS_VERBOSE.store(level, Ordering::Relaxed);
}

/// Runs `f` with nothing logged by this thread, for work whose failures are found again, and reported, where the C does
/// that work.
pub fn quietly<T>(f: impl FnOnce() -> T) -> T {
    let before = QUIET.replace(true);
    let r = f();
    QUIET.set(before);
    r
}

/// hts_log's `severity <= hts_verbose`, and `hts_get_log_level() >= n`: the level is an enum (unsigned), so a
/// negative `--verbosity` lets everything through. 1 error, 2 samtools' notes, 3 warning, 4 info.
pub fn log_enabled(severity: i32) -> bool {
    if QUIET.get() {
        return false;
    }
    let v = HTS_VERBOSE.load(Ordering::Relaxed);
    v < 0 || severity <= v
}

/// hts_log_warning: "[W::FUNC] MSG" on stderr, at the default log level.
pub fn hts_log_warning(func: &str, msg: &str) {
    hts_warn!("[W::{func}] {msg}");
}

unsafe extern "C" {
    fn strerror(errnum: i32) -> *const std::ffi::c_char;
}

/// perror(prefix) for a given errno, as the platform's libc words it.
pub fn perror(prefix: &str, errno: i32) {
    // SAFETY: strerror returns a NUL-terminated string that stays valid until the next call; it is copied at once.
    let msg = unsafe { std::ffi::CStr::from_ptr(strerror(errno)) }.to_string_lossy().into_owned();
    eprintln!("{prefix}: {msg}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quiet_only_in_its_own_thread() {
        // severity 0 passes at every level another test may have set
        quietly(|| {
            assert!(!log_enabled(0));
            assert!(std::thread::spawn(|| log_enabled(0)).join().unwrap());
            quietly(|| ());
            assert!(!log_enabled(0));
        });
        assert!(log_enabled(0));
    }
}
