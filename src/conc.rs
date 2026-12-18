//! The threads, locks and channels of the threaded code: std's, or under `--cfg shuttle` shuttle's, which run the
//! same code under many schedules and report a deadlock or a failed assertion with the schedule that led to it.
//! Tests only: `RUSTFLAGS="--cfg shuttle" cargo test shuttle_`. Nothing else changes between the two.

#[cfg(not(shuttle))]
pub use std::{sync, thread};

#[cfg(shuttle)]
pub use shuttle::{sync, thread};

/// A file or folder a shuttle test makes under the temp dir, removed when the test ends, passed or not.
#[cfg(all(test, shuttle))]
pub struct TmpPath(pub std::path::PathBuf);

#[cfg(all(test, shuttle))]
impl Drop for TmpPath {
    fn drop(&mut self) {
        let _ = if self.0.is_dir() { std::fs::remove_dir_all(&self.0) } else { std::fs::remove_file(&self.0) };
    }
}
