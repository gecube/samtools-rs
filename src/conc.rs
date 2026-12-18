//! The threads, locks and channels of the threaded code: std's, or under `--cfg shuttle` (tests only, `make
//! shuttle`) shuttle's, which run the same code under many schedules and report a deadlock or a failed assertion
//! with the schedule that led to it. Nothing else changes between the two.

#[cfg(not(shuttle))]
pub use std::{sync, thread};

#[cfg(shuttle)]
pub use shuttle::{sync, thread};
