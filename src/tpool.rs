//! A worker pool with one ordered results queue, as htslib's thread_pool.c gives each user (an `hts_tpool` with an
//! `hts_tpool_process`): jobs are dispatched in order, run on any worker, and their results are taken back in
//! dispatch order. The counters are the C's: `n_input` (queued, not started), `n_processing`, `n_output` (done, not
//! yet taken), so a reader can bound its read-ahead with the same tests as the C (`hts_tpool_process_len`, `_sz`,
//! `_empty`, the `qsize` input limit of a non-blocking dispatch).

use std::collections::{BTreeMap, VecDeque};
use crate::conc::sync::{Arc, Condvar, Mutex, MutexGuard};
use crate::conc::thread::{self, JoinHandle};

struct State<J, R> {
    input: VecDeque<(u64, J)>,
    n_processing: usize,
    output: BTreeMap<u64, R>,
    shutdown: bool,
}

struct Shared<J, R> {
    st: Mutex<State<J, R>>,
    /// Workers wait here for jobs.
    work: Condvar,
    /// The consumer waits here for its next result.
    done: Condvar,
}

impl<J, R> Shared<J, R> {
    fn lock(&self) -> MutexGuard<'_, State<J, R>> {
        self.st.lock().unwrap_or_else(|e| e.into_inner())
    }
}

pub struct Pool<J: Send + 'static, R: Send + 'static> {
    sh: Arc<Shared<J, R>>,
    workers: Vec<JoinHandle<()>>,
    next_in: u64,
    next_out: u64,
}

impl<J: Send + 'static, R: Send + 'static> Pool<J, R> {
    /// `n` workers running `f` on each job (hts_tpool_init + hts_tpool_process_init).
    pub fn new<F>(n: usize, f: F) -> Self
    where
        F: Fn(J) -> R + Send + Sync + 'static,
    {
        let sh = Arc::new(Shared {
            st: Mutex::new(State { input: VecDeque::new(), n_processing: 0, output: BTreeMap::new(), shutdown: false }),
            work: Condvar::new(),
            done: Condvar::new(),
        });
        let f = Arc::new(f);
        let workers = (0..n.max(1))
            .map(|_| {
                let sh = sh.clone();
                let f = f.clone();
                thread::spawn(move || {
                    loop {
                        let (id, job) = {
                            let mut st = sh.lock();
                            loop {
                                if let Some(j) = st.input.pop_front() {
                                    st.n_processing += 1;
                                    break j;
                                }
                                if st.shutdown {
                                    return;
                                }
                                st = sh.work.wait(st).unwrap_or_else(|e| e.into_inner());
                            }
                        };
                        let r = f(job);
                        let mut st = sh.lock();
                        st.n_processing -= 1;
                        st.output.insert(id, r);
                        drop(st);
                        sh.done.notify_all();
                    }
                })
            })
            .collect();
        Pool { sh, workers, next_in: 0, next_out: 0 }
    }

    /// hts_tpool_dispatch
    pub fn dispatch(&mut self, job: J) {
        let id = self.next_in;
        self.next_in += 1;
        self.sh.lock().input.push_back((id, job));
        self.sh.work.notify_one();
    }

    /// q->n_input: dispatched, not yet picked up by a worker.
    pub fn n_input(&self) -> usize {
        self.sh.lock().input.len()
    }

    /// hts_tpool_process_len: results waiting to be taken (q->n_output).
    pub fn n_output(&self) -> usize {
        self.sh.lock().output.len()
    }

    /// hts_tpool_process_sz: queued, running and finished.
    pub fn size(&self) -> usize {
        let st = self.sh.lock();
        st.input.len() + st.n_processing + st.output.len()
    }

    /// hts_tpool_process_empty
    pub fn is_empty(&self) -> bool {
        self.next_in == self.next_out
    }

    /// hts_tpool_next_result_wait: the next result in dispatch order; None when nothing is in flight.
    pub fn next_result_wait(&mut self) -> Option<R> {
        if self.next_out == self.next_in {
            return None;
        }
        let mut st = self.sh.lock();
        loop {
            if let Some(r) = st.output.remove(&self.next_out) {
                self.next_out += 1;
                return Some(r);
            }
            st = self.sh.done.wait(st).unwrap_or_else(|e| e.into_inner());
        }
    }
}

impl<J: Send + 'static, R: Send + 'static> Drop for Pool<J, R> {
    fn drop(&mut self) {
        {
            let mut st = self.sh.lock();
            st.shutdown = true;
            st.input.clear();
        }
        self.sh.work.notify_all();
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Pool;

    #[test]
    fn results_in_order() {
        let mut p: Pool<u64, u64> = Pool::new(4, |x| {
            std::thread::sleep(std::time::Duration::from_micros((x * 7919) % 300));
            x * x
        });
        for i in 0..200 {
            p.dispatch(i);
        }
        for i in 0..200 {
            assert_eq!(p.next_result_wait(), Some(i * i));
        }
        assert!(p.is_empty());
        assert_eq!(p.next_result_wait(), None);
    }
}

/// The pool under shuttle's schedulers (`RUSTFLAGS="--cfg shuttle" cargo test shuttle_`): results come back in
/// dispatch order, whatever the workers' order, and dropping the pool with jobs queued, running or not taken
/// ends every worker (shuttle reports a thread left blocked as a deadlock).
#[cfg(all(test, shuttle))]
mod shuttle_tests {
    use super::Pool;

    fn scenario(workers: usize, jobs: u64, take: u64) {
        let mut p: Pool<u64, u64> = Pool::new(workers, |x| x * 3 + 1);
        for i in 0..jobs {
            p.dispatch(i);
        }
        for i in 0..take {
            assert_eq!(p.next_result_wait(), Some(i * 3 + 1));
        }
        if take == jobs {
            assert!(p.is_empty());
            assert_eq!(p.next_result_wait(), None);
        }
    }

    /// Dispatches and takes interleaved, as the CRAM reader and the BGZF writer use it.
    fn interleaved(workers: usize, rounds: u64) {
        let mut p: Pool<u64, u64> = Pool::new(workers, |x| x + 100);
        let mut next = 0;
        for i in 0..rounds {
            p.dispatch(i);
            p.dispatch(i + rounds);
            // dispatch order: 0, rounds, 1, 1 + rounds, ...
            let want = if next % 2 == 0 { next / 2 } else { next / 2 + rounds };
            assert_eq!(p.next_result_wait(), Some(want + 100));
            next += 1;
        }
    }

    #[test]
    fn shuttle_pool_in_order_random() {
        shuttle::check_random(|| scenario(2, 4, 4), 3000);
    }

    #[test]
    fn shuttle_pool_in_order_pct() {
        shuttle::check_pct(|| scenario(3, 5, 5), 3000, 3);
    }

    #[test]
    fn shuttle_pool_drop_with_work_left() {
        shuttle::check_pct(|| scenario(2, 5, 2), 3000, 3);
        shuttle::check_pct(|| scenario(3, 4, 0), 3000, 3);
    }

    #[test]
    fn shuttle_pool_interleaved() {
        shuttle::check_pct(|| interleaved(2, 3), 3000, 3);
    }
}
