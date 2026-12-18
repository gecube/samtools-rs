//! Mate rescue's local Smith-Waterman (ksw2::ll_u8_core) on the Mac's GPU, with Metal: SAMTOOLS_RS_ACCEL=gpu. The
//! kernel, rescue.metal, gives ll_u8_core's score, te, qe, score2 and te2 byte for byte: it keeps the striped
//! layout's two quirks (E opens from H before the lazy F; the padded query positions enter each row's maximum).
//!
//! Pairing runs twice per batch (pe.rs RescueCtx, mapmain.rs): the collect pass writes the batch's calls straight
//! into shared memory (Arena, Fill), the GPU aligns them while the next batch maps, and the replay pass pairs with
//! its answers. The GPU works alongside the mapping only with three batches in flight (`--inflight 3`, the default);
//! with fewer it runs in step. It costs a batch more in memory, two arenas and the driver's own: about 0.6 GB at
//! `-K 50m`. Reads over QLEN_MAX bases, and every call without a Metal device or elsewhere than macOS, align on the
//! CPU. The output, stderr and exit status are the CPU's; only the `[M::...]` progress lines, which the writer thread
//! and the mapping print, can interleave otherwise, as they already do from one run of the CPU code to the next.

/// Longest query the kernel takes (16 lanes of SLEN_MAX positions); longer reads align on the CPU.
pub const QLEN_MAX: i32 = 160;


/// One alignment; must match struct Task in rescue.metal.
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct Task {
    pub q_off: u32,
    pub t_off: u32,
    pub qlen: u16,
    pub tlen: u16,
    pub minsc: u16,
    pub pad: u16,
}

/// A batch's tasks being written by the pairing threads, straight into the arena's shared memory: each call takes
/// its bytes and its task index with an atomic add, and a call that does not fit is left to the CPU (the counts go
/// on, so the next batch gets room for it).
pub struct Fill {
    seq: *mut u8,
    task: *mut Task,
    cap_seq: usize,
    cap_task: usize,
    pub(crate) n_seq: std::sync::atomic::AtomicUsize,
    pub(crate) n_task: std::sync::atomic::AtomicUsize,
}

// SAFETY: the threads write disjoint ranges, which the atomic adds hand out.
unsafe impl Send for Fill {}
unsafe impl Sync for Fill {}

impl Fill {
    /// Nothing to fill: every call aligns on the CPU.
    pub fn none() -> Fill {
        Fill { seq: std::ptr::null_mut(), task: std::ptr::null_mut(), cap_seq: 0, cap_task: 0, n_seq: 0.into(), n_task: 0.into() }
    }

    /// Records a call (the query, then the window): its task index, or None if the arena is full.
    pub fn add(&self, q: &[u8], t: &[u8], minsc: u16) -> Option<u32> {
        use std::sync::atomic::Ordering::Relaxed;
        let len = q.len() + t.len();
        let off = self.n_seq.fetch_add(len, Relaxed);
        if off + len > self.cap_seq {
            return None;
        }
        let k = self.n_task.fetch_add(1, Relaxed);
        if k >= self.cap_task {
            return None;
        }
        // SAFETY: off..off + len and task k are this call's alone, and within the arena's buffers.
        unsafe {
            std::ptr::copy_nonoverlapping(q.as_ptr(), self.seq.add(off), q.len());
            std::ptr::copy_nonoverlapping(t.as_ptr(), self.seq.add(off + q.len()), t.len());
            let t_off = (off + q.len()) as u32;
            *self.task.add(k) = Task { q_off: off as u32, t_off, qlen: q.len() as u16, tlen: t.len() as u16, minsc, pad: 0 };
        }
        Some(k as u32)
    }

    /// The tasks written (calls that did not fit are not among them), and the bytes and tasks the batch wanted.
    pub fn counts(&self) -> (usize, usize, usize) {
        use std::sync::atomic::Ordering::Relaxed;
        let (s, t) = (self.n_seq.load(Relaxed), self.n_task.load(Relaxed));
        (t.min(self.cap_task), s, t)
    }
}

/// SAMTOOLS_RS_ACCEL names gpu. Not `all`: the GPU costs a batch more in memory, which a Mac short of memory pays
/// for in time. The minibwa binary reads the variable itself (src/accel.rs is the samtools binary's).
pub fn wanted() -> bool {
    std::env::var("SAMTOOLS_RS_ACCEL").is_ok_and(|v| v.split(',').any(|n| n.trim().eq_ignore_ascii_case("gpu")))
}

#[cfg(target_os = "macos")]
mod imp {
    use super::{Fill, Task, QLEN_MAX};
    use objc2::rc::Retained;
    use objc2::runtime::ProtocolObject;
    use objc2_foundation::NSString;
    use objc2_metal::{
        MTLBuffer, MTLCommandBuffer, MTLCommandEncoder, MTLCommandQueue, MTLComputeCommandEncoder, MTLComputePipelineState,
        MTLCreateSystemDefaultDevice, MTLDevice, MTLLibrary, MTLResourceOptions, MTLSize,
    };
    use std::ffi::c_void;
    use std::ptr::NonNull;

    const SRC: &str = include_str!("rescue.metal");

    type Buf = Retained<ProtocolObject<dyn MTLBuffer>>;

    pub struct Gpu {
        device: Retained<ProtocolObject<dyn MTLDevice>>,
        queue: Retained<ProtocolObject<dyn MTLCommandQueue>>,
        pipeline: Retained<ProtocolObject<dyn MTLComputePipelineState>>,
        mat: Buf,
        gapo: i32,
        gape: i32,
    }

    /// A batch's buffers, shared with the GPU and kept from batch to batch: the tasks, their sequences (the kernel
    /// turns the targets into row maxima), the order they run in, the answers.
    pub struct Arena {
        task: Option<Buf>,
        seq: Option<Buf>,
        ord: Option<Buf>,
        out: Option<Buf>,
        n_task: usize,
        cnt: Vec<u32>,
    }

    /// A batch the GPU is aligning.
    pub struct Job {
        cmd: Retained<ProtocolObject<dyn MTLCommandBuffer>>,
        arena: Arena,
    }

    fn shared() -> MTLResourceOptions {
        MTLResourceOptions::StorageModeShared
    }

    /// buf, or a new one if it holds fewer than len bytes.
    fn ensure(device: &ProtocolObject<dyn MTLDevice>, buf: &mut Option<Buf>, len: usize) -> Option<()> {
        if buf.as_ref().is_none_or(|b| b.length() < len) {
            *buf = None;
            *buf = Some(device.newBufferWithLength_options(len.max(1 << 14), shared())?);
        }
        Some(())
    }

    impl Arena {
        pub fn new() -> Arena {
            Arena { task: None, seq: None, ord: None, out: None, n_task: 0, cnt: Vec::new() }
        }

        /// Room for cap_task tasks of cap_seq bytes in all, for the pairing threads to fill (Fill::none if the
        /// buffers cannot be had).
        pub fn fill(&mut self, gpu: &Gpu, cap_task: usize, cap_seq: usize) -> Fill {
            let cap_seq = cap_seq.min(u32::MAX as usize);
            let d = &*gpu.device;
            let ok = ensure(d, &mut self.task, cap_task * std::mem::size_of::<Task>()).is_some()
                && ensure(d, &mut self.seq, cap_seq).is_some()
                && ensure(d, &mut self.ord, cap_task * 4).is_some()
                && ensure(d, &mut self.out, cap_task * 20).is_some();
            self.n_task = 0;
            match (&self.task, &self.seq) {
                (Some(t), Some(s)) if ok => Fill {
                    seq: s.contents().as_ptr() as *mut u8,
                    task: t.contents().as_ptr() as *mut Task,
                    cap_seq,
                    cap_task,
                    n_seq: 0.into(),
                    n_task: 0.into(),
                },
                _ => Fill::none(),
            }
        }

        /// The batch has n tasks, written through fill.
        pub fn set_tasks(&mut self, n: usize) {
            self.n_task = n;
        }
    }

    impl Gpu {
        /// The device and the kernel compiled for it (about 0.4 s); None without a Metal device.
        pub fn new(mat: &[i8; 25], gapo: i32, gape: i32) -> Option<Gpu> {
            let device = MTLCreateSystemDefaultDevice()?;
            let src = NSString::from_str(&format!("#define SLEN_MAX {}\n{}", QLEN_MAX / 16, SRC));
            let lib = device.newLibraryWithSource_options_error(&src, None).ok()?;
            let func = lib.newFunctionWithName(&NSString::from_str("rescue_sw"))?;
            let pipeline = device.newComputePipelineStateWithFunction_error(&func).ok()?;
            let queue = device.newCommandQueue()?;
            let mut m = [0i8; 32];
            m[..25].copy_from_slice(mat);
            let len = m.len();
            // SAFETY: m is len readable bytes, copied by Metal before this returns.
            let mat = unsafe { device.newBufferWithBytes_length_options(NonNull::new(m.as_mut_ptr() as *mut c_void)?, len, shared())? };
            Some(Gpu { device, queue, pipeline, mat, gapo, gape })
        }

        /// Starts aligning the arena's tasks (filled by Arena::fill) and returns at once; the arena back if the GPU
        /// cannot start.
        pub fn submit(&self, mut a: Arena) -> Result<Job, Arena> {
            let n = a.n_task;
            if n == 0 || n > u32::MAX as usize / 16 {
                return Err(a);
            }
            let (Some(tbuf), Some(sbuf), Some(obuf), Some(out)) = (&a.task, &a.seq, &a.ord, &a.out) else {
                return Err(a);
            };
            // SAFETY: fill made the buffers this large, and set_tasks no larger; the GPU does not touch them until commit.
            let (task, ord) = unsafe {
                (
                    std::slice::from_raw_parts(tbuf.contents().as_ptr() as *const Task, n),
                    std::slice::from_raw_parts_mut(obuf.contents().as_ptr() as *mut u32, n),
                )
            };
            // the tasks run by target length (counting sort), so that alignments of like length share a SIMD-group
            let max_t = task.iter().map(|t| t.tlen as usize).max().unwrap_or(0);
            a.cnt.clear();
            a.cnt.resize(max_t + 2, 0);
            for t in task {
                a.cnt[t.tlen as usize + 1] += 1;
            }
            for i in 0..=max_t {
                a.cnt[i + 1] += a.cnt[i];
            }
            for (i, t) in task.iter().enumerate() {
                let c = &mut a.cnt[t.tlen as usize];
                ord[*c as usize] = i as u32;
                *c += 1;
            }
            let Some(cmd) = self.queue.commandBuffer() else { return Err(a) };
            let Some(enc) = cmd.computeCommandEncoder() else { return Err(a) };
            let params: [i32; 4] = [self.gapo, self.gape, n as i32, 0];
            enc.setComputePipelineState(&self.pipeline);
            // SAFETY: the buffers match the kernel's arguments, and the Job keeps them until the GPU is done.
            unsafe {
                enc.setBuffer_offset_atIndex(Some(sbuf), 0, 0);
                enc.setBuffer_offset_atIndex(Some(tbuf), 0, 1);
                enc.setBytes_length_atIndex(NonNull::new(params.as_ptr() as *mut c_void).unwrap(), 16, 2);
                enc.setBuffer_offset_atIndex(Some(&self.mat), 0, 3);
                enc.setBuffer_offset_atIndex(Some(out), 0, 4);
                enc.setBuffer_offset_atIndex(Some(obuf), 0, 5);
            }
            let threads = (n * 16).div_ceil(32) * 32;
            let tg = self.pipeline.maxTotalThreadsPerThreadgroup().min(256);
            enc.dispatchThreads_threadsPerThreadgroup(MTLSize { width: threads, height: 1, depth: 1 }, MTLSize { width: tg, height: 1, depth: 1 });
            enc.endEncoding();
            cmd.commit();
            Ok(Job { cmd, arena: a })
        }
    }

    impl Job {
        /// Waits for the batch: the arena, and whether the GPU gave its answers (Arena::results).
        pub fn wait(self) -> (Arena, bool) {
            self.cmd.waitUntilCompleted();
            if self.cmd.error().is_some() {
                return (self.arena, false);
            }
            (self.arena, true)
        }
    }

    impl Arena {
        /// The answers of the last batch run, in the tasks' order: score, te, qe, score2, te2.
        pub fn results(&self) -> &[[i32; 5]] {
            match &self.out {
                // SAFETY: the kernel wrote n_task answers, and the GPU is done with the buffer.
                Some(o) if self.n_task > 0 => unsafe { std::slice::from_raw_parts(o.contents().as_ptr() as *const [i32; 5], self.n_task) },
                _ => &[],
            }
        }
    }
}

#[cfg(not(target_os = "macos"))]
mod imp {
    use super::Fill;

    pub struct Gpu;
    pub struct Job;
    pub struct Arena;

    impl Arena {
        pub fn new() -> Arena {
            Arena
        }
        pub fn fill(&mut self, _gpu: &Gpu, _cap_task: usize, _cap_seq: usize) -> Fill {
            Fill::none()
        }
        pub fn set_tasks(&mut self, _n: usize) {}
        pub fn results(&self) -> &[[i32; 5]] {
            &[]
        }
    }

    impl Gpu {
        pub fn new(_mat: &[i8; 25], _gapo: i32, _gape: i32) -> Option<Gpu> {
            None
        }
        pub fn submit(&self, a: Arena) -> Result<Job, Arena> {
            Err(a)
        }
    }

    impl Job {
        pub fn wait(self) -> (Arena, bool) {
            (Arena, false)
        }
    }
}

pub use imp::{Arena, Gpu, Job};

#[cfg(all(test, target_os = "macos"))]
mod tests {
    use super::*;
    use crate::ksw2;

    fn rng(s: &mut u64) -> u64 {
        crate::util::splitmix64(s)
    }

    /// A rescue call: a query of 1..=QLEN_MAX bases and a window holding up to two mutated copies of it (so that
    /// score2 has something to find), with a few Ns.
    fn call(s: &mut u64) -> (Vec<u8>, Vec<u8>, u16) {
        let edge = [1, 2, 15, 16, 17, 31, 32, 33, 150, 151, 159, 160];
        let ql = if rng(s) % 4 == 0 { edge[(rng(s) % edge.len() as u64) as usize] } else { 1 + (rng(s) % QLEN_MAX as u64) as usize };
        let tl = if rng(s) % 8 == 0 { 1 + (rng(s) % 40) as usize } else { ql + (rng(s) % 1400) as usize };
        let base = |s: &mut u64| if rng(s) % 60 == 0 { 4 } else { (rng(s) % 4) as u8 };
        let (q, mut t): (Vec<u8>, Vec<u8>) = if rng(s) % 3 == 0 {
            // tandem repeats: rows of equal maxima, the ties score2 and te2 depend on
            let unit: Vec<u8> = (0..1 + rng(s) % 6).map(|_| (rng(s) % 4) as u8).collect();
            let rep = |n: usize, s: &mut u64| (0..n).map(|i| if rng(s) % 40 == 0 { base(s) } else { unit[i % unit.len()] }).collect();
            (rep(ql, s), rep(tl, s))
        } else {
            ((0..ql).map(|_| base(s)).collect(), (0..tl).map(|_| base(s)).collect())
        };
        for _ in 0..(rng(s) % 3) {
            let at = (rng(s) % tl as u64) as usize;
            let rate = 2 + rng(s) % 30;
            let mut k = at;
            for &c in &q {
                if k >= tl {
                    break;
                }
                match rng(s) % (rate * 3) {
                    0 => continue,  // a deletion from the window
                    1 => k += 1,    // an insertion
                    2 => t[k] = base(s),
                    _ => t[k] = c,
                }
                k += 1;
            }
        }
        (q, t, (10 + rng(s) % 30) as u16)
    }

    /// Random rescue calls, in batches through one arena that has to grow: the GPU gives ksw2::ll_u8_core's score,
    /// te, qe, score2 and te2, with the defaults' scoring (pe.rs matesw_scoring) and another.
    #[test]
    fn gpu_matches_ll_u8_core() {
        let mut s = 0x5eed_u64;
        for (a, b, b_ts, gapo, gape) in [(1i8, 4i8, 4i8, 6, 1), (1, 3, 1, 5, 2)] {
            let mut mat = [0i8; 25];
            ksw2::gen_nt4_mat(&mut mat, a, b, b_ts, 1, 0);
            let Some(gpu) = Gpu::new(&mat, gapo, gape) else {
                eprintln!("no Metal device: the GPU test does nothing");
                return;
            };
            let mut arena = Arena::new();
            for n in [1, 200, 3000, 50] {
                let calls: Vec<_> = (0..n).map(|_| call(&mut s)).collect();
                let len: usize = calls.iter().map(|(q, t, _)| q.len() + t.len()).sum();
                let fill = arena.fill(&gpu, n, len);
                for (k, (q, t, minsc)) in calls.iter().enumerate() {
                    assert_eq!(fill.add(q, t, *minsc), Some(k as u32));
                }
                assert_eq!(fill.add(&[0], &[0], 10), None, "the arena is full");
                arena.set_tasks(fill.counts().0);
                let Ok(job) = gpu.submit(arena) else { panic!("submit") };
                let (a, ok) = job.wait();
                assert!(ok, "the GPU failed");
                let res = a.results();
                assert_eq!(res.len(), n);
                for (k, (q, t, minsc)) in calls.iter().enumerate() {
                    let mut qp = ksw2::ll_qinit(1, q.len() as i32, q, 5, &mat);
                    let r = ksw2::ll_u8_core(&mut qp, t.len() as i32, t, gapo, gape, ksw2::LL_SUBO | *minsc as i32);
                    assert_eq!(res[k], [r.score, r.te, r.qe, r.score2, r.te2], "call {k} of {n}: qlen {}, tlen {}, minsc {minsc}", q.len(), t.len());
                }
                arena = a;
            }
        }
    }
}
