//! minibwa on the Mac's GPU, with Metal (SAMTOOLS_RS_ACCEL=gpu: both below; gpu-rescue or gpu-extd2: one of them).
//!
//! The seed extension (ksw2::extd2, D2Gpu): extd2.metal gives its answers byte for byte, CIGAR included. The mapping
//! records each batch's calls in a first pass (align.rs D2Mode, mapmain.rs d2_start), the GPU computes them as one job
//! while the next batch's first pass runs, and a second pass finishes the reads with the answers (docs/GENACGT.md).
//!
//! Mate rescue's local Smith-Waterman (ksw2::ll_u8_core) on the Mac's GPU: SAMTOOLS_RS_ACCEL=gpu-rescue. The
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

/// SAMTOOLS_RS_ACCEL names gpu (both), gpu-rescue or gpu-extd2. Not `all`: the GPU costs a batch or two more in
/// memory, which a Mac short of memory pays for in time.
fn accel_named(names: &[&str]) -> bool {
    std::env::var("SAMTOOLS_RS_ACCEL").is_ok_and(|v| v.split(',').any(|n| names.iter().any(|m| n.trim().eq_ignore_ascii_case(m))))
}

/// Mate rescue on the GPU: SAMTOOLS_RS_ACCEL names gpu or gpu-rescue.
pub fn wanted() -> bool {
    accel_named(&["gpu", "gpu-rescue"])
}

/// The extension DP (ksw2::extd2) on the GPU: SAMTOOLS_RS_ACCEL names gpu or gpu-extd2.
pub fn wanted_extd2() -> bool {
    accel_named(&["gpu", "gpu-extd2"])
}

/// The extension DP's limits in extd2.metal: other calls, and answers of more CIGAR operations, stay on the CPU.
pub const D2_QLEN_MAX: i32 = 192;
pub const D2_TLEN_MAX: i32 = 256;
pub const D2_CIGAR_MAX: usize = 32;
/// Per answer: max, zdropped, max_q, max_t, mqe, mqe_t, mte, mte_q, score, reach_end, n_cigar (-1: too many), cigar.
pub const D2_OUT_N: usize = 11 + D2_CIGAR_MAX;

/// One ksw2::extd2 call; must match struct Task in extd2.metal. The sequences are at q_off and t_off in the job's
/// bytes.
#[repr(C)]
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct D2Task {
    pub q_off: u32,
    pub t_off: u32,
    pub qlen: u16,
    pub tlen: u16,
    pub w: i16,
    pub zdrop: i16,
    pub end_bonus: i16,
    pub flag: u16,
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

    const D2_SRC: &str = include_str!("extd2.metal");
    const D2_SEG: usize = 16; // lanes per call: two calls per SIMD-group
    const D2_GROUPS: usize = 640; // threadgroups of one SIMD-group, each with two calls at a time
    const D2_ROWS_MAX: usize = (super::D2_QLEN_MAX + super::D2_TLEN_MAX - 1) as usize;
    const D2_SLOT: usize = (D2_ROWS_MAX * 208 + 4 * D2_ROWS_MAX).div_ceil(128) * 128; // direction bytes and row offsets

    /// The extension DP on the GPU (extd2.metal): one job a batch, as smaller jobs use the GPU poorly.
    pub struct D2Gpu {
        device: Retained<ProtocolObject<dyn MTLDevice>>,
        queue: Retained<ProtocolObject<dyn MTLCommandQueue>>,
        pipeline: Retained<ProtocolObject<dyn MTLComputePipelineState>>,
        scratch: Buf, // the direction bytes: the queue runs the jobs one after the other, and Metal orders their writes
        params: [i32; 14], // struct Params
    }

    /// A batch's calls on the GPU.
    pub struct D2Job {
        cmd: Retained<ProtocolObject<dyn MTLCommandBuffer>>,
        out: Buf,
        n: usize,
        _keep: [Buf; 4],
    }

    impl D2Gpu {
        /// The device and the kernel for ksw2::extd2 with this scoring (q, e, q2, e2 as align_pair passes them);
        /// None without a Metal device, or for scoring with which ksw2::extd2 returns at once.
        pub fn new(mat: &[i8; 25], q: i32, e: i32, q2: i32, e2: i32) -> Option<D2Gpu> {
            let (mut q, mut e, mut q2, mut e2) = (q, e, q2, e2);
            if q2 + e2 < q + e {
                std::mem::swap(&mut q, &mut q2);
                std::mem::swap(&mut e, &mut e2);
            }
            let max_sc = *mat.iter().max()? as i32;
            let min_sc = *mat.iter().min()? as i32;
            if -min_sc > 2 * (q + e) {
                return None;
            }
            let mut long_thres = if e != e2 { (q2 - q) / (e - e2) - 1 } else { 0 };
            if q2 + e2 + long_thres * e2 > q + e + long_thres * e {
                long_thres += 1;
            }
            let long_diff = long_thres * (e - e2) - (q2 - q) - e2;
            let sc_n = if mat[24] == 0 { -e2 } else { mat[24] as i32 };
            let params = [q, e, q2, e2, mat[0] as i32, mat[1] as i32, sc_n, max_sc, 5, long_thres, long_diff, 0, D2_SLOT as i32, 0];
            let device = MTLCreateSystemDefaultDevice()?;
            let src = NSString::from_str(&format!("#define SEG {D2_SEG}\n#define NSG 1\n#define T16_MAX {}\n{}", super::D2_TLEN_MAX, D2_SRC));
            let lib = device.newLibraryWithSource_options_error(&src, None).ok()?;
            let func = lib.newFunctionWithName(&NSString::from_str("extd2"))?;
            let pipeline = device.newComputePipelineStateWithFunction_error(&func).ok()?;
            let queue = device.newCommandQueue()?;
            let scratch = device.newBufferWithLength_options(D2_GROUPS * (32 / D2_SEG) * D2_SLOT, MTLResourceOptions::StorageModePrivate)?;
            Some(D2Gpu { device, queue, pipeline, scratch, params })
        }

        /// Starts the GPU on tasks (with their bytes, seq): None if it cannot.
        pub fn submit(&self, tasks: &[super::D2Task], seq: &[u8]) -> Option<D2Job> {
            let n = tasks.len();
            if n == 0 || n > i32::MAX as usize / super::D2_OUT_N || seq.len() > u32::MAX as usize {
                return None;
            }
            let d = &*self.device;
            // by flag, then target and query length, all descending: calls of a SIMD-group take the same branches
            let mut ord: Vec<u32> = (0..n as u32).collect();
            ord.sort_by(|&a, &b| {
                let (x, y) = (&tasks[a as usize], &tasks[b as usize]);
                (y.flag, y.tlen, y.qlen).cmp(&(x.flag, x.tlen, x.qlen))
            });
            // SAFETY: each pointer is readable for its length; Metal copies the bytes before returning.
            let (tbuf, sbuf, obuf) = unsafe {
                (
                    d.newBufferWithBytes_length_options(NonNull::new(tasks.as_ptr() as *mut c_void)?, n * std::mem::size_of::<super::D2Task>(), shared())?,
                    d.newBufferWithBytes_length_options(NonNull::new(seq.as_ptr() as *mut c_void)?, seq.len().max(1), shared())?,
                    d.newBufferWithBytes_length_options(NonNull::new(ord.as_ptr() as *mut c_void)?, n * 4, shared())?,
                )
            };
            let out = d.newBufferWithLength_options(n * super::D2_OUT_N * 4, shared())?;
            let counter = d.newBufferWithLength_options(16, shared())?;
            // SAFETY: the buffer holds 16 bytes, and the GPU has not seen it yet.
            unsafe { *(counter.contents().as_ptr() as *mut u32) = 0 };
            let mut params = self.params;
            params[11] = n as i32;
            let groups = n.div_ceil(32 / D2_SEG).min(D2_GROUPS);
            let cmd = self.queue.commandBuffer()?;
            let enc = cmd.computeCommandEncoder()?;
            enc.setComputePipelineState(&self.pipeline);
            // SAFETY: the buffers match the kernel's arguments, and the D2Job keeps them until the GPU is done.
            unsafe {
                enc.setBuffer_offset_atIndex(Some(&sbuf), 0, 0);
                enc.setBuffer_offset_atIndex(Some(&tbuf), 0, 1);
                enc.setBytes_length_atIndex(NonNull::new(params.as_ptr() as *mut c_void).unwrap(), 56, 2);
                enc.setBuffer_offset_atIndex(Some(&out), 0, 3);
                enc.setBuffer_offset_atIndex(Some(&self.scratch), 0, 4);
                enc.setBuffer_offset_atIndex(Some(&counter), 0, 5);
                enc.setBuffer_offset_atIndex(Some(&obuf), 0, 6);
            }
            enc.dispatchThreadgroups_threadsPerThreadgroup(MTLSize { width: groups, height: 1, depth: 1 }, MTLSize { width: 32, height: 1, depth: 1 });
            enc.endEncoding();
            cmd.commit();
            Some(D2Job { cmd, out, n, _keep: [tbuf, sbuf, obuf, counter] })
        }
    }

    impl D2Job {
        /// The GPU's time on the job (after wait).
        pub fn gpu_secs(&self) -> f64 {
            self.cmd.GPUEndTime() - self.cmd.GPUStartTime()
        }

        /// Waits for the job: D2_OUT_N int32 per task, in the tasks' order, or None if the GPU failed.
        pub fn wait(&self) -> Option<&[i32]> {
            self.cmd.waitUntilCompleted();
            if self.cmd.error().is_some() {
                return None;
            }
            // SAFETY: the kernel wrote n answers, and the GPU is done with the buffer.
            Some(unsafe { std::slice::from_raw_parts(self.out.contents().as_ptr() as *const i32, self.n * super::D2_OUT_N) })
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

    pub struct D2Gpu;
    pub struct D2Job;

    impl D2Gpu {
        pub fn new(_mat: &[i8; 25], _q: i32, _e: i32, _q2: i32, _e2: i32) -> Option<D2Gpu> {
            None
        }
        pub fn submit(&self, _tasks: &[super::D2Task], _seq: &[u8]) -> Option<D2Job> {
            None
        }
    }

    impl D2Job {
        pub fn wait(&self) -> Option<&[i32]> {
            None
        }
        pub fn gpu_secs(&self) -> f64 {
            0.0
        }
    }
}

pub use imp::{Arena, D2Gpu, D2Job, Gpu, Job};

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

    /// An extension call as align1 makes them: a query of 1..=D2_QLEN_MAX bases and a target holding a mutated copy
    /// of it (mismatches, indels, sometimes a stretch of junk that Z-drop cuts), at the sites' flags and options.
    fn ext_call(s: &mut u64) -> (Vec<u8>, Vec<u8>, i32, i32, i32, i32) {
        let edge = [1, 2, 3, 15, 16, 17, 31, 32, 33, 63, 64, 65, 150, 191, 192];
        let ql = if rng(s) % 4 == 0 { edge[(rng(s) % edge.len() as u64) as usize] } else { 1 + (rng(s) % D2_QLEN_MAX as u64) as usize };
        let base = |s: &mut u64| if rng(s) % 80 == 0 { 4 } else { (rng(s) % 4) as u8 };
        let q: Vec<u8> = if rng(s) % 4 == 0 {
            let unit: Vec<u8> = (0..1 + rng(s) % 5).map(|_| (rng(s) % 4) as u8).collect();
            (0..ql).map(|i| if rng(s) % 30 == 0 { base(s) } else { unit[i % unit.len()] }).collect()
        } else {
            (0..ql).map(|_| base(s)).collect()
        };
        let rate = 3 + rng(s) % 40;
        let mut t = Vec::new();
        for (i, &c) in q.iter().enumerate() {
            if rng(s) % 23 == 0 && i > ql / 3 && rng(s) % 4 == 0 {
                t.extend((0..ql - i).map(|_| base(s))); // junk to the end
                break;
            }
            match rng(s) % (rate * 4) {
                0 => continue,
                1 => t.extend((0..1 + rng(s) % 8).map(|_| base(s))),
                2 | 3 => t.push(base(s)),
                _ => t.push(c),
            }
        }
        let (flag, eb) = match rng(s) % 4 {
            0 => (ksw2::EZ_EXTZ_ONLY | ksw2::EZ_RIGHT | ksw2::EZ_REV_CIGAR, 10),
            1 => (ksw2::EZ_EXTZ_ONLY, 10),
            2 => (ksw2::EZ_APPROX_MAX, -1),
            _ => (0, -1),
        };
        if flag & ksw2::EZ_EXTZ_ONLY != 0 {
            t.extend((0..rng(s) % (ql as u64 + 40)).map(|_| base(s))); // extensions look past the read's end
        }
        t.truncate(D2_TLEN_MAX as usize);
        if t.is_empty() {
            t.push(base(s));
        }
        let w = [-1, 4, 8, 13, 41, 81, 111, 161][(rng(s) % 8) as usize];
        let zdrop = [160, 172, 400][(rng(s) % 3) as usize];
        (q, t, w, zdrop, eb, flag)
    }

    /// Random extension calls: the GPU gives ksw2::extd2's answers, every field and the CIGAR, with minibwa's default
    /// scoring.
    #[test]
    fn gpu_matches_extd2() {
        let mut s = 0xd2d2_u64;
        let mut mat = [0i8; 25];
        ksw2::gen_nt4_mat(&mut mat, 2, 8, 0, 1, 0);
        let (q, e, q2, e2) = (12i8, 2i8, 23i8, 1i8);
        let Some(gpu) = D2Gpu::new(&mat, q as i32, e as i32, q2 as i32, e2 as i32) else {
            eprintln!("no Metal device: the GPU test does nothing");
            return;
        };
        let (mut kb, mut ez) = (ksw2::KswBuf::default(), ksw2::Ez::default());
        let mut seen = [0usize; 4]; // Z-dropped, reached the end, gapped CIGAR, CIGAR too long
        for n in [1, 700, 6000] {
            let calls: Vec<_> = (0..n).map(|_| ext_call(&mut s)).collect();
            let mut tasks = Vec::new();
            let mut seq = Vec::new();
            for (qs, ts, w, zdrop, eb, flag) in &calls {
                let off = seq.len() as u32;
                tasks.push(D2Task { q_off: off, t_off: off + qs.len() as u32, qlen: qs.len() as u16, tlen: ts.len() as u16, w: *w as i16, zdrop: *zdrop as i16, end_bonus: *eb as i16, flag: *flag as u16 });
                seq.extend_from_slice(qs);
                seq.extend_from_slice(ts);
            }
            let job = gpu.submit(&tasks, &seq).expect("submit");
            let out = job.wait().expect("the GPU failed");
            for (k, (qs, ts, w, zdrop, eb, flag)) in calls.iter().enumerate() {
                ksw2::extd2(&mut kb, qs.len() as i32, qs, ts.len() as i32, ts, 5, &mat, q, e, q2, e2, *w, *zdrop, *eb, *flag, &mut ez);
                let o = &out[k * D2_OUT_N..(k + 1) * D2_OUT_N];
                let cpu = [ez.max as i32, ez.zdropped as i32, ez.max_q, ez.max_t, ez.mqe, ez.mqe_t, ez.mte, ez.mte_q, ez.score, ez.reach_end as i32];
                let what = || format!("call {k} of {n}: qlen {}, tlen {}, w {w}, zdrop {zdrop}, flag {flag:#x}", qs.len(), ts.len());
                assert_eq!(&o[..10], &cpu[..], "{}", what());
                seen[0] += ez.zdropped as usize;
                seen[1] += ez.reach_end as usize;
                seen[2] += ez.cigar.iter().any(|&c| c & 0xf != 0) as usize;
                seen[3] += (o[10] < 0) as usize;
                if o[10] >= 0 {
                    let cg: Vec<u32> = o[11..11 + o[10] as usize].iter().map(|&c| c as u32).collect();
                    assert_eq!(cg, ez.cigar, "{}", what());
                } else {
                    assert!(ez.cigar.len() > D2_CIGAR_MAX, "{}", what());
                }
            }
        }
        eprintln!("Z-dropped {}, reached the end {}, gapped CIGARs {}, CIGARs too long {}", seen[0], seen[1], seen[2], seen[3]);
        assert!(seen[0] > 100 && seen[1] > 100 && seen[2] > 100, "the calls should cover Z-drop, the end and gaps: {seen:?}");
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
