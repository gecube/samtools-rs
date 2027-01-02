//! map-main.c: `minibwa map`: options, index loading, the SAM header, and the batch pipeline (read, map with worker
//! threads, pair, write) of mb_map_file. Batches are cut exactly as the C cuts them (insert sizes are estimated per
//! batch); within a batch the work is spread over threads, which does not change any read's result.

use crate::bwt::{Bwt, Sai, SA_KNOWN};
use crate::bamout::{BamOpt, BamSink};
use crate::bam::Record;
use crate::bamrec::{BamCtx, BamRecs};
use crate::format::{RecOut, SamLine, escape, fmt_rec, sam_hdr};
use crate::hit::{map_sai, map_sai_post, map_sai_pre, Hit, MapBuf, ReadState};
use crate::ketopt::{ketopt, Ketopt, LongOpt, NO_ARG, OPT_ARG, REQ_ARG};
use crate::kseq::{bseq_open, bseq_read, bseq_read_frag, qname_same, BSeq, BSeqFile, GzFile, KStream, SEP_LINE};
use crate::l2b::L2b;
use crate::opt::*;
use crate::align::{D2Batch, D2Mode};
use crate::gpu::{Arena, D2Bufs, D2Gpu, D2Job, Gpu, Job};
use crate::pe::{matesw_scoring, pair, pestat, FillRef, PairBuf, PeStat, RescueMode};
use crate::util::{c_atof, c_atoi, c_strtod, c_strtol, die_abort, parse_num, percent_cpu, realtime, NT4};
use std::io::Write;
use crate::conc::sync::atomic::{AtomicUsize, Ordering};
use crate::conc::sync::mpsc::sync_channel;

pub struct Idx {
    pub l2b: L2b,
    pub bwt: Bwt,
}

/// mb_idx_load: prefix.l2b and prefix.mbw, with the interval cache of kcache-mers (r429 caches 10-mers; apple-speed
/// 7a68968 11-mers, 4^11 intervals of 32 bytes, which saves a rank per backward pass; --kcache). With map (--mmap),
/// mb_idx_load_mmap: the large arrays stay in the mapped files, read in at once if it is Some(true) (Linux only).
pub fn idx_load(prefix: &[u8], kcache: u32, map: Option<bool>) -> Option<Idx> {
    let mut p = prefix.to_vec();
    p.extend_from_slice(b".l2b");
    let l2b = match map {
        None => L2b::load(&p)?,
        Some(preload) => L2b::load_mmap(&p, preload)?,
    };
    let mut p = prefix.to_vec();
    p.extend_from_slice(b".mbw");
    let mut bwt = match map {
        None => Bwt::load(&p)?,
        Some(preload) => Bwt::load_mmap(&p, preload)?,
    };
    if kcache > 0 {
        bwt.cache(kcache);
    }
    Some(Idx { l2b, bwt })
}

impl Idx {
    /// The l2b sequence when the BWT's text is it and its reverse complement (always without --meth, which the port
    /// does not take), as minibwa apple-speed 09857f7 sets bwt->pac in mb_idx_load.
    pub fn text(&self) -> Option<&[u64]> {
        (self.bwt.seq_len == self.l2b.tot_len * 2).then_some(&self.l2b.pac[..])
    }
}

struct Step {
    seqs: Vec<BSeq>,
    seg_off: Vec<i32>,
    seg_cnt: Vec<i32>,
    sb_off: Vec<i32>,
    sb_cnt: Vec<i32>,
    n_pe: i32,
    pes: [PeStat; 4],
    hits: Vec<Vec<Hit>>,
    tot_len: i64,
    n_seq: usize,
}

/// Slots written by several threads, each slot by one.
struct Slots<T>(*mut T, usize);
unsafe impl<T: Send> Sync for Slots<T> {}
unsafe impl<T: Send> Send for Slots<T> {}
impl<T> Slots<T> {
    /// SAFETY: each index is taken by one thread only.
    #[allow(clippy::mut_from_ref)]
    unsafe fn get(&self, i: usize) -> &mut T {
        assert!(i < self.1);
        unsafe { &mut *self.0.add(i) }
    }

    /// SAFETY: each index in i..i + n is taken by one thread only.
    #[allow(clippy::mut_from_ref)]
    unsafe fn slice(&self, i: usize, n: usize) -> &mut [T] {
        assert!(i + n <= self.1);
        unsafe { std::slice::from_raw_parts_mut(self.0.add(i), n) }
    }
}

/// Per-thread scratch for the mapping step.
#[derive(Default)]
struct WorkBuf {
    tid: usize,
    mb: MapBuf,
    pb: PairBuf,
    nt4: Vec<u8>,
    sai: Vec<Vec<Sai>>,
    smem: Vec<crate::bwt::SmemEntry>,
    rows: Vec<u64>,
    row_off: Vec<usize>,
    unknown: Vec<u64>,
    z: Vec<(u64, u64)>,
}

/// kt_for: items handed out in order to n threads (the C steals work the same way; results do not depend on it).
fn kt_for<F: Fn(usize, &mut WorkBuf) + Sync>(bufs: &mut [WorkBuf], n: usize, f: F) {
    let nt = bufs.len();
    if nt <= 1 || n <= 1 {
        for i in 0..n {
            f(i, &mut bufs[0]);
        }
        return;
    }
    let next = AtomicUsize::new(0);
    crate::conc::thread::scope(|sc| {
        for b in bufs.iter_mut() {
            let next = &next;
            let f = &f;
            sc.spawn(move || {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    f(i, b);
                }
            });
        }
    });
}

/// SAMTOOLS_RS_ACCEL=gpu: the GPU for mate rescue and for the extension DP, and the rescue buffers of the batches
/// it is not aligning (two at most are in use).
struct Accel<'a> {
    gpu: Option<&'a Gpu>,
    d2: Option<&'a D2Gpu>,
    free: Vec<Arena>,
    // the most bytes and tasks a batch has wanted, which the arenas make room for
    want_seq: usize,
    want_task: usize,
    n_batch: u64,
    judge: D2Judge,
}

/// With a slow GPU the threads compute much of each extension job themselves (the chunks it did not reach, D2Gpu),
/// or wait for the chunks already on it, and the two passes then cost more than they save. Each batch is scored by
/// the share of its calls' work the GPU did, times the share of the batch's time the threads did not spend waiting
/// for it (from the end of the batch before; a batch after one mapped on the CPU counts its work share alone). The
/// work share alone missed a slow GPU that finishes most of each job while the threads wait (an M4 Pro held to 40
/// threadgroups: 0.73 of the work, the threads waiting a third of the time, 43% slower than the CPU). With mate
/// rescue on the GPU too the job is sent whole (d2_submit), so its work share is 1 and the wait decides. Below
/// SAMTOOLS_RS_GPU_MIN_SHARE (0.7), on average over three batches or more, the next batches map on the CPU as
/// without the GPU, and the GPU is tried again after 16 of them (then 32, up to 256). The first two batches after a
/// start or a pause do not count.
struct D2Judge {
    share: f64,
    n: u32,
    off_until: u64,
    backoff: u64,
    min_share: f64,
    last: Option<(u64, std::time::Instant)>, // the batch judged last, and when its wait ended
}

impl D2Judge {
    fn new() -> D2Judge {
        let min_share = std::env::var("SAMTOOLS_RS_GPU_MIN_SHARE").ok().and_then(|v| v.parse().ok()).unwrap_or(0.7);
        D2Judge { share: 0.0, n: 0, off_until: 0, backoff: 16, min_share, last: None }
    }

    fn use_gpu(&self, bid: u64) -> bool {
        bid >= self.off_until
    }

    /// `share`: the GPU's share of the batch's calls' work; `wait`: how long the threads waited for it, ending now.
    fn judge(&mut self, bid: u64, share: f64, wait: f64) {
        let now = std::time::Instant::now();
        let prev = self.last.replace((bid, now));
        if bid < self.off_until + 2 {
            return; // mapped before the last decision, or one of the first two after it
        }
        let busy = match prev {
            Some((b, t)) if b + 1 == bid => {
                let period = now.duration_since(t).as_secs_f64();
                if period > 0.0 { 1.0 - (wait / period).min(1.0) } else { 1.0 }
            }
            _ => 1.0,
        };
        let share = share * busy;
        self.share = if self.n == 0 { share } else { 0.75 * self.share + 0.25 * share };
        self.n += 1;
        if self.n >= 3 && self.share < self.min_share {
            self.off_until = bid + 1 + self.backoff;
            self.backoff = (self.backoff * 2).min(256);
            self.n = 0;
        }
    }
}

/// A batch left for map_finish: its extension DP on the GPU (mapping and pairing still to do), or its mate rescue.
enum Pending {
    Map(D2Pending),
    Rescue(RescuePending),
}

/// A batch's extension-DP calls on the GPU, and its reads between map_sai_pre and map_sai_post.
struct D2Pending {
    states: Vec<ReadState>,
    base: Vec<usize>, // per thread, its first call in the job
    calls: Option<D2Bufs>, // until the GPU has them
    job: Option<D2Job>,
    bid: u64,
}

/// A batch's mate rescue on the GPU: its calls being aligned (or, Err, left to the CPU), and pairing still to do.
struct RescuePending {
    job: Result<Job, Arena>,
    keys: Vec<i32>,
    tix: Vec<u32>,
    start: Vec<usize>,
}

/// map_start and, if it left pairing for the GPU, map_finish at once.
fn map_step(opt: &Opt, idx: &Idx, s: &mut Step, bufs: &mut [WorkBuf], mut acc: Option<&mut Accel>) {
    let mut p = map_start(opt, idx, s, bufs, acc.as_deref_mut());
    d2_submit(&mut p, acc.as_deref());
    if let Some(p) = p {
        map_finish(opt, idx, s, bufs, p, acc);
    }
}

/// Pairs every fragment of two reads, prep setting each thread's pairing state first.
fn pair_all(opt: &Opt, idx: &Idx, s: &mut Step, bufs: &mut [WorkBuf], prep: &(dyn Fn(usize, &mut PairBuf) + Sync)) {
    let n_seq = s.seqs.len();
    let pes = s.pes;
    let hits = Slots(s.hits.as_mut_ptr(), n_seq);
    let seqs = &s.seqs;
    let (seg_off, seg_cnt) = (&s.seg_off, &s.seg_cnt);
    kt_for(bufs, seg_off.len(), |i, b| {
        if seg_cnt[i] != 2 {
            return;
        }
        prep(i, &mut b.pb);
        let off = seg_off[i] as usize;
        // SAFETY: the two reads of fragment i are touched by this item only.
        let (h0, h1) = unsafe { (std::mem::take(hits.get(off)), std::mem::take(hits.get(off + 1))) };
        let mut hp = [h0, h1];
        let len = [seqs[off].seq.len() as i32, seqs[off + 1].seq.len() as i32];
        pair(opt, &idx.l2b, &mut hp, &pes, len, [&seqs[off].seq, &seqs[off + 1].seq], &mut b.pb);
        let [h0, h1] = hp;
        unsafe {
            *hits.get(off) = h0;
            *hits.get(off + 1) = h1;
        }
    });
    for b in bufs.iter_mut() {
        b.pb.rc.mode = RescueMode::Off;
    }
}

/// The collect pass, and the GPU started on the batch's rescue calls (pe.rs RescueCtx): the threads write the calls
/// into an arena, and the replay finds a fragment's answers through keys and tix.
fn collect_rescue(opt: &Opt, idx: &Idx, s: &mut Step, bufs: &mut [WorkBuf], acc: &mut Accel, gpu: &Gpu) -> RescuePending {
    let mut arena = acc.free.pop().unwrap_or_else(Arena::new);
    // room for the largest batch so far and a quarter more; the first batch guesses from its bases (about 1.5 bytes
    // and 1/800 call per base on GRCh38)
    let (cap_task, cap_seq) = if acc.want_seq > 0 {
        (acc.want_task + acc.want_task / 4 + 1024, acc.want_seq + acc.want_seq / 4 + (1 << 16))
    } else {
        let bp: usize = s.seqs.iter().map(|t| t.seq.len()).sum();
        (bp / 200 + 1024, bp * 2 + (1 << 16))
    };
    let fill = arena.fill(gpu, cap_task, cap_seq);
    let fp = FillRef(&fill);
    pair_all(opt, idx, s, bufs, &|i, pb| {
        pb.rc.mode = RescueMode::Collect;
        pb.rc.frag = i as u32;
        pb.rc.fill = fp;
    });
    let (n, want_seq, want_task) = fill.counts();
    acc.want_seq = acc.want_seq.max(want_seq);
    acc.want_task = acc.want_task.max(want_task);
    // in fragment order; a fragment's calls come from one thread, in call order
    let n_frag = s.seg_off.len();
    let mut start = vec![0usize; n_frag + 1];
    for b in bufs.iter() {
        for j in &b.pb.rc.jobs {
            start[j.frag as usize + 1] += 1;
        }
    }
    for i in 0..n_frag {
        start[i + 1] += start[i];
    }
    let mut at = start[..n_frag].to_vec();
    let mut keys = vec![0i32; n];
    let mut tix = vec![0u32; n];
    for b in bufs.iter_mut() {
        for j in &b.pb.rc.jobs {
            let f = &mut at[j.frag as usize];
            keys[*f] = j.key;
            tix[*f] = j.tix;
            *f += 1;
        }
        b.pb.rc.jobs.clear();
        b.pb.rc.fill = FillRef::default();
    }
    arena.set_tasks(n);
    let job = if n > 0 { gpu.submit(arena) } else { Err(arena) };
    RescuePending { job, keys, tix, start }
}

/// map_start's work left for later: the batch's mapping and pairing after its extension DP, or its rescue.
fn map_finish(opt: &Opt, idx: &Idx, s: &mut Step, bufs: &mut [WorkBuf], p: Pending, mut acc: Option<&mut Accel>) {
    match p {
        Pending::Rescue(r) => rescue_finish(opt, idx, s, bufs, r, acc),
        Pending::Map(d) => {
            let mut p = Some(Pending::Map(d));
            d2_submit(&mut p, acc.as_deref()); // if it was not started yet
            let Some(Pending::Map(d)) = p else { unreachable!() };
            d2_finish(opt, idx, s, bufs, d, acc.as_deref_mut().map(|a| &mut a.judge));
            if let Some(Pending::Rescue(r)) = pair_start(opt, idx, s, bufs, acc.as_deref_mut()) {
                rescue_finish(opt, idx, s, bufs, r, acc);
            }
        }
    }
}

/// The replay pass with the GPU's answers (or the CPU's, if it gave none); the arena back to acc.
fn rescue_finish(opt: &Opt, idx: &Idx, s: &mut Step, bufs: &mut [WorkBuf], p: RescuePending, acc: Option<&mut Accel>) {
    let (arena, ok) = match p.job {
        Ok(j) => j.wait(),
        Err(a) => (a, false),
    };
    let (keys, tix, start) = (&p.keys, &p.tix, &p.start);
    let res = arena.results();
    if ok && res.len() == keys.len() {
        pair_all(opt, idx, s, bufs, &|i, pb| pb.rc.replay(&keys[start[i]..start[i + 1]], &tix[start[i]..start[i + 1]], res));
    } else {
        pair_all(opt, idx, s, bufs, &|_, pb| pb.rc.replay(&[], &[], &[]));
    }
    if let Some(acc) = acc {
        acc.free.push(arena);
    }
}

/// The reads of sub-batch i (worker_for_se_batch): their seeds looked up, into b.sai, b.rows and b.row_off; ids
/// gets the reads.
fn seed_sb(opt: &Opt, idx: &Idx, s: &Step, i: usize, b: &mut WorkBuf, ids: &mut Vec<usize>) {
    let seqs = &s.seqs;
    let f0 = s.sb_off[i] as usize;
    let nf = s.sb_cnt[i] as usize;
    ids.clear();
    for k in 0..nf {
        let off = s.seg_off[f0 + k] as usize;
        for j in 0..s.seg_cnt[f0 + k] as usize {
            ids.push(off + j);
        }
    }
    let n = ids.len();
    b.nt4.clear();
    let mut starts = Vec::with_capacity(n + 1);
    for &r in ids.iter() {
        starts.push(b.nt4.len());
        b.nt4.extend(seqs[r].seq.iter().map(|&c| NT4[c as usize]));
    }
    starts.push(b.nt4.len());
    let qs: Vec<&[u8]> = (0..n).map(|k| &b.nt4[starts[k]..starts[k + 1]]).collect();
    if b.sai.len() < n {
        b.sai.resize_with(n, Vec::new);
    }
    crate::seed::seed_intv_batch(&idx.bwt, idx.text(), &qs, opt.min_len, opt.max_sub_occ, &mut b.sai[..n], &mut b.smem);
    drop(qs);
    // the SA rows of all reads looked up at once (apple-speed 03ac5f6)
    b.rows.clear();
    b.row_off.clear();
    for (k, &r) in ids.iter().enumerate() {
        let oa = opt.adap(seqs[r].seq.len() as i32);
        b.row_off.push(b.rows.len());
        crate::seed::anchor_rows(&mut b.sai[k], oa.max_occ, &mut b.rows);
    }
    b.row_off.push(b.rows.len());
    // only the rows whose SA value the SMEM search has not found (apple-speed 5f9eaa5)
    b.unknown.clear();
    b.unknown.extend(b.rows.iter().filter(|&&r| r & SA_KNOWN == 0));
    idx.bwt.sa_batch(&mut b.unknown, &mut b.z);
    let mut m = 0;
    for r in b.rows.iter_mut() {
        if *r & SA_KNOWN != 0 {
            *r ^= SA_KNOWN;
        } else {
            *r = b.unknown[m];
            m += 1;
        }
    }
}

/// worker_pipeline step 1: the batch mapped and paired. With the extension DP on the GPU, the batch is mapped up to
/// the base alignment and its calls sent to the GPU, and map_finish does the rest; with mate rescue on the GPU,
/// pairing waits for map_finish.
fn map_start(opt: &Opt, idx: &Idx, s: &mut Step, bufs: &mut [WorkBuf], mut acc: Option<&mut Accel>) -> Option<Pending> {
    let n_seq = s.seqs.len();
    s.hits.clear();
    s.hits.resize_with(n_seq, Vec::new);
    if let Some(a) = acc.as_deref_mut() {
        let bid = a.n_batch;
        a.n_batch += 1;
        if let Some(d2) = a.d2 {
            if d2.usable() && a.judge.use_gpu(bid) {
                // without mate rescue on the GPU the job starts at once: the GPU works on it while the batch before
                // finishes, its chunks after that batch's (D2Gpu); with it, after that batch has paired (d2_submit)
                let early = a.gpu.is_none();
                return Some(Pending::Map(d2_start(opt, idx, s, bufs, d2, bid, early)));
            }
            if let Ok(mut st) = D2_STATS.lock() {
                st.batches_cpu += 1;
            }
        }
    }
    let hits = Slots(s.hits.as_mut_ptr(), n_seq);
    let ss = &*s;
    kt_for(bufs, ss.sb_cnt.len(), |i, b| {
        let mut ids = Vec::new();
        seed_sb(opt, idx, ss, i, b, &mut ids);
        for (k, &r) in ids.iter().enumerate() {
            let t = &ss.seqs[r];
            let oa = opt.adap(t.seq.len() as i32);
            let mut u = std::mem::take(&mut b.sai[k]);
            let sa = &b.rows[b.row_off[k]..b.row_off[k + 1]];
            let h = map_sai(&oa, &idx.l2b, &idx.bwt, t.seq.len() as i64, &t.seq, &mut u, Some(sa), &mut b.mb, &t.name);
            u.clear();
            b.sai[k] = u;
            // SAFETY: read r belongs to this sub-batch only.
            unsafe {
                *hits.get(r) = h;
            }
        }
    });
    pair_start(opt, idx, s, bufs, acc)
}

/// The collect pass of the extension DP on the GPU: every read mapped up to the base alignment (map_sai_pre), whose
/// ksw2::extd2 calls each thread records (align.rs D2Mode::Collect), for one job of the GPU (D2Gpu).
fn d2_start(opt: &Opt, idx: &Idx, s: &mut Step, bufs: &mut [WorkBuf], gpu: &D2Gpu, bid: u64, early: bool) -> D2Pending {
    let n_seq = s.seqs.len();
    let mut states: Vec<ReadState> = Vec::new();
    states.resize_with(n_seq, ReadState::default);
    let st = Slots(states.as_mut_ptr(), n_seq);
    let ss = &*s;
    kt_for(bufs, ss.sb_cnt.len(), |i, b| {
        let mut ids = Vec::new();
        seed_sb(opt, idx, ss, i, b, &mut ids);
        b.mb.al.d2.mode = D2Mode::Collect;
        for (k, &r) in ids.iter().enumerate() {
            let t = &ss.seqs[r];
            let oa = opt.adap(t.seq.len() as i32);
            let mut u = std::mem::take(&mut b.sai[k]);
            let sa = &b.rows[b.row_off[k]..b.row_off[k + 1]];
            // SAFETY: read r belongs to this sub-batch only.
            let rs = unsafe { st.get(r) };
            let t0 = b.mb.al.d2.tasks.len();
            // mapped in the thread's buffers; the read waits for the GPU with what it needs and no more: its hits and
            // anchors without the room they grew into, and its bases are made again
            (rs.a, rs.seq) = (std::mem::take(&mut b.mb.v), std::mem::take(&mut b.mb.seq));
            map_sai_pre(&oa, &idx.l2b, &idx.bwt, t.seq.len() as i64, &t.seq, &mut u, Some(sa), &mut b.mb, &t.name, rs);
            let a = if rs.hit.is_empty() { Vec::new() } else { rs.a.as_slice().into() };
            b.mb.v = std::mem::replace(&mut rs.a, a);
            b.mb.v.clear();
            b.mb.seq = std::mem::take(&mut rs.seq);
            rs.hit.shrink_to_fit();
            (rs.d2_st, rs.d2_en, rs.d2_tid) = (t0 as u32, b.mb.al.d2.tasks.len() as u32, b.tid as u32);
            u.clear();
            b.sai[k] = u;
        }
        b.mb.al.d2.mode = D2Mode::Off;
    });
    // the threads' calls one after the other, with their bytes, where the GPU reads them; each thread's copy is freed
    // as it goes, with room for as many (and a quarter more) for the next batch, which it gets a page at a time
    let n: usize = bufs.iter().map(|b| b.mb.al.d2.tasks.len()).sum();
    let l: usize = bufs.iter().map(|b| b.mb.al.d2.seq.len()).sum();
    let mut calls = gpu.bufs(n, l);
    let mut base = vec![0usize; bufs.len()];
    for b in bufs.iter_mut() {
        let d = &mut b.mb.al.d2;
        base[b.tid] = calls.as_ref().map_or(0, |c| c.n_task());
        if calls.as_mut().is_some_and(|c| !c.push(&d.tasks, &d.seq)) {
            calls = None;
        }
        d.tasks = Vec::with_capacity(d.tasks.len() + d.tasks.len() / 4);
        d.seq = Vec::with_capacity(d.seq.len() + d.seq.len() / 4);
    }
    let job = if early { calls.take().and_then(|c| gpu.submit(c, false)) } else { None }; // else in d2_submit
    D2Pending { states, base, calls, job, bid }
}

/// Starts the GPU on a collected batch's calls (after the batch before it has paired, so that a rescue job of that
/// batch does not wait behind this one).
fn d2_submit(p: &mut Option<Pending>, acc: Option<&Accel>) {
    if let (Some(Pending::Map(d)), Some(gpu)) = (p.as_mut(), acc.and_then(|a| a.d2)) {
        if let Some(c) = d.calls.take() {
            // whole: with mate rescue on the GPU, rescue jobs between its chunks made the chunks small (their time
            // counts in a chunk's), and the GPU took 45% longer on the extension than with one job (8M pairs, M4 Pro)
            d.job = gpu.submit(c, true);
        }
    }
}

/// The replay pass of the extension DP: every read's mapping finished (map_sai_post), its ksw2::extd2 calls taking
/// the GPU's answers (or computed on the CPU, if it gave none).
/// SAMTOOLS_RS_GPU_STATS=1: the jobs, the GPU's time on them and the threads' wait for it, one line on stderr at the end
/// (the GPU is shared: other programs' work on it shows here as a longer wait).
struct D2Stats {
    wait: f64,
    gpu: f64,
    jobs: u64,
    share: f64,
    batches_cpu: u64,
}

static D2_STATS: std::sync::Mutex<D2Stats> = std::sync::Mutex::new(D2Stats { wait: 0.0, gpu: 0.0, jobs: 0, share: 0.0, batches_cpu: 0 });

fn d2_finish(opt: &Opt, idx: &Idx, s: &mut Step, bufs: &mut [WorkBuf], mut d: D2Pending, judge: Option<&mut D2Judge>) {
    let t0 = std::time::Instant::now();
    let out = d.job.as_mut().and_then(|j| j.wait()).map(|o| (o.as_ptr(), o.len()));
    let share = match (&d.job, out) {
        (Some(j), Some(_)) => j.share(),
        _ => 0.0,
    };
    let wait = t0.elapsed().as_secs_f64();
    if let Some(jd) = judge {
        jd.judge(d.bid, share, wait);
    }
    if let Ok(mut st) = D2_STATS.lock() {
        st.wait += wait;
        st.gpu += d.job.as_ref().map_or(0.0, |j| j.gpu_secs());
        st.jobs += 1;
        st.share += share;
    }
    // without answers every call is the CPU's
    let batch = match (&d.job, out) {
        (Some(j), Some((out, len))) if len == j.calls().0.len() * crate::gpu::D2_OUT_N => {
            let (task, seq) = j.calls();
            D2Batch { task: task.as_ptr(), n_task: task.len(), seq: seq.as_ptr(), n_seq: seq.len(), out }
        }
        _ => D2Batch::default(),
    };
    let n_seq = s.seqs.len();
    let hits = Slots(s.hits.as_mut_ptr(), n_seq);
    let st = Slots(d.states.as_mut_ptr(), n_seq);
    let (seqs, base) = (&s.seqs, &d.base);
    kt_for(bufs, n_seq, |r, b| {
        // SAFETY: read r is taken by this item only.
        let (rs, h) = unsafe { (st.get(r), hits.get(r)) };
        let t = &seqs[r];
        let oa = opt.adap(t.seq.len() as i32);
        let d2 = &mut b.mb.al.d2;
        d2.mode = D2Mode::Replay;
        d2.batch = batch;
        d2.rpos = base[rs.d2_tid as usize] + rs.d2_st as usize;
        d2.rend = base[rs.d2_tid as usize] + rs.d2_en as usize;
        rs.seq = std::mem::take(&mut b.mb.seq);
        rs.seq.clear();
        rs.seq.extend(t.seq.iter().map(|&c| NT4[c as usize]));
        *h = map_sai_post(&oa, &idx.l2b, t.seq.len() as i64, rs, &mut b.mb);
        b.mb.seq = std::mem::take(&mut rs.seq);
        let d2 = &mut b.mb.al.d2;
        d2.mode = D2Mode::Off;
        d2.batch = D2Batch::default();
        *rs = ReadState::default();
    });
    drop(d.job.take());
}

/// Pairing of a mapped batch (the rest of step 1): with mate rescue on the GPU, the collect pass, the rest left for
/// map_finish.
fn pair_start(opt: &Opt, idx: &Idx, s: &mut Step, bufs: &mut [WorkBuf], acc: Option<&mut Accel>) -> Option<Pending> {
    let n_seq = s.seqs.len();
    let (seg_off, seg_cnt) = (&s.seg_off, &s.seg_cnt);
    let n_frag = seg_off.len();
    if opt.flag & F_PE != 0 && n_frag < n_seq && opt.flag & (F_NO_PAIRING | F_NO_ALN) == 0 {
        if opt.flag & F_PE_PREDEF != 0 || s.n_pe < 20 {
            s.pes[1].failed = false;
            s.pes[1].avg = opt.pe_avg as f64;
            s.pes[1].std = opt.pe_std as f64;
            s.pes[1].lo = opt.pe_lo;
            s.pes[1].hi = opt.pe_hi;
        } else {
            s.pes = pestat(opt, seg_off, seg_cnt, &s.hits);
        }
        if let Some(acc) = acc {
            if let Some(gpu) = acc.gpu {
                return Some(Pending::Rescue(collect_rescue(opt, idx, s, bufs, acc, gpu)));
            }
        }
        pair_all(opt, idx, s, bufs, &|_, _| {});
    }
    None
}

/// The SAM lines of fragments (start, count) of seqs/hits, appended to out (the output loop of worker_pipeline's
/// step 2). As the C, each fragment's reads and hits are freed once its lines are made.
fn fmt_frags<W: RecOut>(opt: &Opt, idx: &Idx, seqs: &mut [BSeq], all_hits: &mut [Vec<Hit>], frags: impl Iterator<Item = (usize, usize)>, rg_id: &[u8], out: &mut W) {
    for (seg_st, cnt) in frags {
        let seg_en = seg_st + cnt;
        let hits = &all_hits[seg_st..seg_en];
        for i in seg_st..seg_en {
            let t = &seqs[i];
            let mut mate_qlen = 0;
            if seg_en - seg_st > 1 {
                let mate_idx = if i != seg_en - 1 { i + 1 } else { seg_st };
                mate_qlen = seqs[mate_idx].seq.len() as i32;
            }
            let hi = &all_hits[i];
            if !hi.is_empty() {
                let mut n_sec = 0;
                for (j, h) in hi.iter().enumerate() {
                    if h.parent == h.id || n_sec < opt.out_n {
                        if h.parent != h.id {
                            let p = &hi[h.parent as usize];
                            match (&p.p, &h.p) {
                                (Some(pp), Some(hp)) => {
                                    if (hp.dp_max as f64) < opt.out_s as f64 * pp.dp_max as f64 {
                                        continue;
                                    }
                                }
                                _ => {
                                    if (h.score as f64) < opt.out_s as f64 * p.score as f64 {
                                        continue;
                                    }
                                }
                            }
                        }
                        fmt_rec(out, &idx.l2b, t, hits, j as i32, opt, i - seg_st, mate_qlen, rg_id);
                        n_sec += (h.parent != h.id) as i32;
                    }
                }
            } else if opt.flag & F_NO_UNMAP == 0 {
                fmt_rec(out, &idx.l2b, t, hits, -1, opt, i - seg_st, mate_qlen, rg_id);
            }
        }
        for i in seg_st..seg_en {
            all_hits[i] = Vec::new();
            seqs[i] = BSeq::default();
        }
    }
}

/// A batch's two big vectors (reads, hits per read), handed back empty by the writer for the next batch.
#[derive(Default)]
struct StepVecs(Vec<BSeq>, Vec<Vec<Hit>>);

/// Buffers handed back by the thread that is done with them (the writer, for SAM chunks) to the threads that fill them
/// next, rather than freed: macOS's malloc keeps freed large blocks resident, and a run's resident size grew by
/// hundreds of megabytes with them.
struct Pool<T> {
    v: crate::conc::sync::Mutex<Vec<T>>,
    cap: usize,
}

impl<T: Default> Pool<T> {
    fn get(&self) -> T {
        self.v.lock().unwrap().pop().unwrap_or_default()
    }
    fn put(&self, x: T) {
        let mut v = self.v.lock().unwrap();
        if v.len() < self.cap {
            v.push(x);
        }
    }
}

/// The batch's SAM formatted on the mapping threads in chunks of frags_per fragments, each sent to the writer (chunk
/// number, bytes) as soon as it is done: the writer puts them back in order. Each chunk's reads and hits are freed
/// once formatted. The C formats and writes on one thread.
#[allow(clippy::too_many_arguments)]
fn fmt_step(opt: &Opt, idx: &Idx, s: &mut Step, rg_id: &[u8], bufs: &mut [WorkBuf], frags_per: usize, pool: &Pool<Vec<u8>>, bam: Option<&BamCtx>, tx: &crate::conc::sync::mpsc::Sender<WMsg>) {
    let n_frag = s.seg_off.len();
    let n_chunk = n_frag.div_ceil(frags_per);
    let _ = tx.send(WMsg::Begin);
    let seqs = Slots(s.seqs.as_mut_ptr(), s.seqs.len());
    let hits = Slots(s.hits.as_mut_ptr(), s.hits.len());
    let (seg_off, seg_cnt) = (&s.seg_off, &s.seg_cnt);
    let tx = crate::conc::sync::Mutex::new(tx.clone());
    kt_for(bufs, n_chunk, |c, _| {
        let (f0, f1) = (c * frags_per, ((c + 1) * frags_per).min(n_frag));
        let r0 = seg_off[f0] as usize;
        let r1 = seg_off[f1 - 1] as usize + seg_cnt[f1 - 1] as usize;
        // SAFETY: the reads r0..r1 (fragments f0..f1) are touched by this item only.
        let (sq, ht) = unsafe { (seqs.slice(r0, r1 - r0), hits.slice(r0, r1 - r0)) };
        let frags = (f0..f1).map(|f| (seg_off[f] as usize - r0, seg_cnt[f] as usize));
        if let Some(ctx) = bam {
            // --rs-output-fmt bam: the records themselves, made here on the mapping threads
            let mut recs = Vec::with_capacity(sq.len() + sq.len() / 8);
            let mut w = BamRecs::new(&mut recs, ctx, &idx.l2b);
            fmt_frags(opt, idx, sq, ht, frags, rg_id, &mut w);
            let n = w.n;
            recs.truncate(n);
            let _ = tx.lock().unwrap().send(WMsg::Recs(c, recs));
            return;
        }
        let mut out = pool.get();
        out.reserve(sq.iter().map(|t| t.name.len() + 2 * t.seq.len() + 160).sum());
        fmt_frags(opt, idx, sq, ht, frags, rg_id, &mut SamLine { s: &mut out, l2b: &idx.l2b });
        let _ = tx.lock().unwrap().send(WMsg::Chunk(c, out));
    });
}

/// To the writer when the mapping threads format: a batch of n chunks begins, a chunk, the batch (its counts, its
/// emptied vectors).
enum WMsg {
    Begin,
    Chunk(usize, Vec<u8>),
    /// --rs-output-fmt bam: a chunk's BAM records
    Recs(usize, Vec<Record>),
    End(Step),
}

/// A formatted chunk waiting for its turn: SAM text, or BAM records.
enum Done {
    Sam(Vec<u8>),
    Recs(Vec<Record>),
}

/// map's output: SAM as the C writes it, or BAM (--rs-output-fmt bam), finished when it is dropped.
enum Output {
    Sam(Box<dyn Write + Send>),
    Bam(BamSink),
}

impl Write for Output {
    #[inline]
    fn write(&mut self, d: &[u8]) -> std::io::Result<usize> {
        match self {
            Output::Sam(w) => w.write(d),
            Output::Bam(b) => b.write(d),
        }
    }
    #[inline]
    fn write_all(&mut self, d: &[u8]) -> std::io::Result<()> {
        match self {
            Output::Sam(w) => w.write_all(d),
            Output::Bam(b) => b.write_all(d),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Output::Sam(w) => w.flush(),
            Output::Bam(b) => b.flush(),
        }
    }
}

/// worker_pipeline step 0: a batch, with fragments and sub-batches as the C sets them.
fn read_step(opt: &Opt, fps: &mut [BSeqFile], vecs: &Pool<StepVecs>) -> Option<Step> {
    const MIN_READ_CNT: usize = 40000;
    let frag_mode = fps.len() > 1 || opt.flag & F_PE != 0;
    let StepVecs(a, hits) = vecs.get();
    let mut seqs = if fps.len() > 1 {
        bseq_read_frag(fps, opt.mb_size, a)?
    } else {
        bseq_read(&mut fps[0], opt.mb_size, frag_mode, MIN_READ_CNT, opt.max_mb_size, a)?
    };
    let n_seq = seqs.len();
    let mut s = Step { seqs: Vec::new(), seg_off: Vec::new(), seg_cnt: Vec::new(), sb_off: Vec::new(), sb_cnt: Vec::new(), n_pe: 0, pes: [PeStat { failed: true, ..Default::default() }; 4], hits, tot_len: 0, n_seq: 0 };
    let mut j = 0usize;
    for i in 1..=n_seq {
        if i == n_seq || !frag_mode || !qname_same(&seqs[i - 1].name, &seqs[i].name) {
            if i - j > 2 {
                die_abort();
            }
            s.seg_cnt.push((i - j) as i32);
            s.seg_off.push(j as i32);
            if i - j == 2 {
                s.n_pe += 1;
            }
            j = i;
        }
    }
    if s.n_pe > 0 {
        for i in 0..s.seg_off.len() {
            if s.seg_cnt[i] != 2 {
                continue;
            }
            let j0 = s.seg_off[i] as usize;
            let l0 = crate::format::cs(&seqs[j0].name).len();
            let l1 = crate::format::cs(&seqs[j0 + 1].name).len();
            if l0 < 3 || l0 != l1 {
                continue;
            }
            if seqs[j0].name[l0 - 1] != seqs[j0 + 1].name[l1 - 1] && seqs[j0].name[l0 - 2] == b'/' {
                seqs[j0].name.truncate(l0 - 2);
                seqs[j0 + 1].name.truncate(l1 - 2);
            }
        }
    }
    let (mut sb_len, mut sb_off) = (0i64, 0usize);
    let n_frag = s.seg_off.len();
    let mut i = 0;
    while i < n_frag {
        if sb_len >= opt.sb_len as i64 || (i - sb_off) as i64 >= opt.sb_seq as i64 {
            s.sb_off.push(sb_off as i32);
            s.sb_cnt.push((i - sb_off) as i32);
            sb_len = 0;
            sb_off = i;
        }
        for k in 0..s.seg_cnt[i] as usize {
            sb_len += seqs[s.seg_off[i] as usize + k].seq.len() as i64;
        }
        i += 1;
    }
    s.sb_off.push(sb_off as i32);
    s.sb_cnt.push((i - sb_off) as i32);
    // the batch's array grew by doubling: up to half of it is slack, held while the batch is mapped and written
    seqs.shrink_to_fit();
    s.seqs = seqs;
    Some(s)
}

/// The scoring align1 gives ksw2::extd2 (no methylation), which the GPU is set up with.
fn d2_scoring(opt: &Opt) -> ([i8; 25], [i8; 4]) {
    let mut mat = [0i8; 25];
    crate::ksw2::gen_nt4_mat(&mut mat, opt.a as i8, opt.b as i8, opt.b_ts as i8, opt.b_ambi as i8, 0);
    (mat, [opt.q as i8, opt.e as i8, opt.q2 as i8, opt.e2 as i8])
}

/// mb_map_file
fn map_file(opt: &Opt, mem: &MemOpt, idx: &Idx, files: &[Vec<u8>], hdr: &[u8], fn_out: Option<&[u8]>, rg_id: &[u8], bam: Option<&BamOpt>) -> i32 {
    if files.is_empty() {
        return -1;
    }
    let raw: Box<dyn Write + Send> = match fn_out {
        None => Box::new(std::io::stdout()),
        Some(f) if f == b"-" => Box::new(std::io::stdout()),
        Some(f) => match std::fs::File::create(crate::util::os(f)) {
            Ok(x) => Box::new(x),
            Err(_) => return -1,
        },
    };
    let nt = opt.n_thread.max(1) as usize;
    // SAM as the C writes it, or (--rs-output-fmt bam) the same lines written as BAM; the BAM is finished (its last
    // records and EOF block) when `out` is dropped at the end
    let mut out = match bam {
        None => {
            let mut raw = raw;
            let _ = raw.write_all(hdr);
            Output::Sam(raw)
        }
        Some(o) => Output::Bam(BamSink::new(hdr, raw, o, if nt >= 4 { 2 } else { 0 })),
    };
    let bam_ctx = match &out {
        Output::Bam(b) => Some(BamCtx::new(&idx.l2b, b.header())),
        Output::Sam(_) => None,
    };
    let bam_ctx = bam_ctx.as_ref();
    let mut fps: Vec<BSeqFile> = Vec::new();
    let (with_qual, with_comment) = (opt.flag & F_PAF == 0, opt.flag & F_COPY_COMMENT != 0);
    for f in files {
        // with -t 2 or more (and --read-ahead) each file is decompressed and parsed by threads of its own, ahead of
        // the batches
        match bseq_open(f, with_qual, with_comment, if nt > 1 { mem.read_ahead } else { 0 }) {
            Some(x) => fps.push(x),
            None => {
                let e = std::io::Error::last_os_error();
                eprintln!("ERROR: failed to open file '{}': {}", String::from_utf8_lossy(f), strerror(&e));
                let _ = out.flush();
                return -1;
            }
        }
    }
    let mut bufs: Vec<WorkBuf> = (0..nt).map(|t| WorkBuf { tid: t, ..WorkBuf::default() }).collect();
    // SAMTOOLS_RS_ACCEL=gpu: mate rescue (paired reads) and the extension DP on the GPU, the same output
    let gpu = if crate::gpu::wanted() && opt.flag & F_PE != 0 && opt.flag & (F_NO_PAIRING | F_NO_ALN) == 0 && opt.max_rescue > 0 {
        let (mat, gapo, gape) = matesw_scoring(opt);
        Gpu::new(&mat, gapo, gape)
    } else {
        None
    };
    let d2_scoring = d2_scoring(opt);
    let d2gpu = if crate::gpu::wanted_extd2() && opt.flag & (F_NO_ALN | F_METH) == 0 {
        let (mat, gap) = d2_scoring;
        D2Gpu::new(&mat, gap[0] as i32, gap[1] as i32, gap[2] as i32, gap[3] as i32)
    } else {
        None
    };
    for b in bufs.iter_mut() {
        (b.mb.al.d2.mat, b.mb.al.d2.gap) = d2_scoring;
    }
    let mut acc = if gpu.is_some() || d2gpu.is_some() {
        Some(Accel { gpu: gpu.as_ref(), d2: d2gpu.as_ref(), free: Vec::new(), want_seq: 0, want_task: 0, n_batch: 0, judge: D2Judge::new() })
    } else {
        None
    };
    // the mapping threads format only with a writer thread of its own (three batches in flight)
    let fmt_chunk = if nt.min(3).min(mem.inflight.max(1)) == 3 { mem.fmt_chunk } else { 0 };
    // SAM chunks of a batch and a half come back to be filled again
    let pool: Pool<Vec<u8>> = Pool { v: crate::conc::sync::Mutex::new(Vec::new()), cap: if fmt_chunk > 0 { 4 * nt } else { 0 } };
    let pool = &pool;
    let vecs: Pool<StepVecs> = Pool { v: crate::conc::sync::Mutex::new(Vec::new()), cap: 3 };
    let vecs = &vecs;
    // Step 2: the batch's SAM: the chunks fmt_step formatted, or formatted here (--fmt-chunk=0, as the C) and written
    // every out_buf bytes; write errors are ignored as the C ignores fwrite's, and SIGPIPE ends a closed pipe
    let done = |s: Step| {
        if crate::VERBOSE >= 3 {
            eprintln!("[M::worker_pipeline::{:.3}*{:.2}] mapped {} bp in {} sequences", realtime(), percent_cpu(), s.tot_len, s.n_seq);
        }
        let (mut a, mut h) = (s.seqs, s.hits);
        a.clear();
        h.clear();
        vecs.put(StepVecs(a, h));
    };
    // Step 2 as the C: the batch's SAM formatted and written every out_buf bytes; write errors are ignored as the C
    // ignores fwrite's, and SIGPIPE ends a closed pipe
    let write = |mut s: Step, buf: &mut Vec<u8>, out: &mut dyn Write| {
        s.tot_len = s.seqs.iter().map(|t| t.seq.len() as i64).sum();
        s.n_seq = s.seqs.len();
        for f in 0..s.seg_off.len() {
            fmt_frags(opt, idx, &mut s.seqs, &mut s.hits, std::iter::once((s.seg_off[f] as usize, s.seg_cnt[f] as usize)), rg_id, &mut SamLine { s: buf, l2b: &idx.l2b });
            if buf.len() >= mem.out_buf {
                let _ = out.write_all(buf);
                buf.clear();
            }
        }
        let _ = out.write_all(buf);
        buf.clear();
        done(s);
    };
    // As kt_pipeline with min(-t, 3) workers (and at most --inflight): at most that many batches in memory. One: read,
    // map, write in turn; two: the next batch read while one is mapped and written; three: reading, mapping and
    // writing overlap.
    let depth = nt.min(3).min(mem.inflight.max(1));
    let mut buf: Vec<u8> = Vec::with_capacity(mem.out_buf.min(1 << 24) + (1 << 16));
    if depth == 1 {
        while let Some(mut s) = read_step(opt, &mut fps, vecs) {
            map_step(opt, idx, &mut s, &mut bufs, acc.as_mut());
            write(s, &mut buf, &mut out);
        }
        let _ = out.flush();
        return 0;
    }
    let (tx_r, rx_r) = sync_channel::<Step>(0);
    crate::conc::thread::scope(|sc| {
        sc.spawn(move || {
            while let Some(s) = read_step(opt, &mut fps, vecs) {
                if tx_r.send(s).is_err() {
                    break;
                }
            }
        });
        if depth == 2 {
            for mut s in rx_r {
                map_step(opt, idx, &mut s, &mut bufs, acc.as_mut());
                write(s, &mut buf, &mut out);
            }
            let _ = out.flush();
            return;
        }
        if fmt_chunk > 0 {
            // the mapping threads format; the writer puts the chunks in order as they come and writes them. Before
            // formatting a batch the mapping waits until the writer is done with the one before, so at most about a
            // batch of SAM waits for a slow output.
            let (tx_w, rx_w) = crate::conc::sync::mpsc::channel::<WMsg>();
            let (tx_done, rx_done) = crate::conc::sync::mpsc::channel::<()>();
            let out = &mut out;
            let done = &done;
            let writer = sc.spawn(move || {
                let mut pending: std::collections::HashMap<usize, Done> = std::collections::HashMap::new();
                let mut next = 0usize;
                for m in rx_w {
                    let (c, d) = match m {
                        WMsg::Begin => {
                            next = 0;
                            continue;
                        }
                        WMsg::Chunk(c, b) => (c, Done::Sam(b)),
                        WMsg::Recs(c, r) => (c, Done::Recs(r)),
                        WMsg::End(s) => {
                            debug_assert!(pending.is_empty());
                            done(s);
                            let _ = tx_done.send(());
                            continue;
                        }
                    };
                    pending.insert(c, d);
                    while let Some(d) = pending.remove(&next) {
                        match d {
                            Done::Sam(mut b) => {
                                let _ = out.write_all(&b);
                                b.clear();
                                pool.put(b);
                            }
                            Done::Recs(r) => {
                                if let Output::Bam(sink) = &mut *out {
                                    for b in r {
                                        sink.put(b);
                                    }
                                }
                            }
                        }
                        next += 1;
                    }
                }
                let _ = out.flush();
            });
            let mut k = 0;
            // with a GPU the loop runs a batch behind: a batch's rescue is aligned while the next one maps
            let mut prev: Option<(Step, Option<Pending>)> = None;
            for next in rx_r.into_iter().map(Some).chain(std::iter::once(None)) {
                let cur = next.map(|mut s| {
                    let p = map_start(opt, idx, &mut s, &mut bufs, acc.as_mut());
                    (s, p)
                });
                let ready = if acc.is_some() { std::mem::replace(&mut prev, cur) } else { cur };
                let Some((mut s, p)) = ready else {
                    if let Some((_, p)) = prev.as_mut() {
                        d2_submit(p, acc.as_ref());
                    }
                    continue;
                };
                if let Some(p) = p {
                    map_finish(opt, idx, &mut s, &mut bufs, p, acc.as_mut());
                }
                // the GPU starts on the newest batch's extension DP once the batch before it has paired
                if let Some((_, p)) = prev.as_mut() {
                    d2_submit(p, acc.as_ref());
                }
                if k > 0 && rx_done.recv().is_err() {
                    break;
                }
                s.n_seq = s.seqs.len();
                s.tot_len = s.seqs.iter().map(|t| t.seq.len() as i64).sum();
                fmt_step(opt, idx, &mut s, rg_id, &mut bufs, fmt_chunk, pool, bam_ctx, &tx_w);
                if tx_w.send(WMsg::End(s)).is_err() {
                    break;
                }
                k += 1;
            }
            drop(tx_w);
            let _ = writer.join();
            return;
        }
        let (tx_w, rx_w) = sync_channel::<Step>(0);
        let out = &mut out;
        let write = &write;
        let writer = sc.spawn(move || {
            for s in rx_w {
                write(s, &mut buf, &mut *out);
            }
            let _ = out.flush();
        });
        let mut prev: Option<(Step, Option<Pending>)> = None;
        for next in rx_r.into_iter().map(Some).chain(std::iter::once(None)) {
            let cur = next.map(|mut s| {
                let p = map_start(opt, idx, &mut s, &mut bufs, acc.as_mut());
                (s, p)
            });
            let ready = if acc.is_some() { std::mem::replace(&mut prev, cur) } else { cur };
            if let Some((mut s, p)) = ready {
                if let Some(p) = p {
                    map_finish(opt, idx, &mut s, &mut bufs, p, acc.as_mut());
                }
                // the GPU starts on the newest batch's extension DP once the batch before it has paired
                if let Some((_, p)) = prev.as_mut() {
                    d2_submit(p, acc.as_ref());
                }
                if tx_w.send(s).is_err() {
                    break;
                }
            } else if let Some((_, p)) = prev.as_mut() {
                d2_submit(p, acc.as_ref());
            }
        }
        drop(tx_w);
        let _ = writer.join();
    });
    if std::env::var_os("SAMTOOLS_RS_GPU_STATS").is_some() {
        if let Ok(st) = D2_STATS.lock() {
            eprintln!(
                "[gpu] extension DP: {} jobs, the GPU on them {:.2} s, the threads waited {:.2} s, the GPU's share of their work {:.3}; {} batches without the GPU",
                st.jobs,
                st.gpu,
                st.wait,
                if st.jobs > 0 { st.share / st.jobs as f64 } else { 0.0 },
                st.batches_cpu
            );
        }
    }
    0
}

fn strerror(e: &std::io::Error) -> String {
    let s = e.to_string();
    match s.find(" (os error") {
        Some(k) => s[..k].to_string(),
        None => s,
    }
}

/// mb_insert_hdr (-H): "@..." escaped, or the @XX\t lines of a file; each -H replaces the previous one.
fn insert_hdr(out: &mut Vec<u8>, s: &[u8]) {
    out.clear();
    let s = crate::format::cs(s);
    if s.first() == Some(&b'@') && s.len() > 4 {
        let d = escape(s);
        out.extend_from_slice(crate::format::cs(&d));
        out.push(b'\n');
    } else if s.first() != Some(&b'@') {
        let f = match GzFile::open(s) {
            Some(f) if s != b"-" => f,
            Some(f) => f,
            None => return,
        };
        let mut ks = KStream::new(f, 0x10000);
        let mut tmp = Vec::new();
        let mut d = 0;
        while ks.getuntil(SEP_LINE, &mut tmp, Some(&mut d), false) >= 0 {
            if tmp.first() == Some(&b'@') && tmp.len() > 4 && tmp[3] == b'\t' {
                out.extend_from_slice(crate::format::cs(&tmp));
                out.push(b'\n');
            }
        }
    }
}

fn long_options() -> Vec<LongOpt> {
    let v: &[(&'static [u8], i32, i32)] = &[
        (b"kalloc", NO_ARG, 301),
        (b"outn", REQ_ARG, 302),
        (b"rescue", REQ_ARG, 304),
        (b"eqx", NO_ARG, 305),
        (b"pe", REQ_ARG, 306),
        (b"long", OPT_ARG, 307),
        (b"adap", REQ_ARG, 308),
        (b"chain-only", NO_ARG, 309),
        (b"meth", NO_ARG, 310),
        (b"hic", NO_ARG, 311),
        (b"xa", REQ_ARG, 312),
        (b"mmap", OPT_ARG, 313),
        (b"xa-ratio", REQ_ARG, 314),
        (b"outs", REQ_ARG, 315),
        (b"dbg-aln-seq", NO_ARG, 601),
        (b"dbg-anchor", NO_ARG, 602),
        (b"dbg-seed", NO_ARG, 603),
        (b"dbg-qname", NO_ARG, 604),
        (b"dbg-aln-pe", NO_ARG, 605),
        (b"dbg-an-pos", NO_ARG, 606),
        // the port's memory settings (opt.rs MemOpt; exact names only, see ketopt::PORT_ONLY)
        (b"mem", REQ_ARG, 701),
        (b"profile", REQ_ARG, 702),
        (b"kcache", REQ_ARG, 703),
        (b"inflight", REQ_ARG, 704),
        (b"fmt-chunk", REQ_ARG, 705),
        (b"read-ahead", REQ_ARG, 706),
        (b"out-buf", REQ_ARG, 707),
        // the port's BAM output (bamout.rs): rs- names, which the C refuses as unknown options
        (b"rs-fixmate", NO_ARG, 708),
        (b"rs-output-fmt", REQ_ARG, 709),
        (b"version", NO_ARG, 901),
        (b"help", NO_ARG, 902),
    ];
    v.iter().map(|&(name, has_arg, val)| LongOpt { name, has_arg, val }).collect()
}

/// printf's %g: 6 significant digits, trailing zeros dropped (the C passes floats promoted to double, so 0.8f prints
/// as 0.8, not 0.800000011920929).
fn fmt_g(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    let e: i32 = format!("{x:.5e}").split('e').nth(1).unwrap().parse().unwrap(); // the exponent after rounding
    let trim = |t: String| if t.contains('.') { t.trim_end_matches('0').trim_end_matches('.').to_string() } else { t };
    if (-4..6).contains(&e) {
        trim(format!("{:.*}", (5 - e) as usize, x))
    } else {
        let m = format!("{x:.5e}");
        let (mant, _) = m.split_once('e').unwrap();
        format!("{}e{}{:02}", trim(mant.to_string()), if e < 0 { '-' } else { '+' }, e.abs())
    }
}

/// A byte count for the usage text: in MiB or KiB when it is a whole number of them (the options themselves take
/// minibwa's decimal k/m/g).
fn fmt_bytes(n: usize) -> String {
    if n > 0 && n.is_multiple_of(1 << 20) {
        format!("{}MiB", n >> 20)
    } else if n > 0 && n.is_multiple_of(1 << 10) {
        format!("{}KiB", n >> 10)
    } else {
        n.to_string()
    }
}

/// The memory settings in effect: a knob over --mem over --profile over the default level.
fn mem_settings(level: Option<i32>, profile: Option<usize>, knobs: &MemKnobs) -> MemOpt {
    let mut m = match (level, profile) {
        (Some(l), _) => MemOpt::level(l),
        (None, Some(p)) => PROFILES[p].3,
        (None, None) => MemOpt::level(MEM_DEFAULT),
    };
    m.kcache = knobs.kcache.unwrap_or(m.kcache);
    m.inflight = knobs.inflight.unwrap_or(m.inflight);
    m.fmt_chunk = knobs.fmt_chunk.unwrap_or(m.fmt_chunk);
    m.read_ahead = knobs.read_ahead.unwrap_or(m.read_ahead);
    m.out_buf = knobs.out_buf.unwrap_or(m.out_buf);
    m
}

/// The memory options given on the command line, each overriding --mem and --profile.
#[derive(Default)]
struct MemKnobs {
    kcache: Option<u32>,
    inflight: Option<usize>,
    fmt_chunk: Option<usize>,
    read_ahead: Option<usize>,
    out_buf: Option<usize>,
}

fn usage_map(to_stdout: bool, o: &Opt, level: Option<i32>, profile: Option<usize>, m: &MemOpt) -> i32 {
    let mut s = String::new();
    s += "Usage: minibwa map [options] <in.idx> <in.fastq>\n";
    s += "Options:\n";
    s += "  Common:\n";
    s += "    -f               output PAF (SAM by default)\n";
    s += &format!("    -t INT           number of worker threads [{}]\n", o.n_thread);
    s += &format!("    -l NUM           treat reads <NUM as short reads in the default adaptive mode [{}]\n", o.max_sr_len);
    s += "    -R STR           SAM read group line in a format like '@RG\\tID:foo\\tSM:bar' []\n";
    s += "    -b STR           output a base alignment tag: cs, ds or MD []\n";
    s += "    --hic            map Hi-C reads; equivalent to option -5P\n";
    s += "    --meth           map *directional* bisulfite sequencing reads\n";
    s += "  Mapping:\n";
    s += &format!("    -k INT           min seed length [{}]\n", o.min_len);
    s += &format!("    -c NUM           max seed occurrences [{}]\n", o.max_occ);
    s += &format!("    -g NUM           max gap size, controlling extension and chain breaking [{}]\n", o.max_gap);
    s += &format!("    -w NUM           bandwidth [{}]\n", o.bw);
    s += &format!("    -W NUM           long bandwidth (for long reads or the adaptive mode) [{}]\n", o.bw_long);
    s += &format!("    -m INT           min chaining score [{}]\n", o.min_chain_score);
    s += &format!("    -p FLOAT         min secondary-to-primary score ratio [{}]\n", fmt_g(o.pri_ratio as f64));
    s += &format!("    -N INT           retain at most INT secondary alignments [{}]\n", o.best_n);
    s += "    --chain-only     perform chaining only without base alignment; force -fP\n";
    s += "    -x STR           preset (sr, lr or adap for mixed short/long reads) [adap]\n";
    s += "  Alignment:\n";
    s += &format!("    -A INT           matching score [{}]\n", o.a);
    s += &format!("    -B INT           mismatching openalty [{}]\n", o.b);
    s += &format!("    -O INT1[,INT2]   gap open penalty [{},{}]\n", o.q, o.q2);
    s += &format!("    -E INT1[,INT2]   gap extension penalty [{},{}]\n", o.e, o.e2);
    s += &format!("    -s INT           suppress alignment with DP score lower than INT*{{-A}} [{}]\n", o.min_dp_max);
    s += "  Paired-end:\n";
    s += "    -P               skip pairing and mate rescue\n";
    s += &format!("    --rescue=INT     mate rescue for up to INT candidates; 0 to skip rescue [{}]\n", o.max_rescue);
    s += "    -I INT[,INT[,INT[,INT]]]\n";
    s += "                     mean, stddev, max and min of isize distribution [inferred]\n";
    s += "  Input/Output:\n";
    s += "    -o FILE          output file name [stdout]\n";
    s += "    -u               don't output unmapped reads\n";
    s += "    --outn=NUM       output up to {NUM,-N} secondary alignments [0]\n";
    s += &format!("    --outs=FLOAT     output a secondary hit if score at least FLOAT*bestScore [{}]\n", fmt_g(o.out_s as f64));
    s += &format!("    --xa=NUM         if <=NUM hits with score >{}% of the best hit, output them to XA [{}]\n", fmt_g(o.out_s as f64 * 100.0), o.xa_max);
    s += "    -y               copy FASTA/Q comments to output\n";
    s += "    -Y               use soft clipping for supplementary alignments\n";
    s += "    -H STR           if STR starts with @, insert to header; or insert lines in file STR []\n";
    s += "    -5               take the alignment with the smallest query position as primary\n";
    s += "    -K NUM1[,NUM2]   process NUM1-NUM2 bp of query sequences in a batch [100m,1g]\n";
    s += "    --mmap[=lite]    load the index via memory mapped files (slower mapping) []\n";
    s += "    --version        print version number\n";
    s += "    --help           print this help message\n";
    // not in minibwa r429: the port's own settings (opt.rs MemOpt), each in one line (NOTES.md, deliberate differences)
    s += "  Speed and memory (this port only; the SAM is the same at every setting):\n";
    s += &format!("    --mem=INT        set all below, 0 (least memory) to 3; overrides --profile [{}]\n", level.unwrap_or(MEM_DEFAULT));
    s += &format!("    --profile=STR    settings for a class of Mac: small, medium, large, max or auto [{}]\n", profile.map_or("", |p| PROFILES[p].0));
    s += &format!("    --kcache=INT     cache the SA intervals of INT-mers (4^INT*32 bytes), 0 to 12 [{}]\n", m.kcache);
    s += &format!("    --read-ahead=NUM bytes per read file decompressed ahead on threads; 0: as r429 [{}]\n", fmt_bytes(m.read_ahead));
    s += &format!("    --fmt-chunk=INT  fragments per SAM chunk formatted while mapping; 0: as r429 [{}]\n", m.fmt_chunk);
    s += &format!("    --inflight=INT   batches in memory at once, 1 to 3 [{}]\n", m.inflight);
    s += &format!("    --out-buf=NUM    bytes of SAM gathered before each write [{}]\n", fmt_bytes(m.out_buf));
    s += "    (spelled out in full; each of the last five overrides --mem and --profile)\n";
    // not in minibwa r429 either: BAM out of the same process (bamout.rs), rs- options the C refuses
    s += "  Output (this port only; the C refuses these):\n";
    s += "    --rs-output-fmt=STR  sam, or bam[,level=INT]: the BAM `samtools view -O bam,level=INT` makes of the SAM [sam]\n";
    s += "    --rs-fixmate     with bam: `samtools fixmate -m` first; the BAM of `fixmate -m -u - - | view -O bam,...`\n";
    if to_stdout {
        print!("{s}");
        0
    } else {
        eprint!("{s}");
        1
    }
}

fn yes_or_no(o: &mut Opt, flag: u64, name: &[u8], arg: &[u8], yes_to_set: bool) {
    let yes = arg == b"yes" || arg == b"y";
    let no = arg == b"no" || arg == b"n";
    if !yes && !no {
        eprintln!("[WARNING]\x1b[1;31m option '--{}' only accepts 'yes' or 'no'.\x1b[0m", String::from_utf8_lossy(name));
        return;
    }
    if yes == yes_to_set {
        o.flag |= flag;
    } else {
        o.flag &= !flag;
    }
}

fn set_ins_size(o: &mut Opt, arg: &[u8]) {
    let (v, mut p) = c_strtod(arg);
    o.pe_avg = (0.499 + v) as i32;
    o.pe_std = if arg.get(p) == Some(&b',') {
        let (v2, p2) = c_strtod(&arg[p + 1..]);
        p += 1 + p2;
        (0.499 + v2) as i32
    } else {
        (0.499 + o.pe_avg as f64 * 0.1) as i32
    };
    o.pe_hi = if arg.get(p) == Some(&b',') {
        let (v3, p3) = c_strtol(&arg[p + 1..]);
        p += 1 + p3;
        v3 as i32
    } else {
        o.pe_avg + o.pe_std * 4
    };
    o.pe_lo = if arg.get(p) == Some(&b',') {
        let (v4, _) = c_strtol(&arg[p + 1..]);
        v4 as i32
    } else {
        o.pe_avg - o.pe_std * 4
    };
    if o.pe_lo < 1 {
        o.pe_lo = 1;
    }
    o.flag |= F_PE_PREDEF;
}

/// The options left out (`-f`, `--chain-only`, `--meth`): the port's refusal, as samtools-rs words it.
fn refuse() -> i32 {
    eprintln!("minibwa map: option not supported by this port");
    1
}

/// main_map
pub fn main_map(mut argv: Vec<Vec<u8>>) -> i32 {
    const OPT_STR: &[u8] = b"x:o:k:c:m:p:A:B:U:b:O:E:t:K:N:PyYR:H:aul:w:W:g:5s:fI:";
    let lo = long_options();
    let mut mo = Opt::init();
    let mut o = Ketopt::new();
    loop {
        let c = ketopt(&mut o, &mut argv, true, OPT_STR, &lo);
        if c < 0 {
            break;
        }
        if c == b'x' as i32 {
            let a = o.arg.clone().unwrap_or_default();
            if mo.preset(&a).is_err() {
                eprintln!("[ERROR] unknown preset '{}'", String::from_utf8_lossy(&a));
                return 1;
            }
        } else if c == b':' as i32 {
            eprintln!("[ERROR] missing option argument");
            return 1;
        } else if c == b'?' as i32 {
            eprintln!("[ERROR] unknown option in \"{}\"", String::from_utf8_lossy(crate::format::cs(&argv[o.erri as usize])));
            return 1;
        }
    }
    let mut o = Ketopt::new();
    let mut fn_out: Option<Vec<u8>> = None;
    let mut rg_line: Option<Vec<u8>> = None;
    let mut hdr_ins: Vec<u8> = Vec::new();
    let (mut mem_level, mut profile): (Option<i32>, Option<usize>) = (None, None);
    let mut knobs = MemKnobs::default();
    let mut mmap = None;
    let (mut rs_fixmate, mut rs_fmt): (bool, Option<Option<u8>>) = (false, None);
    loop {
        let c = ketopt(&mut o, &mut argv, true, OPT_STR, &lo);
        if c < 0 {
            break;
        }
        let arg = o.arg.clone().unwrap_or_default();
        let ch = if (0..256).contains(&c) { c as u8 } else { 0 };
        match (c, ch) {
            (_, b'k') => mo.min_len = c_atoi(&arg),
            (_, b'c') => mo.max_occ = parse_num(&arg).0 as i32,
            (_, b'p') => mo.pri_ratio = c_atof(&arg) as f32,
            (_, b'm') => mo.min_chain_score = c_atoi(&arg),
            (_, b'N') => mo.best_n = c_atoi(&arg),
            (_, b'A') => mo.a = c_atoi(&arg),
            (_, b'B') => mo.b = c_atoi(&arg),
            (_, b'U') => mo.pen_unpair = c_atoi(&arg),
            (_, b'l') => mo.max_sr_len = parse_num(&arg).0 as i32,
            (_, b'g') => mo.max_gap = parse_num(&arg).0 as i32,
            (_, b'w') => mo.bw = parse_num(&arg).0 as i32,
            (_, b'W') => mo.bw_long = parse_num(&arg).0 as i32,
            (_, b'a') => mo.flag &= !F_PAF,
            (_, b'f') => return refuse(),
            (_, b'u') => mo.flag |= F_NO_UNMAP,
            (_, b'y') => mo.flag |= F_COPY_COMMENT,
            (_, b'Y') => mo.flag |= F_SUPP_SOFT,
            (_, b'5') => mo.flag |= F_PRIMARY5,
            (_, b'P') => mo.flag |= F_NO_PAIRING,
            (_, b's') => mo.min_dp_max = c_atoi(&arg),
            (_, b'o') => fn_out = Some(arg),
            (_, b't') => mo.n_thread = c_atoi(&arg),
            (_, b'R') => rg_line = Some(arg),
            (_, b'H') => insert_hdr(&mut hdr_ins, &arg),
            (_, b'I') => set_ins_size(&mut mo, &arg),
            (301, _) => {
                // only switches the allocator (no effect on the output); without "=yes|no" the C passes NULL to
                // strcmp and crashes, and so does this
                match o.arg.clone() {
                    Some(a) => yes_or_no(&mut mo, F_NO_KALLOC, b"kalloc", &a, false),
                    None => crate::util::die_segv(),
                }
            }
            (302, _) => mo.out_n = parse_num(&arg).0 as i32,
            (304, _) => mo.max_rescue = c_atoi(&arg),
            (305, _) => mo.flag |= F_EQX,
            (306, _) => yes_or_no(&mut mo, F_PE, b"pe", &arg, true),
            (307, _) => match &o.arg {
                None => mo.flag |= F_LONG,
                Some(a) => {
                    let a = a.clone();
                    yes_or_no(&mut mo, F_LONG, b"long", &a, true)
                }
            },
            (308, _) => yes_or_no(&mut mo, F_ADAP, b"adap", &arg, true),
            (309, _) => return refuse(),
            (310, _) => return refuse(),
            (311, _) => mo.flag |= F_PRIMARY5 | F_NO_PAIRING,
            (312, _) => mo.xa_max = parse_num(&arg).0 as i32,
            (313, _) => {
                // --mmap[=lite]: lite, once given, holds for a later plain --mmap as well
                let lite = arg == b"lite" || mmap == Some(false);
                mmap = Some(!lite);
            }
            (314, _) | (315, _) => mo.out_s = c_atof(&arg) as f32,
            (601..=606, _) => {}
            (708, _) => rs_fixmate = true,
            (709, _) => match crate::bamout::parse_fmt(&arg) {
                Ok(f) => rs_fmt = f,
                Err(()) => {
                    eprintln!("[ERROR] --rs-output-fmt takes sam, bam or bam,level=N (N from 0 to 9)");
                    return 1;
                }
            },
            (701..=707, _) => {
                let bad = |what: &str| {
                    eprintln!("[ERROR] {what}");
                    1
                };
                let n = parse_num(&arg).0;
                match c {
                    701 if (0..=3).contains(&n) => mem_level = Some(n as i32),
                    701 => return bad("--mem takes 0 to 3"),
                    702 if arg == b"auto" => profile = Some(crate::opt::profile_auto()),
                    702 => match PROFILES.iter().position(|p| p.0.as_bytes() == arg.as_slice()) {
                        Some(k) => profile = Some(k),
                        None => return bad("--profile takes auto, small, medium, large or max"),
                    },
                    703 if (0..=12).contains(&n) => knobs.kcache = Some(n as u32),
                    703 => return bad("--kcache takes 0 (no cache) to 12"),
                    704 if (1..=3).contains(&n) => knobs.inflight = Some(n as usize),
                    704 => return bad("--inflight takes 1 to 3"),
                    705 if n >= 0 => knobs.fmt_chunk = Some(n as usize),
                    706 if n >= 0 => knobs.read_ahead = Some(n as usize),
                    707 if n > 0 => knobs.out_buf = Some(n as usize),
                    _ => return bad("bad value for a memory setting"),
                }
            }
            (_, b'K') => {
                let (v, p) = parse_num(&arg);
                mo.mb_size = v;
                mo.max_mb_size = v;
                if arg.get(p) == Some(&b',') {
                    mo.max_mb_size = parse_num(&arg[p + 1..]).0;
                }
                if mo.max_mb_size < mo.mb_size {
                    mo.max_mb_size = mo.mb_size;
                }
            }
            (_, b'O') => {
                let (v, p) = c_strtol(&arg);
                mo.q = v as i32;
                mo.q2 = v as i32;
                if arg.get(p) == Some(&b',') {
                    mo.q2 = c_strtol(&arg[p + 1..]).0 as i32;
                }
            }
            (_, b'E') => {
                let (v, p) = c_strtol(&arg);
                mo.e = v as i32;
                mo.e2 = v as i32;
                if arg.get(p) == Some(&b',') {
                    mo.e2 = c_strtol(&arg[p + 1..]).0 as i32;
                }
            }
            (_, b'b') => {
                mo.flag &= !(F_WRITE_CS | F_WRITE_DS | F_WRITE_MD);
                match arg.as_slice() {
                    b"cs" => mo.flag |= F_WRITE_CS,
                    b"ds" => mo.flag |= F_WRITE_DS,
                    b"MD" | b"md" => mo.flag |= F_WRITE_MD,
                    _ => {
                        mo.flag |= F_WRITE_CS;
                        eprintln!("[WARNING]\x1b[1;31m -b only takes 'cs', 'ds' or 'MD'. Invalid values are assumed to be 'cs'.\x1b[0m");
                    }
                }
            }
            (901, _) => {
                println!("{}", crate::version());
                std::process::exit(0);
            }
            (902, _) => return usage_map(true, &mo, mem_level, profile, &mem_settings(mem_level, profile, &knobs)),
            _ => {}
        }
    }
    if mo.flag & F_NO_ALN != 0 {
        mo.flag |= F_NO_PAIRING | F_PAF;
    }
    if rs_fixmate && rs_fmt.is_none() {
        eprintln!("[ERROR] --rs-fixmate writes BAM: it needs --rs-output-fmt bam (or bam,level=N)");
        return 1;
    }
    let bam = rs_fmt.map(|level| BamOpt { level, fixmate: rs_fixmate });
    if argv.len() - o.ind < 2 {
        return usage_map(false, &mo, mem_level, profile, &mem_settings(mem_level, profile, &knobs));
    }
    let mem = mem_settings(mem_level, profile, &knobs);
    if crate::VERBOSE >= 4 {
        if let Some(p) = profile {
            eprintln!("[M::main_map] profile {}", PROFILES[p].0);
        }
    }
    let idx = match idx_load(&argv[o.ind], mem.kcache, mmap) {
        Some(x) => x,
        None => {
            eprintln!("[E::main_map] failed to load the index. ABORT!");
            die_abort();
        }
    };
    if crate::VERBOSE >= 3 {
        eprintln!("[M::main_map::{:.3}*{:.2}] index loaded", realtime(), percent_cpu());
    }
    let mut hdr = Vec::new();
    let rg_id = match sam_hdr(&mut hdr, &idx.l2b, rg_line.as_deref(), crate::MB_VERSION, &argv) {
        Ok(id) => id,
        Err(()) => return 1,
    };
    if !hdr_ins.is_empty() {
        hdr.extend_from_slice(crate::format::cs(&hdr_ins));
    }
    let files: Vec<Vec<u8>> = argv[o.ind + 1..].to_vec();
    map_file(&mo, &mem, &idx, &files, &hdr, fn_out.as_deref(), &rg_id, bam.as_ref());
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fmt_g_is_printf_g() {
        assert_eq!(fmt_g(0.8f32 as f64), "0.8");
        assert_eq!(fmt_g(0.5f32 as f64), "0.5");
        assert_eq!(fmt_g(0.8f32 as f64 * 100.0), "80");
        assert_eq!(fmt_g(0.0), "0");
        assert_eq!(fmt_g(1e-5), "1e-05");
        assert_eq!(fmt_g(123456789.0), "1.23457e+08");
        assert_eq!(fmt_g(999999.5), "1e+06");
        assert_eq!(fmt_g(0.0001234), "0.0001234");
    }

    #[test]
    fn mem_settings_precedence() {
        let k = MemKnobs { kcache: Some(9), ..Default::default() };
        let m = mem_settings(Some(0), Some(PROFILES.len() - 1), &k);
        assert_eq!(m, MemOpt { kcache: 9, ..MemOpt::level(0) });
        assert_eq!(mem_settings(None, Some(0), &MemKnobs::default()), PROFILES[0].3);
        assert_eq!(mem_settings(None, None, &MemKnobs::default()), MemOpt::level(MEM_DEFAULT));
        assert_eq!(fmt_bytes(8 << 20), "8MiB");
        assert_eq!(fmt_bytes(0), "0");
        assert_eq!(fmt_bytes(1000), "1000");
    }
}

/// map's pipeline under shuttle's schedulers (`RUSTFLAGS="--cfg shuttle" cargo test --bin minibwa shuttle_`): with
/// -t 2 (read ahead, map and write in turn) and -t 3 with SAM chunks formatted on the mapping threads, on a small
/// genome and batches of a few reads, the SAM is the one -t 1 writes (the @PG line aside, as in the C) under
/// every schedule tried, and every thread ends.
#[cfg(all(test, shuttle))]
mod shuttle_tests {
    fn a(s: &str) -> Vec<u8> {
        s.as_bytes().to_vec()
    }

    #[test]
    fn shuttle_minibwa_map_threads() {
        let dir = std::env::temp_dir().join(format!("mbw-shuttle-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let _tmp = crate::conc::TmpPath(dir.clone());
        let p = move |n: &str| dir.join(n).to_str().unwrap().to_string();
        // a pseudo-random genome of three contigs, and 160 reads of 80 bp from it with a mismatch each
        let mut x: u64 = 88172645463325252;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut fa = String::new();
        let mut ctg = Vec::new();
        for c in 0..3 {
            let s: Vec<u8> = (0..3000).map(|_| b"ACGT"[(rnd() % 4) as usize]).collect();
            fa += &format!(">c{c}\n{}\n", String::from_utf8_lossy(&s));
            ctg.push(s);
        }
        std::fs::write(p("ref.fa"), fa).unwrap();
        let mut fq = String::new();
        for i in 0..160 {
            let c = &ctg[i % 3];
            let at = (rnd() % (c.len() as u64 - 80)) as usize;
            let mut r = c[at..at + 80].to_vec();
            let m = (rnd() % 80) as usize;
            r[m] = if r[m] == b'A' { b'C' } else { b'A' };
            fq += &format!("@r{i}\n{}\n+\n{}\n", String::from_utf8_lossy(&r), "I".repeat(80));
        }
        std::fs::write(p("reads.fq"), fq).unwrap();
        assert_eq!(super::super::mbindex::main_index(vec![a("index"), a(&p("ref.fa")), a(&p("ref.fa"))]), 0);
        let p2 = p.clone();
        let map = move |t: &str, extra: &[&str]| -> String {
            let out = p(&format!("t{t}.sam"));
            let mut argv = vec![a("map"), a("-t"), a(t), a("-Y"), a("-K"), a("2000")];
            argv.extend(extra.iter().map(|s| a(s)));
            argv.extend([a("-o"), a(&out), a(&p("ref.fa")), a(&p("reads.fq"))]);
            assert_eq!(super::main_map(argv), 0);
            let s = std::fs::read_to_string(&out).unwrap();
            s.lines().filter(|l| !l.starts_with("@PG")).collect::<Vec<_>>().join("\n")
        };
        // --rs-output-fmt bam with --rs-fixmate: the records after the header (the @PG CL names -t)
        let bam = move |t: &str, extra: &[&str]| -> Vec<u8> {
            use std::io::Read;
            let out = p2(&format!("t{t}.bam"));
            let mut argv = vec![a("map"), a("-t"), a(t), a("-Y"), a("-K"), a("2000"), a("--rs-fixmate"), a("--rs-output-fmt"), a("bam,level=0")];
            argv.extend(extra.iter().map(|s| a(s)));
            argv.extend([a("-o"), a(&out), a(&p2("ref.fa")), a(&p2("reads.fq"))]);
            assert_eq!(super::main_map(argv), 0);
            let mut d = Vec::new();
            noodles_bgzf::io::Reader::new(std::fs::File::open(&out).unwrap()).read_to_end(&mut d).unwrap();
            let l_text = u32::from_le_bytes(d[4..8].try_into().unwrap()) as usize;
            d.split_off(8 + l_text)
        };
        shuttle::check_pct(
            move || {
                let want = map("1", &[]);
                assert!(want.lines().filter(|l| !l.starts_with('@')).count() == 160);
                assert!(map("2", &[]) == want, "-t 2 differs");
                assert!(map("3", &["--fmt-chunk=8", "--read-ahead=512"]) == want, "-t 3 differs");
                let want = bam("1", &[]);
                assert!(bam("3", &["--fmt-chunk=8", "--read-ahead=512"]) == want, "-t 3 BAM differs");
            },
            15,
            3,
        );
    }
}

/// `--rs-output-fmt bam` and `--rs-fixmate`: the records made directly on the mapping threads (-t 3, SAM chunks; bamrec.rs)
/// are byte for byte the ones samtools' own code makes from the SAM text (-t 1: each line through sam_parse1, as
/// `samtools view` and `samtools fixmate` read it), on pairs and single reads with secondary, supplementary and
/// unmapped records, XA and SA tags, MD, lower-case bases, N, and FASTQ comments copied as tags.
#[cfg(all(test, not(shuttle)))]
mod bam_tests {
    use std::io::Read;

    fn a(s: &str) -> Vec<u8> {
        s.as_bytes().to_vec()
    }

    /// The records of a BAM file: its data after the header.
    fn records(path: &str) -> Vec<u8> {
        let mut d = Vec::new();
        noodles_bgzf::io::Reader::new(std::fs::File::open(path).unwrap()).read_to_end(&mut d).unwrap();
        assert_eq!(&d[..4], b"BAM\x01");
        let l_text = u32::from_le_bytes(d[4..8].try_into().unwrap()) as usize;
        let mut p = 8 + l_text;
        let n_ref = u32::from_le_bytes(d[p..p + 4].try_into().unwrap());
        p += 4;
        for _ in 0..n_ref {
            p += 4 + u32::from_le_bytes(d[p..p + 4].try_into().unwrap()) as usize + 4;
        }
        d.split_off(p)
    }

    #[test]
    fn bam_records_as_samtools_parses_the_sam() {
        let dir = std::env::temp_dir().join(format!("mbw-bam-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        struct Rm(std::path::PathBuf);
        impl Drop for Rm {
            fn drop(&mut self) {
                let _ = std::fs::remove_dir_all(&self.0);
            }
        }
        let _tmp = Rm(dir.clone());
        let p = move |n: &str| dir.join(n).to_str().unwrap().to_string();
        let mut x: u64 = 0x9E3779B97F4A7C15;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut seq = |n: usize, rnd: &mut dyn FnMut() -> u64| -> Vec<u8> { (0..n).map(|_| b"ACGT"[(rnd() % 4) as usize]).collect() };
        // c1 holds a copy of part of c0: reads from there map twice (secondary, XA)
        let c0 = seq(6000, &mut rnd);
        let mut c1 = seq(2000, &mut rnd);
        c1.extend_from_slice(&c0[1000..2600]);
        c1.extend(seq(1500, &mut rnd));
        let c2 = seq(5000, &mut rnd);
        let ctg = [c0, c1, c2];
        let fa: String = ctg.iter().enumerate().map(|(i, s)| format!(">c{i}\n{}\n", String::from_utf8_lossy(s))).collect();
        std::fs::write(p("ref.fa"), fa).unwrap();
        let rc = |s: &[u8]| -> Vec<u8> {
            s.iter().rev().map(|&c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', c => c }).collect()
        };
        let (mut f1, mut f2) = (String::new(), String::new());
        for i in 0..400 {
            let c = &ctg[i % 3];
            let ins = 250 + (rnd() % 120) as usize;
            let at = (rnd() % (c.len() - ins) as u64) as usize;
            let mut r1 = c[at..at + 100].to_vec();
            let mut r2 = rc(&c[at + ins - 100..at + ins]);
            match i % 20 {
                0 | 1 => r1 = seq(100, &mut rnd),                   // unmapped
                2 => r2 = seq(100, &mut rnd),                       // mate unmapped
                3 | 4 => r1[60..].copy_from_slice(&ctg[2][(at % 4000)..(at % 4000) + 40]), // chimeric: supplementary
                5 => r1.iter_mut().take(30).for_each(|c| *c = c.to_ascii_lowercase()),
                6 => r2[40..44].copy_from_slice(b"NNNN"),
                _ => {}
            }
            for r in [&mut r1, &mut r2] {
                let m = (rnd() % 100) as usize;
                r[m] = if r[m] == b'A' { b'C' } else { b'A' };
            }
            let q: String = (0..100).map(|_| (b'#' + (rnd() % 40) as u8) as char).collect();
            f1 += &format!("@p{i} BC:Z:AC{}\n{}\n+\n{q}\n", i % 7, String::from_utf8_lossy(&r1));
            f2 += &format!("@p{i} BC:Z:AC{}\n{}\n+\n{q}\n", i % 7, String::from_utf8_lossy(&r2));
        }
        std::fs::write(p("r1.fq"), f1).unwrap();
        std::fs::write(p("r2.fq"), f2).unwrap();
        assert_eq!(super::super::mbindex::main_index(vec![a("index"), a(&p("ref.fa")), a(&p("ref.fa"))]), 0);
        let map = |t: &str, extra: &[&str], fq: &[&str], out: &str| {
            let mut argv = vec![a("map"), a("-t"), a(t), a("-K"), a("3000"), a("-R"), a("@RG\\tID:g\\tSM:s")];
            argv.extend(extra.iter().map(|s| a(s)));
            argv.extend([a("-o"), a(&p(out)), a(&p("ref.fa"))]);
            argv.extend(fq.iter().map(|f| a(&p(f))));
            assert_eq!(super::main_map(argv), 0);
            records(&p(out))
        };
        // the reads make every kind of record the test is about
        let mut argv = vec![a("map"), a("-t"), a("1"), a("--outn=5"), a("--xa=10"), a("-o"), a(&p("all.sam")), a(&p("ref.fa"))];
        argv.extend([a(&p("r1.fq")), a(&p("r2.fq"))]);
        assert_eq!(super::main_map(argv), 0);
        let sam = std::fs::read_to_string(p("all.sam")).unwrap();
        let recs: Vec<Vec<&str>> = sam.lines().filter(|l| !l.starts_with('@')).map(|l| l.split('\t').collect()).collect();
        let has_flag = |f: u32| recs.iter().any(|r| r[1].parse::<u32>().unwrap() & f != 0);
        assert!(has_flag(0x100) && has_flag(0x800) && has_flag(0x4) && has_flag(0x8) && has_flag(0x10), "the reads lack a kind of record");
        assert!(sam.contains("\tXA:Z:") && sam.contains("\tSA:Z:") && sam.contains("\tn2:i:"), "no XA or SA tags");
        assert!(recs.iter().any(|r| r[5].contains('H')), "no hard clips (supplementary records without -Y)");
        let mut n_cases = 0;
        for opts in [&[][..], &["-Y"], &["-Y", "-y"], &["-Y", "--outn=5", "--xa=10"], &["-b", "MD"]] {
            for fq in [&["r1.fq", "r2.fq"][..], &["r1.fq"]] {
                for fix in [&["--rs-output-fmt", "bam,level=0"][..], &["--rs-fixmate", "--rs-output-fmt", "bam,level=0"]] {
                    let o: Vec<&str> = opts.iter().chain(fix.iter()).copied().collect();
                    let via_text = map("1", &o, fq, "text.bam");
                    let mut o3 = o.clone();
                    o3.push("--fmt-chunk=16");
                    let direct = map("3", &o3, fq, "direct.bam");
                    assert!(via_text.len() > 10000, "{o:?} {fq:?}: too few records");
                    assert!(via_text == direct, "{o:?} {fq:?}: the direct records differ from sam_parse1's");
                    n_cases += 1;
                }
            }
        }
        assert_eq!(n_cases, 20);
    }
}
