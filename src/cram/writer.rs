//! The CRAM writer (htslib's cram_fd in write mode): the file definition and header container
//! (cram_write_SAM_hdr), records gathered into containers (cram_put_bam_seq, cram_next_container), each
//! container encoded and written (cram_flush_container), the .crai lines of --write-index (cram_index_slice) and
//! the EOF container (cram_close).

use std::collections::{BTreeMap, HashMap, VecDeque};
use std::io::Write;
use crate::conc::sync::atomic::{AtomicBool, Ordering};
use crate::conc::sync::mpsc::{Receiver, SyncSender, sync_channel};
use crate::conc::sync::{Arc, Condvar, Mutex};
use crate::conc::thread::JoinHandle;

use super::encode::{self, Blk, CompCtx, CompOpts, Container, EncCtx, FdRef, Metrics, DS_END, FILE_HEADER};
use super::index::GzWriter;
use super::refs::Refs;
use crate::bam::{Header, Record};

const SEQS_PER_SLICE: i32 = 10000;
const BASES_PER_SLICE: i64 = SEQS_PER_SLICE as i64 * 500;

/// The CRAM output options (cram_set_option values, hts_opt names).
#[derive(Clone, Debug)]
pub struct CramOpts {
    pub major: i32,
    pub minor: i32,
    pub level: i32,
    pub embed_ref: i32,
    pub no_ref: i32,
    pub seqs_per_slice: i32,
    pub bases_per_slice: i64,
    pub slices_per_container: i32,
    pub multi_seq: i32,
    pub use_tok: bool,
    pub use_rans: bool,
}

impl Default for CramOpts {
    fn default() -> Self {
        CramOpts {
            major: 3,
            minor: 1,
            level: 5,
            embed_ref: -1,
            no_ref: 0,
            seqs_per_slice: SEQS_PER_SLICE,
            bases_per_slice: BASES_PER_SLICE,
            slices_per_container: 1,
            multi_seq: -1,
            use_tok: true,
            use_rans: true,
        }
    }
}

impl CramOpts {
    /// version=: CRAM_OPT_VERSION, which also resets use_rans and use_tok.
    pub fn set_version(&mut self, major: i32, minor: i32) {
        self.major = major;
        self.minor = minor;
        self.use_rans = major >= 3;
        self.use_tok = major == 3 && minor >= 1;
    }

    /// seqs_per_slice=
    pub fn set_seqs_per_slice(&mut self, n: i32) {
        self.seqs_per_slice = n;
        if self.bases_per_slice == BASES_PER_SLICE {
            self.bases_per_slice = n as i64 * 500;
        }
    }

    /// The fast profile (HTS_PROFILE_FAST); small and archive need codecs this port does not write.
    pub fn profile_fast(&mut self) {
        if self.level == 5 {
            self.level = 1;
        }
        self.use_tok = false;
        self.seqs_per_slice = 10000;
        if self.bases_per_slice == BASES_PER_SLICE {
            self.bases_per_slice = self.seqs_per_slice as i64 * 500;
        }
    }

    /// cram_dopen's level from the mode (`mode_level`), then hts_opt_apply of the options in their order. Err:
    /// the message to print (an option this port does not write, or htslib's own error lines).
    pub fn from_options(list: &[(Vec<u8>, Vec<u8>)], mode_level: Option<i32>) -> Result<(CramOpts, Option<String>), String> {
        let mut o = CramOpts::default();
        if let Some(l) = mode_level {
            o.level = l;
        }
        let mut reference = None;
        let unsupported = |k: &[u8], v: &[u8]| {
            Err(format!(
                "CRAM output option \"{}={}\" is not supported by this port",
                String::from_utf8_lossy(k),
                String::from_utf8_lossy(v)
            ))
        };
        for (k, v) in list {
            let int = || crate::getopt::strtol(v, 10).0 as i32;
            match k.as_slice() {
                b"version" => {
                    let t = String::from_utf8_lossy(v).into_owned();
                    let mut it = t.splitn(2, '.');
                    let maj = it.next().and_then(|x| x.trim().parse::<i32>().ok());
                    let min = it.next().and_then(|x| {
                        let d: String = x.chars().take_while(|c| c.is_ascii_digit() || *c == '-' || *c == '+').collect();
                        d.parse::<i32>().ok()
                    });
                    match (maj, min) {
                        (Some(3), Some(m)) if m == 0 || m == 1 => o.set_version(3, m),
                        (Some(1), Some(0)) | (Some(2), Some(0)) | (Some(2), Some(1)) => return unsupported(k, v),
                        (Some(_), Some(_)) => {
                            return Err("[E::cram_set_voption] Unknown version string; use 1.0, 2.0, 2.1, 3.0 or 3.1".into());
                        }
                        _ => return Err(format!("[E::cram_set_voption] Malformed version string {t}")),
                    }
                }
                b"embed_ref" => {
                    o.embed_ref = int();
                }
                b"no_ref" => o.no_ref = int(),
                b"seqs_per_slice" => o.set_seqs_per_slice(int()),
                b"bases_per_slice" => o.bases_per_slice = int() as i64,
                b"slices_per_container" => o.slices_per_container = int(),
                b"multi_seq_per_slice" => o.multi_seq = int(),
                b"level" => o.level = int(),
                b"use_tok" => o.use_tok = int() != 0,
                b"use_rans" => o.use_rans = int() != 0,
                b"fast" => o.profile_fast(),
                b"normal" => {}
                b"reference" => reference = Some(String::from_utf8_lossy(v).into_owned()),
                b"decode_md" | b"verbosity" | b"nthreads" | b"required_fields" | b"cache_size" | b"block_size" | b"filter"
                | b"name_prefix" => {}
                b"use_bzip2" | b"use_lzma" | b"use_fqz" | b"use_arith" | b"pos_delta" | b"ignore_md5" | b"lossy_names"
                | b"store_md" | b"store_nm" | b"remove_ur" => {
                    if int() != 0 {
                        return unsupported(k, v);
                    }
                }
                _ => return unsupported(k, v),
            }
        }
        Ok((o, reference))
    }
}

/// The writer.
pub struct CramWriter {
    file_id: [u8; 20],
    pub o: CramOpts,
    ref_fn: Option<String>,
    /// What the containers' records need: the references, @RG names, @SQ M5s.
    shared: Arc<Shared>,
    /// The writing end (the block compression state, the output, the index); the pipeline's while it runs.
    sink: Option<Box<Sink>>,
    /// With threads: the containers encoded on worker threads and written in order (see Pipe).
    pipe: Option<Pipe>,
    ctr: Option<Container>,
    record_counter: i64,
    last_slice: i32,
    last_ri_count: i32,
    /// For each reference, none first: the last container with a record on it (count_refs), as `ref_stamp` numbers them.
    ref_seen: Vec<u64>,
    ref_stamp: u64,
    last_mapped: i32,
    multi_seq_user: i32,
    unsorted: bool,
    nref: usize,
    /// The .crai's bytes once closed.
    pub index_bytes: Option<Vec<u8>>,
    /// Set by a failed write or encode: nothing more is written, close fails.
    failed: bool,
    threads: usize,
    /// Records to reuse for the container's copies.
    spare_recs: Vec<Record>,
    /// The reference of the last single-reference container prepared (-1: none).
    prep_tid: i32,
}

/// The parts of cram_fd a container's records need while they are encoded (on any thread).
struct Shared {
    major: i32,
    minor: i32,
    refs: Refs,
    rg: encode::FxMap<Vec<u8>, i32>,
    m5: Vec<Option<Vec<u8>>>,
    validated: Mutex<Vec<bool>>,
    /// fd->embed_ref, fd->no_ref, fd->no_ref_counter (fd->ref_lock): new containers take them, encoding changes them.
    fdref: Mutex<FdRef>,
    /// @SQ LN of each reference.
    ln: Vec<i64>,
    /// Records of encoded containers, to be reused (fd->bl).
    spare: Mutex<Vec<Vec<Record>>>,
}

impl Shared {
    fn new(
        o: &CramOpts,
        refs: Refs,
        rg: encode::FxMap<Vec<u8>, i32>,
        m5: Vec<Option<Vec<u8>>>,
        validated: Vec<bool>,
        ln: Vec<i64>,
    ) -> Shared {
        Shared {
            major: o.major,
            minor: o.minor,
            refs,
            rg,
            m5,
            validated: Mutex::new(validated),
            fdref: Mutex::new(FdRef { embed_ref: o.embed_ref, no_ref: o.no_ref, no_ref_counter: 0 }),
            ln,
            spare: Mutex::new(Vec::new()),
        }
    }

    fn fd(&self) -> crate::conc::sync::MutexGuard<'_, FdRef> {
        self.fdref.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// cram_encode_container up to the compression.
    fn encode_records(&self, c: &mut Container) -> Result<(), ()> {
        self.with_ctx(|ec| c.encode_records(ec))
    }

    /// Container::prepare: the reference mode, on the writing thread (an error is kept for the encoder).
    fn prepare(&self, c: &mut Container) {
        let _ = self.with_ctx(|ec| c.prepare(ec));
    }

    /// Container::encode_rest, on an encoding thread.
    fn encode_rest(&self, c: &mut Container) -> Result<(), ()> {
        self.with_ctx(|ec| c.encode_rest(ec))
    }

    fn with_ctx<T>(&self, f: impl FnOnce(&mut EncCtx) -> T) -> T {
        let mut ec = EncCtx {
            major: self.major,
            minor: self.minor,
            refs: &self.refs,
            rg_names: &self.rg,
            m5: &self.m5,
            validated: &self.validated,
            fdref: &self.fdref,
            ln: &self.ln,
            spare: &self.spare,
        };
        f(&mut ec)
    }
}

/// The writing end: the metrics and fd->tags_used the compression goes by (container after container), the
/// output and its .crai.
struct Sink {
    out: Box<dyn Write + Send>,
    pos: u64,
    idx: Option<GzWriter>,
    failed: bool,
    o: CompOpts,
    minor: i32,
    use_rans: bool,
    use_tok: bool,
    metrics: Vec<Metrics>,
    tag_metrics: HashMap<u32, Metrics>,
    tags_global: crate::khash::KHash<u8>,
}

impl Sink {
    fn write(&mut self, b: &[u8]) -> Result<(), ()> {
        if self.out.write_all(b).is_err() {
            self.failed = true;
            return Err(());
        }
        self.pos += b.len() as u64;
        Ok(())
    }

    fn cx(&mut self) -> CompCtx<'_> {
        CompCtx {
            o: self.o,
            minor: self.minor,
            use_rans: self.use_rans,
            use_tok: self.use_tok,
            metrics: &mut self.metrics,
            tag_metrics: &mut self.tag_metrics,
            tags_global: &mut self.tags_global,
        }
    }

    /// The state the compression goes by, to start over from.
    fn snapshot(&self) -> Snap {
        Snap { metrics: self.metrics.clone(), tag_metrics: self.tag_metrics.clone(), tags_global: self.tags_global.clone() }
    }

    fn restore(&mut self, s: &Snap) {
        self.metrics.clone_from(&s.metrics);
        self.tag_metrics.clone_from(&s.tag_metrics);
        self.tags_global = s.tags_global.clone();
    }

    /// The rest of cram_flush_container_mt for a container whose records are encoded: the metrics reset at a
    /// mapped to unmapped switch (`reset`), the compression, the writing.
    fn finish(&mut self, mut c: Container, reset: bool) -> Result<(), ()> {
        if reset {
            for m in self.metrics.iter_mut() {
                m.reset();
            }
        }
        let mut cx = CompCtx {
            o: self.o,
            minor: self.minor,
            use_rans: self.use_rans,
            use_tok: self.use_tok,
            metrics: &mut self.metrics,
            tag_metrics: &mut self.tag_metrics,
            tags_global: &mut self.tags_global,
        };
        if c.compress(&mut cx).is_err() {
            self.encode_failed();
            return Err(());
        }
        self.write_container(&c)
    }

    /// A container that could not be encoded: with threads, cram_flush_thread says so.
    fn encode_failed(&mut self) {
        self.failed = true;
        if self.o.threads >= 1 {
            hts_err!("[E::cram_flush_thread] Call to cram_encode_container failed");
        }
    }

    /// cram_flush_container2: the container header, the compression header, the slices; the index lines.
    fn write_container(&mut self, c: &Container) -> Result<(), ()> {
        let c_offset = self.pos;
        let mut buf = Vec::new();
        container_header(
            &mut buf,
            self.o.major,
            c.length,
            c.ref_seq_id,
            c.ref_seq_start as i32,
            c.ref_seq_span as i32,
            c.num_records,
            c.record_counter,
            c.num_bases,
            c.num_blocks,
            &c.landmarks,
            c.multi_seq,
        );
        let hdr_size = buf.len() as u64;
        // c.length: the blocks' sizes (layout)
        buf.reserve_exact(c.length.max(0) as usize);
        c.comp_hdr_block.as_ref().unwrap().write_to(&mut buf);
        let mut lines = Vec::new();
        for s in c.slices.iter().take(c.curr_slice as usize) {
            let spos = buf.len() as u64 - hdr_size;
            s.hdr_block.as_ref().unwrap().write_to(&mut buf);
            for b in &s.blocks {
                b.write_to(&mut buf);
            }
            let sz = buf.len() as u64 - hdr_size - spos;
            if self.idx.is_some() {
                if sz > i32::MAX as u64 {
                    hts_err!("[E::cram_index_slice] CRAM slice is too big ({sz} bytes)");
                    self.failed = true;
                    return Err(());
                }
                match s.index_ranges() {
                    Ok(v) => {
                        for (r, st, sp) in v {
                            lines.extend_from_slice(format!("{r}\t{st}\t{sp}\t{c_offset}\t{spos}\t{sz}\n").as_bytes());
                        }
                    }
                    Err(_) => {
                        self.failed = true;
                        return Err(());
                    }
                }
            }
        }
        self.write(&buf)?;
        if let Some(g) = self.idx.as_mut()
            && g.write(&lines).is_err()
        {
            self.failed = true;
            return Err(());
        }
        Ok(())
    }
}

/// A job for the record encoders: the container's number in the file, the container, the metrics reset.
type Job = (u64, Container, bool);

/// The compression state (Sink's metrics and fd->tags_used) as it was before a container.
struct Snap {
    metrics: Vec<Metrics>,
    tag_metrics: HashMap<u32, Metrics>,
    tags_global: crate::khash::KHash<u8>,
}

/// A compression for the compressing threads: container number, which of its blocks, the data, method, level, strategy.
type CJob = (u64, Which, Arc<Vec<u8>>, i32, i32, i32);

/// A block given to the compressing threads: its index among the container's trials, or in its `ahead`.
#[derive(Clone, Copy)]
enum Which {
    Trial(usize),
    Settled(usize),
}

/// What the encoders and the compressing threads hand the writer thread (with more than one thread).
struct Inbox {
    encoded: BTreeMap<u64, (Result<Container, ()>, bool)>,
    /// Compressed blocks: container number, which block, the method, the compressed data (None: failed).
    results: Vec<Compressed>,
    /// The encoders are done.
    closed: bool,
}

type Compressed = (u64, Which, i32, Option<Vec<u8>>);

struct Ahead2 {
    inbox: Mutex<Inbox>,
    cv: Condvar,
    jobs: Mutex<(VecDeque<CJob>, bool)>,
    jcv: Condvar,
}

/// A container compressed ahead of the ones before it are written.
struct Flight {
    seq: u64,
    c: Result<Container, ()>,
    reset: bool,
    /// The trials guessed for it, each with the block's data while the threads have it; `planned` once they are back
    /// and used.
    trials: Vec<(encode::Trial, Arc<Vec<u8>>)>,
    planned: bool,
    snap: Option<Snap>,
    /// Compressing it ahead failed: it is compressed again in turn, as without threads.
    plan_err: bool,
    ahead: Vec<encode::Ahead>,
    /// For each of `ahead` left for later: the data, and its compression.
    res: Vec<Option<(Arc<Vec<u8>>, Option<Vec<u8>>)>>,
    /// Compressions on the threads.
    pending: usize,
}

/// What the threads tell the caller: a failure, the containers encoded.
struct PipeState {
    failed: AtomicBool,
    /// The containers whose records are encoded.
    encoded: Mutex<u64>,
    encoded_cv: Condvar,
}

/// Containers encoded on `threads` worker threads at once (their records, cram_encode_container up to the
/// compression), after the calling thread has settled their reference mode in order (Container::prepare), and
/// compressed and written in file order by one writer thread: with one thread there, with more ahead of their turn
/// (start_ahead). Only the reference mode and the compression go by state from the containers before, so the bytes
/// are those written without threads.
struct Pipe {
    jobs: Option<SyncSender<Job>>,
    workers: Vec<JoinHandle<()>>,
    writer: Option<JoinHandle<Box<Sink>>>,
    state: Arc<PipeState>,
    submitted: u64,
    /// The writer thread's inbox when it compresses ahead (more than one thread).
    ahead: Option<Arc<Ahead2>>,
}

impl Pipe {
    fn start(threads: usize, shared: Arc<Shared>, sink: Box<Sink>) -> Pipe {
        if threads > 1 {
            return Self::start_ahead(threads, shared, sink);
        }
        Self::start_inorder(threads, shared, sink)
    }

    /// With more than one thread: the containers are encoded on the threads, and compressed ahead of their turn (see
    /// Spec): the blocks whose method the metrics have settled go to the threads, so that the containers' blocks
    /// compress at once, and the writer thread checks, in file order, that each came out as the metrics assumed,
    /// starting over from there without threads where one did not. The bytes are those written without threads.
    fn start_ahead(threads: usize, shared: Arc<Shared>, sink: Box<Sink>) -> Pipe {
        let (jtx, jrx) = sync_channel::<Job>(1);
        let jrx = Arc::new(Mutex::new(jrx));
        let state = Arc::new(PipeState {
            failed: AtomicBool::new(false),
            encoded: Mutex::new(0),
            encoded_cv: Condvar::new(),
        });
        let ab = Arc::new(Ahead2 {
            inbox: Mutex::new(Inbox { encoded: BTreeMap::new(), results: Vec::new(), closed: false }),
            cv: Condvar::new(),
            jobs: Mutex::new((VecDeque::new(), false)),
            jcv: Condvar::new(),
        });
        let max_enc = 2;
        let mut workers = Vec::new();
        for _ in 0..threads {
            let (jrx, shared, state, ab) = (jrx.clone(), shared.clone(), state.clone(), ab.clone());
            workers.push(crate::conc::thread::spawn(move || {
                loop {
                    let job = jrx.lock().unwrap().recv();
                    let Ok((seq, mut c, reset)) = job else { break };
                    let r = if state.failed.load(Ordering::Relaxed) {
                        Err(())
                    } else {
                        shared.encode_rest(&mut c).map(|_| c)
                    };
                    *state.encoded.lock().unwrap() += 1;
                    state.encoded_cv.notify_all();
                    let mut g = ab.inbox.lock().unwrap();
                    // the writer thread takes them in order: wait while too many are ahead of it
                    while g.encoded.len() >= max_enc && g.encoded.keys().next().is_some_and(|&k| k < seq) {
                        g = ab.cv.wait(g).unwrap();
                    }
                    g.encoded.insert(seq, (r, reset));
                    drop(g);
                    ab.cv.notify_all();
                }
            }));
        }
        let (st, ab2) = (state.clone(), ab.clone());
        let writer = crate::conc::thread::spawn(move || run_ahead(sink, st, ab2, threads));
        Pipe { jobs: Some(jtx), workers, writer: Some(writer), state, submitted: 0, ahead: Some(ab) }
    }

    fn start_inorder(threads: usize, shared: Arc<Shared>, mut sink: Box<Sink>) -> Pipe {
        let (jtx, jrx) = sync_channel::<Job>(1);
        let jrx = Arc::new(Mutex::new(jrx));
        let (rtx, rrx) = sync_channel::<(u64, Result<Container, ()>, bool)>(1);
        let state = Arc::new(PipeState {
            failed: AtomicBool::new(false),
            encoded: Mutex::new(0),
            encoded_cv: Condvar::new(),
        });
        let mut workers = Vec::new();
        for _ in 0..threads {
            let (jrx, rtx, shared, state) = (jrx.clone(), rtx.clone(), shared.clone(), state.clone());
            workers.push(crate::conc::thread::spawn(move || {
                loop {
                    let job = jrx.lock().unwrap().recv();
                    let Ok((seq, mut c, reset)) = job else { break };
                    // after a failure the containers are only passed on, to be dropped in order
                    let r = if state.failed.load(Ordering::Relaxed) {
                        Err(())
                    } else {
                        shared.encode_rest(&mut c).map(|_| c)
                    };
                    *state.encoded.lock().unwrap() += 1;
                    state.encoded_cv.notify_all();
                    if rtx.send((seq, r, reset)).is_err() {
                        break;
                    }
                }
            }));
        }
        drop(rtx);
        let st = state.clone();
        let writer = crate::conc::thread::spawn(move || {
            let rrx: Receiver<_> = rrx;
            let mut next = 0u64;
            let mut held: BTreeMap<u64, (Result<Container, ()>, bool)> = BTreeMap::new();
            for (seq, r, reset) in rrx.iter() {
                held.insert(seq, (r, reset));
                while let Some((r, reset)) = held.remove(&next) {
                    let ok = !st.failed.load(Ordering::Relaxed);
                    match r {
                        Ok(c) if ok => {
                            if sink.finish(c, reset).is_err() {
                                st.failed.store(true, Ordering::Relaxed);
                            }
                        }
                        Err(()) if ok => {
                            sink.encode_failed();
                            st.failed.store(true, Ordering::Relaxed);
                        }
                        _ => {}
                    }
                    next += 1;
                }
            }
            sink
        });
        Pipe { jobs: Some(jtx), workers, writer: Some(writer), state, submitted: 0, ahead: None }
    }

    fn submit(&mut self, c: Container, reset: bool) -> Result<(), ()> {
        if self.state.failed.load(Ordering::Relaxed) {
            return Err(());
        }
        let seq = self.submitted;
        self.submitted += 1;
        self.jobs.as_ref().unwrap().send((seq, c, reset)).map_err(|_| ())
    }

    /// Waits until the records of every container submitted are encoded.
    fn wait_encoded(&self) {
        let mut e = self.state.encoded.lock().unwrap();
        while *e < self.submitted && !self.state.failed.load(Ordering::Relaxed) {
            e = self.state.encoded_cv.wait(e).unwrap();
        }
    }

    /// Ends the threads: the sink back, and whether everything was written.
    fn finish(mut self) -> (Box<Sink>, bool) {
        drop(self.jobs.take());
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        if let Some(ab) = &self.ahead {
            ab.inbox.lock().unwrap().closed = true;
            ab.cv.notify_all();
        }
        let sink = self.writer.take().unwrap().join().unwrap_or_else(|_| std::process::abort());
        (sink, !self.state.failed.load(Ordering::Relaxed))
    }
}

/// The writer thread compressing ahead (Pipe::start_ahead), with its compressing threads.
fn run_ahead(mut sink: Box<Sink>, st: Arc<PipeState>, ab: Arc<Ahead2>, threads: usize) -> Box<Sink> {
    let pool: Vec<JoinHandle<()>> = (0..threads)
        .map(|_| {
            let ab = ab.clone();
            crate::conc::thread::spawn(move || {
                loop {
                    let job = {
                        let mut q = ab.jobs.lock().unwrap();
                        loop {
                            if let Some(j) = q.0.pop_front() {
                                break Some(j);
                            }
                            if q.1 {
                                break None;
                            }
                            q = ab.jcv.wait(q).unwrap();
                        }
                    };
                    let Some((seq, which, data, m, l, s)) = job else { break };
                    let c = encode::compress_deferred(&data, m, l, s);
                    // the data is the writer thread's alone again when it has the last result
                    drop(data);
                    ab.inbox.lock().unwrap().results.push((seq, which, m, c));
                    ab.cv.notify_all();
                }
            })
        })
        .collect();
    let max_flight = threads + 2;
    let mut fl: VecDeque<Flight> = VecDeque::new();
    let mut next_plan = 0u64;
    loop {
        // the next container to plan, when its trials are back
        if let Some(f) = fl.iter_mut().find(|f| !f.planned)
            && f.pending == 0
        {
            plan(&mut sink, &st, &ab, f);
            continue;
        }
        // write the containers whose blocks are all back, in order
        while fl.front().is_some_and(|f| f.planned && f.pending == 0) {
            let f = fl.pop_front().unwrap();
            land(&mut sink, &st, &ab, f, &mut fl);
        }
        let mut g = ab.inbox.lock().unwrap();
        if !g.results.is_empty() {
            let rs = std::mem::take(&mut g.results);
            drop(g);
            for r in rs {
                take_result(&mut fl, r);
            }
            continue;
        }
        if fl.len() < max_flight
            && let Some((c, reset)) = g.encoded.remove(&next_plan)
        {
            drop(g);
            ab.cv.notify_all();
            fl.push_back(Flight {
                seq: next_plan,
                c,
                reset,
                trials: Vec::new(),
                planned: false,
                snap: None,
                plan_err: false,
                ahead: Vec::new(),
                res: Vec::new(),
                pending: 0,
            });
            next_plan += 1;
            if !st.failed.load(Ordering::Relaxed) {
                guess_trials(&mut sink, &ab, &mut fl);
            }
            continue;
        }
        if g.closed && g.encoded.is_empty() && fl.is_empty() {
            break;
        }
        drop(ab.cv.wait(g).unwrap());
    }
    ab.jobs.lock().unwrap().1 = true;
    ab.jcv.notify_all();
    for p in pool {
        let _ = p.join();
    }
    sink
}

fn take_result(fl: &mut VecDeque<Flight>, (seq, which, m, c): Compressed) {
    if let Some(f) = fl.iter_mut().find(|f| f.seq == seq) {
        match which {
            Which::Trial(i) => f.trials[i].0.tried.add(m, c),
            Which::Settled(i) => f.res[i].as_mut().unwrap().1 = c,
        }
        f.pending -= 1;
    }
}

/// The trials there will be in the container just taken, the last of `fl`, given to the threads: guessed from the
/// metrics as the containers planned so far left them, taken on by the sizes of the blocks of those not planned yet.
/// How a trial that has yet to end comes out is not known, which can make the guess wrong (see encode::Trial).
fn guess_trials(sink: &mut Sink, ab: &Ahead2, fl: &mut VecDeque<Flight>) {
    let snap = sink.snapshot();
    let mut trials = Vec::new();
    for f in fl.iter_mut().filter(|f| !f.planned) {
        let Ok(c) = &mut f.c else { continue };
        if f.reset {
            sink.metrics.iter_mut().for_each(|m| m.reset());
        }
        trials.clear();
        // nothing is compressed, so nothing can fail
        let _ = c.compress_blocks(&mut sink.cx(), encode::Mode::Guess(&mut trials));
    }
    sink.restore(&snap);
    let f = fl.back_mut().unwrap();
    let Ok(c) = &mut f.c else { return };
    if trials.is_empty() {
        return;
    }
    // the largest blocks first, so that the longest compressions do not start last
    trials.sort_by_key(|t| std::cmp::Reverse(c.block_mut(t.slice, t.blk).uncomp));
    let mut q = ab.jobs.lock().unwrap();
    for (i, t) in trials.into_iter().enumerate() {
        let data = Arc::new(std::mem::take(&mut c.block_mut(t.slice, t.blk).data));
        for (m, l, s) in encode::trial_jobs(sink.o.major, t.method, t.level) {
            q.0.push_back((f.seq, Which::Trial(i), data.clone(), m, l, s));
            f.pending += 1;
        }
        f.trials.push((t, data));
    }
    drop(q);
    ab.jcv.notify_all();
}

/// The data of a block back from the threads, which are done with it.
fn take_data(a: Arc<Vec<u8>>) -> Vec<u8> {
    Arc::try_unwrap(a).unwrap_or_else(|a| a.to_vec())
}

/// Compresses a container ahead: the metrics reset, their state kept, the blocks compressed or left to the threads.
fn plan(sink: &mut Sink, st: &PipeState, ab: &Ahead2, f: &mut Flight) {
    f.planned = true;
    if st.failed.load(Ordering::Relaxed) {
        return;
    }
    let Ok(c) = &mut f.c else { return };
    let mut trials = Vec::new();
    for (t, data) in f.trials.drain(..) {
        c.block_mut(t.slice, t.blk).data = take_data(data);
        trials.push(t);
    }
    if f.reset {
        for m in sink.metrics.iter_mut() {
            m.reset();
        }
    }
    f.snap = Some(sink.snapshot());
    f.ahead.clear();
    if c.compress_blocks(&mut sink.cx(), encode::Mode::Ahead(&mut f.ahead, &mut trials)).is_err() {
        f.plan_err = true;
    }
    f.res = (0..f.ahead.len()).map(|_| None).collect();
    let mut q = ab.jobs.lock().unwrap();
    for (i, a) in f.ahead.iter().enumerate() {
        if let Some((m, l, s, _)) = a.deferred {
            let data = Arc::new(std::mem::take(&mut c.block_mut(a.slice, a.blk).data));
            f.res[i] = Some((data.clone(), None));
            q.0.push_back((f.seq, Which::Settled(i), data, m, l, s));
            f.pending += 1;
        }
    }
    drop(q);
    ab.jcv.notify_all();
}

/// Puts a container's blocks back as they were before it was compressed ahead.
fn unplan(f: &mut Flight) {
    let Ok(c) = &mut f.c else { return };
    for (i, a) in f.ahead.drain(..).enumerate() {
        let b = c.block_mut(a.slice, a.blk);
        if a.deferred.is_some() {
            if let Some((data, _)) = f.res[i].take() {
                b.data = take_data(data);
            }
        } else if let Some(o) = a.orig {
            b.data = o;
        }
        b.method = encode::RAW;
        b.comp = b.uncomp;
    }
    f.res.clear();
    f.plan_err = false;
}

/// The container first in file order, its blocks all back: written when they came out as the metrics assumed,
/// else compressed again from the state before it, and the ones after it compressed ahead again from there.
fn land(sink: &mut Sink, st: &PipeState, ab: &Ahead2, mut f: Flight, fl: &mut VecDeque<Flight>) {
    if !st.failed.load(Ordering::Relaxed) {
        match &mut f.c {
            Err(()) => {
                sink.encode_failed();
                st.failed.store(true, Ordering::Relaxed);
            }
            Ok(c) => {
                let mut ok = !f.plan_err;
                if ok {
                    for (i, a) in f.ahead.iter().enumerate() {
                        let (Some((_, _, _, more)), Some((_, r))) = (a.deferred, &f.res[i]) else { continue };
                        let b = c.block_mut(a.slice, a.blk);
                        match r {
                            Some(v) if (v.len() as i64) < b.uncomp as i64 => {}
                            Some(_) if !more => {}
                            _ => ok = false,
                        }
                    }
                }
                if ok {
                    for (i, a) in f.ahead.iter().enumerate() {
                        let (Some((m, _, _, _)), Some((data, r))) = (a.deferred, f.res[i].take()) else { continue };
                        let b = c.block_mut(a.slice, a.blk);
                        match r {
                            Some(v) if (v.len() as i64) < b.uncomp as i64 => {
                                b.comp = v.len() as i32;
                                b.data = v;
                                b.method = encode::methmap(m);
                            }
                            _ => b.data = take_data(data),
                        }
                    }
                    c.layout(&sink.cx());
                    if sink.write_container(c).is_err() {
                        st.failed.store(true, Ordering::Relaxed);
                    }
                } else {
                    // start over from the state before this container, without threads for it
                    while fl.iter().any(|g| g.pending > 0) {
                        let mut g = ab.inbox.lock().unwrap();
                        while g.results.is_empty() {
                            g = ab.cv.wait(g).unwrap();
                        }
                        let rs = std::mem::take(&mut g.results);
                        drop(g);
                        for r in rs {
                            take_result(fl, r);
                        }
                    }
                    let snap = f.snap.take().unwrap();
                    unplan(&mut f);
                    sink.restore(&snap);
                    let c = f.c.as_mut().unwrap();
                    let r = c.compress(&mut sink.cx());
                    if r.is_err() {
                        sink.encode_failed();
                        st.failed.store(true, Ordering::Relaxed);
                    } else if sink.write_container(c).is_err() {
                        st.failed.store(true, Ordering::Relaxed);
                    }
                    for g in fl.iter_mut().filter(|g| g.planned) {
                        unplan(g);
                        plan(sink, st, ab, g);
                    }
                }
            }
        }
    }
}

/// full_path: an absolute name for a reference given as relative (getcwd + "/").
fn full_path(p: &str) -> String {
    if p.starts_with('/') {
        return p.to_string();
    }
    match std::env::current_dir() {
        Ok(d) => format!("{}/{}", d.display(), p),
        Err(_) => p.to_string(),
    }
}

impl CramWriter {
    /// cram_dopen for writing: `name` is the file name given (its first 20 bytes are the file id).
    pub fn new(out: Box<dyn Write + Send>, name: &str, o: CramOpts) -> CramWriter {
        let mut file_id = [0u8; 20];
        let nb = name.as_bytes();
        let n = nb.len().min(20);
        file_id[..n].copy_from_slice(&nb[..n]);
        let sink = Sink {
            out,
            pos: 0,
            idx: None,
            failed: false,
            o: CompOpts { level: o.level, major: o.major, use_bz2: false, use_lzma: false, threads: 0 },
            minor: o.minor,
            use_rans: o.use_rans,
            use_tok: o.use_tok,
            metrics: (0..DS_END).map(|_| Metrics::new()).collect(),
            tag_metrics: HashMap::new(),
            tags_global: crate::khash::KHash::new(),
        };
        CramWriter {
            file_id,
            multi_seq_user: o.multi_seq,
            shared: Arc::new(Shared::new(&o, Refs::new(Vec::new(), Vec::new(), Vec::new()), Default::default(), Vec::new(), Vec::new(), Vec::new())),
            o,
            ref_fn: None,
            sink: Some(Box::new(sink)),
            pipe: None,
            ctr: None,
            record_counter: 0,
            last_slice: 0,
            last_ri_count: 0,
            ref_seen: Vec::new(),
            ref_stamp: 0,
            last_mapped: 0,
            unsorted: false,
            nref: 0,
            index_bytes: None,
            failed: false,
            threads: 0,
            spare_recs: Vec::new(),
            prep_tid: -1,
        }
    }

    /// cram_load_reference as a CRAM output opens (before its header): Err after htslib's messages when the
    /// reference (a FASTA or its .fai) cannot be opened.
    pub fn check_reference(path: &str) -> Result<(), ()> {
        Refs::new(Vec::new(), Vec::new(), Vec::new()).set_reference(path)
    }

    /// hts_set_fai_filename on a CRAM output (cram_load_reference again, refs_load_fai): `fai` names the index, or a
    /// FASTA whose `.fai` is the index; the FASTA of a `.fai` is the one loaded before (`loaded`) when there is
    /// one. Err after htslib's messages.
    pub fn check_fai(fai: &str, loaded: Option<&str>) -> Result<(), ()> {
        let (fa, idx) = match fai.find("##idx##") {
            Some(i) => (fai[..i].to_string(), fai[i + 7..].to_string()),
            None => match fai.strip_suffix(".fai").filter(|_| fai.len() > 4) {
                Some(f) => (loaded.map(|l| l.to_string()).unwrap_or_else(|| f.to_string()), fai.to_string()),
                None => return Self::check_reference(fai),
            },
        };
        // bgzf_open_ref: the FASTA's own .fai built when missing, then the FASTA opened
        let opened = if std::fs::File::open(format!("{fa}.fai")).is_err() && crate::faidx::fai_build(&fa).is_err() {
            false
        } else if let Err(e) = std::fs::File::open(&fa) {
            eprintln!("{fa}: {}", strerror(&e));
            false
        } else {
            true
        };
        if !opened {
            hts_err!("[E::refs_load_fai] Failed to open reference file '{fa}'");
            return Err(());
        }
        if let Err(e) = std::fs::File::open(&idx) {
            hts_err!("[E::refs_load_fai] Failed to open index file '{idx}'");
            eprintln!("{idx}: {}", strerror(&e));
            return Err(());
        }
        Ok(())
    }

    /// hts_set_threads: worker threads for the block compression (the bytes written do not depend on them).
    pub fn set_threads(&mut self, n: usize) {
        self.threads = n;
        if let Some(s) = self.sink.as_mut() {
            s.o.threads = n;
        }
    }

    /// CRAM_OPT_SHARED_REF, after the header and before the first record: the records are encoded against the sequences
    /// `of` holds. An @SQ M5 is checked against them (validated_md5 is the sequence's), unless both came from one file.
    pub fn share_refs(&mut self, of: &Refs) {
        let Some(s) = Arc::get_mut(&mut self.shared) else { return };
        if s.refs.nref() != of.nref() {
            return;
        }
        if s.refs.ref_fn().is_none() || s.refs.ref_fn() != of.ref_fn() {
            s.validated.lock().unwrap_or_else(|e| e.into_inner()).fill(false);
        }
        s.refs = s.refs.sharing(of);
    }

    /// Writes the .crai while writing (fd->idxfp).
    pub fn enable_index(&mut self) -> Result<(), ()> {
        self.sink.as_mut().unwrap().idx = Some(GzWriter::new().ok_or(())?);
        Ok(())
    }

    /// Writes to the output (before the pipeline starts or after it ends).
    fn write(&mut self, b: &[u8]) -> Result<(), ()> {
        let s = self.sink.as_mut().unwrap();
        let r = s.write(b);
        if r.is_err() {
            self.failed = true;
        }
        r
    }

    fn opts(&self) -> CompOpts {
        CompOpts { level: self.o.level, major: self.o.major, use_bz2: false, use_lzma: false, threads: self.threads }
    }

    /// sam_hdr_write for CRAM (cram_set_header2, cram_load_reference, cram_write_SAM_hdr): the file definition and
    /// the header container, with @SQ M5 (and UR when a reference is given) filled in. `reference` is the -T file.
    pub fn write_header(&mut self, h: &Header, reference: Option<&str>) -> Result<(), ()> {
        let mut h = Header { text: h.out_text().into_owned(), names: h.names.clone(), lens: h.lens.clone(), hrecs: None };
        h.fill_hrecs()?;
        // file definition
        let mut fdef = Vec::with_capacity(26);
        fdef.extend_from_slice(b"CRAM");
        fdef.push(self.o.major as u8);
        fdef.push(self.o.minor as u8);
        fdef.extend_from_slice(&self.file_id);
        self.write(&fdef)?;

        // refs_from_header
        let hr = h.hrecs.as_ref().unwrap();
        let nref = hr.nref();
        let mut names = Vec::with_capacity(nref);
        let mut m5 = Vec::with_capacity(nref);
        let mut ur = Vec::with_capacity(nref);
        let mut sq_line = Vec::with_capacity(nref);
        for i in 0..nref {
            let name = hr.refs[i].name.clone();
            let line = hr.find_type_id(b"SQ", Some(b"SN"), &name);
            m5.push(line.and_then(|l| hr.tag_value(l, b"M5")));
            ur.push(line.and_then(|l| hr.tag_value(l, b"UR")));
            sq_line.push(line);
            names.push(name);
        }
        let rg: encode::FxMap<Vec<u8>, i32> = hr.rg_names().into_iter().enumerate().map(|(i, n)| (n, i as i32)).collect();
        let refs = Refs::new(names.clone(), m5.clone(), ur);
        if let Some(r) = reference {
            if refs.set_reference(r).is_err() {
                return Err(());
            }
            let fa = r.strip_suffix(".fai").filter(|_| r.len() > 4).unwrap_or(r);
            self.ref_fn = Some(fa.to_string());
            // sanitise_SQ_lines
            for i in 0..nref {
                let l = refs.length(i as i32);
                if l != 0 && l != hr.refs[i].len {
                    hts_warn!(
                        "[W::sanitise_SQ_lines] Header @SQ length mismatch for ref {}, {} vs {}",
                        String::from_utf8_lossy(&names[i]),
                        hr.refs[i].len,
                        l as i32
                    );
                }
            }
        }
        self.nref = nref;
        let mut validated = vec![false; nref];

        // Fix M5 strings
        if self.o.no_ref == 0 && self.o.embed_ref <= 1 {
            for i in 0..nref {
                let Some(line) = sq_line[i] else { return Err(()) };
                if m5[i].is_none() {
                    let Some(seq) = refs.get(i as i32) else {
                        if self.o.embed_ref == -1 {
                            hts_warn!("[W::cram_write_SAM_hdr] No M5 tags present and could not find reference");
                            hts_warn!("[W::cram_write_SAM_hdr] Enabling embed_ref=2 option");
                            hts_warn!("[W::cram_write_SAM_hdr] NOTE: the CRAM file will be bigger than using an external reference");
                            self.o.embed_ref = 2;
                            break;
                        }
                        return Err(());
                    };
                    let d = super::md5::md5(&seq);
                    let hex: String = d.iter().map(|x| format!("{x:02x}")).collect();
                    validated[i] = true;
                    m5[i] = Some(hex.clone().into_bytes());
                    h.hrecs.as_mut().unwrap().vupdate(line, &[(b"M5", hex.as_bytes())]);
                }
                if let Some(f) = &self.ref_fn {
                    let p = full_path(f);
                    h.hrecs.as_mut().unwrap().vupdate(line, &[(b"UR", p.as_bytes())]);
                    refs.set_ur(i, p.as_bytes());
                }
            }
        }
        let ln = (0..nref).map(|i| h.hrecs.as_ref().unwrap().refs[i].len).collect();
        self.shared = Arc::new(Shared::new(&self.o, refs, rg, m5, validated, ln));
        let text = h.hrecs.as_ref().unwrap().rebuild_text();

        // the header block, gzip-compressed for CRAM 3
        let mut b = Blk::new(FILE_HEADER, 0);
        b.data.extend_from_slice(&(text.len() as i32).to_le_bytes());
        b.data.extend_from_slice(&text);
        b.uplen();
        let isz = |v: i32| encode::itf8_size(v as i64) as i32;
        let mut buf = Vec::new();
        if self.o.major >= 3 {
            let o = self.opts();
            encode::compress_block(&o, &mut b, None, -1, -1)?;
            let mut length = b.comp + 2 + 4 + isz(b.id) + isz(b.uncomp) + isz(b.comp);
            let landmarks = [0, length];
            let padded = (length as f64 * 0.5).min(10000.0) as i32;
            length += padded + 2 + 4 + isz(b.id) + 2 * isz(padded);
            container_header(&mut buf, self.o.major, length, 0, 0, 0, 0, 0, 0, 2, &landmarks, false);
            b.write_to(&mut buf);
            let mut pad = Blk::new(FILE_HEADER, 0);
            pad.data = vec![0; padded as usize];
            pad.uplen();
            pad.write_to(&mut buf);
        } else {
            // CRAM 2.x (samtools cat of 2.x inputs): no blank block, the header block itself padded by MAX(0 * 1.5,
            // 10000) - 0 bytes and not compressed; the container's length counts the block's sizes before the padding.
            let padded = 10000;
            let length = b.comp + padded + 2 + isz(b.id) + isz(b.uncomp) + isz(b.comp);
            b.data.resize(b.data.len() + padded as usize, 0);
            b.uplen();
            container_header(&mut buf, self.o.major, length, 0, 0, 0, 0, 0, 0, 1, &[0], false);
            buf.push(b.method as u8);
            buf.push(b.ctype);
            encode::itf8_put(&mut buf, b.id);
            encode::itf8_put(&mut buf, b.comp);
            encode::itf8_put(&mut buf, b.uncomp);
            buf.extend_from_slice(&b.data);
        }
        self.write(&buf)?;
        if self.sink.as_mut().unwrap().out.flush().is_err() {
            self.failed = true;
            return Err(());
        }
        Ok(())
    }

    /// Bytes written as they are, after the header (samtools cat's copied containers; nothing may be put).
    pub fn write_raw(&mut self, b: &[u8]) -> Result<(), ()> {
        self.write(b)
    }

    /// cram_put_bam_seq. Err after htslib's messages.
    pub fn put(&mut self, b: &Record) -> Result<(), ()> {
        if self.failed || self.pipe.as_ref().is_some_and(|p| p.state.failed.load(Ordering::Relaxed)) {
            self.failed = true;
            return Err(());
        }
        if b.tid < -1 || (b.tid >= 0 && b.tid as usize >= self.nref) {
            hts_err!("[E::cram_put_bam_seq] Reference id {} is outside the header range", b.tid);
            return Err(());
        }
        if self.ctr.is_none() {
            let mut c = Container::new(self.o.seqs_per_slice, self.o.slices_per_container);
            c.record_counter = self.record_counter;
            let fd = *self.shared.fd();
            c.no_ref = fd.no_ref;
            c.embed_ref = fd.embed_ref;
            self.ctr = Some(c);
        }
        let embed_ref = self.ctr.as_ref().unwrap().embed_ref;
        let need = {
            let c = self.ctr.as_ref().unwrap();
            !c.has_slice
                || c.curr_rec == c.max_rec
                || (b.tid != c.curr_ref && c.curr_ref >= -1)
                || (c.s_num_bases + c.s_aux_bytes >= self.o.bases_per_slice)
        };
        if need {
            let (slice_rec, curr_rec, curr_ref) = {
                let c = self.ctr.as_ref().unwrap();
                (c.slice_rec, c.curr_rec, if c.has_slice { c.curr_ref } else { b.tid })
            };
            let mut multi_seq = self.o.multi_seq == 1;
            {
                let c = self.ctr.as_ref().unwrap();
                if self.o.multi_seq == -1
                    && c.curr_rec + 8 < (c.max_rec + 8) / 4
                    && self.last_slice != 0
                    && self.last_slice + 8 < (c.max_rec + 8) / 4
                    && embed_ref <= 0
                {
                    multi_seq = true;
                } else if self.o.multi_seq == 1 && self.last_ri_count <= c.max_slice && self.multi_seq_user != 1 {
                    multi_seq = false;
                }
            }
            let new_container = {
                let c = self.ctr.as_ref().unwrap();
                c.curr_rec == c.max_rec
                    || self.o.multi_seq != 1
                    || !c.has_slice
                    || c.s_num_bases + c.s_aux_bytes >= self.o.bases_per_slice
            };
            if new_container {
                self.next_container(b)?;
            }
            if !multi_seq && self.o.multi_seq == 1 && self.multi_seq_user == -1 {
                self.o.multi_seq = -1;
            } else if multi_seq {
                self.o.multi_seq = 1;
                let nref = self.nref;
                let c = self.ctr.as_mut().unwrap();
                c.multi_seq = true;
                c.pos_sorted = false;
                let mut fd = self.shared.fd();
                if fd.embed_ref > 0 && c.curr_rec == 0 && c.curr_slice == 0 {
                    hts_warn!("[W::cram_put_bam_seq] Changing from embed_ref to no_ref mode");
                    c.embed_ref = 0;
                    fd.embed_ref = 0;
                    c.no_ref = 1;
                    fd.no_ref = 1;
                }
                if c.refs_used.is_none() {
                    c.refs_used = Some(vec![0; nref]);
                }
            }
            self.last_slice = curr_rec - slice_rec;
            let nref = self.nref;
            let unsorted = self.unsorted;
            let c = self.ctr.as_mut().unwrap();
            c.slice_rec = c.curr_rec;
            if b.tid >= 0 && curr_ref >= 0 && b.tid != curr_ref && embed_ref <= 0 && !unsorted && multi_seq {
                match &c.refs_used {
                    None => c.refs_used = Some(vec![0; nref]),
                    Some(u) if u[b.tid as usize] != 0 => {
                        self.unsorted = true;
                        self.o.multi_seq = 1;
                    }
                    _ => {}
                }
            }
            c.curr_ref = b.tid;
            if let Some(u) = c.refs_used.as_mut()
                && c.curr_ref >= 0
            {
                u[c.curr_ref as usize] += 1;
            }
        }
        let c = self.ctr.as_mut().unwrap();
        if b.l_qseq != 0 {
            c.s_num_bases += b.l_qseq as i64;
        } else {
            let mut qlen = 0i64;
            let off = b.cigar_off();
            for i in 0..b.n_cigar as usize {
                let cg = u32::from_le_bytes(b.data[off + 4 * i..off + 4 * i + 4].try_into().unwrap());
                if matches!(cg & 15, 0 | 1 | 4 | 7 | 8) {
                    qlen += (cg >> 4) as i64;
                }
            }
            if qlen > 100_000_000 {
                hts_err!(
                    "[E::cram_put_bam_seq] CIGAR query length {} for read \"{}\" is too long",
                    qlen,
                    String::from_utf8_lossy(b.qname())
                );
                return Err(());
            }
            c.s_num_bases += qlen;
        }
        // a spare record's buffer for the copy (bam_copy1 into the container's bams)
        if self.spare_recs.is_empty()
            && let Some(v) = self.shared.spare.lock().unwrap_or_else(|e| e.into_inner()).pop()
        {
            self.spare_recs = v;
        }
        let c = self.ctr.as_mut().unwrap();
        match self.spare_recs.pop() {
            Some(mut r) => {
                let mut data = std::mem::take(&mut r.data);
                data.clear();
                data.extend_from_slice(&b.data);
                r = Record { data, ..*b };
                c.bams.push(r);
            }
            None => c.bams.push(b.clone()),
        }
        c.curr_rec += 1;
        c.curr_c_rec += 1;
        c.s_aux_bytes += (b.data.len() - b.aux_off()) as i64;
        c.n_mapped += (b.flag & 4 == 0) as i32;
        self.record_counter += 1;
        Ok(())
    }

    /// cram_next_container
    fn next_container(&mut self, b: &Record) -> Result<(), ()> {
        let version = self.o.major << 8 | self.o.minor;
        let flush = {
            let c = self.ctr.as_mut().unwrap();
            if c.curr_ref == -2 {
                c.curr_ref = b.tid;
            }
            if c.has_slice {
                c.update_curr_slice(version);
            }
            c.curr_slice == c.max_slice || (b.tid != c.curr_ref && !c.multi_seq)
        };
        if flush {
            let c = self.ctr.take().unwrap();
            self.flush_container(c)?;
            let mut c = Container::new(self.o.seqs_per_slice, self.o.slices_per_container);
            let fd = *self.shared.fd();
            c.no_ref = fd.no_ref;
            c.embed_ref = fd.embed_ref;
            c.record_counter = self.record_counter;
            c.curr_ref = b.tid;
            self.ctr = Some(c);
        }
        self.ctr.as_mut().unwrap().new_slice(b);
        Ok(())
    }

    /// cram_flush_container_mt: the metrics reset decided at a mapped to unmapped switch; the container encoded and
    /// written here, or handed to the pipeline with threads.
    fn flush_container(&mut self, mut c: Container) -> Result<(), ()> {
        let reset = (c.n_mapped as f64) < 0.3 * c.curr_rec as f64 && self.last_mapped as f64 > 0.7 * c.max_rec as f64;
        self.last_mapped = (c.n_mapped as i64 * (c.max_rec as i64 + 1) / (c.curr_rec as i64 + 1)) as i32;
        if self.threads >= 1 {
            self.last_ri_count = self.count_refs(&c);
            if self.pipe.is_none() {
                let sink = self.sink.take().unwrap();
                self.pipe = Some(Pipe::start(self.threads, self.shared.clone(), sink));
            }
            // the reference mode here, in container order; the records on the threads
            if !self.pipe.as_ref().unwrap().state.failed.load(Ordering::Relaxed) {
                // On to the next reference (sorted input): the containers still encoding against the last one
                // finish first, so that it is freed before the next is loaded, as htslib's are.
                let tid = c.bams.first().map_or(-1, |b| b.tid);
                if !c.multi_seq && tid >= 0 && self.prep_tid >= 0 && tid != self.prep_tid {
                    self.pipe.as_ref().unwrap().wait_encoded();
                }
                if !c.multi_seq {
                    self.prep_tid = tid;
                }
                self.shared.prepare(&mut c);
            }
            if self.pipe.as_mut().unwrap().submit(c, reset).is_err() {
                self.failed = true;
                return Err(());
            }
            return Ok(());
        }
        let r = self.shared.encode_records(&mut c);
        self.last_ri_count = c.ri_count;
        let sink = self.sink.as_mut().unwrap();
        if r.is_err() {
            sink.encode_failed();
            self.failed = true;
            return Err(());
        }
        if sink.finish(c, reset).is_err() {
            self.failed = true;
            return Err(());
        }
        Ok(())
    }

    /// The references a container's records are on, no reference being one. That is the number of its RI values
    /// (fd->last_RI_count), known here before a thread has encoded it. htslib's threads set it as they encode, so there
    /// the next container may go by an older one's, and the bytes differ from run to run.
    fn count_refs(&mut self, c: &Container) -> i32 {
        self.ref_seen.resize(self.nref + 1, 0);
        self.ref_stamp += 1;
        let (mut n, mut last) = (0, -2);
        for b in &c.bams {
            if b.tid != last {
                last = b.tid;
                let seen = &mut self.ref_seen[(b.tid + 1) as usize];
                n += (*seen != self.ref_stamp) as i32;
                *seen = self.ref_stamp;
            }
        }
        n
    }

    /// cram_flush: the container being filled encoded and written now, the next record starting another (samtools
    /// cat's filtered containers).
    pub fn flush(&mut self) -> Result<(), ()> {
        if let Some(mut c) = self.ctr.take() {
            let version = self.o.major << 8 | self.o.minor;
            if c.has_slice {
                c.update_curr_slice(version);
            }
            return self.flush_container(c);
        }
        Ok(())
    }

    /// cram_close: the last container, the EOF container, the index. Err when anything failed.
    pub fn close(&mut self) -> Result<(), ()> {
        let mut ret = if self.failed { Err(()) } else { Ok(()) };
        if !self.failed
            && let Some(mut c) = self.ctr.take()
        {
            let version = self.o.major << 8 | self.o.minor;
            if c.has_slice {
                c.update_curr_slice(version);
            }
            if self.flush_container(c).is_err() {
                ret = Err(());
            }
        }
        if let Some(p) = self.pipe.take() {
            let (sink, ok) = p.finish();
            self.sink = Some(sink);
            if !ok {
                self.failed = true;
                ret = Err(());
            }
        }
        if ret.is_ok() {
            // cram_write_eof_block (v3; v2.x without the CRCs and with the record counter as ITF-8)
            const EOF3: [u8; 38] = [
                0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00,
                0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
            ];
            const EOF2: [u8; 30] = [
                0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00,
                0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
            ];
            if self.write(if self.o.major >= 3 { &EOF3[..] } else { &EOF2[..] }).is_err() {
                ret = Err(());
            }
        }
        let sink = self.sink.as_mut().unwrap();
        if sink.out.flush().is_err() {
            ret = Err(());
        }
        if let Some(g) = sink.idx.take() {
            match g.finish() {
                Ok(v) => self.index_bytes = Some(v),
                Err(_) => ret = Err(()),
            }
        }
        ret
    }

    /// The .crai bytes after close (None without --write-index).
    pub fn take_index(&mut self) -> Option<Vec<u8>> {
        self.index_bytes.take()
    }
}

/// cram_write_container for CRAM 2.x and 3.x: the container header, with its CRC32 for CRAM 3 (2.x: the record
/// counter as ITF-8, no CRC).
#[allow(clippy::too_many_arguments)]
pub(crate) fn container_header(
    o: &mut Vec<u8>,
    major: i32,
    length: i32,
    ref_seq_id: i32,
    ref_seq_start: i32,
    ref_seq_span: i32,
    num_records: i32,
    record_counter: i64,
    num_bases: i64,
    num_blocks: i32,
    landmarks: &[i32],
    multi_seq: bool,
) {
    let start = o.len();
    o.extend_from_slice(&length.to_le_bytes());
    if multi_seq {
        encode::itf8_put(o, -2);
        encode::itf8_put(o, 0);
        encode::itf8_put(o, 0);
    } else {
        encode::itf8_put(o, ref_seq_id);
        encode::itf8_put(o, ref_seq_start);
        encode::itf8_put(o, ref_seq_span);
    }
    encode::itf8_put(o, num_records);
    if major >= 3 {
        encode::ltf8_put(o, record_counter);
    } else {
        encode::itf8_put(o, record_counter as i32);
    }
    encode::ltf8_put(o, num_bases);
    encode::itf8_put(o, num_blocks);
    encode::itf8_put(o, landmarks.len() as i32);
    for &l in landmarks {
        encode::itf8_put(o, l);
    }
    if major >= 3 {
        let crc = libdeflater::crc32(&o[start..]);
        o.extend_from_slice(&crc.to_le_bytes());
    }
}

/// strerror(errno) of an I/O error.
pub fn strerror(e: &std::io::Error) -> String {
    unsafe extern "C" {
        fn strerror(errnum: i32) -> *const std::ffi::c_char;
    }
    match e.raw_os_error() {
        // SAFETY: strerror returns a NUL-terminated string, copied at once.
        Some(n) => unsafe { std::ffi::CStr::from_ptr(strerror(n)) }.to_string_lossy().into_owned(),
        None => e.to_string(),
    }
}

#[cfg(all(test, not(shuttle)))]
mod tests {
    use super::{CramOpts, CramWriter};
    use crate::bam::{Header, Record};
    use std::io::Write;
    use std::sync::{Arc, Mutex};

    #[derive(Clone)]
    struct Sink(Arc<Mutex<Vec<u8>>>);
    impl Write for Sink {
        fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(b);
            Ok(b.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    /// 6,000 reads in runs that differ in length, qualities, names and tags, so that the metrics start new trials,
    /// change methods and meet blocks no method makes smaller; on 5 references, sorted or not, the unmapped last.
    fn input(seed: u64, sorted: bool) -> (Header, Vec<Record>) {
        let mut x = seed;
        let mut rnd = |n: u64| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 33) % n
        };
        let mut sam = String::from(if sorted { "@HD\tVN:1.6\tSO:coordinate\n" } else { "@HD\tVN:1.6\tSO:unsorted\n" });
        for r in 0..5 {
            sam += &format!("@SQ\tSN:c{r}\tLN:1000000\n");
        }
        let (mut len, mut quals, mut tag) = (50, 40, 0);
        for i in 0..6000u64 {
            if i % 250 == 0 {
                (len, quals, tag) = ([20, 50, 150, 400][rnd(4) as usize], [1, 4, 40, 90][rnd(4) as usize], rnd(4));
            }
            let seq: String = (0..len).map(|_| b"ACGT"[rnd(4) as usize] as char).collect();
            let qual: String = (0..len).map(|_| (33 + rnd(quals)) as u8 as char).collect();
            let place = if i >= 5000 {
                "4\t*\t0\t0\t*".to_string()
            } else if sorted {
                format!("0\tc{}\t{}\t60\t{len}M", i / 1000, i % 1000 * 90 + 1)
            } else {
                format!("16\tc{}\t{}\t{}\t{len}M", rnd(5), rnd(900_000) + 1, rnd(61))
            };
            sam += &format!("r{}\t{place}\t*\t0\t0\t{seq}\t{qual}", if tag == 1 { rnd(1 << 40) } else { i });
            if tag >= 2 {
                sam += &format!("\tXA:Z:{}\tXB:i:{}", rnd(1 << 50), rnd(9));
            }
            sam += "\n";
        }
        let p = std::env::temp_dir().join(format!("srs-cramw-{}-{seed}-{sorted}.sam", std::process::id()));
        std::fs::write(&p, sam).unwrap();
        let mut a = crate::samin::AlnIn::open_ref(p.to_str().unwrap(), 0, None).ok().unwrap();
        let h = a.read_header().unwrap();
        let mut recs = Vec::new();
        loop {
            let mut b = Record::default();
            match a.read(&h, &mut b) {
                Ok(true) => recs.push(b),
                _ => break,
            }
        }
        let _ = std::fs::remove_file(&p);
        assert_eq!(recs.len(), 6000);
        (h, recs)
    }

    fn write(h: &Header, recs: &[Record], threads: usize, level: i32, index: bool) -> (Vec<u8>, Option<Vec<u8>>) {
        let o = CramOpts { no_ref: 1, seqs_per_slice: 40, level, ..CramOpts::default() };
        let sink = Sink(Arc::default());
        let mut w = CramWriter::new(Box::new(sink.clone()), "t.cram", o);
        w.set_threads(threads);
        if index {
            w.enable_index().unwrap();
        }
        w.write_header(h, None).unwrap();
        for r in recs {
            w.put(r).unwrap();
        }
        w.close().unwrap();
        let v = sink.0.lock().unwrap().clone();
        (v, w.take_index())
    }

    #[test]
    fn threads_do_not_change_the_bytes() {
        for (seed, sorted, level) in [(1, true, 5), (2, false, 5), (3, true, 7), (4, false, 1), (5, false, 9), (6, true, 3)] {
            let (h, recs) = input(seed, sorted);
            let want = write(&h, &recs, 0, level, sorted);
            assert!(want.0.len() > 100_000 && want.1.is_some() == sorted);
            for threads in [1, 2, 4, 7] {
                let got = write(&h, &recs, threads, level, sorted);
                assert!(got == want, "seed {seed}, {threads} threads: {} bytes against {}", got.0.len(), want.0.len());
            }
        }
    }
}

/// The CRAM writer's threads under shuttle's schedulers (`RUSTFLAGS="--cfg shuttle" cargo test shuttle_`): with 2
/// and 3 threads (containers encoded on the threads, compressed ahead of their turn) the file is the one written
/// without threads, byte for byte, under every schedule tried; a sink that fails partway makes put or close fail,
/// and every thread ends.
#[cfg(all(test, shuttle))]
mod shuttle_tests {
    use super::{CramOpts, CramWriter};
    use crate::bam::{Header, Record};
    use std::io::{self, Write};
    use std::sync::{Arc, Mutex};

    #[derive(Clone)]
    struct Sink(Arc<Mutex<Vec<u8>>>, usize);
    impl Write for Sink {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            let mut v = self.0.lock().unwrap();
            if v.len() + b.len() > self.1 {
                return Err(io::Error::other("disk full"));
            }
            v.extend_from_slice(b);
            Ok(b.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    /// 400 records of a small coordinate-sorted SAM (the header and records read once, outside shuttle). Each test
    /// has its own file: the tests of one process run in parallel and share its pid.
    fn input(name: &str) -> (Header, Vec<Record>) {
        let p = std::env::temp_dir().join(format!("srs-shuttle-{}-{name}.sam", std::process::id()));
        let mut t = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100000\n");
        let bases = b"ACGT";
        for i in 0..400u32 {
            let seq: String = (0..30).map(|k| bases[((i * 7 + k * 13) % 4) as usize] as char).collect();
            t += &format!("r{i}\t{}\tc1\t{}\t60\t30M\t*\t0\t0\t{seq}\t{}\tNM:i:{}\n", if i % 5 == 0 { 16 } else { 0 }, i * 3 + 1, "I".repeat(30), i % 3);
        }
        std::fs::write(&p, t).unwrap();
        let path = p.to_str().unwrap();
        let mut a = crate::samin::AlnIn::open_ref(path, 0, None).ok().unwrap();
        let h = a.read_header().unwrap();
        let mut recs = Vec::new();
        loop {
            let mut b = Record::default();
            match a.read(&h, &mut b) {
                Ok(true) => recs.push(b),
                _ => break,
            }
        }
        let _ = std::fs::remove_file(&p);
        assert_eq!(recs.len(), 400);
        (h, recs)
    }

    fn write(h: &Header, recs: &[Record], threads: usize, fail_after: usize) -> (Vec<u8>, bool) {
        let o = CramOpts { no_ref: 1, seqs_per_slice: 60, ..CramOpts::default() };
        let sink = Sink(Arc::default(), fail_after);
        let mut w = CramWriter::new(Box::new(sink.clone()), "t.cram", o);
        w.set_threads(threads);
        let mut ok = w.write_header(h, None).is_ok();
        for r in recs {
            ok &= w.put(r).is_ok();
            if !ok {
                break;
            }
        }
        ok &= w.close().is_ok();
        let v = sink.0.lock().unwrap().clone();
        (v, ok)
    }

    #[test]
    fn shuttle_cram_writer_bytes_as_without_threads() {
        let (h, recs) = input("cram-bytes");
        let (h, recs) = (Arc::new(h), Arc::new(recs));
        for threads in [2, 3] {
            let (h, recs) = (h.clone(), recs.clone());
            shuttle::check_pct(
                move || {
                    // the CRAM written without threads (no thread is started, so it is the same in every run)
                    let (want, ok) = write(&h, &recs, 0, usize::MAX);
                    assert!(ok && want.len() > 1000);
                    let (got, ok) = write(&h, &recs, threads, usize::MAX);
                    assert!(ok);
                    assert!(got == want, "threads {threads}: {} bytes against {}", got.len(), want.len());
                },
                60,
                3,
            );
        }
    }

    #[test]
    fn shuttle_cram_writer_sink_fails() {
        let (h, recs) = input("cram-sink");
        let (h, recs) = (Arc::new(h), Arc::new(recs));
        for part in [3usize, 1] {
            for threads in [1, 3] {
                let (h, recs) = (h.clone(), recs.clone());
                shuttle::check_pct(
                    move || {
                        let (full, _) = write(&h, &recs, 0, usize::MAX);
                        // a third of the file, or all but the last 40 bytes (the EOF container)
                        let cut = if part == 3 { full.len() / 3 } else { full.len() - 40 };
                        let (_, ok) = write(&h, &recs, threads, cut);
                        assert!(!ok, "a failed write was not reported (threads {threads}, cut at {cut})");
                    },
                    60,
                    3,
                );
            }
        }
    }

    /// Every record of a CRAM (and how the reading ended) read with `threads` decoding threads.
    fn read_cram(path: &str, threads: usize) -> (Vec<(i32, i64, u16, Vec<u8>)>, bool) {
        let mut a = crate::samin::AlnIn::open_ref(path, 0, None).ok().unwrap();
        if threads > 0 {
            a.set_cram_threads(threads, crate::cram::qsize_nthreads(threads));
        }
        let h = a.read_header().unwrap();
        let mut v = Vec::new();
        loop {
            let mut b = Record::default();
            match a.read(&h, &mut b) {
                Ok(true) => v.push((b.tid, b.pos, b.flag, b.data.clone())),
                Ok(false) => return (v, true),
                Err(_) => return (v, false),
            }
        }
    }

    /// The CRAM reader decoding on threads: the records read without threads, in order; a file cut inside a slice
    /// the records before the cut and then an error, as without threads (`cram::Ooc`; htslib 1.25's threaded reader
    /// drops the slices read ahead of the cut, htslib#2252).
    #[test]
    fn shuttle_cram_reader_threads() {
        let (h, recs) = input("cram-reader");
        let (h, recs) = (Arc::new(h), Arc::new(recs));
        let dir = std::env::temp_dir();
        let (whole, cut) = (
            dir.join(format!("srs-shuttle-{}-r.cram", std::process::id())),
            dir.join(format!("srs-shuttle-{}-rcut.cram", std::process::id())),
        );
        let _tmp = (crate::conc::TmpPath(whole.clone()), crate::conc::TmpPath(cut.clone()));
        let (whole, cut) = (whole.to_str().unwrap().to_string(), cut.to_str().unwrap().to_string());
        for threads in [1, 3] {
            let (h, recs, whole, cut) = (h.clone(), recs.clone(), whole.clone(), cut.clone());
            shuttle::check_pct(
                move || {
                    let (z, ok) = write(&h, &recs, 0, usize::MAX);
                    assert!(ok);
                    std::fs::write(&whole, &z).unwrap();
                    std::fs::write(&cut, &z[..z.len() * 2 / 3]).unwrap();
                    let want = read_cram(&whole, 0);
                    assert!(want.1 && want.0.len() == recs.len());
                    assert!(read_cram(&whole, threads) == want, "threads {threads}: records differ");
                    let (want_cut, ended_clean) = read_cram(&cut, 0);
                    let (got_cut, t_clean) = read_cram(&cut, threads);
                    assert!(!ended_clean, "cut CRAM read cleanly without threads");
                    assert!(!t_clean, "cut CRAM read cleanly with {threads} threads");
                    assert!(!want_cut.is_empty() && want_cut.len() < recs.len());
                    assert!(
                        got_cut == want_cut,
                        "cut CRAM: {threads} threads gave {} records before the error, {} without threads",
                        got_cut.len(),
                        want_cut.len()
                    );
                },
                60,
                3,
            );
        }
    }
}
