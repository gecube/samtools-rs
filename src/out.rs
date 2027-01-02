//! Output sinks: SAM text (buffered) or BAM through BGZF, each block deflated with libdeflate at htslib's level and
//! framed as noodles-bgzf frames it: on the calling thread, or with threads on a worker pool (`Deflater`, which
//! several files can share as htslib's files share a thread pool).

use std::fs::File;
use std::collections::VecDeque;
use std::io::{self, Write};
use crate::conc::sync::{Arc, Mutex, MutexGuard};

use crate::tpool::Pool;

/// htslib's BGZF_BLOCK_SIZE: the most uncompressed data one block it writes holds (0xff00, not 64 KiB).
const BLOCK: usize = 0xff00;

/// The libdeflate level htslib's bgzf_compress uses for a zlib-style level: the default (-1, and anything above 9)
/// is 6; 1-9 map to {1, 2, 3, 5, 6, 7, 8, 10, 12}, so the default is libdeflate's 7; 0 is stored blocks.
fn htslib_level(level: Option<u8>) -> u8 {
    const MAP: [u8; 10] = [0, 1, 2, 3, 5, 6, 7, 8, 10, 12];
    match level {
        Some(l) if l <= 9 => MAP[l as usize],
        _ => MAP[6],
    }
}

/// The BGZF end-of-file block.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

thread_local! {
    /// A compressor per thread and libdeflate level.
    static COMPRESSOR: std::cell::RefCell<Option<(i32, libdeflater::Compressor)>> = const { std::cell::RefCell::new(None) };
}

/// One BGZF block of `src` into `dst` (kept at its length between uses, so it is not zeroed again): the header with
/// BSIZE, raw deflate at libdeflate level `lvl`, CRC32 and ISIZE, framed as noodles-bgzf frames it. Returns the
/// block's length.
fn deflate_block(lvl: i32, src: &[u8], dst: &mut Vec<u8>) -> io::Result<usize> {
    COMPRESSOR.with(|c| {
        let mut c = c.borrow_mut();
        if c.as_ref().is_none_or(|(l, _)| *l != lvl) {
            let level = libdeflater::CompressionLvl::new(lvl).map_err(|_| io::Error::from(io::ErrorKind::InvalidInput))?;
            *c = Some((lvl, libdeflater::Compressor::new(level)));
        }
        let comp = &mut c.as_mut().unwrap().1;
        let bound = comp.deflate_compress_bound(src.len());
        if dst.len() < 18 + bound + 8 {
            dst.resize(18 + bound + 8, 0);
        }
        let n = comp.deflate_compress(src, &mut dst[18..18 + bound]).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        let total = 18 + n + 8;
        let bsize = u16::try_from(total - 1).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        dst[..16].copy_from_slice(&BGZF_EOF[..16]);
        dst[16..18].copy_from_slice(&bsize.to_le_bytes());
        dst[18 + n..18 + n + 4].copy_from_slice(&libdeflater::crc32(src).to_le_bytes());
        dst[18 + n + 4..total].copy_from_slice(&(src.len() as u32).to_le_bytes());
        Ok(total)
    })
}

/// `data` as htslib writes it with bgzf_write and then bgzf_flush on a BGZF file opened "w" (bam_hdr_write and the
/// rest of an input's block in bam_cat and bam_reheader): blocks of at most BGZF_BLOCK_SIZE at the default level, the
/// last one short, no EOF block; nothing for no data.
pub fn bgzf_blocks(data: &[u8]) -> io::Result<Vec<u8>> {
    let lvl = i32::from(htslib_level(None));
    let (mut out, mut block) = (Vec::new(), Vec::new());
    for chunk in data.chunks(BLOCK) {
        let n = deflate_block(lvl, chunk, &mut block)?;
        out.extend_from_slice(&block[..n]);
    }
    Ok(out)
}

/// (sink, data to compress, a buffer for the block)
type DJob = (usize, Vec<u8>, Vec<u8>);
/// (sink, the data buffer back, the block, its length)
type DRes = (usize, Vec<u8>, Vec<u8>, io::Result<usize>);

/// What the writer thread of a Deflater is given, in order.
enum WMsg {
    /// A new file (its index is the count of files added before it).
    Add(Box<dyn Write + Send>),
    /// A compressed block of a file: the buffer and its length; the buffer goes back for reuse.
    Block(usize, Vec<u8>, usize),
    /// The end of a file: its EOF block, a flush, and the file closed; the result goes back.
    Finish(usize),
}

/// BGZF blocks compressed on a pool of threads and written in order to their files, as htslib's BGZF writers on a
/// thread pool (bgzf_mt / bgzf_thread_pool) do; the files sharing one pool get their blocks in the order they gave
/// them. As htslib's bgzf_mt_writer, a thread of its own writes the compressed blocks to the files; a write error is
/// reported by a later call for that file.
pub struct Deflater {
    pool: Pool<DJob, DRes>,
    /// The number of files added.
    nsinks: usize,
    /// A write error of each sink, reported on its next call (set here or by the writer thread).
    errs: Arc<Mutex<Vec<Option<io::Error>>>>,
    inflight: usize,
    max_inflight: usize,
    spare: Vec<Vec<u8>>,
    blocks: Vec<Vec<u8>>,
    tx: Option<crate::conc::sync::mpsc::SyncSender<WMsg>>,
    /// Block buffers back from the writer thread.
    back: crate::conc::sync::mpsc::Receiver<Vec<u8>>,
    /// Results of Finish.
    done: crate::conc::sync::mpsc::Receiver<io::Result<()>>,
    writer: Option<crate::conc::thread::JoinHandle<()>>,
    /// Each sink's compressed block lengths in order, kept for an on-the-fly index (None: not tracked).
    clens: Vec<Option<VecDeque<u32>>>,
}

pub type SharedDeflater = Arc<Mutex<Deflater>>;

fn lock_errs(e: &Mutex<Vec<Option<io::Error>>>) -> MutexGuard<'_, Vec<Option<io::Error>>> {
    e.lock().unwrap_or_else(|e| e.into_inner())
}

impl Deflater {
    /// A pool of `threads` compressing at a zlib-style `level` as htslib maps it (htslib_level).
    pub fn shared(threads: usize, level: Option<u8>) -> SharedDeflater {
        let lvl = htslib_level(level) as i32;
        let pool = Pool::new(threads, move |(sink, src, mut dst): DJob| {
            let r = deflate_block(lvl, &src, &mut dst);
            (sink, src, dst, r)
        });
        let max_inflight = 4 * threads.max(1);
        let errs: Arc<Mutex<Vec<Option<io::Error>>>> = Arc::default();
        let (tx, rx) = crate::conc::sync::mpsc::sync_channel::<WMsg>(2 * max_inflight);
        let (btx, back) = crate::conc::sync::mpsc::channel();
        let (dtx, done) = crate::conc::sync::mpsc::channel();
        let werrs = errs.clone();
        let writer = crate::conc::thread::spawn(move || {
            let mut sinks: Vec<Option<Box<dyn Write + Send>>> = Vec::new();
            let mut failed: Vec<bool> = Vec::new();
            for m in rx {
                match m {
                    WMsg::Add(w) => {
                        sinks.push(Some(w));
                        failed.push(false);
                    }
                    WMsg::Block(sink, blk, n) => {
                        if !failed[sink]
                            && let Some(w) = sinks[sink].as_mut()
                            && let Err(e) = w.write_all(&blk[..n])
                        {
                            failed[sink] = true;
                            lock_errs(&werrs)[sink] = Some(e);
                        }
                        let _ = btx.send(blk);
                    }
                    WMsg::Finish(sink) => {
                        let r = match sinks[sink].take() {
                            Some(mut w) if !failed[sink] => w.write_all(&BGZF_EOF).and_then(|_| w.flush()),
                            _ => Ok(()),
                        };
                        let _ = dtx.send(r);
                    }
                }
            }
        });
        Arc::new(Mutex::new(Deflater {
            pool,
            nsinks: 0,
            errs,
            inflight: 0,
            max_inflight,
            spare: Vec::new(),
            blocks: Vec::new(),
            tx: Some(tx),
            back,
            done,
            writer: Some(writer),
            clens: Vec::new(),
        }))
    }

    fn send(&mut self, m: WMsg) {
        if let Some(tx) = &self.tx {
            let _ = tx.send(m);
        }
    }

    fn add_sink(&mut self, w: Box<dyn Write + Send>) -> usize {
        lock_errs(&self.errs).push(None);
        self.clens.push(None);
        self.send(WMsg::Add(w));
        self.nsinks += 1;
        self.nsinks - 1
    }

    /// A data buffer for a new block.
    fn spare(&mut self) -> Vec<u8> {
        self.spare.pop().unwrap_or_else(|| Vec::with_capacity(BLOCK))
    }

    /// Hands the oldest block in flight to the writer thread.
    fn write_one(&mut self) {
        let Some((sink, mut src, blk, r)) = self.pool.next_result_wait() else { return };
        self.inflight -= 1;
        match r {
            Ok(n) => {
                if let Some(c) = self.clens[sink].as_mut() {
                    c.push_back(n as u32);
                }
                self.send(WMsg::Block(sink, blk, n))
            }
            Err(e) => {
                let mut errs = lock_errs(&self.errs);
                if errs[sink].is_none() {
                    errs[sink] = Some(e);
                }
                drop(errs);
                self.blocks.push(blk);
            }
        }
        src.clear();
        self.spare.push(src);
    }

    fn take_err(&mut self, sink: usize) -> io::Result<()> {
        match lock_errs(&self.errs)[sink].take() {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }

    /// Queues `data` as the next block of `sink`.
    fn submit(&mut self, sink: usize, data: Vec<u8>) -> io::Result<()> {
        self.blocks.extend(self.back.try_iter());
        let blk = self.blocks.pop().unwrap_or_default();
        self.pool.dispatch((sink, data, blk));
        self.inflight += 1;
        while self.inflight > self.max_inflight {
            self.write_one();
        }
        self.take_err(sink)
    }

    /// Writes every block in flight, then the EOF block of `sink`, and flushes it.
    fn finish_sink(&mut self, sink: usize) -> io::Result<()> {
        while self.inflight > 0 {
            self.write_one();
        }
        self.send(WMsg::Finish(sink));
        let r = if self.tx.is_some() { self.done.recv().unwrap_or(Ok(())) } else { Ok(()) };
        self.take_err(sink)?;
        r
    }
}

impl Drop for Deflater {
    /// The blocks in flight are written; files not finished are closed (flushed) without their EOF block.
    fn drop(&mut self) {
        while self.inflight > 0 {
            self.write_one();
        }
        self.tx = None;
        if let Some(t) = self.writer.take() {
            let _ = t.join();
        }
    }
}

fn lock(d: &SharedDeflater) -> MutexGuard<'_, Deflater> {
    d.lock().unwrap_or_else(|e| e.into_inner())
}

enum Inner {
    /// The file, the libdeflate level, a buffer for the block; None once finished.
    St(Option<Box<dyn Write + Send>>, i32, Vec<u8>),
    /// A file of a Deflater; finished (EOF written) or not.
    Mt(SharedDeflater, usize, bool),
}

/// BGZF output cut into blocks as htslib cuts them: at most BLOCK bytes each, a block ended after the header, and a
/// unit (a BAM record, a line of BGZF VCF) started in a new block when it does not fit in the current one
/// (bgzf_flush_try); with the same libdeflate and level, the bytes are htslib's.
pub struct BgzfOut {
    inner: Inner,
    stage: Vec<u8>,
    log: Option<BlockLog>,
    otf: Option<Box<OtfIndex>>,
}

/// A BAI built as the BAM is written (htslib's on-the-fly index, bgzf_idx_push): each record's end as an uncompressed
/// position, made a virtual offset once its block is written, with the offsets a reader of the file would tell (a
/// record ending its block gets the next block's start), so the index is the one built from the file afterwards.
struct OtfIndex {
    path: String,
    n_ref: usize,
    idx: Option<crate::index::IdxBuilder>,
    /// Records given (tid, beg, end, mapped), not yet written into a block.
    meta: VecDeque<(i32, i64, i64, bool)>,
    /// Records (and first the header's end, tid i32::MIN) at their end position, waiting for their block.
    pending: VecDeque<(i32, i64, i64, bool, u64)>,
    ubase: u64,
    cpos: u64,
    last_off: u64,
    failed: bool,
}

impl OtfIndex {
    fn block(&mut self, ulen: u32, clen: u32) {
        let uend = self.ubase + ulen as u64;
        while let Some(&(tid, beg, end, mapped, u)) = self.pending.front() {
            if u > uend {
                break;
            }
            self.pending.pop_front();
            let off = if u == uend { (self.cpos + clen as u64) << 16 } else { self.cpos << 16 | (u - self.ubase) };
            if tid == i32::MIN {
                self.idx = Some(crate::index::IdxBuilder::new(self.n_ref, off));
            } else if let Some(i) = self.idx.as_mut().filter(|_| !self.failed) {
                self.failed = i.push(tid, beg, end, off, mapped).is_err();
            } else {
                self.failed = true;
            }
            self.last_off = off;
        }
        self.ubase = uend;
        self.cpos += clen as u64;
    }
}

/// The blocks given and written, for an on-the-fly index: each block's uncompressed length as it is emitted and its
/// compressed length once it is written, so an uncompressed position becomes a virtual offset.
struct BlockLog {
    ulens: VecDeque<u32>,
    clens: VecDeque<u32>,
    uemitted: u64,
}

impl BgzfOut {
    pub fn new(inner: Box<dyn Write + Send>, level: Option<u8>, threads: usize) -> Self {
        if threads == 0 {
            let inner = Inner::St(Some(inner), htslib_level(level) as i32, Vec::new());
            return BgzfOut { inner, stage: Vec::with_capacity(BLOCK), log: None, otf: None };
        }
        Self::on(&Deflater::shared(threads, level), inner)
    }

    /// A file whose blocks are compressed by `d`'s threads (at its level).
    pub fn on(d: &SharedDeflater, inner: Box<dyn Write + Send>) -> Self {
        let sink = lock(d).add_sink(inner);
        BgzfOut { inner: Inner::Mt(d.clone(), sink, false), stage: Vec::with_capacity(BLOCK), log: None, otf: None }
    }

    /// The staged data as one block (never larger than BLOCK).
    fn emit(&mut self) -> io::Result<()> {
        if self.stage.is_empty() {
            return Ok(());
        }
        if let Some(l) = self.log.as_mut() {
            l.ulens.push_back(self.stage.len() as u32);
            l.uemitted += self.stage.len() as u64;
        }
        match &mut self.inner {
            Inner::St(w, lvl, blk) => {
                let n = deflate_block(*lvl, &self.stage, blk)?;
                if let Some(w) = w {
                    w.write_all(&blk[..n])?;
                }
                if let Some(l) = self.log.as_mut() {
                    l.clens.push_back(n as u32);
                }
                self.stage.clear();
            }
            Inner::Mt(d, sink, _) => {
                let mut d = lock(d);
                let next = d.spare();
                let data = std::mem::replace(&mut self.stage, next);
                d.submit(*sink, data)?;
            }
        }
        Ok(())
    }

    /// bgzf_write: fills the current block and starts the next where it is full, splitting the data there.
    pub fn write_all(&mut self, mut b: &[u8]) -> io::Result<()> {
        while !b.is_empty() {
            let n = (BLOCK - self.stage.len()).min(b.len());
            self.stage.extend_from_slice(&b[..n]);
            b = &b[n..];
            if self.stage.len() == BLOCK {
                self.emit()?;
            }
        }
        Ok(())
    }

    /// bgzf_flush_try then bgzf_write: a unit that does not fit in the current block starts a new one.
    pub fn write_unit(&mut self, b: &[u8]) -> io::Result<()> {
        if !self.stage.is_empty() && self.stage.len() + b.len() > BLOCK {
            self.emit()?;
        }
        self.write_all(b)
    }

    /// A run of BAM records, each with its block_size prefix, written one by one as bam_write1 does.
    pub fn write_bam_records(&mut self, mut b: &[u8]) -> io::Result<()> {
        while b.len() >= 4 {
            let n = (4 + u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize).min(b.len());
            self.write_unit(&b[..n])?;
            b = &b[n..];
            if self.otf.is_some() {
                let u = self.upos();
                let o = self.otf.as_mut().unwrap();
                match o.meta.pop_front() {
                    Some((tid, beg, end, mapped)) => o.pending.push_back((tid, beg, end, mapped, u)),
                    None => o.failed = true,
                }
            }
        }
        self.write_all(b)?;
        if self.otf.is_some() {
            self.feed_otf();
        }
        Ok(())
    }

    /// Builds a BAI at `path` as the records are written (see OtfIndex); call before the header is written, give
    /// each record with `otf_record` before writing it, and end with `finish_index`.
    pub fn index_on_the_fly(&mut self, path: &str, n_ref: usize) {
        self.track_blocks();
        self.otf = Some(Box::new(OtfIndex {
            path: path.to_string(),
            n_ref,
            idx: None,
            meta: VecDeque::new(),
            pending: VecDeque::new(),
            ubase: 0,
            cpos: 0,
            last_off: 0,
            failed: false,
        }));
    }

    /// The header is written (and its block ended): the index's first offset.
    pub fn otf_header_end(&mut self) {
        let u = self.upos();
        if let Some(o) = self.otf.as_mut() {
            o.pending.push_back((i32::MIN, 0, 0, false, u));
        }
    }

    #[inline]
    pub fn otf_on(&self) -> bool {
        self.otf.is_some()
    }

    #[inline]
    pub fn otf_record(&mut self, tid: i32, beg: i64, end: i64, mapped: bool) {
        if let Some(o) = self.otf.as_mut() {
            o.meta.push_back((tid, beg, end, mapped));
        }
    }

    fn feed_otf(&mut self) {
        let Some(mut o) = self.otf.take() else { return };
        self.written_blocks(&mut |u, c| o.block(u, c));
        self.otf = Some(o);
    }

    /// finish, then the on-the-fly index saved: Ok(true) when it was built and written, Ok(false) when it could not
    /// be (a record htslib would not index, or no index asked for), for the caller to build it from the file.
    pub fn finish_index(mut self) -> io::Result<bool> {
        self.finish_inner()?;
        self.feed_otf();
        let Some(mut o) = self.otf.take() else { return Ok(false) };
        if o.failed || !o.meta.is_empty() || !o.pending.is_empty() {
            return Ok(false);
        }
        let Some(mut i) = o.idx.take() else { return Ok(false) };
        i.finish(o.last_off);
        Ok(std::fs::write(&o.path, i.bai_bytes()).is_ok())
    }

    /// bgzf_raw_write: bytes (whole BGZF blocks) written as they are after what is staged; single-threaded only.
    pub fn write_raw(&mut self, b: &[u8]) -> io::Result<()> {
        self.emit()?;
        match &mut self.inner {
            Inner::St(Some(w), ..) => w.write_all(b),
            _ => Err(io::Error::from(io::ErrorKind::Unsupported)),
        }
    }

    /// Ends the current block (bgzf_flush after the header).
    pub fn flush_block(&mut self) -> io::Result<()> {
        self.emit()
    }

    /// Waits until the threads have compressed, and the writer has been given, every block so far.
    pub fn wait_blocks(&mut self) -> io::Result<()> {
        let Inner::Mt(d, sink, _) = &self.inner else { return Ok(()) };
        let mut d = lock(d);
        while d.inflight > 0 {
            d.write_one();
        }
        d.take_err(*sink)
    }

    /// Keeps each block's lengths from here on (`written_blocks`), for an on-the-fly index.
    pub fn track_blocks(&mut self) {
        if let Inner::Mt(d, sink, _) = &self.inner {
            lock(d).clens[*sink] = Some(VecDeque::new());
        }
        self.log = Some(BlockLog { ulens: VecDeque::new(), clens: VecDeque::new(), uemitted: 0 });
    }

    /// The uncompressed position of the next byte written (since `track_blocks`).
    pub fn upos(&self) -> u64 {
        self.log.as_ref().map_or(0, |l| l.uemitted + self.stage.len() as u64)
    }

    /// Hands each block written since the last call, in order, as (uncompressed, compressed) lengths.
    pub fn written_blocks(&mut self, f: &mut dyn FnMut(u32, u32)) {
        let Some(l) = self.log.as_mut() else { return };
        if let Inner::Mt(d, sink, _) = &self.inner
            && let Some(c) = lock(d).clens[*sink].as_mut()
        {
            l.clens.extend(c.drain(..));
        }
        while !l.clens.is_empty() {
            let (Some(u), Some(c)) = (l.ulens.pop_front(), l.clens.pop_front()) else { break };
            f(u, c);
        }
    }

    pub fn finish(mut self) -> io::Result<()> {
        self.finish_inner()
    }

    fn finish_inner(&mut self) -> io::Result<()> {
        self.emit()?;
        match &mut self.inner {
            Inner::St(w, ..) => match w.take() {
                Some(mut w) => w.write_all(&BGZF_EOF).and_then(|_| w.flush()),
                None => Ok(()),
            },
            Inner::Mt(d, sink, done) => {
                *done = true;
                lock(d).finish_sink(*sink)
            }
        }
    }
}

impl Drop for BgzfOut {
    /// As noodles' writers on drop: the blocks given so far and the EOF block (what is still staged is lost).
    fn drop(&mut self) {
        match &mut self.inner {
            Inner::St(w, ..) => {
                if let Some(mut w) = w.take() {
                    let _ = w.write_all(&BGZF_EOF).and_then(|_| w.flush());
                }
            }
            Inner::Mt(d, sink, done) => {
                if !*done {
                    let _ = lock(d).finish_sink(*sink);
                }
            }
        }
    }
}

/// File descriptor 1 without Rust's line buffering; never closed.
pub struct RawStdout(std::mem::ManuallyDrop<File>);

impl RawStdout {
    pub fn new() -> Self {
        use std::os::fd::FromRawFd;
        // SAFETY: fd 1 stays open for the life of the process; ManuallyDrop never closes it.
        RawStdout(std::mem::ManuallyDrop::new(unsafe { File::from_raw_fd(1) }))
    }
}

impl Write for RawStdout {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        (&*self.0).write(b)
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Output file or stdout, buffered so that BGZF frames (header, data, trailer) do not each cost a
/// write call. Buffers are flushed when the writer is dropped or flushed.
pub fn open_out(path: Option<&str>) -> io::Result<Box<dyn Write + Send>> {
    const CAP: usize = 1 << 18;
    match path {
        None | Some("-") => Ok(Box::new(io::BufWriter::with_capacity(CAP, RawStdout::new()))),
        Some(p) => Ok(Box::new(io::BufWriter::with_capacity(CAP, File::create(p)?))),
    }
}

/// Text sink with a large buffer, written through on demand.
pub struct TextOut {
    pub buf: Vec<u8>,
    w: Box<dyn Write + Send>,
    pub failed: bool,
}

const FLUSH_AT: usize = 1 << 20;

impl TextOut {
    pub fn new(w: Box<dyn Write + Send>) -> Self {
        TextOut { buf: Vec::with_capacity(FLUSH_AT + (1 << 16)), w, failed: false }
    }

    #[inline]
    pub fn maybe_flush(&mut self) -> io::Result<()> {
        if self.buf.len() >= FLUSH_AT { self.flush() } else { Ok(()) }
    }

    /// The writer, after flushing the buffer.
    pub fn into_inner(mut self) -> Box<dyn Write + Send> {
        let _ = self.flush();
        self.w
    }

    pub fn flush(&mut self) -> io::Result<()> {
        if !self.buf.is_empty() {
            let r = self.w.write_all(&self.buf);
            self.buf.clear();
            if r.is_err() {
                self.failed = true;
                return r;
            }
        }
        self.w.flush()
    }
}

/// The threaded BGZF writer under shuttle's schedulers (`RUSTFLAGS="--cfg shuttle" cargo test shuttle_`): two
/// files on one Deflater get their blocks in their own order, whole, with the EOF block; a file whose writes fail
/// reports it by its finish at the latest, and the other file is not touched; dropping unfinished files ends the
/// writer thread and the pool.
#[cfg(all(test, shuttle))]
mod shuttle_tests {
    use super::{BgzfOut, Deflater, BGZF_EOF};
    use std::io::{self, Write};
    use std::sync::{Arc, Mutex};

    /// A sink that keeps what it is given, and fails every write once `fail_after` bytes are in.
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

    /// The data of a BGZF stream, and whether it ends in the EOF block.
    fn inflate_all(z: &[u8]) -> (Vec<u8>, bool) {
        let (mut out, mut at, mut eof) = (Vec::new(), 0, false);
        let mut d = libdeflater::Decompressor::new();
        while at + 18 <= z.len() {
            let bsize = u16::from_le_bytes([z[at + 16], z[at + 17]]) as usize + 1;
            let isize = u32::from_le_bytes(z[at + bsize - 4..at + bsize].try_into().unwrap()) as usize;
            let mut u = vec![0u8; isize];
            d.deflate_decompress(&z[at + 18..at + bsize - 8], &mut u).unwrap();
            eof = z[at..at + bsize] == BGZF_EOF;
            out.extend(u);
            at += bsize;
        }
        (out, eof)
    }

    /// Unit i of file f: 33,000 bytes, so each unit starts a block of its own.
    fn unit(f: u8, i: u8) -> Vec<u8> {
        (0..33_000u32).map(|k| f.wrapping_mul(31).wrapping_add(i).wrapping_add((k % 251) as u8)).collect()
    }

    fn two_files(fail_b_after: usize) {
        let d = Deflater::shared(2, Some(1));
        let (a, b) = (Sink(Arc::default(), usize::MAX), Sink(Arc::default(), fail_b_after));
        let mut fa = BgzfOut::on(&d, Box::new(a.clone()));
        let mut fb = BgzfOut::on(&d, Box::new(b.clone()));
        drop(d);
        let mut b_err = false;
        for i in 0..3 {
            fa.write_unit(&unit(1, i)).unwrap();
            b_err |= fb.write_unit(&unit(2, i)).is_err();
        }
        fa.finish().unwrap();
        b_err |= fb.finish().is_err();
        let want_a: Vec<u8> = (0..3).flat_map(|i| unit(1, i)).collect();
        assert_eq!(inflate_all(&a.0.lock().unwrap()), (want_a, true));
        if fail_b_after == usize::MAX {
            let want_b: Vec<u8> = (0..3).flat_map(|i| unit(2, i)).collect();
            assert!(!b_err);
            assert_eq!(inflate_all(&b.0.lock().unwrap()), (want_b, true));
        } else {
            assert!(b_err, "a failed write was not reported");
        }
    }

    #[test]
    fn shuttle_deflater_two_files() {
        shuttle::check_pct(|| two_files(usize::MAX), 200, 3);
    }

    #[test]
    fn shuttle_deflater_write_error() {
        shuttle::check_pct(|| two_files(100), 200, 3);
    }

    #[test]
    fn shuttle_deflater_drop_unfinished() {
        shuttle::check_pct(
            || {
                let d = Deflater::shared(3, Some(1));
                let a = Sink(Arc::default(), usize::MAX);
                let mut fa = BgzfOut::on(&d, Box::new(a.clone()));
                drop(d);
                for i in 0..2 {
                    fa.write_unit(&unit(3, i)).unwrap();
                }
                drop(fa);
                // dropped: the blocks given so far and the EOF block (what was staged is lost)
                let (data, eof) = inflate_all(&a.0.lock().unwrap());
                assert!(eof);
                assert_eq!(data, unit(3, 0));
            },
            200,
            3,
        );
    }
}
