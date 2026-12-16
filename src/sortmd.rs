//! `samtools sort-markdup <sort args> -- <markdup args>` (port-only): `samtools sort ... -o - | samtools markdup ...
//! - out.bam` in one process. sort runs on the calling thread exactly as `samtools sort` (same order, same temporary
//! files) and hands its records to markdup (on a second thread) in memory instead of through BAM bytes; markdup then
//! runs as it does on a stream. The header goes over as a reader would get it from sort's BAM header. Each part has
//! its own command line (@PG CL, the stats' COMMAND): argv[0] followed by "sort" or "markdup" and that part's
//! arguments, as the two commands of the pipe would have. A BAM output's index is built as the blocks are written
//! (htslib's on-the-fly index: an offset that ends a block is the next block's start, hts_idx_amend_last) instead of
//! by reading the file again. The exit status is sort's when it fails, else markdup's.

use std::collections::VecDeque;
use std::io::Write;
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

use crate::bam::{BAM_FUNMAP, Header, ReadErr, Record};
use crate::index::{IdxBuilder, PushErr};
use crate::markdup::MdIn;
use crate::out::{BgzfOut, open_out};
use crate::sort::RecSink;

const BATCH: usize = 4096;

enum Msg {
    Header(Header),
    Batch(Vec<Record>),
    Part(Box<Part>),
}

/// sort's side: the sorted records, in batches. When markdup has stopped (its error is the pipe's), sends are
/// dropped silently: the pipe's sort would end on SIGPIPE without a message of its own.
struct ToMarkdup {
    tx: SyncSender<Msg>,
    batch: Vec<Record>,
}

impl ToMarkdup {
    fn send(&self, m: Msg) -> Result<(), ()> {
        let _ = self.tx.send(m);
        Ok(())
    }
}

impl RecSink for ToMarkdup {
    fn header(&mut self, h: &Header) -> Result<(), ()> {
        self.send(Msg::Header(h.reparsed()))
    }

    #[inline]
    fn write(&mut self, b: &Record) -> Result<(), ()> {
        self.batch.push(b.clone());
        if self.batch.len() >= BATCH {
            let full = std::mem::replace(&mut self.batch, Vec::with_capacity(BATCH));
            self.send(Msg::Batch(full))?;
        }
        Ok(())
    }

    fn partition(&self) -> bool {
        // SAMTOOLS_RS_SORTMD=1: sort's own chunks and merge, records streamed to markdup (no parallel markdup)
        std::env::var_os("SAMTOOLS_RS_SORTMD").is_none_or(|v| v != "1")
    }

    fn part(&mut self, p: Box<Part>) -> Result<(), ()> {
        self.send(Msg::Part(p))
    }

    fn close(mut self: Box<Self>) -> Result<(), ()> {
        if !self.batch.is_empty() {
            let rest = std::mem::take(&mut self.batch);
            self.send(Msg::Batch(rest))?;
        }
        Ok(())
    }
}

/// markdup's side.
pub struct FromSort {
    rx: Receiver<Msg>,
    batch: Vec<Record>,
    i: usize,
    /// a message read ahead by take_part
    ahead: Option<Msg>,
    stream: Option<PartStream>,
    /// sort's -@, which the parallel form also gives the output's compression (the pipe's sort and markdup each
    /// have their threads; once sort's input is partitioned, its threads have nothing else to do)
    extra_threads: usize,
}

impl MdIn for FromSort {
    fn read_header(&mut self) -> Result<Header, ()> {
        loop {
            match self.rx.recv() {
                Ok(Msg::Header(h)) => return Ok(h),
                Ok(Msg::Batch(_) | Msg::Part(_)) => continue,
                Err(_) => return Err(()),
            }
        }
    }

    #[inline]
    fn read(&mut self, _h: &Header, b: &mut Record) -> Result<bool, ReadErr> {
        loop {
            if self.i < self.batch.len() {
                std::mem::swap(b, &mut self.batch[self.i]);
                self.i += 1;
                return Ok(true);
            }
            if let Some(st) = self.stream.as_mut() {
                match st.next_batch() {
                    Some(v) => {
                        self.batch = v;
                        self.i = 0;
                        continue;
                    }
                    None => self.stream = None,
                }
            }
            let m = match self.ahead.take() {
                Some(m) => Ok(m),
                None => self.rx.recv(),
            };
            match m {
                Ok(Msg::Batch(v)) => {
                    self.batch = v;
                    self.i = 0;
                }
                Ok(Msg::Part(p)) => self.stream = Some(PartStream::new(p)),
                Ok(Msg::Header(_)) => continue,
                Err(_) => return Ok(false),
            }
        }
    }

    fn extra_threads(&self) -> usize {
        self.extra_threads
    }

    fn take_part(&mut self) -> Option<Box<Part>> {
        let m = match self.ahead.take() {
            Some(m) => m,
            None => self.rx.recv().ok()?,
        };
        match m {
            Msg::Part(p) => Some(p),
            m => {
                self.ahead = Some(m);
                None
            }
        }
    }
}

/// sort's -@ (0 when not given or not a number), as sort_run reads it.
fn sort_threads(sargs: &[Vec<u8>]) -> usize {
    use crate::getopt::{HasArg::*, getopt_long, lo};
    let longs = [
        lo("threads", Required, b'@' as i32),
        lo("no-PG", No, 1),
        lo("template-coordinate", No, 2),
        lo("output-fmt", Required, b'O' as i32),
        lo("input-fmt", Required, 1000),
        lo("reference", Required, 1001),
        lo("write-index", No, 1002),
        lo("verbosity", Required, 1003),
        lo("output-fmt-option", Required, 1004),
    ];
    let Ok(p) = getopt_long(sargs, "l:m:nNo:O:T:@:t:MI:K:uRw:H", &longs) else { return 0 };
    let mut t = 0;
    for (c, a) in p.opts {
        if c == b'@' as i32 {
            t = a.and_then(|a| crate::getopt::parse_int(&a)).map(|v| v.max(0) as usize).unwrap_or(0);
        }
    }
    t
}

fn usage() -> i32 {
    eprintln!("Usage: samtools sort-markdup [sort options] [in.bam] -- [markdup options] - <output.bam>");
    1
}

/// stringify_argv of the command a part would have been: argv[0], the part's name, its arguments.
fn part_cl(name: &[u8], args: &[Vec<u8>]) -> Vec<u8> {
    let mut o: Vec<u8> = crate::ARGV.get().and_then(|v| v.first().cloned()).unwrap_or_else(|| b"samtools".to_vec());
    o.push(b' ');
    o.extend_from_slice(name);
    for a in args {
        o.push(b' ');
        o.extend(a.iter().map(|&c| if c == b'\t' { b' ' } else { c }));
    }
    o
}

pub fn main(args: &[Vec<u8>]) -> i32 {
    let rest = &args[1..];
    let Some(sep) = rest.iter().position(|a| a == b"--") else { return usage() };
    let mut sargs = vec![b"sort".to_vec()];
    sargs.extend_from_slice(&rest[..sep]);
    let mut margs = vec![b"markdup".to_vec()];
    margs.extend_from_slice(&rest[sep + 1..]);
    let scl = part_cl(b"sort", &rest[..sep]);
    let mcl = part_cl(b"markdup", &rest[sep + 1..]);
    let (tx, rx) = sync_channel(16);
    let parallel = std::env::var_os("SAMTOOLS_RS_SORTMD").is_none_or(|v| v != "1");
    let extra_threads = if parallel { sort_threads(&sargs) } else { 0 };
    if parallel {
        EXTRA_INPUT_THREADS.store(crate::markdup::md_threads(&margs), std::sync::atomic::Ordering::Relaxed);
    }
    let md = std::thread::Builder::new()
        .name("markdup".into())
        .stack_size(64 << 20)
        .spawn(move || crate::markdup::markdup_run(&margs, mcl, Some(FromSort { rx, batch: Vec::new(), i: 0, ahead: None, stream: None, extra_threads })))
        .expect("thread");
    let t0 = std::time::Instant::now();
    let rs = crate::sort::sort_run(&sargs, &scl, Some(Box::new(ToMarkdup { tx, batch: Vec::with_capacity(BATCH) })));
    let t1 = t0.elapsed();
    let rm = md.join().unwrap_or(1);
    if std::env::var_os("SAMTOOLS_RS_SORTMD_TIMES").is_some() {
        eprintln!("[sort-markdup] sort part {:.2}s, all {:.2}s", t1.as_secs_f64(), t0.elapsed().as_secs_f64());
    }
    if rs != 0 { rs } else { rm }
}

/// A record's index entry waiting for the compressed address of its block.
struct Pend {
    tid: i32,
    beg: i64,
    end: i64,
    mapped: bool,
    /// The block the record ends in and the offset there; `tid == i32::MIN` marks the offset after the header.
    blk: u64,
    off: usize,
}

struct OnTheFly {
    path: String,
    n_targets: usize,
    b: Option<IdxBuilder>,
    pending: VecDeque<Pend>,
    scratch: Vec<(u32, u32)>,
    /// (uncompressed, compressed) lengths of blocks kbase.. as written; kaddr is block kbase's file offset.
    known: VecDeque<(u32, u32)>,
    kbase: u64,
    kaddr: u64,
    last: u64,
    err: Option<PushErr>,
}

impl OnTheFly {
    /// Resolves the entries whose blocks are written (all of them at the end) and pushes them to the index.
    fn resolve(&mut self, w: &mut BgzfOut, at_end: bool) {
        w.take_sizes(&mut self.scratch);
        self.known.extend(self.scratch.drain(..));
        while let Some(p) = self.pending.front() {
            while self.kbase < p.blk && !self.known.is_empty() {
                self.kaddr += self.known.pop_front().unwrap().1 as u64;
                self.kbase += 1;
            }
            let voff = if p.blk == self.kbase && !self.known.is_empty() {
                let (ulen, clen) = self.known[0];
                if p.off == ulen as usize { (self.kaddr + clen as u64) << 16 } else { (self.kaddr << 16) | p.off as u64 }
            } else if at_end {
                // past every block written: only the offset after the header of a file without records
                (self.kaddr << 16) | p.off as u64
            } else {
                break;
            };
            let p = self.pending.pop_front().unwrap();
            self.last = voff;
            if p.tid == i32::MIN {
                self.b = Some(IdxBuilder::new(self.n_targets, voff));
            } else if let Some(b) = self.b.as_mut()
                && self.err.is_none()
                && let Err(e) = b.push(p.tid, p.beg, p.end, voff, p.mapped)
            {
                self.err = Some(e);
            }
        }
    }
}

/// A file written by a thread of its own, in pieces of 1 MiB; an error is reported by a later write or flush.
struct BgWrite {
    buf: Vec<u8>,
    tx: Option<SyncSender<Vec<u8>>>,
    /// the writer thread's answer to each empty piece (a flush): its first error, if any
    ack: Receiver<Option<std::io::Error>>,
    h: Option<std::thread::JoinHandle<()>>,
}

const BGW: usize = 1 << 20;

impl BgWrite {
    fn new(mut f: std::fs::File) -> BgWrite {
        let (tx, rx) = sync_channel::<Vec<u8>>(8);
        let (atx, ack) = sync_channel(1);
        let h = std::thread::spawn(move || {
            let mut err: Option<std::io::Error> = None;
            for v in rx {
                if v.is_empty() {
                    let e = err.as_ref().map(|e| std::io::Error::new(e.kind(), e.to_string()));
                    if atx.send(e).is_err() {
                        return;
                    }
                } else if err.is_none()
                    && let Err(e) = f.write_all(&v)
                {
                    err = Some(e);
                }
            }
        });
        BgWrite { buf: Vec::with_capacity(BGW), tx: Some(tx), ack, h: Some(h) }
    }

    fn send(&mut self, v: Vec<u8>) -> std::io::Result<()> {
        match self.tx.as_ref() {
            Some(tx) => tx.send(v).map_err(|_| std::io::Error::other("writer thread gone")),
            None => Err(std::io::Error::other("closed")),
        }
    }
}

impl Write for BgWrite {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.buf.extend_from_slice(b);
        if self.buf.len() >= BGW {
            let v = std::mem::replace(&mut self.buf, Vec::with_capacity(BGW));
            self.send(v)?;
        }
        Ok(b.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        if !self.buf.is_empty() {
            let v = std::mem::take(&mut self.buf);
            self.send(v)?;
        }
        self.send(Vec::new())?;
        match self.ack.recv() {
            Ok(None) => Ok(()),
            Ok(Some(e)) => Err(e),
            Err(_) => Err(std::io::Error::other("writer thread gone")),
        }
    }
}

impl Drop for BgWrite {
    fn drop(&mut self) {
        if !self.buf.is_empty() {
            let v = std::mem::take(&mut self.buf);
            let _ = self.send(v);
        }
        self.tx = None;
        if let Some(h) = self.h.take() {
            let _ = h.join();
        }
    }
}

/// markdup's BAM output in sort-markdup: records written one by one as bam_write1 writes them, the index (if asked
/// for) built on the fly.
pub struct IdxBamOut {
    w: BgzfOut,
    buf: Vec<u8>,
    idx: Option<OnTheFly>,
}

impl IdxBamOut {
    pub fn open(file: &str, level: Option<u8>, threads: usize, idx: Option<String>) -> std::io::Result<IdxBamOut> {
        let mut w = if threads > 0 {
            // the file written on a thread of its own, and more blocks in flight: the ordered writer of the
            // parallel form is the one thread every record goes through
            let mut w = BgzfOut::new(Box::new(BgWrite::new(std::fs::File::create(file)?)), level, threads);
            w.set_max_inflight(16 * threads);
            w
        } else {
            BgzfOut::new(open_out(Some(file))?, level, threads)
        };
        let idx = idx.map(|path| {
            w.track_sizes();
            OnTheFly {
                path,
                n_targets: 0,
                b: None,
                pending: VecDeque::new(),
                scratch: Vec::new(),
                known: VecDeque::new(),
                kbase: 0,
                kaddr: 0,
                last: 0,
                err: None,
            }
        });
        Ok(IdxBamOut { w, buf: Vec::with_capacity(1 << 16), idx })
    }

    pub fn header(&mut self, h: &Header) -> Result<(), ()> {
        let mut b = Vec::new();
        h.write_bam(&mut b).map_err(|_| ())?;
        self.w.write_all(&b).map_err(|_| ())?;
        self.w.flush_block().map_err(|_| ())?;
        if let Some(x) = self.idx.as_mut() {
            x.n_targets = h.names.len();
            let (blk, off) = self.w.pos();
            x.pending.push_back(Pend { tid: i32::MIN, beg: 0, end: 0, mapped: false, blk, off });
        }
        Ok(())
    }

    /// A record already encoded (with its block_size), and what the index needs of it.
    #[inline]
    pub fn write_raw(&mut self, bam: &[u8], tid: i32, beg: i64, end: i64, mapped: bool) -> Result<(), ()> {
        self.w.write_unit(bam).map_err(|_| ())?;
        if let Some(x) = self.idx.as_mut() {
            let (blk, off) = self.w.pos();
            x.pending.push_back(Pend { tid, beg, end, mapped, blk, off });
            if x.pending.len() >= 4096 {
                x.resolve(&mut self.w, false);
            }
        }
        Ok(())
    }

    #[inline]
    pub fn write(&mut self, b: &Record) -> Result<(), ()> {
        self.buf.clear();
        b.write_bam(&mut self.buf)?;
        self.w.write_unit(&self.buf).map_err(|_| ())?;
        if let Some(x) = self.idx.as_mut() {
            let (blk, off) = self.w.pos();
            x.pending.push_back(Pend { tid: b.tid, beg: b.pos, end: b.endpos(), mapped: b.flag & BAM_FUNMAP == 0, blk, off });
            if x.pending.len() >= 4096 {
                x.resolve(&mut self.w, false);
            }
        }
        Ok(())
    }

    /// Ends the file; with `ok`, writes the index (sam_idx_save).
    pub fn close(self, ok: bool) -> Result<(), ()> {
        let IdxBamOut { w, idx, .. } = self;
        let mut sizes = Vec::new();
        let t0 = std::time::Instant::now();
        let r = w.finish_tracked(&mut sizes);
        if std::env::var_os("SAMTOOLS_RS_SORTMD_TIMES").is_some() {
            eprintln!("[sort-markdup] output finish {:.2}s", t0.elapsed().as_secs_f64());
        }
        let Some(mut x) = idx else { return r.map_err(|_| ()) };
        r.map_err(|_| ())?;
        if !ok {
            return Ok(());
        }
        x.known.extend(sizes);
        // the blocks are all written: a dummy writer has nothing more to give
        let mut none = BgzfOut::new(Box::new(std::io::sink()), Some(0), 0);
        x.resolve(&mut none, true);

        if let Some(e) = x.err.take() {
            match e {
                PushErr::Unsorted(tid, a, c) => {
                    hts_err!("[E::hts_idx_push] Unsorted positions on sequence #{}: {} followed by {}", tid + 1, a + 1, c + 1)
                }
                PushErr::NotContinuous => hts_err!("[E::hts_idx_push] Chromosome blocks not continuous"),
                PushErr::NoCoorNotAtEnd => hts_err!("[E::hts_idx_push] NO_COOR reads not in a single block at the end"),
                PushErr::Range => hts_err!("[E::hts_idx_check_range] Region cannot be stored in a bai index. Try using a csi index"),
                PushErr::BadEnd => hts_err!("[E::hts_idx_push] Invalid record"),
            }
            return Err(());
        }
        let Some(mut b) = x.b.take() else { return Err(()) };
        b.finish(x.last);
        std::fs::File::create(&x.path).and_then(|mut f| f.write_all(&b.bai_bytes())).map_err(|_| ())
    }
}

// ---------------------------------------------------------------- parallel form
//
// sort: sort's output is the stable sort of the input by (tid as unsigned, pos+1, strand): its radix sort is stable
// and its merge heap breaks ties by file/block index then record index. The input is read into a buffer of sort's
// size; where sort would spill a chunk (the same accounting), the chunk is sorted (counting sort by "fine" bucket of
// 2^FSHIFT positions per target, then each bucket stably by key, on all threads) and written to a temporary file of
// the port's own, records as serialized, with a sparse index of keys. The last chunk is sorted the same way and stays
// in memory. Each file and the memory are then sorted runs, and a merge of any key range over them, ties broken by
// run, is sort's output for that range.
//
// markdup: a read's duplicate decision depends only on reads with an equal key (same unclipped coordinate), at most
// 2*D apart in POS (D = key_reach, per target), and on whether they are still in markdup's read buffer, which is
// FIFO with a head-of-line rule (a read leaves when every read before it has: pos-key + max_length <= current POS):
// that depends only on reads 2*D further back. So a run over [S-4D, E+2D) decides the reads of [S, E) exactly as
// the whole stream does; its other reads (halo, tail) are run but neither written nor counted. Jobs are position
// ranges of a target; each loads its range with halo and tail from the runs by itself.

unsafe extern "C" {
    fn mmap(addr: *mut std::ffi::c_void, len: usize, prot: i32, flags: i32, fd: i32, off: i64) -> *mut std::ffi::c_void;
    fn munmap(addr: *mut std::ffi::c_void, len: usize) -> i32;
}

const PROT_RW: i32 = 1 | 2;
#[cfg(target_os = "macos")]
const MAP_PRIVATE_ANON: i32 = 0x0002 | 0x1000;
#[cfg(not(target_os = "macos"))]
const MAP_PRIVATE_ANON: i32 = 0x02 | 0x20;
const PAGE: usize = 1 << 14;

/// A growable array in memory of its own (an anonymous mapping), given back to the system when dropped or trimmed.
/// Sort's buffer and its arrays live in these: freed through malloc, macOS keeps large blocks resident.
struct Big<T: Copy> {
    ptr: *mut T,
    len: usize,
    cap: usize,
}

// SAFETY: Big owns its mapping, as a Vec owns its buffer.
unsafe impl<T: Copy + Send> Send for Big<T> {}
unsafe impl<T: Copy + Sync> Sync for Big<T> {}

impl<T: Copy> Big<T> {
    fn new() -> Big<T> {
        Big { ptr: std::ptr::NonNull::dangling().as_ptr(), len: 0, cap: 0 }
    }

    fn bytes(n: usize) -> usize {
        (n * std::mem::size_of::<T>()).div_ceil(PAGE) * PAGE
    }

    /// Room for at least `n` elements in all.
    fn reserve_total(&mut self, n: usize) {
        if n <= self.cap {
            return;
        }
        let n = n.max(self.cap * 2).max(PAGE / std::mem::size_of::<T>());
        let len = Self::bytes(n);
        // SAFETY: a fresh private anonymous mapping
        let p = unsafe { mmap(std::ptr::null_mut(), len, PROT_RW, MAP_PRIVATE_ANON, -1, 0) };
        if p as isize == -1 {
            panic!("out of memory");
        }
        let p = p as *mut T;
        if self.cap > 0 {
            // SAFETY: both hold at least len elements and do not overlap
            unsafe {
                std::ptr::copy_nonoverlapping(self.ptr, p, self.len);
                munmap(self.ptr as *mut _, Self::bytes(self.cap));
            }
        }
        self.ptr = p;
        self.cap = len / std::mem::size_of::<T>();
    }

    #[inline]
    fn push(&mut self, v: T) {
        if self.len == self.cap {
            self.reserve_total(self.len + 1);
        }
        // SAFETY: len < cap
        unsafe { self.ptr.add(self.len).write(v) };
        self.len += 1;
    }

    #[inline]
    fn extend_from_slice(&mut self, v: &[T]) {
        if self.len + v.len() > self.cap {
            self.reserve_total(self.len + v.len());
        }
        // SAFETY: room checked above; v cannot be inside the spare capacity
        unsafe { std::ptr::copy_nonoverlapping(v.as_ptr(), self.ptr.add(self.len), v.len()) };
        self.len += v.len();
    }

    fn clear(&mut self) {
        self.len = 0;
    }

    /// len elements, each `v` (anonymous memory starts zeroed, but reused memory does not).
    fn fill(&mut self, n: usize, v: T) {
        self.reserve_total(n);
        self.len = n;
        self.as_mut_slice().fill(v);
    }

    /// Gives back the pages past the elements.
    fn trim(&mut self) {
        let keep = Self::bytes(self.len);
        let have = Self::bytes(self.cap);
        if self.cap == 0 || keep == have {
            return;
        }
        if keep == 0 {
            *self = Big::new();
            return;
        }
        // SAFETY: the tail pages of our own mapping
        unsafe { munmap((self.ptr as *mut u8).add(keep) as *mut _, have - keep) };
        self.cap = keep / std::mem::size_of::<T>();
    }

    fn as_mut_slice(&mut self) -> &mut [T] {
        // SAFETY: len initialised elements
        unsafe { std::slice::from_raw_parts_mut(self.ptr, self.len) }
    }
}

impl<T: Copy> std::ops::Deref for Big<T> {
    type Target = [T];
    fn deref(&self) -> &[T] {
        // SAFETY: len initialised elements
        unsafe { std::slice::from_raw_parts(self.ptr, self.len) }
    }
}

impl<T: Copy> std::ops::DerefMut for Big<T> {
    fn deref_mut(&mut self) -> &mut [T] {
        self.as_mut_slice()
    }
}

impl<T: Copy> Drop for Big<T> {
    fn drop(&mut self) {
        if self.cap > 0 {
            // SAFETY: our own mapping
            unsafe { munmap(self.ptr as *mut _, Self::bytes(self.cap)) };
        }
    }
}

const FSHIFT: u32 = 14;
/// Per record, the fixed fields in a partition buffer.
const SER_HDR: usize = 4 + 4 + 8 + 2 + 1 + 2 + 1 + 2 + 4 + 4 + 4 + 8 + 8;

fn ser(b: &Record, o: &mut Big<u8>) {
    let mut h = [0u8; SER_HDR];
    h[0..4].copy_from_slice(&(b.data.len() as u32).to_le_bytes());
    h[4..8].copy_from_slice(&b.tid.to_le_bytes());
    h[8..16].copy_from_slice(&b.pos.to_le_bytes());
    h[16..18].copy_from_slice(&b.bin.to_le_bytes());
    h[18] = b.qual;
    h[19..21].copy_from_slice(&b.l_qname.to_le_bytes());
    h[21] = b.l_extranul;
    h[22..24].copy_from_slice(&b.flag.to_le_bytes());
    h[24..28].copy_from_slice(&b.n_cigar.to_le_bytes());
    h[28..32].copy_from_slice(&b.l_qseq.to_le_bytes());
    h[32..36].copy_from_slice(&b.mtid.to_le_bytes());
    h[36..44].copy_from_slice(&b.mpos.to_le_bytes());
    h[44..52].copy_from_slice(&b.isize.to_le_bytes());
    o.extend_from_slice(&h);
    o.extend_from_slice(&b.data);
}

/// The serialized record at buf[i..].
#[inline]
fn deser(buf: &[u8], i: usize) -> Record {
    let u32a = |a: &[u8], o: usize| u32::from_le_bytes(a[o..o + 4].try_into().unwrap());
    let u16a = |a: &[u8], o: usize| u16::from_le_bytes(a[o..o + 2].try_into().unwrap());
    let i64a = |a: &[u8], o: usize| i64::from_le_bytes(a[o..o + 8].try_into().unwrap());
    let h = &buf[i..i + SER_HDR];
    let n = u32a(h, 0) as usize;
    Record {
        tid: u32a(h, 4) as i32,
        pos: i64a(h, 8),
        bin: u16a(h, 16),
        qual: h[18],
        l_qname: u16a(h, 19),
        l_extranul: h[21],
        flag: u16a(h, 22),
        n_cigar: u32a(h, 24),
        l_qseq: u32a(h, 28) as i32,
        mtid: u32a(h, 32) as i32,
        mpos: i64a(h, 36),
        isize: i64a(h, 44),
        data: buf[i + SER_HDR..i + SER_HDR + n].to_vec(),
    }
}

/// The length of the serialized record at `o`.
#[inline]
fn rec_len(a: &[u8], o: usize) -> usize {
    SER_HDR + u32::from_le_bytes(a[o..o + 4].try_into().unwrap()) as usize
}

/// pos+1 as sort compares it (unsigned, 63 bits).
#[inline]
fn pos1(pos: i64) -> u64 {
    (pos + 1) as u64 & (u64::MAX >> 1)
}

/// The sort key of the serialized record at `o`: (tid as unsigned, pos+1, reverse).
#[inline]
fn key_at(a: &[u8], o: usize) -> (u32, u64, bool) {
    let tid = u32::from_le_bytes(a[o + 4..o + 8].try_into().unwrap());
    let pos = i64::from_le_bytes(a[o + 8..o + 16].try_into().unwrap());
    let flag = u16::from_le_bytes(a[o + 22..o + 24].try_into().unwrap());
    (tid, pos1(pos), flag & crate::bam::BAM_FREVERSE != 0)
}

/// A piece of a sorted run: records of about `spacing` bytes, whole; the key (tid as unsigned, pos+1) of its first
/// record, where it is (in the file; for the records in memory, its offset in their sorted order), its length there
/// and its length as serialized.
#[derive(Clone, Copy)]
struct Piece {
    tid: u32,
    pos1: u64,
    off: u64,
    clen: u32,
    ulen: u32,
}

/// One temporary file: a sorted chunk in pieces, as serialized in memory or deflated (level 1).
struct Spill {
    file: std::fs::File,
    pieces: Vec<Piece>,
    deflated: bool,
}

impl Spill {
    /// The pieces that hold every record of target `tid` with lo <= pos+1 < hi (and maybe others).
    fn range(&self, tid: u32, lo: u64, hi: u64) -> (usize, usize) {
        let a = self.pieces.partition_point(|e| (e.tid, e.pos1) < (tid, lo)).saturating_sub(1);
        let z = self.pieces.partition_point(|e| (e.tid, e.pos1) < (tid, hi));
        (a, z.max(a))
    }

    /// Piece k's records, as serialized, into buf. The file is read through `r`, a stretch of pieces at a time
    /// (pieces kz on are not needed).
    fn read(&self, k: usize, kz: usize, buf: &mut Vec<u8>, r: &mut PieceReader) {
        use std::os::unix::fs::FileExt;
        if !(r.k0..r.k1).contains(&k) {
            // the pieces from k on that follow one another in the file, up to READ bytes
            const READ: u64 = 1 << 20;
            let a = self.pieces[k].off;
            let mut z = k + 1;
            let mut end = a + self.pieces[k].clen as u64;
            while z < kz && self.pieces[z].off == end && end - a + self.pieces[z].clen as u64 <= READ {
                end += self.pieces[z].clen as u64;
                z += 1;
            }
            r.z.clear();
            r.z.resize((end - a) as usize, 0);
            self.file.read_exact_at(&mut r.z, a).expect("temporary file");
            (r.k0, r.k1, r.off) = (k, z, a);
        }
        let p = self.pieces[k];
        let at = (p.off - r.off) as usize;
        let src = &r.z[at..at + p.clen as usize];
        buf.clear();
        if self.deflated {
            buf.resize(p.ulen as usize, 0);
            let dec = r.dec.get_or_insert_with(libdeflater::Decompressor::new);
            let n = dec.deflate_decompress(src, buf).expect("temporary file");
            assert_eq!(n, buf.len(), "temporary file");
        } else {
            buf.extend_from_slice(src);
        }
    }
}

/// A cursor's file buffer: pieces k0..k1, read from offset `off`.
#[derive(Default)]
struct PieceReader {
    z: Vec<u8>,
    k0: usize,
    k1: usize,
    off: u64,
    dec: Option<libdeflater::Decompressor>,
}

/// sort's input partitioned into sorted runs (see above), handed to markdup.
pub struct Part {
    lens: Vec<u32>,
    /// per target, its first fine bucket; fstart[n_targets] is the unmapped one
    fstart: Vec<usize>,
    spills: Vec<Spill>,
    /// the records read since the last spill; after the input, the last ones, sorted, and their pieces
    cur: Chunk,
    max_mem: usize,
    mem_pieces: Vec<Piece>,
    /// the bytes of each target (the last: unplaced reads) in all runs
    tbytes: Vec<u64>,
    reach: Vec<i64>,
    /// sort's -@ (at least 1), and every thread of the command (sort's and markdup's -@), which sort the chunks
    threads: usize,
    io_threads: usize,
    /// the bytes of a piece, and whether spills are deflated
    spacing: u64,
    deflate: bool,
    paths: Vec<String>,
    /// what samtools sort would have: temporary files (after consolidation) and in-memory blocks at the end
    pub c_files: usize,
    pub c_blocks: usize,
}

/// Records read, until they are spilled: half of sort's buffer (the other half is being written meanwhile).
struct Chunk {
    /// the records serialized one after another, and the fine bucket and offset of each
    arena: Big<u8>,
    rec_fine: Big<u32>,
    rec_off: Big<u64>,
    /// the bytes of each fine bucket in the arena
    cbytes: Vec<u64>,
    /// the records by fine bucket (rem_start[f]..rem_start[f+1] in rem_off), then sorted
    rem_start: Vec<usize>,
    rem_off: Big<u64>,
}

impl Chunk {
    fn new(nf: usize) -> Chunk {
        Chunk { arena: Big::new(), rec_fine: Big::new(), rec_off: Big::new(), cbytes: vec![0; nf], rem_start: Vec::new(), rem_off: Big::new() }
    }

    fn clear(&mut self) {
        self.arena.clear();
        self.rec_fine.clear();
        self.rec_off.clear();
        self.cbytes.iter_mut().for_each(|b| *b = 0);
    }
}

impl Drop for Part {
    fn drop(&mut self) {
        for p in &self.paths {
            let _ = std::fs::remove_file(p);
        }
    }
}

impl Part {
    fn fine_of(&self, tid: i32, pos: i64) -> usize {
        if tid < 0 || tid as usize >= self.lens.len() {
            return self.fstart[self.lens.len()];
        }
        let t = tid as usize;
        let n = self.fstart[t + 1] - self.fstart[t];
        // by pos+1 as sort compares it: a position below -1 goes last
        self.fstart[t] + ((pos1(pos) >> FSHIFT).min(n as u64 - 1) as usize)
    }

}

impl Chunk {
    /// Sorts the records (rem_off), by fine bucket (a counting sort that keeps input order), then each bucket stably
    /// by key, in slices of whole buckets on `threads`; writes them in that order to `file` if given, in pieces of
    /// about `spacing` bytes (deflated if `deflate`). Returns the pieces (offsets of the records in memory when there
    /// is no file).
    fn sort(&mut self, threads: usize, spacing: u64, deflate: bool, file: Option<&std::fs::File>) -> std::io::Result<Vec<Piece>> {
        use std::os::unix::fs::FileExt;
        let nf = self.cbytes.len();
        let start = &mut self.rem_start;
        start.clear();
        start.resize(nf + 1, 0);
        for &f in self.rec_fine.iter() {
            start[f as usize + 1] += 1;
        }
        for f in 0..nf {
            start[f + 1] += start[f];
        }
        let offs = &mut self.rem_off;
        offs.fill(self.rec_off.len(), 0);
        // start[f] serves as bucket f's fill pointer, then is restored
        for (&f, &o) in self.rec_fine.iter().zip(self.rec_off.iter()) {
            offs[start[f as usize]] = o;
            start[f as usize] += 1;
        }
        for f in (1..=nf).rev() {
            start[f] = start[f - 1];
        }
        start[0] = 0;
        // slices of whole buckets of about equal bytes: (first bucket, end bucket, offset of the first record)
        let total = self.arena.len() as u64;
        let per = total.div_ceil(threads.max(1) as u64).max(1);
        let mut cuts: Vec<(usize, usize, u64)> = Vec::new();
        let (mut f0, mut acc, mut at) = (0usize, 0u64, 0u64);
        for f in 0..nf {
            acc += self.cbytes[f];
            if acc >= per || f + 1 == nf {
                if acc > 0 {
                    cuts.push((f0, f + 1, at));
                }
                at += acc;
                f0 = f + 1;
                acc = 0;
            }
        }
        let arena = &self.arena;
        let start = &self.rem_start;
        let spacing = spacing as usize;
        // the file's end, where each thread appends its pieces
        let fend = std::sync::atomic::AtomicU64::new(0);
        let fend = &fend;
        // the offsets split into the slices' parts
        let mut parts: Vec<&mut [u64]> = Vec::with_capacity(cuts.len());
        let mut rest: &mut [u64] = &mut self.rem_off[..];
        let mut done = 0usize;
        for &(a, z, _) in &cuts {
            let (_, r) = std::mem::take(&mut rest).split_at_mut(start[a] - done);
            let (p, r) = r.split_at_mut(start[z] - start[a]);
            parts.push(p);
            rest = r;
            done = start[z];
        }
        let all: Vec<std::io::Result<Vec<Piece>>> = std::thread::scope(|sc| {
            let hs: Vec<_> = cuts
                .iter()
                .zip(parts)
                .map(|(&(a, z, at0), part)| {
                    sc.spawn(move || -> std::io::Result<Vec<Piece>> {
                        let base = start[a];
                        let mut keys: Vec<(u64, bool, u32)> = Vec::new();
                        let mut tmp: Vec<u64> = Vec::new();
                        for f in a..z {
                            let s = &mut part[start[f] - base..start[f + 1] - base];
                            if s.len() < 2 {
                                continue;
                            }
                            keys.clear();
                            keys.extend(s.iter().enumerate().map(|(i, &o)| {
                                let k = key_at(arena, o as usize);
                                (k.1, k.2, i as u32)
                            }));
                            keys.sort_unstable();
                            tmp.clear();
                            tmp.extend(keys.iter().map(|k| s[k.2 as usize]));
                            s.copy_from_slice(&tmp);
                        }
                        // pieces: gathered into `piece`, deflated or not into `out`, which goes to the file in
                        // stretches of about 2 MiB (their place reserved at the file's end); offsets in `out` until then
                        const OUT: usize = 2 << 20;
                        let mut comp = deflate.then(|| libdeflater::Compressor::new(libdeflater::CompressionLvl::new(1).unwrap()));
                        let mut piece: Vec<u8> = Vec::new();
                        let mut out: Vec<u8> = Vec::new();
                        let mut pieces: Vec<Piece> = Vec::new();
                        let mut unplaced = 0usize;
                        let mut first = (0u32, 0u64);
                        let mut at = at0;
                        let mut put = |piece: &mut Vec<u8>, out: &mut Vec<u8>, pieces: &mut Vec<Piece>, first: (u32, u64), at: &mut u64, unplaced: &mut usize, last: bool| -> std::io::Result<()> {
                            if !piece.is_empty() {
                                let ulen = piece.len();
                                let (off, clen) = match file {
                                    None => {
                                        let o = *at;
                                        *at += ulen as u64;
                                        (o, ulen)
                                    }
                                    Some(_) => {
                                        let o = out.len();
                                        match comp.as_mut() {
                                            Some(c) => {
                                                out.resize(o + c.deflate_compress_bound(ulen), 0);
                                                let n = c.deflate_compress(piece, &mut out[o..]).map_err(|_| std::io::Error::other("deflate"))?;
                                                out.truncate(o + n);
                                            }
                                            None => out.extend_from_slice(piece),
                                        }
                                        (o as u64, out.len() - o)
                                    }
                                };
                                pieces.push(Piece { tid: first.0, pos1: first.1, off, clen: clen as u32, ulen: ulen as u32 });
                                piece.clear();
                            }
                            if let Some(file) = file
                                && (out.len() >= OUT || (last && !out.is_empty()))
                            {
                                let base = fend.fetch_add(out.len() as u64, std::sync::atomic::Ordering::Relaxed);
                                file.write_all_at(out, base)?;
                                for p in &mut pieces[*unplaced..] {
                                    p.off += base;
                                }
                                *unplaced = pieces.len();
                                out.clear();
                            }
                            Ok(())
                        };
                        for &o in part.iter() {
                            let o = o as usize;
                            let n = rec_len(arena, o);
                            if piece.is_empty() {
                                let k = key_at(arena, o);
                                first = (k.0, k.1);
                            }
                            piece.extend_from_slice(&arena[o..o + n]);
                            if piece.len() >= spacing {
                                put(&mut piece, &mut out, &mut pieces, first, &mut at, &mut unplaced, false)?;
                            }
                        }
                        put(&mut piece, &mut out, &mut pieces, first, &mut at, &mut unplaced, true)?;
                        Ok(pieces)
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let mut pieces = Vec::new();
        for p in all {
            pieces.extend(p?);
        }
        Ok(pieces)
    }

}

impl Part {
    /// A new temporary file for spill n.
    fn spill_file(&mut self, prefix: &str, n: usize) -> Result<(std::fs::File, String), String> {
        for tries in 0..=1000 {
            let path = if tries > 0 { format!("{prefix}.smd{n:04}-{tries:03}.tmp") } else { format!("{prefix}.smd{n:04}.tmp") };
            match std::fs::OpenOptions::new().read(true).write(true).create_new(true).open(&path) {
                Ok(f) => {
                    self.paths.push(path.clone());
                    return Ok((f, path));
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(format!("failed to create temporary file: {e}")),
            }
        }
        Err("failed to create temporary file".to_string())
    }

    /// The positions in rem_off of the last chunk's records of target `tid` with lo <= pos+1 < hi.
    fn mem_range(&self, tid: u32, lo: u64, hi: u64) -> (usize, usize) {
        let k = |o: &u64| {
            let k = key_at(&self.cur.arena, *o as usize);
            (k.0, k.1)
        };
        let a = self.cur.rem_off.partition_point(|o| k(o) < (tid, lo));
        let z = self.cur.rem_off.partition_point(|o| k(o) < (tid, hi));
        (a, z.max(a))
    }

    /// Per target (the last: unplaced reads), (pos+1, bytes from there) at the sparse index entries of every run,
    /// by position: where the bytes are, for cutting jobs.
    fn marks(&self) -> Vec<Vec<(u64, u64)>> {
        let nt = self.lens.len();
        let mut m: Vec<Vec<(u64, u64)>> = vec![Vec::new(); nt + 1];
        for p in self.spills.iter().flat_map(|s| &s.pieces).chain(&self.mem_pieces) {
            m[(p.tid as usize).min(nt)].push((p.pos1, p.ulen as u64));
        }
        for v in &mut m {
            v.sort_unstable();
        }
        m
    }
}

unsafe extern "C" {
    fn getrusage(who: i32, usage: *mut [i64; 18]) -> i32;
    fn clock_gettime(clock: i32, ts: *mut [i64; 2]) -> i32;
}

/// The calling thread's CPU time in ns (SAMTOOLS_RS_SORTMD_TIMES).
fn thread_cpu_ns() -> u64 {
    const CLOCK_THREAD_CPUTIME_ID: i32 = if cfg!(target_os = "macos") { 16 } else { 3 };
    let mut t = [0i64; 2];
    // SAFETY: struct timespec is two longs on LP64
    if unsafe { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut t) } != 0 {
        return 0;
    }
    t[0] as u64 * 1_000_000_000 + t[1] as u64
}

/// The peak resident size so far in MB (SAMTOOLS_RS_SORTMD_TIMES), as getrusage gives it (bytes on macOS, KiB on
/// Linux).
fn peak_mb() -> u64 {
    let mut u = [0i64; 18];
    // SAFETY: struct rusage is two timevals and 14 longs, 18 words on LP64
    if unsafe { getrusage(0, &mut u) } != 0 {
        return 0;
    }
    let r = u[4] as u64;
    if cfg!(target_os = "macos") { r >> 20 } else { r >> 10 }
}

/// Threads besides sort's -@ that sort-markdup's input pass may use (markdup's -@: idle until the input is read).
pub static EXTRA_INPUT_THREADS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// sort's input loop for the parallel form: every record into the buffer, spilled where sort would spill.
pub fn partition(
    read: &mut dyn FnMut(&mut Record) -> Result<bool, ReadErr>,
    h: &Header,
    max_mem: usize,
    n_threads: usize,
    prefix: &str,
) -> Result<Box<Part>, String> {
    let lens = h.lens.clone();
    let nt = lens.len();
    let mut fstart = Vec::with_capacity(nt + 1);
    let mut nf = 0usize;
    for &l in &lens {
        fstart.push(nf);
        nf += ((l as u64 + 1) >> FSHIFT) as usize + 1;
    }
    fstart.push(nf);
    nf += 1;
    let extra = EXTRA_INPUT_THREADS.load(std::sync::atomic::Ordering::Relaxed);
    // SAMTOOLS_RS_SORTMD_JOB (tests): sparse index entries close together, so that jobs can be cut finely
    let spacing = if std::env::var_os("SAMTOOLS_RS_SORTMD_JOB").is_some() { 1 } else { (max_mem as u64 / 1024).clamp(4 << 10, 64 << 10) };
    let mut p = Box::new(Part {
        reach: vec![0; nt],
        lens,
        fstart,
        spills: Vec::new(),
        cur: Chunk::new(nf),
        max_mem,
        mem_pieces: Vec::new(),
        tbytes: vec![0; nt + 1],
        threads: n_threads.max(1),
        io_threads: n_threads.max(1) + extra,
        spacing,
        // SAMTOOLS_RS_SORTMD_SPILL=raw: temporary files not deflated
        deflate: std::env::var_os("SAMTOOLS_RS_SORTMD_SPILL").is_none_or(|v| v != "raw"),
        paths: Vec::new(),
        c_files: 0,
        c_blocks: 0,
    });
    let times = std::env::var_os("SAMTOOLS_RS_SORTMD_TIMES").is_some();
    // the records go to one half of sort's buffer while the other half is sorted and written on the other threads
    let half = (max_mem / 2).max(1);
    let (io_threads, spacing, deflate) = (p.io_threads, p.spacing, p.deflate);
    type Bg = std::thread::JoinHandle<(Chunk, std::io::Result<Vec<Piece>>, std::time::Duration)>;
    let mut bg: Option<(Bg, std::fs::File, String)> = None;
    let mut spare: Option<Chunk> = None;
    // waits for the spill being written, and keeps it
    let finish = |p: &mut Part, bg: &mut Option<(Bg, std::fs::File, String)>, spare: &mut Option<Chunk>| -> Result<std::time::Duration, String> {
        let Some((h, f, path)) = bg.take() else { return Ok(std::time::Duration::ZERO) };
        let (mut c, r, dt) = h.join().map_err(|_| "spill thread failed".to_string())?;
        let pieces = r.map_err(|e| format!("failed to write temporary file \"{path}\": {e}"))?;
        c.clear();
        *spare = Some(c);
        p.spills.push(Spill { file: f, pieces, deflated: deflate });
        Ok(dt)
    };
    let (mut mem_off, mut chunk_n, mut n_big) = (0usize, 0usize, 0usize);
    let t0 = std::time::Instant::now();
    let (mut t_wait, mut t_bg) = (std::time::Duration::ZERO, std::time::Duration::ZERO);
    let mut n_spills = 0usize;
    let mut b = Record::default();
    loop {
        match read(&mut b) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => return Err("truncated file. Aborting".into()),
        }
        let f = p.fine_of(b.tid, b.pos);
        let c = &mut p.cur;
        if c.arena.cap == 0 {
            // half of sort's buffer (the serialized records take less than sort counts for them), and room for
            // the records it can hold (at least SER_HDR bytes each)
            c.arena.reserve_total(half + SER_HDR);
            c.rec_fine.reserve_total(half / 64 + 1);
            c.rec_off.reserve_total(half / 64 + 1);
        }
        let at = c.arena.len();
        ser(&b, &mut c.arena);
        let n = (c.arena.len() - at) as u64;
        c.rec_fine.push(f as u32);
        c.rec_off.push(at as u64);
        c.cbytes[f] += n;
        let full = c.arena.len() >= half;
        if b.tid >= 0 && (b.tid as usize) < nt {
            p.tbytes[b.tid as usize] += n;
            let r = crate::markdup::key_reach(&b);
            let t = &mut p.reach[b.tid as usize];
            if r > *t {
                *t = r;
            }
        } else {
            p.tbytes[nt] += n;
        }
        if full {
            let ts = std::time::Instant::now();
            t_bg += finish(&mut p, &mut bg, &mut spare)?;
            let (file, path) = p.spill_file(prefix, n_spills)?;
            n_spills += 1;
            let fc = file.try_clone().map_err(|e| format!("failed to create temporary file: {e}"))?;
            let next = spare.take().unwrap_or_else(|| Chunk::new(nf));
            let mut c = std::mem::replace(&mut p.cur, next);
            let h = std::thread::spawn(move || {
                let t = std::time::Instant::now();
                let r = c.sort(io_threads, spacing, deflate, Some(&fc));
                (c, r, t.elapsed())
            });
            bg = Some((h, file, path));
            t_wait += ts.elapsed();
        }
        // bam_sort_core_ext's memory accounting, and its temporary files (with consolidation) for the message
        let need = 80 + b.data.len();
        let mem_full = mem_off + need >= max_mem;
        if !mem_full {
            mem_off = (mem_off + need + 7) & !7;
        }
        chunk_n += 1;
        if mem_full {
            let n_files = p.c_files;
            let from = if n_files - n_big >= 32 {
                n_big
            } else if n_files >= 64 {
                0
            } else {
                n_files
            };
            if from < n_files {
                p.c_files = from + 1;
                n_big = from + 1;
            } else {
                p.c_files += 1;
            }
            mem_off = 0;
            chunk_n = 0;
        }
    }
    let ts = std::time::Instant::now();
    t_bg += finish(&mut p, &mut bg, &mut spare)?;
    t_wait += ts.elapsed();
    drop(spare);
    let ts = std::time::Instant::now();
    p.mem_pieces = p.cur.sort(io_threads, spacing, deflate, None).map_err(|e| e.to_string())?;
    // what the jobs no longer need: the input arrays, and the buffer's unused part
    let c = &mut p.cur;
    c.rec_fine = Big::new();
    c.rec_off = Big::new();
    c.rem_start = Vec::new();
    c.cbytes = Vec::new();
    c.rem_off.trim();
    c.arena.trim();
    if times {
        eprintln!(
            "[sort-markdup] partition: {:.2}s, {} spills written in {:.2}s, waited for {:.2}s, last chunk {:.2}s; peak {} MB",
            t0.elapsed().as_secs_f64(),
            p.spills.len(),
            t_bg.as_secs_f64(),
            t_wait.as_secs_f64(),
            ts.elapsed().as_secs_f64(),
            peak_mb()
        );
    }
    let t = n_threads.max(1);
    p.c_blocks = if chunk_n == 0 {
        0
    } else if chunk_n < t * 64 {
        1
    } else {
        t
    };
    Ok(p)
}

/// A merge of the runs' records of one target with lo <= pos+1 < hi, in sort's order (key, then run, then the order
/// within the run, which is input order for equal keys).
struct Merge<'a> {
    part: &'a Part,
    tid: u32,
    lo: u64,
    hi: u64,
    cur: Vec<Cursor>,
    heap: std::collections::BinaryHeap<std::cmp::Reverse<(u64, bool, usize)>>,
}

struct Cursor {
    /// a spill's index, or spills.len() for the records in memory
    run: usize,
    /// spill: the next piece and the end; the current piece's records and the next one in it
    k: usize,
    kz: usize,
    buf: Vec<u8>,
    i: usize,
    /// memory: positions in rem_off
    mi: usize,
    mz: usize,
    head: Option<Record>,
    rd: PieceReader,
}

impl<'a> Merge<'a> {
    fn new(part: &'a Part, tid: i32, lo: u64, hi: u64) -> Merge<'a> {
        let tid = tid as u32;
        let mut m = Merge { part, tid, lo, hi, cur: Vec::new(), heap: std::collections::BinaryHeap::new() };
        for (s, sp) in part.spills.iter().enumerate() {
            let (k, kz) = sp.range(tid, lo, hi);
            if kz > k {
                m.cur.push(Cursor { run: s, k, kz, buf: Vec::new(), i: 0, mi: 0, mz: 0, head: None, rd: PieceReader::default() });
            }
        }
        let (mi, mz) = part.mem_range(tid, lo, hi);
        if mz > mi {
            m.cur.push(Cursor { run: part.spills.len(), k: 0, kz: 0, buf: Vec::new(), i: 0, mi, mz, head: None, rd: PieceReader::default() });
        }
        for c in 0..m.cur.len() {
            m.advance(c);
        }
        m
    }

    /// Moves cursor c to its next record in range, and puts it on the heap.
    fn advance(&mut self, c: usize) {
        let part = self.part;
        let cur = &mut self.cur[c];
        loop {
            let b = if cur.run == part.spills.len() {
                if cur.mi == cur.mz {
                    return;
                }
                let o = part.cur.rem_off[cur.mi] as usize;
                cur.mi += 1;
                deser(&part.cur.arena, o)
            } else {
                if cur.i >= cur.buf.len() {
                    if cur.k >= cur.kz {
                        cur.buf = Vec::new();
                        return;
                    }
                    part.spills[cur.run].read(cur.k, cur.kz, &mut cur.buf, &mut cur.rd);
                    cur.k += 1;
                    cur.i = 0;
                    continue;
                }
                let b = deser(&cur.buf, cur.i);
                cur.i += rec_len(&cur.buf, cur.i);
                b
            };
            let (t, p1) = (b.tid as u32, pos1(b.pos));
            if (t, p1) < (self.tid, self.lo) {
                continue;
            }
            if (t, p1) >= (self.tid, self.hi) {
                cur.k = cur.kz;
                cur.i = 0;
                cur.buf = Vec::new();
                cur.rd = PieceReader::default();
                cur.mi = cur.mz;
                return;
            }
            self.heap.push(std::cmp::Reverse((p1, b.flag & crate::bam::BAM_FREVERSE != 0, c)));
            cur.head = Some(b);
            return;
        }
    }
}

impl Iterator for Merge<'_> {
    type Item = Record;

    fn next(&mut self) -> Option<Record> {
        let std::cmp::Reverse((_, _, c)) = self.heap.pop()?;
        let b = self.cur[c].head.take();
        self.advance(c);
        b
    }
}

/// A job: the reads of a target with ks <= pos+1 < ke, run with those of lo..hi (halo and tail); `bytes` (about)
/// its records' size with halo and tail. A streamed job is merged from the runs as markdup runs, its output sent in
/// pieces as the writer takes them (a part of the genome too dense for halos, or the unplaced reads).
#[derive(Clone)]
struct Job {
    tid: i32,
    ks: u64,
    ke: u64,
    lo: u64,
    hi: u64,
    bytes: u64,
    own: u64,
    stream: bool,
}

impl Part {
    /// The bytes of jobs started and not yet written that the parallel form allows itself: what sort's buffer does
    /// not hold of the last chunk (at least a quarter of it), less a fifth for the jobs' working memory (a job's
    /// records are merged as markdup takes them; its output waits for the writer).
    fn inflight_cap(&self) -> u64 {
        let m = self.max_mem as u64;
        (m.saturating_sub(self.cur.arena.len() as u64).max(m / 4) * 2 / 5).max(8 << 20)
    }

    /// (halo, tail) reach of a job's target: 4D and 2D, with a margin.
    fn margins(&self, tid: i32) -> (u64, u64) {
        let d = if tid >= 0 { self.reach[tid as usize].max(0) as u64 } else { 0 };
        (d.saturating_mul(4).saturating_add(4), d.saturating_mul(2).saturating_add(4))
    }

    fn jobs(&self, workers: usize) -> Vec<Job> {
        let total: u64 = self.tbytes.iter().sum();
        let w = workers.max(1) as u64;
        let cap = self.inflight_cap();
        // two jobs a worker within the cap, and at least 16 a worker in all
        let mut target = (cap / (2 * w)).min(total / (w * 16)).clamp(256 << 10, 64 << 20);
        let mut stream_at = cap / 2;
        let test = std::env::var_os("SAMTOOLS_RS_SORTMD_JOB").and_then(|v| v.into_string().ok()?.parse().ok());
        // SAMTOOLS_RS_SORTMD_JOB: the bytes per job (tests: small jobs put many boundaries in the data);
        // SAMTOOLS_RS_SORTMD_STREAM: the size from which a job is streamed
        if let Some(v) = test {
            target = v;
        }
        if let Some(v) = std::env::var_os("SAMTOOLS_RS_SORTMD_STREAM").and_then(|v| v.into_string().ok()?.parse().ok()) {
            stream_at = v;
        }
        let marks = self.marks();
        let mut jobs: Vec<Job> = Vec::new();
        let nt = self.lens.len();
        for t in 0..=nt {
            if self.tbytes[t] == 0 {
                continue;
            }
            let tid = if t == nt { -1 } else { t as i32 };
            let m = &marks[t];
            // bytes at positions below x
            let mut pre = Vec::with_capacity(m.len() + 1);
            pre.push(0u64);
            for &(_, n) in m {
                pre.push(pre.last().unwrap() + n);
            }
            let below = |x: u64| pre[m.partition_point(|e| e.0 < x)];
            let (h, tl) = self.margins(tid);
            let mut push = |ks: u64, ke: u64| {
                let (lo, hi) = (ks.saturating_sub(h), ke.saturating_add(tl));
                let (bytes, own) = if m.is_empty() { (self.tbytes[t], self.tbytes[t]) } else { (below(hi) - below(lo), below(ke) - below(ks)) };
                jobs.push(Job { tid, ks, ke, lo, hi, bytes, own, stream: bytes > stream_at });
            };
            let mut s = 0u64;
            if tid >= 0 {
                for (i, &(c, _)) in m.iter().enumerate() {
                    if c <= s || pre[i] - below(s) < target {
                        continue;
                    }
                    // a cut where the halo and tail around it are at most a quarter of the job before it (a part of
                    // the genome too dense for that is better streamed: markdup is slow on deep piles, and
                    // halos would run it there again)
                    let halo = below(c.saturating_add(tl)) - below(c.saturating_sub(h));
                    if test.is_some() || halo * 4 <= pre[i] - below(s) {
                        push(s, c);
                        s = c;
                    }
                }
            }
            push(s, u64::MAX);
        }
        // neighbouring streamed jobs of a target as one: a stream runs alone, and halos would only add work
        let mut out: Vec<Job> = Vec::with_capacity(jobs.len());
        for j in jobs {
            if let Some(l) = out.last_mut()
                && l.stream
                && j.stream
                && l.tid == j.tid
            {
                l.bytes += j.bytes;
                l.own += j.own;
                l.ke = j.ke;
                l.hi = j.hi;
                continue;
            }
            out.push(j);
        }
        out
    }

    /// A job's records in sort's order, with whether each is the job's own.
    fn records<'a>(&'a self, j: &'a Job) -> impl Iterator<Item = (Record, bool)> + 'a {
        Merge::new(self, j.tid, j.lo, j.hi).map(move |b| {
            let p1 = pos1(b.pos);
            (b, j.ks <= p1 && p1 < j.ke)
        })
    }
}

/// Buffers of the jobs' output, given back by the writer: malloc keeps large blocks it frees resident (macOS), so
/// they are reused rather than freed. At most `max` are kept.
struct Pool<T> {
    v: std::sync::Mutex<Vec<T>>,
    max: usize,
}

impl<T> Pool<T> {
    fn take(&self) -> Option<T> {
        self.v.lock().unwrap_or_else(|e| e.into_inner()).pop()
    }

    fn give(&self, t: T) {
        let mut v = self.v.lock().unwrap_or_else(|e| e.into_inner());
        if v.len() < self.max {
            v.push(t);
        }
    }
}

/// markdup's input when it cannot run in parts: every target's records in order, in batches. The merge borrows the
/// Part, which the stream owns (freed after the merge).
struct PartStream {
    merge: Option<Merge<'static>>,
    part: *mut Part,
    /// the next target (the last: unplaced reads)
    t: usize,
}

// SAFETY: the Part is owned by the stream alone (no other pointer to it), and Part and Merge are Send.
unsafe impl Send for PartStream {}

impl PartStream {
    fn new(part: Box<Part>) -> PartStream {
        PartStream { merge: None, part: Box::into_raw(part), t: 0 }
    }

    fn next_batch(&mut self) -> Option<Vec<Record>> {
        // SAFETY: freed only in drop, after the merge that borrows it
        let part: &'static Part = unsafe { &*self.part };
        let nt = part.lens.len();
        loop {
            if let Some(m) = self.merge.as_mut() {
                let v: Vec<Record> = m.by_ref().take(BATCH).collect();
                if !v.is_empty() {
                    return Some(v);
                }
                self.merge = None;
            }
            while self.t <= nt && part.tbytes[self.t] == 0 {
                self.t += 1;
            }
            if self.t > nt {
                return None;
            }
            let tid = if self.t == nt { -1 } else { self.t as i32 };
            self.merge = Some(Merge::new(part, tid, 0, u64::MAX));
            self.t += 1;
        }
    }
}

impl Drop for PartStream {
    fn drop(&mut self) {
        self.merge = None;
        // SAFETY: from Box::into_raw in new, and nothing borrows it any more
        drop(unsafe { Box::from_raw(self.part) });
    }
}

struct Sched {
    /// the next normal job to start (an index into the normal jobs)
    next: usize,
    results: Vec<Option<Result<crate::markdup::RangeOut, ()>>>,
    /// bytes of the normal jobs started and not yet written
    inflight: u64,
    failed: bool,
    /// time spent in loading+sorting, markdup runs (ns, summed over threads)
    t_load: u64,
    t_md: u64,
}

/// A streamed job's output: pieces, then the end (its stats in the last piece).
enum Streamed {
    Out(crate::markdup::RangeOut),
    End(Result<crate::markdup::RangeOut, ()>),
}

/// markdup over the partitioned input on `threads`, written in order to `out`; the stats summed.
pub fn run_parallel(
    part: Part,
    md: &crate::markdup::ParMd,
    out: &mut IdxBamOut,
    md_threads: usize,
) -> (Result<(), ()>, Vec<crate::markdup::Stats>, i64, i64) {
    let t0 = std::time::Instant::now();
    let times = std::env::var_os("SAMTOOLS_RS_SORTMD_TIMES").is_some();
    let threads = part.threads.max(md_threads).max(1);
    let jobs = part.jobs(threads);
    let n = jobs.len();
    let cap = part.inflight_cap();
    let normal: Vec<usize> = (0..n).filter(|&j| !jobs[j].stream).collect();
    let streamed: Vec<usize> = (0..n).filter(|&j| jobs[j].stream).collect();
    let mut stream_rx: Vec<Option<std::sync::mpsc::Receiver<Streamed>>> = (0..n).map(|_| None).collect();
    let mut stream_tx = Vec::new();
    for &j in &streamed {
        let (tx, rx) = sync_channel::<Streamed>(2);
        stream_rx[j] = Some(rx);
        stream_tx.push((j, tx));
    }
    let sched = std::sync::Mutex::new(Sched {
        next: 0,
        results: (0..n).map(|_| None).collect(),
        inflight: 0,
        failed: false,
        t_load: 0,
        t_md: 0,
    });
    let cv = std::sync::Condvar::new();
    let outs: Pool<crate::markdup::RangeOut> = Pool { v: std::sync::Mutex::new(Vec::new()), max: threads + 2 };
    let pieces: Pool<crate::markdup::RangeOut> = Pool { v: std::sync::Mutex::new(Vec::new()), max: 4 };
    let empty_out = || crate::markdup::RangeOut { bam: Vec::new(), idx: Vec::new(), stats: Vec::new(), warn_bc: 0, warn_opt: 0 };
    let (outs, pieces) = (&outs, &pieces);
    let mut stats = vec![crate::markdup::Stats::default(); md.num_stats()];
    let (mut wb, mut wo) = (0i64, 0i64);
    let mut ret = Ok(());
    let (mut t_write, mut t_wait_stream) = (std::time::Duration::ZERO, std::time::Duration::ZERO);
    let lock = || sched.lock().unwrap_or_else(|e| e.into_inner());
    let part = &part;
    let jobs = &jobs;
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| {
                loop {
                    let j = {
                        let mut g = lock();
                        loop {
                            if g.failed || g.next == normal.len() {
                                return;
                            }
                            let j = normal[g.next];
                            // within the cap; the next job alone always, so that the writer is never stuck
                            if g.inflight == 0 || g.inflight + jobs[j].bytes <= cap {
                                g.next += 1;
                                g.inflight += jobs[j].bytes;
                                break j;
                            }
                            g = cv.wait(g).unwrap_or_else(|e| e.into_inner());
                        }
                    };
                    let ts = thread_cpu_ns();
                    let mut o = outs.take().unwrap_or_else(empty_out);
                    o.bam.reserve(jobs[j].own as usize);
                    let r = md.run(part.records(&jobs[j]), o, None);
                    let tm = thread_cpu_ns() - ts;
                    let mut g = lock();
                    g.t_md += tm;
                    if r.is_err() {
                        g.failed = true;
                    }
                    g.results[j] = Some(r);
                    cv.notify_all();
                }
            });
        }
        // streamed jobs in order on a thread of their own, each piece taken by the writer when it gets there
        sc.spawn(|| {
            for (j, tx) in stream_tx {
                let job = &jobs[j];
                let mut send = |o: &mut crate::markdup::RangeOut| {
                    let mut piece = pieces.take().unwrap_or_else(empty_out);
                    std::mem::swap(&mut piece.bam, &mut o.bam);
                    std::mem::swap(&mut piece.idx, &mut o.idx);
                    o.bam.clear();
                    o.idx.clear();
                    tx.send(Streamed::Out(piece)).map_err(|_| ())
                };
                // the merge on a thread of its own, its records handed over in batches
                let (btx, brx) = sync_channel::<Vec<(Record, bool)>>(4);
                let c0 = thread_cpu_ns();
                let (r, cm) = std::thread::scope(|ss| {
                    let h = ss.spawn(move || {
                        let c0 = thread_cpu_ns();
                        let mut it = part.records(job);
                        loop {
                            let v: Vec<(Record, bool)> = it.by_ref().take(BATCH).collect();
                            if v.is_empty() || btx.send(v).is_err() {
                                return thread_cpu_ns() - c0;
                            }
                        }
                    });
                    let r = md.run(brx.iter().flatten(), empty_out(), Some(&mut send));
                    drop(brx);
                    (r, h.join().unwrap_or(0))
                });
                lock().t_load += cm + thread_cpu_ns() - c0;
                let bad = r.is_err();
                if tx.send(Streamed::End(r)).is_err() || bad {
                    return;
                }
            }
        });
        // the writer: jobs in order
        let mut write = |ro: &crate::markdup::RangeOut| -> Result<(), ()> {
            let mut at = 0usize;
            for &(tid, beg, end, mapped, len) in &ro.idx {
                if out.write_raw(&ro.bam[at..at + len as usize], tid, beg, end, mapped).is_err() {
                    eprintln!("samtools markdup: error, writing output failed on final write.\n");
                    return Err(());
                }
                at += len as usize;
            }
            Ok(())
        };
        for j in 0..n {
            let r = if let Some(rx) = stream_rx[j].take() {
                loop {
                    let tw = std::time::Instant::now();
                    let piece = rx.recv();
                    t_wait_stream += tw.elapsed();
                    let tw = std::time::Instant::now();
                    match piece {
                        Ok(Streamed::Out(o)) => {
                            let r = write(&o);
                            pieces.give(o);
                            t_write += tw.elapsed();
                            if r.is_err() {
                                break Err(());
                            }
                        }
                        Ok(Streamed::End(r)) => break r,
                        Err(_) => break Err(()),
                    }
                }
            } else {
                let mut g = lock();
                loop {
                    if let Some(r) = g.results[j].take() {
                        break r;
                    }
                    if g.failed {
                        break Err(());
                    }
                    g = cv.wait(g).unwrap_or_else(|e| e.into_inner());
                }
            };
            let tw = std::time::Instant::now();
            match r {
                Ok(ro) => {
                    for (a, b) in stats.iter_mut().zip(&ro.stats) {
                        a.add(b);
                    }
                    wb += ro.warn_bc;
                    wo += ro.warn_opt;
                    if write(&ro).is_err() {
                        ret = Err(());
                    }
                    if !jobs[j].stream {
                        outs.give(ro);
                    }
                }
                Err(()) => ret = Err(()),
            }
            t_write += tw.elapsed();
            if !jobs[j].stream {
                lock().inflight -= jobs[j].bytes;
                cv.notify_all();
            }
            if times && (j % (n / 20).max(1) == 0 || jobs[j].stream) {
                let g = lock();
                eprintln!(
                    "[sort-markdup] job {j} tid {} {}MB{} written at {:.2}s: in flight {} MB, next {}, peak {} MB",
                    jobs[j].tid,
                    jobs[j].bytes >> 20,
                    if jobs[j].stream { " streamed" } else { "" },
                    t0.elapsed().as_secs_f64(),
                    g.inflight >> 20,
                    g.next,
                    peak_mb()
                );
            }
            if ret.is_err() {
                lock().failed = true;
                cv.notify_all();
                break;
            }
        }
        // a streamed job's thread waiting to send stops when its receiver goes
        stream_rx.clear();
    });
    if std::env::var_os("SAMTOOLS_RS_SORTMD_TIMES").is_some() {
        let g = lock();
        eprintln!(
            "[sort-markdup] {} jobs ({} streamed) on {}+1 threads, cap {} MB: streams {:.2}s CPU, others {:.2}s CPU, ordered write {:.2}s, waiting for streams {:.2}s, wall {:.2}s",
            n,
            streamed.len(),
            threads,
            cap >> 20,
            g.t_load as f64 / 1e9,
            g.t_md as f64 / 1e9,
            t_write.as_secs_f64(),
            t_wait_stream.as_secs_f64(),
            t0.elapsed().as_secs_f64()
        );
        let st: Vec<String> = streamed.iter().map(|&j| format!("{}:{}MB", jobs[j].tid, jobs[j].bytes >> 20)).collect();
        eprintln!("[sort-markdup] streamed: {}; peak {} MB", st.join(" "), peak_mb());
    }
    (ret, stats, wb, wo)
}
