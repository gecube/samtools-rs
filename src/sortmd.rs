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
                Ok(Msg::Part(p)) => {
                    let jobs = p.jobs();
                    self.stream = Some(PartStream { part: p, jobs, next: 0 });
                }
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

/// markdup's BAM output in sort-markdup: records written one by one as bam_write1 writes them, the index (if asked
/// for) built on the fly.
pub struct IdxBamOut {
    w: BgzfOut,
    buf: Vec<u8>,
    idx: Option<OnTheFly>,
}

impl IdxBamOut {
    pub fn open(file: &str, level: Option<u8>, threads: usize, idx: Option<String>) -> std::io::Result<IdxBamOut> {
        let mut w = BgzfOut::new(open_out(Some(file))?, level, threads);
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
// sort: the input is partitioned by genomic bucket ("fine" buckets of 2^FSHIFT positions per target, unmapped last),
// each bucket's records kept in input order (in memory, and in compressed segments of temporary files when -m is
// reached, at the same points sort would spill). Sort's output is the stable sort of the input by (tid as unsigned,
// pos+1, strand): its radix sort is stable and its merge heap breaks ties by file/block index then record index.
// Buckets are disjoint key ranges, so sorting each bucket stably and concatenating them gives the same order.
//
// markdup: a read's duplicate decision depends only on reads with an equal key (same unclipped coordinate), at most
// 2*D apart in POS (D = key_reach, per target), and on whether they are still in markdup's read buffer, which is
// FIFO with a head-of-line rule (a read leaves when every read before it has: pos-key + max_length <= current POS):
// that depends only on reads 2*D further back. So a run over [S-4D, E+2D) decides the reads of [S, E) exactly as
// the whole stream does; its other reads (halo, tail) are run but neither written nor counted.

const FSHIFT: u32 = 14;
/// Per record, the fixed fields in a partition buffer.
const SER_HDR: usize = 4 + 4 + 8 + 2 + 1 + 2 + 1 + 2 + 4 + 4 + 4 + 8 + 8;

fn ser(b: &Record, o: &mut Vec<u8>) {
    o.extend_from_slice(&(b.data.len() as u32).to_le_bytes());
    o.extend_from_slice(&b.tid.to_le_bytes());
    o.extend_from_slice(&b.pos.to_le_bytes());
    o.extend_from_slice(&b.bin.to_le_bytes());
    o.push(b.qual);
    o.extend_from_slice(&b.l_qname.to_le_bytes());
    o.push(b.l_extranul);
    o.extend_from_slice(&b.flag.to_le_bytes());
    o.extend_from_slice(&b.n_cigar.to_le_bytes());
    o.extend_from_slice(&b.l_qseq.to_le_bytes());
    o.extend_from_slice(&b.mtid.to_le_bytes());
    o.extend_from_slice(&b.mpos.to_le_bytes());
    o.extend_from_slice(&b.isize.to_le_bytes());
    o.extend_from_slice(&b.data);
}

fn deser_all(buf: &[u8], out: &mut Vec<Record>) {
    let mut i = 0;
    let u32a = |a: &[u8], o: usize| u32::from_le_bytes(a[o..o + 4].try_into().unwrap());
    let u16a = |a: &[u8], o: usize| u16::from_le_bytes(a[o..o + 2].try_into().unwrap());
    let i64a = |a: &[u8], o: usize| i64::from_le_bytes(a[o..o + 8].try_into().unwrap());
    while i < buf.len() {
        let h = &buf[i..i + SER_HDR];
        let n = u32a(h, 0) as usize;
        out.push(Record {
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
        });
        i += SER_HDR + n;
    }
}

struct Spill {
    file: std::fs::File,
    /// (fine bucket, offset, compressed length, length) of each piece, by fine bucket
    segs: Vec<(u32, u64, u64, u64)>,
}

/// sort's input partitioned by bucket (see above), handed to markdup.
pub struct Part {
    lens: Vec<u32>,
    /// per target, its first fine bucket; fstart[n_targets] is the unmapped one
    fstart: Vec<usize>,
    spills: Vec<Spill>,
    /// the records since the last spill, serialized one after another (reserved once at -m's size, as sort's
    /// buffer), and (fine bucket, offset) of each
    arena: Vec<u8>,
    recs: Vec<(u32, u64)>,
    max_mem: usize,
    /// after the input: the offsets in arena of each fine bucket's records, rem_off[rem_start[f]..rem_start[f+1]]
    rem_start: Vec<usize>,
    rem_off: Vec<u64>,
    bytes: Vec<u64>,
    reach: Vec<i64>,
    /// every unplaced record (tid -1) has pos -1, is unmapped and not reverse: their order is the input's, none is examined
    unmapped_stream: bool,
    threads: usize,
    paths: Vec<String>,
    /// what samtools sort would have: temporary files (after consolidation) and in-memory blocks at the end
    pub c_files: usize,
    pub c_blocks: usize,
}

impl Drop for Part {
    fn drop(&mut self) {
        for p in &self.paths {
            let _ = std::fs::remove_file(p);
        }
    }
}

fn inflate(src: &[u8], n: usize) -> Vec<u8> {
    let mut d = libdeflater::Decompressor::new();
    let mut out = vec![0u8; n];
    if n > 0 {
        d.deflate_decompress(src, &mut out).expect("temporary file");
    }
    out
}

fn deflate1(src: &[u8]) -> Vec<u8> {
    let mut c = libdeflater::Compressor::new(libdeflater::CompressionLvl::new(1).unwrap());
    let mut out = vec![0u8; c.deflate_compress_bound(src.len())];
    let n = c.deflate_compress(src, &mut out).expect("deflate");
    out.truncate(n);
    out
}

/// The length of the serialized record at `o`.
#[inline]
fn rec_len(a: &[u8], o: usize) -> usize {
    SER_HDR + u32::from_le_bytes(a[o..o + 4].try_into().unwrap()) as usize
}

impl Part {
    /// The records in the arena by fine bucket (a counting sort; input order kept within a bucket): the start of each
    /// bucket's run in the offsets, and the offsets.
    fn by_fine(&self) -> (Vec<usize>, Vec<u64>) {
        let nf = self.bytes.len();
        let mut start = vec![0usize; nf + 1];
        for &(f, _) in &self.recs {
            start[f as usize + 1] += 1;
        }
        for f in 0..nf {
            start[f + 1] += start[f];
        }
        let mut fill = start.clone();
        let mut offs = vec![0u64; self.recs.len()];
        for &(f, o) in &self.recs {
            offs[fill[f as usize]] = o;
            fill[f as usize] += 1;
        }
        (start, offs)
    }

    fn fine_of(&self, tid: i32, pos: i64) -> usize {
        if tid < 0 || tid as usize >= self.lens.len() {
            return self.fstart[self.lens.len()];
        }
        let t = tid as usize;
        let n = self.fstart[t + 1] - self.fstart[t];
        self.fstart[t] + ((((pos + 1).max(0) as u64) >> FSHIFT) as usize).min(n - 1)
    }

    /// Writes every bucket's records so far to a new temporary file, compressed on `threads`.
    fn spill(&mut self, prefix: &str, n: usize) -> Result<(), String> {
        use std::io::Write;
        let mut path = String::new();
        let mut f = None;
        for tries in 0..=1000 {
            path = if tries > 0 { format!("{prefix}.smd{n:04}-{tries:03}.tmp") } else { format!("{prefix}.smd{n:04}.tmp") };
            match std::fs::OpenOptions::new().read(true).write(true).create_new(true).open(&path) {
                Ok(x) => {
                    f = Some(x);
                    break;
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(format!("failed to create temporary file: {e}")),
            }
        }
        let mut f = f.ok_or_else(|| "failed to create temporary file".to_string())?;
        self.paths.push(path.clone());
        // the records grouped by fine bucket (in input order within each), in pieces of about 1 MiB compressed on
        // the threads (one bucket can hold most of the data)
        const PIECE: usize = 1 << 20;
        let (start, offs) = self.by_fine();
        let mut items: Vec<(usize, usize, usize)> = Vec::new();
        for f in 0..start.len() - 1 {
            let (mut k, z) = (start[f], start[f + 1]);
            while k < z {
                let a = k;
                let mut n = 0;
                while k < z && (n == 0 || n < PIECE) {
                    n += rec_len(&self.arena, offs[k] as usize);
                    k += 1;
                }
                items.push((f, a, k));
            }
        }
        let next = std::sync::atomic::AtomicUsize::new(0);
        let arena = &self.arena;
        let offs_r = &offs;
        let items_r = &items;
        let mut comp: Vec<(usize, usize, Vec<u8>)> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..self.threads.max(1))
                .map(|_| {
                    sc.spawn(|| {
                        let mut v = Vec::new();
                        loop {
                            let k = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let Some(&(_, a, z)) = items_r.get(k) else { break };
                            let mut buf = Vec::new();
                            for &o in &offs_r[a..z] {
                                let o = o as usize;
                                buf.extend_from_slice(&arena[o..o + rec_len(arena, o)]);
                            }
                            v.push((k, buf.len(), deflate1(&buf)));
                        }
                        v
                    })
                })
                .collect();
            hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
        });
        comp.sort_unstable_by_key(|x| x.0);
        let mut segs = Vec::with_capacity(items.len());
        let mut off = 0u64;
        let mut w = std::io::BufWriter::with_capacity(1 << 20, &mut f);
        for (k, ulen, z) in comp {
            let i = items[k].0;
            w.write_all(&z).map_err(|e| format!("failed to write temporary file \"{path}\": {e}"))?;
            segs.push((i as u32, off, z.len() as u64, ulen as u64));
            off += z.len() as u64;
        }
        w.flush().map_err(|e| format!("failed to write temporary file \"{path}\": {e}"))?;
        drop(w);
        self.arena.clear();
        self.recs.clear();
        self.spills.push(Spill { file: f, segs });
        Ok(())
    }

    /// The bytes of fine bucket `fine` in spills s0..s1 (and memory), in input order.
    fn load_fine(&self, fine: usize, s0: usize, s1: usize, with_mem: bool, out: &mut Vec<Record>) {
        use std::os::unix::fs::FileExt;
        for sp in &self.spills[s0..s1] {
            let k0 = sp.segs.partition_point(|s| (s.0 as usize) < fine);
            let mut k = k0;
            let mut buf = Vec::new();
            while k < sp.segs.len() && sp.segs[k].0 as usize == fine {
                k += 1;
            }
            if k > k0 {
                let (a, z) = (sp.segs[k0].1, sp.segs[k - 1].1 + sp.segs[k - 1].2);
                let mut zb = vec![0u8; (z - a) as usize];
                sp.file.read_exact_at(&mut zb, a).expect("temporary file");
                for &(_, off, clen, ulen) in &sp.segs[k0..k] {
                    let o = (off - a) as usize;
                    buf.extend_from_slice(&inflate(&zb[o..o + clen as usize], ulen as usize));
                }
                deser_all(&buf, out);
            }
        }
        if with_mem && fine + 1 < self.rem_start.len() {
            for &o in &self.rem_off[self.rem_start[fine]..self.rem_start[fine + 1]] {
                let o = o as usize;
                deser_all(&self.arena[o..o + rec_len(&self.arena, o)], out);
            }
        }
    }
}

/// sort's input loop for the parallel form: every record into its bucket, spilled where sort would spill.
pub fn partition(
    read: &mut dyn FnMut(&mut Record) -> Result<bool, ReadErr>,
    h: &Header,
    max_mem: usize,
    n_threads: usize,
    prefix: &str,
) -> Result<Box<Part>, String> {
    let lens = h.lens.clone();
    let mut fstart = Vec::with_capacity(lens.len() + 1);
    let mut nf = 0usize;
    for &l in &lens {
        fstart.push(nf);
        nf += ((l as u64 + 1) >> FSHIFT) as usize + 1;
    }
    fstart.push(nf);
    nf += 1;
    let mut p = Box::new(Part {
        reach: vec![0; lens.len()],
        lens,
        fstart,
        spills: Vec::new(),
        arena: Vec::new(),
        recs: Vec::new(),
        max_mem,
        rem_start: Vec::new(),
        rem_off: Vec::new(),
        bytes: vec![0; nf],
        unmapped_stream: true,
        threads: n_threads.max(1),
        paths: Vec::new(),
        c_files: 0,
        c_blocks: 0,
    });
    let (mut mem_off, mut chunk_n, mut n_big) = (0usize, 0usize, 0usize);
    let t0 = std::time::Instant::now();
    let mut t_spill = std::time::Duration::ZERO;
    let mut b = Record::default();
    loop {
        match read(&mut b) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => return Err("truncated file. Aborting".into()),
        }
        let f = p.fine_of(b.tid, b.pos);
        if p.arena.capacity() == 0 {
            // sort's buffer: -m per thread, and room for the record that fills it
            p.arena.reserve_exact(p.max_mem + (1 << 20));
        }
        let at = p.arena.len();
        ser(&b, &mut p.arena);
        p.recs.push((f as u32, at as u64));
        p.bytes[f] += (p.arena.len() - at) as u64;
        if b.tid >= 0 && (b.tid as usize) < p.reach.len() {
            let r = crate::markdup::key_reach(&b);
            let t = &mut p.reach[b.tid as usize];
            if r > *t {
                *t = r;
            }
        } else if b.pos != -1 || b.flag & BAM_FUNMAP == 0 || b.flag & crate::bam::BAM_FREVERSE != 0 {
            p.unmapped_stream = false;
        }
        // bam_sort_core_ext's memory accounting, and its temporary files (with consolidation) for the message
        let need = 80 + b.data.len();
        let mem_full = mem_off + need >= max_mem;
        if !mem_full {
            mem_off = (mem_off + need + 7) & !7;
        }
        chunk_n += 1;
        if mem_full {
            let n = p.spills.len();
            let ts = std::time::Instant::now();
            p.spill(prefix, n)?;
            t_spill += ts.elapsed();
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
    if std::env::var_os("SAMTOOLS_RS_SORTMD_TIMES").is_some() {
        eprintln!(
            "[sort-markdup] partition: {:.2}s, of which {} spills {:.2}s",
            t0.elapsed().as_secs_f64(),
            p.spills.len(),
            t_spill.as_secs_f64()
        );
    }
    let (rs, ro) = p.by_fine();
    p.rem_start = rs;
    p.rem_off = ro;
    p.recs = Vec::new();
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

#[derive(Clone)]
enum Job {
    /// Fine buckets f0..f1 of target tid; its reads have s <= pos < e.
    Region { tid: i32, f0: usize, f1: usize, s: i64, e: i64 },
    /// Unplaced reads of spills s0..s1 (and those in memory), in input order.
    Unmapped { s0: usize, s1: usize, mem: bool },
}

fn sort_key(b: &Record) -> (u32, u64, bool) {
    (b.tid as u32, (b.pos + 1) as u64 & (u64::MAX >> 1), b.flag & crate::bam::BAM_FREVERSE != 0)
}

impl Part {
    fn jobs(&self) -> Vec<Job> {
        let total: u64 = self.bytes.iter().sum();
        let mut target = (total / (self.threads as u64 * 16)).clamp(4 << 20, 64 << 20);
        // SAMTOOLS_RS_SORTMD_JOB: the bytes per job (tests: small jobs put many boundaries in the data)
        if let Some(v) = std::env::var_os("SAMTOOLS_RS_SORTMD_JOB").and_then(|v| v.into_string().ok()?.parse().ok()) {
            target = v;
        }
        let mut jobs = Vec::new();
        for t in 0..self.lens.len() {
            let (a, z) = (self.fstart[t], self.fstart[t + 1]);
            let mut f0 = a;
            let mut acc = 0u64;
            for f in a..z {
                acc += self.bytes[f];
                if acc >= target || f + 1 == z {
                    if acc > 0 {
                        let s = (((f0 - a) as i64) << FSHIFT) - 1;
                        let e = if f + 1 == z { i64::MAX } else { (((f + 1 - a) as i64) << FSHIFT) - 1 };
                        jobs.push(Job::Region { tid: t as i32, f0, f1: f + 1, s, e });
                    }
                    f0 = f + 1;
                    acc = 0;
                }
            }
        }
        let u = self.fstart[self.lens.len()];
        if self.bytes[u] > 0 {
            if self.unmapped_stream {
                for s in 0..self.spills.len() {
                    jobs.push(Job::Unmapped { s0: s, s1: s + 1, mem: false });
                }
                jobs.push(Job::Unmapped { s0: 0, s1: 0, mem: true });
            } else {
                jobs.push(Job::Region { tid: -1, f0: u, f1: u + 1, s: i64::MIN, e: i64::MAX });
            }
        }
        jobs
    }

    /// A job's records in sort's order.
    fn load(&self, j: &Job) -> Vec<Record> {
        let mut v = Vec::new();
        match *j {
            Job::Region { f0, f1, .. } => {
                for f in f0..f1 {
                    self.load_fine(f, 0, self.spills.len(), true, &mut v);
                }
                v.sort_by_key(sort_key);
            }
            Job::Unmapped { s0, s1, mem } => self.load_fine(self.fstart[self.lens.len()], s0, s1, mem, &mut v),
        }
        v
    }

    /// (halo, tail) reach of a job's target: 4D and 2D, with a margin.
    fn margins(&self, tid: i32) -> (i64, i64) {
        let d = if tid >= 0 { self.reach[tid as usize] } else { 0 };
        (d.saturating_mul(4).saturating_add(4), d.saturating_mul(2).saturating_add(4))
    }
}

/// markdup's input when it cannot run in parts: the jobs' records in order.
struct PartStream {
    part: Box<Part>,
    jobs: Vec<Job>,
    next: usize,
}

impl PartStream {
    fn next_batch(&mut self) -> Option<Vec<Record>> {
        while self.next < self.jobs.len() {
            let v = self.part.load(&self.jobs[self.next]);
            self.next += 1;
            if !v.is_empty() {
                return Some(v);
            }
        }
        None
    }
}

struct Sorted {
    own: Option<Vec<Record>>,
    head: Option<std::sync::Arc<Vec<Record>>>,
    tail: Option<std::sync::Arc<Vec<Record>>>,
}

struct Sched {
    next_sort: usize,
    sorted: Vec<Option<Sorted>>,
    next_md: usize,
    results: Vec<Option<Result<crate::markdup::RangeOut, ()>>>,
    next_write: usize,
    failed: bool,
    /// time spent in loading+sorting, markdup runs (ns, summed over threads)
    t_sort: u64,
    t_md: u64,
}

fn job_tid(j: &Job) -> Option<i32> {
    match *j {
        Job::Region { tid, .. } if tid >= 0 => Some(tid),
        _ => None,
    }
}

fn job_se(j: &Job) -> (i64, i64) {
    match *j {
        Job::Region { s, e, .. } => (s, e),
        _ => (i64::MIN, i64::MAX),
    }
}

/// Jobs before and after `j` whose reads its run needs (halo, tail), as index ranges.
fn neighbours(part: &Part, jobs: &[Job], j: usize) -> (std::ops::Range<usize>, std::ops::Range<usize>) {
    let Some(t) = job_tid(&jobs[j]) else { return (j..j, j + 1..j + 1) };
    let (h, tl) = part.margins(t);
    let (s, e) = job_se(&jobs[j]);
    let mut a = j;
    while a > 0 && job_tid(&jobs[a - 1]) == Some(t) && job_se(&jobs[a - 1]).1 > s.saturating_sub(h) {
        a -= 1;
    }
    let mut z = j + 1;
    while z < jobs.len() && job_tid(&jobs[z]) == Some(t) && job_se(&jobs[z]).0 < e.saturating_add(tl) {
        z += 1;
    }
    (a..j, j + 1..z)
}

/// markdup over the partitioned input on `threads`, written in order to `out`; the stats summed.
pub fn run_parallel(
    part: Part,
    md: &crate::markdup::ParMd,
    out: &mut IdxBamOut,
    md_threads: usize,
) -> (Result<(), ()>, Vec<crate::markdup::Stats>, i64, i64) {
    let t0 = std::time::Instant::now();
    let jobs = part.jobs();
    let n = jobs.len();
    let threads = part.threads.max(md_threads).max(1);
    let nb: Vec<(std::ops::Range<usize>, std::ops::Range<usize>)> = (0..n).map(|j| neighbours(&part, &jobs, j)).collect();
    let mut need_head = vec![false; n];
    let mut need_tail = vec![false; n];
    for (h, t) in &nb {
        for k in h.clone() {
            need_tail[k] = true;
        }
        for k in t.clone() {
            need_head[k] = true;
        }
    }
    let look = nb.iter().enumerate().map(|(j, (_, t))| t.end - j).max().unwrap_or(1);
    let window = threads + 2 + look;
    let sched = std::sync::Mutex::new(Sched {
        next_sort: 0,
        sorted: (0..n).map(|_| None).collect(),
        next_md: 0,
        results: (0..n).map(|_| None).collect(),
        next_write: 0,
        failed: false,
        t_sort: 0,
        t_md: 0,
    });
    let cv = std::sync::Condvar::new();
    let mut stats = vec![crate::markdup::Stats::default(); md.num_stats()];
    let (mut wb, mut wo) = (0i64, 0i64);
    let mut ret = Ok(());
    let mut t_write = std::time::Duration::ZERO;
    let lock = || sched.lock().unwrap_or_else(|e| e.into_inner());
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| {
                let mut g = lock();
                loop {
                    if g.failed || (g.next_md == n) {
                        return;
                    }
                    let j = g.next_md;
                    let ready = g.sorted[j].is_some() && nb[j].0.clone().chain(nb[j].1.clone()).all(|k| g.sorted[k].is_some());
                    if ready {
                        g.next_md += 1;
                        let own = g.sorted[j].as_mut().unwrap().own.take().unwrap();
                        let halo: Vec<_> = nb[j].0.clone().filter_map(|k| g.sorted[k].as_ref().unwrap().tail.clone()).collect();
                        let tail: Vec<_> = nb[j].1.clone().filter_map(|k| g.sorted[k].as_ref().unwrap().head.clone()).collect();
                        // nothing later needs this job's head part; tails no later job reaches can go
                        g.sorted[j].as_mut().unwrap().head = None;
                        if j + 1 < n {
                            for k in nb[j].0.start..nb[j + 1].0.start.min(j + 1) {
                                if let Some(s) = g.sorted[k].as_mut() {
                                    s.tail = None;
                                }
                            }
                        }
                        drop(g);
                        let ts = std::time::Instant::now();
                        let (s, e) = job_se(&jobs[j]);
                        let (h, tl) = job_tid(&jobs[j]).map(|t| part.margins(t)).unwrap_or((0, 0));
                        let mut recs: Vec<Record> = Vec::new();
                        for a in &halo {
                            recs.extend(a.iter().filter(|b| b.pos >= s.saturating_sub(h)).cloned());
                        }
                        let lo = recs.len();
                        recs.extend(own);
                        let hi = recs.len();
                        for a in &tail {
                            recs.extend(a.iter().filter(|b| b.pos < e.saturating_add(tl)).cloned());
                        }
                        drop((halo, tail));
                        let r = md.run(recs, lo..hi);
                        let dt = ts.elapsed().as_nanos() as u64;
                        g = lock();
                        g.t_md += dt;
                        if r.is_err() {
                            g.failed = true;
                        }
                        g.results[j] = Some(r);
                        cv.notify_all();
                        continue;
                    }
                    if g.next_sort < n && g.next_sort < g.next_write + window {
                        let j = g.next_sort;
                        g.next_sort += 1;
                        drop(g);
                        let ts = std::time::Instant::now();
                        let own = part.load(&jobs[j]);
                        let (s, e) = job_se(&jobs[j]);
                        let (h, tl) = job_tid(&jobs[j]).map(|t| part.margins(t)).unwrap_or((0, 0));
                        let head = need_head[j]
                            .then(|| std::sync::Arc::new(own.iter().take_while(|b| b.pos < s.saturating_add(tl)).cloned().collect()));
                        let tail = need_tail[j].then(|| {
                            let k = own.partition_point(|b| b.pos < e.saturating_sub(h));
                            std::sync::Arc::new(own[k..].to_vec())
                        });
                        let dt = ts.elapsed().as_nanos() as u64;
                        g = lock();
                        g.t_sort += dt;
                        g.sorted[j] = Some(Sorted { own: Some(own), head, tail });
                        cv.notify_all();
                        continue;
                    }
                    g = cv.wait(g).unwrap_or_else(|e| e.into_inner());
                }
            });
        }
        // the writer: results in job order
        for j in 0..n {
            let r = {
                let mut g = lock();
                loop {
                    if let Some(r) = g.results[j].take() {
                        g.next_write = j + 1;
                        g.sorted[j] = g.sorted[j].take().filter(|s| s.tail.is_some()).map(|mut s| {
                            s.own = None;
                            s
                        });
                        cv.notify_all();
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
                    let mut at = 0usize;
                    for &(tid, beg, end, mapped, len) in &ro.idx {
                        if out.write_raw(&ro.bam[at..at + len as usize], tid, beg, end, mapped).is_err() {
                            eprintln!("samtools markdup: error, writing output failed on final write.\n");
                            ret = Err(());
                            break;
                        }
                        at += len as usize;
                    }
                }
                Err(()) => ret = Err(()),
            }
            t_write += tw.elapsed();
            if ret.is_err() {
                lock().failed = true;
                cv.notify_all();
                break;
            }
        }
    });
    if std::env::var_os("SAMTOOLS_RS_SORTMD_TIMES").is_some() {
        let g = lock();
        eprintln!(
            "[sort-markdup] {} jobs on {} threads: load+sort {:.2}s, markdup+encode {:.2}s (thread time), ordered write {:.2}s, wall {:.2}s",
            n,
            threads,
            g.t_sort as f64 / 1e9,
            g.t_md as f64 / 1e9,
            t_write.as_secs_f64(),
            t0.elapsed().as_secs_f64()
        );
    }
    (ret, stats, wb, wo)
}
