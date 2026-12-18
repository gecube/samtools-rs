//! A multithreaded BGZF reader in the manner of htslib's bgzf_mt_reader: one thread reads the compressed blocks in
//! batches, the -@ threads inflate them with libdeflate, and the caller takes the batches in order. It keeps many
//! blocks in flight, so the reading thread rarely waits, and it hands out each block's data without copying.
//!
//! Behaves as noodles' MultithreadedReader as far as hts::Bgzf sees it: a block header cut short at the end of
//! the data reads as the end; a block cut short in its data is an UnexpectedEof error; position() is the
//! compressed offset after the current block and virtual_position() that of the next byte.

use std::collections::BTreeMap;
use std::io::{self, BufRead, Read, Seek, SeekFrom};
use crate::conc::sync::mpsc::{Receiver, Sender, SyncSender, sync_channel};
use crate::conc::sync::{Arc, Condvar, Mutex};
use crate::conc::thread::{self, JoinHandle};

use crate::hts::Src;

/// Blocks a batch holds at most (up to 512 KiB of data). The first batches after the start or a seek hold 1, 2 and 4,
/// so that a region query that needs a block or two does not wait for (or inflate) a whole batch.
const BATCH: usize = 8;

/// Batches in flight at most, whatever -@: with 8 blocks and their compressed frames each, about 24 MiB, so that a
/// chain of a few processes at -@ 8 or more stays modest.
const MAX_DEPTH: usize = 32;

/// Batches in flight at the start and after a seek; each full batch taken lets one more go, up to the depth.
const FIRST_DEPTH: usize = 2;

/// One batch: compressed frames on the way in, inflated data on the way out.
struct Batch {
    /// The run (start or seek) it was read in: batches of an earlier run are dropped when they come back.
    run: u64,
    seq: u64,
    comp: Vec<u8>,
    /// Each block's compressed size (its frame's bytes in `comp`, in order).
    csize: Vec<u32>,
    /// Each block's uncompressed size, once inflated.
    usize_: Vec<u32>,
    data: Vec<u8>,
    /// An error after the blocks in `csize` (reading or inflating the next one).
    err: Option<io::Error>,
    /// The end of the data was reached after these blocks.
    eof: bool,
}

impl Batch {
    fn empty() -> Batch {
        Batch { run: 0, seq: 0, comp: Vec::new(), csize: Vec::new(), usize_: Vec::new(), data: Vec::new(), err: None, eof: false }
    }
}

/// The work queue the inflating threads share (the flag: the reader is dropped, they end).
struct Queue {
    jobs: Mutex<(std::collections::VecDeque<Batch>, bool)>,
    cv: Condvar,
}

/// The reading thread of one run, from the start or a seek to the end of the data or the next seek.
struct Running {
    reader: Option<JoinHandle<Src>>,
    /// Returns emptied batches to the reading thread, and bounds the batches in flight.
    recycle_tx: SyncSender<Batch>,
    stop: Arc<crate::conc::sync::atomic::AtomicBool>,
    /// Batches handed to the reading thread so far (up to the depth).
    granted: usize,
}

pub struct MtReader {
    state: Option<Running>,
    paused: Option<Src>,
    /// The inflating threads, started with the first run and kept across seeks.
    pool: Vec<JoinHandle<()>>,
    workers: usize,
    depth: usize,
    queue: Arc<Queue>,
    done_tx: Option<Sender<Batch>>,
    done_rx: Receiver<Batch>,
    /// Batches that came back before their turn.
    pending: BTreeMap<u64, Batch>,
    run: u64,
    next_seq: u64,
    /// The batch being read: its blocks, the current one, and the offset in its data.
    cur: Option<Batch>,
    blk: usize,
    /// Offset in `cur.data` of the current block's data, and the read position in it.
    blk_start: usize,
    off: usize,
    /// Compressed offset of the current block, and its size (0 before any).
    cpos: u64,
    csz: u64,
    ended: bool,
}

fn header_ok(h: &[u8]) -> bool {
    h[0] == 0x1f && h[1] == 0x8b && h[2] == 8 && h[3] == 4 && h[10..12] == [6, 0] && h[12..14] == *b"BC" && h[14..16] == [2, 0]
}

/// read_exact that tells a clean end (Ok(0)) and a short read (Ok(n < len)) apart.
fn read_upto(r: &mut Src, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

fn reader_loop(mut src: Src, run: u64, queue: Arc<Queue>, recycle_rx: Receiver<Batch>, stop: Arc<crate::conc::sync::atomic::AtomicBool>) -> Src {
    let mut seq = 0u64;
    while let Ok(mut b) = recycle_rx.recv() {
        if stop.load(crate::conc::sync::atomic::Ordering::Relaxed) {
            break;
        }
        b.run = run;
        b.seq = seq;
        let limit = BATCH.min(1 << seq.min(3));
        b.comp.clear();
        b.csize.clear();
        b.usize_.clear();
        b.data.clear();
        b.err = None;
        b.eof = false;
        while b.csize.len() < limit {
            let at = b.comp.len();
            b.comp.resize(at + 18, 0);
            let n = match read_upto(&mut src, &mut b.comp[at..]) {
                Ok(n) => n,
                Err(e) => {
                    b.comp.truncate(at);
                    b.err = Some(e);
                    break;
                }
            };
            if n < 18 {
                // the end, or a header cut short: noodles' read_exact reads either as the end
                b.comp.truncate(at);
                b.eof = true;
                break;
            }
            let bsize = u16::from_le_bytes([b.comp[at + 16], b.comp[at + 17]]) as usize + 1;
            if bsize < 18 + 8 {
                b.comp.truncate(at);
                b.err = Some(io::Error::new(io::ErrorKind::InvalidData, "invalid frame size"));
                break;
            }
            b.comp.resize(at + bsize, 0);
            match read_upto(&mut src, &mut b.comp[at + 18..]) {
                Ok(k) if k == bsize - 18 => b.csize.push(bsize as u32),
                Ok(_) => {
                    b.comp.truncate(at);
                    b.err = Some(io::Error::new(io::ErrorKind::UnexpectedEof, "failed to fill whole buffer"));
                    break;
                }
                Err(e) => {
                    b.comp.truncate(at);
                    b.err = Some(e);
                    break;
                }
            }
        }
        let last = b.err.is_some() || b.eof;
        {
            let mut q = queue.jobs.lock().unwrap();
            q.0.push_back(b);
        }
        queue.cv.notify_one();
        seq += 1;
        if last {
            break;
        }
    }
    src
}

fn inflate_batch(d: &mut libdeflater::Decompressor, b: &mut Batch) {
    let mut at = 0usize;
    let mut ok = 0usize;
    for i in 0..b.csize.len() {
        let f = &b.comp[at..at + b.csize[i] as usize];
        at += b.csize[i] as usize;
        let n = f.len();
        if !header_ok(&f[..18]) {
            b.err = Some(io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF header"));
            break;
        }
        let crc = u32::from_le_bytes(f[n - 8..n - 4].try_into().unwrap());
        let isize = u32::from_le_bytes(f[n - 4..].try_into().unwrap()) as usize;
        if isize > 1 << 16 {
            b.err = Some(io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF ISIZE"));
            break;
        }
        let start = b.data.len();
        b.data.resize(start + isize, 0);
        match d.deflate_decompress(&f[18..n - 8], &mut b.data[start..]) {
            Ok(k) if k == isize => {}
            _ => {
                b.data.truncate(start);
                b.err = Some(io::Error::new(io::ErrorKind::InvalidData, "invalid deflate stream"));
                break;
            }
        }
        if libdeflater::crc32(&b.data[start..]) != crc {
            b.data.truncate(start);
            b.err = Some(io::Error::new(io::ErrorKind::InvalidData, "block data checksum mismatch"));
            break;
        }
        b.usize_.push(isize as u32);
        ok += 1;
    }
    if ok < b.csize.len() {
        b.csize.truncate(ok);
        b.eof = false;
    }
}

fn worker_loop(queue: Arc<Queue>, done_tx: Sender<Batch>) {
    let mut d = libdeflater::Decompressor::new();
    loop {
        let mut b = {
            let mut q = queue.jobs.lock().unwrap();
            loop {
                if let Some(b) = q.0.pop_front() {
                    break b;
                }
                if q.1 {
                    return;
                }
                q = queue.cv.wait(q).unwrap();
            }
        };
        inflate_batch(&mut d, &mut b);
        if done_tx.send(b).is_err() {
            return;
        }
    }
}

impl MtReader {
    /// `workers` inflating threads (samtools' -@).
    pub fn new(src: Src, workers: usize) -> MtReader {
        let workers = workers.max(1);
        let (done_tx, done_rx) = crate::conc::sync::mpsc::channel();
        MtReader {
            state: None,
            paused: Some(src),
            pool: Vec::new(),
            workers,
            // in flight: two batches per thread, as htslib keeps a queue of blocks per thread
            depth: (2 * workers + 2).min(MAX_DEPTH),
            queue: Arc::new(Queue { jobs: Mutex::new((Default::default(), false)), cv: Condvar::new() }),
            done_tx: Some(done_tx),
            done_rx,
            pending: BTreeMap::new(),
            run: 0,
            next_seq: 0,
            cur: None,
            blk: 0,
            blk_start: 0,
            off: 0,
            cpos: 0,
            csz: 0,
            ended: false,
        }
    }

    fn resume(&mut self) {
        if self.state.is_some() {
            return;
        }
        if let Some(done_tx) = self.done_tx.take() {
            self.pool = (0..self.workers)
                .map(|_| {
                    let (q, tx) = (self.queue.clone(), done_tx.clone());
                    thread::spawn(move || worker_loop(q, tx))
                })
                .collect();
        }
        let src = self.paused.take().expect("reader source");
        let (recycle_tx, recycle_rx) = sync_channel::<Batch>(self.depth);
        let granted = FIRST_DEPTH.min(self.depth);
        for _ in 0..granted {
            recycle_tx.send(Batch::empty()).unwrap();
        }
        let stop = Arc::new(crate::conc::sync::atomic::AtomicBool::new(false));
        self.run += 1;
        let (run, q, st) = (self.run, self.queue.clone(), stop.clone());
        let reader = thread::spawn(move || reader_loop(src, run, q, recycle_rx, st));
        self.next_seq = 0;
        self.state = Some(Running { reader: Some(reader), recycle_tx, stop, granted });
    }

    /// Stops the reading thread and takes the source back; the batches of this run still on their way are dropped.
    fn pause(&mut self) {
        let Some(mut r) = self.state.take() else { return };
        r.stop.store(true, crate::conc::sync::atomic::Ordering::Relaxed);
        // the reading thread, if it waits for a batch, wakes when the channel closes
        drop(r.recycle_tx);
        let src = r.reader.take().unwrap().join().expect("BGZF reader thread");
        self.queue.jobs.lock().unwrap().0.clear();
        self.pending.clear();
        self.cur = None;
        self.paused = Some(src);
    }

    /// Gives an emptied batch back to the reading thread, and once the reads go on past the small first batches
    /// (not a region query that ends within a few blocks), one more while the batches in flight are fewer than the
    /// depth.
    fn recycle(&mut self, b: Batch) {
        if let Some(r) = &mut self.state {
            let more = b.seq >= 3;
            let _ = r.recycle_tx.try_send(b);
            if more && r.granted < self.depth && r.recycle_tx.try_send(Batch::empty()).is_ok() {
                r.granted += 1;
            }
        }
    }

    /// The next batch in order, None at the end.
    fn next_batch(&mut self) -> Option<Batch> {
        self.resume();
        loop {
            if let Some(b) = self.pending.remove(&self.next_seq) {
                self.next_seq += 1;
                return Some(b);
            }
            match self.done_rx.recv() {
                Ok(b) if b.run == self.run => {
                    self.pending.insert(b.seq, b);
                }
                Ok(_) => {}
                Err(_) => return None,
            }
        }
    }

    /// Moves to the next non-empty block; Ok(false) at the end of the data.
    fn next_block(&mut self) -> io::Result<bool> {
        loop {
            if self.ended {
                return Ok(false);
            }
            // the next block of the current batch
            if let Some(b) = &self.cur
                && self.blk + 1 < b.csize.len()
            {
                self.cpos += self.csz;
                self.blk_start += b.usize_[self.blk] as usize;
                self.blk += 1;
                self.csz = b.csize[self.blk] as u64;
                self.off = 0;
                if b.usize_[self.blk] > 0 {
                    return Ok(true);
                }
                continue;
            }
            // the current batch is used up: its error or end, else the next batch
            if let Some(mut b) = self.cur.take() {
                let err = b.err.take();
                let eof = b.eof;
                if !b.csize.is_empty() {
                    self.cpos += self.csz;
                    self.csz = 0;
                }
                self.recycle(b);
                if let Some(e) = err {
                    self.ended = true;
                    return Err(e);
                }
                if eof {
                    self.ended = true;
                    return Ok(false);
                }
            }
            let Some(b) = self.next_batch() else {
                self.ended = true;
                return Ok(false);
            };
            self.blk = 0;
            self.blk_start = 0;
            self.off = 0;
            if b.csize.is_empty() {
                self.csz = 0;
                self.cur = Some(b);
                continue;
            }
            self.csz = b.csize[0] as u64;
            let nonempty = b.usize_[0] > 0;
            self.cur = Some(b);
            if nonempty {
                return Ok(true);
            }
        }
    }

    fn remaining(&self) -> &[u8] {
        match &self.cur {
            Some(b) if self.blk < b.usize_.len() => {
                let end = self.blk_start + b.usize_[self.blk] as usize;
                &b.data[self.blk_start + self.off..end]
            }
            _ => &[],
        }
    }

    /// The compressed offset after the current block.
    pub fn position(&self) -> u64 {
        self.cpos + self.csz
    }

    /// The virtual offset of the next byte.
    pub fn virtual_position(&self) -> u64 {
        if self.remaining().is_empty() { (self.cpos + self.csz) << 16 } else { (self.cpos << 16) | self.off as u64 }
    }

    /// A seek to a block of the current batch, at or after the current block (an index query's next chunk often
    /// starts where the last one ended): the threads go on. The same blocks and data as a seek that reads them again.
    fn seek_in_batch(&mut self, c: u64, u: usize) -> bool {
        let Some(b) = &self.cur else { return false };
        let (mut p, mut ustart) = (self.cpos, self.blk_start);
        for k in self.blk..b.csize.len().min(b.usize_.len()) {
            if p > c {
                break;
            }
            let n = b.usize_[k] as usize;
            if p == c {
                if n == 0 || u > n {
                    break;
                }
                (self.blk, self.blk_start, self.cpos, self.csz, self.off) = (k, ustart, p, b.csize[k] as u64, u);
                return true;
            }
            p += b.csize[k] as u64;
            ustart += n;
        }
        false
    }

    /// Seeks to a virtual offset: the threads stop, the source seeks, and they start again from there.
    pub fn seek_to_virtual_position(&mut self, voff: u64) -> io::Result<()> {
        let (c, u) = (voff >> 16, (voff & 0xffff) as usize);
        if self.seek_in_batch(c, u) {
            return Ok(());
        }
        self.pause();
        self.paused.as_mut().unwrap().seek(SeekFrom::Start(c))?;
        self.cur = None;
        self.ended = false;
        self.cpos = c;
        self.csz = 0;
        self.blk = 0;
        self.blk_start = 0;
        self.off = 0;
        // the block there, as noodles reads it (an empty block is passed over)
        self.next_block()?;
        let n = match &self.cur {
            Some(b) if self.blk < b.usize_.len() => b.usize_[self.blk] as usize,
            _ => 0,
        };
        if u <= n {
            self.off = u;
            Ok(())
        } else {
            Err(io::Error::from(io::ErrorKind::InvalidInput))
        }
    }
}

impl BufRead for MtReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.remaining().is_empty() {
            self.next_block()?;
        }
        Ok(self.remaining())
    }

    fn consume(&mut self, amt: usize) {
        self.off += amt;
    }
}

impl Read for MtReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let src = self.fill_buf()?;
        let n = src.len().min(buf.len());
        buf[..n].copy_from_slice(&src[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl Drop for MtReader {
    fn drop(&mut self) {
        self.pause();
        self.queue.jobs.lock().unwrap().1 = true;
        self.queue.cv.notify_all();
        for w in self.pool.drain(..) {
            let _ = w.join();
        }
    }
}

/// The reader under shuttle's schedulers (`RUSTFLAGS="--cfg shuttle" cargo test shuttle_`), on small BGZF files
/// of one-record blocks: everything in order, a block cut short in its data an error after the blocks before it
/// (never a clean end), a bad CRC likewise, seeks back and forth, and a drop in the middle that ends every thread.
#[cfg(all(test, shuttle))]
mod shuttle_tests {
    use super::MtReader;
    use std::io::{BufRead, Read};

    fn block(data: &[u8]) -> Vec<u8> {
        let mut c = libdeflater::Compressor::new(libdeflater::CompressionLvl::default());
        let mut z = vec![0u8; c.deflate_compress_bound(data.len()) + 64];
        let n = c.deflate_compress(data, &mut z).unwrap();
        let mut b = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0, 0];
        b.extend_from_slice(&z[..n]);
        b.extend_from_slice(&libdeflater::crc32(data).to_le_bytes());
        b.extend_from_slice(&(data.len() as u32).to_le_bytes());
        let bsize = (b.len() - 1) as u16;
        b[16..18].copy_from_slice(&bsize.to_le_bytes());
        b
    }

    /// `n` blocks, block i holding `i` repeated 50 + i times; the uncompressed data and each block's offset.
    fn file(n: usize) -> (Vec<u8>, Vec<u8>, Vec<u64>) {
        let (mut z, mut u, mut offs) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..n {
            let d = vec![i as u8; 50 + i];
            offs.push(z.len() as u64);
            z.extend(block(&d));
            u.extend(d);
        }
        z.extend(block(&[])); // the EOF block
        (z, u, offs)
    }

    fn write_tmp(name: &str, z: &[u8]) -> (crate::conc::TmpPath, String) {
        let p = std::env::temp_dir().join(format!("srs-shuttle-{}-{name}", std::process::id()));
        std::fs::write(&p, z).unwrap();
        let s = p.to_str().unwrap().to_string();
        (crate::conc::TmpPath(p), s)
    }

    fn open(path: &str, workers: usize) -> MtReader {
        MtReader::new(crate::hts::open_src(path).unwrap(), workers)
    }

    /// Reads to the end or the first error: the data, and whether it ended in an error.
    fn read_all(r: &mut MtReader) -> (Vec<u8>, bool) {
        let mut v = Vec::new();
        let mut buf = [0u8; 37];
        loop {
            match r.read(&mut buf) {
                Ok(0) => return (v, false),
                Ok(n) => v.extend_from_slice(&buf[..n]),
                Err(_) => return (v, true),
            }
        }
    }

    #[test]
    fn shuttle_bgzf_reads_in_order() {
        let (z, u, _) = file(14);
        let (_tmp, path) = write_tmp("whole", &z);
        shuttle::check_pct(
            move || {
                let mut r = open(&path, 2);
                assert_eq!(read_all(&mut r), (u.clone(), false));
            },
            300,
            3,
        );
    }

    #[test]
    fn shuttle_bgzf_cut_is_an_error() {
        let (z, u, offs) = file(14);
        // cut inside block 9's data: blocks 0..9 then an error
        let (_tmp, path) = write_tmp("cut", &z[..offs[9] as usize + 30]);
        let want: Vec<u8> = u[..(0..9).map(|i| 50 + i).sum::<usize>()].to_vec();
        shuttle::check_pct(
            move || {
                let mut r = open(&path, 3);
                assert_eq!(read_all(&mut r), (want.clone(), true));
            },
            300,
            3,
        );
    }

    #[test]
    fn shuttle_bgzf_bad_crc_is_an_error() {
        let (mut z, u, offs) = file(14);
        let at = offs[6] as usize + (offs[7] - offs[6]) as usize - 8; // block 6's CRC
        z[at] ^= 0xff;
        let (_tmp, path) = write_tmp("crc", &z);
        let want: Vec<u8> = u[..(0..6).map(|i| 50 + i).sum::<usize>()].to_vec();
        shuttle::check_pct(
            move || {
                let mut r = open(&path, 2);
                assert_eq!(read_all(&mut r), (want.clone(), true));
            },
            300,
            3,
        );
    }

    #[test]
    fn shuttle_bgzf_seeks() {
        let (z, u, offs) = file(14);
        let (_tmp, path) = write_tmp("seek", &z);
        let start = |i: usize| (0..i).map(|k| 50 + k).sum::<usize>();
        shuttle::check_pct(
            move || {
                let mut r = open(&path, 2);
                let mut buf = vec![0u8; 20];
                r.read_exact(&mut buf).unwrap();
                for &(blk, within) in &[(11usize, 3usize), (2, 0), (12, 10), (0, 5)] {
                    r.seek_to_virtual_position((offs[blk] << 16) | within as u64).unwrap();
                    let at = start(blk) + within;
                    let got = r.fill_buf().unwrap().to_vec();
                    assert!(!got.is_empty());
                    assert_eq!(&got[..], &u[at..at + got.len()]);
                    r.consume(got.len().min(7));
                }
                // read on to the end from the last seek
                let (rest, err) = read_all(&mut r);
                assert!(!err);
                assert_eq!(&rest[..], &u[start(0) + 5 + 7..]);
            },
            300,
            3,
        );
    }

    #[test]
    fn shuttle_bgzf_drop_midway() {
        let (z, _, _) = file(14);
        let (_tmp, path) = write_tmp("drop", &z);
        shuttle::check_pct(
            move || {
                let mut r = open(&path, 3);
                let mut buf = vec![0u8; 120];
                r.read_exact(&mut buf).unwrap();
                drop(r);
            },
            300,
            3,
        );
    }
}
