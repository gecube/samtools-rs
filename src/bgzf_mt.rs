//! A multithreaded BGZF reader in the manner of htslib's bgzf_mt_reader: one thread reads the compressed blocks in
//! batches, the -@ threads inflate them with libdeflate, and the caller takes the batches in order. It keeps many
//! blocks in flight, so the reading thread rarely waits, and it hands out each block's data without copying.
//!
//! Behaves as noodles' MultithreadedReader as far as hts::Bgzf sees it: a block header cut short at the end of
//! the data reads as the end; a block cut short in its data is an UnexpectedEof error; position() is the
//! compressed offset after the current block and virtual_position() that of the next byte.

use std::collections::BTreeMap;
use std::io::{self, BufRead, Read, Seek, SeekFrom};
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::JoinHandle;

use crate::hts::Src;

/// Blocks a batch holds at most (up to 512 KiB of data).
const BATCH: usize = 8;

/// One batch: compressed frames on the way in, inflated data on the way out.
struct Batch {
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

/// The work queue the inflating threads share.
struct Queue {
    jobs: Mutex<(std::collections::VecDeque<Batch>, bool)>,
    cv: Condvar,
}

struct Running {
    reader: Option<JoinHandle<Src>>,
    workers: Vec<JoinHandle<()>>,
    queue: Arc<Queue>,
    done_rx: Receiver<Batch>,
    /// Batches that came back before their turn.
    pending: BTreeMap<u64, Batch>,
    /// Returns emptied batches to the reading thread, and bounds the batches in flight.
    recycle_tx: SyncSender<Batch>,
    stop: Arc<std::sync::atomic::AtomicBool>,
}

pub struct MtReader {
    state: Option<Running>,
    paused: Option<Src>,
    workers: usize,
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

fn reader_loop(mut src: Src, queue: Arc<Queue>, recycle_rx: Receiver<Batch>, stop: Arc<std::sync::atomic::AtomicBool>) -> Src {
    let mut seq = 0u64;
    while let Ok(mut b) = recycle_rx.recv() {
        if stop.load(std::sync::atomic::Ordering::Relaxed) {
            break;
        }
        b.seq = seq;
        b.comp.clear();
        b.csize.clear();
        b.usize_.clear();
        b.data.clear();
        b.err = None;
        b.eof = false;
        while b.csize.len() < BATCH {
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

fn worker_loop(queue: Arc<Queue>, done_tx: std::sync::mpsc::Sender<Batch>) {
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
        MtReader {
            state: None,
            paused: Some(src),
            workers: workers.max(1),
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
        let src = self.paused.take().expect("reader source");
        let queue = Arc::new(Queue { jobs: Mutex::new((Default::default(), false)), cv: Condvar::new() });
        // in flight: a few batches per thread, as htslib keeps a queue of blocks per thread
        let depth = 2 * self.workers + 2;
        let (recycle_tx, recycle_rx) = sync_channel::<Batch>(depth);
        for _ in 0..depth {
            let b = Batch { seq: 0, comp: Vec::new(), csize: Vec::new(), usize_: Vec::new(), data: Vec::new(), err: None, eof: false };
            recycle_tx.send(b).unwrap();
        }
        let (done_tx, done_rx) = std::sync::mpsc::channel();
        let stop = Arc::new(std::sync::atomic::AtomicBool::new(false));
        let workers = (0..self.workers)
            .map(|_| {
                let (q, tx) = (queue.clone(), done_tx.clone());
                std::thread::spawn(move || worker_loop(q, tx))
            })
            .collect();
        let (q, st) = (queue.clone(), stop.clone());
        let reader = std::thread::spawn(move || reader_loop(src, q, recycle_rx, st));
        self.next_seq = 0;
        self.state = Some(Running { reader: Some(reader), workers, queue, done_rx, pending: BTreeMap::new(), recycle_tx, stop });
    }

    /// Stops the threads and takes the source back.
    fn pause(&mut self) {
        let Some(mut r) = self.state.take() else { return };
        r.stop.store(true, std::sync::atomic::Ordering::Relaxed);
        // wake the reading thread if it waits for a batch
        let spare = Batch { seq: 0, comp: Vec::new(), csize: Vec::new(), usize_: Vec::new(), data: Vec::new(), err: None, eof: false };
        let _ = r.recycle_tx.try_send(spare);
        drop(r.recycle_tx);
        let src = r.reader.take().unwrap().join().expect("BGZF reader thread");
        {
            let mut q = r.queue.jobs.lock().unwrap();
            q.1 = true;
        }
        r.queue.cv.notify_all();
        drop(r.done_rx);
        for w in r.workers {
            let _ = w.join();
        }
        self.paused = Some(src);
        if let Some(b) = self.cur.take() {
            drop(b);
        }
    }

    /// The next batch in order, None at the end.
    fn next_batch(&mut self) -> Option<Batch> {
        self.resume();
        let r = self.state.as_mut().unwrap();
        loop {
            if let Some(b) = r.pending.remove(&self.next_seq) {
                self.next_seq += 1;
                return Some(b);
            }
            match r.done_rx.recv() {
                Ok(b) => {
                    r.pending.insert(b.seq, b);
                }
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
                if let Some(r) = &self.state {
                    let _ = r.recycle_tx.try_send(b);
                }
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

    /// Seeks to a virtual offset: the threads stop, the source seeks, and they start again from there.
    pub fn seek_to_virtual_position(&mut self, voff: u64) -> io::Result<()> {
        let (c, u) = (voff >> 16, (voff & 0xffff) as usize);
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
    }
}
