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
}

/// sort's side: the sorted records, in batches.
struct ToMarkdup {
    tx: SyncSender<Msg>,
    batch: Vec<Record>,
}

impl RecSink for ToMarkdup {
    fn header(&mut self, h: &Header) -> Result<(), ()> {
        self.tx.send(Msg::Header(h.reparsed())).map_err(|_| ())
    }

    #[inline]
    fn write(&mut self, b: &Record) -> Result<(), ()> {
        self.batch.push(b.clone());
        if self.batch.len() >= BATCH {
            let full = std::mem::replace(&mut self.batch, Vec::with_capacity(BATCH));
            self.tx.send(Msg::Batch(full)).map_err(|_| ())?;
        }
        Ok(())
    }

    fn close(mut self: Box<Self>) -> Result<(), ()> {
        if !self.batch.is_empty() {
            let rest = std::mem::take(&mut self.batch);
            self.tx.send(Msg::Batch(rest)).map_err(|_| ())?;
        }
        Ok(())
    }
}

/// markdup's side.
pub struct FromSort {
    rx: Receiver<Msg>,
    batch: Vec<Record>,
    i: usize,
}

impl MdIn for FromSort {
    fn read_header(&mut self) -> Result<Header, ()> {
        loop {
            match self.rx.recv() {
                Ok(Msg::Header(h)) => return Ok(h),
                Ok(Msg::Batch(_)) => continue,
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
            match self.rx.recv() {
                Ok(Msg::Batch(v)) => {
                    self.batch = v;
                    self.i = 0;
                }
                Ok(Msg::Header(_)) => continue,
                Err(_) => return Ok(false),
            }
        }
    }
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
    let md = std::thread::Builder::new()
        .name("markdup".into())
        .stack_size(64 << 20)
        .spawn(move || crate::markdup::markdup_run(&margs, mcl, Some(FromSort { rx, batch: Vec::new(), i: 0 })))
        .expect("thread");
    let rs = crate::sort::sort_run(&sargs, &scl, Some(Box::new(ToMarkdup { tx, batch: Vec::with_capacity(BATCH) })));
    let rm = md.join().unwrap_or(1);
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
        let r = w.finish_tracked(&mut sizes);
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
