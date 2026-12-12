//! SAM text output formatted on worker threads, as htslib's threaded SAM writer (sam.c sam_write1,
//! sam_format_worker, sam_dispatcher_write) does for -@: records go in batches of SAM_NBAM (1000)
//! or until their bam_mem passes SAM_NBYTES*0.8; batches are written in order. On a formatting
//! error the whole batch holding the bad record is dropped and nothing after it is written, so the
//! output then differs from the single-threaded one exactly as samtools' does.

use std::collections::BTreeMap;
use std::io::Write;
use std::sync::{Arc, Mutex};
use std::sync::mpsc::{Receiver, Sender, SyncSender, channel, sync_channel};
use std::thread::JoinHandle;

use crate::bam::{Header, Record};
use crate::samfmt::format1;

const SAM_NBAM: usize = 1000;
const SAM_NBYTES_80: f64 = 240000.0 * 0.8;
/// sizeof(bam1_t) on 64-bit platforms, counted into bam_mem per record.
const SIZEOF_BAM1: usize = 80;

type Done = (u64, Vec<u8>, bool, Vec<Record>);

pub struct ParSam {
    tx: Option<SyncSender<(u64, Vec<Record>)>>,
    done: Receiver<Done>,
    handles: Vec<JoinHandle<()>>,
    pending: BTreeMap<u64, (Vec<u8>, bool)>,
    batch: Vec<Record>,
    bam_mem: usize,
    pool: Vec<Record>,
    next_send: u64,
    next_write: u64,
    w: Box<dyn Write + Send>,
    bufs: Arc<Mutex<Vec<Vec<u8>>>>,
    /// A formatting or write error has been met; nothing more is written.
    pub failed: bool,
}

impl ParSam {
    pub fn new(h: &Header, w: Box<dyn Write + Send>, threads: usize) -> Self {
        let hdr = Arc::new(h.clone_for_format());
        let (tx, rx) = sync_channel::<(u64, Vec<Record>)>(threads * 2);
        let rx = Arc::new(Mutex::new(rx));
        let (dtx, done): (Sender<Done>, Receiver<Done>) = channel();
        let mut handles = Vec::new();
        let bufs: Arc<Mutex<Vec<Vec<u8>>>> = Arc::new(Mutex::new(Vec::new()));
        for _ in 0..threads.max(1) {
            let bufs = bufs.clone();
            let rx = rx.clone();
            let dtx = dtx.clone();
            let hdr = hdr.clone();
            handles.push(std::thread::spawn(move || {
                loop {
                    let job = rx.lock().unwrap().recv();
                    let Ok((seq, recs)) = job else { break };
                    // Reused buffers: fresh ones would page-fault in hundreds of MB.
                    let mut buf = bufs.lock().unwrap().pop().unwrap_or_else(|| Vec::with_capacity(recs.len() * 400));
                    buf.clear();
                    let mut err = false;
                    for r in &recs {
                        if format1(&hdr, r, &mut buf).is_err() {
                            err = true;
                            buf.clear();
                            break;
                        }
                        buf.push(b'\n');
                    }
                    if dtx.send((seq, buf, err, recs)).is_err() {
                        break;
                    }
                }
            }));
        }
        ParSam {
            tx: Some(tx),
            done,
            handles,
            pending: BTreeMap::new(),
            batch: Vec::with_capacity(SAM_NBAM),
            bam_mem: 0,
            pool: Vec::new(),
            next_send: 0,
            next_write: 0,
            w,
            bufs,
            failed: false,
        }
    }

    /// Takes the record (leaving a recycled one in its place).
    #[inline]
    pub fn push(&mut self, b: &mut Record) -> Result<(), ()> {
        if self.failed {
            return Err(());
        }
        let mut r = self.pool.pop().unwrap_or_default();
        std::mem::swap(&mut r, b);
        self.bam_mem += r.data.len() + SIZEOF_BAM1;
        self.batch.push(r);
        if self.batch.len() == SAM_NBAM || self.bam_mem as f64 > SAM_NBYTES_80 {
            self.send();
            self.drain(false);
        }
        if self.failed { Err(()) } else { Ok(()) }
    }

    fn send(&mut self) {
        if self.batch.is_empty() {
            return;
        }
        let recs = std::mem::replace(&mut self.batch, Vec::with_capacity(SAM_NBAM));
        self.bam_mem = 0;
        if let Some(tx) = &self.tx {
            let _ = tx.send((self.next_send, recs));
            self.next_send += 1;
        }
    }

    fn take(&mut self, d: Done) {
        let (seq, buf, err, mut recs) = d;
        self.pending.insert(seq, (buf, err));
        if self.pool.len() < 4 * SAM_NBAM {
            self.pool.append(&mut recs);
        }
    }

    fn write_ready(&mut self) {
        while let Some((buf, err)) = self.pending.remove(&self.next_write) {
            if !self.failed {
                if self.w.write_all(&buf).is_err() {
                    self.failed = true;
                }
                if err {
                    self.failed = true;
                }
            }
            self.bufs.lock().unwrap().push(buf);
            self.next_write += 1;
        }
    }

    fn drain(&mut self, all: bool) {
        loop {
            if all && self.next_write < self.next_send {
                match self.done.recv() {
                    Ok(d) => self.take(d),
                    Err(_) => break,
                }
            } else {
                match self.done.try_recv() {
                    Ok(d) => self.take(d),
                    Err(_) => break,
                }
            }
            self.write_ready();
            if !all && self.failed {
                break;
            }
        }
        self.write_ready();
    }

    /// Writes everything pushed so far; Ok unless a format or write error occurred.
    pub fn finish(mut self) -> bool {
        if !self.failed {
            self.send();
        }
        self.drain(true);
        self.tx = None;
        for h in self.handles.drain(..) {
            let _ = h.join();
        }
        let ok = !self.failed;
        ok && self.w.flush().is_ok()
    }
}
