//! CRAM input (htslib 1.25's cram/ and htscodecs), decoded into the port's bam1_t records as sam_read1 does:
//! cram_io.c `cram_dopen` (file definition, SAM header, refs from @SQ), cram_decode.c `cram_first_slice`,
//! `cram_next_slice`, `cram_get_seq`, `cram_get_bam_seq`, cram_index.c `cram_seek_to_refpos` (CRAM_OPT_RANGE, for
//! sam_itr_querys over a .crai) and `cram_check_EOF`.
//!
//! With threads (CRAM_OPT_NTHREADS / CRAM_OPT_THREAD_POOL, what `hts_set_threads` and `HTS_OPT_THREAD_POOL` set on
//! an input) slices are decoded ahead on a pool as htslib does it: `cram_next_slice`'s threaded loop reads slices
//! and dispatches them (`cram_decode_slice_mt`) until the results queue holds more than its qsize or the input queue
//! is full (the slice is then held as `job_pending`), the workers decode them and convert every record to BAM
//! (`bulk_cram_to_bam`; a single worker only checks that they convert, and the reading thread converts each as it
//! reads it), and the results come back in order; `cram_drain_rqueue` on a seek.

pub mod arith;
pub mod bz2;
pub mod cat;
pub mod codec;
pub mod encode;
pub mod fqzcomp;
pub mod genref;
pub mod index;
pub mod io;
pub mod md5;
pub mod rans;
pub mod rans_enc;
#[cfg(target_arch = "aarch64")]
pub mod rans_neon;
pub mod refs;
pub mod slice;
pub mod tok3;
pub mod tok3_enc;
pub mod writer;

use std::cell::Cell;
use std::collections::VecDeque;
use std::rc::Rc;
use std::sync::Arc;

use crate::bam::{Header, ReadErr, Record};
use crate::hts::Src;
use crate::tpool::Pool;
use io::{Block, COMPRESSION_HEADER, Container, Input, ReadCont, read_container};
use slice::{CompHdr, ContInfo, Ctx, Packed, Slice};

unsafe extern "C" {
    fn memchr(s: *const std::ffi::c_void, c: std::ffi::c_int, n: usize) -> *mut std::ffi::c_void;
}

/// The first `c` in `s`, through the C library's memchr as htslib finds it (the decoder's searches for a stop byte,
/// a NUL or an N in the reference; an iterator's `position` went byte by byte and showed in profiles).
#[inline]
pub fn find_byte(s: &[u8], c: u8) -> Option<usize> {
    if s.is_empty() {
        return None;
    }
    // SAFETY: memchr reads at most s.len() bytes of s.
    let p = unsafe { memchr(s.as_ptr().cast(), c as std::ffi::c_int, s.len()) };
    if p.is_null() { None } else { Some(p as usize - s.as_ptr() as usize) }
}

pub use slice::{
    ALL_FIELDS, SAM_AUX, SAM_CIGAR, SAM_FLAG, SAM_MAPQ, SAM_POS, SAM_QNAME, SAM_QUAL, SAM_RGAUX, SAM_RNAME, SAM_RNEXT, SAM_SEQ,
};

/// fd->ooc: why cram_next_slice stopped reading containers. With threads it reads ahead of the decoders, so it
/// keeps returning the slices it queued before it says why it stopped.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Ooc {
    /// It has not.
    No,
    /// The end of the range: EOF.
    Range,
    /// With threads, no container could be read: fd->eof as cram_read_container left it (0 a read error, 1 the
    /// end of the file, 2 the end without the EOF container). htslib 1.25 makes that 1 (htslib#2238, htslib#2251).
    End,
    /// With threads, a read error in a container's compression header or a slice, after which htslib 1.25
    /// returns at once and drops the slices already queued (htslib#2252).
    Err,
}

/// cram_range: refid -2 none, -1 unmapped.
#[derive(Clone, Copy)]
struct Range {
    refid: i32,
    start: i64,
    end: i64,
}

/// A container being read: its header, compression header and slice counters.
struct Cont {
    c: Container,
    comp: Option<Arc<CompHdr>>,
    curr_slice: i32,
    curr_slice_mt: i32,
    max_slice: i32,
    unsorted: bool,
}

/// A container of the threaded reader. fd->ctr (being consumed) and fd->ctr_mt (being read ahead) may be the same
/// one, compared by identity as the C compares the pointers; only the main thread touches it.
struct MtCont {
    c: Container,
    comp: Option<Arc<CompHdr>>,
    curr_slice: Cell<i32>,
    curr_slice_mt: Cell<i32>,
    max_slice: i32,
}

type CRef = Rc<MtCont>;

fn same(a: &Option<CRef>, b: &CRef) -> bool {
    a.as_ref().is_some_and(|a| Rc::ptr_eq(a, b))
}

/// What the decoding threads read: the file's header data, fixed once the reference is set.
struct Env {
    major: u8,
    ref_lens: Vec<i64>,
    ref_names: Vec<Vec<u8>>,
    rg_names: Vec<Vec<u8>>,
    refs: Arc<refs::Refs>,
    prefix: Vec<u8>,
}

/// cram_decode_job
struct Job {
    env: Arc<Env>,
    comp: Arc<CompHdr>,
    ref_seq_start: i64,
    s: Slice,
    rf: u32,
    range_refid: i32,
    bams: Packed,
    /// Convert the records here (bulk_cram_to_bam), or only check that they convert.
    bulk: bool,
}

/// A decoded slice with its records as BAM (s->bl), or a failure (j->exit_code).
struct Done {
    s: Slice,
    bams: Packed,
    rf: u32,
    ok: bool,
}

thread_local! {
    /// Each decoding thread's scratch record for bulk_cram_to_bam.
    static TMP: std::cell::RefCell<Record> = std::cell::RefCell::new(Record::default());
}

/// cram_decode_slice_thread: cram_decode_slice, then bulk_cram_to_bam. With a single decoding thread the records are
/// only checked here and converted as they are read, on the reading thread, which has the time.
fn decode_job(j: Job) -> Done {
    let Job { env, comp, ref_seq_start, mut s, rf, range_refid, mut bams, bulk } = j;
    let mut unsorted = false;
    let mut c_unsorted = false;
    let mut ctx = Ctx {
        major: env.major,
        required_fields: rf,
        ref_lens: &env.ref_lens,
        ref_names: &env.ref_names,
        rg_names: &env.rg_names,
        refs: &env.refs,
        range_refid,
        unsorted: &mut unsorted,
        ignore_md5: false,
    };
    let mut ci = ContInfo { comp: &comp, ref_seq_start, unsorted: &mut c_unsorted };
    let mut ok = s.decode(&mut ctx, &mut ci).is_ok();
    if bulk {
        ok = ok && TMP.with(|t| s.bulk_to_bam(rf, &env.prefix, &env.rg_names, &mut bams, &mut t.borrow_mut()).is_ok());
        // Only a range query reads the records' positions again (cram_get_seq).
        s.release_buffers(range_refid == -2);
    } else {
        ok = ok && TMP.with(|t| s.check_bam(rf, &env.prefix, &env.rg_names, &mut t.borrow_mut()).is_ok());
    }
    Done { s, bams, rf, ok }
}

/// The threaded reader's state (fd->pool, fd->rqueue, fd->ctr_mt, fd->job_pending, fd->bl).
struct Mt {
    pool: Pool<Job, Done>,
    /// The results queue's size: nthreads*2 (hts_set_threads) or the pool size*1.3+1 (a shared pool).
    qsize: usize,
    /// Records converted on the decoding threads (more than one of them).
    bulk: bool,
    /// The required fields the current slice was decoded with.
    rf: u32,
    /// The container of each job in flight, in dispatch order.
    inflight: VecDeque<CRef>,
    ctr: Option<CRef>,
    ctr_mt: Option<CRef>,
    pending: Option<(CRef, Slice)>,
    /// The current slice's records, and spare buffers for the next ones.
    bams: Packed,
    free: Vec<Packed>,
    env: Option<Arc<Env>>,
}

impl Mt {
    /// Keeps a few spare record buffers (fd->bl), enough for the slices a full queue holds; more are dropped.
    fn recycle(&mut self, mut l: Packed) {
        if self.free.len() < self.qsize + 2 {
            l.clear();
            self.free.push(l);
        }
    }
}

/// The results queue size htslib gives a CRAM decoder: `hts_set_threads(fp, n)` (CRAM_OPT_NTHREADS) makes it n*2,
/// a shared pool (HTS_OPT_THREAD_POOL with qsize 0) n*1.3+1.
pub fn qsize_nthreads(n: usize) -> usize {
    n * 2
}

pub fn qsize_pool(n: usize) -> usize {
    (n as f64 * 1.3 + 1.0) as usize
}

pub struct CramReader {
    inp: Input,
    pub major: u8,
    pub minor: u8,
    /// The header as sam_hdr_read gives it (text rebuilt from the parsed header).
    hdr_text: Vec<u8>,
    ref_names: Vec<Vec<u8>>,
    ref_lens: Vec<i64>,
    rg_names: Vec<Vec<u8>>,
    refs: Arc<refs::Refs>,
    /// (ref id, .fai length) where an @SQ LN differs from the reference's own (sanitise_SQ_lines).
    ln_fix: Vec<(usize, i64)>,
    prefix: Vec<u8>,
    required_fields: u32,
    pub decode_md: i32,
    first_container: u64,
    ctr: Option<Cont>,
    slice: Option<Slice>,
    range: Range,
    eof: i32,
    ooc: Ooc,
    empty_container: bool,
    unsorted: bool,
    index: Option<index::Crai>,
    mt: Option<Box<Mt>>,
    /// Only the records' reference ids and flags are read (read_tid_flag): the decoding threads check that each
    /// record converts but do not convert them.
    count_only: bool,
    /// fp->filter: the records it is not true for are passed over (read).
    pub filter: Option<Box<crate::expr::InFilter>>,
}

/// Peeks at a stream: is it CRAM (hts_detect_format's "CRAM" magic with a version byte)?
pub fn is_cram(head: &[u8]) -> bool {
    head.len() >= 6 && &head[..4] == b"CRAM" && head[4] >= 1 && head[4] <= 7 && head[5] <= 7
}

impl Drop for CramReader {
    /// hts_close of a CRAM opened for reading: the data ended without the EOF container (cram_eof() == 2, set by
    /// cram_read_container). With decoding threads htslib 1.25 has overwritten that with 1 by then and prints nothing
    /// (htslib#2251); the port keeps it, as without threads (NOTES.md, "Deliberate differences").
    fn drop(&mut self) {
        if self.eof == 2 {
            crate::hts::hts_log_warning("hts_close", "EOF marker is absent. The input is probably truncated");
        }
    }
}

impl CramReader {
    /// hts_hopen of a CRAM: cram_dopen, whose failure (a file definition or header container that cannot be read,
    /// a header that does not parse) is reported as hts_hopen and hts_open_format report it. Err carries the errno:
    /// EINVAL, as cram_dopen sets it with the fix proposed in htslib#2240. A deliberate difference: htslib 1.25
    /// sets none and reports whatever errno was left (NOTES.md, "Deliberate differences").
    pub fn open(src: Src, path: &str) -> Result<CramReader, i32> {
        Self::dopen(src, path).map_err(|()| {
            crate::hts::log_hopen_failure(path, crate::hts::EINVAL);
            crate::hts::EINVAL
        })
    }

    /// cram_dopen for reading: file definition and SAM header; `path` names it for generated read names.
    fn dopen(src: Src, path: &str) -> Result<CramReader, ()> {
        let mut inp = Input::new(src);
        let mut def = [0u8; 26];
        if !inp.read_exact(&mut def) || &def[..4] != b"CRAM" {
            return Err(());
        }
        let (major, minor) = (def[4], def[5]);
        if major > 4 {
            hts_err!("[E::cram_read_file_def] CRAM version number mismatch. Expected 1.x, 2.x, 3.x or 4.x, got {major}.{minor}");
            return Err(());
        }
        if major == 1 || major == 4 {
            eprintln!("samtools: CRAM {major}.{minor} input is not supported by this port");
            return Err(());
        }
        let mut first_container = 26u64;
        let text = io::read_sam_header(&mut inp, major, minor, &mut first_container).ok_or(())?;
        // sam_hdr_add_lines into an empty header, then sam_hdr_dup: text rebuilt from the parsed lines.
        let mut h = Header { text, names: Vec::new(), lens: Vec::new(), hrecs: None };
        let parsed = if h.text.is_empty() { Ok(()) } else { h.fill_hrecs() };
        parsed?;
        let (hdr_text, ref_names, ref_lens, rg_names, m5, ur) = match &h.hrecs {
            Some(hr) => {
                let names: Vec<Vec<u8>> = hr.refs.iter().map(|r| r.name.clone()).collect();
                let lens: Vec<i64> = hr.refs.iter().map(|r| r.len).collect();
                let mut m5 = Vec::new();
                let mut ur = Vec::new();
                for n in &names {
                    let line = hr.find_type_id(b"SQ", Some(b"SN"), n);
                    m5.push(line.and_then(|l| hr.tag_value(l, b"M5")));
                    ur.push(line.and_then(|l| hr.tag_value(l, b"UR")));
                }
                (hr.rebuild_text(), names, lens, hr.rg_names(), m5, ur)
            }
            None => (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new()),
        };
        let prefix = path.rsplit('/').next().unwrap_or(path).as_bytes().to_vec();
        Ok(CramReader {
            inp,
            major,
            minor,
            hdr_text,
            refs: Arc::new(refs::Refs::new(ref_names.clone(), m5, ur)),
            ln_fix: Vec::new(),
            ref_names,
            ref_lens,
            rg_names,
            prefix,
            required_fields: ALL_FIELDS,
            decode_md: -1,
            first_container,
            ctr: None,
            slice: None,
            range: Range { refid: -2, start: 0, end: 0 },
            eof: 1,
            ooc: Ooc::No,
            empty_container: false,
            unsorted: false,
            index: None,
            mt: None,
            count_only: false,
            filter: None,
        })
    }

    /// CRAM_OPT_NTHREADS / CRAM_OPT_THREAD_POOL: decode on `n` threads (none for 0) with a results queue of `qsize`.
    pub fn set_threads(&mut self, n: usize, qsize: usize) {
        if n == 0 || self.mt.is_some() {
            return;
        }
        self.mt = Some(Box::new(Mt {
            pool: Pool::new(n, decode_job),
            qsize,
            bulk: n > 1,
            rf: 0,
            inflight: VecDeque::new(),
            ctr: None,
            ctr_mt: None,
            pending: None,
            bams: Packed::default(),
            free: Vec::new(),
            env: None,
        }));
    }

    /// sam_hdr_read: the header with its targets.
    pub fn header(&self) -> Header {
        let mut lens: Vec<u32> = self.ref_lens.iter().map(|&l| if l < u32::MAX as i64 { l as u32 } else { u32::MAX }).collect();
        for &(i, l) in &self.ln_fix {
            lens[i] = l as u32;
        }
        Header { text: self.hdr_text.clone(), names: self.ref_names.clone(), lens, hrecs: None }
    }

    /// CRAM_OPT_REFERENCE (hts_set_fai_filename, --reference, reference=): Err when it cannot be loaded.
    pub fn set_reference(&mut self, path: &str) -> Result<(), ()> {
        let r = self.refs.set_reference(path);
        self.sanitise_sq();
        if let Some(m) = &mut self.mt {
            m.env = None;
        }
        r
    }

    /// cram_get_refs: this file's references, for others to share.
    pub fn refs(&self) -> &Arc<refs::Refs> {
        &self.refs
    }

    /// CRAM_OPT_SHARED_REF: reads against the sequences `of` holds, each loaded once for all the files that share it.
    pub fn share_refs(&mut self, of: &refs::Refs) {
        self.refs = Arc::new(self.refs.sharing(of));
        if let Some(m) = &mut self.mt {
            m.env = None;
        }
    }

    /// sanitise_SQ_lines: an @SQ LN that disagrees with the loaded reference takes the reference's length.
    fn sanitise_sq(&mut self) {
        for i in 0..self.ref_names.len() {
            let l = self.refs.length(i as i32);
            if l != 0 && l != self.ref_lens[i] {
                hts_warn!(
                    "[W::sanitise_SQ_lines] Header @SQ length mismatch for ref {}, {} vs {}",
                    String::from_utf8_lossy(&self.ref_names[i]),
                    self.ref_lens[i],
                    l as i32
                );
                self.ref_lens[i] = l;
                self.ln_fix.push((i, l));
            }
        }
    }

    /// CRAM_OPT_REQUIRED_FIELDS
    pub fn set_required_fields(&mut self, rf: u32) {
        self.required_fields = rf;
        if self.range.refid != -2 {
            self.required_fields |= SAM_POS;
        }
    }

    fn read_cont(&mut self) -> Option<Cont> {
        match read_container(&mut self.inp, self.major, self.minor, &mut self.empty_container, &mut self.eof) {
            ReadCont::Ok(c) => {
                let n = c.landmarks.len() as i32;
                Some(Cont { c, comp: None, curr_slice: 0, curr_slice_mt: 0, max_slice: n, unsorted: false })
            }
            _ => None,
        }
    }

    /// Reads and decodes a container's compression header block.
    fn read_comp(&mut self, c: &mut Cont) -> bool {
        let Some(mut b) = Block::read(&mut self.inp, self.major) else { return false };
        if b.content_type != COMPRESSION_HEADER {
            return false;
        }
        match slice::decode_comp_hdr(&mut b, self.major) {
            Some(h) => {
                c.comp = Some(Arc::new(h));
                true
            }
            None => false,
        }
    }

    /// cram_first_slice
    fn first_slice(&mut self) -> Option<Cont> {
        let mut c = loop {
            let c = self.read_cont()?;
            if c.c.length != 0 {
                break c;
            }
        };
        if self.range.refid != -2 {
            while c.c.ref_seq_id != -2
                && (c.c.ref_seq_id < self.range.refid
                    || (self.range.refid >= 0 && c.c.ref_seq_id == self.range.refid && c.c.ref_seq_start + c.c.ref_seq_span - 1 < self.range.start))
            {
                self.ooc = Ooc::No;
                self.drain();
                if !self.inp.skip(c.c.length as i64) {
                    return None;
                }
                c = loop {
                    let c = self.read_cont()?;
                    if c.c.length != 0 {
                        break c;
                    }
                };
            }
            if c.c.ref_seq_id != -2 && c.c.ref_seq_id != self.range.refid {
                self.eof = 1;
                return None;
            }
        }
        if !self.read_comp(&mut c) {
            return None;
        }
        Some(c)
    }

    /// cram_next_slice (no thread pool): Ok(true) with self.slice set, Ok(false) at the end, Err on failure.
    fn next_slice(&mut self) -> Result<bool, ()> {
        if self.mt.is_some() {
            return self.next_slice_mt();
        }
        if self.ctr.is_none() {
            match self.first_slice() {
                Some(c) => self.ctr = Some(c),
                None => return Ok(false),
            }
        }
        self.slice = None;
        if let Some(c) = &self.ctr
            && c.curr_slice == c.max_slice
        {
            self.ctr = None;
        }
        loop {
            if self.ooc != Ooc::No {
                break;
            }
            let need_new = match &self.ctr {
                None => true,
                Some(c) => c.curr_slice_mt == c.max_slice,
            };
            if need_new {
                let mut c = loop {
                    match self.read_cont() {
                        Some(c) if c.c.length != 0 => break c,
                        Some(_) => continue,
                        None => {
                            return Ok(false);
                        }
                    }
                };
                if self.range.refid != -2 && c.c.ref_seq_id != -2 {
                    if c.c.ref_seq_id != self.range.refid {
                        self.ctr = None;
                        self.ooc = Ooc::Range;
                        break;
                    }
                    if self.range.refid != -1 && c.c.ref_seq_start > self.range.end {
                        self.ctr = None;
                        self.ooc = Ooc::Range;
                        break;
                    }
                    if self.range.refid != -1 && c.c.ref_seq_start + c.c.ref_seq_span - 1 < self.range.start {
                        let skip = c.c.length as i64;
                        self.ctr = None;
                        self.ooc = Ooc::No;
                        if !self.inp.skip(skip) {
                            return Err(());
                        }
                        continue;
                    }
                }
                if !self.read_comp(&mut c) {
                    return Err(());
                }
                self.ctr = Some(c);
            }
            if self.ctr.as_ref().unwrap().c.num_records == 0 {
                self.ctr = None;
                continue;
            }
            let mut s = slice::read_slice(&mut self.inp, self.major, self.decode_md).ok_or(())?;
            let c = self.ctr.as_mut().unwrap();
            c.curr_slice_mt += 1;
            s.slice_num = c.curr_slice_mt;
            s.curr_rec = 0;
            s.max_rec = s.hdr.num_records.max(0) as usize;
            if self.range.refid != -2 && s.hdr.ref_seq_id != -2 {
                if s.hdr.ref_seq_id != self.range.refid {
                    self.ooc = Ooc::Range;
                    break;
                }
                if self.range.refid != -1 && s.hdr.ref_seq_start > self.range.end {
                    self.ooc = Ooc::Range;
                    break;
                }
                if self.range.refid != -1 && s.hdr.ref_seq_start + s.hdr.ref_seq_span - 1 < self.range.start {
                    continue;
                }
            }
            // cram_decode_slice
            let c = self.ctr.as_mut().unwrap();
            let comp = c.comp.as_ref().unwrap();
            let mut ctx = Ctx {
                major: self.major,
                required_fields: self.required_fields,
                ref_lens: &self.ref_lens,
                ref_names: &self.ref_names,
                rg_names: &self.rg_names,
                refs: &self.refs,
                range_refid: self.range.refid,
                unsorted: &mut self.unsorted,
                ignore_md5: false,
            };
            let mut ci = ContInfo { comp, ref_seq_start: c.c.ref_seq_start, unsorted: &mut c.unsorted };
            if s.decode(&mut ctx, &mut ci).is_err() {
                hts_err!("[E::cram_next_slice] Failure to decode slice");
                return Err(());
            }
            c.curr_slice = s.slice_num;
            self.slice = Some(s);
            return Ok(true);
        }
        self.eof = 1;
        Ok(false)
    }

    /// fd->ctr != NULL
    fn have_ctr(&self) -> bool {
        match &self.mt {
            Some(m) => m.ctr.is_some(),
            None => self.ctr.is_some(),
        }
    }

    /// cram_free_slice of the current slice; with threads its BAM list goes back to fd->bl.
    fn drop_slice(&mut self) {
        self.slice = None;
        if let Some(m) = &mut self.mt {
            let l = std::mem::take(&mut m.bams);
            m.recycle(l);
        }
    }

    /// cram_drain_rqueue: waits for the decode jobs in flight and drops them, the pending one too; their containers
    /// stop being fd->ctr / fd->ctr_mt.
    fn drain(&mut self) {
        let Some(m) = &mut self.mt else { return };
        let mut lc: Option<CRef> = None;
        let forget = |m: &mut Mt, c: CRef, lc: &mut Option<CRef>| {
            if !same(lc, &c) {
                if let Some(l) = lc.take() {
                    if same(&m.ctr, &l) {
                        m.ctr = None;
                    }
                    if same(&m.ctr_mt, &l) {
                        m.ctr_mt = None;
                    }
                }
                *lc = Some(c);
            }
        };
        while let Some(d) = m.pool.next_result_wait() {
            let c = m.inflight.pop_front().unwrap();
            m.recycle(d.bams);
            forget(m, c, &mut lc);
        }
        if let Some((c, _)) = m.pending.take() {
            forget(m, c, &mut lc);
        }
        if let Some(l) = lc {
            if same(&m.ctr, &l) {
                m.ctr = None;
            }
            if same(&m.ctr_mt, &l) {
                m.ctr_mt = None;
            }
        }
    }

    /// The header data the decoding threads share, made when the first slice is dispatched.
    fn env(&mut self) -> Arc<Env> {
        let m = self.mt.as_mut().unwrap();
        if let Some(e) = &m.env {
            return e.clone();
        }
        let e = Arc::new(Env {
            major: self.major,
            ref_lens: self.ref_lens.clone(),
            ref_names: self.ref_names.clone(),
            rg_names: self.rg_names.clone(),
            refs: self.refs.clone(),
            prefix: self.prefix.clone(),
        });
        m.env = Some(e.clone());
        e
    }

    /// cram_next_slice with a thread pool: reads slices ahead and dispatches them until the queue is full, then takes
    /// the next decoded one. Ok(true) with self.slice set, Ok(false) at the end, Err on failure.
    fn next_slice_mt(&mut self) -> Result<bool, ()> {
        let mut c_curr: Option<CRef> = match &self.mt.as_ref().unwrap().ctr {
            Some(c) => Some(c.clone()),
            None => {
                let Some(c) = self.first_slice() else { return Ok(false) };
                let max_slice = c.max_slice;
                let cr = Rc::new(MtCont { c: c.c, comp: c.comp, curr_slice: Cell::new(0), curr_slice_mt: Cell::new(0), max_slice });
                self.mt.as_mut().unwrap().ctr = Some(cr.clone());
                Some(cr)
            }
        };
        // Discard the previous slice, and the container too once all its slices are consumed.
        self.drop_slice();
        let m = self.mt.as_mut().unwrap();
        if let Some(cc) = &c_curr
            && cc.curr_slice.get() == cc.max_slice
        {
            if same(&m.ctr, cc) {
                m.ctr = None;
            }
            if same(&m.ctr_mt, cc) {
                m.ctr_mt = None;
            }
            c_curr = None;
        }
        if m.ctr_mt.is_none() {
            m.ctr_mt = c_curr.clone();
        }
        loop {
            let mut c_next = self.mt.as_ref().unwrap().ctr_mt.clone();
            let mut s_next: Option<Slice> = None;
            if let Some((c, sl)) = self.mt.as_mut().unwrap().pending.take() {
                c_next = Some(c);
                s_next = Some(sl);
            } else if self.ooc == Ooc::No {
                let mut fresh = false;
                let mut c = loop {
                    // empty_container: a container with slices left to read (a new one counts, even with no
                    // landmarks, as the C reads on), unless it holds no records.
                    if let Some(c) = &c_next
                        && (fresh || c.curr_slice_mt.get() != c.max_slice)
                    {
                        fresh = false;
                        if c.c.num_records != 0 {
                            break Some(c.clone());
                        }
                        let m = self.mt.as_mut().unwrap();
                        if same(&m.ctr, c) {
                            m.ctr = None;
                        }
                        if same(&c_curr, c) {
                            c_curr = None;
                        }
                        if same(&m.ctr_mt, c) {
                            m.ctr_mt = None;
                        }
                        c_next = None;
                        continue;
                    }
                    // A new container.
                    let mut cont = loop {
                        match self.read_cont() {
                            None => {
                                self.ooc = Ooc::End;
                                break None;
                            }
                            Some(c) if c.c.length != 0 => break Some(c),
                            Some(_) => {}
                        }
                    };
                    let Some(cont) = cont.take() else { break None };
                    if self.range.refid != -2 && cont.c.ref_seq_id != -2 {
                        if cont.c.ref_seq_id != self.range.refid
                            || (self.range.refid != -1 && cont.c.ref_seq_start > self.range.end)
                        {
                            self.mt.as_mut().unwrap().ctr_mt = None;
                            self.ooc = Ooc::Range;
                            break None;
                        }
                        if self.range.refid != -1 && cont.c.ref_seq_start + cont.c.ref_seq_span - 1 < self.range.start {
                            self.ooc = Ooc::No;
                            if !self.inp.skip(cont.c.length as i64) {
                                self.ooc = Ooc::Err;
                                break None;
                            }
                            c_next = self.mt.as_ref().unwrap().ctr_mt.clone();
                            continue;
                        }
                    }
                    let mut cont = cont;
                    if !self.read_comp(&mut cont) {
                        self.ooc = Ooc::Err;
                        break None;
                    }
                    let max_slice = cont.max_slice;
                    let cr = Rc::new(MtCont { c: cont.c, comp: cont.comp, curr_slice: Cell::new(0), curr_slice_mt: Cell::new(0), max_slice });
                    self.mt.as_mut().unwrap().ctr_mt = Some(cr.clone());
                    c_next = Some(cr);
                    fresh = true;
                };
                let Some(c) = c.take() else { break };
                let Some(mut sl) = slice::read_slice(&mut self.inp, self.major, self.decode_md) else {
                    self.ooc = Ooc::Err;
                    break;
                };
                c.curr_slice_mt.set(c.curr_slice_mt.get() + 1);
                sl.slice_num = c.curr_slice_mt.get();
                sl.curr_rec = 0;
                sl.max_rec = sl.hdr.num_records.max(0) as usize;
                if self.range.refid != -2 && sl.hdr.ref_seq_id != -2 {
                    if sl.hdr.ref_seq_id != self.range.refid || (self.range.refid != -1 && sl.hdr.ref_seq_start > self.range.end) {
                        self.ooc = Ooc::Range;
                        break;
                    }
                    if self.range.refid != -1 && sl.hdr.ref_seq_start + sl.hdr.ref_seq_span - 1 < self.range.start {
                        continue;
                    }
                }
                c_next = Some(c);
                s_next = Some(sl);
            }
            let (Some(c), Some(sl)) = (c_next, s_next) else { break };
            // cram_decode_slice_mt: a non-blocking dispatch fails while the input queue holds qsize jobs.
            let env = self.env();
            let rf = self.required_fields;
            let range_refid = self.range.refid;
            let m = self.mt.as_mut().unwrap();
            if m.pool.size() != 0 && m.pool.n_input() >= m.qsize {
                m.pending = Some((c, sl));
                break;
            }
            let comp = c.comp.clone().unwrap();
            let bulk = m.bulk && !self.count_only;
            let bams = if bulk { m.free.pop().unwrap_or_default() } else { Packed::default() };
            m.pool.dispatch(Job { env, comp, ref_seq_start: c.c.ref_seq_start, s: sl, rf, range_refid, bams, bulk });
            m.inflight.push_back(c);
            // Read on while the results queue holds no more than qsize.
            if m.pool.n_output() > m.qsize {
                break;
            }
        }
        // The queued slices are all returned before the reason reading stopped, as without threads. htslib 1.25
        // sets fd->eof to 1 here whatever the reason; the port keeps it as the fix proposed in htslib#2238 does.
        let m = self.mt.as_mut().unwrap();
        if self.ooc != Ooc::No && m.pool.is_empty() {
            match self.ooc {
                Ooc::Range => self.eof = 1,
                Ooc::Err => self.eof = 0,
                _ => {}
            }
            return Ok(false);
        }
        let Some(d) = m.pool.next_result_wait() else {
            hts_err!("[E::cram_next_slice] Call to hts_tpool_next_result failed");
            return Err(());
        };
        let c = m.inflight.pop_front().unwrap();
        if !d.ok {
            hts_err!("[E::cram_next_slice] Slice decode failure");
            m.recycle(d.bams);
            self.eof = 0;
            return Err(());
        }
        c.curr_slice.set(d.s.slice_num);
        m.ctr = Some(c);
        m.bams = d.bams;
        m.rf = d.rf;
        let mut sl = d.s;
        sl.curr_rec = 0;
        self.slice = Some(sl);
        Ok(true)
    }

    /// cram_get_seq: the next record's index in the current slice.
    fn get_seq(&mut self) -> Result<Option<usize>, ()> {
        loop {
            let have = matches!(&self.slice, Some(s) if s.curr_rec < s.max_rec) && self.have_ctr();
            if !have {
                // fd->eof is what cram_next_slice and cram_read_container left: 1 at the end, 0 on a failure.
                if !self.next_slice()? {
                    return Ok(None);
                }
                continue;
            }
            let r = self.range;
            let s = self.slice.as_mut().unwrap();
            if r.refid != -2 {
                let cr = &s.crecs[s.curr_rec];
                if r.refid == -1 && cr.ref_id != -1 {
                    s.curr_rec += 1;
                    continue;
                }
                if cr.ref_id < r.refid && cr.ref_id != -1 {
                    s.curr_rec += 1;
                    continue;
                }
                if cr.ref_id != r.refid {
                    self.eof = 1;
                    self.drop_slice();
                    return Ok(None);
                }
                if r.refid != -1 && cr.apos > r.end {
                    self.eof = 1;
                    self.drop_slice();
                    return Ok(None);
                }
                if r.refid != -1 && cr.aend < r.start {
                    s.curr_rec += 1;
                    continue;
                }
            }
            s.curr_rec += 1;
            return Ok(Some(s.curr_rec - 1));
        }
    }

    /// Reads records for their reference id and flag only (set before the first read).
    pub fn set_count_only(&mut self) {
        self.count_only = true;
    }

    /// sam_read1 on a CRAM for a caller that only looks at the record's tid and flag (slow_idxstats): the record goes
    /// through cram_to_bam's and bam_set1's checks, with their messages, but is not built. Ok(Some((tid, flag))) a
    /// record, Ok(None) EOF, Err as read().
    pub fn read_tid_flag(&mut self, tmp: &mut Record) -> Result<Option<(i32, u16)>, ReadErr> {
        match self.get_seq() {
            Ok(Some(i)) => {
                let s = self.slice.as_ref().unwrap();
                let cr = &s.crecs[i];
                let r = (cr.ref_id, cr.flags as u16);
                match &self.mt {
                    // Checked on the decoding thread (check_bam), so it cannot fail here.
                    Some(_) => Ok(Some(r)),
                    None => {
                        if s.check_one(i, self.required_fields, &self.prefix, &self.rg_names, tmp).is_err() {
                            return if self.eof != 0 { Ok(None) } else { Err(ReadErr::Invalid) };
                        }
                        Ok(Some(r))
                    }
                }
            }
            Ok(None) | Err(()) => {
                if self.eof != 0 {
                    Ok(None)
                } else {
                    Err(ReadErr::Invalid)
                }
            }
        }
    }

    /// sam_read1 on a CRAM: Ok(true) a record, Ok(false) EOF, Err on failure (htslib's -2).
    pub fn read(&mut self, b: &mut Record) -> Result<bool, ReadErr> {
        loop {
            if !self.read_any(b)? {
                return Ok(false);
            }
            let Some(mut f) = self.filter.take() else { return Ok(true) };
            let pass = f.passes(|| self.header(), b);
            self.filter = Some(f);
            if pass? {
                return Ok(true);
            }
        }
    }

    /// sam_read1_cram.
    fn read_any(&mut self, b: &mut Record) -> Result<bool, ReadErr> {
        match self.get_seq() {
            Ok(Some(i)) => {
                let s = self.slice.as_ref().unwrap();
                match &self.mt {
                    // cram_get_bam_seq with s->bl: the record converted on a decoding thread.
                    Some(m) if m.bulk => {
                        m.bams.get(i, b);
                        Ok(true)
                    }
                    // Checked on the decoding thread, so it cannot fail here.
                    Some(m) => match s.to_bam(i, m.rf, &self.prefix, &self.rg_names, b) {
                        Ok(()) => Ok(true),
                        Err(()) => Err(ReadErr::Invalid),
                    },
                    None => {
                        if s.to_bam(i, self.required_fields, &self.prefix, &self.rg_names, b).is_err() {
                            return if self.eof != 0 { Ok(false) } else { Err(ReadErr::Invalid) };
                        }
                        Ok(true)
                    }
                }
            }
            Ok(None) => {
                if self.eof != 0 {
                    Ok(false)
                } else {
                    Err(ReadErr::Invalid)
                }
            }
            Err(()) => {
                if self.eof != 0 {
                    Ok(false)
                } else {
                    Err(ReadErr::Invalid)
                }
            }
        }
    }

    /// cram_index_load (sam_index_load): the .crai beside the file, or the one named.
    pub fn load_index(&mut self, fn_cram: &str, fn_idx: Option<&str>) -> bool {
        if self.index.is_some() {
            return true;
        }
        let p = match fn_idx {
            Some(p) => p.to_string(),
            None => {
                hts_info!("[I::hts_idx_check_local] Using alignment file '{fn_cram}'");
                format!("{fn_cram}.crai")
            }
        };
        if std::fs::metadata(&p).is_err() {
            hts_err!("[E::cram_index_load] Could not retrieve index file for '{fn_cram}'");
            return false;
        }
        match index::Crai::load(&p, self.ref_names.len()) {
            Some(c) => {
                self.index = Some(c);
                true
            }
            None => false,
        }
    }

    /// cram_itr_query's CRAM_OPT_RANGE (cram_seek_to_refpos): Ok(true) to read the range, Ok(false) when it is
    /// empty (the iterator finished), Err on a seek failure.
    pub fn set_range(&mut self, tid: i32, beg: i64, end: i64) -> Result<bool, ()> {
        let r = Range { refid: tid, start: beg + 1, end };
        let ret = self.seek_to_refpos(r);
        if self.range.refid != -2 {
            self.required_fields |= SAM_POS;
        }
        ret
    }

    fn seek_to_refpos(&mut self, r: Range) -> Result<bool, ()> {
        if r.refid == -5 {
            self.range = r;
            return Ok(false);
        }
        let e = self.index.as_ref().and_then(|ix| ix.query(r.refid, r.start));
        let Some(e) = e else {
            self.range = r;
            return Ok(false);
        };
        self.ooc = Ooc::No;
        self.drain();
        if !self.inp.seek(e.offset as u64) {
            self.range = r;
            return Err(());
        }
        self.range = r;
        if r.refid == -2 {
            self.range.refid = -1;
            self.range.start = 0;
        } else if r.refid == -3 || r.refid == -4 {
            self.range.refid = -2;
        }
        if self.have_ctr() {
            self.ctr = None;
            if let Some(m) = &mut self.mt {
                m.ctr = None;
                m.ctr_mt = None;
            }
            self.drop_slice();
            self.ooc = Ooc::No;
            self.eof = 0;
        }
        Ok(true)
    }

    /// cram_check_EOF: 1 present, 0 absent, 2 not seekable, 3 no EOF block in this version, <0 error.
    pub fn check_eof(&mut self) -> i32 {
        const T21: [u8; 30] = [
            0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x01,
            0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
        ];
        const T3: [u8; 38] = [
            0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x05, 0xbd,
            0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
        ];
        let t: &[u8] = if self.major < 2 || (self.major == 2 && self.minor == 0) {
            return 3;
        } else if self.major == 2 && self.minor == 1 {
            &T21
        } else {
            &T3
        };
        match self.inp.tail(t.len()) {
            Ok(mut b) => {
                b[8] &= 0x0f;
                (b == t) as i32
            }
            Err(e) => e,
        }
    }

    /// cram_index_build: the .crai's bytes (gzip), or the error code (-1 read, -2 unsorted, -4 write).
    pub fn build_index(&mut self) -> (Vec<u8>, i32) {
        let rf = SAM_RNAME | SAM_POS | SAM_CIGAR;
        self.set_required_fields(rf);
        let Some(mut gz) = index::GzWriter::new() else { return (Vec::new(), -4) };
        let mut ret = 0;
        let mut last_ref: i64 = -9;
        let mut last_start: i64 = -9;
        let mut cpos = self.inp.pos;
        'outer: loop {
            let Some(mut c) = self.read_cont() else { break };
            let hpos = self.inp.pos;
            let Some(mut b) = Block::read(&mut self.inp, self.major) else {
                ret = -1;
                break;
            };
            if b.content_type != COMPRESSION_HEADER {
                hts_err!("[E::cram_index_build] Expected a compression header block at pos {hpos}");
                ret = -1;
                break;
            }
            match slice::decode_comp_hdr(&mut b, self.major) {
                Some(h) => c.comp = Some(Arc::new(h)),
                None => {
                    ret = -1;
                    break;
                }
            }
            if c.c.ref_seq_id as i64 == last_ref && c.c.ref_seq_start < last_start {
                hts_err!("[E::cram_index_build] CRAM file is not sorted by chromosome / position");
                ret = -2;
                break;
            }
            last_ref = c.c.ref_seq_id as i64;
            last_start = c.c.ref_seq_start;
            // cram_index_container
            for j in 0..c.c.landmarks.len() {
                let spos = self.inp.pos;
                let lm = c.c.landmarks[j];
                if spos as i64 - cpos as i64 - c.c.offset as i64 != lm as i64 {
                    hts_err!(
                        "[E::cram_index_container] CRAM slice offset {} does not match landmark {} in container header ({})",
                        spos as i64 - cpos as i64 - c.c.offset as i64,
                        j,
                        lm
                    );
                    ret = -1;
                    break 'outer;
                }
                let Some(mut s) = slice::read_slice(&mut self.inp, self.major, self.decode_md) else {
                    ret = -1;
                    break 'outer;
                };
                let sz = self.inp.pos - spos;
                if sz > i32::MAX as u64 {
                    hts_err!("[E::cram_index_slice] CRAM slice is too big ({sz} bytes)");
                    ret = -1;
                    break 'outer;
                }
                if s.hdr.ref_seq_id == -2 {
                    // cram_index_build_multiref: decode the slice for its records' references.
                    s.max_rec = s.hdr.num_records.max(0) as usize;
                    let comp = c.comp.as_ref().unwrap();
                    let mut ctx = Ctx {
                        major: self.major,
                        required_fields: self.required_fields,
                        ref_lens: &self.ref_lens,
                        ref_names: &self.ref_names,
                        rg_names: &self.rg_names,
                        refs: &self.refs,
                        range_refid: self.range.refid,
                        unsorted: &mut self.unsorted,
                        ignore_md5: false,
                    };
                    let mut ci = ContInfo { comp, ref_seq_start: c.c.ref_seq_start, unsorted: &mut c.unsorted };
                    if s.decode(&mut ctx, &mut ci).is_err() {
                        ret = -1;
                        break 'outer;
                    }
                    // With a thread pool cram_decode_slice also converts the records (bulk_cram_to_bam).
                    if let Some(m) = &mut self.mt {
                        let mut bams = m.free.pop().unwrap_or_default();
                        let r = s.bulk_to_bam(self.required_fields, &self.prefix, &self.rg_names, &mut bams, &mut Record::default());
                        m.free.push(bams);
                        if r.is_err() {
                            ret = -1;
                            break 'outer;
                        }
                    }
                    let mut rf_ref: i32 = -2;
                    let mut ref_start: i64 = 0;
                    let mut ref_end: i64 = i32::MIN as i64;
                    let mut lr: i32 = -9;
                    let mut lp: i32 = -9;
                    for cr in &s.crecs {
                        if cr.ref_id == lr && (cr.apos as i32) < lp {
                            hts_err!("[E::cram_index_build_multiref] CRAM file is not sorted by chromosome / position");
                            ret = -2;
                            break 'outer;
                        }
                        lr = cr.ref_id;
                        lp = cr.apos as i32;
                        if cr.ref_id == rf_ref {
                            if ref_end < cr.aend {
                                ref_end = cr.aend;
                            }
                            continue;
                        }
                        if rf_ref != -2 {
                            let line = format!("{}\t{}\t{}\t{}\t{}\t{}\n", rf_ref, ref_start, ref_end - ref_start + 1, cpos, lm, sz as i32);
                            if gz.write(line.as_bytes()).is_err() {
                                ret = -4;
                                break 'outer;
                            }
                        }
                        rf_ref = cr.ref_id;
                        ref_start = cr.apos;
                        ref_end = cr.aend;
                    }
                    if rf_ref != -2 {
                        let line = format!("{}\t{}\t{}\t{}\t{}\t{}\n", rf_ref, ref_start, ref_end - ref_start + 1, cpos, lm, sz as i32);
                        if gz.write(line.as_bytes()).is_err() {
                            ret = -4;
                            break 'outer;
                        }
                    }
                } else {
                    let line = format!(
                        "{}\t{}\t{}\t{}\t{}\t{}\n",
                        s.hdr.ref_seq_id, s.hdr.ref_seq_start, s.hdr.ref_seq_span, cpos, lm, sz as i32
                    );
                    if gz.write(line.as_bytes()).is_err() {
                        ret = -4;
                        break 'outer;
                    }
                }
            }
            let next_cpos = self.inp.pos;
            if next_cpos != hpos + c.c.length as u64 {
                hts_err!(
                    "[E::cram_index_build] Length {} in container header at offset {} does not match block lengths ({})",
                    c.c.length,
                    cpos,
                    next_cpos as i64 - hpos as i64
                );
                ret = -1;
                break;
            }
            cpos = next_cpos;
        }
        match gz.finish() {
            Ok(bytes) => (bytes, ret),
            Err(()) => (Vec::new(), if ret == 0 { -4 } else { ret }),
        }
    }

    #[allow(dead_code)]
    pub fn first_container(&self) -> u64 {
        self.first_container
    }
}
