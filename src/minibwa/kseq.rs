//! kseq.h (kstream, ks_getuntil, kseq_read) over zlib's gzread, as minibwa reads FASTA/FASTQ (plain or gzip, stdin
//! with "-"), and bseq.c (mb_bseq_read, mb_bseq_read_frag).

use std::ffi::{c_char, c_int, c_uint, c_void};

#[link(name = "z")]
unsafe extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzdopen(fd: c_int, mode: *const c_char) -> *mut c_void;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: c_uint) -> c_int;
    fn gzclose(file: *mut c_void) -> c_int;
    fn gzbuffer(file: *mut c_void, size: c_uint) -> c_int;
}

pub struct GzFile(*mut c_void);

// SAFETY: a gzFile is used by one thread at a time (moved between threads, never shared).
unsafe impl Send for GzFile {}

impl GzFile {
    /// gzopen(fn, "r"), or gzdopen(0, "r") for "-".
    pub fn open(path: &[u8]) -> Option<GzFile> {
        let p = if path == b"-" {
            // SAFETY: fd 0 is stdin.
            unsafe { gzdopen(0, c"r".as_ptr()) }
        } else {
            let mut v = path.to_vec();
            v.push(0);
            // SAFETY: v is NUL-terminated.
            unsafe { gzopen(v.as_ptr() as *const c_char, c"r".as_ptr()) }
        };
        if p.is_null() { None } else { Some(GzFile(p)) }
    }

    /// A larger zlib buffer (the C leaves the default); it does not change what is read.
    pub fn set_buffer(&mut self, size: u32) {
        // SAFETY: called before the first read.
        unsafe {
            gzbuffer(self.0, size);
        }
    }

    pub fn read(&mut self, buf: &mut [u8]) -> i32 {
        // SAFETY: buf is valid for buf.len() bytes.
        unsafe { gzread(self.0, buf.as_mut_ptr() as *mut c_void, buf.len() as c_uint) }
    }
}

impl Drop for GzFile {
    fn drop(&mut self) {
        // SAFETY: opened by gzopen/gzdopen, closed once.
        unsafe {
            gzclose(self.0);
        }
    }
}

pub const SEP_SPACE: i32 = 0;
pub const SEP_LINE: i32 = 2;

/// Where a KStream's buffer fills come from: gzread here, or the same gzread calls made ahead by a thread
/// (GzFile::spawn_reader).
enum Src {
    Gz(GzFile),
    Chan(ChanSrc),
}

pub struct KStream {
    begin: usize,
    end: usize,
    is_eof: bool,
    buf: Vec<u8>,
    f: Src,
}

/// The fills a reader thread made: chunks of whole fills of `unit` bytes, the last chunk ending with the one fill
/// that came short (the end of the stream, or a gzread error, after which the C reads no more).
struct ChanSrc {
    rx: crate::conc::sync::mpsc::Receiver<(Vec<u8>, bool)>,
    back: crate::conc::sync::mpsc::Sender<Vec<u8>>,
    cur: Vec<u8>,
    pos: usize,
    last: bool,
}

impl GzFile {
    /// A thread that makes the gzread calls a KStream of `unit` bytes would make, in the same sizes and order (so
    /// zlib returns the same bytes, an error at the same place included), and hands the fills over in chunks, about
    /// `ahead` bytes of them queued. The chunks come back to it to be filled again.
    fn spawn_reader(mut self, unit: usize, ahead: usize) -> ChanSrc {
        let fills = (ahead / 2 / unit).clamp(1, 64);
        let depth = (ahead / (fills * unit)).max(1);
        let (tx, rx) = crate::conc::sync::mpsc::sync_channel::<(Vec<u8>, bool)>(depth - 1);
        let (back_tx, back_rx) = crate::conc::sync::mpsc::channel::<Vec<u8>>();
        crate::conc::thread::spawn(move || {
            loop {
                let mut chunk = back_rx.try_recv().unwrap_or_default();
                chunk.resize(unit * fills, 0);
                let mut len = 0;
                let mut last = false;
                while len < chunk.len() {
                    let n = self.read(&mut chunk[len..len + unit]);
                    let n = if n < 0 { 0 } else { n as usize };
                    len += n;
                    if n < unit {
                        last = true;
                        break;
                    }
                }
                chunk.truncate(len);
                if tx.send((chunk, last)).is_err() || last {
                    break;
                }
            }
        });
        ChanSrc { rx, back: back_tx, cur: Vec::new(), pos: 0, last: false }
    }
}

#[inline]
fn c_isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

impl KStream {
    pub fn new(f: GzFile, bufsize: usize) -> Self {
        KStream { begin: 0, end: 0, is_eof: false, buf: vec![0; bufsize], f: Src::Gz(f) }
    }

    /// The same stream with its gzread calls made ahead by a thread of its own (about `ahead` bytes).
    pub fn new_threaded(f: GzFile, bufsize: usize, ahead: usize) -> Self {
        KStream { begin: 0, end: 0, is_eof: false, buf: vec![0; bufsize], f: Src::Chan(f.spawn_reader(bufsize, ahead)) }
    }

    fn fill(&mut self) {
        self.begin = 0;
        let n = match &mut self.f {
            Src::Gz(f) => f.read(&mut self.buf),
            Src::Chan(c) => {
                if c.pos == c.cur.len() && !c.last {
                    match c.rx.recv() {
                        Ok((v, last)) => {
                            let _ = c.back.send(std::mem::replace(&mut c.cur, v));
                            c.pos = 0;
                            c.last = last;
                        }
                        Err(_) => c.last = true,
                    }
                }
                let n = (c.cur.len() - c.pos).min(self.buf.len());
                self.buf[..n].copy_from_slice(&c.cur[c.pos..c.pos + n]);
                c.pos += n;
                n as i32
            }
        };
        // gzread returns -1 on a corrupt stream; the C goes on with a negative end (undefined); here: the end.
        let n = if n < 0 { 0 } else { n as usize };
        self.end = n;
        if n < self.buf.len() {
            self.is_eof = true;
        }
    }

    #[inline]
    pub fn getc(&mut self) -> i32 {
        if self.is_eof && self.begin >= self.end {
            return -1;
        }
        if self.begin >= self.end {
            self.fill();
            if self.end == 0 {
                return -1;
            }
        }
        let c = self.buf[self.begin];
        self.begin += 1;
        c as i32
    }

    /// ks_getuntil2: read up to the delimiter (SEP_SPACE, SEP_LINE or a byte); returns the length or -1 at EOF.
    pub fn getuntil(&mut self, delimiter: i32, s: &mut Vec<u8>, dret: Option<&mut i32>, append: bool) -> i64 {
        let mut d = 0i32;
        if !append {
            s.clear();
        }
        if self.begin >= self.end && self.is_eof {
            if let Some(r) = dret {
                *r = 0;
            }
            return -1;
        }
        loop {
            if self.begin >= self.end {
                if !self.is_eof {
                    self.fill();
                    if self.end == 0 {
                        break;
                    }
                } else {
                    break;
                }
            }
            let slice = &self.buf[self.begin..self.end];
            let i = if delimiter == SEP_LINE {
                memchr(b'\n', slice)
            } else if delimiter > 2 {
                memchr(delimiter as u8, slice)
            } else {
                slice.iter().position(|&c| c_isspace(c))
            };
            let (n, found) = match i {
                Some(k) => (k, true),
                None => (slice.len(), false),
            };
            s.extend_from_slice(&slice[..n]);
            if found {
                d = slice[n] as i32;
                self.begin += n + 1;
                break;
            } else {
                self.begin = self.end + 1;
            }
        }
        if delimiter == SEP_LINE && s.len() > 1 && s[s.len() - 1] == b'\r' {
            s.pop();
        }
        if let Some(r) = dret {
            *r = d;
        }
        s.len() as i64
    }
}

#[inline]
fn memchr(c: u8, s: &[u8]) -> Option<usize> {
    s.iter().position(|&x| x == c)
}

pub struct KSeq {
    pub name: Vec<u8>,
    pub comment: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    last_char: i32,
    pub f: KStream,
}

impl KSeq {
    pub fn new(f: GzFile) -> Self {
        KSeq { name: Vec::new(), comment: Vec::new(), seq: Vec::new(), qual: Vec::new(), last_char: 0, f: KStream::new(f, 16384) }
    }

    fn new_threaded(f: GzFile, ahead: usize) -> Self {
        KSeq { name: Vec::new(), comment: Vec::new(), seq: Vec::new(), qual: Vec::new(), last_char: 0, f: KStream::new_threaded(f, 16384, ahead) }
    }

    /// kseq_read: >=0 the sequence length, -1 EOF, -2 truncated or mismatched quality.
    pub fn read(&mut self) -> i64 {
        let ks = &mut self.f;
        let mut c: i32;
        if self.last_char == 0 {
            loop {
                c = ks.getc();
                if c == -1 || c == b'>' as i32 || c == b'@' as i32 {
                    break;
                }
            }
            if c == -1 {
                return -1;
            }
            self.last_char = c;
        }
        self.comment.clear();
        self.seq.clear();
        self.qual.clear();
        let mut d = 0;
        if ks.getuntil(SEP_SPACE, &mut self.name, Some(&mut d), false) < 0 {
            return -1;
        }
        if d != b'\n' as i32 {
            ks.getuntil(SEP_LINE, &mut self.comment, None, false);
        }
        loop {
            c = ks.getc();
            if c == -1 || c == b'>' as i32 || c == b'+' as i32 || c == b'@' as i32 {
                break;
            }
            if c == b'\n' as i32 {
                continue;
            }
            self.seq.push(c as u8);
            ks.getuntil(SEP_LINE, &mut self.seq, None, true);
        }
        if c == b'>' as i32 || c == b'@' as i32 {
            self.last_char = c;
        }
        if c != b'+' as i32 {
            return self.seq.len() as i64;
        }
        loop {
            c = ks.getc();
            if c == -1 || c == b'\n' as i32 {
                break;
            }
        }
        if c == -1 {
            return -2;
        }
        while ks.getuntil(SEP_LINE, &mut self.qual, None, true) >= 0 && self.qual.len() < self.seq.len() {}
        self.last_char = 0;
        if self.seq.len() != self.qual.len() {
            return -2;
        }
        self.seq.len() as i64
    }
}

/// mb_bseq1_t
#[derive(Default)]
pub struct BSeq {
    pub name: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
    pub comment: Option<Vec<u8>>,
}

/// One kseq_read as bseq.c uses it: its return value and, for a record, what kseq2bseq makes of it (its warning
/// is printed when the record is taken, where the C calls kseq2bseq).
struct Rec {
    ret: i64,
    seq_len: usize,
    bseq: Option<BSeq>,
    empty_name: bool,
}

/// The records of a file: kseq_read in turn here, or read ahead by a parsing thread (fed by a gzread thread).
enum RecSrc {
    Direct(Box<KSeq>),
    Chan { rx: crate::conc::sync::mpsc::Receiver<Vec<Rec>>, back: crate::conc::sync::mpsc::Sender<Vec<Rec>>, cur: Vec<Rec>, pos: usize, done: bool },
}

pub struct BSeqFile {
    src: RecSrc,
    with_qual: bool,
    with_comment: bool,
    carry: Option<BSeq>,
    /// reads in the last batch: the next batch's array is reserved at that size rather than grown by doubling
    last_n: usize,
}

const CHECK_PAIR_THRES: usize = 1000000;

/// kseq_read and the kseq2bseq of its record (before the warning).
fn read_rec(ks: &mut KSeq, with_qual: bool, with_comment: bool) -> Rec {
    let ret = ks.read();
    if ret < 0 {
        return Rec { ret, seq_len: 0, bseq: None, empty_name: false };
    }
    Rec { ret, seq_len: ks.seq.len(), bseq: Some(kseq2bseq_quiet(ks, with_qual, with_comment)), empty_name: ks.name.is_empty() }
}

/// bseq_open; read_ahead > 0: the file is decompressed by one thread and parsed by another, about read_ahead bytes
/// ahead of the batches (half as gzread fills, half as records; the reads, their order and every warning are the same).
pub fn bseq_open(path: &[u8], with_qual: bool, with_comment: bool, read_ahead: usize) -> Option<BSeqFile> {
    let mut f = GzFile::open(path)?;
    f.set_buffer(1 << 17);
    let src = if read_ahead > 0 {
        // records of about 400 bytes (150 bp, its qualities, name and the BSeq) per batch of RECS
        const RECS: usize = 1024;
        let depth = (read_ahead / 2 / (RECS * 400)).max(1);
        let (tx, rx) = crate::conc::sync::mpsc::sync_channel::<Vec<Rec>>(depth - 1);
        let (back_tx, back_rx) = crate::conc::sync::mpsc::channel::<Vec<Rec>>();
        let mut ks = KSeq::new_threaded(f, read_ahead / 2);
        crate::conc::thread::spawn(move || {
            loop {
                let mut v = back_rx.try_recv().unwrap_or_default();
                v.clear();
                v.reserve(RECS);
                let mut end = false;
                while v.len() < RECS {
                    let r = read_rec(&mut ks, with_qual, with_comment);
                    // after a -1 every kseq_read returns -1: the consumer goes on with that
                    end = r.ret == -1;
                    v.push(r);
                    if end {
                        break;
                    }
                }
                if tx.send(v).is_err() || end {
                    break;
                }
            }
        });
        RecSrc::Chan { rx, back: back_tx, cur: Vec::new(), pos: 0, done: false }
    } else {
        RecSrc::Direct(Box::new(KSeq::new(f)))
    };
    Some(BSeqFile { src, with_qual, with_comment, carry: None, last_n: 0 })
}

impl BSeqFile {
    fn next(&mut self) -> Rec {
        match &mut self.src {
            RecSrc::Direct(ks) => read_rec(ks, self.with_qual, self.with_comment),
            RecSrc::Chan { rx, back, cur, pos, done } => loop {
                if *pos < cur.len() {
                    *pos += 1;
                    let r = &mut cur[*pos - 1];
                    return Rec { ret: r.ret, seq_len: r.seq_len, bseq: r.bseq.take(), empty_name: r.empty_name };
                }
                if *done {
                    return Rec { ret: -1, seq_len: 0, bseq: None, empty_name: false };
                }
                match rx.recv() {
                    Ok(v) => {
                        *done = v.last().is_some_and(|r| r.ret == -1);
                        let _ = back.send(std::mem::replace(cur, v));
                        *pos = 0;
                    }
                    Err(_) => *done = true,
                }
            },
        }
    }
}

/// kseq2bseq's warning, where the C calls it.
fn take(r: Rec) -> BSeq {
    if r.empty_name {
        eprintln!("[WARNING]\x1b[1;31m empty sequence name in the input.\x1b[0m");
    }
    r.bseq.unwrap()
}

fn kseq2bseq_quiet(ks: &KSeq, with_qual: bool, with_comment: bool) -> BSeq {
    let mut seq = ks.seq.clone();
    for c in seq.iter_mut() {
        if *c == b'u' || *c == b'U' {
            *c -= 1;
        }
    }
    BSeq {
        name: ks.name.clone(),
        seq,
        qual: if with_qual && !ks.qual.is_empty() { Some(ks.qual.clone()) } else { None },
        comment: if with_comment && !ks.comment.is_empty() { Some(ks.comment.clone()) } else { None },
    }
}

/// mb_qname_len / mb_qname_same: names equal once a trailing "/[0-9]" is ignored.
pub fn qname_len(s: &[u8]) -> usize {
    let l = s.len();
    if l >= 3 && s[l - 1].is_ascii_digit() && s[l - 2] == b'/' { l - 2 } else { l }
}

pub fn qname_same(a: &[u8], b: &[u8]) -> bool {
    let (la, lb) = (qname_len(a), qname_len(b));
    la == lb && a[..la] == b[..lb]
}

/// mb_bseq_read (into a, an empty vector to reuse): a batch of about chunk_size bases (at least min_cnt reads), never more than max_chunk_size; in
/// fragment mode the reads that share the last one's name come with it.
pub fn bseq_read(
    fp: &mut BSeqFile,
    chunk_size: i64,
    frag_mode: bool,
    min_cnt: usize,
    mut max_chunk_size: i64,
    mut a: Vec<BSeq>,
) -> Option<Vec<BSeq>> {
    let mut size: i64 = 0;
    a.clear();
    let mut allocated = false;
    if let Some(s) = fp.carry.take() {
        size = s.seq.len() as i64;
        a.reserve(fp.last_n.max(256));
        a.push(s);
        allocated = true;
    }
    if max_chunk_size < chunk_size {
        max_chunk_size = chunk_size;
    }
    let mut ret;
    loop {
        let r = fp.next();
        ret = r.ret;
        if ret < 0 {
            break;
        }
        if r.seq_len > i32::MAX as usize {
            crate::util::die_abort();
        }
        if !allocated {
            a.reserve(fp.last_n.max(256));
            allocated = true;
        }
        size += r.seq_len as i64;
        a.push(take(r));
        let to_stop = if chunk_size <= 0 || max_chunk_size <= 0 {
            true
        } else if size >= max_chunk_size {
            true
        } else {
            size >= chunk_size && a.len() >= min_cnt
        };
        if to_stop {
            if frag_mode && a[a.len() - 1].seq.len() < CHECK_PAIR_THRES {
                loop {
                    let r = fp.next();
                    ret = r.ret;
                    if ret < 0 {
                        break;
                    }
                    let s = take(r);
                    if qname_same(&s.name, &a[a.len() - 1].name) {
                        a.push(s);
                    } else {
                        fp.carry = Some(s);
                        break;
                    }
                }
            }
            break;
        }
    }
    if ret < -1 {
        if let Some(last) = a.last() {
            eprintln!(
                "[WARNING]\x1b[1;31m failed to parse the FASTA/FASTQ record next to '{}'. Continue anyway.\x1b[0m",
                String::from_utf8_lossy(&last.name)
            );
        } else {
            eprintln!("[WARNING]\x1b[1;31m failed to parse the first FASTA/FASTQ record. Continue anyway.\x1b[0m");
        }
    }
    fp.last_n = a.len();
    if allocated { Some(a) } else { None }
}

/// mb_bseq_read_frag: one read from each file per fragment, until the batch reaches chunk_size bases.
pub fn bseq_read_frag(fps: &mut [BSeqFile], chunk_size: i64, mut a: Vec<BSeq>) -> Option<Vec<BSeq>> {
    let mut size: i64 = 0;
    a.clear();
    let mut allocated = false;
    if fps.is_empty() {
        return None;
    }
    loop {
        let mut n_read = 0;
        let mut recs: Vec<Rec> = Vec::with_capacity(fps.len());
        for f in fps.iter_mut() {
            let r = f.next();
            if r.ret >= 0 {
                n_read += 1;
            }
            recs.push(r);
        }
        if n_read < fps.len() {
            if n_read > 0 {
                eprintln!(
                    "[W::mb_bseq_read_frag]\x1b[1;31m query files have different number of records; extra records skipped.\x1b[0m"
                );
            }
            break;
        }
        if !allocated {
            a.reserve(fps[0].last_n.max(256));
            allocated = true;
        }
        for r in recs {
            let s = take(r);
            size += s.seq.len() as i64;
            a.push(s);
        }
        if size >= chunk_size {
            break;
        }
    }
    fps[0].last_n = a.len();
    if allocated { Some(a) } else { None }
}
