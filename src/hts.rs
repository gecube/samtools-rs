//! Input plumbing: opening a path or stdin, BGZF decompression (noodles-bgzf, single- or
//! multi-threaded), virtual offsets (bgzf_tell), the EOF-marker check and its warnings, format detection.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::num::NonZero;
use std::os::unix::fs::FileExt;
use std::sync::Arc;
use std::sync::atomic::{AtomicU32, AtomicU64, Ordering};

use noodles_bgzf as bgzf;

pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

pub use crate::htslog::{hts_log_warning, log_enabled, perror, set_log_level};

/// parse_sam_global_opt's `--verbosity` (parse_int_value into hts_verbose): false, after "Invalid verbosity value.",
/// for anything but a whole int (strtol: leading space and a sign allowed, nothing after).
pub fn parse_verbosity(a: &[u8]) -> bool {
    match crate::getopt::parse_int(a).and_then(|v| i32::try_from(v).ok()) {
        Some(v) => {
            set_log_level(v);
            true
        }
        None => {
            eprintln!("Invalid verbosity value.");
            false
        }
    }
}

unsafe extern "C" {
    fn strerror(errnum: i32) -> *const std::ffi::c_char;
}

pub const ENOEXEC: i32 = 8;
pub const ENOENT: i32 = 2;
pub const EINVAL: i32 = 22;

/// strerror as the platform's libc words it.
pub fn strerror_text(errno: i32) -> String {
    // SAFETY: strerror returns a NUL-terminated string that stays valid until the next call; it is copied at once.
    unsafe { std::ffi::CStr::from_ptr(strerror(errno)) }.to_string_lossy().into_owned()
}

/// hts_hopen's failure as hts_open_format reports it: hts_hopen's line, then hts_open_format's with the errno.
pub fn log_hopen_failure(path: &str, errno: i32) {
    hts_err!("[E::hts_hopen] Failed to open file {path}");
    hts_err!("[E::hts_open_format] Failed to open file \"{path}\" : {}", strerror_text(errno));
}

/// hts_open_format's line for a file that cannot be opened or read (a directory has hts_hopen's before it); the errno.
pub fn log_open_failure(path: &str, e: &io::Error) -> i32 {
    let errno = e.raw_os_error().unwrap_or(0);
    if errno == 21 {
        hts_err!("[E::hts_hopen] Failed to open file {path}");
    }
    hts_err!("[E::hts_open_format] Failed to open file \"{path}\" : {}", strerror_text(errno));
    errno
}

/// A CRAM input whose reference (--reference, --input-fmt-option reference=) cannot be read: hts_opt_apply fails in
/// hts_open_format. Its line, and the errno the command goes on to print.
pub fn bad_reference(path: &str) -> i32 {
    hts_err!("[E::hts_open_format] Failed to open file \"{path}\" : {}", strerror_text(EINVAL));
    EINVAL
}

/// hts_detect_format2 for data that is neither compressed nor of a known format: text_format when its first 1024
/// bytes are text (is_text_only: no control character but TAB, CR and LF), else unknown_format, which hts_hopen
/// refuses with EFTYPE (ENOEXEC where the platform has no EFTYPE, as htslib is built on Linux and macOS).
pub fn is_unknown_binary(head: &[u8]) -> bool {
    !head.is_empty() && !head.iter().take(1024).all(|&c| c >= b' ' || c == b'\t' || c == b'\r' || c == b'\n')
}

/// hts_hopen's refusal of an unknown binary format (errno EFTYPE): both lines; returns that errno's text.
pub fn refuse_unknown_format(path: &str) -> String {
    log_hopen_failure(path, ENOEXEC);
    strerror_text(ENOEXEC)
}


/// bgzf_check_EOF_common on an open file: Ok(1) the file ends with the EOF block, Ok(0) it does not (or is shorter
/// than one: htslib takes EINVAL from the seek as that), Ok(2) it cannot seek (a pipe: ESPIPE), Err(errno) a failure.
/// pread leaves the file offset alone, where htslib seeks to the end and back.
fn check_eof_file(f: &File) -> Result<i32, i32> {
    let md = f.metadata().map_err(|e| e.raw_os_error().unwrap_or(0))?;
    if !md.is_file() {
        return Ok(2);
    }
    let len = md.len();
    if len < 28 {
        return Ok(0);
    }
    let mut b = [0u8; 28];
    // A short read (the file shrank) fails in htslib's hread check, with errno left as it was.
    f.read_exact_at(&mut b, len - 28).map_err(|e| e.raw_os_error().unwrap_or(0))?;
    Ok((b == BGZF_EOF) as i32)
}

/// fd 0 as a File that is never closed.
fn stdin_file() -> std::mem::ManuallyDrop<File> {
    use std::os::fd::FromRawFd;
    // SAFETY: fd 0 stays open for the life of the process; ManuallyDrop keeps it from being closed.
    std::mem::ManuallyDrop::new(unsafe { File::from_raw_fd(0) })
}

enum SrcKind {
    File(File),
    Stdin(io::BufReader<Fd0>),
}

/// fd 0, read directly rather than through std's 8 KiB `Stdin` buffer. Wrapped in a buffer of the size htslib's
/// hFILE gives it (hfile.c `blksize`, clamped by `hfile_init` for reading: 128 KiB for a pipe, else st_blksize), so a
/// command reads a pipe in the same chunks samtools does. That decides how much of an upstream writer's output is
/// taken before a command exits early: with 8 KiB reads, `bcftools view -Ou | bcftools query` with a format the
/// header lacks left the writer blocked on a full Linux pipe and killed by SIGPIPE where bcftools' view exits 0.
pub struct Fd0(std::mem::ManuallyDrop<File>);

impl Read for Fd0 {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        (&*self.0).read(buf)
    }
}

fn stdin_src() -> io::BufReader<Fd0> {
    use std::os::fd::FromRawFd;
    use std::os::unix::fs::{FileTypeExt, MetadataExt};
    const MAXCAP: usize = 128 * 1024;
    // SAFETY: fd 0 stays open for the life of the process; ManuallyDrop keeps it from being closed here.
    let f = std::mem::ManuallyDrop::new(unsafe { File::from_raw_fd(0) });
    let cap = match f.metadata() {
        Ok(m) if m.file_type().is_fifo() => MAXCAP,
        Ok(m) if m.blksize() > 0 => (m.blksize() as usize).min(MAXCAP),
        _ => MAXCAP,
    };
    io::BufReader::with_capacity(cap, Fd0(f))
}

/// The compressed stream, tracking its offset (shared with the multithreaded reader's thread) so
/// a block header cut short at EOF can be told from a clean EOF.
pub struct Src {
    kind: SrcKind,
    pos: Arc<AtomicU64>,
    /// The last four bytes handed out, little-endian (u32::MAX before any): at the end of a BGZF stream, the last
    /// block's ISIZE, 0 when that block was empty (the EOF block is).
    tail: Arc<AtomicU32>,
    /// Bytes read ahead by peek() and not yet handed out.
    pre: Vec<u8>,
    pre_off: usize,
    /// The last HIST bytes handed out, by stream offset modulo HIST (single-threaded BGZF only): the header of a
    /// block cut short, for bgzf_read_block's message, even on a pipe.
    hist: Option<Arc<std::sync::Mutex<Box<[u8]>>>>,
}

/// More than a BGZF block (64 KiB) with its header.
const HIST: usize = 1 << 17;

impl Src {
    fn raw_read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        Self::kind_read(&mut self.kind, buf)
    }

    fn kind_read(kind: &mut SrcKind, buf: &mut [u8]) -> io::Result<usize> {
        match kind {
            SrcKind::File(f) => f.read(buf),
            SrcKind::Stdin(s) => s.read(buf),
        }
    }

    pub(crate) fn fill_pre(&mut self, n: usize) -> io::Result<()> {
        if self.pre_off > 0 {
            self.pre.drain(..self.pre_off);
            self.pre_off = 0;
        }
        while self.pre.len() < n {
            let old = self.pre.len();
            self.pre.resize(n, 0);
            let k = loop {
                match Self::kind_read(&mut self.kind, &mut self.pre[old..]) {
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                    r => break r,
                }
            };
            match k {
                Ok(k) => {
                    self.pre.truncate(old + k);
                    if k == 0 {
                        break;
                    }
                }
                Err(e) => {
                    self.pre.truncate(old);
                    return Err(e);
                }
            }
        }
        Ok(())
    }

    pub(crate) fn pre_slice(&self) -> &[u8] {
        &self.pre[self.pre_off..]
    }

    /// bgzf_check_EOF on this stream (see check_eof_file); stdin is checked as htslib checks fd 0: a regular file
    /// redirected to it can be, a pipe cannot.
    pub fn check_eof(&self) -> Result<i32, i32> {
        match &self.kind {
            SrcKind::File(f) => check_eof_file(f),
            SrcKind::Stdin(s) => check_eof_file(&s.get_ref().0),
        }
    }

    /// The last `n` bytes of the stream, read with pread (the offset stays): cram_check_EOF's seek to the end, on
    /// stdin too when a regular file is redirected to it. Err(2) when it cannot seek (a pipe), Err(-1) when shorter.
    pub fn tail(&self, n: usize) -> Result<Vec<u8>, i32> {
        let f: &File = match &self.kind {
            SrcKind::File(f) => f,
            SrcKind::Stdin(s) => &s.get_ref().0,
        };
        let md = f.metadata().map_err(|_| -1)?;
        if !md.is_file() {
            return Err(2);
        }
        if md.len() < n as u64 {
            return Err(-1);
        }
        let mut b = vec![0u8; n];
        f.read_exact_at(&mut b, md.len() - n as u64).map_err(|_| -1)?;
        Ok(b)
    }
}

impl Read for Src {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = if self.pre_off < self.pre.len() {
            let k = buf.len().min(self.pre.len() - self.pre_off);
            buf[..k].copy_from_slice(&self.pre[self.pre_off..self.pre_off + k]);
            self.pre_off += k;
            if self.pre_off == self.pre.len() {
                self.pre.clear();
                self.pre_off = 0;
            }
            k
        } else {
            self.raw_read(buf)?
        };
        let at = self.pos.fetch_add(n as u64, Ordering::Relaxed);
        if let Some(h) = &self.hist {
            let mut h = h.lock().unwrap();
            // The last HIST bytes read, at their offsets modulo HIST (two copies around the ring's end).
            let src = &buf[n.saturating_sub(HIST)..n];
            let start = (at as usize + n.saturating_sub(HIST)) % HIST;
            let first = src.len().min(HIST - start);
            h[start..start + first].copy_from_slice(&src[..first]);
            h[..src.len() - first].copy_from_slice(&src[first..]);
        }
        if n >= 4 {
            self.tail.store(u32::from_le_bytes([buf[n - 4], buf[n - 3], buf[n - 2], buf[n - 1]]), Ordering::Relaxed);
        } else if n > 0 {
            let mut t = self.tail.load(Ordering::Relaxed);
            for &c in &buf[..n] {
                t = (t >> 8) | (u32::from(c) << 24);
            }
            self.tail.store(t, Ordering::Relaxed);
        }
        Ok(n)
    }
}

impl Seek for Src {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        let pos = match pos {
            SeekFrom::Current(d) => SeekFrom::Current(d - (self.pre.len() - self.pre_off) as i64),
            p => p,
        };
        self.pre.clear();
        self.pre_off = 0;
        let p = match &mut self.kind {
            SrcKind::File(f) => f.seek(pos),
            SrcKind::Stdin(_) => Err(io::Error::from(io::ErrorKind::Unsupported)),
        }?;
        self.pos.store(p, Ordering::Relaxed);
        Ok(p)
    }
}

pub fn open_src(path: &str) -> io::Result<Src> {
    if path == "-" { Ok(src_of(SrcKind::Stdin(stdin_src()))) } else { Ok(src_of(SrcKind::File(File::open(path)?))) }
}

/// An open file, read from where it stands, which must be its start.
pub fn file_src(f: File) -> Src {
    src_of(SrcKind::File(f))
}

fn src_of(kind: SrcKind) -> Src {
    Src {
        kind,
        pos: Arc::new(AtomicU64::new(0)),
        tail: Arc::new(AtomicU32::new(u32::MAX)),
        pre: Vec::new(),
        pre_off: 0,
        hist: None,
    }
}

pub enum Rd {
    St(bgzf::io::Reader<Src>),
    Mt(bgzf::io::MultithreadedReader<Src>),
    /// htslib's way: batches of blocks inflated with libdeflate on the threads (crate::bgzf_mt).
    Own(crate::bgzf_mt::MtReader),
}

pub struct Bgzf {
    rd: Rd,
    src_pos: Arc<AtomicU64>,
    src_tail: Arc<AtomicU32>,
    /// bgzf_check_EOF's answer, taken when the stream is opened (htslib asks in bam_hdr_read, of the same file; the
    /// stream moves to the multithreaded reader's thread here).
    has_eof: Result<i32, i32>,
    /// fp->no_eof_block: a missing EOF block was found by bgzf_check_EOF or reported at the end of the data, so the
    /// end of the data does not report it (again).
    no_eof_block: bool,
    /// fp->errcode after a block cut short: BGZF_ERR_HEADER (2) or BGZF_ERR_IO (4), and BGZF_ERR_ZLIB (1) once
    /// bgzf_read has reported it. Later reads fail at once, and closing the file fails (-1).
    errcode: i32,
    /// The source's history (Src::hist), when block errors are reported as the single-threaded reader does.
    hist: Option<Arc<std::sync::Mutex<Box<[u8]>>>>,
    /// fp->filter of a BAM opened with one: what sam_read1 passes over (view::sam_read1).
    pub filter: Option<Box<crate::expr::InFilter>>,
}

/// BGZF_ERR_ZLIB, BGZF_ERR_HEADER, BGZF_ERR_IO
const ERR_ZLIB: i32 = 1;
const ERR_HEADER: i32 = 2;
const ERR_IO: i32 = 4;
const ERR_CRC: i32 = 32;

impl crate::bam::BamRead for Bgzf {
    #[inline]
    fn read_full(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        Bgzf::read_full(self, buf)
    }
    fn check_eof(&mut self) -> Result<i32, i32> {
        Bgzf::check_eof(self)
    }
}

impl Bgzf {
    /// `threads` as samtools' -@ (extra threads); 0 means single-threaded.
    pub fn new(src: Src, threads: usize) -> Self {
        Self::with_report(src, threads, threads == 0)
    }

    /// As `new`, decompressing on `threads` threads but reporting a damaged block as htslib's single-threaded
    /// reader does (merge: samtools reads its inputs on the calling thread).
    pub fn new_st_errors(src: Src, threads: usize) -> Self {
        Self::with_report(src, threads, true)
    }

    /// As `new`, for the readers whose main thread does the most work per byte (view's BAM input): with -@ and
    /// SAMTOOLS_RS_ACCEL=bgzf, as every reader then, batches of blocks inflated on the threads (crate::bgzf_mt).
    pub fn new_batched(src: Src, threads: usize) -> Self {
        Self::new(src, threads)
    }

    /// Decompressing on the calling thread, a damaged block failing silently as with htslib's multithreaded
    /// reader (sort reads its temporary files in batches on a pool of threads, as samtools reads them on its pool).
    pub fn new_pooled(src: Src) -> Self {
        Self::with_report(src, 0, false)
    }

    fn with_report(mut src: Src, threads: usize, st: bool) -> Self {
        let src_pos = src.pos.clone();
        let src_tail = src.tail.clone();
        let has_eof = src.check_eof();
        let hist = st.then(|| Arc::new(std::sync::Mutex::new(vec![0u8; HIST].into_boxed_slice())));
        src.hist = hist.clone();
        let rd = match NonZero::new(threads) {
            None => Rd::St(bgzf::io::Reader::new(src)),
            // SAMTOOLS_RS_ACCEL=bgzf: htslib's way, batches of blocks inflated with libdeflate on the threads
            Some(n) if crate::accel::bgzf() => Rd::Own(crate::bgzf_mt::MtReader::new(src, n.get())),
            Some(n) => Rd::Mt(bgzf::io::MultithreadedReader::with_worker_count(n, src)),
        };
        Bgzf { rd, src_pos, src_tail, has_eof, no_eof_block: false, errcode: 0, hist, filter: None }
    }

    /// `n` bytes of the stream from offset `off`, while they are still in the history.
    fn hist_at(&self, off: u64, n: usize) -> Option<Vec<u8>> {
        let h = self.hist.as_ref()?.lock().ok()?;
        let end = self.src_pos.load(Ordering::Relaxed);
        if off + n as u64 > end || end - off > HIST as u64 {
            return None;
        }
        Some((0..n).map(|i| h[(off as usize + i) % HIST]).collect())
    }

    /// fp->errcode is set: hts_close (bgzf_close) on this file returns -1.
    pub fn failed(&self) -> bool {
        self.errcode != 0
    }

    /// bgzf_read_block on a block cut short by the end of the data, the header (`header`: fewer than 18 bytes
    /// left) or its data: htslib's message, and fp->errcode. The multithreaded reader's thread finds it, says
    /// nothing, and the reader ends with BGZF_ERR_IO (mt_destroy). The error to hand on.
    fn block_cut(&mut self, header: bool) -> io::Error {
        let err = io::Error::new(io::ErrorKind::UnexpectedEof, "truncated BGZF block");
        if self.hist.is_none() {
            self.errcode = ERR_IO;
            return err;
        }
        let addr = self.block_end();
        let got = self.src_pos.load(Ordering::Relaxed).saturating_sub(addr);
        if header {
            self.errcode |= ERR_HEADER;
            hts_err!("[E::bgzf_read_block] Failed to read BGZF header at offset {addr}");
            return err;
        }
        self.errcode |= ERR_IO;
        if let Some(h) = self.hist_at(addr, 18) {
            let remaining = u16::from_le_bytes([h[16], h[17]]) as i64 + 1 - 18;
            hts_err!(
                "[E::bgzf_read_block] Failed to read BGZF block data at offset {addr} expected {remaining} bytes; hread returned {}",
                got as i64 - 18
            );
        }
        err
    }

    /// bgzf_read's report of a failed bgzf_read_block, `n` bytes into a read of `len`.
    pub fn read_failed(&mut self, n: usize, len: usize) {
        hts_err!("[E::bgzf_read] Read block operation failed with error {} after {n} of {len} bytes", self.errcode);
        self.errcode |= ERR_ZLIB;
    }

    /// A read error from noodles: a block cut short gets htslib's report (see block_cut); others pass as they are.
    fn read_err(&mut self, e: io::Error) -> io::Error {
        if e.kind() == io::ErrorKind::UnexpectedEof && self.errcode == 0 { self.block_cut(false) } else { e }
    }

    /// bgzf_check_EOF: Ok(1) the EOF block is there, Ok(0) not, Ok(2) the stream cannot seek, Err(errno).
    pub fn check_eof(&mut self) -> Result<i32, i32> {
        self.no_eof_block = self.has_eof == Ok(0);
        self.has_eof
    }

    /// Compressed offset just past the last block decoded.
    fn block_end(&self) -> u64 {
        match &self.rd {
            Rd::St(r) => r.position(),
            Rd::Mt(r) => r.position(),
            Rd::Own(r) => r.position(),
        }
    }

    /// For block-level copies (cat, reheader): the rest of the current block's uncompressed data
    /// (htslib's uncompressed_block + block_offset) and the compressed stream positioned after it.
    pub fn into_remainder_and_raw(self) -> Option<(Vec<u8>, Src)> {
        use std::io::BufRead;
        match self.rd {
            Rd::St(mut r) => {
                let vp = r.virtual_position();
                let rem = if vp.compressed() < r.position() { r.fill_buf().ok()?.to_vec() } else { Vec::new() };
                Some((rem, r.into_inner()))
            }
            Rd::Mt(_) | Rd::Own(_) => None,
        }
    }

    /// bgzf_tell(): the virtual offset of the next byte to read.
    pub fn tell(&self) -> u64 {
        match &self.rd {
            Rd::St(r) => u64::from(r.virtual_position()),
            Rd::Mt(r) => u64::from(r.virtual_position()),
            Rd::Own(r) => r.virtual_position(),
        }
    }

    pub fn seek(&mut self, voff: u64) -> io::Result<()> {
        let vp = bgzf::VirtualPosition::from(voff);
        match &mut self.rd {
            Rd::St(r) => r.seek(vp).map(|_| ()),
            Rd::Mt(r) => {
                use noodles_bgzf::io::Seek as _;
                r.seek_to_virtual_position(vp).map(|_| ())
            }
            Rd::Own(r) => r.seek_to_virtual_position(voff),
        }
    }

    /// The end of the data, as bgzf_read_block sees it.
    fn at_end(&mut self) -> io::Result<()> {
        // findings/noodles-bgzf-truncated-header-eof.md: noodles-bgzf reports a block
        // header cut short by EOF as a clean EOF; htslib fails ("Failed to read BGZF
        // header"). Bytes consumed past the last whole block mean such a stub.
        if self.src_pos.load(Ordering::Relaxed) > self.block_end() {
            return Err(self.block_cut(true));
        }
        // bgzf_read_block at the end of the data: the last block was not empty, so there was no EOF
        // block. Reported once, and not when bgzf_check_EOF found it missing already: in practice on a
        // stream that cannot seek (a pipe), where the check could not look.
        if !self.no_eof_block && self.src_tail.load(Ordering::Relaxed) != 0 {
            self.no_eof_block = true;
            hts_log_warning("bgzf_read_block", "EOF marker is absent. The input may be truncated");
        }
        Ok(())
    }

    /// bgzf_peek: the next byte without consuming it; None at the end of the data.
    pub fn peek_byte(&mut self) -> io::Result<Option<u8>> {
        use std::io::BufRead;
        let peek_failed = |b: &mut Self, e: io::Error| {
            hts_err!("[E::bgzf_peek] Read block operation failed with error {}", b.errcode);
            b.errcode = ERR_ZLIB;
            e
        };
        if self.errcode != 0 {
            return Err(peek_failed(self, io::Error::from(io::ErrorKind::UnexpectedEof)));
        }
        let buf = match &mut self.rd {
            Rd::St(r) => r.fill_buf(),
            Rd::Mt(r) => r.fill_buf(),
            Rd::Own(r) => r.fill_buf(),
        };
        match buf {
            Ok(b) => Ok(b.first().copied()),
            Err(e) => {
                let e = self.read_err(e);
                Err(if self.errcode != 0 { peek_failed(self, e) } else { e })
            }
        }
    }

    /// bgzf_read_block: the rest of the current block, or the next block that is not empty, in `out` (its old contents
    /// gone), and that block's address in the compressed file. Nothing at the end of the data. A damaged block is
    /// reported as bgzf_read_block reports it, and later reads fail at once.
    pub fn read_block(&mut self, out: &mut Vec<u8>) -> io::Result<u64> {
        use std::io::BufRead;
        out.clear();
        if self.errcode != 0 {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        let buf = loop {
            let buf = match &mut self.rd {
                Rd::St(r) => r.fill_buf(),
                Rd::Mt(r) => r.fill_buf(),
                Rd::Own(r) => r.fill_buf(),
            };
            match buf {
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                r => break r,
            }
        };
        match buf {
            Ok(b) => out.extend_from_slice(b),
            Err(e) => return Err(self.block_bad(e)),
        }
        if out.is_empty() {
            return self.at_end().map(|_| 0);
        }
        let at = self.tell() >> 16;
        match &mut self.rd {
            Rd::St(r) => r.consume(out.len()),
            Rd::Mt(r) => r.consume(out.len()),
            Rd::Own(r) => r.consume(out.len()),
        }
        Ok(at)
    }

    /// bgzf_seek to the block at `addr` in the compressed file, and bgzf_read_block.
    pub fn read_block_at(&mut self, addr: u64, out: &mut Vec<u8>) -> io::Result<u64> {
        out.clear();
        match self.seek(addr << 16) {
            Ok(()) => self.read_block(out),
            Err(e) => Err(self.block_bad(e)),
        }
    }

    /// fp->errcode |= BGZF_ERR_IO: nothing can be read from now on.
    pub fn fail(&mut self) {
        self.errcode |= ERR_IO;
    }

    /// A block that cannot be read: htslib's line for it, and fp->errcode.
    fn block_bad(&mut self, e: io::Error) -> io::Error {
        use libdeflater::DecompressionError::*;
        let e = self.read_err(e);
        if self.errcode != 0 {
            return e;
        }
        self.errcode = ERR_ZLIB;
        let msg = e.to_string();
        match e.get_ref().and_then(|e| e.downcast_ref()) {
            Some(BadData) => hts_err!("[E::bgzf_uncompress] Inflate operation failed: 1"),
            Some(InsufficientSpace) => hts_err!("[E::bgzf_uncompress] Inflate operation failed: 3"),
            None if msg.contains("checksum") => {
                self.errcode = ERR_ZLIB | ERR_CRC;
                hts_err!("[E::bgzf_uncompress] CRC32 checksum mismatch");
            }
            None if msg.contains("header") => {
                self.errcode = ERR_HEADER;
                hts_err!("[E::bgzf_read_block] Invalid BGZF header at offset {}", self.block_end());
            }
            None => hts_err!("[E::bgzf_read_block] {msg}"),
        }
        e
    }

    /// bgzf_getline with '\n': a line without its '\n' (and a '\r' before it). Ok(false) at the end of the data.
    /// tell() after it is the virtual offset of the next line, as for sam_index.
    pub fn getline(&mut self, line: &mut Vec<u8>) -> io::Result<bool> {
        use std::io::BufRead;
        line.clear();
        let mut any = false;
        if self.errcode != 0 {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        loop {
            let buf = match &mut self.rd {
                Rd::St(r) => r.fill_buf(),
                Rd::Mt(r) => r.fill_buf(),
                Rd::Own(r) => r.fill_buf(),
            };
            let buf = match buf {
                Ok(b) => b,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(self.read_err(e)),
            };
            if buf.is_empty() {
                self.at_end()?;
                if !any {
                    return Ok(false);
                }
                break;
            }
            any = true;
            let (n, done) = match crate::seqtext::find_byte(buf, b'\n') {
                Some(p) => {
                    line.extend_from_slice(&buf[..p]);
                    (p + 1, true)
                }
                None => {
                    line.extend_from_slice(buf);
                    (buf.len(), false)
                }
            };
            match &mut self.rd {
                Rd::St(r) => r.consume(n),
                Rd::Mt(r) => r.consume(n),
                Rd::Own(r) => r.consume(n),
            }
            if done {
                break;
            }
        }
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        Ok(true)
    }

    /// Reads exactly buf.len() bytes, or fewer at EOF; returns the count. Errors are I/O or
    /// decompression failures.
    #[inline]
    pub fn read_full(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut n = 0;
        if self.errcode != 0 && !buf.is_empty() {
            self.read_failed(0, buf.len());
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        while n < buf.len() {
            let r = match &mut self.rd {
                Rd::St(r) => r.read(&mut buf[n..]),
                Rd::Mt(r) => r.read(&mut buf[n..]),
                Rd::Own(r) => r.read(&mut buf[n..]),
            };
            let e = match r {
                Ok(0) => match self.at_end() {
                    Ok(()) => break,
                    Err(e) => e,
                },
                Ok(k) => {
                    n += k;
                    continue;
                }
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => self.read_err(e),
            };
            if self.errcode != 0 {
                self.read_failed(n, buf.len());
            }
            return Err(e);
        }
        Ok(n)
    }
}

/// bgzf_check_EOF on a path ("-": stdin, checked when it is a regular file): 1 has the EOF block, 0 not, 2 cannot
/// seek, -1 error.
pub fn check_eof_path(path: &str) -> i32 {
    let r = if path == "-" {
        check_eof_file(&stdin_file())
    } else {
        let Ok(f) = File::open(path) else { return -1 };
        check_eof_file(&f)
    };
    r.unwrap_or(-1)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Format {
    Empty,
    Bam,
    Cram,
    /// Anything we do not read (text, plain gzip, other binary).
    Other,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Compression {
    None,
    Gzip,
    Bgzf,
}

/// A subset of hts_detect_format2 sufficient for BAM: compression from the magic bytes, BAM
/// from the first decompressed bytes.
pub fn detect_path(path: &str) -> io::Result<(Format, Compression)> {
    let mut f = File::open(path)?;
    let mut s = [0u8; 18];
    let mut len = 0;
    while len < s.len() {
        let k = f.read(&mut s[len..])?;
        if k == 0 {
            break;
        }
        len += k;
    }
    if len >= 2 && s[0] == 0x1f && s[1] == 0x8b {
        let comp = if len >= 18 && (s[3] & 4) != 0 && &s[12..16] == b"BC\x02\x00" { Compression::Bgzf } else { Compression::Gzip };
        if comp == Compression::Bgzf {
            f.seek(SeekFrom::Start(0))?;
            let mut r = bgzf::io::Reader::new(f);
            let mut m = [0u8; 4];
            let mut n = 0;
            while n < 4 {
                match r.read(&mut m[n..]) {
                    Ok(0) => break,
                    Ok(k) => n += k,
                    Err(_) => break,
                }
            }
            if n == 0 {
                return Ok((Format::Empty, comp));
            }
            if n == 4 && &m == b"BAM\x01" {
                return Ok((Format::Bam, comp));
            }
        }
        return Ok((Format::Other, comp));
    }
    if len == 0 {
        return Ok((Format::Empty, Compression::None));
    }
    if crate::cram::is_cram(&s[..len]) {
        return Ok((Format::Cram, Compression::None));
    }
    Ok((Format::Other, Compression::None))
}
