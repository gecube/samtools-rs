//! Input plumbing: opening a path or stdin, BGZF decompression (noodles-bgzf, single- or
//! multi-threaded), virtual offsets (bgzf_tell), the EOF-marker check, format detection.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::num::NonZero;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use noodles_bgzf as bgzf;

pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00, 0x1b, 0x00, 0x03,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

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
    /// Bytes read ahead by peek() and not yet handed out.
    pre: Vec<u8>,
    pre_off: usize,
}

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
        self.pos.fetch_add(n as u64, Ordering::Relaxed);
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
    let kind = if path == "-" { SrcKind::Stdin(stdin_src()) } else { SrcKind::File(File::open(path)?) };
    Ok(Src { kind, pos: Arc::new(AtomicU64::new(0)), pre: Vec::new(), pre_off: 0 })
}

pub enum Rd {
    St(bgzf::io::Reader<Src>),
    Mt(bgzf::io::MultithreadedReader<Src>),
}

pub struct Bgzf {
    rd: Rd,
    src_pos: Arc<AtomicU64>,
}

impl Bgzf {
    /// `threads` as samtools' -@ (extra threads); 0 means single-threaded.
    pub fn new(src: Src, threads: usize) -> Self {
        let src_pos = src.pos.clone();
        let rd = match NonZero::new(threads) {
            None => Rd::St(bgzf::io::Reader::new(src)),
            Some(n) => Rd::Mt(bgzf::io::MultithreadedReader::with_worker_count(n, src)),
        };
        Bgzf { rd, src_pos }
    }

    /// Compressed offset just past the last block decoded.
    fn block_end(&self) -> u64 {
        match &self.rd {
            Rd::St(r) => r.position(),
            Rd::Mt(r) => r.position(),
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
            Rd::Mt(_) => None,
        }
    }

    /// bgzf_tell(): the virtual offset of the next byte to read.
    pub fn tell(&self) -> u64 {
        match &self.rd {
            Rd::St(r) => u64::from(r.virtual_position()),
            Rd::Mt(r) => u64::from(r.virtual_position()),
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
        }
    }

    /// Reads exactly buf.len() bytes, or fewer at EOF; returns the count. Errors are I/O or
    /// decompression failures.
    #[inline]
    pub fn read_full(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut n = 0;
        while n < buf.len() {
            let r = match &mut self.rd {
                Rd::St(r) => r.read(&mut buf[n..]),
                Rd::Mt(r) => r.read(&mut buf[n..]),
            };
            match r {
                Ok(0) => {
                    // findings/noodles-bgzf-truncated-header-eof.md: noodles-bgzf reports a block
                    // header cut short by EOF as a clean EOF; htslib fails ("Failed to read BGZF
                    // header"). Bytes consumed past the last whole block mean such a stub.
                    if self.src_pos.load(Ordering::Relaxed) > self.block_end() {
                        return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "truncated BGZF block header"));
                    }
                    break;
                }
                Ok(k) => n += k,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        Ok(n)
    }
}

/// bgzf_check_EOF on a path: 1 has the EOF block, 0 not, 2 cannot seek, -1 error.
pub fn check_eof_path(path: &str) -> i32 {
    if path == "-" {
        return 2;
    }
    let Ok(mut f) = File::open(path) else { return -1 };
    let Ok(len) = f.seek(SeekFrom::End(0)) else { return 2 };
    if len < 28 {
        return 0;
    }
    if f.seek(SeekFrom::Start(len - 28)).is_err() {
        return -1;
    }
    let mut b = [0u8; 28];
    if f.read_exact(&mut b).is_err() {
        return -1;
    }
    (b == BGZF_EOF) as i32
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
