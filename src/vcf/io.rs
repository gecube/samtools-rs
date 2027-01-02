//! VCF (plain, gzip, BGZF) and BCF input with htslib's virtual offsets, and VCF/BCF output.
//! Follows the Go port's internal/vcf/io.go; BGZF blocks are read here (libdeflate, CRC checked) so a line's
//! virtual offset is taken at its end exactly as htslib's bgzf_getline leaves bgzf_tell.

use super::hdr::*;
use super::rec::*;
use crate::hts::{open_src, Src};
use crate::out::{open_out, BgzfOut};
use crate::textin::Gunzip;
use crate::tpool::Pool;
use std::borrow::Cow;
use std::collections::VecDeque;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom, Write};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Comp {
    Plain,
    Gzip,
    Bgzf,
}

#[derive(Debug)]
pub enum OpenErr {
    Format,
    Empty,
    Io(io::Error),
}

/// A BGZF block as read, before it is inflated.
enum Frame {
    /// The whole block is in the buffer; its deflate data starts at this offset (8 bytes of CRC and length follow it).
    Block(usize),
    /// The end of the data.
    End,
    /// The data ended within the block: in its header or not, the bytes there were, the bytes wanted.
    Cut(bool, usize, usize),
}

/// A block read ahead of the caller, in file order.
enum Ahead {
    /// Given to the threads; the block's address and the next one's.
    Block(u64, u64),
    End,
    Cut(bool, usize, usize),
    Err(io::Error),
}

/// (the block, where its deflate data starts, a buffer for its data)
type IJob = (Vec<u8>, usize, Vec<u8>);
type IRes = (Vec<u8>, Vec<u8>, io::Result<()>);

/// Blocks inflated on threads: the caller reads them, and takes their data in order.
struct Inflater {
    pool: Pool<IJob, IRes>,
    queue: VecDeque<Ahead>,
    /// Blocks in flight at most: two at the start and after a seek (a region may need no more), then up to `max`.
    depth: usize,
    max: usize,
    spare: Vec<(Vec<u8>, Vec<u8>)>,
}

impl Inflater {
    fn new(threads: usize) -> Inflater {
        let pool = Pool::new(threads, |(frame, at, mut data): IJob| {
            thread_local!(static DEC: std::cell::RefCell<libdeflater::Decompressor> = std::cell::RefCell::new(libdeflater::Decompressor::new()));
            data.clear();
            let r = DEC.with(|d| inflate(&mut d.borrow_mut(), &frame, at, &mut data));
            (frame, data, r)
        });
        Inflater { pool, queue: VecDeque::new(), depth: 2, max: 8 * threads.max(1), spare: Vec::new() }
    }

    /// Forgets what was read ahead (a seek).
    fn clear(&mut self) {
        while let Some((f, d, _)) = self.pool.next_result_wait() {
            self.spare.push((f, d));
        }
        self.queue.clear();
        self.depth = 2;
    }
}

fn bad_block() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "bad BGZF block")
}

/// Appends the data of a block to `out`, which is left as it was on an error.
fn inflate(dec: &mut libdeflater::Decompressor, frame: &[u8], at: usize, out: &mut Vec<u8>) -> io::Result<()> {
    let end = frame.len() - 8;
    let crc = u32::from_le_bytes(frame[end..end + 4].try_into().unwrap());
    let start = out.len();
    out.resize(start + 65536, 0);
    let r = match dec.deflate_decompress(&frame[at..end], &mut out[start..]) {
        Ok(k) if libdeflater::crc32(&out[start..start + k]) == crc => Ok(k),
        Ok(_) => Err(io::Error::new(io::ErrorKind::InvalidData, "CRC32 checksum mismatch")),
        Err(_) => Err(bad_block()),
    };
    out.truncate(start + *r.as_ref().unwrap_or(&0));
    r.map(|_| ())
}

/// BGZF blocks read one by one: (compressed address, data). Empty blocks are skipped as htslib does for tell.
struct Blocks {
    src: Src,
    /// The address after the last block handed on.
    addr: u64,
    /// The address after the last block read from the file: past `addr` when blocks are read ahead.
    raddr: u64,
    dec: libdeflater::Decompressor,
    frame: Vec<u8>,
    ahead: Option<Inflater>,
    ateof: bool,
    /// fp->last_block_eof: the last block read was empty (as the EOF block is).
    last_empty: bool,
    /// fp->no_eof_block: bgzf_check_EOF found no EOF block, or its absence was reported at the end of the data.
    no_eof_block: bool,
    /// fp->errcode after a block cut short (BGZF_ERR_HEADER 2, BGZF_ERR_IO 4; | BGZF_ERR_ZLIB 1 once bgzf_read
    /// reported it): later reads fail, and hts_close fails.
    errcode: i32,
    /// Read by htslib's multithreaded BGZF reader (--threads): its thread finds a block cut short and says nothing;
    /// the read then fails with BGZF_ERR_IO.
    mt: bool,
}

impl Blocks {
    fn read_exactish(src: &mut Src, buf: &mut [u8]) -> io::Result<usize> {
        let mut n = 0;
        while n < buf.len() {
            match src.read(&mut buf[n..]) {
                Ok(0) => break,
                Ok(k) => n += k,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        Ok(n)
    }

    /// Reads the next block of the file into `b`.
    fn read_frame(&mut self, b: &mut Vec<u8>) -> io::Result<Frame> {
        b.clear();
        b.resize(18, 0);
        let n = Self::read_exactish(&mut self.src, b)?;
        if n == 0 {
            return Ok(Frame::End);
        }
        if n < 18 {
            return Ok(Frame::Cut(true, n, 0));
        }
        if b[0] != 0x1f || b[1] != 0x8b || b[2] != 8 || b[3] & 4 == 0 {
            return Err(bad_block());
        }
        let xlen = u16::from_le_bytes([b[10], b[11]]) as usize;
        if xlen < 6 || b[12] != b'B' || b[13] != b'C' {
            return Err(bad_block());
        }
        let bsize = u16::from_le_bytes([b[16], b[17]]) as usize + 1;
        if bsize < 18 + 8 + (xlen - 6) {
            return Err(bad_block());
        }
        b.resize(bsize, 0);
        let got = Self::read_exactish(&mut self.src, &mut b[18..])?;
        if got < bsize - 18 {
            return Ok(Frame::Cut(false, got, bsize - 18));
        }
        self.raddr += bsize as u64;
        Ok(Frame::Block(12 + xlen))
    }

    /// Reads blocks and gives them to the threads, up to the depth or the end of the data.
    fn read_ahead(&mut self, a: &mut Inflater) {
        while a.queue.len() < a.depth && !matches!(a.queue.back(), Some(Ahead::End | Ahead::Cut(..) | Ahead::Err(_))) {
            let (mut frame, data) = a.spare.pop().unwrap_or_default();
            let addr = self.raddr;
            a.queue.push_back(match self.read_frame(&mut frame) {
                Ok(Frame::Block(at)) => {
                    a.pool.dispatch((frame, at, data));
                    Ahead::Block(addr, self.raddr)
                }
                Ok(Frame::End) => Ahead::End,
                Ok(Frame::Cut(h, got, want)) => Ahead::Cut(h, got, want),
                Err(e) => Ahead::Err(e),
            });
        }
    }

    /// The next block, its data appended to `out`: its address, None at the end of the data.
    fn next_any(&mut self, out: &mut Vec<u8>) -> io::Result<Option<u64>> {
        let base = self.addr;
        let Some(mut a) = self.ahead.take() else {
            let mut frame = std::mem::take(&mut self.frame);
            let r = self.read_frame(&mut frame);
            let r = match r {
                Ok(Frame::Block(at)) => {
                    self.addr = self.raddr;
                    inflate(&mut self.dec, &frame, at, out).map(|_| Some(base))
                }
                Ok(Frame::End) => Ok(None),
                Ok(Frame::Cut(h, got, want)) => Err(self.cut(h, got, want)),
                Err(e) => Err(e),
            };
            self.frame = frame;
            return r;
        };
        self.read_ahead(&mut a);
        let r = match a.queue.pop_front() {
            Some(Ahead::Block(addr, next)) => {
                let (frame, data, r) = a.pool.next_result_wait().expect("a block given to the threads");
                self.addr = next;
                out.extend_from_slice(&data);
                a.spare.push((frame, data));
                a.depth = (a.depth + 1).min(a.max);
                r.map(|_| Some(addr))
            }
            Some(Ahead::End) | None => Ok(None),
            Some(Ahead::Cut(h, got, want)) => Err(self.cut(h, got, want)),
            Some(Ahead::Err(e)) => Err(e),
        };
        self.ahead = Some(a);
        r
    }

    /// The next block with data, appended to `out`: Ok(Some(addr)), Ok(None) at EOF, Err on a damaged block.
    fn next(&mut self, out: &mut Vec<u8>) -> io::Result<Option<u64>> {
        if self.errcode != 0 {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        if self.ateof {
            return Ok(None);
        }
        let had = out.len();
        loop {
            let Some(addr) = self.next_any(out)? else {
                self.ateof = true;
                // bgzf_read_block at the end of the data: a last block with data means there was no EOF block.
                if !self.last_empty && !self.no_eof_block {
                    self.no_eof_block = true;
                    crate::hts::hts_log_warning("bgzf_read_block", "EOF marker is absent. The input may be truncated");
                }
                return Ok(None);
            };
            self.last_empty = out.len() == had;
            if !self.last_empty {
                return Ok(Some(addr));
            }
        }
    }

    /// bgzf_read_block on a block cut short by the end of the data: its header, or its data (`got` of `want`
    /// bytes). htslib's message (not from the multithreaded reader) and fp->errcode.
    fn cut(&mut self, header: bool, got: usize, want: usize) -> io::Error {
        if self.mt {
            self.errcode = 4;
        } else if header {
            self.errcode |= 2;
            warn(&format!("[E::bgzf_read_block] Failed to read BGZF header at offset {}", self.addr));
        } else {
            self.errcode |= 4;
            warn(&format!(
                "[E::bgzf_read_block] Failed to read BGZF block data at offset {} expected {want} bytes; hread returned {got}",
                self.addr
            ));
        }
        io::Error::from(io::ErrorKind::UnexpectedEof)
    }

    fn seek(&mut self, addr: u64) -> io::Result<()> {
        if let Some(a) = &mut self.ahead {
            a.clear();
        }
        self.src.seek(SeekFrom::Start(addr))?;
        (self.addr, self.raddr) = (addr, addr);
        self.ateof = false;
        Ok(())
    }
}

pub struct Reader {
    pub name: String,
    pub comp: Comp,
    pub is_bcf: bool,
    pub header: Header,
    pub no_eof: bool,
    /// bcf1_t's max_unpack for the VCF lines read (0: everything).
    pub max_unpack: u8,
    /// A damaged input (BGZF/BCF read error), as opposed to a VCF parse error.
    pub read_err: bool,
    /// The input was taken for VCF or BCF (bcf_hdr_read went on to parse a header, which may have failed).
    pub detected: bool,
    bg: Option<Blocks>,
    text: Option<Box<dyn BufRead + Send>>,
    blk: Vec<u8>,
    blk_pos: usize,
    blk_base: u64,
    blk_off0: i64,
    next_tell: u64,
    last_end: u64,
    err: Option<io::ErrorKind>,
    pending: Option<Vec<u8>>,
    line: Vec<u8>,
    known: Known,
}

fn trim_cr(l: &mut Vec<u8>) {
    if l.last() == Some(&b'\r') {
        l.pop();
    }
}

/// bgzf_open and bgzf_compression: whether the file starts with a BGZF block.
pub fn is_bgzf(name: &str) -> io::Result<bool> {
    let mut s = open_src(name)?;
    let h = s.peek(18)?;
    Ok(h.len() >= 18 && h[0] == 0x1f && h[1] == 0x8b && h[3] & 4 != 0 && &h[12..16] == b"BC\x02\x00")
}

impl Reader {
    /// Opens a file ("-" = stdin) and reads the header, as hts_open + bcf_hdr_read do.
    pub fn open(name: &str) -> Result<Reader, (Option<Reader>, OpenErr)> {
        Self::open_with(name, false, false)
    }

    /// As `open`, for the synced reader (bcf_sr_add_reader): a BGZF file is checked for its EOF block first, and one
    /// without it is reported and remembered (`no_eof`), for the error at the end.
    pub fn open_sr(name: &str) -> Result<Reader, (Option<Reader>, OpenErr)> {
        Self::open_with(name, true, false)
    }

    /// As `open_sr`, for a caller that has printed the missing EOF block's warning itself (consensus, whose index
    /// lookup comes between that warning and the header).
    pub fn open_sr_warned(name: &str) -> Result<Reader, (Option<Reader>, OpenErr)> {
        Self::open_with(name, true, true)
    }

    fn open_with(name: &str, sr: bool, warned: bool) -> Result<Reader, (Option<Reader>, OpenErr)> {
        let mut src = open_src(name).map_err(|e| (None, OpenErr::Io(e)))?;
        if name != "-" {
            if let Ok(md) = std::fs::metadata(name) {
                if md.is_dir() {
                    return Err((None, OpenErr::Io(io::Error::other("Is a directory"))));
                }
            }
        }
        let head = src.peek(18).map_err(|e| (None, OpenErr::Io(e)))?.to_vec();
        let mut comp = Comp::Plain;
        if head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b {
            comp = Comp::Gzip;
            if head.len() >= 18 && head[3] & 4 != 0 && &head[12..16] == b"BC\x02\x00" {
                comp = Comp::Bgzf;
            }
        }
        let mut r = Reader {
            name: name.to_string(),
            comp,
            is_bcf: false,
            header: Header::new(),
            no_eof: false,
            max_unpack: 0,
            read_err: false,
            detected: false,
            bg: None,
            text: None,
            blk: Vec::new(),
            blk_pos: 0,
            blk_base: 0,
            blk_off0: 0,
            next_tell: 0,
            last_end: 0,
            err: None,
            pending: None,
            line: Vec::new(),
            known: Known::NONE,
        };
        match comp {
            Comp::Bgzf => {
                r.bg = Some(Blocks {
                    src,
                    addr: 0,
                    raddr: 0,
                    dec: libdeflater::Decompressor::new(),
                    frame: Vec::new(),
                    ahead: None,
                    ateof: false,
                    last_empty: false,
                    no_eof_block: false,
                    errcode: 0,
                    mt: false,
                });
            }
            Comp::Gzip => match Gunzip::new(src) {
                Ok(g) => r.text = Some(Box::new(BufReader::with_capacity(1 << 16, g))),
                Err(e) => return Err((None, OpenErr::Io(e))),
            },
            Comp::Plain => r.text = Some(Box::new(BufReader::with_capacity(1 << 16, src))),
        }
        if sr && let Some(bg) = &mut r.bg {
            // bgzf_check_EOF before anything is read: stdin when it is a regular file too; a pipe cannot be checked
            // (2), and gets bgzf_read_block's warning instead if its data ends without the EOF block.
            let e = bg.src.check_eof();
            bg.no_eof_block = e == Ok(0);
            if e == Ok(0) {
                r.no_eof = true;
                if !warned {
                    warn(&format!("[W::bcf_sr_add_hreader] No BGZF EOF marker; file '{}' may be truncated", name));
                }
            }
        }
        let peek = r.peek(5).to_vec();
        if peek.is_empty() {
            if r.err.is_none() || r.err == Some(io::ErrorKind::UnexpectedEof) {
                return Err((Some(r), OpenErr::Empty));
            }
            let k = r.err.unwrap();
            return Err((Some(r), OpenErr::Io(io::Error::from(k))));
        }
        if peek.len() >= 3 && &peek[..3] == b"BCF" {
            r.is_bcf = true;
            r.detected = true;
            let res = r.read_bcf_header();
            return match res {
                Ok(()) => Ok(r),
                Err(e) => Err((Some(r), e)),
            };
        }
        if r.peek(16) != b"##fileformat=VCF" {
            return Err((Some(r), OpenErr::Format));
        }
        r.detected = true;
        let res = r.read_vcf_header();
        if res.is_ok() && name != "-" {
            // vcf_hdr_read: contigs named by a tabix/CSI index next to the file but missing from the header are added.
            if let Some(ip) = super::csi::find_index(name, false) {
                if let Some(l) = super::csi::Loaded::load(&ip) {
                    for n in l.tbx_names().unwrap_or_default() {
                        if r.header.rid(&n) < 0 {
                            let mut line = b"##contig=<ID=".to_vec();
                            line.extend_from_slice(&n);
                            line.push(b'>');
                            r.header.append(&line);
                        }
                    }
                }
            }
        }
        match res {
            Ok(()) => Ok(r),
            Err(e) => Err((Some(r), e)),
        }
    }

    /// --threads of a command that sets them on its input (bcf_sr_set_threads, hts_set_threads): BGZF blocks are
    /// inflated on `n` threads, and one cut short is reported as htslib's multithreaded reader does.
    pub fn set_threads(&mut self, n: i32) {
        self.inflate_on(n);
        if let Some(bg) = &mut self.bg {
            bg.mt = n > 0;
        }
    }

    /// --threads of a command that gives them to its output only: the input's blocks are inflated on `n` threads too,
    /// with the single-threaded reader's reports.
    pub fn inflate_on(&mut self, n: i32) {
        if let Some(bg) = &mut self.bg
            && n > 0
            && bg.ahead.is_none()
        {
            bg.ahead = Some(Inflater::new(n as usize));
        }
    }

    /// hts_close fails: a BGZF block could not be read.
    pub fn bgzf_failed(&self) -> bool {
        self.bg.as_ref().is_some_and(|b| b.errcode != 0)
    }

    fn peek(&mut self, n: usize) -> &[u8] {
        if self.bg.is_some() {
            while self.blk.len() - self.blk_pos < n {
                if !self.next_block() {
                    return &self.blk[self.blk_pos..];
                }
            }
            return &self.blk[self.blk_pos..self.blk_pos + n];
        }
        let t = self.text.as_mut().unwrap();
        // BufRead's buffer holds at least the first bytes of the stream.
        match t.fill_buf() {
            Ok(b) => &b[..n.min(b.len())],
            Err(e) => {
                self.err = Some(e.kind());
                &[]
            }
        }
    }

    fn next_block(&mut self) -> bool {
        if self.err.is_some() {
            return false;
        }
        // what is left of the blocks before goes to the front; positions stay where they are (blk_off0 + blk_pos)
        let carry = self.blk.len() - self.blk_pos;
        self.blk.copy_within(self.blk_pos.., 0);
        self.blk.truncate(carry);
        self.blk_off0 += self.blk_pos as i64;
        self.blk_pos = 0;
        let bg = self.bg.as_mut().unwrap();
        match bg.next(&mut self.blk) {
            Ok(Some(addr)) => {
                self.blk_base = addr;
                self.blk_off0 = -(carry as i64);
                self.next_tell = bg.addr << 16;
                true
            }
            Ok(None) => {
                self.err = Some(io::ErrorKind::UnexpectedEof);
                false
            }
            Err(e) => {
                self.err = Some(e.kind());
                if e.kind() == io::ErrorKind::UnexpectedEof {
                    self.err = Some(io::ErrorKind::InvalidData);
                }
                false
            }
        }
    }

    fn at_eof_err(&self) -> bool {
        self.err == Some(io::ErrorKind::UnexpectedEof)
    }

    /// bgzf_tell after the last line or record read.
    pub fn tell(&self) -> u64 {
        self.last_end
    }

    fn set_tell(&mut self) {
        if self.bg.is_none() {
            return;
        }
        if self.blk_pos == self.blk.len() {
            self.last_end = self.next_tell;
            return;
        }
        let off = self.blk_off0 + self.blk_pos as i64;
        self.last_end = self.blk_base << 16 | off as u64;
    }

    fn set_tell_eof(&mut self) {
        if self.bg.is_some() {
            self.last_end = self.next_tell;
        }
    }

    /// The next line without '\n' into self.line; Ok(false) at EOF.
    fn read_line_inner(&mut self) -> io::Result<bool> {
        self.line.clear();
        if self.bg.is_none() {
            let t = self.text.as_mut().unwrap();
            let n = t.read_until(b'\n', &mut self.line)?;
            if n == 0 {
                return Ok(false);
            }
            if self.line.last() == Some(&b'\n') {
                self.line.pop();
            }
            trim_cr(&mut self.line);
            return Ok(true);
        }
        loop {
            if let Some(i) = crate::cram::find_byte(&self.blk[self.blk_pos..], b'\n') {
                self.line.extend_from_slice(&self.blk[self.blk_pos..self.blk_pos + i]);
                self.blk_pos += i + 1;
                self.set_tell();
                trim_cr(&mut self.line);
                return Ok(true);
            }
            if !self.next_block() {
                if !self.at_eof_err() {
                    return Err(io::Error::from(self.err.unwrap()));
                }
                if self.blk_pos < self.blk.len() {
                    self.line.extend_from_slice(&self.blk[self.blk_pos..]);
                    self.blk_pos = self.blk.len();
                    self.set_tell();
                    trim_cr(&mut self.line);
                    return Ok(true);
                }
                self.set_tell_eof();
                return Ok(false);
            }
        }
    }

    fn read_full(&mut self, n: usize) -> io::Result<Option<Vec<u8>>> {
        if self.bg.is_none() {
            let t = self.text.as_mut().unwrap();
            let mut b = vec![0u8; n];
            let mut k = 0;
            while k < n {
                match t.read(&mut b[k..]) {
                    Ok(0) => break,
                    Ok(m) => k += m,
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                    Err(e) => return Err(e),
                }
            }
            if k == 0 {
                return Ok(None);
            }
            if k < n {
                return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
            }
            return Ok(Some(b));
        }
        while self.blk.len() - self.blk_pos < n {
            if !self.next_block() {
                if let Some(bg) = self.bg.as_mut()
                    && bg.errcode != 0
                {
                    // bgzf_read: the bytes of the current block were taken, then the next block failed.
                    warn(&format!(
                        "[E::bgzf_read] Read block operation failed with error {} after {} of {n} bytes",
                        bg.errcode,
                        self.blk.len() - self.blk_pos
                    ));
                    bg.errcode |= 1;
                    return Err(io::Error::from(io::ErrorKind::InvalidData));
                }
                if self.at_eof_err() {
                    if self.blk.len() == self.blk_pos {
                        self.set_tell_eof();
                        return Ok(None);
                    }
                    return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
                }
                return Err(io::Error::from(self.err.unwrap()));
            }
        }
        let b = self.blk[self.blk_pos..self.blk_pos + n].to_vec();
        self.blk_pos += n;
        self.set_tell();
        Ok(Some(b))
    }

    fn read_vcf_header(&mut self) -> Result<(), OpenErr> {
        let mut txt = Vec::new();
        loop {
            match self.read_line_inner() {
                Err(e) => return Err(OpenErr::Io(e)),
                Ok(false) => break,
                Ok(true) => {}
            }
            if self.line.is_empty() || self.line[0] != b'#' {
                self.pending = Some(self.line.clone());
                break;
            }
            txt.extend_from_slice(&self.line);
            txt.push(b'\n');
            if self.line.starts_with(b"#CHROM") {
                break;
            }
        }
        if txt.is_empty() {
            return Err(OpenErr::Format);
        }
        match Header::parse(&txt) {
            Some(h) => {
                self.header = h;
                Ok(())
            }
            None => Err(OpenErr::Format),
        }
    }

    fn read_bcf_header(&mut self) -> Result<(), OpenErr> {
        let magic = match self.read_full(5) {
            Ok(Some(m)) => m,
            _ => return Err(OpenErr::Format),
        };
        if &magic[..3] != b"BCF" {
            return Err(OpenErr::Format);
        }
        if magic[3] != 2 {
            warn("[E::bcf_hdr_read] Unsupported BCF version");
            return Err(OpenErr::Format);
        }
        let lb = match self.read_full(4) {
            Ok(Some(b)) => b,
            Ok(None) => return Err(OpenErr::Format),
            Err(e) => return Err(OpenErr::Io(e)),
        };
        let n = u32::from_le_bytes(lb[..4].try_into().unwrap()) as usize;
        let t = match self.read_full(n) {
            Ok(Some(b)) => b,
            Ok(None) => return Err(OpenErr::Format),
            Err(e) => return Err(OpenErr::Io(e)),
        };
        let end = t.iter().position(|&c| c == 0).unwrap_or(t.len());
        match Header::parse(&t[..end]) {
            Some(h) => {
                self.header = h;
                Ok(())
            }
            None => Err(OpenErr::Format),
        }
    }

    /// The next record: Ok(true), Ok(false) at EOF, Err on a parse or read error.
    pub fn read(&mut self, rec: &mut Record) -> Result<bool, ()> {
        if self.is_bcf {
            let r = self.read_bcf(rec);
            if r.is_err() {
                self.read_err = true;
            } else if let Some(keep) = &self.header.keep
                && r == Ok(true)
                && (self.max_unpack == 0 || self.max_unpack & 8 != 0)
            {
                rec.unpack_samples(Some(keep));
            }
            return r;
        }
        let mut line = match self.pending.take() {
            Some(l) => l,
            None => match self.read_line_inner() {
                Err(_) => {
                    self.read_err = true;
                    return Err(());
                }
                Ok(false) => return Ok(false),
                Ok(true) => std::mem::take(&mut self.line),
            },
        };
        while line.is_empty() {
            match self.read_line_inner() {
                Err(_) => return Err(()),
                Ok(false) => return Ok(false),
                Ok(true) => line = std::mem::take(&mut self.line),
            }
        }
        let res = self.header.parse_vcf_line(&line, rec, self.max_unpack);
        self.line = line;
        res.map(|_| true)
    }

    /// The next raw data line (text input), for tabix indexing.
    pub fn read_raw_line(&mut self) -> io::Result<Option<&[u8]>> {
        if let Some(l) = self.pending.take() {
            self.line = l;
            return Ok(Some(&self.line));
        }
        if self.read_line_inner()? { Ok(Some(&self.line)) } else { Ok(None) }
    }

    fn read_bcf(&mut self, rec: &mut Record) -> Result<bool, ()> {
        let mut x = [0u8; 32];
        match self.read_into(32, |b| x.copy_from_slice(b)) {
            Ok(false) => return Ok(false),
            Ok(true) => {}
            Err(_) => return Err(()),
        }
        let u = |i: usize| u32::from_le_bytes(x[i..i + 4].try_into().unwrap());
        let l_shared = u(0) as usize;
        let l_indiv = u(4) as usize;
        if l_shared < 24 {
            return Err(());
        }
        // a fresh record, but the buffers of the old one (and its unpacked fields' allocations) are reused
        rec.rid = u(8) as i32;
        // unsigned, but for the telomere's -1
        rec.pos = if u(12) == u32::MAX { -1 } else { u(12) as i64 };
        rec.rlen = u(16) as i32 as i64;
        rec.qual = u(20);
        let a = u(24);
        rec.n_info = (a & 0xffff) as usize;
        rec.n_allele = (a >> 16) as usize;
        let b = u(28);
        rec.n_sample = (b & 0xffffff) as usize;
        // no fields without samples: htslib's silent repair of what an early bcf_subset wrote
        rec.n_fmt = if l_indiv == 0 || rec.n_sample == 0 { 0 } else { (b >> 24) as usize };
        rec.errcode = 0;
        rec.is_64bit = false;
        rec.unpacked = false;
        let (sh, ind) = (&mut rec.shared, &mut rec.indiv);
        sh.clear();
        ind.clear();
        let ns = l_shared - 24;
        // bcf_read1_core: the shared part, then the per-sample part (bgzf_read's report of a block cut short counts
        // the bytes of the one it was reading).
        match self.read_into(ns, |b| sh.extend_from_slice(b)) {
            Ok(true) => {}
            _ => return Err(()),
        }
        if l_indiv > 0 {
            match self.read_into(l_indiv, |b| ind.extend_from_slice(b)) {
                Ok(true) => {}
                _ => return Err(()),
            }
        }
        self.known.update(&self.header);
        rec.check(&self.header, &self.known).map(|()| true)
    }

    /// read_full handing the bytes to `f` without a copy when they are in the current block: Ok(false) at EOF.
    fn read_into<F: FnOnce(&[u8])>(&mut self, n: usize, f: F) -> io::Result<bool> {
        if self.bg.is_some() && self.blk.len() - self.blk_pos >= n {
            f(&self.blk[self.blk_pos..self.blk_pos + n]);
            self.blk_pos += n;
            self.set_tell();
            return Ok(true);
        }
        match self.read_full(n)? {
            None => Ok(false),
            Some(b) => {
                f(&b);
                Ok(true)
            }
        }
    }

    /// Positions a BGZF input at a virtual offset.
    pub fn seek(&mut self, voff: u64) -> io::Result<()> {
        let Some(bg) = self.bg.as_mut() else { return Err(io::Error::other("not seekable")) };
        self.last_end = voff;
        // within the block that is here already
        let at = (voff & 0xffff) as i64 - self.blk_off0;
        if !self.blk.is_empty() && self.blk_base == voff >> 16 && self.err.is_none() && (0..=self.blk.len() as i64).contains(&at) {
            self.blk_pos = at as usize;
            self.pending = None;
            return Ok(());
        }
        bg.seek(voff >> 16)?;
        self.blk.clear();
        self.blk_pos = 0;
        self.err = None;
        self.pending = None;
        let within = (voff & 0xffff) as usize;
        if within > 0 {
            // a block that cannot be read is reported by the next read, as after bgzf_seek
            if self.next_block() {
                self.blk_pos = within.min(self.blk.len());
            }
        }
        Ok(())
    }
}

/// htslib's hFILE for writing: a buffer of the fd's block size (128 KiB for a pipe), hwrite/hwrite2's rules for
/// when bytes reach the fd. bgzf_flush only hwrite()s, so flush() (hflush) is called at the end of the file alone, and
/// its error is the one hts_close reports. The buffer also goes out when the HFile is dropped; a command that ends
/// with error(), as bcftools' exit() does, forgets its writer and loses what is left, as the C tool does.
pub(crate) struct HFile {
    inner: Box<dyn Write + Send>,
    buf: Vec<u8>,
    cap: usize,
    /// Set by Writer::abandon: the buffered bytes are dropped, not written.
    discard: std::sync::Arc<std::sync::atomic::AtomicBool>,
}

impl HFile {
    pub(crate) fn new(inner: Box<dyn Write + Send>, path: Option<&str>) -> HFile {
        use std::os::unix::fs::{FileTypeExt, MetadataExt};
        let md = match path {
            Some(p) => std::fs::metadata(p).ok(),
            None => {
                use std::os::fd::FromRawFd;
                // SAFETY: fd 1 stays open; ManuallyDrop keeps it from being closed here.
                let f = std::mem::ManuallyDrop::new(unsafe { std::fs::File::from_raw_fd(1) });
                f.metadata().ok()
            }
        };
        let cap = match md {
            Some(m) if m.file_type().is_fifo() => 128 * 1024,
            Some(m) if m.blksize() > 0 => m.blksize() as usize,
            _ => 128 * 1024,
        };
        HFile { inner, buf: Vec::with_capacity(cap), cap, discard: Default::default() }
    }

    fn flush_buffer(&mut self) -> io::Result<()> {
        // after a failure what was not written is lost, and not tried again on drop
        let r = self.inner.write_all(&self.buf);
        self.buf.clear();
        r
    }

    fn hwrite2(&mut self, src: &[u8]) -> io::Result<()> {
        self.flush_buffer()?;
        let mut rest = src;
        while rest.len() * 2 >= self.cap && !rest.is_empty() {
            let n = self.inner.write(rest)?;
            rest = &rest[n..];
        }
        self.buf.extend_from_slice(rest);
        Ok(())
    }
}

impl Write for HFile {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let room = self.cap - self.buf.len();
        if data.len() >= room && self.buf.is_empty() {
            self.hwrite2(data)?;
            return Ok(data.len());
        }
        let n = room.min(data.len());
        self.buf.extend_from_slice(&data[..n]);
        if n < data.len() {
            self.hwrite2(&data[n..])?;
        }
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        if self.discard.load(std::sync::atomic::Ordering::Relaxed) {
            return Ok(());
        }
        self.flush_buffer()?;
        self.inner.flush()
    }
}

impl Drop for HFile {
    fn drop(&mut self) {
        if self.discard.load(std::sync::atomic::Ordering::Relaxed) {
            self.buf.clear();
        }
        let _ = self.flush_buffer();
        let _ = self.inner.flush();
    }
}

/// bgzf_flush's message for a block that could not be written.
pub fn bgzf_flushed<T>(r: io::Result<T>) -> io::Result<T> {
    if r.is_err() {
        hts_err!("[E::bgzf_flush] File write failed (wrong size)");
    }
    r
}

/// bgzf_close: the last block, then the EOF block and what the hFILE still holds, each with its message.
pub fn bgzf_close(mut bg: BgzfOut) -> io::Result<()> {
    bgzf_flushed(bg.flush_block())?;
    let r = bg.finish();
    if r.is_err() {
        hts_err!("[E::bgzf_close] File write failed");
    }
    r
}

/// VCF (plain or BGZF) or BCF (BGZF; level 0 for -Ou) output.
pub struct Writer {
    pub is_bcf: bool,
    bg: Option<BgzfOut>,
    plain: Option<Box<dyn Write + Send>>,
    buf: Vec<u8>,
    discard: std::sync::Arc<std::sync::atomic::AtomicBool>,
    index_fmt: Option<IndexFmt>,
    index: Option<Box<WIndex>>,
}

/// -W: the index written beside the output, as `write_index_parse` reads the option's argument.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum IndexFmt {
    Csi,
    Tbi,
}

impl IndexFmt {
    /// The argument of -W or --write-index, "" when there is none; an error is the C's message.
    pub fn parse(a: &str) -> Result<IndexFmt, String> {
        match a.strip_prefix('=').unwrap_or(a) {
            "csi" => Ok(IndexFmt::Csi),
            "tbi" => Ok(IndexFmt::Tbi),
            "" if a.is_empty() => Ok(IndexFmt::Csi),
            _ => Err(format!("Unsupported index format '{a}'\n")),
        }
    }
}

/// The index being built, and its file. Records are pushed at their place in the uncompressed data; where that is in
/// the file is known once the blocks are written.
struct WIndex {
    w: super::csi::Writing,
    path: String,
}

const IDX_DELIM: &str = "##idx##";

/// bcf_strerror: what each bit of a record's errcode says.
fn bcf_strerror(code: u32) -> String {
    const WHAT: [&str; 7] = [
        "Contig not defined in header",
        "Tag not defined in header",
        "Incorrect number of columns",
        "Limits reached",
        "Invalid character",
        "Invalid contig",
        "Invalid tag",
    ];
    let mut s: Vec<&str> = (0..7).filter(|&i| code >> i & 1 != 0).map(|i| WHAT[i]).collect();
    if code >> 7 != 0 {
        s.push("Unknown error");
    }
    s.join(",")
}

/// A contig's name for a message.
fn ctg(h: &Header, rid: i32) -> Cow<'_, str> {
    String::from_utf8_lossy(h.ctg_name(rid))
}

impl Writer {
    /// -W, or None without it, called before the header is written: where the blocks end is kept from here on.
    pub fn will_index(&mut self, fmt: Option<IndexFmt>) {
        self.index_fmt = fmt;
        if let (Some(_), Some(bg)) = (fmt, &mut self.bg) {
            bg.track_blocks();
        }
    }

    /// init_index2, after the header: an index of what follows when `will_index` asked for one, `name`.csi or .tbi (a
    /// TBI only for a VCF), or the file `name` gives after ##idx##. The error is the C's message, which prints an
    /// output that was not named as `unnamed`.
    pub fn init_index(&mut self, h: &Header, name: &str, unnamed: &str) -> Result<(), String> {
        let Some(fmt) = self.index_fmt else { return Ok(()) };
        self.start_index(h, name, fmt).map_err(|()| {
            let name = if name.is_empty() { unnamed } else { name };
            format!("Error: failed to initialise index for {name}\n")
        })
    }

    fn start_index(&mut self, h: &Header, name: &str, fmt: IndexFmt) -> Result<(), ()> {
        if name.is_empty() || name == "-" {
            return Err(());
        }
        let mut tbi = fmt == IndexFmt::Tbi && !self.is_bcf;
        let path = match name.split_once(IDX_DELIM) {
            Some((_, p)) => {
                tbi |= p.ends_with(".tbi");
                p.to_string()
            }
            None => format!("{name}.{}", if tbi { "tbi" } else { "csi" }),
        };
        let Some(bg) = &mut self.bg else {
            hts_err!("[E::bcf_idx_init] Indexing is only supported on BGZF-compressed files");
            return Err(());
        };
        let w = super::csi::Writing::new(h, !self.is_bcf, tbi, bg.upos());
        self.index = Some(Box::new(WIndex { w, path }));
        Ok(())
    }

    /// bcf_idx_save after the last record, for the output to be closed next. When the index cannot be written, the C
    /// closes the output and names the index in its message, or prints `not_closed` if that fails too.
    pub fn index_done(mut self, not_closed: &str) -> Result<Writer, String> {
        match self.save_index() {
            Ok(()) => Ok(self),
            Err(name) => Err(match self.close() {
                Ok(()) => format!("Error: cannot write to index {name}\n"),
                Err(_) => not_closed.to_string(),
            }),
        }
    }

    fn save_index(&mut self) -> Result<(), String> {
        let (Some(x), Some(bg)) = (self.index.take(), &mut self.bg) else { return Ok(()) };
        let WIndex { w, path } = *x;
        let end = bg.upos();
        if bgzf_flushed(bg.flush_block().and_then(|()| bg.wait_blocks())).is_err() {
            return Err(path);
        }
        // where each block starts, uncompressed and in the file; the last is where the next one would
        let mut blocks = vec![(0, 0)];
        bg.written_blocks(&mut |u, c| {
            let &(a, b) = blocks.last().unwrap();
            blocks.push((a + u as u64, b + c as u64));
        });
        // the block the offset is in; one that ends a block is the start of the next, as a reader tells it
        let data = w.bytes(end, |u| {
            let (a, b) = blocks[blocks.partition_point(|b| b.0 <= u) - 1];
            b << 16 | (u - a)
        });
        super::csi::write_index_file(&path, &data).map_err(|_| path)
    }

    /// The output as error()'s exit leaves it: what htslib had written stays, what it still held (the hFILE buffer,
    /// the BGZF block being filled) is lost.
    pub fn abandon(self) {
        self.discard.store(true, std::sync::atomic::Ordering::Relaxed);
    }

    /// mode is one of "v", "z", "b", "u" (bcftools -O); level -1 is the default; BGZF blocks are compressed on
    /// `threads` threads (--threads), 0 or less for none.
    pub fn create(name: &str, mode: char, level: i32, threads: i32) -> io::Result<Writer> {
        let name = name.split_once(IDX_DELIM).map_or(name, |n| n.0);
        let path = if name.is_empty() || name == "-" { None } else { Some(name) };
        Ok(Writer::on(HFile::new(open_out(path)?, path), mode, level, threads))
    }

    fn on(hf: HFile, mode: char, level: i32, threads: i32) -> Writer {
        let n = threads.max(0) as usize;
        let discard = hf.discard.clone();
        let out: Box<dyn Write + Send> = Box::new(hf);
        let lvl = |l: i32| if l < 0 { None } else { Some(l.min(9) as u8) };
        let (is_bcf, bg, plain) = match mode {
            'z' => (false, Some(BgzfOut::new(out, lvl(level), n)), None),
            'b' => (true, Some(BgzfOut::new(out, lvl(level), n)), None),
            'u' => (true, Some(BgzfOut::new(out, Some(0), n)), None),
            _ => (false, None, Some(out)),
        };
        Writer { is_bcf, bg, plain, buf: Vec::new(), discard, index_fmt: None, index: None }
    }

    fn out(&mut self, b: &[u8]) -> io::Result<()> {
        match (&mut self.bg, &mut self.plain) {
            (Some(bg), _) => bgzf_flushed(bg.write_all(b)),
            (None, Some(p)) => p.write_all(b),
            _ => Ok(()),
        }
    }

    pub fn write_header(&mut self, h: &Header) -> io::Result<()> {
        if self.is_bcf {
            let txt = h.format(true);
            let mut b = b"BCF\x02\x02".to_vec();
            b.extend_from_slice(&((txt.len() + 1) as u32).to_le_bytes());
            b.extend_from_slice(&txt);
            b.push(0);
            self.out(&b)?;
        } else {
            let txt = h.format(false);
            self.out(&txt)?;
        }
        if let Some(bg) = &mut self.bg {
            bgzf_flushed(bg.flush_block())?;
        }
        Ok(())
    }

    /// Writes one record formatted with `h` (the reader's header as it is now: parsing may have added lines).
    pub fn write(&mut self, h: &Header, r: &mut Record) -> Result<(), ()> {
        if self.is_bcf && r.errcode & !ERR_LIMITS != 0 {
            let (code, what) = (r.errcode, bcf_strerror(r.errcode as u32));
            warn(&format!("[E::bcf_write] Unchecked error ({code} {what}) at {}:{}", ctg(h, r.rid), r.pos + 1));
            return Err(());
        }
        if r.n_sample != h.n_samples() {
            warn(&format!(
                "[E::bcf_write] Broken VCF record, the number of columns at {}:{} does not match the number of samples ({} vs {})",
                ctg(h, r.rid),
                r.pos + 1,
                r.n_sample,
                h.n_samples()
            ));
            return Err(());
        }
        if self.is_bcf && r.is_64bit {
            warn(&format!(
                "[E::bcf_write] Data at {}:{} contains 64-bit values not representable in BCF. Please use VCF instead",
                ctg(h, r.rid),
                r.pos + 1
            ));
            return Err(());
        }
        let mut buf = std::mem::take(&mut self.buf);
        buf.clear();
        if self.is_bcf {
            r.append_bcf(&mut buf);
        } else {
            h.format_line(&mut buf, r)?;
        }
        // htslib keeps a BGZF VCF line in one block (vcf_write's bgzf_flush_try); BCF records are not kept whole.
        let res = match (&mut self.bg, self.is_bcf) {
            (Some(bg), false) => bgzf_flushed(bg.write_unit(&buf)),
            _ => self.out(&buf),
        }
        .map_err(|_| ());
        self.buf = buf;
        res?;
        if let (Some(x), Some(bg)) = (&mut self.index, &mut self.bg) {
            x.w.push(h, r.rid, r.pos, r.pos + r.rlen, bg.upos())?;
        }
        Ok(())
    }

    pub fn write_raw(&mut self, b: &[u8]) -> io::Result<()> {
        self.out(b)
    }

    pub fn close(mut self) -> io::Result<()> {
        if let Some(bg) = self.bg.take() {
            bgzf_close(bg)?;
        }
        if let Some(mut p) = self.plain.take() {
            p.flush()?;
        }
        Ok(())
    }
}

#[cfg(test)]
pub mod tests {
    use super::*;
    use std::sync::{Arc, Mutex};

    /// A file that takes `.0` bytes, as on a full disk.
    pub struct Full(pub usize, pub Arc<Mutex<Vec<u8>>>);

    /// An output on such a disk.
    pub fn full_disk(room: usize, mode: char) -> Writer {
        Writer::on(HFile::new(Box::new(Full(room, Arc::default())), None), mode, -1, 0)
    }

    impl Write for Full {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            let n = b.len().min(self.0);
            self.0 -= n;
            self.1.lock().unwrap().extend_from_slice(&b[..n]);
            if n == 0 && !b.is_empty() { Err(io::ErrorKind::StorageFull.into()) } else { Ok(n) }
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    /// The bytes an HFile still holds at the end of the file are written by flush, which reports the failure
    /// (bcftools: "close failed", exit status 255), and not written again on drop; after error() they are lost.
    #[test]
    fn hfile_reports_its_last_write() {
        let got = Arc::new(Mutex::new(Vec::new()));
        let mut f = HFile::new(Box::new(Full(4, got.clone())), None);
        f.write_all(b"123456").unwrap();
        assert!(got.lock().unwrap().is_empty());
        assert!(f.flush().is_err());
        drop(f);
        assert_eq!(*got.lock().unwrap(), b"1234");
        let mut f = HFile::new(Box::new(Full(4, got.clone())), None);
        f.write_all(b"5").unwrap();
        f.discard.store(true, std::sync::atomic::Ordering::Relaxed);
        f.flush().unwrap();
        drop(f);
        assert_eq!(*got.lock().unwrap(), b"1234");
    }

    const HDR: &str = "##fileformat=VCFv4.2\n##contig=<ID=c>\n##INFO=<ID=S,Number=1,Type=String,Description=\"s\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    /// A BGZF VCF of `n` records, some longer than a block, in blocks that end anywhere, some of them empty; the
    /// offsets of its blocks.
    fn file(path: &str, n: u32) -> Vec<u64> {
        let mut x = 7u64;
        let mut rnd = |m: u64| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 33) % m
        };
        let mut text = HDR.as_bytes().to_vec();
        for i in 0..n {
            let long = if rnd(50) == 0 { 150_000 } else { 300 };
            let s: String = (0..rnd(long)).map(|_| (b'a' + rnd(26) as u8) as char).collect();
            text.extend_from_slice(format!("c\t{}\t.\tA\tC\t.\t.\tS=x{s}\n", i + 1).as_bytes());
        }
        let (mut out, mut at, mut p) = (Vec::new(), Vec::new(), 0);
        while p < text.len() {
            let k = [0, 1, 200, 5000, 60000][rnd(5) as usize].min(text.len() - p);
            at.push(out.len() as u64);
            if k == 0 {
                out.extend_from_slice(&crate::out::BGZF_EOF);
            }
            out.extend_from_slice(&crate::out::bgzf_blocks(&text[p..p + k]).unwrap());
            p += k;
        }
        out.extend_from_slice(&crate::out::BGZF_EOF);
        std::fs::write(path, out).unwrap();
        at
    }

    /// Every line with the offset after it, then how the reading ended.
    fn lines(r: &mut Reader, most: usize) -> Vec<(Vec<u8>, u64)> {
        let mut v = Vec::new();
        while v.len() < most {
            match r.read_raw_line().map(|l| l.map(|l| l.to_vec())) {
                Ok(Some(l)) => v.push((l, r.tell())),
                Ok(None) => {
                    v.push((b"end".to_vec(), r.tell()));
                    break;
                }
                Err(e) => {
                    v.push((format!("{:?} {}", e.kind(), r.bgzf_failed()).into_bytes(), 0));
                    break;
                }
            }
        }
        v
    }

    fn open(path: &str, threads: i32) -> Option<Reader> {
        let mut r = Reader::open(path).ok()?;
        r.inflate_on(threads);
        Some(r)
    }

    #[test]
    fn threads_read_what_one_does() {
        let dir = std::env::temp_dir().join(format!("vcfio{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("a.vcf.gz");
        let p = p.to_str().unwrap();
        let blocks = file(p, 600);
        let whole = lines(&mut open(p, 0).unwrap(), usize::MAX);
        assert_eq!(whole.len(), 601);
        for n in [1, 2, 5] {
            assert!(lines(&mut open(p, n).unwrap(), usize::MAX) == whole, "{n} threads");
        }
        // seeks, each after some lines have been read: far away, or a few lines on, often within the block
        let (mut one, mut many) = (open(p, 0).unwrap(), open(p, 3).unwrap());
        let mut k = 0;
        for i in 0..400 {
            k = if i % 2 == 0 { i * 37 % 600 } else { (k + i % 5) % 600 };
            let at_block = i % 20 == 19;
            let voff = if at_block { blocks[i % blocks.len()] << 16 } else { whole[k].1 };
            assert_eq!(one.seek(voff).is_ok(), many.seek(voff).is_ok());
            let n = i % 7 + 1;
            let (a, b) = (lines(&mut one, n), lines(&mut many, n));
            assert!(a == b, "after a seek to {voff}");
            assert!(at_block || a == whole[k + 1..(k + 1 + n).min(601)], "line {} after a seek to {voff}", k + 1);
        }
        // cut short or damaged anywhere
        let good = std::fs::read(p).unwrap();
        let q = dir.join("b.vcf.gz");
        let q = q.to_str().unwrap();
        for i in 0..120 {
            let at = blocks[2 + i * 11 % (blocks.len() - 2)] as usize + [0, 5, 18, 40][i % 4];
            let mut bad = good.clone();
            if i % 3 == 0 { bad[at] ^= 0x5a } else { bad.truncate(at) }
            std::fs::write(q, bad).unwrap();
            let (a, b) = (open(q, 0), open(q, 4));
            assert_eq!(a.is_some(), b.is_some());
            if let (Some(mut a), Some(mut b)) = (a, b) {
                assert!(lines(&mut a, usize::MAX) == lines(&mut b, usize::MAX), "damaged at {at}");
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
