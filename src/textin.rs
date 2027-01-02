//! Text input as htslib reads it: plain, gzip (several members, as `cat a.gz b.gz` gives) or BGZF, line by line
//! (hts_getline: '\n' and a '\r' before it stripped), and hts_detect_format's view of a file's first bytes.
//! Decompression goes through the platform's zlib, as htslib's does for plain gzip.

use std::ffi::{c_char, c_int, c_ulong, c_void};
use std::io::{self, Read};

use crate::hts::Src;

#[repr(C)]
struct ZStream {
    next_in: *const u8,
    avail_in: u32,
    total_in: c_ulong,
    next_out: *mut u8,
    avail_out: u32,
    total_out: c_ulong,
    msg: *const c_char,
    state: *mut c_void,
    zalloc: *const c_void,
    zfree: *const c_void,
    opaque: *mut c_void,
    data_type: c_int,
    adler: c_ulong,
    reserved: c_ulong,
}

#[link(name = "z")]
unsafe extern "C" {
    fn inflateInit2_(strm: *mut ZStream, window_bits: c_int, version: *const c_char, stream_size: c_int) -> c_int;
    fn inflate(strm: *mut ZStream, flush: c_int) -> c_int;
    fn inflateEnd(strm: *mut ZStream) -> c_int;
    fn inflateReset(strm: *mut ZStream) -> c_int;
}

const Z_OK: c_int = 0;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;

/// Streaming gzip decoder over several members.
pub struct Gunzip<R: Read> {
    inner: R,
    z: Box<ZStream>,
    inbuf: Vec<u8>,
    in_off: usize,
    in_len: usize,
    done: bool,
    eof_in: bool,
    /// Report a BGZF stream that ends without an empty block, as htslib's bgzf_read_block does (`bgzf_eof`).
    check_eof: bool,
    /// The stream ended after a block with data; reported when the reader is next asked for data.
    eof_absent: bool,
}

impl<R: Read> Gunzip<R> {
    pub fn new(inner: R) -> io::Result<Self> {
        let mut z = Box::new(ZStream {
            next_in: std::ptr::null(),
            avail_in: 0,
            total_in: 0,
            next_out: std::ptr::null_mut(),
            avail_out: 0,
            total_out: 0,
            msg: std::ptr::null(),
            state: std::ptr::null_mut(),
            zalloc: std::ptr::null(),
            zfree: std::ptr::null(),
            opaque: std::ptr::null_mut(),
            data_type: 0,
            adler: 0,
            reserved: 0,
        });
        // SAFETY: z is a zeroed z_stream of the size zlib expects; 15+16 asks for a gzip wrapper.
        let r = unsafe { inflateInit2_(&mut *z, 31, c"1.2.12".as_ptr(), std::mem::size_of::<ZStream>() as c_int) };
        if r != Z_OK {
            return Err(io::Error::other("inflateInit2 failed"));
        }
        Ok(Gunzip { inner, z, inbuf: vec![0; 1 << 16], in_off: 0, in_len: 0, done: false, eof_in: false, check_eof: false, eof_absent: false })
    }

    /// For a BGZF stream read as htslib's bgzf reader reads text (SAM, FASTQ): when the data ends and the last block
    /// was not empty (no EOF block), the next read reports it, once, as bgzf_read_block does.
    pub fn bgzf_eof(mut self) -> Self {
        self.check_eof = true;
        self
    }

    fn fill(&mut self) -> io::Result<()> {
        if self.in_off >= self.in_len && !self.eof_in {
            self.in_len = self.inner.read(&mut self.inbuf)?;
            self.in_off = 0;
            if self.in_len == 0 {
                self.eof_in = true;
            }
        }
        Ok(())
    }
}

// SAFETY: the z_stream is owned by this reader alone; its pointers only ever point into the reader's own buffers
// during a call.
unsafe impl<R: Read + Send> Send for Gunzip<R> {}

impl<R: Read> Drop for Gunzip<R> {
    fn drop(&mut self) {
        // SAFETY: initialised by inflateInit2_.
        unsafe {
            inflateEnd(&mut *self.z);
        }
    }
}

impl<R: Read> Read for Gunzip<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        loop {
            if self.done {
                if self.eof_absent {
                    self.eof_absent = false;
                    crate::hts::hts_log_warning("bgzf_read_block", "EOF marker is absent. The input may be truncated");
                }
                return Ok(0);
            }
            self.fill()?;
            let avail = self.in_len - self.in_off;
            if avail == 0 && self.eof_in {
                // EOF inside a member: htslib reports a decompression error.
                return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "truncated gzip stream"));
            }
            self.z.next_in = self.inbuf[self.in_off..].as_ptr();
            self.z.avail_in = avail as u32;
            self.z.next_out = out.as_mut_ptr();
            self.z.avail_out = out.len() as u32;
            // SAFETY: pointers cover live buffers of the stated sizes.
            let r = unsafe { inflate(&mut *self.z, 0) };
            let used = avail - self.z.avail_in as usize;
            self.in_off += used;
            let produced = out.len() - self.z.avail_out as usize;
            match r {
                Z_OK | Z_BUF_ERROR => {
                    if produced > 0 {
                        return Ok(produced);
                    }
                    if r == Z_BUF_ERROR && used == 0 && self.eof_in {
                        return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "truncated gzip stream"));
                    }
                }
                Z_STREAM_END => {
                    // total_out counts this member's output (inflateReset clears it): 0 for an empty block.
                    let had_data = self.z.total_out != 0;
                    // Another member may follow (not a gzip magic: trailing garbage ends the stream, as in htslib).
                    self.fill()?;
                    if self.in_off < self.in_len && self.inbuf[self.in_off] == 0x1f {
                        // SAFETY: initialised stream.
                        unsafe {
                            inflateReset(&mut *self.z);
                        }
                    } else {
                        self.done = true;
                        self.eof_absent = self.check_eof && had_data && self.in_off >= self.in_len;
                    }
                    if produced > 0 {
                        return Ok(produced);
                    }
                }
                _ => return Err(io::Error::new(io::ErrorKind::InvalidData, "gzip decompression error")),
            }
        }
    }
}

/// A line source: lines without their '\n' (and a '\r' just before it).
pub struct Lines {
    r: Box<dyn Read + Send>,
    buf: Vec<u8>,
    off: usize,
    len: usize,
    eof: bool,
    pub lineno: u64,
}

impl Lines {
    pub fn new(r: Box<dyn Read + Send>) -> Self {
        Lines { r, buf: vec![0; 1 << 17], off: 0, len: 0, eof: false, lineno: 0 }
    }

    /// The next byte without consuming it (hpeek of one byte); None at the end.
    pub fn peek_byte(&mut self) -> io::Result<Option<u8>> {
        while self.off >= self.len {
            if self.eof {
                return Ok(None);
            }
            self.len = self.r.read(&mut self.buf)?;
            self.off = 0;
            if self.len == 0 {
                self.eof = true;
            }
        }
        Ok(Some(self.buf[self.off]))
    }

    /// hts_getline: Ok(true) with a line, Ok(false) at EOF, Err on a read/decompression error.
    pub fn getline(&mut self, line: &mut Vec<u8>) -> io::Result<bool> {
        line.clear();
        let mut any = false;
        loop {
            if self.off >= self.len {
                if self.eof {
                    break;
                }
                self.len = self.r.read(&mut self.buf)?;
                self.off = 0;
                if self.len == 0 {
                    self.eof = true;
                    break;
                }
            }
            any = true;
            let chunk = &self.buf[self.off..self.len];
            match crate::seqtext::find_byte(chunk, b'\n') {
                Some(p) => {
                    line.extend_from_slice(&chunk[..p]);
                    self.off += p + 1;
                    if line.last() == Some(&b'\r') {
                        line.pop();
                    }
                    self.lineno += 1;
                    return Ok(true);
                }
                None => {
                    line.extend_from_slice(chunk);
                    self.off = self.len;
                }
            }
        }
        if !any {
            return Ok(false);
        }
        self.lineno += 1;
        Ok(true)
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Empty,
    Bam,
    Cram,
    Sam,
    Fastq,
    Fasta,
    Other,
}

fn is_text_only(s: &[u8]) -> bool {
    s.iter().all(|&c| c == b'\n' || c == b'\r' || c == b'\t' || (32..127).contains(&c))
}

fn is_fastaq(s: &[u8]) -> bool {
    let eol = s.iter().position(|&c| c == b'\n');
    if !is_text_only(&s[..eol.unwrap_or(s.len())]) {
        return false;
    }
    let Some(e) = eol else { return true };
    let mut u = e + 1;
    while u < s.len() && (crate::samin::nt16(s[u]) != 15 || s[u].eq_ignore_ascii_case(&b'N')) {
        if s[u] == b'=' {
            return false;
        }
        u += 1;
    }
    u == s.len() || s[u] == b'\r' || s[u] == b'\n'
}

/// Column-type sniffing of hts_detect_format for a headerless SAM.
fn looks_like_sam_columns(s: &[u8]) -> bool {
    // parse_tabbed_text + colmatch("ZiZiiCZiiZZOOO..."): count leading columns of the right shape on the first line.
    let line_end = s.iter().position(|&c| c == b'\n');
    let complete = line_end.is_some();
    let line = &s[..line_end.unwrap_or(s.len())];
    if line.iter().any(|&c| c < 32 && c != b'\t' && c != b'\r') {
        return false;
    }
    let pat = b"ZiZiiCZiiZZOOOOOOOOOOOOOOOOOOOO+";
    let mut n = 0;
    for (i, col) in line.split(|&c| c == b'\t').enumerate() {
        if i >= 24 {
            break;
        }
        let t = coltype(col);
        let want = pat.get(i).copied().unwrap_or(b'O');
        let ok = match want {
            b'Z' => true,
            b'i' => t == b'i',
            b'C' => t == b'C' || t == b'i' && false || col == b"*",
            b'O' => t == b'O',
            _ => false,
        };
        if !ok {
            break;
        }
        n += 1;
    }
    n >= 9 + 2 * complete as usize
}

fn coltype(col: &[u8]) -> u8 {
    if !col.is_empty() && col.iter().all(|c| c.is_ascii_digit()) || (col.len() > 1 && col[0] == b'-' && col[1..].iter().all(|c| c.is_ascii_digit())) {
        return b'i';
    }
    if col.len() >= 2 && col.iter().all(|&c| c.is_ascii_digit() || b"MIDNSHP=X".contains(&c)) && col[0].is_ascii_digit() {
        return b'C';
    }
    if col.len() >= 5 && col[2] == b':' && col[4] == b':' {
        return b'O';
    }
    b'Z'
}

/// Opens a path (or "-") and sniffs it as hts_detect_format does: the kind, whether it is gzip/BGZF-compressed, and
/// the source still at its first byte.
pub fn open_detect(path: &str) -> io::Result<(Kind, bool, Src)> {
    let mut src = crate::hts::open_src(path)?;
    let head = src.peek(18)?.to_vec();
    if head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b {
        // Decompress the start (a BGZF block is at most 64 KiB) to classify it.
        let raw = src.peek(1 << 17)?.to_vec();
        let mut first = Vec::with_capacity(1024);
        if let Ok(g) = Gunzip::new(io::Cursor::new(raw)) {
            let _ = g.take(1024).read_to_end(&mut first);
        }
        return Ok((classify(&first), true, src));
    }
    let first = src.peek(1024)?.to_vec();
    Ok((classify(&first), false, src))
}

/// Whether hts_detect_format2 puts the file in category index_file: by its first bytes, decompressed (BAI, CSI, TBI),
/// by its columns (a gzip-compressed CRAI), or by its extension with either (GZI; FASTA and FASTQ indexes). A file of
/// another kind, or one that cannot be read, is none. Err: it cannot be opened.
pub fn is_index_file(path: &str) -> io::Result<bool> {
    let mut src = crate::hts::open_src(path)?;
    let Ok(head) = src.peek(18).map(|h| h.to_vec()) else { return Ok(false) };
    let gz = head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b;
    let bgzf = gz && head.len() >= 18 && head[3] & 4 != 0 && &head[12..16] == b"BC\x02\x00";
    let Ok(first) = src.peek(if gz { 2048 } else { 1024 }).map(|h| h.to_vec()) else { return Ok(false) };
    let first = if gz {
        let mut d = Vec::with_capacity(1024);
        if let Ok(g) = Gunzip::new(io::Cursor::new(first)) {
            let _ = g.take(1024).read_to_end(&mut d);
        }
        d
    } else {
        first
    };
    Ok(index_kind(&first, gz && !bgzf, if path == "-" { "" } else { file_extension(path) }))
}

/// hts_detect_format2's tests for an index, on a file's first (decompressed) bytes.
fn index_kind(s: &[u8], gzip: bool, ext: &str) -> bool {
    if s.len() >= 4 && s[3] <= 4 {
        return matches!(&s[..4], b"BAI\x01" | b"CSI\x01" | b"TBI\x01")
            || (ext.eq_ignore_ascii_case("gzi") && classify(s) == Kind::Other && !matches!(&s[..4], b"BCF\x02" | b"BCF\x04"));
    }
    if classify(s) != Kind::Other {
        return false;
    }
    let ext = ext.to_ascii_lowercase();
    match tabbed_columns(s).as_deref() {
        Some(b"iiiiii") => gzip || ext.contains("fqi"),
        Some([_, b'i', b'i', b'i', b'i', b'i']) => ext.contains("fqi"),
        Some([_, b'i', b'i', b'i', b'i']) => ext.contains("fai"),
        _ => false,
    }
}

/// find_file_extension: what follows the last '.' of the file name (before "##idx##"), with the one before it for
/// .gz and .bgz; empty for none or one of more than 8 or less than 2 characters.
fn file_extension(path: &str) -> &str {
    let p = path.find("##idx##").map_or(path, |i| &path[..i]);
    let b = p.as_bytes();
    let back = |mut i: usize| {
        while i > 0 && (i == b.len() || !matches!(b[i], b'.' | b'/')) {
            i -= 1;
        }
        i
    };
    let mut e = back(b.len());
    if e > 0 && matches!(&b[e..], b".gz" | b".bgz") {
        e = back(e - 1);
    }
    if b.get(e) != Some(&b'.') || !(3..=9).contains(&(b.len() - e)) { "" } else { &p[e + 1..] }
}

/// parse_tabbed_text: the types of the first line's columns ('i' integer, 'C' CIGAR or "*", 's' a sign or ".", 'O'
/// an optional field, 'Z' other), at most 23; a column not ended by a tab or the line's end is not counted. None on a
/// control character.
fn tabbed_columns(s: &[u8]) -> Option<Vec<u8>> {
    const DIGIT: u8 = 1;
    const SIGN: u8 = 2;
    const CIGAR: u8 = 4;
    let (mut cols, mut start, mut seen) = (Vec::new(), 0, 0u8);
    for (i, &c) in s.iter().enumerate() {
        match c {
            b'0'..=b'9' => seen |= DIGIT,
            b'+' | b'-' if i == start => seen |= SIGN,
            // a signed char: bytes from 0x80 are below ' ' and end the scan as a control character does
            b' '..=0x7f if b"MIDNSHP=XB".contains(&c) && i > start && s[i - 1].is_ascii_digit() => seen |= CIGAR,
            b' '..=0x7f => seen |= 8,
            b'\t' | b'\r' | b'\n' => {
                let f = &s[start..i];
                cols.push(match (seen, f) {
                    (DIGIT, _) | (3, _) => b'i',
                    (5, _) | (_, b"*") => b'C',
                    (_, b"+" | b"-" | b".") => b's',
                    _ if f.len() >= 5 && f[2] == b':' && f[4] == b':' => b'O',
                    _ => b'Z',
                });
                if c != b'\t' || cols.len() >= 23 {
                    break;
                }
                start = i + 1;
                seen = 0;
            }
            _ => return None,
        }
    }
    Some(cols)
}

/// The text stream of a detected source. A BGZF one reports a missing EOF block at its end, as htslib does (it does
/// not check up front for text: no bgzf_check_EOF outside bam_hdr_read and the synced VCF reader).
pub fn text_reader(mut src: Src, compressed: bool) -> io::Result<Lines> {
    if !compressed {
        return Ok(Lines::new(Box::new(src)));
    }
    let h = src.peek(18)?;
    let bgzf = h.len() >= 18 && h[3] & 4 != 0 && &h[12..16] == b"BC\x02\x00";
    let g = Gunzip::new(src)?;
    Ok(Lines::new(Box::new(if bgzf { g.bgzf_eof() } else { g })))
}

pub fn classify(s: &[u8]) -> Kind {
    if s.is_empty() {
        return Kind::Empty;
    }
    if s.len() >= 4 && &s[..4] == b"BAM\x01" {
        return Kind::Bam;
    }
    if crate::cram::is_cram(s) {
        return Kind::Cram;
    }
    if s.len() >= 4 && s[0] == b'@' && matches!(&s[..4], b"@HD\t" | b"@SQ\t" | b"@RG\t" | b"@PG\t" | b"@CO\t") {
        return Kind::Sam;
    }
    if s[0] == b'>' && is_fastaq(s) {
        return Kind::Fasta;
    }
    if s[0] == b'@' && is_fastaq(s) {
        return Kind::Fastq;
    }
    if looks_like_sam_columns(s) {
        return Kind::Sam;
    }
    Kind::Other
}

impl Src {
    /// Reads ahead up to `n` bytes without consuming them (hpeek).
    pub fn peek(&mut self, n: usize) -> io::Result<&[u8]> {
        self.fill_pre(n)?;
        Ok(self.pre_slice())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A reader that gives its data in pieces of `step` bytes at most.
    struct Pieces(io::Cursor<Vec<u8>>, usize);

    impl Read for Pieces {
        fn read(&mut self, b: &mut [u8]) -> io::Result<usize> {
            let n = b.len().min(self.1);
            self.0.read(&mut b[..n])
        }
    }

    /// kstring.c's kgetline2, as hts_getline calls it, with hgetc for the reads: a byte at a time up to the '\n',
    /// then the '\n' and a '\r' before it off. None: EOF, nothing read.
    fn c_getline(data: &[u8], at: &mut usize) -> Option<Vec<u8>> {
        let mut s = Vec::new();
        while *at < data.len() {
            s.push(data[*at]);
            *at += 1;
            if s.last() == Some(&b'\n') {
                break;
            }
        }
        if s.is_empty() {
            return None;
        }
        if s.last() == Some(&b'\n') {
            s.pop();
            if s.last() == Some(&b'\r') {
                s.pop();
            }
        }
        Some(s)
    }

    #[test]
    fn getline_is_hts_getline() {
        const BUF: usize = 1 << 17;
        let long = |n: usize| -> Vec<u8> { (0..n).map(|i| b'a' + (i % 23) as u8).collect() };
        // empty lines, '\r' alone, in a line and doubled, NUL bytes, bytes past 127
        let mut data = b"a\n\n\r\n\rb\r\r\nc\0d\0\n\xff\x8a\x0b\n".to_vec();
        // lines that end around the buffer's end, and lines longer than it, with and without '\r'
        for n in [BUF - 30, 1, 0, BUF - 1, BUF, BUF + 1, 3 * BUF + 5, 7] {
            for end in [&b"\n"[..], b"\r\n"] {
                data.extend(long(n));
                data.extend(end);
            }
        }
        // a '\n' as the buffer's last byte and as the next one's first
        for at in [BUF - 1, BUF] {
            let mut d = long(at);
            d.extend(b"\nnext\n");
            check(d);
        }
        // at the end: a newline, none, a '\r' with none
        for end in [&b""[..], b"last", b"last\r", b"\r", b"\0"] {
            let mut d = data.clone();
            d.extend(end);
            check(d);
        }
        check(Vec::new());

        fn check(data: Vec<u8>) {
            for step in [1000, 4099, usize::MAX] {
                let mut l = Lines::new(Box::new(Pieces(io::Cursor::new(data.clone()), step)));
                let (mut at, mut n, mut line) = (0, 0, b"old".to_vec());
                while let Some(want) = c_getline(&data, &mut at) {
                    assert!(l.getline(&mut line).unwrap());
                    assert!(line == want, "line {n}, {} bytes for {}", line.len(), want.len());
                    n += 1;
                    assert_eq!(l.lineno, n);
                }
                assert!(!l.getline(&mut line).unwrap());
                assert!(line.is_empty());
            }
        }
    }
}
