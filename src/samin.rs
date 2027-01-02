//! Alignment input of any kind samtools reads here: BAM, CRAM, or SAM text (plain, gzip or BGZF), detected from
//! the content as hts_open does. SAM records are parsed as htslib's sam_parse1 parses them.

use std::io;

use crate::bam::{Header, ReadErr, Record};
pub use crate::samparse::{aux_parse, nt16, sam_parse1};
use crate::hts::Bgzf;
use crate::textin::{Kind, Lines, open_detect, text_reader};

pub enum AlnIn {
    Bam(Bgzf),
    Sam(SamIn),
    Cram(Box<crate::cram::CramReader>),
    /// A file htslib opens but cannot read a header from (empty, text, ...).
    Unreadable,
}

/// The text under a SAM reader: plain or gzip through Lines, BGZF through Bgzf (virtual offsets for an index).
pub(crate) enum Text {
    Lines(Lines),
    Bgzf(Bgzf),
}

impl Text {
    pub(crate) fn getline(&mut self, line: &mut Vec<u8>) -> io::Result<bool> {
        match self {
            Text::Lines(l) => l.getline(line),
            Text::Bgzf(b) => b.getline(line),
        }
    }

    fn peek_byte(&mut self) -> io::Result<Option<u8>> {
        match self {
            Text::Lines(l) => l.peek_byte(),
            Text::Bgzf(b) => b.peek_byte(),
        }
    }
}

pub struct SamIn {
    lines: Text,
    lineno: u64,
    /// For BGZF: the virtual offset of the first line after the header (htslib's bgzf_tell after sam_hdr_read,
    /// which only peeks at that line).
    pub first_off: u64,
    /// A record line read while looking for the end of the header.
    pending: Option<Vec<u8>>,
    line: Vec<u8>,
    /// fp->filter: the records it is not true for are passed over.
    pub filter: Option<Box<crate::expr::InFilter>>,
}

pub enum OpenErr {
    Io(#[allow(dead_code)] io::Error),
}

impl AlnIn {
    /// sam_open_format (with a "reference=" option, --reference, for CRAM) and format detection. `threads` for
    /// BGZF decompression of BAM.
    pub fn open_ref(path: &str, threads: usize, reference: Option<&str>) -> Result<AlnIn, OpenErr> {
        let (kind, compressed, mut src) = open_detect(path).map_err(OpenErr::Io)?;
        match kind {
            Kind::Bam => Ok(AlnIn::Bam(Bgzf::new(src, threads))),
            Kind::Cram => {
                let mut c = crate::cram::CramReader::open(src, path).map_err(|e| OpenErr::Io(io::Error::from_raw_os_error(e)))?;
                if let Some(r) = reference {
                    c.set_reference(r).map_err(|_| OpenErr::Io(io::Error::from_raw_os_error(crate::hts::bad_reference(path))))?;
                }
                Ok(AlnIn::Cram(Box::new(c)))
            }
            Kind::Sam => Ok(AlnIn::Sam(SamIn::with_threads(src, compressed, threads).map_err(OpenErr::Io)?)),
            Kind::Other if !compressed && src.peek(1024).map(crate::hts::is_unknown_binary).unwrap_or(false) => {
                crate::hts::refuse_unknown_format(path);
                Err(OpenErr::Io(io::Error::from_raw_os_error(crate::hts::ENOEXEC)))
            }
            _ => Ok(AlnIn::Unreadable),
        }
    }

    /// HTS_OPT_FILTER: reads pass over the records `expr` is not true for (None: no filter).
    pub fn set_filter(&mut self, expr: Option<&[u8]>) {
        let f = expr.map(crate::expr::InFilter::new);
        match self {
            AlnIn::Bam(r) => r.filter = f,
            AlnIn::Sam(s) => s.filter = f,
            AlnIn::Cram(c) => c.filter = f,
            AlnIn::Unreadable => {}
        }
    }

    /// What setting a thread pool (or hts_set_threads) on the input does for a CRAM: decoding on `n` threads with a
    /// results queue of `qsize` (BAM and SAM inputs get their threads when opened).
    pub fn set_cram_threads(&mut self, n: usize, qsize: usize) {
        if let AlnIn::Cram(c) = self {
            c.set_threads(n, qsize);
        }
    }

    /// CRAM_OPT_REQUIRED_FIELDS, with CRAM_OPT_DECODE_MD 0 (NM and MD are not computed): nothing for other inputs.
    pub fn set_cram_fields(&mut self, rf: u32) {
        if let AlnIn::Cram(c) = self {
            c.set_required_fields(rf);
            c.decode_md = 0;
        }
    }

    /// sam_hdr_read.
    pub fn read_header(&mut self) -> Result<Header, ()> {
        match self {
            AlnIn::Bam(r) => Header::read(r).map_err(|_| ()),
            AlnIn::Sam(s) => s.read_header(),
            AlnIn::Cram(c) => Ok(c.header()),
            AlnIn::Unreadable => Err(()),
        }
    }

    /// sam_read1: Ok(true) a record, Ok(false) EOF.
    pub fn read(&mut self, h: &Header, b: &mut Record) -> Result<bool, ReadErr> {
        match self {
            AlnIn::Bam(r) => crate::view::sam_read1(r, h, b),
            AlnIn::Sam(s) => s.read(h, b),
            AlnIn::Cram(c) => c.read(b),
            AlnIn::Unreadable => Ok(false),
        }
    }
}

impl SamIn {
    /// A SAM text reader on a source detected as SAM (`compressed`: gzip or BGZF); a BGZF one is decompressed on
    /// `threads` extra threads. The text is read as htslib reads it without threads whatever `threads` is: a
    /// deliberate difference from samtools 1.25, whose multithreaded SAM reader (sam_set_threads) loses the whole
    /// 240,000-byte chunk holding a line that does not parse, without the "Parse error at line" warning, with an
    /// errno that depends on thread timing, and then fails to close with -5 (samtools/htslib#2241; NOTES.md).
    /// A damaged BGZF block is reported as htslib's single-threaded reader reports it.
    pub fn with_threads(mut src: crate::hts::Src, compressed: bool, threads: usize) -> io::Result<SamIn> {
        let h = src.peek(18)?;
        let bgzf = compressed && h.len() >= 18 && h[3] & 4 != 0 && &h[12..16] == b"BC\x02\x00";
        let lines = if bgzf {
            Text::Bgzf(Bgzf::new_st_errors(src, threads))
        } else {
            Text::Lines(text_reader(src, compressed)?)
        };
        Ok(SamIn { lines, lineno: 0, first_off: 0, pending: None, line: Vec::new(), filter: None })
    }

    /// bgzf_seek to a line start (an index query); only for BGZF.
    pub fn seek(&mut self, off: u64) -> io::Result<()> {
        self.pending = None;
        match &mut self.lines {
            Text::Bgzf(b) => b.seek(off),
            Text::Lines(_) => Err(io::Error::from(io::ErrorKind::Unsupported)),
        }
    }

    /// The BGZF reader under a BGZF-compressed SAM (for bgzf_tell and seeks).
    pub fn bgzf(&mut self) -> Option<&mut Bgzf> {
        match &mut self.lines {
            Text::Bgzf(b) => Some(b),
            Text::Lines(_) => None,
        }
    }

    /// sam_hdr_build_from_sam_file: '@' lines while the next byte (bgzf_peek / hpeek) is '@'. A first line that
    /// is not one (no header) has been read already: it is parsed as the first record, without the "Parse error"
    /// warning (sam_read1_sam's fp->line).
    pub fn read_header(&mut self) -> Result<Header, ()> {
        self.read_header_aux(None)
    }

    /// sam_hdr_read with hts_set_fai_filename's `fai`: a header without @SQ lines gets one per .fai line
    /// (sam_hdr_build_from_sam_file); the .fai failing to open fails the header.
    pub fn read_header_aux(&mut self, fai: Option<&str>) -> Result<Header, ()> {
        let mut text = Vec::new();
        loop {
            match self.lines.getline(&mut self.line) {
                Ok(true) => self.lineno += 1,
                Ok(false) => {
                    if self.lineno == 0 {
                        return Err(());
                    }
                    break;
                }
                Err(_) => return Err(()),
            }
            if self.line.first() != Some(&b'@') {
                self.pending = Some(std::mem::take(&mut self.line));
                break;
            }
            text.extend_from_slice(&self.line);
            text.push(b'\n');
            match self.lines.peek_byte() {
                Ok(Some(b'@')) => {}
                Ok(_) => break,
                Err(_) => return Err(()),
            }
        }
        if let Text::Bgzf(b) = &self.lines {
            self.first_off = b.tell();
        }
        if let Some(fai) = fai
            && !text.split(|&c| c == b'\n').any(|l| l.starts_with(b"@SQ\t"))
        {
            let fai = fai.find("##idx##").map(|i| &fai[i + 7..]).unwrap_or(fai);
            let data = std::fs::read(fai).map_err(|_| ())?;
            for line in data.split(|&c| c == b'\n') {
                let line = line.strip_suffix(b"\r").unwrap_or(line);
                let Some(t) = line.iter().position(|&c| c == b'\t') else { continue };
                text.extend_from_slice(b"@SQ\tSN:");
                text.extend_from_slice(&line[..t]);
                text.extend_from_slice(format!("\tLN:{}\n", strtoll(&line[t..])).as_bytes());
            }
        }
        crate::hrecs::sam_text_header(&text)
    }

    /// hts_close's answer for the input: bgzf_close's -1 for a BGZF stream that failed to read.
    pub fn close_status(&self) -> Result<(), i32> {
        match &self.lines {
            Text::Bgzf(b) if b.failed() => Err(-1),
            _ => Ok(()),
        }
    }

    /// sam_read1.
    pub fn read(&mut self, h: &Header, b: &mut Record) -> Result<bool, ReadErr> {
        loop {
            if !self.read_any(h, b)? {
                return Ok(false);
            }
            let pass = match self.filter.as_mut() {
                Some(f) => f.passes(|| h.copy(), b)?,
                None => true,
            };
            if pass {
                return Ok(true);
            }
        }
    }

    /// sam_read1_sam.
    fn read_any(&mut self, h: &Header, b: &mut Record) -> Result<bool, ReadErr> {
        if let Some(l) = self.pending.take() {
            // The first line after the header, parsed as read (no warning).
            let r = sam_parse1(&l, h, b);
            self.line = l;
            return r.map(|_| true).map_err(|_| ReadErr::Invalid);
        }
        let line = match self.pending.take() {
            Some(l) => l,
            None => {
                let mut l = std::mem::take(&mut self.line);
                match self.lines.getline(&mut l) {
                    Ok(true) => self.lineno += 1,
                    Ok(false) => {
                        self.line = l;
                        return Ok(false);
                    }
                    Err(_) => return Err(ReadErr::Io),
                }
                l
            }
        };
        let r = sam_parse1(&line, h, b);
        self.line = line;
        match r {
            Ok(()) => Ok(true),
            Err(()) => {
                hts_warn!("[W::sam_read1_sam] Parse error at line {}", self.lineno);
                Err(ReadErr::Invalid)
            }
        }
    }
}

pub fn _unused(_: Kind) {}

/// strtoll(s, NULL, 10) on a .fai length field: leading white space, a sign, then digits.
fn strtoll(s: &[u8]) -> i64 {
    let mut i = s.iter().take_while(|c| c.is_ascii_whitespace()).count();
    let neg = s.get(i) == Some(&b'-');
    if matches!(s.get(i), Some(b'-' | b'+')) {
        i += 1;
    }
    let mut v: i64 = 0;
    for &c in s[i..].iter().take_while(|c| c.is_ascii_digit()) {
        v = v.saturating_mul(10).saturating_add((c - b'0') as i64);
    }
    if neg { -v } else { v }
}
