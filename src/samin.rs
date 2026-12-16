//! Alignment input of any kind samtools reads here: BAM, CRAM, or SAM text (plain, gzip or BGZF), detected from
//! the content as hts_open does. SAM records are parsed as htslib's sam_parse1 parses them.

use std::io;

use crate::bam::{Header, ReadErr, Record, reg2bin};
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

    /// bgzf_read / hread: fills `buf` unless the data ends first.
    fn read_full(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            Text::Lines(l) => l.read_full(buf),
            Text::Bgzf(b) => b.read_full(buf),
        }
    }
}

/// htslib's SAM_NBYTES: the text a multithreaded SAM reader hands a parse worker at a time.
const SAM_NBYTES: usize = 240000;

/// What sam_set_threads (any -@ on a SAM input) changes: after the first record line, the text is cut into
/// chunks of SAM_NBYTES ending at a line end (sam_dispatcher_read) and each chunk is parsed whole
/// (sam_parse_worker). A line that does not parse loses its whole chunk, with no "Parse error at line"
/// warning, and closing the file then fails with -EIO (check_sam_close's "error closing ...: -5").
struct Mt {
    frag: Vec<u8>,
    recs: std::collections::VecDeque<Record>,
    eof: bool,
    /// fd->errcode
    failed: bool,
}

pub struct SamIn {
    lines: Text,
    lineno: u64,
    /// For BGZF: the virtual offset of the first line after the header (htslib's bgzf_tell after sam_hdr_read,
    /// which only peeks at that line).
    pub first_off: u64,
    mt: Option<Mt>,
    /// A record line read while looking for the end of the header.
    pending: Option<Vec<u8>>,
    line: Vec<u8>,
}

const NT16: [u8; 256] = {
    let mut t = [15u8; 256];
    let s = b"=ACMGRSVTWYHKDBN";
    let mut i = 0;
    while i < 16 {
        t[s[i] as usize] = i as u8;
        t[s[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    // seq_nt16_table: U is T
    t[b'U' as usize] = 8;
    t[b'u' as usize] = 8;
    t
};

pub fn nt16(c: u8) -> u8 {
    NT16[c as usize]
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
                let bad = || OpenErr::Io(io::Error::from_raw_os_error(8));
                if let Some(r) = reference {
                    c.set_reference(r).map_err(|_| bad())?;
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

    /// What setting a thread pool (or hts_set_threads) on the input does for a CRAM: decoding on `n` threads with a
    /// results queue of `qsize` (BAM and SAM inputs get their threads when opened).
    pub fn set_cram_threads(&mut self, n: usize, qsize: usize) {
        if let AlnIn::Cram(c) = self {
            c.set_threads(n, qsize);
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
    /// `threads` extra threads, and any `threads` makes the parsing multithreaded (sam_set_threads; see Mt).
    pub fn with_threads(mut src: crate::hts::Src, compressed: bool, threads: usize) -> io::Result<SamIn> {
        let h = src.peek(18)?;
        let bgzf = compressed && h.len() >= 18 && h[3] & 4 != 0 && &h[12..16] == b"BC\x02\x00";
        let lines = if bgzf { Text::Bgzf(Bgzf::new(src, threads)) } else { Text::Lines(text_reader(src, compressed)?) };
        let mt = (threads > 0).then(|| Mt { frag: Vec::new(), recs: Default::default(), eof: false, failed: false });
        Ok(SamIn { lines, lineno: 0, first_off: 0, mt, pending: None, line: Vec::new() })
    }

    /// bgzf_seek to a line start (an index query); only for BGZF.
    pub fn seek(&mut self, off: u64) -> io::Result<()> {
        self.pending = None;
        // sam_read1_sam: no multithreaded parsing after a seek.
        self.mt = None;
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
        crate::catrh::sam_text_header(&text)
    }

    /// sam_set_threads was given threads: the records come from the multithreaded reader.
    pub fn is_mt(&self) -> bool {
        self.mt.is_some()
    }

    /// hts_close's answer for the input: Err(-errcode) after a multithreaded parse failure.
    pub fn close_status(&self) -> Result<(), i32> {
        // sam_state_destroy's status | bgzf_close's -1 for a BGZF stream that failed to read.
        if let Text::Bgzf(b) = &self.lines
            && b.failed()
        {
            return Err(-1);
        }
        match &self.mt {
            Some(m) if m.failed => Err(-5),
            _ => Ok(()),
        }
    }

    /// The next chunk of records of a multithreaded reader; Ok(false) at the end, Err when it does not parse.
    fn mt_fill(&mut self, h: &Header) -> Result<bool, ReadErr> {
        let m = self.mt.as_mut().unwrap();
        loop {
            if m.failed {
                return Err(ReadErr::Invalid);
            }
            if m.eof {
                return Ok(false);
            }
            let mut data = std::mem::take(&mut m.frag);
            let mut alloc = SAM_NBYTES.max(data.len() + SAM_NBYTES / 2);
            let full;
            loop {
                let start = data.len();
                data.resize(alloc, 0);
                let n = match self.lines.read_full(&mut data[start..]) {
                    Ok(n) => n,
                    Err(_) => {
                        m.failed = true;
                        return Err(ReadErr::Io);
                    }
                };
                data.truncate(start + n);
                if n == 0 {
                    // EOF (a fragment carried over is dropped, as sam_dispatcher_read does).
                    m.eof = true;
                    return Ok(false);
                }
                if data.len() == alloc {
                    match data[1..].iter().rposition(|&c| c == b'\n') {
                        None => {
                            alloc *= 2;
                            continue;
                        }
                        Some(p) => {
                            m.frag = data[p + 2..].to_vec();
                            data.truncate(p + 2);
                            full = true;
                        }
                    }
                } else {
                    full = false;
                }
                break;
            }
            if !full {
                m.eof = true;
            }
            // sam_parse_worker
            let mut cp = 0;
            while cp < data.len() {
                let (line_end, next) = match data[cp..].iter().position(|&c| c == b'\n') {
                    Some(p) => {
                        let mut e = cp + p;
                        if e > cp && data[e - 1] == b'\r' {
                            e -= 1;
                        }
                        (e, cp + p + 1)
                    }
                    None => (data.len(), data.len()),
                };
                let mut r = Record::default();
                if sam_parse1(&data[cp..line_end], h, &mut r).is_err() {
                    m.failed = true;
                    m.recs.clear();
                    return Err(ReadErr::Invalid);
                }
                m.recs.push_back(r);
                cp = next;
            }
            if !m.recs.is_empty() {
                return Ok(true);
            }
        }
    }

    pub fn read(&mut self, h: &Header, b: &mut Record) -> Result<bool, ReadErr> {
        if let Some(l) = self.pending.take() {
            // The first line after the header, parsed as read (no warning).
            let r = sam_parse1(&l, h, b);
            self.line = l;
            return r.map(|_| true).map_err(|_| ReadErr::Invalid);
        }
        if self.mt.is_some() {
            if self.mt.as_ref().unwrap().recs.is_empty() && !self.mt_fill(h)? {
                return Ok(false);
            }
            *b = self.mt.as_mut().unwrap().recs.pop_front().unwrap();
            return Ok(true);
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

/// hts_str2uint: digits (a leading '+' allowed), saturating with `overflow` past `bits`.
fn str2uint(s: &[u8], p: &mut usize, bits: u32, overflow: &mut bool) -> u64 {
    let limit: u64 = if bits >= 64 { u64::MAX } else { (1u64 << bits) - 1 };
    if *p < s.len() && s[*p] == b'+' {
        *p += 1;
    }
    let mut n: u64 = 0;
    while *p < s.len() && s[*p].is_ascii_digit() {
        let d = (s[*p] - b'0') as u64;
        if n > (limit - d) / 10 {
            *overflow = true;
            n = limit;
            while *p < s.len() && s[*p].is_ascii_digit() {
                *p += 1;
            }
            return n;
        }
        n = n * 10 + d;
        *p += 1;
    }
    n
}

fn str2int(s: &[u8], p: &mut usize, bits: u32, overflow: &mut bool) -> i64 {
    let limit: u64 = (1u64 << (bits - 1)) - 1;
    let neg = *p < s.len() && s[*p] == b'-';
    if neg {
        *p += 1;
        let v = str2uint(s, p, 64, overflow);
        if v > limit + 1 {
            *overflow = true;
            return -((limit + 1) as i128) as i64;
        }
        -(v as i128) as i64
    } else {
        let v = str2uint(s, p, 64, overflow);
        if v > limit {
            *overflow = true;
            return limit as i64;
        }
        v as i64
    }
}

fn token<'a>(s: &'a [u8], p: &mut usize) -> Option<&'a [u8]> {
    let st = *p;
    let t = s[st..].iter().position(|&c| c == b'\t')?;
    *p = st + t + 1;
    Some(&s[st..st + t])
}

const CIGAR_OPS: &[u8] = b"MIDNSHP=XB";

fn parse_flag(s: &[u8], p: &mut usize, overflow: &mut bool) -> u16 {
    let c = s.get(*p).copied().unwrap_or(0);
    if (b'1'..=b'9').contains(&c) {
        str2uint(s, p, 16, overflow) as u16
    } else if c == b'0' {
        if s.get(*p + 1) == Some(&b'\t') {
            *p += 1;
            0
        } else {
            let (v, n) = crate::getopt::strtol(&s[*p..], 0);
            *p += n.max(1);
            if v > 65535 || v < 0 {
                *overflow = true;
                65535
            } else {
                v as u16
            }
        }
    } else {
        0
    }
}

/// sam_parse1 for one line (no trailing newline).
pub fn sam_parse1(s: &[u8], h: &Header, b: &mut Record) -> Result<(), ()> {
    let err = |m: &str| {
        hts_err!("[E::sam_parse1] {m}");
    };
    let mut ov = false;
    let mut p = 0usize;
    *b = Record::default();
    let qname = token(s, &mut p).ok_or(())?;
    if qname.is_empty() {
        hts_warn!("[W::sam_parse1] empty query name");
    }
    if qname.len() + 1 > 255 {
        err("query name too long");
        return Err(());
    }
    let mut data = Vec::with_capacity(s.len());
    data.extend_from_slice(qname);
    data.push(0);
    let extranul = (4 - (data.len() & 3)) & 3;
    data.extend(std::iter::repeat_n(0u8, extranul));
    b.l_extranul = extranul as u8;
    b.l_qname = (qname.len() + 1 + extranul) as u16;
    b.flag = parse_flag(s, &mut p, &mut ov);
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    let rname = token(s, &mut p).ok_or(())?;
    if rname != b"*" {
        if h.names.is_empty() {
            err("no SQ lines present in the header");
            return Err(());
        }
        b.tid = h.names.iter().position(|n| n.as_slice() == rname).map_or(-1, |x| x as i32);
        if b.tid < 0 {
            hts_warn!("[W::sam_parse1] unrecognized reference name \"{}\"; treated as unmapped", String::from_utf8_lossy(rname));
        }
    } else {
        b.tid = -1;
    }
    b.pos = str2uint(s, &mut p, 62, &mut ov) as i64 - 1;
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    if b.pos < 0 && b.tid >= 0 {
        hts_warn!("[W::sam_parse1] mapped query cannot have zero coordinate; treated as unmapped");
        b.tid = -1;
    }
    if b.tid < 0 {
        b.flag |= 4;
    }
    b.qual = str2uint(s, &mut p, 8, &mut ov) as u8;
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    let cigreflen: i64;
    if s.get(p) != Some(&b'*') {
        let end = s[p..].iter().position(|&c| c == b'\t').map(|x| p + x).ok_or(())?;
        let n_cigar = s[p..end].iter().filter(|c| !c.is_ascii_digit()).count();
        if n_cigar == 0 {
            hts_err!("[E::parse_cigar] No CIGAR operations");
            return Err(());
        }
        let mut rlen: i64 = 0;
        for _ in 0..n_cigar {
            let st = p;
            let len = str2uint(s, &mut p, 28, &mut ov) as u32;
            if p == st || ov {
                hts_err!("[E::parse_cigar] CIGAR length invalid");
                return Err(());
            }
            let op = CIGAR_OPS.iter().position(|&c| c == s[p]).ok_or_else(|| hts_err!("[E::parse_cigar] Unrecognized CIGAR operator"))? as u32;
            p += 1;
            if (0x3C1A7u32 >> (op << 1)) & 2 != 0 {
                rlen += len as i64;
            }
            data.extend_from_slice(&((len << 4) | op).to_le_bytes());
        }
        b.n_cigar = n_cigar as u32;
        if s.get(p) != Some(&b'\t') {
            return Err(());
        }
        p += 1;
        let r = if b.flag & 4 == 0 { rlen } else { 1 };
        cigreflen = if r == 0 { 1 } else { r };
    } else {
        if b.flag & 4 == 0 {
            hts_warn!("[W::sam_parse1] mapped query must have a CIGAR; treated as unmapped");
        }
        b.flag |= 4;
        token(s, &mut p).ok_or(())?;
        cigreflen = 1;
    }
    if (1i64 << 62) - 1 - cigreflen <= b.pos {
        err("read ends beyond highest supported position");
        return Err(());
    }
    b.bin = reg2bin(b.pos, b.pos + cigreflen, 14, 5) as u16;
    let rnext = token(s, &mut p).ok_or(())?;
    if rnext == b"=" {
        b.mtid = b.tid;
    } else if rnext == b"*" {
        b.mtid = -1;
    } else {
        b.mtid = h.names.iter().position(|n| n.as_slice() == rnext).map_or(-1, |x| x as i32);
        if b.mtid < 0 {
            hts_warn!("[W::sam_parse1] unrecognized mate reference name \"{}\"; treated as unmapped", String::from_utf8_lossy(rnext));
        }
    }
    b.mpos = str2uint(s, &mut p, 62, &mut ov) as i64 - 1;
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    if b.mpos < 0 && b.mtid >= 0 {
        hts_warn!("[W::sam_parse1] mapped mate cannot have zero coordinate; treated as unmapped");
        b.mtid = -1;
    }
    b.isize = str2int(s, &mut p, 63, &mut ov);
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    if ov {
        err("number outside allowed range");
        return Err(());
    }
    let seq = token(s, &mut p).ok_or(())?;
    if seq != b"*" {
        b.l_qseq = seq.len() as i32;
        let mut i = 0;
        while i + 1 < seq.len() {
            data.push((NT16[seq[i] as usize] << 4) | NT16[seq[i + 1] as usize]);
            i += 2;
        }
        if i < seq.len() {
            data.push(NT16[seq[i] as usize] << 4);
        }
    } else {
        b.l_qseq = 0;
    }
    let lq = b.l_qseq as usize;
    if s.get(p) == Some(&b'*') && matches!(s.get(p + 1), Some(&b'\t') | None) {
        data.extend(std::iter::repeat_n(0xffu8, lq));
        p += 2;
    } else {
        if s.len() - p < lq || !matches!(s.get(p + lq), Some(&b'\t') | None) {
            err("SEQ and QUAL are of different length");
            return Err(());
        }
        let mut uflow = 0u8;
        for &c in &s[p..p + lq] {
            let v = c.wrapping_sub(33);
            uflow |= v;
            data.push(v);
        }
        if uflow & 0x80 != 0 {
            err("invalid QUAL character");
            return Err(());
        }
        p += lq + 1;
    }
    let p = p.min(s.len());
    b.data = data;
    aux_parse(&s[p..], b, false, None).map_err(|_| ())?;
    let t2c = b.tag2cigar_pub();
    if t2c == 0 {
        if b.l_qseq != 0 && b.n_cigar != 0 {
            let ql: i64 = (0..b.n_cigar as usize).filter(|&i| (0x3C1A7u32 >> ((b.cigar(i) & 0xf) << 1)) & 1 != 0).map(|i| (b.cigar(i) >> 4) as i64).sum();
            if ql != b.l_qseq as i64 {
                err("CIGAR and query sequence are of different length");
                return Err(());
            }
        }
    } else if t2c < 0 {
        return Err(());
    }
    Ok(())
}

/// aux_parse: SAM-text aux fields ("XX:T:value", tab separated) appended to b. `lenient` skips fields it cannot
/// read (FASTQ comments); `whitelist` keeps only those tags.
pub fn aux_parse(s: &[u8], b: &mut Record, lenient: bool, whitelist: Option<&std::collections::HashSet<u16>>) -> Result<(), ()> {
    let mut q = 0usize;
    let p = s.len();
    let mut overflow = false;
    let isspace = |c: u8| c == b' ' || (b'\t'..=b'\r').contains(&c);
    let at = |i: usize| -> u8 { s.get(i).copied().unwrap_or(0) };
    'outer: while q < p {
        let checkpoint = b.data.len();
        macro_rules! perr {
            ($cond:expr, $msg:expr) => {
                if $cond {
                    if lenient {
                        while q < p && !isspace(s[q]) {
                            q += 1;
                        }
                        while q < p && isspace(s[q]) {
                            q += 1;
                        }
                        b.data.truncate(checkpoint);
                        continue 'outer;
                    } else {
                        hts_err!("[E::aux_parse] {}", $msg);
                        return Err(());
                    }
                }
            };
        }
        if p - q < 5 {
            if lenient {
                break;
            }
            hts_err!("[E::aux_parse] Incomplete aux field");
            return Err(());
        }
        perr!(s[q] < b'!' || s[q + 1] < b'!', "invalid aux tag id");
        if lenient && (s[q + 2] | s[q + 4]) != b':' {
            while q < p && !isspace(s[q]) {
                q += 1;
            }
            while q < p && isspace(s[q]) {
                q += 1;
            }
            continue;
        }
        if let Some(w) = whitelist {
            let tt = (s[q] as u16) * 256 + s[q + 1] as u16;
            if !w.contains(&tt) {
                while q < p && s[q] != b'\t' {
                    q += 1;
                }
                continue;
            }
        }
        b.data.extend_from_slice(&s[q..q + 2]);
        q += 3;
        let ty = s[q];
        q += 2;
        if ty != b'Z' && ty != b'H' {
            perr!(at(q) <= b'\t', "incomplete aux field");
        }
        match ty {
            b'A' | b'a' | b'c' | b'C' => {
                b.data.push(b'A');
                b.data.push(at(q));
                q += 1;
            }
            b'i' | b'I' => {
                if at(q) == b'-' {
                    let x = str2int(s, &mut q, 32, &mut overflow) as i32;
                    if x >= i8::MIN as i32 {
                        b.data.push(b'c');
                        b.data.push(x as i8 as u8);
                    } else if x >= i16::MIN as i32 {
                        b.data.push(b's');
                        b.data.extend_from_slice(&(x as i16).to_le_bytes());
                    } else {
                        b.data.push(b'i');
                        b.data.extend_from_slice(&x.to_le_bytes());
                    }
                } else {
                    let x = str2uint(s, &mut q, 32, &mut overflow) as u32;
                    if x <= u8::MAX as u32 {
                        b.data.push(b'C');
                        b.data.push(x as u8);
                    } else if x <= u16::MAX as u32 {
                        b.data.push(b'S');
                        b.data.extend_from_slice(&(x as u16).to_le_bytes());
                    } else {
                        b.data.push(b'I');
                        b.data.extend_from_slice(&x.to_le_bytes());
                    }
                }
            }
            b'f' | b'd' => {
                let (v, n) = crate::numfmt::c_strtod(&s[q.min(p)..]);
                q += n;
                if ty == b'f' {
                    b.data.push(b'f');
                    b.data.extend_from_slice(&(v as f32).to_le_bytes());
                } else {
                    b.data.push(b'd');
                    b.data.extend_from_slice(&v.to_le_bytes());
                }
            }
            b'Z' | b'H' => {
                let st = q.min(p);
                // strchr(q, '\t') / strlen(q): a NUL ends the value too.
                let end = s[st..].iter().position(|&c| c == b'\t' || c == 0).map_or(p, |x| st + x);
                perr!(ty == b'H' && (end - st) & 1 != 0, "hex field does not have an even number of digits");
                b.data.push(ty);
                b.data.extend_from_slice(&s[st..end]);
                b.data.push(0);
                q = end;
            }
            b'B' => {
                let sub = at(q);
                q += 1;
                perr!(at(q) != 0 && at(q) != b',' && at(q) != b'\t', "B aux field type not followed by ','");
                parse_b_vals(sub, s, &mut q, b, &mut overflow)?;
            }
            _ => {
                perr!(true, format!("unrecognized type '{}'", ty as char));
            }
        }
        while q < p && s[q] > b'\t' {
            q += 1;
        }
        q += 1;
    }
    if !lenient && overflow {
        hts_err!("[E::aux_parse] numeric value out of allowed range");
        return Err(());
    }
    Ok(())
}

/// sam_parse_B_vals: q points at the ',' after the subtype (or the end).
fn parse_b_vals(ty: u8, s: &[u8], q: &mut usize, b: &mut Record, overflow: &mut bool) -> Result<(), ()> {
    let size = match ty {
        b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        _ => {
            hts_err!("[E::sam_parse_B_vals] unrecognized type B:{}", ty as char);
            return Err(());
        }
    };
    let end = s[*q..].iter().position(|&c| c == b'\t').map_or(s.len(), |x| *q + x);
    let n = s[*q..end].iter().filter(|&&c| c == b',').count();
    b.data.push(b'B');
    b.data.push(ty);
    b.data.extend_from_slice(&(n as u32).to_le_bytes());
    let _ = size;
    let mut p = *q;
    for _ in 0..n {
        p += 1; // the ','
        match ty {
            b'c' => {
                let v = str2int(s, &mut p, 8, overflow);
                b.data.push(v as i8 as u8);
            }
            b'C' => {
                let v = str2uint(s, &mut p, 8, overflow);
                b.data.push(v as u8);
            }
            b's' => {
                let v = str2int(s, &mut p, 16, overflow);
                b.data.extend_from_slice(&(v as i16).to_le_bytes());
            }
            b'S' => {
                let v = str2uint(s, &mut p, 16, overflow);
                b.data.extend_from_slice(&(v as u16).to_le_bytes());
            }
            b'i' => {
                let v = str2int(s, &mut p, 32, overflow);
                b.data.extend_from_slice(&(v as i32).to_le_bytes());
            }
            b'I' => {
                let v = str2uint(s, &mut p, 32, overflow);
                b.data.extend_from_slice(&(v as u32).to_le_bytes());
            }
            _ => {
                let (v, k) = crate::numfmt::c_strtod(&s[p..]);
                p += k;
                b.data.extend_from_slice(&(v as f32).to_le_bytes());
            }
        }
        // Skip anything else up to the next ',' or the end of the field.
        while p < end && s[p] != b',' {
            p += 1;
        }
    }
    *q = p;
    Ok(())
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
