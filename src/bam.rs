//! BAM header and records with htslib's in-memory layout (bam1_t), so the C logic ports as is.
//! Ports bam_hdr_read + sam_hdr_sanitise, bam_read1 (qname NUL fix-up, CG tag to CIGAR, CIGAR/SEQ
//! check), bam_write1 and bam_hdr_write, bam_endpos, bam_aux_get.

use crate::hrecs::Hrecs;
use std::io::{self, Write};


pub const BAM_FPAIRED: u16 = 1;
pub const BAM_FPROPER_PAIR: u16 = 2;
pub const BAM_FUNMAP: u16 = 4;
pub const BAM_FMUNMAP: u16 = 8;
pub const BAM_FREVERSE: u16 = 16;
pub const BAM_FREAD1: u16 = 64;
pub const BAM_FREAD2: u16 = 128;
pub const BAM_FSECONDARY: u16 = 256;
pub const BAM_FQCFAIL: u16 = 512;
pub const BAM_FDUP: u16 = 1024;
pub const BAM_FSUPPLEMENTARY: u16 = 2048;

pub const BAM_CSOFT_CLIP: u32 = 4;
pub const BAM_CREF_SKIP: u32 = 3;

/// bam_cigar_type: bit 1 consumes query, bit 2 consumes reference.
#[inline]
pub fn cigar_type(op: u32) -> u32 {
    (0x3C1A7u32 >> (op << 1)) & 3
}

/// What reading BAM takes from its input (hts::Bgzf): reads that fill the buffer unless the data ends
/// (bgzf_read), and bgzf_check_EOF's answer. A trait so that this file needs nothing of the input plumbing:
/// minibwa's `--rs-fixmate` builds BAM with it.
pub trait BamRead {
    fn read_full(&mut self, buf: &mut [u8]) -> std::io::Result<usize>;
    fn check_eof(&mut self) -> Result<i32, i32>;
}

pub struct Header {
    /// h->text after sanitising; exactly l_text bytes (may hold NUL padding).
    pub text: Vec<u8>,
    /// Target names as C strings (up to the first NUL).
    pub names: Vec<Vec<u8>>,
    pub lens: Vec<u32>,
    /// The parsed header (htslib's hrecs), built on demand; once present, output text is rebuilt
    /// from it.
    pub hrecs: Option<Hrecs>,
}

pub enum HdrErr {
    /// Not BAM, truncated or invalid.
    Invalid,
}

/// bam_hdr_read's reads after the magic: a short one is "Truncated BAM header", a failed one "Error reading BGZF
/// stream".
fn read_exact_or(r: &mut impl BamRead, buf: &mut [u8]) -> Result<(), HdrErr> {
    match r.read_full(buf) {
        Ok(n) if n == buf.len() => Ok(()),
        Ok(_) => {
            hts_err!("[E::bam_hdr_read] Truncated BAM header");
            Err(HdrErr::Invalid)
        }
        Err(_) => {
            hts_err!("[E::bam_hdr_read] Error reading BGZF stream");
            Err(HdrErr::Invalid)
        }
    }
}

fn invalid_binary_header() -> Result<Header, HdrErr> {
    hts_err!("[E::bam_hdr_read] Invalid BAM binary header");
    Err(HdrErr::Invalid)
}

impl Header {
    /// bam_hdr_read + sam_hdr_sanitise.
    pub fn read(r: &mut impl BamRead) -> Result<Header, HdrErr> {
        Self::read_checked(r, true)
    }

    /// As `read`, for a file whose header was read (and checked) before: bgzf_check_EOF still decides whether the end
    /// of the data reports a missing EOF block, but nothing is printed now.
    pub fn read_again(r: &mut impl BamRead) -> Result<Header, HdrErr> {
        Self::read_checked(r, false)
    }

    fn read_checked(r: &mut impl BamRead, warn: bool) -> Result<Header, HdrErr> {
        // bam_hdr_read starts with bgzf_check_EOF: a seekable file without the EOF block is reported here; a pipe
        // (2) is not, and gets bgzf_read_block's warning if its data ends without one. htslib only gets here for
        // what hts_open took for BAM; the port's callers send anything, so the report waits for the magic.
        let has_eof = r.check_eof();
        let mut magic = [0u8; 4];
        match r.read_full(&mut magic) {
            Ok(4) if &magic == b"BAM\x01" => {}
            _ => return Err(HdrErr::Invalid),
        }
        match has_eof {
            Err(errno) if warn => crate::htslog::perror("[W::bam_hdr_read] bgzf_check_EOF", errno),
            Ok(0) if warn => crate::htslog::hts_log_warning("bam_hdr_read", "EOF marker is absent. The input is probably truncated"),
            _ => {}
        }
        let mut b4 = [0u8; 4];
        read_exact_or(r, &mut b4)?;
        let l_text = u32::from_le_bytes(b4) as usize;
        let mut text = Vec::new();
        // Read in pieces so a corrupt huge l_text fails on EOF rather than on allocation.
        while text.len() < l_text {
            let want = (l_text - text.len()).min(1 << 20);
            let old = text.len();
            text.resize(old + want, 0);
            read_exact_or(r, &mut text[old..])?;
        }
        read_exact_or(r, &mut b4)?;
        let n_targets = i32::from_le_bytes(b4);
        if n_targets < 0 {
            return invalid_binary_header();
        }
        let mut names = Vec::with_capacity((n_targets as usize).min(1 << 20));
        let mut lens = Vec::with_capacity((n_targets as usize).min(1 << 20));
        for _ in 0..n_targets {
            read_exact_or(r, &mut b4)?;
            let name_len = i32::from_le_bytes(b4);
            if name_len <= 0 {
                return invalid_binary_header();
            }
            let mut name = Vec::new();
            let mut left = name_len as usize;
            while left > 0 {
                let want = left.min(1 << 20);
                let old = name.len();
                name.resize(old + want, 0);
                read_exact_or(r, &mut name[old..])?;
                left -= want;
            }
            if let Some(p) = name.iter().position(|&c| c == 0) {
                name.truncate(p);
            }
            read_exact_or(r, &mut b4)?;
            names.push(name);
            lens.push(u32::from_le_bytes(b4));
        }
        let mut h = Header { text, names, lens, hrecs: None };
        if !h.sanitise(warn) {
            return Err(HdrErr::Invalid);
        }
        Ok(h)
    }

    /// sam_hdr_sanitise: rejects "\n[^@]" (with its line number), warns about NUL bytes before the end and a missing
    /// trailing newline, which it adds.
    fn sanitise(&mut self, warn: bool) -> bool {
        let l_text = self.text.len();
        if l_text == 0 {
            return true;
        }
        let mut last = b'\n';
        let mut lnum = 0u32;
        let mut i = 0;
        while i < l_text {
            let c = self.text[i];
            if c == 0 {
                break;
            }
            if last == b'\n' {
                lnum += 1;
                if c != b'@' {
                    hts_err!("[E::sam_hdr_sanitise] Malformed SAM header at line {lnum}");
                    return false;
                }
            }
            last = c;
            i += 1;
        }
        if warn && self.text[i..].iter().any(|&c| c != 0) {
            crate::htslog::hts_log_warning("sam_hdr_sanitise", "Unexpected NUL character in header. Possibly truncated");
        }
        if last != b'\n' {
            if warn {
                crate::htslog::hts_log_warning("sam_hdr_sanitise", "Missing trailing newline on SAM header. Possibly truncated");
            }
            if i < l_text {
                self.text[i] = b'\n';
            } else {
                self.text.push(b'\n');
            }
        }
        true
    }

    /// sam_hdr_init(): no text, no targets.
    pub fn empty() -> Header {
        Header { text: Vec::new(), names: Vec::new(), lens: Vec::new(), hrecs: None }
    }

    /// A copy with the target names (for formatting on other threads).
    pub fn clone_for_format(&self) -> Header {
        Header { text: Vec::new(), names: self.names.clone(), lens: self.lens.clone(), hrecs: None }
    }

    /// A copy whose text is this header's as it stands.
    pub fn copy(&self) -> Header {
        Header { text: self.out_text().into_owned(), names: self.names.clone(), lens: self.lens.clone(), hrecs: None }
    }

    pub fn n_targets(&self) -> i32 {
        self.names.len() as i32
    }

    /// The text as C sees it for strstr(): up to the first NUL.
    pub fn text_cstr(&self) -> &[u8] {
        match self.text.iter().position(|&c| c == 0) {
            Some(p) => &self.text[..p],
            None => &self.text,
        }
    }

    /// sam_hdr_tid2len: the reference's length, also one that does not fit `lens` (from the parsed header; a SAM's is).
    pub fn tid2len(&self, tid: usize) -> i64 {
        match self.hrecs.as_ref().and_then(|h| h.refs.get(tid)) {
            Some(r) => r.len,
            None => self.lens[tid] as i64,
        }
    }

    /// sam_hdr_fill_hrecs: targets first, then the text, then stub @SQ lines for targets the
    /// text lacks; target arrays follow the parsed @SQ lines when they differ.
    pub fn fill_hrecs(&mut self) -> Result<(), ()> {
        if self.hrecs.is_some() {
            return Ok(());
        }
        let mut h = Hrecs::new();
        if !self.names.is_empty() {
            h.refs_from_targets(&self.names, &self.lens)?;
        }
        if !self.text.is_empty() {
            h.parse_lines(&self.text)?;
        }
        h.add_stub_sq_lines()?;
        self.hrecs = Some(h);
        self.rebuild_target_arrays();
        Ok(())
    }

    /// rebuild_target_arrays / sam_hdr_update_target_arrays
    pub fn rebuild_target_arrays(&mut self) {
        let Some(h) = self.hrecs.as_mut() else { return };
        if h.refs_changed < 0 {
            return;
        }
        let from = h.refs_changed as usize;
        let n = h.nref();
        self.names.truncate(n.max(from));
        self.lens.truncate(n.max(from));
        for i in from..n {
            let r = &h.refs[i];
            if i < self.names.len() {
                self.names[i] = r.name.clone();
                self.lens[i] = if r.len < u32::MAX as i64 { r.len as u32 } else { u32::MAX };
            } else {
                self.names.push(r.name.clone());
                self.lens.push(if r.len < u32::MAX as i64 { r.len as u32 } else { u32::MAX });
            }
        }
        self.names.truncate(n);
        self.lens.truncate(n);
        h.refs_changed = -1;
    }

    pub fn hrecs_mut(&mut self) -> Result<&mut Hrecs, ()> {
        self.fill_hrecs()?;
        Ok(self.hrecs.as_mut().unwrap())
    }

    /// The header text as written: rebuilt from hrecs when parsed, else as read.
    pub fn out_text(&self) -> std::borrow::Cow<'_, [u8]> {
        match &self.hrecs {
            Some(h) => std::borrow::Cow::Owned(h.rebuild_text()),
            None => std::borrow::Cow::Borrowed(&self.text),
        }
    }

    /// bam_name2id / sam_hdr_name2tid (fills hrecs; -2 when the header cannot be parsed).
    pub fn name2tid(&mut self, name: &[u8]) -> i32 {
        if self.fill_hrecs().is_err() {
            return -2;
        }
        self.hrecs.as_ref().unwrap().name2tid(name)
    }

    /// bam_name2id for the reader of SAM text, whose header is parsed already; `last` is a guess at the answer (the
    /// tid of the read before, when this header gave it). A guess the name proves right is what the hash holds: an SN:
    /// name leads to its own @SQ line, also where it is another line's AN: (sam_hrecs_update_hashes).
    #[inline]
    pub fn parsed_name2tid(&self, name: &[u8], last: i32) -> i32 {
        if self.names.get(last as usize).is_some_and(|n| n.as_slice() == name) {
            return last;
        }
        self.find_name(name)
    }

    #[inline(never)]
    fn find_name(&self, name: &[u8]) -> i32 {
        match &self.hrecs {
            Some(h) => h.name2tid(name),
            None => self.names.iter().position(|n| n.as_slice() == name).map_or(-1, |x| x as i32),
        }
    }

    /// samtools_add_pg_line: "@PG ID:samtools[.N] PN:samtools [PP:..] VN:1.25 CL:<argv>".
    pub fn add_pg_line(&mut self, cl: Option<&[u8]>) -> Result<(), ()> {
        let h = self.hrecs_mut()?;
        let mut extra: Vec<(&[u8], &[u8])> = vec![(b"VN", b"1.25")];
        if let Some(c) = cl {
            extra.push((b"CL", c));
        }
        h.add_pg(b"samtools", &extra)
    }

    /// bam_hdr_write (text rebuilt from hrecs when parsed).
    pub fn write_bam<W: Write>(&self, w: &mut W) -> io::Result<()> {
        let text = self.out_text();
        let mut b = Vec::with_capacity(text.len() + 16 + self.names.len() * 16);
        b.extend_from_slice(b"BAM\x01");
        b.extend_from_slice(&(text.len() as u32).to_le_bytes());
        b.extend_from_slice(&text);
        b.extend_from_slice(&(self.names.len() as i32).to_le_bytes());
        for (n, l) in self.names.iter().zip(&self.lens) {
            b.extend_from_slice(&((n.len() + 1) as i32).to_le_bytes());
            b.extend_from_slice(n);
            b.push(0);
            b.extend_from_slice(&l.to_le_bytes());
        }
        w.write_all(&b)
    }

    /// sam_hdr_write for SAM text: the text as is (l_text bytes), then @SQ lines from the targets
    /// when the text has no "@SQ\t" line.
    pub fn write_sam(&self, out: &mut Vec<u8>) {
        if let Some(h) = &self.hrecs {
            out.extend_from_slice(&h.rebuild_text());
            return;
        }
        let t = self.text_cstr();
        let mut no_sq = true;
        let mut p = 0;
        while let Some(off) = find(&t[p..], b"@SQ\t") {
            let at = p + off;
            if at == 0 || t[at - 1] == b'\n' {
                no_sq = false;
                break;
            }
            p = at + 4;
        }
        out.extend_from_slice(&self.text);
        if no_sq {
            for (n, &l) in self.names.iter().zip(&self.lens) {
                out.extend_from_slice(b"@SQ\tSN:");
                out.extend_from_slice(n);
                out.extend_from_slice(b"\tLN:");
                crate::numfmt::put_i64(out, l as i32 as i64);
                out.push(b'\n');
            }
        }
    }
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    h.windows(n.len()).position(|w| w == n)
}

/// bam1_t: core fields plus data laid out as qname (NUL-padded to 4), cigar, seq, qual, aux.
#[derive(Default, Clone)]
pub struct Record {
    pub tid: i32,
    pub pos: i64,
    pub bin: u16,
    pub qual: u8,
    pub l_qname: u16,
    pub l_extranul: u8,
    pub flag: u16,
    pub n_cigar: u32,
    pub l_qseq: i32,
    pub mtid: i32,
    pub mpos: i64,
    pub isize: i64,
    pub data: Vec<u8>,
}

/// bam_read1 result codes.
#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum ReadErr {
    /// Truncated length field (-2).
    Truncated,
    /// Short core (-3).
    Short,
    /// Invalid record (-4).
    Invalid,
    /// BGZF/IO error while reading (htslib also returns -2/-4 here).
    Io,
    /// sam_read1_bam: tid or mtid past the header's targets or below -1 (-3, errno ERANGE).
    Range,
    /// sam_read1: the input's filter expression could not be evaluated (-2).
    Filter,
}

#[inline]
fn le32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])
}

impl Record {
    #[inline]
    pub fn qname_len(&self) -> usize {
        self.l_qname as usize - 1 - self.l_extranul as usize
    }
    #[inline]
    pub fn cigar_off(&self) -> usize {
        self.l_qname as usize
    }
    #[inline]
    pub fn seq_off(&self) -> usize {
        self.l_qname as usize + 4 * self.n_cigar as usize
    }
    #[inline]
    pub fn qual_off(&self) -> usize {
        self.seq_off() + ((self.l_qseq as usize + 1) >> 1)
    }
    #[inline]
    pub fn aux_off(&self) -> usize {
        self.qual_off() + self.l_qseq as usize
    }
    #[inline]
    pub fn cigar(&self, i: usize) -> u32 {
        le32(&self.data, self.l_qname as usize + 4 * i)
    }

    /// bam_cigar2rlen
    pub fn cigar2rlen(&self) -> i64 {
        let mut l = 0i64;
        for k in 0..self.n_cigar as usize {
            let c = self.cigar(k);
            if cigar_type(c & 0xf) & 2 != 0 {
                l += (c >> 4) as i64;
            }
        }
        l
    }

    /// bam_endpos
    #[inline]
    pub fn endpos(&self) -> i64 {
        let mut rlen = if self.flag & BAM_FUNMAP != 0 { 0 } else { self.cigar2rlen() };
        if rlen == 0 {
            rlen = 1;
        }
        self.pos + rlen
    }

    /// bam_read1: Ok(false) at a clean EOF.
    pub fn read(&mut self, r: &mut impl BamRead) -> Result<bool, ReadErr> {
        let mut b4 = [0u8; 4];
        match r.read_full(&mut b4) {
            Ok(0) => return Ok(false),
            Ok(4) => {}
            Ok(_) => return Err(ReadErr::Truncated),
            Err(_) => return Err(ReadErr::Io),
        }
        let block_len = i32::from_le_bytes(b4);
        if block_len < 32 {
            return Err(ReadErr::Invalid);
        }
        let mut x = [0u8; 32];
        match r.read_full(&mut x) {
            Ok(32) => {}
            Ok(_) => return Err(ReadErr::Short),
            Err(_) => return Err(ReadErr::Io),
        }
        self.tid = le32(&x, 0) as i32;
        self.pos = le32(&x, 4) as i32 as i64;
        let x2 = le32(&x, 8);
        self.bin = (x2 >> 16) as u16;
        self.qual = (x2 >> 8) as u8;
        let mut l_qname = (x2 & 0xff) as u16;
        let mut l_extranul: u8 = if l_qname % 4 != 0 { (4 - l_qname % 4) as u8 } else { 0 };
        let x3 = le32(&x, 12);
        self.flag = (x3 >> 16) as u16;
        self.n_cigar = x3 & 0xffff;
        self.l_qseq = le32(&x, 16) as i32;
        self.mtid = le32(&x, 20) as i32;
        self.mpos = le32(&x, 24) as i32 as i64;
        self.isize = le32(&x, 28) as i32 as i64;

        let new_l_data = (block_len as u32).wrapping_sub(32).wrapping_add(l_extranul as u32);
        if new_l_data > i32::MAX as u32 || self.l_qseq < 0 || l_qname < 1 {
            return Err(ReadErr::Invalid);
        }
        let need = ((self.n_cigar as u64) << 2)
            + l_qname as u64
            + l_extranul as u64
            + ((self.l_qseq as u64 + 1) >> 1)
            + self.l_qseq as u64;
        if need > new_l_data as u64 {
            return Err(ReadErr::Invalid);
        }
        let mut l_data = new_l_data as usize;
        self.data.clear();
        self.data.resize(l_data, 0);
        let lq = l_qname as usize;
        match r.read_full(&mut self.data[..lq]) {
            Ok(n) if n == lq => {}
            Ok(_) => return Err(ReadErr::Invalid),
            Err(_) => return Err(ReadErr::Io),
        }
        if self.data[lq - 1] != 0 {
            // fixup_missing_qname_nul
            if l_extranul > 0 {
                self.data[l_qname as usize] = 0;
                l_qname += 1;
                l_extranul -= 1;
            } else {
                l_data += 4;
                self.data.resize(l_data, 0);
                self.data[l_qname as usize] = 0;
                l_qname += 1;
                l_extranul = 3;
            }
        }
        for i in 0..l_extranul as usize {
            self.data[l_qname as usize + i] = 0;
        }
        l_qname += l_extranul as u16;
        self.l_qname = l_qname;
        self.l_extranul = l_extranul;
        if l_data < l_qname as usize {
            return Err(ReadErr::Invalid);
        }
        let rest = l_data - l_qname as usize;
        match r.read_full(&mut self.data[l_qname as usize..]) {
            Ok(n) if n == rest => {}
            Ok(_) => return Err(ReadErr::Invalid),
            Err(_) => return Err(ReadErr::Io),
        }
        let t2c = self.tag2cigar();
        if t2c < 0 {
            return Err(ReadErr::Invalid);
        }
        if self.n_cigar > 0 {
            let (mut rlen, qlen) = self.cigar2rqlens();
            if self.flag & BAM_FUNMAP != 0 || rlen == 0 {
                rlen = 1;
            }
            self.bin = reg2bin(self.pos, self.pos + rlen, 14, 5) as u16;
            if t2c == 0 && self.l_qseq > 0 && self.flag & BAM_FUNMAP == 0 && qlen != self.l_qseq as i64 {
                hts_err!(
                    "[E::bam_read1] CIGAR and query sequence lengths differ for {}",
                    String::from_utf8_lossy(&self.data[..self.qname_len()])
                );
                return Err(ReadErr::Invalid);
            }
        }
        Ok(true)
    }

    fn cigar2rqlens(&self) -> (i64, i64) {
        let (mut r, mut q) = (0i64, 0i64);
        for k in 0..self.n_cigar as usize {
            let c = self.cigar(k);
            let t = cigar_type(c & 0xf);
            let l = (c >> 4) as i64;
            if t & 1 != 0 {
                q += l;
            }
            if t & 2 != 0 {
                r += l;
            }
        }
        (r, q)
    }

    fn cigar2qlen(&self) -> i64 {
        self.cigar2rqlens().1
    }

    /// bam_aux_get: Ok(Some(offset of the type byte)), Ok(None) when absent, Err on corrupt aux.
    #[inline]
    pub fn aux_get(&self, tag: [u8; 2]) -> Result<Option<usize>, ()> {
        aux_get(&self.data, self.aux_off(), tag)
    }

    /// bam_aux_get as samtools sees it: a corrupt aux block reads as "absent".
    pub fn aux_find(&self, tag: [u8; 2]) -> Option<usize> {
        self.aux_get(tag).ok().flatten()
    }

    /// bam_aux_del: `t` is the offset of the tag's type byte (as aux_get returns it).
    pub fn aux_del(&mut self, t: usize) {
        if let Some(end) = skip_aux(&self.data, t, self.data.len()) {
            self.data.drain(t - 2..end);
        }
    }

    /// bam_aux_append: the tag, its type and the value bytes (a Z value with its NUL).
    pub fn aux_append(&mut self, tag: [u8; 2], ty: u8, val: &[u8]) {
        self.data.extend_from_slice(&tag);
        self.data.push(ty);
        self.data.extend_from_slice(val);
    }

    pub fn qname(&self) -> &[u8] {
        &self.data[..self.qname_len()]
    }

    /// bam_aux2Z: a Z/H tag's value (up to its NUL), None for other types; `s` is the type byte's offset.
    pub fn aux_z(&self, s: usize) -> Option<&[u8]> {
        aux_z(&self.data, s)
    }

    /// bam_aux_update_str(b, tag, strlen(val)+1, val): replace a Z tag's value or append the tag.
    pub fn aux_update_str(&mut self, tag: [u8; 2], val: &[u8]) -> Result<(), ()> {
        let mut v = val.to_vec();
        v.push(0);
        match self.aux_get(tag) {
            Ok(Some(s)) => {
                if self.data[s] != b'Z' {
                    hts_err!("[E::bam_aux_update_str] Called bam_aux_update_str for type '{}' instead of 'Z'", self.data[s] as char);
                    return Err(());
                }
                let e = self.data[s + 1..].iter().position(|&c| c == 0).map_or(self.data.len(), |x| s + 2 + x);
                self.data.splice(s + 1..e, v);
                Ok(())
            }
            Ok(None) => {
                self.aux_append(tag, b'Z', &v);
                Ok(())
            }
            Err(()) => Err(()),
        }
    }

    /// bam_aux_update_int: a new tag takes the smallest integer type; an existing integer tag keeps its size when the
    /// value fits (signedness from the value), else grows.
    pub fn aux_update_int(&mut self, tag: [u8; 2], val: i64) -> Result<(), ()> {
        if val < i32::MIN as i64 || val > u32::MAX as i64 {
            return Err(());
        }
        let (mut sz, mut ty) = if val < 0 {
            if val >= i8::MIN as i64 {
                (1usize, b'c')
            } else if val >= i16::MIN as i64 {
                (2, b's')
            } else {
                (4, b'i')
            }
        } else if val <= u8::MAX as i64 {
            (1, b'C')
        } else if val <= u16::MAX as i64 {
            (2, b'S')
        } else {
            (4, b'I')
        };
        let (at, old_sz) = match self.aux_get(tag) {
            Ok(Some(s)) => {
                let osz = match self.data[s] {
                    b'c' | b'C' | b'A' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return Err(()),
                };
                (Some(s), osz)
            }
            Ok(None) => (None, 0),
            Err(()) => return Err(()),
        };
        match at {
            None => {
                self.data.extend_from_slice(&tag);
            }
            Some(s) => {
                if old_sz < sz {
                    self.data.splice(s + 1..s + 1 + old_sz, std::iter::repeat_n(0u8, sz));
                } else {
                    sz = old_sz;
                    ty = if val < 0 { b"\0cs\0i"[old_sz] } else { b"\0CS\0I"[old_sz] };
                }
                self.data[s] = ty;
                let v = (val as u64).to_le_bytes();
                self.data[s + 1..s + 1 + sz].copy_from_slice(&v[..sz]);
                return Ok(());
            }
        }
        self.data.push(ty);
        let v = (val as u64).to_le_bytes();
        self.data.extend_from_slice(&v[..sz]);
        Ok(())
    }

    /// bam_tag2cigar(b, 1, 1) as the SAM parser calls it (bin recalculated).
    pub fn tag2cigar_pub(&mut self) -> i32 {
        let r = self.tag2cigar();
        if r == 1 {
            self.bin = reg2bin(self.pos, self.endpos(), 14, 5) as u16;
        }
        r
    }

    /// bam_tag2cigar(b, 0, 0): 0 untouched, 1 replaced from CG, <0 error.
    fn tag2cigar(&mut self) -> i32 {
        let test_cg = BAM_CSOFT_CLIP | ((self.l_qseq as u32) << 4);
        if self.n_cigar == 0 || test_cg != self.cigar(0) {
            return 0;
        }
        if self.tid < 0 || self.pos < 0 {
            return 0;
        }
        let cg = match self.aux_get(*b"CG") {
            Ok(Some(o)) => o,
            Ok(None) => return 0,
            Err(()) => return -1,
        };
        let d = &self.data;
        if d[cg] != b'B' || !(d[cg + 1] == b'I' || d[cg + 1] == b'i') {
            return 0;
        }
        let cg_len = le32(d, cg + 2);
        if cg_len < self.n_cigar || cg_len >= 1 << 29 {
            return 0;
        }
        let cigar_st = self.l_qname as usize;
        let fake_bytes = self.n_cigar as usize * 4;
        let n_cigar4 = cg_len as usize * 4;
        let cg_st = cg - 2;
        let cg_en = cg_st + 8 + n_cigar4;
        let mut nd = Vec::with_capacity(d.len() + n_cigar4);
        nd.extend_from_slice(&d[..cigar_st]);
        nd.extend_from_slice(&d[cg_st + 8..cg_en]);
        nd.extend_from_slice(&d[cigar_st + fake_bytes..cg_st]);
        if d.len() > cg_en {
            nd.extend_from_slice(&d[cg_en..]);
        }
        self.data = nd;
        self.n_cigar = cg_len;
        if self.l_qseq != 0 && self.n_cigar != 0 && self.cigar2qlen() != self.l_qseq as i64 {
            hts_err!("[E::bam_tag2cigar] CIGAR and query sequence are of different length");
            return -1;
        }
        1
    }

    /// bam_write1 into a byte buffer (a CIGAR over 65535 operations goes to a CG:B,I tag).
    /// write_bam would succeed (none of its errors applies); checked without a message.
    pub fn bam_writable(&self) -> bool {
        let lq = self.l_qname as usize - self.l_extranul as usize;
        lq <= 255
            && self.pos <= i32::MAX as i64
            && self.mpos <= i32::MAX as i64
            && self.isize >= i32::MIN as i64
            && self.isize <= i32::MAX as i64
            && (self.n_cigar <= 0xffff || self.cigar2rlen() < 1 << 28)
    }

    pub fn write_bam(&self, out: &mut Vec<u8>) -> Result<(), ()> {
        let lq = self.l_qname as usize - self.l_extranul as usize;
        if lq > 255 {
            hts_err!("[E::bam_write1] QNAME is longer than 254 characters");
            return Err(());
        }
        if self.pos > i32::MAX as i64 || self.mpos > i32::MAX as i64 || self.isize < i32::MIN as i64 || self.isize > i32::MAX as i64 {
            hts_err!("[E::bam_write1] Positional data is too large for BAM format");
            return Err(());
        }
        let long_cigar = self.n_cigar > 0xffff;
        let mut block_len = (self.data.len() - self.l_extranul as usize + 32) as u32;
        if long_cigar {
            block_len += 16;
        }
        out.extend_from_slice(&block_len.to_le_bytes());
        out.extend_from_slice(&(self.tid as u32).to_le_bytes());
        out.extend_from_slice(&(self.pos as i32 as u32).to_le_bytes());
        out.extend_from_slice(&(((self.bin as u32) << 16) | ((self.qual as u32) << 8) | lq as u32).to_le_bytes());
        let x3 = if long_cigar { ((self.flag as u32) << 16) | 2 } else { ((self.flag as u32) << 16) | (self.n_cigar & 0xffff) };
        out.extend_from_slice(&x3.to_le_bytes());
        out.extend_from_slice(&(self.l_qseq as u32).to_le_bytes());
        out.extend_from_slice(&(self.mtid as u32).to_le_bytes());
        out.extend_from_slice(&(self.mpos as i32 as u32).to_le_bytes());
        out.extend_from_slice(&(self.isize as i32 as u32).to_le_bytes());
        out.extend_from_slice(&self.data[..lq]);
        let cst = self.l_qname as usize;
        if !long_cigar {
            out.extend_from_slice(&self.data[cst..]);
        } else {
            let cigreflen = self.cigar2rlen();
            if cigreflen >= 1 << 28 {
                hts_err!("[E::bam_write1] Record with too many CIGAR ops cannot be written in BAM");
                return Err(());
            }
            let cen = cst + self.n_cigar as usize * 4;
            out.extend_from_slice(&(((self.l_qseq as u32) << 4) | BAM_CSOFT_CLIP).to_le_bytes());
            out.extend_from_slice(&(((cigreflen as u32) << 4) | BAM_CREF_SKIP).to_le_bytes());
            out.extend_from_slice(&self.data[cen..]);
            out.extend_from_slice(b"CGBI");
            out.extend_from_slice(&self.n_cigar.to_le_bytes());
            out.extend_from_slice(&self.data[cst..cen]);
        }
        Ok(())
    }
}

#[inline]
fn aux_type2size(t: u8) -> u32 {
    match t {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' | b'B' => t as u32,
        _ => 0,
    }
}

/// bam_aux_get on a record's data, whose aux block starts at `s`.
pub fn aux_get(d: &[u8], mut s: usize, tag: [u8; 2]) -> Result<Option<usize>, ()> {
    let end = d.len();
    if end as isize - s as isize <= 2 {
        return Ok(None);
    }
    s += 2;
    loop {
        if d[s - 2] == tag[0] && d[s - 1] == tag[1] {
            let e = skip_aux(d, s, end).ok_or(())?;
            let t = d[s];
            if (t == b'Z' || t == b'H') && d[e - 1] != 0 {
                return Err(());
            }
            return Ok(Some(s));
        }
        let next = skip_aux(d, s, end).ok_or(())?;
        if end as isize - next as isize <= 2 {
            return Ok(None);
        }
        s = next + 2;
    }
}

/// bam_aux2Z on a record's data (Record::aux_z).
#[inline]
pub fn aux_z(d: &[u8], s: usize) -> Option<&[u8]> {
    let t = d[s];
    if t != b'Z' && t != b'H' {
        return None;
    }
    let e = d[s + 1..].iter().position(|&c| c == 0).map_or(d.len(), |x| s + 1 + x);
    Some(&d[s + 1..e])
}

/// htslib/samtools skip_aux: `s` points at the type byte; returns the offset after the value.
#[inline]
pub fn skip_aux(d: &[u8], s: usize, end: usize) -> Option<usize> {
    if s >= end {
        return Some(end);
    }
    let size = aux_type2size(d[s]);
    let s = s + 1;
    match size {
        0x5a | 0x48 => match d[s.min(end)..end].iter().position(|&c| c == 0) {
            Some(p) => Some(s + p + 1),
            None => Some(end),
        },
        0x42 => {
            if (end as isize) - (s as isize) < 5 {
                return None;
            }
            let sz = aux_type2size(d[s]);
            let n = le32(d, s + 1);
            let s = s + 5;
            let tot = sz.wrapping_mul(n);
            if sz == 0 || ((end - s) as i64) < tot as i64 {
                return None;
            }
            Some(s + tot as usize)
        }
        0 => None,
        _ => {
            if ((end as isize) - (s as isize)) < size as isize {
                return None;
            }
            Some(s + size as usize)
        }
    }
}

/// hts_reg2bin
pub fn reg2bin(beg: i64, end: i64, min_shift: i32, n_lvls: i32) -> i32 {
    let mut s = min_shift;
    let mut t: i32 = ((1 << ((n_lvls << 1) + n_lvls)) - 1) / 7;
    let end = end - 1;
    let mut l = n_lvls;
    while l > 0 {
        if beg >> s == end >> s {
            return t + (beg >> s) as i32;
        }
        l -= 1;
        s += 3;
        t -= 1 << ((l << 1) + l);
    }
    0
}

/// bam_aux2i: an integer tag's value (0 for other types); `s` is the type byte's offset.
pub fn aux2i(d: &[u8], s: usize) -> i64 {
    let g = |n: usize| &d[s + 1..s + 1 + n];
    match d[s] {
        b'c' => g(1)[0] as i8 as i64,
        b'C' => g(1)[0] as i64,
        b's' => i16::from_le_bytes([g(2)[0], g(2)[1]]) as i64,
        b'S' => u16::from_le_bytes([g(2)[0], g(2)[1]]) as i64,
        b'i' => i32::from_le_bytes([g(4)[0], g(4)[1], g(4)[2], g(4)[3]]) as i64,
        b'I' => u32::from_le_bytes([g(4)[0], g(4)[1], g(4)[2], g(4)[3]]) as i64,
        _ => 0,
    }
}
