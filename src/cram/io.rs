//! cram_io.c: ITF-8/LTF-8 (`itf8_decode_crc`, `ltf8_decode_crc`, `safe_itf8_get`, `safe_ltf8_get`),
//! `cram_read_block`, `cram_uncompress_block`, `cram_read_container`, `cram_read_file_def` and the input stream
//! with its byte position (htell/hseek).

use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};

use crate::hts::Src;

pub const RAW: u8 = 0;
pub const GZIP: u8 = 1;
pub const BZIP2: u8 = 2;
pub const LZMA: u8 = 3;
pub const RANS: u8 = 4;
pub const RANSPR: u8 = 5;
pub const ARITH: u8 = 6;
pub const FQZ: u8 = 7;
pub const TOK3: u8 = 8;

pub const COMPRESSION_HEADER: u8 = 1;
pub const MAPPED_SLICE: u8 = 2;
pub const UNMAPPED_SLICE: u8 = 3;
pub const EXTERNAL: u8 = 4;
pub const CORE: u8 = 5;

/// The file, read through a buffer, with htell's position.
pub struct Input {
    r: BufReader<Src>,
    pub pos: u64,
}

impl Input {
    pub fn new(src: Src) -> Self {
        Input { r: BufReader::with_capacity(1 << 16, src), pos: 0 }
    }

    #[inline]
    pub fn getc(&mut self) -> Option<u8> {
        let b = self.r.fill_buf().ok()?;
        let c = *b.first()?;
        self.r.consume(1);
        self.pos += 1;
        Some(c)
    }

    /// hread of exactly buf.len() bytes.
    pub fn read_exact(&mut self, buf: &mut [u8]) -> bool {
        let mut n = 0;
        while n < buf.len() {
            match self.r.read(&mut buf[n..]) {
                Ok(0) => break,
                Ok(k) => n += k,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(_) => break,
            }
        }
        self.pos += n as u64;
        n == buf.len()
    }

    /// hseek(SEEK_SET)
    pub fn seek(&mut self, off: u64) -> bool {
        match self.r.seek(SeekFrom::Start(off)) {
            Ok(p) => {
                self.pos = p;
                true
            }
            Err(_) => false,
        }
    }

    /// hseek(SEEK_CUR)
    pub fn skip(&mut self, n: i64) -> bool {
        match self.r.seek_relative(n) {
            Ok(()) => {
                self.pos = (self.pos as i64 + n) as u64;
                true
            }
            Err(_) => false,
        }
    }

    /// The last `n` bytes of the file, the position kept (cram_check_EOF): Err(2) when it cannot seek, Err(-1) on failure.
    pub fn tail(&mut self, n: usize) -> Result<Vec<u8>, i32> {
        self.r.get_ref().tail(n)
    }
}

const ITF8_BYTES: [usize; 16] = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3, 4];
const ITF8_MASK: [u32; 16] = [0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x7f, 0x3f, 0x3f, 0x3f, 0x3f, 0x1f, 0x1f, 0x0f, 0x0f];

/// itf8_decode_crc: the value, its bytes appended to `raw` (for the CRC).
pub fn itf8_stream(inp: &mut Input, raw: &mut Vec<u8>) -> Option<i32> {
    let c0 = inp.getc()?;
    raw.push(c0);
    let n = ITF8_BYTES[(c0 >> 4) as usize];
    let mut c = [0u8; 4];
    if n > 0 && !inp.read_exact(&mut c[..n]) {
        return None;
    }
    raw.extend_from_slice(&c[..n]);
    let mut v = (c0 as u32) & ITF8_MASK[(c0 >> 4) as usize];
    match n {
        0 => {}
        1 => v = (v << 8) | c[0] as u32,
        2 => v = (v << 16) | (c[0] as u32) << 8 | c[1] as u32,
        3 => v = (v << 24) | (c[0] as u32) << 16 | (c[1] as u32) << 8 | c[2] as u32,
        _ => v = (v << 28) | (c[0] as u32) << 20 | (c[1] as u32) << 12 | (c[2] as u32) << 4 | (c[3] & 0x0f) as u32,
    }
    Some(v as i32)
}

/// ltf8_decode_crc
pub fn ltf8_stream(inp: &mut Input, raw: &mut Vec<u8>) -> Option<i64> {
    let c0 = inp.getc()?;
    raw.push(c0);
    let (n, bits): (usize, u32) = match c0 {
        0..=0x7f => (0, 7),
        0x80..=0xbf => (1, 6 + 8),
        0xc0..=0xdf => (2, 5 + 16),
        0xe0..=0xef => (3, 4 + 24),
        0xf0..=0xf7 => (4, 3 + 32),
        0xf8..=0xfb => (5, 2 + 40),
        0xfc..=0xfd => (6, 1 + 48),
        0xfe => (7, 56),
        0xff => (8, 64),
    };
    let mut c = [0u8; 8];
    if n > 0 && !inp.read_exact(&mut c[..n]) {
        return None;
    }
    raw.extend_from_slice(&c[..n]);
    if n == 0 {
        return Some(c0 as i64);
    }
    let mut v: u64 = if n >= 7 { 0 } else { c0 as u64 };
    for &b in &c[..n] {
        v = (v << 8) | b as u64;
    }
    if bits < 64 {
        v &= (1u64 << bits) - 1;
    }
    Some(v as i64)
}

const LTF8_BYTES: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = if i < 0x80 {
            0
        } else if i < 0xc0 {
            1
        } else if i < 0xe0 {
            2
        } else if i < 0xf0 {
            3
        } else if i < 0xf8 {
            4
        } else if i < 0xfc {
            5
        } else if i < 0xfe {
            6
        } else if i < 0xff {
            7
        } else {
            8
        };
        i += 1;
    }
    t
};

/// safe_itf8_get on a buffer: (value, ok). The cursor moves only when the value fits.
#[inline]
pub fn itf8_get(b: &[u8], p: &mut usize) -> Option<i32> {
    let rest = b.len().saturating_sub(*p);
    if rest == 0 {
        return None;
    }
    let u = &b[*p..];
    let need = ITF8_BYTES[(u[0] >> 4) as usize] + 1;
    if rest < need {
        return None;
    }
    let v = if u[0] < 0x80 {
        u[0] as u32
    } else if u[0] < 0xc0 {
        ((u[0] as u32) << 8 | u[1] as u32) & 0x3fff
    } else if u[0] < 0xe0 {
        ((u[0] as u32) << 16 | (u[1] as u32) << 8 | u[2] as u32) & 0x1f_ffff
    } else if u[0] < 0xf0 {
        ((u[0] as u32) << 24 | (u[1] as u32) << 16 | (u[2] as u32) << 8 | u[3] as u32) & 0x0fff_ffff
    } else {
        ((u[0] as u32) & 0x0f) << 28 | (u[1] as u32) << 20 | (u[2] as u32) << 12 | (u[3] as u32) << 4 | (u[4] as u32) & 0x0f
    };
    *p += need;
    Some(v as i32)
}

/// safe_ltf8_get on a buffer.
pub fn ltf8_get(b: &[u8], p: &mut usize) -> Option<i64> {
    let rest = b.len().saturating_sub(*p);
    if rest == 0 {
        return None;
    }
    let u = &b[*p..];
    let n = LTF8_BYTES[u[0] as usize] as usize;
    if rest < n + 1 {
        return None;
    }
    let v: u64 = match n {
        0 => u[0] as u64,
        7 | 8 => u[1..=n].iter().fold(0u64, |a, &c| (a << 8) | c as u64),
        _ => {
            let x = u[..=n].iter().fold(0u64, |a, &c| (a << 8) | c as u64);
            x & ((1u64 << (7 - n + 8 * n)) - 1)
        }
    };
    *p += n + 1;
    Some(v as i64)
}

/// cram_block
pub struct Block {
    pub method: u8,
    pub orig_method: u8,
    pub content_type: u8,
    pub content_id: i32,
    pub comp_size: i32,
    pub uncomp_size: i32,
    crc32: u32,
    /// The header bytes the CRC starts with (CRAM 3), or None when there is no CRC or it was checked.
    crc_head: Option<Vec<u8>>,
    pub data: Vec<u8>,
    /// read cursor of external decoders (b->idx)
    pub idx: usize,
    /// bit cursor of CORE decoders (b->byte, b->bit)
    pub byte: usize,
    pub bit: i32,
}

impl Block {
    /// cram_new_block holding `data` (RAW, BLOCK_UPLEN's sizes).
    pub fn raw(content_type: u8, content_id: i32, data: Vec<u8>) -> Block {
        let n = data.len() as i32;
        Block {
            method: RAW,
            orig_method: RAW,
            content_type,
            content_id,
            comp_size: n,
            uncomp_size: n,
            crc32: 0,
            crc_head: None,
            data,
            idx: 0,
            byte: 0,
            bit: 7,
        }
    }

    /// cram_read_block
    pub fn read(inp: &mut Input, major: u8) -> Option<Block> {
        let mut raw = Vec::with_capacity(20);
        let method = inp.getc()?;
        if method > TOK3 {
            hts_err!("[E::cram_read_block] Unknown block compression method {method}");
            return None;
        }
        raw.push(method);
        let content_type = inp.getc()?;
        raw.push(content_type);
        let content_id = itf8_stream(inp, &mut raw)?;
        let comp_size = itf8_stream(inp, &mut raw)?;
        let uncomp_size = itf8_stream(inp, &mut raw)?;
        let n = if method == RAW {
            if uncomp_size < 0 || comp_size != uncomp_size {
                return None;
            }
            uncomp_size
        } else {
            if comp_size < 0 || uncomp_size < 0 {
                return None;
            }
            comp_size
        } as usize;
        let mut data = vec![0u8; n];
        if !inp.read_exact(&mut data) {
            return None;
        }
        let mut crc32 = 0;
        let mut crc_head = None;
        if major >= 3 {
            let mut c = [0u8; 4];
            if !inp.read_exact(&mut c) {
                return None;
            }
            crc32 = u32::from_le_bytes(c);
            crc_head = Some(raw);
        }
        Some(Block {
            method,
            orig_method: method,
            content_type,
            content_id,
            comp_size,
            uncomp_size,
            crc32,
            crc_head,
            data,
            idx: 0,
            byte: 0,
            bit: 7,
        })
    }

    /// cram_uncompress_block
    pub fn uncompress(&mut self) -> Result<(), ()> {
        if let Some(h) = self.crc_head.take() {
            let mut c = libdeflater::Crc::new();
            c.update(&h);
            c.update(&self.data);
            if c.sum() != self.crc32 {
                hts_err!("[E::cram_uncompress_block] Block CRC32 failure");
                return Err(());
            }
        }
        if self.uncomp_size == 0 {
            self.method = RAW;
            return Ok(());
        }
        let us = self.uncomp_size as usize;
        let out = match self.method {
            RAW => return Ok(()),
            GZIP => {
                if self.uncomp_size / 2048 > self.comp_size {
                    hts_err!("[E::cram_uncompress_block] GZIP cram block has impossibly large compression ratio");
                    return Err(());
                }
                let mut out = vec![0u8; us];
                let mut d = libdeflater::Decompressor::new();
                // zlib_mem_inflate (the libdeflate build): libdeflate_gzip_decompress's result code in the message;
                // a stream that inflates to another size than the block says fails in cram_uncompress_block, silently.
                match d.gzip_decompress(&self.data, &mut out) {
                    Ok(n) if n == us => out,
                    Ok(_) => return Err(()),
                    Err(e) => {
                        let code = match e {
                            libdeflater::DecompressionError::BadData => 1,
                            libdeflater::DecompressionError::InsufficientSpace => 3,
                        };
                        hts_err!("[E::zlib_mem_inflate] Inflate operation failed: {code}");
                        return Err(());
                    }
                }
            }
            BZIP2 => {
                let o = super::bz2::decompress(&self.data, us).ok_or(())?;
                self.uncomp_size = o.len() as i32;
                o
            }
            LZMA => {
                hts_err!("[E::cram_uncompress_block] Lzma compression is not compiled into this version. Please rebuild and try again");
                return Err(());
            }
            RANS => {
                let o = super::rans::rans4x8_decode(&self.data).ok_or(())?;
                if o.len() != us {
                    return Err(());
                }
                o
            }
            FQZ => {
                let o = super::fqzcomp::fqz_decode(&self.data).ok_or(())?;
                self.uncomp_size = o.len() as i32;
                o
            }
            RANSPR => {
                let o = super::rans::nx16_decode(&self.data, None).ok_or(())?;
                if o.len() != us {
                    return Err(());
                }
                self.orig_method = RANSPR;
                o
            }
            ARITH => {
                let o = super::arith::arith_decode(&self.data, None).ok_or(())?;
                if o.len() != us {
                    return Err(());
                }
                self.orig_method = ARITH;
                o
            }
            TOK3 => {
                let o = super::tok3::tok3_decode(&self.data).ok_or(())?;
                self.orig_method = TOK3;
                self.uncomp_size = o.len() as i32;
                o
            }
            _ => return Err(()),
        };
        self.data = out;
        self.method = RAW;
        Ok(())
    }
}

/// cram_container (the header part)
pub struct Container {
    pub length: i32,
    pub ref_seq_id: i32,
    pub ref_seq_start: i64,
    pub ref_seq_span: i64,
    pub record_counter: i64,
    pub num_bases: i64,
    pub num_records: i32,
    pub num_blocks: i32,
    pub landmarks: Vec<i32>,
    /// size of the container header (c->offset)
    pub offset: usize,
}

/// What cram_read_container left in fd->eof on failure (1: a clean end, 2: no EOF container before the end).
pub enum ReadCont {
    Ok(Container),
    Eof,
    Err,
}

/// cram_read_container. `empty_container` is fd->empty_container (the last container read was the EOF one).
pub fn read_container(inp: &mut Input, major: u8, minor: u8, empty_container: &mut bool, eof: &mut i32) -> ReadCont {
    *eof = 0;
    let mut raw = Vec::with_capacity(64);
    let length;
    if major == 1 {
        match itf8_stream(inp, &mut raw) {
            Some(v) => length = v,
            None => {
                *eof = if *empty_container { 1 } else { 2 };
                return ReadCont::Eof;
            }
        }
    } else {
        let mut b = [0u8; 4];
        if !inp.read_exact(&mut b) {
            *eof = if major == 2 && minor == 0 {
                1
            } else if *empty_container {
                1
            } else {
                2
            };
            return ReadCont::Eof;
        }
        raw.extend_from_slice(&b);
        length = i32::from_le_bytes(b);
    }
    macro_rules! get32 {
        () => {
            match itf8_stream(inp, &mut raw) {
                Some(v) => v,
                None => return ReadCont::Err,
            }
        };
    }
    let ref_seq_id = get32!();
    let ref_seq_start = get32!() as i64;
    let ref_seq_span = get32!() as i64;
    let num_records = get32!();
    let mut record_counter = 0i64;
    let mut num_bases = 0i64;
    if major != 1 {
        if major >= 3 {
            match ltf8_stream(inp, &mut raw) {
                Some(v) => record_counter = v,
                None => return ReadCont::Err,
            }
        } else {
            record_counter = get32!() as i64;
        }
        match ltf8_stream(inp, &mut raw) {
            Some(v) => num_bases = v,
            None => return ReadCont::Err,
        }
    }
    let num_blocks = get32!();
    let num_landmarks = get32!();
    if !(0..=1_000_000).contains(&num_landmarks) {
        return ReadCont::Err;
    }
    let mut landmarks = Vec::with_capacity(num_landmarks as usize);
    for _ in 0..num_landmarks {
        landmarks.push(get32!());
    }
    let mut offset = raw.len();
    if major >= 3 {
        let mut c = [0u8; 4];
        if !inp.read_exact(&mut c) {
            return ReadCont::Err;
        }
        offset += 4;
        if libdeflater::crc32(&raw) != u32::from_le_bytes(c) {
            hts_err!("[E::cram_read_container] Container header CRC32 failure");
            return ReadCont::Err;
        }
    }
    *empty_container = num_records == 0 && ref_seq_id == -1 && ref_seq_start == 0x454f46;
    ReadCont::Ok(Container {
        length,
        ref_seq_id,
        ref_seq_start,
        ref_seq_span,
        record_counter,
        num_bases,
        num_records,
        num_blocks,
        landmarks,
        offset,
    })
}

/// ITF-8 size of a value (itf8_size)
pub fn itf8_size(v: i64) -> usize {
    if v & !0x7f == 0 {
        1
    } else if v & !0x3fff == 0 {
        2
    } else if v & !0x1f_ffff == 0 {
        3
    } else if v & !0xfff_ffff == 0 {
        4
    } else {
        5
    }
}

/// cram_read_SAM_hdr for CRAM 2.0 onwards (and 1.x's plain length + text): the header text.
pub fn read_sam_header(inp: &mut Input, major: u8, minor: u8, first_container: &mut u64) -> Option<Vec<u8>> {
    if major == 1 {
        let mut b = [0u8; 4];
        if !inp.read_exact(&mut b) {
            return None;
        }
        let len = i32::from_le_bytes(b);
        if len < 0 {
            return None;
        }
        let mut t = vec![0u8; len as usize];
        if !inp.read_exact(&mut t) {
            return None;
        }
        *first_container += 4 + len as u64;
        return Some(t);
    }
    let mut ec = false;
    let mut eof = 0;
    let c = match read_container(inp, major, minor, &mut ec, &mut eof) {
        ReadCont::Ok(c) => c,
        _ => return None,
    };
    *first_container += c.length as u64 + c.offset as u64;
    if c.num_blocks < 1 {
        return None;
    }
    let mut b = Block::read(inp, major)?;
    b.uncompress().ok()?;
    let blen = |b: &Block| -> i64 {
        b.comp_size as i64 + 2 + if major >= 3 { 4 } else { 0 } + itf8_size(b.content_id as i64) as i64 + itf8_size(b.uncomp_size as i64) as i64 + itf8_size(b.comp_size as i64) as i64
    };
    let mut len = blen(&b);
    if b.uncomp_size < 4 || b.data.len() < 4 {
        return None;
    }
    let header_len = i32::from_le_bytes([b.data[0], b.data[1], b.data[2], b.data[3]]);
    if header_len < 0 || b.uncomp_size - 4 < header_len {
        return None;
    }
    let text = b.data[4..4 + header_len as usize].to_vec();
    for _ in 1..c.num_blocks {
        let b = Block::read(inp, major)?;
        len += blen(&b);
    }
    if c.length > 0 && len > 0 && c.length as i64 > len {
        // padding
        let pad = (c.length as i64 - len) as usize;
        let mut v = vec![0u8; pad];
        if !inp.read_exact(&mut v) {
            return None;
        }
    }
    Some(text)
}
