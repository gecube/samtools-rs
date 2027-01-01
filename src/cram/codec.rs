//! cram_codecs.c, the decoders of the CRAM 2.1/3.x data-series encodings: EXTERNAL, HUFFMAN, BETA, SUBEXP, GAMMA,
//! BYTE_ARRAY_LEN and BYTE_ARRAY_STOP (`cram_*_decode_init` and the decode functions chosen by the data series'
//! type), `cram_codec_to_id`, and the CORE block's bit reader (`get_bits_MSB`, `get_one_bits_MSB`, ...).

use super::io::{Block, RAW, TOK3, itf8_get, ltf8_get};

pub const E_EXTERNAL: i32 = 1;
pub const E_HUFFMAN: i32 = 3;
pub const E_BYTE_ARRAY_LEN: i32 = 4;
pub const E_BYTE_ARRAY_STOP: i32 = 5;
pub const E_BETA: i32 = 6;
pub const E_SUBEXP: i32 = 7;
pub const E_GAMMA: i32 = 9;

/// cram_external_type: how a data series' values are typed.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Ty {
    Int,
    Long,
    Byte,
    ByteArray,
    ByteArrayBlock,
}

#[derive(Clone, Copy)]
pub struct HCode {
    symbol: i64,
    len: i32,
    code: i32,
    p: i32,
}

impl HCode {
    pub fn symbol(&self) -> i64 {
        self.symbol
    }
}

pub enum Codec {
    External { id: i32, ty: Ty },
    Huffman { codes: Vec<HCode> },
    Beta { offset: i32, nbits: i32 },
    Subexp { offset: i32, k: i32 },
    Gamma { offset: i32 },
    ByteArrayLen { len: Box<Codec>, val: Box<Codec> },
    ByteArrayStop { stop: u8, id: i32 },
}

/// The blocks of a slice, for the decoders: [0] is the CORE block, external ones looked up by content id
/// (cram_get_block_by_id).
pub struct Blocks {
    pub b: Vec<Block>,
    by_id: Vec<Option<usize>>,
    /// How the values of each data series and of each tag are read, as `resolve` found it.
    series: Vec<Quick>,
    tags: Vec<Quick>,
}

/// The usual codecs, worked out once per slice: a data series or a tag in an EXTERNAL block of its own, or one value
/// for all records. A value that is not read whole this way is left to the codec, which has the C's answer to it.
/// (The idea is from OpaqWorks/opaqs-rusty-samtools, cram/quick.rs.)
#[derive(Clone, Copy, Debug, PartialEq)]
enum Quick {
    General,
    /// ITF8 numbers, or bytes, of this block
    Ext(u32),
    /// A HUFFMAN code of one symbol, which takes no bits
    Const(i32),
    /// BYTE_ARRAY_LEN of a constant and an EXTERNAL: this many bytes of this block
    Fixed(u32, u32),
    /// BYTE_ARRAY_STOP: up to this byte in this block
    Text(u32, u8),
}

impl Blocks {
    pub fn new(b: Vec<Block>) -> Blocks {
        let mut by_id = vec![None; 512];
        for (i, blk) in b.iter().enumerate() {
            if blk.content_type != super::io::EXTERNAL {
                continue;
            }
            let mut v = blk.content_id as u32;
            if v >= 256 {
                v = 256 + v % 251;
            }
            by_id[v as usize] = Some(i);
        }
        Blocks { b, by_id, series: Vec::new(), tags: Vec::new() }
    }

    /// Before the records of a slice are read and after its blocks are uncompressed: `series` by data series, `tags` in
    /// the order `tag_block` numbers them.
    pub fn resolve<'c>(&mut self, series: &[Option<Codec>], tags: impl Iterator<Item = &'c Codec>) {
        self.series = series.iter().map(|c| c.as_ref().map_or(Quick::General, |c| self.quick(c))).collect();
        self.tags = tags.map(|c| self.quick(c)).collect();
    }

    fn quick(&self, c: &Codec) -> Quick {
        // the block's bytes are there, all of them
        let whole = |id: i32| {
            let i = self.by_id(id)?;
            let b = &self.b[i];
            (b.method == RAW && b.uncomp_size as usize == b.data.len()).then_some(i as u32)
        };
        let one = |c: &Codec| match c {
            Codec::Huffman { codes } if codes.first().is_some_and(|h| h.len == 0) => Some(codes[0].symbol as i32),
            _ => None,
        };
        let q = match c {
            Codec::External { id, ty } if *ty != Ty::Long => whole(*id).map(Quick::Ext),
            Codec::Huffman { .. } => one(c).map(Quick::Const),
            Codec::ByteArrayLen { len, val } => match (one(len), &**val) {
                (Some(n), Codec::External { id, ty: Ty::ByteArrayBlock }) if n >= 0 => whole(*id).map(|i| Quick::Fixed(i, n as u32)),
                _ => None,
            },
            Codec::ByteArrayStop { stop, id } => {
                // the name tokeniser's decoder ends names with NUL whatever stop byte was asked for
                whole(*id).map(|i| Quick::Text(i, if self.b[i as usize].orig_method == TOK3 { 0 } else { *stop }))
            }
            _ => None,
        };
        q.unwrap_or(Quick::General)
    }

    /// The next number of data series `ds`, whose codec is `c`.
    #[inline(always)]
    pub fn int(&mut self, ds: usize, c: &Codec) -> Result<i32, ()> {
        match self.series[ds] {
            Quick::Ext(i) => {
                let b = &mut self.b[i as usize];
                match b.data.get(b.idx) {
                    Some(&v) if v < 0x80 => {
                        b.idx += 1;
                        Ok(v as i32)
                    }
                    Some(&v) if v < 0xc0 && b.idx + 1 < b.data.len() => {
                        let w = b.data[b.idx + 1];
                        b.idx += 2;
                        Ok((v as i32 & 0x3f) << 8 | w as i32)
                    }
                    _ => itf8_get(&b.data, &mut b.idx).ok_or(()),
                }
            }
            Quick::Const(v) => Ok(v),
            _ => c.dec_int(self),
        }
    }

    /// The next byte of data series `ds`, whose codec is `c`.
    #[inline(always)]
    pub fn byte(&mut self, ds: usize, c: &Codec) -> Result<u8, ()> {
        if let Quick::Ext(i) = self.series[ds] {
            let b = &mut self.b[i as usize];
            if let Some(&v) = b.data.get(b.idx) {
                b.idx += 1;
                return Ok(v);
            }
        }
        let mut v = [0u8; 1];
        c.dec_chars(self, Some(&mut v), 1)?;
        Ok(v[0])
    }

    /// The next value of tag `t`, whose codec is `c`, to the end of `out`; `n` the size asked for. Returns its size.
    #[inline]
    pub fn tag_block(&mut self, t: usize, c: &Codec, out: &mut Vec<u8>, n: i32) -> Result<i32, ()> {
        match self.tags[t] {
            Quick::Fixed(i, l) => {
                let b = &mut self.b[i as usize];
                if let Some(v) = b.data.get(b.idx..b.idx + l as usize) {
                    match *v {
                        [v] => out.push(v),
                        _ => out.extend_from_slice(v),
                    }
                    b.idx += l as usize;
                    return Ok(l as i32);
                }
            }
            Quick::Text(i, stop) => {
                let b = &mut self.b[i as usize];
                if b.idx < b.data.len() {
                    let v = &b.data[b.idx..];
                    let l = super::find_byte(v, stop).unwrap_or(v.len());
                    out.extend_from_slice(&v[..l]);
                    b.idx += l + 1;
                    return Ok(l as i32);
                }
            }
            _ => {}
        }
        c.dec_block(self, out, n)
    }

    /// cram_get_block_by_id
    pub fn by_id(&self, id: i32) -> Option<usize> {
        let v = id as u32;
        if v < 256 {
            return self.by_id[v as usize];
        }
        let h = (256 + v % 251) as usize;
        if let Some(i) = self.by_id[h]
            && self.b[i].content_id == id
        {
            return Some(i);
        }
        self.b.iter().position(|blk| blk.content_type == super::io::EXTERNAL && blk.content_id == id)
    }
}

// ------------------------------------------------------------------------------------------------ bit reader

/// cram_not_enough_bits
#[inline]
fn not_enough_bits(b: &Block, nbits: u64) -> bool {
    let us = b.uncomp_size.max(0) as usize;
    (b.byte >= us && nbits > 0) || ((us - b.byte.min(us)) <= (i32::MAX / 8 + 1) as usize && ((us - b.byte.min(us)) as i64 * 8 + b.bit as i64 - 7) < nbits as i64)
}

/// GET_BIT_MSB
#[inline]
fn get_bit(b: &mut Block) -> u32 {
    let v = ((b.data[b.byte] >> b.bit) & 1) as u32;
    b.bit -= 1;
    if b.bit < 0 {
        b.byte += 1;
        b.bit = 7;
    }
    v
}

/// get_bits_MSB
#[inline]
fn get_bits(b: &mut Block, nbits: i32) -> u64 {
    if nbits <= b.bit + 1 {
        let v = ((b.data[b.byte] as u32 >> (b.bit - (nbits - 1))) & ((1u32 << nbits) - 1)) as u64;
        b.bit -= nbits;
        if b.bit == -1 {
            b.bit = 7;
            b.byte += 1;
        }
        return v;
    }
    let mut v = 0u64;
    for _ in 0..nbits {
        v = (v << 1) | get_bit(b) as u64;
    }
    v
}

/// get_one_bits_MSB: the number of 1 bits before a 0.
fn get_one_bits(b: &mut Block) -> i32 {
    let us = b.uncomp_size as usize;
    if b.byte >= us {
        return -1;
    }
    let mut n = 0;
    loop {
        let x = b.data[b.byte] >> b.bit;
        b.bit -= 1;
        if b.bit == -1 {
            b.bit = 7;
            b.byte += 1;
            if b.byte == us && x & 1 != 0 {
                return -1;
            }
        }
        n += 1;
        if x & 1 == 0 {
            break;
        }
    }
    n - 1
}

/// get_zero_bits_MSB
fn get_zero_bits(b: &mut Block) -> i32 {
    let us = b.uncomp_size as usize;
    if b.byte >= us {
        return -1;
    }
    let mut n = 0;
    loop {
        let x = b.data[b.byte] >> b.bit;
        b.bit -= 1;
        if b.bit == -1 {
            b.bit = 7;
            b.byte += 1;
            if b.byte == us && x & 1 == 0 {
                return -1;
            }
        }
        n += 1;
        if x & 1 != 0 {
            break;
        }
    }
    n - 1
}

// ------------------------------------------------------------------------------------------------ init

/// cram_decoder_init
pub fn decoder_init(encoding: i32, data: &[u8], ty: Ty, major: u8) -> Option<Codec> {
    match encoding {
        E_EXTERNAL => {
            if data.is_empty() {
                hts_err!("[E::cram_external_decode_init] Malformed external header stream");
                return None;
            }
            let mut p = 0;
            let id = itf8_get(data, &mut p).unwrap_or(0);
            if p != data.len() {
                hts_err!("[E::cram_external_decode_init] Malformed external header stream");
                return None;
            }
            Some(Codec::External { id, ty })
        }
        E_HUFFMAN => huffman_init(data, ty),
        E_BYTE_ARRAY_LEN => {
            let mut p = 0;
            let enc1 = itf8_get(data, &mut p).unwrap_or(0);
            let sz1 = itf8_get(data, &mut p).unwrap_or(0);
            if sz1 < 0 || data.len() - p < sz1 as usize {
                hts_err!("[E::cram_byte_array_len_decode_init] Malformed byte_array_len header stream");
                return None;
            }
            let len = decoder_init(enc1, &data[p..p + sz1 as usize], Ty::Int, major)?;
            p += sz1 as usize;
            let enc2 = itf8_get(data, &mut p).unwrap_or(0);
            let sz2 = itf8_get(data, &mut p).unwrap_or(0);
            if sz2 < 0 || data.len() - p < sz2 as usize {
                hts_err!("[E::cram_byte_array_len_decode_init] Malformed byte_array_len header stream");
                return None;
            }
            let val = decoder_init(enc2, &data[p..p + sz2 as usize], ty, major)?;
            p += sz2 as usize;
            if p != data.len() {
                hts_err!("[E::cram_byte_array_len_decode_init] Malformed byte_array_len header stream");
                return None;
            }
            Some(Codec::ByteArrayLen { len: Box::new(len), val: Box::new(val) })
        }
        E_BYTE_ARRAY_STOP => {
            if data.len() < if major == 1 { 5 } else { 2 } {
                hts_err!("[E::cram_byte_array_stop_decode_init] Malformed byte_array_stop header stream");
                return None;
            }
            if ty != Ty::ByteArrayBlock && ty != Ty::ByteArray {
                hts_err!("[E::cram_byte_array_stop_decode_init] The byte_array_stop codec only supports BYTE_ARRAYs");
                return None;
            }
            let stop = data[0];
            let mut p = 1;
            let id = if major == 1 {
                let v = u32::from_le_bytes([data[1], data[2], data[3], data[4]]) as i32;
                p += 4;
                v
            } else {
                match itf8_get(data, &mut p) {
                    Some(v) => v,
                    None => {
                        hts_err!("[E::cram_byte_array_stop_decode_init] Malformed byte_array_stop header stream");
                        return None;
                    }
                }
            };
            if p != data.len() {
                hts_err!("[E::cram_byte_array_stop_decode_init] Malformed byte_array_stop header stream");
                return None;
            }
            Some(Codec::ByteArrayStop { stop, id })
        }
        E_BETA => {
            if !matches!(ty, Ty::Int | Ty::Long | Ty::Byte | Ty::ByteArray) {
                hts_err!("[E::cram_beta_decode_init] BYTE_ARRAYs not supported by this codec");
                return None;
            }
            let mut p = 0;
            let offset = itf8_get(data, &mut p).unwrap_or(0);
            let mut nbits = -1;
            if p < data.len() {
                nbits = itf8_get(data, &mut p).unwrap_or(0);
            }
            if p != data.len() || nbits < 0 || nbits > 32 {
                hts_err!("[E::cram_beta_decode_init] Malformed beta header stream");
                return None;
            }
            Some(Codec::Beta { offset, nbits })
        }
        E_SUBEXP => {
            if ty != Ty::Int {
                hts_err!("[E::cram_subexp_decode_init] This codec only supports INT encodings");
                return None;
            }
            let mut p = 0;
            let offset = itf8_get(data, &mut p).unwrap_or(0);
            let k = itf8_get(data, &mut p).unwrap_or(0);
            if p != data.len() || !(0..=31).contains(&k) {
                hts_err!("[E::cram_subexp_decode_init] Malformed subexp header stream");
                return None;
            }
            Some(Codec::Subexp { offset, k })
        }
        E_GAMMA => {
            if ty != Ty::Int {
                hts_err!("[E::cram_gamma_decode_init] This codec only supports INT encodings");
                return None;
            }
            if data.is_empty() {
                hts_err!("[E::cram_gamma_decode_init] Malformed gamma header stream");
                return None;
            }
            let mut p = 0;
            let offset = itf8_get(data, &mut p).unwrap_or(0);
            if p != data.len() {
                hts_err!("[E::cram_gamma_decode_init] Malformed gamma header stream");
                return None;
            }
            Some(Codec::Gamma { offset })
        }
        _ => {
            let name = match encoding {
                0 => "NULL",
                2 => "GOLOMB",
                8 => "GOLOMB_RICE",
                _ => "?",
            };
            hts_err!("[E::cram_decoder_init] Unimplemented codec of type {name}");
            None
        }
    }
}

/// cram_huffman_decode_init: canonical codes from (symbol, length) pairs.
fn huffman_init(data: &[u8], ty: Ty) -> Option<Codec> {
    let malformed = || {
        hts_err!("[E::cram_huffman_decode_init] Malformed huffman header stream");
        None
    };
    if ty == Ty::ByteArrayBlock {
        hts_err!("[E::cram_huffman_decode_init] BYTE_ARRAYs not supported by this codec");
        return None;
    }
    let mut p = 0;
    let errc = std::cell::Cell::new(false);
    let get = |p: &mut usize, long: bool| -> i64 {
        let r = if long { ltf8_get(data, p) } else { itf8_get(data, p).map(|v| v as i64) };
        r.unwrap_or_else(|| {
            errc.set(true);
            0
        })
    };
    let ncodes = get(&mut p, false);
    if ncodes < 0 {
        hts_err!("[E::cram_huffman_decode_init] Invalid number of symbols in huffman stream");
        return None;
    }
    if ncodes >= 1_000_000 {
        return None;
    }
    let ncodes = ncodes as usize;
    let mut codes = vec![HCode { symbol: 0, len: 0, code: 0, p: 0 }; ncodes];
    match ty {
        Ty::Long => {
            for c in codes.iter_mut() {
                c.symbol = get(&mut p, true);
            }
        }
        Ty::Int | Ty::Byte => {
            for c in codes.iter_mut() {
                c.symbol = get(&mut p, false) as i32 as i64;
            }
        }
        _ => return malformed(),
    }
    let n2 = get(&mut p, false);
    if errc.get() || n2 != ncodes as i64 {
        return malformed();
    }
    if ncodes == 0 {
        return Some(Codec::Huffman { codes });
    }
    let mut max_len = 0;
    for c in codes.iter_mut() {
        c.len = get(&mut p, false) as i32;
        if errc.get() {
            break;
        }
        if c.len < 0 {
            hts_err!("[E::cram_huffman_decode_init] Huffman code length ({}) is negative", c.len);
            return malformed();
        }
        max_len = max_len.max(c.len);
    }
    if errc.get() || p != data.len() || max_len as usize >= ncodes {
        return malformed();
    }
    if max_len > 31 {
        hts_err!("[E::cram_huffman_decode_init] Huffman code length ({max_len}) is greater than maximum supported (31)");
        return malformed();
    }
    codes.sort_by(|a, b| a.len.cmp(&b.len).then(a.symbol.cmp(&b.symbol)));
    let mut val: i32 = -1;
    let mut last_len = 0;
    let mut max_val: u32 = 0;
    for c in codes.iter_mut() {
        val += 1;
        if val as u32 > max_val {
            return malformed();
        }
        if c.len > last_len {
            val <<= c.len - last_len;
            last_len = c.len;
            max_val = (1u32 << c.len) - 1;
        }
        c.code = val;
    }
    let mut last_len = 0;
    let mut j = 0;
    for (i, c) in codes.iter_mut().enumerate() {
        if c.len > last_len {
            j = c.code - i as i32;
            last_len = c.len;
        }
        c.p = j;
    }
    Some(Codec::Huffman { codes })
}

// ------------------------------------------------------------------------------------------------ decoding

impl Codec {
    /// cram_codec_to_id: the content id used (-1 CORE, -2 none) and, for BYTE_ARRAY_LEN, the value codec's.
    pub fn to_id(&self) -> (i32, i32) {
        match self {
            Codec::Huffman { codes, .. } => (if codes.len() == 1 { -2 } else { -1 }, -2),
            Codec::Beta { .. } | Codec::Subexp { .. } | Codec::Gamma { .. } => (-1, -2),
            Codec::External { id, .. } => (*id, -2),
            Codec::ByteArrayLen { len, val } => (len.to_id().0, val.to_id().0),
            Codec::ByteArrayStop { id, .. } => (*id, -2),
        }
    }

    pub fn kind(&self) -> i32 {
        match self {
            Codec::External { .. } => E_EXTERNAL,
            Codec::Huffman { .. } => E_HUFFMAN,
            Codec::Beta { .. } => E_BETA,
            Codec::Subexp { .. } => E_SUBEXP,
            Codec::Gamma { .. } => E_GAMMA,
            Codec::ByteArrayLen { .. } => E_BYTE_ARRAY_LEN,
            Codec::ByteArrayStop { .. } => E_BYTE_ARRAY_STOP,
        }
    }

    fn huff_one(codes: &[HCode], b: &mut Block) -> Result<i64, ()> {
        let mut idx: i64 = 0;
        let mut val: i32 = 0;
        let mut len = 0;
        let mut last_len = 0;
        loop {
            let dlen = codes[idx as usize].len - last_len;
            if not_enough_bits(b, dlen.max(0) as u64) {
                return Err(());
            }
            len += dlen;
            last_len = len;
            for _ in 0..dlen {
                val = (val << 1) | get_bit(b) as i32;
            }
            idx = val as i64 - codes[idx as usize].p as i64;
            if idx >= codes.len() as i64 || idx < 0 {
                return Err(());
            }
            let c = &codes[idx as usize];
            if c.code == val && c.len == len {
                return Ok(c.symbol);
            }
        }
    }

    /// The decode function of an E_INT data series: one value.
    pub fn dec_int(&self, bs: &mut Blocks) -> Result<i32, ()> {
        match self {
            Codec::External { id, ty } => {
                let Some(i) = bs.by_id(*id) else { return Err(()) };
                let b = &mut bs.b[i];
                let end = (b.uncomp_size.max(0) as usize).min(b.data.len());
                let mut p = b.idx;
                // A one-byte ITF8 (most values), as itf8_get reads it.
                if *ty != Ty::Long
                    && p < end
                    && b.data[p] < 0x80
                {
                    b.idx = p + 1;
                    return Ok(b.data[p] as i32);
                }
                let v = if *ty == Ty::Long { ltf8_get(&b.data[..end], &mut p).map(|v| v as i32) } else { itf8_get(&b.data[..end], &mut p) };
                b.idx = p;
                v.ok_or(())
            }
            Codec::Huffman { codes, .. } => {
                if codes.is_empty() {
                    return Err(());
                }
                if codes[0].len == 0 {
                    return Ok(codes[0].symbol as i32);
                }
                Ok(Self::huff_one(codes, &mut bs.b[0])? as i32)
            }
            Codec::Beta { offset, nbits } => {
                if *nbits != 0 {
                    let b = &mut bs.b[0];
                    if not_enough_bits(b, *nbits as u64) {
                        return Err(());
                    }
                    Ok((get_bits(b, *nbits) as i64 - *offset as i64) as i32)
                } else {
                    Ok(-offset)
                }
            }
            Codec::Subexp { offset, k } => {
                let b = &mut bs.b[0];
                let u = get_one_bits(b);
                if u < 0 || not_enough_bits(b, if u > 0 { (u + k - 1) as u64 } else { *k as u64 }) {
                    return Err(());
                }
                let val: i32 = if u > 0 {
                    if u > 31 - k {
                        return Err(());
                    }
                    let mut v: i32 = 0;
                    for _ in 0..u + k - 1 {
                        v = (v << 1) | get_bit(b) as i32;
                    }
                    v + (1 << (u + k - 1))
                } else {
                    let mut v: i32 = 0;
                    for _ in 0..*k {
                        v = (v << 1) | get_bit(b) as i32;
                    }
                    v
                };
                Ok(val.wrapping_sub(*offset))
            }
            Codec::Gamma { offset } => {
                let b = &mut bs.b[0];
                let nz = get_zero_bits(b);
                if not_enough_bits(b, nz.max(0) as u64) || nz < 0 {
                    return Err(());
                }
                let mut v: i32 = 1;
                for _ in 0..nz {
                    v = (v << 1) | get_bit(b) as i32;
                }
                Ok(v.wrapping_sub(*offset))
            }
            Codec::ByteArrayLen { .. } | Codec::ByteArrayStop { .. } => Err(()),
        }
    }

    /// The decode function of an E_BYTE or E_BYTE_ARRAY data series: `n` bytes into `out` (or skipped when
    /// None). Returns the number of bytes (BYTE_ARRAY_LEN and _STOP report the length they found).
    pub fn dec_chars(&self, bs: &mut Blocks, out: Option<&mut [u8]>, n: i32) -> Result<i32, ()> {
        match self {
            Codec::External { id, .. } => {
                let Some(i) = bs.by_id(*id) else { return if n != 0 { Err(()) } else { Ok(n) } };
                let b = &mut bs.b[i];
                let st = b.idx;
                b.idx += n.max(0) as usize;
                if b.idx > b.uncomp_size.max(0) as usize {
                    return Err(());
                }
                if let Some(o) = out {
                    o[..n as usize].copy_from_slice(&b.data[st..st + n as usize]);
                }
                Ok(n)
            }
            Codec::Huffman { codes, .. } => {
                if codes.is_empty() {
                    return Err(());
                }
                if codes[0].len == 0 {
                    if let Some(o) = out {
                        for v in o[..n as usize].iter_mut() {
                            *v = codes[0].symbol as u8;
                        }
                    }
                    return Ok(n);
                }
                let mut out = out;
                for i in 0..n as usize {
                    let s = Self::huff_one(codes, &mut bs.b[0])?;
                    if let Some(o) = out.as_deref_mut() {
                        o[i] = s as u8;
                    }
                }
                Ok(n)
            }
            Codec::Beta { offset, nbits } => {
                let b = &mut bs.b[0];
                if *nbits != 0 {
                    if not_enough_bits(b, *nbits as u64 * n as u64) {
                        return Err(());
                    }
                    match out {
                        Some(o) => {
                            for v in o[..n as usize].iter_mut() {
                                *v = (get_bits(b, *nbits) as i64 - *offset as i64) as u8;
                            }
                        }
                        None => {
                            for _ in 0..n {
                                get_bits(b, *nbits);
                            }
                        }
                    }
                } else if let Some(o) = out {
                    for v in o[..n as usize].iter_mut() {
                        *v = (-*offset) as u8;
                    }
                }
                Ok(n)
            }
            Codec::ByteArrayLen { len, val } => {
                let l = len.dec_int(bs);
                let l = match l {
                    Ok(v) => v,
                    Err(()) => return Err(()),
                };
                let ext_block = matches!(**val, Codec::External { ty: Ty::ByteArrayBlock, .. });
                if l < 0 || (l > n && !ext_block) {
                    eprintln!("Error: overflow in cram_byte_array_len_decode.");
                    return Err(());
                }
                val.dec_chars(bs, out, l)?;
                Ok(l)
            }
            Codec::ByteArrayStop { stop, id, .. } => {
                let Some(i) = bs.by_id(*id) else { return if n != 0 { Err(()) } else { Ok(n) } };
                let b = &mut bs.b[i];
                let us = b.uncomp_size.max(0) as usize;
                if b.idx >= us {
                    return Err(());
                }
                let mut term = (us - b.idx) as isize;
                let st = b.idx;
                let mut cp = st;
                if let Some(o) = out {
                    if term > n as isize {
                        term = n as isize;
                    }
                    let mut k = 0;
                    loop {
                        term -= 1;
                        if term < 0 || b.data[cp] == *stop {
                            break;
                        }
                        o[k] = b.data[cp];
                        k += 1;
                        cp += 1;
                    }
                } else {
                    loop {
                        term -= 1;
                        if term < 0 || b.data[cp] == *stop {
                            break;
                        }
                        cp += 1;
                    }
                }
                if cp >= us || b.data[cp] != *stop {
                    return Err(());
                }
                b.idx = cp + 1;
                Ok((cp - st) as i32)
            }
            Codec::Subexp { .. } | Codec::Gamma { .. } => {
                // INT-only codecs used for bytes: the C would write ints into the byte buffer; refuse instead.
                Err(())
            }
        }
    }

    /// The decode function of an E_BYTE_ARRAY_BLOCK data series: appends to `out`, `n` the size asked for.
    /// Returns the size decoded.
    pub fn dec_block(&self, bs: &mut Blocks, out: &mut Vec<u8>, n: i32) -> Result<i32, ()> {
        match self {
            Codec::External { id, .. } => {
                let Some(i) = bs.by_id(*id) else { return if n != 0 { Err(()) } else { Ok(n) } };
                let b = &mut bs.b[i];
                let st = b.idx;
                b.idx += n.max(0) as usize;
                if b.idx > b.uncomp_size.max(0) as usize {
                    return Err(());
                }
                out.extend_from_slice(&b.data[st..st + n as usize]);
                Ok(n)
            }
            Codec::ByteArrayLen { len, val } => {
                let l = len.dec_int(bs)?;
                let ext_block = matches!(**val, Codec::External { ty: Ty::ByteArrayBlock, .. });
                if l < 0 || (l > n && !ext_block) {
                    eprintln!("Error: overflow in cram_byte_array_len_decode.");
                    return Err(());
                }
                val.dec_block(bs, out, l)?;
                Ok(l)
            }
            Codec::ByteArrayStop { stop, id, .. } => {
                let Some(i) = bs.by_id(*id) else { return if n != 0 { Err(()) } else { Ok(n) } };
                let b = &mut bs.b[i];
                let us = (b.uncomp_size.max(0) as usize).min(b.data.len());
                if b.idx >= us {
                    return Err(());
                }
                // The name tokeniser's decoder ends names with NUL whatever stop byte was asked for.
                let stop = if b.orig_method == TOK3 { 0 } else { *stop };
                let st = b.idx;
                let e = super::find_byte(&b.data[st..us], stop).map_or(us, |k| st + k);
                out.extend_from_slice(&b.data[st..e]);
                b.idx = e + 1;
                Ok((e - st) as i32)
            }
            _ => Err(()),
        }
    }
}
