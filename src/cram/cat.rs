//! samtools cat of CRAM inputs (bam_cat.c `cram_cat`, without -r/-p/-q): each input's containers copied as htslib
//! copies them there. `cram_read_container` / `cram_write_container` (the header written again from its fields: a
//! multi-reference container with start and span 0, the CRC32 computed again), `cram_read_block` /
//! `cram_write_block` (each block as read, its CRC32 computed again, not checked), `cram_copy_slice` (each slice
//! header decoded for its block count), the EOF container skipped where `cram_container_is_empty` finds one, and
//! `cram_transcode_rg` for an input whose only @RG is not the first of the output's: each container's compression
//! header decoded and encoded again (`cram_decode_compression_header`, `cram_block_compression_hdr_set_rg`,
//! `cram_block_compression_hdr_decoder2encoder`, `cram_encode_compression_header` with the input's tag encoding map
//! kept), its container's length and landmarks moved by the change in size.

use super::CramReader;
use super::codec::{E_BETA, E_BYTE_ARRAY_LEN, E_BYTE_ARRAY_STOP, E_EXTERNAL, E_HUFFMAN, Ty};
use super::encode::{itf8_put, itf8_size, ltf8_put};
use super::io::{self, Block, COMPRESSION_HEADER, Container, Input, RAW, ReadCont, itf8_get, ltf8_get};
use super::writer::container_header;

/// Why a copy stopped (cram_cat's `goto closefiles`, exit status 1).
#[derive(Debug, PartialEq, Eq)]
pub enum CatErr {
    /// A read or write failed: htslib's own messages only.
    Fail,
    /// cram_transcode_rg could not renumber the RG data series ("Cannot change RG number").
    Rg,
}

impl CramReader {
    /// The rest of the file, container after container, as cram_cat copies it to `out` (each container's bytes in
    /// one call; on a failure the part already made). `new_rg` is the input's only @RG's index in the output
    /// header (0: the containers are copied unchanged). The reader's EOF state is left as cram_read_container
    /// leaves it, for hts_close's warning.
    pub fn cat_copy(&mut self, new_rg: i32, out: &mut dyn FnMut(&[u8]) -> Result<(), ()>) -> Result<(), CatErr> {
        let major = self.major;
        let mut buf = Vec::new();
        loop {
            let mut eof = 0;
            let rc = io::read_container(&mut self.inp, major, self.minor, &mut self.empty_container, &mut eof);
            self.eof = eof;
            let mut c = match rc {
                ReadCont::Ok(c) => c,
                ReadCont::Eof => return Ok(()),
                ReadCont::Err => return Err(CatErr::Fail),
            };
            if self.empty_container {
                // the EOF container: its compression header read and dropped
                Block::read(&mut self.inp, major).ok_or(CatErr::Fail)?;
                continue;
            }
            buf.clear();
            let r = if new_rg != 0 {
                transcode_rg(&mut self.inp, major, &mut c, new_rg, &mut buf)
            } else {
                copy_container(&mut self.inp, major, &c, &mut buf)
            };
            let w = if buf.is_empty() { Ok(()) } else { out(&buf) };
            r?;
            w.map_err(|()| CatErr::Fail)?;
        }
    }
}

/// cram_write_container of a container as read.
fn write_container(o: &mut Vec<u8>, major: u8, c: &Container) {
    container_header(
        o,
        major as i32,
        c.length,
        c.ref_seq_id,
        c.ref_seq_start as i32,
        c.ref_seq_span as i32,
        c.num_records,
        c.record_counter,
        c.num_bases,
        c.num_blocks,
        &c.landmarks,
        c.ref_seq_id == -2,
    );
}

/// cram_write_block: the block's fields and data as they are, its CRC32 (CRAM 3) computed again. A RAW block whose
/// sizes differ (a compressed slice header cram_decode_slice_header has uncompressed) is refused where htslib
/// asserts.
fn write_block(o: &mut Vec<u8>, major: u8, b: &Block) -> Result<(), CatErr> {
    let n = if b.method == RAW { b.uncomp_size } else { b.comp_size };
    if (b.method == RAW && b.comp_size != b.uncomp_size) || n < 0 || n as usize > b.data.len() {
        return Err(CatErr::Fail);
    }
    let start = o.len();
    o.push(b.method);
    o.push(b.content_type);
    itf8_put(o, b.content_id);
    itf8_put(o, b.comp_size);
    itf8_put(o, b.uncomp_size);
    o.extend_from_slice(&b.data[..n as usize]);
    if major >= 3 {
        let crc = libdeflater::crc32(&o[start..]);
        o.extend_from_slice(&crc.to_le_bytes());
    }
    Ok(())
}

/// cram_copy_slice: `n` slices, each its header block (decoded for the number of blocks) and its blocks.
fn copy_slices(inp: &mut Input, major: u8, n: usize, o: &mut Vec<u8>) -> Result<(), CatErr> {
    for _ in 0..n {
        let mut blk = Block::read(inp, major).ok_or(CatErr::Fail)?;
        let hdr = super::slice::decode_slice_hdr(&mut blk, major).ok_or(CatErr::Fail)?;
        write_block(o, major, &blk)?;
        for _ in 0..hdr.num_blocks {
            let b = Block::read(inp, major).ok_or(CatErr::Fail)?;
            write_block(o, major, &b)?;
        }
    }
    Ok(())
}

/// cram_cat's copy of a container: its header, its compression header block, its slices.
fn copy_container(inp: &mut Input, major: u8, c: &Container, o: &mut Vec<u8>) -> Result<(), CatErr> {
    let blk = Block::read(inp, major).ok_or(CatErr::Fail)?;
    write_container(o, major, c);
    write_block(o, major, &blk)?;
    copy_slices(inp, major, c.landmarks.len(), o)
}

/// cram_block_size: the block's size in the file as its fields give it (always 4 bytes counted for the CRC).
fn block_size(method: u8, content_id: i32, comp: i32, uncomp: i32) -> i32 {
    let isz = |v: i32| itf8_size(v as i64) as i32;
    2 + isz(content_id) + isz(comp) + isz(uncomp) + 4 + if method == RAW { uncomp } else { comp }
}

/// A data series' codec as cram_codec_decoder2encoder leaves it for its store function (cram_*_encode_store);
/// None where the conversion fails (SUBEXP, GAMMA, an empty HUFFMAN, any other).
#[derive(Clone, Debug, PartialEq)]
enum Cdc {
    External(i32),
    /// The codes as the decoder sorted them (by length, then symbol); `long`: E_LONG symbols (LTF-8).
    Huffman { syms: Vec<i64>, lens: Vec<i32>, long: bool },
    Beta { offset: i32, nbits: i32 },
    ByteArrayLen(Box<Cdc>, Box<Cdc>),
    ByteArrayStop(u8, i32),
}

/// cram_decoder_init's reading of a codec's parameters (already accepted by decode_comp_hdr), then
/// cram_codec_decoder2encoder: None when it fails.
fn parse_codec(enc: i32, d: &[u8], ty: Ty) -> Option<Cdc> {
    let mut p = 0;
    match enc {
        E_EXTERNAL => Some(Cdc::External(itf8_get(d, &mut p)?)),
        E_HUFFMAN => {
            let n = itf8_get(d, &mut p)?;
            if n <= 0 {
                return None; // cram_huffman_decode_null has no encoder
            }
            let long = ty == Ty::Long;
            let mut syms = Vec::with_capacity(n as usize);
            for _ in 0..n {
                syms.push(if long { ltf8_get(d, &mut p)? } else { itf8_get(d, &mut p)? as i64 });
            }
            if itf8_get(d, &mut p)? != n {
                return None;
            }
            let mut codes: Vec<(i32, i64)> = Vec::with_capacity(n as usize);
            for s in syms {
                codes.push((itf8_get(d, &mut p)?, s));
            }
            codes.sort_unstable();
            Some(Cdc::Huffman { syms: codes.iter().map(|c| c.1).collect(), lens: codes.iter().map(|c| c.0).collect(), long })
        }
        E_BETA => {
            let offset = itf8_get(d, &mut p)?;
            let nbits = itf8_get(d, &mut p)?;
            Some(Cdc::Beta { offset, nbits })
        }
        E_BYTE_ARRAY_LEN => {
            let mut sub = |ty: Ty| -> Option<Cdc> {
                let e = itf8_get(d, &mut p)?;
                let sz = itf8_get(d, &mut p)?;
                if sz < 0 || d.len() - p < sz as usize {
                    return None;
                }
                let c = parse_codec(e, &d[p..p + sz as usize], ty);
                p += sz as usize;
                c
            };
            let len = sub(Ty::Int)?;
            let val = sub(ty)?;
            Some(Cdc::ByteArrayLen(Box::new(len), Box::new(val)))
        }
        E_BYTE_ARRAY_STOP => {
            let stop = *d.first()?;
            p = 1;
            Some(Cdc::ByteArrayStop(stop, itf8_get(d, &mut p)?))
        }
        _ => None,
    }
}

impl Cdc {
    /// cram_*_encode_store, without the data series' key.
    fn store(&self, o: &mut Vec<u8>) {
        let isz = |v: i32| itf8_size(v as i64) as i32;
        match self {
            Cdc::External(id) => {
                itf8_put(o, E_EXTERNAL);
                itf8_put(o, isz(*id));
                itf8_put(o, *id);
            }
            Cdc::Huffman { syms, lens, long } => {
                let mut t = Vec::new();
                itf8_put(&mut t, syms.len() as i32);
                for &s in syms {
                    if *long {
                        ltf8_put(&mut t, s);
                    } else {
                        itf8_put(&mut t, s as i32);
                    }
                }
                itf8_put(&mut t, lens.len() as i32);
                for &l in lens {
                    itf8_put(&mut t, l);
                }
                itf8_put(o, E_HUFFMAN);
                itf8_put(o, t.len() as i32);
                o.extend_from_slice(&t);
            }
            Cdc::Beta { offset, nbits } => {
                itf8_put(o, E_BETA);
                itf8_put(o, isz(*offset) + isz(*nbits));
                itf8_put(o, *offset);
                itf8_put(o, *nbits);
            }
            Cdc::ByteArrayLen(l, v) => {
                let mut bl = Vec::new();
                l.store(&mut bl);
                let mut bv = Vec::new();
                v.store(&mut bv);
                itf8_put(o, E_BYTE_ARRAY_LEN);
                itf8_put(o, (bl.len() + bv.len()) as i32);
                o.extend_from_slice(&bl);
                o.extend_from_slice(&bv);
            }
            Cdc::ByteArrayStop(stop, id) => {
                itf8_put(o, E_BYTE_ARRAY_STOP);
                itf8_put(o, 1 + isz(*id));
                o.push(*stop);
                itf8_put(o, *id);
            }
        }
    }
}

/// The data series in the order cram_encode_compression_header writes them, with the type
/// cram_decode_compression_header decodes each as.
const DS_ORDER: [(&[u8; 2], Ty); 30] = [
    (b"BF", Ty::Int),
    (b"CF", Ty::Int),
    (b"RL", Ty::Int),
    (b"AP", Ty::Int),
    (b"RG", Ty::Int),
    (b"MF", Ty::Int),
    (b"NS", Ty::Int),
    (b"NP", Ty::Int),
    (b"TS", Ty::Int),
    (b"NF", Ty::Int),
    (b"TC", Ty::Byte),
    (b"TN", Ty::Int),
    (b"TL", Ty::Int),
    (b"FN", Ty::Int),
    (b"FC", Ty::Byte),
    (b"FP", Ty::Int),
    (b"BS", Ty::Byte),
    (b"IN", Ty::ByteArray),
    (b"DL", Ty::Int),
    (b"BA", Ty::Byte),
    (b"BB", Ty::ByteArray),
    (b"MQ", Ty::Int),
    (b"RN", Ty::ByteArrayBlock),
    (b"QS", Ty::Byte),
    (b"QQ", Ty::ByteArray),
    (b"RI", Ty::Int),
    (b"SC", Ty::ByteArray),
    (b"RS", Ty::Int),
    (b"PD", Ty::Int),
    (b"HC", Ty::Int),
];
const RG_SLOT: usize = 4;

/// sub_idx: the place of `val` in a substitution matrix row (4 when absent).
fn sub_idx(row: &[u8; 4], val: u8) -> i32 {
    row.iter().position(|&c| c == val).unwrap_or(4) as i32
}

/// The compression header's data (uncompressed, accepted by cram_decode_compression_header) as cram_transcode_rg
/// makes it: the preservation map and the data series encodings decoded and encoded again for a container of
/// `num_records` records, RG's constant set to `new_rg`, then the input's own tag encoding map. None where
/// htslib fails ("Cannot change RG number"), or where it would read the missing tag dictionary of a block without
/// one (a crash in htslib).
fn transcode_comp_hdr(d: &[u8], num_records: i32, new_rg: i32) -> Option<Vec<u8>> {
    // Preservation map (cram_decode_compression_header): what the encoder takes from it is AP, SM and TD.
    let mut p = 0;
    itf8_get(d, &mut p)?;
    let count = itf8_get(d, &mut p)?;
    let mut ap = 1u8;
    let mut sm: [[u8; 4]; 5] = [*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"];
    let mut td: Option<Vec<u8>> = None;
    for _ in 0..count.max(0) {
        let key = d.get(p..p + 2)?;
        p += 2;
        match key {
            b"AP" => {
                ap = *d.get(p)?;
                p += 1;
            }
            b"SM" => {
                let x = d.get(p..p + 5)?;
                const ORDER: [[u8; 4]; 5] = [*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"];
                for r in 0..5 {
                    for (j, &c) in ORDER[r].iter().enumerate() {
                        sm[r][((x[r] >> (6 - 2 * j)) & 3) as usize] = c;
                    }
                }
                p += 5;
            }
            b"TD" => {
                // cram_decode_TD: an empty one leaves none; a missing final NUL is added.
                let n = itf8_get(d, &mut p)?;
                if n == 0 {
                    td = None;
                } else {
                    let mut t = d.get(p..p + n as usize)?.to_vec();
                    p += n as usize;
                    if t.last() != Some(&0) {
                        t.push(0);
                    }
                    td = Some(t);
                }
            }
            _ => p += 1,
        }
    }
    // Data series encodings: the last codec given for a key; TM, TV and unknown keys have none.
    let mut ds: [Option<Option<Cdc>>; 30] = Default::default();
    itf8_get(d, &mut p)?;
    let count = itf8_get(d, &mut p)?;
    for _ in 0..count.max(0) {
        let key = d.get(p..p + 2)?;
        p += 2;
        let enc = itf8_get(d, &mut p)?;
        let size = itf8_get(d, &mut p)?;
        if enc == 0 {
            continue;
        }
        let params = d.get(p..p + size.max(0) as usize)?;
        if let Some(slot) = DS_ORDER.iter().position(|(k, _)| &k[..] == key) {
            ds[slot] = Some(parse_codec(enc, params, DS_ORDER[slot].1));
        }
        p += size as usize;
    }
    // cram_block_compression_hdr_set_rg: a one-code HUFFMAN or a zero-bit BETA only
    match ds[RG_SLOT].as_mut() {
        Some(Some(Cdc::Huffman { syms, .. })) if syms.len() == 1 => syms[0] = new_rg as i64,
        Some(Some(Cdc::Beta { offset, nbits: 0 })) => *offset = -new_rg,
        _ => return None,
    }
    // cram_block_compression_hdr_decoder2encoder: every codec converts or none does
    let mut codecs = Vec::new();
    for (slot, c) in ds.iter().enumerate() {
        match c {
            Some(Some(c)) => codecs.push((DS_ORDER[slot].0, c)),
            Some(None) => return None,
            None => {}
        }
    }

    // cram_encode_compression_header: the preservation map of a reading fd (RN 1, no RR) in khash order.
    let mut cb = Vec::new();
    let mut map = Vec::new();
    let mut mc = 0;
    if num_records > 0 {
        let td = td?;
        map.extend_from_slice(b"RN");
        map.push(1);
        map.extend_from_slice(b"AP");
        map.push(ap);
        map.extend_from_slice(b"TD");
        itf8_put(&mut map, td.len() as i32);
        map.extend_from_slice(&td);
        map.extend_from_slice(b"SM");
        let row = |r: usize, a: u8, b: u8, c: u8, e: u8| {
            (sub_idx(&sm[r], a) << 6 | sub_idx(&sm[r], b) << 4 | sub_idx(&sm[r], c) << 2 | sub_idx(&sm[r], e)) as u8
        };
        map.push(row(0, b'C', b'G', b'T', b'N'));
        map.push(row(1, b'A', b'G', b'T', b'N'));
        map.push(row(2, b'A', b'C', b'T', b'N'));
        map.push(row(3, b'A', b'C', b'G', b'N'));
        map.push(row(4, b'A', b'C', b'G', b'T'));
        mc = 4;
    }
    itf8_put(&mut cb, (map.len() + itf8_size(mc)) as i32);
    itf8_put(&mut cb, mc as i32);
    cb.extend_from_slice(&map);
    map.clear();
    for (key, c) in &codecs {
        map.extend_from_slice(&key[..]);
        c.store(&mut map);
    }
    let mc = codecs.len() as i64;
    itf8_put(&mut cb, (map.len() + itf8_size(mc)) as i32);
    itf8_put(&mut cb, mc as i32);
    cb.extend_from_slice(&map);

    // The input's tag encoding map with its size, found past the two maps by their sizes.
    let mut q = 0;
    let n = itf8_get(d, &mut q)?;
    q = q.checked_add_signed(n as isize)?;
    let n = itf8_get(d, &mut q)?;
    q = q.checked_add_signed(n as isize)?;
    let op = q;
    let n = itf8_get(d, &mut q)?;
    let end = (q as isize).checked_add(n as isize)?;
    cb.extend_from_slice(d.get(op..usize::try_from(end).ok()?)?);
    Some(cb)
}

/// cram_transcode_rg for one container: its compression header made again with RG `new_rg`, the container's
/// length and landmarks moved by the change in the block's size, then its slices copied.
fn transcode_rg(inp: &mut Input, major: u8, c: &mut Container, new_rg: i32, o: &mut Vec<u8>) -> Result<(), CatErr> {
    let mut ob = Block::read(inp, major).ok_or(CatErr::Fail)?;
    let old_size = block_size(ob.method, ob.content_id, ob.comp_size, ob.uncomp_size);
    if super::slice::decode_comp_hdr(&mut ob, major).is_none() {
        return Err(CatErr::Rg);
    }
    let d = &ob.data[..(ob.uncomp_size.max(0) as usize).min(ob.data.len())];
    let data = transcode_comp_hdr(d, c.num_records, new_rg).ok_or(CatErr::Rg)?;
    let len = data.len() as i32;
    let new_size = block_size(RAW, 0, len, len);
    if old_size != new_size {
        let diff = new_size - old_size;
        for l in c.landmarks.iter_mut() {
            *l = l.wrapping_add(diff);
        }
        c.length = c.length.wrapping_add(diff);
    }
    write_container(o, major, c);
    write_block(o, major, &Block::raw(COMPRESSION_HEADER, 0, data))?;
    copy_slices(inp, major, c.landmarks.len(), o)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A compression header as htslib 1.25 writes one (cram_encode_compression_header): RN, AP, TD, SM; BF as
    /// EXTERNAL, RG as a one-code HUFFMAN, RN as BYTE_ARRAY_STOP, IN as BYTE_ARRAY_LEN; one tag (XYZ, EXTERNAL).
    fn htslib_hdr(rg: i32) -> Vec<u8> {
        let mut pm = Vec::new();
        pm.extend_from_slice(b"RN\x01AP\x01TD");
        itf8_put(&mut pm, 4);
        pm.extend_from_slice(b"XYZ\0");
        pm.extend_from_slice(b"SM\x1b\x1b\x1b\x1b\x1b");
        let mut ds = Vec::new();
        for (k, c) in [
            (b"BF", Cdc::External(1)),
            (b"RG", Cdc::Huffman { syms: vec![rg as i64], lens: vec![0], long: false }),
            (b"IN", Cdc::ByteArrayLen(Box::new(Cdc::External(3)), Box::new(Cdc::External(4)))),
            (b"RN", Cdc::ByteArrayStop(0, 11)),
        ] {
            ds.extend_from_slice(k);
            c.store(&mut ds);
        }
        let mut tm = Vec::new();
        itf8_put(&mut tm, (b'X' as i32) << 16 | (b'Y' as i32) << 8 | b'Z' as i32);
        Cdc::ByteArrayLen(Box::new(Cdc::External(5)), Box::new(Cdc::External(6))).store(&mut tm);
        let mut o = Vec::new();
        for (m, n) in [(pm, 4), (ds, 4), (tm, 1)] {
            itf8_put(&mut o, (m.len() + itf8_size(n)) as i32);
            itf8_put(&mut o, n as i32);
            o.extend_from_slice(&m);
        }
        o
    }

    fn unhex(s: &str) -> Vec<u8> {
        (0..s.len()).step_by(2).map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap()).collect()
    }

    /// The C's own bytes: the compression header of a CRAM 3.1 container samtools 1.25 wrote (`view -C` of a piece
    /// with one @RG, RG 0) and what `samtools cat` of another piece and it wrote for it (RG 1); the same with
    /// `no_ref=1`, whose RR=0 htslib drops (a reading fd's embed_ref is -1).
    #[test]
    fn transcode_as_samtools_wrote() {
        let rg_b = unhex(RGB_IN);
        assert_eq!(transcode_comp_hdr(&rg_b, 3828, 1).unwrap(), unhex(RGB_OUT));
        let rg_bn = unhex(RGBN_IN);
        assert_eq!(transcode_comp_hdr(&rg_bn, 3828, 1).unwrap(), unhex(RGBN_OUT));
    }

    const RGB_IN: &str = concat!(
            "1604524e01415001544405004e4d4300534d1b874b931b809219424601010f4346010110524c01011941500101115247",
            "0304010001004d460101154e530304010301004e5001011754530101164e46010118544c010120464e01011a46430101",
            "1b465001011c425301011f494e0502000d444c030401030100424101011e4242040601012a0101254d51010113524e05",
            "02000b515301010c524903040103010053430502000e48430101241301e04e4d43040c0304010101000104e04e4d43"
        );
    const RGB_OUT: &str = concat!(
            "1604524e01415001544405004e4d4300534d1b874b931b809219424601010f4346010110524c01011941500101115247",
            "0304010101004d460101154e530304010301004e5001011754530101164e46010118544c010120464e01011a46430101",
            "1b465001011c425301011f494e0502000d444c030401030100424101011e4242040601012a0101254d51010113524e05",
            "02000b515301010c524903040103010053430502000e48430101241301e04e4d43040c0304010101000104e04e4d43"
        );
    const RGBN_IN: &str = concat!(
            "2305525200524e0141500154440f4d445a4e4d4300004e4d434d445a00534d1b874b931b808d18424601010f43460101",
            "10524c010119415001011152470304010001004d460101154e530304010301004e5001011754530101164e4601011854",
            "4c010120464e01011a464301011b465001011c494e0502000d444c030401030100424101011e4242040601012a010125",
            "4d51010113524e0502000b515301010c524903040103010053430502000e48430101241e02e04d445a050509e04d445a",
            "e04e4d43040c0304010101000104e04e4d43"
        );
    const RGBN_OUT: &str = concat!(
            "2004524e0141500154440f4d445a4e4d4300004e4d434d445a00534d1b874b931b808d18424601010f4346010110524c",
            "010119415001011152470304010101004d460101154e530304010301004e5001011754530101164e46010118544c0101",
            "20464e01011a464301011b465001011c494e0502000d444c030401030100424101011e4242040601012a0101254d5101",
            "0113524e0502000b515301010c524903040103010053430502000e48430101241e02e04d445a050509e04d445ae04e4d",
            "43040c0304010101000104e04e4d43"
        );

    /// cram_transcode_rg on a header htslib wrote: the same bytes but RG's symbol (the encoder writes what the
    /// decoder read, the preservation map in khash order, the tag map copied).
    #[test]
    fn transcode_htslib_header() {
        let h0 = htslib_hdr(0);
        assert_eq!(transcode_comp_hdr(&h0, 5, 0).unwrap(), h0);
        assert_eq!(transcode_comp_hdr(&h0, 5, 3).unwrap(), htslib_hdr(3));
        assert_eq!(transcode_comp_hdr(&h0, 5, 200).unwrap(), htslib_hdr(200));
    }

    /// What htslib rebuilds rather than copies: RR and RN=0 are not kept (a reading fd has embed_ref -1 and
    /// lossy_read_names 0), a container without records gets an empty preservation map, TM/TV and duplicate keys
    /// go, the codes of a HUFFMAN come out sorted, and RG must be a one-code HUFFMAN or a zero-bit BETA.
    #[test]
    fn transcode_rebuilt_parts() {
        let mut pm = Vec::new();
        pm.extend_from_slice(b"RR\x00RN\x00AP\x00TD");
        itf8_put(&mut pm, 2);
        pm.extend_from_slice(b"AB"); // no final NUL: one is added
        pm.extend_from_slice(b"SM\x1b\x1b\x1b\x1b\x1b");
        let mut ds = Vec::new();
        ds.extend_from_slice(b"TM");
        Cdc::External(9).store(&mut ds);
        ds.extend_from_slice(b"MQ");
        Cdc::Huffman { syms: vec![30, 5, 7], lens: vec![1, 2, 2], long: false }.store(&mut ds);
        ds.extend_from_slice(b"RG");
        Cdc::Beta { offset: 0, nbits: 0 }.store(&mut ds);
        ds.extend_from_slice(b"BF");
        Cdc::External(1).store(&mut ds);
        let mut h = Vec::new();
        for (m, n) in [(pm, 5), (ds, 4), (vec![], 0)] {
            itf8_put(&mut h, (m.len() + itf8_size(n)) as i32);
            itf8_put(&mut h, n as i32);
            h.extend_from_slice(&m);
        }
        let mut want = Vec::new();
        let mut pm = b"RN\x01AP\x00TD".to_vec();
        itf8_put(&mut pm, 3);
        pm.extend_from_slice(b"AB\0SM\x1b\x1b\x1b\x1b\x1b");
        let mut ds = Vec::new();
        ds.extend_from_slice(b"BF");
        Cdc::External(1).store(&mut ds);
        ds.extend_from_slice(b"RG");
        Cdc::Beta { offset: -2, nbits: 0 }.store(&mut ds);
        ds.extend_from_slice(b"MQ");
        Cdc::Huffman { syms: vec![30, 5, 7], lens: vec![1, 2, 2], long: false }.store(&mut ds);
        for (m, n) in [(pm, 4), (ds, 3), (vec![], 0)] {
            itf8_put(&mut want, (m.len() + itf8_size(n)) as i32);
            itf8_put(&mut want, n as i32);
            want.extend_from_slice(&m);
        }
        assert_eq!(transcode_comp_hdr(&h, 1, 2).unwrap(), want);
        // no records: an empty preservation map
        let got = transcode_comp_hdr(&h, 0, 2).unwrap();
        assert_eq!(&got[..2], &[1, 0]);
        // an RG of two values cannot be renumbered
        let mut h2 = htslib_hdr(0);
        let at = h2.windows(2).position(|w| w == b"RG").unwrap() + 2;
        let mut two = Vec::new();
        Cdc::Huffman { syms: vec![0, 1], lens: vec![1, 1], long: false }.store(&mut two);
        let mut one = Vec::new();
        Cdc::Huffman { syms: vec![0], lens: vec![0], long: false }.store(&mut one);
        h2.splice(at..at + one.len(), two.iter().copied());
        // (the map sizes no longer agree, but set_rg is what refuses it here)
        assert_eq!(transcode_comp_hdr(&h2, 5, 1), None);
    }

    /// A CRAM 3.1 the port's writer makes (no reference, 60 records a slice, 2 slices a container, multi-reference
    /// slices) read back by cat_copy: the containers between the header and the EOF container, byte for byte (each
    /// container header and block written again from its fields, CRCs computed again), and the reader's EOF state 1.
    #[test]
    fn copy_round_trip() {
        use crate::bam::Record;
        use crate::cram::writer::{CramOpts, CramWriter};
        use std::io::Write;
        use std::sync::{Arc, Mutex};
        struct Sink(Arc<Mutex<Vec<u8>>>);
        impl Write for Sink {
            fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
                self.0.lock().unwrap().extend_from_slice(b);
                Ok(b.len())
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        let dir = std::env::temp_dir();
        let (sam, cram) = (
            dir.join(format!("srs-cat-{}-rt.sam", std::process::id())),
            dir.join(format!("srs-cat-{}-rt.cram", std::process::id())),
        );
        struct Tmp(std::path::PathBuf);
        impl Drop for Tmp {
            fn drop(&mut self) {
                let _ = std::fs::remove_file(&self.0);
            }
        }
        let _tmp = (Tmp(sam.clone()), Tmp(cram.clone()));
        let mut t = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:100000\n@SQ\tSN:c2\tLN:100000\n");
        for i in 0..400u32 {
            let seq: String = (0..30).map(|k| b"ACGT"[((i * 7 + k * 13) % 4) as usize] as char).collect();
            let ctg = if i < 230 { "c1" } else { "c2" };
            t += &format!("r{i}\t0\t{ctg}\t{}\t60\t30M\t*\t0\t0\t{seq}\t{}\n", i * 3 + 1, "I".repeat(30));
        }
        std::fs::write(&sam, t).unwrap();
        let mut a = crate::samin::AlnIn::open_ref(sam.to_str().unwrap(), 0, None).ok().unwrap();
        let h = a.read_header().unwrap();
        let o = CramOpts { no_ref: 1, seqs_per_slice: 60, slices_per_container: 2, multi_seq: 1, ..CramOpts::default() };
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut w = CramWriter::new(Box::new(Sink(buf.clone())), "t.cram", o);
        assert!(w.write_header(&h, None).is_ok());
        let mut b = Record::default();
        while let Ok(true) = a.read(&h, &mut b) {
            assert!(w.put(&b).is_ok());
        }
        assert!(w.close().is_ok());
        let z = buf.lock().unwrap().clone();
        std::fs::write(&cram, &z).unwrap();
        let path = cram.to_str().unwrap();
        let mut rd = CramReader::open(crate::hts::open_src(path).unwrap(), path).ok().unwrap();
        let start = rd.first_container() as usize;
        let mut got = Vec::new();
        assert_eq!(
            rd.cat_copy(0, &mut |x| {
                got.extend_from_slice(x);
                Ok(())
            }),
            Ok(())
        );
        assert_eq!(rd.eof, 1);
        assert!(z[start..z.len() - 38].windows(9).any(|x| x[4..] == [0xff, 0xff, 0xff, 0xff, 0x0e]), "no multi-ref container");
        assert!(got == z[start..z.len() - 38], "{} bytes copied, {} written", got.len(), z.len() - 38 - start);
    }

    /// The Huffman codes sorted as the decoder sorts them (length, then symbol), in cram_huffman_decode_init.
    #[test]
    fn huffman_codes_sorted() {
        let mut d = Vec::new();
        Cdc::Huffman { syms: vec![9, 4, 1], lens: vec![2, 1, 2], long: false }.store(&mut d);
        let mut p = 0;
        assert_eq!(itf8_get(&d, &mut p), Some(E_HUFFMAN));
        let n = itf8_get(&d, &mut p).unwrap() as usize;
        assert_eq!(
            parse_codec(E_HUFFMAN, &d[p..p + n], Ty::Int),
            Some(Cdc::Huffman { syms: vec![4, 1, 9], lens: vec![1, 2, 2], long: false })
        );
    }
}
