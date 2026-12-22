//! cram_decode.c: `cram_decode_compression_header` (with `cram_decode_TD`), `cram_decode_slice_header`,
//! `cram_dependent_data_series`, `cram_decode_slice`, `cram_decode_seq` (CIGAR, sequence from the reference and
//! the features, MD/NM regeneration), `cram_decode_aux`, `cram_decode_slice_xref` (mates, TLEN) and `cram_to_bam`;
//! cram_io.c `cram_read_slice`.

use std::collections::HashMap;
use std::sync::Arc;

use super::codec::{Blocks, Codec, E_BYTE_ARRAY_LEN, E_BYTE_ARRAY_STOP, Ty, decoder_init};
use super::io::{Block, CORE, EXTERNAL, Input, MAPPED_SLICE, UNMAPPED_SLICE, itf8_get, ltf8_get};
use super::refs::Refs;
use crate::bam::{BAM_FPAIRED, BAM_FREAD1, BAM_FREVERSE, BAM_FUNMAP, Record, reg2bin};

// Data series, in cram_DS_ID order.
pub const DS_BF: usize = 0;
pub const DS_CF: usize = 1;
pub const DS_AP: usize = 2;
pub const DS_RG: usize = 3;
pub const DS_MQ: usize = 4;
pub const DS_NS: usize = 5;
pub const DS_MF: usize = 6;
pub const DS_TS: usize = 7;
pub const DS_NP: usize = 8;
pub const DS_NF: usize = 9;
pub const DS_RL: usize = 10;
pub const DS_FN: usize = 11;
pub const DS_FC: usize = 12;
pub const DS_FP: usize = 13;
pub const DS_DL: usize = 14;
pub const DS_BA: usize = 15;
pub const DS_BS: usize = 16;
pub const DS_TL: usize = 17;
pub const DS_RI: usize = 18;
pub const DS_RS: usize = 19;
pub const DS_PD: usize = 20;
pub const DS_HC: usize = 21;
pub const DS_BB: usize = 22;
pub const DS_QQ: usize = 23;
pub const DS_RN: usize = 24;
pub const DS_QS: usize = 25;
pub const DS_IN: usize = 26;
pub const DS_SC: usize = 27;
pub const DS_TC: usize = 28;
pub const DS_TN: usize = 29;
const DS_END: usize = 30;

// cram_fields
const CRAM_BF: u32 = 1 << 0;
const CRAM_AP: u32 = 1 << 1;
const CRAM_FP: u32 = 1 << 2;
const CRAM_RL: u32 = 1 << 3;
const CRAM_DL: u32 = 1 << 4;
const CRAM_NF: u32 = 1 << 5;
const CRAM_BA: u32 = 1 << 6;
const CRAM_QS: u32 = 1 << 7;
const CRAM_FC: u32 = 1 << 8;
const CRAM_FN: u32 = 1 << 9;
const CRAM_BS: u32 = 1 << 10;
const CRAM_IN: u32 = 1 << 11;
const CRAM_RG: u32 = 1 << 12;
const CRAM_MQ: u32 = 1 << 13;
const CRAM_TL: u32 = 1 << 14;
const CRAM_RN: u32 = 1 << 15;
const CRAM_NS: u32 = 1 << 16;
const CRAM_NP: u32 = 1 << 17;
const CRAM_TS: u32 = 1 << 18;
const CRAM_MF: u32 = 1 << 19;
const CRAM_CF: u32 = 1 << 20;
const CRAM_RI: u32 = 1 << 21;
const CRAM_RS: u32 = 1 << 22;
const CRAM_PD: u32 = 1 << 23;
const CRAM_HC: u32 = 1 << 24;
const CRAM_SC: u32 = 1 << 25;
const CRAM_BB: u32 = 1 << 26;
const CRAM_QQ: u32 = 1 << 28;
const CRAM_AUX: u32 = 1 << 30;
const CRAM_ALL: u32 = 0x7fff_ffff;
const CRAM_CIGAR: u32 = CRAM_FN | CRAM_FP | CRAM_FC | CRAM_DL | CRAM_IN | CRAM_SC | CRAM_HC | CRAM_PD | CRAM_RS | CRAM_RL | CRAM_BF;
const CRAM_SEQ: u32 = CRAM_CIGAR | CRAM_BA | CRAM_BS | CRAM_RL | CRAM_AP | CRAM_BB;
const CRAM_QUAL: u32 = CRAM_CIGAR | CRAM_RL | CRAM_AP | CRAM_QS | CRAM_QQ;

/// cram_dependent_data_series' i_to_id: bit i of data_series is this data series.
const I_TO_ID: [usize; 28] = [
    DS_BF, DS_AP, DS_FP, DS_RL, DS_DL, DS_NF, DS_BA, DS_QS, DS_FC, DS_FN, DS_BS, DS_IN, DS_RG, DS_MQ, DS_TL, DS_RN, DS_NS, DS_NP,
    DS_TS, DS_MF, DS_CF, DS_RI, DS_RS, DS_PD, DS_HC, DS_SC, DS_BB, DS_QQ,
];

pub const SAM_QNAME: u32 = 0x1;
pub const SAM_FLAG: u32 = 0x2;
pub const SAM_RNAME: u32 = 0x4;
pub const SAM_POS: u32 = 0x8;
pub const SAM_MAPQ: u32 = 0x10;
pub const SAM_CIGAR: u32 = 0x20;
pub const SAM_RNEXT: u32 = 0x40;
pub const SAM_PNEXT: u32 = 0x80;
pub const SAM_TLEN: u32 = 0x100;
pub const SAM_SEQ: u32 = 0x200;
pub const SAM_QUAL: u32 = 0x400;
pub const SAM_AUX: u32 = 0x800;
pub const SAM_RGAUX: u32 = 0x1000;
pub const ALL_FIELDS: u32 = i32::MAX as u32;

const CRAM_FLAG_PRESERVE_QUAL_SCORES: i32 = 1 << 0;
const CRAM_FLAG_DETACHED: i32 = 1 << 1;
const CRAM_FLAG_MATE_DOWNSTREAM: i32 = 1 << 2;
const CRAM_FLAG_NO_SEQ: i32 = 1 << 3;
const CRAM_FLAG_EXPLICIT_TLEN: i32 = 1 << 4;
const CRAM_M_REVERSE: i32 = 1;
const CRAM_M_UNMAP: i32 = 2;
const BAM_FMREVERSE: i32 = 32;
const BAM_FMUNMAP: i32 = 8;

/// cram_block_compression_hdr
pub struct CompHdr {
    pub read_names_included: bool,
    pub ap_delta: bool,
    pub no_ref: bool,
    pub qs_seq_orient: bool,
    sub: [[u8; 4]; 5],
    /// TD: the tag lists, each a run of 3-byte keys
    tl: Vec<Vec<u8>>,
    codecs: Vec<Option<Codec>>,
    /// tag_encoding_map: (key, codec); a key given twice keeps its last codec, as map_find finds it first.
    tags: Vec<(i32, Codec)>,
    /// For each TL entry, the index in `tags` of each of its keys (None: no codec for it).
    tl_codec: Vec<Vec<Option<usize>>>,
}

impl CompHdr {
    /// The RI data series' one value where its codec is HUFFMAN with a single code (cram_filter_container's test
    /// for a multi-reference container that holds one reference only).
    pub fn ri_single(&self) -> Option<i64> {
        match self.codecs.get(DS_RI) {
            Some(Some(Codec::Huffman { codes })) if codes.len() == 1 => Some(codes[0].symbol()),
            _ => None,
        }
    }
}

fn ds_of(key: &[u8]) -> Option<(usize, Ty)> {
    Some(match key {
        b"BF" => (DS_BF, Ty::Int),
        b"CF" => (DS_CF, Ty::Int),
        b"RI" => (DS_RI, Ty::Int),
        b"RL" => (DS_RL, Ty::Int),
        b"AP" => (DS_AP, Ty::Int),
        b"RG" => (DS_RG, Ty::Int),
        b"MF" => (DS_MF, Ty::Int),
        b"NS" => (DS_NS, Ty::Int),
        b"NP" => (DS_NP, Ty::Int),
        b"TS" => (DS_TS, Ty::Int),
        b"NF" => (DS_NF, Ty::Int),
        b"TC" => (DS_TC, Ty::Byte),
        b"TN" => (DS_TN, Ty::Int),
        b"FN" => (DS_FN, Ty::Int),
        b"FC" => (DS_FC, Ty::Byte),
        b"FP" => (DS_FP, Ty::Int),
        b"BS" => (DS_BS, Ty::Byte),
        b"IN" => (DS_IN, Ty::ByteArray),
        b"SC" => (DS_SC, Ty::ByteArray),
        b"DL" => (DS_DL, Ty::Int),
        b"BA" => (DS_BA, Ty::Byte),
        b"BB" => (DS_BB, Ty::ByteArray),
        b"RS" => (DS_RS, Ty::Int),
        b"PD" => (DS_PD, Ty::Int),
        b"HC" => (DS_HC, Ty::Int),
        b"MQ" => (DS_MQ, Ty::Int),
        b"RN" => (DS_RN, Ty::ByteArrayBlock),
        b"QS" => (DS_QS, Ty::Byte),
        b"QQ" => (DS_QQ, Ty::ByteArray),
        b"TL" => (DS_TL, Ty::Int),
        _ => return None,
    })
}

/// cram_decode_compression_header (CRAM 2.0 onwards; the block already read).
pub fn decode_comp_hdr(b: &mut Block, major: u8) -> Option<CompHdr> {
    if b.method != super::io::RAW && b.uncompress().is_err() {
        return None;
    }
    let d = &b.data[..(b.uncomp_size.max(0) as usize).min(b.data.len())];
    let mut h = CompHdr {
        read_names_included: false,
        ap_delta: true,
        no_ref: false,
        qs_seq_orient: true,
        sub: [*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"],
        tl: Vec::new(),
        codecs: (0..DS_END).map(|_| None).collect(),
        tags: Vec::new(),
        tl_codec: Vec::new(),
    };
    let errc = std::cell::Cell::new(false);
    let mut cp = 0usize;
    let g = |cp: &mut usize| -> i32 {
        itf8_get(d, cp).unwrap_or_else(|| {
            errc.set(true);
            0
        })
    };
    // Preservation map
    let map_size = g(&mut cp);
    let start = cp;
    let map_count = g(&mut cp);
    for _ in 0..map_count.max(0) {
        if d.len() < cp + 3 {
            return None;
        }
        let k = [d[cp], d[cp + 1]];
        cp += 2;
        match &k {
            b"MI" | b"UI" | b"PI" => cp += 1,
            b"RN" => {
                h.read_names_included = d[cp] != 0;
                cp += 1;
            }
            b"AP" => {
                h.ap_delta = d[cp] != 0;
                cp += 1;
            }
            b"RR" => {
                h.no_ref = d[cp] == 0;
                cp += 1;
            }
            b"QO" => {
                h.qs_seq_orient = d[cp] != 0;
                cp += 1;
            }
            b"SM" => {
                if d.len() < cp + 5 {
                    return None;
                }
                let order: [[u8; 4]; 5] = [*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"];
                for r in 0..5 {
                    let x = d[cp + r];
                    for (j, &c) in order[r].iter().enumerate() {
                        h.sub[r][((x >> (6 - 2 * j)) & 3) as usize] = c;
                    }
                }
                cp += 5;
            }
            b"TD" => {
                // cram_decode_TD
                let mut q = cp;
                let blk_size = itf8_get(d, &mut q).unwrap_or(-1);
                if blk_size == 0 {
                    h.tl.clear();
                    cp = q;
                } else {
                    if blk_size < 0 || d.len() - q < blk_size as usize {
                        return None;
                    }
                    let mut td = d[q..q + blk_size as usize].to_vec();
                    cp = q + blk_size as usize;
                    if td.last() != Some(&0) {
                        td.push(0);
                    }
                    let mut tl = Vec::new();
                    let mut i = 0;
                    while i < td.len() {
                        let s = i;
                        while td[i] != 0 {
                            i += 1;
                        }
                        tl.push(td[s..i].to_vec());
                        i += 1;
                    }
                    h.tl = tl;
                }
            }
            _ => {
                hts_warn!("[W::cram_decode_compression_header] Unrecognised preservation map key {}{}", k[0] as char, k[1] as char);
                cp += 1;
            }
        }
    }
    if cp - start != map_size as usize {
        return None;
    }
    // Record encoding map
    let map_size = g(&mut cp);
    let start = cp;
    let map_count = g(&mut cp);
    for _ in 0..map_count.max(0) {
        if d.len() < cp + 4 {
            return None;
        }
        let key = [d[cp], d[cp + 1]];
        cp += 2;
        let encoding = g(&mut cp);
        let size = g(&mut cp);
        if encoding == 0 {
            continue;
        }
        if size < 0 || d.len() - cp < size as usize {
            return None;
        }
        match ds_of(&key) {
            Some((ds, ty)) => {
                if h.codecs[ds].is_some() {
                    hts_warn!("[W::cram_decode_compression_header] Codec for key {}{} defined more than once", key[0] as char, key[1] as char);
                }
                h.codecs[ds] = Some(decoder_init(encoding, &d[cp..cp + size as usize], ty, major)?);
            }
            None => {
                if &key != b"TM" && &key != b"TV" {
                    // "%.2s": the key's raw bytes, up to a NUL.
                    if crate::hts::log_enabled(3) {
                        let n = key.iter().position(|&c| c == 0).unwrap_or(2);
                        let mut m = b"[W::cram_decode_compression_header] Unrecognised key: ".to_vec();
                        m.extend_from_slice(&key[..n]);
                        m.push(b'\n');
                        let _ = std::io::Write::write_all(&mut std::io::stderr(), &m);
                    }
                }
            }
        }
        cp += size as usize;
    }
    if cp - start != map_size as usize {
        return None;
    }
    // Tag encoding map
    let map_size = g(&mut cp);
    let start = cp;
    let map_count = g(&mut cp);
    for _ in 0..map_count.max(0) {
        if d.len() < cp + 6 {
            return None;
        }
        let key = g(&mut cp);
        let encoding = g(&mut cp);
        let size = g(&mut cp);
        if size < 0 || d.len() - cp < size as usize {
            return None;
        }
        let c = decoder_init(encoding, &d[cp..cp + size as usize], Ty::ByteArrayBlock, major)?;
        cp += size as usize;
        match h.tags.iter_mut().find(|(k, _)| *k == key) {
            Some(e) => e.1 = c,
            None => h.tags.push((key, c)),
        }
    }
    if errc.get() || cp - start != map_size as usize {
        return None;
    }
    let ix: HashMap<i32, usize> = h.tags.iter().enumerate().map(|(i, (k, _))| (*k, i)).collect();
    h.tl_codec = h
        .tl
        .iter()
        .map(|tn| tn.chunks(3).filter(|k| k.len() == 3).map(|k| ix.get(&((k[0] as i32) << 16 | (k[1] as i32) << 8 | k[2] as i32)).copied()).collect())
        .collect();
    Some(h)
}

/// cram_block_slice_hdr
pub struct SliceHdr {
    #[allow(dead_code)]
    pub content_type: u8,
    pub ref_seq_id: i32,
    pub ref_seq_start: i64,
    pub ref_seq_span: i64,
    pub num_records: i32,
    pub record_counter: i64,
    pub num_blocks: i32,
    pub ref_base_id: i32,
    pub md5: [u8; 16],
}

/// cram_decode_slice_header
pub(crate) fn decode_slice_hdr(b: &mut Block, major: u8) -> Option<SliceHdr> {
    if b.method != super::io::RAW && b.uncompress().is_err() {
        return None;
    }
    if b.content_type != MAPPED_SLICE && b.content_type != UNMAPPED_SLICE {
        return None;
    }
    let d = &b.data[..(b.uncomp_size.max(0) as usize).min(b.data.len())];
    let errc = std::cell::Cell::new(false);
    let mut cp = 0;
    let g = |cp: &mut usize| -> i32 {
        itf8_get(d, cp).unwrap_or_else(|| {
            errc.set(true);
            0
        })
    };
    let mut h = SliceHdr {
        content_type: b.content_type,
        ref_seq_id: 0,
        ref_seq_start: 0,
        ref_seq_span: 0,
        num_records: 0,
        record_counter: 0,
        num_blocks: 0,
        ref_base_id: 0,
        md5: [0; 16],
    };
    if b.content_type == MAPPED_SLICE {
        h.ref_seq_id = g(&mut cp);
        h.ref_seq_start = g(&mut cp) as i64;
        h.ref_seq_span = g(&mut cp) as i64;
        if h.ref_seq_start < 0 || h.ref_seq_span < 0 {
            hts_err!("[E::cram_decode_slice_header] Negative values not permitted for header sequence start or span fields");
            return None;
        }
    }
    h.num_records = g(&mut cp);
    if major == 2 {
        h.record_counter = g(&mut cp) as i64;
    } else if major >= 3 {
        h.record_counter = ltf8_get(d, &mut cp).unwrap_or_else(|| {
            errc.set(true);
            0
        });
    }
    h.num_blocks = g(&mut cp);
    let n_ids = g(&mut cp);
    if !(1..10000).contains(&n_ids) || !(1..10000).contains(&h.num_blocks) {
        return None;
    }
    for _ in 0..n_ids {
        g(&mut cp);
    }
    if errc.get() {
        return None;
    }
    if b.content_type == MAPPED_SLICE {
        h.ref_base_id = g(&mut cp);
    }
    if major != 1 {
        if d.len() < cp + 16 {
            return None;
        }
        h.md5.copy_from_slice(&d[cp..cp + 16]);
    }
    if errc.get() { None } else { Some(h) }
}

/// The records of a slice converted to BAM (s->bl): their core fields, and their data one after the other.
#[derive(Default)]
pub struct Packed {
    cores: Vec<Core>,
    data: Vec<u8>,
}

#[derive(Clone, Copy)]
pub struct Core {
    tid: i32,
    pos: i64,
    bin: u16,
    qual: u8,
    l_qname: u16,
    l_extranul: u8,
    flag: u16,
    n_cigar: u32,
    l_qseq: i32,
    mtid: i32,
    mpos: i64,
    isize: i64,
    end: usize,
}

impl Packed {
    pub fn clear(&mut self) {
        self.cores.clear();
        self.data.clear();
    }

    fn push(&mut self, b: &Record) {
        self.data.extend_from_slice(&b.data);
        self.cores.push(Core {
            tid: b.tid,
            pos: b.pos,
            bin: b.bin,
            qual: b.qual,
            l_qname: b.l_qname,
            l_extranul: b.l_extranul,
            flag: b.flag,
            n_cigar: b.n_cigar,
            l_qseq: b.l_qseq,
            mtid: b.mtid,
            mpos: b.mpos,
            isize: b.isize,
            end: self.data.len(),
        });
    }

    /// Record i into b (cram_get_bam_seq's copy out of s->bl).
    pub fn get(&self, i: usize, b: &mut Record) {
        let c = &self.cores[i];
        let start = if i == 0 { 0 } else { self.cores[i - 1].end };
        c.set(b);
        b.data.clear();
        b.data.extend_from_slice(&self.data[start..c.end]);
    }
}

impl Core {
    fn set(&self, b: &mut Record) {
        b.tid = self.tid;
        b.pos = self.pos;
        b.bin = self.bin;
        b.qual = self.qual;
        b.l_qname = self.l_qname;
        b.l_extranul = self.l_extranul;
        b.flag = self.flag;
        b.n_cigar = self.n_cigar;
        b.l_qseq = self.l_qseq;
        b.mtid = self.mtid;
        b.mpos = self.mpos;
        b.isize = self.isize;
    }
}

/// What bam_prep found: the name's length and padding, the reference length, the sequence and the RG tag's size.
struct Prep {
    nl: usize,
    nuls: usize,
    rlen: i64,
    seq_o: usize,
    l_seq: usize,
    rg_len: usize,
}

/// seq_nt16 of each pair of bases, two to a byte, into `out` (zeroed; bases missing from `seq` stay 0).
fn pack_seq(seq: &[u8], out: &mut [u8]) {
    let nt = |c: u8| crate::samin::nt16(c);
    let mut pairs = seq.chunks_exact(2);
    for (o, p) in out.iter_mut().zip(&mut pairs) {
        *o = (nt(p[0]) << 4) | nt(p[1]);
    }
    if let [c] = pairs.remainder() {
        out[seq.len() / 2] = nt(*c) << 4;
    }
}

/// cram_record
#[derive(Clone, Copy, Default)]
pub struct CRec {
    pub ref_id: i32,
    pub flags: i32,
    pub cram_flags: i32,
    pub len: i32,
    pub apos: i64,
    pub rg: i32,
    name: u32,
    name_len: i32,
    pub mate_line: i32,
    mate_ref_id: i32,
    mate_pos: i64,
    tlen: i64,
    explicit_tlen: i64,
    aux: u32,
    aux_size: u32,
    seq: u32,
    qual: u32,
    cigar: u32,
    ncigar: i32,
    pub aend: i64,
    mqual: i32,
    mate_flags: i32,
    has_cg: i32,
}

/// A reference sequence as the slice sees it: data[off + k] is the base at 1-based position ref_start + k.
#[derive(Clone)]
struct RefView {
    data: Arc<Vec<u8>>,
    off: i64,
}

impl RefView {
    /// s->ref[k]
    #[inline]
    fn at(&self, k: i64) -> u8 {
        let i = self.off + k;
        if i < 0 { 0 } else { *self.data.get(i as usize).unwrap_or(&0) }
    }

    fn slice(&self, k: i64, n: i64) -> &[u8] {
        let i = (self.off + k).max(0) as usize;
        let e = (i + n.max(0) as usize).min(self.data.len());
        &self.data[i.min(e)..e]
    }
}

/// cram_slice
pub struct Slice {
    pub hdr: SliceHdr,
    blocks: Blocks,
    pub crecs: Vec<CRec>,
    cigar: Vec<u32>,
    seqs: Vec<u8>,
    quals: Vec<u8>,
    names: Vec<u8>,
    aux: Vec<u8>,
    last_apos: i64,
    pub curr_rec: usize,
    pub max_rec: usize,
    pub slice_num: i32,
    data_series: u32,
    decode_md: i32,
    refv: Option<RefView>,
    ref_start: i64,
    ref_end: i64,
}

/// cram_read_slice
pub fn read_slice(inp: &mut Input, major: u8, decode_md: i32) -> Option<Slice> {
    let mut hb = Block::read(inp, major)?;
    if hb.content_type != MAPPED_SLICE && hb.content_type != UNMAPPED_SLICE {
        hts_err!("[E::cram_read_slice] Unexpected block of type {}", content_type_name(hb.content_type));
        return None;
    }
    let hdr = decode_slice_hdr(&mut hb, major)?;
    if hdr.num_blocks < 1 {
        hts_err!("[E::cram_read_slice] Slice does not include any data blocks");
        return None;
    }
    let mut blocks = Vec::with_capacity(hdr.num_blocks as usize);
    for _ in 0..hdr.num_blocks {
        blocks.push(Block::read(inp, major)?);
    }
    let last_apos = hdr.ref_seq_start;
    Some(Slice {
        hdr,
        blocks: Blocks::new(blocks),
        crecs: Vec::new(),
        cigar: Vec::new(),
        seqs: Vec::new(),
        quals: Vec::new(),
        names: Vec::new(),
        aux: Vec::new(),
        last_apos,
        curr_rec: 0,
        max_rec: 0,
        slice_num: 0,
        data_series: 0,
        decode_md,
        refv: None,
        ref_start: 0,
        ref_end: 0,
    })
}

fn content_type_name(t: u8) -> &'static str {
    match t {
        0 => "FILE_HEADER",
        1 => "COMPRESSION_HEADER",
        2 => "MAPPED_SLICE",
        3 => "UNMAPPED_SLICE",
        4 => "EXTERNAL",
        5 => "CORE",
        _ => "UNKNOWN",
    }
}

/// What the decoder needs from the file handle and its header.
pub struct Ctx<'a> {
    pub major: u8,
    pub required_fields: u32,
    pub ref_lens: &'a [i64],
    pub ref_names: &'a [Vec<u8>],
    pub rg_names: &'a [Vec<u8>],
    pub refs: &'a Refs,
    pub range_refid: i32,
    pub unsorted: &'a mut bool,
    pub ignore_md5: bool,
}

/// cram_dependent_data_series: which data series to decode, and the blocks they need uncompressed.
fn dependent_data_series(rf: u32, hdr: &CompHdr, s: &mut Slice) -> Result<(), ()> {
    if rf != 0 && rf != ALL_FIELDS {
        let mut ds = 0u32;
        if rf & SAM_QNAME != 0 {
            ds |= CRAM_RN;
        }
        if rf & SAM_FLAG != 0 {
            ds |= CRAM_BF;
        }
        if rf & SAM_RNAME != 0 {
            ds |= CRAM_RI | CRAM_BF;
        }
        if rf & SAM_POS != 0 {
            ds |= CRAM_AP | CRAM_BF;
        }
        if rf & SAM_MAPQ != 0 {
            ds |= CRAM_MQ;
        }
        if rf & SAM_CIGAR != 0 {
            ds |= CRAM_CIGAR;
        }
        if rf & SAM_RNEXT != 0 {
            ds |= CRAM_CF | CRAM_NF | CRAM_RI | CRAM_NS | CRAM_BF;
        }
        if rf & SAM_PNEXT != 0 {
            ds |= CRAM_CF | CRAM_NF | CRAM_AP | CRAM_NP | CRAM_BF;
        }
        if rf & SAM_TLEN != 0 {
            ds |= CRAM_CF | CRAM_NF | CRAM_AP | CRAM_TS | CRAM_BF | CRAM_MF | CRAM_RI | CRAM_CIGAR;
        }
        if rf & SAM_SEQ != 0 {
            ds |= CRAM_SEQ;
        }
        if rf & SAM_AUX == 0 {
            s.decode_md = 0;
        }
        if rf & SAM_QUAL != 0 {
            ds |= CRAM_QUAL;
        }
        if rf & SAM_AUX != 0 {
            ds |= CRAM_RG | CRAM_TL | CRAM_AUX;
        }
        if rf & SAM_RGAUX != 0 {
            ds |= CRAM_RG | CRAM_BF;
        }
        s.data_series = ds;
        s.blocks.b[0].uncompress()?;
    } else {
        s.data_series = CRAM_ALL;
        for b in s.blocks.b.iter_mut() {
            b.uncompress()?;
        }
        return Ok(());
    }
    let nb = s.blocks.b.len();
    let mut used = vec![false; nb];
    let mut core_used = false;
    let ids = |c: &Codec| {
        let (a, b) = c.to_id();
        if b == -2 || a == b { vec![a] } else { vec![a, b] }
    };
    loop {
        let ds = &mut s.data_series;
        for (cond, add) in [
            (CRAM_RS, CRAM_FC | CRAM_FP),
            (CRAM_PD, CRAM_FC | CRAM_FP),
            (CRAM_HC, CRAM_FC | CRAM_FP),
            (CRAM_QS, CRAM_FC | CRAM_FP),
            (CRAM_IN, CRAM_FC | CRAM_FP),
            (CRAM_SC, CRAM_FC | CRAM_FP),
            (CRAM_BS, CRAM_FC | CRAM_FP),
            (CRAM_DL, CRAM_FC | CRAM_FP),
            (CRAM_BA, CRAM_FC | CRAM_FP),
            (CRAM_BB, CRAM_FC | CRAM_FP),
            (CRAM_QQ, CRAM_FC | CRAM_FP),
        ] {
            if *ds & cond != 0 {
                *ds |= add;
            }
        }
        if *ds & (CRAM_SEQ | CRAM_CIGAR) != 0 {
            *ds |= CRAM_RL;
        }
        if *ds & CRAM_FP != 0 {
            *ds |= CRAM_FC;
        }
        if *ds & CRAM_FC != 0 {
            *ds |= CRAM_FN;
        }
        if *ds & CRAM_AUX != 0 {
            *ds |= CRAM_TL;
        }
        if *ds & CRAM_MF != 0 {
            *ds |= CRAM_CF;
        }
        if *ds & CRAM_MQ != 0 {
            *ds |= CRAM_BF;
        }
        if *ds & CRAM_BS != 0 {
            *ds |= CRAM_RI;
        }
        if *ds & (CRAM_MF | CRAM_NS | CRAM_NP | CRAM_TS | CRAM_NF) != 0 {
            *ds |= CRAM_CF;
        }
        if !hdr.read_names_included && *ds & CRAM_RN != 0 {
            *ds |= CRAM_CF | CRAM_NF;
        }
        if *ds & (CRAM_BA | CRAM_QS | CRAM_BB | CRAM_QQ) != 0 {
            *ds |= CRAM_BF | CRAM_CF | CRAM_RL;
        }
        if *ds & CRAM_FN != 0 {
            *ds |= CRAM_SC | CRAM_IN | CRAM_BB;
        }
        let orig = *ds;
        let mark = |id: i32, used: &mut Vec<bool>, blocks: &mut Blocks, core_used: &mut bool| -> Result<(), ()> {
            match id {
                -2 => {}
                -1 => *core_used = true,
                _ => {
                    for j in 0..blocks.b.len() {
                        if blocks.b[j].content_type == EXTERNAL && blocks.b[j].content_id == id {
                            used[j] = true;
                            blocks.b[j].uncompress()?;
                        }
                    }
                }
            }
            Ok(())
        };
        for (i, &dsid) in I_TO_ID.iter().enumerate() {
            if s.data_series & (1 << i) == 0 {
                continue;
            }
            let Some(c) = hdr.codecs[dsid].as_ref() else { continue };
            for id in ids(c) {
                mark(id, &mut used, &mut s.blocks, &mut core_used)?;
            }
        }
        if rf & SAM_AUX != 0 || s.data_series & CRAM_AUX != 0 {
            for (_, c) in hdr.tags.iter() {
                for id in ids(c) {
                    mark(id, &mut used, &mut s.blocks, &mut core_used)?;
                }
            }
        }
        let is_used = |id: i32, used: &Vec<bool>, blocks: &Blocks| -> bool {
            match id {
                -2 => false,
                -1 => core_used,
                _ => (0..blocks.b.len()).any(|j| blocks.b[j].content_type == EXTERNAL && blocks.b[j].content_id == id && used[j]),
            }
        };
        for (i, &dsid) in I_TO_ID.iter().enumerate() {
            let Some(c) = hdr.codecs[dsid].as_ref() else { continue };
            for id in ids(c) {
                if is_used(id, &used, &s.blocks) {
                    s.data_series |= 1 << i;
                }
            }
        }
        for (_, c) in hdr.tags.iter() {
            for id in ids(c) {
                if id == -1 || is_used(id, &used, &s.blocks) {
                    s.data_series |= CRAM_AUX;
                }
            }
        }
        if orig == s.data_series {
            break;
        }
    }
    let _ = nb;
    Ok(())
}

/// block_append_uint / append_uint32
#[inline]
fn put_uint(v: &mut Vec<u8>, i: u32) {
    let mut buf = itoa_buf();
    let s = fmt_u32(&mut buf, i);
    v.extend_from_slice(s);
}

fn itoa_buf() -> [u8; 10] {
    [0; 10]
}

fn fmt_u32(buf: &mut [u8; 10], mut i: u32) -> &[u8] {
    let mut p = 10;
    loop {
        p -= 1;
        buf[p] = b'0' + (i % 10) as u8;
        i /= 10;
        if i == 0 {
            break;
        }
    }
    &buf[p..]
}

const L1: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// The container data the slice decoder needs.
pub struct ContInfo<'a> {
    pub comp: &'a CompHdr,
    pub ref_seq_start: i64,
    pub unsorted: &'a mut bool,
}

impl Slice {
    /// cram_decode_slice
    pub fn decode(&mut self, ctx: &mut Ctx, c: &mut ContInfo) -> Result<(), ()> {
        let ch = c.comp;
        dependent_data_series(ctx.required_fields, ch, self)?;
        let ds = self.data_series;
        // cram_decode_estimate_sizes: room for the qualities (and bases) of the slice up front.
        // Without SEQ and QUAL in the required fields no record's bases or qualities are read back (cram_to_bam gives
        // l_seq 0), so all records decode theirs into one scratch area at the start of the buffers instead of each
        // having its own. Only their lengths matter there: the writes are bounded the same way.
        let scratch = ctx.required_fields & (SAM_SEQ | SAM_QUAL) == 0;
        if ds & CRAM_RL != 0
            && !scratch
            && let Some(Codec::External { id, .. }) = ch.codecs[DS_QS].as_ref()
            && let Some(bi) = self.blocks.by_id(*id)
        {
            let q = self.blocks.b[bi].uncomp_size.max(0) as usize;
            self.seqs.reserve(q + 1);
            self.quals.reserve(q + 1);
        }
        let nrg = ctx.rg_names.len();
        let unknown_rg: i32 = if nrg > 0 && ctx.rg_names[nrg - 1] == b"UNKNOWN" { nrg as i32 - 1 } else { -1 };
        if self.blocks.b[0].content_type != CORE {
            return Err(());
        }
        self.blocks.b[0].bit = 7;
        let nrec = self.hdr.num_records.max(0) as usize;
        // Filled in record order (pushed: a zeroed array of them costs as much as the decoding here).
        self.crecs = Vec::with_capacity(nrec);
        let ref_id = self.hdr.ref_seq_id;
        let embed_ref = self.hdr.ref_base_id >= 0;
        let rf = ctx.required_fields;
        if ref_id >= 0 {
            if embed_ref {
                let Some(bi) = self.blocks.by_id(self.hdr.ref_base_id) else { return Err(()) };
                self.blocks.b[bi].uncompress()?;
                let b = &self.blocks.b[bi];
                self.refv = Some(RefView { data: Arc::new(b.data[..(b.uncomp_size.max(0) as usize).min(b.data.len())].to_vec()), off: 0 });
                self.ref_start = self.hdr.ref_seq_start;
                self.ref_end = self.hdr.ref_seq_start + self.hdr.ref_seq_span - 1;
                if self.hdr.ref_seq_span > b.uncomp_size as i64 {
                    hts_err!("[E::cram_decode_slice] Embedded reference is too small at #{}:{}-{}", ref_id, self.ref_start, self.ref_end);
                    return Err(());
                }
            } else if !ch.no_ref {
                if rf & SAM_SEQ != 0 {
                    let start = self.hdr.ref_seq_start;
                    if start >= 1 {
                        self.refv = ctx.refs.get(ref_id).map(|d| RefView { data: d, off: start - 1 });
                    }
                }
                self.ref_start = self.hdr.ref_seq_start;
                self.ref_end = self.hdr.ref_seq_start + self.hdr.ref_seq_span - 1;
                if self.ref_start < 0 {
                    hts_warn!("[W::cram_decode_slice] Slice starts before base 1 at #{}:{}-{}", ref_id, self.hdr.ref_seq_start, self.hdr.ref_seq_start + self.hdr.ref_seq_span - 1);
                    self.ref_start = 0;
                }
                if rf & SAM_SEQ != 0 && (ref_id as usize) < ctx.refs.nref() {
                    let l = ctx.refs.length(ref_id);
                    if self.ref_end > l {
                        self.ref_end = l;
                    }
                }
            }
        }
        if rf & SAM_SEQ != 0 && self.refv.is_none() && self.hdr.ref_seq_id >= 0 && !ch.no_ref {
            let mut m = b"Unable to fetch reference ".to_vec();
            m.extend_from_slice(ctx.refs.name(ref_id).unwrap_or(b"unknown"));
            m.extend_from_slice(
                format!(":{}-{}", self.hdr.ref_seq_start, self.hdr.ref_seq_start + self.hdr.ref_seq_span - 1).as_bytes(),
            );
            crate::hrecs::log_error_bytes("cram_decode_slice", &m);
            return Err(());
        }
        if ctx.major != 1 && rf & SAM_SEQ != 0 && self.hdr.ref_seq_id >= 0 && !ctx.ignore_md5 && self.hdr.md5 != [0u8; 16] {
            let mut digest: Option<[u8; 16]> = None;
            if let Some(rv) = self.refv.as_ref() {
                let start = if self.hdr.ref_seq_start >= self.ref_start {
                    self.hdr.ref_seq_start - self.ref_start
                } else {
                    hts_warn!("[W::cram_decode_slice] Slice starts before base 1 at #{}:{}-{}", ref_id, self.ref_start, self.ref_end);
                    0
                };
                let mut len = if self.hdr.ref_seq_span <= self.ref_end - self.ref_start + 1 {
                    self.hdr.ref_seq_span
                } else {
                    hts_warn!("[W::cram_decode_slice] Slice ends beyond reference end at #{}:{}-{}", ref_id, self.ref_start, self.ref_end);
                    self.ref_end - self.ref_start + 1
                };
                if start + len > self.ref_end - self.ref_start + 1 {
                    len = self.ref_end - self.ref_start + 1 - start;
                }
                digest = Some(super::md5::md5(if len >= 0 { rv.slice(start, len) } else { &[] }));
            } else if self.hdr.ref_base_id >= 0
                && let Some(bi) = self.blocks.by_id(self.hdr.ref_base_id)
            {
                let b = &self.blocks.b[bi];
                digest = Some(super::md5::md5(&b.data[..(b.uncomp_size.max(0) as usize).min(b.data.len())]));
            }
            if !ch.no_ref && ((self.refv.is_none() && self.hdr.ref_base_id < 0) || digest != Some(self.hdr.md5)) {
                let rname = ctx.ref_names.get(ref_id as usize).map(|n| String::from_utf8_lossy(n).into_owned()).unwrap_or_else(|| "?".into());
                let hex = |d: &[u8]| d.iter().map(|b| format!("{b:02x}")).collect::<String>();
                hts_err!("[E::cram_decode_slice] MD5 checksum reference mismatch at {}:{}-{}", rname, self.ref_start, self.ref_end);
                hts_err!("[E::cram_decode_slice] CRAM  : {}", hex(&self.hdr.md5));
                hts_err!("[E::cram_decode_slice] Ref   : {}", hex(&digest.unwrap_or([0; 16])));
                hts_err!("[E::cram_decode_slice] Please check the reference given is correct");
                return Err(());
            }
        }

        let mut last_ref_id = -9;
        let codecs = &ch.codecs;
        let cdc = |d: usize| codecs[d].as_ref().ok_or(());
        for rec in 0..nrec {
            let mut cr = CRec::default();
            let bf;
            if ds & CRAM_BF != 0 {
                let v = cdc(DS_BF)?.dec_int(&mut self.blocks)?;
                if !(0..0x1000).contains(&v) {
                    return Err(());
                }
                bf = v;
                cr.flags = bf;
            } else {
                bf = 4;
                cr.flags = 4;
            }
            let cf: i32;
            if ds & CRAM_CF != 0 {
                cr.cram_flags = cdc(DS_CF)?.dec_int(&mut self.blocks)?;
                cf = cr.cram_flags & 0xff;
            } else {
                cr.cram_flags = 0;
                cf = 0;
            }
            if ctx.major != 1 && ref_id == -2 {
                if ds & CRAM_RI != 0 {
                    cr.ref_id = cdc(DS_RI)?.dec_int(&mut self.blocks)?;
                    if cr.ref_id < -1 || cr.ref_id >= ctx.ref_lens.len() as i32 {
                        hts_err!("[E::cram_decode_slice] Requested unknown reference ID {}", cr.ref_id);
                        return Err(());
                    }
                    if rf & (SAM_SEQ | SAM_TLEN) != 0 && cr.ref_id >= 0 && cr.ref_id != last_ref_id {
                        if !ch.no_ref {
                            let need_ref = ctx.range_refid == -2 || cr.ref_id == ctx.range_refid;
                            if need_ref {
                                match ctx.refs.get(cr.ref_id) {
                                    Some(d) => self.refv = Some(RefView { data: d, off: 0 }),
                                    None => return Err(()),
                                }
                            } else {
                                self.refv = None;
                            }
                        }
                        self.ref_start = 1;
                        self.ref_end = ctx.refs.length(cr.ref_id);
                        last_ref_id = cr.ref_id;
                    }
                } else {
                    cr.ref_id = -1;
                }
            } else {
                cr.ref_id = ref_id;
            }
            if cr.ref_id < -1 || cr.ref_id >= ctx.ref_lens.len() as i32 {
                hts_err!("[E::cram_decode_slice] Requested unknown reference ID {}", cr.ref_id);
                return Err(());
            }
            if ds & CRAM_RL != 0 {
                cr.len = cdc(DS_RL)?.dec_int(&mut self.blocks)?;
                if cr.len < 0 {
                    hts_err!("[E::cram_decode_slice] Read has negative length");
                    return Err(());
                }
            }
            if ds & CRAM_AP != 0 {
                let v = cdc(DS_AP)?.dec_int(&mut self.blocks)?;
                cr.apos = v as i64;
                if ch.ap_delta {
                    if cr.apos < 0 && !*c.unsorted {
                        *c.unsorted = true;
                        *ctx.unsorted = true;
                    }
                    cr.apos += self.last_apos;
                }
                self.last_apos = cr.apos;
                if self.hdr.ref_seq_id >= 0 && cr.apos < self.hdr.ref_seq_start {
                    return Err(());
                }
            } else {
                cr.apos = c.ref_seq_start;
            }
            if ds & CRAM_RG != 0 {
                cr.rg = cdc(DS_RG)?.dec_int(&mut self.blocks)?;
                if cr.rg == unknown_rg {
                    cr.rg = -1;
                }
            } else {
                cr.rg = -1;
            }
            cr.name_len = 0;
            if ch.read_names_included {
                cr.name = self.names.len() as u32;
                if ds & CRAM_RN != 0 {
                    let n = cdc(DS_RN)?.dec_block(&mut self.blocks, &mut self.names, 1)?;
                    if n > 254 {
                        hts_err!("[E::cram_decode_slice] Read name too long");
                        return Err(());
                    }
                    cr.name_len = n;
                }
            }
            cr.mate_pos = 0;
            cr.mate_line = -1;
            cr.mate_ref_id = -1;
            cr.explicit_tlen = i64::MIN;
            if ds & CRAM_CF != 0 && cf & CRAM_FLAG_DETACHED != 0 {
                cr.mate_flags = if ds & CRAM_MF != 0 { cdc(DS_MF)?.dec_int(&mut self.blocks)? } else { 0 };
                if !ch.read_names_included {
                    cr.name = self.names.len() as u32;
                    if ds & CRAM_RN != 0 {
                        let n = cdc(DS_RN)?.dec_block(&mut self.blocks, &mut self.names, 1)?;
                        if n > 254 {
                            hts_err!("[E::cram_decode_slice] Read name too long");
                            return Err(());
                        }
                        cr.name_len = n;
                    }
                }
                if ds & CRAM_NS != 0 {
                    cr.mate_ref_id = cdc(DS_NS)?.dec_int(&mut self.blocks)?;
                    if cr.mate_ref_id < -1 || cr.mate_ref_id >= ctx.ref_lens.len() as i32 {
                        hts_err!("[E::cram_decode_slice] Requested unknown mate reference ID {}", cr.mate_ref_id);
                        return Err(());
                    }
                }
                if ds & CRAM_NP != 0 {
                    cr.mate_pos = cdc(DS_NP)?.dec_int(&mut self.blocks)? as i64;
                }
                if ds & CRAM_TS != 0 {
                    cr.tlen = cdc(DS_TS)?.dec_int(&mut self.blocks)? as i64;
                } else {
                    cr.tlen = i64::MIN;
                }
            } else if ds & CRAM_CF != 0 && cf & CRAM_FLAG_MATE_DOWNSTREAM != 0 {
                if ds & CRAM_NF != 0 {
                    cr.mate_line = cdc(DS_NF)?.dec_int(&mut self.blocks)?;
                    cr.mate_line = cr.mate_line.wrapping_add(rec as i32 + 1);
                    cr.mate_ref_id = -1;
                    cr.tlen = i64::MIN;
                    cr.mate_pos = 0;
                } else {
                    cr.mate_flags = 0;
                    cr.tlen = i64::MIN;
                }
                if ds & CRAM_CF != 0 && cf & CRAM_FLAG_EXPLICIT_TLEN != 0 {
                    if ds & CRAM_TS != 0 {
                        cr.explicit_tlen = cdc(DS_TS)?.dec_int(&mut self.blocks)? as i64;
                    } else {
                        cr.mate_flags = 0;
                        cr.tlen = i64::MIN;
                    }
                }
            } else if ds & CRAM_CF != 0 && cf & CRAM_FLAG_EXPLICIT_TLEN != 0 {
                if ds & CRAM_TS != 0 {
                    cr.explicit_tlen = cdc(DS_TS)?.dec_int(&mut self.blocks)? as i64;
                } else {
                    cr.mate_flags = 0;
                    cr.tlen = i64::MIN;
                }
            } else {
                cr.mate_flags = 0;
                cr.tlen = i64::MIN;
            }

            // Auxiliary tags
            let mut has_md: i64 = 0;
            let mut has_nm: i64 = 0;
            cr.has_cg = -1;
            if ctx.major == 1 {
                return Err(());
            }
            self.decode_aux(ch, &mut cr, &mut has_md, &mut has_nm)?;

            if ds & CRAM_RL != 0 {
                let fill = if self.refv.is_none() { b'=' } else { 0 };
                if scratch {
                    cr.seq = 0;
                    cr.qual = 0;
                    if self.seqs.len() < cr.len as usize {
                        self.seqs.resize(cr.len as usize, fill);
                        self.quals.resize(cr.len as usize, 0);
                    }
                } else {
                    cr.seq = self.seqs.len() as u32;
                    self.seqs.resize(self.seqs.len() + cr.len as usize, fill);
                    cr.qual = self.quals.len() as u32;
                    self.quals.resize(self.quals.len() + cr.len as usize, 0);
                }
            }
            if bf & BAM_FUNMAP as i32 == 0 {
                if ds & CRAM_AP != 0 && cr.apos <= 0 {
                    hts_err!("[E::cram_decode_slice] Read has alignment position {} but no unmapped flag", cr.apos);
                    return Err(());
                }
                if ds & (CRAM_SEQ | CRAM_MQ) != 0 {
                    self.decode_seq(ctx, ch, &mut cr, cf, has_md, has_nm)?;
                } else {
                    cr.cigar = 0;
                    cr.ncigar = 0;
                    cr.aend = cr.apos;
                    cr.mqual = 0;
                }
            } else {
                cr.cigar = 0;
                cr.ncigar = 0;
                cr.aend = cr.apos;
                cr.mqual = 0;
                if ds & CRAM_BA != 0 && cr.len != 0 {
                    let o = cr.seq as usize;
                    let n = cr.len;
                    cdc(DS_BA)?.dec_chars(&mut self.blocks, Some(&mut self.seqs[o..o + n as usize]), n)?;
                }
                if ds & CRAM_CF != 0 && cf & CRAM_FLAG_PRESERVE_QUAL_SCORES != 0 {
                    if ds & CRAM_QS != 0 && cr.len >= 0 {
                        let o = cr.qual as usize;
                        let n = cr.len;
                        cdc(DS_QS)?.dec_chars(&mut self.blocks, Some(&mut self.quals[o..o + n as usize]), n)?;
                    }
                } else if ds & CRAM_RL != 0 {
                    let o = cr.qual as usize;
                    for q in &mut self.quals[o..o + cr.len as usize] {
                        *q = 255;
                    }
                }
            }
            if !ch.qs_seq_orient && ds & CRAM_QS != 0 && cr.flags & BAM_FREVERSE as i32 != 0 {
                let o = cr.qual as usize;
                self.quals[o..o + cr.len.max(0) as usize].reverse();
            }
            self.crecs.push(cr);
        }
        self.xref(rf)?;
        // The blocks are no longer needed.
        self.blocks = Blocks::new(Vec::new());
        Ok(())
    }

    /// cram_decode_aux (CRAM 2.0 onwards). has_md/has_nm: 0 absent, 1 verbatim, -pos a placeholder at pos.
    fn decode_aux(&mut self, ch: &CompHdr, cr: &mut CRec, has_md: &mut i64, has_nm: &mut i64) -> Result<(), ()> {
        let ds = self.data_series;
        cr.has_cg = 0;
        if ds & (CRAM_TL | CRAM_AUX) == 0 {
            cr.aux = 0;
            cr.aux_size = 0;
            return Ok(());
        }
        let tl = ch.codecs[DS_TL].as_ref().ok_or(())?.dec_int(&mut self.blocks)?;
        if tl < 0 || tl as usize >= ch.tl.len() {
            return Err(());
        }
        let tn = &ch.tl[tl as usize];
        let ntags = tn.len() / 3;
        cr.aux_size = 0;
        cr.aux = self.aux.len() as u32;
        if ds & CRAM_AUX == 0 {
            return Ok(());
        }
        for t in 0..ntags {
            let k = &tn[3 * t..3 * t + 3];
            if k[0] == b'M' && k[1] == b'D' {
                *has_md = (self.aux.len() as i64 + 3) * if k[2] == b'*' { -1 } else { 1 };
            }
            if k[0] == b'N' && k[1] == b'M' {
                *has_nm = (self.aux.len() as i64 + 3) * if k[2] == b'*' { -1 } else { 1 };
            }
            if k[0] == b'C' && k[1] == b'G' {
                cr.has_cg = 1;
            }
            let m = &ch.tags[ch.tl_codec[tl as usize][t].ok_or(())?].1;
            self.aux.extend_from_slice(k);
            let mut out_sz = 1;
            if m.kind() == E_BYTE_ARRAY_LEN || m.kind() == E_BYTE_ARRAY_STOP {
                out_sz *= aux_ele_size(k[2]);
            }
            let got = m.dec_block(&mut self.blocks, &mut self.aux, out_sz)?;
            cr.aux_size += got as u32 + 3;
            if k == b"cFC" && got == 1 {
                let cflag = *self.aux.last().unwrap();
                let n = self.aux.len() - (got as usize + 3);
                self.aux.truncate(n);
                cr.aux_size -= got as u32 + 3;
                if cflag & 1 != 0 && *has_md == 0 {
                    *has_md = 1;
                }
                if cflag & 2 != 0 && *has_nm == 0 {
                    *has_nm = 1;
                }
            }
            if self.aux.len() > 1 << 31 {
                hts_err!("[E::cram_decode_aux] CRAM->BAM aux block size overflow");
                return Err(());
            }
        }
        Ok(())
    }

    /// cram_decode_seq: sequence, CIGAR, MQ, the qualities, and MD/NM.
    fn decode_seq(&mut self, ctx: &mut Ctx, ch: &CompHdr, cr: &mut CRec, cf: i32, has_md: i64, has_nm: i64) -> Result<(), ()> {
        // The reference is lent out for the record rather than cloned: decoding threads would otherwise all bump one
        // shared reference count per record.
        let refv = self.refv.take();
        let r = self.decode_seq_ref(ctx, ch, cr, cf, has_md, has_nm, &refv);
        self.refv = refv;
        r
    }

    #[allow(clippy::too_many_arguments)]
    fn decode_seq_ref(&mut self, ctx: &mut Ctx, ch: &CompHdr, cr: &mut CRec, cf: i32, has_md: i64, mut has_nm: i64, refv: &Option<RefView>) -> Result<(), ()> {
        let ds = self.data_series;
        let codecs = &ch.codecs;
        let cdc = |d: usize| codecs[d].as_ref().ok_or(());
        let do_md = self.decode_md != 0;
        let have_ref = refv.is_some();
        let mut decode_md = have_ref && cr.ref_id >= 0 && ((do_md && has_md == 0) || has_md < 0);
        let mut decode_nm = have_ref && cr.ref_id >= 0 && ((do_md && has_nm == 0) || has_nm < 0);
        let len = cr.len.max(0) as usize;
        let seq_o = cr.seq as usize;
        let qual_o = cr.qual as usize;
        let mut nm: u32 = 0;
        let mut md_dist: i32 = 0;
        let mut orig_aux = 0usize;
        let ref_len = |id: i32| -> i64 { if id >= 0 { ctx.ref_lens[id as usize] } else { 0 } };
        let rlen_ref = ref_len(cr.ref_id);
        let rv = |k: i64| -> u8 { refv.as_ref().map_or(0, |r| r.at(k)) };
        let (ref_start, ref_end) = (self.ref_start, self.ref_end);

        if ds & CRAM_QS != 0 && cf & CRAM_FLAG_PRESERVE_QUAL_SCORES == 0 {
            for q in &mut self.quals[qual_o..qual_o + len] {
                *q = 255;
            }
        }
        if cr.cram_flags & CRAM_FLAG_NO_SEQ != 0 {
            decode_md = false;
            decode_nm = false;
        }
        if decode_md {
            orig_aux = self.aux.len();
            if has_md == 0 {
                self.aux.extend_from_slice(b"MDZ");
            }
        }
        let fnum = if ds & CRAM_FN != 0 { cdc(DS_FN)?.dec_int(&mut self.blocks)? } else { 0 };
        let mut ref_pos: i64 = cr.apos - 1;
        cr.cigar = self.cigar.len() as u32;
        let mut seq_pos: i32 = 1;
        let mut prev_pos: i32 = 0;
        let mut cig_len: u32 = 0;
        let mut cig_op: u32 = 0; // BAM_CMATCH
        macro_rules! flush_unless {
            ($op:expr) => {
                if cig_len != 0 && cig_op != $op {
                    self.cigar.push((cig_len << 4) + cig_op);
                    cig_len = 0;
                }
            };
        }
        macro_rules! beyond {
            () => {{
                hts_err!("[E::cram_decode_seq] CRAM CIGAR extends beyond slice reference extents");
                return Err(());
            }};
        }
        macro_rules! add_md_char {
            ($c:expr) => {
                if decode_md {
                    put_uint(&mut self.aux, md_dist as u32);
                    self.aux.push($c);
                    md_dist = 0;
                }
            };
        }
        if ds & (CRAM_FC | CRAM_FP) != 0 {
            if fnum != 0 {
                if ds & CRAM_FC != 0 && codecs[DS_FC].is_none() {
                    return Err(());
                }
                if ds & CRAM_FP != 0 && codecs[DS_FP].is_none() {
                    return Err(());
                }
            }
            let mut skip = false;
            for _ in 0..fnum {
                let mut op: u8 = 0;
                if ds & CRAM_FC != 0 {
                    let mut b = [0u8; 1];
                    cdc(DS_FC)?.dec_chars(&mut self.blocks, Some(&mut b), 1)?;
                    op = b[0];
                }
                if ds & CRAM_FP == 0 {
                    continue;
                }
                let mut pos = cdc(DS_FP)?.dec_int(&mut self.blocks)?;
                pos = pos.wrapping_add(prev_pos);
                if pos <= 0 {
                    hts_err!("[E::cram_decode_seq] Feature position {pos} before start of read");
                    return Err(());
                }
                if cr.len != 0 && pos > cr.len {
                    let valid_end = if matches!(op, b'N' | b'P' | b'H' | b'D') { cr.len + 1 } else { cr.len };
                    if pos > valid_end {
                        hts_err!("[E::cram_decode_seq] Feature position {pos} after end of read");
                        return Err(());
                    }
                }
                if pos > seq_pos {
                    if have_ref && cr.ref_id >= 0 {
                        if ref_pos + (pos - seq_pos) as i64 > rlen_ref {
                            let rlen = rlen_ref - ref_pos;
                            if rlen > 0 {
                                if ref_pos + rlen > ref_end {
                                    beyond!();
                                }
                                if cr.len != 0 {
                                    let src = refv.as_ref().unwrap().slice(ref_pos - ref_start + 1, rlen);
                                    let o = seq_o + seq_pos as usize - 1;
                                    self.seqs[o..o + src.len()].copy_from_slice(src);
                                    let extra = (pos - seq_pos) as i64 - rlen;
                                    if extra > 0 {
                                        for b in &mut self.seqs[o + rlen as usize..o + rlen as usize + extra as usize] {
                                            *b = b'N';
                                        }
                                    }
                                }
                            } else if cr.len != 0 {
                                let o = seq_o + seq_pos as usize - 1;
                                for b in &mut self.seqs[o..seq_o + len] {
                                    *b = b'N';
                                }
                            }
                            if md_dist >= 0 {
                                md_dist += pos - seq_pos;
                            }
                        } else {
                            if ref_pos + (pos - seq_pos) as i64 > ref_end {
                                beyond!();
                            }
                            let frag = (pos - seq_pos) as i64;
                            let rk = ref_pos - ref_start + 1;
                            if decode_md || decode_nm {
                                let rs = refv.as_ref().unwrap().slice(rk, frag);
                                if super::find_byte(rs, b'N').is_some() {
                                    for i in 0..frag {
                                        if rv(rk + i) == b'N' {
                                            add_md_char!(b'N');
                                            nm += 1;
                                        } else {
                                            md_dist += 1;
                                        }
                                    }
                                } else {
                                    md_dist += frag as i32;
                                }
                            }
                            if cr.len != 0 {
                                let src = refv.as_ref().unwrap().slice(rk, frag);
                                let o = seq_o + seq_pos as usize - 1;
                                self.seqs[o..o + src.len()].copy_from_slice(src);
                            }
                        }
                    }
                    flush_unless!(0);
                    cig_op = 0;
                    cig_len += (pos - seq_pos) as u32;
                    ref_pos += (pos - seq_pos) as i64;
                    seq_pos = pos;
                }
                prev_pos = pos;
                if ds & CRAM_FC == 0 {
                    skip = true;
                    break;
                }
                let at = (pos - 1) as usize;
                let rest = if cr.len != 0 { cr.len - (pos - 1) } else { 1 };
                match op {
                    b'S' => {
                        if cig_len != 0 {
                            self.cigar.push((cig_len << 4) + cig_op);
                            cig_len = 0;
                        }
                        let mut have_sc = false;
                        let mut n = rest;
                        if ds & CRAM_SC != 0 {
                            match codecs[DS_SC].as_ref() {
                                Some(c) => {
                                    let out = if cr.len != 0 { self.seqs.get_mut(seq_o + at..seq_o + len) } else { None };
                                    n = c.dec_chars(&mut self.blocks, out, rest)?;
                                }
                                None => {
                                    if cr.len != 0 {
                                        self.seqs[seq_o + at] = b'N';
                                    }
                                    n = 1;
                                }
                            }
                            have_sc = true;
                        }
                        if have_sc {
                            self.cigar.push(((n as u32) << 4) + 4);
                            cig_op = 4;
                            seq_pos += n;
                        }
                    }
                    b'X' => {
                        flush_unless!(0);
                        if ds & CRAM_BS != 0 {
                            let c = cdc(DS_BS)?;
                            let mut b = [0u8; 1];
                            c.dec_chars(&mut self.blocks, Some(&mut b), 1)?;
                            let base = b[0] as usize;
                            if cr.ref_id < 0 || ref_pos >= rlen_ref || !have_ref {
                                if (pos - 1) < cr.len {
                                    self.seqs[seq_o + at] = ch.sub[L1[b'N' as usize] as usize][base & 3];
                                }
                                if decode_md || decode_nm {
                                    if md_dist >= 0 && decode_md {
                                        put_uint(&mut self.aux, md_dist as u32);
                                    }
                                    md_dist = -1;
                                    nm = nm.wrapping_sub(1);
                                }
                            } else {
                                let ref_call = if ref_pos < ref_end { rv(ref_pos - ref_start + 1) } else { b'N' };
                                let ref_base = L1[ref_call as usize] as usize;
                                if (pos - 1) < cr.len {
                                    self.seqs[seq_o + at] = ch.sub[ref_base][base & 3];
                                }
                                add_md_char!(ref_call);
                            }
                        }
                        cig_op = 0;
                        nm = nm.wrapping_add(1);
                        cig_len += 1;
                        seq_pos += 1;
                        ref_pos += 1;
                    }
                    b'D' => {
                        flush_unless!(2);
                        if ds & CRAM_DL != 0 {
                            let i32v = cdc(DS_DL)?.dec_int(&mut self.blocks)?;
                            if i32v < 0 {
                                beyond!();
                            }
                            let dl = i32v as i64;
                            if decode_md || decode_nm {
                                if ref_pos + dl > ref_end {
                                    beyond!();
                                }
                                if md_dist >= 0 && decode_md {
                                    put_uint(&mut self.aux, md_dist as u32);
                                }
                                if ref_pos + dl <= rlen_ref {
                                    if decode_md {
                                        self.aux.push(b'^');
                                        let s = refv.as_ref().unwrap().slice(ref_pos - ref_start + 1, dl);
                                        self.aux.extend_from_slice(s);
                                        md_dist = 0;
                                    }
                                    nm = nm.wrapping_add(i32v as u32);
                                } else {
                                    let dlen;
                                    if rlen_ref >= ref_pos {
                                        if decode_md {
                                            self.aux.push(b'^');
                                            let s = refv.as_ref().unwrap().slice(ref_pos - ref_start + 1, rlen_ref - ref_pos);
                                            self.aux.extend_from_slice(s);
                                            put_uint(&mut self.aux, 0);
                                        }
                                        dlen = (i32v as i64 - (rlen_ref - ref_pos)) as u32;
                                        nm = nm.wrapping_add((i32v as u32).wrapping_sub(dlen));
                                    }
                                    md_dist = -1;
                                }
                            }
                            cig_op = 2;
                            cig_len = cig_len.wrapping_add(i32v as u32);
                            ref_pos += dl;
                        }
                    }
                    b'I' => {
                        flush_unless!(1);
                        if ds & CRAM_IN != 0 {
                            let c = cdc(DS_IN)?;
                            let out = if cr.len != 0 { self.seqs.get_mut(seq_o + at..seq_o + len) } else { None };
                            let n = c.dec_chars(&mut self.blocks, out, rest)?;
                            cig_op = 1;
                            cig_len = cig_len.wrapping_add(n as u32);
                            seq_pos += n;
                            nm = nm.wrapping_add(n as u32);
                        }
                    }
                    b'i' => {
                        flush_unless!(1);
                        if ds & CRAM_BA != 0 {
                            let c = cdc(DS_BA)?;
                            let out = if cr.len != 0 { self.seqs.get_mut(seq_o + at..seq_o + len) } else { None };
                            c.dec_chars(&mut self.blocks, out, 1)?;
                        }
                        cig_op = 1;
                        cig_len += 1;
                        seq_pos += 1;
                        nm = nm.wrapping_add(1);
                    }
                    b'b' => {
                        flush_unless!(0);
                        let mut n = rest;
                        if ds & CRAM_BB != 0 {
                            let c = cdc(DS_BB)?;
                            let out = if cr.len != 0 { self.seqs.get_mut(seq_o + at..seq_o + len) } else { None };
                            n = c.dec_chars(&mut self.blocks, out, rest)?;
                            if decode_md || decode_nm {
                                if md_dist >= 0 && decode_md {
                                    put_uint(&mut self.aux, md_dist as u32);
                                }
                                let mut x = 0i32;
                                while x < n {
                                    if x != 0 && decode_md {
                                        put_uint(&mut self.aux, 0);
                                    }
                                    if ref_pos + x as i64 >= rlen_ref || !have_ref {
                                        // md_dist = -1 in C, overwritten with 0 just below
                                        break;
                                    } else if decode_md {
                                        if ref_pos + x as i64 >= ref_end {
                                            beyond!();
                                        }
                                        let r = rv(ref_pos + x as i64 - ref_start + 1);
                                        self.aux.push(r);
                                    }
                                    x += 1;
                                }
                                nm = nm.wrapping_add(x as u32);
                                md_dist = 0;
                            }
                        }
                        cig_op = 0;
                        cig_len = cig_len.wrapping_add(n as u32);
                        seq_pos += n;
                        ref_pos += n as i64;
                    }
                    b'q' => {
                        flush_unless!(0);
                        if ds & CRAM_QQ != 0 {
                            let c = cdc(DS_QQ)?;
                            if ds & CRAM_QS != 0 && cf & CRAM_FLAG_PRESERVE_QUAL_SCORES == 0 && cr.len > 0 && self.quals[qual_o] == 255 {
                                for q in &mut self.quals[qual_o..qual_o + len] {
                                    *q = 30;
                                }
                            }
                            let out = if cr.len != 0 { self.quals.get_mut(qual_o + at..qual_o + len) } else { None };
                            c.dec_chars(&mut self.blocks, out, rest)?;
                        }
                        cig_op = 0;
                    }
                    b'B' => {
                        flush_unless!(0);
                        if ds & CRAM_BA != 0 {
                            let c = cdc(DS_BA)?;
                            let out = if cr.len != 0 { self.seqs.get_mut(seq_o + at..seq_o + len) } else { None };
                            c.dec_chars(&mut self.blocks, out, 1)?;
                            if decode_md || decode_nm {
                                if md_dist >= 0 && decode_md {
                                    put_uint(&mut self.aux, md_dist as u32);
                                }
                                if ref_pos >= rlen_ref || !have_ref {
                                    md_dist = -1;
                                } else {
                                    if decode_md {
                                        if ref_pos >= ref_end {
                                            beyond!();
                                        }
                                        self.aux.push(rv(ref_pos - ref_start + 1));
                                    }
                                    nm = nm.wrapping_add(1);
                                    md_dist = 0;
                                }
                            }
                        }
                        if ds & CRAM_QS != 0 {
                            let c = cdc(DS_QS)?;
                            if cf & CRAM_FLAG_PRESERVE_QUAL_SCORES == 0 && cr.len > 0 && self.quals[qual_o] == 255 {
                                for q in &mut self.quals[qual_o..qual_o + len] {
                                    *q = 30;
                                }
                            }
                            let out = if cr.len != 0 { self.quals.get_mut(qual_o + at..qual_o + len) } else { None };
                            c.dec_chars(&mut self.blocks, out, 1)?;
                        }
                        cig_op = 0;
                        cig_len += 1;
                        seq_pos += 1;
                        ref_pos += 1;
                    }
                    b'Q' => {
                        if ds & CRAM_QS != 0 {
                            let c = cdc(DS_QS)?;
                            if cf & CRAM_FLAG_PRESERVE_QUAL_SCORES == 0 && cr.len > 0 && self.quals[qual_o] == 255 {
                                for q in &mut self.quals[qual_o..qual_o + len] {
                                    *q = 30;
                                }
                            }
                            let out = if cr.len != 0 { self.quals.get_mut(qual_o + at..qual_o + len) } else { None };
                            c.dec_chars(&mut self.blocks, out, 1)?;
                        }
                    }
                    b'H' => {
                        flush_unless!(5);
                        if ds & CRAM_HC != 0 {
                            let v = cdc(DS_HC)?.dec_int(&mut self.blocks)?;
                            if v < 0 {
                                beyond!();
                            }
                            cig_op = 5;
                            cig_len = cig_len.wrapping_add(v as u32);
                        }
                    }
                    b'P' => {
                        flush_unless!(6);
                        if ds & CRAM_PD != 0 {
                            let v = cdc(DS_PD)?.dec_int(&mut self.blocks)?;
                            if v < 0 {
                                beyond!();
                            }
                            cig_op = 6;
                            cig_len = cig_len.wrapping_add(v as u32);
                        }
                    }
                    b'N' => {
                        flush_unless!(3);
                        if ds & CRAM_RS != 0 {
                            let v = cdc(DS_RS)?.dec_int(&mut self.blocks)?;
                            if v < 0 {
                                beyond!();
                            }
                            cig_op = 3;
                            cig_len = cig_len.wrapping_add(v as u32);
                            ref_pos += v as i64;
                        }
                    }
                    _ => {
                        hts_err!("[E::cram_decode_seq] Unknown feature code '{}'", op as char);
                        return Err(());
                    }
                }
            }
            if !skip && ds & CRAM_FC != 0 && ds & CRAM_FN != 0 && cr.len >= seq_pos {
                // An implicit match op for any unaccounted for bases
                let left = (cr.len - seq_pos + 1) as i64;
                if have_ref && cr.ref_id >= 0 {
                    if ref_pos + left > rlen_ref {
                        let rlen = rlen_ref - ref_pos;
                        if rlen > 0 {
                            if ref_pos + rlen > ref_end {
                                beyond!();
                            }
                            if (seq_pos - 1) as i64 + rlen < cr.len as i64 {
                                let src = refv.as_ref().unwrap().slice(ref_pos - ref_start + 1, rlen);
                                let o = seq_o + seq_pos as usize - 1;
                                self.seqs[o..o + src.len()].copy_from_slice(src);
                            }
                            if left - rlen > 0 {
                                let o = seq_o + seq_pos as usize - 1 + rlen as usize;
                                for b in &mut self.seqs[o..o + (left - rlen) as usize] {
                                    *b = b'N';
                                }
                            }
                        } else if left > 0 {
                            let o = seq_o + seq_pos as usize - 1;
                            for b in &mut self.seqs[o..o + left as usize] {
                                *b = b'N';
                            }
                        }
                        if md_dist >= 0 {
                            md_dist += left as i32;
                        }
                    } else {
                        if left > 0 {
                            if ref_pos + left > ref_end {
                                beyond!();
                            }
                            let remainder = left;
                            let j = ref_pos - ref_start + 1;
                            if decode_md || decode_nm {
                                let rs = refv.as_ref().unwrap().slice(j, remainder);
                                match super::find_byte(rs, b'N') {
                                    None => md_dist += remainder as i32,
                                    Some(npos) => {
                                        md_dist += npos as i32;
                                        for i in npos as i64..remainder {
                                            if rv(j + i) == b'N' {
                                                add_md_char!(b'N');
                                                nm += 1;
                                            } else {
                                                md_dist += 1;
                                            }
                                        }
                                    }
                                }
                            }
                            let src = refv.as_ref().unwrap().slice(j, remainder);
                            let o = seq_o + seq_pos as usize - 1;
                            self.seqs[o..o + src.len()].copy_from_slice(src);
                        }
                        ref_pos += left;
                    }
                } else if cr.ref_id >= 0 {
                    ref_pos += left;
                }
                flush_unless!(0);
                cig_op = 0;
                cig_len = cig_len.wrapping_add(left as u32);
            }
        }
        // skip_cigar:
        if ds & CRAM_FN != 0 && decode_md && md_dist >= 0 {
            put_uint(&mut self.aux, md_dist as u32);
        }
        if cig_len != 0 {
            self.cigar.push((cig_len << 4) + cig_op);
        }
        cr.ncigar = (self.cigar.len() - cr.cigar as usize) as i32;
        cr.aend = if ref_pos > cr.apos { ref_pos } else { cr.apos };
        if ds & CRAM_MQ != 0 {
            cr.mqual = cdc(DS_MQ)?.dec_int(&mut self.blocks)?;
        } else {
            cr.mqual = 40;
        }
        if ds & CRAM_QS != 0 && cf & CRAM_FLAG_PRESERVE_QUAL_SCORES != 0 {
            let c = cdc(DS_QS)?;
            c.dec_chars(&mut self.blocks, Some(&mut self.quals[qual_o..qual_o + len]), cr.len)?;
        }
        if cr.cram_flags & CRAM_FLAG_NO_SEQ != 0 {
            cr.len = 0;
        }
        if decode_md {
            self.aux.push(0);
            let sz = self.aux.len() - orig_aux;
            if has_md < 0 {
                // MD was written at the end; move it to its placeholder at -has_md.
                let at = (-has_md) as usize;
                let md: Vec<u8> = self.aux[orig_aux..].to_vec();
                self.aux.truncate(orig_aux);
                self.aux.splice(at..at, md);
                if -has_nm > -has_md {
                    has_nm -= sz as i64;
                }
            }
            cr.aux_size += sz as u32;
        }
        if decode_nm {
            if has_nm == 0 {
                self.aux.extend_from_slice(b"NM");
                if nm <= u8::MAX as u32 {
                    self.aux.push(b'C');
                    self.aux.push(nm as u8);
                    cr.aux_size += 4;
                } else if nm <= u16::MAX as u32 {
                    self.aux.push(b'S');
                    self.aux.extend_from_slice(&(nm as u16).to_le_bytes());
                    cr.aux_size += 5;
                } else {
                    self.aux.push(b'I');
                    self.aux.extend_from_slice(&nm.to_le_bytes());
                    cr.aux_size += 7;
                }
            } else {
                let at = (-has_nm) as usize;
                self.aux[at..at + 4].copy_from_slice(&nm.to_le_bytes());
            }
        }
        Ok(())
    }

    /// cram_decode_slice_xref
    fn xref(&mut self, rf: u32) -> Result<(), ()> {
        let n = self.crecs.len();
        if rf & (SAM_RNEXT | SAM_PNEXT | SAM_TLEN) == 0 {
            for cr in self.crecs.iter_mut() {
                cr.tlen = 0;
                cr.mate_pos = 0;
                cr.mate_ref_id = -1;
            }
            return Ok(());
        }
        let c = &mut self.crecs;
        for rec in 0..n {
            if c[rec].mate_line >= 0 {
                if (c[rec].mate_line as usize) < n {
                    if c[rec].tlen == i64::MIN {
                        let id1 = rec;
                        let mut id2 = rec;
                        let mut aleft = c[rec].apos;
                        let mut aright = c[rec].aend;
                        let mut r = c[rec].ref_id;
                        let mut left_cnt = 0;
                        let mut right_cnt = 0;
                        loop {
                            if aleft > c[id2].apos {
                                aleft = c[id2].apos;
                                left_cnt = 1;
                            } else if aleft == c[id2].apos {
                                left_cnt += 1;
                            }
                            if aright < c[id2].aend {
                                aright = c[id2].aend;
                                right_cnt = 1;
                            } else if aright == c[id2].aend {
                                right_cnt += 1;
                            }
                            if c[id2].mate_line == -1 {
                                c[id2].mate_line = rec as i32;
                                break;
                            }
                            if c[id2].mate_line as usize <= id2 || c[id2].mate_line as usize >= n {
                                return Err(());
                            }
                            id2 = c[id2].mate_line as usize;
                            if c[id2].ref_id != r {
                                r = -1;
                            }
                            if id2 == id1 {
                                break;
                            }
                        }
                        if r != -1 {
                            let mut tlen = aright - aleft + 1;
                            let id1 = rec;
                            let mut id2 = rec;
                            if c[id2].apos == aleft && (c[id2].aend < aright || left_cnt <= 1) {
                                c[id2].tlen = tlen;
                                tlen = -tlen;
                            } else if c[id2].apos == aleft && c[id2].aend == aright && left_cnt > 1 && right_cnt > 1 {
                                if c[id2].flags & BAM_FREAD1 as i32 != 0 {
                                    c[id2].tlen = tlen;
                                    tlen = -tlen;
                                } else {
                                    c[id2].tlen = -tlen;
                                }
                            } else {
                                c[id2].tlen = -tlen;
                            }
                            id2 = c[id2].mate_line as usize;
                            while id2 != id1 {
                                c[id2].tlen = tlen;
                                id2 = c[id2].mate_line as usize;
                            }
                        } else {
                            let id1 = rec;
                            let mut id2 = rec;
                            c[id2].tlen = 0;
                            id2 = c[id2].mate_line as usize;
                            while id2 != id1 {
                                c[id2].tlen = 0;
                                id2 = c[id2].mate_line as usize;
                            }
                        }
                    }
                    let ml = c[rec].mate_line as usize;
                    c[rec].mate_pos = c[ml].apos;
                    c[rec].mate_ref_id = c[ml].ref_id;
                    c[rec].flags |= BAM_FPAIRED as i32;
                    if c[ml].flags & BAM_FUNMAP as i32 != 0 {
                        c[rec].flags |= BAM_FMUNMAP;
                        c[rec].tlen = 0;
                    }
                    if c[rec].flags & BAM_FUNMAP as i32 != 0 {
                        c[rec].tlen = 0;
                    }
                    if c[ml].flags & BAM_FREVERSE as i32 != 0 {
                        c[rec].flags |= BAM_FMREVERSE;
                    }
                } else {
                    hts_err!("[E::cram_decode_slice_xref] Mate line out of bounds: {} vs [0, {}]", c[rec].mate_line, n as i64 - 1);
                }
            } else {
                if c[rec].mate_flags & CRAM_M_REVERSE != 0 {
                    c[rec].flags |= BAM_FPAIRED as i32 | BAM_FMREVERSE;
                }
                if c[rec].mate_flags & CRAM_M_UNMAP != 0 {
                    c[rec].flags |= BAM_FMUNMAP;
                }
                if c[rec].flags & BAM_FPAIRED as i32 == 0 {
                    c[rec].mate_ref_id = -1;
                }
            }
            if c[rec].tlen == i64::MIN {
                c[rec].tlen = 0;
            }
        }
        for cr in c.iter_mut() {
            if cr.explicit_tlen != i64::MIN {
                cr.tlen = cr.explicit_tlen;
            }
        }
        Ok(())
    }

    /// bulk_cram_to_bam: every record of the slice converted up front, as cram_decode_slice does when the file has a
    /// thread pool (so the conversion runs on the decoding thread). The records go to `out`, packed; `tmp` is
    /// scratch. Err when any record fails (each failure has printed its message, the others are converted all the
    /// same).
    pub fn bulk_to_bam(&self, rf: u32, prefix: &[u8], rg_names: &[Vec<u8>], out: &mut Packed, tmp: &mut Record) -> Result<(), ()> {
        out.clear();
        out.cores.reserve(self.crecs.len());
        let mut bad = false;
        for i in 0..self.crecs.len() {
            let start = out.data.len();
            match self.to_bam_data(i, rf, prefix, rg_names, &mut out.data) {
                Ok((mut core, false)) => {
                    core.end = out.data.len();
                    out.cores.push(core);
                }
                Ok((core, true)) => {
                    // bam_tag2cigar on the whole record, rarely needed: through a scratch record.
                    core.set(tmp);
                    tmp.data.clear();
                    tmp.data.extend_from_slice(&out.data[start..]);
                    bad |= tmp.tag2cigar_pub() < 0;
                    out.data.truncate(start);
                    out.push(tmp);
                }
                Err(()) => {
                    bad = true;
                    out.data.truncate(start);
                    out.push(&Record::default());
                }
            }
        }
        if bad { Err(()) } else { Ok(()) }
    }

    /// What a slice converted by bulk_to_bam no longer needs: only a range query still reads its records' positions
    /// (crecs).
    pub fn release_buffers(&mut self, crecs_too: bool) {
        if crecs_too {
            self.crecs = Vec::new();
        }
        self.cigar = Vec::new();
        self.seqs = Vec::new();
        self.quals = Vec::new();
        self.names = Vec::new();
        self.aux = Vec::new();
        self.refv = None;
    }

    /// cram_to_bam into a record.
    pub fn to_bam(&self, rec: usize, rf: u32, prefix: &[u8], rg_names: &[Vec<u8>], b: &mut Record) -> Result<(), ()> {
        let mut data = std::mem::take(&mut b.data);
        data.clear();
        let r = self.to_bam_data(rec, rf, prefix, rg_names, &mut data);
        b.data = data;
        let (core, has_cg) = r?;
        core.set(b);
        if has_cg && b.tag2cigar_pub() < 0 {
            return Err(());
        }
        Ok(())
    }

    /// The checks and the name of cram_to_bam and bam_set1, with their messages: Err where they fail.
    fn bam_prep(&self, rec: usize, rf: u32, prefix: &[u8], rg_names: &[Vec<u8>], nbuf: &mut [u8; 254 + 64]) -> Result<Prep, ()> {
        let cr = self.crecs[rec];
        // The name, in a buffer as cram_to_bam's name_a (BAM_MAX_QNAME_LEN + 64 bytes).
        let mut nl = 0usize;
        let mut put = |b: &[u8], nl: &mut usize| {
            nbuf[*nl..*nl + b.len()].copy_from_slice(b);
            *nl += b.len();
        };
        if rf & SAM_QNAME != 0 {
            if cr.name_len != 0 {
                put(&self.names[cr.name as usize..cr.name as usize + cr.name_len as usize], &mut nl);
            } else if cr.mate_line >= 0 && (cr.mate_line as usize) < self.max_rec && self.crecs[cr.mate_line as usize].name_len > 0 {
                let m = &self.crecs[cr.mate_line as usize];
                if m.name_len > 254 {
                    hts_err!("[E::cram_to_bam] Mate name too long");
                    return Err(());
                }
                put(&self.names[m.name as usize..m.name as usize + m.name_len as usize], &mut nl);
            } else {
                let pl = prefix.len().min(254 - 21);
                put(&prefix[..pl], &mut nl);
                put(b":", &mut nl);
                let n = if cr.mate_line >= 0 && (cr.mate_line as usize) < rec {
                    self.hdr.record_counter + cr.mate_line as i64 + 1
                } else {
                    self.hdr.record_counter + rec as i64 + 1
                };
                let mut db = [0u8; 20];
                let mut p = 20;
                let mut v = n as u64;
                loop {
                    p -= 1;
                    db[p] = b'0' + (v % 10) as u8;
                    v /= 10;
                    if v == 0 {
                        break;
                    }
                }
                put(&db[p..], &mut nl);
            }
        } else {
            put(b"?", &mut nl);
        }
        if nl == 0 {
            put(b"*", &mut nl);
        }
        if cr.rg < -1 || cr.rg >= rg_names.len() as i32 {
            return Err(());
        }
        let rg_len = if cr.rg != -1 { rg_names[cr.rg as usize].len() + 4 } else { 0 };
        let (seq_o, l_seq) = if rf & (SAM_SEQ | SAM_QUAL) != 0 { (cr.seq as usize, cr.len.max(0) as usize) } else { (0, 0) };
        // bam_set1
        let cig = &self.cigar[cr.cigar as usize..cr.cigar as usize + cr.ncigar.max(0) as usize];
        let flag = cr.flags as u16;
        let l_qname = nl;
        let nuls = 4 - l_qname % 4;
        let (mut rlen, mut qlen) = (0i64, 0i64);
        if flag & BAM_FUNMAP == 0 {
            for &c in cig {
                let t = crate::bam::cigar_type(c & 0xf);
                if t & 1 != 0 {
                    qlen += (c >> 4) as i64;
                }
                if t & 2 != 0 {
                    rlen += (c >> 4) as i64;
                }
            }
        }
        if rlen == 0 {
            rlen = 1;
        }
        if l_qname > 254 {
            hts_err!("[E::bam_set1] Query name too long");
            return Err(());
        }
        if flag & BAM_FUNMAP == 0 && l_seq > 0 && cig.is_empty() {
            hts_err!("[E::bam_set1] Mapped query must have a CIGAR");
            return Err(());
        }
        if flag & BAM_FUNMAP == 0 && l_seq > 0 && l_seq as i64 != qlen {
            hts_err!("[E::bam_set1] CIGAR and query sequence are of different length");
            return Err(());
        }
        Ok(Prep { nl, nuls, rlen, seq_o, l_seq, rg_len })
    }

    /// Whether every record converts (bulk_cram_to_bam's outcome, each failure printed), without keeping them: the
    /// threaded reader with one thread converts each record when it is read, and checks here on the decoding thread
    /// so that a slice fails as a whole, as in htslib.
    pub fn check_bam(&self, rf: u32, prefix: &[u8], rg_names: &[Vec<u8>], tmp: &mut Record) -> Result<(), ()> {
        let mut bad = false;
        for i in 0..self.crecs.len() {
            bad |= self.check_one(i, rf, prefix, rg_names, tmp).is_err();
        }
        if bad { Err(()) } else { Ok(()) }
    }

    /// Whether one record converts (cram_to_bam's outcome, its failure printed), without building it unless its CG
    /// tag has to be moved into the CIGAR.
    pub fn check_one(&self, rec: usize, rf: u32, prefix: &[u8], rg_names: &[Vec<u8>], tmp: &mut Record) -> Result<(), ()> {
        let cr = &self.crecs[rec];
        if cr.has_cg != 0 {
            self.to_bam(rec, rf, prefix, rg_names, tmp)
        } else if rf & (SAM_QNAME | SAM_SEQ | SAM_QUAL) == 0 {
            // bam_prep with the name "?" and no bases: only the read group's index can be wrong.
            if cr.rg < -1 || cr.rg >= rg_names.len() as i32 { Err(()) } else { Ok(()) }
        } else {
            let mut nbuf = [0u8; 254 + 64];
            self.bam_prep(rec, rf, prefix, rg_names, &mut nbuf).map(|_| ())
        }
    }

    /// cram_to_bam (with bam_set1): the record's data appended to `out`, its core fields returned, and whether its
    /// CG tag is to be moved into the CIGAR (bam_tag2cigar, done by the caller on the whole record).
    fn to_bam_data(&self, rec: usize, rf: u32, prefix: &[u8], rg_names: &[Vec<u8>], out: &mut Vec<u8>) -> Result<(Core, bool), ()> {
        let mut nbuf = [0u8; 254 + 64];
        let pr = self.bam_prep(rec, rf, prefix, rg_names, &mut nbuf)?;
        let cr = self.crecs[rec];
        let name = &nbuf[..pr.nl];
        let (seq_o, l_seq, l_qname, nuls, rlen, rg_len) = (pr.seq_o, pr.l_seq, pr.nl, pr.nuls, pr.rlen, pr.rg_len);
        let have_qual = rf & SAM_QUAL != 0;
        let cig = &self.cigar[cr.cigar as usize..cr.cigar as usize + cr.ncigar.max(0) as usize];
        let flag = cr.flags as u16;
        let pos = cr.apos - 1;
        let base = out.len();
        let n_seq = l_seq.div_ceil(2);
        let aux = if cr.aux_size != 0 { &self.aux[cr.aux as usize..cr.aux as usize + cr.aux_size as usize] } else { &[][..] };
        out.resize(base + l_qname + nuls + cig.len() * 4 + n_seq, 0);
        {
            let d = &mut out[base..];
            // strncpy: a NUL inside the name pads the rest with NULs (they are zero already)
            let z = super::find_byte(name, 0).unwrap_or(l_qname);
            d[..z].copy_from_slice(&name[..z]);
            let mut o = l_qname + nuls;
            for &c in cig {
                d[o..o + 4].copy_from_slice(&c.to_le_bytes());
                o += 4;
            }
            let seq = &self.seqs[seq_o.min(self.seqs.len())..(seq_o + l_seq).min(self.seqs.len())];
            pack_seq(seq, &mut d[o..o + n_seq]);
        }
        if have_qual {
            let qo = cr.qual as usize;
            out.extend_from_slice(&self.quals[qo..qo + l_seq]);
        } else {
            out.resize(out.len() + l_seq, 0xff);
        }
        out.extend_from_slice(aux);
        if rg_len > 0 {
            out.extend_from_slice(b"RGZ");
            out.extend_from_slice(&rg_names[cr.rg as usize]);
            out.push(0);
        }
        let core = Core {
            tid: cr.ref_id,
            pos,
            bin: reg2bin(pos, pos + rlen, 14, 5) as u16,
            qual: cr.mqual as u8,
            l_qname: (l_qname + nuls) as u16,
            l_extranul: (nuls - 1) as u8,
            flag,
            n_cigar: cig.len() as u32,
            l_qseq: l_seq as i32,
            mtid: cr.mate_ref_id,
            mpos: cr.mate_pos - 1,
            isize: cr.tlen,
            end: 0,
        };
        Ok((core, cr.has_cg != 0))
    }
}

fn aux_ele_size(t: u8) -> i32 {
    match t {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        _ => 1,
    }
}
