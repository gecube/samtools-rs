//! bcftools 1.25 consensus.c: the reference FASTA with the VCF's variants applied, sequence by sequence and line by
//! line as the C does it (its buffer, its flushes and its frozen position), with every option: masks (--mask,
//! --mask-with), IUPAC codes from FORMAT/GT (the default when the VCF has samples) or from REF,ALT (-I), haplotypes
//! (-H), -s/-S, missing (-M) and absent (-a) characters, --mark-del/ins/snv, -p, -c (chain file), -i/-e (the
//! expressions of filter.rs) and --regions-overlap. The VCF is read as consensus.c's synced reader reads it: bgzipped
//! and indexed, one region per FASTA sequence (`>chr:from-to` headers included), records handed on a position at a
//! time.

use std::collections::VecDeque;
use std::io::Write;

use super::cmd::{apply_verbosity, fail, getopt, o, overlap_span, Opt};
use super::csi::{find_index, Chunks, Loaded};
use super::filter::Filter;
use super::hdr::{is_space, warn};
use super::io::{OpenErr, Reader};
use super::rec::*;
use super::regidx::{d2u32, parse_tab, strtod_prefix, RegIdx};
use super::usage::CONSENSUS as USAGE;

const FLT_INCLUDE: u8 = 1;
const FLT_EXCLUDE: u8 = 2;

const PICK_REF: i32 = 1;
const PICK_ALT: i32 = 2;
const PICK_LONG: i32 = 4;
const PICK_SHORT: i32 = 8;
const PICK_IUPAC: i32 = 16;

const TO_UPPER: u8 = 1;
const TO_LOWER: u8 = 2;

const MASK_LC: u8 = 1;
const MASK_UC: u8 = 2;

// htslib's variant types (vcf.h)
const VCF_REF: i32 = 0;
const VCF_INDEL: i32 = 4;
const VCF_OTHER: i32 = 8;
const VCF_BND: i32 = 16;
const VCF_OVERLAP: i32 = 32;
const VCF_INS: i32 = 64;
const VCF_DEL: i32 = 128;
const VCF_SNP: i32 = 1;
const VCF_MNP: i32 = 2;
const ORIG_VAR_TYPES: i32 = VCF_SNP | VCF_MNP | VCF_INDEL | VCF_OTHER | VCF_BND | VCF_OVERLAP;

const MAX_CSI_COOR: i64 = (1i64 << 44) - 1;
/// bcf_int8_vector_end as the uint8_t consensus.c compares GT bytes with.
const GT_VEC_END: u8 = 0x81;

fn toupper(c: u8) -> u8 {
    c.to_ascii_uppercase()
}
fn tolower(c: u8) -> u8 {
    c.to_ascii_lowercase()
}

/// The bytes of a C string: up to its first NUL.
fn cstr(s: &[u8]) -> &[u8] {
    &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())]
}

/// strncasecmp on two C strings (a missing byte past either end reads as the NUL that ends it).
fn strncasecmp(a: &[u8], b: &[u8], n: usize) -> bool {
    for i in 0..n {
        let x = a.get(i).copied().unwrap_or(0);
        let y = b.get(i).copied().unwrap_or(0);
        if tolower(x) != tolower(y) {
            return false;
        }
        if x == 0 {
            return true;
        }
    }
    true
}

/// bcftools.h iupac2bitmask.
fn iupac2bitmask(c: u8) -> i32 {
    // char is signed on the platforms bcftools is built for: a byte past 127 never matches
    let c = if (97..128).contains(&c) { c - 32 } else { c };
    match c {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        b'M' => 1 | 2,
        b'R' => 1 | 4,
        b'W' => 1 | 8,
        b'S' => 2 | 4,
        b'Y' => 2 | 8,
        b'K' => 4 | 8,
        b'V' => 1 | 2 | 4,
        b'H' => 1 | 2 | 8,
        b'D' => 1 | 4 | 8,
        b'B' => 2 | 4 | 8,
        b'N' => 15,
        _ => -1,
    }
}

/// bcftools.h bitmask2iupac.
fn bitmask2iupac(m: i32) -> u8 {
    const T: &[u8; 16] = b".ACMGRSVTWYHKDBN";
    if m <= 0 || m > 15 { 0 } else { T[m as usize] }
}

/// htslib vcf.c bcf_set_variant_type: (type, n); n None where htslib leaves it as it was (symbolic alleles and
/// breakends): what the object held from an earlier record (`Obj`).
fn variant_type(r: &[u8], a: &[u8]) -> (i32, Option<i64>) {
    let at = |s: &[u8], i: usize| s.get(i).copied().unwrap_or(0);
    if at(a, 1) == 0 {
        if at(a, 0) == b'*' {
            return (VCF_OVERLAP, Some(0));
        }
        if at(a, 0) == b'.' {
            return (VCF_REF, Some(0));
        }
        if at(r, 1) == 0 {
            if at(r, 0) == at(a, 0) || at(a, 0) == b'X' {
                return (VCF_REF, Some(0));
            }
            return (VCF_SNP, Some(1));
        }
    }
    if at(a, 0) == b'<' {
        if (at(a, 1) == b'X' && at(a, 2) == b'>') || (at(a, 1) == b'*' && at(a, 2) == b'>') || &a[1..] == b"NON_REF>" {
            return (VCF_REF, Some(0));
        }
        return (VCF_OTHER, None);
    }
    if at(a, 0) == b']' || at(a, 0) == b'[' || at(a, 0) == b'.' {
        return (VCF_BND, None);
    }
    let (mut ri, mut ai) = (0usize, 0usize);
    while at(r, ri) != 0 && at(a, ai) != 0 && toupper(r[ri]) == toupper(a[ai]) {
        ri += 1;
        ai += 1;
    }
    if at(a, ai) != 0 && at(r, ri) == 0 {
        let last = a[a.len() - 1];
        if last == b']' || last == b'[' || last == b'.' {
            return (VCF_BND, None);
        }
        return (VCF_INDEL | VCF_INS, Some(a.len() as i64 - r.len() as i64));
    } else if at(r, ri) != 0 && at(a, ai) == 0 {
        return (VCF_INDEL | VCF_DEL, Some(a.len() as i64 - r.len() as i64));
    } else if at(r, ri) == 0 && at(a, ai) == 0 {
        return (VCF_REF, Some(0));
    }
    let (mut re, mut ae) = (r.len() - 1, a.len() - 1);
    if a[ae] == b']' || a[ae] == b'[' || a[ae] == b'.' {
        return (VCF_BND, None);
    }
    while re > ri && ae > ai && toupper(r[re]) == toupper(a[ae]) {
        re -= 1;
        ae -= 1;
    }
    if ae == ai {
        if re == ri {
            return (VCF_SNP, Some(1));
        }
        let n = -((re - ri) as i64);
        if toupper(r[re]) == toupper(a[ae]) {
            return (VCF_INDEL | VCF_DEL, Some(n));
        }
        return (VCF_OTHER, Some(n));
    } else if re == ri {
        let n = (ae - ai) as i64;
        if toupper(r[re]) == toupper(a[ae]) {
            return (VCF_INDEL | VCF_INS, Some(n));
        }
        return (VCF_OTHER, Some(n));
    }
    let (dr, da) = ((re - ri) as i64, (ae - ai) as i64);
    (if dr == da { VCF_MNP } else { VCF_OTHER }, Some(if dr > da { -(dr + 1) } else { da + 1 }))
}

/// A bcf1_t as the synced reader and consensus.c pass it around: the record, and the variant types htslib keeps in
/// the object (d.var, n_var, var_type). Reading a record into it forgets that they were worked out (var_type -1) but
/// keeps the array, whose lengths a symbolic ALT or a breakend leaves as an earlier record set them; and once worked
/// out (by a TYPE expression, or by consensus) they are not worked out again when consensus rewrites the alleles.
/// A length the object never had (the C's fresh malloc) is 0 here.
#[derive(Default)]
struct Obj {
    rec: Record,
    vs: VarState,
}

/// d.var (its length n_var) and whether var_type is worked out (not -1).
#[derive(Default)]
struct VarState {
    var: Vec<(i32, i64)>,
    valid: bool,
}

impl VarState {
    /// bcf_set_variant_types, unless the types are already worked out; their union (d.var_type).
    fn types(&mut self, als: &Als, n_allele: usize) -> i32 {
        if !self.valid {
            if self.var.len() < n_allele {
                self.var.resize(n_allele, (0, 0));
            }
            self.var[0] = (VCF_REF, 0);
            for i in 1..n_allele {
                let (t, n) = variant_type(als.allele(0), als.allele(i));
                self.var[i].0 = t;
                if let Some(n) = n {
                    self.var[i].1 = n;
                }
            }
            self.valid = true;
        }
        self.var[1..n_allele].iter().fold(0, |u, v| u | v.0)
    }
}

/// rec->d.als: the alleles, each ended by a NUL, one after the other. consensus.c reads and writes them in place
/// through pointers that can alias (the REF and ALT of a record applied as its REF) or point into the middle of one.
struct Als {
    b: Vec<u8>,
    off: Vec<usize>,
}

impl Als {
    fn new(alleles: &[Vec<u8>]) -> Als {
        let mut a = Als { b: Vec::new(), off: Vec::new() };
        a.set(alleles.iter().map(|x| cstr(x)));
        a
    }

    fn set<'a>(&mut self, alleles: impl Iterator<Item = &'a [u8]>) {
        self.b.clear();
        self.off.clear();
        for x in alleles {
            self.off.push(self.b.len());
            self.b.extend_from_slice(x);
            self.b.push(0);
        }
    }

    /// The C string at byte p.
    fn at(&self, p: usize) -> &[u8] {
        cstr(&self.b[p.min(self.b.len())..])
    }

    fn allele(&self, i: usize) -> &[u8] {
        self.at(self.off[i])
    }

    fn byte(&self, p: usize) -> u8 {
        self.b.get(p).copied().unwrap_or(0)
    }

    /// A new string after the others (mark_del's malloc).
    fn push(&mut self, s: &[u8]) -> usize {
        let p = self.b.len();
        self.b.extend_from_slice(s);
        self.b.push(0);
        p
    }
}

/// args->fa_buf, a kstring. The bytes past its length are kept as the C's buffer keeps them (old bases after a
/// deletion or a flush moved the sequence down), since the REF mismatch error prints the buffer as a C string, to the
/// first NUL. Bytes the C never wrote read as NUL here.
#[derive(Default)]
struct FaBuf {
    s: Vec<u8>,
    l: usize,
}

impl FaBuf {
    fn ensure(&mut self, n: usize) {
        if self.s.len() < n {
            self.s.resize(n, 0);
        }
    }

    fn at(&self, i: i64) -> u8 {
        if i < 0 { 0 } else { self.s.get(i as usize).copied().unwrap_or(0) }
    }

    fn set(&mut self, i: i64, c: u8) {
        if i < 0 {
            return;
        }
        self.ensure(i as usize + 1);
        self.s[i as usize] = c;
    }

    /// kputs: the line up to a NUL, and a NUL after it.
    fn kputs(&mut self, p: &[u8]) {
        let p = cstr(p);
        self.ensure(self.l + p.len() + 1);
        self.s[self.l..self.l + p.len()].copy_from_slice(p);
        self.l += p.len();
        self.s[self.l] = 0;
    }

    /// memmove within the buffer (a negative offset, which the C would not survive either, moves nothing).
    fn memmove(&mut self, dst: i64, src: i64, n: i64) {
        if dst < 0 || src < 0 || n <= 0 {
            return;
        }
        let (dst, src, n) = (dst as usize, src as usize, n as usize);
        self.ensure(dst.max(src) + n);
        self.s.copy_within(src..src + n, dst);
    }

    /// The C string at i.
    fn cstr_at(&self, i: usize) -> &[u8] {
        cstr(&self.s[i.min(self.s.len())..])
    }
}

/// chain_t.
struct Chain {
    block_lengths: Vec<i64>,
    ref_gaps: Vec<i64>,
    alt_gaps: Vec<i64>,
    ori_pos: i64,
    ref_last_block_ori: i64,
    alt_last_block_ori: i64,
}

impl Chain {
    fn new(ori: i64) -> Chain {
        Chain {
            block_lengths: Vec::new(),
            ref_gaps: Vec::new(),
            alt_gaps: Vec::new(),
            ori_pos: ori,
            ref_last_block_ori: ori,
            alt_last_block_ori: ori,
        }
    }

    /// push_chain_gap.
    fn push_gap(&mut self, ref_start: i64, ref_len: i64, alt_start: i64, alt_len: i64) {
        let num = self.block_lengths.len();
        if num > 0 && ref_start <= self.ref_last_block_ori {
            // back to back with the previous one
            self.ref_last_block_ori = ref_start + ref_len;
            self.alt_last_block_ori = alt_start + alt_len;
            self.ref_gaps[num - 1] += ref_len;
            self.alt_gaps[num - 1] += alt_len;
        } else {
            self.block_lengths.push(ref_start - self.ref_last_block_ori);
            self.ref_gaps.push(ref_len);
            self.alt_gaps.push(alt_len);
            self.ref_last_block_ori = ref_start + ref_len;
            self.alt_last_block_ori = alt_start + alt_len;
        }
    }
}

/// mask_t: the regions (bcftools' regidx) and what replaces them: a character, or MASK_LC/MASK_UC.
struct Mask {
    with: u8,
    idx: RegIdx<()>,
}

impl Mask {
    /// MASK_SKIP: a character mask, which a variant overlapping it is not applied over.
    fn skip(&self) -> bool {
        self.with != MASK_LC && self.with != MASK_UC
    }
}

/// regidx_parse_bed: Ok(None) skips the line.
fn parse_bed(line: &[u8]) -> Result<Option<(Vec<u8>, u32, u32)>, ()> {
    let mut ss = 0;
    while ss < line.len() && is_space(line[ss]) {
        ss += 1;
    }
    if ss >= line.len() || line[ss] == b'#' {
        return Ok(None);
    }
    let mut se = ss;
    while se < line.len() && !is_space(line[se]) {
        se += 1;
    }
    let chr = line[ss..se].to_vec();
    if se >= line.len() {
        return Ok(Some((chr, 0, super::regidx::REGIDX_MAX)));
    }
    let lossy = || String::from_utf8_lossy(line).into_owned();
    let ss = se + 1;
    let (v, n) = strtod_prefix(&line[ss.min(line.len())..]);
    if n == 0 {
        eprintln!("Could not parse bed line: {}", lossy());
        return Err(());
    }
    let beg = d2u32(v);
    // the end is read from the byte after the one that ended the start (a missing third column: past the string,
    // which the C reads as whatever follows it; here as nothing)
    let ss = ss + n + 1;
    let (v, n) = strtod_prefix(if ss < line.len() { &line[ss..] } else { &[] });
    if n == 0 {
        eprintln!("Could not parse bed line: {}", lossy());
        return Err(());
    }
    Ok(Some((chr, beg, d2u32(v - 1.0))))
}

/// regidx_init with the parser its file name picks: BED (.bed, .bed.gz, .bed.bgz), VCF (.vcf, .vcf.gz: the POS
/// column only) or tab-delimited (CHR POS [END]). Read as hts_getline reads it, up to the first empty line.
fn load_regidx(fname: &str) -> Option<RegIdx<()>> {
    let lc = fname.to_ascii_lowercase();
    let kind = if lc.ends_with(".bed.gz") || lc.ends_with(".bed.bgz") || lc.ends_with(".bed") {
        0
    } else if lc.ends_with(".vcf") || lc.ends_with(".vcf.gz") {
        1
    } else {
        2
    };
    let mut lines = match open_text(fname) {
        Ok(l) => l,
        Err(e) => {
            log_open_failure(fname, &e);
            return None;
        }
    };
    let mut idx = RegIdx::new();
    let mut line = Vec::new();
    loop {
        match lines.getline(&mut line) {
            Ok(true) if !line.is_empty() => {}
            _ => break,
        }
        let l = cstr(&line);
        let r = match kind {
            0 => parse_bed(l),
            1 => parse_tab(l).map(|x| x.map(|(c, b, _)| (c, b, b))),
            _ => parse_tab(l),
        };
        match r {
            Ok(Some((chr, beg, end))) => idx.push(&chr, beg, end, ()),
            Ok(None) => {}
            Err(()) => return None,
        }
    }
    idx.finish();
    Some(idx)
}

/// hts_open's report of a file it cannot open (hopen failed: hts_open_format's line alone; opened but not read, a
/// directory: hts_hopen's first).
fn log_open_failure(fname: &str, e: &std::io::Error) {
    let errno = e.raw_os_error().unwrap_or(0);
    if errno == 21 {
        hts_err!("[E::hts_hopen] Failed to open file {fname}");
    }
    hts_err!("[E::hts_open_format] Failed to open file \"{fname}\" : {}", crate::hts::strerror_text(errno));
}

/// A text file as bgzf_open/hts_open read it: plain, gzip or BGZF, a line at a time.
fn open_text(fname: &str) -> std::io::Result<crate::textin::Lines> {
    let mut src = crate::hts::open_src(fname)?;
    let head = src.peek(18)?.to_vec();
    let compressed = head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b;
    crate::textin::text_reader(src, compressed)
}

fn strerror(e: &std::io::Error) -> String {
    match e.raw_os_error() {
        Some(n) => crate::hts::strerror_text(n),
        None => e.to_string(),
    }
}

/// The synced reader's error (bcf_sr_strerror) that consensus reports once the records end.
#[derive(Clone, Copy, PartialEq)]
enum SrErr {
    None,
    NoEof,
    VcfParse,
    BcfRead,
    Regions,
    Seek,
}

impl SrErr {
    fn msg(self) -> &'static str {
        match self {
            SrErr::None => "",
            SrErr::NoEof => "no BGZF EOF marker; file may be truncated",
            SrErr::VcfParse => "VCF parse error",
            SrErr::BcfRead => "BCF read error",
            SrErr::Regions => "failed to read regions/targets list",
            SrErr::Seek => "failed to seek to next location",
        }
    }
}

/// bcf_srs_t with the one reader consensus.c adds (require_index), and the regions it sets for each FASTA sequence
/// (bcf_sr_set_regions after the reader: the new list is opened once the reader's buffer and iterator are spent).
struct Sr {
    r: Reader,
    idx: Loaded,
    /// The index's sequence names (tabix meta, VCF); None: the header's (BCF).
    names: Option<Vec<Vec<u8>>>,
    /// BCF_SR_REGIONS_OVERLAP.
    overlap: u8,
    /// files->regions: the regions not yet opened; None after a list that could not be parsed.
    regions: Option<VecDeque<(Vec<u8>, i64, i64)>>,
    /// The open region (files->regions->start, end).
    cur: (i64, i64),
    /// The iterator: the sequence, its start and its end (exclusive).
    itr: Option<(Vec<u8>, i64, i64, Chunks)>,
    /// reader->buffer: the current line ([0]), the records read and not yet handed on ([1..=nb]), and objects not
    /// in use; the C's pointers move between them as htslib moves them.
    buf: Vec<Obj>,
    nb: usize,
    err: SrErr,
}

impl Sr {
    /// bcf_sr_add_reader with require_index: the file, its EOF block, its format, the index and the header.
    fn open(fname: &str) -> Result<Sr, String> {
        let shown = if fname == "-" { "standard input" } else { fname };
        let failed = |why: &str| format!("Failed to read from {}: {}\n", shown, why);
        let mut src = match crate::hts::open_src(fname) {
            Ok(s) => s,
            Err(e) => {
                log_open_failure(fname, &e);
                return Err(failed(&strerror(&e)));
            }
        };
        // hts_open's format detection: the compression from the first bytes, the format from the data
        let head = match src.peek(18) {
            Ok(h) => h.to_vec(),
            Err(e) => {
                log_open_failure(fname, &e);
                return Err(failed(&strerror(&e)));
            }
        };
        let gz = head.len() >= 2 && head[0] == 0x1f && head[1] == 0x8b;
        let bgzf = gz && head.len() >= 18 && head[3] & 4 != 0 && &head[12..16] == b"BC\x02\x00";
        let first = if gz {
            let raw = src.peek(1 << 17).map(|b| b.to_vec()).unwrap_or_default();
            let mut out = Vec::new();
            if let Ok(g) = crate::textin::Gunzip::new(std::io::Cursor::new(raw)) {
                use std::io::Read;
                let _ = g.take(1024).read_to_end(&mut out);
            }
            out
        } else {
            match src.peek(1024) {
                Ok(b) => b.to_vec(),
                Err(e) => {
                    log_open_failure(fname, &e);
                    return Err(failed(&strerror(&e)));
                }
            }
        };
        let is_vcf = first.starts_with(b"##fileformat=VCF");
        let is_bcf = first.starts_with(b"BCF");
        if !gz && !is_vcf && !is_bcf && crate::hts::is_unknown_binary(&first) {
            return Err(failed(&crate::hts::refuse_unknown_format(fname)));
        }
        drop(src);
        let eof_warn = || {
            if crate::hts::check_eof_path(fname) == 0 {
                warn(&format!("[W::bcf_sr_add_hreader] No BGZF EOF marker; file '{}' may be truncated", fname));
            }
        };
        if !is_vcf && !is_bcf {
            if bgzf {
                eof_warn();
            }
            return Err(failed("unknown file type"));
        }
        if !bgzf {
            return Err(failed("not compressed with bgzip"));
        }
        let missing_index = || {
            hts_err!("[E::idx_find_and_load] Could not retrieve index file for '{fname}'");
            failed("could not load index")
        };
        // hts_idx_check_local names the file at each index lookup (tbx_index_load2, vcf_hdr_read's, bcf_index_load2)
        let lookup = || hts_info!("[I::hts_idx_check_local] Using alignment file '{fname}'");
        // tbx_index_load2 comes before the VCF header is read, bcf_index_load2 after the BCF header
        let ipath = if fname == "-" { None } else { find_index(fname, is_bcf) };
        if is_vcf {
            eof_warn();
            lookup();
            let Some(ip) = &ipath else { return Err(missing_index()) };
            crate::index::idx_stale_check(fname, ip);
        }
        if fname == "-" {
            eof_warn();
            if is_bcf {
                lookup();
            }
            return Err(missing_index());
        }
        // a VCF's missing EOF block was reported above, before its index lookup
        let r = match if is_vcf { Reader::open_sr_warned(fname) } else { Reader::open_sr(fname) } {
            Ok(r) => r,
            Err((r, e)) => {
                let detected = r.as_ref().is_some_and(|r| r.detected);
                return Err(match e {
                    OpenErr::Io(e) => failed(&strerror(&e)),
                    _ if detected => failed("could not parse header"),
                    _ => failed("unknown file type"),
                });
            }
        };
        lookup();
        let Some(ipath) = ipath else { return Err(missing_index()) };
        if !is_vcf {
            crate::index::idx_stale_check(fname, &ipath);
        }
        let Some(idx) = Loaded::load(&ipath) else { return Err(failed("could not load index")) };
        let names = if r.is_bcf { None } else { idx.tbx_names() };
        let err = if r.no_eof { SrErr::NoEof } else { SrErr::None };
        Ok(Sr {
            r,
            idx,
            names,
            overlap: 1,
            regions: Some(VecDeque::new()),
            cur: (-1, -1),
            itr: None,
            buf: Vec::new(),
            nb: 0,
            err,
        })
    }

    /// bcf_sr_set_regions with one region string: a new list, read once the reader is spent.
    fn set_regions(&mut self, s: &[u8]) {
        match super::regions::parse_region_string(s) {
            Some(rs) => {
                let mut q = VecDeque::new();
                for n in &rs.names {
                    for r in &rs.regs[n] {
                        q.push_back((n.clone(), r.beg, r.end));
                    }
                }
                self.regions = Some(q);
            }
            None => {
                self.regions = None;
                self.err = SrErr::Regions;
            }
        }
        self.cur = (-1, -1);
    }

    /// _reader_seek for the next region: the chunks the index gives for it.
    fn open_region(&mut self) -> bool {
        let Some(q) = self.regions.as_mut() else { return false };
        let Some((name, beg, end)) = q.pop_front() else { return false };
        self.cur = (beg, end);
        self.nb = 0;
        let tid = match &self.names {
            Some(ns) => ns.iter().rposition(|n| *n == name).map(|i| i as i32).unwrap_or(-1),
            None => self.r.header.rid(&name),
        };
        let mut ch = self.idx.chunks(tid, &[super::regions::Region { beg, end }]);
        match ch.advance(&mut self.r) {
            Ok(true) => self.itr = Some((name, beg, end + 1, ch)),
            Ok(false) => {}
            Err(_) => self.err = SrErr::Seek,
        }
        true
    }

    /// reader_fill_buffer: the records of one position, and the first of the next (or the iterator's end), each
    /// read into the object after the last one buffered.
    fn fill(&mut self) -> bool {
        if self.nb > 0 && self.buf[self.nb].rec.pos != self.buf[1].rec.pos {
            return true;
        }
        if self.itr.is_none() {
            return true;
        }
        loop {
            if self.buf.len() - self.nb <= 1 {
                self.buf.extend((0..8).map(|_| Obj::default()));
            }
            match self.itr.as_mut().unwrap().3.advance(&mut self.r) {
                Ok(true) => {}
                Ok(false) => {
                    self.itr = None;
                    return true;
                }
                Err(_) => {
                    self.err = SrErr::Seek;
                    self.itr = None;
                    return false;
                }
            }
            let o = &mut self.buf[self.nb + 1];
            o.vs.valid = false;
            match self.r.read(&mut o.rec) {
                Err(()) => {
                    self.err = if self.r.read_err { SrErr::BcfRead } else { SrErr::VcfParse };
                    self.itr = None;
                    return false;
                }
                Ok(false) => {
                    self.itr = None;
                    return true;
                }
                Ok(true) => {}
            }
            let (name, ibeg, iend, _) = self.itr.as_ref().unwrap();
            let rec = &mut o.rec;
            // hts_itr_next: the iterator ends at another sequence or past its end, skips what ends before its start
            if self.r.header.ctg_name(rec.rid) != name.as_slice() || rec.pos >= *iend {
                self.itr = None;
                return true;
            }
            if rec.pos + rec.rlen <= *ibeg {
                continue;
            }
            let (beg, end) = overlap_span(rec, self.overlap);
            if end < self.cur.0 || beg > self.cur.1 {
                continue;
            }
            rec.unpack();
            self.nb += 1;
            let (f, b) = (&self.buf[1].rec, &self.buf[self.nb].rec);
            if f.rid != b.rid || f.pos != b.pos {
                return true;
            }
        }
    }

    /// bcf_sr_next_line: true with the line in buf[0] (bcf_sr_sort_next's rotation for one reader).
    fn next_line(&mut self) -> bool {
        loop {
            if self.regions.is_some() && self.itr.is_none() && self.nb == 0 && !self.open_region() {
                return false;
            }
            if self.err == SrErr::Seek {
                return false;
            }
            if !self.fill() {
                return false;
            }
            if self.nb > 0 {
                self.buf[..=self.nb].rotate_left(1);
                self.nb -= 1;
                return true;
            }
            if self.regions.is_none() {
                return false;
            }
        }
    }
}

/// Where next_vcf_line's record is (the bcf1_t** it returns): the reader's current line, or a slot of vcf_buf.
#[derive(Clone, Copy)]
enum Slot {
    Reader,
    Rbuf(usize),
}

/// args_t.
struct Cons {
    fa_buf: FaBuf,
    fa_ori_pos: i64,
    fa_frz_pos: i64,
    fa_mod_off: i64,
    fa_frz_mod: i64,
    fa_end_pos: i64,
    fa_length: i64,
    fa_case: i32,
    fa_src_pos: i64,
    prev_base: u8,
    prev_base_pos: i64,
    prev_is_insert: bool,
    /// vcf_rbuf over vcf_buf: records put back, in a ring of 100 objects (rbuf_t: first, count).
    vcf_buf: Vec<Option<Obj>>,
    rb_f: usize,
    rb_n: usize,
    rid: i32,
    chr: Option<Vec<u8>>,
    chr_prefix: Option<Vec<u8>>,
    masks: Vec<Mask>,
    chain_id: i64,
    chain: Option<Chain>,
    filter: Option<Filter>,
    filter_logic: u8,
    sr: Sr,
    out: Box<dyn Write>,
    fp_chain: Option<std::io::BufWriter<std::fs::File>>,
    output_iupac: bool,
    iupac_gts: bool,
    haplotype: i64,
    allele: i32,
    isample: i64,
    napplied: i64,
    iupac_bitmask: Vec<i32>,
    iupac_als: Vec<u8>,
    regions_overlap: u8,
    fname: String,
    output_fname: Option<String>,
    chain_fname: Option<String>,
    missing_allele: u8,
    absent_allele: u8,
    mark_del: u8,
    mark_ins: u8,
    mark_snv: u8,
    /// smpl_ilist_t: the samples' indexes, and the n smpl_ilist_init counts.
    smpl: Option<(Vec<usize>, usize)>,
    gt_id: i32,
    warned_haplotype: bool,
    multibase_ref_del_warned: bool,
}

type Res<T> = Result<T, String>;

impl Cons {
    fn seqname(&self, rec: &Record) -> String {
        String::from_utf8_lossy(self.sr.r.header.ctg_name(rec.rid)).into_owned()
    }

    fn write_out(&mut self, b: &[u8]) -> Res<()> {
        self.out.write_all(b).map_err(|_| {
            format!("Could not write: {}\n", self.output_fname.as_deref().unwrap_or("(null)"))
        })
    }

    /// The object at a slot.
    fn obj(&mut self, s: Slot) -> &mut Obj {
        match s {
            Slot::Reader => &mut self.sr.buf[0],
            Slot::Rbuf(i) => self.vcf_buf[i].as_mut().unwrap(),
        }
    }

    /// next_vcf_line: the record put back first (rbuf_shift), else the synced reader's next that passes -i/-e.
    fn next_vcf_line(&mut self) -> Res<Option<Slot>> {
        if self.rb_n > 0 {
            let i = self.rb_f;
            self.rb_f = (self.rb_f + 1) % self.vcf_buf.len();
            self.rb_n -= 1;
            return Ok(Some(Slot::Rbuf(i)));
        }
        while self.sr.next_line() {
            if let Some(f) = self.filter.as_mut() {
                let o = &mut self.sr.buf[0];
                if f.uses_type() {
                    let als = Als::new(&o.rec.alleles);
                    o.vs.types(&als, o.rec.n_allele);
                }
                let mut ok = f.test(&self.sr.r.header, &mut o.rec);
                if self.filter_logic & FLT_EXCLUDE != 0 {
                    ok = !ok;
                }
                if !ok {
                    continue;
                }
            }
            return Ok(Some(Slot::Reader));
        }
        if self.sr.err != SrErr::None {
            return Err(format!("Error: {}\n", self.sr.err.msg()));
        }
        Ok(None)
    }

    /// unread_vcf_line: the object swapped with the ring's next slot (rbuf_append), made when it has none yet.
    fn unread_vcf_line(&mut self, s: Slot) -> Res<()> {
        let m = self.vcf_buf.len();
        if self.rb_n >= m {
            let (rid, pos) = (self.obj(s).rec.rid, self.obj(s).rec.pos);
            let chr = String::from_utf8_lossy(self.sr.r.header.ctg_name(rid)).into_owned();
            return Err(format!("FIXME: too many overlapping records near {}:{}\n", chr, pos + 1));
        }
        self.rb_n += 1;
        let i = (self.rb_f + self.rb_n - 1) % m;
        if self.vcf_buf[i].is_none() {
            self.vcf_buf[i] = Some(Obj::default());
        }
        match s {
            Slot::Reader => std::mem::swap(&mut self.sr.buf[0], self.vcf_buf[i].as_mut().unwrap()),
            Slot::Rbuf(j) => self.vcf_buf.swap(i, j),
        }
        Ok(())
    }

    /// apply_variant on the object at a slot.
    fn apply_at(&mut self, s: Slot) -> Res<()> {
        let mut o = std::mem::take(self.obj(s));
        let r = self.apply_variant(&mut o);
        *self.obj(s) = o;
        r
    }

    /// flush_fa_buffer.
    fn flush_fa_buffer(&mut self, len: i32) -> Res<()> {
        if self.fa_buf.l == 0 {
            return Ok(());
        }
        let mut nwr = 0usize;
        while nwr + 60 <= self.fa_buf.l && (len == 0 || self.fa_ori_pos + nwr as i64 + 60 < self.fa_frz_pos) {
            let mut b = self.fa_buf.s[nwr..nwr + 60].to_vec();
            b.push(b'\n');
            self.write_out(&b)?;
            nwr += 60;
        }
        if nwr > 0 {
            self.fa_ori_pos += nwr as i64;
        }
        self.fa_frz_mod -= nwr as i64;
        if len != 0 {
            // not finished on this sequence yet and the buffer cannot be emptied completely
            if nwr > 0 && nwr < self.fa_buf.l {
                let n = (self.fa_buf.l - nwr) as i64;
                self.fa_buf.memmove(0, nwr as i64, n);
            }
            self.fa_buf.l -= nwr;
            return Ok(());
        }
        if nwr == self.fa_buf.l {
            self.fa_buf.l = 0;
            return Ok(());
        }
        let mut b = self.fa_buf.s[nwr..self.fa_buf.l].to_vec();
        b.push(b'\n');
        self.write_out(&b)?;
        self.fa_ori_pos += (self.fa_buf.l - nwr) as i64 - self.fa_mod_off;
        self.fa_mod_off = 0;
        self.fa_buf.l = 0;
        Ok(())
    }

    /// apply_absent.
    fn apply_absent(&mut self, pos: i64) {
        if self.fa_buf.l == 0 {
            return;
        }
        if pos <= self.fa_frz_pos + 1 {
            return; // no gap
        }
        if pos <= self.fa_ori_pos {
            return;
        }
        // compared as the C compares it, with the buffer's (unsigned) length; HTS_POS_MAX may wrap, as in the C
        let v = pos.wrapping_sub(self.fa_ori_pos).wrapping_add(self.fa_mod_off);
        let ie = if pos != 0 && (v as u64) < self.fa_buf.l as u64 { v } else { self.fa_buf.l as i64 };
        let ib = if self.fa_frz_mod < 0 { 0 } else { self.fa_frz_mod };
        for i in ib..ie {
            self.fa_buf.set(i, self.absent_allele);
        }
    }

    /// freeze_ref.
    fn freeze_ref(&mut self, rec: &Record) {
        if self.fa_frz_pos >= rec.pos + rec.rlen - 1 {
            return;
        }
        self.fa_frz_pos = rec.pos + rec.rlen - 1;
        self.fa_frz_mod = rec.pos - self.fa_ori_pos + self.fa_mod_off + rec.rlen;
    }

    /// iupac_init.
    fn iupac_init(&mut self, n_allele: usize) {
        let m = self.iupac_als.len().max(n_allele);
        self.iupac_als.clear();
        self.iupac_als.resize(m, 0);
    }

    /// iupac_add_gt.
    fn iupac_add_gt(&mut self, rec: &Record, gt: &[u8]) -> Res<i32> {
        let mut is_set = 0;
        for &v in gt {
            if v >> 1 == 0 {
                continue; // missing
            }
            if v == GT_VEC_END {
                break;
            }
            let ial = (v >> 1) as usize - 1;
            if ial >= rec.n_allele {
                return Err(format!("Invalid VCF, too few ALT alleles at {}:{}\n", self.seqname(rec), rec.pos + 1));
            }
            self.iupac_als[ial] = 1;
            is_set = 1;
        }
        Ok(is_set)
    }

    /// iupac_set_allele: the longest ALT among the genotype's alleles rewritten as their IUPAC code.
    fn iupac_set_allele(&mut self, als: &mut Als, n_allele: usize) -> i32 {
        let (mut max_len, mut alt_len, mut ialt, mut fallback) = (0usize, 0usize, -1i32, -1i32);
        for i in 0..n_allele {
            if self.iupac_als[i] == 0 {
                continue;
            }
            if fallback <= 0 {
                fallback = i as i32;
            }
            let a = als.allele(i).to_vec();
            if a.iter().any(|&c| iupac2bitmask(c) < 0) {
                continue; // symbolic allele, breakpoint or invalid character
            }
            let l = a.len();
            if l > max_len {
                if self.iupac_bitmask.len() < l {
                    self.iupac_bitmask.resize(l, 0);
                }
                for j in max_len..l {
                    self.iupac_bitmask[j] = 0;
                }
                max_len = l;
            }
            if i > 0 && l > alt_len {
                alt_len = l;
                ialt = i as i32;
            }
            for (j, &c) in a.iter().enumerate() {
                self.iupac_bitmask[j] |= iupac2bitmask(c);
            }
        }
        if alt_len > 0 {
            let p = als.off[ialt as usize];
            for j in 0..alt_len {
                als.b[p + j] = bitmask2iupac(self.iupac_bitmask[j]);
            }
            return ialt;
        }
        if fallback >= 0 {
            return fallback;
        }
        ialt
    }

    /// The GT field of a record (bcf_get_fmt "GT"): its type, values per sample and data.
    fn gt<'a>(&self, rec: &'a Record) -> Option<&'a FmtField> {
        if self.gt_id < 0 {
            return None;
        }
        rec.fmt.iter().find(|f| f.id == self.gt_id)
    }

    /// apply_variant.
    fn apply_variant(&mut self, o: &mut Obj) -> Res<()> {
        let Obj { rec, vs } = o;
        if self.absent_allele != 0 {
            self.apply_absent(rec.pos);
        }
        if rec.n_allele == 1 && self.missing_allele == 0 && self.absent_allele == 0 {
            return Ok(());
        }
        rec.unpack();
        let mut als = Als::new(&rec.alleles);
        if !self.masks.is_empty() {
            let chr = self.sr.r.header.ctg_name(self.rid);
            let start = rec.pos as i32 as u32;
            let end = (rec.pos + rec.rlen - 1) as i32 as u32;
            for m in &self.masks {
                if m.skip() && !m.idx.overlaps(chr, start, end).1.is_empty() {
                    return Ok(());
                }
            }
        }

        let mut ialt: i64 = 1; // the alternate allele
        if self.iupac_gts {
            let Some(fmt) = self.gt(rec) else { return Ok(()) };
            if fmt.typ != BT_INT8 {
                return Err(format!(
                    "Todo: GT field represented with BCF_BT_INT8, too many alleles at {}:{}?\n",
                    self.seqname(rec),
                    rec.pos + 1
                ));
            }
            let (size, data) = (fmt.size(), fmt.data.clone());
            ialt = -1;
            let mut is_set = 0;
            self.iupac_init(rec.n_allele);
            let idx = self.smpl.as_ref().unwrap().0.clone();
            for i in idx {
                is_set += self.iupac_add_gt(rec, &data[size * i..size * (i + 1)])?;
            }
            if is_set == 0 && self.missing_allele == 0 {
                return Ok(());
            }
            if is_set != 0 {
                ialt = self.iupac_set_allele(&mut als, rec.n_allele) as i64;
            }
        } else if self.isample >= 0 {
            let Some(fmt) = self.gt(rec) else { return Ok(()) };
            if fmt.typ != BT_INT8 {
                return Err(format!(
                    "Todo: GT field represented with BCF_BT_INT8, too many alleles at {}:{}?\n",
                    self.seqname(rec),
                    rec.pos + 1
                ));
            }
            let size = fmt.size();
            let n = fmt.n;
            let ptr = fmt.data[size * self.isample as usize..size * (self.isample as usize + 1)].to_vec();
            let missing = |v: u8| v >> 1 == 0;
            let gt_allele = |v: u8| (v >> 1) as i64 - 1;

            #[derive(PartialEq)]
            enum Action {
                UseHap,
                UseIupac,
                PickOne,
            }
            let mut action = Action::UseHap;
            if self.allele == PICK_IUPAC {
                if self.haplotype == 0 {
                    action = Action::UseIupac;
                }
                if ptr[0] & 1 == 0 && ptr[n - 1] & 1 == 0 {
                    action = Action::UseIupac;
                }
            } else if self.output_iupac {
                action = Action::UseIupac;
            } else if self.haplotype == 0 {
                action = Action::PickOne;
            }

            if action == Action::UseHap {
                if self.haplotype > n as i64 {
                    if missing(ptr[n - 1]) || missing(ptr[0]) {
                        if self.missing_allele == 0 {
                            return Ok(());
                        }
                        ialt = -1;
                    } else {
                        if !self.warned_haplotype {
                            eprintln!(
                                "Can't apply {}-th haplotype at {}:{}. (This warning is printed only once.)",
                                self.haplotype,
                                self.seqname(rec),
                                rec.pos + 1
                            );
                            self.warned_haplotype = true;
                        }
                        return Ok(());
                    }
                } else {
                    let v = ptr[self.haplotype as usize - 1] as i8 as i32;
                    if v >> 1 == 0 || v == INT8_VEC_END as i32 {
                        if self.missing_allele == 0 {
                            return Ok(());
                        }
                        ialt = -1;
                    } else {
                        ialt = ((v >> 1) - 1) as i64;
                    }
                }
            } else if action == Action::UseIupac {
                ialt = -1;
                self.iupac_init(rec.n_allele);
                let is_set = self.iupac_add_gt(rec, &ptr[..n])?;
                if is_set == 0 && self.missing_allele == 0 {
                    return Ok(());
                }
                if is_set != 0 {
                    ialt = self.iupac_set_allele(&mut als, rec.n_allele) as i64;
                }
            } else {
                let mut is_hom = true;
                for i in 0..n {
                    if missing(ptr[i]) {
                        if self.missing_allele == 0 {
                            return Ok(()); // a missing or half-missing genotype
                        }
                        ialt = -1;
                        break;
                    }
                    if ptr[i] == GT_VEC_END {
                        break;
                    }
                    ialt = gt_allele(ptr[i]);
                    if i > 0 && ialt != gt_allele(ptr[i - 1]) {
                        is_hom = false;
                        break;
                    }
                }
                if !is_hom {
                    let mut prev_len = 0i64;
                    for i in 0..n {
                        if ptr[i] == GT_VEC_END {
                            break;
                        }
                        let jalt = gt_allele(ptr[i]);
                        if rec.n_allele as i64 <= jalt {
                            return Err(format!("Broken VCF, too few alts at {}:{}\n", self.seqname(rec), rec.pos + 1));
                        }
                        if self.allele & (PICK_LONG | PICK_SHORT) != 0 {
                            let len = if jalt == 0 { rec.rlen } else { als.allele(jalt as usize).len() as i64 };
                            if i == 0 {
                                (ialt, prev_len) = (jalt, len);
                            } else if len == prev_len {
                                if self.allele & PICK_REF != 0 && jalt == 0 {
                                    (ialt, prev_len) = (jalt, len);
                                } else if self.allele & PICK_ALT != 0 && ialt == 0 {
                                    (ialt, prev_len) = (jalt, len);
                                }
                            } else if self.allele & PICK_LONG != 0 && len > prev_len {
                                (ialt, prev_len) = (jalt, len);
                            } else if self.allele & PICK_SHORT != 0 && len < prev_len {
                                (ialt, prev_len) = (jalt, len);
                            }
                        } else if self.allele & PICK_REF != 0 && jalt == 0 {
                            ialt = jalt;
                        } else if self.allele & PICK_ALT != 0 && ialt == 0 {
                            ialt = jalt;
                        }
                    }
                }
            }
            if ialt == 0 {
                // the reference allele
                if self.absent_allele != 0 {
                    self.freeze_ref(rec);
                }
                return Ok(());
            }
            if rec.n_allele as i64 <= ialt {
                return Err(format!("Broken VCF, too few alts at {}:{}\n", self.seqname(rec), rec.pos + 1));
            }
        } else if self.output_iupac && rec.n_allele > 1 {
            // the C's own ialt here shadows the outer one, which stays 1
            let (mut ialt_l, mut alen, mut mlen) = (0usize, 0usize, 0usize);
            for i in 0..rec.n_allele {
                let a = als.allele(i).to_vec();
                if a.iter().any(|&c| iupac2bitmask(c) < 0) {
                    continue;
                }
                let l = a.len();
                if l > mlen {
                    if self.iupac_bitmask.len() < l {
                        self.iupac_bitmask.resize(l, 0);
                    }
                    for j in mlen..l {
                        self.iupac_bitmask[j] = 0;
                    }
                    mlen = l;
                }
                if i > 0 && l > alen {
                    alen = l;
                    ialt_l = i;
                }
                for (j, &c) in a.iter().enumerate() {
                    self.iupac_bitmask[j] |= iupac2bitmask(c);
                }
            }
            if alen > 0 {
                let p = als.off[ialt_l];
                for j in 0..alen {
                    als.b[p + j] = bitmask2iupac(self.iupac_bitmask[j]);
                }
            }
        }

        if rec.n_allele == 1 && ialt != -1 {
            // a reference site that is not missing
            if self.absent_allele != 0 {
                self.freeze_ref(rec);
            }
            return Ok(());
        }

        if ialt == -1 {
            // a missing allele: a single position or a whole gVCF block
            if self.missing_allele == 0 {
                return Ok(());
            }
            if rec.pos <= self.fa_frz_pos {
                eprintln!("The site {}:{} overlaps with another variant, skipping...", self.seqname(rec), rec.pos + 1);
                return Ok(());
            }
            // the whole span of reference blocks and of possible deletions
            let mut set_missing = false;
            if rec.rlen > 1 {
                // bcf_has_variant_types: REF exactly, or a deletion among the ALTs
                let vt = vs.types(&als, rec.n_allele);
                if vt == VCF_REF || vt & VCF_DEL != 0 {
                    set_missing = true;
                }
                for j in 1..rec.n_allele {
                    if set_missing {
                        break;
                    }
                    if strncasecmp(als.allele(j), b"<DEL", 4) {
                        set_missing = true;
                    }
                }
            }
            let mut pos = rec.pos;
            let mut len = if set_missing { rec.rlen } else { 1 };
            let mut idx = pos - self.fa_ori_pos + self.fa_mod_off;
            if idx < 0 {
                pos -= idx;
                len += idx;
                idx = 0;
            }
            if len <= 0 || idx >= self.fa_buf.l as i64 {
                return Ok(());
            }
            if len > self.fa_buf.l as i64 - idx {
                len = self.fa_buf.l as i64 - idx;
            }
            let mut s = Vec::new();
            if set_missing {
                s.extend_from_slice(&self.fa_buf.s[idx as usize..(idx + len) as usize]);
            } else {
                s.push(als.byte(als.off[0]));
            }
            s.push(b',');
            s.extend(std::iter::repeat_n(self.missing_allele, len as usize));
            rec.pos = pos;
            // bcf_update_alleles_str: the string as a C string, split at its commas
            let s = cstr(&s).to_vec();
            let parts: Vec<&[u8]> = s.split(|&c| c == b',').collect();
            rec.n_allele = parts.len();
            als.set(parts.into_iter());
            vs.valid = false; // _bcf1_sync_alleles: var_type -1
            rec.rlen = len;
            ialt = 1;
        }
        let ialt = ialt as usize;

        // an explicit sequence ALT replaces the REF
        if ialt > 0 && als.byte(als.off[ialt]) != b'<' {
            rec.rlen = als.allele(0).len() as i64;
        }

        // for some variant types POS+REF refer to the base *before* the event
        let mut trim_beg = false;
        // bcf_get_variant_type: worked out now, or kept from before the alleles were rewritten (a TYPE expression)
        vs.types(&als, rec.n_allele);
        let (vt, mut var_len) = vs.var[ialt];
        let var_type = vt & ORIG_VAR_TYPES;
        if var_type & VCF_INDEL != 0 {
            // normally an indel starts one base after, but not if the first base of the reference is deleted
            trim_beg = als.byte(als.off[0]) == als.byte(als.off[ialt]);
        } else if var_type & VCF_OTHER != 0 && als.allele(ialt).eq_ignore_ascii_case(b"<DEL>") {
            trim_beg = true;
            var_len = 1 - rec.rlen;
        } else if var_type & VCF_OTHER != 0 && strncasecmp(als.allele(ialt), b"<INS", 4) {
            trim_beg = true;
        }

        // overlapping variant?
        if ialt == 0 && rec.pos <= self.fa_frz_pos && rec.pos + rec.rlen - 1 > self.fa_frz_pos {
            // the reference allele overlapping a deletion before it, past the frozen position: trimmed and moved on
            let ntrim = self.fa_frz_pos - rec.pos + 1;
            let nref = als.allele(0).len() as i64;
            if ntrim >= nref {
                return Err(format!(
                    "Error: failed to trim overlapping variant at {}:{}, ntrim={} >= nref={}. Is the VCF normalized?\n",
                    self.seqname(rec),
                    rec.pos + 1,
                    ntrim,
                    nref
                ));
            }
            rec.pos += ntrim;
            rec.rlen -= ntrim;
            let p = als.off[0];
            als.b.copy_within(p + ntrim as usize..p + nref as usize, p);
            als.b[p + (nref - ntrim) as usize] = 0;
        }
        if rec.pos <= self.fa_frz_pos {
            // still fine if this is an insertion that does not follow another insertion (bcftools#888)
            if rec.pos < self.fa_frz_pos || !trim_beg || var_len == 0 || self.prev_is_insert {
                eprintln!("The site {}:{} overlaps with another variant, skipping...", self.seqname(rec), rec.pos + 1);
                return Ok(());
            }
        }

        let mut rp = als.off[0]; // ref_allele
        let mut ap = als.off[ialt]; // alt_allele
        let mut len_diff: i64;
        let mut alen: i64;
        // the variant's position in the modified sequence
        let mut idx = rec.pos - self.fa_ori_pos + self.fa_mod_off;
        if idx < 0 {
            let rl = als.at(rp).len() as i64;
            let al = als.at(ap).len() as i64;
            if als.byte(ap) == b'<' {
                rec.pos -= idx + 1;
                rec.rlen += idx + 1;
                idx = -1;
            } else if rl < -idx {
                eprintln!("Warning: ignoring overlapping variant starting at {}:{}", self.seqname(rec), rec.pos + 1);
                return Ok(());
            } else if al > -idx {
                // the REF and the ALT both overlap the sequence
                rec.pos -= idx;
                rec.rlen += idx;
                rp += (-idx) as usize;
                ap += (-idx) as usize;
                idx = 0;
            } else {
                // the REF overlaps the sequence but the ALT does not: one base left before
                rec.pos -= idx + 1;
                rec.rlen += idx + 1;
                rp += (-idx - 1) as usize;
                ap += (al - 1).max(0) as usize;
                idx = -1;
            }
        }
        let l = self.fa_buf.l;
        if (rec.rlen as u64) > (l as u64).wrapping_sub(idx as u64) {
            rec.rlen = (l as u64).wrapping_sub(idx as u64) as i64;
            if als.byte(ap) != b'<' {
                alen = als.at(ap).len() as i64;
                if alen > rec.rlen {
                    eprintln!(
                        "Warning: trimming variant \"{}\" starting at {}:{}",
                        String::from_utf8_lossy(als.at(ap)),
                        self.seqname(rec),
                        rec.pos + 1
                    );
                    if rec.rlen >= 0 {
                        als.b[ap + rec.rlen as usize] = 0;
                    }
                }
            }
        }

        // the variant is beyond the sequence read
        if idx > 0 && idx as usize >= l {
            return Ok(());
        }

        if als.byte(ap) == b'<' {
            // the reference base is not checked
            let alt = als.at(ap);
            if !alt.eq_ignore_ascii_case(b"<DEL>") && !alt.eq_ignore_ascii_case(b"<*>") && !alt.eq_ignore_ascii_case(b"<NON_REF>") {
                return Err(format!(
                    "Symbolic alleles other than <DEL>, <*> or <NON_REF> are currently not supported, e.g. \"{}\" at {}:{}.\n\
                     Please use filtering expressions to exclude such sites, for example by running with: -e 'ALT~\"<.*>\"'\n",
                    String::from_utf8_lossy(alt),
                    self.seqname(rec),
                    rec.pos + 1
                ));
            }
            if alt.eq_ignore_ascii_case(b"<DEL>") {
                if als.byte(rp + 1) != 0 && !self.multibase_ref_del_warned {
                    eprintln!(
                        "Warning: one REF base is expected with <DEL>, assuming the actual deletion starts at POS+1 at {}:{}.\n         (This warning is printed only once.)",
                        self.seqname(rec),
                        rec.pos + 1
                    );
                    self.multibase_ref_del_warned = true;
                }
                if self.mark_del != 0 {
                    // dashes instead of the deleted sequence
                    ap = als.push(&mark_del(als.at(rp), rec.rlen, None, self.mark_del));
                    alen = rec.rlen;
                    len_diff = 0;
                } else {
                    len_diff = 1 - rec.rlen;
                    ap = rp; // the first REF base precedes the event
                    alen = 1;
                }
            } else {
                // <*> or <NON_REF>, gVCF: evidence for the reference allele throughout the block
                self.freeze_ref(rec);
                return Ok(());
            }
        } else if idx >= 0 && !strncasecmp(als.at(rp), self.fa_buf.cstr_at(idx as usize), rec.rlen as usize) {
            // a SNP or an insertion after a deletion (AAC>A, C>CAA) has lost its reference base in the buffer
            let mut fail_ = true;
            if self.prev_base_pos == rec.pos && toupper(als.byte(rp)) == toupper(self.prev_base) {
                if rec.rlen == 1 {
                    fail_ = false;
                } else if strncasecmp(als.at(rp + 1), self.fa_buf.cstr_at(idx as usize + 1), (rec.rlen - 1) as usize) {
                    fail_ = false;
                }
            }
            if fail_ {
                let mut tmp = 0u8;
                let i = idx as usize;
                if (l as u64).wrapping_sub(idx as u64) > rec.rlen as u64 {
                    tmp = self.fa_buf.at(idx + rec.rlen);
                    self.fa_buf.set(idx + rec.rlen, 0);
                }
                let mut m = format!(
                    "The fasta sequence does not match the REF allele at {}:{}:\n   REF .vcf: [{}]\n   ALT .vcf: [{}]\n   REF .fa : [",
                    self.seqname(rec),
                    rec.pos + 1,
                    String::from_utf8_lossy(als.at(rp)),
                    String::from_utf8_lossy(als.at(ap))
                )
                .into_bytes();
                m.extend_from_slice(self.fa_buf.cstr_at(i));
                m.push(b']');
                m.push(if tmp != 0 { tmp } else { b' ' });
                if tmp != 0 {
                    m.extend_from_slice(self.fa_buf.cstr_at(i + rec.rlen as usize + 1));
                }
                m.push(b'\n');
                return Err(String::from_utf8_lossy(&m).into_owned());
            }
            alen = als.at(ap).len() as i64;
            len_diff = alen - rec.rlen;
            if self.mark_del != 0 && len_diff < 0 {
                ap = als.push(&mark_del(als.at(rp), rec.rlen, Some(als.at(ap)), self.mark_del));
                alen = rec.rlen;
                len_diff = 0;
            }
        } else {
            alen = als.at(ap).len() as i64;
            len_diff = alen - rec.rlen;
            if self.mark_del != 0 && len_diff < 0 {
                ap = als.push(&mark_del(als.at(rp), rec.rlen, Some(als.at(ap)), self.mark_del));
                alen = rec.rlen;
                len_diff = 0;
            }
        }

        let safe_idx = idx.max(0); // idx is negative for a deletion overlapping the start
        let c = self.fa_buf.at(safe_idx);
        let fa_case = if toupper(c) == c { TO_UPPER } else { TO_LOWER };
        self.fa_case = fa_case as i32;
        for i in 0..alen.max(0) as usize {
            let c = als.byte(ap + i);
            if ap + i < als.b.len() {
                als.b[ap + i] = if fa_case == TO_UPPER { toupper(c) } else { tolower(c) };
            }
        }
        if self.mark_ins != 0 && len_diff > 0 {
            mark_ins(&mut als, rp, ap, self.mark_ins);
        }
        if self.mark_snv != 0 {
            mark_snv(&mut als, rp, ap, self.mark_snv);
        }

        if len_diff <= 0 {
            // a deletion or an event of the same size
            if (l as u64) < (idx + rec.rlen) as u64 {
                return Err(format!(
                    "Error: fasta buffer too short at {}:{} (buf length {}, need {}). Is the reference fasta correct?\n",
                    self.seqname(rec),
                    rec.pos + 1,
                    l,
                    idx + rec.rlen
                ));
            }
            self.prev_base = self.fa_buf.at(idx + rec.rlen - 1);
            self.prev_base_pos = rec.pos + rec.rlen - 1;
            self.prev_is_insert = false;
            self.fa_frz_mod = idx + alen;
            for i in trim_beg as i64..alen {
                let c = als.byte(ap + i as usize);
                self.fa_buf.set(idx + i, c);
            }
            if len_diff != 0 {
                self.fa_buf.memmove(idx + alen, idx + rec.rlen, l as i64 - idx - rec.rlen);
            }
        } else {
            self.prev_is_insert = true;
            self.prev_base_pos = rec.pos;
            // an insertion
            self.fa_buf.ensure(l + len_diff as usize);
            self.fa_buf.memmove(idx + rec.rlen + len_diff, idx + rec.rlen, l as i64 - idx - rec.rlen);
            // the bases the insertion leaves as they are must not overwrite the variants before it:
            // 1 C T and 1 C CAA give TAA
            let mut ibeg = 0i64;
            while ibeg < alen
                && als.byte(rp + ibeg as usize) == als.byte(ap + ibeg as usize)
                && rec.pos + ibeg <= self.prev_base_pos
            {
                ibeg += 1;
            }
            for i in ibeg..alen {
                let c = als.byte(ap + i as usize);
                self.fa_buf.set(idx + i, c);
            }
            self.fa_frz_mod = idx + alen - ibeg + 1;
        }
        if len_diff != 0
            && let Some(ch) = self.chain.as_mut()
        {
            if toupper(als.byte(rp)) == toupper(als.byte(ap)) {
                // indels typically include the base before them: the block grows by one
                ch.push_gap(rec.pos + 1, rec.rlen - 1, rec.pos + 1 + self.fa_mod_off, alen - 1);
            } else {
                ch.push_gap(rec.pos, rec.rlen, rec.pos + self.fa_mod_off, alen);
            }
        }
        self.fa_buf.l = (self.fa_buf.l as i64 + len_diff) as usize;
        self.fa_mod_off += len_diff;
        self.fa_frz_pos = rec.pos + rec.rlen - 1;
        self.napplied += 1;
        Ok(())
    }

    /// mask_region: the FASTA line, before it joins the buffer.
    fn mask_region(&mut self, seq: &mut [u8]) {
        let len = seq.len() as i64;
        let start = self.fa_src_pos - len;
        let end = self.fa_src_pos;
        let chr = self.chr.clone().unwrap_or_default();
        for m in &self.masks {
            let (iseq, ov) = m.idx.overlaps(&chr, start as i32 as u32, end as i32 as u32);
            for i in ov {
                let (b, e) = m.idx.seqs[iseq].regs[i];
                let mut s = (b as i32).wrapping_sub(start as i32) as i64;
                let mut t = (e as i32).wrapping_sub(start as i32) as i64;
                if s < 0 {
                    s = 0;
                }
                if t >= len {
                    t = len - 1;
                }
                for j in s..=t {
                    let c = &mut seq[j as usize];
                    *c = match m.with {
                        MASK_UC => toupper(*c),
                        MASK_LC => tolower(*c),
                        w => w,
                    };
                }
            }
        }
    }

    /// print_chain.
    fn print_chain(&mut self) -> Res<()> {
        let Some(ch) = self.chain.as_ref() else { return Ok(()) };
        let ref_end_pos = self.fa_length + ch.ori_pos;
        let last_block_size = ref_end_pos - ch.ref_last_block_ori;
        let alt_end_pos = ch.alt_last_block_ori + last_block_size;
        let score: i64 = ch.block_lengths.iter().sum::<i64>() + last_block_size;
        self.chain_id += 1;
        let chr = String::from_utf8_lossy(self.chr.as_deref().unwrap_or_default()).into_owned();
        let mut s = format!(
            "chain {} {} {} + {} {} {} {} + {} {} {}\n",
            score as i32, chr, ref_end_pos as i32, ch.ori_pos as i32, ref_end_pos as i32, chr, alt_end_pos as i32,
            ch.ori_pos as i32, alt_end_pos as i32, self.chain_id
        );
        for n in 0..ch.block_lengths.len() {
            s.push_str(&format!("{} {} {}\n", ch.block_lengths[n] as i32, ch.ref_gaps[n] as i32, ch.alt_gaps[n] as i32));
        }
        s.push_str(&format!("{}\n\n", last_block_size as i32));
        if let Some(w) = self.fp_chain.as_mut() {
            let _ = w.write_all(s.as_bytes());
        }
        Ok(())
    }

    /// init_region: a FASTA header line (without its '>'): `name`, `name:from-to` or `name description`.
    fn init_region(&mut self, line: &[u8]) -> Res<()> {
        let line = cstr(line);
        let mut se = 0;
        while se < line.len() && !is_space(line[se]) && line[se] != b':' {
            se += 1;
        }
        let (mut from, mut to) = (0i64, 0i64);
        let name = line[..se].to_vec();
        if se < line.len() {
            let ss = se + 1;
            let (v, n) = crate::getopt::strtol(&line[ss..], 10);
            let e = ss + n;
            if n == 0 || e >= line.len() || line[e] != b'-' {
                from = 0;
            } else {
                from = v - 1;
                let ss = e + 1;
                let (v, n) = crate::getopt::strtol(&line[ss..], 10);
                let e = ss + n;
                if n == 0 || (e < line.len() && !is_space(line[e])) {
                    from = 0;
                    to = 0;
                } else {
                    to = v - 1;
                }
            }
        }
        self.rid = self.sr.r.header.rid(&name);
        if self.rid < 0 {
            eprintln!("Warning: Sequence \"{}\" not in {}", String::from_utf8_lossy(&name), self.fname);
        }
        self.chr = Some(name.clone());
        self.prev_base_pos = -1;
        self.fa_buf.l = 0;
        self.fa_length = 0;
        self.fa_end_pos = to as i32 as i64;
        self.fa_ori_pos = from as i32 as i64;
        self.fa_src_pos = from as i32 as i64;
        self.fa_mod_off = 0;
        self.fa_frz_pos = -1;
        self.fa_frz_mod = -1;
        self.fa_case = -1;
        self.rb_n = 0;

        // bcf_sr_set_regions takes 1-based coordinates
        let from1 = if from == 0 { 1 } else { from + 1 };
        let to1 = if to == 0 { MAX_CSI_COOR - 1 } else { to + 1 };
        let mut reg = name.clone();
        reg.extend_from_slice(format!(":{}-{}", from1, to1).as_bytes());
        self.sr.overlap = self.regions_overlap;
        self.sr.set_regions(&reg);

        let mut h = b">".to_vec();
        if let Some(p) = &self.chr_prefix {
            h.extend_from_slice(p);
        }
        h.extend_from_slice(line);
        h.push(b'\n');
        self.write_out(&h)?;
        if self.chain_fname.is_some() {
            self.chain = Some(Chain::new(self.fa_ori_pos));
        }
        Ok(())
    }

    /// consensus(): the FASTA a line at a time.
    fn run(&mut self, ref_fname: &str) -> Res<()> {
        let mut fasta = match open_text(ref_fname) {
            Ok(f) => f,
            Err(_) => return Err(format!("Error reading {}\n", ref_fname)),
        };
        let mut line = Vec::new();
        while let Ok(true) = fasta.getline(&mut line) {
            if line.first() == Some(&b'>') {
                // a new sequence
                self.print_chain()?;
                // the cached variants, and those a short FASTA sequence missed
                while self.rid >= 0 {
                    let Some(s) = self.next_vcf_line()? else { break };
                    let (rid, pos) = (self.obj(s).rec.rid, self.obj(s).rec.pos);
                    if rid != self.rid || (self.fa_end_pos != 0 && pos > self.fa_end_pos) {
                        break;
                    }
                    self.apply_at(s)?;
                }
                if self.absent_allele != 0 {
                    let mut pos = 0;
                    if self.rb_n > 0
                        && let Some(o) = &self.vcf_buf[self.rb_f]
                        && o.rec.rid == self.rid
                    {
                        pos = o.rec.pos;
                    }
                    self.apply_absent(pos);
                }
                self.flush_fa_buffer(0)?;
                let hdr = line[1..].to_vec();
                self.init_region(&hdr)?;
                continue;
            }
            self.fa_length += line.len() as i64;
            self.fa_src_pos += line.len() as i64;
            // whether the FASTA is upper or lower case
            if self.fa_case == -1 {
                let c = line.first().copied().unwrap_or(0);
                self.fa_case = (toupper(c) == c) as i32;
            }
            if !self.masks.is_empty() {
                self.mask_region(&mut line);
            }
            self.fa_buf.kputs(&line);

            let mut pending = false;
            while self.rid >= 0 {
                let Some(s) = self.next_vcf_line()? else { break };
                let (rid, pos, rlen) = { let r = &self.obj(s).rec; (r.rid, r.pos, r.rlen) };
                // another sequence or region: the buffer can be flushed
                if rid != self.rid || (self.fa_end_pos != 0 && pos > self.fa_end_pos) {
                    self.unread_vcf_line(s)?;
                    break;
                }
                let end_ori = self.fa_ori_pos + self.fa_buf.l as i64 - self.fa_mod_off;
                // well beyond the buffer: it can be flushed
                if end_ori <= pos {
                    self.unread_vcf_line(s)?;
                    break;
                }
                // not enough sequence in the buffer yet: read more, no flushing
                if end_ori < pos + rlen {
                    self.unread_vcf_line(s)?;
                    pending = true;
                    break;
                }
                self.apply_at(s)?;
            }
            if !pending {
                if self.absent_allele != 0 {
                    let p = self.fa_ori_pos - self.fa_mod_off + self.fa_buf.l as i64;
                    self.apply_absent(p);
                }
                self.flush_fa_buffer(60)?;
            }
        }
        while self.rid >= 0 {
            let Some(s) = self.next_vcf_line()? else { break };
            let (rid, pos) = (self.obj(s).rec.rid, self.obj(s).rec.pos);
            if rid != self.rid {
                break;
            }
            if self.fa_end_pos != 0 && pos > self.fa_end_pos {
                break;
            }
            if self.fa_ori_pos + self.fa_buf.l as i64 - self.fa_mod_off <= pos {
                break;
            }
            self.apply_at(s)?;
        }
        self.print_chain()?;
        if self.absent_allele != 0 {
            self.apply_absent(i64::MAX);
        }
        self.flush_fa_buffer(0)?;
        eprintln!("Applied {} variants", self.napplied);
        Ok(())
    }
}

/// mark_del: the ALT (or for <DEL> the REF) padded with the mark to the REF's length.
fn mark_del(r: &[u8], rlen: i64, alt: Option<&[u8]>, mark: u8) -> Vec<u8> {
    let rlen = rlen.max(0) as usize;
    let mut out = alt.unwrap_or(r).to_vec();
    out.resize(out.len().max(rlen), mark);
    out.truncate(rlen);
    out
}

/// mark_ins: the inserted bases (past the REF's length) in upper or lower case, or the mark.
fn mark_ins(als: &mut Als, rp: usize, ap: usize, mark: u8) {
    let (nref, nalt) = (als.at(rp).len(), als.at(ap).len());
    for i in nref..nalt {
        let c = als.b[ap + i];
        als.b[ap + i] = match mark {
            TO_LOWER => tolower(c),
            TO_UPPER => toupper(c),
            m => m,
        };
    }
}

/// mark_snv: the ALT bases that differ from the REF's.
fn mark_snv(als: &mut Als, rp: usize, ap: usize, mark: u8) {
    let n = als.at(rp).len().min(als.at(ap).len());
    for i in 0..n {
        let (r, a) = (als.b[rp + i], als.b[ap + i]);
        if tolower(r) != tolower(a) {
            als.b[ap + i] = match mark {
                TO_LOWER => tolower(a),
                TO_UPPER => toupper(a),
                m => m,
            };
        }
    }
}

/// hts_readlist: a comma-separated list, or a file's lines (plain or gzip; empty lines skipped).
fn read_list(s: &str, is_file: bool) -> Option<Vec<Vec<u8>>> {
    if !is_file {
        return Some(s.as_bytes().split(|&c| c == b',').map(|x| x.to_vec()).collect());
    }
    let mut lines = open_text(s).ok()?;
    let mut out = Vec::new();
    let mut line = Vec::new();
    while let Ok(true) = lines.getline(&mut line) {
        if !line.is_empty() {
            out.push(cstr(&line).to_vec());
        }
    }
    Some(out)
}

/// smpl_ilist_init with SMPL_NONE|SMPL_VERBOSE: the samples in the VCF's order, and the n the C counts (a name
/// given twice counts twice).
fn smpl_ilist(h: &super::hdr::Header, list: Option<&str>, is_file: bool) -> Res<(Vec<usize>, usize)> {
    let ns = h.n_samples();
    let Some(list) = list else { return Ok(((0..ns).collect(), ns)) };
    let negate = list.starts_with('^');
    let Some(names) = read_list(if negate { &list[1..] } else { list }, is_file) else {
        return Err(format!("Could not parse {}\n", list));
    };
    let mut mark = vec![false; ns];
    let mut n = 0usize;
    for item in &names {
        // the name ends at the first whitespace that is not escaped (a second name after it: a pair)
        let mut p = 0;
        while p < item.len() {
            if is_space(item[p]) && item[..p].iter().rev().take_while(|&&c| c == b'\\').count() % 2 == 0 {
                break;
            }
            p += 1;
        }
        let name = &item[..p];
        let i = h.sample_index(name);
        if i < 0 {
            eprintln!("No such sample: \"{}\"", String::from_utf8_lossy(name));
            continue;
        }
        mark[i as usize] = true;
        n += 1;
    }
    if negate {
        let idx: Vec<usize> = (0..ns).filter(|&i| !mark[i]).collect();
        return Ok((idx, ns.saturating_sub(n)));
    }
    Ok(((0..ns).filter(|&i| mark[i]).collect(), n))
}

/// main_consensus up to consensus(): the options and init_data. Err is the exit status of a run that stops there.
fn setup(args: &[String]) -> Result<(Cons, String), i32> {
    const OPTS: &[Opt] = &[
        o(0, "mark-del", true),
        o(0, "mark-ins", true),
        o(0, "mark-snv", true),
        o(0, "mask-with", true),
        o(b'e', "exclude", true),
        o(b'i', "include", true),
        o(b's', "sample", true),
        o(b's', "samples", true),
        o(b'S', "samples-file", true),
        o(b'I', "iupac-codes", false),
        o(b'H', "haplotype", true),
        o(b'o', "output", true),
        o(b'f', "fasta-ref", true),
        o(b'm', "mask", true),
        o(b'M', "missing", true),
        o(b'a', "absent", true),
        o(b'c', "chain", true),
        o(b'p', "prefix", true),
        o(0, "regions-overlap", true),
        o(b'v', "verbosity", true),
        o(b'h', "", false),
        o(b'?', "", false),
        o(b'1', "", false),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return Err(super::usage::fail(&e, USAGE, 1)),
    };
    let mut mark_del = 0u8;
    let (mut mark_ins, mut mark_snv) = (0u8, 0u8);
    let mut regions_overlap = 1u8;
    let mut chr_prefix: Option<Vec<u8>> = None;
    let (mut sample, mut sample_fname, mut output_fname): (Option<String>, Option<String>, Option<String>) = (None, None, None);
    let mut output_iupac = false;
    let mut filter_str: Option<String> = None;
    let mut filter_logic = 0u8;
    let mut ref_fname: Option<String> = None;
    let mut masks: Vec<(String, u8)> = Vec::new();
    let (mut absent_allele, mut missing_allele) = (0u8, 0u8);
    let mut chain_fname: Option<String> = None;
    let (mut allele, mut haplotype) = (0i32, 0i64);
    // --mark-ins and --mark-snv: uc, lc or one printable character
    let mark_arg = |v: &str, opt: &str| -> Result<u8, String> {
        let b = v.as_bytes();
        if v.eq_ignore_ascii_case("uc") {
            Ok(TO_UPPER)
        } else if v.eq_ignore_ascii_case("lc") {
            Ok(TO_LOWER)
        } else if b.len() == 1 && b[0] > 32 && b[0] < 127 {
            Ok(b[0])
        } else {
            Err(format!("The argument is not recognised: --{} {}\n", opt, v))
        }
    };
    for (n, v) in ps {
        match n.as_str() {
            "v" => {
                if let Err(m) = apply_verbosity(&v) {
                    return Err(fail(&m));
                }
            }
            "mark-del" => mark_del = v.as_bytes().first().copied().unwrap_or(0),
            "mark-ins" => match mark_arg(&v, "mark-ins") {
                Ok(m) => mark_ins = m,
                Err(e) => return Err(fail(&e)),
            },
            "mark-snv" => match mark_arg(&v, "mark-snv") {
                Ok(m) => mark_snv = m,
                Err(e) => return Err(fail(&e)),
            },
            "regions-overlap" => match v.as_str() {
                x if x.eq_ignore_ascii_case("pos") || x == "0" => regions_overlap = 0,
                x if x.eq_ignore_ascii_case("record") || x == "1" => regions_overlap = 1,
                x if x.eq_ignore_ascii_case("variant") || x == "2" => regions_overlap = 2,
                _ => return Err(fail(&format!("Could not parse: --regions-overlap {}\n", v))),
            },
            "p" => chr_prefix = Some(v.into_bytes()),
            "s" => sample = Some(v),
            "S" => sample_fname = Some(v),
            "o" => output_fname = Some(v),
            "I" => output_iupac = true,
            "e" | "i" => {
                if filter_str.is_some() {
                    return Err(fail("Error: only one -i or -e expression can be given, and they cannot be combined\n"));
                }
                filter_str = Some(v);
                filter_logic |= if n == "e" { FLT_EXCLUDE } else { FLT_INCLUDE };
            }
            "f" => ref_fname = Some(v),
            "m" => masks.push((v, b'N')),
            "mask-with" => {
                let Some(m) = masks.last_mut() else { return Err(fail("The --mask-with option must follow --mask\n")) };
                if v.eq_ignore_ascii_case("uc") {
                    m.1 = MASK_UC;
                } else if v.eq_ignore_ascii_case("lc") {
                    m.1 = MASK_LC;
                } else if v.len() != 1 {
                    return Err(fail("Expected \"lc\", \"uc\", or a single character with the --mask-with option\n"));
                } else {
                    m.1 = v.as_bytes()[0];
                }
            }
            "a" => {
                absent_allele = v.as_bytes().first().copied().unwrap_or(0);
                if v.len() > 1 {
                    return Err(fail(&format!("Expected single character with -a, got \"{}\"\n", v)));
                }
            }
            "M" => {
                missing_allele = v.as_bytes().first().copied().unwrap_or(0);
                if v.len() > 1 {
                    return Err(fail(&format!("Expected single character with -M, got \"{}\"\n", v)));
                }
            }
            "c" => chain_fname = Some(v),
            "H" => {
                let u = v.to_ascii_uppercase();
                match u.as_str() {
                    "R" => allele |= PICK_REF,
                    "A" => allele |= PICK_ALT,
                    "L" | "LR" => allele |= PICK_LONG | PICK_REF,
                    "S" | "SR" => allele |= PICK_SHORT | PICK_REF,
                    "LA" => allele |= PICK_LONG | PICK_ALT,
                    "SA" => allele |= PICK_SHORT | PICK_ALT,
                    "I" => allele |= PICK_IUPAC,
                    "1PIU" => (allele, haplotype) = (allele | PICK_IUPAC, 1),
                    "2PIU" => (allele, haplotype) = (allele | PICK_IUPAC, 2),
                    _ => {
                        let (h, k) = crate::getopt::strtol(v.as_bytes(), 10);
                        haplotype = h as i32 as i64;
                        let tail = &v[k..];
                        if k == 0 || (!tail.is_empty() && !tail.eq_ignore_ascii_case("pIu")) {
                            return Err(fail(&format!(
                                "Error: Could not parse \"--haplotype {}\", expected number of number followed with \"pIu\"\n",
                                v
                            )));
                        }
                        if !tail.is_empty() {
                            allele |= PICK_IUPAC;
                        }
                        if haplotype <= 0 {
                            return Err(fail("Error: Expected positive integer with --haplotype\n"));
                        }
                    }
                }
            }
            _ => return Err(super::usage::fail("", USAGE, 1)),
        }
    }
    let Some(fname) = rest.first().cloned() else { return Err(super::usage::fail("", USAGE, 1)) };
    if ref_fname.is_none() && !super::usage::stdin_is_tty() {
        ref_fname = Some("-".into());
    }
    let Some(ref_fname) = ref_fname else { return Err(super::usage::fail("", USAGE, 1)) };

    // init_data
    let sr = match Sr::open(&fname) {
        Ok(s) => s,
        Err(e) => return Err(fail(&e)),
    };
    let hdr = &sr.r.header;
    let mut smpl = None;
    if let Some(sf) = &sample_fname {
        match smpl_ilist(hdr, Some(sf), true) {
            Ok(s) if s.1 == 0 => return Err(fail("No matching sample found\n")),
            Ok(s) => smpl = Some(s),
            Err(e) => return Err(fail(&e)),
        }
    } else if let Some(s) = sample.as_deref().filter(|s| *s != "-") {
        match smpl_ilist(hdr, Some(s), false) {
            Ok(s) if s.1 == 0 => return Err(fail("No matching sample found\n")),
            Ok(s) => smpl = Some(s),
            Err(e) => return Err(fail(&e)),
        }
    } else if sample.is_none() {
        let s = smpl_ilist(hdr, None, false).unwrap();
        if s.1 > 0 {
            smpl = Some(s);
        }
    }
    let (mut iupac_gts, mut isample) = (false, -1i64);
    if let Some((idx, n)) = &smpl {
        if haplotype != 0 || allele != 0 {
            if *n > 1 {
                return Err(fail("Too many samples, only one can be used with -H; check the -s,-S options\n"));
            }
            isample = idx.first().map(|&i| i as i64).unwrap_or(-1);
        } else {
            iupac_gts = true;
            if *n == 1 {
                let name = idx.first().map(|&i| String::from_utf8_lossy(&hdr.samples[i]).into_owned()).unwrap_or_default();
                eprintln!("Note: applying IUPAC codes based on FORMAT/GT in sample {}", name);
            } else {
                eprintln!("Note: applying IUPAC codes based on FORMAT/GT in {} samples", n);
            }
        }
    } else if output_iupac {
        eprintln!("Note: applying IUPAC codes based on REF,ALT{}", if hdr.n_samples() > 0 { ", ignoring samples" } else { "" });
    } else {
        eprintln!("Note: applying REF,ALT variants{}", if hdr.n_samples() > 0 { ", ignoring samples" } else { "" });
    }
    let mut mk = Vec::new();
    for (f, w) in masks {
        let Some(idx) = load_regidx(&f) else { return Err(fail("Failed to initialize mask regions\n")) };
        mk.push(Mask { with: w, idx });
    }
    let mut fp_chain = None;
    if let Some(c) = &chain_fname {
        match std::fs::File::create(c) {
            Ok(f) => fp_chain = Some(std::io::BufWriter::new(f)),
            Err(e) => return Err(fail(&format!("Failed to create {}: {}\n", c, strerror(&e)))),
        }
    }
    let out: Box<dyn Write> = match &output_fname {
        Some(f) => match std::fs::File::create(f) {
            Ok(f) => Box::new(std::io::BufWriter::with_capacity(1 << 16, f)),
            Err(e) => {
                if let Some(mut c) = fp_chain {
                    let _ = c.flush();
                }
                return Err(fail(&format!("Failed to create {}: {}\n", f, strerror(&e))));
            }
        },
        None => Box::new(std::io::BufWriter::with_capacity(1 << 16, std::io::stdout().lock())),
    };
    let gt_id = hdr.id(b"GT");
    let mut filter = None;
    if let Some(e) = &filter_str {
        match Filter::new(hdr, e.as_bytes()) {
            Ok(f) => filter = Some(f),
            Err(e) => {
                if let Some(mut c) = fp_chain {
                    let _ = c.flush();
                }
                return Err(fail(&format!("{}\n", e)));
            }
        }
    }
    let c = Cons {
        fa_buf: FaBuf::default(),
        fa_ori_pos: 0,
        fa_frz_pos: 0,
        fa_mod_off: 0,
        fa_frz_mod: 0,
        fa_end_pos: 0,
        fa_length: 0,
        fa_case: 0,
        fa_src_pos: 0,
        prev_base: 0,
        prev_base_pos: 0,
        prev_is_insert: false,
        vcf_buf: (0..100).map(|_| None).collect(),
        rb_f: 0,
        rb_n: 0,
        rid: -1,
        chr: None,
        chr_prefix,
        masks: mk,
        chain_id: 0,
        chain: None,
        filter,
        filter_logic,
        sr,
        out,
        fp_chain,
        output_iupac,
        iupac_gts,
        haplotype,
        allele,
        isample,
        napplied: 0,
        iupac_bitmask: Vec::new(),
        iupac_als: Vec::new(),
        regions_overlap,
        fname,
        output_fname,
        chain_fname,
        missing_allele,
        absent_allele,
        mark_del,
        mark_ins,
        mark_snv,
        smpl,
        gt_id,
        warned_haplotype: false,
        multibase_ref_del_warned: false,
    };
    Ok((c, ref_fname))
}

pub fn main_consensus(args: &[String]) -> i32 {
    let (mut c, ref_fname) = match setup(args) {
        Ok(x) => x,
        Err(code) => return code,
    };
    let r = c.run(&ref_fname);
    // exit() and fclose flush what was written, on an error too
    let flushed = c.out.flush();
    let chain_flushed = c.fp_chain.as_mut().map(|w| w.flush()).unwrap_or(Ok(()));
    if let Err(e) = r {
        return fail(&e);
    }
    if chain_flushed.is_err() {
        return fail(&format!("Close failed: {}\n", c.chain_fname.as_deref().unwrap_or("(null)")));
    }
    if flushed.is_err() {
        return fail(&format!("Close failed: {}\n", c.output_fname.as_deref().unwrap_or("(null)")));
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    // The inputs (VCF columns written with spaces, made tabs) and what bcftools 1.25 writes for them.
    const REF: &str = ">chrM
GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG
CTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC
tggcatttttattacactcaGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGC
GCGCCCTCCTGAAGTGCGTG
>chr2 second
gacactcgctatgaatctctgatttacccactctgccaaactccagcgcggtcagttccatcaccctaag
taaccgaataatgcgttcgc
";
    /// `samtools faidx REF chrM:20-80 chrM:150-200 chr2:1-40`
    const SUB: &str = ">chrM:20-80
CATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTG
T
>chrM:150-200
CTCGGGTAATTTTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTG
>chr2:1-40
gacactcgctatgaatctctgatttacccactctgccaaa
";
    const HDR: &str = "##fileformat=VCFv4.2
##contig=<ID=chrM,length=200>
##contig=<ID=chr2,length=90>
";

    struct Dir(std::path::PathBuf);

    impl Dir {
        fn new(name: &str) -> Dir {
            let d = std::env::temp_dir().join(format!("samtools-rs-consensus-{}-{name}", std::process::id()));
            std::fs::create_dir_all(&d).unwrap();
            Dir(d)
        }
        fn p(&self, f: &str) -> String {
            self.0.join(f).to_str().unwrap().to_string()
        }
        fn write(&self, f: &str, s: &str) -> String {
            std::fs::write(self.p(f), s).unwrap();
            self.p(f)
        }
        /// A VCF (spaces for tabs) bgzipped and indexed by this port's `bcftools view -Oz` and `bcftools index`.
        fn vcf(&self, name: &str, text: &str) -> String {
            let v = self.write(&format!("{name}.vcf"), &text.replace(' ', "\t"));
            let gz = self.p(&format!("{name}.vcf.gz"));
            let s = |a: &[&str]| a.iter().map(|x| x.to_string()).collect::<Vec<_>>();
            assert_eq!(super::super::cmd::main(s(&["view", "--no-version", "-Oz", "-o", &gz, &v])), 0);
            assert_eq!(super::super::cmd::main(s(&["index", "-f", &gz])), 0);
            gz
        }
    }

    impl Drop for Dir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    /// consensus with these arguments and `-o out.fa`: the variants applied (or error()'s message), and the FASTA.
    fn consensus(d: &Dir, args: &[&str]) -> (Result<i64, String>, String) {
        let mut a = vec!["consensus".to_string(), "-o".into(), d.p("out.fa")];
        a.extend(args.iter().map(|x| x.to_string()));
        let Ok((mut c, rf)) = setup(&a) else { panic!("setup failed: {a:?}") };
        let r = c.run(&rf).map(|_| c.napplied);
        c.out.flush().unwrap();
        if let Some(w) = c.fp_chain.as_mut() {
            w.flush().unwrap();
        }
        drop(c);
        (r, std::fs::read_to_string(d.p("out.fa")).unwrap())
    }

    /// GenACGT's call: a sites-only VCF (SNPs, an insertion, a deletion across a line end, an MNP, a SNP in a
    /// lowercase stretch, a deletion to the last base) and a mask (a SNP under it is not applied), two sequences.
    #[test]
    fn sites_only_with_mask() {
        let d = Dir::new("sites");
        let fa = d.write("t.fa", REF);
        let bed = d.write("m.bed", "chrM\t100\t110\nchr2\t0\t5\n");
        let vcf = d.vcf(
            "g",
            &(HDR.to_string()
                + "#CHROM POS ID REF ALT QUAL FILTER INFO
chrM 1 . G T . PASS .
chrM 30 . A ATTT . PASS .
chrM 58 . TCGCT T . PASS .
chrM 75 . AA CC . PASS .
chrM 105 . G T . PASS .
chrM 125 . A C . PASS .
chrM 196 . GCGTG G . PASS .
chr2 10 . T A . PASS .
"),
        );
        let want = ">chrM
TCTAAAGACAATTACATAACATACACGTCATTTGCACGAAACTTGTTGGCCCAGTGTGAA
TTAAGGGTTAAGTCCGTGTGATGCATACGCCTTTACTTGNNNNNNNNNNCCCATCGGACt
ggcctttttattacactcaGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCG
CGCCCTCCTGAAGTG
>chr2 second
NNNNNtcgcaatgaatctctgatttacccactctgccaaactccagcgcggtcagttcca
tcaccctaagtaaccgaataatgcgttcgc
";
        assert_eq!(consensus(&d, &["-f", &fa, "-m", &bed, &vcf]), (Ok(7), want.to_string()));
    }

    /// A sample's GT: IUPAC codes by default (a het SNP, two ALTs), a deletion with SNPs inside it and on its last
    /// base (skipped), C>A then C>CAA at one position, a missing GT, a GT 0 (its REF applied and counted), a haploid
    /// GT, an insertion on the last base of a deletion; then -H 1, and -H 2 with -M.
    #[test]
    fn genotypes_overlaps_and_haplotypes() {
        let d = Dir::new("gt");
        let fa = d.write("t.fa", REF);
        let vcf = d.vcf(
            "gt",
            &(HDR.to_string()
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S
chrM 5 . A C . PASS . GT 0/1
chrM 10 . A C,G . PASS . GT 1/2
chrM 20 . CATA C . PASS . GT 1
chrM 21 . A C . PASS . GT 1
chrM 23 . A C . PASS . GT 1
chrM 30 . A C . PASS . GT 1
chrM 30 . A AAA . PASS . GT 1
chrM 40 . T A . PASS . GT ./.
chrM 45 . G T . PASS . GT 0
chrM 50 . A C . PASS . GT 1
chrM 61 . CTT C . PASS . GT 1|0
chrM 63 . T TGG . PASS . GT 1
"),
        );
        let chr2 = ">chr2 second
gacactcgctatgaatctctgatttacccactctgccaaactccagcgcggtcagttcca
tcaccctaagtaaccgaataatgcgttcgc
";
        let iupac = ">chrM
GCTAMAGACSATTACATAACCACGTCCAAGCACGAAACTTGTTGGCCCCGTGTGAATCGC
GGAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACt
ggcatttttattacactcaGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCG
CGCCCTCCTGAAGTGCGTG
";
        assert_eq!(consensus(&d, &["-f", &fa, &vcf]), (Ok(9), iupac.to_string() + chr2));
        let h1 = ">chrM
GCTAAAGACCATTACATAACCACGTCCAAGCACGAAACTTGTTGGCCCCGTGTGAATCGC
GGAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACt
ggcatttttattacactcaGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCG
CGCCCTCCTGAAGTGCGTG
";
        assert_eq!(consensus(&d, &["-f", &fa, "-H", "1", &vcf]), (Ok(7), h1.to_string() + chr2));
        let h2 = ">chrM
GCTACAGACGATTACATAACATACACGTCAGCACGAAAC-TGTTGGCCCAGTGTGAATCG
CTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC
tggcatttttattacactcaGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGC
GCGCCCTCCTGAAGTGCGTG
";
        assert_eq!(consensus(&d, &["-f", &fa, "-H", "2", "-M", "-", &vcf]), (Ok(3), h2.to_string() + chr2));
    }

    /// samtools faidx regions (`>chr:from-to`): a deletion that starts before its region, one per region; the chain
    /// file; --regions-overlap 0 leaves out the record that starts before the region.
    #[test]
    fn faidx_regions_and_chain() {
        let d = Dir::new("regions");
        let fa = d.write("sub.fa", SUB);
        let vcf = d.vcf(
            "r",
            &(HDR.to_string()
                + "#CHROM POS ID REF ALT QUAL FILTER INFO
chrM 18 . AACAT A . PASS .
chrM 25 . A C . PASS .
chrM 70 . T TCC . PASS .
chrM 150 . C G . PASS .
chrM 160 . TTTG T . PASS .
chr2 3 . C G . PASS .
"),
        );
        let ch = d.p("ch.txt");
        let want = ">chrM:20-80
ACCCGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTCCAAGTAAGTGT
>chrM:150-200
GTCGGGTAATTACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTG
>chr2:1-40
gagactcgctatgaatctctgatttacccactctgccaaa
";
        assert_eq!(consensus(&d, &["-f", &fa, "-c", &ch, &vcf]), (Ok(6), want.to_string()));
        let chain = "chain 58 chrM 80 + 19 80 chrM 79 + 19 79 1
0 3 0
48 0 2
10

chain 48 chrM 200 + 149 200 chrM 197 + 149 197 2
11 3 0
37

chain 40 chr2 40 + 0 40 chr2 40 + 0 40 3
40

";
        assert_eq!(std::fs::read_to_string(&ch).unwrap(), chain);
        let ov0 = ">chrM:20-80
CATACCCGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTCCAAGTAAG
TGT
>chrM:150-200
GTCGGGTAATTACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTG
>chr2:1-40
gagactcgctatgaatctctgatttacccactctgccaaa
";
        assert_eq!(consensus(&d, &["-f", &fa, "--regions-overlap", "0", &vcf]), (Ok(5), ov0.to_string()));
    }

    /// A REF that does not match the reference after a deletion in the same line: error()'s message prints the
    /// buffer as a C string, the bases the deletion left past its end included (TCG); only the header line was written.
    #[test]
    fn ref_mismatch_prints_the_buffer() {
        let d = Dir::new("badref");
        let fa = d.write("t.fa", REF);
        let vcf = d.vcf(
            "bad",
            &(HDR.to_string()
                + "#CHROM POS ID REF ALT QUAL FILTER INFO
chrM 10 . AATT A . PASS .
chrM 30 . C A . PASS .
"),
        );
        let msg = "The fasta sequence does not match the REF allele at chrM:30:
   REF .vcf: [C]
   ALT .vcf: [A]
   REF .fa : [A]GCACGAAACTTGTTGGCCCAGTGTGAATCGTCG
";
        assert_eq!(consensus(&d, &["-f", &fa, &vcf]), (Err(msg.to_string()), ">chrM\n".to_string()));
    }

    /// The variant types htslib keeps in each bcf1_t. An `<INS>` on the last base of a deletion is skipped as an
    /// overlap only when its length reads 0; htslib leaves it as the object's last record set it: after a SNP (1) the
    /// C goes on to refuse the symbolic ALT, after a `<*>` block (0) it skips it. A TYPE expression has the types
    /// worked out before consensus rewrites the alleles to IUPAC codes, and they are not worked out again: REF AT,
    /// ALTs AGT and AGC, GT 1/2 make AGY, an insertion (applied after the SNP at its position) by the types of AGT,
    /// an overlap by AGY's.
    #[test]
    fn variant_types_kept_in_the_record() {
        let d = Dir::new("vartypes");
        let fa = d.write("r.fa", ">c\nGGGGGATGGGGGGGGGGGGG\n");
        let hdr = "##fileformat=VCFv4.2
##contig=<ID=c,length=20>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
";
        let ins = |first: &str| {
            format!(
                "{hdr}#CHROM POS ID REF ALT QUAL FILTER INFO
c 3 . {first}
c 6 . A C . PASS .
c 9 . GG G . PASS .
c 10 . G <INS> . PASS .
"
            )
        };
        let after_snp = d.vcf("snp", &ins("G A . PASS ."));
        let refuse = "Symbolic alleles other than <DEL>, <*> or <NON_REF> are currently not supported, e.g. \"<INS>\" at c:10.
Please use filtering expressions to exclude such sites, for example by running with: -e 'ALT~\"<.*>\"'
";
        assert_eq!(consensus(&d, &["-f", &fa, &after_snp]), (Err(refuse.to_string()), ">c\n".to_string()));
        let after_block = d.vcf("block", &ins("G <*> . PASS END=3"));
        assert_eq!(consensus(&d, &["-f", &fa, &after_block]), (Ok(2), ">c\nGGGGGCTGGGGGGGGGGGG\n".to_string()));

        let iupac = d.vcf(
            "iupac",
            &format!(
                "{hdr}#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT S
c 6 . A C . PASS . GT 1
c 6 . AT AGT,AGC . PASS . GT 1/2
"
            ),
        );
        assert_eq!(consensus(&d, &["-f", &fa, &iupac]), (Ok(1), ">c\nGGGGGCTGGGGGGGGGGGGG\n".to_string()));
        assert_eq!(
            consensus(&d, &["-f", &fa, "-e", "TYPE=\"ref\"", &iupac]),
            (Ok(2), ">c\nGGGGGCGYGGGGGGGGGGGGG\n".to_string())
        );
    }

    /// htslib's bcf_set_variant_type, (type, n) as bcf_has_variant_type and bcf_variant_length give them for these
    /// pairs (htslib 1.25 called from C); None where the C leaves n as the record before had it (symbolic, breakends).
    #[test]
    fn variant_types() {
        let cases: &[(&str, &str, i32, Option<i64>)] = &[
            ("A", "C", 1, Some(1)),
            ("A", "A", 0, Some(0)),
            ("A", ".", 0, Some(0)),
            ("A", "*", 32, Some(0)),
            ("A", "X", 0, Some(0)),
            ("A", "<*>", 0, Some(0)),
            ("A", "<NON_REF>", 0, Some(0)),
            ("A", "<DEL>", 8, None),
            ("A", "ATT", 68, Some(2)),
            ("ATT", "A", 132, Some(-2)),
            ("ACGT", "AGGT", 1, Some(1)),
            ("ACGT", "TCGA", 2, Some(4)),
            ("ACG", "TG", 8, Some(-1)),
            ("AC", "TCC", 8, Some(1)),
            ("ACGTA", "ATA", 132, Some(-2)),
            ("A", "A[chr1:5[", 16, None),
            ("A", "]chr1:5]A", 16, None),
            ("a", "A", 1, Some(1)),
            ("ACG", "AG", 132, Some(-1)),
            ("AGT", "ACGT", 68, Some(1)),
            ("CAT", "CT", 132, Some(-1)),
            ("G", "GTA", 68, Some(2)),
            ("TTA", "T", 132, Some(-2)),
        ];
        for &(r, a, t, n) in cases {
            assert_eq!(variant_type(r.as_bytes(), a.as_bytes()), (t, n), "{r} {a}");
        }
    }
}
