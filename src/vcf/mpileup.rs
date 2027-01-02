//! bcftools 1.25 mpileup (mpileup.c, bam_sample.c, regidx.c): options, samples from @RG/-G, the -r/-R region
//! loop over the BAM index, read filtering (mplp_func), partial BAQ (mplp_realn), and the BCF/VCF records of
//! bam2bcf.c's bcf_call2bcf. The classic indel model only (no --indels-2.0/--indels-cns).

use super::b2b::*;
use super::b2b_indel::gap_prep;
use super::baq::{Realn, RealnJob, SEQ_NT16_TABLE, realn_finish, realn_prepare, sam_cap_mapq, sam_prob_realn};
use super::hdr::Header as VHeader;
use super::fuse::{MpOut, SnpSite};
use super::io::{IndexFmt, Writer};
use super::plp::{CD_INDEL, CD_REALN, CD_SOFT_CLIP, Feeder, Mplp, Node, Pileup1, cd_sample};
use super::rec::{BT_CHAR, BT_NULL, Record as VRec, enc_int1, enc_size, enc_vchar, enc_vfloat, enc_vint};
use crate::bam::{BAM_FDUP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FSECONDARY, BAM_FUNMAP, Header, Record};
use crate::view::Rd;
use crate::idxload::Index;
use std::collections::HashMap;
use std::rc::Rc;

const MPLP_NO_ORPHAN: u32 = 1 << 3;
const MPLP_REALN: u32 = 1 << 4;
const MPLP_NO_INDEL: u32 = 1 << 5;
const MPLP_REDO_BAQ: u32 = 1 << 6;
const MPLP_ILLUMINA13: u32 = 1 << 7;
const MPLP_SMART_OVERLAPS: u32 = 1 << 12;
const MPLP_REALN_PARTIAL: u32 = 1 << 13;

const REGIDX_MAX: u32 = 2147483646;

fn atoi(s: &str) -> i32 {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && (b[i] == b' ' || (b'\t'..=b'\r').contains(&b[i])) {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let mut v: i64 = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        v = v.wrapping_mul(10).wrapping_add((b[i] - b'0') as i64);
        i += 1;
    }
    (if neg { -v } else { v }) as i32
}

/// strtod on a decimal prefix (leading space, sign, digits, fraction, exponent): (value, bytes used; 0 when no
/// number was read).
fn strtod(s: &[u8]) -> (f64, usize) {
    let mut i = 0;
    while i < s.len() && isspace(s[i]) {
        i += 1;
    }
    let start = i;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    let digits = |i: &mut usize| {
        let b = *i;
        while *i < s.len() && s[*i].is_ascii_digit() {
            *i += 1;
        }
        *i - b
    };
    let mut nd = digits(&mut i);
    if i < s.len() && s[i] == b'.' {
        i += 1;
        nd += digits(&mut i);
    }
    if nd == 0 {
        return (0., 0);
    }
    if i < s.len() && (s[i] == b'e' || s[i] == b'E') {
        let mut j = i + 1;
        if j < s.len() && (s[j] == b'+' || s[j] == b'-') {
            j += 1;
        }
        if digits(&mut j) > 0 {
            i = j;
        }
    }
    let v = std::str::from_utf8(&s[start..i]).ok().and_then(|t| t.parse::<f64>().ok()).unwrap_or(0.);
    (v, i)
}

// ---------------------------------------------------------------- samples (bam_sample.c)

struct BFile {
    fname: String,
    rg2idx: Option<HashMap<Vec<u8>, i32>>,
    default_idx: i32,
}

#[derive(Default)]
struct BamSmpl {
    files: Vec<BFile>,
    ignore_rg: bool,
    smpl: Vec<Vec<u8>>,
    name2idx: HashMap<Vec<u8>, i32>,
    rg_list: Option<HashMap<Vec<u8>, Vec<u8>>>,
    rg_logic: bool,
}

fn split_ws_fields(row: &[u8], nmax: usize) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    let mut p = 0;
    let isspace = |c: u8| c == b' ' || (b'\t'..=b'\r').contains(&c);
    for f in 0..nmax {
        if f > 0 {
            if p >= row.len() {
                break;
            }
            while p < row.len() && isspace(row[p]) {
                p += 1;
            }
        }
        let mut fld = Vec::new();
        let mut escaped = false;
        while p < row.len() {
            let c = row[p];
            if c == b'\\' && !escaped {
                escaped = true;
                p += 1;
                continue;
            }
            if isspace(c) && !escaped {
                break;
            }
            fld.push(c);
            escaped = false;
            p += 1;
        }
        out.push(fld);
    }
    out
}

impl BamSmpl {
    fn add_readgroup(&mut self, fi: usize, rg_id: &[u8], smpl_name: Option<&[u8]>) {
        let mut ismpl = -1;
        if let Some(name) = smpl_name {
            match self.name2idx.get(name) {
                Some(&i) => ismpl = i,
                None => {
                    self.smpl.push(name.to_vec());
                    ismpl = (self.smpl.len() - 1) as i32;
                    self.name2idx.insert(name.to_vec(), ismpl);
                }
            }
        }
        let file = &mut self.files[fi];
        if rg_id == b"*" {
            file.default_idx = ismpl;
            return;
        }
        let h = file.rg2idx.get_or_insert_with(HashMap::new);
        if h.contains_key(rg_id) {
            return;
        }
        h.insert(rg_id.to_vec(), ismpl);
    }

    /// bsmpl_keep_readgroup: (keep, new sample name)
    fn keep_readgroup(&self, fi: usize, rg_id: &[u8]) -> (bool, Option<Vec<u8>>) {
        let list = self.rg_list.as_ref().unwrap();
        let fname = self.files[fi].fname.as_bytes();
        let mut rg_smpl = list.get(rg_id);
        if rg_smpl.is_none() {
            let mut k = rg_id.to_vec();
            k.push(b'\t');
            k.extend_from_slice(fname);
            rg_smpl = list.get(&k);
        }
        if rg_smpl.is_none() {
            let mut k = b"*\t".to_vec();
            k.extend_from_slice(fname);
            rg_smpl = list.get(&k);
        }
        if rg_smpl.is_none() && self.rg_logic {
            return (false, None);
        }
        if rg_smpl.is_some() && !self.rg_logic {
            return (false, None);
        }
        match rg_smpl {
            Some(v) if v.first() != Some(&b'\t') => (true, Some(v.clone())),
            _ => (true, None),
        }
    }

    /// bam_smpl_add_bam: the file's index, or -1 when it has no usable read group.
    fn add_bam(&mut self, text: &[u8], fname: &str) -> i32 {
        self.files.push(BFile { fname: fname.to_string(), rg2idx: None, default_idx: -1 });
        let fi = self.files.len() - 1;
        if self.ignore_rg {
            self.add_readgroup(fi, b"*", Some(fname.as_bytes()));
            return fi as i32;
        }
        let mut bam_smpls: std::collections::HashSet<Vec<u8>> = std::collections::HashSet::new();
        let mut first_smpl = -1i32;
        let mut nskipped = 0;
        let find = |h: &[u8], from: usize, pat: &[u8]| -> Option<usize> {
            if from > h.len() {
                return None;
            }
            h[from..].windows(pat.len()).position(|w| w == pat).map(|x| x + from)
        };
        let mut p: Option<usize> = Some(0);
        while let Some(pp) = p {
            let Some(q) = find(text, pp, b"@RG") else { break };
            let eol = text[q + 3..].iter().position(|&c| c == b'\n').map(|x| x + q + 3);
            if q > 0 && text[q - 1] != b'\n' {
                p = eol;
                continue;
            }
            let p2 = q + 3;
            let qid = find(text, p2, b"\tID:").map(|x| x + 4);
            let rsm = find(text, p2, b"\tSM:").map(|x| x + 4);
            let (Some(qi), Some(ri)) = (qid, rsm) else { break };
            let end_of = |s: usize| {
                s + text[s..].iter().position(|&c| c == 0 || c == b'\t' || c == b'\n').unwrap_or(text.len() - s)
            };
            let id = text[qi..end_of(qi)].to_vec();
            let mut r = text[ri..end_of(ri)].to_vec();
            if id == b"*" || id == b"?" {
                eprintln!(
                    "Error: the read group IDs \"*\" and \"?\" have a special meaning in the mpileup code. Please fix the code or the bam: {fname}"
                );
                std::process::exit(255);
            }
            let mut accept = true;
            if self.rg_list.is_some() {
                let (k, ren) = self.keep_readgroup(fi, &id);
                accept = k;
                if let Some(ren) = ren {
                    r = ren;
                }
            }
            if accept {
                self.add_readgroup(fi, &id, Some(&r));
            } else {
                self.add_readgroup(fi, &id, None);
                nskipped += 1;
            }
            if first_smpl < 0 {
                if let Some(&i) = self.name2idx.get(&r) {
                    first_smpl = i;
                }
            }
            bam_smpls.insert(r);
            p = eol;
        }
        let nsmpls = bam_smpls.len();
        let mut smpl_name: Option<Vec<u8>> = None;
        let mut accept_null_rg = true;
        if self.rg_list.is_some() {
            let (k, ren) = self.keep_readgroup(fi, b"?");
            if !k {
                accept_null_rg = false;
            } else {
                smpl_name = ren;
            }
        }
        if !accept_null_rg && first_smpl == -1 {
            self.files.pop();
            return -1;
        }
        if !accept_null_rg {
            return fi as i32;
        }
        if nsmpls == 1 && nskipped == 0 {
            self.files[fi].default_idx = first_smpl;
            return fi as i32;
        }
        let name = match smpl_name {
            Some(n) => n,
            None => {
                if first_smpl == -1 {
                    fname.as_bytes().to_vec()
                } else {
                    self.smpl[first_smpl as usize].clone()
                }
            }
        };
        self.add_readgroup(fi, b"?", Some(&name));
        fi as i32
    }

    /// bam_smpl_get_sample_id
    fn sample_id(&self, fi: usize, b: &Record) -> i32 {
        let file = &self.files[fi];
        if file.default_idx >= 0 {
            return file.default_idx;
        }
        let Some(h) = file.rg2idx.as_ref() else { return -1 };
        let rg: &[u8] = match b.aux_find(*b"RG") {
            Some(t) => {
                let v = &b.data[t + 1..];
                &v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())]
            }
            None => b"?",
        };
        if let Some(&i) = h.get(rg) {
            return i;
        }
        if let Some(&i) = h.get(b"?".as_slice()) {
            return i;
        }
        -1
    }

    /// bam_smpl_add_readgroups(list, is_file=1)
    fn add_readgroups(&mut self, list: &str) -> Result<(), String> {
        let (list, logic) = match list.strip_prefix('^') {
            Some(l) => (l, false),
            None => (list, true),
        };
        self.rg_logic = logic;
        // hts_readlist: an unreadable file reads as an empty list, which mpileup ignores
        let Ok(data) = std::fs::read(list) else { return Ok(()) };
        let mut rows = Vec::new();
        for l in data.split(|&c| c == b'\n') {
            let mut l = l;
            if l.last() == Some(&b'\r') {
                l = &l[..l.len() - 1];
            }
            if !l.is_empty() {
                rows.push(l.to_vec());
            }
        }
        if rows.is_empty() {
            return Ok(());
        }
        let map = self.rg_list.get_or_insert_with(HashMap::new);
        for row in rows {
            let f = split_ws_fields(&row, 3);
            let mut f1 = f.first().cloned().unwrap_or_default();
            let mut f2 = f.get(1).cloned().unwrap_or_default();
            let f3 = f.get(2).cloned().unwrap_or_default();
            if !f3.is_empty() {
                f1.push(b'\t');
                f1.extend_from_slice(&f2);
                f2 = f3;
            }
            let val = if f2.is_empty() { b"\t".to_vec() } else { f2 };
            match map.get(&f1) {
                None => {
                    map.insert(f1, val);
                }
                Some(v) if *v != val => {
                    eprintln!(
                        "Error: The read group \"{}\" was assigned to two different samples: \"{}\" and \"{}\"",
                        String::from_utf8_lossy(&f1),
                        String::from_utf8_lossy(v),
                        String::from_utf8_lossy(&val)
                    );
                    std::process::exit(255);
                }
                _ => {}
            }
        }
        Ok(())
    }
}

// ---------------------------------------------------------------- regions (regidx.c)

struct RegList {
    seq: Vec<u8>,
    regs: Vec<(u32, u32)>,
    unsorted: bool,
}

#[derive(Default)]
struct RegIdx {
    seqs: Vec<RegList>,
    seq2idx: HashMap<Vec<u8>, usize>,
}

fn isspace(c: u8) -> bool {
    c == b' ' || (b'\t'..=b'\r').contains(&c)
}

impl RegIdx {
    fn push(&mut self, chr: &[u8], mut beg: u32, mut end: u32) {
        if beg > REGIDX_MAX {
            beg = REGIDX_MAX;
        }
        if end > REGIDX_MAX {
            end = REGIDX_MAX;
        }
        if beg > end {
            std::mem::swap(&mut beg, &mut end);
        }
        let i = match self.seq2idx.get(chr) {
            Some(&i) => i,
            None => {
                self.seqs.push(RegList { seq: chr.to_vec(), regs: Vec::new(), unsorted: false });
                self.seq2idx.insert(chr.to_vec(), self.seqs.len() - 1);
                self.seqs.len() - 1
            }
        };
        let l = &mut self.seqs[i];
        l.regs.push((beg, end));
        let n = l.regs.len();
        if !l.unsorted && n > 1 && cmp_regs(l.regs[n - 2], l.regs[n - 1]) == std::cmp::Ordering::Greater {
            l.unsorted = true;
        }
    }

    fn nregs(&self) -> usize {
        self.seqs.iter().map(|s| s.regs.len()).sum()
    }

    /// The regions in iteration order (regitr_loop with merge_overlaps).
    fn flatten(mut self) -> Vec<(Vec<u8>, u32, u32)> {
        let mut out = Vec::new();
        for l in &mut self.seqs {
            if l.unsorted {
                l.regs.sort_by(|a, b| cmp_regs(*a, *b));
            }
            let mut j = 1;
            while j < l.regs.len() {
                if l.regs[j - 1].1 < l.regs[j].0 {
                    j += 1;
                    continue;
                }
                if l.regs[j - 1].1 < l.regs[j].1 {
                    l.regs[j - 1].1 = l.regs[j].1;
                }
                l.regs.remove(j);
            }
            for &(b, e) in &l.regs {
                out.push((l.seq.clone(), b, e));
            }
        }
        out
    }
}

fn cmp_regs(a: (u32, u32), b: (u32, u32)) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    if a.0 < b.0 {
        return Less;
    }
    if a.0 > b.0 {
        return Greater;
    }
    if a.1 < b.1 {
        return Greater;
    }
    if a.1 > b.1 {
        return Less;
    }
    Equal
}

/// regidx_parse_reg / regidx_parse_tab: Ok(None) skips the line.
fn parse_reg_line(line: &[u8], tab: bool) -> Result<Option<(Vec<u8>, u32, u32)>, ()> {
    let mut ss = 0;
    while ss < line.len() && isspace(line[ss]) {
        ss += 1;
    }
    if ss >= line.len() || line[ss] == b'#' {
        return Ok(None);
    }
    let mut se = ss;
    if tab {
        while se < line.len() && !isspace(line[se]) {
            se += 1;
        }
    } else {
        while se < line.len() && line[se] != b':' {
            se += 1;
        }
    }
    let chr = line[ss..se].to_vec();
    if se >= line.len() {
        return Ok(Some((chr, 0, REGIDX_MAX)));
    }
    let ss = se + 1;
    let (v, n) = strtod(&line[ss..]);
    let what = if tab { "tab" } else { "reg" };
    if n == 0 {
        eprintln!("Could not parse {what} line: {}", String::from_utf8_lossy(line));
        return Err(());
    }
    let mut beg = v as u32;
    if beg == 0 {
        eprintln!("Could not parse {what} line, expected 1-based coordinate: {}", String::from_utf8_lossy(line));
        return Err(());
    }
    beg -= 1;
    let se = ss + n;
    let at = |i: usize| if i < line.len() { line[i] } else { 0 };
    let end;
    if at(se) == 0 || at(se + 1) == 0 {
        end = if !tab && at(se) == b'-' { REGIDX_MAX } else { beg };
    } else {
        let ss2 = se + 1;
        let (v2, n2) = strtod(&line[ss2..]);
        let se2 = ss2 + n2;
        if n2 == 0 || (tab && at(se2) != 0 && !isspace(at(se2))) {
            end = beg;
        } else if v2 as u32 == 0 {
            eprintln!("Could not parse {what} line, expected 1-based coordinate: {}", String::from_utf8_lossy(line));
            return Err(());
        } else {
            end = v2 as u32 - 1;
        }
    }
    Ok(Some((chr, beg, end)))
}

// ---------------------------------------------------------------- reference (faidx_fetch_seq)

/// The -f reference: htslib's fai (plain, or BGZF through its .gzi), as faidx_fetch_seq reads it.
type Fasta = crate::faidx::Reference;

/// mplp_ref_t: the last two sequences fetched.
struct RefCache {
    slots: [(i32, Option<Rc<Vec<u8>>>); 2],
}

impl RefCache {
    fn get(&mut self, fa: Option<&Fasta>, h: &Header, tid: i32) -> Option<Rc<Vec<u8>>> {
        let fa = fa?;
        if tid == self.slots[0].0 {
            return self.slots[0].1.clone();
        }
        if tid == self.slots[1].0 {
            self.slots.swap(0, 1);
            return self.slots[0].1.clone();
        }
        self.slots[1] = std::mem::replace(&mut self.slots[0], (-1, None));
        let name = h.names.get(tid as usize)?;
        match fa.fetch_seq(name) {
            Some(s) => {
                let rc = Rc::new(s);
                self.slots[0] = (tid, Some(rc.clone()));
                Some(rc)
            }
            None => {
                self.slots[0] = (-1, None);
                None
            }
        }
    }
}

// ---------------------------------------------------------------- BAM input with an index iterator

pub(crate) enum ItState {
    Rest(u64),
    Chunks { tid: i32, beg: i64, end: i64, off: Vec<(u64, u64)>, i: isize, curr_off: u64 },
    Finished,
    /// A CRAM iterator: the range is set on the reader (cram_itr_query, read_rest).
    Cram,
}

pub(crate) struct InFile {
    pub(crate) rd: Rd,
    pub(crate) it: Option<ItState>,
    pub(crate) idx: Option<Index>,
}

fn read1(rd: &mut Rd, h: &Header, b: &mut Record) -> i32 {
    match rd.read(h, b) {
        Ok(true) => 0,
        Ok(false) => -1,
        Err(_) => -2,
    }
}

impl InFile {
    /// sam_itr_next / sam_read1
    pub(crate) fn next(&mut self, h: &Header, b: &mut Record) -> i32 {
        let rd = match &mut self.rd {
            Rd::Bam(_) | Rd::Sam(_) => &mut self.rd,
            Rd::Cram(c) => {
                if matches!(self.it, Some(ItState::Finished)) {
                    return -1;
                }
                let r = match c.read(b) {
                    Ok(true) => 0,
                    Ok(false) => -1,
                    Err(_) => -2,
                };
                if r < 0 && self.it.is_some() {
                    self.it = Some(ItState::Finished);
                }
                return r;
            }
        };
        let Some(it) = self.it.as_mut() else {
            return read1(rd, h, b);
        };
        match it {
            ItState::Finished | ItState::Cram => -1,
            ItState::Rest(off) => {
                if *off != 0 {
                    if rd.seek(*off).is_err() {
                        *it = ItState::Finished;
                        return -2;
                    }
                    *off = 0;
                }
                let r = read1(rd, h, b);
                if r < 0 {
                    *it = ItState::Finished;
                }
                r
            }
            ItState::Chunks { tid, beg, end, off, i, curr_off } => {
                let ret;
                loop {
                    if *curr_off == 0 || *curr_off >= off[*i as usize].1 {
                        if *i == off.len() as isize - 1 {
                            ret = -1;
                            break;
                        }
                        if *i < 0 || off[*i as usize].1 != off[(*i + 1) as usize].0 {
                            if rd.seek(off[(*i + 1) as usize].0).is_err() {
                                ret = -2;
                                break;
                            }
                            *curr_off = rd.tell();
                        }
                        *i += 1;
                    }
                    let r = read1(rd, h, b);
                    if r >= 0 {
                        *curr_off = rd.tell();
                        if b.tid != *tid || b.pos >= *end {
                            ret = -1;
                            break;
                        } else if b.endpos() > *beg && *end > b.pos {
                            return r;
                        }
                    } else {
                        ret = r;
                        break;
                    }
                }
                *it = ItState::Finished;
                ret
            }
        }
    }
}

/// sam_itr_querys
pub(crate) fn itr_querys(idx: &Index, h: &mut Header, reg: &[u8]) -> Option<ItState> {
    match crate::view::query_region(idx, h, reg)? {
        crate::view::Iter::Rest(off) => Some(ItState::Rest(off)),
        crate::view::Iter::Finished => Some(ItState::Finished),
        crate::view::Iter::Chunks { tid, beg, end, off } => {
            if off.is_empty() {
                Some(ItState::Finished)
            } else {
                Some(ItState::Chunks { tid, beg, end, off, i: -1, curr_off: 0 })
            }
        }
    }
}

// ---------------------------------------------------------------- configuration

struct Conf {
    min_mq: i32,
    flag: u32,
    min_baseq: i32,
    max_baseq: i32,
    delta_baseq: i32,
    capq_thres: i32,
    max_depth: i32,
    max_indel_depth: i32,
    max_read_len: i32,
    fmt_flag: u32,
    skip_any_unset: u16,
    skip_all_unset: u16,
    skip_any_set: u16,
    skip_all_set: u16,
    openq: i32,
    extq: i32,
    tandemq: i32,
    min_support: i32,
    indel_win_size: i32,
    min_frac: f64,
    indel_bias: f64,
}

/// The read source of all inputs (mplp_func, pileup_constructor).
struct Inputs<'a> {
    conf: &'a Conf,
    files: Vec<InFile>,
    bam_ids: Vec<usize>,
    hdr: Header,
    bsmpl: BamSmpl,
    fasta: Option<Fasta>,
    refs: RefCache,
}

impl Feeder for Inputs<'_> {
    fn read(&mut self, file: usize, b: &mut Record) -> i32 {
        let conf = self.conf;
        let mut ret;
        loop {
            ret = self.files[file].next(&self.hdr, b);
            if ret < 0 {
                break;
            }
            if b.tid < 0 || b.flag & BAM_FUNMAP != 0 {
                continue;
            }
            let f = b.flag;
            if conf.skip_any_unset != 0 && (conf.skip_any_unset & f) != conf.skip_any_unset {
                continue;
            }
            if conf.skip_all_set != 0 && (conf.skip_all_set & f) == conf.skip_all_set {
                continue;
            }
            if conf.skip_all_unset != 0 && (conf.skip_all_unset & f) == 0 {
                continue;
            }
            if conf.skip_any_set != 0 && (conf.skip_any_set & f) != 0 {
                continue;
            }
            if self.bsmpl.sample_id(self.bam_ids[file], b) < 0 {
                continue;
            }
            if conf.flag & MPLP_ILLUMINA13 != 0 {
                let qo = b.qual_off();
                for i in 0..b.l_qseq as usize {
                    let q = b.data[qo + i];
                    b.data[qo + i] = if q > 31 { q - 31 } else { 0 };
                }
            }
            let mut rf: Option<Rc<Vec<u8>>> = None;
            if self.fasta.is_some() && b.tid >= 0 {
                rf = self.refs.get(self.fasta.as_ref(), &self.hdr, b.tid);
                if let Some(r) = &rf {
                    let ref_len = r.len().min(i32::MAX as usize) as i64;
                    if ref_len <= b.pos {
                        eprintln!("[mplp_func] Skipping because {} is outside of {} [ref:{}]", b.pos, ref_len, b.tid);
                        continue;
                    }
                }
            }
            if rf.is_some() && conf.flag & MPLP_REALN != 0 && b.aux_find(*b"ZQ").is_none() {
                // mpileup's room for the ZQ tag BAQ adds later: a "_Q" tag of l_qseq '@'s, removed just before
                // sam_prob_realn. Reads with SEQ "*" read their qualities from here, as in C.
                let mut v = vec![b'@'; b.l_qseq.max(0) as usize];
                v.push(0);
                b.aux_append(*b"_Q", b'Z', &v);
            }
            if let Some(r) = &rf {
                if conf.capq_thres > 10 {
                    let q = sam_cap_mapq(b, r, r.len() as i64, conf.capq_thres);
                    if q < 0 {
                        continue;
                    } else if b.qual as i32 > q {
                        b.qual = q as u8;
                    }
                }
            }
            if (b.qual as i32) < conf.min_mq {
                continue;
            } else if conf.flag & MPLP_NO_ORPHAN != 0 && b.flag & BAM_FPAIRED != 0 && b.flag & BAM_FPROPER_PAIR == 0 {
                continue;
            }
            return ret;
        }
        ret
    }

    fn construct(&mut self, file: usize, b: &Record) -> i64 {
        let n = self.bsmpl.sample_id(self.bam_ids[file], b) as i64;
        let mut cd: i64 = n << 3;
        for i in 0..b.n_cigar as usize {
            if b.cigar(i) & 0xf == 4 {
                cd |= CD_SOFT_CLIP;
                break;
            }
        }
        if self.conf.flag & MPLP_REALN != 0 {
            for i in 0..b.n_cigar as usize {
                let c = b.cigar(i) & 0xf;
                if c == 1 || c == 2 || c == 3 {
                    cd |= CD_INDEL;
                    break;
                }
            }
        }
        cd
    }
}

/// mplp_realn: partial BAQ around indels and soft clips.
/// The BAQ HMMs of one column's reads computed together (SAMTOOLS_RS_ACCEL=neon): NEON on aarch64.
#[cfg(target_arch = "aarch64")]
pub(crate) type BaqBatch = super::baq_neon::Batch;

#[cfg(not(target_arch = "aarch64"))]
pub(crate) struct BaqBatch;

#[cfg(not(target_arch = "aarch64"))]
impl BaqBatch {
    pub(crate) fn new() -> BaqBatch {
        BaqBatch
    }
    pub(crate) fn run(&mut self, _jobs: &[&RealnJob]) -> Vec<Option<(Vec<i32>, Vec<u8>)>> {
        unreachable!("the NEON kernels are only selected on aarch64")
    }
}

/// mplp_realn. With `batch`, the column's reads are prepared in order, their HMMs computed together, and finished in
/// order: each read's BAQ depends on that read alone, so the results are the scalar ones.
fn mplp_realn(
    cols: &[Vec<Pileup1>],
    nodes: &mut [Node],
    flag: u32,
    max_read_len: i32,
    rf: &[u8],
    mut batch: Option<&mut BaqBatch>,
) {
    let mut nt = 0i32;
    let (mut has_indel, mut has_clip) = (0i32, 0i32);
    let (mut min_indel, mut max_indel) = (i32::MAX, i32::MIN);
    for col in cols {
        nt += col.len() as i32;
        for p in col {
            let cd = nodes[p.node].cd;
            has_indel += (cd & CD_INDEL != 0 || p.indel != 0) as i32;
            has_clip += (cd & CD_SOFT_CLIP != 0) as i32;
            if max_indel < p.indel {
                max_indel = p.indel;
            }
            if min_indel > p.indel {
                min_indel = p.indel;
            }
        }
    }
    if flag & MPLP_REALN_PARTIAL != 0
        && (has_indel == 0
            || ((has_clip as f64) < 0.2 * nt as f64
                && max_indel == min_indel
                && ((has_indel as f64) < 0.1 * nt as f64 || has_indel == 1)))
    {
        return;
    }
    let realn_dist = 40 + 10 * (nt < 40) as i32 + 10 * (nt < 20) as i32;
    let mut jobs: Vec<(usize, RealnJob)> = Vec::new();
    for col in cols {
        for p in col {
            let node = &mut nodes[p.node];
            if node.cd & CD_REALN != 0 {
                continue;
            }
            node.cd |= CD_REALN;
            let b = &mut node.b;
            if b.l_qseq > max_read_len {
                continue;
            }
            let ncig = b.n_cigar as usize;
            if flag & MPLP_REALN_PARTIAL != 0 && nt > 15 && ncig > 1 {
                let lr = b.l_qseq > 500;
                let (mut lm, mut rm, mut nm) = (0i32, 0i32, 0usize);
                for k in 0..ncig {
                    let c = b.cigar(k);
                    let cop = c & 0xf;
                    if lr && (cop == 5 || cop == 4) {
                        continue;
                    }
                    if cop == 0 || cop == 8 || cop == 7 {
                        lm += (c >> 4) as i32;
                        nm += 1;
                    } else {
                        break;
                    }
                }
                if nm != ncig {
                    for k in (0..ncig).rev() {
                        let c = b.cigar(k);
                        let cop = c & 0xf;
                        if lr && (cop == 5 || cop == 4) {
                            continue;
                        }
                        if cop == 0 || cop == 8 || cop == 7 {
                            rm += (c >> 4) as i32;
                        } else {
                            break;
                        }
                    }
                    if lm >= realn_dist * 4 && rm >= realn_dist * 4 {
                        continue;
                    }
                    let frac = super::baq::fmac(0.05, (nt > 20) as i32 as f64, 0.15);
                    if lm >= realn_dist && rm >= realn_dist && (has_clip as f64) < frac * nt as f64 {
                        continue;
                    }
                }
            }
            if b.l_qseq > 500 {
                let rl = b.cigar2rlen();
                if (rl - b.l_qseq as i64).abs() * b.l_qseq as i64 >= 500000 {
                    continue;
                }
            }
            if let Some(t) = b.aux_find(*b"_Q") {
                b.aux_del(t);
            }
            let bflag = if flag & MPLP_REDO_BAQ != 0 { 7 } else { 3 };
            if batch.is_some() {
                if let Realn::Job(j) = realn_prepare(b, rf, rf.len() as i64, bflag) {
                    jobs.push((p.node, j));
                }
            } else {
                sam_prob_realn(b, rf, rf.len() as i64, bflag);
            }
        }
    }
    if let Some(batch) = batch.as_deref_mut() {
        if jobs.is_empty() {
            return;
        }
        let refs: Vec<&RealnJob> = jobs.iter().map(|(_, j)| j).collect();
        let res = batch.run(&refs);
        for ((node, job), r) in jobs.iter().zip(res) {
            if let Some((state, q)) = r {
                realn_finish(&mut nodes[*node].b, job, &state, &q);
            }
        }
    }
}

// ---------------------------------------------------------------- BCF records (bcf_call2bcf)

struct Ids {
    indel: i32,
    idv: i32,
    imf: i32,
    dp: i32,
    i16: i32,
    qs: i32,
    vdb: i32,
    sgb: i32,
    rpbz: i32,
    mqbz: i32,
    mqsbz: i32,
    bqbz: i32,
    scbz: i32,
    mq0f: i32,
    pl: i32,
    fdp: i32,
    ad: i32,
}

fn info_floats(s: &mut Vec<u8>, key: i32, v: &[f32]) {
    enc_int1(s, key);
    let bits: Vec<u32> = v.iter().map(|x| x.to_bits()).collect();
    enc_vfloat(s, &bits);
}

fn info_ints(s: &mut Vec<u8>, key: i32, v: &[i32]) {
    enc_int1(s, key);
    enc_vint(s, v, -1);
}

fn fmt_ints(s: &mut Vec<u8>, key: i32, v: &[i32], nsmpl: usize) {
    enc_int1(s, key);
    enc_vint(s, v, (v.len() / nsmpl.max(1)) as i64);
}

/// bcf_call2bcf for the annotations this port emits (fmt_flag: the default set plus FORMAT/DP).
fn call2bcf(bc: &mut Call, bca: &CallAux, ids: &Ids, fmt_flag: u32, rf: Option<&[u8]>) -> VRec {
    let mut alleles: Vec<Vec<u8>> = Vec::new();
    let mut has_alt = false;
    let at = |r: &[u8], i: i64| -> u8 { if i >= 0 && (i as usize) < r.len() { r[i as usize] } else { 0 } };
    if bc.ori_ref < 0 {
        let rf = rf.unwrap();
        let pos = bc.pos;
        let mut a0 = vec![at(rf, pos)];
        for j in 0..bca.indelreg as i64 {
            a0.push(at(rf, pos + 1 + j));
        }
        alleles.push(a0);
        for i in 1..4 {
            if bc.a[i] < 0 {
                break;
            }
            let mut a = vec![at(rf, pos)];
            let t = bca.indel_types[bc.a[i] as usize];
            if t < 0 {
                let mut j = -t as i64;
                while j < bca.indelreg as i64 {
                    a.push(at(rf, pos + 1 + j));
                    j += 1;
                }
            } else {
                let base = bc.a[i] as usize * bca.maxins.max(0) as usize;
                for j in 0..t as usize {
                    a.push(b"ACGTN"[bca.inscns[base + j] as usize]);
                }
                for j in 0..bca.indelreg as i64 {
                    a.push(at(rf, pos + 1 + j));
                }
            }
            alleles.push(a);
            has_alt = true;
        }
    } else {
        alleles.push(vec![b"ACGTN"[bc.ori_ref as usize]]);
        for i in 1..5 {
            if bc.a[i] < 0 {
                break;
            }
            if bc.unseen == i as i32 {
                alleles.push(b"<*>".to_vec());
            } else {
                alleles.push(vec![b"ACGT"[bc.a[i] as usize]]);
                has_alt = true;
            }
        }
    }
    let nals = alleles.len();
    let mut sh = Vec::with_capacity(256);
    enc_size(&mut sh, 0, BT_CHAR);
    for a in &alleles {
        enc_vchar(&mut sh, a);
    }
    enc_size(&mut sh, 0, BT_NULL);
    let mut n_info = 0;
    if bc.ori_ref < 0 {
        enc_int1(&mut sh, ids.indel);
        enc_size(&mut sh, 0, BT_NULL);
        n_info += 1;
        let idv = bca.max_support;
        if fmt_flag & B2B_INFO_IMF != 0 {
            let max_frac = bca.max_frac;
            if fmt_flag & B2B_INFO_IDV != 0 {
                info_ints(&mut sh, ids.idv, &[idv as i32]);
                n_info += 1;
            }
            info_floats(&mut sh, ids.imf, &[max_frac]);
            n_info += 1;
        } else if fmt_flag & B2B_INFO_IDV != 0 {
            info_ints(&mut sh, ids.idv, &[idv as i32]);
            n_info += 1;
        }
    }
    info_ints(&mut sh, ids.dp, &[bc.ori_depth as i32]);
    n_info += 1;
    let tmpf: Vec<f32> = bc.anno.iter().map(|&x| x as f32).collect();
    info_floats(&mut sh, ids.i16, &tmpf);
    info_floats(&mut sh, ids.qs, &bc.qsum[..nals]);
    n_info += 2;
    if has_alt {
        if fmt_flag & B2B_INFO_VDB != 0 && bc.vdb != f32::INFINITY {
            info_floats(&mut sh, ids.vdb, &[bc.vdb]);
            n_info += 1;
        }
        if fmt_flag & B2B_INFO_SGB != 0 && bc.seg_bias != f32::INFINITY {
            info_floats(&mut sh, ids.sgb, &[bc.seg_bias]);
            n_info += 1;
        }
        let pairs = [
            (B2B_INFO_RPBZ, bc.mwu_pos, ids.rpbz),
            (B2B_INFO_MQBZ, bc.mwu_mq, ids.mqbz),
            (B2B_INFO_MQSBZ, bc.mwu_mqs, ids.mqsbz),
            (B2B_INFO_BQBZ, bc.mwu_bq, ids.bqbz),
            (B2B_INFO_SCBZ, bc.mwu_sc, ids.scbz),
        ];
        for (f, v, id) in pairs {
            if fmt_flag & f != 0 && v != f32::INFINITY {
                info_floats(&mut sh, id, &[v]);
                n_info += 1;
            }
        }
    }
    if fmt_flag & B2B_INFO_MQ0F != 0 {
        let v = if bc.ori_depth != 0 { bc.mq0 as f32 / bc.ori_depth as f32 } else { 0. };
        info_floats(&mut sh, ids.mq0f, &[v]);
        n_info += 1;
    }
    let n = bc.n;
    let mut ind = Vec::with_capacity(64);
    let npl = nals * (nals + 1) / 2 * n;
    fmt_ints(&mut ind, ids.pl, &bc.pl[..npl], n);
    let mut n_fmt = 1;
    if fmt_flag & B2B_FMT_DP != 0 {
        let v: Vec<i32> =
            (0..n).map(|i| bc.dp4[4 * i] + bc.dp4[4 * i + 1] + bc.dp4[4 * i + 2] + bc.dp4[4 * i + 3]).collect();
        fmt_ints(&mut ind, ids.fdp, &v, n);
        n_fmt += 1;
    }
    if fmt_flag & (B2B_FMT_AD | B2B_FMT_DPR) != 0 {
        let m = n * nals;
        let v: Vec<i32> =
            (0..m).map(|i| bc.adf[B2B_MAX_ALLELES + i].wrapping_add(bc.adr[B2B_MAX_ALLELES + i])).collect();
        if fmt_flag & B2B_FMT_AD != 0 {
            fmt_ints(&mut ind, ids.ad, &v, n);
            n_fmt += 1;
        }
    }
    VRec {
        rid: bc.tid,
        pos: bc.pos,
        rlen: alleles[0].len() as i64,
        qual: 0,
        n_allele: nals,
        n_info,
        n_fmt,
        n_sample: n,
        shared: sh,
        indiv: ind,
        ..Default::default()
    }
}

// ---------------------------------------------------------------- the command

fn parse_format_flag(flag: &mut u32, s: &str) -> Result<(), String> {
    for tag0 in s.split(',') {
        let exclude = tag0.starts_with('-');
        let tag = if exclude { &tag0[1..] } else { tag0 };
        let fmt_tags: &[(&str, u32)] = &[
            ("AD", B2B_FMT_AD),
            ("ADF", B2B_FMT_ADF),
            ("ADR", B2B_FMT_ADR),
            ("DP", B2B_FMT_DP),
            ("DP4", B2B_FMT_DP4),
            ("DPR", B2B_FMT_DPR),
            ("DV", B2B_FMT_DV),
            ("NMBZ", B2B_FMT_NMBZ),
            ("QM", B2B_FMT_QM),
            ("QS", B2B_FMT_QS),
            ("SP", B2B_FMT_SP),
            ("SCR", B2B_FMT_SCR),
        ];
        let info_tags: &[(&str, u32)] = &[
            ("DPR", B2B_INFO_DPR),
            ("AD", B2B_INFO_AD),
            ("ADF", B2B_INFO_ADF),
            ("ADR", B2B_INFO_ADR),
            ("BQBZ", B2B_INFO_BQBZ),
            ("FS", B2B_INFO_FS),
            ("IDV", B2B_INFO_IDV),
            ("IMF", B2B_INFO_IMF),
            ("MQ0F", B2B_INFO_MQ0F),
            ("MQBZ", B2B_INFO_MQBZ),
            ("NM", B2B_INFO_NM),
            ("NMBZ", B2B_INFO_NMBZ),
            ("RPBZ", B2B_INFO_RPBZ),
            ("SCBZ", B2B_INFO_SCBZ),
            ("SCR", B2B_INFO_SCR),
            ("SGB", B2B_INFO_SGB),
            ("VDB", B2B_INFO_VDB),
        ];
        let mut bit = None;
        for (name, b) in fmt_tags {
            let l = tag.to_ascii_lowercase();
            let n = name.to_ascii_lowercase();
            if l == n || l == format!("fmt/{n}") || l == format!("format/{n}") {
                bit = Some(*b);
                break;
            }
        }
        if bit.is_none() {
            for (name, b) in info_tags {
                if tag.to_ascii_lowercase() == format!("info/{}", name.to_ascii_lowercase()) {
                    bit = Some(*b);
                    break;
                }
            }
        }
        match bit {
            Some(b) => {
                if exclude {
                    *flag &= !b;
                } else {
                    *flag |= b;
                }
            }
            None => return Err(format!("Could not parse tag \"{tag}\" in \"{s}\"\n")),
        }
    }
    Ok(())
}

/// The supported subset of mpileup's options: the long names map to their short letters (or a number).
fn opts() -> Vec<super::cmd::Opt> {
    use super::cmd::o;
    vec![
        o(b'A', "count-orphans", false),
        o(b'b', "bam-list", true),
        o(b'B', "no-BAQ", false),
        o(b'B', "no-baq", false),
        o(b'C', "adjust-MQ", true),
        o(b'C', "adjust-mq", true),
        o(b'D', "full-BAQ", false),
        o(b'D', "full-baq", false),
        o(b'd', "max-depth", true),
        o(b'E', "redo-BAQ", false),
        o(b'E', "redo-baq", false),
        o(b'f', "fasta-ref", true),
        o(b'G', "read-groups", true),
        o(b'r', "region", true),
        o(b'r', "regions", true),
        o(b'R', "regions-file", true),
        o(b'q', "min-MQ", true),
        o(b'q', "min-mq", true),
        o(b'Q', "min-BQ", true),
        o(b'Q', "min-bq", true),
        o(b'x', "ignore-overlaps", false),
        o(b'O', "output-type", true),
        o(b'a', "annotate", true),
        o(b'I', "skip-indels", false),
        o(b'L', "max-idepth", true),
        o(b'm', "min-ireads", true),
        o(b'F', "gap-frac", true),
        o(b'o', "", true),
        o(b'e', "ext-prob", true),
        o(b'h', "tandem-qual", true),
        o(b'M', "max-read-len", true),
        o(0, "output", true),
        o(0, "open-prob", true),
        o(0, "ignore-RG", false),
        o(0, "ignore-rg", false),
        o(0, "no-reference", false),
        o(0, "no-version", false),
        o(0, "threads", true),
        o(b'v', "verbosity", true),
        o(b'W', "write-index", false),
        o(0, "max-BQ", true),
        o(0, "max-bq", true),
        o(0, "delta-BQ", true),
        o(0, "indel-size", true),
        o(0, "indel-bias", true),
        o(0, "seed", true),
        o(0, "nu", true),
        o(0, "lu", true),
        o(0, "rf", true),
        o(0, "ns", true),
        o(0, "ff", true),
        o(0, "ls", true),
        o(0, "skip-any-unset", true),
        o(0, "skip-all-unset", true),
        o(0, "skip-any-set", true),
        o(0, "skip-all-set", true),
        o(b'6', "illumina1.3+", false),
    ]
}

pub fn main_mpileup(args: &[String]) -> i32 {
    main_mpileup_with(args, None)
}

/// mpileup's output: the BCF/VCF writer, or (bcftools mpileup-call) the in-memory link to call.
enum Out {
    W(Writer),
    Sink(Box<dyn MpOut>),
}

/// bcftools mpileup with its records going to `sink` (mpileup-call) instead of -o/-O.
pub fn main_mpileup_with(args: &[String], sink: Option<Box<dyn MpOut>>) -> i32 {
    hts_srand48(0);
    let mut conf = Conf {
        min_mq: 0,
        flag: MPLP_NO_ORPHAN | MPLP_REALN | MPLP_REALN_PARTIAL | MPLP_SMART_OVERLAPS,
        min_baseq: 1,
        max_baseq: 60,
        delta_baseq: 30,
        capq_thres: 0,
        max_depth: 250,
        max_indel_depth: 250,
        max_read_len: 500,
        fmt_flag: B2B_INFO_BQBZ
            | B2B_INFO_IDV
            | B2B_INFO_IMF
            | B2B_INFO_MQ0F
            | B2B_INFO_MQBZ
            | B2B_INFO_MQSBZ
            | B2B_INFO_RPBZ
            | B2B_INFO_SCBZ
            | B2B_INFO_SGB
            | B2B_INFO_VDB
            | B2B_FMT_AD,
        skip_any_unset: 0,
        skip_all_unset: 0,
        skip_any_set: BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP,
        skip_all_set: 0,
        openq: 40,
        extq: 20,
        tandemq: 500,
        min_support: 2,
        indel_win_size: 110,
        min_frac: 0.05,
        indel_bias: 1.0,
    };
    let mut bsmpl = BamSmpl::default();
    let mut fai_fname: Option<String> = None;
    let mut fasta: Option<Fasta> = None;
    let mut noref = false;
    let mut record_cmd_line = true;
    let mut n_threads = 0i32;
    let mut reg_fname: Option<String> = None;
    let mut reg_is_file = false;
    let mut output_type = 'v';
    let mut clevel = -1i32;
    let mut output_fname: Option<String> = None;
    let mut index = None;
    let mut use_orphan = false;
    let mut file_list: Option<String> = None;
    let (pairs, rest) = match super::cmd::getopt(&args[1..], &opts()) {
        Ok(x) => x,
        // getopt's message, then mpileup.c's default case
        Err(e) => {
            eprint!("{e}Invalid option: '?'\n");
            return 1;
        }
    };
    for (k, v) in &pairs {
        match k.as_str() {
            "x" => conf.flag &= !MPLP_SMART_OVERLAPS,
            "nu" | "skip-any-unset" | "lu" | "rf" | "skip-all-unset" | "ns" | "ff" | "skip-any-set" | "ls"
            | "skip-all-set" => {
                let f = crate::view::str2flag(v.as_bytes());
                if f < 0 {
                    eprintln!("Could not parse --{k} {v}");
                    return 1;
                }
                let f = f as u16;
                match k.as_str() {
                    "nu" | "skip-any-unset" => conf.skip_any_unset = f,
                    "lu" | "rf" | "skip-all-unset" => conf.skip_all_unset = f,
                    "ns" | "ff" | "skip-any-set" => conf.skip_any_set = f,
                    _ => conf.skip_all_set = f,
                }
            }
            "output" => output_fname = Some(v.clone()),
            "W" => match IndexFmt::parse(v) {
                Ok(f) => index = Some(f),
                Err(e) => return super::cmd::fail(&e),
            },
            "open-prob" => conf.openq = atoi(v),
            "ignore-RG" | "ignore-rg" => bsmpl.ignore_rg = true,
            "f" => {
                // mplp.fai = fai_load(optarg); if (!mplp.fai) goto err; (status 1, htslib's messages only)
                match crate::faidx::fai_load(v) {
                    Some(f) => fasta = Some(f),
                    None => return 1,
                }
                fai_fname = Some(v.clone());
            }
            "no-reference" => noref = true,
            "no-version" => record_cmd_line = false,
            "threads" => n_threads = crate::getopt::strtol(v.as_bytes(), 0).0 as i32,
            "v" => {
                if let Err(m) = super::cmd::apply_verbosity(v) {
                    return super::cmd::fail(&m);
                }
            }
            "seed" => hts_srand48(atoi(v) as i64),
            "d" => conf.max_depth = atoi(v),
            "r" => {
                reg_fname = Some(v.clone());
                reg_is_file = false;
            }
            "R" => {
                reg_fname = Some(v.clone());
                reg_is_file = true;
            }
            "B" => conf.flag &= !MPLP_REALN,
            "D" => conf.flag &= !MPLP_REALN_PARTIAL,
            "I" => conf.flag |= MPLP_NO_INDEL,
            "E" => conf.flag |= MPLP_REDO_BAQ,
            "6" => conf.flag |= MPLP_ILLUMINA13,
            "O" => match super::cmd::parse_otype_named(v, "--output-type") {
                Ok((m, l)) => {
                    output_type = m.unwrap_or(output_type);
                    clevel = l.unwrap_or(clevel);
                }
                Err(e) => {
                    eprint!("{e}");
                    return 255;
                }
            },
            "C" => conf.capq_thres = atoi(v),
            "q" => conf.min_mq = atoi(v),
            "Q" => conf.min_baseq = atoi(v),
            "max-BQ" | "max-bq" => conf.max_baseq = atoi(v),
            "delta-BQ" => conf.delta_baseq = atoi(v),
            "b" => file_list = Some(v.clone()),
            "o" => match v.parse::<i64>() {
                Ok(x) => conf.openq = x as i32,
                Err(_) => output_fname = Some(v.clone()),
            },
            "e" => conf.extq = atoi(v),
            "h" => conf.tandemq = atoi(v),
            "indel-bias" => {
                let x: f64 = v.trim().parse().unwrap_or(0.);
                conf.indel_bias = if x < 1e-2 { 1. / 1e2 } else { 1. / x };
            }
            "indel-size" => {
                conf.indel_win_size = atoi(v);
                if conf.indel_win_size < 20 {
                    conf.indel_win_size = 20;
                }
            }
            "A" => use_orphan = true,
            "F" => conf.min_frac = v.trim().parse().unwrap_or(0.),
            "m" => conf.min_support = atoi(v),
            "L" => conf.max_indel_depth = atoi(v),
            "G" => {
                if let Err(e) = bsmpl.add_readgroups(v) {
                    eprintln!("{e}");
                    return 255;
                }
            }
            "a" => {
                if v.starts_with('?') {
                    return 1;
                }
                if let Err(e) = parse_format_flag(&mut conf.fmt_flag, v) {
                    eprint!("{e}");
                    return 1;
                }
            }
            "M" => conf.max_read_len = atoi(v),
            _ => {}
        }
    }
    if use_orphan {
        conf.flag &= !MPLP_NO_ORPHAN;
    }
    if args.len() == 1 {
        return super::usage::fail("", super::usage::MPILEUP, 1);
    }
    if fasta.is_none() && !noref {
        eprintln!(
            "Error: mpileup requires the --fasta-ref option by default; use --no-reference to run without a fasta reference"
        );
        return 1;
    }
    let files: Vec<String> = match file_list {
        Some(fl) => match std::fs::read_to_string(&fl) {
            Ok(t) => t.lines().map(|l| l.trim_end().to_string()).filter(|l| !l.is_empty()).collect(),
            Err(e) => {
                eprintln!("{fl}: {e}");
                return 1;
            }
        },
        None => rest.clone(),
    };
    if sink.is_some() && output_fname.is_some() {
        eprintln!("[mpileup-call] -o/--output is not accepted in the mpileup part (call writes the output)");
        return 255;
    }
    if sink.is_some() && index.is_some() {
        // as the C's mpileup, which writes to a pipe then
        return super::cmd::fail("Error: failed to initialise index for (null)\n");
    }
    run(conf, files, bsmpl, fasta, fai_fname, record_cmd_line, reg_fname, reg_is_file, (output_type, clevel, n_threads, index), output_fname, args, sink)
}

#[allow(clippy::too_many_arguments)]
fn run(
    mut conf: Conf,
    mut files: Vec<String>,
    mut bsmpl: BamSmpl,
    fasta: Option<Fasta>,
    fai_fname: Option<String>,
    record_cmd_line: bool,
    reg_fname: Option<String>,
    reg_is_file: bool,
    (output_type, clevel, n_threads, index): (char, i32, i32, Option<IndexFmt>),
    output_fname: Option<String>,
    args: &[String],
    sink: Option<Box<dyn MpOut>>,
) -> i32 {
    if files.is_empty() {
        eprintln!("[mpileup] no input file/data given");
        return 1;
    }
    // regions
    let mut regs: Option<Vec<(Vec<u8>, u32, u32)>> = None;
    let mut nregs = 0;
    if let Some(rf) = &reg_fname {
        let mut idx = RegIdx::default();
        let mut ok = true;
        if reg_is_file {
            match std::fs::read(rf) {
                Ok(data) => {
                    let tab = true;
                    let lower = rf.to_ascii_lowercase();
                    if lower.ends_with(".bed")
                        || lower.ends_with(".bed.gz")
                        || lower.ends_with(".vcf")
                        || lower.ends_with(".vcf.gz")
                    {
                        eprintln!("[mpileup] BED/VCF regions files are not supported by this port: {rf}");
                        return 1;
                    }
                    for line in data.split(|&c| c == b'\n') {
                        let mut l = line;
                        if l.last() == Some(&b'\r') {
                            l = &l[..l.len() - 1];
                        }
                        if l.is_empty() {
                            break; // regidx_init reads while hts_getline() > 0: an empty line ends the file
                        }
                        match parse_reg_line(l, tab) {
                            Ok(Some((c, b, e))) => idx.push(&c, b, e),
                            Ok(None) => {}
                            Err(()) => {
                                ok = false;
                                break;
                            }
                        }
                    }
                }
                Err(_) => ok = false,
            }
        } else {
            for piece in rf.as_bytes().split(|&c| c == b',') {
                match parse_reg_line(piece, false) {
                    Ok(Some((c, b, e))) => idx.push(&c, b, e),
                    Ok(None) => {}
                    Err(()) => {
                        ok = false;
                        break;
                    }
                }
            }
        }
        if !ok {
            eprintln!("Could not parse the regions: {rf}");
            return 1;
        }
        nregs = idx.nregs();
        regs = Some(idx.flatten());
    }
    // inputs
    let mut infiles: Vec<InFile> = Vec::new();
    let mut bam_ids: Vec<usize> = Vec::new();
    let mut hdr: Option<Header> = None;
    let mut i = 0;
    while i < files.len() {
        let fname = files[i].clone();
        // sam_open, CRAM_OPT_DECODE_MD 1, hts_set_fai_filename(-f), sam_hdr_read
        let (mut rd, mut h) = match crate::view::open_bam_or_cram(&fname, 0, fai_fname.as_deref()) {
            Ok(x) => x,
            Err((0, e)) => {
                eprintln!("[mpileup] failed to open {fname}: {e}");
                return 1;
            }
            Err((2, _)) => {
                eprintln!("[mpileup] failed to process {}: No such file or directory", fai_fname.as_deref().unwrap_or(""));
                return 1;
            }
            Err(_) => {
                eprintln!("[mpileup] fail to read the header of {fname}");
                return 1;
            }
        };
        if let Rd::Cram(c) = &mut rd {
            c.decode_md = 1;
        }
        let text = h.text_cstr().to_vec();
        let bam_id = bsmpl.add_bam(&text, &fname);
        if bam_id < 0 {
            files.remove(i);
            continue;
        }
        let mut f = InFile { rd, it: None, idx: None };
        if let Some(r) = &regs {
            if nregs > 0 {
                let (seq, b, e) = &r[0];
                let hq = hdr.as_mut().unwrap_or(&mut h);
                if let Rd::Cram(c) = &mut f.rd {
                    if !c.load_index(&fname, None) {
                        eprintln!("[mpileup] fail to load index for {fname}");
                        return 1;
                    }
                    match open_region_cram(c, hq, seq, *b, *e, &fname) {
                        Ok(it) => f.it = Some(it),
                        Err(code) => return code,
                    }
                } else {
                    let Some(idx) = Index::load_for_logged(&fname) else {
                        eprintln!("[mpileup] fail to load index for {fname}");
                        return 1;
                    };
                    match open_region(&idx, hq, seq, *b, *e, &fname) {
                        Ok(it) => f.it = Some(it),
                        Err(code) => return code,
                    }
                    f.idx = Some(idx);
                }
            }
        }
        infiles.push(f);
        bam_ids.push(bam_id as usize);
        if hdr.is_none() {
            hdr = Some(h);
        }
        i += 1;
    }
    let Some(hdr) = hdr else {
        eprintln!("[mpileup] failed to find a file header with usable read groups");
        return 1;
    };
    let nsmpl = bsmpl.smpl.len();
    eprintln!("[mpileup] {} samples in {} input files", nsmpl, infiles.len());
    let mut out = match sink {
        // mpileup-call: -O is accepted and has no effect
        Some(s) => Out::Sink(s),
        None => {
            // set_wmode: the output file's extension wins over -O (as in view, call and the rest).
            let (mode, level) = match super::cmd::set_wmode(output_type, output_fname.as_deref().unwrap_or(""), clevel) {
                Ok(x) => x,
                Err(e) => {
                    eprint!("{e}");
                    return 255;
                }
            };
            let opened = Writer::create(output_fname.as_deref().unwrap_or("-"), mode, level, n_threads);
            match opened {
                Ok(w) => Out::W(w),
                Err(e) => {
                    eprintln!("[mpileup] failed to write to {}: {e}", output_fname.as_deref().unwrap_or("standard output"));
                    return 1;
                }
            }
        }
    };
    let out_name = output_fname.clone().unwrap_or_else(|| "standard output".into());
    // the header
    let mut text: Vec<u8> = b"##fileformat=VCFv4.2\n".to_vec();
    let mut add = |s: &str| {
        text.extend_from_slice(s.as_bytes());
        text.push(b'\n');
    };
    if record_cmd_line {
        add("##bcftoolsVersion=1.25+htslib-1.25");
        let mut c = String::from("##bcftoolsCommand=mpileup");
        for a in &args[1..] {
            c.push(' ');
            c.push_str(a);
        }
        add(&c);
    }
    if let Some(f) = &fai_fname {
        add(&format!("##reference=file://{f}"));
    }
    for (n, l) in hdr.names.iter().zip(hdr.lens.iter()) {
        add(&format!("##contig=<ID={},length={}>", String::from_utf8_lossy(n), *l as i32));
    }
    let ff = conf.fmt_flag;
    add("##ALT=<ID=*,Description=\"Represents allele(s) other than observed.\">");
    add("##INFO=<ID=INDEL,Number=0,Type=Flag,Description=\"Indicates that the variant is an INDEL.\">");
    if ff & B2B_INFO_IDV != 0 {
        add("##INFO=<ID=IDV,Number=1,Type=Integer,Description=\"Maximum number of raw reads supporting an indel\">");
    }
    if ff & B2B_INFO_IMF != 0 {
        add("##INFO=<ID=IMF,Number=1,Type=Float,Description=\"Maximum fraction of raw reads supporting an indel\">");
    }
    add("##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Raw read depth\">");
    if ff & B2B_INFO_VDB != 0 {
        add(
            "##INFO=<ID=VDB,Number=1,Type=Float,Description=\"Variant Distance Bias for filtering splice-site artefacts in RNA-seq data (bigger is better)\",Version=\"3\">",
        );
    }
    if ff & B2B_INFO_RPBZ != 0 {
        add(
            "##INFO=<ID=RPBZ,Number=1,Type=Float,Description=\"Mann-Whitney U-z test of Read Position Bias (closer to 0 is better)\">",
        );
    }
    if ff & B2B_INFO_MQBZ != 0 {
        add(
            "##INFO=<ID=MQBZ,Number=1,Type=Float,Description=\"Mann-Whitney U-z test of Mapping Quality Bias (closer to 0 is better)\">",
        );
    }
    if ff & B2B_INFO_BQBZ != 0 {
        add(
            "##INFO=<ID=BQBZ,Number=1,Type=Float,Description=\"Mann-Whitney U-z test of Base Quality Bias (closer to 0 is better)\">",
        );
    }
    if ff & B2B_INFO_MQSBZ != 0 {
        add(
            "##INFO=<ID=MQSBZ,Number=1,Type=Float,Description=\"Mann-Whitney U-z test of Mapping Quality vs Strand Bias (closer to 0 is better)\">",
        );
    }
    if ff & B2B_INFO_SCBZ != 0 {
        add(
            "##INFO=<ID=SCBZ,Number=1,Type=Float,Description=\"Mann-Whitney U-z test of Soft-Clip Length Bias (closer to 0 is better)\">",
        );
    }
    if ff & B2B_INFO_SGB != 0 {
        add(
            "##INFO=<ID=SGB,Number=1,Type=Float,Description=\"Segregation based metric, http://samtools.github.io/bcftools/rd-SegBias.pdf\">",
        );
    }
    if ff & B2B_INFO_MQ0F != 0 {
        add("##INFO=<ID=MQ0F,Number=1,Type=Float,Description=\"Fraction of MQ0 reads (smaller is better)\">");
    }
    add(
        "##INFO=<ID=I16,Number=16,Type=Float,Description=\"Auxiliary tag used for calling, see description of bcf_callret1_t in bam2bcf.h\">",
    );
    add("##INFO=<ID=QS,Number=R,Type=Float,Description=\"Auxiliary tag used for calling\">");
    add("##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"List of Phred-scaled genotype likelihoods\">");
    if ff & B2B_FMT_DP != 0 {
        add("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Number of high-quality bases\">");
    }
    if ff & B2B_FMT_AD != 0 {
        add("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths (high-quality bases)\">");
    }
    let unsupported = B2B_FMT_SP
        | B2B_FMT_DV
        | B2B_FMT_DP4
        | B2B_FMT_DPR
        | B2B_INFO_DPR
        | B2B_FMT_ADF
        | B2B_FMT_ADR
        | B2B_INFO_AD
        | B2B_INFO_ADF
        | B2B_INFO_ADR
        | B2B_INFO_SCR
        | B2B_FMT_SCR
        | B2B_FMT_QS
        | B2B_FMT_NMBZ
        | B2B_INFO_NMBZ
        | B2B_FMT_QM
        | B2B_INFO_NM
        | B2B_INFO_FS;
    if ff & unsupported != 0 {
        eprintln!("[mpileup] this port supports the default annotations plus FORMAT/DP and FORMAT/AD only");
        return 1;
    }
    text.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
    if nsmpl > 0 {
        text.extend_from_slice(b"\tFORMAT");
        for s in &bsmpl.smpl {
            text.push(b'\t');
            text.extend_from_slice(s);
        }
    }
    text.push(b'\n');
    let Some(vh) = VHeader::parse(&text) else {
        eprintln!("[mpileup] failed to update the header");
        return 255;
    };
    match &mut out {
        Out::W(w) => {
            w.will_index(index);
            if w.write_header(&vh).is_err() {
                eprintln!("[mpileup] Error: failed to write the header to {out_name}");
                return 255;
            }
            if let Err(e) = w.init_index(&vh, output_fname.as_deref().unwrap_or(""), "(null)") {
                if let Out::W(w) = out {
                    w.abandon();
                }
                return super::cmd::fail(&e);
            }
        }
        Out::Sink(s) => {
            if let Err(c) = s.header(&vh) {
                return c;
            }
        }
    }
    let ids = Ids {
        indel: vh.id(b"INDEL"),
        idv: vh.id(b"IDV"),
        imf: vh.id(b"IMF"),
        dp: vh.id(b"DP"),
        i16: vh.id(b"I16"),
        qs: vh.id(b"QS"),
        vdb: vh.id(b"VDB"),
        sgb: vh.id(b"SGB"),
        rpbz: vh.id(b"RPBZ"),
        mqbz: vh.id(b"MQBZ"),
        mqsbz: vh.id(b"MQSBZ"),
        bqbz: vh.id(b"BQBZ"),
        scbz: vh.id(b"SCBZ"),
        mq0f: vh.id(b"MQ0F"),
        pl: vh.id(b"PL"),
        fdp: vh.id(b"DP"),
        ad: vh.id(b"AD"),
    };
    let mut bca = CallAux::new(conf.min_baseq, conf.max_baseq, conf.delta_baseq);
    bca.openq = conf.openq;
    bca.extq = conf.extq;
    bca.tandemq = conf.tandemq;
    bca.indel_bias = conf.indel_bias as f32;
    bca.min_frac = conf.min_frac;
    bca.min_support = conf.min_support as u32;
    bca.fmt_flag = conf.fmt_flag;
    bca.indel_win_size = conf.indel_win_size;
    let bc = Call { n: nsmpl, ..Default::default() };
    let bcr: Vec<CallRet> = vec![CallRet::default(); nsmpl];
    let nfiles = infiles.len();
    let mut mplp = Mplp::new(nfiles);
    if conf.flag & MPLP_SMART_OVERLAPS != 0 {
        mplp.init_overlaps();
    }
    if conf.max_depth == 0 {
        conf.max_depth = i32::MAX;
        eprintln!("[mpileup] Max depth set to maximum value ({})", i32::MAX);
    } else {
        eprintln!("[mpileup] maximum number of reads per input file set to -d {}", conf.max_depth);
        let md = conf.max_depth as f64 * nfiles as f64 / nsmpl.max(1) as f64;
        if md < 250. {
            eprintln!("Note: The maximum per-sample depth with -d {} is {:.1}x", conf.max_depth, md);
        }
    }
    mplp.set_maxcnt(conf.max_depth);
    conf.max_indel_depth *= nsmpl as i32;
    let confr = &conf;
    let mut inputs = Inputs {
        conf: confr,
        files: infiles,
        bam_ids,
        hdr,
        bsmpl,
        fasta,
        refs: RefCache { slots: [(-1, None), (-1, None)] },
    };
    let baq = if crate::accel::neon() { Some(BaqBatch::new()) } else { None };
    let mut ctx = Ctx { mplp, bca, bc, bcr, ids, nsmpl, out, out_name, vh, baq };
    let mut ret = 0;
    match regs {
        Some(r) if nregs > 0 => {
            for (ireg, (seq, beg, end)) in r.iter().enumerate() {
                if ireg > 0 {
                    for fi in 0..nfiles {
                        let fname = inputs.bsmpl.files[inputs.bam_ids[fi]].fname.clone();
                        if let Rd::Cram(c) = &mut inputs.files[fi].rd {
                            match open_region_cram(c, &mut inputs.hdr, seq, *beg, *end, &fname) {
                                Ok(it) => inputs.files[fi].it = Some(it),
                                Err(code) => return code,
                            }
                            ctx.mplp.reset();
                            continue;
                        }
                        let idx = inputs.files[fi].idx.take().unwrap();
                        match open_region(&idx, &mut inputs.hdr, seq, *beg, *end, &fname) {
                            Ok(it) => inputs.files[fi].it = Some(it),
                            Err(code) => return code,
                        }
                        inputs.files[fi].idx = Some(idx);
                        ctx.mplp.reset();
                    }
                }
                ret = ctx.mpileup_reg(&mut inputs, *beg, *end);
                if ret < 0 {
                    break;
                }
            }
        }
        Some(_) => {}
        None => ret = ctx.mpileup_reg(&mut inputs, 0, u32::MAX),
    }
    if ret < 0 {
        // exit(EXIT_FAILURE) without bcf_close: what htslib still held of the output is lost
        eprintln!("[mpileup] failed to read from input file");
        if let Out::W(w) = ctx.out {
            w.abandon();
        }
        return 1;
    }
    if let Out::W(w) = ctx.out {
        let not_closed = format!("[mpileup] Error: close failed .. {}\n", output_fname.as_deref().unwrap_or("(null)"));
        let w = match w.index_done(&not_closed) {
            Ok(w) => w,
            Err(e) => return super::cmd::fail(&e),
        };
        if w.close().is_err() {
            eprint!("{not_closed}");
            return 255;
        }
    }
    0
}

/// open_region over a CRAM (sam_itr_querys -> cram_itr_query).
fn open_region_cram(c: &mut crate::cram::CramReader, h: &mut Header, seq: &[u8], beg: u32, end: u32, fname: &str) -> Result<ItState, i32> {
    let reg = format!("{}:{}-{}", String::from_utf8_lossy(seq), beg as u64 + 1, end as u64 + 1);
    match crate::view::cram_query(c, h, reg.as_bytes()) {
        Some(true) => return Ok(ItState::Cram),
        Some(false) => return Ok(ItState::Finished),
        None => {}
    }
    if crate::view::cram_query(c, h, seq).is_some() {
        eprintln!("[E::mpileup] fail to parse region '{reg}'");
        return Err(1);
    }
    eprintln!("[E::mpileup] the sequence \"{}\" not found: {fname}", String::from_utf8_lossy(seq));
    Err(1)
}

fn open_region(idx: &Index, h: &mut Header, seq: &[u8], beg: u32, end: u32, fname: &str) -> Result<ItState, i32> {
    let reg = format!("{}:{}-{}", String::from_utf8_lossy(seq), beg as u64 + 1, end as u64 + 1);
    if let Some(it) = itr_querys(idx, h, reg.as_bytes()) {
        return Ok(it);
    }
    if itr_querys(idx, h, seq).is_some() {
        eprintln!("[E::mpileup] fail to parse region '{reg}'");
        return Err(1);
    }
    eprintln!("[E::mpileup] the sequence \"{}\" not found: {fname}", String::from_utf8_lossy(seq));
    Err(1)
}

struct Ctx {
    mplp: Mplp,
    bca: CallAux,
    bc: Call,
    bcr: Vec<CallRet>,
    ids: Ids,
    nsmpl: usize,
    out: Out,
    out_name: String,
    vh: VHeader,
    baq: Option<BaqBatch>,
}

impl Ctx {
    fn write(&mut self, mut rec: VRec) {
        match &mut self.out {
            Out::W(w) => {
                if w.write(&self.vh, &mut rec).is_err() {
                    eprintln!("[flush_bcf_records] Error: failed to write the record to {}", self.out_name);
                    std::process::exit(255);
                }
            }
            Out::Sink(s) => s.record(rec),
        }
    }


    /// mpileup_reg
    fn mpileup_reg(&mut self, inputs: &mut Inputs, beg: u32, end: u32) -> i32 {
        let nfiles = inputs.files.len();
        let conf = inputs.conf;
        let mut n_plp = vec![0i32; nfiles];
        let mut cols: Vec<Vec<Pileup1>> = vec![Vec::new(); nfiles];
        let mut gplp: Vec<Vec<Pileup1>> = vec![Vec::new(); self.nsmpl];
        let (mut tid, mut pos) = (0i32, 0i64);
        loop {
            let ret = self.mplp.auto(inputs, &mut tid, &mut pos, &mut n_plp);
            if ret <= 0 {
                return ret;
            }
            let p32 = pos as i32 as u32;
            if p32 < beg || p32 > end {
                continue;
            }
            let rf = inputs.refs.get(inputs.fasta.as_ref(), &inputs.hdr, tid);
            for i in 0..nfiles {
                cols[i].clear();
                cols[i].extend_from_slice(self.mplp.column(i, n_plp[i].max(0) as usize));
            }
            if let Some(r) = &rf {
                if conf.flag & MPLP_REALN != 0 {
                    mplp_realn(&cols, &mut self.mplp.slab.nodes, conf.flag, conf.max_read_len, r, self.baq.as_mut());
                }
            }
            let total_depth: i32 = n_plp.iter().sum();
            for g in gplp.iter_mut() {
                g.clear();
            }
            for col in &cols {
                for p in col {
                    let id = cd_sample(self.mplp.slab.nodes[p.node].cd);
                    gplp[id].push(*p);
                }
            }
            let ref0 = match &rf {
                Some(r) if (pos as usize) < r.len() => r[pos as usize],
                _ => b'N',
            };
            let ref16 = SEQ_NT16_TABLE[ref0 as usize] as i32;
            // mpileup-call's gVCF fast path may take the SNP site (the indel part below reads bc.tid/pos)
            let taken = match &mut self.out {
                Out::Sink(s) => s.snp_site(SnpSite {
                    plp: &gplp,
                    nodes: &self.mplp.slab.nodes,
                    ref16,
                    bca: &self.bca,
                    tid,
                    pos,
                }),
                Out::W(_) => false,
            };
            if taken {
                self.bc.tid = tid;
                self.bc.pos = pos;
            } else {
                callaux_clean(&mut self.bca, &mut self.bc, &mut self.bcr);
                let nodes = &self.mplp.slab.nodes;
                for (s, g) in gplp.iter().enumerate() {
                    glfgen(g, nodes, ref16, &mut self.bca, &mut self.bcr[s]);
                }
                self.bc.tid = tid;
                self.bc.pos = pos;
                call_combine(&mut self.bcr, &self.bca, ref16, &mut self.bc);
                let rec = call2bcf(&mut self.bc, &self.bca, &self.ids, conf.fmt_flag, None);
                self.write(rec);
            }
            if conf.flag & MPLP_NO_INDEL == 0 && total_depth < conf.max_indel_depth {
                callaux_clean(&mut self.bca, &mut self.bc, &mut self.bcr);
                let Some(r) = &rf else { continue };
                let nodes = &self.mplp.slab.nodes;
                let iret = gap_prep(&mut gplp, nodes, pos as i32, &mut self.bca, r);
                if iret >= 0 {
                    for (s, g) in gplp.iter().enumerate() {
                        glfgen(g, nodes, -1, &mut self.bca, &mut self.bcr[s]);
                    }
                    if call_combine(&mut self.bcr, &self.bca, -1, &mut self.bc) >= 0 {
                        let rec = call2bcf(&mut self.bc, &self.bca, &self.ids, conf.fmt_flag, Some(r));
                        self.write(rec);
                    }
                }
            }
        }
    }
}
