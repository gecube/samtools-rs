//! samtools 1.25 mpileup (bam_plcmd.c): the text pileup. Reads go through htslib's pileup engine as
//! vcf::plp ports it (bam_mplp_*, overlap removal, the depth cap) and BAQ through vcf::baq (sam_prob_realn),
//! with samtools' own read filter (mplp_func), -l positions (bedidx.c), samples (sample.c) and output.
//! Not ported: base modifications (-M, --output-mods).

use crate::bam::{BAM_FDUP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL, BAM_FREVERSE, BAM_FSECONDARY, BAM_FUNMAP, Header, Record};
use crate::faidx::Reference;
use crate::getopt::{HasArg::*, getopt_long, lo};
use crate::idxload::Index;
use crate::vcf::baq::{Realn, RealnJob, SEQ_NT16_TABLE, realn_finish, realn_prepare, sam_cap_mapq, sam_prob_realn};
use crate::vcf::mpileup::{BaqBatch, InFile, ItState, itr_querys};
use crate::vcf::plp::{Feeder, Mplp, Pileup1};
use crate::view::Rd;
use std::collections::{HashMap, HashSet, VecDeque};
use std::io::{Read, Write};
use std::rc::Rc;

const MPLP_NO_ORPHAN: u32 = 1 << 3;
const MPLP_REALN: u32 = 1 << 4;
const MPLP_REDO_BAQ: u32 = 1 << 6;
const MPLP_ILLUMINA13: u32 = 1 << 7;
const MPLP_IGNORE_RG: u32 = 1 << 8;
const MPLP_SMART_OVERLAPS: u32 = 1 << 10;
const MPLP_PRINT_MAPQ_CHAR: u32 = 1 << 11;
const MPLP_PRINT_QPOS: u32 = 1 << 12;
const MPLP_PRINT_QNAME: u32 = 1 << 13;
const MPLP_PRINT_FLAG: u32 = 1 << 14;
const MPLP_PRINT_RNAME: u32 = 1 << 15;
const MPLP_PRINT_POS: u32 = 1 << 16;
const MPLP_PRINT_MAPQ: u32 = 1 << 17;
const MPLP_PRINT_RNEXT: u32 = 1 << 19;
const MPLP_PRINT_PNEXT: u32 = 1 << 20;
const MPLP_PRINT_RLEN: u32 = 1 << 24;
const MPLP_PRINT_ENDPOS: u32 = 1 << 25;
const MPLP_PRINT_MODS: u32 = 1 << 26;
const MPLP_PRINT_QPOS5: u32 = 1 << 27;
const MPLP_PRINT_LAST: u32 = 1 << 28;

const MPLP_MAX_DEPTH: i32 = 8000;
const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

unsafe extern "C" {
    fn strerror(errnum: i32) -> *const std::ffi::c_char;
}

fn errstr(errno: i32) -> String {
    // SAFETY: strerror returns a NUL-terminated string valid until the next call; it is copied at once.
    unsafe { std::ffi::CStr::from_ptr(strerror(errno)) }.to_string_lossy().into_owned()
}

fn io_errno(e: &std::io::Error) -> i32 {
    e.raw_os_error().unwrap_or(5)
}

/// C atoi (as strtol, truncated to int).
fn atoi(s: &[u8]) -> i32 {
    crate::getopt::strtol(s, 10).0 as i32
}

fn lossy(s: &[u8]) -> String {
    String::from_utf8_lossy(s).into_owned()
}

// ---------------------------------------------------------------- bedidx.c: -l positions or BED

const LIDX_SHIFT: i64 = 13;

#[derive(Default)]
struct RegList {
    a: Vec<(i64, i64)>,
    idx: Vec<i32>,
    max_idx: i64,
}

struct Bed {
    h: HashMap<Vec<u8>, RegList>,
}

/// sscanf(s, "%llu"): (value, characters consumed) or None when no number was read.
fn scan_u64(s: &[u8]) -> Option<(u64, usize)> {
    let mut i = 0;
    while i < s.len() && s[i].is_ascii_whitespace() {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let st = i;
    let mut v: u64 = 0;
    let mut over = false;
    while i < s.len() && s[i].is_ascii_digit() {
        match v.checked_mul(10).and_then(|x| x.checked_add((s[i] - b'0') as u64)) {
            Some(x) => v = x,
            None => over = true,
        }
        i += 1;
    }
    if i == st {
        return None;
    }
    if over {
        v = u64::MAX;
    } else if neg {
        v = v.wrapping_neg();
    }
    Some((v, i))
}

/// bed_read. Err(errno), 0 for a parse error (its message printed).
fn bed_read(path: &str) -> Result<Bed, i32> {
    let raw = if path == "-" {
        let mut v = Vec::new();
        std::io::stdin().read_to_end(&mut v).map_err(|e| io_errno(&e))?;
        v
    } else {
        std::fs::read(path).map_err(|e| io_errno(&e))?
    };
    let data = if raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b {
        let mut v = Vec::new();
        let mut g = crate::textin::Gunzip::new(&raw[..]).map_err(|e| io_errno(&e))?;
        g.read_to_end(&mut v).map_err(|e| io_errno(&e))?;
        v
    } else {
        raw
    };
    let mut h: HashMap<Vec<u8>, RegList> = HashMap::new();
    let mut line_no: u32 = 0;
    let mut lines: Vec<&[u8]> = data.split(|&c| c == b'\n').collect();
    if data.last() == Some(&b'\n') || data.is_empty() {
        lines.pop();
    }
    for mut l in lines {
        if l.last() == Some(&b'\r') {
            l = &l[..l.len() - 1];
        }
        if l.is_empty() {
            continue;
        }
        line_no += 1;
        // a C string: up to its first NUL
        if let Some(z) = l.iter().position(|&c| c == 0) {
            l = &l[..z];
        }
        let mut i = 0;
        while i < l.len() && l[i].is_ascii_whitespace() {
            i += 1;
        }
        if i == l.len() || l[i] == b'#' {
            continue;
        }
        let mut e = i;
        while e < l.len() && !l[e].is_ascii_whitespace() {
            e += 1;
        }
        let name = &l[i..e];
        let (mut beg, mut end, mut num): (u64, u64, i32) = (0, 0, 0);
        if e < l.len() {
            let rest = &l[e + 1..];
            match scan_u64(rest) {
                None => {
                    // EOF (-1) when only spaces are left, else no conversion (0)
                    num = if rest.iter().all(|c| c.is_ascii_whitespace()) { -1 } else { 0 };
                }
                Some((b, n)) => {
                    beg = b;
                    num = 1;
                    if let Some((x, _)) = scan_u64(&rest[n..]) {
                        end = x;
                        num = 2;
                    }
                }
            }
        }
        if num == 1 {
            end = beg;
            beg = beg.wrapping_sub(1);
        }
        if num < 1 || end < beg {
            if name == b"browser" || name == b"track" {
                continue;
            }
            if num < 1 {
                eprintln!("[bed_read] Parse error reading \"{path}\" at line {line_no}");
            } else {
                eprintln!(
                    "[bed_read] Parse error reading \"{path}\" at line {line_no} : end ({end}) must not be less than start ({beg})"
                );
            }
            return Err(0);
        }
        h.entry(name.to_vec()).or_default().a.push((beg as i64, end as i64));
    }
    for p in h.values_mut() {
        p.a.sort();
        // bed_index_core
        let mut last_end: i64 = 0;
        for i in 0..p.a.len() {
            let (b, e) = p.a[i];
            let beg = if b >= 0 { b >> LIDX_SHIFT } else { 0 };
            let end = if e >= 0 { e >> LIDX_SHIFT } else { 0 };
            if end < last_end {
                continue;
            }
            if p.idx.len() < (end + 1) as usize {
                p.idx.resize((end + 1) as usize, 0);
            }
            let mut j = last_end;
            while j < beg {
                p.idx[j as usize] = if i > 0 { i as i32 - 1 } else { 0 };
                j += 1;
            }
            while j <= end {
                p.idx[j as usize] = i as i32;
                j += 1;
            }
            last_end = end + 1;
        }
        p.max_idx = last_end;
    }
    Ok(Bed { h })
}

impl Bed {
    /// bed_overlap
    fn overlap(&self, chr: &[u8], beg: i64, end: i64) -> bool {
        let Some(p) = self.h.get(chr) else { return false };
        if p.a.is_empty() {
            return false;
        }
        let mut min_off = 0usize;
        if !p.idx.is_empty() && p.max_idx > 0 && beg >= 0 {
            min_off = if beg >> LIDX_SHIFT >= p.max_idx {
                p.idx[(p.max_idx - 1) as usize]
            } else {
                p.idx[(beg >> LIDX_SHIFT) as usize]
            } as usize;
        }
        for &(b, e) in &p.a[min_off.min(p.a.len())..] {
            if b >= end {
                break;
            }
            if e > beg && b < end {
                return true;
            }
        }
        false
    }
}

// ---------------------------------------------------------------- sample.c: only for the "N samples" line

#[derive(Default)]
struct Samples {
    rg: HashSet<Vec<u8>>,
    sm: HashSet<Vec<u8>>,
}

impl Samples {
    fn add_pair(&mut self, key: &[u8], val: &[u8]) {
        if self.rg.contains(key) {
            return;
        }
        self.sm.insert(val.to_vec());
        self.rg.insert(key.to_vec());
    }

    /// bam_smpl_add
    fn add(&mut self, fname: &str, txt: Option<&[u8]>) {
        let Some(t) = txt else {
            self.add_pair(fname.as_bytes(), fname.as_bytes());
            return;
        };
        let find = |from: usize, pat: &[u8]| -> Option<usize> {
            if from > t.len() {
                return None;
            }
            t[from..].windows(pat.len()).position(|w| w == pat).map(|x| x + from)
        };
        let field_end = |s: usize| -> usize {
            let mut u = s;
            while u < t.len() && t[u] != b'\t' && t[u] != b'\n' {
                u += 1;
            }
            u
        };
        let mut p = 0usize;
        let mut n = 0;
        let mut first_sm: Option<Vec<u8>> = None;
        while let Some(q0) = find(p, b"@RG") {
            p = q0 + 3;
            let q = find(p, b"\tID:").map(|x| x + 4);
            let r = find(p, b"\tSM:").map(|x| x + 4);
            let (Some(q), Some(r)) = (q, r) else { break };
            let u = field_end(q);
            let v = field_end(r);
            // both ends become NULs before either string is read
            let qe = if v >= q && v < u { v } else { u };
            let re = if u >= r && u < v { u } else { v };
            let mut key = fname.as_bytes().to_vec();
            key.push(b'/');
            key.extend_from_slice(&t[q..qe]);
            let val = t[r..re].to_vec();
            self.add_pair(&key, &val);
            if first_sm.is_none() {
                first_sm = Some(val);
            }
            p = q.max(r);
            n += 1;
        }
        if n == 0 {
            self.add_pair(fname.as_bytes(), fname.as_bytes());
        } else if n == 1
            && let Some(s) = first_sm
        {
            self.add_pair(fname.as_bytes(), &s);
        }
    }
}

// ---------------------------------------------------------------- configuration

struct Conf {
    min_mq: i32,
    flag: u32,
    min_baseq: i32,
    capq_thres: i32,
    max_depth: i32,
    all: i32,
    rev_del: bool,
    rflag_require: i64,
    rflag_filter: i64,
    reg: Option<Vec<u8>>,
    fai: Option<Reference>,
    fai_fname: Option<String>,
    output_fname: Option<String>,
    bed: Option<Bed>,
    rghash: Option<HashSet<Vec<u8>>>,
    auxlist: Option<Vec<Vec<u8>>>,
    sep: u8,
    empty: u8,
    no_ins: i32,
    no_del: i32,
    no_ends: bool,
    in_reference: Option<String>,
    /// --input-fmt-option filter=
    in_filter: Option<Vec<u8>>,
}

/// mplp_ref_t: three cached sequences, slot 0 the current tid.
struct RefSlots {
    id: [i32; 3],
    seq: [Option<Rc<Vec<u8>>>; 3],
}

/// The read source of every input (mplp_aux_t and mplp_func).
struct Src<'a> {
    conf: &'a Conf,
    files: Vec<InFile>,
    hdr: Header,
    refs: RefSlots,
    /// per input: curr_tid, failed_tid
    aux: Vec<(i32, i32)>,
    /// SAMTOOLS_RS_ACCEL=neon with BAQ and one input: reads are taken ahead and their HMMs computed together
    ahead: Option<Ahead>,
}

/// Reads taken ahead of the pileup (one input, BAQ on, SAMTOOLS_RS_ACCEL=neon): mplp_func done on up to AHEAD reads
/// at once, their BAQ HMMs batched (baq_neon, bit for bit the scalar ones). It runs only where taking a read early
/// changes nothing else: on the pileup's current reference (cached in slot 0, so mplp_get_ref has no side effect)
/// and in order. A read that breaks that (another reference, a position going back, a CIGAR operation the overlap
/// code rejects) goes through mplp_func alone and ends the batch, so every message comes in the order C prints it.
struct Ahead {
    batch: BaqBatch,
    /// filtered reads to hand out, with the reader's return value
    ready: VecDeque<(i32, Record)>,
    /// the reader's end or error, returned once after the ready reads
    end: Option<i32>,
    /// the last read taken (tid, pos)
    last: (i32, i64),
}

const AHEAD: usize = 64;

impl Src<'_> {
    /// mplp_get_ref
    fn get_ref(&mut self, file: usize, tid: i32) -> Option<Rc<Vec<u8>>> {
        let fai = self.conf.fai.as_ref()?;
        let curr_tid = self.aux[file].0;
        let r = &mut self.refs;
        if tid == r.id[0] {
            return r.seq[0].clone();
        }
        for x in 1..3 {
            if tid != r.id[x] {
                continue;
            }
            if tid == curr_tid {
                let (tid_x, seq_x) = (r.id[x], r.seq[x].take());
                for k in (1..=x).rev() {
                    r.id[k] = r.id[k - 1];
                    r.seq[k] = r.seq[k - 1].take();
                }
                r.id[0] = tid_x;
                r.seq[0] = seq_x;
                return r.seq[0].clone();
            }
            return r.seq[x].clone();
        }
        r.seq[2] = None;
        let x = if tid == curr_tid {
            r.id[2] = r.id[1];
            r.seq[2] = r.seq[1].take();
            r.id[1] = r.id[0];
            r.seq[1] = r.seq[0].take();
            0
        } else {
            r.id[2] = r.id[1];
            r.seq[2] = r.seq[1].take();
            1
        };
        r.id[x] = tid;
        let got = if tid + 1 == self.aux[file].1 {
            None
        } else {
            self.hdr.names.get(tid as usize).and_then(|n| fai.fetch_seq(n))
        };
        match got {
            Some(s) => {
                let rc = Rc::new(s);
                r.seq[x] = Some(rc.clone());
                Some(rc)
            }
            None => {
                self.aux[file].1 = tid + 1;
                r.seq[x] = None;
                r.id[x] = -1;
                None
            }
        }
    }
}

impl Src<'_> {
    /// mplp_func's read filters before the reference: false to skip the read.
    fn keep(&self, b: &mut Record) -> bool {
        let conf = self.conf;
        if b.tid < 0 || b.flag & BAM_FUNMAP != 0 {
            return false;
        }
        let f = b.flag as i64;
        if conf.rflag_require != 0 && conf.rflag_require & f == 0 {
            return false;
        }
        if conf.rflag_filter != 0 && conf.rflag_filter & f != 0 {
            return false;
        }
        if let Some(bed) = &conf.bed
            && conf.all == 0
            && !bed.overlap(&self.hdr.names[b.tid as usize], b.pos, b.endpos())
        {
            return false;
        }
        if let Some(rg) = &conf.rghash
            && let Some(t) = b.aux_find(*b"RG")
            && b.data[t] == b'Z'
            && b.aux_z(t).is_some_and(|v| rg.contains(v))
        {
            return false;
        }
        if conf.flag & MPLP_ILLUMINA13 != 0 {
            let qo = b.qual_off();
            for i in 0..b.l_qseq as usize {
                let q = b.data[qo + i];
                b.data[qo + i] = if q > 31 { q - 31 } else { 0 };
            }
        }
        true
    }

    /// mplp_func after BAQ: the mapping-quality cap and the MAPQ and orphan filters; true to skip the read.
    fn skip_after_baq(&self, b: &mut Record, rf: Option<&[u8]>) -> bool {
        let conf = self.conf;
        if let Some(r) = rf
            && conf.capq_thres > 10
        {
            let q = sam_cap_mapq(b, r, r.len() as i64, conf.capq_thres);
            if q < 0 {
                return true;
            } else if b.qual as i32 > q {
                b.qual = q as u8;
            }
        }
        (b.qual as i32) < conf.min_mq
            || (conf.flag & MPLP_NO_ORPHAN != 0 && b.flag & BAM_FPAIRED != 0 && b.flag & BAM_FPROPER_PAIR == 0)
    }

    /// mplp_func on reads taken ahead (see Ahead).
    fn read_ahead(&mut self, file: usize, b: &mut Record) -> i32 {
        loop {
            let a = self.ahead.as_mut().unwrap();
            if let Some((ret, r)) = a.ready.pop_front() {
                *b = r;
                return ret;
            }
            if let Some(ret) = a.end.take() {
                return ret;
            }
            let t = self.refs.id[0];
            let rf = match &self.refs.seq[0] {
                Some(r) if t >= 0 && t == self.aux[file].0 => r.clone(),
                _ => {
                    let ret = self.read_one(file, b);
                    if ret >= 0 {
                        self.ahead.as_mut().unwrap().last = (b.tid, b.pos);
                    }
                    return ret;
                }
            };
            let bflag = if self.conf.flag & MPLP_REDO_BAQ != 0 { 7 } else { 3 };
            // (ret, read, its HMM job, the reference of a read mplp_func ran on whole)
            type Item = (i32, Record, Option<RealnJob>, Option<Option<Rc<Vec<u8>>>>);
            let mut items: Vec<Item> = Vec::new();
            while items.len() < AHEAD {
                let mut r = Record::default();
                let ret = self.files[file].next(&self.hdr, &mut r);
                if ret < 0 {
                    self.ahead.as_mut().unwrap().end = Some(ret);
                    break;
                }
                if !self.keep(&mut r) {
                    continue;
                }
                let a = self.ahead.as_mut().unwrap();
                let in_step = r.tid == t
                    && r.tid == a.last.0
                    && r.pos >= a.last.1
                    && (0..r.n_cigar as usize).all(|k| r.cigar(k) & 0xf <= 8);
                a.last = (r.tid, r.pos);
                if !in_step {
                    // mplp_func as C runs it on this read, and the batch ends here
                    let rf = self.get_ref(file, r.tid);
                    if let Some(x) = &rf
                        && (x.len() as i64) <= r.pos
                    {
                        eprintln!("[mplp_func] Skipping because {} is outside of {} [ref:{}]", r.pos, x.len(), r.tid);
                        break;
                    }
                    if let Some(x) = &rf
                        && self.conf.flag & MPLP_REALN != 0
                    {
                        sam_prob_realn(&mut r, x, x.len() as i64, bflag);
                    }
                    items.push((ret, r, None, Some(rf)));
                    break;
                }
                if (rf.len() as i64) <= r.pos {
                    eprintln!("[mplp_func] Skipping because {} is outside of {} [ref:{}]", r.pos, rf.len(), r.tid);
                    continue;
                }
                let job = match realn_prepare(&mut r, &rf, rf.len() as i64, bflag) {
                    Realn::Job(j) => Some(j),
                    Realn::Done(_) => None,
                };
                items.push((ret, r, job, None));
            }
            let jobs: Vec<&RealnJob> = items.iter().filter_map(|x| x.2.as_ref()).collect();
            let mut res = if jobs.is_empty() { Vec::new() } else { self.ahead.as_mut().unwrap().batch.run(&jobs) }
                .into_iter();
            let mut ready = VecDeque::with_capacity(items.len());
            for (ret, mut r, job, done) in items {
                if let Some(j) = &job
                    && let Some((state, q)) = res.next().unwrap()
                {
                    realn_finish(&mut r, j, &state, &q);
                }
                let rr = done.unwrap_or_else(|| Some(rf.clone()));
                if !self.skip_after_baq(&mut r, rr.as_deref().map(|v| &v[..])) {
                    ready.push_back((ret, r));
                }
            }
            self.ahead.as_mut().unwrap().ready = ready;
        }
    }

    /// mplp_func, one read at a time.
    fn read_one(&mut self, file: usize, b: &mut Record) -> i32 {
        let conf = self.conf;
        let mut has_ref = false;
        let mut last_tid = -1;
        let mut rf: Option<Rc<Vec<u8>>> = None;
        loop {
            let ret = self.files[file].next(&self.hdr, b);
            if ret < 0 {
                return ret;
            }
            if !self.keep(b) {
                continue;
            }
            if conf.fai.is_some() && b.tid >= 0 {
                if !has_ref || last_tid != b.tid {
                    rf = self.get_ref(file, b.tid);
                    has_ref = rf.is_some();
                    last_tid = b.tid;
                }
                if let Some(r) = &rf
                    && (r.len() as i64) <= b.pos
                {
                    eprintln!("[mplp_func] Skipping because {} is outside of {} [ref:{}]", b.pos, r.len(), b.tid);
                    continue;
                }
            } else {
                has_ref = false;
            }
            if has_ref
                && let Some(r) = &rf
                && conf.flag & MPLP_REALN != 0
            {
                sam_prob_realn(b, r, r.len() as i64, if conf.flag & MPLP_REDO_BAQ != 0 { 7 } else { 3 });
            }
            let skip = self.skip_after_baq(b, if has_ref { rf.as_deref().map(|v| &v[..]) } else { None });
            if !skip {
                return ret;
            }
        }
    }
}

impl Feeder for Src<'_> {
    fn read(&mut self, file: usize, b: &mut Record) -> i32 {
        if self.ahead.is_some() { self.read_ahead(file, b) } else { self.read_one(file, b) }
    }

    fn construct(&mut self, _file: usize, _b: &Record) -> i64 {
        0
    }
}

// ---------------------------------------------------------------- output

const SEQ_NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

#[inline]
fn seqi(b: &Record, i: usize) -> u8 {
    let v = b.data[b.seq_off() + (i >> 1)];
    if i & 1 == 0 { v >> 4 } else { v & 0xf }
}

#[inline]
fn base_qual(b: &Record, p: &Pileup1) -> i32 {
    if p.qpos < b.l_qseq { b.data[b.qual_off() + p.qpos as usize] as i32 } else { 0 }
}

fn put_int(out: &mut Vec<u8>, v: i64) {
    crate::numfmt::put_i64(out, v);
}

/// bam_plp_insertion (no base modifications): the inserted sequence with pads, its length, and the length of a
/// deletion right after it.
fn insertion(p: &Pileup1, b: &Record, ins: &mut Vec<u8>) -> (i64, i32) {
    ins.clear();
    let n = b.n_cigar as i32;
    let mut nb = 0i64;
    let mut k = p.cigar_ind + 1;
    while k < n {
        let c = b.cigar(k as usize);
        match c & 0xf {
            1 | 6 => nb += (c >> 4) as i64,
            _ => break,
        }
        k += 1;
    }
    let mut del_len = 0i32;
    let mut k = p.cigar_ind + 1;
    let mut j: i64 = 1;
    while k < n {
        let c = b.cigar(k as usize);
        let l = (c >> 4) as i64;
        match c & 0xf {
            6 => ins.extend(std::iter::repeat_n(b'*', l as usize)),
            1 => {
                for _ in 0..l {
                    let qi = p.qpos as i64 + j - p.is_del as i64;
                    ins.push(if qi < b.l_qseq as i64 { SEQ_NT16_STR[seqi(b, qi as usize) as usize] } else { b'N' });
                    j += 1;
                }
            }
            2 => {
                let mut len64 = l as u64;
                while k + 1 < n && b.cigar(k as usize + 1) & 0xf == 2 {
                    k += 1;
                    len64 += (b.cigar(k as usize) >> 4) as u64;
                }
                del_len = len64.min(i32::MAX as u64) as i32;
                break;
            }
            _ => break,
        }
        k += 1;
    }
    (nb, del_len)
}

/// pileup_seq
fn pileup_seq(out: &mut Vec<u8>, ins: &mut Vec<u8>, p: &Pileup1, b: &Record, pos: i64, rf: Option<&[u8]>, conf: &Conf) {
    let rev = b.flag & BAM_FREVERSE != 0;
    let ref_len = rf.map_or(0, |r| r.len() as i64);
    if !conf.no_ends && p.is_head {
        out.push(b'^');
        out.push(if b.qual > 93 { 126 } else { b.qual + 33 });
    }
    if !p.is_del {
        let mut c = if p.qpos < b.l_qseq { seqi(b, p.qpos as usize) } else { 15 };
        if let Some(r) = rf {
            let rb = if pos < ref_len { SEQ_NT16_TABLE[r[pos as usize] as usize] } else { 15 };
            if c == rb {
                c = 0;
            }
        }
        out.push(if rev { b",acmgrsvtwyhkdbn"[c as usize] } else { b".ACMGRSVTWYHKDBN"[c as usize] });
    } else {
        out.push(if p.is_refskip {
            if rev { b'<' } else { b'>' }
        } else if rev && conf.rev_del {
            b'#'
        } else {
            b'*'
        });
    }
    let mut del_len = -(p.indel as i64);
    if p.indel > 0 {
        let (len, dl) = insertion(p, b, ins);
        del_len = dl as i64;
        if conf.no_ins < 2 {
            out.push(b'+');
            put_int(out, len);
        }
        if conf.no_ins == 0 {
            if rev {
                let pad = if conf.rev_del { b'#' } else { b'*' };
                out.extend(ins.iter().map(|&c| if c != b'*' { c.to_ascii_lowercase() } else { pad }));
            } else {
                out.extend(ins.iter().map(|c| c.to_ascii_uppercase()));
            }
        }
    }
    if del_len > 0 {
        if conf.no_del < 2 {
            put_int(out, -del_len);
        }
        if conf.no_del == 0 {
            for j in 1..=del_len {
                let c = match rf {
                    Some(r) if (pos as i32 as i64) + j < ref_len => r[(pos + j) as usize],
                    _ => b'N',
                };
                out.push(if rev { c.to_ascii_lowercase() } else { c.to_ascii_uppercase() });
            }
        }
    }
    if !conf.no_ends && p.is_tail {
        out.push(b'$');
    }
}

/// The optional columns' placeholders of an input with no reads (print_empty_pileup, n_plp == 0).
fn empty_columns(out: &mut Vec<u8>, conf: &Conf) {
    let mut f = MPLP_PRINT_MAPQ_CHAR;
    while f < MPLP_PRINT_LAST {
        if f != MPLP_PRINT_MODS && conf.flag & f != 0 {
            out.extend_from_slice(b"\t*");
        }
        f <<= 1;
    }
    if let Some(a) = &conf.auxlist {
        for _ in 0..a.len() {
            out.extend_from_slice(b"\t*");
        }
    }
}

fn print_empty_pileup(out: &mut Vec<u8>, conf: &Conf, tname: &[u8], pos: i64, n: usize, rf: Option<&[u8]>) {
    out.extend_from_slice(tname);
    out.push(b'\t');
    put_int(out, pos + 1);
    out.push(b'\t');
    out.push(match rf {
        Some(r) if pos < r.len() as i64 => r[pos as usize],
        _ => b'N',
    });
    for _ in 0..n {
        out.extend_from_slice(b"\t0\t*\t*");
        empty_columns(out, conf);
    }
    out.push(b'\n');
}

/// bam_aux2f
fn aux2f(d: &[u8], s: usize) -> f64 {
    match d[s] {
        b'd' => f64::from_le_bytes(d[s + 1..s + 9].try_into().unwrap()),
        b'f' => f32::from_le_bytes(d[s + 1..s + 5].try_into().unwrap()) as f64,
        _ => 0.0,
    }
}

/// One input's columns at a position: depth, bases, qualities, the -s/-O/--output-* columns.
#[allow(clippy::too_many_arguments)]
fn print_input(
    out: &mut Vec<u8>,
    seq: &mut Vec<u8>,
    qual: &mut Vec<u8>,
    ins: &mut Vec<u8>,
    plp: &[Pileup1],
    mplp: &Mplp,
    h: &Header,
    pos: i64,
    rf: Option<&[u8]>,
    conf: &Conf,
) {
    seq.clear();
    qual.clear();
    let mut cnt = 0i64;
    for p in plp {
        let b = &mplp.slab.nodes[p.node].b;
        let c = base_qual(b, p);
        if c >= conf.min_baseq {
            pileup_seq(seq, ins, p, b, pos, rf, conf);
            qual.push(if c + 33 < 126 { (c + 33) as u8 } else { 126 });
            cnt += 1;
        }
    }
    out.push(b'\t');
    put_int(out, cnt);
    out.push(b'\t');
    if plp.is_empty() {
        out.extend_from_slice(b"*\t*");
        empty_columns(out, conf);
        return;
    }
    if seq.is_empty() {
        out.push(b'*');
    } else {
        out.extend_from_slice(seq);
    }
    out.push(b'\t');
    if qual.is_empty() {
        out.push(b'*');
    } else {
        out.extend_from_slice(qual);
    }
    let kept = || plp.iter().map(|p| (p, &mplp.slab.nodes[p.node].b)).filter(|(p, b)| base_qual(b, p) >= conf.min_baseq);
    let name = |tid: i32, out: &mut Vec<u8>| {
        if tid >= 0 {
            out.extend_from_slice(&h.names[tid as usize]);
        } else {
            out.push(b'*');
        }
    };
    let mut f = MPLP_PRINT_MAPQ_CHAR;
    while f < MPLP_PRINT_LAST {
        if f != MPLP_PRINT_MODS && conf.flag & f != 0 {
            out.push(b'\t');
            let mut n = 0;
            for (p, b) in kept() {
                if n > 0 && f != MPLP_PRINT_MAPQ_CHAR {
                    out.push(b',');
                }
                n += 1;
                match f {
                    MPLP_PRINT_MAPQ_CHAR => out.push((b.qual as u32 + 33).min(126) as u8),
                    MPLP_PRINT_QPOS => put_int(out, p.qpos as i64 + 1),
                    MPLP_PRINT_QPOS5 => {
                        let v = if b.flag & BAM_FREVERSE != 0 {
                            b.l_qseq as i64 - p.qpos as i64 + p.is_del as i64
                        } else {
                            p.qpos as i64 + 1
                        };
                        put_int(out, v);
                    }
                    MPLP_PRINT_QNAME => out.extend_from_slice(b.qname()),
                    MPLP_PRINT_FLAG => put_int(out, b.flag as i64),
                    MPLP_PRINT_RNAME => name(b.tid, out),
                    MPLP_PRINT_POS => put_int(out, b.pos + 1),
                    MPLP_PRINT_MAPQ => put_int(out, b.qual as i64),
                    MPLP_PRINT_RNEXT => name(b.mtid, out),
                    MPLP_PRINT_PNEXT => put_int(out, b.mpos + 1),
                    MPLP_PRINT_RLEN => put_int(out, b.l_qseq as i64),
                    MPLP_PRINT_ENDPOS => put_int(out, b.endpos() as i32 as i64),
                    _ => {}
                }
            }
            if n == 0 {
                out.push(b'*');
            }
        }
        f <<= 1;
    }
    if let Some(list) = &conf.auxlist {
        for tag in list {
            let tag = [tag[0], tag[1]];
            out.push(b'\t');
            let mut n = 0;
            for (_, b) in kept() {
                if n > 0 {
                    out.push(conf.sep);
                }
                n += 1;
                let Some(t) = b.aux_find(tag) else {
                    out.push(conf.empty);
                    continue;
                };
                match b.data[t] {
                    b'Z' | b'H' => out.extend_from_slice(b.aux_z(t).unwrap_or(b"")),
                    b'I' | b'i' | b'C' | b'c' | b'S' | b's' => put_int(out, crate::bam::aux2i(&b.data, t)),
                    b'd' | b'f' => crate::numfmt::put_kputd(out, aux2f(&b.data, t)),
                    b'A' => out.push(b.data[t + 1]),
                    _ => out.push(b'*'),
                }
            }
            if n == 0 {
                out.push(b'*');
            }
        }
    }
}

// ---------------------------------------------------------------- the pileup

fn exit_fail() -> i32 {
    1
}

/// mpileup(): the pileup of `files` (with index files `idx` under -X).
fn mpileup(conf: &Conf, files: &[String], idx_files: Option<&[String]>) -> i32 {
    let nfn = files.len();
    if nfn == 0 {
        eprintln!("[mpileup] no input file/data given");
        return exit_fail();
    }
    let mut samples = Samples::default();
    let mut infiles: Vec<InFile> = Vec::new();
    let mut hdr: Option<Header> = None;
    let (mut tid0, mut beg0, mut end0) = (0i32, 0i64, HTS_POS_MAX);
    let cram_ref = conf.fai_fname.clone().or_else(|| conf.in_reference.clone());
    for (i, fname) in files.iter().enumerate() {
        let (mut rd, mut h) = match crate::view::open_bam_or_cram(fname, 0, cram_ref.as_deref()) {
            Ok(x) => x,
            Err((0, e)) => {
                // hts_open_format's line: the open printed it already when hts_hopen failed (its errno text comes
                // back without Rust's "(os error N)")
                if e.contains(" (os error") {
                    eprintln!("[E::hts_open_format] Failed to open file \"{fname}\" : {}", e.split(" (os error").next().unwrap_or(""));
                }
                let e = e.split(" (os error").next().unwrap_or("");
                eprintln!("[mpileup] failed to open {fname}: {e}");
                return exit_fail();
            }
            Err((2, _)) if conf.fai_fname.is_none() => {
                eprintln!("[mpileup] failed to open {fname}: {}", crate::hts::strerror_text(crate::hts::bad_reference(fname)));
                return exit_fail();
            }
            Err((2, _)) => {
                eprintln!("[mpileup] failed to process {}: No such file or directory", cram_ref.as_deref().unwrap_or(""));
                return exit_fail();
            }
            Err(_) => {
                eprintln!("[mpileup] fail to read the header of {fname}");
                return exit_fail();
            }
        };
        rd.set_filter(conf.in_filter.as_deref());
        if let Rd::Cram(c) = &mut rd {
            c.decode_md = 0;
        }
        let txt = h.text_cstr().to_vec();
        samples.add(fname, if conf.flag & MPLP_IGNORE_RG != 0 { None } else { Some(&txt) });
        let mut f = InFile { rd, it: None, idx: None };
        if let Some(reg) = &conf.reg {
            let fidx = idx_files.map(|v| v[i].as_str());
            let bounds;
            if let Rd::Cram(c) = &mut f.rd {
                if !c.load_index(fname, fidx) {
                    eprintln!("[mpileup] fail to load index for {fname}");
                    return exit_fail();
                }
                match crate::view::cram_query(c, &mut h, reg) {
                    Some(true) => f.it = Some(ItState::Cram),
                    Some(false) => f.it = Some(ItState::Finished),
                    None => {
                        eprintln!("[E::mpileup] fail to parse region '{}' with {fname}", lossy(reg));
                        return exit_fail();
                    }
                }
                bounds = match reg.as_slice() {
                    b"." | b"*" => (0, 0, 0),
                    _ => crate::region::parse_region(reg, &mut h).unwrap_or((0, 0, 0)),
                };
            } else {
                let loaded = match fidx {
                    Some(p) => Index::load_named(fname, p),
                    None => Index::load_for_logged(fname),
                };
                let Some(index) = loaded else {
                    eprintln!("[mpileup] fail to load index for {fname}");
                    return exit_fail();
                };
                let Some(it) = itr_querys(&index, &mut h, reg) else {
                    eprintln!("[E::mpileup] fail to parse region '{}' with {fname}", lossy(reg));
                    return exit_fail();
                };
                f.it = Some(it);
                bounds = match reg.as_slice() {
                    b"." | b"*" => (0, 0, 0),
                    _ => match crate::region::parse_region(reg, &mut h) {
                        // hts_itr_query: a reference past the index's leaves the iterator's fields zero
                        Some((t, b, e)) if (t as usize) < index.refs.len() => (t, b.max(0), e),
                        _ => (0, 0, 0),
                    },
                };
                f.idx = Some(index);
            }
            if i == 0 {
                (tid0, beg0, end0) = bounds;
            }
        }
        infiles.push(f);
        if i == 0 {
            hdr = Some(h);
        }
    }
    let hdr = hdr.expect("one input at least");
    eprintln!("[mpileup] {} samples in {} input files", samples.sm.len(), nfn);
    let sink: Box<dyn Write> = match &conf.output_fname {
        Some(p) => match std::fs::File::create(p) {
            Ok(f) => Box::new(f),
            Err(e) => {
                eprintln!("[mpileup] failed to write to {p}: {}", errstr(io_errno(&e)));
                return exit_fail();
            }
        },
        None => Box::new(std::io::stdout().lock()),
    };
    let mut w = std::io::BufWriter::with_capacity(1 << 16, sink);
    let mut mplp = Mplp::new(nfn);
    if conf.flag & MPLP_SMART_OVERLAPS != 0 {
        mplp.init_overlaps();
    }
    let max_depth = if conf.max_depth == 0 {
        eprintln!("[mpileup] Max depth set to maximum value ({})", i32::MAX);
        i32::MAX
    } else {
        if conf.max_depth.wrapping_mul(nfn as i32) > 1 << 20 {
            eprintln!("[mpileup] Combined max depth is above 1M. Potential memory hog!");
        }
        conf.max_depth
    };
    mplp.set_maxcnt(max_depth);
    let hmain = hdr.clone_for_format();
    let h = &hmain;
    let nref = h.names.len() as i32;
    let tlen = |tid: i32| -> i64 { h.lens.get(tid as usize).map_or(0, |&l| l as i64) };
    let mut src = Src {
        conf,
        files: infiles,
        hdr,
        refs: RefSlots { id: [-1; 3], seq: [None, None, None] },
        aux: vec![(0, 0); nfn],
        ahead: (crate::accel::neon() && nfn == 1 && conf.fai.is_some() && conf.flag & MPLP_REALN != 0).then(|| Ahead {
            batch: BaqBatch::new(),
            ready: VecDeque::new(),
            end: None,
            last: (-1, -1),
        }),
    };
    let mut buf: Vec<u8> = Vec::with_capacity(1 << 12);
    let (mut seq, mut qual, mut ins) = (Vec::new(), Vec::new(), Vec::new());
    let mut n_plp = vec![0i32; nfn];
    let (mut tid, mut pos) = (0i32, 0i64);
    let mut last_tid: i32 = -1;
    let mut last_pos: i64 = -1;
    let mut one_seq = false;
    let bed_skip = |name: &[u8], p: i64| conf.bed.as_ref().is_some_and(|b| !b.overlap(name, p, p + 1));
    macro_rules! flush {
        ($ret:expr) => {
            if w.write_all(&buf).is_err() {
                eprintln!("Failed to write pileup data.");
                let _ = w.flush();
                return $ret;
            }
            buf.clear();
        };
    }
    let mut ret;
    loop {
        ret = mplp.auto(&mut src, &mut tid, &mut pos, &mut n_plp);
        if ret <= 0 {
            break;
        }
        src.aux[0].0 = tid;
        one_seq = true;
        if conf.reg.is_some() && (pos < beg0 || pos >= end0) {
            continue;
        }
        if pos >= tlen(tid) {
            continue;
        }
        if conf.all != 0 {
            while tid > last_tid {
                if last_tid >= 0 && conf.reg.is_none() {
                    loop {
                        last_pos += 1;
                        if last_pos >= tlen(last_tid) {
                            break;
                        }
                        let name = &h.names[last_tid as usize];
                        if bed_skip(name, last_pos) {
                            continue;
                        }
                        let r = src.get_ref(0, last_tid);
                        print_empty_pileup(&mut buf, conf, name, last_pos, nfn, r.as_deref().map(|v| v.as_slice()));
                        flush!(ret);
                    }
                }
                last_tid += 1;
                last_pos = -1;
                if conf.all < 2 {
                    break;
                }
            }
        }
        if last_tid != tid {
            let _ = src.get_ref(0, tid);
            last_tid = tid;
        }
        if conf.all != 0 {
            let rf = src.get_ref(0, tid);
            let name = &h.names[tid as usize];
            loop {
                last_pos += 1;
                if last_pos >= pos {
                    break;
                }
                if conf.reg.is_some() && last_pos < beg0 {
                    continue;
                }
                if bed_skip(name, last_pos) {
                    continue;
                }
                print_empty_pileup(&mut buf, conf, name, last_pos, nfn, rf.as_deref().map(|v| v.as_slice()));
                flush!(ret);
            }
            last_pos = pos;
        }
        if tid >= 0 && bed_skip(&h.names[tid as usize], pos) {
            continue;
        }
        let rf = src.get_ref(0, tid);
        let r = rf.as_deref().map(|v| v.as_slice());
        buf.extend_from_slice(&h.names[tid as usize]);
        buf.push(b'\t');
        put_int(&mut buf, pos + 1);
        buf.push(b'\t');
        buf.push(match r {
            Some(r) if pos < r.len() as i64 => r[pos as usize],
            _ => b'N',
        });
        for i in 0..nfn {
            let col = mplp.column(i, n_plp[i] as usize);
            print_input(&mut buf, &mut seq, &mut qual, &mut ins, col, &mplp, h, pos, r, conf);
        }
        buf.push(b'\n');
        flush!(ret);
    }
    if ret < 0 {
        let _ = w.flush();
        eprintln!("samtools mpileup: error reading from input file");
        return 1;
    }
    if conf.all != 0 {
        if last_tid < 0 && conf.reg.is_some() && conf.all > 1 {
            last_tid = tid0;
            last_pos = beg0 - 1;
            let _ = src.get_ref(0, tid0);
        } else if last_tid < 0 && !one_seq && conf.all > 1 {
            last_tid = 0;
        }
        while last_tid >= 0 && last_tid < nref {
            let r = src.get_ref(0, last_tid);
            let name = &h.names[last_tid as usize];
            loop {
                last_pos += 1;
                if last_pos >= tlen(last_tid) || last_pos >= end0 {
                    break;
                }
                if bed_skip(name, last_pos) {
                    continue;
                }
                print_empty_pileup(&mut buf, conf, name, last_pos, nfn, r.as_deref().map(|v| v.as_slice()));
                flush!(ret);
            }
            last_tid += 1;
            last_pos = -1;
            if conf.all < 2 || conf.reg.is_some() {
                break;
            }
        }
    }
    if w.flush().is_err() {
        eprintln!("Failed to write pileup data.");
    }
    ret
}

// ---------------------------------------------------------------- options

/// bam_flag2str
fn flag2str(f: i64) -> String {
    const NAMES: [&str; 12] = [
        "PAIRED",
        "PROPER_PAIR",
        "UNMAP",
        "MUNMAP",
        "REVERSE",
        "MREVERSE",
        "READ1",
        "READ2",
        "SECONDARY",
        "QCFAIL",
        "DUP",
        "SUPPLEMENTARY",
    ];
    NAMES.iter().enumerate().filter(|(i, _)| f & (1 << i) != 0).map(|(_, n)| *n).collect::<Vec<_>>().join(",")
}

fn print_usage(max_depth: i32, min_mq: i32, min_baseq: i32, rreq: i64, rfilt: i64) {
    eprint!(
        "\n\
Usage: samtools mpileup [options] in1.bam [in2.bam [...]]\n\
\n\
Input options:\n\
\x20 -6, --illumina1.3+      quality is in the Illumina-1.3+ encoding\n\
\x20 -A, --count-orphans     do not discard anomalous read pairs\n\
\x20 -b, --bam-list FILE     list of input BAM filenames, one per line\n\
\x20 -B, --no-BAQ            disable BAQ (per-Base Alignment Quality)\n\
\x20 -C, --adjust-MQ INT     adjust mapping quality; recommended:50, disable:0 [0]\n\
\x20 -d, --max-depth INT     max per-file depth; avoids excessive memory usage [{max_depth}]\n\
\x20 -E, --redo-BAQ          recalculate BAQ on the fly, ignore existing BQs\n\
\x20 -f, --fasta-ref FILE    faidx indexed reference sequence file\n\
\x20 -G, --exclude-RG FILE   exclude read groups listed in FILE\n\
\x20 -l, --positions FILE    skip unlisted positions (chr pos) or regions (BED)\n\
\x20 -q, --min-MQ INT        skip alignments with mapQ smaller than INT [{min_mq}]\n\
\x20 -Q, --min-BQ INT        skip bases with baseQ/BAQ smaller than INT [{min_baseq}]\n\
\x20 -r, --region REG        region in which pileup is generated\n\
\x20 -R, --ignore-RG         ignore RG tags (one BAM = one sample)\n\
\x20 --rf, --incl-flags STR|INT\n\
\x20                         required flags: only include reads with any of\n\
\x20                         the mask bits set [{}]\n\
\x20 --ff, --excl-flags STR|INT\n\
\x20                         filter flags: skip reads with any of the mask bits set\n\
\x20                                           [{}]\n\
\x20 -x, --ignore-overlaps-removal, --disable-overlap-removal\n\
\x20                         disable read-pair overlap detection and removal\n\
\x20 -X, --customized-index  use customized index files\n\
\n\
Output options:\n\
\x20 -o, --output FILE        write output to FILE [standard output]\n\
\x20 -O, --output-BP          output base positions on reads, current orientation\n\
\x20     --output-BP-5        output base positions on reads, 5' to 3' orientation\n\
\x20 -M, --output-mods        output base modifications\n\
\x20 -s, --output-MQ          output mapping quality\n\
\x20     --output-QNAME       output read names\n\
\x20     --output-extra STR   output extra read fields and read tag values\n\
\x20     --output-sep CHAR    set the separator character for tag lists [,]\n\
\x20     --output-empty CHAR  set the no value character for tag lists [*]\n\
\x20     --no-output-ins      skip insertion sequence after +NUM\n\
\x20                          Use twice for complete insertion removal\n\
\x20     --no-output-ins-mods don't display base modifications within insertions\n\
\x20     --no-output-del      skip deletion sequence after -NUM\n\
\x20                          Use twice for complete deletion removal\n\
\x20     --no-output-ends     remove ^MQUAL and $ markup in sequence column\n\
\x20     --reverse-del        use '#' character for deletions on the reverse strand\n\
\x20 -a                       output all positions (including zero depth)\n\
\x20 -a -a (or -aa)           output absolutely all positions, including unused ref. sequences\n\
\n\
Generic options:\n\
\x20     --input-fmt-option OPT[=VAL]\n\
\x20              Specify a single input file format option in the form\n\
\x20              of OPTION or OPTION=VALUE\n\
\x20     --reference FILE\n\
\x20              Reference sequence FASTA FILE [null]\n\
\x20     --verbosity INT\n\
\x20              Set level of verbosity\n\
\n\
See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS\n\
for more details.\n\
\n\
Note that using \"samtools mpileup\" to generate BCF or VCF files has been\n\
removed.  To output these formats, please use \"bcftools mpileup\" instead.\n",
        flag2str(rreq),
        flag2str(rfilt)
    );
}

/// read_file_list (-b)
fn read_file_list(list: &str) -> Option<Vec<String>> {
    let data = match std::fs::read(list) {
        Ok(d) => d,
        Err(e) => {
            eprintln!("{list}: {}", errstr(io_errno(&e)));
            return None;
        }
    };
    let mut files = Vec::new();
    // fgets(buf, 1024): a longer line comes in pieces of 1023 bytes
    let mut pieces: Vec<&[u8]> = Vec::new();
    for line in data.split_inclusive(|&c| c == b'\n') {
        let mut l = line;
        while l.len() > 1023 {
            pieces.push(&l[..1023]);
            l = &l[1023..];
        }
        pieces.push(l);
    }
    for p in pieces {
        let p = match p.iter().position(|&c| c == 0) {
            Some(z) => &p[..z],
            None => p,
        };
        let mut len = p.len();
        while len > 0 && (p[len - 1].is_ascii_whitespace() || p[len - 1] == 0x0b) {
            len -= 1;
        }
        if len == 0 {
            continue;
        }
        let name = &p[..len];
        let scheme = name.iter().position(|c| !(c.is_ascii_alphanumeric() || b"+.-".contains(c)));
        let is_url = scheme.is_some_and(|i| name[i] == b':');
        let s = lossy(name);
        if !(is_url || std::fs::metadata(&s).is_ok()) {
            if name.iter().all(|&c| (0x20..0x7f).contains(&c)) {
                eprintln!("The file list \"{list}\" appears broken, could not locate: {s}");
            } else {
                eprintln!("Does the file \"{list}\" really contain a list of files and do all exist?");
            }
            return None;
        }
        files.push(s);
    }
    if files.is_empty() {
        eprintln!("No files read from {list}");
        return None;
    }
    Some(files)
}

fn not_supported(what: &str) -> i32 {
    eprintln!("samtools mpileup: {what} is not supported by this port");
    1
}

pub fn mpileup_main(args: &[Vec<u8>]) -> i32 {
    let longs = [
        lo("input-fmt", Required, b'?' as i32),
        lo("input-fmt-option", Required, 1001),
        lo("output-fmt", Required, b'?' as i32),
        lo("output-fmt-option", Required, b'?' as i32),
        lo("reference", Required, 1002),
        lo("threads", Required, b'?' as i32),
        lo("write-index", No, 1003),
        lo("verbosity", Required, 1004),
        lo("rf", Required, 1),
        lo("ff", Required, 2),
        lo("incl-flags", Required, 1),
        lo("excl-flags", Required, 2),
        lo("output", Required, 3),
        lo("output-QNAME", No, 5),
        lo("output-qname", No, 5),
        lo("illumina1.3+", No, b'6' as i32),
        lo("count-orphans", No, b'A' as i32),
        lo("bam-list", Required, b'b' as i32),
        lo("no-BAQ", No, b'B' as i32),
        lo("no-baq", No, b'B' as i32),
        lo("adjust-MQ", Required, b'C' as i32),
        lo("adjust-mq", Required, b'C' as i32),
        lo("max-depth", Required, b'd' as i32),
        lo("redo-BAQ", No, b'E' as i32),
        lo("redo-baq", No, b'E' as i32),
        lo("fasta-ref", Required, b'f' as i32),
        lo("exclude-RG", Required, b'G' as i32),
        lo("exclude-rg", Required, b'G' as i32),
        lo("positions", Required, b'l' as i32),
        lo("region", Required, b'r' as i32),
        lo("ignore-RG", No, b'R' as i32),
        lo("ignore-rg", No, b'R' as i32),
        lo("min-MQ", Required, b'q' as i32),
        lo("min-mq", Required, b'q' as i32),
        lo("min-BQ", Required, b'Q' as i32),
        lo("min-bq", Required, b'Q' as i32),
        lo("ignore-overlaps-removal", No, b'x' as i32),
        lo("disable-overlap-removal", No, b'x' as i32),
        lo("output-mods", No, b'M' as i32),
        lo("output-BP", No, b'O' as i32),
        lo("output-bp", No, b'O' as i32),
        lo("output-BP-5", No, 14),
        lo("output-bp-5", No, 14),
        lo("output-MQ", No, b's' as i32),
        lo("output-mq", No, b's' as i32),
        lo("customized-index", No, b'X' as i32),
        lo("reverse-del", No, 6),
        lo("output-extra", Required, 7),
        lo("output-sep", Required, 8),
        lo("output-empty", Required, 9),
        lo("no-output-ins", No, 10),
        lo("no-output-ins-mods", No, 11),
        lo("no-output-del", No, 12),
        lo("no-output-ends", No, 13),
    ];
    let mut conf = Conf {
        min_mq: 0,
        flag: MPLP_NO_ORPHAN | MPLP_REALN | MPLP_SMART_OVERLAPS,
        min_baseq: 13,
        capq_thres: 0,
        max_depth: MPLP_MAX_DEPTH,
        all: 0,
        rev_del: false,
        rflag_require: 0,
        rflag_filter: (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP) as i64,
        reg: None,
        fai: None,
        fai_fname: None,
        output_fname: None,
        bed: None,
        rghash: None,
        auxlist: None,
        sep: b',',
        empty: b'*',
        no_ins: 0,
        no_del: 0,
        no_ends: false,
        in_reference: None,
        in_filter: None,
    };
    let usage = |c: &Conf| {
        print_usage(c.max_depth, c.min_mq, c.min_baseq, c.rflag_require, c.rflag_filter);
        1
    };
    let parsed = match getopt_long(args, "Af:r:l:q:Q:RC:Bd:b:o:EG:6OsxXaM", &longs) {
        Ok(p) => p,
        // getopt_long has printed its message
        Err(_) => return usage(&conf),
    };
    let mut file_list: Option<String> = None;
    let mut use_orphan = false;
    let mut has_index_file = false;
    let mut ga_reference: Option<String> = None;
    for (c, arg) in parsed.opts {
        let a = arg.unwrap_or_default();
        let s = lossy(&a);
        match c {
            1 | 2 => {
                let f = crate::view::str2flag(&a);
                if f < 0 {
                    eprintln!("Could not parse --{} {s}", if c == 1 { "rf" } else { "ff" });
                    return 1;
                }
                if c == 1 {
                    conf.rflag_require = f;
                } else {
                    conf.rflag_filter = f;
                }
            }
            3 => conf.output_fname = Some(s),
            5 => conf.flag |= MPLP_PRINT_QNAME,
            6 => conf.rev_del = true,
            7 => {
                let cols: [(&[u8], bool); 13] = [
                    (b"QNAME", true),
                    (b"FLAG", true),
                    (b"RNAME", true),
                    (b"POS", true),
                    (b"MAPQ", true),
                    (b"CIGAR", false),
                    (b"RNEXT", true),
                    (b"PNEXT", true),
                    (b"TLEN", false),
                    (b"SEQ", false),
                    (b"QUAL", false),
                    (b"RLEN", true),
                    (b"ENDPOS", true),
                ];
                let mut list = Vec::new();
                for tag in a.split(|&c| c == b',').filter(|t| !t.is_empty()) {
                    let tag = match tag.iter().position(|&c| c == 0) {
                        Some(z) => &tag[..z],
                        None => tag,
                    };
                    if let Some(i) = cols.iter().position(|(n, ok)| *ok && *n == tag) {
                        conf.flag |= MPLP_PRINT_QNAME << i;
                    } else if tag.len() != 2 {
                        eprintln!("[build_auxlist] tag '{}' has more than two characters or not supported", lossy(tag));
                    } else {
                        list.push(tag.to_vec());
                    }
                }
                conf.auxlist = Some(list);
            }
            8 => conf.sep = a.first().copied().unwrap_or(0),
            9 => conf.empty = a.first().copied().unwrap_or(0),
            10 => conf.no_ins += 1,
            11 => {}
            12 => conf.no_del += 1,
            13 => conf.no_ends = true,
            14 => conf.flag |= MPLP_PRINT_QPOS5,
            c if c == b'f' as i32 => match crate::faidx::fai_load(&s) {
                Some(f) => {
                    conf.fai = Some(f);
                    conf.fai_fname = Some(s);
                }
                None => return 1,
            },
            c if c == b'd' as i32 => conf.max_depth = atoi(&a),
            c if c == b'r' as i32 => conf.reg = Some(a.clone()),
            c if c == b'l' as i32 => match bed_read(&s) {
                Ok(b) => conf.bed = Some(b),
                Err(errno) => {
                    if errno != 0 {
                        eprintln!("samtools mpileup: Could not read file \"{s}\": {}", errstr(errno));
                    } else {
                        eprintln!("samtools mpileup: Could not read file \"{s}\"");
                    }
                    return 1;
                }
            },
            c if c == b'x' as i32 => conf.flag &= !MPLP_SMART_OVERLAPS,
            c if c == b'B' as i32 => conf.flag &= !MPLP_REALN,
            c if c == b'X' as i32 => has_index_file = true,
            c if c == b'E' as i32 => conf.flag |= MPLP_REDO_BAQ,
            c if c == b'6' as i32 => conf.flag |= MPLP_ILLUMINA13,
            c if c == b'R' as i32 => conf.flag |= MPLP_IGNORE_RG,
            c if c == b's' as i32 => conf.flag |= MPLP_PRINT_MAPQ_CHAR,
            c if c == b'O' as i32 => conf.flag |= MPLP_PRINT_QPOS,
            c if c == b'M' as i32 => return not_supported("-M/--output-mods (base modifications)"),
            c if c == b'C' as i32 => conf.capq_thres = atoi(&a),
            c if c == b'q' as i32 => conf.min_mq = atoi(&a),
            c if c == b'Q' as i32 => conf.min_baseq = atoi(&a),
            c if c == b'b' as i32 => file_list = Some(s),
            c if c == b'o' as i32 => conf.output_fname = Some(s),
            c if c == b'A' as i32 => use_orphan = true,
            c if c == b'G' as i32 => {
                let data = match std::fs::read(&s) {
                    Ok(d) => d,
                    Err(_) => {
                        eprintln!("[bam_mpileup] Fail to open file {s}.");
                        return 1;
                    }
                };
                let set = conf.rghash.get_or_insert_with(HashSet::new);
                // fscanf("%1023s"): words, a longer one in pieces
                for w in data.split(|c| c.is_ascii_whitespace() || *c == 0x0b).filter(|w| !w.is_empty()) {
                    for piece in w.chunks(1023) {
                        set.insert(piece.to_vec());
                    }
                }
            }
            c if c == b'a' as i32 => conf.all += 1,
            1001 => match crate::alnout::input_fmt_option("mpileup", &a, &mut conf.in_reference, &mut conf.in_filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => return usage(&conf),
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            },
            1002 => {
                ga_reference = Some(s.clone());
                conf.in_reference = Some(s);
            }
            1003 => {}
            1004 => {
                if !crate::hts::parse_verbosity(&a) {
                    return usage(&conf);
                }
            }
            _ => return usage(&conf),
        }
    }
    if conf.fai.is_none()
        && let Some(r) = &ga_reference
    {
        match crate::faidx::fai_load(r) {
            Some(f) => {
                conf.fai = Some(f);
                conf.fai_fname = Some(r.clone());
            }
            None => return 1,
        }
    }
    if conf.flag & MPLP_REALN == 0 && conf.flag & MPLP_REDO_BAQ != 0 {
        eprintln!("Error: The -B option cannot be combined with -E");
        return 1;
    }
    if use_orphan {
        conf.flag &= !MPLP_NO_ORPHAN;
    }
    if args.len() == 1 {
        return usage(&conf);
    }
    let operands: Vec<String> = parsed.operands.iter().map(|o| lossy(o)).collect();
    if let Some(list) = &file_list {
        if has_index_file {
            eprintln!("Error: The -b option cannot be combined with -X");
            return 1;
        }
        let Some(files) = read_file_list(list) else { return 1 };
        mpileup(&conf, &files, None)
    } else if has_index_file {
        if operands.len() % 2 != 0 {
            eprintln!("Odd number of filenames detected! Each BAM file should have an index file");
            return 1;
        }
        let n = operands.len() / 2;
        mpileup(&conf, &operands[..n], Some(&operands[n..]))
    } else {
        mpileup(&conf, &operands, None)
    }
}
