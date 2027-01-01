//! The CRAM encoder (htslib cram_encode.c, cram_codecs.c's encoders, cram_stats.c and the compression trials of
//! cram_io.c's cram_compress_block3): BAM records into containers, slices and their blocks, byte for byte as
//! htslib 1.25 writes them single-threaded.

use std::collections::HashMap;

/// FxHash's multiply-rotate: the encoder's maps (value counts, mate names, tag lines) are never iterated in an order
/// that matters, so the hash decides only the speed, and SipHash was a few per cent of the encoding.
#[derive(Default, Clone, Copy)]
pub struct FxHasher(u64);

impl FxHasher {
    #[inline]
    fn add(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(5) ^ v).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}

impl std::hash::Hasher for FxHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let mut c = bytes.chunks_exact(8);
        for w in &mut c {
            self.add(u64::from_le_bytes(w.try_into().unwrap()));
        }
        let r = c.remainder();
        if !r.is_empty() {
            let mut b = [0u8; 8];
            b[..r.len()].copy_from_slice(r);
            self.add(u64::from_le_bytes(b));
        }
    }
    #[inline]
    fn write_u8(&mut self, v: u8) {
        self.add(v as u64);
    }
    #[inline]
    fn write_u32(&mut self, v: u32) {
        self.add(v as u64);
    }
    #[inline]
    fn write_u64(&mut self, v: u64) {
        self.add(v);
    }
    #[inline]
    fn write_i32(&mut self, v: i32) {
        self.add(v as u32 as u64);
    }
    #[inline]
    fn write_usize(&mut self, v: usize) {
        self.add(v as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

pub type FxMap<K, V> = HashMap<K, V, std::hash::BuildHasherDefault<FxHasher>>;

use super::{rans_enc, tok3_enc};
use crate::bam::Record;
use crate::khash::KHash;

// enum cram_DS_ID
pub const DS_REF: usize = 10;
pub const DS_RN: usize = 11;
pub const DS_QS: usize = 12;
pub const DS_IN: usize = 13;
pub const DS_SC: usize = 14;
pub const DS_BF: usize = 15;
pub const DS_CF: usize = 16;
pub const DS_AP: usize = 17;
pub const DS_RG: usize = 18;
pub const DS_MQ: usize = 19;
pub const DS_NS: usize = 20;
pub const DS_MF: usize = 21;
pub const DS_TS: usize = 22;
pub const DS_NP: usize = 23;
pub const DS_NF: usize = 24;
pub const DS_RL: usize = 25;
pub const DS_FN: usize = 26;
pub const DS_FC: usize = 27;
pub const DS_FP: usize = 28;
pub const DS_DL: usize = 29;
pub const DS_BA: usize = 30;
pub const DS_BS: usize = 31;
pub const DS_TL: usize = 32;
pub const DS_RI: usize = 33;
pub const DS_RS: usize = 34;
pub const DS_PD: usize = 35;
pub const DS_HC: usize = 36;
pub const DS_BB: usize = 37;
pub const DS_TN: usize = 39;
pub const DS_BB_LEN: usize = 42;
pub const DS_END: usize = 47;

// enum cram_block_method_int
pub const RAW: i32 = 0;
pub const GZIP: i32 = 1;
pub const BZIP2: i32 = 2;
pub const LZMA: i32 = 3;
pub const RANS0: i32 = 4;
pub const RANS_PR0: i32 = 5;
pub const FQZ: i32 = 7;
pub const TOK3: i32 = 8;
pub const GZIP_RLE: i32 = 11;
pub const GZIP_1: i32 = 12;
pub const FQZ_B: i32 = 13;
pub const FQZ_D: i32 = 15;
pub const RANS1: i32 = 16;
pub const RANS_PR1: i32 = 17;
pub const RANS_PR64: i32 = 18;
pub const RANS_PR9: i32 = 19;
pub const RANS_PR128: i32 = 20;
pub const RANS_PR129: i32 = 21;
pub const RANS_PR192: i32 = 22;
pub const RANS_PR193: i32 = 23;
pub const TOKA: i32 = 24;

const METHMAP: [i32; 32] = [
    0, 1, 2, 3, 4, 5, 6, 7, 8, 0, 0, 1, 1, 7, 7, 7, 4, 5, 5, 5, 5, 5, 5, 5, 8, 6, 6, 6, 6, 6, 6, 6,
];
const METH_COST: [f64; 32] = [
    1.0, 1.04, 1.07, 1.08, 1.00, 1.00, 1.04, 1.05, 1.05, 1.00, 1.00, 1.01, 1.01, 1.05, 1.05, 1.05, 1.01, 1.01, 1.00,
    1.03, 1.00, 1.01, 1.00, 1.01, 1.07, 1.04, 1.04, 1.04, 1.03, 1.04, 1.04, 1.04,
];
const TRIAL_SPAN: i32 = 70;
const NTRIALS: i32 = 3;
const Z_FILTERED: i32 = 1;
const Z_RLE: i32 = 3;
const RANS_ORDER_SIMD_AUTO: u32 = 1 << 17;

// enum cram_content_type
pub const FILE_HEADER: u8 = 0;
pub const COMPRESSION_HEADER: u8 = 1;
pub const MAPPED_SLICE: u8 = 2;
pub const EXTERNAL: u8 = 4;
pub const CORE: u8 = 5;

// cram_record.cram_flags
const CF_PRESERVE_QUAL: u32 = 1;
const CF_DETACHED: u32 = 2;
const CF_MATE_DOWNSTREAM: u32 = 4;
const CF_NO_SEQ: u32 = 8;
const CF_MASK: u32 = 31;
const CF_STATS_ADDED: u32 = 1 << 30;
const CRAM_M_REVERSE: i32 = 1;
const CRAM_M_UNMAP: i32 = 2;

const BAM_FPAIRED: u16 = 1;
const BAM_FUNMAP: u16 = 4;
const BAM_FMUNMAP: u16 = 8;
const BAM_FREVERSE: u16 = 16;
const BAM_FMREVERSE: u16 = 32;
const BAM_FREAD1: u16 = 64;
const BAM_FREAD2: u16 = 128;
const BAM_FSECONDARY: u16 = 256;
const BAM_FSUPPLEMENTARY: u16 = 2048;

const MAX_STAT_VAL: i64 = 1024;
const SUBST_MATRIX: &[u8; 20] = b"CGTNGTANCATNGCANACGT";

/// itf8_put
pub fn itf8_put(o: &mut Vec<u8>, v: i32) -> usize {
    let val = v as u32;
    if val & !0x7f == 0 {
        o.push(val as u8);
        1
    } else if val & !0x3fff == 0 {
        o.extend_from_slice(&[((val >> 8) | 0x80) as u8, val as u8]);
        2
    } else if val & !0x1f_ffff == 0 {
        o.extend_from_slice(&[((val >> 16) | 0xc0) as u8, (val >> 8) as u8, val as u8]);
        3
    } else if val & !0x0fff_ffff == 0 {
        o.extend_from_slice(&[((val >> 24) | 0xe0) as u8, (val >> 16) as u8, (val >> 8) as u8, val as u8]);
        4
    } else {
        o.extend_from_slice(&[0xf0 | (val >> 28) as u8, (val >> 20) as u8, (val >> 12) as u8, (val >> 4) as u8, (val & 0x0f) as u8]);
        5
    }
}

/// ltf8_put
pub fn ltf8_put(o: &mut Vec<u8>, v: i64) {
    let val = v as u64;
    let n = if val & !((1u64 << 7) - 1) == 0 {
        o.push(val as u8);
        return;
    } else if val & !((1u64 << 14) - 1) == 0 {
        o.push(((val >> 8) | 0x80) as u8);
        1
    } else if val & !((1u64 << 21) - 1) == 0 {
        o.push(((val >> 16) | 0xc0) as u8);
        2
    } else if val & !((1u64 << 28) - 1) == 0 {
        o.push(((val >> 24) | 0xe0) as u8);
        3
    } else if val & !((1u64 << 35) - 1) == 0 {
        o.push(((val >> 32) | 0xf0) as u8);
        4
    } else if val & !((1u64 << 42) - 1) == 0 {
        o.push(((val >> 40) | 0xf8) as u8);
        5
    } else if val & !((1u64 << 49) - 1) == 0 {
        o.push(((val >> 48) | 0xfc) as u8);
        6
    } else if val & !((1u64 << 56) - 1) == 0 {
        o.push(0xfe);
        7
    } else {
        o.push(0xff);
        8
    };
    for i in (0..n).rev() {
        o.push((val >> (8 * i)) as u8);
    }
}

/// itf8_size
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

// ---------------------------------------------------------------------------------------------------------------
// Blocks and their compression (cram_compress_block3 with cram_metrics)

/// A cram_block being built or written.
#[derive(Clone, Debug)]
pub struct Blk {
    /// The internal method while compressing; the external one (methmap) once done.
    pub method: i32,
    pub ctype: u8,
    pub id: i32,
    pub data: Vec<u8>,
    pub uncomp: i32,
    pub comp: i32,
}

impl Blk {
    pub fn new(ctype: u8, id: i32) -> Blk {
        Blk { method: RAW, ctype, id, data: Vec::new(), uncomp: 0, comp: 0 }
    }

    /// BLOCK_UPLEN
    pub fn uplen(&mut self) {
        self.uncomp = self.data.len() as i32;
        self.comp = self.uncomp;
    }

    /// The bytes cram_write_block writes for this block (v3: with its CRC32).
    pub fn write_to(&self, o: &mut Vec<u8>) {
        let start = o.len();
        o.push(self.method as u8);
        o.push(self.ctype);
        itf8_put(o, self.id);
        itf8_put(o, self.comp);
        itf8_put(o, self.uncomp);
        o.extend_from_slice(&self.data);
        let crc = libdeflater::crc32(&o[start..]);
        o.extend_from_slice(&crc.to_le_bytes());
    }

    /// The size the block takes in the file (the landmark arithmetic of cram_encode_container).
    pub fn file_size(&self) -> usize {
        2 + 4 + itf8_size(self.id as i64) + itf8_size(self.comp as i64) + itf8_size(self.uncomp as i64) + self.data.len()
    }
}

/// struct cram_metrics
#[derive(Clone)]
pub struct Metrics {
    trial: i32,
    next_trial: i32,
    consistency: i32,
    sz: [i32; 32],
    input_avg_sz: i32,
    input_avg_delta: i32,
    method: i32,
    revised_method: i32,
    strat: i32,
    cnt: [i32; 32],
    extra: [f64; 32],
}

impl Metrics {
    /// cram_new_metrics
    pub fn new() -> Metrics {
        Metrics {
            trial: NTRIALS - 1,
            next_trial: TRIAL_SPAN / 2,
            consistency: 0,
            sz: [0; 32],
            input_avg_sz: 0,
            input_avg_delta: 0,
            method: RAW,
            revised_method: 0,
            strat: 0,
            cnt: [0; 32],
            extra: [0.0; 32],
        }
    }

    /// reset_metrics (single-threaded)
    pub fn reset(&mut self) {
        self.trial = NTRIALS;
        self.next_trial = TRIAL_SPAN;
        self.revised_method = 0;
        self.sz = [0; 32];
    }

    /// cram_compress_block3's choice for a block of `us` bytes: the methods to try out of `method`, or None when the
    /// metrics' own method is to be used. It goes by the sizes of the blocks so far, and by how they compressed only
    /// once a trial has ended.
    fn begin(&mut self, us: i32, mut method: i32) -> Option<i32> {
        if self.input_avg_sz != 0
            && (us / 4 - 750 > self.input_avg_sz || us < self.input_avg_sz / 4 - 750)
            && (us - self.input_avg_sz).abs() / 10 > self.input_avg_delta
        {
            self.next_trial = 0;
        }
        let trial = self.trial > 0 || {
            self.next_trial -= 1;
            self.next_trial <= 0
        };
        self.input_avg_delta = (0.9 * (self.input_avg_delta + (us - self.input_avg_sz).abs()) as f64) as i32;
        self.input_avg_sz = (self.input_avg_sz as f64 + us as f64 * 0.2) as i32;
        self.input_avg_sz = (self.input_avg_sz as f64 * 0.8) as i32;
        if !trial {
            return None;
        }
        if self.revised_method != 0 {
            method = self.revised_method;
        } else {
            self.revised_method = method;
        }
        if self.next_trial <= 0 {
            self.next_trial = TRIAL_SPAN;
            self.trial = NTRIALS;
            for v in self.sz.iter_mut() {
                *v /= 2;
            }
        }
        // HAVE_LIBDEFLATE: no Z_RLE, level 1 instead unless GZIP_1 is tried too
        if method & (1 << GZIP_RLE) != 0 && method & (1 << GZIP_1) != 0 {
            method &= !(1 << GZIP_RLE);
        }
        Some(method)
    }
}

impl Default for Metrics {
    fn default() -> Self {
        Self::new()
    }
}

/// libdeflate_deflate: gzip at htslib's level mapping.
fn gzip(data: &[u8], level: i32, strat: i32) -> Option<Vec<u8>> {
    let mut level = if level > 0 { level } else { 6 };
    level = (level as f64 * 1.23) as i32;
    level += (level >= 8) as i32;
    if level > 12 {
        level = 12;
    }
    if strat == Z_RLE {
        level = 1;
    }
    let mut z = libdeflater::Compressor::new(libdeflater::CompressionLvl::new(level).ok()?);
    let cap = (data.len() as f64 * 1.05 + 100.0) as usize;
    let mut out = vec![0u8; cap];
    let n = z.gzip_compress(data, &mut out).ok()?;
    if n == 0 {
        return None;
    }
    out.truncate(n);
    Some(out)
}

/// cram_compress_by_method (the methods this port writes: gzip, rANS 4x8, rANS Nx16 and the name tokeniser).
fn compress_by_method(data: &[u8], method: i32, level: i32, strat: i32) -> Option<Vec<u8>> {
    match method {
        GZIP | GZIP_RLE | GZIP_1 => gzip(data, level, strat),
        RANS0 | RANS1 => Some(rans_enc::rans4x8_encode(data, if method == RANS0 { 0 } else { 1 })),
        RANS_PR0..=RANS_PR0 | RANS_PR1..=RANS_PR193 => {
            const M: [u32; 7] = [1, 64, 9, 128, 129, 192, 193];
            let m = if method == RANS_PR0 { 0 } else { M[(method - RANS_PR1) as usize] };
            Some(rans_enc::nx16_encode(data, m | RANS_ORDER_SIMD_AUTO))
        }
        TOK3 | TOKA => {
            let lev = if method == TOK3 && level > 3 { 3 } else { level };
            tok3_enc::tok3_encode(data, lev, strat != 0)
        }
        _ => None,
    }
}

fn strat_of(m: i32, major: i32) -> i32 {
    match m {
        GZIP => Z_FILTERED,
        GZIP_1 => 0,
        GZIP_RLE => Z_RLE,
        FQZ => major,
        FQZ_B => major + 256,
        14 => major + 2 * 256,
        FQZ_D => major + 3 * 256,
        TOKA => 1,
        _ => 0,
    }
}

fn method2str(m: i32) -> &'static str {
    match m {
        RAW => "RAW",
        GZIP => "GZIP",
        BZIP2 => "BZIP2",
        LZMA => "LZMA",
        RANS0 => "RANS0",
        RANS1 => "RANS1",
        GZIP_RLE => "GZIP_RLE",
        GZIP_1 => "GZIP_1",
        RANS_PR0 => "RANS_PR0",
        RANS_PR1 => "RANS_PR1",
        RANS_PR64 => "RANS_PR64",
        RANS_PR9 => "RANS_PR9",
        RANS_PR128 => "RANS_PR128",
        RANS_PR129 => "RANS_PR129",
        RANS_PR192 => "RANS_PR192",
        RANS_PR193 => "RANS_PR193",
        TOK3 => "TOK3_R",
        TOKA => "TOK3_A",
        _ => "?",
    }
}

/// The parts of cram_fd the block compression reads.
#[derive(Clone, Copy)]
pub struct CompOpts {
    pub level: i32,
    pub major: i32,
    pub use_bz2: bool,
    pub use_lzma: bool,
    /// Worker threads (-@): a trial's methods are tried in parallel on a large block.
    pub threads: usize,
}

/// A block this small is tried method by method on one thread.
const PAR_TRIAL_MIN: usize = 64 << 10;

/// What the methods of a trial made of a block: every size, and the smallest itself.
pub struct Tried {
    /// By method; u32::MAX for one not tried, or that failed.
    sz: [usize; 32],
    /// The smallest, of equal ones the first method's.
    best: Option<(i32, Vec<u8>)>,
}

impl Tried {
    pub fn new() -> Tried {
        Tried { sz: [u32::MAX as usize; 32], best: None }
    }

    /// One method's outcome (None: it failed), in any order.
    pub fn add(&mut self, k: i32, c: Option<Vec<u8>>) {
        let Some(c) = c else { return };
        self.sz[k as usize] = c.len();
        if self.best.as_ref().is_none_or(|(bk, b)| (c.len(), k) < (b.len(), *bk)) {
            self.best = Some((k, c));
        }
    }
}

/// The method, level and strategy of each compression of a trial of the methods in `method`.
pub fn trial_jobs(major: i32, method: i32, level: i32) -> impl Iterator<Item = (i32, i32, i32)> {
    (0..32)
        .filter(move |&k| method as u32 & (1u32 << k) != 0)
        .map(move |k| (k, if k == GZIP_1 { 1 } else { level }, strat_of(k, major)))
}

/// The trial's compression by every method in `method`, in parallel on a large block.
fn try_methods(o: &CompOpts, data: &[u8], method: i32, level: i32) -> Tried {
    let ks: Vec<(i32, i32, i32)> = trial_jobs(o.major, method, level).collect();
    let mut out = Tried::new();
    if o.threads > 1 && data.len() >= PAR_TRIAL_MIN && ks.len() > 1 {
        let res = par_run(o.threads, ks.iter().map(|&(k, l, s)| move || compress_by_method(data, k, l, s)).collect());
        for (&(k, ..), r) in ks.iter().zip(res) {
            out.add(k, r);
        }
    } else {
        for (k, l, s) in ks {
            out.add(k, compress_by_method(data, k, l, s));
        }
    }
    out
}

/// Runs `jobs` on up to `threads` scoped threads (the first job first); the results in job order.
pub fn par_run<T: Send, F: FnOnce() -> T + Send>(threads: usize, jobs: Vec<F>) -> Vec<T> {
    let n = jobs.len();
    if threads <= 1 || n <= 1 {
        return jobs.into_iter().map(|f| f()).collect();
    }
    let jobs: Vec<crate::conc::sync::Mutex<Option<F>>> = jobs.into_iter().map(|f| crate::conc::sync::Mutex::new(Some(f))).collect();
    let res: Vec<crate::conc::sync::Mutex<Option<T>>> = (0..n).map(|_| crate::conc::sync::Mutex::new(None)).collect();
    let next = crate::conc::sync::atomic::AtomicUsize::new(0);
    let work = || {
        loop {
            let i = next.fetch_add(1, crate::conc::sync::atomic::Ordering::Relaxed);
            if i >= n {
                break;
            }
            let f = jobs[i].lock().unwrap().take().unwrap();
            let r = f();
            *res[i].lock().unwrap() = Some(r);
        }
    };
    crate::conc::thread::scope(|sc| {
        for _ in 1..threads.min(n) {
            sc.spawn(work);
        }
        work();
    });
    res.into_iter().map(|m| m.into_inner().unwrap().unwrap()).collect()
}

/// cram_compress_block3 (and cram_compress_block2): `metrics` None compresses with gzip only.
pub fn compress_block(o: &CompOpts, b: &mut Blk, metrics: Option<&mut Metrics>, method: i32, level: i32) -> Result<(), ()> {
    compress_block3(o, b, metrics, method, level, false, None)
}

/// Blocks at least this large whose method the metrics have settled (no trial) are compressed later, on the
/// threads, when the containers are compressed ahead (see Spec).
pub const SPEC_MIN: i32 = if cfg!(test) { 256 } else { 4096 };

/// Compressing a container ahead of the ones before it are written: a block whose method is settled is left for
/// later (`deferred`: method, level, strategy), and the metrics go on as if it came out smaller than it is, which
/// is checked when it has been compressed. `orig`: the data of a block compressed here, kept to start over. `trial`:
/// the block's trial, when it was guessed that there would be one and of which methods (guess_trials).
#[derive(Default)]
pub struct Spec {
    pub deferred: Option<(i32, i32, i32)>,
    pub orig: Option<Vec<u8>>,
    pub trial: Option<Trial>,
}

/// A block's trial compressed on the threads before its turn. The turn uses it only when it comes to the same methods
/// and level; so a wrong guess costs time and never changes what is written.
pub struct Trial {
    pub slice: usize,
    pub blk: usize,
    pub method: i32,
    pub level: i32,
    pub tried: Tried,
}

/// The data of a block compressed here replaces its own, kept in `spec` when there is one.
fn set_data(b: &mut Blk, c: Vec<u8>, spec: &mut Option<&mut Spec>) {
    let old = std::mem::replace(&mut b.data, c);
    if let Some(sp) = spec.as_deref_mut()
        && sp.orig.is_none()
    {
        sp.orig = Some(old);
    }
}

/// A settled method's compression of a deferred block (the Fixed branch of cram_compress_block3).
pub fn compress_deferred(data: &[u8], meth: i32, level: i32, strat: i32) -> Option<Vec<u8>> {
    compress_by_method(data, meth, level, strat)
}

/// The external method number of an internal one (methmap).
pub fn methmap(m: i32) -> i32 {
    METHMAP[m as usize]
}

fn compress_block3(
    o: &CompOpts,
    b: &mut Blk,
    metrics: Option<&mut Metrics>,
    mut method: i32,
    mut level: i32,
    recurse: bool,
    mut spec: Option<&mut Spec>,
) -> Result<(), ()> {
    let orig_method = method;
    if b.method != RAW {
        return Ok(());
    }
    if method == -1 {
        method = 1 << GZIP;
        if o.use_bz2 {
            method |= 1 << BZIP2;
        }
        if o.use_lzma {
            method |= 1 << LZMA;
        }
    }
    if level == -1 {
        level = o.level;
    }
    if method == RAW || level == 0 || b.uncomp == 0 {
        b.method = RAW;
        b.comp = b.uncomp;
        return Ok(());
    }
    let us = b.uncomp;
    match metrics {
        Some(m) => {
            if let Some(tried_methods) = m.begin(us, method) {
                method = tried_methods;
                let ahead = spec.as_deref_mut().and_then(|sp| sp.trial.take()).filter(|t| t.method == method && t.level == level);
                let tried = match ahead {
                    Some(t) => t.tried,
                    None => try_methods(o, &b.data[..us as usize], method, level),
                };
                let sz = tried.sz;
                if let Some((k, c)) = tried.best
                    && c.len() < us as usize
                {
                    b.method = k;
                    b.comp = c.len() as i32;
                    set_data(b, c, &mut spec);
                }
                for k in 0..32 {
                    m.sz[k] = (m.sz[k] as i64 as u64).wrapping_add(sz[k] as u64 + 2000) as u32 as i32;
                }
                m.trial -= 1;
                if m.trial == 0 {
                    let mut best_method = RAW;
                    let mut best_sz = i32::MAX;
                    let f = |c: f64| -> f64 {
                        if o.level <= 1 {
                            1.0 + (c - 1.0) * 4.0
                        } else if o.level <= 3 {
                            1.0 + (c - 1.0)
                        } else if o.level <= 6 {
                            1.0 + (c - 1.0) / 2.0
                        } else if o.level <= 7 {
                            1.0 + (c - 1.0) / 3.0
                        } else {
                            1.0
                        }
                    };
                    if o.level <= 7 {
                        for k in 0..32 {
                            m.sz[k] = (m.sz[k] as f64 * f(METH_COST[k])) as i32;
                        }
                    }
                    m.sz[9] = i32::MAX;
                    m.sz[10] = i32::MAX;
                    for k in 0..32 {
                        if m.sz[k] == 0 || method as u32 & (1u32 << k) == 0 {
                            continue;
                        }
                        if best_sz > m.sz[k] {
                            best_sz = m.sz[k];
                            best_method = k as i32;
                        }
                    }
                    if best_method != m.method {
                        m.consistency = 0;
                    } else {
                        m.next_trial = (m.next_trial as f64 * f64::min(2.0, 1.0 + m.consistency as f64 / 4.0)) as i32;
                        m.consistency += 1;
                    }
                    m.method = best_method;
                    m.strat = strat_of(best_method, o.major);
                    for k in 0..32 {
                        if best_method == k as i32 {
                            m.cnt[k] = 0;
                            m.extra[k] = 0.0;
                        } else if best_sz < m.sz[k] {
                            let r = m.sz[k] as f64 / best_sz as f64 - 1.0;
                            let mul = 1 + (o.level >= 7) as i32;
                            m.cnt[k] += 1;
                            if m.cnt[k] >= 4 * mul && {
                                m.extra[k] += r;
                                m.extra[k] >= 0.20 * mul as f64
                            } {
                                method &= !(1u32 << k) as i32;
                            }
                            // fqzcomp's four variants only (FQZ, FQZ_b-FQZ_d: 7, 13-15), as in htslib's cram_compress_block3; tok3 (8) stays
                            if (k as i32 == FQZ || (FQZ_B..=FQZ_D).contains(&(k as i32))) && m.sz[k] > best_sz {
                                method &= !(1u32 << k) as i32;
                            }
                        }
                    }
                    m.revised_method = method;
                }
            } else {
                let strat = m.strat;
                let meth = m.method;
                if us >= SPEC_MIN
                    && let Some(sp) = spec.as_deref_mut()
                {
                    sp.deferred = Some((meth, if meth == GZIP_1 { 1 } else { level }, strat));
                    return Ok(());
                }
                match compress_by_method(&b.data[..us as usize], meth, if meth == GZIP_1 { 1 } else { level }, strat) {
                    None => {
                        if !recurse {
                            hts_warn!(
                                "[W::cram_compress_block3] Compressed block ID {} method {} failed, redoing trial",
                                b.id,
                                method2str(meth)
                            );
                            m.trial = NTRIALS;
                            m.next_trial = TRIAL_SPAN;
                            m.revised_method = orig_method;
                            return compress_block3(o, b, Some(m), meth, level, true, spec);
                        }
                        return Err(());
                    }
                    Some(c) => {
                        if (c.len() as i64) < us as i64 {
                            b.comp = c.len() as i32;
                            set_data(b, c, &mut spec);
                            b.method = meth;
                        }
                    }
                }
            }
        }
        None => {
            let Some(c) = compress_by_method(&b.data[..us as usize], GZIP, level, Z_FILTERED) else {
                hts_err!("[E::cram_compress_block3] Compression failed!");
                return Err(());
            };
            if (c.len() as i64) < us as i64 {
                b.comp = c.len() as i32;
                set_data(b, c, &mut spec);
                b.method = GZIP;
            }
        }
    }
    b.method = METHMAP[b.method as usize];
    Ok(())
}

// ---------------------------------------------------------------------------------------------------------------
// Statistics (cram_stats.c) and codecs (cram_codecs.c encoders)

/// cram_stats: frequencies of small values, a map for the others.
#[derive(Clone)]
pub struct Stats {
    freqs: Vec<i32>,
    h: FxMap<i32, i32>,
    pub nvals: i32,
    nsamp: i64,
}

impl Stats {
    fn new() -> Stats {
        Stats { freqs: vec![0; MAX_STAT_VAL as usize], h: FxMap::default(), nvals: 0, nsamp: 0 }
    }

    /// cram_stats_add
    #[inline]
    fn add(&mut self, v: i64) {
        self.nsamp += 1;
        if (0..MAX_STAT_VAL).contains(&v) {
            self.freqs[v as usize] += 1;
        } else {
            *self.h.entry(v as i32).or_insert(0) += 1;
        }
    }

    /// cram_stats_del
    fn del(&mut self, v: i64) {
        self.nsamp -= 1;
        if (0..MAX_STAT_VAL).contains(&v) {
            self.freqs[v as usize] -= 1;
        } else if let Some(c) = self.h.get_mut(&(v as i32)) {
            *c -= 1;
            if *c == 0 {
                self.h.remove(&(v as i32));
            }
        } else {
            hts_warn!("[W::cram_stats_del] Failed to remove val {v} from cram_stats");
            self.nsamp += 1;
        }
    }

    /// cram_stats_encoding: the number of distinct values (nvals) and the codec, HUFFMAN for at most one value.
    fn encoding(&mut self) -> Enc {
        self.nvals = self.freqs.iter().filter(|&&f| f != 0).count() as i32 + self.h.len() as i32;
        if self.nvals <= 1 { Enc::Huffman } else { Enc::External }
    }

    /// The single value of a one-value statistic (the HUFFMAN code's symbol).
    fn only_value(&self) -> i32 {
        if let Some(i) = self.freqs.iter().position(|&f| f != 0) {
            return i as i32;
        }
        self.h.keys().next().copied().unwrap_or(0)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Enc {
    Huffman,
    External,
}

/// An encoder codec (cram_codec for writing).
#[derive(Clone, Debug)]
enum Codec {
    /// One symbol, no bits.
    Huffman(i32),
    External(i32),
    Beta { offset: i32, nbits: i32 },
    ByteArrayLen(Box<Codec>, Box<Codec>),
    ByteArrayStop(u8, i32),
}

impl Codec {
    /// cram_encoder_init from a statistic: None when it holds no values.
    fn from_stats(st: &mut Stats, id: usize) -> Option<Codec> {
        let e = st.encoding();
        if st.nvals == 0 {
            return None;
        }
        Some(match e {
            Enc::Huffman => Codec::Huffman(st.only_value()),
            Enc::External => Codec::External(id as i32),
        })
    }

    /// The codec's encoding parameters (cram_*_encode_store).
    fn store(&self, o: &mut Vec<u8>) {
        match self {
            Codec::Huffman(sym) => {
                let mut t = Vec::new();
                itf8_put(&mut t, 1);
                itf8_put(&mut t, *sym);
                itf8_put(&mut t, 1);
                itf8_put(&mut t, 0);
                itf8_put(o, 3);
                itf8_put(o, t.len() as i32);
                o.extend_from_slice(&t);
            }
            Codec::External(id) => {
                let mut t = Vec::new();
                itf8_put(&mut t, *id);
                itf8_put(o, 1);
                itf8_put(o, t.len() as i32);
                o.extend_from_slice(&t);
            }
            Codec::Beta { offset, nbits } => {
                itf8_put(o, 6);
                itf8_put(o, (itf8_size(*offset as i64) + itf8_size(*nbits as i64)) as i32);
                itf8_put(o, *offset);
                itf8_put(o, *nbits);
            }
            Codec::ByteArrayLen(l, v) => {
                let mut bl = Vec::new();
                l.store(&mut bl);
                let mut bv = Vec::new();
                v.store(&mut bv);
                itf8_put(o, 4);
                itf8_put(o, (bl.len() + bv.len()) as i32);
                o.extend_from_slice(&bl);
                o.extend_from_slice(&bv);
            }
            Codec::ByteArrayStop(stop, id) => {
                itf8_put(o, 5);
                itf8_put(o, 1 + itf8_size(*id as i64) as i32);
                o.push(*stop);
                itf8_put(o, *id);
            }
        }
    }
}

/// The bits of the CORE block (store_bits_MSB).
struct Bits {
    data: Vec<u8>,
    bit: i32,
}

impl Bits {
    fn new() -> Bits {
        Bits { data: Vec::new(), bit: 7 }
    }

    fn put(&mut self, val: u64, mut nbits: i32) {
        if self.data.is_empty() {
            self.data.push(0);
        }
        let mut byte = self.data.len() - 1;
        if nbits <= self.bit + 1 {
            self.data[byte] |= (val << (self.bit + 1 - nbits)) as u8;
            self.bit -= nbits;
            if self.bit == -1 {
                self.bit = 7;
                self.data.push(0);
            }
            return;
        }
        nbits -= self.bit + 1;
        self.data[byte] |= (val >> nbits) as u8;
        self.bit = 7;
        self.data.push(0);
        byte += 1;
        let mut mask = 1u64 << (nbits - 1);
        while nbits > 0 {
            if val & mask != 0 {
                self.data[byte] |= 1 << self.bit;
            }
            self.bit -= 1;
            if self.bit == -1 {
                self.bit = 7;
                self.data.push(0);
                byte += 1;
            }
            mask >>= 1;
            nbits -= 1;
        }
    }

    /// The CORE block's size: byte + (bit < 7).
    fn len(&self) -> usize {
        if self.data.is_empty() { 0 } else { self.data.len() - 1 + (self.bit < 7) as usize }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Records, features and slices

#[derive(Clone, Copy, Default)]
struct Feature {
    code: u8,
    pos: i32,
    base: u8,
    len: i32,
    seq_idx: usize,
}

#[derive(Clone, Default)]
struct CRec {
    flags: u16,
    cram_flags: u32,
    len: i32,
    apos: i64,
    aend: i64,
    ref_id: i32,
    mate_pos: i64,
    tlen: i64,
    mate_flags: i32,
    mate_ref_id: i32,
    mate_line: i32,
    mqual: i32,
    rg: i32,
    tl: i32,
    nfeature: i32,
    feature: usize,
    seq: usize,
}

/// A slice being built (cram_slice).
pub struct Slice {
    // header
    pub ref_seq_id: i32,
    pub ref_seq_start: i64,
    pub ref_seq_span: i64,
    pub num_records: i32,
    record_counter: i64,
    ref_base_id: i32,
    md5: [u8; 16],
    last_apos: i64,
    crecs: Vec<CRec>,
    /// A multi-ref slice's lines of the index, once it is encoded; None when it is unsorted.
    multi_ranges: Option<Vec<(i32, i64, i64)>>,
    features: Vec<Feature>,
    seqs: Vec<u8>,
    qual: Vec<u8>,
    base_blk: Vec<u8>,
    soft_blk: Vec<u8>,
    name_blk: Vec<u8>,
    pair: [PairMap; 2],
    aux_blocks: Vec<(u32, Vec<u8>)>,
    /// The blocks written: CORE first.
    pub blocks: Vec<Blk>,
    /// For each of `blocks`, the tag of a tag block.
    tag_keys: Vec<Option<u32>>,
    pub hdr_block: Option<Blk>,
    /// The reference built from this slice's reads (embed_ref=2) and the position of its first byte.
    built: Option<(std::sync::Arc<Vec<u8>>, i64)>,
    /// c->ref_end for it.
    built_end: i64,
}

/// The m_s2i of a slice's reads by name (s->pair): the names one after another in one buffer, an entry for each, and
/// an open-addressed table of entry numbers, so that a new name takes no allocation of its own.
#[derive(Default)]
struct PairMap {
    /// 1 + the entry's number, 0 where free; a power of two long and at most half full.
    table: Vec<u32>,
    entries: Vec<PairEntry>,
    names: Vec<u8>,
}

struct PairEntry {
    hash: u32,
    end: u32,
    value: u32,
}

impl PairMap {
    fn name(&self, e: usize) -> &[u8] {
        let start = if e == 0 { 0 } else { self.entries[e - 1].end as usize };
        &self.names[start..self.entries[e].end as usize]
    }

    /// The entry of `name` and its value, or a new entry with `value` and None.
    fn get_or_insert(&mut self, name: &[u8], value: u32) -> (usize, Option<u32>) {
        use std::hash::Hasher;
        if self.entries.len() * 2 >= self.table.len() {
            self.grow();
        }
        let mut h = FxHasher::default();
        h.write(name);
        // the product's high bits depend on every byte of the name
        let hash = (h.finish() >> 32) as u32;
        let mask = self.table.len() - 1;
        let mut i = hash as usize & mask;
        while self.table[i] != 0 {
            let e = self.table[i] as usize - 1;
            if self.entries[e].hash == hash && self.name(e) == name {
                return (e, Some(self.entries[e].value));
            }
            i = (i + 1) & mask;
        }
        self.names.extend_from_slice(name);
        self.entries.push(PairEntry { hash, end: self.names.len() as u32, value });
        self.table[i] = self.entries.len() as u32;
        (self.entries.len() - 1, None)
    }

    fn set(&mut self, e: usize, value: u32) {
        self.entries[e].value = value;
    }

    #[cold]
    fn grow(&mut self) {
        let n = (self.table.len() * 2).max(1 << 10);
        self.table.clear();
        self.table.resize(n, 0);
        for (e, x) in self.entries.iter().enumerate() {
            let mut i = x.hash as usize & (n - 1);
            while self.table[i] != 0 {
                i = (i + 1) & (n - 1);
            }
            self.table[i] = e as u32 + 1;
        }
    }
}

impl Slice {
    fn new(ref_seq_id: i32, ref_seq_start: i64, last_apos: i64) -> Slice {
        Slice {
            ref_seq_id,
            ref_seq_start,
            ref_seq_span: 0,
            num_records: 0,
            record_counter: 0,
            ref_base_id: -1,
            md5: [0; 16],
            last_apos,
            crecs: Vec::new(),
            multi_ranges: None,
            features: Vec::new(),
            seqs: Vec::new(),
            qual: Vec::new(),
            base_blk: Vec::new(),
            soft_blk: Vec::new(),
            name_blk: Vec::new(),
            pair: [PairMap::default(), PairMap::default()],
            aux_blocks: Vec::new(),
            blocks: Vec::new(),
            tag_keys: Vec::new(),
            hdr_block: None,
            built: None,
            built_end: 0,
        }
    }

    /// Room for these records, so that the large buffers are not copied as they grow.
    fn reserve(&mut self, recs: &[Record]) {
        let bases = recs.iter().map(|b| b.l_qseq.max(0) as usize).sum();
        self.crecs.reserve_exact(recs.len());
        self.seqs.reserve_exact(bases);
        // a little over: a base stored by itself stores its quality once more
        self.qual.reserve_exact(bases + bases / 16);
        self.name_blk.reserve_exact(recs.iter().map(|b| b.l_qname as usize).sum());
        self.features.reserve_exact(recs.len());
    }

    /// The (ref, start, span) lines cram_index_slice writes for this slice; several for a multi-ref slice
    /// (cram_index_build_multiref), Err after the message when it is unsorted.
    pub fn index_ranges(&self) -> Result<Vec<(i32, i64, i64)>, ()> {
        if self.ref_seq_id != -2 {
            return Ok(vec![(self.ref_seq_id, self.ref_seq_start, self.ref_seq_span)]);
        }
        if self.multi_ranges.is_none() {
            hts_err!("[E::cram_index_build_multiref] CRAM file is not sorted by chromosome / position");
        }
        self.multi_ranges.clone().ok_or(())
    }

    /// cram_index_build_multiref for the slice's records, None when they are not sorted.
    fn build_multi_ranges(&self) -> Option<Vec<(i32, i64, i64)>> {
        let mut v = Vec::new();
        let (mut rf, mut ref_start, mut ref_end) = (-2i32, 0i64, i32::MIN as i64);
        let (mut last_ref, mut last_pos) = (-9i32, -9i32);
        for c in &self.crecs {
            if c.ref_id == last_ref && (c.apos as i32) < last_pos {
                return None;
            }
            last_ref = c.ref_id;
            last_pos = c.apos as i32;
            if c.ref_id == rf {
                if ref_end < c.aend {
                    ref_end = c.aend;
                }
                continue;
            }
            if rf != -2 {
                v.push((rf, ref_start, ref_end - ref_start + 1));
            }
            rf = c.ref_id;
            ref_start = c.apos;
            ref_end = c.aend;
        }
        if rf != -2 {
            v.push((rf, ref_start, ref_end - ref_start + 1));
        }
        Some(v)
    }
}

/// A tag's codec and its block in the current slice (cram_tag_map).
struct TagMap {
    codec: Codec,
    blk: Option<Vec<u8>>,
}

/// What a container needs from the writer while it encodes (cram_fd).
pub struct EncCtx<'a> {
    pub major: i32,
    pub minor: i32,
    pub refs: &'a super::refs::Refs,
    /// hrecs->rg[] names: the RG data series' values.
    pub rg_names: &'a FxMap<Vec<u8>, i32>,
    /// @SQ M5 values (validate_md5).
    pub m5: &'a [Option<Vec<u8>>],
    /// The references whose M5 has been checked (shared by the containers encoding at once).
    pub validated: &'a crate::conc::sync::Mutex<Vec<bool>>,
    /// fd->embed_ref, fd->no_ref and fd->no_ref_counter, which a container's encoding can change (fd->ref_lock).
    pub fdref: &'a crate::conc::sync::Mutex<FdRef>,
    /// The @SQ LN lengths (ref_id[i]->LN_length).
    pub ln: &'a [i64],
    /// Records of encoded containers, for new ones to reuse (fd->bl, the spare bam lists).
    pub spare: &'a crate::conc::sync::Mutex<Vec<Vec<Record>>>,
}

/// The reference mode of the file (cram_fd): what new containers start with, changed when a reference cannot be had
/// or built.
#[derive(Clone, Copy, Debug)]
pub struct FdRef {
    pub embed_ref: i32,
    pub no_ref: i32,
    pub no_ref_counter: i32,
}

/// What the block compression of a container needs from the writer, the containers taken in file order: the
/// metrics, and fd->tags_used (the bucket a tag gets there decides whether it has metrics).
pub struct CompCtx<'a> {
    pub o: CompOpts,
    pub minor: i32,
    pub use_rans: bool,
    pub use_tok: bool,
    pub metrics: &'a mut Vec<Metrics>,
    pub tag_metrics: &'a mut HashMap<u32, Metrics>,
    pub tags_global: &'a mut KHash<u8>,
}

/// A container being filled and encoded (cram_container).
pub struct Container {
    pub curr_ref: i32,
    pub max_rec: i32,
    pub curr_rec: i32,
    pub slice_rec: i32,
    pub max_slice: i32,
    pub curr_slice: i32,
    pub curr_c_rec: i32,
    pub s_num_bases: i64,
    pub s_aux_bytes: i64,
    pub n_mapped: i32,
    pub first_base: i64,
    pub last_base: i64,
    pub multi_seq: bool,
    pub pos_sorted: bool,
    pub embed_ref: i32,
    pub no_ref: i32,
    pub refs_used: Option<Vec<i32>>,
    pub record_counter: i64,
    pub slices: Vec<Slice>,
    /// Whether c->slice is set (a slice is open).
    pub has_slice: bool,
    pub bams: Vec<Record>,

    // container-level encoding state
    pub ref_seq_id: i32,
    pub ref_seq_start: i64,
    pub ref_seq_span: i64,
    pub num_records: i32,
    pub num_bases: i64,
    max_apos: i64,
    ref_id: i32,
    reference: Option<std::sync::Arc<Vec<u8>>>,
    /// c->ref_start: the position (1-based) of the reference's first byte, 1 unless built from the reads.
    ref_start: i64,
    /// prepare's outcome: the container's embed_ref and no_ref for its records, or its failure.
    prep: Option<Result<(i32, bool), ()>>,
    ref_end: i64,
    stats: Vec<Stats>,
    tags_used: KHash<usize>,
    tag_maps: Vec<TagMap>,
    /// The tags this container used first, in that order: they go into fd->tags_used when it is compressed.
    new_tags: Vec<u32>,
    /// The number of references (the RI data series' values) it holds (fd->last_RI_count).
    pub ri_count: i32,
    td_blk: Vec<u8>,
    td_hash: FxMap<Vec<u8>, i32>,
    n_tl: i32,
    codecs: Vec<Option<Codec>>,
    pub comp_hdr_block: Option<Blk>,
    pub landmarks: Vec<i32>,
    pub num_blocks: i32,
    pub length: i32,
}

impl Container {
    /// cram_new_container
    pub fn new(nrec: i32, nslice: i32) -> Container {
        Container {
            curr_ref: -2,
            max_rec: nrec,
            curr_rec: 0,
            slice_rec: 0,
            max_slice: nslice,
            curr_slice: 0,
            curr_c_rec: 0,
            s_num_bases: 0,
            s_aux_bytes: 0,
            n_mapped: 0,
            first_base: 0,
            last_base: 0,
            multi_seq: false,
            pos_sorted: true,
            embed_ref: -1,
            no_ref: 0,
            refs_used: None,
            record_counter: 0,
            slices: Vec::new(),
            has_slice: false,
            bams: Vec::with_capacity((nrec as i64 * nslice as i64).clamp(0, 10_000) as usize),
            ref_seq_id: 0,
            ref_seq_start: 0,
            ref_seq_span: 0,
            num_records: 0,
            num_bases: 0,
            max_apos: 0,
            ref_id: 0,
            reference: None,
            ref_start: 1,
            prep: None,
            ref_end: 0,
            stats: (0..DS_END).map(|_| Stats::new()).collect(),
            tags_used: KHash::new(),
            tag_maps: Vec::new(),
            new_tags: Vec::new(),
            ri_count: 0,
            td_blk: Vec::new(),
            td_hash: FxMap::default(),
            n_tl: 0,
            codecs: vec![None; DS_END],
            comp_hdr_block: None,
            landmarks: Vec::new(),
            num_blocks: 0,
            length: 0,
        }
    }

    /// cram_update_curr_slice
    pub fn update_curr_slice(&mut self, version: i32) {
        let (multi, curr_ref, fb, lb, cr) = (self.multi_seq, self.curr_ref, self.first_base, self.last_base, self.curr_rec);
        let s = self.slices.last_mut().unwrap();
        if multi {
            s.ref_seq_id = -2;
            s.ref_seq_start = 0;
            s.ref_seq_span = 0;
        } else if curr_ref == -1 && version >= 0x301 {
            s.ref_seq_id = -1;
            s.ref_seq_start = 0;
            s.ref_seq_span = 0;
        } else {
            s.ref_seq_id = curr_ref;
            s.ref_seq_start = fb;
            s.ref_seq_span = (lb - fb + 1).max(0);
        }
        s.num_records = cr;
        if self.curr_slice == 0 {
            self.ref_seq_id = s.ref_seq_id;
            self.ref_seq_start = fb;
        }
        self.curr_slice += 1;
    }

    /// The start of cram_next_container after any flush: a new slice for record `b`.
    pub fn new_slice(&mut self, b: &Record) {
        self.first_base = b.pos + 1;
        self.last_base = b.pos + 1;
        let s = if self.multi_seq { Slice::new(-2, 0, 1) } else { Slice::new(b.tid, b.pos + 1, b.pos + 1) };
        self.slices.push(s);
        self.has_slice = true;
        self.curr_rec = 0;
        self.s_num_bases = 0;
        self.n_mapped = 0;
    }
}

/// The two bases of each packed byte (nibble2base's code2base).
static BASE_PAIRS: [[u8; 2]; 256] = {
    let nt = b"=ACMGRSVTWYHKDBN";
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [nt[i >> 4], nt[i & 15]];
        i += 1;
    }
    t
};

/// nibble2base, two bases at a time
fn seq_bases(b: &Record, out: &mut Vec<u8>) {
    let n = b.l_qseq.max(0) as usize;
    let packed = &b.data[b.seq_off()..][..n.div_ceil(2)];
    let start = out.len();
    out.resize(start + n, 0);
    let mut dst = out[start..].chunks_exact_mut(2);
    for (d, &c) in (&mut dst).zip(packed) {
        d.copy_from_slice(&BASE_PAIRS[c as usize]);
    }
    if let [d] = dst.into_remainder() {
        *d = BASE_PAIRS[packed[n / 2] as usize][0];
    }
}

fn l2(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        b'N' | b'n' => 4,
        _ => 5,
    }
}

/// fd->cram_sub_matrix
fn sub_matrix() -> [[u8; 32]; 32] {
    let mut m = [[4u8; 32]; 32];
    for row in m.iter_mut() {
        row[(b'A' & 0x1f) as usize] = 0;
        row[(b'C' & 0x1f) as usize] = 1;
        row[(b'G' & 0x1f) as usize] = 2;
        row[(b'T' & 0x1f) as usize] = 3;
        row[(b'N' & 0x1f) as usize] = 4;
    }
    for i in (0..20).step_by(4) {
        let r = (b"ACGTN"[i >> 2] & 0x1f) as usize;
        for j in 0..20 {
            m[r][j] = 3;
        }
        for k in 0..4 {
            m[r][(SUBST_MATRIX[i + k] & 0x1f) as usize] = k as u8;
        }
    }
    m
}

/// kputuw
fn kputuw(md: &mut Vec<u8>, v: i64) {
    md.extend_from_slice((v as u32).to_string().as_bytes());
}

struct ReadCtx<'a> {
    no_ref: bool,
    /// embed_ref == 2: the reference is built from the reads, so the records say which of MD and NM they lack.
    embed2: bool,
    major: i32,
    reference: Option<&'a [u8]>,
    /// c->ref_start - 1: the position of the reference's first byte (0 unless it was built from the reads).
    ref_off: i64,
    ref_end: i64,
    sub: &'a [[u8; 32]; 32],
}

fn add_feature(st: &mut [Stats], s: &mut Slice, r: &mut CRec, f: Feature) {
    if r.nfeature == 0 {
        r.feature = s.features.len();
        st[DS_FP].add(f.pos as i64);
    } else {
        let prev = s.features[r.feature + r.nfeature as usize - 1].pos;
        st[DS_FP].add((f.pos - prev) as i64);
    }
    r.nfeature += 1;
    st[DS_FC].add(f.code as i64);
    s.features.push(f);
}

fn add_substitution(cx: &ReadCtx, st: &mut [Stats], s: &mut Slice, r: &mut CRec, pos: i64, base: u8, qual: u8, rf: u8) {
    let f = if l2(base) < 4 || (l2(base) < 5 && l2(rf) < 4) {
        let b = cx.sub[(rf & 0x1f) as usize][(base & 0x1f) as usize];
        st[DS_BS].add(b as i64);
        Feature { code: b'X', pos: pos as i32 + 1, base: b, ..Default::default() }
    } else {
        st[DS_BA].add(base as i8 as i64);
        st[DS_QS].add(qual as i8 as i64);
        s.qual.push(qual);
        Feature { code: b'B', pos: pos as i32 + 1, base, ..Default::default() }
    };
    add_feature(st, s, r, f);
}

fn add_base(st: &mut [Stats], s: &mut Slice, r: &mut CRec, pos: i64, base: u8, qual: u8) {
    st[DS_BA].add(base as i8 as i64);
    st[DS_QS].add(qual as i8 as i64);
    s.qual.push(qual);
    add_feature(st, s, r, Feature { code: b'B', pos: pos as i32 + 1, base, ..Default::default() });
}

fn add_quality(st: &mut [Stats], s: &mut Slice, r: &mut CRec, pos: i64, qual: u8) {
    st[DS_QS].add(qual as i8 as i64);
    s.qual.push(qual);
    add_feature(st, s, r, Feature { code: b'Q', pos: pos as i32 + 1, base: qual, ..Default::default() });
}

fn add_len_feature(st: &mut [Stats], s: &mut Slice, r: &mut CRec, code: u8, pos: i64, len: i64, ds: usize) {
    st[ds].add(len);
    add_feature(st, s, r, Feature { code, pos: pos as i32 + 1, len: len as i32, ..Default::default() });
}

/// bam_aux_get's walk: the offset of tag `t` in the record's aux data.
fn aux_find(b: &Record, t: &[u8; 2]) -> bool {
    b.aux_find(*t).is_some()
}

/// The byte at `i` of the sequence, or 0 past its end (the C reads the NUL or stale bytes there).
#[inline]
fn at(v: &[u8], i: i64) -> u8 {
    if i >= 0 && (i as usize) < v.len() { v[i as usize] } else { 0 }
}

/// process_one_read
#[allow(clippy::too_many_arguments)]
fn process_one_read(
    cx: &ReadCtx,
    ec: &mut EncCtx,
    c: &mut Container,
    sn: usize,
    b: &Record,
    rnum: i32,
    md_buf: &mut Vec<u8>,
) -> Result<(), ()> {
    let mut cr = CRec::default();
    let mut verbatim_nm = false;
    let mut verbatim_md = false;
    let mut nm: i32 = 0;
    let has_md = aux_find(b, b"MD");
    if has_md {
        md_buf.clear();
    }
    let no_ref = cx.no_ref;
    let mut cf_tag = 0u8;
    if cx.embed2 {
        cf_tag = if has_md { 0 } else { 1 };
        cf_tag |= if aux_find(b, b"NM") { 0 } else { 2 };
    }
    let st = &mut c.stats;
    let s = &mut c.slices[sn];

    cr.flags = b.flag;
    cr.len = b.l_qseq;
    cr.ref_id = b.tid;
    st[DS_RI].add(cr.ref_id as i64);
    st[DS_BF].add((cr.flags & 0xfff) as i64);
    if !no_ref || cx.major >= 3 {
        cr.cram_flags |= CF_PRESERVE_QUAL;
    }
    if cr.len <= 0 && cx.major >= 3 {
        cr.cram_flags |= CF_NO_SEQ;
    }
    c.num_bases += cr.len as i64;
    cr.apos = b.pos + 1;
    if cr.apos < 0 || cr.apos > i64::MAX / 2 {
        return Err(());
    }
    if c.pos_sorted {
        if cr.apos < s.last_apos {
            c.pos_sorted = false;
        } else {
            st[DS_AP].add(cr.apos - s.last_apos);
            s.last_apos = cr.apos;
        }
    }
    if cr.apos > c.max_apos {
        c.max_apos = cr.apos;
    }
    cr.seq = s.seqs.len();
    seq_bases(b, &mut s.seqs);
    let seq_start = cr.seq;
    let qoff = b.qual_off();
    let qual = &b.data[qoff..qoff + cr.len.max(0) as usize];
    let reff = cx.reference;
    let fake_qual: i64;

    if cr.flags & BAM_FUNMAP == 0 {
        let mut apos = cr.apos - 1;
        let mut spos: i64 = 0;
        let mut md_last = apos;
        if apos < 0 {
            hts_err!("[E::process_one_read] Mapped read with position <= 0 is disallowed");
            return Err(());
        }
        cr.feature = 0;
        cr.nfeature = 0;
        let coff = b.cigar_off();
        for i in 0..b.n_cigar as usize {
            let cg = u32::from_le_bytes(b.data[coff + 4 * i..coff + 4 * i + 4].try_into().unwrap());
            let op = cg & 15;
            let mut cig_len = (cg >> 4) as i64;
            match op {
                0 | 7 | 8 => {
                    let mut l: i64 = 0;
                    if !no_ref && cr.len != 0 {
                        let end = if cig_len + apos < cx.ref_end { cig_len } else { cx.ref_end - apos };
                        if end > cr.len as i64 {
                            hts_err!("[E::process_one_read] CIGAR and query sequence are of different length");
                            return Err(());
                        }
                        let rf = reff.unwrap_or(&[]);
                        // where the read and the reference both cover the whole stretch, runs of 8 equal bases are
                        // passed over at once (only an N in them matters)
                        let r0 = apos - cx.ref_off;
                        let s0 = seq_start as i64 + spos;
                        let whole = end > 0 && r0 >= 0 && r0 + end <= rf.len() as i64 && s0 + end <= s.seqs.len() as i64;
                        while l < end {
                            if whole && l + 8 <= end {
                                let x = u64::from_ne_bytes(s.seqs[(s0 + l) as usize..(s0 + l) as usize + 8].try_into().unwrap());
                                let y = u64::from_ne_bytes(rf[(r0 + l) as usize..(r0 + l) as usize + 8].try_into().unwrap());
                                if x == y {
                                    let v = x ^ 0x4e4e_4e4e_4e4e_4e4e;
                                    if v.wrapping_sub(0x0101_0101_0101_0101) & !v & 0x8080_8080_8080_8080 != 0 {
                                        verbatim_nm = true;
                                        verbatim_md = true;
                                    }
                                    l += 8;
                                    continue;
                                }
                            }
                            let sp = at(&s.seqs[seq_start..], spos + l);
                            let rp = at(rf, apos + l - cx.ref_off);
                            if rp == b'N' && sp == b'N' {
                                verbatim_nm = true;
                                verbatim_md = true;
                            }
                            if rp != sp {
                                if has_md && reff.is_some() {
                                    kputuw(md_buf, apos + l - md_last);
                                    md_buf.push(rp);
                                    md_last = apos + l + 1;
                                }
                                nm += 1;
                                if sp == 0 {
                                    break;
                                }
                                let q = at(qual, spos + l);
                                add_substitution(cx, st, s, &mut cr, spos + l, sp, q, rp);
                            }
                            l += 1;
                        }
                        spos += l;
                        apos += l;
                    }
                    if l < cig_len && cr.len != 0 {
                        if no_ref {
                            if cx.major == 3 {
                                // cram_add_bases
                                let f = Feature {
                                    code: b'b',
                                    pos: spos as i32 + 1,
                                    seq_idx: seq_start + spos as usize,
                                    len: (cig_len - l) as i32,
                                    base: 0,
                                };
                                add_feature(st, s, &mut cr, f);
                                spos += cig_len - l;
                            } else {
                                while l < cig_len && at(&s.seqs[seq_start..], spos) != 0 {
                                    let base = s.seqs[seq_start + spos as usize];
                                    add_base(st, s, &mut cr, spos, base, at(qual, spos));
                                    l += 1;
                                    spos += 1;
                                }
                            }
                        } else {
                            verbatim_nm = true;
                            verbatim_md = true;
                            while l < cig_len && at(&s.seqs[seq_start..], spos) != 0 {
                                let base = s.seqs[seq_start + spos as usize];
                                add_base(st, s, &mut cr, spos, base, at(qual, spos));
                                l += 1;
                                spos += 1;
                            }
                        }
                        apos += cig_len;
                    } else if cr.len == 0 {
                        verbatim_nm = true;
                        verbatim_md = true;
                        apos += cig_len;
                        spos += cig_len;
                    }
                }
                2 => {
                    if has_md && let Some(rf) = reff {
                        kputuw(md_buf, apos - md_last);
                        if apos < cx.ref_end {
                            md_buf.push(b'^');
                            let n = (cx.ref_end - apos).min(cig_len);
                            let o = (apos - cx.ref_off) as usize;
                            md_buf.extend_from_slice(&rf[o..o + n as usize]);
                        }
                    }
                    nm += cig_len as i32;
                    add_len_feature(st, s, &mut cr, b'D', spos, cig_len, DS_DL);
                    apos += cig_len;
                    md_last = apos;
                }
                3 => {
                    add_len_feature(st, s, &mut cr, b'N', spos, cig_len, DS_RS);
                    apos += cig_len;
                    md_last += cig_len;
                }
                1 => {
                    if cr.len != 0 && spos + cig_len > cr.len as i64 {
                        if cr.len as i64 >= spos {
                            cig_len = cr.len as i64 - spos;
                        } else {
                            return Err(());
                        }
                    }
                    // cram_add_insertion
                    if cig_len == 1 {
                        let bb = if cr.len != 0 { at(&s.seqs[seq_start..], spos) } else { b'N' };
                        st[DS_BA].add(bb as i8 as i64);
                        add_feature(st, s, &mut cr, Feature { code: b'i', pos: spos as i32 + 1, base: bb, ..Default::default() });
                    } else {
                        let idx = s.base_blk.len();
                        if cr.len != 0 {
                            for k in 0..cig_len {
                                let v = at(&s.seqs[seq_start..], spos + k);
                                s.base_blk.push(v);
                            }
                        } else {
                            s.base_blk.extend(std::iter::repeat_n(b'N', cig_len as usize));
                        }
                        s.base_blk.push(0);
                        add_feature(st, s, &mut cr, Feature { code: b'I', pos: spos as i32 + 1, len: cig_len as i32, seq_idx: idx, base: 0 });
                    }
                    if no_ref && cr.len != 0 {
                        for _ in 0..cig_len {
                            add_quality(st, s, &mut cr, spos, at(qual, spos));
                            spos += 1;
                        }
                    } else {
                        spos += cig_len;
                    }
                    nm += cig_len as i32;
                }
                4 => {
                    if cr.len != 0 && spos + cig_len > cr.len as i64 {
                        if cr.len as i64 >= spos {
                            cig_len = cr.len as i64 - spos;
                        } else {
                            return Err(());
                        }
                    }
                    // cram_add_softclip (v2+)
                    let idx = s.soft_blk.len();
                    if cr.len != 0 {
                        for k in 0..cig_len {
                            let v = at(&s.seqs[seq_start..], spos + k);
                            s.soft_blk.push(v);
                        }
                    } else {
                        s.soft_blk.extend(std::iter::repeat_n(b'N', cig_len as usize));
                    }
                    s.soft_blk.push(0);
                    add_feature(st, s, &mut cr, Feature { code: b'S', pos: spos as i32 + 1, len: cig_len as i32, seq_idx: idx, base: 0 });
                    if no_ref && cr.cram_flags & CF_PRESERVE_QUAL == 0 {
                        for _ in 0..cig_len {
                            let q = if cr.len != 0 { at(qual, spos) } else { 0xff };
                            add_quality(st, s, &mut cr, spos, q);
                            spos += 1;
                        }
                    } else {
                        spos += cig_len;
                    }
                }
                5 => add_len_feature(st, s, &mut cr, b'H', spos, cig_len, DS_HC),
                6 => add_len_feature(st, s, &mut cr, b'P', spos, cig_len, DS_PD),
                _ => {
                    hts_err!("[E::process_one_read] Unknown CIGAR op code {op}");
                    return Err(());
                }
            }
        }
        if cr.len != 0 && spos != cr.len as i64 {
            hts_err!("[E::process_one_read] CIGAR and query sequence are of different length");
            return Err(());
        }
        fake_qual = spos;
        cr.aend = if no_ref { apos } else { apos.min(cx.ref_end.max(0)) };
        st[DS_FN].add(cr.nfeature as i64);
        if has_md && reff.is_some() {
            kputuw(md_buf, apos - md_last);
        }
    } else {
        cr.cram_flags |= CF_PRESERVE_QUAL;
        cr.nfeature = 0;
        cr.aend = cr.apos.min(cx.ref_end);
        for k in 0..cr.len.max(0) as usize {
            st[DS_BA].add(s.seqs[seq_start + k] as i8 as i64);
        }
        fake_qual = 0;
    }

    // cram_encode_aux
    let brg = encode_aux(ec, b, c, &mut cr, verbatim_nm, verbatim_md, nm, if has_md { Some(md_buf.as_slice()) } else { None }, cf_tag, no_ref)?;
    let st = &mut c.stats;
    let s = &mut c.slices[sn];
    cr.rg = brg.unwrap_or(-1);
    st[DS_RG].add(cr.rg as i64);

    if cr.cram_flags & CF_PRESERVE_QUAL != 0 {
        if cr.len == 0 {
            cr.len = fake_qual as i32;
            s.qual.extend(std::iter::repeat_n(0xffu8, cr.len.max(0) as usize));
        } else {
            s.qual.extend_from_slice(qual);
        }
    } else if cr.len == 0 {
        cr.len = if fake_qual >= 0 { fake_qual as i32 } else { (cr.aend - cr.apos + 1) as i32 };
    }
    st[DS_RL].add(cr.len as i64);

    // mate pairs
    let sec = (cr.flags & BAM_FSECONDARY != 0) as usize;
    let name = b.qname();
    let mut paired: Option<u32> = None;
    let mut pair_at = 0;
    if cr.flags & BAM_FPAIRED != 0 {
        let v = rnum as u32 | (((cr.flags & BAM_FREAD1 != 0) as u32) << 30) | (((cr.flags & BAM_FREAD2 != 0) as u32) << 31);
        let (at, found) = s.pair[sec].get_or_insert(name, v);
        pair_at = at;
        paired = found;
    }
    let mut attached = false;
    if let Some(kv) = paired {
        let pidx = (kv & ((1 << 30) - 1)) as usize;
        let p = &s.crecs[pidx];
        let aleft = cr.apos.min(p.apos);
        let aright = cr.aend.max(p.aend);
        let sign: i64 = if cr.apos < p.apos {
            1
        } else if cr.apos > p.apos {
            -1
        } else if cr.flags & BAM_FREAD1 != 0 {
            1
        } else {
            -1
        };
        let has_r1 = kv & (1 << 30) != 0;
        let has_r2 = kv & (1 << 31) != 0;
        let ok = !((has_r1 && cr.flags & BAM_FREAD1 != 0) || (has_r2 && cr.flags & BAM_FREAD2 != 0))
            && (b.mpos + 1).max(0) == p.apos
            && ((b.flag & BAM_FMUNMAP != 0) == (p.flags & BAM_FUNMAP != 0))
            && ((b.flag & BAM_FMREVERSE != 0) == (p.flags & BAM_FREVERSE != 0))
            && p.ref_id == cr.ref_id
            && p.mate_pos == cr.apos
            && ((p.flags & BAM_FMUNMAP != 0) == (p.mate_flags & CRAM_M_UNMAP != 0))
            && ((p.flags & BAM_FMREVERSE != 0) == (p.mate_flags & CRAM_M_REVERSE != 0))
            && cr.flags & BAM_FSUPPLEMENTARY == 0
            && p.flags & BAM_FSUPPLEMENTARY == 0
            && {
                let span = aright - aleft + 1;
                let tflag1 = (b.isize != 0 && (b.isize - sign * span).abs() > 0) || b.isize == 0;
                let tflag2 = (p.tlen != 0 && (p.tlen - -sign * span).abs() > 0) || p.tlen == 0;
                !(tflag1 || tflag2)
            };
        if ok {
            attached = true;
            cr.mate_pos = p.apos;
            st[DS_NP].add(cr.mate_pos);
            cr.tlen = sign * (aright - aleft + 1);
            st[DS_TS].add(cr.tlen);
            cr.mate_flags = ((p.flags & BAM_FMUNMAP == BAM_FMUNMAP) as i32) * CRAM_M_UNMAP
                + ((p.flags & BAM_FMREVERSE == BAM_FMREVERSE) as i32) * CRAM_M_REVERSE;
            let p = &mut s.crecs[pidx];
            if p.cram_flags & CF_STATS_ADDED != 0 {
                st[DS_NP].del(p.mate_pos);
                st[DS_MF].del(p.mate_flags as i64);
                st[DS_TS].del(p.tlen);
                st[DS_NS].del(p.mate_ref_id as i64);
            }
            cr.cram_flags &= !CF_DETACHED;
            st[DS_CF].add((cr.cram_flags & CF_MASK) as i64);
            if p.cram_flags & CF_STATS_ADDED != 0 {
                st[DS_CF].del((p.cram_flags & CF_MASK) as i64);
                p.cram_flags &= !CF_STATS_ADDED;
            }
            p.cram_flags &= !CF_DETACHED;
            p.cram_flags |= CF_MATE_DOWNSTREAM;
            st[DS_CF].add((p.cram_flags & CF_MASK) as i64);
            p.mate_line = rnum - (pidx as i32 + 1);
            st[DS_NF].add(p.mate_line as i64);
            let r12 = kv & (3u32 << 30);
            let nv = rnum as u32 | r12 | (((cr.flags & BAM_FREAD1 != 0) as u32) << 30) | (((cr.flags & BAM_FREAD2 != 0) as u32) << 31);
            s.pair[sec].set(pair_at, nv);
        }
    }
    if !attached && (cr.flags & BAM_FPAIRED == 0 || paired.is_some() || true) {
        // detached
        if cr.flags & BAM_FPAIRED == 0 || !attached {
            cr.mate_flags = 0;
            if b.flag & BAM_FMUNMAP != 0 {
                cr.mate_flags |= CRAM_M_UNMAP;
            }
            if b.flag & BAM_FMREVERSE != 0 {
                cr.mate_flags |= CRAM_M_REVERSE;
            }
            st[DS_MF].add(cr.mate_flags as i64);
            cr.mate_pos = (b.mpos + 1).max(0);
            st[DS_NP].add(cr.mate_pos);
            cr.tlen = b.isize;
            st[DS_TS].add(cr.tlen);
            cr.cram_flags |= CF_DETACHED;
            st[DS_CF].add((cr.cram_flags & CF_MASK) as i64);
            st[DS_NS].add(b.mtid as i64);
            cr.cram_flags |= CF_STATS_ADDED;
        }
    }
    cr.mqual = b.qual as i32;
    st[DS_MQ].add(cr.mqual as i64);
    cr.mate_ref_id = b.mtid;
    if b.flag & BAM_FUNMAP == 0 {
        if c.first_base > cr.apos {
            c.first_base = cr.apos;
        }
        if c.last_base < cr.aend {
            c.last_base = cr.aend;
        }
    }
    s.crecs.push(cr);
    Ok(())
}

/// cram_encode_aux: the tag dictionary entry and the tag values; Some(RG index) for a known RG:Z.
#[allow(clippy::too_many_arguments)]
fn encode_aux(
    ec: &mut EncCtx,
    b: &Record,
    c: &mut Container,
    cr: &mut CRec,
    verbatim_nm: bool,
    verbatim_md: bool,
    nm: i32,
    md: Option<&[u8]>,
    cf_tag: u8,
    no_ref: bool,
) -> Result<Option<i32>, ()> {
    // cF:i, the extra CRAM flags of an auto-generated reference: a copy of the tags with cFC<flags> appended
    let with_cf;
    let aux_all = if cf_tag != 0 && ec.major < 4 {
        let mut v = Vec::with_capacity(b.data.len() - b.aux_off() + 4);
        v.extend_from_slice(&b.data[b.aux_off()..]);
        v.extend_from_slice(&[b'c', b'F', b'C', cf_tag]);
        with_cf = v;
        &with_cf[..]
    } else {
        &b.data[b.aux_off()..]
    };
    let aux_size = aux_all.len();
    let td_start = c.td_blk.len();
    let mut brg = None;
    let mut a = 0usize;
    let qn = || String::from_utf8_lossy(b.qname()).into_owned();
    while aux_size as isize - a as isize >= 1 && aux_all[a] != 0 {
        if a as isize >= aux_size as isize - 3 {
            return Err(());
        }
        let aux = &aux_all[a..];
        // RG:Z
        if aux[0] == b'R' && aux[1] == b'G' && aux[2] == b'Z' {
            let rg_start = a + 3;
            let mut p = rg_start;
            while p < aux_size {
                p += 1;
                if aux_all[p - 1] == 0 {
                    break;
                }
            }
            if p == aux_size && aux_all[p - 1] != 0 {
                hts_err!("[E::cram_encode_aux] Unterminated RG:Z tag for read \"{}\"", qn());
                return Err(());
            }
            let rgname = &aux_all[rg_start..p - 1];
            if let Some(&id) = ec.rg_names.get(rgname) {
                brg = Some(id);
                a = p;
                continue;
            } else {
                hts_warn!("[W::cram_encode_aux] Missing @RG header for RG \"{}\"", String::from_utf8_lossy(rgname));
            }
        }
        let aux = &aux_all[a..];
        // MD:Z
        if aux[0] == b'M' && aux[1] == b'D' && aux[2] == b'Z' && cr.len != 0 && !no_ref && cr.flags & BAM_FUNMAP == 0 && !verbatim_md
            && let Some(m) = md
        {
            // strncasecmp(MD->s, aux+3, remaining)
            let v = &aux[3..];
            let mut eq = true;
            for i in 0..v.len() {
                let x = if i < m.len() { m[i] } else { 0 };
                let y = v[i];
                if x.to_ascii_lowercase() != y.to_ascii_lowercase() {
                    eq = false;
                    break;
                }
                if x == 0 {
                    break;
                }
            }
            if eq {
                let mut p = a;
                while p < aux_size {
                    p += 1;
                    if aux_all[p - 1] == 0 {
                        break;
                    }
                }
                if p == aux_size && aux_all[p - 1] != 0 {
                    hts_err!("[E::cram_encode_aux] Unterminated MD:Z tag for read \"{}\"", qn());
                    return Err(());
                }
                a = p;
                continue;
            }
        }
        let aux = &aux_all[a..];
        // NM:i
        if aux[0] == b'N' && aux[1] == b'M' && cr.len != 0 && !no_ref && cr.flags & BAM_FUNMAP == 0 && !verbatim_nm {
            let v = &aux[3..];
            let nm_ = match aux[2] {
                b'c' if !v.is_empty() => v[0] as i8 as i32,
                b'C' if !v.is_empty() => v[0] as i32,
                b's' if v.len() >= 2 => i16::from_le_bytes([v[0], v[1]]) as i32,
                b'S' if v.len() >= 2 => u16::from_le_bytes([v[0], v[1]]) as i32,
                b'i' if v.len() >= 4 => i32::from_le_bytes([v[0], v[1], v[2], v[3]]),
                b'I' if v.len() >= 4 => u32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i32,
                _ => 0,
            };
            if nm_ == nm {
                match aux[2] {
                    b'A' | b'C' | b'c' => a += 4,
                    b'S' | b's' => a += 5,
                    b'I' | b'i' | b'f' => a += 7,
                    _ => {
                        hts_err!("[E::cram_encode_aux] Unhandled type code for NM tag");
                        return Err(());
                    }
                }
                continue;
            }
        }
        let aux = &aux_all[a..];
        c.td_blk.extend_from_slice(&aux[..3]);
        let key = (aux[0] as u32) << 16 | (aux[1] as u32) << 8 | aux[2] as u32;
        let (k, r) = c.tags_used.put(key);
        if r == 1 || r == 2 {
            c.new_tags.push(key);
            let codec = match aux[2] {
                b'Z' | b'H' => Codec::ByteArrayStop(b'\t', key as i32),
                b'A' | b'c' | b'C' => Codec::ByteArrayLen(Box::new(Codec::Huffman(1)), Box::new(Codec::External(key as i32))),
                b's' | b'S' => Codec::ByteArrayLen(Box::new(Codec::Huffman(2)), Box::new(Codec::External(key as i32))),
                b'i' | b'I' | b'f' => Codec::ByteArrayLen(Box::new(Codec::Huffman(4)), Box::new(Codec::External(key as i32))),
                b'B' => Codec::ByteArrayLen(Box::new(Codec::External(key as i32)), Box::new(Codec::External(key as i32))),
                t => {
                    hts_err!("[E::cram_encode_aux] Unsupported SAM aux type '{}'", t as char);
                    return Err(());
                }
            };
            c.tag_maps.push(TagMap { codec, blk: None });
            c.tags_used.vals[k as usize] = c.tag_maps.len() - 1;
        }
        let tm = &mut c.tag_maps[c.tags_used.vals[k as usize]];
        let rem = aux_size - a;
        let blk = tm.blk.get_or_insert_with(Vec::new);
        match aux[2] {
            b'A' | b'C' | b'c' => {
                if rem < 4 {
                    return Err(());
                }
                blk.push(aux[3]);
                a += 4;
            }
            b'S' | b's' => {
                if rem < 5 {
                    return Err(());
                }
                blk.extend_from_slice(&aux[3..5]);
                a += 5;
            }
            b'I' | b'i' | b'f' => {
                if rem < 7 {
                    return Err(());
                }
                blk.extend_from_slice(&aux[3..7]);
                a += 7;
            }
            b'd' => {
                if rem < 11 {
                    return Err(());
                }
                blk.extend_from_slice(&aux[3..11]);
                a += 11;
            }
            b'Z' | b'H' => {
                let s0 = a + 3;
                let mut p = s0;
                while p < aux_size {
                    p += 1;
                    if aux_all[p - 1] == 0 {
                        break;
                    }
                }
                if p == aux_size && aux_all[p - 1] != 0 {
                    hts_err!(
                        "[E::cram_encode_aux] Unterminated {}{}:{} tag for read \"{}\"",
                        aux[0] as char,
                        aux[1] as char,
                        aux[2] as char,
                        qn()
                    );
                    return Err(());
                }
                blk.extend_from_slice(&aux_all[s0..p]);
                blk.push(b'\t');
                a = p;
            }
            b'B' => {
                if rem < 8 {
                    return Err(());
                }
                let ty = aux[3];
                let count = u32::from_le_bytes([aux[4], aux[5], aux[6], aux[7]]) as u64;
                let mut blen = match ty {
                    b'c' | b'C' => count,
                    b's' | b'S' => 2 * count,
                    b'i' | b'I' | b'f' => 4 * count,
                    _ => {
                        hts_err!("[E::cram_encode_aux] Unknown sub-type '{}' for aux type 'B'", ty as char);
                        return Err(());
                    }
                };
                blen += 5;
                a += 3;
                if ((aux_size - a) as u64) < blen || blen > i32::MAX as u64 {
                    return Err(());
                }
                itf8_put(blk, blen as i32);
                blk.extend_from_slice(&aux_all[a..a + blen as usize]);
                a += blen as usize;
            }
            t => {
                hts_err!("[E::cram_encode_aux] Unknown aux type '{}'", t as char);
                return Err(());
            }
        }
    }
    c.td_blk.push(0);
    let entry = c.td_blk[td_start..].to_vec();
    let tl = match c.td_hash.get(&entry) {
        Some(&v) => {
            c.td_blk.truncate(td_start);
            v
        }
        None => {
            c.td_hash.insert(entry, c.n_tl);
            c.n_tl += 1;
            c.n_tl - 1
        }
    };
    cr.tl = tl;
    c.stats[DS_TL].add(tl as i64);
    Ok(brg)
}

fn sub_idx(key: &[u8], val: u8) -> u8 {
    let mut i = 0;
    while i < 4 && key[i] != val {
        i += 1;
    }
    i as u8
}

/// The compression header (cram_encode_compression_header).
fn encode_compression_header(c: &Container, ap_delta: bool, no_ref: bool, embed_ref: i32) -> Blk {
    let mut cb = Vec::new();
    // preservation map, in khash order
    let mut map = Vec::new();
    let mut mc = 0;
    if c.num_records > 0 {
        // khash (KHASH_MAP_INIT_STR) iteration order of the keys as cram_encode_compression_header puts them
        let keys: &[&[u8; 2]] =
            if no_ref || embed_ref > 0 { &[b"RR", b"RN", b"AP", b"TD", b"SM"] } else { &[b"RN", b"AP", b"TD", b"SM"] };
        for &key in keys {
            map.extend_from_slice(key);
            match key {
                b"RN" => map.push(1),
                b"AP" => map.push(ap_delta as u8),
                b"RR" => map.push(0),
                b"SM" => {
                    let mut sm = [[0u8; 4]; 5];
                    for (i, row) in sm.iter_mut().enumerate() {
                        row.copy_from_slice(&SUBST_MATRIX[i * 4..i * 4 + 4]);
                    }
                    map.push(sub_idx(&sm[0], b'C') << 6 | sub_idx(&sm[0], b'G') << 4 | sub_idx(&sm[0], b'T') << 2 | sub_idx(&sm[0], b'N'));
                    map.push(sub_idx(&sm[1], b'A') << 6 | sub_idx(&sm[1], b'G') << 4 | sub_idx(&sm[1], b'T') << 2 | sub_idx(&sm[1], b'N'));
                    map.push(sub_idx(&sm[2], b'A') << 6 | sub_idx(&sm[2], b'C') << 4 | sub_idx(&sm[2], b'T') << 2 | sub_idx(&sm[2], b'N'));
                    map.push(sub_idx(&sm[3], b'A') << 6 | sub_idx(&sm[3], b'C') << 4 | sub_idx(&sm[3], b'G') << 2 | sub_idx(&sm[3], b'N'));
                    map.push(sub_idx(&sm[4], b'A') << 6 | sub_idx(&sm[4], b'C') << 4 | sub_idx(&sm[4], b'G') << 2 | sub_idx(&sm[4], b'T'));
                }
                b"TD" => {
                    itf8_put(&mut map, c.td_blk.len() as i32);
                    map.extend_from_slice(&c.td_blk);
                }
                _ => {}
            }
            mc += 1;
        }
    }
    itf8_put(&mut cb, (map.len() + itf8_size(mc)) as i32);
    itf8_put(&mut cb, mc as i32);
    cb.extend_from_slice(&map);

    // data series encodings
    map.clear();
    mc = 0;
    const ORDER: [(usize, &[u8; 2]); 26] = [
        (DS_BF, b"BF"),
        (DS_CF, b"CF"),
        (DS_RL, b"RL"),
        (DS_AP, b"AP"),
        (DS_RG, b"RG"),
        (DS_MF, b"MF"),
        (DS_NS, b"NS"),
        (DS_NP, b"NP"),
        (DS_TS, b"TS"),
        (DS_NF, b"NF"),
        (44, b"TC"),
        (DS_TN, b"TN"),
        (DS_TL, b"TL"),
        (DS_FN, b"FN"),
        (DS_FC, b"FC"),
        (DS_FP, b"FP"),
        (DS_BS, b"BS"),
        (DS_IN, b"IN"),
        (DS_DL, b"DL"),
        (DS_BA, b"BA"),
        (DS_BB, b"BB"),
        (DS_MQ, b"MQ"),
        (DS_RN, b"RN"),
        (DS_QS, b"QS"),
        (38, b"QQ"),
        (DS_RI, b"RI"),
    ];
    for (ds, name) in ORDER.iter().chain([(DS_SC, b"SC"), (DS_RS, b"RS"), (DS_PD, b"PD"), (DS_HC, b"HC")].iter()) {
        if let Some(cd) = &c.codecs[*ds] {
            map.extend_from_slice(&name[..]);
            cd.store(&mut map);
            mc += 1;
        }
    }
    itf8_put(&mut cb, (map.len() + itf8_size(mc)) as i32);
    itf8_put(&mut cb, mc as i32);
    cb.extend_from_slice(&map);

    // tag encodings, in khash order
    map.clear();
    mc = 0;
    for x in 0..c.tags_used.n_buckets {
        if !c.tags_used.exists(x) {
            continue;
        }
        itf8_put(&mut map, c.tags_used.keys[x as usize] as i32);
        c.tag_maps[c.tags_used.vals[x as usize]].codec.store(&mut map);
        mc += 1;
    }
    itf8_put(&mut cb, (map.len() + itf8_size(mc)) as i32);
    itf8_put(&mut cb, mc as i32);
    cb.extend_from_slice(&map);

    let mut b = Blk::new(COMPRESSION_HEADER, 0);
    b.data = cb;
    b.uplen();
    b
}

/// The bytes the records write into their blocks (cram_encode_slice_read), CORE bits included.
struct SliceOut {
    core: Bits,
    /// The external blocks by content id (the data series' ids), None until allocated.
    ext: Vec<Option<Vec<u8>>>,
}

impl SliceOut {
    fn int(&mut self, cd: &Option<Codec>, v: i32) {
        match cd {
            Some(Codec::External(id)) => {
                let o = self.ext[*id as usize].get_or_insert_default();
                itf8_put(o, v);
            }
            Some(Codec::Beta { offset, nbits }) => self.core.put((v as i64 + *offset as i64) as u64, *nbits),
            _ => {}
        }
    }

    fn bytes(&mut self, cd: &Option<Codec>, v: &[u8]) {
        match cd {
            Some(Codec::External(id)) => self.ext[*id as usize].get_or_insert_default().extend_from_slice(v),
            Some(Codec::Beta { offset, nbits }) => {
                for &x in v {
                    self.core.put((x as i64 + *offset as i64) as u64, *nbits);
                }
            }
            Some(Codec::ByteArrayLen(l, val)) => {
                self.int(&Some((**l).clone()), v.len() as i32);
                self.bytes(&Some((**val).clone()), v);
            }
            Some(Codec::ByteArrayStop(stop, id)) => {
                let o = self.ext[*id as usize].get_or_insert_default();
                o.extend_from_slice(v);
                o.push(*stop);
            }
            _ => {}
        }
    }
}

/// The external block a codec writes to (cram_allocate_block), for the data series `ds`.
fn codec_blocks(cd: &Codec, out: &mut Vec<i32>) {
    match cd {
        Codec::External(id) => out.push(*id),
        Codec::ByteArrayStop(_, id) => out.push(*id),
        Codec::ByteArrayLen(l, v) => {
            codec_blocks(l, out);
            codec_blocks(v, out);
        }
        _ => {}
    }
}

impl Container {
    /// cram_encode_container, up to the compression: the records of every slice into blocks, the slice headers
    /// and the compression header. Err after htslib's messages (reference not found or not matching its M5).
    pub fn encode_records(&mut self, ec: &mut EncCtx) -> Result<(), ()> {
        self.prepare(ec)?;
        self.encode_rest(ec)
    }

    /// The part of cram_encode_container that goes by and changes the file's reference mode (fd->embed_ref,
    /// fd->no_ref, fd->no_ref_counter): the reference fetched or built for each slice, or the switch to no
    /// reference. With threads it runs on the writing thread before the container goes to them, container after
    /// container, so the next container starts from the mode this one leaves, as without threads.
    pub fn prepare(&mut self, ec: &mut EncCtx) -> Result<(), ()> {
        if self.bams.is_empty() {
            self.prep = Some(Err(()));
            return Err(());
        }
        // Don't try embed ref if we repeatedly fail
        {
            let mut fd = ec.fdref.lock().unwrap_or_else(|e| e.into_inner());
            let failed_embed = fd.no_ref_counter >= 5;
            if !failed_embed && self.embed_ref == -2 && self.ref_id >= 0 {
                hts_warn!("[W::cram_encode_container] Retrying embed_ref=2 mode for #{}/5", fd.no_ref_counter);
                fd.no_ref = 0;
                self.no_ref = 0;
                fd.embed_ref = 2;
                self.embed_ref = 2;
            } else if failed_embed && self.embed_ref == -2 {
                hts_warn!("[W::cram_encode_container] Keeping non-ref mode from now on");
                fd.embed_ref = 0;
                self.embed_ref = 0;
            }
        }
        let nslices = self.curr_slice as usize;
        let bams = std::mem::take(&mut self.bams);
        let r = self.prepare_refs(ec, &bams, nslices);
        self.bams = bams;
        self.prep = Some(r);
        r.map(|_| ())
    }

    fn prepare_refs(&mut self, ec: &mut EncCtx, bams: &[Record], nslices: usize) -> Result<(i32, bool), ()> {
        let mut embed_ref;
        let mut no_ref;
        'restart: loop {
        embed_ref = self.embed_ref;
        no_ref = self.no_ref != 0;
        if !no_ref {
            let b0 = bams[0].tid;
            let mut auto_ref = embed_ref > 1;
            if embed_ref <= 1 {
                let r = if b0 == -1 { None } else { ec.refs.get(b0) };
                if r.is_none() && b0 >= 0 {
                    if !self.pos_sorted {
                        hts_warn!("[W::cram_encode_container] Failed to load reference #{b0}");
                        hts_warn!("[W::cram_encode_container] Switching to non-ref mode");
                        let mut fd = ec.fdref.lock().unwrap_or_else(|e| e.into_inner());
                        self.embed_ref = 0;
                        fd.embed_ref = 0;
                        self.no_ref = 1;
                        fd.no_ref = 1;
                        continue 'restart;
                    }
                    if self.multi_seq || embed_ref == 0 {
                        hts_err!("[E::cram_encode_container] Failed to load reference #{b0}");
                        return Err(());
                    }
                    hts_warn!("[W::cram_encode_container] Failed to load reference #{b0}");
                    hts_warn!("[W::cram_encode_container] Enabling embed_ref=2 mode to auto-generate reference");
                    if embed_ref <= 0 {
                        hts_warn!("[W::cram_encode_container] NOTE: the CRAM file will be bigger than using an external reference");
                    }
                    let mut fd = ec.fdref.lock().unwrap_or_else(|e| e.into_inner());
                    embed_ref = 2;
                    self.embed_ref = 2;
                    fd.embed_ref = 2;
                    auto_ref = true;
                } else {
                    if r.is_some() {
                        validate_md5(ec, self.ref_seq_id)?;
                    }
                    self.ref_id = b0;
                    if b0 >= 0 {
                        self.ref_seq_id = b0;
                        self.ref_start = 1;
                        self.ref_end = r.as_ref().map(|v| v.len() as i64).unwrap_or(0);
                        self.reference = r;
                    }
                }
            }
            if auto_ref {
                // Auto-embed ref: built slice by slice below
                self.ref_id = b0;
                if b0 >= 0 {
                    self.reference = None;
                } else {
                    // unmapped data: no reference to build
                    embed_ref = 0;
                    no_ref = true;
                    self.no_ref = 1;
                }
            }
            self.ref_seq_id = self.ref_id;
        } else {
            self.ref_id = bams[0].tid;
            self.ref_seq_id = self.ref_id;
        }
        if !no_ref && let Some(used) = &self.refs_used {
            for (i, &u) in used.iter().enumerate() {
                if u != 0 {
                    if ec.refs.get(i as i32).is_some() {
                        validate_md5(ec, i as i32)?;
                    } else {
                        hts_warn!("[W::cram_encode_container] Failed to find reference, switching to non-ref mode");
                        no_ref = true;
                        self.no_ref = 1;
                    }
                }
            }
        }


        if embed_ref == 2 {
            let mut r1 = 0usize;
            for sn in 0..nslices {
                let nrec = (self.slices[sn].num_records as usize).min(self.curr_c_rec as usize - r1);
                let g = if self.ref_id < 0 { None } else { super::genref::generate(&bams[r1..r1 + nrec]) };
                r1 += nrec;
                let Some(g) = g else {
                    if sn > 0 {
                        hts_err!("[E::cram_encode_container] Failed to build reference, switching to non-ref mode");
                        return Err(());
                    }
                    hts_warn!("[W::cram_encode_container] Failed to build reference, switching to non-ref mode");
                    let mut fd = ec.fdref.lock().unwrap_or_else(|e| e.into_inner());
                    self.embed_ref = -2;
                    fd.embed_ref = -2;
                    self.no_ref = 1;
                    fd.no_ref = 1;
                    fd.no_ref_counter += 1;
                    continue 'restart;
                };
                {
                    let mut fd = ec.fdref.lock().unwrap_or_else(|e| e.into_inner());
                    fd.no_ref_counter -= (fd.no_ref_counter > 0) as i32;
                }
                let r = std::sync::Arc::new(g.seq);
                self.ref_start = g.start;
                self.ref_end = g.end;
                let rlen = ec.ln.get(self.ref_id as usize).copied().unwrap_or(0).max(ec.refs.length(self.ref_id));
                if self.ref_end > rlen && rlen != 0 {
                    self.ref_end = rlen;
                }
                self.slices[sn].built = Some((r.clone(), g.start));
                self.slices[sn].built_end = self.ref_end;
                self.reference = Some(r);
            }
        }
        return Ok((embed_ref, no_ref));
        }
    }

    /// The records of the prepared container into its slices' blocks, the compression header.
    pub fn encode_rest(&mut self, ec: &mut EncCtx) -> Result<(), ()> {
        let version = ec.major << 8 | ec.minor;
        let (embed_ref, no_ref) = match self.prep.take() {
            Some(Ok(v)) => v,
            _ => return Err(()),
        };
        let bams = std::mem::take(&mut self.bams);
        let sub = sub_matrix();
        let nslices = self.curr_slice as usize;
        let mut md_buf = Vec::new();
        {
        let mut r1 = 0usize;
        let mut cur_ref: Option<std::sync::Arc<Vec<u8>>> = self.reference.clone();
        let mut cur_off = self.ref_start - 1;
        let mut cur_end = self.ref_end;
        for sn in 0..nslices {
            if embed_ref == 2
                && let Some((r, start)) = &self.slices[sn].built
            {
                cur_ref = Some(r.clone());
                cur_off = start - 1;
                cur_end = self.slices[sn].built_end;
            }
            let mut first_base = i64::MAX;
            let mut last_base = i64::MIN;
            let r1_start = r1;
            let nrec = self.slices[sn].num_records as usize;
            self.slices[sn].reserve(&bams[r1..(self.curr_c_rec as usize).min(r1 + nrec)]);
            let mut r2 = 0usize;
            while r1 < self.curr_c_rec as usize && r2 < nrec {
                let b = &bams[r1];
                if self.multi_seq && !no_ref && b.tid != self.ref_seq_id && b.tid >= 0 {
                    let Some(r) = ec.refs.get(b.tid) else {
                        hts_err!("[E::cram_encode_container] Failed to load reference #{}", b.tid);
                        return Err(());
                    };
                    validate_md5(ec, b.tid)?;
                    self.ref_seq_id = b.tid;
                    cur_off = 0;
                    cur_end = r.len() as i64;
                    cur_ref = Some(r);
                }
                let rc = ReadCtx {
                    no_ref,
                    embed2: embed_ref == 2,
                    major: ec.major,
                    reference: cur_ref.as_ref().map(|v| v.as_slice()),
                    ref_off: cur_off,
                    ref_end: cur_end,
                    sub: &sub,
                };
                process_one_read(&rc, ec, self, sn, b, r2 as i32, &mut md_buf)?;
                let cr = self.slices[sn].crecs.last().unwrap();
                if first_base > cr.apos {
                    first_base = cr.apos;
                }
                if last_base < cr.aend {
                    last_base = cr.aend;
                }
                r1 += 1;
                r2 += 1;
            }
            // add_read_names
            {
                let s = &mut self.slices[sn];
                for (k, b) in bams[r1_start..r1].iter().enumerate() {
                    let nl = (b.l_qname as usize).saturating_sub(b.l_extranul as usize);
                    s.name_blk.extend_from_slice(&b.data[..nl]);
                    let _ = k;
                    self.stats[DS_RN].add(nl as i64);
                }
            }
            let s = &mut self.slices[sn];
            if self.multi_seq {
                s.ref_seq_id = -2;
                s.ref_seq_start = 0;
                s.ref_seq_span = 0;
            } else if self.ref_id == -1 && version >= 0x301 {
                s.ref_seq_id = -1;
                s.ref_seq_start = 0;
                s.ref_seq_span = 0;
            } else {
                s.ref_seq_id = self.ref_id;
                s.ref_seq_start = first_base;
                s.ref_seq_span = (last_base - first_base + 1).max(0);
            }
            s.num_records = r2 as i32;
            // stash the tag blocks of this slice, in khash order
            for x in 0..self.tags_used.n_buckets {
                if !self.tags_used.exists(x) {
                    continue;
                }
                let key = self.tags_used.keys[x as usize];
                let tm = &mut self.tag_maps[self.tags_used.vals[x as usize]];
                if let Some(blk) = tm.blk.take() {
                    s.aux_blocks.push((key, blk));
                }
            }
        }
        }
        // Link our bams[] array onto the spare bam list for reuse
        let mut sp = ec.spare.lock().unwrap_or_else(|e| e.into_inner());
        if sp.len() < 4 {
            sp.push(bams);
        }
        drop(sp);

        self.stats[DS_RI].encoding();
        let multi_ref = self.stats[DS_RI].nvals > 1;
        self.ri_count = self.stats[DS_RI].nvals;
        if multi_ref {
            self.ref_seq_id = -2;
            self.ref_seq_start = 0;
            self.ref_seq_span = 0;
        }

        // MD5s
        let no_ref = self.no_ref != 0;
        for s in self.slices.iter_mut().take(nslices) {
            if s.ref_seq_id >= 0 && !self.multi_seq && !no_ref {
                let (r, start) = match &s.built {
                    Some((r, start)) => (r, *start),
                    None => (self.reference.as_ref().unwrap(), 1),
                };
                // a slice past the end of a reference shorter than its @SQ LN has span 0 (C hashes nothing)
                let st = (s.ref_seq_start - start) as usize;
                let span = s.ref_seq_span as usize;
                s.md5 = super::md5::md5(if span == 0 { &[] } else { &r[st..st + span] });
            } else {
                s.md5 = [0; 16];
            }
        }
        self.num_records = 0;
        self.num_blocks = 1;
        self.length = 0;

        // codecs
        for ds in [DS_BF, DS_CF] {
            self.codecs[ds] = Codec::from_stats(&mut self.stats[ds], ds);
        }
        if self.pos_sorted {
            self.codecs[DS_AP] = Codec::from_stats(&mut self.stats[DS_AP], DS_AP);
            self.codecs[DS_AP].as_ref().ok_or(())?;
        } else {
            let mut nbits = 0;
            let mut range = self.max_apos;
            while range != 0 {
                nbits += 1;
                range >>= 1;
            }
            if self.max_apos > u32::MAX as i64 {
                return Err(());
            }
            self.codecs[DS_AP] = Some(Codec::Beta { offset: 0, nbits });
        }
        for ds in [DS_RG, DS_MQ, DS_NS, DS_MF, DS_TS, DS_NP, DS_NF, DS_RL, DS_FN, DS_FC, DS_FP, DS_DL, DS_BA] {
            self.codecs[ds] = Codec::from_stats(&mut self.stats[ds], ds);
        }
        self.codecs[DS_BB] =
            Some(Codec::ByteArrayLen(Box::new(Codec::External(DS_BB_LEN as i32)), Box::new(Codec::External(DS_BB as i32))));
        self.codecs[DS_BS] = Codec::from_stats(&mut self.stats[DS_BS], DS_BS);
        for ds in [DS_TL, DS_RI, DS_RS, DS_PD, DS_HC] {
            self.codecs[ds] = Codec::from_stats(&mut self.stats[ds], ds);
        }
        self.codecs[DS_SC] = Some(Codec::ByteArrayStop(0, DS_SC as i32));
        self.codecs[DS_IN] = Some(Codec::ByteArrayStop(0, DS_IN as i32));
        self.codecs[DS_QS] = Some(Codec::External(DS_QS as i32));
        self.codecs[DS_RN] = Some(Codec::ByteArrayStop(0, DS_RN as i32));

        // encode slices
        for i in 0..nslices {
            let local_embed = embed_ref > 0 && self.slices[i].ref_seq_id != -1;
            self.encode_slice(ec, i, local_embed)?;
        }

        // compression header
        let ap_delta = self.pos_sorted;
        self.comp_hdr_block = Some(encode_compression_header(self, ap_delta, no_ref, embed_ref));
        // the reference is in the blocks now: let it go while the container waits to be compressed and written
        self.reference = None;
        for sl in self.slices.iter_mut() {
            sl.built = None;
        }
        self.stats = Vec::new();
        self.tag_maps = Vec::new();
        self.td_hash = FxMap::default();
        self.td_blk = Vec::new();
        Ok(())
    }

    /// The rest of cram_encode_container, the containers taken in file order: the tags it used first into
    /// fd->tags_used, its blocks compressed (cram_compress_slice), the landmarks.
    pub fn compress(&mut self, cx: &mut CompCtx) -> Result<(), ()> {
        self.compress_blocks(cx, Mode::Now)?;
        self.layout(cx);
        Ok(())
    }

    /// The blocks' compression, or what `mode` asks for in its place.
    pub fn compress_blocks(&mut self, cx: &mut CompCtx, mut mode: Mode) -> Result<(), ()> {
        let mut has_metrics: HashMap<u32, bool> = HashMap::new();
        for &key in &self.new_tags {
            cx.tag_metrics.entry(key).or_default();
            let (kg, _) = cx.tags_global.put(key);
            // m->m: no metrics when its bucket in fd->tags_used is 0 (`k_global ? ... : NULL`)
            has_metrics.insert(key, kg != 0);
        }
        let nslices = self.curr_slice as usize;
        for i in 0..nslices {
            compress_slice(&mut self.slices[i], cx, &has_metrics, i, &mut mode)?;
        }
        Ok(())
    }

    /// A block of slice `si` (for the blocks compressed later).
    pub fn block_mut(&mut self, si: usize, bi: usize) -> &mut Blk {
        &mut self.slices[si].blocks[bi]
    }

    /// The rest of cram_encode_container once the blocks are compressed: the landmarks and the length.
    pub fn layout(&mut self, cx: &CompCtx) {
        let version = cx.o.major << 8 | cx.minor;
        let nslices = self.curr_slice as usize;

        // landmarks
        let hdr_size = self.comp_hdr_block.as_ref().unwrap().file_size();
        let mut slice_offset = hdr_size as i32;
        self.ref_seq_id = self.slices[0].ref_seq_id;
        if self.ref_seq_id == -1 && version >= 0x301 {
            self.ref_seq_start = 0;
            self.ref_seq_span = 0;
        } else {
            self.ref_seq_start = self.slices[0].ref_seq_start;
            self.ref_seq_span = self.slices[0].ref_seq_span;
        }
        self.landmarks.clear();
        for i in 0..nslices {
            let s = &self.slices[i];
            self.num_blocks += s.blocks.len() as i32 + 1;
            self.landmarks.push(slice_offset);
            if s.ref_seq_start + s.ref_seq_span > self.ref_seq_start + self.ref_seq_span {
                self.ref_seq_span = s.ref_seq_start + s.ref_seq_span - self.ref_seq_start;
            }
            slice_offset += s.hdr_block.as_ref().unwrap().file_size() as i32;
            for b in &s.blocks {
                slice_offset += b.file_size() as i32;
            }
        }
        self.length += slice_offset;
    }

    /// cram_encode_slice
    fn encode_slice(&mut self, ec: &mut EncCtx, si: usize, embed_ref: bool) -> Result<(), ()> {
        let record_counter = self.num_records as i64 + self.record_counter;
        self.num_records += self.slices[si].num_records;
        let (pos_sorted, reference) = (self.pos_sorted, self.reference.clone());
        let s = &mut self.slices[si];
        s.ref_base_id = if embed_ref && s.ref_seq_span > 0 { DS_REF as i32 } else { -1 };
        s.record_counter = record_counter;

        // blocks by data series: [content id] -> data
        let mut out = SliceOut { core: Bits::new(), ext: vec![None; DS_END] };
        // the blocks cram_allocate_block creates, in data-series order
        let mut alloc: Vec<i32> = Vec::new();
        for id in DS_QS..DS_TN {
            if let Some(cd) = &self.codecs[id] {
                codec_blocks(cd, &mut alloc);
            }
        }
        for &id in &alloc {
            out.ext[id as usize].get_or_insert_default();
        }
        // stretches of bases stored as they are (no reference) make the largest of these blocks
        let n = s.features.iter().filter(|f| f.code == b'b').map(|f| f.len as usize + 1).sum();
        if let Some(b) = &mut out.ext[DS_BB] {
            b.reserve_exact(n);
        }

        let mut last_pos = s.ref_seq_start;
        let ref_seq_id = s.ref_seq_id;
        for ri in 0..s.crecs.len() {
            let cr = s.crecs[ri].clone();
            let cd = &self.codecs;
            out.int(&cd[DS_BF], (cr.flags & 0xfff) as i32);
            out.int(&cd[DS_CF], (cr.cram_flags & CF_MASK) as i32);
            if ref_seq_id == -2 {
                out.int(&cd[DS_RI], cr.ref_id);
            }
            out.int(&cd[DS_RL], cr.len);
            if pos_sorted {
                out.int(&cd[DS_AP], (cr.apos - last_pos) as i32);
                last_pos = cr.apos;
            } else {
                out.int(&cd[DS_AP], cr.apos as i32);
            }
            out.int(&cd[DS_RG], cr.rg);
            if cr.cram_flags & CF_DETACHED != 0 {
                out.int(&cd[DS_MF], cr.mate_flags);
                out.int(&cd[DS_NS], cr.mate_ref_id);
                out.int(&cd[DS_NP], cr.mate_pos as i32);
                out.int(&cd[DS_TS], cr.tlen as i32);
            } else if cr.cram_flags & CF_MATE_DOWNSTREAM != 0 {
                out.int(&cd[DS_NF], cr.mate_line);
            }
            out.int(&cd[DS_TL], cr.tl);
            if cr.flags & BAM_FUNMAP == 0 {
                out.int(&cd[DS_FN], cr.nfeature);
                let mut prev_pos = 0;
                for j in 0..cr.nfeature as usize {
                    let f = s.features[cr.feature + j];
                    out.bytes(&cd[DS_FC], &[f.code]);
                    out.int(&cd[DS_FP], f.pos - prev_pos);
                    prev_pos = f.pos;
                    match f.code {
                        b'X' => out.bytes(&cd[DS_BS], &[f.base]),
                        b'S' | b'I' | b'Q' => {}
                        b'i' | b'B' => out.bytes(&cd[DS_BA], &[f.base]),
                        b'D' => out.int(&cd[DS_DL], f.len),
                        b'b' => out.bytes(&cd[DS_BB], &s.seqs[f.seq_idx..f.seq_idx + f.len as usize]),
                        b'N' => out.int(&cd[DS_RS], f.len),
                        b'P' => out.int(&cd[DS_PD], f.len),
                        b'H' => out.int(&cd[DS_HC], f.len),
                        c => {
                            hts_err!("[E::cram_encode_slice_read] Unhandled feature code {}", c as char);
                            return Err(());
                        }
                    }
                }
                out.int(&cd[DS_MQ], cr.mqual);
            } else if cr.len != 0 {
                out.bytes(&cd[DS_BA], &s.seqs[cr.seq..cr.seq + cr.len as usize]);
            }
        }

        // blocks: index -> block, as s->block[] (CORE, the data series by id, then the tags)
        let mut blocks: Vec<Option<Blk>> = vec![None; DS_END];
        let mut core = Blk::new(CORE, 0);
        let n = out.core.len();
        out.core.data.truncate(n);
        core.data = std::mem::take(&mut out.core.data);
        core.uplen();
        if embed_ref {
            let mut b = Blk::new(EXTERNAL, DS_REF as i32);
            let (r, start) = match &s.built {
                Some((r, start)) => (r, *start),
                None => (reference.as_ref().unwrap(), 1),
            };
            let st = (s.ref_seq_start - start) as usize;
            // span 0 (past the end of a short reference): an empty block, as BLOCK_APPEND of nothing
            b.data = if s.ref_seq_span > 0 { r[st..st + s.ref_seq_span as usize].to_vec() } else { Vec::new() };
            b.uplen();
            blocks[DS_REF] = Some(b);
        }
        for (id, data) in out.ext.into_iter().enumerate().filter_map(|(i, d)| d.map(|d| (i as i32, d))) {
            let mut b = Blk::new(EXTERNAL, id);
            b.data = data;
            b.uplen();
            blocks[id as usize] = Some(b);
        }
        let mut fixed = |id: usize, data: &mut Vec<u8>| {
            let mut b = Blk::new(EXTERNAL, id as i32);
            b.data = std::mem::take(data);
            b.uplen();
            blocks[id] = Some(b);
        };
        fixed(DS_IN, &mut s.base_blk);
        fixed(DS_QS, &mut s.qual);
        fixed(DS_RN, &mut s.name_blk);
        fixed(DS_SC, &mut s.soft_blk);
        let mut aux: Vec<(u32, Blk)> = Vec::new();
        for (key, data) in std::mem::take(&mut s.aux_blocks) {
            let mut b = Blk::new(EXTERNAL, key as i32);
            b.data = data;
            b.uplen();
            aux.push((key, b));
        }

        // collapse empty blocks
        // (compression leaves the sizes uncompressed as they are, and an empty block does not touch its metrics)
        let mut list = vec![core];
        let mut tag_keys = vec![None];
        let mut ids = Vec::new();
        for (b, key) in blocks.into_iter().skip(1).flatten().map(|b| (b, None)).chain(aux.into_iter().map(|(k, b)| (b, Some(k)))) {
            if b.uncomp == 0 {
                continue;
            }
            ids.push(b.id);
            list.push(b);
            tag_keys.push(key);
        }
        // the slice header
        let mut h = Vec::new();
        itf8_put(&mut h, s.ref_seq_id);
        if s.ref_seq_start < 0 || s.ref_seq_start > i32::MAX as i64 {
            hts_err!("[E::cram_encode_slice_header] Reference position too large for CRAM 3");
            return Err(());
        }
        itf8_put(&mut h, s.ref_seq_start as i32);
        itf8_put(&mut h, s.ref_seq_span as i32);
        itf8_put(&mut h, s.num_records);
        if ec.major == 2 {
            itf8_put(&mut h, s.record_counter as i32);
        } else {
            ltf8_put(&mut h, s.record_counter);
        }
        itf8_put(&mut h, list.len() as i32);
        itf8_put(&mut h, ids.len() as i32);
        for &id in &ids {
            itf8_put(&mut h, id);
        }
        itf8_put(&mut h, s.ref_base_id);
        h.extend_from_slice(&s.md5);
        let mut hb = Blk::new(MAPPED_SLICE, 0);
        hb.data = h;
        hb.uplen();
        s.hdr_block = Some(hb);
        s.blocks = list;
        s.tag_keys = tag_keys;
        // of the records only the index of a multi-ref slice is kept until the container is written
        if s.ref_seq_id == -2 {
            s.multi_ranges = s.build_multi_ranges();
        }
        s.crecs = Vec::new();
        s.seqs = Vec::new();
        s.features = Vec::new();
        s.pair = [PairMap::default(), PairMap::default()];
        Ok(())
    }
}

/// validate_md5
fn validate_md5(ec: &mut EncCtx, id: i32) -> Result<(), ()> {
    if id < 0 || id as usize >= ec.refs.nref() || ec.validated.lock().unwrap()[id as usize] {
        return Ok(());
    }
    let Some(m5) = ec.m5.get(id as usize).cloned().flatten() else { return Ok(()) };
    let Some(r) = ec.refs.get(id) else { return Ok(()) };
    let d = super::md5::md5(&r);
    let hex: String = d.iter().map(|x| format!("{x:02x}")).collect();
    if m5 != hex.as_bytes() {
        let name = String::from_utf8_lossy(ec.refs.name(id).unwrap_or(b"")).into_owned();
        hts_err!("[E::validate_md5] SQ header M5 tag discrepancy for reference '{name}'");
        hts_err!("[E::validate_md5] Please use the correct reference, or consider using embed_ref=2");
        return Err(());
    }
    ec.validated.lock().unwrap()[id as usize] = true;
    Ok(())
}

/// cram_compress_slice: each block by its own metrics (a data series', a tag's, or none), so the blocks are
/// compressed independently, in parallel with threads: one job per block, its passes in cram_compress_slice's
/// order (the data series it names first, then every block still RAW with method_f).
/// A block of a container compressed ahead: left for later (Spec), or compressed and its data kept.
pub struct Ahead {
    pub slice: usize,
    pub blk: usize,
    /// Method, level, strategy; whether more passes would follow if it did not come out smaller.
    pub deferred: Option<(i32, i32, i32, bool)>,
    pub orig: Option<Vec<u8>>,
}

/// What compress_blocks is to do with the blocks.
pub enum Mode<'a> {
    /// Compress them.
    Now,
    /// Leave those with a settled method for later (Spec), noted here, and use these trials.
    Ahead(&'a mut Vec<Ahead>, &'a mut Vec<Trial>),
    /// Compress nothing: only take the metrics on by the blocks' sizes, and note the trials there would be.
    Guess(&'a mut Vec<Trial>),
}

fn compress_slice(s: &mut Slice, cx: &mut CompCtx, has_metrics: &HashMap<u32, bool>, si: usize, mode: &mut Mode) -> Result<(), ()> {
    let o = cx.o;
    let level = o.level;
    let v31 = (o.major << 8 | cx.minor) >= 0x301;
    let mut method = 1 << GZIP | 1 << GZIP_RLE;
    let method_rans = 1 << RANS0 | 1 << RANS1;
    let mut method_ranspr = method_rans;
    if cx.use_rans {
        method_ranspr = 1 << RANS_PR0 | 1 << RANS_PR1;
        if level > 1 {
            method_ranspr |= 1 << RANS_PR64 | 1 << RANS_PR9 | 1 << RANS_PR128 | 1 << RANS_PR193;
        }
        if level > 5 {
            method_ranspr |= 1 << RANS_PR129 | 1 << RANS_PR192;
        }
        method |= if v31 { method_ranspr } else { method_rans };
    }
    let mut method_f = method & !(1 << GZIP | 1 << BZIP2 | 1 << LZMA);
    if level >= 5 {
        method |= 1 << GZIP_1;
        method_f = method;
    }
    if level == 1 {
        method &= !(1 << GZIP);
        method |= 1 << GZIP_1;
        method_f = method;
    }
    let qmethod = method;
    let qmethod_f = method;
    let mut first: Vec<Option<(i32, i32)>> = vec![None; DS_END];
    first[DS_IN] = Some((method, level));
    if level == 0 {
    } else if level == 1 {
        first[DS_QS] = Some((qmethod_f, 1));
    } else if level < 3 {
        first[DS_QS] = Some((qmethod, 1));
        first[DS_BA] = Some((method, 1));
        first[DS_BB] = Some((method, 1));
    } else {
        first[DS_QS] = Some((qmethod, level));
        first[DS_BA] = Some((method, level));
        first[DS_BB] = Some((method, level));
    }
    let mut method_rn = method & !(method_rans | method_ranspr | 1 << GZIP_RLE);
    if v31 && cx.use_tok {
        method_rn |= 1 << TOK3;
    }
    first[DS_RN] = Some((method_rn, level));
    first[DS_NS] = Some((method, level));

    type Job<'b> = (usize, &'b mut Blk, Option<&'b mut Metrics>, Vec<(i32, i32)>);
    let mut ds_metrics: Vec<Option<&mut Metrics>> = cx.metrics.iter_mut().map(Some).collect();
    let mut tag_metrics: HashMap<u32, &mut Metrics> = cx
        .tag_metrics
        .iter_mut()
        .filter(|(k, _)| has_metrics.get(*k) == Some(&true) && s.tag_keys.contains(&Some(**k)))
        .map(|(k, v)| (*k, v))
        .collect();
    let mut jobs: Vec<Job> = Vec::new();
    let (core, rest) = s.blocks.split_first_mut().unwrap();
    if level > 5 && core.uncomp > 500 {
        jobs.push((0, core, None, vec![(1 << GZIP, 1)]));
    }
    for (i, (b, key)) in rest.iter_mut().zip(&s.tag_keys[1..]).enumerate() {
        match key {
            Some(k) => {
                let m = tag_metrics.remove(k);
                jobs.push((i + 1, b, m, vec![(method, level)]));
            }
            None => {
                let id = b.id as usize;
                let mut passes: Vec<(i32, i32)> = first[id].into_iter().collect();
                passes.push((method_f, level));
                let m = ds_metrics[id].take();
                jobs.push((i + 1, b, m, passes));
            }
        }
    }
    if let Mode::Guess(out) = mode {
        for (bi, b, m, passes) in jobs {
            let (Some(m), Some(&(meth, level))) = (m, passes.first()) else { continue };
            if b.uncomp == 0 || level == 0 {
                continue;
            }
            if let Some(method) = m.begin(b.uncomp, meth) {
                m.trial -= 1;
                if b.uncomp >= SPEC_MIN {
                    out.push(Trial { slice: si, blk: bi, method, level, tried: Tried::new() });
                }
            }
        }
        return Ok(());
    }
    let spec = matches!(mode, Mode::Ahead(..));
    let mut trials: HashMap<usize, Trial> = match mode {
        Mode::Ahead(_, t) => t.extract_if(.., |t| t.slice == si).map(|t| (t.blk, t)).collect(),
        _ => HashMap::new(),
    };
    // Ok(Some(..)) when compressed ahead: what was left for later, and the data replaced
    type Done = Option<(usize, Option<(i32, i32, i32, bool)>, Option<Vec<u8>>)>;
    let run = |((bi, b, mut m, passes), trial): (Job, Option<Trial>)| -> Result<Done, ()> {
        if !spec {
            for (meth, lvl) in passes {
                compress_block(&o, b, m.as_deref_mut(), meth, lvl)?;
            }
            return Ok(None);
        }
        let mut sp = Spec { trial, ..Spec::default() };
        let n = passes.len();
        for (k, (meth, lvl)) in passes.into_iter().enumerate() {
            compress_block3(&o, b, m.as_deref_mut(), meth, lvl, false, Some(&mut sp))?;
            if let Some((dm, dl, ds)) = sp.deferred {
                return Ok(Some((bi, Some((dm, dl, ds, k + 1 < n)), sp.orig)));
            }
        }
        Ok(Some((bi, None, sp.orig)))
    };
    let done: Vec<Done> = if o.threads > 1 && !spec {
        // the largest first, so that a big block does not start last
        jobs.sort_by_key(|j| std::cmp::Reverse(j.1.uncomp));
        let fs: Vec<_> = jobs.into_iter().map(|j| move || run((j, None))).collect();
        par_run(o.threads, fs).into_iter().collect::<Result<Vec<Done>, ()>>()?
    } else {
        jobs.into_iter().map(|j| (trials.remove(&j.0), j)).map(|(t, j)| run((j, t))).collect::<Result<Vec<Done>, ()>>()?
    };
    if let Mode::Ahead(out, _) = mode {
        for (blk, deferred, orig) in done.into_iter().flatten() {
            if deferred.is_some() || orig.is_some() {
                out.push(Ahead { slice: si, blk, deferred, orig });
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_trial_guessed_wrong_is_not_used() {
        let data: Vec<u8> = (0..20_000u32).map(|i| b"ACGTN"[(i * i % 7 % 5) as usize]).collect();
        let o = CompOpts { level: 5, major: 3, use_bz2: false, use_lzma: false, threads: 0 };
        let (all, some) = (1 << GZIP | 1 << RANS0 | 1 << RANS_PR1, 1 << GZIP);
        let compress = |trial: Option<Trial>| {
            let mut b = Blk::new(EXTERNAL, DS_BA as i32);
            b.data = data.clone();
            b.uplen();
            let mut m = Metrics::new();
            let mut sp = Spec { trial, ..Spec::default() };
            compress_block3(&o, &mut b, Some(&mut m), all, 5, false, Some(&mut sp)).unwrap();
            (b.method, b.data, m.sz)
        };
        let want = compress(None);
        assert!(want.1.len() < data.len());
        // the right methods: used as it is
        let tried = try_methods(&o, &data, all, 5);
        assert!(compress(Some(Trial { slice: 0, blk: 0, method: all, level: 5, tried })) == want);
        // other methods, or another level: tried again
        for (method, level) in [(some, 5), (all, 9)] {
            let tried = try_methods(&o, &data, method, level);
            assert!(compress(Some(Trial { slice: 0, blk: 0, method, level, tried })) == want);
        }
    }

    #[test]
    fn pair_map_keeps_every_name() {
        // enough names to grow the table several times; prefixes of each other and the empty name among them
        let mut names: Vec<Vec<u8>> = (0..5000).map(|i| format!("HSQ1004:134:C0D8DACXX:1:1101:{}", i * 7).into_bytes()).collect();
        names.extend([b"".to_vec(), b"a".to_vec(), b"a\0".to_vec(), b"aaaaaaaa".to_vec(), b"aaaaaaaaa".to_vec()]);
        let mut m = PairMap::default();
        for (i, n) in names.iter().enumerate() {
            assert_eq!(m.get_or_insert(n, i as u32), (i, None));
        }
        for (i, n) in names.iter().enumerate() {
            assert_eq!(m.get_or_insert(n, 9), (i, Some(i as u32)));
            m.set(i, !(i as u32));
        }
        for (i, n) in names.iter().enumerate() {
            assert_eq!(m.get_or_insert(n, 9), (i, Some(!(i as u32))));
        }
        assert_eq!(m.entries.len(), names.len());
    }

    #[test]
    fn seq_bases_unpacks_every_nibble() {
        let packed: Vec<u8> = (0..=255).collect();
        let nt = b"=ACMGRSVTWYHKDBN";
        let want: Vec<u8> = packed.iter().flat_map(|&c| [nt[c as usize >> 4], nt[c as usize & 15]]).collect();
        for n in [0, 1, 2, 3, 511, 512] {
            let mut b = Record { l_qname: 4, l_extranul: 2, l_qseq: n, ..Default::default() };
            b.data = b"r\0\0\0".to_vec();
            b.data.extend_from_slice(&packed[..(n as usize).div_ceil(2)]);
            let mut out = b"kept".to_vec();
            seq_bases(&b, &mut out);
            assert_eq!(out[..4], *b"kept");
            assert_eq!(out[4..], want[..n as usize], "n={n}");
        }
    }
}
