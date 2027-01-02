//! CSI and TBI indexes for VCF/BCF: htslib's hts_idx_* with min_shift/n_lvls as parameters (the BAI builder in
//! index.rs fixes them at 14/5), the CSI/TBI writers, a loader, and bcf_index_build3 / tbx_index.

use super::hdr::*;
use super::io::{Comp, Reader};
use super::rec::Record;
use crate::bam::reg2bin;
use crate::cram::find_byte;
use crate::index::PushErr;
use crate::khash::KHash;
use std::collections::HashMap;

const HTS_MIN_MARKER_DIST: u64 = 0x10000;

#[derive(Default)]
pub struct Bins {
    pub list: Vec<(u64, u64)>,
    pub loff: u64,
}

#[derive(Default)]
struct Lidx {
    offset: Vec<u64>,
    n: i64,
}

pub struct Index {
    min_shift: i32,
    n_lvls: i32,
    n_bins: u32,
    bidx: Vec<Option<KHash<Bins>>>,
    lidx: Vec<Lidx>,
    n: usize,
    n_no_coor: u64,
    save_tid: i32,
    last_tid: i32,
    save_bin: u32,
    last_bin: u32,
    save_off: u64,
    last_off: u64,
    off_beg: u64,
    off_end: u64,
    last_coor: i64,
    n_mapped: u64,
    n_unmapped: u64,
    finished: bool,
}

fn bin_first(l: i32) -> u32 {
    ((1u32 << ((l << 1) + l)) - 1) / 7
}
fn bin_parent(b: u32) -> u32 {
    (b - 1) >> 3
}

fn insert_to_b(b: &mut KHash<Bins>, bin: u32, beg: u64, end: u64) {
    let (k, ret) = b.put(bin);
    let v = &mut b.vals[k as usize];
    if ret != 0 {
        v.list.clear();
        v.loff = 0;
    }
    v.list.push((beg, end));
}

fn insert_to_l(l: &mut Lidx, beg: i64, end: i64, offset: u64, min_shift: i32) {
    let beg = beg >> min_shift;
    let end = (end - 1) >> min_shift;
    if (l.offset.len() as i64) < end + 1 {
        l.offset.resize((end + 1) as usize, u64::MAX);
    }
    for i in beg..=end {
        let o = &mut l.offset[i as usize];
        if *o == u64::MAX {
            *o = offset;
        }
    }
    if l.n < end + 1 {
        l.n = end + 1;
    }
}

impl Index {
    /// hts_idx_init(n, fmt, offset0, min_shift, n_lvls)
    pub fn new(n: usize, offset0: u64, min_shift: i32, n_lvls: i32) -> Index {
        let mut bidx = Vec::new();
        bidx.resize_with(n, || None);
        let mut lidx = Vec::new();
        lidx.resize_with(n, Lidx::default);
        Index {
            min_shift,
            n_lvls,
            n_bins: (((1i64 << (3 * n_lvls + 3)) - 1) / 7) as u32,
            bidx,
            lidx,
            n,
            n_no_coor: 0,
            save_tid: -1,
            last_tid: -1,
            save_bin: 0xffff_ffff,
            last_bin: 0xffff_ffff,
            save_off: offset0,
            last_off: offset0,
            off_beg: offset0,
            off_end: offset0,
            last_coor: 0xffff_ffff,
            n_mapped: 0,
            n_unmapped: 0,
            finished: false,
        }
    }

    fn maxpos(&self) -> i64 {
        1i64 << (self.min_shift + self.n_lvls * 3)
    }

    fn meta_bin(&self) -> u32 {
        self.n_bins + 1
    }

    fn bidx_mut(&mut self, tid: i32) -> &mut KHash<Bins> {
        self.bidx[tid as usize].get_or_insert_with(KHash::new)
    }

    /// hts_idx_push; the caller logs a refusal (PushErr::log) as the index's format words it.
    pub fn push(&mut self, tid: i32, mut beg: i64, mut end: i64, offset: u64, is_mapped: bool) -> Result<(), PushErr> {
        if tid < 0 {
            beg = -1;
            end = 0;
        }
        let maxpos = self.maxpos();
        if tid >= 0 && (beg > maxpos || end > maxpos) {
            return Err(PushErr::Range(beg, end));
        }
        if tid >= 0 && tid as usize >= self.bidx.len() {
            self.bidx.resize_with(tid as usize + 1, || None);
            self.lidx.resize_with(tid as usize + 1, Lidx::default);
        }
        if (self.n as i64) < tid as i64 + 1 {
            self.n = tid as usize + 1;
        }
        if self.finished {
            return Ok(());
        }
        if self.last_tid != tid || (self.last_tid >= 0 && tid < 0) {
            if tid >= 0 && self.n_no_coor != 0 {
                return Err(PushErr::NoCoorNotAtEnd(tid, self.last_tid));
            }
            if tid >= 0 && self.bidx[tid as usize].is_some() {
                return Err(PushErr::NotContinuous);
            }
            self.last_tid = tid;
            self.last_bin = 0xffff_ffff;
        } else if tid >= 0 && self.last_coor > beg {
            return Err(PushErr::Unsorted(tid, self.last_coor, beg));
        }
        if end < beg {
            return Err(PushErr::BadEnd(tid, end, beg));
        }
        if tid >= 0 {
            self.bidx_mut(tid);
            if beg < 0 {
                beg = 0;
            }
            if end <= 0 {
                end = 1;
            }
            let lo = self.last_off;
            let ms = self.min_shift;
            insert_to_l(&mut self.lidx[tid as usize], beg, end, lo, ms);
        } else {
            self.n_no_coor += 1;
        }
        let bin = reg2bin(beg, end, self.min_shift, self.n_lvls) as u32;
        if self.last_bin != bin {
            if self.save_bin != 0xffff_ffff {
                let (st, sb, so, lo) = (self.save_tid, self.save_bin, self.save_off, self.last_off);
                insert_to_b(self.bidx_mut(st), sb, so, lo);
            }
            if self.last_bin == 0xffff_ffff && self.save_bin != 0xffff_ffff {
                self.off_end = self.last_off;
                let mb = self.meta_bin();
                let (st, ob, oe, nm, nu) = (self.save_tid, self.off_beg, self.off_end, self.n_mapped, self.n_unmapped);
                let b = self.bidx_mut(st);
                insert_to_b(b, mb, ob, oe);
                insert_to_b(b, mb, nm, nu);
                self.n_mapped = 0;
                self.n_unmapped = 0;
                self.off_beg = self.off_end;
            }
            self.save_off = self.last_off;
            self.save_bin = bin;
            self.last_bin = bin;
            self.save_tid = tid;
        }
        if is_mapped {
            self.n_mapped += 1;
        } else {
            self.n_unmapped += 1;
        }
        self.last_off = offset;
        self.last_coor = beg;
        Ok(())
    }

    /// Every file offset the index holds replaced by `f` of it, before `finish`: for records pushed at their place in the
    /// uncompressed data, when where their block lies in the file was not known yet.
    pub fn map_offsets(&mut self, f: impl Fn(u64) -> u64) {
        let meta = self.meta_bin();
        for b in self.bidx.iter_mut().flatten() {
            for k in 0..b.n_buckets {
                if b.exists(k) {
                    // the second pair of the last bin is two counts of records
                    let n = if b.keys[k as usize] == meta { 1 } else { usize::MAX };
                    for p in b.vals[k as usize].list.iter_mut().take(n) {
                        *p = (f(p.0), f(p.1));
                    }
                }
            }
        }
        for o in self.lidx.iter_mut().flat_map(|l| l.offset.iter_mut()).filter(|o| **o != u64::MAX) {
            *o = f(*o);
        }
        for o in [&mut self.save_off, &mut self.last_off, &mut self.off_beg, &mut self.off_end] {
            *o = f(*o);
        }
    }

    /// hts_idx_finish
    pub fn finish(&mut self, final_offset: u64) {
        if self.finished {
            return;
        }
        if self.save_tid >= 0 {
            let mb = self.meta_bin();
            let (st, sb, so, ob, nm, nu) =
                (self.save_tid, self.save_bin, self.save_off, self.off_beg, self.n_mapped, self.n_unmapped);
            let b = self.bidx_mut(st);
            insert_to_b(b, sb, so, final_offset);
            insert_to_b(b, mb, ob, final_offset);
            insert_to_b(b, mb, nm, nu);
        }
        for i in 0..self.n {
            self.update_loff(i);
            self.compress_binning(i);
        }
        self.finished = true;
    }

    fn bin_bot(&self, bin: u32) -> u32 {
        let mut l = 0;
        let mut b = bin;
        while b > 0 {
            l += 1;
            b = bin_parent(b);
        }
        (bin - bin_first(l)) << ((self.n_lvls - l) * 3)
    }

    fn update_loff(&mut self, i: usize) {
        let n_bins = self.n_bins;
        let bots: Vec<(u32, u32)>;
        {
            let lidx = &mut self.lidx[i];
            let mut l = lidx.n - 2;
            while l >= 0 {
                if lidx.offset[l as usize] == u64::MAX {
                    lidx.offset[l as usize] = lidx.offset[l as usize + 1];
                }
                l -= 1;
            }
        }
        let Some(bidx) = self.bidx[i].as_ref() else { return };
        bots = (0..bidx.n_buckets)
            .filter(|&k| bidx.exists(k))
            .map(|k| (k, bidx.keys[k as usize]))
            .collect();
        let bots: Vec<(u32, u64)> = bots
            .into_iter()
            .map(|(k, key)| {
                let loff = if key < n_bins {
                    let bot = self.bin_bot(key);
                    let lidx = &self.lidx[i];
                    if (bot as i64) < lidx.n { lidx.offset[bot as usize] } else { 0 }
                } else {
                    0
                };
                (k, loff)
            })
            .collect();
        let bidx = self.bidx[i].as_mut().unwrap();
        for (k, loff) in bots {
            bidx.vals[k as usize].loff = loff;
        }
    }

    fn compress_binning(&mut self, i: usize) {
        let n_bins = self.n_bins;
        let n_lvls = self.n_lvls;
        let Some(bidx) = self.bidx[i].as_mut() else { return };
        for l in (1..=n_lvls).rev() {
            let start = bin_first(l);
            for k in 0..bidx.n_buckets {
                if !bidx.exists(k) {
                    continue;
                }
                let key = bidx.keys[k as usize];
                if key >= n_bins || key < start {
                    continue;
                }
                {
                    let p = &mut bidx.vals[k as usize];
                    if l < n_lvls && p.list.len() > 1 {
                        p.list.sort_by_key(|c| c.0);
                    }
                    let n = p.list.len();
                    if (p.list[n - 1].1 >> 16).wrapping_sub(p.list[0].0 >> 16) >= HTS_MIN_MARKER_DIST {
                        continue;
                    }
                }
                let kp = bidx.get(bin_parent(key));
                if kp == bidx.n_buckets {
                    continue;
                }
                let moved = std::mem::take(&mut bidx.vals[k as usize].list);
                bidx.vals[kp as usize].list.extend_from_slice(&moved);
                bidx.del(k);
            }
        }
        let k0 = bidx.get(0);
        if k0 != bidx.n_buckets {
            bidx.vals[k0 as usize].list.sort_by_key(|c| c.0);
        }
        for k in 0..bidx.n_buckets {
            if !bidx.exists(k) || bidx.keys[k as usize] >= n_bins {
                continue;
            }
            let p = &mut bidx.vals[k as usize].list;
            let mut m = 0usize;
            for l in 1..p.len() {
                if p[m].1 >> 16 >= p[l].0 >> 16 {
                    if p[m].1 < p[l].1 {
                        p[m].1 = p[l].1;
                    }
                } else {
                    m += 1;
                    p[m] = p[l];
                }
            }
            p.truncate(m + 1);
        }
    }

    /// Uncompressed CSI bytes (hts_idx_save_as, HTS_FMT_CSI).
    pub fn csi_bytes(&self, meta: &[u8]) -> Vec<u8> {
        let mut d = b"CSI\x01".to_vec();
        d.extend_from_slice(&(self.min_shift as u32).to_le_bytes());
        d.extend_from_slice(&(self.n_lvls as u32).to_le_bytes());
        d.extend_from_slice(&(meta.len() as u32).to_le_bytes());
        d.extend_from_slice(meta);
        self.core(&mut d, meta, true);
        d
    }

    /// Uncompressed TBI bytes (meta: the tabix conf and names).
    pub fn tbi_bytes(&self, meta: &[u8]) -> Vec<u8> {
        let mut d = b"TBI\x01".to_vec();
        self.core(&mut d, meta, false);
        d
    }

    fn core(&self, d: &mut Vec<u8>, meta: &[u8], csi: bool) {
        let vcf = meta.len() >= 4 && u32::from_le_bytes(meta[..4].try_into().unwrap()) == 2;
        let mut nids = self.n;
        if vcf {
            nids = (0..self.n).filter(|&i| self.bidx.get(i).map(|b| b.is_some()).unwrap_or(false)).count();
        }
        d.extend_from_slice(&(nids as u32).to_le_bytes());
        if !csi && !meta.is_empty() {
            d.extend_from_slice(meta);
        }
        for i in 0..self.n {
            let b = self.bidx.get(i).and_then(|b| b.as_ref());
            if nids == self.n || b.is_some() {
                d.extend_from_slice(&(b.map(|b| b.size).unwrap_or(0) as u32).to_le_bytes());
            }
            if let Some(b) = b {
                for k in 0..b.n_buckets {
                    if !b.exists(k) {
                        continue;
                    }
                    let p = &b.vals[k as usize];
                    d.extend_from_slice(&b.keys[k as usize].to_le_bytes());
                    if csi {
                        d.extend_from_slice(&p.loff.to_le_bytes());
                    }
                    d.extend_from_slice(&(p.list.len() as u32).to_le_bytes());
                    for &(u, v) in &p.list {
                        d.extend_from_slice(&u.to_le_bytes());
                        d.extend_from_slice(&v.to_le_bytes());
                    }
                }
            }
            if !csi {
                let l = &self.lidx[i];
                d.extend_from_slice(&(l.n.max(0) as u32).to_le_bytes());
                for j in 0..l.n.max(0) as usize {
                    d.extend_from_slice(&l.offset[j].to_le_bytes());
                }
            }
        }
        d.extend_from_slice(&self.n_no_coor.to_le_bytes());
    }
}

fn bin_maxpos(min_shift: i32, n_lvls: i32) -> i64 {
    1i64 << (min_shift + n_lvls * 3)
}

/// hts_adjust_csi_settings
pub(crate) fn adjust_csi(max_len_in: i64, min_shift: i32, n_lvls: i32) -> (i32, i32) {
    const MAX_N_LVLS: i32 = 9;
    let max_len = max_len_in + 256;
    if max_len <= bin_maxpos(min_shift, MAX_N_LVLS) {
        let mut n_lvls = n_lvls;
        let mut maxpos = bin_maxpos(min_shift, n_lvls);
        while max_len > maxpos {
            n_lvls += 1;
            maxpos *= 8;
        }
        return (min_shift, n_lvls);
    }
    let n_lvls = MAX_N_LVLS;
    let mut ms = min_shift;
    let mut maxpos = bin_maxpos(ms, n_lvls);
    while max_len > maxpos {
        ms += 1;
        maxpos *= 2;
    }
    warn(&format!(
        "[W::hts_adjust_csi_settings] Adjusted min_shift from {} to {} due to longest reference of {} bases.",
        min_shift, ms, max_len_in
    ));
    (ms, n_lvls)
}

fn tbx_meta(names: &[Vec<u8>]) -> Vec<u8> {
    let mut m = Vec::new();
    for v in [2u32, 1, 2, 0, b'#' as u32, 0] {
        m.extend_from_slice(&v.to_le_bytes());
    }
    let l: usize = names.iter().map(|n| n.len() + 1).sum();
    m.extend_from_slice(&(l as u32).to_le_bytes());
    for n in names {
        m.extend_from_slice(n);
        m.push(0);
    }
    m
}

/// idx_calc_n_lvls_ids: a CSI's min_shift and levels for the header's longest contig, and how many contigs there are.
fn levels(h: &Header, min_shift: i32, n_lvls: i32) -> (i32, i32, usize) {
    let (mut max_len, mut nids) = (0, 0);
    for i in (0..h.ctgs.len()).filter(|&i| !h.ctgs[i].is_empty()) {
        max_len = h.ctg_len(i as i32).max(max_len);
        nids += 1;
    }
    let (ms, nl) = adjust_csi(if max_len == 0 { (1 << 31) - 1 } else { max_len }, min_shift, n_lvls);
    (ms, nl, nids)
}

/// The index of a file being written (-W, htslib's bcf_idx_init and bcf_idx_save), its records given as they are written.
pub struct Writing {
    idx: Index,
    /// tabix' metadata goes in and its numbers, given to the sequences as they come, are used: a VCF
    vcf: bool,
    tbi: bool,
    /// hts_idx_tbi_name: a new number and name whenever the contig changes
    last: i32,
    names: Vec<Vec<u8>>,
}

impl Writing {
    /// bcf_idx_init: `at` is the header's end; a TBI (of a VCF) or a CSI. For a VCF whose contigs have no length the
    /// CSI has 6 levels here and 8 when it is built from the file (`build_index`), as in htslib.
    pub fn new(h: &Header, vcf: bool, tbi: bool, at: u64) -> Writing {
        let tbi = tbi && vcf;
        let (ms, nl, n) = match (vcf, tbi) {
            (_, true) => (14, 5, 0),
            (true, false) => levels(h, 14, (31 - 14 + 2) / 3),
            (false, false) => levels(h, 14, 0),
        };
        Writing { idx: Index::new(if vcf { 0 } else { n }, at, ms, nl), vcf, tbi, last: -1, names: Vec::new() }
    }

    /// A record of contig `rid` that ends at `at`; a refusal is logged.
    pub fn push(&mut self, h: &Header, rid: i32, beg: i64, end: i64, at: u64) -> Result<(), ()> {
        let mut tid = rid;
        if self.vcf {
            if rid != self.last && rid >= 0 {
                self.last = rid;
                self.names.push(h.ctg_name(rid).to_vec());
            }
            tid = self.names.len() as i32 - 1;
            if tid < 0 {
                return Err(());
            }
        }
        self.idx.push(tid, beg, end, at, true).map_err(|e| e.log(if self.tbi { "tbi" } else { "csi" }))
    }

    /// hts_idx_finish at the end of the records, and the index's bytes, uncompressed. `f` makes the offsets given
    /// until now the file's.
    pub fn bytes(mut self, end: u64, f: impl Fn(u64) -> u64) -> Vec<u8> {
        self.idx.map_offsets(&f);
        self.idx.finish(f(end));
        let meta = if self.vcf { tbx_meta(&self.names) } else { Vec::new() };
        if self.tbi { self.idx.tbi_bytes(&meta) } else { self.idx.csi_bytes(&meta) }
    }
}

/// bcf_index_build3: a CSI (min_shift > 0) or TBI (0) for a BGZF VCF or BCF; the uncompressed index bytes,
/// or the error code (-2 open, -3 not BGZF, -1 other). `n_threads` as hts_set_threads on the input.
pub fn build_index(path: &str, min_shift: i32, n_threads: i32) -> Result<Vec<u8>, i32> {
    // refused before the header is read, with what its lines would be reported for
    if path != "-" && !super::io::is_bgzf(path).map_err(|_| -2)? {
        return Err(-3);
    }
    let mut r = match Reader::open(path) {
        Ok(mut r) => {
            r.set_threads(n_threads);
            r
        }
        Err((Some(r), _)) => {
            return Err(if r.comp != Comp::Bgzf { -3 } else { -1 });
        }
        Err((None, _)) => return Err(-2),
    };
    if r.comp != Comp::Bgzf {
        return Err(-3);
    }
    if r.is_bcf {
        if min_shift == 0 {
            warn("[E::bcf_index_build3] TBI indices for BCF files are not supported");
            return Err(-1);
        }
        let (ms, nl, nids) = levels(&r.header, min_shift, 0);
        let mut idx = Index::new(nids, r.tell(), ms, nl);
        let mut rec = Record::default();
        loop {
            match r.read(&mut rec) {
                Err(()) => return Err(-1),
                Ok(false) => break,
                Ok(true) => {}
            }
            let t = r.tell();
            if let Err(e) = idx.push(rec.rid, rec.pos, rec.pos + rec.rlen, t, true) {
                e.log("csi");
                return Err(-1);
            }
        }
        idx.finish(r.tell());
        return Ok(idx.csi_bytes(&[]));
    }
    // VCF: tbx_index
    let fmt_csi = min_shift > 0;
    let (mut min_shift, mut n_lvls) = if fmt_csi { (min_shift, (31 - min_shift + 2) / 3) } else { (14, 5) };
    let mut max_ref_len = 0i64;
    for hr in &r.header.hrecs {
        if hr.key != b"contig" {
            continue;
        }
        let mut line = Vec::new();
        hr.format(true, &mut line);
        if let Some(i) = line[8..].windows(6).position(|w| w == b"length") {
            let mut p = &line[8 + i + 6..];
            while p.first().map(|&c| c == b' ' || c == b'=').unwrap_or(false) {
                p = &p[1..];
            }
            let (v, _) = strtoll(p);
            max_ref_len = max_ref_len.max(v);
        }
    }
    let mut last_off = r.tell();
    let mut idx: Option<Index> = None;
    let mut tids: HashMap<Vec<u8>, i32> = HashMap::new();
    let mut names: Vec<Vec<u8>> = Vec::new();
    let mut last = -1;
    loop {
        let line = match r.read_raw_line() {
            Err(_) => return Err(-1),
            Ok(None) => break,
            Ok(Some(l)) => l,
        };
        if line.first() == Some(&b'#') {
            last_off = r.tell();
            continue;
        }
        if idx.is_none() {
            if fmt_csi {
                if max_ref_len > 0 {
                    let (a, b) = adjust_csi(max_ref_len, min_shift, n_lvls);
                    min_shift = a;
                    n_lvls = b;
                } else {
                    const MAX_N: i32 = 9;
                    n_lvls = if min_shift < 10 {
                        MAX_N
                    } else if min_shift < 25 {
                        MAX_N - (min_shift - 10) / 3
                    } else {
                        4
                    };
                }
            }
            idx = Some(Index::new(0, last_off, min_shift, n_lvls));
        }
        let Some((name, beg, end)) = tbx_parse(line) else { return Err(-1) };
        let tid = match tids.get(name) {
            _ if last >= 0 && names[last as usize] == name => last,
            Some(&t) => t,
            None => {
                let t = names.len() as i32;
                tids.insert(name.to_vec(), t);
                names.push(name.to_vec());
                t
            }
        };
        last = tid;
        let t = r.tell();
        if let Err(e) = idx.as_mut().unwrap().push(tid, beg, end, t, true) {
            e.log(if fmt_csi { "csi" } else { "tbi" });
            return Err(-1);
        }
    }
    let mut idx = idx.unwrap_or_else(|| Index::new(0, last_off, min_shift, n_lvls));
    idx.finish(r.tell());
    let meta = tbx_meta(&names);
    Ok(if fmt_csi { idx.csi_bytes(&meta) } else { idx.tbi_bytes(&meta) })
}

/// "KEY=" at the start of INFO or after ';' (strstr semantics of tbx_parse1).
fn info_value(s: &[u8], key: &[u8]) -> Option<usize> {
    if s.starts_with(key) {
        return Some(key.len());
    }
    let mut p = 0;
    while let Some(i) = find_byte(&s[p..], b';') {
        p += i + 1;
        if s[p..].starts_with(key) {
            return Some(p + key.len());
        }
    }
    None
}

fn svlen_on_ref(a: &[u8]) -> bool {
    if a.len() < 5 || a[0] != b'<' || (a[4] != b'>' && a[4] != b':') {
        return false;
    }
    matches!(&a[..4], b"<CNV" | b"<DEL" | b"<DUP" | b"<INV") && a[a.len() - 1] == b'>'
}

/// tbx_parse1 for the VCF preset: name, 0-based begin, end.
fn tbx_parse(line: &[u8]) -> Option<(&[u8], i64, i64)> {
    let mut name: Option<&[u8]> = None;
    let mut beg: i64 = -1;
    let mut end: i64 = -1;
    let mut alcnt = 0usize;
    let mut use_svlen = false;
    let mut getlen = false;
    let mut svl: Vec<usize> = Vec::new();
    let (mut reflen, mut svlen, mut fmtlen) = (0i64, 0i64, 0i64);
    let mut lenpos: i64 = -1;
    let mut id = 1;
    let mut b = 0usize;
    while b <= line.len() {
        let i = find_byte(&line[b..], b'\t').map_or(line.len(), |n| b + n);
        let f = &line[b..i];
        if id == 1 {
            name = Some(f);
        } else if id == 2 {
            let (v, n) = strtoll(f);
            if n == 0 {
                return None;
            }
            beg = v;
            end = beg;
            beg -= 1;
            if beg < 0 {
                warn("[W::tbx_parse1] Coordinate <= 0 detected. Did you forget to use the -0 option?");
                beg = 0;
            }
            if end < 1 {
                end = 1;
            }
        } else if id == 4 {
            if b < i {
                end = beg + (i - b) as i64;
            }
            alcnt += 1;
            reflen = (i - b) as i64;
        } else if id == 5 {
            for a in f.split(|&c| c == b',') {
                alcnt += 1;
                if alcnt > 65535 {
                    break;
                }
                if svlen_on_ref(a) {
                    svl.push(alcnt - 1);
                    use_svlen = true;
                } else if a == b"<*>" || a == b"<NON_REF>" {
                    getlen = true;
                }
            }
        } else if id == 8 {
            if let Some(p) = info_value(f, b"END=") {
                if p < f.len() && f[p] != b'.' {
                    let (v, _) = strtoll(&f[p..]);
                    if v <= beg {
                        super::text::warn_once(
                            "tbxend",
                            &format!(
                                "[W::tbx_parse1] VCF INFO/END={} is smaller than POS at {}:{}\nThis tag will be ignored. Note: only one invalid END tag will be reported.",
                                v,
                                String::from_utf8_lossy(name.unwrap_or(b"")),
                                beg
                            ),
                        );
                    } else {
                        end = v;
                    }
                }
            }
            if let Some(p) = info_value(f, b"SVLEN=") {
                let mut d = 1;
                let mut rest = &f[p..];
                while d < alcnt {
                    let mut tmp;
                    if use_svlen && svl.contains(&d) {
                        tmp = strtoll(rest).0;
                        if tmp < 0 {
                            tmp = -tmp;
                        }
                    } else {
                        tmp = 1;
                    }
                    if svlen < tmp {
                        svlen = tmp;
                    }
                    let c = rest.iter().position(|&x| x == b',');
                    d += 1;
                    match c {
                        None => break,
                        Some(c) => rest = &rest[c + 1..],
                    }
                }
            }
        } else if getlen && id == 9 {
            for (k, key) in f.split(|&c| c == b':').enumerate() {
                if key == b"LEN" {
                    lenpos = k as i64;
                    break;
                }
            }
        } else if id > 9 && getlen && lenpos != -1 {
            let parts: Vec<&[u8]> = f.split(|&c| c == b':').collect();
            let tmp = if (lenpos as usize) < parts.len() { strtoll(parts[lenpos as usize]).0 } else { 0 };
            if fmtlen < tmp {
                fmtlen = tmp;
            }
        }
        if getlen && id == 9 && lenpos == -1 {
            break;
        }
        b = i + 1;
        id += 1;
    }
    let mut tmp = reflen.max(svlen).max(fmtlen);
    tmp += beg;
    if end < tmp {
        end = tmp;
    }
    let name = name?;
    if beg < 0 || end < 0 {
        return None;
    }
    Some((name, beg, end))
}

/// A CSI or TBI index read back: its bins for queries, the meta block, per reference the stats.
#[derive(Default)]
pub struct Loaded {
    pub min_shift: i32,
    pub n_lvls: i32,
    pub meta: Vec<u8>,
    pub refs: Vec<LoadedRef>,
    pub n_no_coor: u64,
    pub tbi: bool,
    /// None for bins that cannot be numbered: a region is then read from its sequence's first record.
    index: Option<crate::idxload::Index>,
}

#[derive(Default)]
pub struct LoadedRef {
    /// The smallest chunk start: where its records begin.
    first: Option<u64>,
    pub stats: (u64, u64),
    pub has: bool,
}

impl Loaded {
    pub fn parse(b: &[u8]) -> Option<Loaded> {
        if b.len() < 8 {
            return None;
        }
        let mut p = 4usize;
        let u32_ = |p: &mut usize| -> Option<u32> {
            let v = u32::from_le_bytes(b.get(*p..*p + 4)?.try_into().ok()?);
            *p += 4;
            Some(v)
        };
        let u64_ = |p: &mut usize| -> Option<u64> {
            let v = u64::from_le_bytes(b.get(*p..*p + 8)?.try_into().ok()?);
            *p += 8;
            Some(v)
        };
        let mut l = Loaded::default();
        let csi = match &b[..4] {
            b"CSI\x01" => {
                l.min_shift = u32_(&mut p)? as i32;
                l.n_lvls = u32_(&mut p)? as i32;
                let lm = u32_(&mut p)? as usize;
                l.meta = b.get(p..p + lm)?.to_vec();
                p += lm;
                true
            }
            b"TBI\x01" => {
                l.tbi = true;
                l.min_shift = 14;
                l.n_lvls = 5;
                false
            }
            _ => return None,
        };
        let n = u32_(&mut p)? as usize;
        if l.tbi {
            let lnm = u32::from_le_bytes(b.get(p + 24..p + 28)?.try_into().ok()?) as usize;
            l.meta = b.get(p..p + 28 + lnm)?.to_vec();
            p += 28 + lnm;
        }
        let n_bins = (((1i64 << (3 * l.n_lvls + 3)) - 1) / 7) as u32;
        let mut parts = Vec::new();
        for _ in 0..n {
            let mut r = LoadedRef::default();
            let mut q = crate::idxload::RefParts::default();
            let nb = u32_(&mut p)?;
            r.has = nb > 0;
            for _ in 0..nb {
                let bin = u32_(&mut p)?;
                let loff = if csi { u64_(&mut p)? } else { 0 };
                let nc = u32_(&mut p)?;
                let mut ch = Vec::with_capacity(nc as usize);
                for _ in 0..nc {
                    let a = u64_(&mut p)?;
                    let z = u64_(&mut p)?;
                    ch.push((a, z));
                }
                if bin == n_bins + 1 {
                    if ch.len() >= 2 {
                        r.stats = (ch[1].0, ch[1].1);
                    }
                    q.meta = Some(ch);
                    continue;
                }
                r.first = ch.iter().map(|c| c.0).chain(r.first).min();
                q.bins.push((bin, loff, ch));
            }
            if !csi {
                let nl = u32_(&mut p)?;
                q.linear = Some((0..nl).map(|_| u64_(&mut p)).collect::<Option<_>>()?);
            }
            l.refs.push(r);
            parts.push(q);
        }
        l.index = crate::idxload::Index::from_parts(l.min_shift, l.n_lvls, parts);
        if let Some(v) = b.get(p..p + 8) {
            l.n_no_coor = u64::from_le_bytes(v.try_into().unwrap());
        }
        Some(l)
    }

    /// Reads a (gzip/BGZF-compressed) CSI or TBI file.
    pub fn load(path: &str) -> Option<Loaded> {
        let f = std::fs::File::open(path).ok()?;
        let mut g = crate::textin::Gunzip::new(f).ok()?;
        let mut b = Vec::new();
        use std::io::Read;
        g.read_to_end(&mut b).ok()?;
        Loaded::parse(&b)
    }

    pub fn meta_bin_stats(&self, i: i32) -> (u64, u64, bool) {
        match self.refs.get(i as usize) {
            Some(r) if i >= 0 => (r.stats.0, r.stats.1, r.has),
            _ => (0, 0, false),
        }
    }

    /// The parts of the file that hold the records of ref i overlapping any of `regs`, in file order, as
    /// hts_itr_multi_bam puts the regions' chunks together.
    pub fn chunks(&self, i: i32, regs: &[super::regions::Region]) -> Chunks {
        let mut v: Vec<(u64, u64)> = match &self.index {
            _ if i < 0 => Vec::new(),
            Some(x) => regs.iter().filter_map(|r| x.query(i, r.beg, r.end + 1)).flatten().collect(),
            None => self.refs.get(i as usize).and_then(|r| r.first).map(|o| (o, u64::MAX)).into_iter().collect(),
        };
        v.sort_unstable();
        v.dedup_by(|b, a| {
            let joined = b.0 <= a.1 || b.0 >> 16 == a.1 >> 16;
            if joined {
                a.1 = a.1.max(b.1);
            }
            joined
        });
        Chunks { v, i: 0, started: false }
    }

    /// The sequence names of a tabix meta block.
    pub fn tbx_names(&self) -> Option<Vec<Vec<u8>>> {
        let m = &self.meta;
        if m.len() < 28 {
            return None;
        }
        let l = u32::from_le_bytes(m[24..28].try_into().unwrap()) as usize;
        if 28 + l > m.len() {
            return None;
        }
        Some(m[28..28 + l].split(|&c| c == 0).filter(|n| !n.is_empty()).map(|n| n.to_vec()).collect())
    }
}

/// The chunks of a region query, walked as hts_itr_next does.
pub struct Chunks {
    v: Vec<(u64, u64)>,
    i: usize,
    started: bool,
}

impl Chunks {
    /// Called before each record: moves the reader to the next chunk when it has read the one before to its end.
    /// Ok(false) when there are no more.
    pub fn advance(&mut self, r: &mut super::io::Reader) -> std::io::Result<bool> {
        let at = if self.started { r.tell() } else { 0 };
        while self.i < self.v.len() && at >= self.v[self.i].1 {
            self.i += 1;
        }
        let Some(&(u, _)) = self.v.get(self.i) else { return Ok(false) };
        if !self.started || at < u {
            r.seek(u)?;
            self.started = true;
        }
        Ok(true)
    }
}

/// The index path for a VCF/BCF file as htslib finds it (hts_idx_check_local): a BCF's CSI only (bcf_index_load2),
/// a VCF's CSI and then its TBI (tbx_index_load2), each as FILE.ext and then with FILE's last extension replaced.
pub fn find_index(path: &str, is_bcf: bool) -> Option<String> {
    crate::index::idx_check_local(path, if is_bcf { None } else { Some(".tbi") })
}

/// hts_idx_save_as: the index bytes BGZF-compressed.
pub fn write_index_file(path: &str, data: &[u8]) -> std::io::Result<()> {
    let f = std::fs::File::create(path)?;
    let mut w = crate::out::BgzfOut::new(Box::new(f), None, 0);
    w.write_all(data)?;
    w.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// info_value as tbx_parse1 has it: strstr for the key, then, unless the line starts with it, for ";" and the key.
    fn strstr_twice(s: &[u8], key: &[u8]) -> Option<usize> {
        let find = |hay: &[u8], needle: &[u8]| hay.windows(needle.len()).position(|w| w == needle);
        if find(s, key)? == 0 {
            return Some(key.len());
        }
        Some(find(s, &[b";", key].concat())? + 1 + key.len())
    }

    #[test]
    fn info_value_is_strstr() {
        let parts = ["END=5", "CIEND=7", "END", "DP=3", "", "END=", "XEND=1", "SVLEN=3", "END=9"];
        for n in 0..parts.len().pow(3) {
            let s = [parts[n % 9], parts[n / 9 % 9], parts[n / 81]].join(";");
            for key in ["END=", "SVLEN="] {
                assert_eq!(info_value(s.as_bytes(), key.as_bytes()), strstr_twice(s.as_bytes(), key.as_bytes()), "{s}");
            }
        }
    }

    /// Records read through the index's chunks are those a read of the whole sequence finds, whatever the regions.
    #[test]
    fn chunks_hold_every_record_of_the_regions() {
        use super::super::regions::Region;
        let mut x = 11u64;
        let mut rnd = |m: i64| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 33) as i64 % m
        };
        let ctgs = [("a", 300_000_000), ("b", 2_000_000), ("c", 30_000)];
        let mut text = String::from("##fileformat=VCFv4.2\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n");
        ctgs.iter().for_each(|(n, l)| text += &format!("##contig=<ID={n},length={l}>\n"));
        text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        for (name, len) in ctgs {
            let mut pos: Vec<i64> = (0..4000).map(|i| 1 + rnd(if i % 2 == 0 { len } else { 30_000 })).collect();
            pos.sort();
            for p in pos {
                let end = if rnd(20) == 0 { (p + rnd(len / 20)).min(len) } else { p };
                text += &format!("{name}\t{p}\t.\tA\t<DEL>\t.\t.\tEND={end}\n");
            }
        }
        let path = std::env::temp_dir().join(format!("chunks{}.vcf.gz", std::process::id()));
        let path = path.to_str().unwrap();
        let file = std::fs::File::create(path).unwrap();
        let mut w = crate::out::BgzfOut::new(Box::new(file), None, 0);
        text.as_bytes().chunks(3000).for_each(|c| w.write_all(c).and_then(|_| w.flush_block()).unwrap());
        w.finish().unwrap();
        for shift in [0, 10, 14] {
            let l = Loaded::parse(&build_index(path, shift, 0).unwrap()).unwrap();
            let whole = Loaded { index: None, refs: Loaded::parse(&build_index(path, shift, 0).unwrap()).unwrap().refs, ..Default::default() };
            let mut r = Reader::open(path).ok().unwrap();
            let mut far = 0;
            for i in 0..150 {
                let t = rnd(3);
                let mut regs: Vec<Region> = (0..[1, 1, 3, 20][i % 4])
                    .map(|_| {
                        let beg = rnd([ctgs[t as usize].1, 30_000][i % 2]);
                        Region { beg, end: beg + [0, 50, 40_000, i64::from(u32::MAX)][rnd(4) as usize] }
                    })
                    .collect();
                regs.sort_by_key(|g| g.beg);
                let mut read = |l: &Loaded| {
                    let (mut ch, mut rec, mut v, mut n) = (l.chunks(t as i32, &regs), Record::default(), Vec::new(), 0);
                    // asking twice before a read changes nothing
                    while ch.advance(&mut r).unwrap() && ch.advance(&mut r).unwrap() && r.read(&mut rec).unwrap() {
                        n += 1;
                        if rec.rid == t as i32 && regs.iter().any(|g| rec.pos <= g.end && rec.pos + rec.rlen > g.beg) {
                            v.push((rec.pos, rec.rlen));
                        }
                    }
                    (v, n)
                };
                let ((a, na), (b, nb)) = (read(&l), read(&whole));
                assert!(a == b, "min_shift {shift}, sequence {t}, {regs:?}: {} records for {}", a.len(), b.len());
                far += usize::from(na * 4 < nb);
            }
            assert!(far > 30, "{far} of 150 queries read less than a quarter");
        }
        std::fs::remove_file(path).unwrap();
    }
}
