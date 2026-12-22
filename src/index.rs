//! htslib's binning index (hts.c): building (hts_idx_push / hts_idx_finish, incl. khash bin order),
//! the BAI writer (idx_save_core), and region queries (hts_itr_query / hts_itr_next) over a BAI
//! read with noodles-bam.
//!
//! findings/noodles-bai-bin-order.md: noodles' indexer writes bins in descending id order, htslib
//! in khash bucket order, so the builder and writer are ported rather than taken from noodles.

use crate::bam::reg2bin;
use crate::khash::KHash;

pub const MIN_SHIFT: i32 = 14;
pub const N_LVLS: i32 = 5;
pub const N_BINS: u32 = ((1 << (3 * N_LVLS + 3)) - 1) / 7;
pub const META_BIN: u32 = N_BINS + 1;
const HTS_MIN_MARKER_DIST: u64 = 0x10000;

#[derive(Default)]
pub struct Bins {
    pub list: Vec<(u64, u64)>,
    pub loff: u64,
}

pub type Bidx = KHash<Bins>;

#[derive(Default)]
struct Lidx {
    offset: Vec<u64>,
    n: i64,
}

struct Z {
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

pub struct IdxBuilder {
    bidx: Vec<Option<Bidx>>,
    lidx: Vec<Lidx>,
    n: usize,
    n_no_coor: u64,
    z: Z,
}

#[inline]
fn bin_first(l: i32) -> u32 {
    (((1u32 << ((l << 1) + l)) - 1) / 7) as u32
}
#[inline]
fn bin_parent(b: u32) -> u32 {
    (b - 1) >> 3
}
#[inline]
pub fn bin_maxpos() -> i64 {
    1i64 << (MIN_SHIFT + N_LVLS * 3)
}

fn insert_to_b(b: &mut Bidx, bin: u32, beg: u64, end: u64) {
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

pub enum PushErr {
    Range,
    NoCoorNotAtEnd,
    NotContinuous,
    Unsorted(i32, i64, i64),
    BadEnd,
}

impl IdxBuilder {
    /// hts_idx_init(n, HTS_FMT_BAI, offset0, 14, 5)
    pub fn new(n: usize, offset0: u64) -> Self {
        let mut bidx = Vec::with_capacity(n);
        bidx.resize_with(n, || None);
        let mut lidx = Vec::with_capacity(n);
        lidx.resize_with(n, Lidx::default);
        IdxBuilder {
            bidx,
            lidx,
            n,
            n_no_coor: 0,
            z: Z {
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
            },
        }
    }

    fn bidx_mut(&mut self, tid: i32) -> &mut Bidx {
        self.bidx[tid as usize].get_or_insert_with(KHash::new)
    }

    /// hts_idx_push
    pub fn push(&mut self, tid: i32, mut beg: i64, mut end: i64, offset: u64, is_mapped: bool) -> Result<(), PushErr> {
        if tid < 0 {
            beg = -1;
            end = 0;
        }
        let maxpos = bin_maxpos();
        if !(tid < 0 || (beg <= maxpos && end <= maxpos)) {
            return Err(PushErr::Range);
        }
        if tid >= 0 && tid as usize >= self.bidx.len() {
            self.bidx.resize_with(tid as usize + 1, || None);
            self.lidx.resize_with(tid as usize + 1, Lidx::default);
        }
        if (self.n as i64) < tid as i64 + 1 {
            self.n = tid as usize + 1;
        }
        if self.z.finished {
            return Ok(());
        }
        if self.z.last_tid != tid || (self.z.last_tid >= 0 && tid < 0) {
            if tid >= 0 && self.n_no_coor != 0 {
                return Err(PushErr::NoCoorNotAtEnd);
            }
            if tid >= 0 && self.bidx[tid as usize].is_some() {
                return Err(PushErr::NotContinuous);
            }
            self.z.last_tid = tid;
            self.z.last_bin = 0xffff_ffff;
        } else if tid >= 0 && self.z.last_coor > beg {
            return Err(PushErr::Unsorted(tid, self.z.last_coor, beg));
        }
        if end < beg {
            return Err(PushErr::BadEnd);
        }
        if tid >= 0 {
            self.bidx_mut(tid);
            if beg < 0 {
                beg = 0;
            }
            if end <= 0 {
                end = 1;
            }
            let lo = self.z.last_off;
            insert_to_l(&mut self.lidx[tid as usize], beg, end, lo, MIN_SHIFT);
        } else {
            self.n_no_coor += 1;
        }
        let bin = reg2bin(beg, end, MIN_SHIFT, N_LVLS);
        if self.z.last_bin as i32 != bin {
            if self.z.save_bin != 0xffff_ffff {
                let (st, sb, so, lo) = (self.z.save_tid, self.z.save_bin, self.z.save_off, self.z.last_off);
                insert_to_b(self.bidx_mut(st), sb, so, lo);
            }
            if self.z.last_bin == 0xffff_ffff && self.z.save_bin != 0xffff_ffff {
                self.z.off_end = self.z.last_off;
                let (st, ob, oe, nm, nu) = (self.z.save_tid, self.z.off_beg, self.z.off_end, self.z.n_mapped, self.z.n_unmapped);
                let b = self.bidx_mut(st);
                insert_to_b(b, META_BIN, ob, oe);
                insert_to_b(b, META_BIN, nm, nu);
                self.z.n_mapped = 0;
                self.z.n_unmapped = 0;
                self.z.off_beg = self.z.off_end;
            }
            self.z.save_off = self.z.last_off;
            self.z.save_bin = bin as u32;
            self.z.last_bin = bin as u32;
            self.z.save_tid = tid;
        }
        if is_mapped {
            self.z.n_mapped += 1;
        } else {
            self.z.n_unmapped += 1;
        }
        self.z.last_off = offset;
        self.z.last_coor = beg;
        Ok(())
    }

    /// hts_idx_finish (BAI: update_loff keeps the linear index).
    pub fn finish(&mut self, final_offset: u64) {
        if self.z.finished {
            return;
        }
        if self.z.save_tid >= 0 {
            let (st, sb, so, ob, nm, nu) =
                (self.z.save_tid, self.z.save_bin, self.z.save_off, self.z.off_beg, self.z.n_mapped, self.z.n_unmapped);
            let b = self.bidx_mut(st);
            insert_to_b(b, sb, so, final_offset);
            insert_to_b(b, META_BIN, ob, final_offset);
            insert_to_b(b, META_BIN, nm, nu);
        }
        for i in 0..self.n {
            self.update_loff(i);
            self.compress_binning(i);
        }
        self.z.finished = true;
    }

    fn update_loff(&mut self, i: usize) {
        let lidx = &mut self.lidx[i];
        let n = lidx.n;
        let mut l = n - 2;
        while l >= 0 {
            if lidx.offset[l as usize] == u64::MAX {
                lidx.offset[l as usize] = lidx.offset[l as usize + 1];
            }
            l -= 1;
        }
        let Some(bidx) = self.bidx[i].as_mut() else { return };
        for k in 0..bidx.n_buckets {
            if bidx.exists(k) {
                let key = bidx.keys[k as usize];
                bidx.vals[k as usize].loff = if key < N_BINS {
                    let bot = bin_bot(key);
                    if (bot as i64) < lidx.n { lidx.offset[bot as usize] } else { 0 }
                } else {
                    0
                };
            }
        }
    }

    fn compress_binning(&mut self, i: usize) {
        let Some(bidx) = self.bidx[i].as_mut() else { return };
        for l in (1..=N_LVLS).rev() {
            let start = bin_first(l);
            for k in 0..bidx.n_buckets {
                if !bidx.exists(k) {
                    continue;
                }
                let key = bidx.keys[k as usize];
                if key >= N_BINS || key < start {
                    continue;
                }
                {
                    let p = &mut bidx.vals[k as usize];
                    if l < N_LVLS && p.list.len() > 1 {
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
            if !bidx.exists(k) || bidx.keys[k as usize] >= N_BINS {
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

    /// hts_idx_save_as(..., HTS_FMT_BAI): uncompressed BAI bytes, bins in khash bucket order
    /// (findings/noodles-bai-bin-order.md).
    pub fn bai_bytes(&self) -> Vec<u8> {
        let mut o = Vec::new();
        o.extend_from_slice(b"BAI\x01");
        o.extend_from_slice(&(self.n as i32).to_le_bytes());
        for i in 0..self.n {
            match self.bidx.get(i).and_then(|b| b.as_ref()) {
                Some(b) => {
                    o.extend_from_slice(&(b.size as i32).to_le_bytes());
                    for k in 0..b.n_buckets {
                        if !b.exists(k) {
                            continue;
                        }
                        let p = &b.vals[k as usize];
                        o.extend_from_slice(&b.keys[k as usize].to_le_bytes());
                        o.extend_from_slice(&(p.list.len() as i32).to_le_bytes());
                        for &(u, v) in &p.list {
                            o.extend_from_slice(&u.to_le_bytes());
                            o.extend_from_slice(&v.to_le_bytes());
                        }
                    }
                }
                None => o.extend_from_slice(&0i32.to_le_bytes()),
            }
            let l = &self.lidx[i];
            o.extend_from_slice(&(l.n as i32).to_le_bytes());
            for j in 0..l.n.max(0) as usize {
                o.extend_from_slice(&l.offset[j].to_le_bytes());
            }
        }
        o.extend_from_slice(&self.n_no_coor.to_le_bytes());
        o
    }
}

#[inline]
fn bin_level(bin: u32) -> i32 {
    let mut l = 0;
    let mut b = bin;
    while b > 0 {
        l += 1;
        b = bin_parent(b);
    }
    l
}

#[inline]
fn bin_bot(bin: u32) -> u32 {
    let l = bin_level(bin);
    (bin - bin_first(l)) << ((N_LVLS - l) * 3)
}

/// hts_idx_check_local's search for a local file's index, the first name that stat finds: FN.csi, then FN with its
/// last '.' and what follows replaced by .csi, then the same two with `ext` (".bai" for BAM and SAM, ".tbi" for VCF;
/// none for the CSI of bcf_index_load). The '.' is the last of the whole name, even in a directory, but not its first
/// byte.
pub fn idx_check_local(fname: &str, ext: Option<&str>) -> Option<String> {
    let dot = fname.rfind('.').filter(|&i| i > 0);
    for e in std::iter::once(".csi").chain(ext) {
        let whole = format!("{fname}{e}");
        if std::fs::metadata(&whole).is_ok() {
            return Some(whole);
        }
        if let Some(i) = dot {
            let cut = format!("{}{e}", &fname[..i]);
            if std::fs::metadata(&cut).is_ok() {
                return Some(cut);
            }
        }
    }
    None
}

/// hts_idx_load3's check before it reads an index it was given or found with HTS_IDX_SAVE_REMOTE (sam_index_load*,
/// tbx_index_load2, bcf_index_load2; not vcf_hdr_read's silent lookup, and never a CRAM's .crai): when the index's
/// mtime, in whole seconds, is before the data file's, "[W::hts_idx_load3] The index file is older than the data file:
/// INDEX". Nothing when either cannot be stat'ed (standard input, a missing file).
pub fn idx_stale_check(fname: &str, fnidx: &str) {
    if idx_older(fname, fnidx) {
        hts_warn!("[W::hts_idx_load3] The index file is older than the data file: {fnidx}");
    }
}

/// hts_idx_load3's test: both stat, and the index's st_mtime (whole seconds) is before the file's.
fn idx_older(fname: &str, fnidx: &str) -> bool {
    use std::os::unix::fs::MetadataExt;
    match (std::fs::metadata(fname), std::fs::metadata(fnidx)) {
        (Ok(m), Ok(i)) => i.mtime() < m.mtime(),
        _ => false,
    }
}

/// A loaded BAI, as hts_idx_load keeps it.
pub struct Index {
    pub refs: Vec<RefIdx>,
    pub n_no_coor: u64,
}

pub struct RefIdx {
    /// bin id -> chunks; the meta bin is kept separately.
    pub bins: std::collections::HashMap<u32, Vec<(u64, u64)>>,
    /// (off_beg, off_end), (n_mapped, n_unmapped) of the pseudo-bin.
    pub meta: Option<[(u64, u64); 2]>,
    pub linear: Vec<u64>,
    pub n_bins_total: usize,
}

impl Index {
    /// Loads `<bam>.bai` (or `<bam minus .bam>.bai`) with noodles-bam.
    pub fn load_for(bam_path: &str) -> Option<Index> {
        let mut cands = vec![format!("{bam_path}.bai")];
        if let Some(stem) = bam_path.strip_suffix(".bam") {
            cands.push(format!("{stem}.bai"));
        }
        for c in cands {
            if std::path::Path::new(&c).exists() {
                return Self::load(&c);
            }
        }
        None
    }

    /// sam_index_load: load_for, with htslib's error when no index file is found (idx_find_and_load), and
    /// hts_idx_load3's warning when the one it finds is older than the file.
    pub fn load_for_logged(path: &str) -> Option<Index> {
        hts_info!("[I::hts_idx_check_local] Using alignment file '{path}'");
        let found = if path == "-" { None } else { idx_check_local(path, Some(".bai")) };
        let Some(fnidx) = found else {
            hts_err!("[E::idx_find_and_load] Could not retrieve index file for '{path}'");
            return None;
        };
        idx_stale_check(path, &fnidx);
        // the BAI htslib found; for a CSI (which this port does not read) a BAI beside it, as before
        if fnidx.ends_with(".bai") { Self::load(&fnidx) } else { Self::load_for(path) }
    }

    /// sam_index_load2 with the index named: hts_idx_load3's warning when it is older than the file, then load.
    pub fn load_named(path: &str, fnidx: &str) -> Option<Index> {
        idx_stale_check(path, fnidx);
        Self::load(fnidx)
    }

    pub fn load(path: &str) -> Option<Index> {
        let idx = noodles_bam::bai::fs::read(path).ok()?;
        use noodles_csi::binning_index::{BinningIndex, ReferenceSequence as _};
        let mut refs = Vec::new();
        for rs in idx.reference_sequences() {
            let mut bins = std::collections::HashMap::new();
            for (id, bin) in rs.bins() {
                let chunks = bin.chunks().iter().map(|c| (u64::from(c.start()), u64::from(c.end()))).collect();
                bins.insert(*id as u32, chunks);
            }
            let meta = rs.metadata().map(|m| {
                [
                    (u64::from(m.start_position()), u64::from(m.end_position())),
                    (m.mapped_record_count(), m.unmapped_record_count()),
                ]
            });
            let linear = rs.index().iter().map(|&v| u64::from(v)).collect();
            let n_bins_total = bins.len() + meta.is_some() as usize;
            refs.push(RefIdx { bins, meta, linear, n_bins_total });
        }
        let n_no_coor = idx.unplaced_unmapped_record_count().unwrap_or(0);
        Some(Index { refs, n_no_coor })
    }

    /// hts_idx_get_stat
    pub fn stat(&self, tid: usize) -> (u64, u64) {
        match self.refs.get(tid).and_then(|r| r.meta) {
            Some(m) => m[1],
            None => (0, 0),
        }
    }

    /// hts_itr_off(idx, HTS_IDX_NOCOOR): u64::MAX when there is nothing to read.
    pub fn nocoor_off(&self) -> u64 {
        let mut off0 = u64::MAX;
        for r in &self.refs {
            if let Some(m) = r.meta
                && (off0 == u64::MAX || off0 < m[0].1)
            {
                off0 = m[0].1;
            }
        }
        if off0 == u64::MAX && self.n_no_coor != 0 {
            off0 = 0;
        }
        off0
    }

    /// The chunk list of hts_itr_query for tid:[beg,end); None means "finished" (no chunks).
    pub fn query(&self, tid: i32, mut beg: i64, end: i64) -> Option<Vec<(u64, u64)>> {
        let r = self.refs.get(tid as usize)?;
        if beg < 0 {
            beg = 0;
        }
        let unmapped = match r.meta {
            Some(m) => m[1].1 != 0,
            None => true,
        };
        if r.n_bins_total == 0 {
            return None;
        }
        let idx_maxpos = bin_maxpos();
        if beg >= idx_maxpos {
            return None;
        }
        let get = |b: u32| -> Option<&Vec<(u64, u64)>> { r.bins.get(&b) };
        // loff of a bin: the linear index entry at its bottom-left (update_loff).
        let loff = |b: u32| -> u64 {
            let bot = bin_bot(b) as usize;
            if bot < r.linear.len() { r.linear[bot] } else { 0 }
        };
        let rel_off = (beg >> MIN_SHIFT) as u32;
        let mut bin = bin_first(N_LVLS) + rel_off;
        loop {
            if get(bin).is_some() {
                break;
            }
            let first = (bin_parent(bin) << 3) + 1;
            if bin > first {
                bin -= 1;
            } else {
                bin = bin_parent(bin);
            }
            if bin == 0 {
                break;
            }
        }
        let found = get(bin).is_some();
        let mut min_off = if found { loff(bin) } else { 0 };
        if (rel_off as usize) < r.linear.len() {
            if min_off < r.linear[rel_off as usize] {
                min_off = r.linear[rel_off as usize];
            }
            if unmapped {
                let mut tmp_off: i64 = rel_off as i64 - 1;
                while tmp_off >= 0 {
                    if r.linear[tmp_off as usize] < min_off {
                        min_off = r.linear[tmp_off as usize];
                        break;
                    }
                    tmp_off -= 1;
                }
                if found && (min_off < loff(bin) || tmp_off < 0) {
                    min_off = loff(bin);
                }
            }
        } else if unmapped && found {
            min_off = loff(bin);
        }
        let max_off: u64 = if end <= idx_maxpos {
            let mut b = bin_first(N_LVLS) as i64 + ((end - 1) >> MIN_SHIFT) + 1;
            if b >= N_BINS as i64 {
                b = 0;
            }
            let mut b = b as u32;
            loop {
                while b % 8 == 1 {
                    b = bin_parent(b);
                }
                if b == 0 {
                    break u64::MAX;
                }
                if let Some(c) = get(b)
                    && !c.is_empty()
                {
                    break c[0].0;
                }
                b += 1;
            }
        } else {
            u64::MAX
        };
        // reg2bins: every existing bin overlapping [beg, end).
        let mut off: Vec<(u64, u64)> = Vec::new();
        let s0 = MIN_SHIFT + (N_LVLS << 1) + N_LVLS;
        let mut e = end;
        if e >= 1i64 << s0 {
            e = 1i64 << s0;
        }
        if beg < e {
            let e1 = e - 1;
            let mut s = s0;
            for l in 0..=N_LVLS {
                let t = bin_first(l) as i64;
                for b in (t + (beg >> s))..=(t + (e1 >> s)) {
                    if let Some(c) = get(b as u32) {
                        for &(u, v) in c {
                            if v > min_off && u < max_off {
                                off.push((u.max(min_off), v.min(max_off)));
                            }
                        }
                    }
                }
                s -= 3;
            }
        }
        if off.is_empty() {
            return None;
        }
        off.sort();
        let mut l = 0;
        for i in 1..off.len() {
            if off[l].1 < off[i].1 {
                l += 1;
                off[l] = off[i];
            }
        }
        off.truncate(l + 1);
        for i in 1..off.len() {
            if off[i - 1].1 >= off[i].0 {
                off[i - 1].1 = off[i].0;
            }
        }
        let mut l = 0;
        for i in 1..off.len() {
            if off[l].1 >> 16 == off[i].0 >> 16 {
                off[l].1 = off[i].1;
            } else {
                l += 1;
                off[l] = off[i];
            }
        }
        off.truncate(l + 1);
        Some(off)
    }
}

#[cfg(test)]
mod idx_lookup_tests {
    use super::{idx_check_local, idx_older};
    use std::time::{Duration, SystemTime};

    fn touch(p: &std::path::Path, t: SystemTime) {
        let f = std::fs::OpenOptions::new().create(true).truncate(false).write(true).open(p).unwrap();
        f.set_modified(t).unwrap();
    }

    /// hts_idx_check_local (hts.c): FILE.csi, FILE's last extension replaced by .csi, then FILE.bai/.tbi and the
    /// replaced one; a BCF's CSI has no second extension to try. Each name is created in turn, from the last tried to
    /// the first, and the newest one created must win.
    #[test]
    fn check_local_order() {
        let d = std::env::temp_dir().join(format!("samtools-rs-idxlookup-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let now = SystemTime::now();
        let bam = d.join("a.bam");
        touch(&bam, now);
        let b = bam.to_str().unwrap();
        assert_eq!(idx_check_local(b, Some(".bai")), None);
        for n in ["a.bai", "a.bam.bai", "a.csi", "a.bam.csi"] {
            touch(&d.join(n), now);
            assert_eq!(idx_check_local(b, Some(".bai")).as_deref(), d.join(n).to_str());
        }
        let vcf = d.join("v.vcf.gz");
        touch(&vcf, now);
        let v = vcf.to_str().unwrap();
        for n in ["v.vcf.tbi", "v.vcf.gz.tbi", "v.vcf.csi", "v.vcf.gz.csi"] {
            touch(&d.join(n), now);
            assert_eq!(idx_check_local(v, Some(".tbi")).as_deref(), d.join(n).to_str());
        }
        let bcf = d.join("y.bcf");
        touch(&bcf, now);
        touch(&d.join("y.bcf.tbi"), now);
        assert_eq!(idx_check_local(bcf.to_str().unwrap(), None), None);
        touch(&d.join("y.csi"), now);
        assert_eq!(idx_check_local(bcf.to_str().unwrap(), None).as_deref(), d.join("y.csi").to_str());
        // the last '.' of the whole name, even in a directory; never the first byte
        assert_eq!(idx_check_local(".nodot", None), None);
        let _ = std::fs::remove_dir_all(&d);
    }

    /// hts_idx_load3 compares st_mtime in whole seconds: older by a second warns, the same second or newer does not,
    /// and a file that cannot be stat'ed is not checked.
    #[test]
    fn older_in_whole_seconds() {
        let d = std::env::temp_dir().join(format!("samtools-rs-idxolder-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let t = SystemTime::UNIX_EPOCH + Duration::from_secs(1_800_000_000);
        let (f, i) = (d.join("x.bam"), d.join("x.bam.bai"));
        let (fs, is) = (f.to_str().unwrap(), i.to_str().unwrap());
        touch(&f, t + Duration::from_millis(900));
        touch(&i, t);
        assert!(!idx_older(fs, is), "same second");
        touch(&f, t + Duration::from_secs(1));
        assert!(idx_older(fs, is), "a second older");
        touch(&i, t + Duration::from_secs(2));
        assert!(!idx_older(fs, is), "newer");
        assert!(!idx_older("-", is), "standard input");
        assert!(!idx_older(fs, d.join("none.bai").to_str().unwrap()), "no index");
        let _ = std::fs::remove_dir_all(&d);
    }
}
