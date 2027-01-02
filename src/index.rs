//! htslib's binning index (hts.c): building (hts_idx_push / hts_idx_finish, incl. khash bin order),
//! the BAI writer (idx_save_core) and the search for a file's index. idxload.rs reads an index and queries it.
//!
//! findings/noodles-bai-bin-order.md: noodles' indexer writes bins in descending id order, htslib
//! in khash bucket order, so the builder and writer are ported rather than taken from noodles.

use crate::bam::reg2bin;
use crate::khash::KHash;

/// min_shift and n_lvls of a BAI; a CSI has its own.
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
pub fn bin_first(l: i32) -> u32 {
    (((1u32 << ((l << 1) + l)) - 1) / 7) as u32
}
#[inline]
pub fn bin_parent(b: u32) -> u32 {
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

/// Why hts_idx_push refuses a record, with what htslib's message names.
pub enum PushErr {
    /// hts_idx_check_range: begin and end.
    Range(i64, i64),
    /// The record's reference and the one before it.
    NoCoorNotAtEnd(i32, i32),
    NotContinuous,
    /// Reference, the position before it and its own.
    Unsorted(i32, i64, i64),
    /// Reference, end and begin.
    BadEnd(i32, i64, i64),
}

impl PushErr {
    /// htslib's message for an index of format `fmt` (idx_format_name: "bai", "csi", "tbi").
    pub fn message(&self, fmt: &str) -> String {
        match *self {
            PushErr::Range(beg, end) if fmt == "csi" => format!(
                "[E::hts_idx_check_range] Region {beg}..{end} cannot be stored in a csi index with these parameters. Please use a larger min_shift or depth"
            ),
            PushErr::Range(beg, end) => {
                format!("[E::hts_idx_check_range] Region {beg}..{end} cannot be stored in a {fmt} index. Try using a csi index")
            }
            PushErr::NoCoorNotAtEnd(tid, last) => {
                format!("[E::hts_idx_push] NO_COOR reads not in a single block at the end {tid} {last}")
            }
            PushErr::NotContinuous => "[E::hts_idx_push] Chromosome blocks not continuous".to_string(),
            PushErr::Unsorted(tid, last, beg) => {
                format!("[E::hts_idx_push] Unsorted positions on sequence #{}: {} followed by {}", tid + 1, last + 1, beg + 1)
            }
            PushErr::BadEnd(tid, end, beg) => {
                format!("[E::hts_idx_push] Invalid record on sequence #{}: end {end} < begin {}", tid + 1, beg + 1)
            }
        }
    }

    pub fn log(&self, fmt: &str) {
        hts_err!("{}", self.message(fmt));
    }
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
            return Err(PushErr::Range(beg, end));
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
                return Err(PushErr::NoCoorNotAtEnd(tid, self.z.last_tid));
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
                    let bot = bin_bot(key, N_LVLS);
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
pub fn bin_level(bin: u32) -> i32 {
    let mut l = 0;
    let mut b = bin;
    while b > 0 {
        l += 1;
        b = bin_parent(b);
    }
    l
}

/// hts_bin_bot: the leftmost bin of the lowest level under `bin`, counted from that level's first.
#[inline]
pub fn bin_bot(bin: u32, n_lvls: i32) -> u32 {
    let l = bin_level(bin);
    (bin - bin_first(l)) << ((n_lvls - l) * 3)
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
