//! A BAM's or BGZF SAM's index read back (hts.c idx_read: BAI or CSI) and region queries over it (hts_itr_query).

use crate::index::{MIN_SHIFT, N_LVLS, bin_bot, bin_first, bin_level, bin_parent, idx_check_local, idx_stale_check};

/// A loaded BAI or CSI, as hts_idx_load keeps it.
pub struct Index {
    min_shift: i32,
    n_lvls: i32,
    pub refs: Vec<RefIdx>,
    pub n_no_coor: u64,
}

#[derive(Default)]
pub struct RefIdx {
    /// bin id -> its offset and chunks; the meta bin is kept separately.
    bins: std::collections::HashMap<u32, BinChunks>,
    /// The pseudo-bin's chunks: (off_beg, off_end), (n_mapped, n_unmapped).
    meta: Option<Vec<(u64, u64)>>,
    /// The linear index; a CSI has none.
    linear: Vec<u64>,
}

struct BinChunks {
    /// Where the first record overlapping the bin's left end starts: stored in a CSI, from the linear index in a BAI.
    loff: u64,
    chunks: Vec<(u64, u64)>,
}

/// The bytes of an index file as idx_read's bgzf_read gives them: BGZF, gzip or plain, whatever the name says.
enum IdxBytes {
    Bgzf(Box<crate::hts::Bgzf>),
    Mem(Vec<u8>, usize),
}

impl IdxBytes {
    fn open(path: &str) -> std::io::Result<IdxBytes> {
        use std::io::Read;
        let mut f = std::fs::File::open(path)?;
        let mut head = Vec::new();
        (&mut f).take(18).read_to_end(&mut head)?;
        if head.len() == 18 && head[..4] == [0x1f, 0x8b, 8, 4] && head[12..16] == *b"BC\x02\0" {
            return Ok(IdxBytes::Bgzf(Box::new(crate::hts::Bgzf::new(crate::hts::open_src(path)?, 0))));
        }
        let gz = head.starts_with(&[0x1f, 0x8b]);
        let mut r = head.as_slice().chain(f);
        let mut d = Vec::new();
        if gz {
            // what can be read of a damaged file; the parser misses the rest
            let _ = crate::textin::Gunzip::new(r)?.read_to_end(&mut d);
        } else {
            r.read_to_end(&mut d)?;
        }
        Ok(IdxBytes::Mem(d, 0))
    }

    fn fill(&mut self, buf: &mut [u8]) -> Option<()> {
        match self {
            IdxBytes::Bgzf(b) => (b.read_full(buf).ok()? == buf.len()).then_some(()),
            IdxBytes::Mem(d, p) => {
                buf.copy_from_slice(d.get(*p..*p + buf.len())?);
                *p += buf.len();
                Some(())
            }
        }
    }

    fn u32(&mut self) -> Option<u32> {
        let mut b = [0; 4];
        self.fill(&mut b)?;
        Some(u32::from_le_bytes(b))
    }

    /// An int32_t count, None when it is negative.
    fn count(&mut self) -> Option<usize> {
        i32::try_from(self.u32()?).ok().map(|n| n as usize)
    }

    fn u64(&mut self) -> Option<u64> {
        let mut b = [0; 8];
        self.fill(&mut b)?;
        Some(u64::from_le_bytes(b))
    }

    /// `n` bytes, read in pieces so that a damaged count takes no more memory than the file has data.
    fn bytes(&mut self, n: usize) -> Option<Vec<u8>> {
        let mut v = Vec::new();
        while v.len() < n {
            let at = v.len();
            v.resize(n.min(at + (1 << 20)), 0);
            self.fill(&mut v[at..])?;
        }
        Some(v)
    }

    fn u64s(&mut self, n: usize) -> Option<Vec<u64>> {
        Some(self.bytes(n.checked_mul(8)?)?.chunks_exact(8).map(|b| u64::from_le_bytes(b.try_into().unwrap())).collect())
    }
}

impl RefIdx {
    /// idx_read_core's repair of a linear index (zeros after the first entry that is set take the next one; older
    /// samtools and tabix left them) and update_loff: each bin's offset is the entry at its bottom left.
    fn fill_linear(&mut self, n_lvls: i32, n_bins: u32) {
        let l = &mut self.linear;
        let first = l.iter().position(|&o| o != 0).unwrap_or(l.len());
        for j in (first + 1..l.len()).rev() {
            if l[j - 1] == 0 {
                l[j - 1] = l[j];
            }
        }
        for j in (1..l.len()).rev() {
            if l[j - 1] == u64::MAX {
                l[j - 1] = l[j];
            }
        }
        for (&bin, b) in self.bins.iter_mut() {
            b.loff = if bin < n_bins { l.get(bin_bot(bin, n_lvls) as usize).copied().unwrap_or(0) } else { 0 };
        }
    }
}

/// A reference of an index read elsewhere (vcf/csi.rs reads CSI and TBI with their meta block).
#[derive(Default)]
pub struct RefParts {
    /// (bin, its offset in a CSI, its chunks), without the meta bin
    pub bins: Vec<(u32, u64, Vec<(u64, u64)>)>,
    pub meta: Option<Vec<(u64, u64)>>,
    /// A TBI's linear index.
    pub linear: Option<Vec<u64>>,
}

impl Index {
    /// An index from its parts; None when its bins are not ones this can number (see `read`).
    pub fn from_parts(min_shift: i32, n_lvls: i32, refs: Vec<RefParts>) -> Option<Index> {
        if !Self::shape_ok(min_shift, n_lvls) {
            return None;
        }
        let refs = refs.into_iter().map(|p| {
            let bins = p.bins.into_iter().map(|(b, loff, chunks)| (b, BinChunks { loff, chunks })).collect();
            let mut r = RefIdx { bins, meta: p.meta, linear: Vec::new() };
            if let Some(l) = p.linear {
                r.linear = l;
                r.fill_linear(n_lvls, bin_first(n_lvls + 1));
            }
            r
        });
        Some(Index { min_shift, n_lvls, refs: refs.collect(), n_no_coor: 0 })
    }

    /// More levels overflow the C's int bin numbers, and more bits its positions: no such index is written.
    fn shape_ok(min_shift: i32, n_lvls: i32) -> bool {
        (0..=9).contains(&n_lvls) && (0..=62 - 3 * n_lvls).contains(&min_shift)
    }

    /// sam_index_load: the index hts_idx_check_local finds, or htslib's error when there is none (idx_find_and_load).
    pub fn load_for_logged(path: &str) -> Option<Index> {
        Self::load_for(path).ok()
    }

    /// The same, with the errno a failure leaves: ENOENT when there is no index.
    pub fn load_for(path: &str) -> Result<Index, i32> {
        hts_info!("[I::hts_idx_check_local] Using alignment file '{path}'");
        let found = if path == "-" { None } else { idx_check_local(path, Some(".bai")) };
        let Some(fnidx) = found else {
            hts_err!("[E::idx_find_and_load] Could not retrieve index file for '{path}'");
            return Err(crate::hts::ENOENT);
        };
        Self::load3(path, &fnidx)
    }

    /// sam_index_load2 with the index named.
    pub fn load_named(path: &str, fnidx: &str) -> Option<Index> {
        Self::load3(path, fnidx).ok()
    }

    /// hts_idx_load3 with the index named: its warning when the index is older than the file, then idx_read, and its
    /// error when that fails. The reason after the name is errno, which htslib sets when the file cannot be opened
    /// and when it is no index; for an index cut short it is whatever errno was left, here EINVAL as for a damaged
    /// CRAM header (htslib#2240).
    fn load3(path: &str, fnidx: &str) -> Result<Index, i32> {
        idx_stale_check(path, fnidx);
        let idx = match IdxBytes::open(fnidx) {
            Ok(mut b) => Self::read(&mut b).ok_or(crate::hts::EINVAL),
            Err(e) => Err(e.raw_os_error().unwrap_or(crate::hts::EINVAL)),
        };
        idx.inspect_err(|&e| hts_err!("[E::hts_idx_load3] Could not load local index file '{fnidx}' : {}", crate::hts::strerror_text(e)))
    }

    /// idx_read and idx_read_core: the first four bytes tell a CSI from a BAI, not the name.
    fn read(b: &mut IdxBytes) -> Option<Index> {
        let mut magic = [0; 4];
        b.fill(&mut magic)?;
        let csi = match &magic {
            b"CSI\x01" => true,
            b"BAI\x01" => false,
            _ => return None,
        };
        let (mut min_shift, mut n_lvls) = (MIN_SHIFT, N_LVLS);
        if csi {
            (min_shift, n_lvls) = (b.u32()? as i32, b.u32()? as i32);
            let l_meta = b.u32()?;
            b.bytes(l_meta as usize)?;
            if !Self::shape_ok(min_shift, n_lvls) {
                return None;
            }
        }
        let n_bins = bin_first(n_lvls + 1);
        let n_ref = b.count()?;
        let mut refs = Vec::new();
        for _ in 0..n_ref {
            let mut r = RefIdx::default();
            for _ in 0..b.count()? {
                let bin = b.u32()?;
                let loff = if csi { b.u64()? } else { 0 };
                let n = b.count()?;
                let v = b.u64s(n.checked_mul(2)?)?;
                let chunks: Vec<(u64, u64)> = v.chunks_exact(2).map(|c| (c[0], c[1])).collect();
                let twice = if bin == n_bins + 1 {
                    r.meta.replace(chunks).is_some()
                } else {
                    r.bins.insert(bin, BinChunks { loff, chunks }).is_some()
                };
                if twice {
                    return None;
                }
            }
            if !csi {
                let n = b.count()?;
                r.linear = b.u64s(n)?;
                r.fill_linear(n_lvls, n_bins);
            }
            refs.push(r);
        }
        let n_no_coor = b.u64().unwrap_or(0);
        Some(Index { min_shift, n_lvls, refs, n_no_coor })
    }

    /// hts_idx_get_stat
    pub fn stat(&self, tid: usize) -> (u64, u64) {
        self.refs.get(tid).and_then(|r| r.meta.as_ref()?.get(1).copied()).unwrap_or((0, 0))
    }

    /// hts_itr_off(idx, HTS_IDX_START): u64::MAX when there is nothing to read.
    pub fn start_off(&self) -> u64 {
        let first = self.refs.iter().filter_map(|r| r.meta.as_ref()?.first()).map(|c| c.0).min();
        first.unwrap_or(if self.n_no_coor != 0 { 0 } else { u64::MAX })
    }

    /// hts_itr_off(idx, HTS_IDX_NOCOOR): u64::MAX when there is nothing to read.
    pub fn nocoor_off(&self) -> u64 {
        let last = self.refs.iter().filter_map(|r| r.meta.as_ref()?.first()).map(|c| c.1).max();
        last.unwrap_or(if self.n_no_coor != 0 { 0 } else { u64::MAX })
    }

    /// The chunk list of hts_itr_query for tid:[beg,end); None means "finished" (no chunks).
    pub fn query(&self, tid: i32, mut beg: i64, end: i64) -> Option<Vec<(u64, u64)>> {
        let r = self.refs.get(tid as usize)?;
        if beg < 0 {
            beg = 0;
        }
        let unmapped = r.meta.as_ref().and_then(|m| m.get(1)).is_none_or(|m| m.1 != 0);
        if r.bins.is_empty() && r.meta.is_none() {
            return None;
        }
        let (min_shift, n_lvls) = (self.min_shift, self.n_lvls);
        let idx_maxpos = 1i64 << (min_shift + 3 * n_lvls);
        if beg >= idx_maxpos {
            return None;
        }
        let get = |b: u32| r.bins.get(&b);
        let rel_off = (beg >> min_shift) as u32;
        let mut bin = bin_first(n_lvls) + rel_off;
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
        let found = get(bin).map(|b| b.loff);
        let mut min_off = found.unwrap_or(0);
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
                if let Some(loff) = found
                    && (min_off < loff || tmp_off < 0)
                {
                    min_off = loff;
                }
            }
        }
        let max_off: u64 = if end <= idx_maxpos {
            let mut b = bin_first(n_lvls) as i64 + ((end - 1) >> min_shift) + 1;
            if b >= bin_first(n_lvls + 1) as i64 {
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
                if let Some(c) = get(b).and_then(|b| b.chunks.first()) {
                    break c.0;
                }
                b += 1;
            }
        } else {
            u64::MAX
        };
        // reg2bins: every existing bin overlapping [beg, end), by the region's bins or, when it has more of them than
        // the index, by the index's. The chunks are sorted below, so the order here does not matter.
        let mut off: Vec<(u64, u64)> = Vec::new();
        let mut take = |b: &BinChunks| {
            for &(u, v) in &b.chunks {
                if v > min_off && u < max_off {
                    off.push((u.max(min_off), v.min(max_off)));
                }
            }
        };
        let e = end.min(idx_maxpos);
        if beg < e {
            let span = |l: i32| {
                let (s, t) = (min_shift + 3 * (n_lvls - l), bin_first(l) as i64);
                (t + (beg >> s), t + ((e - 1) >> s))
            };
            let n: i64 = (0..=n_lvls).map(|l| span(l).1 - span(l).0 + 1).sum();
            if n <= r.bins.len() as i64 {
                for l in 0..=n_lvls {
                    let (first, last) = span(l);
                    (first..=last).filter_map(|b| get(b as u32)).for_each(&mut take);
                }
            } else {
                for (&b, c) in &r.bins {
                    let l = bin_level(b);
                    if l <= n_lvls && (span(l).0..=span(l).1).contains(&(b as i64)) {
                        take(c);
                    }
                }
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
mod tests {
    use super::{IdxBytes, Index, bin_first};

    /// Records of 100 bases every 1000 on one reference, a virtual offset of 1 << 16 apart.
    const N: i64 = 5000;

    fn bai() -> Vec<u8> {
        let mut b = crate::index::IdxBuilder::new(1, 0);
        for i in 0..N {
            assert!(b.push(0, i * 1000, i * 1000 + 100, ((i + 1) as u64) << 16, true).is_ok());
        }
        b.finish((N as u64) << 16);
        b.bai_bytes()
    }

    fn csi(min_shift: i32, n_lvls: i32) -> Vec<u8> {
        let mut c = crate::vcf::csi::Index::new(1, 0, min_shift, n_lvls);
        for i in 0..N {
            assert!(c.push(0, i * 1000, i * 1000 + 100, ((i + 1) as u64) << 16, true).is_ok());
        }
        c.finish((N as u64) << 16);
        c.csi_bytes(b"meta")
    }

    fn load(d: &[u8]) -> Option<Index> {
        Index::read(&mut IdxBytes::Mem(d.to_vec(), 0))
    }

    /// Plain, gzip (two members) and BGZF files hold the same index; a file that is not there holds none.
    #[test]
    fn files() {
        let p = std::env::temp_dir().join(format!("samtools-rs-idxload-{}", std::process::id()));
        let path = p.to_str().unwrap();
        let d = csi(14, 5);
        let gz = |d: &[u8]| {
            let mut z = libdeflater::Compressor::new(libdeflater::CompressionLvl::default());
            let mut o = vec![0; z.gzip_compress_bound(d.len())];
            let n = z.gzip_compress(d, &mut o).unwrap();
            o.truncate(n);
            o
        };
        let want = Index::read(&mut IdxBytes::Mem(d.clone(), 0)).unwrap().query(0, 1_234_000, 1_234_001);
        std::fs::write(&p, &d).unwrap();
        assert_eq!(Index::load_named("", path).unwrap().query(0, 1_234_000, 1_234_001), want);
        std::fs::write(&p, [gz(&d[..100]), gz(&d[100..])].concat()).unwrap();
        assert_eq!(Index::load_named("", path).unwrap().query(0, 1_234_000, 1_234_001), want);
        crate::vcf::csi::write_index_file(path, &d).unwrap();
        assert!(matches!(IdxBytes::open(path), Ok(IdxBytes::Bgzf(_))));
        assert_eq!(Index::load_named("", path).unwrap().query(0, 1_234_000, 1_234_001), want);
        std::fs::remove_file(&p).unwrap();
        assert!(Index::load_named("", path).is_none());
    }

    /// Every record a region overlaps lies in the region's chunks, whatever the index's bins, and the chunks of a
    /// short region are a small part of the file.
    #[test]
    fn regions_of_bai_and_csi() {
        let all = [("a.bai", bai()), ("a.csi", csi(14, 5)), ("b.csi", csi(1, 9)), ("c.csi", csi(9, 6)), ("d.csi", csi(20, 3)), ("bai.csi", bai())];
        for (name, d) in all {
            let idx = load(&d).unwrap();
            assert_eq!(idx.stat(0), (N as u64, 0), "{name}");
            for (beg, end) in [(0, 1), (0, 5_000_000), (99, 1000), (100, 1000), (1_234_000, 1_234_001), (2_000_050, 2_300_000), (4_999_000, i64::MAX)] {
                let q = idx.query(0, beg, end).unwrap_or_default();
                for i in (0..N).filter(|i| i * 1000 < end && i * 1000 + 100 > beg) {
                    let off = (i as u64) << 16;
                    assert!(q.iter().any(|c| c.0 <= off && off < c.1), "{name}: record {i} of {beg}-{end}");
                }
            }
            let read: u64 = idx.query(0, 1_234_000, 1_234_001).unwrap().iter().map(|c| (c.1 - c.0) >> 16).sum();
            assert!(read < N as u64 / 4, "{name}: {read} records read for one");
            assert!(idx.query(0, i64::MAX - 1, i64::MAX).is_none() && idx.query(1, 0, 1).is_none());
        }
    }

    /// A damaged index is no index: cut anywhere before its last count, a negative count, a bin twice, other bytes.
    #[test]
    fn damaged() {
        for (name, d) in [("cut.bai", bai()), ("cut.csi", csi(14, 5))] {
            // the last 8 bytes, the reads without a position, may be missing
            assert!(load(&d[..d.len() - 8]).is_some());
            for n in (0..200).chain([d.len() / 2, d.len() - 9]) {
                assert!(load(&d[..n]).is_none(), "{name} cut at {n}");
            }
            let mut neg = d.clone();
            let at = if name == "cut.bai" { 4 } else { 20 };
            neg[at..at + 4].copy_from_slice(&(-1i32).to_le_bytes());
            assert!(load(&neg).is_none());
        }
        let twice = [&b"BAI\x01"[..], &1i32.to_le_bytes(), &2i32.to_le_bytes(), &[0; 8], &[0; 8], &[0; 4]].concat();
        assert!(load(&twice).is_none());
        assert!(load(b"garbage").is_none());
        let mut levels = csi(14, 5);
        levels[8..12].copy_from_slice(&10i32.to_le_bytes());
        assert!(load(&levels).is_none());
    }

    /// Zeros older tools left in a linear index take the next entry, as idx_read_core fills them.
    #[test]
    fn zeros_in_the_linear_index() {
        let bin = bin_first(5) + 3;
        let mut d = [&b"BAI\x01"[..], &1i32.to_le_bytes(), &1i32.to_le_bytes(), &bin.to_le_bytes(), &1i32.to_le_bytes()].concat();
        d.extend([7u64 << 16, 9 << 16].iter().flat_map(|v| v.to_le_bytes()));
        d.extend(5i32.to_le_bytes());
        d.extend([0u64, 5 << 16, 0, 0, 8 << 16].iter().flat_map(|v| v.to_le_bytes()));
        let idx = load(&d).unwrap();
        assert_eq!(idx.refs[0].linear, [0, 5 << 16, 8 << 16, 8 << 16, 8 << 16]);
        assert_eq!(idx.query(0, 3 << 14, (3 << 14) + 1), Some(vec![(8 << 16, 9 << 16)]));
    }
}
