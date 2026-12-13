//! bcftools 1.25 gvcf.c: reference sites merged into gVCF blocks by the minimum per-sample DP (call --gvcf).

use super::bcfupd::*;
use super::hdr::*;
use super::io::Writer;
use super::rec::*;

pub struct Gvcf {
    dp_range: Vec<i32>,
    prev_range: i32,
    dp: Vec<i32>,
    pl: Vec<i32>,
    npl: i32,
    gts: Vec<i32>,
    ngts: i32,
    qsum: Vec<f32>,
    nqsum: i32,
    rid: i32,
    start: i64,
    end: i64,
    min_dp: i32,
    als: Vec<Vec<u8>>,
    tmp: Vec<i32>,
    ids: TagIds,
}

fn strtol(s: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let d0 = i;
    let mut v: i64 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = v.saturating_mul(10).saturating_add((s[i] - b'0') as i64);
        i += 1;
    }
    if i == d0 {
        return (0, 0);
    }
    (if neg { -v } else { v }, i)
}

/// gvcf_write's dp_range for a minimum per-sample DP: the index of the first range above it (0: too low for a block).
pub fn dp_range_of(ranges: &[i32], min_dp: i32) -> i32 {
    let mut i = 0;
    while i < ranges.len() {
        if min_dp < ranges[i] {
            break;
        }
        i += 1;
    }
    i as i32
}

/// The number of values (or the error code) as htslib's getters return it.
fn n_of<T>(r: &Result<Vec<T>, i32>) -> i32 {
    match r {
        Ok(v) => v.len() as i32,
        Err(e) => *e,
    }
}

impl Gvcf {
    /// gvcf_init: None when the ranges do not parse.
    pub fn new(dp_ranges: &str) -> Option<Gvcf> {
        let s = dp_ranges.as_bytes();
        let mut ranges = Vec::new();
        let mut ss = 0;
        while ss < s.len() {
            let (v, n) = strtol(&s[ss..]);
            if n == 0 {
                return None;
            }
            ranges.push(v as i32);
            let se = ss + n;
            if se < s.len() && s[se] == b',' && se + 1 < s.len() {
                ss = se + 1;
                continue;
            } else if se >= s.len() {
                break;
            }
            return None;
        }
        Some(Gvcf {
            dp_range: ranges,
            prev_range: 0,
            dp: Vec::new(),
            pl: Vec::new(),
            npl: 0,
            gts: Vec::new(),
            ngts: 0,
            qsum: Vec::new(),
            nqsum: 0,
            rid: 0,
            start: 0,
            end: 0,
            min_dp: 0,
            als: Vec::new(),
            tmp: Vec::new(),
            ids: TagIds::new(&Header::new()),
        })
    }

    pub fn update_header(h: &mut Header) {
        h.append(b"##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant described in this record\">");
        h.append(b"##INFO=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum per-sample depth in this gVCF block\">");
    }

    /// The output header's tag ids (call sets them once its header is final).
    pub fn set_ids(&mut self, ids: TagIds) {
        self.ids = ids;
    }

    /// dp_range for a minimum per-sample DP.
    pub fn dp_range_of(&self, min_dp: i32) -> i32 {
        dp_range_of(&self.dp_range, min_dp)
    }

    /// The DP ranges (for mpileup-call's fast path).
    pub fn clone_ranges(&self) -> Vec<i32> {
        self.dp_range.clone()
    }

    /// The open block goes out as one record (gvcf_write's flush); `next` is the record that ends it.
    fn flush(&mut self, w: &mut Writer, h: &Header, next: Option<(i32, i64)>) -> Result<(), String> {
        let nsmpl = h.n_samples();
        if let Some((rid, pos)) = next {
            if rid == self.rid && pos == self.end {
                self.end -= 1;
            }
        }
        self.end += 1;
        let ids = self.ids;
        let mut line = Record { rid: self.rid, pos: self.start, rlen: self.end - self.start, qual: FLOAT_MISSING, ..Default::default() };
        line.id = b".".to_vec();
        line.unpacked = true;
        update_alleles(&mut line, self.als.clone());
        if self.start + 1 < self.end {
            update_info_id(h, &mut line, ids.end, Some(InfoVals::Int(&[self.end as i32])));
        }
        update_info_id(h, &mut line, ids.min_dp, Some(InfoVals::Int(&[self.min_dp])));
        if self.nqsum > 0 {
            let q = self.qsum[..self.nqsum as usize].to_vec();
            update_info_id(h, &mut line, ids.qs, Some(InfoVals::Float(&q)));
        }
        if self.ngts != 0 {
            let g = self.gts[..self.ngts.max(0) as usize].to_vec();
            update_format_i32_id(h, &mut line, ids.gt, &g);
        }
        if self.npl > 0 {
            let p = self.pl[..self.npl as usize].to_vec();
            update_format_i32_id(h, &mut line, ids.pl, &p);
        }
        let d = self.dp[..nsmpl].to_vec();
        update_format_i32_id(h, &mut line, ids.dp, &d);
        line.n_sample = nsmpl;
        finish(h, &mut line);
        if w.write(h, &mut line).is_err() {
            return Err("[gvcf_write] Error: failed to write the record\n".into());
        }
        self.prev_range = 0;
        self.rid = -1;
        self.npl = 0;
        self.nqsum = 0;
        self.ngts = 0;
        Ok(())
    }

    /// gvcf_write: Ok(true) when `rec` is to be written by the caller (Some, possibly with MIN_DP added; the
    /// caller syncs it before writing).
    pub fn write(&mut self, w: &mut Writer, h: &Header, rec: Option<&mut Record>, is_ref: bool) -> Result<bool, String> {
        let nsmpl = h.n_samples();
        let ids = self.ids;
        let mut can_collapse = is_ref;
        let mut dp_range: i32 = 0;
        let mut min_dp: i32 = 0;
        let mut tmp = std::mem::take(&mut self.tmp);

        if rec.is_none() && self.prev_range == 0 {
            self.tmp = tmp;
            return Ok(false);
        }
        let mut needs_flush = !can_collapse;
        let mut rec = rec;
        if let Some(r) = rec.as_deref_mut() {
            if can_collapse {
                r.unpack();
                let n = get_format_i32_into(h, r, ids.dp, &mut tmp);
                if n == Ok(nsmpl) {
                    min_dp = tmp[0];
                    for i in 1..nsmpl {
                        if min_dp > tmp[i] {
                            min_dp = tmp[i];
                        }
                    }
                    dp_range = self.dp_range_of(min_dp);
                    if dp_range == 0 {
                        needs_flush = true;
                        can_collapse = false;
                    }
                } else {
                    needs_flush = true;
                }
            }
        }
        if self.prev_range != 0 && self.prev_range != dp_range {
            needs_flush = true;
        }
        match rec.as_deref() {
            None => needs_flush = true,
            Some(r) => {
                if self.rid != r.rid || r.pos > self.end + 1 {
                    needs_flush = true;
                }
            }
        }

        if self.prev_range != 0 && needs_flush {
            let next = rec.as_deref().map(|r| (r.rid, r.pos));
            if let Err(e) = self.flush(w, h, next) {
                self.tmp = tmp;
                return Err(e);
            }
            if rec.is_none() {
                self.tmp = tmp;
                return Ok(false);
            }
        }

        let Some(r) = rec else {
            self.tmp = tmp;
            return Ok(false);
        };
        if can_collapse {
            if self.prev_range == 0 {
                self.dp.clear();
                self.dp.extend_from_slice(&tmp);
                self.dp.resize(nsmpl, 0);
                let plv = get_format_i32_id(h, r, ids.pl);
                self.npl = n_of(&plv);
                if let Ok(v) = plv {
                    // htslib's getter reuses the buffer: a shorter fetch leaves the old values after it
                    if v.len() >= self.pl.len() {
                        self.pl = v;
                    } else {
                        self.pl[..v.len()].copy_from_slice(&v);
                    }
                }
                let qs = get_info_f32_id(h, r, ids.qs);
                self.nqsum = n_of(&qs);
                if let Ok(v) = qs {
                    self.qsum = v;
                }
                let g = get_format_i32_id(h, r, ids.gt);
                self.ngts = n_of(&g);
                if let Ok(v) = g {
                    self.gts = v;
                }
                self.rid = r.rid;
                self.start = r.pos;
                self.als.clone_from(&r.alleles);
                self.min_dp = min_dp;
            } else {
                if self.min_dp > min_dp {
                    self.min_dp = min_dp;
                }
                for i in 0..nsmpl {
                    if self.dp[i] > tmp[i] {
                        self.dp[i] = tmp[i];
                    }
                }
                let plv = get_format_i32_id(h, r, ids.pl);
                let ret = n_of(&plv);
                if ret >= 0 {
                    if ret != (nsmpl * 3) as i32 {
                        self.tmp = tmp;
                        return Err("Unexpected number of PL fields\n".into());
                    }
                    let t = plv.unwrap();
                    if self.pl.len() < 3 * nsmpl {
                        // the block began at a record without PL and gvcf->pl was never allocated
                        super::call::segfault();
                    }
                    for i in 0..nsmpl {
                        if self.pl[3 * i + 1] > t[3 * i + 1] {
                            self.pl[3 * i + 1] = t[3 * i + 1];
                            self.pl[3 * i + 2] = t[3 * i + 2];
                        } else if self.pl[3 * i + 1] == t[3 * i + 1] && self.pl[3 * i + 2] > t[3 * i + 2] {
                            self.pl[3 * i + 2] = t[3 * i + 2];
                        }
                    }
                } else {
                    self.npl = 0;
                }
            }
            self.prev_range = dp_range;
            match get_info_i32_id(h, r, ids.end) {
                Ok(v) if v.len() == 1 => self.end = v[0] as i64 - 1,
                _ => self.end = r.pos,
            }
            self.tmp = tmp;
            return Ok(false);
        }

        if is_ref && min_dp != 0 {
            update_info_id(h, r, ids.min_dp, Some(InfoVals::Int(&[min_dp])));
        }
        self.tmp = tmp;
        Ok(true)
    }

    /// gvcf_write for a SNP site the fused mpileup-call knows to end in a reference block (SAMTOOLS_RS_ACCEL=gvcf):
    /// what gvcf_write does with that site's record after mcall, from the values it reads of it. The record would
    /// be is_ref with FORMAT/DP for every sample, alleles [REF], GT as mcall_set_ref_genotypes sets it, no PL, QS
    /// or END (mcall removes PL and QS at a REF-only site), and min DP in a range (dp_range > 0), so it is always
    /// taken into a block. `dp` and `gts` are per sample (gts two values each).
    pub fn ref_site(&mut self, w: &mut Writer, h: &Header, rid: i32, pos: i64, refa: u8, dp: &[i32], gts: &[i32]) -> Result<(), String> {
        let nsmpl = h.n_samples();
        let mut min_dp = dp[0];
        for i in 1..nsmpl {
            if min_dp > dp[i] {
                min_dp = dp[i];
            }
        }
        let dp_range = self.dp_range_of(min_dp);
        assert!(dp_range != 0, "gvcf fast path: a site below the first DP range");
        let mut needs_flush = false;
        if self.prev_range != 0 && self.prev_range != dp_range {
            needs_flush = true;
        }
        if self.rid != rid || pos > self.end + 1 {
            needs_flush = true;
        }
        if self.prev_range != 0 && needs_flush {
            self.flush(w, h, Some((rid, pos)))?;
        }
        if self.prev_range == 0 {
            self.dp.clear();
            self.dp.extend_from_slice(&dp[..nsmpl]);
            self.npl = -3; // PL removed: bcf_get_format_int32 returns -3, the buffer is kept
            self.nqsum = -3;
            self.gts.clear();
            self.gts.extend_from_slice(gts);
            self.ngts = gts.len() as i32;
            self.rid = rid;
            self.start = pos;
            self.als.clear();
            self.als.push(vec![refa]);
            self.min_dp = min_dp;
        } else {
            if self.min_dp > min_dp {
                self.min_dp = min_dp;
            }
            for i in 0..nsmpl {
                if self.dp[i] > dp[i] {
                    self.dp[i] = dp[i];
                }
            }
            self.npl = 0;
        }
        self.prev_range = dp_range;
        self.end = pos;
        Ok(())
    }
}
