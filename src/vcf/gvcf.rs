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
        })
    }

    pub fn update_header(h: &mut Header) {
        h.append(b"##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant described in this record\">");
        h.append(b"##INFO=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum per-sample depth in this gVCF block\">");
    }

    /// gvcf_write: Ok(true) when `rec` is to be written by the caller (Some, possibly with MIN_DP added).
    pub fn write(&mut self, w: &mut Writer, h: &Header, rec: Option<&mut Record>, is_ref: bool) -> Result<bool, String> {
        let nsmpl = h.n_samples();
        let mut can_collapse = is_ref;
        let mut dp_range: i32 = 0;
        let mut min_dp: i32 = 0;
        let mut tmp: Vec<i32> = Vec::new();

        if rec.is_none() && self.prev_range == 0 {
            return Ok(false);
        }
        let mut needs_flush = !can_collapse;
        let mut rec = rec;
        if let Some(r) = rec.as_deref_mut() {
            if can_collapse {
                r.unpack();
                let dpv = get_format_i32(h, r, b"DP");
                if n_of(&dpv) == nsmpl as i32 {
                    tmp = dpv.unwrap();
                    min_dp = tmp[0];
                    for i in 1..nsmpl {
                        if min_dp > tmp[i] {
                            min_dp = tmp[i];
                        }
                    }
                    let mut i = 0;
                    while i < self.dp_range.len() {
                        if min_dp < self.dp_range[i] {
                            break;
                        }
                        i += 1;
                    }
                    dp_range = i as i32;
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
            if let Some(r) = rec.as_deref() {
                if r.rid == self.rid && r.pos == self.end {
                    self.end -= 1;
                }
            }
            self.end += 1;
            let mut line = Record { rid: self.rid, pos: self.start, rlen: self.end - self.start, qual: FLOAT_MISSING, ..Default::default() };
            line.id = b".".to_vec();
            line.unpacked = true;
            update_alleles(&mut line, self.als.clone());
            if self.start + 1 < self.end {
                update_info(h, &mut line, b"END", Some(InfoVals::Int(&[self.end as i32])));
            }
            update_info(h, &mut line, b"MIN_DP", Some(InfoVals::Int(&[self.min_dp])));
            if self.nqsum > 0 {
                let q = self.qsum[..self.nqsum as usize].to_vec();
                update_info(h, &mut line, b"QS", Some(InfoVals::Float(&q)));
            }
            if self.ngts != 0 {
                let g = self.gts[..self.ngts.max(0) as usize].to_vec();
                update_format_i32(h, &mut line, b"GT", &g);
            }
            if self.npl > 0 {
                let p = self.pl[..self.npl as usize].to_vec();
                update_format_i32(h, &mut line, b"PL", &p);
            }
            let d = self.dp[..nsmpl].to_vec();
            update_format_i32(h, &mut line, b"DP", &d);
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
            if rec.is_none() {
                return Ok(false);
            }
        }

        let Some(r) = rec else { return Ok(false) };
        if can_collapse {
            if self.prev_range == 0 {
                self.dp = tmp.clone();
                self.dp.resize(nsmpl, 0);
                let plv = get_format_i32(h, r, b"PL");
                self.npl = n_of(&plv);
                if let Ok(v) = plv {
                    // htslib's getter reuses the buffer: a shorter fetch leaves the old values after it
                    if v.len() >= self.pl.len() {
                        self.pl = v;
                    } else {
                        self.pl[..v.len()].copy_from_slice(&v);
                    }
                }
                let qs = get_info_f32(h, r, b"QS");
                self.nqsum = n_of(&qs);
                if let Ok(v) = qs {
                    self.qsum = v;
                }
                let g = get_format_i32(h, r, b"GT");
                self.ngts = n_of(&g);
                if let Ok(v) = g {
                    self.gts = v;
                }
                self.rid = r.rid;
                self.start = r.pos;
                self.als = r.alleles.clone();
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
                let plv = get_format_i32(h, r, b"PL");
                let ret = n_of(&plv);
                if ret >= 0 {
                    if ret != (nsmpl * 3) as i32 {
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
            match get_info_i32(h, r, b"END") {
                Ok(v) if v.len() == 1 => self.end = v[0] as i64 - 1,
                _ => self.end = r.pos,
            }
            return Ok(false);
        }

        if is_ref && min_dp != 0 {
            update_info(h, r, b"MIN_DP", Some(InfoVals::Int(&[min_dp])));
            finish(h, r);
        }
        Ok(true)
    }
}
