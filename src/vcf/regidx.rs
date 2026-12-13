//! bcftools 1.25 regidx.c: per-sequence interval lists with a payload, queried by overlap. Intervals are 0-based,
//! inclusive; a list is sorted on first use (by start, longer first, stable) and the overlaps come in that order.

use std::collections::HashMap;

pub const REGIDX_MAX: u32 = (1u32 << 31) - 2;

pub struct RegList<T> {
    pub seq: Vec<u8>,
    pub regs: Vec<(u32, u32)>,
    pub dat: Vec<T>,
    unsorted: bool,
    /// Prefix maxima of the ends (in sorted order), for the first candidate of a query.
    maxend: Vec<u32>,
}

pub struct RegIdx<T> {
    pub seqs: Vec<RegList<T>>,
    map: HashMap<Vec<u8>, usize>,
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
        return Greater; // longer intervals come first
    }
    if a.1 > b.1 {
        return Less;
    }
    Equal
}

impl<T: Clone> RegIdx<T> {
    pub fn new() -> Self {
        RegIdx { seqs: Vec::new(), map: HashMap::new() }
    }

    /// regidx_push.
    pub fn push(&mut self, chr: &[u8], mut beg: u32, mut end: u32, payload: T) {
        if beg > REGIDX_MAX {
            beg = REGIDX_MAX;
        }
        if end > REGIDX_MAX {
            end = REGIDX_MAX;
        }
        if beg > end {
            std::mem::swap(&mut beg, &mut end);
        }
        let rid = match self.map.get(chr) {
            Some(&r) => r,
            None => {
                self.seqs.push(RegList { seq: chr.to_vec(), regs: Vec::new(), dat: Vec::new(), unsorted: false, maxend: Vec::new() });
                self.map.insert(chr.to_vec(), self.seqs.len() - 1);
                self.seqs.len() - 1
            }
        };
        let l = &mut self.seqs[rid];
        l.regs.push((beg, end));
        l.dat.push(payload);
        let n = l.regs.len();
        if !l.unsorted && n > 1 && cmp_regs(l.regs[n - 2], l.regs[n - 1]) == std::cmp::Ordering::Greater {
            l.unsorted = true;
        }
        l.maxend.clear();
    }

    /// Sorts every list (what the first query of a list does) and builds the lookup arrays.
    pub fn finish(&mut self) {
        for l in &mut self.seqs {
            if l.unsorted {
                let mut ord: Vec<usize> = (0..l.regs.len()).collect();
                ord.sort_by(|&a, &b| cmp_regs(l.regs[a], l.regs[b]).then(a.cmp(&b)));
                l.regs = ord.iter().map(|&i| l.regs[i]).collect();
                l.dat = ord.iter().map(|&i| l.dat[i].clone()).collect();
                l.unsorted = false;
            }
            let mut m = 0u32;
            l.maxend = l
                .regs
                .iter()
                .enumerate()
                .map(|(i, r)| {
                    if i == 0 || r.1 > m {
                        m = r.1;
                    }
                    m
                })
                .collect();
        }
    }

    pub fn seq_index(&self, chr: &[u8]) -> Option<usize> {
        self.map.get(chr).copied()
    }

    /// The indexes (into seqs[iseq].regs) of the intervals overlapping [beg,end], in list order.
    pub fn overlaps(&self, chr: &[u8], beg: u32, end: u32) -> (usize, Vec<usize>) {
        let Some(iseq) = self.map.get(chr).copied() else { return (usize::MAX, Vec::new()) };
        let l = &self.seqs[iseq];
        let mut out = Vec::new();
        if l.regs.is_empty() {
            return (iseq, out);
        }
        let start = l.maxend.partition_point(|&m| m < beg);
        for i in start..l.regs.len() {
            let r = l.regs[i];
            if r.0 > end {
                break;
            }
            if r.1 >= beg && r.0 <= end {
                out.push(i);
            }
        }
        (iseq, out)
    }
}

/// C strtod on a prefix (decimal only, as regidx's coordinates): (value, bytes used; 0 if none).
pub fn strtod_prefix(s: &[u8]) -> (f64, usize) {
    let mut i = 0;
    while i < s.len() && super::hdr::is_space(s[i]) {
        i += 1;
    }
    let st = i;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    let ds = i;
    while i < s.len() && s[i].is_ascii_digit() {
        i += 1;
    }
    let mut nd = i - ds;
    if i < s.len() && s[i] == b'.' {
        let j = i + 1;
        let mut k = j;
        while k < s.len() && s[k].is_ascii_digit() {
            k += 1;
        }
        nd += k - j;
        if nd > 0 {
            i = k;
        }
    }
    if nd == 0 {
        return (0.0, 0);
    }
    if i < s.len() && (s[i] == b'e' || s[i] == b'E') {
        let mut k = i + 1;
        if k < s.len() && (s[k] == b'+' || s[k] == b'-') {
            k += 1;
        }
        let e0 = k;
        while k < s.len() && s[k].is_ascii_digit() {
            k += 1;
        }
        if k > e0 {
            i = k;
        }
    }
    let v: f64 = std::str::from_utf8(&s[st..i]).ok().and_then(|x| x.parse().ok()).unwrap_or(0.0);
    (v, i)
}

/// A C double to uint32_t conversion as the arm64 build does it (saturating, NaN to 0).
pub fn d2u32(v: f64) -> u32 {
    v as u32
}

/// regidx_parse_tab: Ok(None) skips the line, Err(()) is an error (-2).
pub fn parse_tab(line: &[u8]) -> Result<Option<(Vec<u8>, u32, u32)>, ()> {
    use super::hdr::is_space;
    let mut ss = 0;
    while ss < line.len() && is_space(line[ss]) {
        ss += 1;
    }
    if ss >= line.len() {
        return Ok(None);
    }
    if line[ss] == b'#' {
        return Ok(None);
    }
    let mut se = ss;
    while se < line.len() && !is_space(line[se]) {
        se += 1;
    }
    let chr = line[ss..se].to_vec();
    if se >= line.len() {
        return Ok(Some((chr, 0, REGIDX_MAX)));
    }
    let ss = se + 1;
    let (v, n) = strtod_prefix(&line[ss.min(line.len())..]);
    let lossy = String::from_utf8_lossy(line);
    if n == 0 {
        eprintln!("Could not parse tab line: {}", lossy);
        return Err(());
    }
    let mut beg = d2u32(v);
    if beg == 0 {
        eprintln!("Could not parse tab line, expected 1-based coordinate: {}", lossy);
        return Err(());
    }
    beg -= 1;
    let se = ss + n;
    let end;
    if se >= line.len() || se + 1 >= line.len() {
        end = beg;
    } else {
        let ss = se + 1;
        let (v, n) = strtod_prefix(&line[ss..]);
        let se = ss + n;
        if n == 0 || (se < line.len() && !is_space(line[se])) {
            end = beg;
        } else {
            let e = d2u32(v);
            if e == 0 {
                eprintln!("Could not parse tab line, expected 1-based coordinate: {}", lossy);
                return Err(());
            }
            end = e - 1;
        }
    }
    Ok(Some((chr, beg, end)))
}
