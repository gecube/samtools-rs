//! bcf_sr_regions_t: regions and targets from a string or a file, sorted and merged per sequence.
//! Follows the Go port's internal/vcf/regions.go.

use super::hdr::warn;
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Read};

#[derive(Clone, Copy, Debug)]
pub struct Region {
    pub beg: i64,
    pub end: i64,
}

#[derive(Default, Debug)]
pub struct Regions {
    pub names: Vec<Vec<u8>>,
    pub regs: HashMap<Vec<u8>, Vec<Region>>,
}

const MAX_CSI_COOR: i64 = (1i64 << 44) - 1;

impl Regions {
    fn add(&mut self, chr: &[u8], from: i64, to: i64) {
        let (b, e) = if from == -1 && to == -1 { (0, MAX_CSI_COOR - 1) } else { (from - 1, to - 1) };
        if !self.regs.contains_key(chr) {
            self.names.push(chr.to_vec());
            self.regs.insert(chr.to_vec(), Vec::new());
        }
        self.regs.get_mut(chr).unwrap().push(Region { beg: b, end: e });
    }

    fn sort_merge(&mut self) {
        for n in &self.names {
            let r = self.regs.get_mut(n).unwrap();
            r.sort_by(|a, b| a.beg.cmp(&b.beg).then(b.end.cmp(&a.end)));
            let mut out: Vec<Region> = Vec::new();
            for x in r.iter() {
                if let Some(last) = out.last_mut() {
                    if x.beg <= last.end {
                        if x.end > last.end {
                            last.end = x.end;
                        }
                        continue;
                    }
                }
                out.push(*x);
            }
            *r = out;
        }
    }

    /// Whether [beg,end] (0-based inclusive) overlaps a region of chr.
    pub fn overlaps(&self, chr: &[u8], beg: i64, end: i64) -> bool {
        let Some(r) = self.regs.get(chr) else { return false };
        let i = r.partition_point(|x| x.end < beg);
        i < r.len() && r[i].beg <= end
    }

    pub fn last_end(&self, chr: &[u8]) -> i64 {
        self.regs.get(chr).and_then(|r| r.last()).map(|r| r.end).unwrap_or(-1)
    }
}

/// hts_parse_decimal (digits, k/M/G suffixes): value and bytes used.
fn parse_decimal(s: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && (s[i] == b' ' || s[i] == b'\t') {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'-' || s[i] == b'+') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut n: i64 = 0;
    let mut digits = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        n = n.wrapping_mul(10).wrapping_add((s[i] - b'0') as i64);
        digits += 1;
        i += 1;
    }
    let (mut frac, mut nfrac) = (0i64, 0);
    if i < s.len() && s[i] == b'.' {
        i += 1;
        while i < s.len() && s[i].is_ascii_digit() {
            frac = frac * 10 + (s[i] - b'0') as i64;
            nfrac += 1;
            i += 1;
        }
    }
    if digits == 0 && nfrac == 0 {
        return (0, 0);
    }
    let mut mult = 1i64;
    if i < s.len() {
        match s[i] {
            b'k' | b'K' => {
                mult = 1000;
                i += 1;
            }
            b'm' | b'M' => {
                mult = 1_000_000;
                i += 1;
            }
            b'g' | b'G' => {
                mult = 1_000_000_000;
                i += 1;
            }
            _ => {}
        }
    }
    let mut v = n.wrapping_mul(mult);
    if nfrac > 0 {
        let p = 10i64.pow(nfrac);
        v += frac * mult / p;
    }
    if neg {
        v = -v;
    }
    (v, i)
}

/// _regions_init_string: "chr", "chr:beg", "chr:beg-end", "{name}:..." joined by commas.
pub fn parse_region_string(s: &[u8]) -> Option<Regions> {
    let mut rs = Regions::default();
    let mut i = 0;
    while i < s.len() {
        let name: Vec<u8>;
        if s[i] == b'{' {
            let j = s[i..].iter().position(|&c| c == b'}')?;
            name = s[i + 1..i + j].to_vec();
            i += j + 1;
        } else {
            let mut j = i;
            while j < s.len() && s[j] != b',' && s[j] != b':' {
                j += 1;
            }
            name = s[i..j].to_vec();
            i = j;
        }
        let (mut from, mut to) = (-1i64, -1i64);
        if i < s.len() && s[i] == b':' {
            i += 1;
            let (v, n) = parse_decimal(&s[i..]);
            if n == 0 {
                return None;
            }
            from = v;
            to = MAX_CSI_COOR;
            i += n;
            if i < s.len() && s[i] == b'-' {
                i += 1;
                if i < s.len() && s[i] != b',' {
                    let (v, n) = parse_decimal(&s[i..]);
                    if n == 0 {
                        return None;
                    }
                    to = v;
                    i += n;
                }
            } else {
                to = from;
            }
            if from < 1 {
                from = 1;
            }
        }
        if i < s.len() && s[i] != b',' {
            return None;
        }
        if !name.is_empty() {
            rs.add(&name, from, to);
        }
        if i < s.len() {
            i += 1;
        }
    }
    rs.sort_merge();
    Some(rs)
}

/// _regions_parse_line for columns ichr=0, ifrom, ito: (chr, from, to, ret).
fn parse_region_line(line: &[u8], ifrom: usize, ito: usize) -> (Vec<u8>, i64, i64, i32) {
    if line.first() == Some(&b'#') {
        return (Vec::new(), 0, 0, 0);
    }
    let cols: Vec<&[u8]> = line.split(|&c| c == b'\t').collect();
    let (k, l) = if ifrom > ito { (ito, ifrom) } else { (ifrom, ito) };
    if cols.len() <= k || cols.len() <= l || (cols.len() == 1 && cols[0].is_empty()) {
        return (Vec::new(), 0, 0, -1);
    }
    let num = |c: &[u8]| -> Option<i64> {
        let (v, n) = parse_decimal(c);
        if n > 0 && n == c.len() { Some(v) } else { None }
    };
    let (from, to) = if k == l {
        match num(cols[k]) {
            Some(v) => (v, v),
            None => return (Vec::new(), 0, 0, -1),
        }
    } else {
        match (num(cols[k]), num(cols[l])) {
            (Some(a), Some(b)) => (a, b),
            _ => return (Vec::new(), 0, 0, -1),
        }
    };
    (cols[0].to_vec(), from, to, 1)
}

/// bcf_sr_regions_init for a file (columns 1,2[,3]; .bed is 0-based).
pub fn read_region_file(path: &str) -> Option<Regions> {
    let f = match std::fs::File::open(path) {
        Ok(f) => f,
        Err(_) => {
            warn(&format!("[E::bcf_sr_regions_init] Could not open file: {}", path));
            return None;
        }
    };
    let mut br = BufReader::new(f);
    let gz = matches!(br.fill_buf(), Ok(b) if b.len() >= 2 && b[0] == 0x1f && b[1] == 0x8b);
    let src: Box<dyn Read> = if gz { Box::new(crate::textin::Gunzip::new(br).ok()?) } else { Box::new(br) };
    let low = path.to_ascii_lowercase();
    let is_bed = low.ends_with(".bed") || low.ends_with(".bed.gz");
    let mut rs = Regions::default();
    let mut ito: i64 = -2;
    let mut n = 0;
    for line in BufReader::new(src).split(b'\n') {
        let mut line = line.ok()?;
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        if line.is_empty() {
            break;
        }
        n += 1;
        let a = ito.unsigned_abs() as usize;
        let (mut chr, mut from, mut to, mut ret) = parse_region_line(&line, 1, a);
        if ret < 0 {
            if ito < 0 {
                let r2 = parse_region_line(&line, 1, 1);
                chr = r2.0;
                from = r2.1;
                to = r2.2;
                ret = r2.3;
            }
            if ret < 0 {
                warn(&format!(
                    "[E::bcf_sr_regions_init] Could not parse {}-th line of file {}, using the columns 1,2[,{}]",
                    n,
                    path,
                    ito + 1
                ));
                return None;
            }
            ito = 1;
        } else if ito < 0 {
            ito = -ito;
        }
        if ret == 0 {
            continue;
        }
        if is_bed {
            from += 1;
        }
        rs.add(&chr, from, to);
    }
    if rs.names.is_empty() {
        return None;
    }
    rs.sort_merge();
    Some(rs)
}
