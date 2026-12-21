//! samtools' bedidx.c: the region lists of `view -L` (a BED file, or "chr pos" lines), and of `view -M` with the
//! regions of the command line merged in (bed_hash_regions). The lists are kept in a string-keyed khash, ported
//! literally (htslib's khash.h: FNV-1a for strings): bed_reglist hands them to the multi-region iterator in the
//! table's bucket order, and the iterator warns about unknown references in that order.

use std::io::Read;

const LIDX_SHIFT: u32 = 13;
/// bed_reglist's filter: every list, or only those bed_filter kept.
pub const ALL: i32 = 0;
pub const FILTERED: i32 = 1;

/// bed_reglist_t: a reference's intervals (0-based, end excluded), sorted once indexed, and the linear index of
/// bed_index_core.
#[derive(Default, Clone)]
pub struct RegList {
    pub a: Vec<(i64, i64)>,
    idx: Vec<i32>,
    max_idx: i64,
    pub filter: i32,
}

/// htslib's kh_str_hash_func: __ac_FNV1a_hash_string (htslib's khash.h, not klib's X31).
fn str_hash(s: &[u8]) -> u32 {
    let mut h: u32 = 2_166_136_261;
    for &b in s {
        h = (h ^ b as u32).wrapping_mul(16_777_619);
    }
    h
}

/// KHASH_MAP_INIT_STR(reg, bed_reglist_t): put and get as klib's khash.h does them, so the buckets are the C's.
#[derive(Default)]
pub struct RegHash {
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
    flags: Vec<u32>,
    keys: Vec<Vec<u8>>,
    vals: Vec<RegList>,
}

fn fsize(m: u32) -> usize {
    if m < 16 { 1 } else { (m >> 4) as usize }
}
fn isempty(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 2 != 0
}
fn isdel(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 1 != 0
}
fn iseither(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 3 != 0
}
fn set_isempty_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(2u32 << ((i & 0xf) << 1));
}
fn set_isboth_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(3u32 << ((i & 0xf) << 1));
}
fn set_isdel_true(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] |= 1u32 << ((i & 0xf) << 1);
}
fn roundup32(mut x: u32) -> u32 {
    x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

impl RegHash {
    /// kh_get: the bucket, or None.
    fn get(&self, key: &[u8]) -> Option<usize> {
        if self.n_buckets == 0 {
            return None;
        }
        let mask = self.n_buckets - 1;
        let mut i = str_hash(key) & mask;
        let last = i;
        let mut step = 0u32;
        while !isempty(&self.flags, i) && (isdel(&self.flags, i) || self.keys[i as usize] != key) {
            step += 1;
            i = (i + step) & mask;
            if i == last {
                return None;
            }
        }
        if iseither(&self.flags, i) { None } else { Some(i as usize) }
    }

    fn resize(&mut self, new_n_buckets: u32) {
        let mut new_n = roundup32(new_n_buckets);
        if new_n < 4 {
            new_n = 4;
        }
        if self.size >= (new_n as f64 * 0.77 + 0.5) as u32 {
            return;
        }
        let mut new_flags = vec![0xaaaa_aaaau32; fsize(new_n)];
        if self.n_buckets < new_n {
            self.keys.resize(new_n as usize, Vec::new());
            self.vals.resize_with(new_n as usize, RegList::default);
        }
        let new_mask = new_n - 1;
        for j in 0..self.n_buckets {
            if !iseither(&self.flags, j) {
                let mut key = std::mem::take(&mut self.keys[j as usize]);
                let mut val = std::mem::take(&mut self.vals[j as usize]);
                set_isdel_true(&mut self.flags, j);
                loop {
                    let mut i = str_hash(&key) & new_mask;
                    let mut step = 0u32;
                    while !isempty(&new_flags, i) {
                        step += 1;
                        i = (i + step) & new_mask;
                    }
                    set_isempty_false(&mut new_flags, i);
                    if i < self.n_buckets && !iseither(&self.flags, i) {
                        std::mem::swap(&mut self.keys[i as usize], &mut key);
                        std::mem::swap(&mut self.vals[i as usize], &mut val);
                        set_isdel_true(&mut self.flags, i);
                    } else {
                        self.keys[i as usize] = key;
                        self.vals[i as usize] = val;
                        break;
                    }
                }
            }
        }
        if self.n_buckets > new_n {
            self.keys.truncate(new_n as usize);
            self.vals.truncate(new_n as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n;
        self.n_occupied = self.size;
        self.upper_bound = (self.n_buckets as f64 * 0.77 + 0.5) as u32;
    }

    /// kh_put, then a new value zeroed (memset) as bed_read and bed_insert do: the bucket.
    fn put(&mut self, key: &[u8]) -> usize {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > (self.size << 1) {
                self.resize(self.n_buckets - 1);
            } else {
                self.resize(self.n_buckets + 1);
            }
        }
        let mask = self.n_buckets - 1;
        let mut x = self.n_buckets;
        let mut site = self.n_buckets;
        let mut i = str_hash(key) & mask;
        if isempty(&self.flags, i) {
            x = i;
        } else {
            let last = i;
            let mut step = 0u32;
            while !isempty(&self.flags, i) && (isdel(&self.flags, i) || self.keys[i as usize] != key) {
                if isdel(&self.flags, i) {
                    site = i;
                }
                step += 1;
                i = (i + step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == self.n_buckets {
                x = if isempty(&self.flags, i) && site != self.n_buckets { site } else { i };
            }
        }
        if isempty(&self.flags, x) || isdel(&self.flags, x) {
            if isempty(&self.flags, x) {
                self.n_occupied += 1;
            }
            self.keys[x as usize] = key.to_vec();
            self.vals[x as usize] = RegList::default();
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
        }
        x as usize
    }

    /// The lists in bucket order (kh_begin..kh_end), with their names.
    pub fn iter(&self) -> impl Iterator<Item = (&[u8], &RegList)> {
        (0..self.n_buckets).filter(|&i| !iseither(&self.flags, i)).map(|i| (&self.keys[i as usize][..], &self.vals[i as usize]))
    }

    fn iter_mut_lists(&mut self) -> impl Iterator<Item = &mut RegList> {
        let flags = &self.flags;
        self.vals.iter_mut().enumerate().filter(move |(i, _)| !iseither(flags, *i as u32)).map(|(_, v)| v)
    }

    pub fn list(&self, name: &[u8]) -> Option<&RegList> {
        self.get(name).map(|k| &self.vals[k])
    }

    /// bed_insert (and bed_read's insertion): the interval appended to the reference's list.
    fn insert(&mut self, name: &[u8], beg: i64, end: i64) {
        let k = match self.get(name) {
            Some(k) => k,
            None => self.put(name),
        };
        self.vals[k].a.push((beg, end));
    }

    /// bed_index: each list sorted (ks_introsort on (beg, end): equal pairs are equal) and its linear index built.
    /// Err: the index would not fit (ENOMEM).
    fn index(&mut self) -> Result<(), ()> {
        for p in self.iter_mut_lists() {
            p.idx.clear();
            p.a.sort_unstable();
            index_core(p)?;
        }
        Ok(())
    }
}

/// bed_index_core
fn index_core(p: &mut RegList) -> Result<(), ()> {
    let mut idx: Vec<i32> = Vec::new();
    let mut last_end: i64 = 0;
    for (i, &(b, e)) in p.a.iter().enumerate() {
        let beg = if b >= 0 { b >> LIDX_SHIFT } else { 0 };
        let end = if e >= 0 { e >> LIDX_SHIFT } else { 0 };
        if end < last_end {
            continue;
        }
        if end + 1 >= (isize::MAX as i64) / 4 || end + 1 > (1i64 << 34) {
            return Err(());
        }
        if (idx.len() as i64) < end + 1 {
            idx.resize((end + 1) as usize, 0);
        }
        let mut j = last_end;
        while j < beg {
            idx[j as usize] = if i > 0 { i as i32 - 1 } else { 0 };
            j += 1;
        }
        while j <= end {
            idx[j as usize] = i as i32;
            j += 1;
        }
        last_end = end + 1;
    }
    p.idx = idx;
    p.max_idx = last_end;
    Ok(())
}

/// bed_minoff
fn minoff(p: &RegList, beg: i64) -> usize {
    if !p.idx.is_empty() && p.max_idx > 0 && beg >= 0 {
        let i = if beg >> LIDX_SHIFT >= p.max_idx { p.max_idx - 1 } else { beg >> LIDX_SHIFT };
        p.idx[i as usize] as usize
    } else {
        0
    }
}

/// bed_overlap: does [beg, end) overlap an interval of chr's list?
pub fn overlap(h: &RegHash, chr: &[u8], beg: i64, end: i64) -> bool {
    let Some(p) = h.list(chr) else { return false };
    if p.a.is_empty() {
        return false;
    }
    for &(b, e) in &p.a[minoff(p, beg).min(p.a.len())..] {
        if b >= end {
            break;
        }
        if e > beg && b < end {
            return true;
        }
    }
    false
}

/// bed_unify: contained intervals dropped, overlapping and adjacent ones merged (the lists sorted).
pub fn unify(h: &mut RegHash) {
    for p in h.iter_mut_lists() {
        if p.a.is_empty() {
            continue;
        }
        let mut new_n = 0usize;
        for j in 1..p.a.len() {
            if p.a[new_n].1 < p.a[j].0 {
                new_n += 1;
                p.a[new_n] = p.a[j];
            } else if p.a[new_n].1 < p.a[j].1 {
                p.a[new_n].1 = p.a[j].1;
            }
        }
        p.a.truncate(new_n + 1);
    }
}

/// sscanf's "%" SCNu64: blanks, a sign, decimal digits (strtoull: a minus negates, too big saturates). None
/// without digits; else the value and the index after it.
fn scan_u64(s: &[u8]) -> Option<(u64, usize)> {
    let mut i = 0;
    while i < s.len() && (s[i] == b' ' || (b'\t'..=b'\r').contains(&s[i])) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let start = i;
    let mut v: u64 = 0;
    let mut over = false;
    while i < s.len() && s[i].is_ascii_digit() {
        match v.checked_mul(10).and_then(|x| x.checked_add((s[i] - b'0') as u64)) {
            Some(x) => v = x,
            None => over = true,
        }
        i += 1;
    }
    if i == start {
        return None;
    }
    if over {
        v = u64::MAX;
    } else if neg {
        v = v.wrapping_neg();
    }
    Some((v, i))
}

/// sscanf(s, "%" SCNu64 " %" SCNu64, &beg, &end): how many were read.
fn scan_two(s: &[u8], beg: &mut u64, end: &mut u64) -> i32 {
    let Some((b, i)) = scan_u64(s) else { return 0 };
    *beg = b;
    // " " in the format skips any blanks, which %u skips anyway
    match scan_u64(&s[i..]) {
        Some((e, _)) => {
            *end = e;
            2
        }
        None => 1,
    }
}

/// isspace in the C locale
fn is_space(c: u8) -> bool {
    c == b' ' || (b'\t'..=b'\r').contains(&c)
}

/// bed_read: Err(errno) when the file cannot be read (0 after a parse error, already reported).
pub fn read(fn_: &str) -> Result<RegHash, i32> {
    let mut data = Vec::new();
    {
        let mut src = crate::hts::open_src(fn_).map_err(|e| e.raw_os_error().unwrap_or(5))?;
        let head = src.peek(2).map_err(|e| e.raw_os_error().unwrap_or(5))?.to_vec();
        let r = if head.len() == 2 && head[0] == 0x1f && head[1] == 0x8b {
            crate::textin::Gunzip::new(src).and_then(|mut g| g.read_to_end(&mut data))
        } else {
            src.read_to_end(&mut data)
        };
        if let Err(e) = r {
            return Err(e.raw_os_error().unwrap_or(5));
        }
    }
    let mut h = RegHash::default();
    let mut line_no: u32 = 0;
    let mut pos = 0usize;
    while pos < data.len() {
        // ks_getuntil(KS_SEP_LINE): up to '\n'; a '\r' before it dropped when the line has more
        let nl = data[pos..].iter().position(|&c| c == b'\n').map_or(data.len(), |k| pos + k);
        let mut l = &data[pos..nl];
        pos = nl + 1;
        if l.len() > 1 && l[l.len() - 1] == b'\r' {
            l = &l[..l.len() - 1];
        }
        if l.is_empty() {
            continue;
        }
        line_no += 1;
        // the C reads the line as a string: up to its first NUL
        if let Some(z) = l.iter().position(|&c| c == 0) {
            l = &l[..z];
        }
        let mut r0 = 0;
        while r0 < l.len() && is_space(l[r0]) {
            r0 += 1;
        }
        if r0 == l.len() || l[r0] == b'#' {
            continue;
        }
        let mut r1 = r0;
        while r1 < l.len() && !is_space(l[r1]) {
            r1 += 1;
        }
        let name = &l[r0..r1];
        let (mut beg, mut end) = (0u64, 0u64);
        let mut num = 0;
        if r1 < l.len() {
            num = scan_two(&l[r1 + 1..], &mut beg, &mut end);
        }
        if num == 1 {
            // VCF-style: one base, counted from 1
            end = beg;
            beg = beg.wrapping_sub(1);
        }
        if num < 1 || end < beg {
            if name == b"browser" || name == b"track" {
                continue;
            }
            if num < 1 {
                eprintln!("[bed_read] Parse error reading \"{fn_}\" at line {line_no}");
            } else {
                eprintln!("[bed_read] Parse error reading \"{fn_}\" at line {line_no} : end ({end}) must not be less than start ({beg})");
            }
            return Err(0);
        }
        h.insert(name, beg as i64, end as i64);
    }
    if h.index().is_err() {
        return Err(12); // ENOMEM
    }
    Ok(h)
}

/// hts_parse_reg (int coordinates): the name's length, beg and end; None when the text is not a region.
fn parse_reg(s: &[u8]) -> Option<(usize, i64, i64)> {
    let Some(colon) = s.iter().rposition(|&c| c == b':') else {
        return Some((s.len(), 0, i32::MAX as i64));
    };
    let rest = &s[colon + 1..];
    let (b, n) = crate::region::parse_decimal_pub(rest);
    let mut beg = b - 1;
    if beg < 0 {
        beg = 0;
    }
    let after = &rest[n..];
    let end = match after.first() {
        None => crate::region::HTS_POS_MAX,
        Some(b'-') => crate::region::parse_decimal_pub(&after[1..]).0,
        Some(_) => return None,
    };
    if beg >= end {
        return None;
    }
    if beg > i32::MAX as i64 {
        hts_err!("[E::hts_parse_reg] Position {beg} too large");
        return None;
    }
    let end = if end > i32::MAX as i64 {
        if end == crate::region::HTS_POS_MAX {
            i32::MAX as i64
        } else {
            hts_err!("[E::hts_parse_reg] Position {end} too large");
            return None;
        }
    } else {
        end
    };
    Some((colon, beg, end))
}

/// bed_hash_regions(reg_hash, regs, ...): with a BED table, its lists cut down to the regions (bed_filter; the
/// lists of references without a region keep filter ALL); without one, a table of the regions. Then sorted and
/// unified. The bool: whether the regions filtered a BED table (op == 0).
pub fn hash_regions(bed: Option<RegHash>, regs: &[Vec<u8>]) -> Result<(RegHash, bool), ()> {
    let filtering = bed.is_some();
    let mut h = bed.unwrap_or_default();
    let mut t = RegHash::default();
    for r in regs {
        let (name, beg, end) = match parse_reg(r) {
            Some((n, b, e)) => {
                if n + 1 > 1024 {
                    eprintln!("Region name '{}' is too long (bigger than 1024).", String::from_utf8_lossy(r));
                    continue;
                }
                (&r[..n], b, e)
            }
            None => {
                if r.len() + 1 > 1024 {
                    eprintln!("Region name '{}' is too long (bigger than 1024).", String::from_utf8_lossy(r));
                    continue;
                }
                (&r[..], 0, i32::MAX as i64)
            }
        };
        // the C copies the name into a char array: it ends at a NUL
        let name = match name.iter().position(|&c| c == 0) {
            Some(z) => &name[..z],
            None => name,
        };
        if filtering { t.insert(name, beg, end) } else { h.insert(name, beg, end) }
    }
    if filtering {
        t.index()?;
        unify(&mut t);
        filter(&mut h, &t);
    }
    h.index()?;
    unify(&mut h);
    Ok((h, filtering))
}

/// bed_filter: each list of h that t has a list for, cut to their intersections (FILTERED), or left whole with
/// filter ALL when nothing intersects.
fn filter(h: &mut RegHash, t: &RegHash) {
    for (name, q) in t.iter() {
        if q.a.is_empty() {
            continue;
        }
        let Some(k) = h.get(name) else { continue };
        let p = &mut h.vals[k];
        if p.a.is_empty() {
            continue;
        }
        let mut new_a = Vec::with_capacity(q.a.len() + p.a.len());
        for &(beg, end) in &q.a {
            for &(b, e) in &p.a[minoff(p, beg).min(p.a.len())..] {
                if b >= end {
                    break;
                }
                if e > beg && b < end {
                    new_a.push((b.max(beg), e.min(end)));
                }
            }
        }
        if !new_a.is_empty() {
            p.a = new_a;
            p.filter = FILTERED;
        } else {
            p.filter = ALL;
        }
    }
}

/// bed_reglist: the lists with filter >= filter, in bucket order: (name, intervals). None when there is none.
pub fn reglist(h: &RegHash, filter: i32) -> Option<Vec<(Vec<u8>, Vec<(i64, i64)>)>> {
    let v: Vec<_> = h.iter().filter(|(_, p)| p.filter >= filter).map(|(n, p)| (n.to_vec(), p.a.clone())).collect();
    if v.is_empty() { None } else { Some(v) }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The bucket order is the C's: samtools 1.25 `view -c -M -L many.bed small.bam` warns about the BED's unknown
    /// contigs (ctg_1..ctg_23, then chrY, scaffold_A, HLA-B*07, chrUn_X, put in that order; chrY is known) in this order.
    #[test]
    fn khash_order_is_htslibs() {
        let mut h = RegHash::default();
        let names: Vec<Vec<u8>> = (1..=23)
            .map(|i| format!("ctg_{i}").into_bytes())
            .chain([b"chrY".to_vec(), b"scaffold_A".to_vec(), b"HLA-B*07".to_vec(), b"chrUn_X".to_vec()])
            .collect();
        for n in &names {
            h.insert(n, 1, 10);
        }
        let order: Vec<String> = h.iter().map(|(n, _)| String::from_utf8_lossy(n).into_owned()).filter(|n| n != "chrY").collect();
        let c = "ctg_13 HLA-B*07 ctg_20 ctg_14 ctg_2 ctg_9 ctg_17 chrUn_X ctg_18 ctg_6 ctg_12 scaffold_A ctg_21 ctg_3 ctg_22 ctg_16 ctg_7 \
                 ctg_11 ctg_4 ctg_23 ctg_15 ctg_1 ctg_8 ctg_10 ctg_19 ctg_5";
        assert_eq!(order.join(" "), c.split_whitespace().collect::<Vec<_>>().join(" "));
        for n in &names {
            assert!(h.list(n).is_some());
        }
    }

    #[test]
    fn unify_and_overlap() {
        let mut h = RegHash::default();
        for (b, e) in [(10, 20), (15, 30), (30, 40), (50, 60), (52, 55)] {
            h.insert(b"c", b, e);
        }
        h.index().unwrap();
        assert!(overlap(&h, b"c", 39, 45));
        assert!(!overlap(&h, b"c", 40, 50));
        unify(&mut h);
        assert_eq!(h.list(b"c").unwrap().a, vec![(10, 40), (50, 60)]);
    }

    #[test]
    fn scan_like_sscanf() {
        let (mut b, mut e) = (0, 0);
        assert_eq!(scan_two(b" 5\t9 x", &mut b, &mut e), 2);
        assert_eq!((b, e), (5, 9));
        assert_eq!(scan_two(b"7", &mut b, &mut e), 1);
        assert_eq!(scan_two(b"x", &mut b, &mut e), 0);
        assert_eq!(scan_two(b"-1 3", &mut b, &mut e), 2);
        assert_eq!(b, u64::MAX);
    }
}
