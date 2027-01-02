//! htslib's VCF/BCF header (bcf_hdr_t): parsing, registration, formatting, subsetting.
//! Ported from htslib 1.25 vcf.c, following the Go port's internal/vcf/hdr.go.

use std::collections::{HashMap, HashSet};

pub const HL_FLT: usize = 0;
pub const HL_INFO: usize = 1;
pub const HL_FMT: usize = 2;
pub const HL_CTG: usize = 3;
pub const HL_STR: usize = 4;
pub const HL_GEN: usize = 5;

pub const HT_FLAG: u32 = 0;
pub const HT_INT: u32 = 1;
pub const HT_REAL: u32 = 2;
pub const HT_STR: u32 = 3;

pub const VL_FIXED: u32 = 0;
pub const VL_VAR: u32 = 1;
pub const VL_A: u32 = 2;
pub const VL_G: u32 = 3;
pub const VL_R: u32 = 4;
pub const VL_P: u32 = 5;
pub const VL_LA: u32 = 6;
pub const VL_LG: u32 = 7;
pub const VL_LR: u32 = 8;
pub const VL_M: u32 = 9;

pub const VCF42: i32 = 0x040002;
pub const VCF43: i32 = 0x040003;
pub const VCF44: i32 = 0x040004;

pub const INFO_UNDEF: u32 = 15;

pub fn warn(s: &str) {
    eprintln!("{}", s);
}

#[derive(Clone, Debug, Default)]
pub struct Hrec {
    pub typ: i32,
    pub key: Vec<u8>,
    pub value: Vec<u8>,
    pub keys: Vec<Vec<u8>>,
    pub vals: Vec<Vec<u8>>,
    pub has_value: bool,
}

impl Hrec {
    pub fn find_key(&self, k: &[u8]) -> Option<usize> {
        self.keys.iter().position(|x| x == k)
    }
    fn set_type(&mut self) {
        self.typ = match self.key.as_slice() {
            b"contig" => HL_CTG as i32,
            b"INFO" => HL_INFO as i32,
            b"FILTER" => HL_FLT as i32,
            b"FORMAT" => HL_FMT as i32,
            _ if !self.keys.is_empty() => HL_STR as i32,
            _ => HL_GEN as i32,
        };
    }
    pub fn format(&self, is_bcf: bool, b: &mut Vec<u8>) {
        b.extend_from_slice(b"##");
        b.extend_from_slice(&self.key);
        if !self.has_value {
            b.extend_from_slice(b"=<");
            let mut n = 0;
            for (j, k) in self.keys.iter().enumerate() {
                if !is_bcf && k == b"IDX" {
                    continue;
                }
                if n > 0 {
                    b.push(b',');
                }
                b.extend_from_slice(k);
                b.push(b'=');
                b.extend_from_slice(&self.vals[j]);
                n += 1;
            }
            b.extend_from_slice(b">\n");
        } else {
            b.push(b'=');
            b.extend_from_slice(&self.value);
            b.push(b'\n');
        }
    }
}

/// bcf_idinfo_t: info words for FLT/INFO/FMT (for contigs the length), the header lines (indexes into hrecs).
#[derive(Clone, Debug)]
pub struct IdInfo {
    pub info: [u32; 3],
    pub len: i64,
    pub hrec: [Option<usize>; 3],
    pub id: i64,
}

impl IdInfo {
    fn new() -> Self {
        IdInfo { info: [INFO_UNDEF; 3], len: 0, hrec: [None; 3], id: -1 }
    }
}

/// The dictionaries' hash: eight bytes at a time, multiply and rotate (names are short).
#[derive(Clone, Copy, Debug, Default)]
pub struct Fx;
pub struct FxH(u64);
impl std::hash::BuildHasher for Fx {
    type Hasher = FxH;
    fn build_hasher(&self) -> FxH {
        FxH(0)
    }
}
impl std::hash::Hasher for FxH {
    fn write(&mut self, mut b: &[u8]) {
        while b.len() >= 8 {
            self.write_u64(u64::from_le_bytes(b[..8].try_into().unwrap()));
            b = &b[8..];
        }
        if !b.is_empty() {
            let mut x = [0u8; 8];
            x[..b.len()].copy_from_slice(b);
            self.write_u64(u64::from_le_bytes(x));
        }
    }
    fn write_u64(&mut self, x: u64) {
        self.0 = (self.0.rotate_left(5) ^ x).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
    fn write_usize(&mut self, x: usize) {
        self.write_u64(x as u64);
    }
    fn finish(&self) -> u64 {
        self.0 ^ self.0 >> 32
    }
}

#[derive(Clone, Debug, Default)]
pub struct Header {
    pub hrecs: Vec<Hrec>,
    id_dict: HashMap<Vec<u8>, usize, Fx>,
    ctg_dict: HashMap<Vec<u8>, usize, Fx>,
    pub ids: Vec<Vec<u8>>,
    id_vals: Vec<Option<IdInfo>>,
    pub ctgs: Vec<Vec<u8>>,
    ctg_vals: Vec<Option<IdInfo>>,
    pub samples: Vec<Vec<u8>>,
    samp_idx: HashMap<Vec<u8>, usize>,
    gens: HashSet<Vec<u8>>,
    pub version: i32,
    /// Which of the file's samples are read, when not all (set_samples).
    pub keep: Option<Vec<bool>>,
}

pub fn type_of(info: u32) -> u32 {
    info >> 4 & 0xf
}
pub fn length_of(info: u32) -> u32 {
    info >> 8 & 0xf
}
pub fn number_of(info: u32) -> u32 {
    info >> 12
}

fn valid_ctg(c: u8) -> bool {
    c.is_ascii_alphanumeric() || b"!#$%&*+./:;=?@^_|~-".contains(&c)
}
fn valid_tag(c: u8) -> bool {
    c.is_ascii_alphanumeric() || c == b'_' || c == b'.'
}
pub fn is_space(c: u8) -> bool {
    c == b' ' || (b'\t'..=b'\r').contains(&c)
}

fn is_escaped(s: &[u8], min: usize, i: usize) -> bool {
    let mut n = 0;
    let mut i = i as isize - 1;
    while i >= min as isize && s[i as usize] == b'\\' {
        n += 1;
        i -= 1;
    }
    n % 2 == 1
}

/// bcf_hdr_parse_line: the record and the bytes used (Some(n>0) with None: malformed line skipped; 0: not a ## line).
pub fn parse_line(line: &[u8]) -> (Option<Hrec>, usize) {
    if line.len() < 2 || line[0] != b'#' || line[1] != b'#' {
        return (None, 0);
    }
    let at = |i: usize| -> u8 { if i < line.len() { line[i] } else { 0 } };
    let eol = |mut q: usize| -> usize {
        while q < line.len() && line[q] != b'\n' {
            q += 1;
        }
        if q < line.len() { q + 1 } else { q }
    };
    let mut p = 2;
    let mut q = p;
    while q < line.len() && line[q] != b'=' && line[q] != b'\n' {
        q += 1;
    }
    if q >= line.len() || line[q] != b'=' || q == p {
        warn("[W::bcf_hdr_parse_line] Could not parse header line: missing '='");
        return (None, eol(q));
    }
    let mut h = Hrec { key: line[p..q].to_vec(), typ: -1, ..Default::default() };
    q += 1;
    p = q;
    if p >= line.len() || line[p] != b'<' {
        while q < line.len() && line[q] != b'\n' {
            q += 1;
        }
        h.value = line[p..q].to_vec();
        h.has_value = true;
        if q < line.len() {
            q += 1;
        }
        return (Some(h), q);
    }
    let mut nopen = 1;
    while at(q) != 0 && at(q) != b'\n' && nopen > 0 {
        q += 1;
        p = q;
        while at(q) == b' ' {
            p += 1;
            q += 1;
        }
        if p == q && at(q) != 0 && (at(q).is_ascii_alphabetic() || at(q) == b'_') {
            q += 1;
            while at(q) != 0 && (at(q).is_ascii_alphanumeric() || at(q) == b'_' || at(q) == b'.') {
                q += 1;
            }
        }
        let n = q - p;
        let mut m = 0;
        while at(q) == b' ' {
            q += 1;
            m += 1;
        }
        if at(q) != b'=' || n == 0 {
            warn("[W::bcf_hdr_parse_line] Could not parse header line: missing '='");
            return (None, eol(q));
        }
        h.keys.push(line[p..q - m].to_vec());
        h.vals.push(Vec::new());
        q += 1;
        p = q;
        while at(q) == b' ' {
            p += 1;
            q += 1;
        }
        let mut quoted = false;
        let mut ending = 0u8;
        match at(p) {
            b'"' => {
                quoted = true;
                ending = b'"';
                p += 1;
            }
            b'[' => {
                quoted = true;
                ending = b']';
            }
            _ => {}
        }
        if quoted {
            q += 1;
        }
        while at(q) != 0 && at(q) != b'\n' {
            if quoted {
                if at(q) == ending && !is_escaped(line, p, q) {
                    break;
                }
            } else {
                if at(q) == b'<' {
                    nopen += 1;
                }
                if at(q) == b'>' {
                    nopen -= 1;
                }
                if nopen == 0 {
                    break;
                }
                if at(q) == b',' && nopen == 1 {
                    break;
                }
            }
            q += 1;
        }
        let mut r = q;
        if quoted && ending == b']' {
            if at(q) == ending {
                r += 1;
                q += 1;
                quoted = false;
            } else {
                warn("[W::bcf_hdr_parse_line] Could not parse header line: missing ']'");
                return (None, eol(q));
            }
        }
        while r > p && line[r - 1] == b' ' {
            r -= 1;
        }
        if r < p {
            r = p;
        }
        let mut v = line[p..r.min(line.len())].to_vec();
        if quoted {
            let mut w = Vec::with_capacity(v.len() + 2);
            w.push(b'"');
            w.append(&mut v);
            w.push(b'"');
            v = w;
        }
        *h.vals.last_mut().unwrap() = v;
        if quoted && at(q) == ending {
            q += 1;
        }
        if at(q) == b'>' {
            if nopen > 0 {
                nopen -= 1;
            }
            q += 1;
        }
    }
    if nopen > 0 {
        warn("[W::bcf_hdr_parse_line] Could not parse header line: incomplete");
        return (None, eol(q));
    }
    while at(q) != 0 && at(q) != b'\n' {
        q += 1;
    }
    if q < line.len() {
        q += 1;
    }
    (Some(h), q)
}

fn parse_idx(s: &[u8]) -> Option<i64> {
    let t = std::str::from_utf8(s).ok()?;
    let n: i64 = t.parse().ok()?;
    if n < 0 || n >= (1i64 << 31) - 2 {
        return None;
    }
    Some(n)
}

/// strtoll(s, &end, 10): value and bytes used (0: none).
pub fn strtoll(s: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let mut j = i;
    let mut neg = false;
    if j < s.len() && (s[j] == b'-' || s[j] == b'+') {
        neg = s[j] == b'-';
        j += 1;
    }
    let mut k = j;
    let mut v: u64 = 0;
    let mut over = false;
    while k < s.len() && s[k].is_ascii_digit() {
        let d = (s[k] - b'0') as u64;
        if v > (1u64 << 63) / 10 || v * 10 + d > 1u64 << 63 {
            over = true;
        }
        v = v.wrapping_mul(10).wrapping_add(d);
        k += 1;
    }
    if k == j {
        return (0, 0);
    }
    if over {
        return (if neg { i64::MIN } else { i64::MAX }, k);
    }
    if neg {
        return ((v as i64).wrapping_neg(), k);
    }
    if v == 1u64 << 63 {
        return (i64::MAX, k);
    }
    (v as i64, k)
}

fn scan_int(s: &[u8]) -> Option<i64> {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let mut j = i;
    if j < s.len() && (s[j] == b'-' || s[j] == b'+') {
        j += 1;
    }
    let mut k = j;
    while k < s.len() && s[k].is_ascii_digit() {
        k += 1;
    }
    if k == j {
        return None;
    }
    let (v, _) = strtoll(&s[i..k]);
    Some(v as i32 as i64)
}

/// bcf_get_version on a ##fileformat value: "VCFv" anywhere, then strtol of the major and of what follows the next
/// '.'; each must have digits and be in 0..1000. Otherwise a warning and 4.2. As (major << 16) | minor.
fn version_of(v: &[u8]) -> i32 {
    let num = |s: &[u8]| -> Option<i32> {
        let (n, k) = strtoll(s);
        (k > 0 && (0..1000).contains(&n)).then_some(n as i32)
    };
    let parsed = v.windows(4).position(|w| w == b"VCFv").and_then(|p| {
        let major = &v[p + 4..];
        let dot = major.iter().position(|&c| c == b'.')?;
        Some((num(major)? << 16) | num(&major[dot + 1..])?)
    });
    parsed.unwrap_or_else(|| {
        crate::hts::hts_log_warning("bcf_get_version", "Couldn't get VCF version, considering as 4.2");
        VCF42
    })
}

impl Header {
    pub fn new() -> Self {
        Header { version: VCF42, ..Default::default() }
    }
    pub fn n_samples(&self) -> usize {
        self.samples.len()
    }
    /// The id of a FILTER/INFO/FORMAT key, or -1.
    pub fn id(&self, key: &[u8]) -> i32 {
        match self.id_dict.get(key) {
            Some(&i) => i as i32,
            None => -1,
        }
    }
    pub fn id_info(&self, id: i32, hl: usize) -> u32 {
        if id < 0 || id as usize >= self.id_vals.len() {
            return INFO_UNDEF;
        }
        match &self.id_vals[id as usize] {
            Some(v) => v.info[hl],
            None => INFO_UNDEF,
        }
    }
    pub fn id_hrec(&self, id: i32, hl: usize) -> Option<&Hrec> {
        if id < 0 || id as usize >= self.id_vals.len() {
            return None;
        }
        self.id_vals[id as usize].as_ref()?.hrec[hl].map(|i| &self.hrecs[i])
    }
    /// bcf_hdr_get_hrec(hdr, type, "ID", id, NULL) for FILTER/INFO/FORMAT/contig: the record the dictionary holds.
    pub fn get_hrec_by_id(&self, hl: usize, id: &[u8]) -> Option<&Hrec> {
        if hl == HL_CTG {
            let &i = self.ctg_dict.get(id)?;
            return self.ctg_vals.get(i)?.as_ref()?.hrec[0].map(|r| &self.hrecs[r]);
        }
        let &i = self.id_dict.get(id)?;
        self.id_vals.get(i)?.as_ref()?.hrec[hl].map(|r| &self.hrecs[r])
    }
    pub fn id_defined(&self, id: i32) -> bool {
        id >= 0 && (id as usize) < self.id_vals.len() && self.id_vals[id as usize].is_some()
    }
    pub fn rid(&self, name: &[u8]) -> i32 {
        match self.ctg_dict.get(name) {
            Some(&i) => i as i32,
            None => -1,
        }
    }
    pub fn ctg_len(&self, rid: i32) -> i64 {
        if rid < 0 || rid as usize >= self.ctg_vals.len() {
            return 0;
        }
        self.ctg_vals[rid as usize].as_ref().map(|v| v.len).unwrap_or(0)
    }
    pub fn n_ctg(&self) -> usize {
        self.ctgs.len()
    }
    pub fn ctg_name(&self, rid: i32) -> &[u8] {
        if rid < 0 || rid as usize >= self.ctgs.len() { b"" } else { &self.ctgs[rid as usize] }
    }

    fn set_idx(&mut self, is_ctg: bool, tag: &[u8], mut v: IdInfo) -> Option<usize> {
        let (ids, vals) = if is_ctg { (&mut self.ctgs, &mut self.ctg_vals) } else { (&mut self.ids, &mut self.id_vals) };
        if v.id == -1 {
            v.id = ids.len() as i64;
        } else if (v.id as usize) < ids.len() && !ids[v.id as usize].is_empty() {
            warn(&format!(
                "[E::bcf_hdr_set_idx] Conflicting IDX={} lines in the header dictionary, the new tag is {}",
                v.id,
                String::from_utf8_lossy(tag)
            ));
            return None;
        }
        let id = v.id as usize;
        while ids.len() <= id {
            ids.push(Vec::new());
            vals.push(None);
        }
        ids[id] = tag.to_vec();
        vals[id] = Some(v);
        Some(id)
    }

    /// Registers a contig line; `ri` is the index the record will get in hrecs.
    fn register_ctg(&mut self, r: &mut Hrec, ri: usize) -> i32 {
        let Some(ii) = r.find_key(b"ID") else { return 0 };
        let id = r.vals[ii].clone();
        let say = |m: &str| crate::hts::hts_log_warning("bcf_hdr_register_hrec_ctg", m);
        let mut ln = 0i64;
        if let Some(li) = r.find_key(b"length") {
            let mut s: &[u8] = &r.vals[li];
            if s.first() == Some(&b'"') {
                s = &s[1..];
            }
            let (v, n) = strtoll(s);
            ln = v;
            if n == 0 || v < 0 {
                let (id, l) = (String::from_utf8_lossy(&id), String::from_utf8_lossy(&r.vals[li]));
                say(&format!("Could not parse the length attribute of contig \"{id}\": \"{l}\". Using zero."));
                ln = 0;
            }
        }
        if let Some(&old) = self.ctg_dict.get(&id) {
            if self.ctg_vals[old].as_ref().map(|v| v.hrec[0].is_some()).unwrap_or(false) {
                return 0;
            }
        }
        let mut idx = -1i64;
        if let Some(xi) = r.find_key(b"IDX") {
            match parse_idx(&r.vals[xi]) {
                Some(v) => idx = v,
                None => {
                    say("Error parsing the IDX tag, skipping");
                    return 0;
                }
            }
        }
        let mut v = IdInfo::new();
        v.id = idx;
        v.len = ln;
        v.hrec[0] = Some(ri);
        let Some(nid) = self.set_idx(true, &id, v) else { return -1 };
        self.ctg_dict.insert(id, nid);
        if idx == -1 {
            r.keys.push(b"IDX".to_vec());
            r.vals.push(nid.to_string().into_bytes());
        }
        1
    }

    fn register_info(&mut self, r: &mut Hrec, ri: usize) -> i32 {
        let mut id: Option<Vec<u8>> = None;
        let mut typ = u32::MAX;
        let mut vl = u32::MAX;
        let mut num: i64 = -1;
        let mut idx: i64 = -1;
        let is_fmt = r.typ == HL_FMT as i32;
        let say = |m: &str| crate::hts::hts_log_warning("bcf_hdr_register_hrec_info", m);
        for i in 0..r.keys.len() {
            let v = &r.vals[i];
            match r.keys[i].as_slice() {
                b"ID" => id = Some(v.clone()),
                b"IDX" => match parse_idx(v) {
                    Some(x) => idx = x,
                    None => {
                        say("Error parsing the IDX tag, skipping");
                        return 0;
                    }
                },
                b"Type" => {
                    typ = match v.as_slice() {
                        b"Integer" => HT_INT,
                        b"Float" => HT_REAL,
                        b"String" | b"Character" => HT_STR,
                        b"Flag" => HT_FLAG,
                        _ => {
                            let t = String::from_utf8_lossy(v);
                            say(&format!("The type \"{t}\" is not supported, assuming \"String\""));
                            HT_STR
                        }
                    }
                }
                b"Number" => {
                    match v.as_slice() {
                        b"A" => vl = VL_A,
                        b"R" => vl = VL_R,
                        b"G" => vl = VL_G,
                        b"." => vl = VL_VAR,
                        b"P" if is_fmt => vl = VL_P,
                        b"LA" if is_fmt => vl = VL_LA,
                        b"LR" if is_fmt => vl = VL_LR,
                        b"LG" if is_fmt => vl = VL_LG,
                        b"M" if is_fmt => vl = VL_M,
                        _ => {
                            if let Some(n) = scan_int(v) {
                                num = n;
                                vl = VL_FIXED;
                            }
                        }
                    }
                    if vl != VL_FIXED {
                        num = 0xfffff;
                    }
                }
                _ => {}
            }
        }
        if r.typ == HL_INFO as i32 || r.typ == HL_FMT as i32 {
            let what = if is_fmt { "A FORMAT" } else { "An INFO" };
            if typ == u32::MAX {
                say(&format!("{what} field has no Type defined. Assuming String"));
                typ = HT_STR;
            }
            if vl == u32::MAX {
                say(&format!("{what} field has no Number defined. Assuming '.'"));
                vl = VL_VAR;
            }
            if typ == HT_FLAG && (vl != VL_FIXED || num != 0) {
                let id = id.as_deref().map_or("(null)".into(), String::from_utf8_lossy);
                say(&format!("The definition of Flag \"{}/{id}\" is invalid, forcing Number=0", &what[what.find(' ').unwrap() + 1..]));
                vl = VL_FIXED;
                num = 0;
            }
        }
        let info: u32 = ((num as u32) & 0xfffff) << 12 | (vl & 0xf) << 8 | (typ & 0xf) << 4 | (r.typ as u32) & 0xf;
        let Some(id) = id else { return 0 };
        let ht = (info & 0xf) as usize;
        if let Some(&eid) = self.id_dict.get(&id) {
            let v = self.id_vals[eid].as_ref().unwrap();
            if v.hrec[ht].is_some() {
                if id == b"PASS" && ht == HL_FLT && self.hrecs.len() > 1 && self.hrecs[1].typ == HL_FLT as i32 {
                    if idx == -1 {
                        r.keys.push(b"IDX".to_vec());
                        r.vals.push(eid.to_string().into_bytes());
                    }
                    // The file's own PASS line takes the place of the default one (hrec[1]).
                    self.hrecs[1] = r.clone();
                    self.id_vals[eid].as_mut().unwrap().hrec[ht] = Some(1);
                }
                return 0;
            }
            let v = self.id_vals[eid].as_mut().unwrap();
            v.info[ht] = info;
            v.hrec[ht] = Some(ri);
            if idx == -1 {
                r.keys.push(b"IDX".to_vec());
                r.vals.push(eid.to_string().into_bytes());
            }
            return 1;
        }
        let mut v = IdInfo::new();
        v.info[ht] = info;
        v.hrec[ht] = Some(ri);
        v.id = idx;
        let Some(nid) = self.set_idx(false, &id, v) else { return -1 };
        self.id_dict.insert(id, nid);
        if idx == -1 {
            r.keys.push(b"IDX".to_vec());
            r.vals.push(nid.to_string().into_bytes());
        }
        1
    }

    fn register(&mut self, r: &mut Hrec, ri: usize) -> i32 {
        r.set_type();
        match r.typ as usize {
            HL_CTG => self.register_ctg(r, ri),
            HL_INFO | HL_FLT | HL_FMT => self.register_info(r, ri),
            HL_STR => 1,
            _ => 0,
        }
    }

    fn check(&self, r: &mut Hrec) {
        r.set_type();
        let i = r.find_key(b"ID");
        match r.typ as usize {
            HL_CTG => {
                let Some(i) = i else {
                    warn("[W::bcf_hrec_check] Missing ID attribute in one or more header lines");
                    return;
                };
                let v = &r.vals[i];
                let bad = v.is_empty() || v[0] == b'*' || v[0] == b'=' || !v.iter().all(|&c| valid_ctg(c));
                if bad {
                    warn(&format!("[W::bcf_hrec_check] Invalid contig name: \"{}\"", String::from_utf8_lossy(v)));
                }
            }
            HL_INFO | HL_FMT => {
                let Some(i) = i else {
                    warn("[W::bcf_hrec_check] Missing ID attribute in one or more header lines");
                    return;
                };
                let v = &r.vals[i];
                if r.typ == HL_INFO as i32 && v == b"1000G" {
                    return;
                }
                let bad = v.is_empty() || v[0] == b'.' || v[0].is_ascii_digit() || !v.iter().all(|&c| valid_tag(c));
                if bad {
                    warn(&format!("[W::bcf_hrec_check] Invalid tag name: \"{}\"", String::from_utf8_lossy(v)));
                }
            }
            _ => {}
        }
    }

    /// bcf_hdr_add_hrec: 1 when added and registered, 0 otherwise, -1 on error.
    pub fn add_hrec(&mut self, mut r: Hrec) -> i32 {
        self.check(&mut r);
        let ri = self.hrecs.len();
        let res = self.register(&mut r, ri);
        if res < 0 {
            return -1;
        }
        let mut key: Vec<u8> = Vec::new();
        if res == 0 {
            if r.typ != HL_GEN as i32 {
                return 0;
            }
            key.extend_from_slice(b"##");
            key.extend_from_slice(&r.key);
            key.push(b'=');
            key.extend_from_slice(&r.value);
            if self.gens.contains(&key) {
                return 0;
            }
            if r.key == b"fileformat" {
                self.version = version_of(&r.value);
            }
        }
        if r.typ == HL_STR as i32 {
            if let Some(i) = r.find_key(b"ID") {
                key.clear();
                key.extend_from_slice(b"##");
                key.extend_from_slice(&r.key);
                key.extend_from_slice(b"=<ID=");
                key.extend_from_slice(&r.vals[i]);
                key.push(b'>');
                if self.gens.contains(&key) {
                    return 0;
                }
            }
        }
        if !key.is_empty() {
            self.gens.insert(key);
        }
        let is_gen = r.typ == HL_GEN as i32;
        self.hrecs.push(r);
        if is_gen { 0 } else { 1 }
    }

    /// bcf_hdr_append.
    pub fn append(&mut self, line: &[u8]) -> bool {
        match parse_line(line).0 {
            Some(r) => self.add_hrec(r) >= 0,
            None => false,
        }
    }

    pub fn add_sample(&mut self, s: &[u8]) -> bool {
        if s.iter().all(|&c| is_space(c)) {
            return false;
        }
        if self.samp_idx.contains_key(s) {
            warn(&format!("[E::bcf_hdr_add_sample_len] Duplicated sample name '{}'", String::from_utf8_lossy(s)));
            return false;
        }
        self.samp_idx.insert(s.to_vec(), self.samples.len());
        self.samples.push(s.to_vec());
        true
    }

    /// bcf_hdr_set_samples: from here on only these samples, or all but these, are read and are in the header. The
    /// number (from 1) of the first name that the header does not have, 0 when it has them all.
    pub fn set_samples(&mut self, names: &[Vec<u8>], negate: bool) -> usize {
        let mut keep = vec![negate; self.samples.len()];
        let mut missing = 0;
        for (i, n) in names.iter().enumerate() {
            match self.samp_idx.get(n) {
                Some(&j) => keep[j] = !negate,
                None if missing == 0 => missing = i + 1,
                None => {}
            }
        }
        let mut k = keep.iter();
        self.samples.retain(|_| *k.next().unwrap());
        self.samp_idx = self.samples.iter().cloned().enumerate().map(|(i, s)| (s, i)).collect();
        // with none left htslib forgets which they were, so that a BCF record keeps the columns of all
        self.keep = Some(keep).filter(|_| !self.samples.is_empty());
        missing
    }

    pub fn sample_index(&self, s: &[u8]) -> i32 {
        self.samp_idx.get(s).map(|&i| i as i32).unwrap_or(-1)
    }

    fn parse_sample_line(&mut self, s: &[u8]) -> bool {
        const MANDATORY: &[u8] = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        // htslib's messages print the text from #CHROM on as it is, its final newline included.
        let text = s;
        let mut s = s;
        while s.last() == Some(&b'\n') {
            s = &s[..s.len() - 1];
        }
        if !s.starts_with(MANDATORY) {
            warn(&format!(
                "[E::bcf_hdr_parse_sample_line] Could not parse the \"#CHROM..\" line, either the fields are incorrect or spaces are present instead of tabs:\n\t{}",
                String::from_utf8_lossy(text)
            ));
            return false;
        }
        if s.len() == MANDATORY.len() {
            return true;
        }
        let rest = &s[MANDATORY.len()..];
        let bad = || {
            warn(&format!(
                "[E::bcf_hdr_parse_sample_line] Could not parse the \"#CHROM..\" line, either FORMAT is missing or spaces are present instead of tabs:\n\t{}",
                String::from_utf8_lossy(text)
            ));
            false
        };
        // htslib wants "\tFORMAT\t": FORMAT that ends the line, with no sample after it, is refused.
        if !rest.starts_with(b"\tFORMAT\t") {
            return bad();
        }
        let rest = &rest[8..];
        if rest.is_empty() {
            return true;
        }
        for name in rest.split(|&c| c == b'\t') {
            if !self.add_sample(name) {
                return false;
            }
        }
        true
    }

    /// bcf_hdr_parse on the header text (lines up to and including #CHROM).
    pub fn parse(text: &[u8]) -> Option<Header> {
        let mut h = Header::new();
        let (first, _) = parse_line(text);
        if first.as_ref().map(|f| f.key != b"fileformat").unwrap_or(true) {
            warn("[W::bcf_hdr_parse] The first line should be ##fileformat; is the VCF/BCF header broken?");
        }
        if let Some(f) = first {
            if h.add_hrec(f) < 0 {
                return None;
            }
        }
        let (pass, _) = parse_line(b"##FILTER=<ID=PASS,Description=\"All filters passed\">");
        h.add_hrec(pass.unwrap());
        let mut p = 0;
        loop {
            loop {
                let (r, n) = parse_line(&text[p..]);
                match r {
                    None => {
                        if n > 0 {
                            p += n;
                            continue;
                        }
                        break;
                    }
                    Some(r) => {
                        if h.add_hrec(r) < 0 {
                            return None;
                        }
                        p += n;
                    }
                }
            }
            let t = &text[p..];
            if t.starts_with(b"#CHROM\t") || t.starts_with(b"#CHROM ") {
                break;
            }
            let eol = t.iter().position(|&c| c == b'\n');
            if !t.is_empty() {
                let line = match eol {
                    Some(e) => &t[..e],
                    None => t,
                };
                warn(&format!("[W::bcf_hdr_parse] Could not parse header line: \"{}\"", String::from_utf8_lossy(line)));
            }
            match eol {
                None => {
                    warn("[E::bcf_hdr_parse] Could not find the header line with sample names, please check the input");
                    return None;
                }
                Some(e) => p += e + 1,
            }
        }
        if !h.parse_sample_line(&text[p..]) {
            return None;
        }
        h.check_sanity();
        Some(h)
    }

    /// bcf_hdr_check_sanity (vcf.c, end of bcf_hdr_parse): a warning for each reserved INFO/FORMAT tag declared with
    /// another Number or Type than the specification's, once per tag in the life of the process.
    fn check_sanity(&self) {
        use std::sync::atomic::{AtomicBool, Ordering};
        // (name, Number as written, its BCF_VL_*, the version it is defined in, its BCF_HT_*)
        type Tag = (&'static str, &'static str, u32, i32, u32);
        const INFO: [Tag; 21] = [
            ("AD", "R", VL_R, VCF42, HT_INT),
            ("ADF", "R", VL_R, VCF42, HT_INT),
            ("ADR", "R", VL_R, VCF42, HT_INT),
            ("AC", "A", VL_A, VCF42, HT_INT),
            ("AF", "A", VL_A, VCF42, HT_REAL),
            ("CIGAR", "A", VL_A, VCF42, HT_STR),
            ("AA", "1", VL_FIXED, VCF42, HT_STR),
            ("AN", "1", VL_FIXED, VCF42, HT_INT),
            ("BQ", "1", VL_FIXED, VCF42, HT_REAL),
            ("DB", "0", VL_FIXED, VCF42, HT_FLAG),
            ("DP", "1", VL_FIXED, VCF42, HT_INT),
            ("END", "1", VL_FIXED, VCF42, HT_INT),
            ("H2", "0", VL_FIXED, VCF42, HT_FLAG),
            ("H3", "0", VL_FIXED, VCF42, HT_FLAG),
            ("MQ", "1", VL_FIXED, VCF42, HT_REAL),
            ("MQ0", "1", VL_FIXED, VCF42, HT_INT),
            ("NS", "1", VL_FIXED, VCF42, HT_INT),
            ("SB", "4", VL_FIXED, VCF42, HT_INT),
            ("SOMATIC", "0", VL_FIXED, VCF42, HT_FLAG),
            ("VALIDATED", "0", VL_FIXED, VCF42, HT_FLAG),
            ("1000G", "0", VL_FIXED, VCF42, HT_FLAG),
        ];
        const VCF45: i32 = 0x040005;
        const FMT: [Tag; 27] = [
            ("AD", "R", VL_R, VCF42, HT_INT),
            ("ADF", "R", VL_R, VCF42, HT_INT),
            ("ADR", "R", VL_R, VCF42, HT_INT),
            ("EC", "A", VL_A, VCF42, HT_INT),
            ("GL", "G", VL_G, VCF42, HT_REAL),
            ("GP", "G", VL_G, VCF42, HT_REAL),
            ("PL", "G", VL_G, VCF42, HT_INT),
            ("PP", "G", VL_G, VCF42, HT_INT),
            ("DP", "1", VL_FIXED, VCF42, HT_INT),
            ("LEN", "1", VL_FIXED, VCF42, HT_INT),
            ("FT", "1", VL_FIXED, VCF42, HT_STR),
            ("GQ", "1", VL_FIXED, VCF42, HT_INT),
            ("GT", "1", VL_FIXED, VCF42, HT_STR),
            ("HQ", "2", VL_FIXED, VCF42, HT_INT),
            ("MQ", "1", VL_FIXED, VCF42, HT_INT),
            ("PQ", "1", VL_FIXED, VCF42, HT_INT),
            ("PS", "1", VL_FIXED, VCF42, HT_INT),
            ("PSL", "P", VL_P, VCF44, HT_STR),
            ("PSO", "P", VL_P, VCF44, HT_INT),
            ("PSQ", "P", VL_P, VCF44, HT_INT),
            ("LGL", "LG", VL_LG, VCF45, HT_INT),
            ("LGP", "LG", VL_LG, VCF45, HT_INT),
            ("LPL", "LG", VL_LG, VCF45, HT_INT),
            ("LPP", "LG", VL_LG, VCF45, HT_INT),
            ("LEC", "LA", VL_LA, VCF45, HT_INT),
            ("LAD", "LR", VL_LR, VCF45, HT_INT),
            ("LADF", "LR", VL_LR, VCF45, HT_INT),
        ];
        static INFO_WARNED: [AtomicBool; 21] = [const { AtomicBool::new(false) }; 21];
        static FMT_WARNED: [AtomicBool; 27] = [const { AtomicBool::new(false) }; 27];
        const TYPES: [&str; 4] = ["Flag", "Integer", "Float", "String"];
        // atoi of the Number as written: 0 for the letters.
        let atoi = |s: &str| s.parse::<u32>().unwrap_or(0);
        if !self.hrecs.iter().any(|r| r.typ == HL_GEN as i32 && r.key == b"fileformat") {
            crate::hts::hts_log_warning("bcf_hdr_get_version", "No version string found, assuming VCFv4.2");
        }
        let version = self.version;
        for (hl, tags, warned) in [(HL_INFO, &INFO[..], &INFO_WARNED[..]), (HL_FMT, &FMT[..], &FMT_WARNED[..])] {
            for (i, &(name, num_str, number, tag_version, typ)) in tags.iter().enumerate() {
                if warned[i].load(Ordering::Relaxed) {
                    continue;
                }
                let id = self.id(name.as_bytes());
                let info = self.id_info(id, hl);
                if id < 0 || info & 0xf == 0xf {
                    continue;
                }
                let (len, n) = (length_of(info), number_of(info));
                let mut w = false;
                if len != number {
                    w = if hl == HL_INFO {
                        len != VL_VAR
                    } else {
                        (version < VCF44 && len != VL_VAR) || (version >= VCF44 && version >= tag_version)
                    };
                } else if len == VL_FIXED && n != atoi(num_str) {
                    w = true;
                }
                if w {
                    warned[i].store(true, Ordering::Relaxed);
                    crate::hts::hts_log_warning("bcf_hdr_check_sanity", &format!("{} should be declared as Number={}", name, num_str));
                }
                if type_of(info) != typ {
                    crate::hts::hts_log_warning(
                        "bcf_hdr_check_sanity",
                        &format!("{} should be declared as Type={}", name, TYPES[typ as usize]),
                    );
                    warned[i].store(true, Ordering::Relaxed);
                }
            }
        }
    }

    /// bcf_hdr_format (is_bcf keeps the IDX keys).
    pub fn format(&self, is_bcf: bool) -> Vec<u8> {
        let mut b = Vec::new();
        for r in &self.hrecs {
            r.format(is_bcf, &mut b);
        }
        b.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
        if !self.samples.is_empty() {
            b.extend_from_slice(b"\tFORMAT");
            for s in &self.samples {
                b.push(b'\t');
                b.extend_from_slice(s);
            }
        }
        b.push(b'\n');
        b
    }

    /// bcf_hdr_merge(dst, src) with dst given: src's lines dst lacks are added (generic lines by key, structured
    /// ones by type and ID, other STR lines by key and ID; a newer ##fileformat wins), with htslib's warnings for
    /// INFO/FORMAT tags defined with another length or type. Samples are not merged.
    pub fn merge(&mut self, src: &Header) {
        let ndst = self.hrecs.len();
        let id_of = |r: &Hrec| r.find_key(b"ID").map(|k| r.vals[k].clone());
        // bcf_hrec_dup: without the IDX key, so the line is numbered in dst.
        let dup = |r: &Hrec| {
            let mut c = r.clone();
            if let Some(k) = c.find_key(b"IDX") {
                c.keys.remove(k);
                c.vals.remove(k);
            }
            c
        };
        let mut have: HashSet<(i32, Vec<u8>, Vec<u8>)> = HashSet::new();
        for r in &self.hrecs {
            if r.typ != HL_GEN as i32
                && let Some(id) = id_of(r)
            {
                have.insert((r.typ, if r.typ == HL_STR as i32 { r.key.clone() } else { Vec::new() }, id));
            }
        }
        for r in &src.hrecs {
            if r.typ == HL_GEN as i32 {
                if r.value.is_empty() {
                    continue;
                }
                match self.hrecs[..ndst].iter().position(|d| d.typ == HL_GEN as i32 && d.key == r.key) {
                    None => {
                        self.add_hrec(dup(r));
                    }
                    Some(j) if r.key == b"fileformat" => {
                        if version_of(&r.value) > version_of(&self.hrecs[j].value) {
                            self.hrecs[j].value = r.value.clone();
                            self.version = version_of(&r.value);
                        }
                    }
                    Some(_) => {}
                }
                continue;
            }
            let Some(id) = id_of(r) else { continue };
            let key = (r.typ, if r.typ == HL_STR as i32 { r.key.clone() } else { Vec::new() }, id);
            if !have.contains(&key) {
                self.add_hrec(dup(r));
                have.insert(key);
            } else if r.typ == HL_INFO as i32 || r.typ == HL_FMT as i32 {
                let hl = r.typ as usize;
                let (a, b) = (src.id_info(src.id(&key.2), hl), self.id_info(self.id(&key.2), hl));
                let name = String::from_utf8_lossy(&key.2);
                if length_of(a) != length_of(b) {
                    warn(&format!("[W::bcf_hdr_merge] Trying to combine \"{name}\" tag definitions of different lengths"));
                }
                if type_of(a) != type_of(b) {
                    warn(&format!("[W::bcf_hdr_merge] Trying to combine \"{name}\" tag definitions of different types"));
                }
            }
        }
    }

    /// bcf_hdr_dup: the header re-parsed from its own BCF text.
    pub fn dup(&self) -> Header {
        Header::parse(&self.format(true)).expect("header dup")
    }

    /// bcf_hdr_subset: keep the samples listed (in the order of the original header); the new header and new->old map.
    pub fn subset(&self, keep: &[Vec<u8>]) -> (Header, Vec<usize>) {
        let set: HashSet<&[u8]> = keep.iter().map(|s| s.as_slice()).collect();
        let txt = self.format(true);
        let body = &txt[..txt.len() - 1];
        let i = body.windows(7).rposition(|w| w == b"\n#CHROM").map(|i| i + 1).unwrap_or(0);
        let mut base = txt[..i].to_vec();
        base.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        let mut n = Header::parse(&base).expect("header subset");
        let mut imap = Vec::new();
        for (j, s) in self.samples.iter().enumerate() {
            if set.contains(s.as_slice()) {
                n.add_sample(s);
                imap.push(j);
            }
        }
        (n, imap)
    }

    pub fn remove_samples(&self) -> Header {
        self.subset(&[]).0
    }
}
