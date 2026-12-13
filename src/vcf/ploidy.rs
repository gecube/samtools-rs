//! bcftools 1.25 ploidy.c: CHROM,FROM,TO,SEX,PLOIDY definitions (a file or a predefined string) queried by position.

use super::hdr::is_space;
use super::regidx::{parse_tab, RegIdx};
use std::collections::HashMap;

#[derive(Clone, Copy)]
pub struct SexPloidy {
    pub sex: usize,
    pub ploidy: i32,
}

pub struct Ploidy {
    pub nsex: usize,
    pub dflt: i32,
    pub min: i32,
    pub max: i32,
    pub sex2dflt: Vec<i32>,
    idx: RegIdx<SexPloidy>,
    sex2id: HashMap<Vec<u8>, usize>,
    pub id2sex: Vec<Vec<u8>>,
}

/// error() of bcftools: the message and exit status 255 (raised as Err to the command).
pub type Fatal = String;

fn strtol_prefix(s: &[u8]) -> (i64, usize) {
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

impl Ploidy {
    fn empty() -> Ploidy {
        Ploidy {
            nsex: 0,
            dflt: 0,
            min: -1,
            max: -1,
            sex2dflt: Vec::new(),
            idx: RegIdx::new(),
            sex2id: HashMap::new(),
            id2sex: Vec::new(),
        }
    }

    /// ploidy_parse + regidx_insert: Ok(false) on a parse error (-2), Err on error().
    fn insert(&mut self, line: &[u8]) -> Result<bool, Fatal> {
        let lossy = || String::from_utf8_lossy(line).into_owned();
        let mut ss = 0;
        while ss < line.len() && is_space(line[ss]) {
            ss += 1;
        }
        let mut region = None;
        let default_def = ss < line.len() && line[ss] == b'*' && (ss + 1 >= line.len() || is_space(line[ss + 1]));
        if !default_def {
            match parse_tab(line) {
                Err(()) => return Ok(false),
                Ok(None) => return Ok(true),
                Ok(Some(r)) => region = Some(r),
            }
        }
        let mut ss = 0;
        while ss < line.len() && is_space(line[ss]) {
            ss += 1;
        }
        for _ in 0..3 {
            while ss < line.len() && !is_space(line[ss]) {
                ss += 1;
            }
            if ss >= line.len() {
                return Ok(false);
            }
            while ss < line.len() && is_space(line[ss]) {
                ss += 1;
            }
        }
        if ss >= line.len() {
            return Ok(false);
        }
        let mut se = ss;
        while se < line.len() && !is_space(line[se]) {
            se += 1;
        }
        if se >= line.len() || se == ss {
            return Err(format!("Could not parse: {}\n", lossy()));
        }
        let sex_name = line[ss..se].to_vec();
        let sex = match self.sex2id.get(&sex_name) {
            Some(&id) => id,
            None => {
                self.nsex += 1;
                self.id2sex.push(sex_name.clone());
                self.sex2id.insert(sex_name, self.nsex - 1);
                self.sex2dflt.push(-1);
                self.nsex - 1
            }
        };
        let ss = se;
        let mut se = se;
        while se < line.len() && is_space(line[se]) {
            se += 1;
        }
        if se >= line.len() {
            return Err(format!("Could not parse: {}\n", lossy()));
        }
        let (v, n) = strtol_prefix(&line[ss..]);
        if n == 0 {
            return Err(format!("Could not parse: {}\n", lossy()));
        }
        let pld = v as i32;
        if self.min < 0 || pld < self.min {
            self.min = pld;
        }
        if self.max < 0 || pld > self.max {
            self.max = pld;
        }
        if default_def {
            self.sex2dflt[sex] = pld;
            return Ok(true);
        }
        let (chr, beg, end) = region.unwrap();
        self.idx.push(&chr, beg, end, SexPloidy { sex, ploidy: pld });
        Ok(true)
    }

    fn set_defaults(&mut self, mut dflt: i32) {
        if let Some(&i) = self.sex2id.get(b"*".as_slice()) {
            dflt = self.sex2dflt[i];
        }
        for d in self.sex2dflt.iter_mut() {
            if *d == -1 {
                *d = dflt;
            }
        }
        self.dflt = dflt;
        if self.min < 0 || dflt < self.min {
            self.min = dflt;
        }
        if self.max < 0 || dflt > self.max {
            self.max = dflt;
        }
        self.idx.finish();
    }

    /// ploidy_init: None when the file cannot be read or a line does not parse.
    pub fn from_file(fname: &str, dflt: i32) -> Result<Option<Ploidy>, Fatal> {
        let mut p = Ploidy::empty();
        let Some(data) = super::call::read_text_file(fname) else { return Ok(None) };
        // hts_getline: lines without the newline (and a CR before it); an empty line ends the loop.
        let mut lines: Vec<&[u8]> = data.split(|&c| c == b'\n').collect();
        if data.last() == Some(&b'\n') {
            lines.pop();
        }
        for l in lines {
            let l = l.strip_suffix(b"\r").unwrap_or(l);
            if l.is_empty() {
                break;
            }
            if !p.insert(l)? {
                return Ok(None);
            }
        }
        p.set_defaults(dflt);
        Ok(Some(p))
    }

    /// ploidy_init_string.
    pub fn from_string(s: &[u8], dflt: i32) -> Result<Ploidy, Fatal> {
        let mut p = Ploidy::empty();
        let mut ss = 0;
        while ss < s.len() {
            while ss < s.len() && is_space(s[ss]) {
                ss += 1;
            }
            let mut se = ss;
            while se < s.len() && s[se] != b'\r' && s[se] != b'\n' {
                se += 1;
            }
            p.insert(&s[ss..se])?;
            while se < s.len() && is_space(s[se]) {
                se += 1;
            }
            ss = se;
        }
        p.set_defaults(dflt);
        Ok(p)
    }

    /// ploidy_query with sex2ploidy (min/max not needed by call).
    pub fn query(&self, seq: &[u8], pos: u32, sex2ploidy: &mut [i32]) -> bool {
        let (iseq, ov) = self.idx.overlaps(seq, pos, pos);
        if ov.is_empty() {
            for i in 0..self.nsex {
                sex2ploidy[i] = self.sex2dflt[i];
            }
            return false;
        }
        for i in 0..self.nsex {
            sex2ploidy[i] = self.dflt;
        }
        let l = &self.idx.seqs[iseq];
        for i in ov {
            let sp = l.dat[i];
            if sp.ploidy != self.dflt {
                sex2ploidy[sp.sex] = sp.ploidy;
            }
        }
        true
    }

    pub fn sex2id(&self, sex: &[u8]) -> i32 {
        self.sex2id.get(sex).map(|&i| i as i32).unwrap_or(-1)
    }

    /// ploidy_add_sex.
    pub fn add_sex(&mut self, sex: &[u8]) -> usize {
        if let Some(&id) = self.sex2id.get(sex) {
            return id;
        }
        self.nsex += 1;
        self.id2sex.push(sex.to_vec());
        self.sex2id.insert(sex.to_vec(), self.nsex - 1);
        self.sex2dflt.push(self.dflt);
        self.nsex - 1
    }

    pub fn max_ploidy(&self) -> i32 {
        if self.dflt > self.max { self.dflt } else { self.max }
    }
}
