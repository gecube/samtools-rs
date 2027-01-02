//! htslib header.c: the parsed header (sam_hrecs_t) as htslib keeps it, so that text rebuilt from it
//! (after @PG, @HD SO, merged @RG/@PG lines) is byte-identical: line order (@HD first, a new line
//! after the last one of its type), tag order, @SQ stubs from the binary targets, @PG chains.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

pub type Ty = [u8; 2];

pub struct Line {
    pub ty: Ty,
    /// "XX:value" strings (for @CO: the comment text).
    pub tags: Vec<Vec<u8>>,
    gnext: usize,
    gprev: usize,
    next: usize,
    prev: usize,
}

#[derive(Clone)]
pub struct RefE {
    pub name: Vec<u8>,
    pub len: i64,
    pub ty: Option<usize>,
}

struct RgE {
    name: Vec<u8>,
    ty: usize,
}

struct PgE {
    name: Option<Vec<u8>>,
    ty: usize,
    prev_id: i32,
}

/// The hash of a reference name: SAM text asks for one in every read, and with the standard library's hash `view -h` of
/// it took 2 to 6% more cycles. (htslib's is X31 over the bytes; the order of the table shows nowhere.)
#[derive(Default)]
pub struct NameHasher(u64);

impl Hasher for NameHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (words, rest) = bytes.as_chunks::<8>();
        for w in words {
            self.write_u64(u64::from_le_bytes(*w));
        }
        if !rest.is_empty() {
            self.write_u64(rest.iter().fold(0, |x, &c| x << 8 | c as u64));
        }
    }

    #[inline]
    fn write_u64(&mut self, x: u64) {
        let m = (self.0 ^ x) as u128 * 0x9e37_79b9_7f4a_7c15;
        self.0 = (m as u64 ^ (m >> 64) as u64).wrapping_add(0x2545_f491_4f6c_dd1d);
    }

    #[inline]
    fn write_usize(&mut self, x: usize) {
        self.write_u64(x as u64);
    }

    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

pub struct Hrecs {
    pub lines: Vec<Line>,
    first_line: Option<usize>,
    /// Type -> first line of its ring.
    types: HashMap<Ty, usize>,
    type_order: Vec<Ty>,
    pub refs: Vec<RefE>,
    /// SN: and AN: names -> refs[] index.
    ref_hash: HashMap<Vec<u8>, usize, BuildHasherDefault<NameHasher>>,
    rgs: Vec<RgE>,
    rg_hash: HashMap<Vec<u8>, usize>,
    pgs: Vec<PgE>,
    pg_hash: HashMap<Vec<u8>, usize>,
    pg_end: Vec<i32>,
    pub refs_changed: i64,
    pgs_changed: bool,
    id_cnt: i32,
}

pub type HResult<T> = Result<T, ()>;

/// hts_log_error from `func`: the message's bytes as they are (printf's "%s" stops at a NUL).
pub fn log_error_bytes(func: &str, msg: &[u8]) {
    log_bytes(1, b'E', func, msg);
}

/// hts_log at `severity` (1 error, 3 warning) with raw message bytes (a name from the data printed as it is).
pub fn log_bytes(severity: i32, c: u8, func: &str, msg: &[u8]) {
    if !crate::htslog::log_enabled(severity) {
        return;
    }
    let mut out = Vec::with_capacity(msg.len() + func.len() + 8);
    out.push(b'[');
    out.push(c);
    out.extend_from_slice(b"::");
    out.extend_from_slice(func.as_bytes());
    out.extend_from_slice(b"] ");
    out.extend_from_slice(msg);
    out.push(b'\n');
    use std::io::Write;
    let _ = std::io::stderr().write_all(&out);
}

fn herr(func: &str, msg: &[u8]) -> HResult<()> {
    log_error_bytes(func, msg);
    Err(())
}

/// Up to a NUL, as "%s" prints a C string.
fn cstr(s: &[u8]) -> &[u8] {
    s.iter().position(|&c| c == 0).map_or(s, |p| &s[..p])
}

/// htslib's MAX_ERROR_QUOTE.
const MAX_ERROR_QUOTE: usize = 320;

/// sam_hrecs_error: "MSG at line LNO: \"...\"", quoting `line` (the rest of the buffer from where the failing
/// parse started) up to MAX_ERROR_QUOTE bytes and the first newline; "%.*s" also stops at a NUL.
pub fn hrecs_error(msg: &str, line: &[u8], lno: usize) -> HResult<()> {
    let q = &line[..line.len().min(MAX_ERROR_QUOTE)];
    let q = q.iter().position(|&c| c == b'\n').map_or(q, |p| &q[..p]);
    let mut m = format!("{msg} at line {lno}: \"").into_bytes();
    m.extend_from_slice(cstr(q));
    m.push(b'"');
    herr("sam_hrecs_error", &m)
}

/// htslib's warn_if_known_stderr: an aligner's progress messages captured as the header.
pub fn warn_if_known_stderr(line: &[u8]) {
    let has = |n: &[u8]| line.windows(n.len()).any(|w| w == n);
    let (tool, hint) = if has(b"M::bwa_idx_load_from_disk") {
        ("bwa", "Use `bwa mem -o file.sam ...` or `bwa sampe -f file.sam ...` instead of `bwa ... > file.sam`")
    } else if has(b"M::mem_pestat") {
        ("bwa", "Use `bwa mem -o file.sam ...` instead of `bwa mem ... > file.sam`")
    } else if has(b"loaded/built the index") {
        ("minimap2", "Use `minimap2 -o file.sam ...` instead of `minimap2 ... > file.sam`")
    } else {
        return;
    };
    crate::htslog::hts_log_warning("known_stderr", &format!("SAM file corrupted by embedded {tool} error/log message"));
    crate::htslog::hts_log_warning("known_stderr", hint);
}

fn uh_warn(msg: &[u8]) {
    log_bytes(3, b'W', "sam_hrecs_update_hashes", msg);
}

fn uh_err(msg: &[u8]) -> HResult<()> {
    herr("sam_hrecs_update_hashes", msg)
}

fn quoted(pre: &str, name: &[u8], post: &str) -> Vec<u8> {
    let mut m = pre.as_bytes().to_vec();
    m.extend_from_slice(cstr(name));
    m.extend_from_slice(post.as_bytes());
    m
}

fn strtoll10(s: &[u8]) -> i64 {
    crate::getopt::strtol(s, 10).0
}

impl Default for Hrecs {
    fn default() -> Self {
        Self::new()
    }
}

impl Hrecs {
    pub fn new() -> Self {
        Hrecs {
            lines: Vec::new(),
            first_line: None,
            types: HashMap::new(),
            type_order: Vec::new(),
            refs: Vec::new(),
            ref_hash: HashMap::default(),
            rgs: Vec::new(),
            rg_hash: HashMap::new(),
            pgs: Vec::new(),
            pg_hash: HashMap::new(),
            pg_end: Vec::new(),
            refs_changed: -1,
            pgs_changed: false,
            id_cnt: 1,
        }
    }

    pub fn nref(&self) -> usize {
        self.refs.len()
    }

    /// sam_hrecs_global_list_add
    fn global_list_add(&mut self, h: usize, after: Option<usize>) {
        let Some(first) = self.first_line else {
            self.first_line = Some(h);
            self.lines[h].gnext = h;
            self.lines[h].gprev = h;
            return;
        };
        let mut after = after;
        let mut update_first = false;
        if &self.lines[h].ty == b"HD" && &self.lines[first].ty != b"HD" {
            after = Some(self.lines[first].gprev);
            update_first = true;
        }
        let after = after.unwrap_or(self.lines[first].gprev);
        let an = self.lines[after].gnext;
        self.lines[h].gprev = after;
        self.lines[h].gnext = an;
        self.lines[after].gnext = h;
        self.lines[an].gprev = h;
        if update_first {
            self.first_line = Some(h);
        }
    }

    /// Adds a line to its type ring; returns whether the type is new.
    fn ring_add(&mut self, h: usize) -> bool {
        let ty = self.lines[h].ty;
        match self.types.get(&ty) {
            Some(&t) => {
                let p = self.lines[t].prev;
                self.lines[p].next = h;
                self.lines[h].prev = p;
                self.lines[t].prev = h;
                self.lines[h].next = t;
                false
            }
            None => {
                self.types.insert(ty, h);
                self.type_order.push(ty);
                self.lines[h].next = h;
                self.lines[h].prev = h;
                true
            }
        }
    }

    fn new_line(&mut self, ty: Ty, tags: Vec<Vec<u8>>) -> usize {
        self.lines.push(Line { ty, tags, gnext: 0, gprev: 0, next: 0, prev: 0 });
        self.lines.len() - 1
    }

    /// sam_hrecs_parse_single_line on `hdr` (which may hold more lines), line number `lno` for errors;
    /// returns (line, length).
    pub fn parse_single_line(&mut self, hdr: &[u8], lno: usize) -> HResult<(usize, usize)> {
        let at = |i: usize| -> u8 { *hdr.get(i).unwrap_or(&0) };
        if at(0) != b'@' {
            hrecs_error("Header line does not start with '@'", hdr, lno)?;
        }
        if !at(1).is_ascii_alphabetic() || !at(2).is_ascii_alphabetic() {
            hrecs_error("Header line does not have a two character key", hdr, lno)?;
        }
        let ty: Ty = [at(1), at(2)];
        if hdr.len() < 3 || at(3) == b'\n' {
            return Err(());
        }
        let rest = &hdr[3..];
        let mut tags = Vec::new();
        let line_len;
        if &ty == b"CO" {
            if rest.is_empty() || rest[0] != b'\t' {
                let r = hrecs_error("Missing tab", rest, lno);
                warn_if_known_stderr(rest);
                r?;
            }
            let mut j = 1;
            while j < rest.len() && rest[j] != 0 && rest[j] != b'\n' {
                j += 1;
            }
            tags.push(rest[1..j].to_vec());
            line_len = j;
        } else {
            let len = rest.len();
            let mut i = 0;
            loop {
                if i == len || rest[i] != b'\t' {
                    let r = hrecs_error("Missing tab", rest, lno);
                    warn_if_known_stderr(rest);
                    r?;
                }
                i += 1;
                let mut j = i;
                while j < len && rest[j] != 0 && rest[j] != b'\n' && rest[j] != b'\t' {
                    j += 1;
                }
                if j - i < 3 || rest[i + 2] != b':' {
                    let r = hrecs_error("Malformed key:value pair", rest, lno);
                    warn_if_known_stderr(rest);
                    r?;
                }
                tags.push(rest[i..j].to_vec());
                i = j;
                if !(i < len && rest[i] != 0 && rest[i] != b'\n') {
                    break;
                }
            }
            line_len = i;
        }
        let h = self.new_line(ty, tags);
        self.global_list_add(h, None);
        self.ring_add(h);
        Ok((h, line_len + 3))
    }

    /// sam_hrecs_parse_lines
    pub fn parse_lines(&mut self, hdr: &[u8]) -> HResult<()> {
        let len = hdr.len();
        if len < 3 {
            if len == 0 || hdr[0] == 0 {
                return Ok(());
            }
            hrecs_error("Header line too short", hdr, 1)?;
        }
        let mut first: Option<usize> = None;
        let mut last: Option<usize> = None;
        let mut i = 0;
        let mut lno = 1;
        while i < len - 3 && hdr[i] != 0 {
            let (h, l) = self.parse_single_line(&hdr[i..], lno)?;
            lno += 1;
            i += l + 1;
            self.note_parsed(h, &mut first, &mut last);
        }
        self.update_hashes_span(first, last)
    }

    /// Keeps the first / last parsed line other than @HD for update_hashes_span.
    pub fn note_parsed(&self, h: usize, first: &mut Option<usize>, last: &mut Option<usize>) {
        if &self.lines[h].ty != b"HD" {
            if first.is_none() {
                *first = Some(h);
            }
            *last = Some(h);
        }
    }

    /// The hash updates that follow parsing: from `first` to `last` along the global list.
    pub fn update_hashes_span(&mut self, first: Option<usize>, last: Option<usize>) -> HResult<()> {
        if let (Some(f), Some(l)) = (first, last) {
            let mut h = self.lines[f].gprev;
            loop {
                h = self.lines[h].gnext;
                let ty = self.lines[h].ty;
                self.update_hashes(ty, h)?;
                if h == l {
                    break;
                }
            }
        }
        Ok(())
    }

    fn find_key(&self, h: usize, key: &[u8]) -> Option<usize> {
        self.lines[h].tags.iter().position(|t| t.len() >= 2 && t[0] == key[0] && t[1] == key[1])
    }

    fn add_ref_altnames(&mut self, nref: usize, list: Option<Vec<u8>>) {
        let Some(list) = list else { return };
        for tok in list.split(|&c| c == b',') {
            if tok.is_empty() {
                continue;
            }
            let r = *self.ref_hash.entry(tok.to_vec()).or_insert(nref);
            if r != nref {
                log_bytes(3, b'W', "sam_hrecs_add_ref_altnames", &quoted("Duplicate entry AN:\"", tok, "\" in sam header"));
            }
        }
    }

    /// sam_hrecs_update_hashes
    fn update_hashes(&mut self, ty: Ty, h: usize) -> HResult<()> {
        if &ty == b"SQ" {
            let mut name: Option<Vec<u8>> = None;
            let mut alt: Option<Vec<u8>> = None;
            let mut len: i64 = -1;
            let mut inv_ln = false;
            for t in &self.lines[h].tags {
                if t.starts_with(b"SN") {
                    name = Some(t[3..].to_vec());
                } else if t.starts_with(b"LN") {
                    let tmp = len;
                    len = strtoll10(&t[3..]);
                    if tmp != -1 && tmp != len {
                        inv_ln = true;
                    }
                } else if t.starts_with(b"AN") {
                    alt = Some(t[3..].to_vec());
                }
            }
            let Some(name) = name else { return uh_err(b"Header includes @SQ line with no SN: tag") };
            if len <= 0 {
                return uh_err(&quoted("Header includes @SQ line \"", &name, "\" with invalid or no LN: tag"));
            }
            if inv_ln {
                return uh_err(&quoted(
                    "Header includes @SQ line \"",
                    &name,
                    "\" with multiple LN: tag with different values.",
                ));
            }
            let mut nref = self.refs.len();
            if let Some(&k) = self.ref_hash.get(&name) {
                nref = k;
                if self.refs[nref].ty.is_none() {
                    self.refs[nref].ty = Some(h);
                    let mut changed = false;
                    if len != self.refs[nref].len {
                        let v = self.refs[nref].len.to_string().into_bytes();
                        self.vupdate(h, &[(b"LN", &v)]);
                        changed = true;
                    }
                    self.add_ref_altnames(nref, alt);
                    if changed && (self.refs_changed < 0 || self.refs_changed > nref as i64) {
                        self.refs_changed = nref as i64;
                    }
                    return Ok(());
                }
                if self.refs[nref].ty == Some(h) {
                    let mut changed = false;
                    if self.refs[nref].len != len {
                        self.refs[nref].len = len;
                        changed = true;
                    }
                    if self.refs[nref].name != name {
                        self.refs[nref].name = name.clone();
                        changed = true;
                    }
                    self.add_ref_altnames(nref, alt);
                    if changed && (self.refs_changed < 0 || self.refs_changed > nref as i64) {
                        self.refs_changed = nref as i64;
                    }
                    return Ok(());
                }
                if self.refs[nref].name == name {
                    return uh_err(&quoted("Duplicate entry \"", &name, "\" in sam header"));
                }
                uh_warn(&quoted("Ref name SN:\"", &name, "\" is a duplicate of an existing AN key"));
                nref = self.refs.len();
            }
            if nref == self.refs.len() {
                self.refs.push(RefE { name: name.clone(), len, ty: Some(h) });
            } else {
                self.refs[nref] = RefE { name: name.clone(), len, ty: Some(h) };
            }
            self.ref_hash.insert(name, nref);
            self.add_ref_altnames(nref, alt);
            let n = self.refs.len() as i64 - 1;
            if self.refs_changed < 0 || self.refs_changed > n {
                self.refs_changed = n;
            }
        }
        if &ty == b"RG" {
            let Some(ti) = self.find_key(h, b"ID") else { return uh_err(b"Header includes @RG line with no ID: tag") };
            let id = self.lines[h].tags[ti][3..].to_vec();
            if let Some(&k) = self.rg_hash.get(&id) {
                if self.rgs[k].ty == h {
                    self.rgs[k].name = id;
                } else {
                    uh_warn(&quoted("Duplicate entry \"", &id, "\" in sam header"));
                }
                return Ok(());
            }
            self.rgs.push(RgE { name: id.clone(), ty: h });
            self.rg_hash.insert(id, self.rgs.len() - 1);
        }
        if &ty == b"PG" {
            let npg = self.pgs.len();
            let mut name: Option<Vec<u8>> = None;
            let mut prev_id = -1;
            let tags = self.lines[h].tags.clone();
            for t in &tags {
                if t.starts_with(b"ID") {
                    match &name {
                        None => name = Some(t[3..].to_vec()),
                        Some(n) => uh_warn(&quoted(
                            "PG line with multiple ID tags. The first encountered was preferred - ID:",
                            n,
                            "",
                        )),
                    }
                } else if t.starts_with(b"PP") {
                    match self.pg_hash.get(&t[3..]) {
                        Some(&p_id) => {
                            prev_id = p_id as i32;
                            let n = self.pg_end.len();
                            if n > 0 && self.pg_end[n - 1] == p_id as i32 {
                                self.pg_end.pop();
                            } else {
                                self.pg_end.retain(|&e| e != p_id as i32);
                            }
                        }
                        None => prev_id = -1,
                    }
                }
            }
            let Some(nm) = name.clone() else { return Err(()) };
            self.pgs.push(PgE { name, ty: h, prev_id });
            self.pg_hash.insert(nm, npg);
            self.pg_end.push(npg as i32);
        }
        Ok(())
    }

    /// sam_hrecs_vupdate: replace or append tags.
    pub fn vupdate(&mut self, h: usize, kv: &[(&[u8], &[u8])]) {
        for (k, v) in kv {
            let mut s = Vec::with_capacity(3 + v.len());
            s.extend_from_slice(&k[..2]);
            s.push(b':');
            s.extend_from_slice(v);
            match self.find_key(h, k) {
                Some(i) => self.lines[h].tags[i] = s,
                None => self.lines[h].tags.push(s),
            }
        }
    }

    /// sam_hrecs_vadd: `explicit` pairs skip empty values, `extra` pairs do not.
    pub fn vadd(&mut self, ty: Ty, explicit: &[(&[u8], &[u8])], extra: &[(&[u8], &[u8])]) -> HResult<()> {
        if &ty == b"HD"
            && let Some(&h) = self.types.get(&ty)
        {
            self.vupdate(h, extra);
            return Ok(());
        }
        let h = self.new_line(ty, Vec::new());
        let had = self.types.get(&ty).copied();
        self.ring_add(h);
        let after = had.map(|_| self.lines[h].prev);
        self.global_list_add(h, after);
        let co = &ty == b"CO";
        let mk = |k: &[u8], v: &[u8]| -> Vec<u8> {
            if co {
                k.to_vec()
            } else {
                let mut s = k[..2].to_vec();
                s.push(b':');
                s.extend_from_slice(v);
                s
            }
        };
        for (k, v) in explicit {
            if v.is_empty() {
                continue;
            }
            let t = mk(k, v);
            self.lines[h].tags.push(t);
        }
        for (k, v) in extra {
            let t = mk(k, v);
            self.lines[h].tags.push(t);
        }
        self.update_hashes(ty, h)?;
        if &ty == b"PG" {
            self.pgs_changed = true;
        }
        Ok(())
    }

    /// sam_hrecs_refs_from_targets_array
    pub fn refs_from_targets(&mut self, names: &[Vec<u8>], lens: &[u32]) -> HResult<()> {
        for (n, &l) in names.iter().zip(lens) {
            if self.ref_hash.contains_key(n) {
                return herr(
                    "sam_hrecs_refs_from_targets_array",
                    &quoted("Duplicate entry \"", n, "\" in target list"),
                );
            }
            self.refs.push(RefE { name: n.clone(), len: l as i64, ty: None });
            self.ref_hash.insert(n.clone(), self.refs.len() - 1);
        }
        Ok(())
    }

    /// add_stub_ref_sq_lines
    pub fn add_stub_sq_lines(&mut self) -> HResult<()> {
        for tid in 0..self.refs.len() {
            if self.refs[tid].ty.is_none() {
                let name = self.refs[tid].name.clone();
                let len = self.refs[tid].len.to_string().into_bytes();
                self.vadd(*b"SQ", &[], &[(b"SN", &name), (b"LN", &len)])?;
                if self.refs[tid].ty.is_none() {
                    let m = quoted(&format!("Reference stub with tid={tid}, name=\""), &name, &format!("\", len={} could not be filled", self.refs[tid].len));
                    return herr("add_stub_ref_sq_lines", &m);
                }
            }
        }
        Ok(())
    }

    fn build_line(&self, h: usize, out: &mut Vec<u8>) {
        out.push(b'@');
        out.extend_from_slice(&self.lines[h].ty);
        for t in &self.lines[h].tags {
            out.push(b'\t');
            out.extend_from_slice(t);
        }
    }

    /// sam_hrecs_rebuild_text
    pub fn rebuild_text(&self) -> Vec<u8> {
        let mut out = Vec::new();
        if self.types.is_empty() {
            return out;
        }
        let Some(f) = self.first_line else { return out };
        let mut t = f;
        loop {
            self.build_line(t, &mut out);
            out.push(b'\n');
            t = self.lines[t].gnext;
            if t == f {
                break;
            }
        }
        out
    }

    /// sam_hrecs_find_type_id
    pub fn find_type_id(&self, ty: &[u8], id_key: Option<&[u8]>, id_val: &[u8]) -> Option<usize> {
        if let Some(k) = id_key {
            if ty == b"SQ" && k == b"SN" {
                return self.ref_hash.get(id_val).and_then(|&i| self.refs[i].ty);
            }
            if ty == b"RG" && k == b"ID" {
                return self.rg_hash.get(id_val).map(|&i| self.rgs[i].ty);
            }
            if ty == b"PG" && k == b"ID" {
                return self.pg_hash.get(id_val).map(|&i| self.pgs[i].ty);
            }
        }
        let t: Ty = [ty[0], ty[1]];
        let &first = self.types.get(&t)?;
        let Some(k) = id_key else { return Some(first) };
        let mut t1 = first;
        loop {
            for tag in &self.lines[t1].tags {
                if tag.len() >= 3 && tag[0] == k[0] && tag[1] == k[1] {
                    let v = &tag[3..];
                    let v = match v.iter().position(|&c| c == 0) {
                        Some(p) => &v[..p],
                        None => v,
                    };
                    if v == id_val {
                        return Some(t1);
                    }
                }
            }
            t1 = self.lines[t1].next;
            if t1 == first {
                return None;
            }
        }
    }

    /// sam_hrecs_find_type_pos
    pub fn find_type_pos(&self, ty: &[u8], idx: usize) -> Option<usize> {
        if ty == b"SQ" {
            return self.refs.get(idx).and_then(|r| r.ty);
        }
        if ty == b"RG" {
            return self.rgs.get(idx).map(|r| r.ty);
        }
        if ty == b"PG" {
            return self.pgs.get(idx).map(|r| r.ty);
        }
        let first = self.find_type_id(ty, None, b"")?;
        let mut itr = first;
        let mut idx = idx;
        while idx > 0 {
            itr = self.lines[itr].next;
            if itr == first {
                break;
            }
            idx -= 1;
        }
        if idx == 0 { Some(itr) } else { None }
    }

    pub fn line_text(&self, h: usize) -> Vec<u8> {
        let mut o = Vec::new();
        self.build_line(h, &mut o);
        o
    }

    /// sam_hdr_count_lines
    pub fn count_lines(&self, ty: &[u8]) -> usize {
        match ty {
            b"SQ" => self.refs.len(),
            b"RG" => self.rgs.len(),
            b"PG" => self.pgs.len(),
            _ => {
                let Some(first) = self.find_type_id(ty, None, b"") else { return 0 };
                let mut n = 1;
                let mut t = self.lines[first].next;
                while t != first {
                    n += 1;
                    t = self.lines[t].next;
                }
                n
            }
        }
    }

    /// The value of tag `key` on line `h` (None when absent or empty, as sam_hdr_find_tag_*).
    pub fn tag_value(&self, h: usize, key: &[u8]) -> Option<Vec<u8>> {
        let i = self.find_key(h, key)?;
        let t = &self.lines[h].tags[i];
        if t.len() < 4 { None } else { Some(t[3..].to_vec()) }
    }

    /// hrecs->rg[] names, in their order (CRAM's RG data series indexes it).
    pub fn rg_names(&self) -> Vec<Vec<u8>> {
        self.rgs.iter().map(|r| r.name.clone()).collect()
    }

    /// sam_hdr_line_index(h, "RG", name): the @RG line's place in hrecs->rg[].
    pub fn rg_index(&self, name: &[u8]) -> Option<usize> {
        self.rg_hash.get(name).copied()
    }

    #[inline]
    pub fn name2tid(&self, name: &[u8]) -> i32 {
        self.ref_hash.get(name).map(|&i| i as i32).unwrap_or(-1)
    }

    /// sam_hrecs_remove_key on the first line of a type.
    pub fn remove_key(&mut self, h: usize, key: &[u8]) {
        if let Some(i) = self.find_key(h, key) {
            if &self.lines[h].ty == b"SQ" && key == b"AN" {
                // Alternative names pointing at this reference go away with the tag.
                if let Some(sn) = self.tag_value(h, b"SN")
                    && let Some(&r) = self.ref_hash.get(&sn)
                {
                    let list = self.lines[h].tags[i][3..].to_vec();
                    for tok in list.split(|&c| c == b',') {
                        if self.ref_hash.get(tok) == Some(&r) && tok != sn.as_slice() {
                            self.ref_hash.remove(tok);
                        }
                    }
                }
            }
            self.lines[h].tags.remove(i);
        }
    }

    /// sam_hdr_link_pg
    fn link_pg(&mut self) {
        if !self.pgs_changed || self.pgs.is_empty() {
            return;
        }
        let npg = self.pgs.len();
        let mut pg_end: Vec<i32> = (0..npg as i32).collect();
        let mut chain = vec![0i32; npg];
        for i in 0..npg {
            let ty = self.pgs[i].ty;
            let Some(ti) = self.find_key(ty, b"PP") else { continue };
            let pp = self.lines[ty].tags[ti][3..].to_vec();
            let name = self.pgs[i].name.clone().unwrap_or_default();
            let Some(&pp_idx) = self.pg_hash.get(&pp) else {
                let mut m = quoted("PG line with ID:", &name, " has a PP link to missing program '");
                m.extend_from_slice(cstr(&pp));
                m.push(b'\'');
                log_bytes(3, b'W', "sam_hdr_link_pg", &m);
                continue;
            };
            if pp_idx == i {
                log_bytes(3, b'W', "sam_hdr_link_pg", &quoted("PG line with ID:", &name, " has a PP link to itself"));
                continue;
            }
            self.pgs[i].prev_id = pp_idx as i32;
            pg_end[pp_idx] = -1;
            chain[i] = chain[pp_idx] + 1;
        }
        let mut last_end = -1;
        let mut j = 0;
        for i in 0..npg {
            if pg_end[i] != -1 {
                last_end = pg_end[i];
                if chain[i] > 0 {
                    pg_end[j] = pg_end[i];
                    j += 1;
                }
            }
        }
        if j == 0 && !self.pg_end.is_empty() && last_end >= 0 {
            pg_end[0] = last_end;
            j = 1;
        }
        pg_end.truncate(j);
        self.pg_end = pg_end;
        self.pgs_changed = false;
    }

    /// sam_hdr_pg_id
    fn pg_id(&mut self, name: &[u8]) -> Vec<u8> {
        if !self.pg_hash.contains_key(name) {
            return name.to_vec();
        }
        let n = &name[..name.len().min(1000)];
        loop {
            let mut id = n.to_vec();
            id.push(b'.');
            id.extend_from_slice(self.id_cnt.to_string().as_bytes());
            self.id_cnt += 1;
            if !self.pg_hash.contains_key(&id) {
                return id;
            }
        }
    }

    /// sam_hdr_add_pg(h, name, "VN", vn, "CL", cl, NULL)
    /// findings/noodles-sam-programs-add.md: noodles' Programs::add chains and names the new
    /// lines differently (and panics on a dangling PP), so htslib's algorithm is ported.
    pub fn add_pg(&mut self, name: &[u8], extra: &[(&[u8], &[u8])]) -> HResult<()> {
        self.pgs_changed = true;
        self.link_pg();
        if !self.pg_end.is_empty() {
            let ends = self.pg_end.clone();
            for e in ends {
                let id = self.pg_id(name);
                let pp = self.pgs[e as usize].name.clone().unwrap_or_default();
                self.vadd(*b"PG", &[(b"ID", &id), (b"PN", name), (b"PP", &pp)], extra)?;
            }
        } else {
            let id = self.pg_id(name);
            self.vadd(*b"PG", &[(b"ID", &id), (b"PN", name)], extra)?;
        }
        Ok(())
    }
}

/// sam_hdr_build_from_sam_file (no reference fai).
pub fn sam_text_header(data: &[u8]) -> Result<crate::bam::Header, ()> {
    let mut hr = Hrecs::new();
    let mut text = Vec::new();
    let mut lines = Vec::new();
    let mut pos = 0;
    while pos < data.len() {
        let e = data[pos..].iter().position(|&c| c == b'\n').map(|x| pos + x).unwrap_or(data.len());
        let mut line = data[pos..e].to_vec();
        pos = e + 1;
        if line.len() > 1 && line.last() == Some(&b'\r') {
            line.pop();
        }
        lines.push(line);
    }
    let (mut first, mut last) = (None, None);
    for (lno, mut line) in lines.into_iter().enumerate() {
        let lno = lno + 1;
        if line.first() != Some(&b'@') {
            break;
        }
        if line.len() < 3 || !line[1].is_ascii_alphabetic() || !line[2].is_ascii_alphabetic() {
            return hrecs_error("Header line does not have a two character key", &line, lno).map(|_| crate::bam::Header::empty());
        }
        if line.len() == 3 && &line[..3] == b"@CO" {
            line.push(b'\t');
        }
        // valid_sam_header_type: a tab after the type, except for @CO.
        let valid = &line[1..3] == b"CO"
            || (line.len() >= 4 && line[3] == b'\t' && matches!(&line[1..3], b"HD" | b"SQ" | b"RG" | b"PG"));
        if !valid {
            log_error_bytes(
                "sam_hdr_build_from_sam_file",
                b"Invalid header line: must start with @HD/@SQ/@RG/@PG/@CO",
            );
            warn_if_known_stderr(&line);
            return Err(());
        }
        // Each line is parsed on its own (a NUL ends its parse, the next line still starts on the next
        // newline), the hashes are updated once all are in.
        let (hl, _) = hr.parse_single_line(&line, lno)?;
        hr.note_parsed(hl, &mut first, &mut last);
        text.extend_from_slice(&line);
        text.push(b'\n');
    }
    hr.update_hashes_span(first, last)?;
    let mut h = crate::bam::Header::empty();
    h.text = text;
    h.hrecs = Some(hr);
    let hr = h.hrecs.as_mut().unwrap();
    hr.refs_changed = if hr.nref() > 0 { 0 } else { -1 };
    h.rebuild_target_arrays();
    Ok(h)
}
