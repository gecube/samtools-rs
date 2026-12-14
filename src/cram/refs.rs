//! The reference sequences a CRAM decodes against (cram_io.c refs_t): `cram_load_reference` / `refs_load_fai`
//! for an explicit reference (-T, --reference, `reference=`), and for the others `cram_populate_ref`'s order:
//! the @SQ M5 in REF_CACHE, then in the REF_PATH directories, then the @SQ UR local file (`refs2id`,
//! `cram_get_ref`, `load_ref_portion`'s upper-casing).
//!
//! Unlike htslib, this never reads a URL (REF_PATH http/https/ftp entries are skipped) and never writes REF_CACHE.

use std::rc::Rc;

use crate::faidx::{Reference, fai_load};

#[derive(Clone)]
enum Slot {
    /// Known only from the header: populated on first use (r->length == 0).
    Unknown,
    /// A sequence of a loaded .fai reference, under the same name.
    Fasta { fa: usize, len: i64 },
    /// A whole sequence read by its M5 (REF_CACHE or REF_PATH).
    Raw { data: Rc<Vec<u8>> },
}

pub struct Refs {
    names: Vec<Vec<u8>>,
    m5: Vec<Option<Vec<u8>>>,
    ur: Vec<Option<Vec<u8>>>,
    slots: Vec<Slot>,
    fastas: Vec<Reference>,
    /// The last sequences used, so slice after slice does not reload them.
    cache: Vec<(i32, Rc<Vec<u8>>)>,
    ref_fn: Option<String>,
    /// (ref id, .fai length) where an @SQ LN differs from the reference's own (sanitise_SQ_lines).
    pub ln_fix: Vec<(usize, i64)>,
}

impl Refs {
    /// refs_from_header: one entry per @SQ, with its M5 and UR.
    pub fn new(names: Vec<Vec<u8>>, m5: Vec<Option<Vec<u8>>>, ur: Vec<Option<Vec<u8>>>) -> Refs {
        let n = names.len();
        Refs { names, m5, ur, slots: vec![Slot::Unknown; n], fastas: Vec::new(), cache: Vec::new(), ref_fn: None, ln_fix: Vec::new() }
    }

    pub fn nref(&self) -> usize {
        self.names.len()
    }

    pub fn name(&self, id: i32) -> Option<&[u8]> {
        self.names.get(id as usize).map(|v| v.as_slice())
    }

    /// fd->refs->ref_id[id]->length: 0 until the sequence's source is known.
    pub fn length(&self, id: i32) -> i64 {
        match self.slots.get(id as usize) {
            Some(Slot::Fasta { len, .. }) => *len,
            Some(Slot::Raw { data }) => data.len() as i64,
            _ => 0,
        }
    }

    /// refs_load_fai + refs2id: the sequences of `path` (a FASTA, or its .fai) back the header's names that
    /// have no source yet. Err when the reference cannot be opened.
    pub fn load_fai(&mut self, path: &str, is_err: bool) -> Result<(), ()> {
        let fa_path = path.strip_suffix(".fai").filter(|_| path.len() > 4).unwrap_or(path);
        let Some(r) = fai_load(fa_path) else {
            eprintln!("[E::refs_load_fai] Failed to open reference file '{fa_path}'");
            if is_err {
                eprintln!("{fa_path}.fai: No such file or directory");
            }
            return Err(());
        };
        let ents = r.entries();
        self.fastas.push(r);
        let fa = self.fastas.len() - 1;
        for (name, len) in ents {
            if let Some(i) = self.names.iter().position(|n| *n == name)
                && matches!(self.slots[i], Slot::Unknown)
            {
                self.slots[i] = Slot::Fasta { fa, len: len as i64 };
            }
        }
        Ok(())
    }

    /// cram_load_reference(fd, fn) for an explicit reference.
    pub fn set_reference(&mut self, path: &str) -> Result<(), ()> {
        let r = self.load_fai(path, true);
        self.ref_fn = Some(path.to_string());
        r
    }

    /// cram_populate_ref: M5 in REF_CACHE, then REF_PATH, then the UR file.
    fn populate(&mut self, id: usize) -> Result<(), ()> {
        if let Some(m5) = self.m5[id].clone() {
            let m5s = String::from_utf8_lossy(&m5).into_owned();
            if let Ok(cache) = std::env::var("REF_CACHE")
                && !cache.is_empty()
                && let Some(p) = expand_cache_path(&cache, &m5s)
                && std::fs::metadata(&p).map(|m| m.is_file()).unwrap_or(false)
                && let Some(d) = read_whole(&p)
            {
                // cram_ref_load -> load_ref_portion: upper-cased
                self.slots[id] = Slot::Raw { data: Rc::new(d.to_ascii_uppercase()) };
                return Ok(());
            }
            let path = std::env::var("REF_PATH").ok().or_else(|| std::env::var("RAWDATA").ok()).unwrap_or_default();
            for ele in tokenise_search_path(&path) {
                let e = ele.strip_prefix('|').unwrap_or(&ele);
                if e.starts_with("URL=") || is_remote(e) {
                    // htslib would fetch it; this port does not touch the network.
                    continue;
                }
                let p = expand_path(&m5s, e);
                if std::fs::metadata(&p).map(|m| m.is_file()).unwrap_or(false)
                    && let Some(d) = read_whole(&p)
                {
                    self.slots[id] = Slot::Raw { data: Rc::new(d) };
                    return Ok(());
                }
            }
        }
        let Some(ur) = self.ur[id].clone() else { return Err(()) };
        let ur = String::from_utf8_lossy(&ur).into_owned();
        if ur.contains("://") && !ur.starts_with("file:") {
            eprintln!("[E::cram_populate_ref] UR tags pointing to remote files are not supported");
            return Err(());
        }
        let f = ur.strip_prefix("file:").unwrap_or(&ur).to_string();
        self.load_fai(&f, false)?;
        if matches!(self.slots[id], Slot::Unknown) {
            return Err(());
        }
        Ok(())
    }

    /// cram_get_ref(fd, id, 1, 0): the whole sequence (None with htslib's warnings when it cannot be had).
    pub fn get(&mut self, id: i32) -> Option<Rc<Vec<u8>>> {
        if id < 0 || id as usize >= self.names.len() {
            eprintln!("[E::cram_get_ref] No reference found for id {id}");
            return None;
        }
        if let Some((_, d)) = self.cache.iter().find(|(i, _)| *i == id) {
            return Some(d.clone());
        }
        let u = id as usize;
        if matches!(self.slots[u], Slot::Unknown) {
            let name = String::from_utf8_lossy(&self.names[u]).into_owned();
            if self.ref_fn.is_some() {
                eprintln!("[W::cram_get_ref] Reference file given, but ref '{name}' not present");
            }
            if self.populate(u).is_err() {
                eprintln!("[W::cram_get_ref] Failed to populate reference \"{name}\"");
                eprintln!("[W::cram_get_ref] See https://www.htslib.org/doc/reference_seqs.html for further suggestions");
                return None;
            }
        }
        let d = match &self.slots[u] {
            Slot::Fasta { fa, .. } => {
                let mut s = self.fastas[*fa].fetch_seq(&self.names[u])?;
                s.make_ascii_uppercase();
                Rc::new(s)
            }
            Slot::Raw { data } => data.clone(),
            Slot::Unknown => return None,
        };
        if self.cache.len() >= 2 {
            self.cache.remove(0);
        }
        self.cache.push((id, d.clone()));
        Some(d)
    }
}

fn read_whole(p: &str) -> Option<Vec<u8>> {
    let d = std::fs::read(p).ok()?;
    if d.len() >= 2 && d[0] == 0x1f && d[1] == 0x8b {
        let mut out = Vec::new();
        use std::io::Read;
        crate::textin::Gunzip::new(std::io::Cursor::new(d)).ok()?.read_to_end(&mut out).ok()?;
        return Some(out);
    }
    Some(d)
}

fn is_remote(s: &str) -> bool {
    ["http:", "https:", "ftp:", "s3:", "s3+http:", "s3+https:", "gs:", "gs+http:", "gs+https:"].iter().any(|p| s.starts_with(p))
}

/// tokenise_search_path: ':'-separated, "::" for a literal ':', URLs kept whole.
fn tokenise_search_path(s: &str) -> Vec<String> {
    let b = s.as_bytes();
    let mut out: Vec<String> = Vec::new();
    let mut cur: Vec<u8> = Vec::new();
    let mut i = 0;
    let len = b.len();
    let starts = |i: usize, p: &str| b[i..].starts_with(p.as_bytes());
    while i < len {
        if i + 1 < len && b[i] == b':' && b[i + 1] == b':' {
            cur.push(b':');
            i += 2;
            continue;
        }
        if (i == 0 || b[i - 1] == b':')
            && ["http:", "https:", "ftp:", "|http:", "|https:", "|ftp:", "URL=http:", "URL=https:", "URL=ftp:"].iter().any(|p| starts(i, p))
        {
            loop {
                cur.push(b[i]);
                i += 1;
                if !(i < len && b[i - 1] != b':') {
                    break;
                }
            }
            if i < len && b[i] == b':' {
                i += 1;
            }
            for _ in 0..2 {
                if i < len && b[i] == b'/' {
                    cur.push(b[i]);
                    i += 1;
                }
            }
            loop {
                if i >= len {
                    break;
                }
                cur.push(b[i]);
                i += 1;
                if !(i < len && b[i] != b':' && b[i] != b'/') {
                    break;
                }
            }
            if i < len {
                cur.push(b[i]);
                i += 1;
            }
            if i < len && b[i] == b':' {
                i += 1;
            }
            continue;
        }
        if i < len && b[i] == b':' {
            if !cur.is_empty() {
                out.push(String::from_utf8_lossy(&cur).into_owned());
                cur.clear();
            }
        } else if i < len {
            cur.push(b[i]);
        }
        i += 1;
    }
    if !cur.is_empty() {
        out.push(String::from_utf8_lossy(&cur).into_owned());
    }
    out
}

/// open_trace_file.c expand_path(file, dirname, INT_MAX)
fn expand_path(file: &str, dir: &str) -> String {
    let mut d = dir;
    while d.len() > 1 && d.ends_with('/') {
        d = &d[..d.len() - 1];
    }
    if file.starts_with('/') || d == "." {
        return file.to_string();
    }
    let mut out = String::new();
    let mut f = file;
    let mut rest = d;
    while let Some(k) = rest.find('%') {
        let after = &rest[k + 1..];
        let ndig = after.bytes().take_while(|c| c.is_ascii_digit()).count();
        if after.as_bytes().get(ndig) != Some(&b's') {
            let e = (k + 1 + ndig + 1).min(rest.len());
            out.push_str(&rest[..e]);
            rest = &rest[e..];
            continue;
        }
        out.push_str(&rest[..k]);
        let l: usize = after[..ndig].parse().unwrap_or(0);
        let take = if l > 0 { l.min(f.len()) } else { f.len() };
        out.push_str(&f[..take]);
        f = &f[take..];
        rest = &after[ndig + 1..];
    }
    out.push_str(rest);
    if !f.is_empty() {
        if !out.is_empty() && !out.ends_with('/') {
            out.push('/');
        }
        out.push_str(f);
    }
    out
}

/// cram_io.c expand_cache_path
fn expand_cache_path(dir: &str, file: &str) -> Option<String> {
    let mut out = String::new();
    let mut f = file;
    let mut rest = dir;
    while let Some(k) = rest.find('%') {
        out.push_str(&rest[..k]);
        let after = &rest[k + 1..];
        if let Some(r) = after.strip_prefix('s') {
            out.push_str(f);
            f = "";
            rest = r;
        } else if after.as_bytes().first().is_some_and(|c| c.is_ascii_digit()) {
            let ndig = after.bytes().take_while(|c| c.is_ascii_digit()).count();
            let l: usize = after[..ndig].parse().unwrap_or(usize::MAX).min(f.len());
            if after.as_bytes().get(ndig) == Some(&b's') {
                out.push_str(&f[..l]);
                f = &f[l..];
                rest = &after[ndig + 1..];
            } else {
                out.push('%');
                out.push_str(&after[..1]);
                rest = &after[1..];
            }
        } else {
            out.push('%');
            if let Some(c) = after.chars().next() {
                out.push(c);
                rest = &after[c.len_utf8()..];
            } else {
                rest = after;
            }
        }
    }
    out.push_str(rest);
    if !f.is_empty() && !out.is_empty() && !out.ends_with('/') {
        out.push('/');
    }
    out.push_str(f);
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paths() {
        assert_eq!(expand_cache_path("/c/%2s/%2s/%s", "abcdef"), Some("/c/ab/cd/ef".into()));
        assert_eq!(expand_cache_path("/c", "abc"), Some("/c/abc".into()));
        assert_eq!(expand_path("abc", "/d/%s"), "/d/abc");
        assert_eq!(expand_path("abc", "/d/"), "/d/abc");
        assert_eq!(tokenise_search_path("/a:/b::c:http://h:80/x/%s"), vec!["/a", "/b:c", "http://h:80/x/%s"]);
    }
}
