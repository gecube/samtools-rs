//! The reference sequences a CRAM decodes against (cram_io.c refs_t): `cram_load_reference` / `refs_load_fai`
//! for an explicit reference (-T, --reference, `reference=`), and for the others `cram_populate_ref`'s order:
//! the @SQ M5 in REF_CACHE, then in the REF_PATH directories, then the @SQ UR file (`refs2id`,
//! `cram_get_ref`, `load_ref_portion`'s upper-casing).
//!
//! Unlike htslib, this never reads a URL (REF_PATH http/https/ftp entries are skipped) and never writes REF_CACHE.
//! The decoding threads share it: what `cram_get_ref` does under fd->ref_lock and refs->lock is done here under
//! one mutex.

use std::sync::{Arc, Mutex, MutexGuard};

use crate::faidx::{Reference, fai_load};

#[derive(Clone)]
enum Slot {
    /// Known only from the header: populated on first use (r->length == 0).
    Unknown,
    /// A sequence of a loaded .fai reference, under the same name.
    Fasta { fa: usize, len: i64 },
    /// A whole sequence read by its M5 (REF_CACHE or REF_PATH).
    Raw { data: Arc<Vec<u8>> },
}

struct Inner {
    slots: Vec<Slot>,
    fastas: Vec<Reference>,
    /// The last sequences used, so slice after slice does not reload them.
    cache: Vec<(i32, Arc<Vec<u8>>)>,
}

/// What cram_get_ref takes from the file itself, not from its refs_t: the @SQ M5 and UR of fd->header, fd->ref_fn.
#[derive(Clone)]
struct Own {
    m5: Vec<Option<Vec<u8>>>,
    ur: Vec<Option<Vec<u8>>>,
    ref_fn: Option<String>,
}

/// A CRAM file's references: fd->refs, which several files can share (`sharing`), with the file's own part.
pub struct Refs {
    names: Vec<Vec<u8>>,
    own: Mutex<Own>,
    inner: Arc<Mutex<Inner>>,
}

impl Refs {
    /// refs_from_header: one entry per @SQ, with its M5 and UR.
    pub fn new(names: Vec<Vec<u8>>, m5: Vec<Option<Vec<u8>>>, ur: Vec<Option<Vec<u8>>>) -> Refs {
        let n = names.len();
        let inner = Inner { slots: vec![Slot::Unknown; n], fastas: Vec::new(), cache: Vec::new() };
        Refs { names, own: Mutex::new(Own { m5, ur, ref_fn: None }), inner: Arc::new(Mutex::new(inner)) }
    }

    /// CRAM_OPT_SHARED_REF: this file's references with `of`'s sequences and their sources in place of its own, loaded
    /// once for both. The two headers must have the same @SQ names in the same order.
    pub fn sharing(&self, of: &Refs) -> Refs {
        Refs { names: self.names.clone(), own: Mutex::new(self.own().clone()), inner: of.inner.clone() }
    }

    fn own(&self) -> MutexGuard<'_, Own> {
        self.own.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// The file given as the reference (fd->ref_fn).
    pub fn ref_fn(&self) -> Option<String> {
        self.own().ref_fn.clone()
    }

    fn lock(&self) -> MutexGuard<'_, Inner> {
        self.inner.lock().unwrap_or_else(|e| e.into_inner())
    }

    pub fn nref(&self) -> usize {
        self.names.len()
    }

    pub fn name(&self, id: i32) -> Option<&[u8]> {
        self.names.get(id as usize).map(|v| v.as_slice())
    }

    /// fd->refs->ref_id[id]->length: 0 until the sequence's source is known.
    pub fn length(&self, id: i32) -> i64 {
        self.lock().length(id)
    }

    /// The @SQ UR tag cram_write_SAM_hdr sets on the written header (cram_populate_ref reads that header).
    pub fn set_ur(&self, id: usize, ur: &[u8]) {
        self.own().ur[id] = Some(ur.to_vec());
    }

    /// cram_load_reference(fd, fn) for an explicit reference.
    pub fn set_reference(&self, path: &str) -> Result<(), ()> {
        let r = self.lock().load_fai(&self.names, path, true);
        self.own().ref_fn = Some(path.to_string());
        r
    }

    /// cram_get_ref(fd, id, 1, 0): the whole sequence (None with htslib's warnings when it cannot be had).
    pub fn get(&self, id: i32) -> Option<Arc<Vec<u8>>> {
        if id < 0 || id as usize >= self.names.len() {
            hts_err!("[E::cram_get_ref] No reference found for id {id}");
            return None;
        }
        self.lock().get(&self.names, &self.own, id)
    }
}

impl Inner {
    fn length(&self, id: i32) -> i64 {
        match self.slots.get(id as usize) {
            Some(Slot::Fasta { len, .. }) => *len,
            Some(Slot::Raw { data }) => data.len() as i64,
            _ => 0,
        }
    }

    /// refs_load_fai + refs2id: the sequences of `path` (a FASTA, or its .fai) back the header's names that
    /// have no source yet. Err when the reference cannot be opened.
    fn load_fai(&mut self, names: &[Vec<u8>], path: &str, is_err: bool) -> Result<(), ()> {
        let fa_path = path.strip_suffix(".fai").filter(|_| path.len() > 4).unwrap_or(path);
        let Some(r) = fai_load(fa_path) else {
            hts_err!("[E::refs_load_fai] Failed to open reference file '{fa_path}'");
            // hopen of the .fai fails after the FASTA itself opened: perror(fai_fn); a missing FASTA stops earlier
            if is_err && std::path::Path::new(fa_path).exists() {
                eprintln!("{fa_path}.fai: No such file or directory");
            }
            return Err(());
        };
        let ents = r.entries();
        self.fastas.push(r);
        let fa = self.fastas.len() - 1;
        for (name, len) in ents {
            if let Some(i) = names.iter().position(|n| *n == name)
                && matches!(self.slots[i], Slot::Unknown)
            {
                self.slots[i] = Slot::Fasta { fa, len: len as i64 };
            }
        }
        Ok(())
    }

    /// cram_populate_ref: M5 in REF_CACHE, then REF_PATH, then the UR file.
    fn populate(&mut self, names: &[Vec<u8>], own: &Own, id: usize) -> Result<(), ()> {
        if let Some(m5) = &own.m5[id] {
            let m5s = String::from_utf8_lossy(m5).into_owned();
            if let Ok(cache) = std::env::var("REF_CACHE")
                && !cache.is_empty()
                && let Some(p) = expand_cache_path(&cache, &m5s)
                && std::fs::metadata(&p).map(|m| m.is_file()).unwrap_or(false)
                && let Some(d) = read_whole(&p)
            {
                // cram_ref_load -> load_ref_portion: upper-cased
                self.slots[id] = Slot::Raw { data: Arc::new(d.to_ascii_uppercase()) };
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
                    self.slots[id] = Slot::Raw { data: Arc::new(d) };
                    return Ok(());
                }
            }
        }
        let Some(ur) = &own.ur[id] else { return Err(()) };
        let ur = String::from_utf8_lossy(ur).into_owned();
        if ur.contains("://") && !ur.starts_with("file:") {
            hts_err!("[E::cram_populate_ref] UR tags pointing to remote files are not supported");
            return Err(());
        }
        let f = ur.strip_prefix("file:").unwrap_or(&ur).to_string();
        self.load_fai(names, &f, false)?;
        Ok(())
    }

    fn get(&mut self, names: &[Vec<u8>], own: &Mutex<Own>, id: i32) -> Option<Arc<Vec<u8>>> {
        if let Some((_, d)) = self.cache.iter().find(|(i, _)| *i == id) {
            return Some(d.clone());
        }
        let u = id as usize;
        if matches!(self.slots[u], Slot::Unknown) {
            let own = own.lock().unwrap_or_else(|e| e.into_inner());
            let name = names[u].clone();
            let w = |pre: &str, post: &str| {
                let mut m = pre.as_bytes().to_vec();
                m.extend_from_slice(&name);
                m.extend_from_slice(post.as_bytes());
                crate::hrecs::log_bytes(3, b'W', "cram_get_ref", &m);
            };
            if own.ref_fn.is_some() {
                w("Reference file given, but ref '", "' not present");
            }
            if self.populate(names, &own, u).is_err() {
                w("Failed to populate reference \"", "\"");
                hts_warn!("[W::cram_get_ref] See https://www.htslib.org/doc/reference_seqs.html for further suggestions");
                return None;
            }
            if matches!(self.slots[u], Slot::Unknown) {
                // The UR file was loaded but lacks the sequence: cram_ref_load opens the entry's file, named by its
                // M5 (bgzf_open_ref builds a .fai first), and fails quietly after that.
                if let Some(m5) = &own.m5[u] {
                    let f = String::from_utf8_lossy(m5).into_owned();
                    if std::fs::metadata(format!("{f}.fai")).is_err()
                        && let Err(e) = std::fs::File::open(&f)
                    {
                        hts_err!("[E::fai_build3_core] Failed to open the file {f} : {}", super::writer::strerror(&e));
                    }
                }
                return None;
            }
        }
        // Sorted input moves on to the next reference for good: the earlier ones go before it is loaded (as
        // cram_ref_load frees the last one first), and containers still encoding against them keep them until done.
        self.cache.retain(|(i, _)| *i > id);
        let d = match &self.slots[u] {
            Slot::Fasta { fa, .. } => {
                let mut s = self.fastas[*fa].fetch_seq(&names[u])?;
                s.make_ascii_uppercase();
                Arc::new(s)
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

    /// CRAM_OPT_SHARED_REF: a sequence is loaded once for both files, whichever asks first, and each looks for it
    /// with its own header's UR.
    #[test]
    fn shared_between_files() {
        let d = std::env::temp_dir().join(format!("samtools-rs-sharedref-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let fa = d.join("r.fa").to_str().unwrap().to_string();
        std::fs::write(&fa, ">c\nacgt\n>d\nGGCC\n").unwrap();
        std::fs::write(format!("{fa}.fai"), "c\t4\t3\t4\t5\nd\t4\t11\t4\t5\n").unwrap();
        let names = vec![b"c".to_vec(), b"d".to_vec()];
        let without = Refs::new(names.clone(), vec![None; 2], vec![None; 2]);
        let with = Refs::new(names, vec![None; 2], vec![Some(fa.into_bytes()); 2]).sharing(&without);
        assert!(without.get(0).is_none());
        let c = with.get(0).unwrap();
        assert_eq!(c.as_slice(), b"ACGT");
        assert!(Arc::ptr_eq(&c, &without.get(0).unwrap()));
        assert!(Arc::ptr_eq(&without.get(1).unwrap(), &with.get(1).unwrap()));
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn paths() {
        assert_eq!(expand_cache_path("/c/%2s/%2s/%s", "abcdef"), Some("/c/ab/cd/ef".into()));
        assert_eq!(expand_cache_path("/c", "abc"), Some("/c/abc".into()));
        assert_eq!(expand_path("abc", "/d/%s"), "/d/abc");
        assert_eq!(expand_path("abc", "/d/"), "/d/abc");
        assert_eq!(tokenise_search_path("/a:/b::c:http://h:80/x/%s"), vec!["/a", "/b:c", "http://h:80/x/%s"]);
    }
}
