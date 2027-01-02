//! bcftools sort (bcftools 1.25 vcfsort.c): records packed one after another into a block of -m bytes, a full block
//! sorted and written to a temporary file, 32 files of a layer merged into one of the next, and a last merge into the
//! output.
//!
//! Which records share a block shows in the output: within a block equal positions are ordered by strcmp of the
//! alleles joined by tabs, between blocks by strcasecmp of one allele after another. So the blocks end at the records
//! where the C's end (`Chunk::c_size` counts the bytes the C's packed_bcf_t takes) and the layers are merged when the
//! C merges them. Otherwise the temporary files are this program's own affair: the last block is merged from memory,
//! where the C writes it too, and nothing is left on the disk when the program is killed (`TmpDir`).

use super::cmd::{apply_verbosity, fail, getopt, o, parse_otype, set_wmode, Opt};
use super::cmd2::{hts_open_error, open_with_header, OpenStage};
use super::hdr::Header;
use super::io::{bgzf_close, bgzf_flushed, IndexFmt, Writer};
use super::rec::{dec_size, Record, BT_CHAR, TYPE_SHIFT};
use crate::hts::{log_enabled, strerror_text};
use crate::out::BgzfOut;
use noodles_bgzf as bgzf;
use std::borrow::Cow;
use std::cmp::Ordering;
use std::ffi::{c_char, CString, OsString};
use std::fs::File;
use std::io::{self, BufRead, Read, Seek};
use std::os::unix::ffi::{OsStrExt, OsStringExt};
use std::os::unix::fs::{DirBuilderExt, PermissionsExt};
use std::path::PathBuf;

/// MAX_TMP_FILES_PER_LAYER, MERGE_LAYERS
const PER_LAYER: usize = 32;
const LAYERS: usize = 12;

unsafe extern "C" {
    fn mkdtemp(template: *mut c_char) -> *mut c_char;
    fn strtod(s: *const c_char, end: *mut *mut c_char) -> f64;
}

/// Why the sort ended: clean_files_and_throw (its message, then "Cleaning") or error() (the message alone).
#[derive(Debug)]
enum Stop {
    Throw(String),
    Error(String),
}

fn throw<T>(m: String) -> Result<T, Stop> {
    Err(Stop::Throw(m))
}

fn errno_text(e: &io::Error) -> String {
    e.raw_os_error().map_or_else(|| e.to_string(), strerror_text)
}

// ---- packed records ----

fn put(b: &mut Vec<u8>, mut v: u64) {
    while v > 0x7f {
        b.push(v as u8 | 0x80);
        v >>= 7;
    }
    b.push(v as u8);
}

fn get(b: &mut &[u8]) -> u64 {
    let (mut v, mut shift) = (0, 0);
    loop {
        let c = b[0];
        *b = &b[1..];
        v |= u64::from(c & 0x7f) << shift;
        if c & 0x80 == 0 {
            return v;
        }
        shift += 7;
    }
}

/// The bytes `put` takes (pack_unsigned's).
fn put_len(v: u64) -> usize {
    (64 - (v | 1).leading_zeros() as usize).div_ceil(7)
}

/// pack_hts_pos's number for a signed one.
fn zigzag(v: i64) -> u64 {
    ((v << 1) ^ (v >> 63)) as u64
}

fn unzigzag(v: u64) -> i64 {
    (v >> 1) as i64 ^ -((v & 1) as i64)
}

/// A record without the length before it: QUAL, CHROM, POS, rlen, the counts, the length of the shared block, then
/// the shared and the per-sample blocks as BCF has them.
struct Packed<'a> {
    qual: u32,
    rid: i32,
    pos: i64,
    rlen: i64,
    n_info: usize,
    n_allele: usize,
    n_fmt: usize,
    n_sample: usize,
    shared: &'a [u8],
    indiv: &'a [u8],
}

impl<'a> Packed<'a> {
    fn new(mut b: &'a [u8]) -> Packed<'a> {
        let qual = u32::from_le_bytes(b[..4].try_into().unwrap());
        b = &b[4..];
        let rid = get(&mut b) as i32;
        let (pos, rlen) = (unzigzag(get(&mut b)), unzigzag(get(&mut b)));
        let [n_info, n_allele, n_fmt, n_sample, l_shared] = std::array::from_fn(|_| get(&mut b) as usize);
        let (shared, indiv) = b.split_at(l_shared);
        Packed { qual, rid, pos, rlen, n_info, n_allele, n_fmt, n_sample, shared, indiv }
    }

    /// read_packed_bcf: the record as it was read, less its errcode and its 64-bit mark.
    fn fill(&self, r: &mut Record) {
        r.rid = self.rid;
        r.pos = self.pos;
        r.rlen = self.rlen;
        r.qual = self.qual;
        r.n_info = self.n_info;
        r.n_allele = self.n_allele;
        r.n_fmt = self.n_fmt;
        r.n_sample = self.n_sample;
        r.shared.clear();
        r.shared.extend_from_slice(self.shared);
        r.indiv.clear();
        r.indiv.extend_from_slice(self.indiv);
        r.errcode = 0;
        r.is_64bit = false;
        r.unpacked = false;
    }

    fn alleles(&self) -> Alleles<'a> {
        Alleles::new(self.shared, self.n_allele).unwrap()
    }
}

/// bcf_dec_size on data that may end too early or name no type.
fn size_checked(p: &[u8]) -> Option<(usize, u8, usize)> {
    let &c = p.first()?;
    if c & 0xf > BT_CHAR || (c >> 4 == 15 && p.len() < 10) {
        return None;
    }
    let (n, t, m) = dec_size(p);
    (n <= p.len() && n << TYPE_SHIFT[t as usize] <= p.len() - m).then_some((n, t, m))
}

/// bcf1_t's d.allele strings, read from the shared block.
struct Alleles<'a> {
    p: &'a [u8],
    left: usize,
}

impl<'a> Alleles<'a> {
    /// None when the ID does not fit in the block.
    fn new(shared: &'a [u8], n_allele: usize) -> Option<Alleles<'a>> {
        let (n, t, m) = size_checked(shared)?;
        Some(Alleles { p: &shared[m + (n << TYPE_SHIFT[t as usize])..], left: n_allele })
    }
}

impl<'a> Iterator for Alleles<'a> {
    type Item = Cow<'a, [u8]>;

    fn next(&mut self) -> Option<Cow<'a, [u8]>> {
        if self.left == 0 {
            return None;
        }
        let (n, t, m) = size_checked(self.p)?;
        let (data, rest) = self.p[m..].split_at(n << TYPE_SHIFT[t as usize]);
        self.p = rest;
        self.left -= 1;
        // bcf_fmt_array: text up to a NUL, "." for no text, numbers written out
        Some(match (n, t) {
            (0, _) => Cow::Borrowed(b"."),
            (_, BT_CHAR) => Cow::Borrowed(&data[..data.iter().position(|&c| c == 0).unwrap_or(n)]),
            _ => {
                let mut s = Vec::new();
                super::text::fmt_array(&mut s, n, t, data);
                Cow::Owned(s)
            }
        })
    }
}

/// cmp_bcf_pos_ref_alt for records at one position: allele by allele, strcasecmp.
fn cmp_ref_alt(a: &[u8], b: &[u8]) -> Ordering {
    let (mut a, mut b) = (Packed::new(a).alleles(), Packed::new(b).alleles());
    loop {
        match (a.next(), b.next()) {
            (None, None) => return Ordering::Equal,
            (None, _) => return Ordering::Less,
            (_, None) => return Ordering::Greater,
            (Some(x), Some(y)) => {
                let o = x.iter().map(u8::to_ascii_lowercase).cmp(y.iter().map(u8::to_ascii_lowercase));
                if o != Ordering::Equal {
                    return o;
                }
            }
        }
    }
}

// ---- records in memory ----

/// The offset that stands for `Chunk::last`.
const LAST: u64 = u64::MAX;

#[derive(Clone, Copy)]
struct Key {
    /// CHROM, and POS + 1 in the lower 32 bits. Only a record of `Chunk::last` can have a larger POS (see `push`),
    /// and it is then after all others of its CHROM.
    at: u64,
    off: u64,
}

/// The records since the last temporary file: vcfsort.c's mem_block and buf.
struct Chunk {
    /// Packed records, each after its length. Allocated whole at the start, as the C's; its pages are used as they
    /// fill.
    block: Vec<u8>,
    /// The record that did not fit and ends the chunk.
    last: Vec<u8>,
    /// `pack`'s buffer for a record's numbers.
    head: Vec<u8>,
    keys: Vec<Key>,
    /// args->max_mem, args->mem
    max_mem: usize,
    mem: usize,
}

impl Chunk {
    fn rec(&self, off: u64) -> &[u8] {
        let mut b = if off == LAST { &self.last[..] } else { &self.block[off as usize..] };
        let n = get(&mut b) as usize;
        &b[..n]
    }

    /// The bytes buf_push wants free before it packs the record, and the bytes the packed record then takes, less
    /// the alignment. None when the alleles are damaged.
    fn c_size(r: &Record) -> Option<(usize, usize)> {
        let mut al = Alleles::new(&r.shared, r.n_allele)?;
        let beg = al.p.len();
        let joined: usize = al.by_ref().map(|a| a.len() + 1).sum();
        if al.left > 0 {
            return None;
        }
        let data = r.shared.len() + r.indiv.len();
        let counts = [zigzag(r.rlen), r.n_info as u64, r.n_allele as u64, r.n_fmt as u64, r.n_sample as u64];
        let lens = [r.shared.len() as u64, r.indiv.len() as u64];
        let ints: usize = counts.iter().chain(&lens).map(|&v| put_len(v)).sum();
        // sizeof(packed_bcf_t), the alleles with a tab or the NUL after each, the numbers, the data
        Some((74 + data + (beg - al.p.len()), 24 + joined.max(1) + ints + data))
    }

    /// pack_bcf_data: the record after its length at the end of `b`.
    fn pack(r: &Record, head: &mut Vec<u8>, b: &mut Vec<u8>) {
        head.clear();
        head.extend_from_slice(&r.qual.to_le_bytes());
        for v in [r.rid as u32 as u64, zigzag(r.pos), zigzag(r.rlen)] {
            put(head, v);
        }
        for n in [r.n_info, r.n_allele, r.n_fmt, r.n_sample, r.shared.len()] {
            put(head, n as u64);
        }
        put(b, (head.len() + r.shared.len() + r.indiv.len()) as u64);
        for part in [&*head, &r.shared, &r.indiv] {
            b.extend_from_slice(part);
        }
    }

    /// buf_push. Ok(false): the record did not fit, and the chunk is to be written out with it.
    fn push(&mut self, r: &Record) -> Result<bool, Stop> {
        let Some((want, size)) = Chunk::c_size(r) else {
            return throw("Error encountered while parsing the input\n".into());
        };
        let fits = want <= self.max_mem.saturating_sub(self.mem);
        if fits && r.is_64bit {
            // htslib marks the record (unpacked |= BCF_IS_64BIT), so it no longer equals BCF_UN_STR, and bcftools
            // sort aborts; a record that does not fit is not looked at.
            eprintln!(
                "Assertion failed: (rec->unpacked==BCF_UN_STR && !rec->d.flt && !rec->d.info && !rec->d.fmt && !rec->d.var), function buf_push, file vcfsort.c, line 477."
            );
            std::process::abort();
        }
        let at = (r.rid as u32 as u64) << 32 | (r.pos + 1).clamp(0, u32::MAX as i64) as u64;
        if fits {
            self.keys.push(Key { at, off: self.block.len() as u64 });
            Chunk::pack(r, &mut self.head, &mut self.block);
            self.mem = self.mem.next_multiple_of(8) + size;
        } else {
            self.keys.push(Key { at, off: LAST });
            self.last.clear();
            Chunk::pack(r, &mut self.head, &mut self.last);
        }
        Ok(fits)
    }

    /// cmp_packed_bcf_pos_ref_alt_stable's order: CHROM, POS, strcmp of the alleles joined by tabs, the input's order.
    /// The alleles are looked at only where several records have one position, and joined once for each of those.
    fn sort(&mut self) {
        let mut keys = std::mem::take(&mut self.keys);
        keys.sort_unstable_by_key(|k| (k.at, k.off));
        let mut text: Vec<u8> = Vec::new();
        // where in `text` a record's alleles start, how long they are, and its offset
        let mut ties: Vec<(usize, usize, u64)> = Vec::new();
        for run in keys.chunk_by_mut(|a, b| a.at == b.at).filter(|r| r.len() > 1) {
            text.clear();
            ties.clear();
            for k in run.iter() {
                let beg = text.len();
                for a in Packed::new(self.rec(k.off)).alleles() {
                    text.extend_from_slice(&a);
                    text.push(b'\t');
                }
                // without the last tab
                ties.push((beg, (text.len() - beg).saturating_sub(1), k.off));
            }
            ties.sort_unstable_by(|a, b| {
                text[a.0..a.0 + a.1].cmp(&text[b.0..b.0 + b.1]).then(a.2.cmp(&b.2))
            });
            for (k, t) in run.iter_mut().zip(&ties) {
                k.off = t.2;
            }
        }
        self.keys = keys;
    }

    fn clear(&mut self) {
        self.block.clear();
        self.keys.clear();
        self.mem = 0;
    }
}

// ---- temporary files ----

/// The directory for the temporary files (init's mkdtemp). It is on the disk only while a file is made in it, and a
/// file loses its name as soon as it is open, so a sort that is killed leaves nothing (the C leaves the directory and
/// its files). Where the system does not allow that (an open file without a name on some network disks), both stay
/// until the end.
struct TmpDir {
    path: PathBuf,
    there: bool,
    /// args->tmp_count
    count: usize,
}

impl TmpDir {
    fn new(prefix: Option<&str>) -> Result<TmpDir, Stop> {
        // init_tmp_prefix
        let t = match prefix {
            Some(p) => format!("{p}XXXXXX").into_bytes(),
            None => {
                let d = std::env::var_os("TMPDIR").unwrap_or_else(|| "/tmp".into());
                [d.as_bytes(), b"/bcftools.XXXXXX"].concat()
            }
        };
        // an argument and an environment variable have no NUL
        let mut t = CString::new(t).unwrap().into_bytes_with_nul();
        // SAFETY: mkdtemp changes the template in place, within its length.
        let ok = !unsafe { mkdtemp(t.as_mut_ptr().cast()) }.is_null();
        let e = io::Error::last_os_error();
        t.pop();
        let path = PathBuf::from(OsString::from_vec(t));
        if !ok {
            return Err(Stop::Error(format!("mkdtemp({}) failed: {}\n", path.display(), errno_text(&e))));
        }
        if let Err(e) = std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o700)) {
            let m = errno_text(&e);
            return Err(Stop::Error(format!("chmod({},S_IRUSR|S_IWUSR|S_IXUSR) failed: {m}\n", path.display())));
        }
        let mut d = TmpDir { path, there: true, count: 0 };
        d.remove();
        Ok(d)
    }

    fn remove(&mut self) {
        self.there = self.there && std::fs::remove_dir(&self.path).is_err();
    }

    /// open_tmp_file, and BGZF at level 1 into it.
    fn create(&mut self, merged: bool) -> Result<(TmpFile, BgzfOut), Stop> {
        let path = self.path.join(format!("{:05}{}", self.count, if merged { ".bcf" } else { "" }));
        self.count += 1;
        let mut make = || {
            if !self.there {
                std::fs::DirBuilder::new().mode(0o700).create(&self.path)?;
                self.there = true;
            }
            let file = File::options().read(true).write(true).create_new(true).open(&path)?;
            let named = std::fs::remove_file(&path).is_err();
            let f = TmpFile { file, path: path.clone(), named };
            let out = BgzfOut::new(Box::new(f.file.try_clone()?), Some(1), 0);
            Ok((f, out))
        };
        let r = make();
        self.remove();
        r.map_err(|e: io::Error| Stop::Throw(format!("Cannot write {}: {}\n", path.display(), errno_text(&e))))
    }
}

impl Drop for TmpDir {
    fn drop(&mut self) {
        self.remove();
    }
}

struct TmpFile {
    file: File,
    path: PathBuf,
    /// Its name could not be removed while it is open.
    named: bool,
}

impl Read for TmpFile {
    fn read(&mut self, b: &mut [u8]) -> io::Result<usize> {
        self.file.read(b)
    }
}

impl Drop for TmpFile {
    fn drop(&mut self) {
        if self.named {
            let _ = std::fs::remove_file(&self.path);
        }
    }
}

/// A block being merged, with its current record.
enum Source<'a> {
    /// A temporary file (no reader once it is at its end).
    File { rd: Option<bgzf::io::Reader<TmpFile>>, path: PathBuf, rec: Vec<u8> },
    /// The sorted records in memory.
    Mem { chunk: &'a Chunk, keys: std::slice::Iter<'a, Key>, rec: &'a [u8] },
}

impl<'a> Source<'a> {
    fn file(mut f: TmpFile) -> Result<Source<'a>, Stop> {
        let path = f.path.clone();
        match f.file.rewind() {
            Ok(()) => Ok(Source::File { rd: Some(bgzf::io::Reader::new(f)), path, rec: Vec::new() }),
            Err(e) => throw(format!("Could not read {}: {}\n", path.display(), errno_text(&e))),
        }
    }

    fn mem(chunk: &'a Chunk) -> Source<'a> {
        Source::Mem { chunk, keys: chunk.keys.iter(), rec: &[] }
    }

    fn rec(&self) -> &[u8] {
        match self {
            Source::File { rec, .. } => rec,
            Source::Mem { rec, .. } => rec,
        }
    }

    /// blk_read: the next record; false at the end, where a file is closed.
    fn next(&mut self) -> Result<bool, Stop> {
        let (rd, path, rec) = match self {
            Source::File { rd, path, rec } => (rd, path, rec),
            Source::Mem { chunk, keys, rec } => {
                let k = keys.next();
                *rec = k.map_or(&[], |k| chunk.rec(k.off));
                return Ok(k.is_some());
            }
        };
        let more = match rd {
            Some(rd) => read_packed(rd, rec).map_err(|_| Stop::Throw(format!("Error reading {}\n", path.display())))?,
            None => false,
        };
        if !more {
            *rd = None;
        }
        Ok(more)
    }
}

/// read_packed_bcf's reading: false at the end of the file.
fn read_packed(rd: &mut impl BufRead, rec: &mut Vec<u8>) -> io::Result<bool> {
    let (mut n, mut shift) = (0u64, 0);
    loop {
        let Some(&c) = rd.fill_buf()?.first() else {
            return if shift == 0 { Ok(false) } else { Err(io::ErrorKind::UnexpectedEof.into()) };
        };
        rd.consume(1);
        n |= u64::from(c & 0x7f) << shift;
        shift += 7;
        if c & 0x80 == 0 {
            break;
        }
    }
    rec.resize(n as usize, 0);
    rd.read_exact(rec)?;
    Ok(true)
}

/// A block in the heap of `merge`: CHROM and POS of its current record, its number.
type Entry = (i32, i64, usize);

fn entry(src: &[Source], i: usize) -> Entry {
    let p = Packed::new(src[i].rec());
    (p.rid, p.pos, i)
}

/// blk_is_smaller
fn is_smaller(src: &[Source], a: Entry, b: Entry) -> bool {
    let o = (a.0, a.1).cmp(&(b.0, b.1)).then_with(|| cmp_ref_alt(src[a.2].rec(), src[b.2].rec()));
    o.then(a.2.cmp(&b.2)).is_lt()
}

fn sift_down(src: &[Source], heap: &mut [Entry], mut i: usize) {
    loop {
        let mut m = 2 * i + 1;
        if m >= heap.len() {
            return;
        }
        if m + 1 < heap.len() && is_smaller(src, heap[m + 1], heap[m]) {
            m += 1;
        }
        if !is_smaller(src, heap[m], heap[i]) {
            return;
        }
        heap.swap(i, m);
        i = m;
    }
}

/// merge_blocks: the blocks' records, smallest first, and of equal ones the earlier block's. No two blocks' current
/// records compare equal, so any heap takes them in the C's order.
fn merge(mut src: Vec<Source>, mut emit: impl FnMut(&[u8]) -> Result<(), Stop>) -> Result<(), Stop> {
    let mut heap: Vec<Entry> = Vec::with_capacity(src.len());
    for i in 0..src.len() {
        if src[i].next()? {
            heap.push(entry(&src, i));
        }
    }
    for i in (0..heap.len() / 2).rev() {
        sift_down(&src, &mut heap, i);
    }
    while let Some(&(_, _, i)) = heap.first() {
        emit(src[i].rec())?;
        if src[i].next()? {
            heap[0] = entry(&src, i);
        } else {
            heap.swap_remove(0);
        }
        sift_down(&src, &mut heap, 0);
    }
    Ok(())
}

// ---- the command ----

struct Sorter {
    chunk: Chunk,
    /// args->blk, in the input's order
    files: Vec<TmpFile>,
    /// args->tmp_layers: how many of `files` are of each layer, the last files being of layer 0.
    layers: [usize; LAYERS],
    dir: TmpDir,
}

impl Sorter {
    /// init
    fn new(max_mem: usize, tmp: Option<&str>) -> Result<Sorter, Stop> {
        let max_mem = (max_mem as f64 * 0.9) as usize;
        let mut block = Vec::new();
        if block.try_reserve_exact(max_mem).is_err() {
            return Err(Stop::Error(format!(
                "Error: could not allocate {max_mem} bytes of memory, try reducing --max-mem\n"
            )));
        }
        let dir = TmpDir::new(tmp)?;
        eprintln!("Writing to {}", dir.path.display());
        // Past the sizes `bigalloc` keeps (16 MB), so that what the list grows out of is not kept: it is moved without
        // a copy, and its pages too are used as they fill.
        let keys = Vec::with_capacity((20 << 20) / std::mem::size_of::<Key>());
        let chunk = Chunk { block, last: Vec::new(), head: Vec::new(), keys, max_mem, mem: 0 };
        Ok(Sorter { chunk, files: Vec::new(), layers: [0; LAYERS], dir })
    }

    /// buf_flush up to the writing: the chunk sorted, and room for one more file made.
    fn sort_chunk(&mut self, out: &str) -> Result<(), Stop> {
        self.chunk.sort();
        if self.layers[0] >= PER_LAYER { self.partial_merge(out) } else { Ok(()) }
    }

    /// buf_flush
    fn flush(&mut self, out: &str) -> Result<(), Stop> {
        self.sort_chunk(out)?;
        let (f, mut w) = self.dir.create(false)?;
        // the C misses bgzf_write_small's failures (it compares -1 with an unsigned length), so the message is the
        // close's either way
        let written = self.chunk.keys.iter().try_for_each(|k| write_packed(&mut w, self.chunk.rec(k.off)));
        if written.and_then(|()| bgzf_close(w)).is_err() {
            return throw(format!("[buf_flush] Error: close failed .. {}\n", f.path.display()));
        }
        self.files.push(f);
        self.layers[0] += 1;
        self.chunk.clear();
        Ok(())
    }

    /// do_partial_merge: the full layers from the lowest up become one file of the next. `out` is the output's
    /// name, which merge_blocks gives in its message here too.
    fn partial_merge(&mut self, out: &str) -> Result<(), Stop> {
        let (mut to_layer, mut to_merge) = (0, 0);
        while to_layer < LAYERS && self.layers[to_layer] >= PER_LAYER {
            to_merge += std::mem::take(&mut self.layers[to_layer]);
            to_layer += 1;
        }
        let (f, mut w) = self.dir.create(true)?;
        let files = self.files.split_off(self.files.len() - to_merge);
        merge(files.into_iter().map(Source::file).collect::<Result<_, _>>()?, |rec| {
            write_packed(&mut w, rec)
                .or_else(|_| throw(format!("[merge_blocks] Error: cannot write to {out}\n")))
        })?;
        if bgzf_close(w).is_err() {
            return throw(format!("Close failed: {}\n", f.path.display()));
        }
        self.files.push(f);
        self.layers[to_layer.min(LAYERS - 1)] += 1;
        Ok(())
    }

    /// sort_blocks: the input read, all but its last chunk in temporary files. Returns its header.
    fn read_input(&mut self, fname: &str, out: &str) -> Result<Header, Stop> {
        let mut r = match open_with_header(fname) {
            Ok(r) => r,
            Err(OpenStage::File) => return throw(format!("Could not read {fname}\n")),
            Err(OpenStage::Header) => return throw(format!("Could not read VCF/BCF headers from {fname}\n")),
        };
        let mut rec = Record::default();
        loop {
            match r.read(&mut rec) {
                Ok(true) => {}
                Ok(false) => break,
                Err(()) => return throw("Error encountered while parsing the input\n".into()),
            }
            if rec.errcode != 0 {
                let chrom = String::from_utf8_lossy(r.header.ctg_name(rec.rid));
                return throw(format!("Error encountered while parsing the input at {chrom}:{}\n", rec.pos + 1));
            }
            if !self.chunk.push(&rec)? {
                self.flush(out)?;
            }
        }
        if !self.chunk.keys.is_empty() {
            self.sort_chunk(out)?;
        }
        if r.bgzf_failed() {
            return throw(format!("Close failed: {fname}\n"));
        }
        Ok(r.header)
    }
}

fn write_packed(w: &mut BgzfOut, rec: &[u8]) -> io::Result<()> {
    let (mut len, mut n) = ([0u8; 10], rec.len());
    let mut l = 0;
    while n > 0x7f {
        len[l] = n as u8 | 0x80;
        n >>= 7;
        l += 1;
    }
    len[l] = n as u8;
    bgzf_flushed(w.write_all(&len[..=l]).and_then(|()| w.write_all(rec)))
}

struct Opts {
    fname: String,
    out: String,
    /// -O: the type and the level
    otype: char,
    level: i32,
    max_mem: usize,
    tmp: Option<String>,
    /// --threads: for the output's blocks, as in the C
    threads: i32,
    /// -W
    index: Option<IndexFmt>,
}

/// main_sort after its options. Returns how many blocks the last merge had.
fn run(o: &Opts) -> Result<usize, Stop> {
    run_to(o, |mode, level| Writer::create(&o.out, mode, level, o.threads))
}

fn run_to(o: &Opts, open: impl FnOnce(char, i32) -> io::Result<Writer>) -> Result<usize, Stop> {
    let mut s = Sorter::new(o.max_mem, o.tmp.as_deref())?;
    let verbose = log_enabled(4);
    let mut t0 = std::time::Instant::now();
    let h = s.read_input(&o.fname, &o.out)?;
    if verbose {
        eprintln!("Phase 1 (sort and merge to temporary files): {:.6} seconds", t0.elapsed().as_secs_f64());
        t0 = std::time::Instant::now();
    }
    // merge_to_output
    let out = &o.out;
    let (mode, level) = set_wmode(o.otype, out, o.level).map_err(Stop::Error)?;
    let mut w = match open(mode, level) {
        Ok(w) => w,
        Err(e) => {
            hts_open_error(out, &e);
            return throw(format!("[merge_to_output] Error: cannot open {out}\n"));
        }
    };
    let mut src = std::mem::take(&mut s.files).into_iter().map(Source::file).collect::<Result<Vec<_>, _>>()?;
    if !s.chunk.keys.is_empty() {
        src.push(Source::mem(&s.chunk));
    }
    let n = src.len();
    eprintln!("Merging {n} temporary files");
    let failed = || Stop::Throw(format!("[merge_blocks] Error: cannot write to {out}\n"));
    let mut rec = Record::default();
    if o.index.is_some() {
        w.will_index();
    }
    let r = w.write_header(&h).map_err(|_| failed()).and_then(|()| {
        if let Some(f) = o.index
            && w.init_index(&h, out, f).is_err()
        {
            return Err(Stop::Error(format!("Error: failed to initialise index for {out}\n")));
        }
        merge(src, |p| {
            Packed::new(p).fill(&mut rec);
            w.write(&h, &mut rec).map_err(|()| failed())
        })
    });
    if let Err(e) = r {
        w.abandon();
        return Err(e);
    }
    if let Err(name) = w.save_index() {
        return Err(Stop::Error(match w.close() {
            Ok(()) => format!("Error: cannot write to index {name}\n"),
            Err(_) => format!("Error: close failed .. {out}\n"),
        }));
    }
    eprintln!("Done");
    if w.close().is_err() {
        return throw(format!("Close failed: {out}\n"));
    }
    eprintln!("Cleaning");
    if verbose {
        eprintln!("Phase 2 (merge temporary files to output): {:.6} seconds", t0.elapsed().as_secs_f64());
    }
    Ok(n)
}

/// parse_mem_string: metric units, and anything else after the number ignored.
fn parse_mem(a: &str) -> Option<usize> {
    let s = CString::new(a).ok()?;
    let mut end = std::ptr::null_mut();
    // SAFETY: strtod reads the NUL-terminated string and sets `end` inside it.
    let (v, n) = unsafe {
        let v = strtod(s.as_ptr(), &mut end);
        (v, end.offset_from(s.as_ptr()) as usize)
    };
    let unit = match a[n..].to_ascii_lowercase().as_str() {
        _ if n == 0 => return None,
        "k" => 1e3,
        "m" => 1e6,
        "g" => 1e9,
        _ => 1.0,
    };
    Some((v * unit) as usize)
}

pub fn main_sort(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'm', "max-mem", true),
        o(b'T', "temp-dir", true),
        o(b'O', "output-type", true),
        o(b'o', "output-file", true),
        o(b'o', "output", true),
        o(b'h', "help", false),
        o(b'W', "write-index", false),
        o(b'v', "verbosity", true),
        o(0, "threads", true),
        o(b'?', "", false),
    ];
    let usage = |e: &str| super::usage::fail(e, super::usage::SORT, 1);
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return usage(&e),
    };
    let mut op =
        Opts { fname: "-".into(), out: "-".into(), otype: 'v', level: -1, max_mem: 768_000_000, tmp: None, threads: 0, index: None };
    for (n, a) in ps {
        match n.as_str() {
            "m" => match parse_mem(&a) {
                Some(m) => op.max_mem = m,
                None => return fail(&format!("Could not parse the memory string: \"{a}\"\n")),
            },
            "T" => op.tmp = Some(a),
            "threads" => op.threads = crate::getopt::strtol(a.as_bytes(), 0).0 as i32,
            "o" => op.out = a,
            "O" => match parse_otype(&a) {
                Ok((t, l)) => {
                    op.otype = t.unwrap_or(op.otype);
                    op.level = l.unwrap_or(op.level);
                }
                Err(e) => return fail(&e),
            },
            "W" => match IndexFmt::parse(&a) {
                Ok(f) => op.index = Some(f),
                Err(e) => return fail(&e),
            },
            "v" => {
                if let Err(m) = apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            "h" | "?" => return usage(""),
            _ => {}
        }
    }
    match rest.into_iter().next() {
        Some(f) => op.fname = f,
        None if super::usage::stdin_is_tty() => return usage(""),
        None => {}
    }
    match run(&op) {
        Ok(_) => 0,
        Err(Stop::Throw(m)) => fail(&format!("{m}Cleaning\n")),
        Err(Stop::Error(m)) => fail(&m),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Dir(PathBuf);

    impl Dir {
        fn new(name: &str) -> Dir {
            let d = std::env::temp_dir().join(format!("samtools-rs-bsort-{}-{name}", std::process::id()));
            std::fs::create_dir_all(&d).unwrap();
            Dir(d)
        }
        fn p(&self, f: &str) -> String {
            self.0.join(f).to_str().unwrap().to_string()
        }
        /// bcftools sort -m `max_mem` -O`otype` FILE: the blocks the last merge had, and the output.
        fn sort(&self, file: &str, max_mem: usize, otype: char) -> (usize, Vec<u8>) {
            let (fname, out) = (self.p(file), self.p("out"));
            let n = run(&Opts { fname, out: out.clone(), otype, level: -1, max_mem, tmp: Some(self.p("tmp.")), threads: 0, index: None }).unwrap();
            (n, std::fs::read(out).unwrap())
        }
    }

    impl Drop for Dir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    /// FNV-1a, 64 bits.
    fn hash(b: &[u8]) -> u64 {
        b.iter().fold(0xcbf29ce484222325, |h, &c| (h ^ u64::from(c)).wrapping_mul(0x100000001b3))
    }

    /// 3000 records at 40 positions of three chromosomes, with one or two samples' data of varying length and
    /// alleles that strcmp and strcasecmp order differently.
    fn vcf() -> String {
        let mut x = 12345u64;
        let mut r = |n: u64| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 33) % n
        };
        let mut s = String::from("##fileformat=VCFv4.2\n##contig=<ID=1>\n##contig=<ID=2>\n##contig=<ID=X>\n");
        s += "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n##INFO=<ID=S,Number=1,Type=String,Description=\"s\">\n";
        s += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n";
        s += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";
        const ALT: [&str; 12] =
            [".", "A", "a", "C", "c", "<DEL>", "<del>", "*", "AC,g", "Ac,G", "a,<*>", "acgtACGTacgtACGTacgt"];
        for i in 0..3000 {
            let (chrom, pos) = (["1", "2", "X"][r(3) as usize], r(40));
            let (rf, alt) = (["A", "a", "AC", "Ac", "g"][r(5) as usize], ALT[r(12) as usize]);
            let (dp, text) = (r(70000), "x".repeat(r(3) as usize * r(90) as usize + 1));
            s += &format!("{chrom}\t{pos}\tr{i}\t{rf}\t{alt}\t.\t.\tDP={dp};S={text}\tGT\t0/0\t0|0\n");
        }
        s
    }

    /// `vcf` without its records at position 0: htslib's index takes only one of them on a contig.
    fn vcf_from_1() -> String {
        vcf().split_inclusive('\n').filter(|l| l.split('\t').nth(1) != Some("0")).collect()
    }

    /// The blocks of the last merge ("Merging N temporary files") and the output are bcftools 1.25's (`bcftools sort
    /// -m N`), whose order of equal positions depends on where its blocks end and on its partial merges: 500 bytes
    /// make some 3000 blocks and two layers.
    #[test]
    fn blocks_and_order_are_the_c_ones() {
        let d = Dir::new("order");
        std::fs::write(d.p("in.vcf"), vcf()).unwrap();
        const WANT: [(usize, usize, u64); 7] = [
            (500, 52, 0x4b2b98f2da088852),
            (1500, 10, 0xf67c1a4fa60d9f66),
            (4000, 6, 0x529899227b4cf640),
            (20000, 20, 0x11b55c9bb16af1be),
            (150000, 3, 0x7402021cc5cd5f06),
            (300000, 2, 0x314914ecdd51d294),
            (768000000, 1, 0x6a4ae0b0209e3778),
        ];
        for (m, n, h) in WANT {
            let (gn, o) = d.sort("in.vcf", m, 'v');
            assert_eq!((m, gn, hash(&o)), (m, n, h));
        }
        // the input made BCF (`bcftools view --no-version -Ou`), and BCF written
        let a = ["view", "--no-version", "-Ou", "-o", &d.p("in.bcf"), &d.p("in.vcf")].map(String::from);
        assert_eq!(super::super::cmd::main(a.to_vec()), 0);
        for (m, n, h) in [(1500, 10, 0x8ae960e823ae17c5), (768000000, 1, 0x48abac3f322da7b3)] {
            let (gn, o) = d.sort("in.bcf", m, 'u');
            assert_eq!((m, gn, hash(&o)), (m, n, h));
        }
        // nothing left in the temporary files' place
        let mut left: Vec<_> = std::fs::read_dir(&d.0).unwrap().map(|e| e.unwrap().file_name()).collect();
        left.sort();
        assert_eq!(left, ["in.bcf", "in.vcf", "out"]);
    }

    /// The files -W writes are bcftools 1.25's, byte for byte (the numbers are its files' hashes): a CSI or a TBI of a
    /// VCF, a CSI of a BCF; contigs with and without a length in the header (the CSI of a VCF has 6 levels then, 8
    /// when `bcftools index` makes it), several blocks, and records longer than one.
    #[test]
    fn index_is_the_c_one() {
        let d = Dir::new("index");
        std::fs::write(d.p("nolen.vcf"), vcf_from_1()).unwrap();
        let long = vcf_from_1().replace(";S=x", &format!(";S={}", "ACGT".repeat(40))).replacen(";S=", &format!(";S={}", "y".repeat(70000)), 2);
        std::fs::write(d.p("len.vcf"), long.replace("<ID=1>", "<ID=1,length=900000000>").replace("<ID=X>", "<ID=X,length=5>")).unwrap();
        for (f, otype, w, ext, want) in [
            ("nolen.vcf", 'z', "-W", "csi", 0x2f96a14602671635),
            ("nolen.vcf", 'z', "-W=tbi", "tbi", 0x48435a9765990349),
            ("nolen.vcf", 'b', "-W=tbi", "csi", 0xf549d4b70c747914),
            ("len.vcf", 'z', "--write-index=csi", "csi", 0x986c7d2b37f1cf47),
            ("len.vcf", 'z', "-Wtbi", "tbi", 0x83a8cc9a53b7ad35),
            ("len.vcf", 'b', "--write-index", "csi", 0xafbbbd3afd12cc9a),
            ("len.vcf", 'u', "-W", "csi", 0xa3637fc68ac3271),
        ] {
            for threads in ["0", "3"] {
                let out = d.p("o");
                let a = ["sort", w, "-T", &d.p("tmp."), "--threads", threads, "-o", &out, &format!("-O{otype}"), &d.p(f)];
                assert_eq!(main_sort(&a.map(String::from)), 0);
                let got = std::fs::read(format!("{out}.{ext}")).unwrap();
                assert_eq!((f, otype, w, threads, hash(&got)), (f, otype, w, threads, want));
                std::fs::remove_file(format!("{out}.{ext}")).unwrap();
            }
        }
    }

    /// What -W refuses: a file that is not BGZF, standard output, an unknown format, a place that cannot be written,
    /// and a position past 2^29 in a TBI. The status is the C's, and no temporary file is left.
    #[test]
    fn index_refusals() {
        let d = Dir::new("noindex");
        std::fs::write(d.p("in.vcf"), vcf_from_1()).unwrap();
        std::fs::write(d.p("far.vcf"), vcf_from_1().replacen("\n1\t", "\n1\t536871000\t.\tA\tC\t.\t.\t.\tGT\t0\t0\n1\t", 1)).unwrap();
        let named = format!("{}##idx##{}", d.p("o"), d.p("my.tbi"));
        for (f, want, a) in [
            ("in.vcf", 255, ["-W", "-Ov", "-o", &d.p("o")]),
            ("in.vcf", 255, ["-W", "-Oz", "-o", "-"]),
            ("in.vcf", 255, ["-W=x", "-Oz", "-o", &d.p("o")]),
            ("in.vcf", 255, ["-W", "-Oz", "-o", &format!("{}##idx##{}", d.p("o"), d.p("no/dir"))]),
            ("far.vcf", 255, ["-W=tbi", "-Oz", "-o", &d.p("o")]),
            ("far.vcf", 0, ["-W", "-Oz", "-o", &d.p("o")]),
            ("in.vcf", 0, ["-W", "-Oz", "-o", &named]),
        ] {
            let mut args = vec!["sort".to_string(), "-m1500".into(), "-T".into(), d.p("tmp.")];
            args.extend(a.map(String::from));
            args.push(d.p(f));
            assert_eq!(main_sort(&args), want, "{args:?}");
        }
        let mut left: Vec<_> = std::fs::read_dir(&d.0).unwrap().map(|e| e.unwrap().file_name()).collect();
        left.sort();
        assert_eq!(left, ["far.vcf", "in.vcf", "my.tbi", "o", "o.csi"]);
    }

    /// An output that fails, in the middle of the merge or with the last bytes when it is closed, makes the sort fail
    /// (exit status 255 in `main_sort`) and leaves no temporary file.
    #[test]
    fn a_full_disk_fails_the_sort() {
        let d = Dir::new("full");
        std::fs::write(d.p("in.vcf"), vcf()).unwrap();
        for otype in ['v', 'u'] {
            let (_, whole) = d.sort("in.vcf", 1500, otype);
            let n = whole.len();
            assert!(n > 100000);
            for (room, want) in [(0, false), (n / 2, false), (n - 1, false), (n, true)] {
                let o = Opts { fname: d.p("in.vcf"), out: "x".into(), otype, level: -1, max_mem: 1500, tmp: Some(d.p("tmp.")), threads: 0, index: None };
                let r = run_to(&o, |mode, _| Ok(super::super::io::tests::full_disk(room, mode)));
                let msg = match &r {
                    Ok(_) => "",
                    Err(Stop::Throw(m) | Stop::Error(m)) => m,
                };
                // the last bytes are written by the close
                let text = if room == n - 1 { "Close failed: x\n" } else { "[merge_blocks] Error: cannot write to x\n" };
                assert_eq!((otype, room, msg), (otype, room, if want { "" } else { text }));
                let left = std::fs::read_dir(&d.0).unwrap().count();
                assert_eq!(left, 2, "{otype} {room}");
            }
        }
        let a = ["sort", "-T", &d.p("tmp."), "-o", &d.p("no/dir"), &d.p("in.vcf")].map(String::from);
        assert_eq!(main_sort(&a), 255);
    }

    /// An allele of no length (BCF only) is "." to the sort, between "*" and "/"; the order is that of bcftools 1.25
    /// in one block (-m 768M) and in a block for each record (-m 0).
    #[test]
    fn empty_alleles() {
        let d = Dir::new("empty");
        let h = Header::parse(b"##fileformat=VCFv4.2\n##contig=<ID=1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n").unwrap();
        let mut w = Writer::create(&d.p("in.bcf"), 'u', -1, 0).unwrap();
        w.write_header(&h).unwrap();
        for (i, al) in ["A /", "A ", "A *", " ", "A", "B", "a *", "* C", "/ C", " C"].iter().enumerate() {
            let mut r = Record { id: format!("r{i}").into_bytes(), qual: super::super::rec::FLOAT_MISSING, ..Record::default() };
            r.alleles = al.split(' ').map(|a| a.as_bytes().to_vec()).collect();
            r.repack();
            w.write(&h, &mut r).unwrap();
        }
        w.close().unwrap();
        let ids = |m: usize| {
            let o = String::from_utf8(d.sort("in.bcf", m, 'v').1).unwrap();
            o.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').nth(2).unwrap().to_string()).collect::<Vec<_>>().join(" ")
        };
        assert_eq!(ids(768_000_000), "r7 r3 r9 r8 r4 r2 r1 r0 r5 r6");
        assert_eq!(ids(0), "r7 r3 r9 r8 r4 r2 r6 r1 r0 r5");
    }

    /// A temporary file has no name once it is open, and its directory is gone with it: what a killed sort leaves.
    #[test]
    fn temporary_files_leave_nothing() {
        let d = Dir::new("tmp");
        let mut t = TmpDir::new(Some(&d.p("x"))).unwrap();
        let (f, mut w) = t.create(false).unwrap();
        assert_eq!(f.path, t.path.join("00000"));
        assert!(!f.named && std::fs::read_dir(&d.0).unwrap().next().is_none());
        write_packed(&mut w, &[7; 300]).unwrap();
        write_packed(&mut w, &[]).unwrap();
        bgzf_close(w).unwrap();
        let mut s = Source::file(f).unwrap();
        assert!(s.next().unwrap() && s.rec() == [7; 300]);
        assert!(s.next().unwrap() && s.rec().is_empty());
        assert!(!s.next().unwrap() && !s.next().unwrap());
        assert_eq!(t.create(true).unwrap().0.path, t.path.join("00001.bcf"));
        // mkdtemp's failure, before anything is read
        let Err(Stop::Error(m)) = TmpDir::new(Some(&d.p("none/x"))) else { panic!() };
        assert!(m.starts_with("mkdtemp(") && m.ends_with(") failed: No such file or directory\n"), "{m}");
    }

    /// parse_mem_string: strtod, and one letter after it.
    #[test]
    fn memory_strings() {
        for (a, v) in [
            ("768M", 768_000_000),
            ("1.5g", 1_500_000_000),
            ("2k", 2000),
            ("2kb", 2),
            (" 1e3", 1000),
            ("0x10", 16),
            ("-5", 0),
            ("nan", 0),
            ("inf", usize::MAX),
        ] {
            assert_eq!(parse_mem(a), Some(v), "{a}");
        }
        assert_eq!((parse_mem("M"), parse_mem("")), (None, None));
    }
}
