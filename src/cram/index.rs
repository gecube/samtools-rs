//! cram_index.c: the .crai, written (`cram_index_build`, `cram_index_container`, `cram_index_slice`,
//! `cram_index_build_multiref`) through bgzf's "wg" mode (plain gzip from zlib's deflate, in BGZF_BLOCK_SIZE
//! pieces with Z_PARTIAL_FLUSH, then Z_FINISH), read back (`cram_index_load` into its nested containment list) and
//! queried (`cram_index_query` for the first slice of a range).

use std::ffi::{c_char, c_int, c_ulong, c_void};

#[repr(C)]
struct ZStream {
    next_in: *const u8,
    avail_in: u32,
    total_in: c_ulong,
    next_out: *mut u8,
    avail_out: u32,
    total_out: c_ulong,
    msg: *const c_char,
    state: *mut c_void,
    zalloc: *const c_void,
    zfree: *const c_void,
    opaque: *mut c_void,
    data_type: c_int,
    adler: c_ulong,
    reserved: c_ulong,
}

#[link(name = "z")]
unsafe extern "C" {
    fn deflateInit2_(strm: *mut ZStream, level: c_int, method: c_int, window_bits: c_int, mem_level: c_int, strategy: c_int, version: *const c_char, stream_size: c_int) -> c_int;
    fn deflate(strm: *mut ZStream, flush: c_int) -> c_int;
    fn deflateEnd(strm: *mut ZStream) -> c_int;
}

const BGZF_BLOCK_SIZE: usize = 0xff00;
const BGZF_MAX_BLOCK_SIZE: usize = 0x10000;

/// bgzf_open(fn, "wg"): text written as one gzip member, deflated a BGZF_BLOCK_SIZE block at a time.
pub struct GzWriter {
    z: Box<ZStream>,
    buf: Vec<u8>,
    out: Vec<u8>,
}

// The z_stream is owned by the writer alone (no shared state): it can move to another thread.
unsafe impl Send for GzWriter {}

impl GzWriter {
    pub fn new() -> Option<GzWriter> {
        let mut z = Box::new(ZStream {
            next_in: std::ptr::null(),
            avail_in: 0,
            total_in: 0,
            next_out: std::ptr::null_mut(),
            avail_out: 0,
            total_out: 0,
            msg: std::ptr::null(),
            state: std::ptr::null_mut(),
            zalloc: std::ptr::null(),
            zfree: std::ptr::null(),
            opaque: std::ptr::null_mut(),
            data_type: 0,
            adler: 0,
            reserved: 0,
        });
        // SAFETY: a zeroed z_stream of zlib's size; level -1 (Z_DEFAULT_COMPRESSION), gzip wrapper (15|16), as
        // bgzf_write_init for mode "wg".
        let r = unsafe { deflateInit2_(&mut *z, -1, 8, 15 | 16, 8, 0, c"1.2.12".as_ptr(), std::mem::size_of::<ZStream>() as c_int) };
        if r != 0 {
            return None;
        }
        Some(GzWriter { z, buf: Vec::with_capacity(BGZF_BLOCK_SIZE), out: Vec::new() })
    }

    /// bgzf_gzip_compress of one block (Z_PARTIAL_FLUSH, or Z_FINISH for the empty final one).
    fn deflate_block(&mut self, data: &[u8]) -> Result<(), ()> {
        let flush = if data.is_empty() { 4 } else { 1 };
        let mut dst = vec![0u8; BGZF_MAX_BLOCK_SIZE];
        self.z.next_in = data.as_ptr();
        self.z.avail_in = data.len() as u32;
        self.z.next_out = dst.as_mut_ptr();
        self.z.avail_out = dst.len() as u32;
        // SAFETY: the pointers cover live buffers of the stated sizes for the duration of the call.
        let r = unsafe { deflate(&mut *self.z, flush) };
        if r == -2 || self.z.avail_in != 0 {
            return Err(());
        }
        let n = dst.len() - self.z.avail_out as usize;
        self.out.extend_from_slice(&dst[..n]);
        Ok(())
    }

    /// bgzf_write
    pub fn write(&mut self, mut d: &[u8]) -> Result<(), ()> {
        while !d.is_empty() {
            let k = (BGZF_BLOCK_SIZE - self.buf.len()).min(d.len());
            self.buf.extend_from_slice(&d[..k]);
            d = &d[k..];
            if self.buf.len() == BGZF_BLOCK_SIZE {
                let b = std::mem::take(&mut self.buf);
                self.deflate_block(&b)?;
            }
        }
        Ok(())
    }

    /// bgzf_close: flush the last block, then the empty Z_FINISH one; the whole file's bytes.
    pub fn finish(mut self) -> Result<Vec<u8>, ()> {
        if !self.buf.is_empty() {
            let b = std::mem::take(&mut self.buf);
            self.deflate_block(&b)?;
        }
        self.deflate_block(&[])?;
        Ok(std::mem::take(&mut self.out))
    }
}

impl Drop for GzWriter {
    fn drop(&mut self) {
        // SAFETY: initialised by deflateInit2_.
        unsafe {
            deflateEnd(&mut *self.z);
        }
    }
}

/// cram_index: one line of the .crai, its end made inclusive.
#[derive(Clone, Copy)]
pub struct Entry {
    pub refid: i32,
    pub start: i32,
    pub end: i32,
    pub offset: i64,
    pub slice: i32,
    pub len: i32,
}

struct Node {
    e: Entry,
    kids: Vec<usize>,
}

/// The loaded index: tops[refid + 1] is the dummy root of that reference's nested containment list.
pub struct Crai {
    nodes: Vec<Node>,
    tops: Vec<usize>,
}

fn kget(s: &[u8], p: &mut usize) -> Option<i64> {
    while *p < s.len() && (s[*p] == b' ' || s[*p] == b'\t') {
        *p += 1;
    }
    let mut sign = 1i64;
    if *p < s.len() && s[*p] == b'-' {
        sign = -1;
        *p += 1;
    }
    if *p >= s.len() || !s[*p].is_ascii_digit() {
        return None;
    }
    let mut v: i64 = 0;
    while *p < s.len() && s[*p].is_ascii_digit() {
        v = v.wrapping_mul(10).wrapping_add((s[*p] - b'0') as i64);
        *p += 1;
    }
    Some(sign * v)
}

impl Crai {
    /// cram_index_load
    pub fn load(path: &str, nref: usize) -> Option<Crai> {
        let raw = std::fs::read(path).ok()?;
        let text = if raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b {
            let mut out = Vec::new();
            use std::io::Read;
            crate::textin::Gunzip::new(std::io::Cursor::new(raw)).ok()?.read_to_end(&mut out).ok()?;
            out
        } else {
            raw
        };
        if text.is_empty() {
            return None;
        }
        let mut c = Crai { nodes: Vec::new(), tops: Vec::new() };
        let root = |c: &mut Crai, refid: i32| -> usize {
            c.nodes.push(Node { e: Entry { refid, start: i32::MIN, end: i32::MAX, offset: 0, slice: 0, len: 0 }, kids: Vec::new() });
            c.nodes.len() - 1
        };
        let r0 = root(&mut c, -1);
        c.tops.push(r0);
        let mut idx = r0;
        let mut stack: Vec<usize> = vec![r0];
        let mut pos = 0usize;
        let fail = || {
            hts_err!("[E::cram_index_load] Malformed index file");
            None
        };
        while pos < text.len() {
            let mut e = Entry { refid: 0, start: 0, end: 0, offset: 0, slice: 0, len: 0 };
            let (Some(a), Some(b), Some(d), Some(off), Some(sl), Some(ln)) = (
                kget(&text, &mut pos),
                kget(&text, &mut pos),
                kget(&text, &mut pos),
                kget(&text, &mut pos),
                kget(&text, &mut pos),
                kget(&text, &mut pos),
            ) else {
                return fail();
            };
            e.refid = a as i32;
            e.start = b as i32;
            e.end = (d as i32).wrapping_add(e.start).wrapping_sub(1);
            e.offset = off;
            e.slice = sl as i32;
            e.len = ln as i32;
            if e.refid < -1 || e.refid as i64 >= nref as i64 {
                hts_err!("[E::cram_index_load] Malformed index file, refid {}", e.refid);
                return None;
            }
            if e.refid != c.nodes[idx].e.refid {
                let want = (e.refid + 2) as usize;
                while c.tops.len() < want {
                    let rid = c.tops.len() as i32 - 1;
                    let r = root(&mut c, rid);
                    c.tops.push(r);
                }
                idx = c.tops[(e.refid + 1) as usize];
                if !c.nodes[idx].kids.is_empty() {
                    hts_err!("[E::cram_index_load] Index is not sorted");
                    return None;
                }
                c.nodes[idx].e.refid = e.refid;
                stack.clear();
                stack.push(idx);
            }
            loop {
                let n = &c.nodes[idx].e;
                let contains = e.start >= n.start && e.end <= n.end;
                if contains && !(n.start == 0 && n.refid == -1) {
                    break;
                }
                stack.pop();
                match stack.last() {
                    Some(&i) => idx = i,
                    None => return fail(),
                }
            }
            c.nodes.push(Node { e, kids: Vec::new() });
            let ni = c.nodes.len() - 1;
            c.nodes[idx].kids.push(ni);
            idx = ni;
            stack.push(idx);
            while pos < text.len() && text[pos] != b'\n' {
                pos += 1;
            }
            pos += 1;
        }
        Some(c)
    }

    /// cram_index_query(fd, refid, pos, NULL): the first slice to read for a range (HTS_IDX_* specials too).
    pub fn query(&self, refid: i32, pos: i64) -> Option<Entry> {
        let (refid, pos) = match refid {
            -5 | -4 => return None,
            -1 | -2 => (-1, -1i64),
            -3 => {
                let mut best: Option<Entry> = None;
                for &t in &self.tops {
                    if let Some(&k) = self.nodes[t].kids.first() {
                        let e = self.nodes[k].e;
                        if best.is_none_or(|b| e.offset < b.offset) {
                            best = Some(e);
                        }
                    }
                }
                return best;
            }
            r => {
                if r < -5 || (r + 1) as usize >= self.tops.len() {
                    return None;
                }
                (r, pos)
            }
        };
        let from = &self.nodes[self.tops[(refid + 1) as usize]];
        if from.kids.is_empty() {
            return None;
        }
        let e = |k: usize| &self.nodes[from.kids[k]].e;
        let (mut i, mut j) = (0i64, from.kids.len() as i64 - 1);
        let mut k = j / 2;
        while k != i {
            let ek = e(k as usize);
            if ek.refid > refid || (ek.refid == refid && ek.start as i64 >= pos) {
                j = k;
            } else {
                i = k;
            }
            k = (j - i) / 2 + i;
        }
        if j >= 0 && (e(j as usize).start as i64) < pos && e(j as usize).refid == refid {
            i = j;
        }
        while i > 0 && e(i as usize - 1).end as i64 >= pos {
            i -= 1;
        }
        while ((i + 1) as usize) < from.kids.len() && (e(i as usize).refid < refid || (e(i as usize).end as i64) < pos) {
            i += 1;
        }
        Some(*e(i as usize))
    }
}
