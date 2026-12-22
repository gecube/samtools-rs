//! cram_index.c: the .crai, written (`cram_index_build`, `cram_index_container`, `cram_index_slice`,
//! `cram_index_build_multiref`) through bgzf's "wg" mode (plain gzip from zlib's deflate, in BGZF_BLOCK_SIZE
//! pieces with Z_PARTIAL_FLUSH, then Z_FINISH), read back (`cram_index_load` into its nested containment list,
//! `link_index` threading it) and queried: `cram_index_query` for the first slice of a range, and for samtools cat
//! `cram_index_query_last`, `cram_index_extents`, `cram_num_containers_between`, `cram_container_num2offset` and
//! `cram_container_offset2num`.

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
    /// link_index: each entry's e_next, the entry after it in a walk of tops[0], tops[1], ... (NONE: the last).
    next: Vec<usize>,
}

const NONE: usize = usize::MAX;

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
        let mut c = Crai { nodes: Vec::new(), tops: Vec::new(), next: Vec::new() };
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
        c.link();
        Some(c)
    }

    /// The entries (not the dummy roots) in pre-order, the roots taken in the order given.
    fn walk(&self, roots: impl Iterator<Item = usize>, f: &mut dyn FnMut(usize)) {
        let mut stack = Vec::new();
        for t in roots {
            stack.push(t);
            while let Some(n) = stack.pop() {
                if self.nodes[n].e.offset != 0 {
                    f(n);
                }
                stack.extend(self.nodes[n].kids.iter().rev());
            }
        }
    }

    /// link_index: e_next through the nested lists of tops[0] (unmapped), tops[1], ...
    fn link(&mut self) {
        let mut next = vec![NONE; self.nodes.len()];
        let mut last = NONE;
        self.walk(self.tops.iter().copied(), &mut |n| {
            if last != NONE {
                next[last] = n;
            }
            last = n;
        });
        self.next = next;
    }

    /// The entry offsets in the order cram_num_containers_between and the container number functions walk them:
    /// tops[1], tops[2], ..., then tops[0] ("*" last).
    fn container_order(&self) -> Vec<i64> {
        let n = self.tops.len();
        let mut v = Vec::new();
        self.walk((0..n).map(|i| self.tops[if i + 1 == n { 0 } else { i + 1 }]), &mut |k| v.push(self.nodes[k].e.offset));
        v
    }

    /// cram_num_containers_between: (number, first, last) of the distinct containers whose offset is in
    /// cstart..=cend (cend 0: no end), numbered from zero; with none, first and last are -1 and the number 1.
    pub fn num_containers_between(&self, cstart: i64, cend: i64) -> (i64, i64, i64) {
        let (mut nc, mut last_pos, mut first, mut last) = (0i64, -99i64, -1i64, -1i64);
        for off in self.container_order() {
            if off != last_pos {
                if off >= cstart && (cend == 0 || off <= cend) {
                    if first < 0 {
                        first = nc;
                    }
                    last = nc;
                }
                nc += 1;
            }
            last_pos = off;
        }
        (last - first + 1, first, last)
    }

    /// cram_num_containers
    pub fn num_containers(&self) -> i64 {
        self.num_containers_between(0, 0).0
    }

    /// cram_container_num2offset: the offset of container `num` (counted from zero), or -1.
    pub fn num2offset(&self, num: i64) -> i64 {
        let (mut nc, mut last_pos) = (0i64, -9i64);
        for off in self.container_order() {
            if off != last_pos {
                if nc == num {
                    return off;
                }
                nc += 1;
            }
            last_pos = off;
        }
        -1
    }

    /// cram_container_offset2num: the number of the first container at `pos` or after, or -1.
    pub fn offset2num(&self, pos: i64) -> i64 {
        let (mut nc, mut last_pos) = (0i64, -9i64);
        for off in self.container_order() {
            if off != last_pos {
                if off >= pos {
                    return nc;
                }
                nc += 1;
            }
            last_pos = off;
        }
        -1
    }

    /// cram_index_query continuing `from`: the next entry in the linked list, if it is on `refid` and starts at
    /// `pos` or before.
    fn query_from(&self, from: usize, refid: i32, pos: i64) -> Option<usize> {
        let refid = if refid == -2 { -1 } else { refid };
        let n = self.next[from];
        if n != NONE && self.nodes[n].e.refid == refid && (self.nodes[n].e.start as i64) <= pos { Some(n) } else { None }
    }

    /// cram_index_query_last: the last container overlapping `end` (its last entry when one container has several).
    fn query_last(&self, refid: i32, end: i64) -> Option<usize> {
        let mut e = self.query_node(refid, end)?;
        while let Some(n) = self.query_from(e, refid, end) {
            e = n;
        }
        while self.next[e] != NONE && self.nodes[self.next[e]].e.offset == self.nodes[e].e.offset {
            e = self.next[e];
        }
        Some(e)
    }

    /// cram_index_extents: the offsets of the first and the last container of a range, None where htslib fails.
    pub fn extents(&self, refid: i32, start: i64, end: i64) -> Option<(i64, i64)> {
        let first = self.nodes[self.query_node(refid, start)?].e.offset;
        let last = self.nodes[self.query_last(refid, end)?].e.offset;
        Some((first, last))
    }

    /// cram_index_query(fd, refid, pos, NULL): the first slice to read for a range (HTS_IDX_* specials too).
    pub fn query(&self, refid: i32, pos: i64) -> Option<Entry> {
        self.query_node(refid, pos).map(|n| self.nodes[n].e)
    }

    fn query_node(&self, refid: i32, pos: i64) -> Option<usize> {
        let (refid, pos) = match refid {
            -5 | -4 => return None,
            -1 | -2 => (-1, -1i64),
            -3 => {
                let mut best: Option<usize> = None;
                for &t in &self.tops {
                    if let Some(&k) = self.nodes[t].kids.first()
                        && best.is_none_or(|b| self.nodes[k].e.offset < self.nodes[b].e.offset)
                    {
                        best = Some(k);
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
        Some(from.kids[i as usize])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The .crai htslib 1.25 wrote for a CRAM of 40 contigs (40 reads each) in containers of 200 records, multi-reference
    /// ones among them (two lines at one offset), and 30 unmapped reads at the end.
    const CRAI: &str = "0 1 151 606 165 1938\n1 1 162 2729 162 2731\n2 12 166 5642 163 4697\n3 28 168 5642 163 4697\n\
4 45 162 10525 166 2635\n5 57 165 13347 156 5315\n6 72 167 13347 156 5315\n7 88 165 18842 166 2631\n\
8 102 170 21660 154 5272\n9 121 166 21660 154 5272\n10 136 169 27110 163 2554\n11 155 166 29849 157 4865\n\
12 170 161 29849 157 4865\n13 180 161 34895 166 2458\n14 190 164 37541 157 5017\n15 203 162 37541 157 5017\n\
16 214 161 42739 163 2778\n17 224 161 45702 168 5317\n18 234 163 45702 168 5317\n19 246 161 51211 163 2459\n\
20 257 159 53855 173 5177\n21 266 159 53855 173 5177\n22 274 160 59229 168 2881\n23 283 159 62300 178 5269\n\
24 292 161 62300 178 5269\n25 303 157 67771 168 2803\n26 309 160 70764 154 4981\n27 318 160 70764 154 4981\n\
28 328 158 75923 163 2784\n29 336 160 78892 163 5436\n30 345 158 78892 163 5436\n31 352 162 84515 163 2828\n\
32 363 157 87528 163 5483\n33 369 159 87528 163 5483\n34 377 159 93198 163 2812\n35 386 160 96195 163 5360\n\
36 395 161 96195 163 5360\n37 405 157 101742 168 2588\n38 412 159 104520 157 5198\n39 421 159 104520 157 5198\n\
-1 0 0 109899 206 1884\n";

    const POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

    /// Each test its own file: the tests of one process run in parallel and share its pid.
    fn load(name: &str) -> Crai {
        let p = std::env::temp_dir().join(format!("srs-crai-{}-{name}.crai", std::process::id()));
        std::fs::write(&p, CRAI).unwrap();
        let c = Crai::load(p.to_str().unwrap(), 40).unwrap();
        let _ = std::fs::remove_file(&p);
        c
    }

    /// `samtools cat -q [-r REG]` (cram_query_ncont: cram_index_extents, then cram_num_containers_between) as
    /// samtools 1.25 printed it for this index: the number of containers, the first and the last.
    #[test]
    fn query_ncont_as_samtools() {
        let c = load("ncont");
        assert_eq!(c.num_containers_between(0, 0), (28, 0, 27));
        assert_eq!(c.num_containers(), 28);
        // (tid, beg, end) as hts_parse_region gives them; "*" is HTS_IDX_NOCOOR with 0, 0
        for (tid, beg, end, want) in [
            (0, 0, POS_MAX, (1, 0, 0)),       // c1
            (2, 0, POS_MAX, (1, 2, 2)),       // c3
            (19, 1999, 9000, (1, 13, 13)),    // c20:2000-9000
            (39, 0, POS_MAX, (1, 26, 26)),    // c40
            (-2, 0, 0, (1, 27, 27)),          // *
            (0, 0, 1, (1, 0, 0)),             // c1:1-1
            (6, 15999, 16500, (1, 4, 4)),     // c7:16000-16500
            (38, 0, 16569, (1, 26, 26)),      // c39:1-16569
        ] {
            let (s, e) = c.extents(tid, beg, end).unwrap();
            assert_eq!(c.num_containers_between(s, e), want, "tid {tid} {beg}-{end}");
        }
    }

    /// Container numbers and offsets: each container's number back from its offset, "*" (the unmapped container at
    /// the end of the file) last.
    #[test]
    fn container_numbers() {
        let c = load("cnum");
        for k in 0..28 {
            let off = c.num2offset(k);
            assert!(off > 0);
            assert_eq!(c.offset2num(off), k);
        }
        assert_eq!(c.num2offset(27), 109899);
        assert_eq!(c.num2offset(2), 5642);
        assert_eq!(c.num2offset(28), -1);
        assert_eq!(c.offset2num(109900), -1);
        assert_eq!(c.offset2num(5643), 3);
    }
}
