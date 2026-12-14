//! bwt.c: the FM-index (.mbw): the 2-bit BWT with interleaved counts, rank, bidirectional extension, batched SMEM
//! finding with prefetch, the sampled suffix array and its batched lookup, the k-mer interval cache, load and save.

use crate::util::prefetch;
use std::io::{self, Read, Write};

pub const MAGIC: &[u8; 4] = b"MBW\x02";
const CNT_SHIFT: u32 = 56;
const CNT_MASK: u64 = (1u64 << CNT_SHIFT) - 1;

/// mb_sai_t: a bidirectional interval; info holds the query range (start<<32 | end) once saved.
#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
#[repr(C)]
pub struct Sai {
    pub x: [u64; 2],
    pub size: u64,
    pub info: u64,
}

pub struct Bwt {
    pub primary: u64,
    pub l2: [u64; 5],
    pub seq_len: u64,
    pub data: Vec<u64>,
    pub cnt_table: [u32; 256],
    pub pre_len: u32,
    pub pre: Vec<Sai>,
    pub sa_bit: u32,
    pub n_sa: u64,
    pub sa: Vec<u64>,
}

fn gen_cnt_table() -> [u32; 256] {
    let mut cnt = [0u32; 256];
    for (i, c) in cnt.iter_mut().enumerate() {
        let mut x = 0u32;
        for j in 0..4usize {
            let n = ((i & 3) == j) as u32 + ((i >> 2 & 3) == j) as u32 + ((i >> 4 & 3) == j) as u32 + ((i >> 6) == j) as u32;
            x |= n << (j << 3);
        }
        *c = x;
    }
    cnt
}

pub fn data_len(len: u64) -> u64 {
    let bwt_len = len.div_ceil(128) * 4;
    let occ_len = (len.div_ceil(128) + 1) * 4;
    bwt_len + occ_len
}

#[inline(always)]
fn rank_aux1(y: u64, c: u8) -> u64 {
    let a = if c & 2 != 0 { y } else { !y };
    let b = if c & 1 != 0 { y } else { !y };
    ((a >> 1) & b & 0x5555555555555555).count_ones() as u64
}

/// Builds data[] from BWT symbols fed in order (mb_bwt_init_from_raw).
pub struct Encoder {
    data: Vec<u64>,
    c: [u64; 4],
    x: [u64; 4],
    k: usize,
    last_c: Option<usize>,
    i: u64,
}

impl Encoder {
    pub fn new(len: u64) -> Self {
        Encoder { data: vec![0u64; data_len(len) as usize], c: [0; 4], x: [0; 4], k: 0, last_c: None, i: 0 }
    }

    /// Over a buffer of at least data_len(len) words (all of which get written); the buffer keeps its length.
    pub fn with_buf(buf: Vec<u64>, len: u64) -> Self {
        assert!(buf.len() as u64 >= data_len(len));
        Encoder { data: buf, c: [0; 4], x: [0; 4], k: 0, last_c: None, i: 0 }
    }

    #[inline(always)]
    pub fn push(&mut self, a: u8) {
        let i = self.i;
        if i & 0x7f == 0 {
            if i > 0 {
                self.data[self.k..self.k + 4].copy_from_slice(&self.x);
                self.k += 4;
            }
            self.last_c = Some(self.k);
            self.data[self.k..self.k + 4].copy_from_slice(&self.c);
            self.k += 4;
            self.x = [0; 4];
        } else if i & 0x3f == 0 {
            if let Some(lc) = self.last_c {
                for j in 0..4 {
                    self.data[lc + j] |= (self.c[j] - self.data[lc + j]) << CNT_SHIFT;
                }
            }
        }
        self.c[(a & 3) as usize] += 1;
        self.x[((i & 0x7f) >> 5) as usize] |= ((a & 3) as u64) << ((i & 0x1f) << 1);
        self.i += 1;
    }

    pub fn finish(mut self, primary: u64) -> Bwt {
        let len = self.i;
        let mut bwt = Bwt::empty();
        bwt.primary = primary;
        bwt.seq_len = len;
        if len > 0 {
            self.data[self.k..self.k + 4].copy_from_slice(&self.x);
            self.k += 4;
            self.data[self.k..self.k + 4].copy_from_slice(&self.c);
            self.k += 4;
            assert_eq!(self.k as u64, data_len(len));
            for i in 0..4 {
                bwt.l2[i + 1] = bwt.l2[i] + self.c[i];
            }
        }
        bwt.data = self.data;
        bwt
    }
}

impl Bwt {
    pub fn empty() -> Bwt {
        Bwt {
            primary: 0,
            l2: [0; 5],
            seq_len: 0,
            data: Vec::new(),
            cnt_table: gen_cnt_table(),
            pre_len: 0,
            pre: Vec::new(),
            sa_bit: u32::MAX,
            n_sa: 0,
            sa: Vec::new(),
        }
    }

    #[inline(always)]
    fn block_ptr(&self, k: u64) -> *const u64 {
        self.data.as_ptr().wrapping_add((k >> 7 << 3) as usize)
    }

    /// mb_bwt_block_prefetch
    #[inline(always)]
    pub fn block_prefetch(&self, k: u64) {
        if k > 0 {
            let k1 = k - 1;
            prefetch(self.block_ptr(k1 - (k1 >= self.primary) as u64));
        }
    }

    /// bwt_B0: symbol k of the $-removed BWT.
    #[inline(always)]
    pub fn b0(&self, k: u64) -> u8 {
        // SAFETY: k < seq_len, inside data.
        (unsafe { *self.data.get_unchecked(((k >> 7 << 3) + 4 + ((k & 127) >> 5)) as usize) } >> ((k & 31) << 1) & 3) as u8
    }

    pub fn rank11(&self, mut k: u64, c: u8) -> u64 {
        if k == 0 {
            return 0;
        }
        if k == self.seq_len + 1 {
            return self.l2[c as usize + 1] - self.l2[c as usize];
        }
        k -= 1;
        k -= (k >= self.primary) as u64;
        let mask = if (k & 0x7f) >= 64 { (1u64 << (64 - CNT_SHIFT)) - 1 } else { 0 };
        // SAFETY: k < seq_len: the block and its symbol words are inside data.
        unsafe {
            let p = self.block_ptr(k);
            let pc = *p.add(c as usize);
            let mut n = (pc & CNT_MASK) + ((pc >> CNT_SHIFT) & mask);
            let mut q = p.add(4);
            let end = q.add(((k & 0x7f) >> 5) as usize);
            if (k & 0x7f) >= 64 {
                q = q.add(2);
            }
            if q < end {
                n += rank_aux1(*q, c);
                q = q.add(1);
            }
            n += rank_aux1(*q << ((!k & 0x1f) << 1), c);
            if c == 0 {
                n -= !k & 0x1f;
            }
            n
        }
    }

    #[inline(always)]
    fn rank_aux4(&self, x: u32) -> u32 {
        // SAFETY: indices are bytes.
        unsafe {
            self.cnt_table
                .get_unchecked((x & 0xff) as usize)
                .wrapping_add(*self.cnt_table.get_unchecked((x >> 8 & 0xff) as usize))
                .wrapping_add(*self.cnt_table.get_unchecked((x >> 16 & 0xff) as usize))
                .wrapping_add(*self.cnt_table.get_unchecked((x >> 24) as usize))
        }
    }

    /// seek_block: the counts at the start of k's block (plus its first half when k is in the second); returns the
    /// u32 view of its symbols.
    #[inline(always)]
    unsafe fn seek_block(&self, k: u64, cnt: &mut [u64; 4]) -> *const u32 {
        let p = self.block_ptr(k);
        let mask = if (k & 0x7f) >= 64 { (1u64 << (64 - CNT_SHIFT)) - 1 } else { 0 };
        // SAFETY: the caller keeps k inside the BWT.
        unsafe {
            for (j, c) in cnt.iter_mut().enumerate() {
                let v = *p.add(j);
                *c = (v & CNT_MASK) + ((v >> CNT_SHIFT) & mask);
            }
            p.add(4) as *const u32
        }
    }

    pub fn rank1a(&self, mut k: u64, cnt: &mut [u64; 4]) {
        if k == 0 {
            *cnt = [0; 4];
            return;
        }
        k -= 1;
        k -= (k >= self.primary) as u64;
        // SAFETY: k inside the BWT.
        unsafe {
            let mut q = self.seek_block(k, cnt);
            let end = q.add(((k & 0x7f) >> 4) as usize);
            if (k & 0x7f) >= 64 {
                q = q.add(4);
            }
            let mut x = 0u32;
            while q < end {
                x = x.wrapping_add(self.rank_aux4(*q));
                q = q.add(1);
            }
            let tmp = *q << ((!k & 0xf) << 1);
            x = x.wrapping_add(self.rank_aux4(tmp).wrapping_sub((!k & 0xf) as u32));
            cnt[0] += (x & 0xff) as u64;
            cnt[1] += (x >> 8 & 0xff) as u64;
            cnt[2] += (x >> 16 & 0xff) as u64;
            cnt[3] += (x >> 24) as u64;
        }
    }

    pub fn rank2a(&self, k: u64, l: u64, cntk: &mut [u64; 4], cntl: &mut [u64; 4]) {
        let mut k1 = k.wrapping_sub(1);
        let mut l1 = l.wrapping_sub(1);
        k1 -= (k1 >= self.primary) as u64;
        l1 -= (l1 >= self.primary) as u64;
        self.block_prefetch(k);
        if k1 >> 7 != l1 >> 7 || k == 0 || l == 0 {
            self.block_prefetch(l);
            self.rank1a(k, cntk);
            self.rank1a(l, cntl);
        } else if l - k == 1 {
            let z = k - (k > self.primary) as u64;
            self.rank1a(k, cntk);
            *cntl = *cntk;
            cntl[self.b0(z) as usize] += 1;
        } else {
            let (k, l) = (k1, l1);
            // SAFETY: k and l inside the BWT, in one block.
            unsafe {
                let mut q = self.seek_block(k, cntk);
                let endk = q.add(((k & 0x7f) >> 4) as usize);
                let endl = q.add(((l & 0x7f) >> 4) as usize);
                if (k & 0x7f) >= 64 {
                    q = q.add(4);
                }
                let mut x = 0u32;
                while q < endk {
                    x = x.wrapping_add(self.rank_aux4(*q));
                    q = q.add(1);
                }
                let mut y = x;
                let tmp = *q << ((!k & 0xf) << 1);
                x = x.wrapping_add(self.rank_aux4(tmp).wrapping_sub((!k & 0xf) as u32));
                while q < endl {
                    y = y.wrapping_add(self.rank_aux4(*q));
                    q = q.add(1);
                }
                let tmp = *q << ((!l & 0xf) << 1);
                y = y.wrapping_add(self.rank_aux4(tmp).wrapping_sub((!l & 0xf) as u32));
                *cntl = *cntk;
                cntk[0] += (x & 0xff) as u64;
                cntk[1] += (x >> 8 & 0xff) as u64;
                cntk[2] += (x >> 16 & 0xff) as u64;
                cntk[3] += (x >> 24) as u64;
                cntl[0] += (y & 0xff) as u64;
                cntl[1] += (y >> 8 & 0xff) as u64;
                cntl[2] += (y >> 16 & 0xff) as u64;
                cntl[3] += (y >> 24) as u64;
            }
        }
    }

    /// mb_bwt_set_intv
    #[inline(always)]
    pub fn set_intv(&self, c: u8, ik: &mut Sai) {
        let c = c as usize;
        ik.x[0] = self.l2[c] + 1;
        ik.x[1] = self.l2[3 - c] + 1;
        ik.size = self.l2[c + 1] - self.l2[c];
        ik.info = 0;
    }

    /// mb_bwt_extend: the four one-symbol extensions of ik, backward (is_back) or forward.
    #[inline(always)]
    pub fn extend(&self, ik: &Sai, ok: &mut [Sai; 4], is_back: bool) {
        let (b, nb) = if is_back { (1usize, 0usize) } else { (0usize, 1usize) };
        let mut tk = [0u64; 4];
        let mut tl = [0u64; 4];
        self.rank2a(ik.x[nb], ik.x[nb] + ik.size, &mut tk, &mut tl);
        for i in 0..4 {
            ok[i].x[nb] = self.l2[i] + 1 + tk[i];
            tl[i] -= tk[i];
            ok[i].size = tl[i];
            ok[i].info = 0;
        }
        ok[3].x[b] = ik.x[b] + (ik.x[nb] <= self.primary && ik.x[nb] + ik.size > self.primary) as u64;
        ok[2].x[b] = ok[3].x[b] + tl[3];
        ok[1].x[b] = ok[2].x[b] + tl[2];
        ok[0].x[b] = ok[1].x[b] + tl[1];
    }

    /// bwt_invPsi
    #[inline(always)]
    pub fn inv_psi(&self, k: u64) -> u64 {
        let x = k - (k > self.primary) as u64;
        let c = self.b0(x);
        let x = self.l2[c as usize] + 1 + self.rank11(k, c);
        if k == self.primary { 0 } else { x }
    }

    /// mb_bwt_sa_batch: SA values of x[] in place, the LF walks interleaved with prefetch.
    pub fn sa_batch(&self, x: &mut [u64], z: &mut Vec<(u64, u64)>) {
        let n = x.len();
        if n == 0 {
            return;
        }
        let mask = (1u64 << self.sa_bit) - 1;
        z.clear();
        for (i, &v) in x.iter().enumerate() {
            z.push((v, i as u64));
            if v & mask == 0 {
                prefetch(self.sa.as_ptr().wrapping_add((v >> self.sa_bit) as usize));
            } else {
                self.block_prefetch(v);
            }
        }
        let mut r = n;
        let mut step = 0u64;
        while r > 0 {
            let r0 = r;
            r = 0;
            for i in 0..r0 {
                let zi = z[i];
                if zi.0 & mask == 0 {
                    x[zi.1 as usize] = step.wrapping_add(self.sa[(zi.0 >> self.sa_bit) as usize]);
                } else {
                    z[r] = zi;
                    r += 1;
                }
            }
            for zi in z[..r].iter_mut() {
                zi.0 = self.inv_psi(zi.0);
                if zi.0 & mask == 0 {
                    prefetch(self.sa.as_ptr().wrapping_add((zi.0 >> self.sa_bit) as usize));
                } else {
                    self.block_prefetch(zi.0);
                }
            }
            step += 1;
        }
    }

    /// mb_bwt_count_kmer: the interval of every k-mer of length depth.
    fn count_kmer(&self, depth: i32, s: &mut [Sai]) {
        #[derive(Clone, Copy, Default)]
        struct P {
            p: Sai,
            d: i32,
            c: i32,
        }
        let mut stack = [P::default(); 64];
        let mut top = 0usize;
        let mut str_ = [0u8; 16];
        for a in 0..4 {
            let p = &mut stack[top];
            top += 1;
            self.set_intv(a as u8, &mut p.p);
            p.d = 1;
            p.c = a;
        }
        while top > 0 {
            top -= 1;
            let t = stack[top];
            let mut ok = [Sai::default(); 4];
            if t.d > 0 {
                str_[(depth - t.d) as usize] = t.c as u8;
            }
            self.extend(&t.p, &mut ok, true);
            for a in 0..4 {
                str_[(depth - t.d - 1) as usize] = a as u8;
                if t.d != depth - 1 {
                    stack[top] = P { p: ok[a], d: t.d + 1, c: a as i32 };
                    top += 1;
                } else {
                    let mut x = 0u64;
                    for (i, &v) in str_[..depth as usize].iter().enumerate() {
                        x |= (v as u64) << (i * 2);
                    }
                    s[x as usize] = ok[a];
                }
            }
        }
    }

    /// mb_bwt_cache
    pub fn cache(&mut self, len: u32) {
        self.pre_len = len;
        let mut pre = vec![Sai::default(); 1usize << (len * 2)];
        self.count_kmer(len as i32, &mut pre);
        self.pre = pre;
    }

    /// mb_bwt_save
    pub fn save(&self, path: &[u8]) -> io::Result<()> {
        let f = std::fs::File::create(crate::util::os(path))?;
        let mut w = io::BufWriter::with_capacity(1 << 20, f);
        w.write_all(MAGIC)?;
        w.write_all(&self.sa_bit.to_le_bytes())?;
        w.write_all(&self.primary.to_le_bytes())?;
        for v in &self.l2[1..5] {
            w.write_all(&v.to_le_bytes())?;
        }
        crate::l2b::write_u64s(&mut w, &self.data)?;
        w.write_all(&self.n_sa.to_le_bytes())?;
        if self.sa_bit != u32::MAX && self.n_sa > 0 && !self.sa.is_empty() {
            crate::l2b::write_u64s(&mut w, &self.sa[..self.n_sa as usize])?;
        }
        w.flush()
    }

    /// mb_bwt_load; None when missing, not an .mbw, or the SA size does not fit.
    pub fn load(path: &[u8]) -> Option<Bwt> {
        let mut f = std::fs::File::open(crate::util::os(path)).ok()?;
        let mut hdr = [0u8; 48];
        let n = read_full(&mut f, &mut hdr);
        if n < 4 || &hdr[..4] != MAGIC {
            return None;
        }
        let mut bwt = Bwt::empty();
        bwt.sa_bit = u32::from_le_bytes(hdr[4..8].try_into().unwrap());
        bwt.primary = u64::from_le_bytes(hdr[8..16].try_into().unwrap());
        for i in 0..4 {
            bwt.l2[i + 1] = u64::from_le_bytes(hdr[16 + i * 8..24 + i * 8].try_into().unwrap());
        }
        bwt.seq_len = bwt.l2[4];
        // Not in the C: the rank functions index `data` unchecked from these counts, so a damaged header (counts out
        // of order, or the primary past the end) is refused here rather than read past the BWT.
        if bwt.l2.windows(2).any(|w| w[0] > w[1]) || bwt.primary > bwt.seq_len {
            return None;
        }
        let dl = data_len(bwt.seq_len) as usize;
        bwt.data = read_u64s(&mut f, dl);
        let mut nb = [0u8; 8];
        read_full(&mut f, &mut nb);
        bwt.n_sa = u64::from_le_bytes(nb);
        if bwt.sa_bit != u32::MAX && bwt.n_sa > 0 {
            let expected = (bwt.seq_len + (1u64 << bwt.sa_bit)) >> bwt.sa_bit;
            if bwt.n_sa != expected {
                return None;
            }
            bwt.sa = read_u64s(&mut f, bwt.n_sa as usize);
        }
        Some(bwt)
    }
}

fn read_full(f: &mut std::fs::File, buf: &mut [u8]) -> usize {
    let mut off = 0;
    while off < buf.len() {
        match f.read(&mut buf[off..]) {
            Ok(0) | Err(_) => break,
            Ok(n) => off += n,
        }
    }
    off
}

/// n little-endian u64s (zeros past the end of a short file, as calloc'ed memory would read).
fn read_u64s(f: &mut std::fs::File, n: usize) -> Vec<u64> {
    let mut v = vec![0u64; n];
    // SAFETY: a u64 slice viewed as bytes (little-endian host).
    let bytes = unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, n * 8) };
    read_full(f, bytes);
    if cfg!(target_endian = "big") {
        for x in v.iter_mut() {
            *x = u64::from_le(*x);
        }
    }
    v
}

/// One SMEM search in a batch (mb_smem_entry_t).
#[derive(Clone, Copy)]
pub struct SmemEntry {
    pub min_len: i32,
    pub min_occ: i32,
    pub st: i32,
    pub en: i32,
    pub q: *const u8,
    pub v: usize,
    stage: i32,
    x: i32,
    i: i32,
    kmer: u32,
    p: Sai,
}

// SAFETY: q points into a query that outlives every smem_batch call using the entry; entries are kept between calls
// only as reusable storage.
unsafe impl Send for SmemEntry {}

impl Default for SmemEntry {
    fn default() -> Self {
        SmemEntry { min_len: 0, min_occ: 0, st: 0, en: 0, q: std::ptr::null(), v: 0, stage: 0, x: 0, i: 0, kmer: 0, p: Sai::default() }
    }
}

impl SmemEntry {
    pub fn new(min_len: i32, min_occ: i32, st: i32, en: i32, q: *const u8, v: usize) -> Self {
        SmemEntry { min_len, min_occ, st, en, q, v, ..Default::default() }
    }
}

impl Bwt {
    #[inline(always)]
    fn se_one_step_back(&self, s: &mut SmemEntry) {
        let mut ok = [Sai::default(); 4];
        // SAFETY: s.i is inside the query.
        let c = unsafe { *s.q.add(s.i as usize) } as usize;
        debug_assert!(c < 4);
        self.extend(&s.p, &mut ok, true);
        if (ok[c].size as i64) < s.min_occ as i64 {
            s.x = s.i + 1;
            s.stage = 1;
        } else {
            s.p = ok[c];
            s.i -= 1;
            self.block_prefetch(s.p.x[0]);
            self.block_prefetch(s.p.x[0] + s.p.size);
        }
    }

    /// mb_bwt_smem_batch: the SMEM searches of a[] interleaved through a round-robin queue; each appends its
    /// intervals to v[entry.v].
    pub fn smem_batch(&self, a: &mut [SmemEntry], v: &mut [Vec<Sai>]) {
        let n = a.len();
        let cap = crate::util::roundup32(n as u32) as usize;
        let mut tq = vec![0i32; cap];
        let (mut front, mut count) = (0usize, 0usize);
        for (i, s) in a.iter_mut().enumerate() {
            tq[(count + front) & (cap - 1)] = i as i32;
            count += 1;
            s.stage = 1;
            s.x = s.st;
            if v[s.v].capacity() < 64 {
                v[s.v].reserve(64 - v[s.v].len());
            }
        }
        let pre_len = self.pre_len as i32;
        let has_pre = !self.pre.is_empty();
        while count > 0 {
            let idx = tq[front] as usize;
            front = (front + 1) & (cap - 1);
            count -= 1;
            let s = &mut a[idx];
            // SAFETY: q[st..en] is the query; every index below stays inside it, as in the C.
            let q = |i: i32| unsafe { *s.q.add(i as usize) };
            let mut push_back = true;
            if s.stage == 1 {
                if s.en - s.x < s.min_len {
                    continue;
                }
                let mut xn = -1;
                for i in s.x..s.x + s.min_len {
                    if q(i) > 3 {
                        xn = i;
                    }
                }
                if xn >= 0 {
                    s.x = xn + 1;
                } else {
                    s.i = s.x + s.min_len - 1;
                    if has_pre && s.min_len >= pre_len {
                        s.kmer = 0;
                        for _ in 0..pre_len {
                            s.kmer = s.kmer << 2 | q(s.i) as u32;
                            s.i -= 1;
                        }
                        prefetch(self.pre.as_ptr().wrapping_add(s.kmer as usize));
                        s.stage = 2;
                    } else {
                        let c = q(s.i);
                        s.i -= 1;
                        self.set_intv(c, &mut s.p);
                        s.stage = 3;
                    }
                }
            } else if s.stage == 2 || s.stage == 5 {
                s.p = self.pre[s.kmer as usize];
                if (s.p.size as i64) < s.min_occ as i64 {
                    s.i += pre_len;
                    let c = q(s.i);
                    s.i -= 1;
                    self.set_intv(c, &mut s.p);
                }
                self.block_prefetch(s.p.x[0]);
                self.block_prefetch(s.p.x[0] + s.p.size);
                s.stage += 1;
            } else if s.stage == 3 {
                if s.i < s.x {
                    self.block_prefetch(s.p.x[1]);
                    self.block_prefetch(s.p.x[1] + s.p.size);
                    s.i = s.x + s.min_len;
                    s.stage = 4;
                } else {
                    self.se_one_step_back(s);
                }
            } else if s.stage == 4 {
                if s.i == s.en {
                    s.p.info = (s.x as u64) << 32 | s.i as u32 as u64;
                    v[s.v].push(s.p);
                    push_back = false;
                } else {
                    let c = 3 - q(s.i) as i32;
                    let mut ok = [Sai::default(); 4];
                    if c >= 0 {
                        self.extend(&s.p, &mut ok, false);
                    }
                    if c >= 0 && (ok[c as usize].size as i64) >= s.min_occ as i64 {
                        s.p = ok[c as usize];
                        s.i += 1;
                        self.block_prefetch(s.p.x[1]);
                        self.block_prefetch(s.p.x[1] + s.p.size);
                    } else {
                        s.p.info = (s.x as u64) << 32 | s.i as u32 as u64;
                        v[s.v].push(s.p);
                        if c < 0 {
                            s.x = s.i + 1;
                            s.stage = 1;
                        } else if has_pre && s.i - s.x - 1 >= pre_len {
                            s.kmer = 0;
                            for _ in 0..pre_len {
                                s.kmer = s.kmer << 2 | q(s.i) as u32;
                                s.i -= 1;
                            }
                            prefetch(self.pre.as_ptr().wrapping_add(s.kmer as usize));
                            s.stage = 5;
                        } else {
                            let c = q(s.i);
                            s.i -= 1;
                            self.set_intv(c, &mut s.p);
                            s.stage = 6;
                        }
                    }
                }
            } else if s.stage == 6 {
                if s.i < s.x + 1 {
                    s.x = s.i + 1;
                    s.stage = 1;
                } else {
                    self.se_one_step_back(s);
                }
            }
            if push_back {
                tq[(count + front) & (cap - 1)] = idx as i32;
                count += 1;
            }
        }
    }
}
