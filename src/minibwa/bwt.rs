//! bwt.c: the FM-index (.mbw): the 2-bit BWT with interleaved counts, rank, bidirectional extension, batched SMEM
//! finding with prefetch, the sampled suffix array and its batched lookup, the k-mer interval cache, load and save.

use crate::util::prefetch;
use crate::words::{Map, Words};
use std::io::{self, Read, Write};
use std::sync::Arc;

pub const MAGIC: &[u8; 4] = b"MBW\x02";
/// MB_SA_KNOWN (apple-speed 5f9eaa5): in Sai::x[1] of a size-1 SMEM from the batch search, x[1] ^ SA_KNOWN is the SA
/// value of x[0].
pub const SA_KNOWN: u64 = 1 << 63;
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
    pub data: Words,
    pub pre_len: u32,
    pub pre: Vec<Sai>,
    pub sa_bit: u32,
    pub n_sa: u64,
    pub sa: SaStore,
}

/// The sampled suffix array. The index builders make it as u64s (the .mbw's layout); loaded for mapping it is packed
/// into the fewest bytes per value that hold every value as a sign-extended integer (u64::MAX, the C's ssa[0], is -1):
/// 5 bytes for a human genome's 6.2 billion positions instead of 8, a third less than the C keeps in memory, read
/// back to the same u64s. Mapped (--mmap) it stays the file's u64s.
pub enum SaStore {
    Wide(Words),
    Packed(PackedSa),
}

pub struct PackedSa {
    /// n * w bytes and 8 more, so that every value is read as one unaligned u64
    buf: Vec<u8>,
    w: usize,
    n: usize,
}

trait SaGet {
    fn get(&self, i: usize) -> u64;
    fn addr(&self, i: usize) -> *const u8;
}

impl SaGet for [u64] {
    #[inline(always)]
    fn get(&self, i: usize) -> u64 {
        self[i]
    }
    #[inline(always)]
    fn addr(&self, i: usize) -> *const u8 {
        self.as_ptr().wrapping_add(i) as *const u8
    }
}

impl PackedSa {
    /// The bytes per value for values up to max (and -1): 8w-1 bits hold them as signed integers.
    fn width(max: u64) -> usize {
        let bits = 64 - max.leading_zeros() as usize + 1;
        bits.div_ceil(8).max(1)
    }

    fn with_width(w: usize, n: usize) -> PackedSa {
        PackedSa { buf: vec![0u8; n * w + 8], w, n }
    }

    #[cfg(test)]
    pub fn value(&self, i: usize) -> u64 {
        self.get(i)
    }

    /// Stores v as value i (values in order); false when v does not fit the width.
    #[inline(always)]
    fn put(&mut self, i: usize, v: u64) -> bool {
        let sh = 64 - 8 * self.w as u32;
        if ((v << sh) as i64 >> sh) as u64 != v {
            return false;
        }
        // SAFETY: i < n, and buf holds n * w + 8 bytes; the bytes past value i are overwritten by value i + 1.
        unsafe { std::ptr::write_unaligned(self.buf.as_mut_ptr().add(i * self.w) as *mut u64, v.to_le()) };
        true
    }
}

impl SaGet for PackedSa {
    #[inline(always)]
    fn get(&self, i: usize) -> u64 {
        assert!(i < self.n, "SA index out of range");
        let sh = 64 - 8 * self.w as u32;
        // SAFETY: i < n, and buf holds n * w + 8 bytes.
        let v = u64::from_le(unsafe { std::ptr::read_unaligned(self.buf.as_ptr().add(i * self.w) as *const u64) });
        ((v << sh) as i64 >> sh) as u64
    }
    #[inline(always)]
    fn addr(&self, i: usize) -> *const u8 {
        self.buf.as_ptr().wrapping_add(i * self.w)
    }
}

impl SaStore {
    /// value i (the SMEM search's one-off lookups; sa_batch dispatches once per batch)
    #[inline(always)]
    fn at(&self, i: usize) -> u64 {
        match self {
            SaStore::Wide(v) => v[i],
            SaStore::Packed(p) => p.get(i),
        }
    }

    #[inline(always)]
    fn addr(&self, i: usize) -> *const u8 {
        match self {
            SaStore::Wide(v) => v.as_ptr().wrapping_add(i) as *const u8,
            SaStore::Packed(p) => p.addr(i),
        }
    }

    pub fn is_empty(&self) -> bool {
        match self {
            SaStore::Wide(v) => v.is_empty(),
            SaStore::Packed(p) => p.n == 0,
        }
    }

    fn write<W: Write>(&self, w: &mut W, n: usize) -> io::Result<()> {
        match self {
            SaStore::Wide(v) => crate::l2b::write_u64s(w, &v[..n]),
            SaStore::Packed(p) => {
                let v: Vec<u64> = (0..n).map(|i| p.get(i)).collect();
                crate::l2b::write_u64s(w, &v)
            }
        }
    }

    /// n little-endian u64s from f into the narrowest store for values up to max (zeros past the end of a short file,
    /// as calloc'ed memory would read), a chunk at a time, so the u64s are never all in memory.
    fn read(f: &mut std::fs::File, n: usize, max: u64) -> SaStore {
        let w = PackedSa::width(max);
        if w >= 8 {
            return SaStore::Wide(read_u64s(f, n).into());
        }
        let mut p = PackedSa::with_width(w, n);
        let mut chunk = vec![0u8; 1 << 20];
        let mut i = 0usize;
        while i < n {
            let k = (n - i).min(chunk.len() / 8);
            let got = read_full(f, &mut chunk[..k * 8]);
            chunk[got..k * 8].fill(0);
            for (j, c) in chunk[..k * 8].chunks_exact(8).enumerate() {
                let v = u64::from_le_bytes(c.try_into().unwrap());
                if !p.put(i, v) {
                    // a value past the sequence (a damaged index): keep u64s, as the C would read them
                    let mut wide: Vec<u64> = Vec::with_capacity(n);
                    wide.extend((0..i).map(|j| p.get(j)));
                    drop(p);
                    wide.extend(chunk[j * 8..k * 8].chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())));
                    if got == k * 8 {
                        wide.extend_from_slice(&read_u64s(f, n - wide.len()));
                    } else {
                        wide.resize(n, 0);
                    }
                    return SaStore::Wide(wide.into());
                }
                i += 1;
            }
            if got < k * 8 {
                // the file ended: the rest stays zero
                break;
            }
        }
        SaStore::Packed(p)
    }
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

/// rank_half (apple-speed d3809d0): adds to cnt the counts of A/C/G/T in the first r+1 bases of a 64-base half block
/// (w0, w1): the bits of the bases past r are masked, C/G/T are counted with popcounts (NEON cnt on aarch64) and A is
/// the rest. The same counts as bwt.c's table lookups (rank_aux4), which it replaces.
#[inline(always)]
fn rank_half(w0: u64, w1: u64, r: u32, cnt: &mut [u64; 4]) {
    const M55: u64 = 0x5555555555555555;
    let b0 = 2 * (r as i32 + 1);
    let b1 = b0 - 64;
    let m0 = if b0 >= 64 { !0u64 } else { !0u64 >> (64 - b0) };
    let m1 = if b1 <= 0 { 0 } else { !0u64 >> (64 - b1) };
    let (w0, w1) = (w0 & m0, w1 & m1);
    let (h0, l0, h1, l1) = (w0 >> 1 & M55, w0 & M55, w1 >> 1 & M55, w1 & M55);
    #[cfg(target_arch = "aarch64")]
    let (nc, ng, nt) = {
        use std::arch::aarch64::*;
        // SAFETY: NEON is part of the aarch64 baseline.
        unsafe {
            let h = vcombine_u8(vcreate_u8(h0), vcreate_u8(h1));
            let l = vcombine_u8(vcreate_u8(l0), vcreate_u8(l1));
            (vaddvq_u8(vcntq_u8(vbicq_u8(l, h))) as u64, vaddvq_u8(vcntq_u8(vbicq_u8(h, l))) as u64, vaddvq_u8(vcntq_u8(vandq_u8(h, l))) as u64)
        }
    };
    #[cfg(not(target_arch = "aarch64"))]
    let (nc, ng, nt) = (
        ((l0 & !h0).count_ones() + (l1 & !h1).count_ones()) as u64,
        ((h0 & !l0).count_ones() + (h1 & !l1).count_ones()) as u64,
        ((h0 & l0).count_ones() + (h1 & l1).count_ones()) as u64,
    );
    cnt[0] += r as u64 + 1 - nc - ng - nt;
    cnt[1] += nc;
    cnt[2] += ng;
    cnt[3] += nt;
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
        bwt.data = self.data.into();
        bwt
    }
}

impl Bwt {
    pub fn empty() -> Bwt {
        Bwt {
            primary: 0,
            l2: [0; 5],
            seq_len: 0,
            data: Words::default(),
            pre_len: 0,
            pre: Vec::new(),
            sa_bit: u32::MAX,
            n_sa: 0,
            sa: SaStore::Wide(Words::default()),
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

    /// rank1a_core (apple-speed d3809d0): the counts before k+1 in the $-removed BWT; k inside it.
    #[inline(always)]
    fn rank1a_core(&self, k: u64, cnt: &mut [u64; 4]) {
        let p = self.block_ptr(k);
        let half = (k & 0x7f) >= 64;
        let mask = if half { (1u64 << (64 - CNT_SHIFT)) - 1 } else { 0 };
        // SAFETY: k is inside the BWT: its block (four counts, four symbol words) is inside data.
        unsafe {
            for (j, c) in cnt.iter_mut().enumerate() {
                let v = *p.add(j);
                *c = (v & CNT_MASK) + ((v >> CNT_SHIFT) & mask);
            }
            let w = p.add(4 + half as usize * 2);
            rank_half(*w, *w.add(1), (k & 63) as u32, cnt);
        }
    }

    pub fn rank1a(&self, mut k: u64, cnt: &mut [u64; 4]) {
        if k == 0 {
            *cnt = [0; 4];
            return;
        }
        k -= 1;
        k -= (k >= self.primary) as u64;
        self.rank1a_core(k, cnt);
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
            self.rank1a_core(k1, cntk);
            self.rank1a_core(l1, cntl);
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
        match &self.sa {
            SaStore::Wide(v) => self.sa_batch_in(&v[..], x, z),
            SaStore::Packed(p) => self.sa_batch_in(p, x, z),
        }
    }

    #[inline(always)]
    fn sa_batch_in<S: SaGet + ?Sized>(&self, sa: &S, x: &mut [u64], z: &mut Vec<(u64, u64)>) {
        let n = x.len();
        if n == 0 {
            return;
        }
        let mask = (1u64 << self.sa_bit) - 1;
        z.clear();
        for (i, &v) in x.iter().enumerate() {
            z.push((v, i as u64));
            if v & mask == 0 {
                prefetch(sa.addr((v >> self.sa_bit) as usize));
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
                    x[zi.1 as usize] = step.wrapping_add(sa.get((zi.0 >> self.sa_bit) as usize));
                } else {
                    z[r] = zi;
                    r += 1;
                }
            }
            for zi in z[..r].iter_mut() {
                zi.0 = self.inv_psi(zi.0);
                if zi.0 & mask == 0 {
                    prefetch(sa.addr((zi.0 >> self.sa_bit) as usize));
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
            self.sa.write(&mut w, self.n_sa as usize)?;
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
        let mut bwt = Bwt::from_header(&hdr)?;
        let dl = data_len(bwt.seq_len) as usize;
        bwt.data = read_u64s(&mut f, dl).into();
        let mut nb = [0u8; 8];
        read_full(&mut f, &mut nb);
        bwt.n_sa = u64::from_le_bytes(nb);
        if bwt.sa_bit != u32::MAX && bwt.n_sa > 0 {
            let expected = (bwt.seq_len + (1u64 << bwt.sa_bit)) >> bwt.sa_bit;
            if bwt.n_sa != expected {
                return None;
            }
            bwt.sa = SaStore::read(&mut f, bwt.n_sa as usize, bwt.seq_len);
        }
        Some(bwt)
    }

    /// The header's fields, in a Bwt without its arrays.
    fn from_header(hdr: &[u8; 48]) -> Option<Bwt> {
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
        Some(bwt)
    }

    /// mb_bwt_load_mmap: the BWT and the sampled suffix array stay in the mapped file. None as from load, and when
    /// the file is shorter than its header says.
    pub fn load_mmap(path: &[u8], preload: bool) -> Option<Bwt> {
        let m = Arc::new(Map::open(path, preload)?);
        let hdr: &[u8; 48] = m.bytes().get(..48)?.try_into().unwrap();
        if &hdr[..4] != MAGIC {
            return None;
        }
        let mut bwt = Bwt::from_header(hdr)?;
        let dl = usize::try_from(data_len(bwt.seq_len)).ok()?;
        bwt.data = Words::mapped(&m, 48, dl)?;
        let at = 48 + dl * 8;
        bwt.n_sa = m.u64_at(at)?;
        if bwt.sa_bit != u32::MAX && bwt.n_sa > 0 {
            if bwt.n_sa != (bwt.seq_len + (1u64 << bwt.sa_bit)) >> bwt.sa_bit {
                return None;
            }
            bwt.sa = SaStore::Wide(Words::mapped(&m, at + 8, bwt.n_sa as usize)?);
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

    /// se_forward (apple-speed 09857f7, the idea of lh3/minibwa#79): the start of a forward pass, or its next base.
    /// With the text at hand (text: the BWT's text is the l2b sequence and its reverse complement), a size-1 interval
    /// extends forward by a base iff its one occurrence in the text is followed by that base, so instead of a rank per
    /// base the occurrence is found by an SA walk (stages 7 and 8; p.x[1] holds the row, p.info the steps) and the
    /// text is read (stage 9). The interval is the same: x[0] does not change in a forward extension of size 1. Only
    /// x[1] differs: it ends as the text position, flagged SA_KNOWN so that the anchors do not look it up again.
    #[inline(always)]
    fn se_forward(&self, text: bool, s: &mut SmemEntry) {
        // SAFETY: s.i < s.en is inside the query.
        if text && s.p.size == 1 && s.min_occ == 1 && s.i < s.en && unsafe { *s.q.add(s.i as usize) } < 4 {
            let k = s.p.x[0];
            s.p.x[1] = k;
            s.p.info = 0;
            if k & ((1u64 << self.sa_bit) - 1) == 0 {
                prefetch(self.sa.addr((k >> self.sa_bit) as usize));
                s.stage = 8;
            } else {
                self.block_prefetch(k);
                s.stage = 7;
            }
        } else {
            self.block_prefetch(s.p.x[1]); // prefetch for the forward pass
            self.block_prefetch(s.p.x[1] + s.p.size);
            s.stage = 4;
        }
    }

    /// se_text_base: T[t] of the BWT's text, t < seq_len: the l2b sequence, then its reverse complement.
    #[inline(always)]
    fn se_text_base(&self, pac: &[u64], t: u64) -> u8 {
        let half = self.seq_len >> 1;
        let u = if t < half { t } else { self.seq_len - 1 - t };
        let c = crate::l2b::get0(pac, u);
        if t < half { c } else { 3 - c }
    }

    #[inline(always)]
    fn se_text_prefetch(&self, pac: &[u64], t: u64) {
        let half = self.seq_len >> 1;
        if t < self.seq_len {
            prefetch(pac.as_ptr().wrapping_add(((if t < half { t } else { self.seq_len - 1 - t }) >> 5) as usize));
        }
    }

    /// se_forward_end: the forward pass can't extend s.p at s.i < s.en: the SMEM is saved and the second backward
    /// pass starts.
    #[inline(always)]
    fn se_forward_end(&self, s: &mut SmemEntry, v: &mut [Vec<Sai>]) {
        // SAFETY: indices inside the query, as in the C.
        let q = |i: i32| unsafe { *s.q.add(i as usize) };
        s.p.info = (s.x as u64) << 32 | s.i as u32 as u64;
        v[s.v].push(s.p);
        let pre_len = self.pre_len as i32;
        if q(s.i) > 3 {
            // if N, skip it and move back to stage 1
            s.x = s.i + 1;
            s.stage = 1;
        } else if !self.pre.is_empty() && s.i - s.x - 1 >= pre_len {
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

    /// mb_bwt_smem_batch: the SMEM searches of a[] interleaved through a round-robin queue; each appends its
    /// intervals to v[entry.v]. pac: the l2b sequence when the BWT's text is it and its reverse complement (the
    /// forward passes then read the text past a size-1 interval), else None.
    pub fn smem_batch(&self, pac: Option<&[u64]>, a: &mut [SmemEntry], v: &mut [Vec<Sai>]) {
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
        let text = pac.is_some();
        let sa_mask = (1u64 << self.sa_bit) - 1;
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
                    s.i = s.x + s.min_len;
                    self.se_forward(text, s);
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
                        // stay in the forward pass
                        s.p = ok[c as usize];
                        s.i += 1;
                        self.se_forward(text, s);
                    } else {
                        self.se_forward_end(s, v);
                    }
                }
            } else if s.stage == 6 {
                if s.i < s.x + 1 {
                    s.x = s.i + 1;
                    s.stage = 1;
                } else {
                    self.se_one_step_back(s);
                }
            } else if s.stage == 7 {
                // SA walk of the size-1 interval's row, one step per turn
                let k = self.inv_psi(s.p.x[1]);
                s.p.x[1] = k;
                s.p.info += 1;
                if k & sa_mask == 0 {
                    prefetch(self.sa.addr((k >> self.sa_bit) as usize));
                    s.stage = 8;
                } else {
                    self.block_prefetch(k);
                }
            } else if s.stage == 8 {
                // the occurrence, as mb_bwt_sa gets it
                let pos = s.p.info.wrapping_add(self.sa.at((s.p.x[1] >> self.sa_bit) as usize));
                s.p.x[1] = pos | SA_KNOWN; // kept with the SMEM, so that its SA is not looked up again (5f9eaa5)
                self.se_text_prefetch(pac.unwrap(), pos + (s.i - s.x) as u64);
                s.stage = 9;
            } else if s.stage == 9 {
                // forward pass on the text
                let pac = pac.unwrap();
                let mut t = (s.p.x[1] ^ SA_KNOWN) + (s.i - s.x) as u64;
                while s.i < s.en && t < self.seq_len {
                    if q(s.i) != self.se_text_base(pac, t) {
                        break;
                    }
                    s.i += 1;
                    t += 1;
                }
                if s.i == s.en {
                    s.p.info = (s.x as u64) << 32 | s.i as u32 as u64;
                    v[s.v].push(s.p);
                    push_back = false; // finished
                } else {
                    self.se_forward_end(s, v);
                }
            }
            if push_back {
                tq[(count + front) & (cap - 1)] = idx as i32;
                count += 1;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// rank1a/rank2a (popcounts over half blocks) against counting the symbols one by one, on random BWTs of lengths
    /// around block and half-block boundaries, the primary anywhere, every k and many (k, l) pairs in one block.
    #[test]
    fn rank_matches_naive() {
        let mut rng = 11u64;
        for len in [1u64, 63, 64, 65, 127, 128, 129, 255, 256, 1000, 4097] {
            let sym: Vec<u8> = (0..len).map(|_| (crate::util::splitmix64(&mut rng) & 3) as u8).collect();
            let mut e = Encoder::new(len);
            for &c in &sym {
                e.push(c);
            }
            let primary = crate::util::splitmix64(&mut rng) % (len + 1);
            let bwt = e.finish(primary);
            // naive: k counts the rows before k of the BWT with $ at primary
            let naive = |k: u64| {
                let mut cnt = [0u64; 4];
                if k > 0 {
                    let mut k = k - 1;
                    k -= (k >= primary) as u64;
                    for &c in &sym[..=k as usize] {
                        cnt[c as usize] += 1;
                    }
                }
                cnt
            };
            for k in 0..=len {
                let mut c = [0u64; 4];
                bwt.rank1a(k, &mut c);
                assert_eq!(c, naive(k), "rank1a len {len} primary {primary} k {k}");
            }
            for _ in 0..2000 {
                let k = crate::util::splitmix64(&mut rng) % (len + 1);
                let l = (k + crate::util::splitmix64(&mut rng) % 130).min(len);
                if l == k + 1 && k == primary {
                    continue; // bwt.c's l - k == 1 shortcut counts the $ row as a base; untouched by the popcounts
                }
                let (mut ck, mut cl) = ([0u64; 4], [0u64; 4]);
                bwt.rank2a(k, l, &mut ck, &mut cl);
                assert_eq!((ck, cl), (naive(k), naive(l)), "rank2a len {len} primary {primary} k {k} l {l}");
            }
        }
    }

    #[test]
    fn packed_sa_width() {
        assert_eq!(PackedSa::width(0), 1);
        assert_eq!(PackedSa::width(127), 1);
        assert_eq!(PackedSa::width(128), 2);
        assert_eq!(PackedSa::width(462_000_000), 4);
        assert_eq!(PackedSa::width(6_200_000_000), 5);
        assert_eq!(PackedSa::width((1 << 39) - 1), 5);
        assert_eq!(PackedSa::width(1 << 39), 6);
        assert_eq!(PackedSa::width(u64::MAX >> 1), 8);
    }

    fn sa_file(name: &str, v: &[u64], cut: usize) -> std::fs::File {
        let path = std::env::temp_dir().join(format!("minibwa-sa-test-{}-{name}", std::process::id()));
        let mut b: Vec<u8> = v.iter().flat_map(|x| x.to_le_bytes()).collect();
        b.truncate(b.len() - cut);
        std::fs::write(&path, &b).unwrap();
        let f = std::fs::File::open(&path).unwrap();
        let _ = std::fs::remove_file(&path);
        f
    }

    fn values(s: &SaStore, n: usize) -> Vec<u64> {
        match s {
            SaStore::Wide(v) => v.to_vec(),
            SaStore::Packed(p) => (0..n).map(|i| p.get(i)).collect(),
        }
    }

    #[test]
    fn packed_sa_reads_back_the_u64s() {
        for max in [100u64, 70_000, 462_000_000, 6_200_000_000, (1 << 47) + 5] {
            let mut v: Vec<u64> = (0..300_000u64).map(|i| i.wrapping_mul(0x9e37_79b9_7f4a_7c15) % (max + 1)).collect();
            v[0] = u64::MAX;
            v[7] = max;
            v[8] = 0;
            let n = v.len();
            let s = SaStore::read(&mut sa_file("a", &v, 0), n, max);
            assert!(matches!(s, SaStore::Packed(_)));
            assert_eq!(values(&s, n), v);
            // a short file: the missing values (and the cut one's missing bytes) read as zeros
            let s = SaStore::read(&mut sa_file("b", &v, 12), n, max);
            let mut w = v.clone();
            w[n - 1] = 0;
            w[n - 2] &= 0xffff_ffff;
            assert_eq!(values(&s, n), w);
            // a value past the width (a damaged index) keeps every value as it is
            let mut d = v.clone();
            d[200_000] = 1 << 62;
            let s = SaStore::read(&mut sa_file("c", &d, 0), n, max);
            assert!(matches!(s, SaStore::Wide(_)));
            assert_eq!(values(&s, n), d);
        }
    }
}
