//! rANS encoders, byte for byte as htscodecs 1.25 writes them: rANS_static.c `rans_compress` (CRAM 3.0's 4x8,
//! order 0 and 1) and rANS_static4x16pr.c `rans_compress_to_4x16` (CRAM 3.1's Nx16 with STRIPE, PACK, RLE, CAT,
//! NOSZ, X32 and RANS_ORDER_SIMD_AUTO), with pack.c `hts_pack` and rle.c `hts_rle_encode`.
//!
//! The frequency normalisation, table layout and the C's fallbacks (order 1 -> 0 under 8 bytes, CAT when the
//! output is not smaller, PACK/RLE dropped when they do not pay, the order-1 10/12-bit shift choice, the output
//! buffer bounds that make a STRIPE sub-stream's method fail) follow the C. The rANS state updates use the C's
//! reciprocal arithmetic; since the decoder fixes the renormalisation, the 32-way stream equals what the NEON (or
//! AVX) encoders write.

pub const RANS_ORDER_PACK: u32 = 0x80;
pub const RANS_ORDER_RLE: u32 = 0x40;
pub const RANS_ORDER_CAT: u32 = 0x20;
pub const RANS_ORDER_NOSZ: u32 = 0x10;
pub const RANS_ORDER_STRIPE: u32 = 0x08;
pub const RANS_ORDER_X32: u32 = 0x04;
pub const RANS_ORDER_STRIPE_NO0: u32 = 1 << 16;
pub const RANS_ORDER_SIMD_AUTO: u32 = 1 << 17;

thread_local! {
    /// The order-1 symbol tables and counts, kept between calls as htscodecs keeps them (htscodecs_tls_alloc): a
    /// table is 1 MiB, and the name tokeniser compresses many small streams.
    static SYMS: std::cell::RefCell<Vec<Sym>> = const { std::cell::RefCell::new(Vec::new()) };
    static F1: std::cell::RefCell<Vec<[u32; 256]>> = const { std::cell::RefCell::new(Vec::new()) };
    static G4: std::cell::RefCell<Vec<u32>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// A 256 x 256 symbol table (its rows are set before they are used, so it is not cleared).
fn syms_take() -> Vec<Sym> {
    let mut v = SYMS.with(|c| std::mem::take(&mut *c.borrow_mut()));
    if v.len() != 256 * 256 {
        v = vec![Sym::default(); 256 * 256];
    }
    v
}

fn syms_put(v: Vec<Sym>) {
    SYMS.with(|c| *c.borrow_mut() = v);
}

/// 256 x 256 zeroed counts.
fn f1_take() -> Vec<[u32; 256]> {
    let mut v = F1.with(|c| std::mem::take(&mut *c.borrow_mut()));
    if v.len() != 256 {
        v = vec![[0u32; 256]; 256];
    } else {
        v.iter_mut().for_each(|r| r.fill(0));
    }
    v
}

fn f1_put(v: Vec<[u32; 256]>) {
    F1.with(|c| *c.borrow_mut() = v);
}

/// RansEncSymbol (rANS_byte.h / rANS_word.h): 16 bytes, as the C's, so that the order-1 tables (256 x 256) stay
/// smaller in the cache. The NEON encoder reads it as four words: the last one has the shift in its low byte and
/// cmpl_freq in its upper half.
#[derive(Clone, Copy, Default)]
#[repr(C, align(4))]
pub(super) struct Sym {
    x_max: u32,
    rcp_freq: u32,
    bias: u32,
    /// 32 - rcp_shift, for a shift to the left
    neg_shift: i8,
    rcp_shift: u8,
    cmpl_freq: u16,
}

/// RansEncSymbolInit; `l_shift` is 8 (rANS_byte.h, L = 1<<23) or 16 (rANS_word.h, L = 1<<15, x_max one less).
#[inline]
fn sym_init(start: u32, freq: u32, scale_bits: u32, word: bool) -> Sym {
    let x_max = if word {
        (((1u32 << 15) >> scale_bits) << 16).wrapping_mul(freq).wrapping_sub(1)
    } else {
        (((1u32 << 23) >> scale_bits) << 8).wrapping_mul(freq)
    };
    let cmpl_freq = ((1u32 << scale_bits).wrapping_sub(freq)) & 0xffff;
    let (rcp_freq, rcp_shift, bias) = if freq < 2 {
        (!0u32, 0u32, start + (1 << scale_bits) - 1)
    } else {
        let mut shift = 0u32;
        while freq > (1u32 << shift) {
            shift += 1;
        }
        ((((1u64 << (shift + 31)) + freq as u64 - 1) / freq as u64) as u32, shift - 1, start)
    };
    Sym { x_max, rcp_freq, bias, neg_shift: -(rcp_shift as i8), rcp_shift: rcp_shift as u8 + 32, cmpl_freq: cmpl_freq as u16 }
}

#[inline(always)]
fn advance(x: u32, s: &Sym) -> u32 {
    let q = ((x as u64 * s.rcp_freq as u64) >> s.rcp_shift) as u32;
    x.wrapping_add(s.bias).wrapping_add(q.wrapping_mul(s.cmpl_freq as u32))
}

/// Backwards output buffer: `p` is the C's `ptr`. Sized for `n` symbols on `nx` states: a symbol adds at most 12
/// bits to a state (frequencies are at least 1 in 4096) and the states start and end with 4 bytes, so 2n + 8nx + 64
/// bytes always hold the output and `p` never drops below 2 while symbols are written. The bytes below `p` are not
/// initialised: nothing reads them.
struct Back {
    buf: Box<[std::mem::MaybeUninit<u8>]>,
    p: usize,
}

impl Back {
    fn new(n: usize, nx: usize) -> Back {
        let cap = 2 * n + 8 * nx + 64;
        Back { buf: Box::new_uninit_slice(cap), p: cap }
    }
    /// rANS_byte.h RansEncPutSymbol.
    #[inline(always)]
    fn put8(&mut self, r: &mut u32, s: &Sym) {
        let mut x = *r;
        if x >= s.x_max {
            assert!(self.p >= 2);
            // SAFETY: p >= 2 (checked) and p <= buf.len().
            unsafe {
                self.p -= 1;
                self.buf.get_unchecked_mut(self.p).write(x as u8);
                x >>= 8;
                if x >= s.x_max {
                    self.p -= 1;
                    self.buf.get_unchecked_mut(self.p).write(x as u8);
                    x >>= 8;
                }
            }
        }
        *r = advance(x, s);
    }
    /// rANS_word.h RansEncPutSymbol (the C's branch-free form: always store, step back only on renormalisation).
    #[inline(always)]
    fn put16(&mut self, r: &mut u32, s: &Sym) {
        assert!(self.p >= 2);
        // SAFETY: p >= 2 (checked) and p <= buf.len().
        unsafe { self.put16_unchecked(r, s) }
    }
    /// SAFETY: 2 <= p, which Back::new's size gives while symbols are written.
    #[inline(always)]
    unsafe fn put16_unchecked(&mut self, r: &mut u32, s: &Sym) {
        let x = *r;
        let c = x > s.x_max;
        // SAFETY: the caller's.
        unsafe {
            (self.buf.as_mut_ptr().add(self.p - 2) as *mut [u8; 2]).write_unaligned((x as u16).to_le_bytes());
        }
        self.p -= (c as usize) * 2;
        *r = advance(if c { x >> 16 } else { x }, s);
    }
    /// One symbol for each state, the last state first: `sym(z)` is the one of state z. A single check covers them.
    #[inline(always)]
    fn put16_all<const N: usize>(&mut self, r: &mut [u32; N], mut sym: impl FnMut(usize) -> Sym) {
        assert!(self.p >= 2 * N);
        for z in (0..N).rev() {
            let s = sym(z);
            // SAFETY: p >= 2N before the loop, and each symbol takes at most 2 bytes.
            unsafe { self.put16_unchecked(&mut r[z], &s) }
        }
    }
    /// Blocks of a symbol for each of N states, the input's last block first: `sym(c, z)` is state z's in block c.
    #[inline(always)]
    fn put_blocks<'a, const N: usize, B: Copy>(
        &mut self,
        r: &mut [u32; N],
        blocks: impl Iterator<Item = B>,
        sym: impl Fn(B, usize) -> &'a Sym,
    ) {
        for c in blocks {
            self.put16_all(r, |z| *sym(c, z));
        }
    }
    /// put_blocks for 32 states, which NEON takes four at a time.
    #[inline(always)]
    fn put_blocks32<'a, B: Copy>(
        &mut self,
        r: &mut [u32; 32],
        blocks: impl ExactSizeIterator<Item = B>,
        sym: impl Fn(B, usize) -> &'a Sym,
    ) {
        #[cfg(not(target_arch = "aarch64"))]
        self.put_blocks(r, blocks, sym);
        #[cfg(target_arch = "aarch64")]
        {
            #[cfg(test)]
            if tests::SCALAR.get() {
                return self.put_blocks(r, blocks, sym);
            }
            // Back::new has 2 bytes for every symbol still to come, and more than the symbols before these took.
            let n = blocks.len();
            assert!(self.p >= 64 * n);
            let base = self.buf.as_mut_ptr().cast::<u8>();
            // SAFETY: the 64 * n bytes below p are in the buffer, and that is all the encoder writes to.
            unsafe {
                let end = super::rans_enc_neon::put_blocks(r, n, blocks, base.add(self.p), sym);
                self.p = end.offset_from(base) as usize;
            }
        }
    }
    fn flush(&mut self, r: u32) {
        self.p -= 4;
        self.buf[self.p..self.p + 4].write_copy_of_slice(&r.to_le_bytes());
    }
    fn body(&self) -> &[u8] {
        let b = &self.buf[self.p..];
        // SAFETY: everything from p on has been written.
        unsafe { std::slice::from_raw_parts(b.as_ptr() as *const u8, b.len()) }
    }
}

/// varint.h var_put_u32.
#[inline]
pub(crate) fn put_u32(out: &mut Vec<u8>, i: u32) {
    let n = varint_len(i);
    for k in (0..n).rev() {
        let b = ((i >> (7 * k)) & 0x7f) as u8;
        out.push(if k > 0 { b | 0x80 } else { b });
    }
}

#[inline]
fn varint_len(i: u32) -> u32 {
    match i {
        0..0x80 => 1,
        0x80..0x4000 => 2,
        0x4000..0x20_0000 => 3,
        0x20_0000..0x1000_0000 => 4,
        _ => 5,
    }
}

fn hist8(inp: &[u8]) -> [u32; 256] {
    // Eight interleaved tables, so runs of one symbol do not serialise on one counter.
    let mut f = [[0u32; 256]; 8];
    let mut ch = inp.chunks_exact(8);
    for c in &mut ch {
        let v = u64::from_le_bytes(c.try_into().unwrap());
        for k in 0..8 {
            f[k][(v >> (8 * k)) as u8 as usize] += 1;
        }
    }
    for &c in ch.remainder() {
        f[0][c as usize] += 1;
    }
    let mut r = [0u32; 256];
    for j in 0..256 {
        r[j] = (0..8).map(|k| f[k][j]).sum();
    }
    r
}

/// utils.h hist1_4: F[prev][cur] (prev 0 before the first byte); T[i] = row sum, plus one for the last byte.
fn hist1_4(inp: &[u8], f: &mut [[u32; 256]], t: &mut [u32; 256]) {
    let n = inp.len();
    if n == 0 {
        t[0] += 1;
        for i in 0..256 {
            t[i] += f[i].iter().sum::<u32>();
        }
        return;
    }
    f[0][inp[0] as usize] += 1;
    if n >= 1 << 16 {
        // Pairs counted in four interleaved tables, so runs of one symbol do not serialise on one counter.
        let mut g = G4.with(|c| std::mem::take(&mut *c.borrow_mut()));
        if g.len() != 4 << 16 {
            g = vec![0u32; 4 << 16];
        } else {
            g.fill(0);
        }
        let (g0, rest) = g.split_at_mut(1 << 16);
        let (g1, rest) = rest.split_at_mut(1 << 16);
        let (g2, g3) = rest.split_at_mut(1 << 16);
        let g0: &mut [u32; 1 << 16] = g0.try_into().unwrap();
        let g1: &mut [u32; 1 << 16] = g1.try_into().unwrap();
        let g2: &mut [u32; 1 << 16] = g2.try_into().unwrap();
        let g3: &mut [u32; 1 << 16] = g3.try_into().unwrap();
        let mut w = inp.windows(5).step_by(4);
        let mut i = 0;
        for p in &mut w {
            g0[(p[0] as usize) << 8 | p[1] as usize] += 1;
            g1[(p[1] as usize) << 8 | p[2] as usize] += 1;
            g2[(p[2] as usize) << 8 | p[3] as usize] += 1;
            g3[(p[3] as usize) << 8 | p[4] as usize] += 1;
            i += 4;
        }
        while i + 1 < n {
            g0[(inp[i] as usize) << 8 | inp[i + 1] as usize] += 1;
            i += 1;
        }
        for k in 0..1 << 16 {
            f[k >> 8][k & 255] += g0[k] + g1[k] + g2[k] + g3[k];
        }
        G4.with(|c| *c.borrow_mut() = g);
    } else {
        for p in inp.windows(2) {
            f[p[0] as usize][p[1] as usize] += 1;
        }
    }
    t[inp[n - 1] as usize] += 1;
    for i in 0..256 {
        t[i] += f[i].iter().sum::<u32>();
    }
}

// ------------------------------------------------------------------------------------------ 4x8 (CRAM 3.0)

/// The 4x8 table's symbol list with its run-length coding, then each frequency (1 or 2 bytes); used for both
/// orders (the C writes the same thing inline for order 0 and each order-1 row).
fn put_4x8_row(out: &mut Vec<u8>, f: &[i32; 256]) {
    let mut rle = 0usize;
    for j in 0..256 {
        if f[j] != 0 {
            if rle > 0 {
                rle -= 1;
            } else {
                out.push(j as u8);
                if j > 0 && f[j - 1] != 0 {
                    rle = j + 1;
                    while rle < 256 && f[rle] != 0 {
                        rle += 1;
                    }
                    rle -= j + 1;
                    out.push(rle as u8);
                }
            }
            let v = f[j];
            if v < 128 {
                out.push(v as u8);
            } else {
                out.push(128 | (v >> 8) as u8);
                out.push(v as u8);
            }
        }
    }
    out.push(0);
}

fn syms_4x8(f: &[i32; 256], syms: &mut [Sym]) {
    let mut x = 0u32;
    for j in 0..256 {
        if f[j] != 0 {
            syms[j] = sym_init(x, f[j] as u32, 12, false);
            x += f[j] as u32;
        }
    }
}

fn finish_4x8(mut out: Vec<u8>, body: &[u8], order: u8, in_size: u32) -> Vec<u8> {
    let tot = (out.len() + body.len() - 9) as u32;
    out[0] = order;
    out[1..5].copy_from_slice(&tot.to_le_bytes());
    out[5..9].copy_from_slice(&in_size.to_le_bytes());
    out.reserve_exact(body.len());
    out.extend_from_slice(body);
    out
}

fn rans4x8_o0(inp: &[u8]) -> Vec<u8> {
    let n = inp.len();
    let h = hist8(inp);
    let mut f = [0i32; 256];
    for j in 0..256 {
        f[j] = h[j] as i32;
    }
    let mut tr: u64 = if n > 0 { (4096u64 << 31) / n as u64 + (1u64 << 30) / n as u64 } else { 0 };
    loop {
        let (mut fsum, mut m, mut mm) = (0i32, 0i32, 0usize);
        for j in 0..256 {
            if f[j] == 0 {
                continue;
            }
            if m < f[j] {
                m = f[j];
                mm = j;
            }
            f[j] = ((f[j] as u64).wrapping_mul(tr) >> 31) as i32;
            if f[j] == 0 {
                f[j] = 1;
            }
            fsum += f[j];
        }
        fsum += 1;
        if fsum < 4096 {
            f[mm] += 4096 - fsum;
        } else if fsum - 4096 > f[mm] / 2 {
            tr = 2104533975;
            continue;
        } else {
            f[mm] -= fsum - 4096;
        }
        break;
    }
    let mut out = Vec::with_capacity(1024);
    out.resize(9, 0);
    put_4x8_row(&mut out, &f);
    let mut syms = [Sym::default(); 256];
    syms_4x8(&f, &mut syms);

    let mut b = Back::new(n, 4);
    let mut r = [1u32 << 23; 4];
    let tail = n & 3;
    for z in (0..tail).rev() {
        b.put8(&mut r[z], &syms[inp[n - tail + z] as usize]);
    }
    for c in inp[..n & !3].chunks_exact(4).rev() {
        b.put8(&mut r[3], &syms[c[3] as usize]);
        b.put8(&mut r[2], &syms[c[2] as usize]);
        b.put8(&mut r[1], &syms[c[1] as usize]);
        b.put8(&mut r[0], &syms[c[0] as usize]);
    }
    for z in (0..4).rev() {
        b.flush(r[z]);
    }
    finish_4x8(out, b.body(), 0, n as u32)
}

fn rans4x8_o1(inp: &[u8]) -> Vec<u8> {
    let n = inp.len();
    if n < 4 {
        return rans4x8_o0(inp);
    }
    let mut fu = vec![[0u32; 256]; 256];
    let mut t = [0u32; 256];
    hist1_4(inp, &mut fu, &mut t);
    let isz4 = n >> 2;
    fu[0][inp[isz4] as usize] += 1;
    fu[0][inp[2 * isz4] as usize] += 1;
    fu[0][inp[3 * isz4] as usize] += 1;
    t[0] += 3;

    let mut out = Vec::with_capacity(4096);
    out.resize(9, 0);
    let mut syms = vec![Sym::default(); 256 * 256];
    let mut rle_i = 0usize;
    for i in 0..256 {
        if t[i] == 0 {
            continue;
        }
        let mut f = [0i32; 256];
        for j in 0..256 {
            f[j] = fu[i][j] as i32;
        }
        let mut p = 4096.0f64 / t[i] as i32 as f64;
        loop {
            let (mut t2, mut m, mut mm) = (0i32, 0i32, 0usize);
            for j in 0..256 {
                if f[j] == 0 {
                    continue;
                }
                if m < f[j] {
                    m = f[j];
                    mm = j;
                }
                f[j] = (f[j] as f64 * p) as i32;
                if f[j] == 0 {
                    f[j] = 1;
                }
                t2 += f[j];
            }
            t2 += 1;
            if t2 < 4096 {
                f[mm] += 4096 - t2;
            } else if t2 - 4096 >= f[mm] / 2 {
                p = 0.98;
                continue;
            } else {
                f[mm] -= t2 - 4096;
            }
            break;
        }
        if rle_i > 0 {
            rle_i -= 1;
        } else {
            out.push(i as u8);
            if i > 0 && t[i - 1] != 0 {
                rle_i = i + 1;
                while rle_i < 256 && t[rle_i] != 0 {
                    rle_i += 1;
                }
                rle_i -= i + 1;
                out.push(rle_i as u8);
            }
        }
        put_4x8_row(&mut out, &f);
        syms_4x8(&f, &mut syms[i * 256..i * 256 + 256]);
    }
    out.push(0);

    let mut b = Back::new(n, 4);
    let mut r = [1u32 << 23; 4];
    let isz4 = isz4 as isize;
    let mut i0 = isz4 - 2;
    let mut i1 = 2 * isz4 - 2;
    let mut i2 = 3 * isz4 - 2;
    let mut i3;
    let mut l0 = inp[(i0 + 1) as usize] as usize;
    let mut l1 = inp[(i1 + 1) as usize] as usize;
    let mut l2 = inp[(i2 + 1) as usize] as usize;
    let mut l3 = inp[n - 1] as usize;
    i3 = n as isize - 2;
    while i3 > 4 * isz4 - 2 {
        let c3 = inp[i3 as usize] as usize;
        b.put8(&mut r[3], &syms[c3 * 256 + l3]);
        l3 = c3;
        i3 -= 1;
    }
    while i0 >= 0 {
        let c3 = inp[i3 as usize] as usize;
        let c2 = inp[i2 as usize] as usize;
        let c1 = inp[i1 as usize] as usize;
        let c0 = inp[i0 as usize] as usize;
        b.put8(&mut r[3], &syms[c3 * 256 + l3]);
        b.put8(&mut r[2], &syms[c2 * 256 + l2]);
        b.put8(&mut r[1], &syms[c1 * 256 + l1]);
        b.put8(&mut r[0], &syms[c0 * 256 + l0]);
        l3 = c3;
        l2 = c2;
        l1 = c1;
        l0 = c0;
        i0 -= 1;
        i1 -= 1;
        i2 -= 1;
        i3 -= 1;
    }
    b.put8(&mut r[3], &syms[l3]);
    b.put8(&mut r[2], &syms[l2]);
    b.put8(&mut r[1], &syms[l1]);
    b.put8(&mut r[0], &syms[l0]);
    for z in (0..4).rev() {
        b.flush(r[z]);
    }
    finish_4x8(out, b.body(), 1, n as u32)
}

/// rANS_static.c rans_compress: CRAM 3.0's rANS 4x8, order 0 or (order != 0) 1.
pub fn rans4x8_encode(inp: &[u8], order: u32) -> Vec<u8> {
    if order != 0 { rans4x8_o1(inp) } else { rans4x8_o0(inp) }
}

// ------------------------------------------------------------------------------------------ Nx16 (CRAM 3.1)

const TF_SHIFT: u32 = 12;
const TOTFREQ: u32 = 1 << TF_SHIFT;

/// rans_compress_bound_4x16.
fn bound(size: u32, order: u32) -> u32 {
    let mut n = (order >> 8) & 0xff;
    if n == 0 {
        n = 4;
    }
    let order = order & 0xff;
    let mut sz = if order == 0 {
        1.05 * size as f64 + (257 * 3 + 4) as f64
    } else {
        1.05 * size as f64 + (257 * 257 * 3 + 4 + 257 * 3 + 4) as f64
    };
    sz += if order & RANS_ORDER_PACK != 0 { 1.0 } else { 0.0 };
    sz += if order & RANS_ORDER_RLE != 0 { (1 + 257 * 3 + 4) as f64 } else { 0.0 };
    sz += 20.0;
    sz += if order & RANS_ORDER_X32 != 0 { ((32 - 4) * 4) as f64 } else { 0.0 };
    sz += if order & RANS_ORDER_STRIPE != 0 { (7 + 5 * n) as f64 } else { 0.0 };
    let sz = sz as u32;
    sz + (sz & 1) + 2
}

#[inline]
fn round2(mut v: u32) -> u32 {
    v = v.wrapping_sub(1);
    v |= v >> 1;
    v |= v >> 2;
    v |= v >> 4;
    v |= v >> 8;
    v |= v >> 16;
    v.wrapping_add(1)
}

/// rANS_static16_int.h normalise_freq.
fn normalise_freq(f: &mut [u32; 256], size: i32, tot: u32) {
    if size == 0 {
        return;
    }
    let mut size = size;
    let mut lp = 0;
    loop {
        let tr = ((tot as u64) << 31) / size as i64 as u64 + ((1i64 << 30) / size as i64) as u64;
        let (mut m, mut mm) = (0u32, 0usize);
        size = 0;
        for j in 0..256 {
            if f[j] == 0 {
                continue;
            }
            if m < f[j] {
                m = f[j];
                mm = j;
            }
            f[j] = ((f[j] as u64).wrapping_mul(tr) >> 31) as u32;
            if f[j] == 0 {
                f[j] = 1;
            }
            size = size.wrapping_add(f[j] as i32);
        }
        let mut adjust = (tot as i32).wrapping_sub(size);
        if adjust > 0 {
            f[mm] = f[mm].wrapping_add(adjust as u32);
        } else if adjust < 0 {
            let na = (-adjust) as u32;
            if f[mm] > na && (lp == 1 || f[mm] / 2 >= na) {
                f[mm] = f[mm].wrapping_add(adjust as u32);
            } else {
                if lp < 1 {
                    lp += 1;
                    continue;
                }
                adjust += f[mm] as i32 - 1;
                f[mm] = 1;
                let mut j = 0;
                while adjust != 0 && j < 256 {
                    if f[j] >= 2 {
                        let d = f[j] > (-adjust) as u32;
                        let m = if d { adjust } else { 1 - f[j] as i32 };
                        f[j] = (f[j] as i32 + m) as u32;
                        adjust -= m;
                    }
                    j += 1;
                }
            }
        }
        return;
    }
}

fn normalise_freq_shift(f: &mut [u32; 256], size: u32, max_tot: u32) {
    if size == 0 || size == max_tot {
        return;
    }
    let (mut size, mut shift) = (size, 0);
    while size < max_tot {
        size *= 2;
        shift += 1;
    }
    for v in f.iter_mut() {
        *v <<= shift;
    }
}

fn encode_alphabet(out: &mut Vec<u8>, f: &[u32; 256]) {
    let mut rle = 0usize;
    for j in 0..256 {
        if f[j] != 0 {
            if rle > 0 {
                rle -= 1;
            } else {
                out.push(j as u8);
                if j > 0 && f[j - 1] != 0 {
                    rle = j + 1;
                    while rle < 256 && f[rle] != 0 {
                        rle += 1;
                    }
                    rle -= j + 1;
                    out.push(rle as u8);
                }
            }
        }
    }
    out.push(0);
}

fn encode_freq(out: &mut Vec<u8>, f: &[u32; 256]) {
    encode_alphabet(out, f);
    for &v in f.iter() {
        if v != 0 {
            put_u32(out, v);
        }
    }
}

fn encode_freq_d(out: &mut Vec<u8>, f0: &[u32; 256], f: &[u32; 256]) {
    let mut dz = 0usize;
    for j in 0..256 {
        if f0[j] != 0 {
            if f[j] != 0 {
                if dz > 0 {
                    let l = out.len() - (dz - 1);
                    out.truncate(l);
                    *out.last_mut().unwrap() = 0;
                    out.push((dz - 1) as u8);
                }
                dz = 0;
                put_u32(out, f[j]);
            } else {
                dz += 1;
                out.push(0);
            }
        }
    }
    if dz > 0 {
        let l = out.len() - (dz - 1);
        out.truncate(l);
        out.push((dz - 1) as u8);
    }
}

#[inline]
fn fast_log(a: f64) -> f64 {
    (a.to_bits() as i64).wrapping_sub(4606921278410026770) as f64 * 1.539095918623324e-16
}

/// rans_compute_shift (F0 = T): 10 or 12. The C (clang, arm64) fuses `e -= F * (...)` into one fmls.
fn compute_shift(f: &[[u32; 256]], t: &[u32; 256], s: &mut [u32; 256]) -> u32 {
    let (mut e10, mut e12) = (0f64, 0f64);
    let mut max_tot = 0u32;
    for i in 0..256 {
        if t[i] == 0 {
            continue;
        }
        let mut max_val = round2(t[i]);
        let mut ns = 0;
        let (mut sm10, mut sm12) = (0, 0);
        for j in 0..256 {
            let v = f[i][j];
            if v != 0 && max_val / v > 1024 {
                sm10 += 1;
            }
            if v != 0 && max_val / v > 4096 {
                sm12 += 1;
            }
        }
        let l10 = ((1024 + sm10) as f64).ln();
        let l12 = ((4096 + sm12) as f64).ln();
        let t_slow = 4096.0 / t[i] as f64;
        let t_fast = 1024.0 / t[i] as f64;
        for j in 0..256 {
            let v = f[i][j];
            if v != 0 {
                ns += 1;
                let fv = v as f64;
                let a = fast_log((fv * t_fast).max(1.0)) - l10;
                let b = fast_log((fv * t_slow).max(1.0)) - l12;
                e10 = (-a).mul_add(fv, e10);
                e12 = (-b).mul_add(fv, e12);
                e10 += 1.3;
                e12 += 4.7;
            }
        }
        if ns < 64 && max_val > 128 {
            max_val /= 2;
        }
        if max_val > 1024 {
            max_val /= 2;
        }
        if max_val > 4096 {
            max_val = 4096;
        }
        s[i] = max_val;
        if max_tot < max_val {
            max_tot = max_val;
        }
    }
    if e10 / e12 < 1.01 || max_tot <= 1024 { 10 } else { 12 }
}

/// Order-0 table (normalised to a power of two, stored, then scaled to 4096) and its symbols.
fn o0_table(inp: &[u8], out: &mut Vec<u8>, syms: &mut [Sym; 256]) {
    let mut f = hist8(inp);
    let fsum = inp.len() as u32;
    let max_val = round2(fsum).min(TOTFREQ);
    normalise_freq(&mut f, fsum as i32, max_val);
    encode_freq(out, &f);
    normalise_freq(&mut f, max_val as i32, TOTFREQ);
    let mut x = 0;
    for j in 0..256 {
        if f[j] != 0 {
            syms[j] = sym_init(x, f[j], TF_SHIFT, true);
            x += f[j];
        }
    }
}

/// rans_compress_O0_4x16 / _32x16 (NX = 4 or 32): table then body; None where the C's bound check fails.
fn o0_nx(inp: &[u8], nx: usize, cap: u32) -> Option<Vec<u8>> {
    let n = inp.len();
    if bound(n as u32, 0) - 20 > cap {
        return None;
    }
    let mut out = Vec::new();
    if n == 0 {
        return Some(out);
    }
    let mut syms = [Sym::default(); 256];
    o0_table(inp, &mut out, &mut syms);
    let mut b = Back::new(n, nx);
    let mut r = [1u32 << 15; 32];
    let r = &mut r[..nx];
    let tail = n % nx;
    for z in (0..tail).rev() {
        b.put16(&mut r[z], &syms[inp[n - tail + z] as usize]);
    }
    if nx == 4 {
        let blocks = inp.as_chunks::<4>().0.iter().rev();
        b.put_blocks::<4, _>(r.try_into().unwrap(), blocks, |c, z| &syms[c[z] as usize]);
    } else {
        let blocks = inp.as_chunks::<32>().0.iter().rev();
        b.put_blocks32(r.try_into().unwrap(), blocks, |c, z| &syms[c[z] as usize]);
    }
    for z in (0..nx).rev() {
        b.flush(r[z]);
    }
    out.reserve_exact(b.body().len());
    out.extend_from_slice(b.body());
    Some(out)
}

/// encode_freq1: the order-1 tables (possibly rANS-0 compressed) and symbols; returns the shift.
fn encode_freq1(inp: &[u8], nway: usize, syms: &mut [Sym], out: &mut Vec<u8>) -> u32 {
    let n = inp.len();
    let mut f = f1_take();
    let mut t = [0u32; 256];
    hist1_4(inp, &mut f, &mut t);
    let isz = n / nway;
    for z in 1..nway {
        f[0][inp[z * isz] as usize] += 1;
    }
    t[0] += nway as u32 - 1;

    let start = out.len();
    let tmp = t[0];
    t[0] = 1;
    out.push(0);
    encode_alphabet(out, &t);
    t[0] = tmp;

    let mut s = [0u32; 256];
    let shift = compute_shift(&f, &t, &mut s);
    for i in 0..256 {
        if t[i] == 0 {
            continue;
        }
        let mut max_val = s[i];
        if shift == 10 && max_val > 1024 {
            max_val = 1024;
        }
        let fi = &mut f[i];
        normalise_freq(fi, t[i] as i32, max_val);
        t[i] = max_val;
        encode_freq_d(out, &t, fi);
        normalise_freq_shift(fi, t[i], 1 << shift);
        t[i] = 1 << shift;
        let mut x = 0u32;
        let row = &mut syms[i * 256..i * 256 + 256];
        for j in 0..256 {
            row[j] = sym_init(x, fi[j], shift, true);
            x = x.wrapping_add(fi[j]);
        }
    }
    out[start] = (shift << 4) as u8;
    let len = out.len() - start;
    if len > 1000 {
        let u = out[start + 1..].to_vec();
        if let Some(c) = o0_nx(&u, 4, u32::MAX) {
            if c.len() + 6 < len {
                out.truncate(start);
                out.push(((shift << 4) | 1) as u8);
                put_u32(out, u.len() as u32);
                put_u32(out, c.len() as u32);
                out.extend_from_slice(&c);
            }
        }
    }
    f1_put(f);
    shift
}

/// rans_compress_O1_4x16 / _32x16 (NX = 4 or 32).
fn o1_nx<const NX: usize>(inp: &[u8], cap: u32) -> Option<Vec<u8>> {
    let nx = NX;
    let n = inp.len();
    if nx == 32 && n < 32 {
        return None;
    }
    if bound(n as u32, 1) - 20 > cap {
        return None;
    }
    let mut out = Vec::new();
    let mut syms = syms_take();
    encode_freq1(inp, nx, &mut syms, &mut out);

    let tab: &[Sym; 1 << 16] = syms[..].try_into().unwrap();
    // The symbol c[1] after c[0].
    let sym = |c: [u8; 2]| &tab[u16::from_be_bytes(c) as usize];

    let mut b = Back::new(n, nx);
    let mut r = [1u32 << 15; NX];
    // Each state codes a piece of isz bytes, the last one the rest of the input too, from its end.
    let isz = n / NX;
    for c in inp[NX * isz - 1..].windows(2).rev() {
        b.put16(&mut r[NX - 1], sym([c[0], c[1]]));
    }
    let pieces: [&[u8]; NX] = std::array::from_fn(|z| &inp[z * isz..(z + 1) * isz]);
    // SAFETY: each piece is isz bytes long and i < isz - 1.
    let at = |i: usize, z: usize| sym(unsafe { *pieces[z].as_ptr().add(i).cast::<[u8; 2]>() });
    if NX == 32 {
        b.put_blocks32((&mut r[..]).try_into().unwrap(), (0..isz - 1).rev(), at);
    } else {
        b.put_blocks(&mut r, (0..isz - 1).rev(), at);
    }
    b.put16_all(&mut r, |z| *sym([0, pieces[z][0]]));
    for z in (0..nx).rev() {
        b.flush(r[z]);
    }
    out.reserve_exact(b.body().len());
    out.extend_from_slice(b.body());
    syms_put(syms);
    Some(out)
}

fn enc_func(simd: bool, order: u32, inp: &[u8], cap: u32) -> Option<Vec<u8>> {
    let nx = if simd { 32 } else { 4 };
    match (order & 1 != 0, simd) {
        (true, true) => o1_nx::<32>(inp, cap),
        (true, false) => o1_nx::<4>(inp, cap),
        _ => o0_nx(inp, nx, cap),
    }
}

/// pack.c hts_pack: (meta = nsym + symbols, packed) or None for more than 16 symbols.
pub(crate) fn hts_pack(data: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    let mut p = [0u8; 256];
    let mut present = [false; 256];
    for &c in data {
        present[c as usize] = true;
    }
    let mut meta = vec![0u8];
    let mut n = 0usize;
    for i in 0..256 {
        if present[i] {
            p[i] = n as u8;
            n += 1;
            meta.push(i as u8);
        }
    }
    meta[0] = n as u8;
    if n > 16 {
        return None;
    }
    let len = data.len();
    let mut out = Vec::with_capacity(len / 2 + 2);
    let per: usize = if n > 4 {
        2
    } else if n > 2 {
        4
    } else if n > 1 {
        8
    } else {
        0
    };
    if per > 0 {
        let bits = 8 / per;
        for ch in data.chunks(per) {
            let mut v = 0u8;
            for (k, &c) in ch.iter().enumerate() {
                v |= p[c as usize] << (k * bits);
            }
            out.push(v);
        }
    }
    Some((meta, out))
}

/// rle.c hts_rle_encode with rle_find_syms: (literals, run lengths, rle symbols).
fn hts_rle_encode(data: &[u8]) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
    // +1 for each byte that repeats the one before it, -1 for each that does not; without a branch, and in four
    // interleaved tables, so that runs of one symbol do not wait on one counter.
    let mut count = [[0i32; 256]; 4];
    if let Some(&c) = data.first() {
        count[0][c as usize] = -1;
    }
    let step = |prev: u8, c: u8| ((prev == c) as i32) * 2 - 1;
    let mut w = data.windows(5).step_by(4);
    let mut done = 1;
    for p in &mut w {
        for k in 0..4 {
            count[k][p[k + 1] as usize] += step(p[k], p[k + 1]);
        }
        done += 4;
    }
    for i in done..data.len() {
        count[0][data[i] as usize] += step(data[i - 1], data[i]);
    }
    let mut runs = [false; 256];
    for (i, r) in runs.iter_mut().enumerate() {
        *r = count.iter().map(|c| c[i] as i64).sum::<i64>() > 0;
    }
    let syms: Vec<u8> = (0..=255u8).filter(|&i| runs[i as usize]).collect();
    let mut lit = vec![0u8; data.len()];
    let mut n_lit = 0;
    let mut run = Vec::new();
    let mut i = 0;
    let n = data.len();
    while i < n {
        let c = data[i];
        lit[n_lit] = c;
        n_lit += 1;
        i += 1;
        if runs[c as usize] {
            let st = i;
            while i < n && data[i] == c {
                i += 1;
            }
            put_u32(&mut run, (i - st) as u32);
        }
    }
    lit.truncate(n_lit);
    (lit, run, syms)
}

/// rans_compress_to_4x16 with an output buffer of `cap` bytes (None: the C's own malloc of the bound).
fn compress_to_4x16(inp: &[u8], mut order: u32, cap: Option<u32>) -> Option<Vec<u8>> {
    let in_size = inp.len() as u32;
    if in_size > i32::MAX as u32 || cap == Some(0) {
        return None;
    }
    let mut osz = cap.unwrap_or_else(|| bound(in_size, order));
    let out_end = osz;

    if order & RANS_ORDER_SIMD_AUTO != 0 && in_size >= 50000 && order & RANS_ORDER_STRIPE == 0 {
        order |= RANS_ORDER_X32;
    }
    if in_size <= 20 {
        order &= !RANS_ORDER_STRIPE;
    }
    if in_size <= 1000 {
        order &= !RANS_ORDER_X32;
    }

    if order & RANS_ORDER_STRIPE != 0 {
        return stripe(inp, order, osz);
    }

    let mut out = Vec::new();
    if order & RANS_ORDER_CAT != 0 {
        out.push(RANS_ORDER_CAT as u8);
        put_u32(&mut out, in_size);
        if out.len() as u64 + in_size as u64 > osz as u64 {
            return None;
        }
        out.extend_from_slice(inp);
        return Some(out);
    }

    let mut do_pack = order & RANS_ORDER_PACK != 0;
    let do_rle = order & RANS_ORDER_RLE != 0;
    let no_size = (order & RANS_ORDER_NOSZ) as u8;
    let mut do_simd = order & RANS_ORDER_X32 != 0;

    out.push(order as u8);
    if no_size == 0 {
        put_u32(&mut out, in_size);
    }
    order &= 3;

    let mut data: &[u8] = inp;
    let packed;
    if do_pack && !data.is_empty() {
        if out.len() as u64 + 256 > osz as u64 {
            return None;
        }
        match hts_pack(data) {
            None => {
                out[0] &= !(RANS_ORDER_PACK as u8);
                do_pack = false;
            }
            Some((meta, p)) => {
                packed = p;
                data = &packed;
                out.extend_from_slice(&meta);
                put_u32(&mut out, data.len() as u32);
                osz = osz.wrapping_sub(varint_len(data.len() as u32));
                if do_simd && data.len() < 32 {
                    do_simd = false;
                    out[0] &= !(RANS_ORDER_X32 as u8);
                }
            }
        }
    } else if do_pack {
        out[0] &= !(RANS_ORDER_PACK as u8);
    }
    let _ = do_pack;

    let lits;
    if do_rle && !data.is_empty() {
        let (lit, run, syms) = hts_rle_encode(data);
        let mut meta = Vec::with_capacity(1 + syms.len() + run.len());
        meta.push(syms.len() as u8);
        meta.extend_from_slice(&syms);
        meta.extend_from_slice(&run);
        let rmeta_len = meta.len() as u32;
        let rle_len = lit.len() as u32;
        if (rle_len as u64 + rmeta_len as u64) as f64 >= 0.99 * data.len() as f64 {
            out[0] &= !(RANS_ORDER_RLE as u8);
        } else {
            let c_meta_len = out.len() as u32;
            let sz = varint_len(rmeta_len.wrapping_mul(2)) + varint_len(rle_len);
            if c_meta_len + sz + 5 > osz {
                return None;
            }
            let c_cap = osz - (c_meta_len + sz + 5);
            if do_simd && (rmeta_len < 32 || rle_len < 32) {
                do_simd = false;
                out[0] &= !(RANS_ORDER_X32 as u8);
            }
            let cm = enc_func(do_simd, 0, &meta, c_cap)?;
            if (cm.len() as u32) < rmeta_len {
                put_u32(&mut out, rmeta_len.wrapping_mul(2));
                put_u32(&mut out, rle_len);
                put_u32(&mut out, cm.len() as u32);
                out.extend_from_slice(&cm);
            } else {
                put_u32(&mut out, rmeta_len.wrapping_mul(2) + 1);
                put_u32(&mut out, rle_len);
                out.extend_from_slice(&meta);
            }
            lits = lit;
            data = &lits;
        }
    } else if do_rle {
        out[0] &= !(RANS_ORDER_RLE as u8);
    }

    let c_meta_len = out.len() as u32;
    if c_meta_len > osz {
        return None;
    }
    osz -= c_meta_len;
    if order != 0 && data.len() < 8 {
        out[0] &= !1;
        order &= !1;
    }
    let enc = enc_func(do_simd, order, data, osz)?;
    if enc.len() >= data.len() {
        out[0] &= !3;
        out[0] |= RANS_ORDER_CAT as u8 | no_size;
        if c_meta_len as u64 + data.len() as u64 > out_end as u64 {
            return None;
        }
        out.reserve_exact(data.len());
        out.extend_from_slice(data);
    } else {
        out.reserve_exact(enc.len());
        out.extend_from_slice(&enc);
    }
    Some(out)
}

/// The STRIPE branch of rans_compress_to_4x16: N interleaved sub-streams, each the best of O1, RLE, PACK and O0
/// that the order allows (and that fits the space left in the C's output buffer).
fn stripe(inp: &[u8], order: u32, osz: u32) -> Option<Vec<u8>> {
    let in_size = inp.len();
    let mut n = ((order >> 8) & 0xff) as usize;
    if n == 0 {
        n = 4;
    }
    if n > in_size {
        n = in_size;
    }
    let mut out = vec![(order & !RANS_ORDER_NOSZ) as u8];
    put_u32(&mut out, in_size as u32);
    if out.len() as u32 >= osz {
        return None;
    }
    out.push(n as u8);
    let mut part = Vec::with_capacity(in_size / n + 1);
    let mut body: Vec<u8> = Vec::with_capacity(in_size + 64);
    let out2_start = 7 + 5 * n as u64;
    for i in 0..n {
        part.clear();
        part.extend(inp[i..].iter().step_by(n));
        let out2 = out2_start + body.len() as u64;
        let mut best: Option<Vec<u8>> = None;
        for m in [1u32, 64, 128, 0] {
            if order & m != m {
                continue;
            }
            if order & RANS_ORDER_STRIPE_NO0 != 0 && m & 1 == 0 {
                continue;
            }
            if out2 > osz as u64 {
                continue;
            }
            let olen2 = (osz as u64 - out2) as u32;
            let r = compress_to_4x16(&part, m | RANS_ORDER_NOSZ | (order & RANS_ORDER_X32), Some(olen2));
            if let Some(r) = r {
                if !r.is_empty() && best.as_ref().is_none_or(|b| b.len() > r.len()) {
                    best = Some(r);
                }
            }
        }
        let best = best?;
        put_u32(&mut out, best.len() as u32);
        body.extend_from_slice(&best);
    }
    out.extend_from_slice(&body);
    Some(out)
}

/// rANS_static4x16pr.c rans_compress_to_4x16 / rans_compress_4x16: CRAM 3.1's rANS Nx16 with htscodecs' order
/// flags (bits 0..7 of `order` as stored, plus RANS_ORDER_STRIPE_NO0 / RANS_ORDER_SIMD_AUTO and the stripe count in
/// bits 8..15). None where the C returns NULL.
pub fn nx16_encode_opt(inp: &[u8], order: u32) -> Option<Vec<u8>> {
    compress_to_4x16(inp, order, None)
}

/// As nx16_encode_opt; where the C would fail (it does not for in-range input) the data is stored as CAT.
pub fn nx16_encode(inp: &[u8], order: u32) -> Vec<u8> {
    nx16_encode_opt(inp, order).unwrap_or_else(|| {
        let mut out = vec![RANS_ORDER_CAT as u8];
        put_u32(&mut out, inp.len() as u32);
        out.extend_from_slice(inp);
        out
    })
}

/// For tok3_enc: rans_compress_to_4x16 into a buffer of `cap` bytes.
pub(crate) fn nx16_encode_cap(inp: &[u8], order: u32, cap: u32) -> Option<Vec<u8>> {
    compress_to_4x16(inp, order, Some(cap))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cram::rans::{nx16_decode, rans4x8_decode};

    thread_local! {
        /// put_blocks32 takes the scalar steps, to compare NEON with them.
        pub(super) static SCALAR: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    }

    /// Deterministic test data: a quality-like stream with runs and a skewed alphabet.
    fn qual_like(n: usize) -> Vec<u8> {
        let mut x: u32 = 12345;
        let mut v = Vec::with_capacity(n);
        while v.len() < n {
            x = x.wrapping_mul(1103515245).wrapping_add(12345);
            let run = 1 + (x >> 28) as usize;
            let sym = b'!' + [2u8, 30, 35, 37, 38, 39, 40][(x >> 16) as usize % 7];
            v.extend(std::iter::repeat_n(sym, run.min(n - v.len())));
        }
        v
    }

    #[test]
    fn rans4x8_round_trip() {
        for n in [0, 1, 5, 100, 70_000] {
            let d = qual_like(n);
            for o in [0, 1] {
                let e = rans4x8_encode(&d, o);
                assert_eq!(rans4x8_decode(&e).as_deref(), Some(&d[..]), "n={n} o={o}");
            }
        }
    }

    #[test]
    fn nx16_round_trip() {
        let d = qual_like(60_000);
        let few: Vec<u8> = d.iter().map(|&c| b'A' + c % 4).collect();
        let orders = [
            0,
            1,
            RANS_ORDER_X32,
            1 | RANS_ORDER_X32,
            RANS_ORDER_PACK,
            1 | RANS_ORDER_RLE,
            RANS_ORDER_PACK | RANS_ORDER_RLE | 1,
            RANS_ORDER_CAT,
            1 | RANS_ORDER_SIMD_AUTO,
            0xC1 | RANS_ORDER_SIMD_AUTO,
            RANS_ORDER_STRIPE | 1 | (4 << 8),
        ];
        for inp in [&d, &few] {
            for &o in &orders {
                let e = nx16_encode(inp, o);
                assert_eq!(nx16_decode(&e, None).as_deref(), Some(&inp[..]), "o={o:#x}");
            }
            let e = nx16_encode(inp, RANS_ORDER_NOSZ | 1);
            assert_eq!(nx16_decode(&e, Some(inp.len())).as_deref(), Some(&inp[..]));
        }
    }

    #[test]
    fn nx16_order1_short_inputs() {
        // every length around the pieces' borders, for both numbers of states
        for n in (8..140).chain([1000, 1001, 1031]) {
            let d = qual_like(n);
            for o in [1, 1 | RANS_ORDER_X32] {
                let e = nx16_encode(&d, o);
                assert_eq!(nx16_decode(&e, None).as_deref(), Some(&d[..]), "n={n} o={o:#x}");
            }
            if n >= 32 {
                assert!(o1_nx::<32>(&d, u32::MAX).is_some());
            }
        }
    }

    /// Streams of 32 states for every length to 300 and some longer, from alphabets of all kinds: NEON's against those
    /// of the scalar steps, and decoded.
    #[test]
    fn nx16_32_states_neon_as_scalar() {
        let mut x = 88172645463325252u64;
        let mut rng = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let scalar = |f: &dyn Fn() -> Vec<u8>| {
            SCALAR.set(true);
            let v = f();
            SCALAR.set(false);
            v
        };
        for n in (0..=300).chain([1023, 1024, 1025, 4095, 4096, 4097, 49_999, 65_536 + 31, 200_000]) {
            let kinds: [Vec<u8>; 8] = [
                // every symbol; the sum of four, so some common and some rare; one in 200 not the first symbol
                (0..n).map(|_| rng() as u8).collect(),
                (0..n).map(|_| (0..4).map(|k| (rng() >> (k * 8)) as u8 & 63).sum()).collect(),
                (0..n).map(|_| if rng() % 200 == 0 { rng() as u8 } else { 7 }).collect(),
                // one symbol alone (a frequency of 4096), two of them, two with one of the second
                vec![255; n],
                (0..n).map(|_| (rng() & 1) as u8).collect(),
                (0..n).map(|i| (i == n / 2) as u8).collect(),
                // each depending on the one before; runs
                (0..n).scan(0u8, |p, _| { *p = p.wrapping_add((rng() % 3) as u8).wrapping_mul(5); Some(*p) }).collect(),
                qual_like(n),
            ];
            for (k, d) in kinds.iter().enumerate() {
                for o in [0, 1] {
                    if o == 1 && n < 32 {
                        assert!(o1_nx::<32>(d, u32::MAX).is_none());
                        continue;
                    }
                    let enc = || if o == 0 { o0_nx(d, 32, u32::MAX).unwrap() } else { o1_nx::<32>(d, u32::MAX).unwrap() };
                    let e = enc();
                    assert!(e == scalar(&enc), "n={n} kind {k} order {o}");
                    if n > 0 {
                        let mut s = vec![(RANS_ORDER_X32 | o) as u8];
                        put_u32(&mut s, n as u32);
                        s.extend(e);
                        assert!(nx16_decode(&s, None).as_deref() == Some(&d[..]), "n={n} kind {k} order {o}");
                    }
                }
            }
        }
    }

    /// NEON's step alone, for every frequency at both table sizes and the states next to a multiple of it, where a
    /// reciprocal that is off by one first shows, and next to x_max.
    #[test]
    #[cfg(target_arch = "aarch64")]
    fn neon_step_for_every_frequency() {
        for bits in [10, 12] {
            for freq in 1..=1u32 << bits {
                let s = sym_init((1 << bits) - freq, freq, bits, true);
                // RansEncPutSymbol keeps a state in 2^15..2^31; what is not put out is below freq << (31 - bits).
                let top = freq << (31 - bits);
                let edges = [1, 2, 3, top / freq / 2, top / freq - 1, top / freq].map(|q| q * freq);
                let xs = edges.iter().flat_map(|&e| [e.wrapping_sub(1), e, e + 1]).chain([1 << 15, (1 << 31) - 1]);
                let xs: Vec<u32> = xs.map(|x| x.clamp(1 << 15, (1 << 31) - 1)).collect();
                let mut r: [u32; 32] = std::array::from_fn(|z| xs[z % xs.len()]);
                let want = r.map(|x| {
                    let x = if x >= top { x >> 16 } else { x };
                    ((x / freq) << bits) + x % freq + (1 << bits) - freq
                });
                let (mut b, mut c) = (Back::new(32, 32), Back::new(32, 32));
                let mut r2 = r;
                b.put_blocks32(&mut r, std::iter::once(()), |_, _| &s);
                c.put_blocks(&mut r2, std::iter::once(()), |_, _| &s);
                assert_eq!(r, want, "freq {freq} of 2^{bits}");
                assert_eq!((r, b.body()), (r2, c.body()), "freq {freq} of 2^{bits}");
            }
        }
    }

    /// rle.c hts_rle_encode as written there: one counter for each symbol, a symbol at a time.
    fn rle_plain(data: &[u8]) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        let mut saved = [0i64; 256];
        let mut last = -1i32;
        for &c in data {
            saved[c as usize] += if c as i32 == last { 1 } else { -1 };
            last = c as i32;
        }
        let syms = (0..=255u8).filter(|&i| saved[i as usize] > 0).collect();
        let (mut lit, mut run) = (Vec::new(), Vec::new());
        let mut i = 0;
        while i < data.len() {
            let c = data[i];
            lit.push(c);
            i += 1;
            if saved[c as usize] > 0 {
                let n = data[i..].iter().take_while(|&&x| x == c).count();
                put_u32(&mut run, n as u32);
                i += n;
            }
        }
        (lit, run, syms)
    }

    #[test]
    fn rle_matches_the_plain_loop() {
        let d = qual_like(5000);
        for n in (0..40).chain([4999, 5000]) {
            assert_eq!(hts_rle_encode(&d[..n]), rle_plain(&d[..n]), "n={n}");
        }
        // symbol 0 first (it repeats nothing), a tie (+1 -1: not a run symbol), one long run, no runs at all
        for d in [&[0, 0, 0, 1][..], &[7, 7, 9, 9, 9], &[5; 1000], &[1, 2, 3, 1, 2, 3, 1, 2, 3]] {
            assert_eq!(hts_rle_encode(d), rle_plain(d), "{d:?}");
        }
    }

    #[test]
    fn tok3_round_trip() {
        let mut names = Vec::new();
        for i in 0..2000 {
            names.extend_from_slice(format!("HSQ1004:134:C0D8DACXX:1:{}:{}:{}", 1101 + i / 500, 1000 + i * 7 % 900, 2000 + i).as_bytes());
            names.push(0);
        }
        for arith in [false, true] {
            for level in [1, 3] {
                let e = crate::cram::tok3_enc::tok3_encode(&names, level, arith).unwrap();
                assert_eq!(crate::cram::tok3::tok3_decode(&e).as_deref(), Some(&names[..]), "arith={arith} level={level}");
            }
        }
        assert!(crate::cram::tok3_enc::tok3_encode(b"", 1, false).is_none());
    }
}
