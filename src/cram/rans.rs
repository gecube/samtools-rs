//! htscodecs' static rANS decoders: rANS_static.c (CRAM 3.0's 4x8, order 0 and 1) and rANS_static4x16pr.c /
//! rANS_static32x16pr.c (CRAM 3.1's Nx16 with its STRIPE, PACK, RLE, CAT and X32 variants), plus pack.c
//! `hts_unpack_meta`/`hts_unpack`, rle.c `hts_rle_decode` and utils.h `unstripe`.
//!
//! These are decoders of a fixed format, so they follow the C's arithmetic (state updates, the 4095-total quirk of
//! 4x8 tables, which state decodes which byte) rather than its loop unrolling or SIMD; a valid stream decodes to
//! the same bytes. A malformed one is refused (None) where the C refuses it.

/// varint.h var_get_u32 (BIG_END: 7-bit groups, most significant first, 0x80 = more). Returns (value, bytes).
pub fn var_get_u32(b: &[u8]) -> (u32, usize) {
    if b.is_empty() {
        return (0, 0);
    }
    let mut j: u32 = 0;
    let mut i = 0;
    if b.len() >= 6 {
        // At most 6 bytes, as the C's unrolled loop (n = 5 with a post-decrement).
        let mut n = 5i32;
        loop {
            let c = b[i];
            i += 1;
            j = (j << 7) | (c & 0x7f) as u32;
            let more = c & 0x80 != 0 && n > 0;
            n -= 1;
            if !more {
                break;
            }
        }
    } else {
        if b[0] < 128 {
            return (b[0] as u32, 1);
        }
        loop {
            let c = b[i];
            i += 1;
            j = (j << 7) | (c & 0x7f) as u32;
            if c & 0x80 == 0 || i >= b.len() {
                break;
            }
        }
    }
    (j, i)
}

thread_local! {
    /// Tests set it to run the scalar 32-way decoders where the NEON ones would run.
    static SCALAR: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether the 32-way decoders take the NEON code (htscodecs' rans_dec_func on arm64).
#[inline]
fn simd() -> bool {
    cfg!(target_arch = "aarch64") && !SCALAR.with(|c| c.get())
}

/// `f` run with the scalar 32-way decoders, for checking the NEON ones against them.
#[cfg(test)]
pub fn with_scalar<T>(f: impl FnOnce() -> T) -> T {
    SCALAR.with(|c| c.set(true));
    let r = f();
    SCALAR.with(|c| c.set(false));
    r
}

#[cfg(test)]
pub fn nx16_decode_scalar(inp: &[u8], known: Option<usize>) -> Option<Vec<u8>> {
    with_scalar(|| nx16_decode(inp, known))
}

const TF_SHIFT: u32 = 12;
const TOTFREQ: u32 = 1 << TF_SHIFT;
const RANS_BYTE_L: u32 = 1 << 23;
const RANS_WORD_L: u32 = 1 << 15;

#[inline]
fn le32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])
}

/// One symbol slot of a decode table: the symbol, its frequency and the start of its range.
#[derive(Clone, Copy, Default)]
struct Slot {
    sym: u8,
    freq: u16,
    start: u16,
}

// ------------------------------------------------------------------------------------------- rANS 4x8 (CRAM 3.0)

/// A 4x8 frequency table: (symbol, freq) runs with run-length coded symbol order (rans_uncompress_O0/O1).
/// Fills `slots` (4096 entries) and returns the bytes used, or None. `o1` treats a zero frequency as 4096.
fn read_tab_4x8(b: &[u8], end: usize, mut cp: usize, slots: &mut [Slot], o1: bool) -> Option<usize> {
    let mut rle = 0u32;
    let mut x: u32 = 0;
    let mut j = *b.get(cp)? as u32;
    cp += 1;
    loop {
        if cp + 16 > end {
            return None;
        }
        let mut f = b[cp] as u32;
        cp += 1;
        if f >= 128 {
            f = ((f & 127) << 8) | b[cp] as u32;
            cp += 1;
        }
        if o1 && f == 0 {
            f = TOTFREQ;
        }
        if x + f > TOTFREQ {
            return None;
        }
        for y in 0..f {
            slots[(x + y) as usize] = Slot { sym: j as u8, freq: f as u16, start: x as u16 };
        }
        x += f;
        if rle == 0 && j + 1 == b[cp] as u32 {
            j = b[cp] as u32;
            rle = b[cp + 1] as u32;
            cp += 2;
        } else if rle > 0 {
            rle -= 1;
            j += 1;
            if j > 255 {
                return None;
            }
        } else {
            j = b[cp] as u32;
            cp += 1;
        }
        if j == 0 {
            break;
        }
    }
    if x < TOTFREQ - 1 || x > TOTFREQ {
        return None;
    }
    if x != TOTFREQ {
        // A total of 4095: the last slot repeats the last symbol (its range runs one past its frequency).
        slots[x as usize] = slots[x as usize - 1];
    }
    Some(cp)
}

/// rans_uncompress (rANS_static.c): the 9-byte header (order, compressed and uncompressed sizes) and the order-0
/// or order-1 4-way interleaved byte-renormalised decoder.
pub fn rans4x8_decode(inp: &[u8]) -> Option<Vec<u8>> {
    if inp.len() < 9 {
        return None;
    }
    let order = inp[0];
    let in_sz = le32(inp, 1) as usize;
    let out_sz = le32(inp, 5) as usize;
    if in_sz != inp.len() - 9 || out_sz >= i32::MAX as usize {
        return None;
    }
    let end = inp.len();
    if order == 0 {
        if inp.len() < 26 {
            return None;
        }
        let mut slots = vec![Slot::default(); TOTFREQ as usize];
        let mut cp = read_tab_4x8(inp, end, 9, &mut slots, false)?;
        if cp + 16 > end {
            return None;
        }
        let mut r = [0u32; 4];
        for s in r.iter_mut() {
            *s = le32(inp, cp);
            cp += 4;
            if *s < RANS_BYTE_L {
                return None;
            }
        }
        // rans_uncompress_O0's loop: four steps, then the four renormalisations (two bytes at most each, unchecked
        // while 8 bytes remain); the last out_sz % 4 bytes are each state's next symbol, with no step after it.
        let mask = TOTFREQ - 1;
        let mut out = vec![0u8; out_sz];
        let fast_end = end - 8;
        let mut quads = out.chunks_exact_mut(4);
        for q in &mut quads {
            for z in 0..4 {
                let m = r[z] & mask;
                let s = slots[m as usize];
                q[z] = s.sym;
                r[z] = (s.freq as u32).wrapping_mul(r[z] >> TF_SHIFT).wrapping_add(m).wrapping_sub(s.start as u32);
            }
            if cp < fast_end {
                for z in &mut r {
                    renorm8_fast(z, inp, &mut cp);
                }
            } else {
                for z in &mut r {
                    renorm8_safe(z, inp, &mut cp);
                }
            }
        }
        for (z, o) in quads.into_remainder().iter_mut().enumerate() {
            *o = slots[(r[z] & mask) as usize].sym;
        }
        return Some(out);
    }
    if order != 1 || inp.len() < 27 {
        return None;
    }
    O1_4X8.with(|t| o1_4x8(inp, out_sz, &mut t.borrow_mut()))
}

/// rans_uncompress_O1's tables, laid out as the C's: per context row, a symbol per slot (D[].R) and each symbol's
/// start and frequency (syms[][], start | freq << 16). Rows are numbered in their order of appearance (map[]).
/// The C callocs them per call; here they are kept per thread and the rows the last call wrote are cleared.
struct O1x8 {
    r: Box<[[u8; 4096]; 256]>,
    s: Box<[[u32; 256]; 256]>,
    dirty_r: [bool; 256],
    dirty_s: [bool; 256],
}

thread_local! {
    static O1_4X8: std::cell::RefCell<O1x8> = std::cell::RefCell::new(O1x8 {
        r: vec![[0u8; 4096]; 256].into_boxed_slice().try_into().unwrap(),
        s: vec![[0u32; 256]; 256].into_boxed_slice().try_into().unwrap(),
        dirty_r: [false; 256],
        dirty_s: [false; 256],
    });
}

/// RansDecRenorm: at most two bytes, for when they are known to be there.
#[inline(always)]
fn renorm8_fast(x: &mut u32, b: &[u8], p: &mut usize) {
    if *x < RANS_BYTE_L {
        *x = (*x << 8) | b[*p] as u32;
        *p += 1;
        if *x < RANS_BYTE_L {
            *x = (*x << 8) | b[*p] as u32;
            *p += 1;
        }
    }
}

/// RansDecRenormSafe: at most two bytes, none past the end.
#[inline(always)]
fn renorm8_safe(x: &mut u32, b: &[u8], p: &mut usize) {
    if *x >= RANS_BYTE_L || *p >= b.len() {
        return;
    }
    *x = (*x << 8) | b[*p] as u32;
    *p += 1;
    if *x < RANS_BYTE_L && *p < b.len() {
        *x = (*x << 8) | b[*p] as u32;
        *p += 1;
    }
}

/// rans_uncompress_O1 (rANS_static.c) after its order check, step for step: the tables of each context in a row of
/// their own (a context without a table, or a slot past a 4095 total, reads the zeroed row, symbol 0 with start
/// and frequency 0), the 4095-total fill written to the row of the unmapped context number, as the C does, the
/// first step's start and frequency read from row 0 and the remainder from the last state's context.
fn o1_4x8(inp: &[u8], out_sz: usize, t: &mut O1x8) -> Option<Vec<u8>> {
    for i in 0..256 {
        if t.dirty_r[i] {
            t.r[i].fill(0);
            t.dirty_r[i] = false;
        }
        if t.dirty_s[i] {
            t.s[i].fill(0);
            t.dirty_s[i] = false;
        }
    }
    let end = inp.len();
    let mut map = [-1i16; 256];
    let mut nmap = 0i16;
    let mut rle_i = 0u32;
    let mut cp = 9usize;
    let mut i = inp[cp] as u32;
    cp += 1;
    loop {
        if map[i as usize] == -1 {
            map[i as usize] = nmap;
            nmap += 1;
        }
        let mi = map[i as usize] as usize;
        let mut rle_j = 0u32;
        let mut x: u32 = 0;
        let mut j = inp[cp] as u32;
        cp += 1;
        loop {
            if map[j as usize] == -1 {
                map[j as usize] = nmap;
                nmap += 1;
            }
            if cp + 16 > end {
                return None;
            }
            let mut f = inp[cp] as u32;
            cp += 1;
            if f >= 128 {
                f = ((f & 127) << 8) | inp[cp] as u32;
                cp += 1;
            }
            if f == 0 {
                f = TOTFREQ;
            }
            t.s[mi][j as usize] = x | f << 16;
            t.dirty_s[mi] = true;
            if x + f > TOTFREQ {
                return None;
            }
            t.r[mi][x as usize..(x + f) as usize].fill(j as u8);
            t.dirty_r[mi] = true;
            x += f;
            if rle_j == 0 && j + 1 == inp[cp] as u32 {
                j = inp[cp] as u32;
                rle_j = inp[cp + 1] as u32;
                cp += 2;
            } else if rle_j > 0 {
                rle_j -= 1;
                j += 1;
                if j > 255 {
                    return None;
                }
            } else {
                j = inp[cp] as u32;
                cp += 1;
            }
            if j == 0 {
                break;
            }
        }
        if x < TOTFREQ - 1 || x > TOTFREQ {
            return None;
        }
        if x < TOTFREQ {
            // "historically we fill 4095": into the row of context i itself, not its mapped one.
            let row = &mut t.r[i as usize];
            row[x as usize] = row[x as usize - 1];
            t.dirty_r[i as usize] = true;
        }
        if rle_i == 0 && i + 1 == inp[cp] as u32 {
            i = inp[cp] as u32;
            rle_i = inp[cp + 1] as u32;
            cp += 2;
        } else if rle_i > 0 {
            rle_i -= 1;
            i += 1;
            if i > 255 {
                return None;
            }
        } else {
            i = inp[cp] as u32;
            cp += 1;
        }
        if i == 0 {
            break;
        }
    }
    let mut mp = [0u8; 256];
    for (d, &m) in mp.iter_mut().zip(map.iter()) {
        *d = m.max(0) as u8;
    }
    if cp + 16 > end {
        return None;
    }
    let mut r = [0u32; 4];
    for s in r.iter_mut() {
        *s = le32(inp, cp);
        cp += 4;
        if *s < RANS_BYTE_L {
            return None;
        }
    }
    let mask = TOTFREQ - 1;
    let (tr, ts) = (&*t.r, &*t.s);
    let isz4 = out_sz >> 2;
    let mut out = vec![0u8; out_sz];
    let (o0, rest) = out.split_at_mut(isz4);
    let (o1, rest) = rest.split_at_mut(isz4);
    let (o2, rest) = rest.split_at_mut(isz4);
    let (o3, tail) = rest.split_at_mut(isz4);
    let mut l = [0usize; 4];
    let first = mp[0] as usize;
    let mut cc = [0u8; 4];
    for z in 0..4 {
        cc[z] = tr[first][(r[z] & mask) as usize];
    }
    let fast_end = end - 8;
    for k in 0..isz4 {
        o0[k] = cc[0];
        o1[k] = cc[1];
        o2[k] = cc[2];
        o3[k] = cc[3];
        for z in 0..4 {
            let v = ts[l[z]][cc[z] as usize];
            r[z] = (v >> 16).wrapping_mul(r[z] >> TF_SHIFT).wrapping_add(r[z] & mask).wrapping_sub(v & 0xffff);
        }
        if cp < fast_end {
            for z in 0..4 {
                renorm8_fast(&mut r[z], inp, &mut cp);
            }
        } else {
            for z in 0..4 {
                renorm8_safe(&mut r[z], inp, &mut cp);
            }
        }
        for z in 0..4 {
            l[z] = mp[cc[z] as usize] as usize;
            cc[z] = tr[l[z]][(r[z] & mask) as usize];
        }
    }
    for o in tail.iter_mut() {
        let c = tr[l[3]][(r[3] & mask) as usize];
        *o = c;
        let v = ts[l[3]][c as usize];
        r[3] = (v >> 16).wrapping_mul(r[3] >> TF_SHIFT).wrapping_add(r[3] & mask).wrapping_sub(v & 0xffff);
        renorm8_safe(&mut r[3], inp, &mut cp);
        l[3] = mp[c as usize] as usize;
    }
    Some(out)
}


// ------------------------------------------------------------------------------------------ rANS Nx16 (CRAM 3.1)

const ORDER_PACK: u8 = 0x80;
const ORDER_RLE: u8 = 0x40;
const ORDER_CAT: u8 = 0x20;
const ORDER_NOSZ: u8 = 0x10;
const ORDER_STRIPE: u8 = 0x08;
const ORDER_X32: u8 = 0x04;

/// decode_alphabet (rANS_static16_int.h): the run-length coded symbol set. Sets f[sym] = 1; returns bytes used.
fn decode_alphabet(b: &[u8], f: &mut [u32; 256]) -> Option<usize> {
    if b.is_empty() {
        return None;
    }
    let mut cp = 0usize;
    let mut rle = 0u32;
    let mut j = b[cp] as u32;
    cp += 1;
    loop {
        f[j as usize] = 1;
        if cp >= b.len() {
            return None;
        }
        if rle == 0 && j + 1 == b[cp] as u32 {
            if cp + 1 >= b.len() {
                return None;
            }
            j = b[cp] as u32;
            rle = b[cp + 1] as u32;
            cp += 2;
        } else if rle > 0 {
            rle -= 1;
            j += 1;
            if j > 255 {
                return None;
            }
        } else {
            j = b[cp] as u32;
            cp += 1;
        }
        if j == 0 || cp >= b.len() {
            break;
        }
    }
    // A loop that ran off the buffer's end with a symbol pending ends there, as the C's careful loop does.
    Some(cp)
}

/// decode_freq: the alphabet, then a varint frequency per symbol. Returns (bytes, total).
fn decode_freq(b: &[u8], f: &mut [u32; 256]) -> Option<(usize, u32)> {
    let mut cp = decode_alphabet(b, f)?;
    let mut tot = 0u32;
    for v in f.iter_mut() {
        if *v != 0 {
            let (x, n) = var_get_u32(&b[cp.min(b.len())..]);
            cp += n;
            *v = x;
            tot = tot.wrapping_add(x);
        }
    }
    Some((cp, tot))
}

/// decode_freq_d: order-1 frequencies of the symbols in f0, zeros run-length coded.
fn decode_freq_d(b: &[u8], f0: &[u32; 256], f: &mut [u32; 256]) -> Option<(usize, u32)> {
    if b.is_empty() {
        return None;
    }
    let mut cp = 0usize;
    let mut dz = 0u32;
    let mut t = 0u32;
    for j in 0..256 {
        if cp >= b.len() {
            break;
        }
        if f0[j] == 0 {
            continue;
        }
        let v;
        if dz > 0 {
            v = 0;
            dz -= 1;
        } else {
            let (x, n) = var_get_u32(&b[cp..]);
            cp += n;
            v = x;
            if v == 0 {
                if cp >= b.len() {
                    return None;
                }
                dz = b[cp] as u32;
                cp += 1;
            }
        }
        f[j] = v;
        t = t.wrapping_add(v);
    }
    Some((cp, t))
}

/// normalise_freq_shift: scales a power-of-two total up to max_tot.
fn normalise_shift(f: &mut [u32; 256], size: u32, max_tot: u32) {
    if size == 0 || size == max_tot {
        return;
    }
    let mut size = size;
    let mut shift = 0;
    while size < max_tot {
        size *= 2;
        shift += 1;
    }
    for v in f.iter_mut() {
        *v <<= shift;
    }
}

/// Builds the slot table of one frequency set totalling 1<<shift; None if it does not add up.
fn build_slots(f: &[u32; 256], shift: u32, slots: &mut [Slot]) -> Option<()> {
    let tot = 1u32 << shift;
    let mut x = 0u32;
    for (j, &fj) in f.iter().enumerate() {
        if fj != 0 {
            if fj > tot - x {
                return None;
            }
            for y in 0..fj {
                slots[(x + y) as usize] = Slot { sym: j as u8, freq: fj as u16, start: x as u16 };
            }
            x += fj;
        }
    }
    if x != tot {
        return None;
    }
    Some(())
}

#[inline]
fn renorm16(x: &mut u32, b: &[u8], p: &mut usize) {
    if *x < RANS_WORD_L && *p + 1 < b.len() {
        *x = (*x << 16) | (b[*p] as u32 | (b[*p + 1] as u32) << 8);
        *p += 2;
    }
}

/// rans_uncompress_O0_4x16 / _O0_32x16: symbol i decoded by state i % n.
fn nx16_o0(inp: &[u8], out_sz: usize, n: usize) -> Option<Vec<u8>> {
    if inp.len() < 16 || out_sz >= i32::MAX as usize {
        return None;
    }
    let mut f = [0u32; 256];
    // The 4-way decoder reads its table from all but the last 8 bytes; the 32-way from all of them.
    let tab_end = if n == 4 { inp.len().saturating_sub(8) } else { inp.len() };
    let (fsz, fsum) = decode_freq(&inp[..tab_end], &mut f)?;
    normalise_shift(&mut f, fsum, TOTFREQ);
    let mut slots = vec![Slot::default(); TOTFREQ as usize];
    build_slots(&f, TF_SHIFT, &mut slots)?;
    // The 32-way decoder packs each slot as freq<<20 | bias<<8 | sym (rans_F_to_s3): a frequency of 4096 (a
    // one-symbol alphabet) wraps to 0 there.
    let s3: Vec<u64> = slots
        .iter()
        .enumerate()
        .map(|(m, sl)| {
            let fq = if n == 32 { sl.freq as u64 & 0xfff } else { sl.freq as u64 };
            (fq << 32) | (((m as u64).wrapping_sub(sl.start as u64) & 0xffff) << 8) | sl.sym as u64
        })
        .collect();
    let cp = fsz;
    if inp.len() - cp < n * 4 {
        return None;
    }
    #[cfg(target_arch = "aarch64")]
    if n == 32 && simd() {
        return o0_neon(inp, cp, &s3, out_sz);
    }
    if n == 4 { Some(o0_states::<4>(inp, cp, &s3, out_sz)?) } else { Some(o0_states::<32>(inp, cp, &s3, out_sz)?) }
}

/// rans_uncompress_O0_32x16_neon
#[cfg(target_arch = "aarch64")]
fn o0_neon(inp: &[u8], mut cp: usize, s3: &[u64], out_sz: usize) -> Option<Vec<u8>> {
    let mut r = [0u32; 32];
    for s in r.iter_mut() {
        *s = le32(inp, cp);
        cp += 4;
        if *s < RANS_WORD_L {
            return None;
        }
    }
    // The C's s3 entries: freq << 20 (a frequency of 4096 wrapped to 0, as masked above), bias << 8, symbol.
    let mut t = [0u32; 4096];
    for (d, &v) in t.iter_mut().zip(s3) {
        *d = (((v >> 32) as u32 & 0xfff) << 20) | (((v >> 8) as u32 & 0xfff) << 8) | (v as u32 & 0xff);
    }
    let mut out = vec![0u8; out_sz];
    super::rans_neon::o0_x32(inp, cp, &t, &mut r, &mut out);
    Some(out)
}

fn o0_states<const N: usize>(inp: &[u8], mut cp: usize, s3: &[u64], out_sz: usize) -> Option<Vec<u8>> {
    let mut r = [0u32; N];
    for s in r.iter_mut() {
        *s = le32(inp, cp);
        cp += 4;
        if *s < RANS_WORD_L {
            return None;
        }
    }
    let mask = TOTFREQ - 1;
    // Filled byte by byte from the start, as the C fills its malloc'd buffer (no zeroing first).
    let mut out: Vec<u8> = Vec::with_capacity(out_sz);
    let op = out.as_mut_ptr();
    let fast_end = inp.len().saturating_sub(2 * N);
    let mut i = 0usize;
    while i + N <= out_sz {
        let fast = cp < fast_end;
        for z in 0..N {
            let sv = s3[(r[z] & mask) as usize];
            // SAFETY: i + z < out_sz, the capacity.
            unsafe { op.add(i + z).write(sv as u8) };
            r[z] = ((sv >> 32) as u32).wrapping_mul(r[z] >> TF_SHIFT).wrapping_add(((sv >> 8) & 0xffff) as u32);
            if fast {
                renorm16_fast(&mut r[z], inp, &mut cp);
            } else {
                renorm16(&mut r[z], inp, &mut cp);
            }
        }
        i += N;
    }
    for z in 0..out_sz - i {
        let sv = s3[(r[z] & mask) as usize];
        // SAFETY: i + z < out_sz, the capacity.
        unsafe { op.add(i + z).write(sv as u8) };
        r[z] = ((sv >> 32) as u32).wrapping_mul(r[z] >> TF_SHIFT).wrapping_add(((sv >> 8) & 0xffff) as u32);
        renorm16(&mut r[z], inp, &mut cp);
    }
    // SAFETY: all out_sz bytes have been written.
    unsafe { out.set_len(out_sz) };
    Some(out)
}

/// rans_uncompress_O1_4x16 / _O1_32x16: n segments of out_sz/n bytes, the last state also decoding the remainder.
fn nx16_o1(inp: &[u8], out_sz: usize, n: usize) -> Option<Vec<u8>> {
    if inp.len() < if n == 4 { 16 } else { n * 4 } || out_sz >= i32::MAX as usize {
        return None;
    }
    let mut cp = 0usize;
    let shift = (inp[0] >> 4) as u32;
    let compressed_tab = inp[0] & 1 != 0;
    cp += 1;
    let tab_buf: Vec<u8>;
    let (tab, tab_end): (&[u8], Option<usize>) = if compressed_tab {
        let (u_freq_sz, a) = var_get_u32(&inp[cp..]);
        cp += a;
        let (c_freq_sz, b) = var_get_u32(&inp[cp..]);
        cp += b;
        if c_freq_sz as usize > inp.len() - cp {
            return None;
        }
        tab_buf = nx16_o0(&inp[cp..cp + c_freq_sz as usize], u_freq_sz as usize, 4)?;
        let e = cp + c_freq_sz as usize;
        (&tab_buf[..], Some(e))
    } else {
        (&inp[cp..], None)
    };
    if shift != 10 && shift != 12 {
        return None;
    }
    let tot = 1usize << shift;
    let mut f0 = [0u32; 256];
    let mut tp = decode_alphabet(tab, &mut f0)?;
    if tp >= tab.len() {
        return None;
    }
    // sfb[row][slot] = symbol, fb[row][sym] = freq<<16 | start, one row per context with a table; row 0 is all
    // zeros for the contexts without one (the C reads zeroed memory there).
    let mut rows = [0u32; 256];
    let mut sfb = vec![0u8; tot];
    let mut fb = vec![0u32; 256];
    for i in 0..256 {
        if f0[i] == 0 {
            continue;
        }
        let mut f = [0u32; 256];
        let (fsz, t) = decode_freq_d(&tab[tp..], &f0, &mut f)?;
        tp += fsz;
        if t == 0 {
            continue;
        }
        normalise_shift(&mut f, t, tot as u32);
        // build_slots straight into the row: each symbol's run of slots, and its freq<<16 | start.
        let row = sfb.len() / tot;
        rows[i] = row as u32;
        let sbase = sfb.len();
        sfb.resize(sbase + tot, 0);
        let base = fb.len();
        fb.resize(base + 256, 0);
        let mut x = 0u32;
        for (j, &fj) in f.iter().enumerate() {
            if fj != 0 {
                if fj > tot as u32 - x {
                    return None;
                }
                sfb[sbase + x as usize..sbase + (x + fj) as usize].fill(j as u8);
                fb[base + j] = (fj << 16) | x;
                x += fj;
            }
        }
        if x != tot as u32 {
            return None;
        }
    }
    cp = match tab_end {
        Some(e) => e,
        None => cp + tp,
    };
    if inp.len() < cp + n * 4 {
        return None;
    }
    let t = O1Tabs { rows, sfb: &sfb, fb: &fb, shift, tot };
    if n == 4 { o1_states::<4>(inp, cp, &t, out_sz) } else { o1_states::<32>(inp, cp, &t, out_sz) }
}

/// The order-1 tables with a row per context, as the C's NEON decoder lays them out (sfb[256][4096], fb[256][256]),
/// kept per thread. Rows of contexts without a table are zero, as in the compact tables: the rows the last block
/// wrote are cleared when the next one has no table there.
#[cfg(target_arch = "aarch64")]
struct FullO1 {
    sfb: Vec<u8>,
    fb: Vec<u32>,
    dirty: [bool; 256],
}

#[cfg(target_arch = "aarch64")]
impl FullO1 {
    fn fill(&mut self, t: &O1Tabs) {
        if self.sfb.is_empty() {
            self.sfb = vec![0; 256 * 4096];
            self.fb = vec![0; 256 * 256];
        }
        for i in 0..256 {
            let row = t.rows[i] as usize;
            if row != 0 {
                self.sfb[i * 4096..i * 4096 + t.tot].copy_from_slice(&t.sfb[row * t.tot..(row + 1) * t.tot]);
                self.fb[i * 256..(i + 1) * 256].copy_from_slice(&t.fb[row * 256..(row + 1) * 256]);
                self.dirty[i] = true;
            } else if self.dirty[i] {
                self.sfb[i * 4096..(i + 1) * 4096].fill(0);
                self.fb[i * 256..(i + 1) * 256].fill(0);
                self.dirty[i] = false;
            }
        }
    }
}

#[cfg(target_arch = "aarch64")]
thread_local! {
    static FULL_O1: std::cell::RefCell<FullO1> = const { std::cell::RefCell::new(FullO1 { sfb: Vec::new(), fb: Vec::new(), dirty: [false; 256] }) };
}

struct O1Tabs<'a> {
    rows: [u32; 256],
    sfb: &'a [u8],
    fb: &'a [u32],
    shift: u32,
    tot: usize,
}

/// One order-1 decoding step of a state: its symbol, the state advanced, the context updated.
#[inline(always)]
fn o1_step(t: &O1Tabs, r: &mut u32, l: &mut u8) -> u8 {
    let mask = (t.tot - 1) as u32;
    let m = *r & mask;
    let row = t.rows[*l as usize] as usize;
    let c = t.sfb[row * t.tot + m as usize];
    let v = t.fb[row * 256 + c as usize];
    *r = (v >> 16) * (*r >> t.shift) + m - (v & 0xffff);
    *l = c;
    c
}

/// RansDecRenorm, branchless, for when at least 2 bytes are known to remain.
#[inline(always)]
fn renorm16_fast(x: &mut u32, b: &[u8], p: &mut usize) {
    let y = b[*p] as u32 | (b[*p + 1] as u32) << 8;
    let lt = *x < RANS_WORD_L;
    *x = if lt { (*x << 16) | y } else { *x };
    *p += 2 * lt as usize;
}

fn o1_states<const N: usize>(inp: &[u8], mut cp: usize, t: &O1Tabs, out_sz: usize) -> Option<Vec<u8>> {
    let mut r = [0u32; N];
    for s in r.iter_mut() {
        *s = le32(inp, cp);
        cp += 4;
        if *s < RANS_WORD_L {
            return None;
        }
    }
    // Every byte is written once (N segments, then the remainder) before the length is set: the C mallocs it
    // without zeroing, and zeroing megabytes per block showed in profiles.
    let mut out: Vec<u8> = Vec::with_capacity(out_sz);
    let op = out.as_mut_ptr();
    let isz = out_sz / N;
    let mut l = [0u8; N];
    // While 2N bytes remain, a round of N renormalisations cannot run off the end.
    let fast_end = inp.len().saturating_sub(2 * N);
    // Per state: its context's offsets into sfb and fb.
    let mut ls = [0usize; N];
    let mut lf = [0usize; N];
    let rs: Vec<usize> = t.rows.iter().map(|&w| w as usize * t.tot).collect();
    let rf: Vec<usize> = t.rows.iter().map(|&w| w as usize * 256).collect();
    for z in 0..N {
        ls[z] = rs[0];
        lf[z] = rf[0];
    }
    let mask = (t.tot - 1) as u32;
    let mut k = 0;
    #[cfg(target_arch = "aarch64")]
    if N == 32 && simd() {
        let rr: &mut [u32; 32] = (&mut r[..]).try_into().unwrap();
        k = FULL_O1.with(|f| {
            let mut f = f.borrow_mut();
            f.fill(t);
            // SAFETY: out has capacity out_sz >= 32 * isz; the tables are full size.
            unsafe { super::rans_neon::o1_x32(inp, &mut cp, rr, op, isz, &f.sfb, &f.fb, t.shift) }
        });
    }
    while k < isz && cp < fast_end {
        for z in 0..N {
            let m = r[z] & mask;
            // SAFETY: ls[z] is the start of a row of sfb (tot bytes) and m < tot; lf[z] the start of a row of fb
            // (256 entries) and c < 256; rs/rf have 256 entries; z * isz + k < N * isz <= out_sz. The round began
            // with cp < inp.len() - 2N and each of its N renormalisations takes at most 2 bytes, so cp + 1 is in
            // bounds.
            unsafe {
                let c = *t.sfb.get_unchecked(ls[z] + m as usize);
                let v = *t.fb.get_unchecked(lf[z] + c as usize);
                r[z] = (v >> 16) * (r[z] >> t.shift) + m - (v & 0xffff);
                op.add(z * isz + k).write(c);
                ls[z] = *rs.get_unchecked(c as usize);
                lf[z] = *rf.get_unchecked(c as usize);
                let y = *inp.get_unchecked(cp) as u32 | (*inp.get_unchecked(cp + 1) as u32) << 8;
                let lt = r[z] < RANS_WORD_L;
                r[z] = if lt { (r[z] << 16) | y } else { r[z] };
                cp += 2 * lt as usize;
            }
        }
        k += 1;
    }
    for z in 0..N {
        // back to symbols for the careful loop
        l[z] = 0;
    }
    // SAFETY (below): positions z * isz + k' for k' < k are written; z * isz + k < N * isz <= out_sz, and
    // N * isz + j < out_sz.
    if k < isz {
        // Recover each state's last symbol (its context) from what it wrote.
        for z in 0..N {
            l[z] = if k > 0 { unsafe { *op.add(z * isz + k - 1) } } else { 0 };
        }
    }
    while k < isz {
        for z in 0..N {
            let c = o1_step(t, &mut r[z], &mut l[z]);
            unsafe { op.add(z * isz + k).write(c) };
            renorm16(&mut r[z], inp, &mut cp);
        }
        k += 1;
    }
    if isz > 0 {
        l[N - 1] = unsafe { *op.add(N * isz - 1) };
    }
    let last = N - 1;
    for i in N * isz..out_sz {
        let c = o1_step(t, &mut r[last], &mut l[last]);
        unsafe { op.add(i).write(c) };
        renorm16(&mut r[last], inp, &mut cp);
    }
    // SAFETY: all out_sz bytes have been written.
    unsafe { out.set_len(out_sz) };
    Some(out)
}

/// hts_unpack_meta: the symbol map of a PACKed stream. Returns (bytes used, symbols per byte, map).
pub fn unpack_meta(b: &[u8]) -> Option<(usize, u32, [u8; 16])> {
    let mut map = [0u8; 16];
    if b.is_empty() {
        return None;
    }
    let n = if b[0] == 0 { 256 } else { b[0] as u32 };
    let nsym = if n <= 1 {
        0
    } else if n <= 2 {
        8
    } else if n <= 4 {
        4
    } else if n <= 16 {
        2
    } else {
        return Some((1, 1, map));
    };
    if b.len() <= 1 {
        return None;
    }
    let mut j = 1usize;
    let mut c = 0usize;
    loop {
        map[c] = b[j];
        c += 1;
        j += 1;
        if !(c < n as usize && j < b.len()) {
            break;
        }
    }
    if c < n as usize {
        return None;
    }
    Some((j, nsym, map))
}

/// hts_unpack: nsym symbols per byte, low bits first, through the map. As htscodecs does it: a table gives each input
/// byte's nsym output bytes at once, and a last byte that is not full gives the symbols left one at a time.
pub fn unpack(data: &[u8], out_len: usize, nsym: u32, p: &[u8; 16]) -> Option<Vec<u8>> {
    match nsym {
        1 => Some(data.to_vec()),
        8 => unpack_k::<8>(data, out_len, p),
        4 => unpack_k::<4>(data, out_len, p),
        2 => unpack_k::<2>(data, out_len, p),
        0 => Some(vec![p[0]; out_len]),
        _ => None,
    }
}

/// unpack for PER symbols a byte (8, 4 or 2).
fn unpack_k<const PER: usize>(data: &[u8], out_len: usize, p: &[u8; 16]) -> Option<Vec<u8>> {
    if out_len.div_ceil(PER) > data.len() {
        return None;
    }
    let bits = 8 / PER;
    let m = (1usize << bits) - 1;
    let mut map = [[0u8; PER]; 256];
    for (x, e) in map.iter_mut().enumerate() {
        for (k, o) in e.iter_mut().enumerate() {
            *o = p[(x >> (k * bits)) & m];
        }
    }
    let mut out = vec![0u8; out_len];
    let full = out_len / PER;
    for (o, &c) in out.chunks_exact_mut(PER).zip(&data[..full]) {
        o.copy_from_slice(&map[c as usize]);
    }
    let mut c = if full * PER < out_len { data[full] as usize } else { 0 };
    for o in &mut out[full * PER..] {
        *o = p[c & m];
        c >>= bits;
    }
    Some(out)
}

/// hts_rle_decode: literals, a run length (varint) after each literal in the RLE symbol set.
fn rle_decode(lit: &[u8], run: &[u8], syms: &[u8], out_len: usize) -> Option<Vec<u8>> {
    let mut saved = [false; 256];
    for &s in syms {
        saved[s as usize] = true;
    }
    let mut out: Vec<u8> = Vec::with_capacity(out_len);
    let op = out.as_mut_ptr();
    let mut o = 0usize;
    let mut rp = 0usize;
    for &b in lit {
        if o >= out_len {
            return None;
        }
        if saved[b as usize] {
            let (rlen, n) = var_get_u32(&run[rp.min(run.len())..]);
            rp += n;
            let rl = rlen as usize;
            if o + rl >= out_len {
                return None;
            }
            // SAFETY: o + rl < out_len, the capacity; the 16-byte store is made only when 16 bytes fit.
            unsafe {
                if rl < 16 && o + 16 <= out_len {
                    // Short runs (the common case) without a memset call: 16 copies, the extra ones overwritten next.
                    std::ptr::write_unaligned(op.add(o) as *mut [u8; 16], [b; 16]);
                } else {
                    std::ptr::write_bytes(op.add(o), b, rl + 1);
                }
            }
            o += rl + 1;
        } else {
            // SAFETY: o < out_len, the capacity.
            unsafe { op.add(o).write(b) };
            o += 1;
        }
    }
    // SAFETY: bytes 0..o have been written.
    unsafe { out.set_len(o) };
    Some(out)
}

/// unstripe: byte j of the output is byte j / n of stream j % n.
pub fn unstripe(parts: &[Vec<u8>], ulen: usize) -> Vec<u8> {
    let n = parts.len();
    let mut out = vec![0u8; ulen];
    for (j, o) in out.iter_mut().enumerate() {
        *o = parts[j % n][j / n];
    }
    out
}

/// Parses a STRIPE header shared by rANS Nx16 and arith: (ulen, per-stream (clen, ulen) and data offset).
pub fn stripe_parts(inp: &[u8], want: Option<usize>) -> Option<(usize, Vec<(usize, usize)>, usize)> {
    let mut c = 1usize;
    let (ulen, k) = var_get_u32(&inp[1..]);
    c += k;
    if c >= inp.len() {
        return None;
    }
    let n = inp[c] as usize;
    c += 1;
    if n < 1 {
        return None;
    }
    if let Some(w) = want
        && w != ulen as usize
    {
        return None;
    }
    let ulen = ulen as usize;
    let mut parts = Vec::with_capacity(n);
    let mut tot = 0usize;
    for i in 0..n {
        let ul = ulen / n + usize::from(ulen % n > i);
        let (cl, k) = var_get_u32(&inp[c.min(inp.len())..]);
        c += k;
        tot += cl as usize;
        if c > inp.len() || cl as usize > inp.len() || cl < 1 {
            return None;
        }
        parts.push((cl as usize, ul));
    }
    if c + tot > inp.len() {
        return None;
    }
    Some((ulen, parts, c))
}

/// rans_uncompress_to_4x16 with an unknown output size (out == NULL), or a known one for NOSZ streams.
pub fn nx16_decode(inp: &[u8], known: Option<usize>) -> Option<Vec<u8>> {
    if inp.is_empty() {
        return None;
    }
    if inp[0] & ORDER_STRIPE != 0 {
        let (ulen, parts, mut c) = stripe_parts(inp, known)?;
        let mut outs = Vec::with_capacity(parts.len());
        for &(cl, ul) in &parts {
            let o = nx16_decode(&inp[c..], Some(ul))?;
            if o.len() != ul {
                return None;
            }
            outs.push(o);
            c += cl;
        }
        return Some(unstripe(&outs, ulen));
    }
    let flags = inp[0];
    let mut p = 1usize;
    let order = flags & 1;
    let n = if flags & ORDER_X32 != 0 { 32 } else { 4 };
    let osz = if flags & ORDER_NOSZ == 0 {
        let (v, k) = var_get_u32(&inp[p..]);
        p += k;
        if let Some(w) = known
            && w < v as usize
        {
            return None;
        }
        v as usize
    } else {
        known?
    };
    let mut tmp1_size = osz;
    let mut pack: Option<(u32, [u8; 16])> = None;
    if flags & ORDER_PACK != 0 {
        let (used, nsym, map) = unpack_meta(&inp[p..])?;
        p += used;
        let (v, k) = var_get_u32(&inp[p.min(inp.len())..]);
        p += k;
        if v as usize > tmp1_size {
            return None;
        }
        tmp1_size = v as usize;
        pack = Some((nsym, map));
    }
    let mut rle: Option<(Vec<u8>, usize)> = None;
    if flags & ORDER_RLE != 0 {
        let (u_meta, a) = var_get_u32(&inp[p.min(inp.len())..]);
        let (rle_len, b) = var_get_u32(&inp[(p + a).min(inp.len())..]);
        let mut sz = a + b;
        if rle_len as usize > tmp1_size {
            return None;
        }
        let meta: Vec<u8>;
        let c_meta;
        if u_meta & 1 != 0 {
            let start = p + sz;
            let avail = inp.len().saturating_sub(start);
            let um = ((u_meta / 2) as usize).min(avail);
            meta = inp[start..start + um].to_vec();
            c_meta = um;
        } else {
            let (cm, k) = var_get_u32(&inp[(p + sz).min(inp.len())..]);
            sz += k;
            let um = (u_meta / 2) as usize;
            let start = (p + sz).min(inp.len());
            meta = nx16_o0(&inp[start..], um, n)?;
            c_meta = cm as usize;
        }
        if c_meta + sz > inp.len() - p {
            return None;
        }
        p += c_meta + sz;
        tmp1_size = rle_len as usize;
        rle = Some((meta, osz));
    }
    let data = &inp[p..];
    let tmp1 = if !data.is_empty() {
        if flags & ORDER_CAT != 0 {
            if tmp1_size > data.len() || tmp1_size > osz {
                return None;
            }
            data[..tmp1_size].to_vec()
        } else if order == 1 {
            nx16_o1(data, tmp1_size, n)?
        } else {
            nx16_o0(data, tmp1_size, n)?
        }
    } else {
        Vec::new()
    };
    let tmp2 = match rle {
        Some((meta, out_cap)) => {
            if meta.is_empty() {
                return None;
            }
            let nsyms = if meta[0] != 0 { meta[0] as usize } else { 256 };
            if meta.len() < 1 + nsyms {
                return None;
            }
            rle_decode(&tmp1, &meta[1 + nsyms..], &meta[1..1 + nsyms], out_cap)?
        }
        None => tmp1,
    };
    match pack {
        // one symbol a byte: the bytes as they are (hts_unpack's memcpy), without a copy
        Some((1, _)) => Some(tmp2),
        Some((nsym, map)) => unpack(&tmp2, osz, nsym, &map),
        None => Some(tmp2),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn varint_be() {
        assert_eq!(var_get_u32(&[0x05]), (5, 1));
        assert_eq!(var_get_u32(&[0x81, 0x00]), (128, 2));
        assert_eq!(var_get_u32(&[0x81, 0x80, 0x00, 0, 0, 0, 0]), (1 << 14, 3));
    }

    #[test]
    fn unpack_nibbles() {
        let map = {
            let mut m = [0u8; 16];
            m[0] = b'A';
            m[1] = b'C';
            m
        };
        // 8 symbols per byte, low bit first
        assert_eq!(unpack(&[0b0000_0110], 3, 8, &map).unwrap(), b"ACC");
    }

    /// The table unpack gives what hts_unpack's definition gives, symbol by symbol, for 8, 4 and 2 symbols a byte, every
    /// output length up to a few bytes past whole bytes, and too little input.
    #[test]
    fn unpack_table_as_definition() {
        let mut map = [0u8; 16];
        for (i, m) in map.iter_mut().enumerate() {
            *m = b'a' + i as u8 * 3;
        }
        let data: Vec<u8> = (0..40u32).map(|i| (i.wrapping_mul(2654435761) >> 13) as u8).collect();
        for nsym in [8u32, 4, 2] {
            let per = nsym as usize;
            let bits = 8 / per;
            for n in 0..data.len() {
                for out_len in 0..=(n * per + per) {
                    let want = (out_len.div_ceil(per) <= n).then(|| {
                        (0..out_len).map(|i| map[((data[i / per] >> ((i % per) * bits)) & ((1 << bits) - 1)) as usize]).collect::<Vec<u8>>()
                    });
                    assert_eq!(unpack(&data[..n], out_len, nsym, &map), want, "nsym {nsym} n {n} out_len {out_len}");
                }
            }
        }
        assert_eq!(unpack(&[], 5, 0, &map).unwrap(), b"aaaaa");
    }
}
