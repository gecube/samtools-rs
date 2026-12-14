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

#[inline]
fn renorm8(x: &mut u32, b: &[u8], p: &mut usize) {
    while *x < RANS_BYTE_L && *p < b.len() {
        *x = (*x << 8) | b[*p] as u32;
        *p += 1;
    }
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
    let mut out = vec![0u8; out_sz];
    let mask = TOTFREQ - 1;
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
        for (i, o) in out.iter_mut().enumerate() {
            let z = i & 3;
            let m = r[z] & mask;
            let s = slots[m as usize];
            *o = s.sym;
            r[z] = s.freq as u32 * (r[z] >> TF_SHIFT) + m - s.start as u32;
            renorm8(&mut r[z], inp, &mut cp);
        }
        return Some(out);
    }
    if order != 1 || inp.len() < 27 {
        return None;
    }
    // Order 1: a table per context. Contexts are numbered in their order of appearance (the C's map[]); a symbol
    // with no table of its own falls back to the first one.
    let mut map = [-1i16; 256];
    let mut nmap = 0i16;
    let mut tabs: Vec<Vec<Slot>> = Vec::new();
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
        // map[j] for each symbol j is also assigned in table order by the C; mirror it.
        let mut slots = vec![Slot::default(); TOTFREQ as usize];
        {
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
                if x + f > TOTFREQ {
                    return None;
                }
                for y in 0..f {
                    slots[(x + y) as usize] = Slot { sym: j as u8, freq: f as u16, start: x as u16 };
                }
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
                slots[x as usize] = slots[x as usize - 1];
            }
        }
        if tabs.len() <= mi {
            tabs.resize_with(mi + 1, Vec::new);
        }
        tabs[mi] = slots;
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
    for m in map.iter_mut() {
        if *m == -1 {
            *m = 0;
        }
    }
    // Contexts that were only seen as symbols have no table: an all-zero one, as the C's calloc'd D[] and syms[].
    let empty = vec![Slot::default(); TOTFREQ as usize];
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
    let isz4 = out_sz >> 2;
    let mut l = [0u8; 4];
    let tab = |c: u8| -> &Vec<Slot> {
        let k = map[c as usize] as usize;
        match tabs.get(k) {
            Some(t) if !t.is_empty() => t,
            _ => &empty,
        }
    };
    for k in 0..isz4 {
        for z in 0..4 {
            let t = tab(l[z]);
            let m = r[z] & mask;
            let s = t[m as usize];
            out[z * isz4 + k] = s.sym;
            r[z] = s.freq as u32 * (r[z] >> TF_SHIFT) + m - s.start as u32;
            l[z] = s.sym;
        }
        for z in r.iter_mut() {
            renorm8(z, inp, &mut cp);
        }
    }
    for o in out.iter_mut().skip(4 * isz4) {
        let t = tab(l[3]);
        let m = r[3] & mask;
        let s = t[m as usize];
        *o = s.sym;
        r[3] = s.freq as u32 * (r[3] >> TF_SHIFT) + m - s.start as u32;
        renorm8(&mut r[3], inp, &mut cp);
        l[3] = s.sym;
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
    let mut cp = fsz;
    if inp.len() - cp < n * 4 {
        return None;
    }
    let mut r = vec![0u32; n];
    for s in r.iter_mut() {
        *s = le32(inp, cp);
        cp += 4;
        if *s < RANS_WORD_L {
            return None;
        }
    }
    let mask = TOTFREQ - 1;
    let mut out = vec![0u8; out_sz];
    let mut z = 0usize;
    for o in out.iter_mut() {
        let m = r[z] & mask;
        let s = slots[m as usize];
        *o = s.sym;
        r[z] = s.freq as u32 * (r[z] >> TF_SHIFT) + m - s.start as u32;
        renorm16(&mut r[z], inp, &mut cp);
        z += 1;
        if z == n {
            z = 0;
        }
    }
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
    let mut tabs: Vec<Option<Vec<Slot>>> = vec![None; 256];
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
        let mut slots = vec![Slot::default(); tot];
        build_slots(&f, shift, &mut slots)?;
        tabs[i] = Some(slots);
    }
    cp = match tab_end {
        Some(e) => e,
        None => cp + tp,
    };
    if inp.len() < cp + n * 4 {
        return None;
    }
    let mut r = vec![0u32; n];
    for s in r.iter_mut() {
        *s = le32(inp, cp);
        cp += 4;
        if *s < RANS_WORD_L {
            return None;
        }
    }
    // A context without a table (never seen as one by the encoder): the C reads zeroed memory.
    let empty = vec![Slot::default(); tot];
    let mask = (tot - 1) as u32;
    let mut out = vec![0u8; out_sz];
    let isz = out_sz / n;
    let mut l = vec![0u8; n];
    for k in 0..isz {
        for z in 0..n {
            let t = tabs[l[z] as usize].as_deref().unwrap_or(&empty);
            let m = r[z] & mask;
            let s = t[m as usize];
            out[z * isz + k] = s.sym;
            r[z] = s.freq as u32 * (r[z] >> shift) + m - s.start as u32;
            l[z] = s.sym;
            renorm16(&mut r[z], inp, &mut cp);
        }
    }
    let last = n - 1;
    for o in out.iter_mut().skip(n * isz) {
        let t = tabs[l[last] as usize].as_deref().unwrap_or(&empty);
        let m = r[last] & mask;
        let s = t[m as usize];
        *o = s.sym;
        r[last] = s.freq as u32 * (r[last] >> shift) + m - s.start as u32;
        l[last] = s.sym;
        renorm16(&mut r[last], inp, &mut cp);
    }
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

/// hts_unpack: nsym symbols per byte, low bits first, through the map.
pub fn unpack(data: &[u8], out_len: usize, nsym: u32, p: &[u8; 16]) -> Option<Vec<u8>> {
    let mut out = vec![0u8; out_len];
    match nsym {
        1 => return Some(data.to_vec()),
        8 | 4 | 2 => {
            let per = nsym as usize;
            let bits = 8 / per;
            if out_len.div_ceil(per) > data.len() {
                return None;
            }
            let m = (1u8 << bits) - 1;
            for (i, o) in out.iter_mut().enumerate() {
                let c = data[i / per] >> ((i % per) * bits);
                *o = p[(c & m) as usize];
            }
        }
        0 => {
            for o in out.iter_mut() {
                *o = p[0];
            }
        }
        _ => return None,
    }
    Some(out)
}

/// hts_rle_decode: literals, a run length (varint) after each literal in the RLE symbol set.
fn rle_decode(lit: &[u8], run: &[u8], syms: &[u8], out_len: usize) -> Option<Vec<u8>> {
    let mut saved = [false; 256];
    for &s in syms {
        saved[s as usize] = true;
    }
    let mut out = Vec::with_capacity(out_len);
    let mut rp = 0usize;
    for &b in lit {
        if out.len() >= out_len {
            return None;
        }
        if saved[b as usize] {
            let (rlen, n) = var_get_u32(&run[rp.min(run.len())..]);
            rp += n;
            if rlen > 0 {
                if out.len() + rlen as usize >= out_len {
                    return None;
                }
                out.extend(std::iter::repeat_n(b, rlen as usize + 1));
            } else {
                out.push(b);
            }
        } else {
            out.push(b);
        }
    }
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
        Some((nsym, map)) => {
            let unpacked = if nsym == 1 { tmp2.len() } else { osz };
            unpack(&tmp2, unpacked, nsym, &map)
        }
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
}
