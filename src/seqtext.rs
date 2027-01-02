//! The bulk conversions between SAM text and BAM: bases (sam_internal.h's `nibble2base`, simd.c's `nibble2base_neon`,
//! and the packing loop of sam.c's `sam_parse1`), qualities (sam.c's `add33` and `COPY_MINUS_N`), and the search for a
//! byte. NEON where the compiler finds no vector code by itself (table lookups); the other paths are plain loops, and
//! a test checks one against the other. Shared by the samtools tree and minibwa, so it needs nothing of either.

unsafe extern "C" {
    fn memchr(s: *const std::ffi::c_void, c: std::ffi::c_int, n: usize) -> *mut std::ffi::c_void;
}

/// The first `c` in `s`, through the C library's memchr as htslib finds it (an iterator's `position` goes byte by
/// byte and showed in profiles).
#[inline]
pub fn find_byte(s: &[u8], c: u8) -> Option<usize> {
    if s.is_empty() {
        return None;
    }
    // SAFETY: memchr reads at most s.len() bytes of s.
    let p = unsafe { memchr(s.as_ptr().cast(), c as std::ffi::c_int, s.len()) };
    if p.is_null() { None } else { Some(p as usize - s.as_ptr() as usize) }
}

/// seq_nt16_str
pub const SEQ_NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// seq_nt16_table
pub static NT16: [u8; 256] = {
    let mut t = [15u8; 256];
    let mut i = 0;
    while i < 16 {
        t[SEQ_NT16[i] as usize] = i as u8;
        t[SEQ_NT16[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    // U is T
    t[b'U' as usize] = 8;
    t[b'u' as usize] = 8;
    // the digits 0 to 3 are A, C, G and T
    let mut i = 0;
    while i < 4 {
        t[b'0' as usize + i] = 1 << i;
        i += 1;
    }
    t
};

/// The two bases of each packed byte (nibble2base's code2base).
static BASE_PAIRS: [[u8; 2]; 256] = {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [SEQ_NT16[i >> 4], SEQ_NT16[i & 15]];
        i += 1;
    }
    t
};

/// nibble2base: appends the `n` bases packed two to a byte at the start of `packed`.
#[inline]
pub fn push_bases(packed: &[u8], n: usize, out: &mut Vec<u8>) {
    let packed = &packed[..n.div_ceil(2)];
    out.reserve(2 * packed.len());
    // SAFETY: 2 * packed.len() bytes were reserved, and both functions write exactly that many from the end of `out`
    // on; the last one is past the bases when n is odd, and is left out of the length.
    unsafe {
        let dst = out.as_mut_ptr().add(out.len());
        #[cfg(target_arch = "aarch64")]
        unpack_neon(packed, dst);
        #[cfg(not(target_arch = "aarch64"))]
        unpack_pairs(packed, dst);
        out.set_len(out.len() + n);
    }
}

/// nibble2base_default. Writes 2 * packed.len() bytes at `dst`.
#[cfg_attr(target_arch = "aarch64", inline)]
unsafe fn unpack_pairs(packed: &[u8], dst: *mut u8) {
    for (i, &c) in packed.iter().enumerate() {
        // SAFETY: the caller's.
        unsafe { dst.add(2 * i).cast::<[u8; 2]>().write_unaligned(BASE_PAIRS[c as usize]) };
    }
}

/// nibble2base_neon; the bytes left after the last whole vector are taken again with those before them, when there
/// are enough, rather than one at a time. Writes 2 * packed.len() bytes at `dst`.
#[cfg(target_arch = "aarch64")]
#[inline]
unsafe fn unpack_neon(packed: &[u8], dst: *mut u8) {
    use std::arch::aarch64::*;
    let n = packed.len();
    let src = packed.as_ptr();
    // SAFETY: the blocks start at i <= n - 16 (or 0 and n - 8), so they read packed[i..i + 16] and write
    // dst[2 * i..2 * i + 32], within packed and the 2 * n bytes the caller vouches for.
    unsafe {
        let nt = vld1q_u8(SEQ_NT16.as_ptr());
        if n >= 16 {
            let block = |i: usize| {
                let v = vld1q_u8(src.add(i));
                let hi = vqtbl1q_u8(nt, vshrq_n_u8::<4>(v));
                let lo = vqtbl1q_u8(nt, vandq_u8(v, vdupq_n_u8(15)));
                vst2q_u8(dst.add(2 * i), uint8x16x2_t(hi, lo));
            };
            let mut i = 0;
            while i + 16 <= n {
                block(i);
                i += 16;
            }
            if i < n {
                block(n - 16);
            }
        } else if n >= 8 {
            for i in [0, n - 8] {
                let v = vld1_u8(src.add(i));
                let hi = vqtbl1_u8(nt, vshr_n_u8::<4>(v));
                let lo = vqtbl1_u8(nt, vand_u8(v, vdup_n_u8(15)));
                vst2_u8(dst.add(2 * i), uint8x8x2_t(hi, lo));
            }
        } else {
            unpack_pairs(packed, dst);
        }
    }
}

/// sam_parse1's bases: appends `seq` packed two to a byte, the last one of an odd number in the high four bits.
#[inline]
pub fn pack_bases(seq: &[u8], out: &mut Vec<u8>) {
    let n = seq.len().div_ceil(2);
    out.reserve(n);
    let done;
    #[cfg(target_arch = "aarch64")]
    {
        // SAFETY: n bytes were reserved past the end of `out`; pack_neon writes the first `done / 2` of them.
        unsafe {
            done = pack_neon(seq, out.as_mut_ptr().add(out.len()));
            out.set_len(out.len() + done / 2);
        }
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        done = 0;
    }
    pack_pairs(&seq[done..], out);
}

fn pack_pairs(seq: &[u8], out: &mut Vec<u8>) {
    let (pairs, last) = seq.as_chunks::<2>();
    out.extend(pairs.iter().map(|&[a, b]| NT16[a as usize] << 4 | NT16[b as usize]));
    if let [a] = last {
        out.push(NT16[*a as usize] << 4);
    }
}

/// Packs the leading bases of `seq`, an even number of them, at `dst`; returns how many: all (but the last of an odd
/// number) from 32 bases on, none below. The bases left after the last whole block are taken again with those before.
#[cfg(target_arch = "aarch64")]
#[inline]
unsafe fn pack_neon(seq: &[u8], dst: *mut u8) -> usize {
    use std::arch::aarch64::*;
    let n = seq.len() & !1;
    if n < 32 {
        return 0;
    }
    // SAFETY: the blocks start at even i <= n - 32, so they read seq[i..i + 32] and write dst[i / 2..i / 2 + 16].
    unsafe {
        // NT16 for codes below 128; the table lookups leave 15, as NT16 has it, for the others.
        let (t0, t1) = (vld1q_u8_x4(NT16.as_ptr()), vld1q_u8_x4(NT16.as_ptr().add(64)));
        let code = |c: uint8x16_t| {
            let low = vqtbx4q_u8(vdupq_n_u8(15), t0, c);
            vqtbx4q_u8(low, t1, veorq_u8(c, vdupq_n_u8(64)))
        };
        let block = |i: usize| {
            let uint8x16x2_t(a, b) = vld2q_u8(seq.as_ptr().add(i));
            vst1q_u8(dst.add(i / 2), vsliq_n_u8::<4>(code(b), code(a)));
        };
        let mut i = 0;
        while i + 32 <= n {
            block(i);
            i += 32;
        }
        if i < n {
            block(n - 32);
        }
    }
    n
}

/// add33: appends the qualities as SAM text.
#[inline]
pub fn push_quals(qual: &[u8], out: &mut Vec<u8>) {
    out.extend(qual.iter().map(|&q| q.wrapping_add(33)));
}

/// COPY_MINUS_N with 33: appends the qualities of SAM text; false when one is not a quality (below '!', or past 160).
#[inline]
#[must_use]
pub fn push_quals_from_text(text: &[u8], out: &mut Vec<u8>) -> bool {
    let start = out.len();
    out.extend(text.iter().map(|&c| c.wrapping_sub(33)));
    out[start..].iter().fold(0, |f, &q| f | q) & 0x80 == 0
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Bytes that repeat only after 251 of them, so that a block put in a wrong place shows.
    fn bytes(n: usize, from: usize) -> Vec<u8> {
        (0..n).map(|i| ((i * 7 + from * 13) % 251) as u8).collect()
    }

    /// hts.c's seq_nt16_table, as it is written there.
    #[test]
    fn nt16_is_seq_nt16_table() {
        #[rustfmt::skip]
        let c: [u8; 128] = [
            15,15,15,15, 15,15,15,15, 15,15,15,15, 15,15,15,15,
            15,15,15,15, 15,15,15,15, 15,15,15,15, 15,15,15,15,
            15,15,15,15, 15,15,15,15, 15,15,15,15, 15,15,15,15,
             1, 2, 4, 8, 15,15,15,15, 15,15,15,15, 15, 0 /*=*/,15,15,
            15, 1,14, 2, 13,15,15, 4, 11,15,15,12, 15, 3,15,15,
            15,15, 5, 6,  8, 8, 7, 9, 15,10,15,15, 15,15,15,15,
            15, 1,14, 2, 13,15,15, 4, 11,15,15,12, 15, 3,15,15,
            15,15, 5, 6,  8, 8, 7, 9, 15,10,15,15, 15,15,15,15,
        ];
        assert_eq!(NT16[..128], c);
        assert_eq!(NT16[128..], [15; 128]);
    }

    #[test]
    fn push_bases_is_nibble2base() {
        // nibble2base's "Equiv to": seq[i] = seq_nt16_str[bam_seqi(nib, i)]
        let c = |nib: &[u8], n: usize| -> Vec<u8> { (0..n).map(|i| SEQ_NT16[(nib[i >> 1] >> ((!i & 1) << 2) & 0xf) as usize]).collect() };
        for n in 0..=200usize {
            for from in 0..20 {
                let nib = bytes(n.div_ceil(2), from);
                let (mut out, mut pairs) = (b"kept".to_vec(), vec![0; 2 * nib.len()]);
                push_bases(&nib, n, &mut out);
                assert_eq!(out[..4], *b"kept");
                assert_eq!(out[4..], c(&nib, n), "n={n}");
                // SAFETY: as many bytes as unpack_pairs writes.
                unsafe { unpack_pairs(&nib, pairs.as_mut_ptr()) };
                assert_eq!(pairs[..n], c(&nib, n), "n={n}");
            }
        }
        let all: Vec<u8> = (0..=255).collect();
        let mut out = Vec::new();
        push_bases(&all, 512, &mut out);
        assert_eq!(out, c(&all, 512));
    }

    /// The loop of htslib's sam_parse1.
    fn c_pack(q: &[u8]) -> Vec<u8> {
        let mut t = vec![0u8; q.len().div_ceil(2)];
        let lqs2 = q.len() & !1;
        for i in (0..lqs2).step_by(2) {
            t[i >> 1] = (NT16[q[i] as usize] << 4) | NT16[q[i + 1] as usize];
        }
        for i in lqs2..q.len() {
            t[i >> 1] = NT16[q[i] as usize] << ((!i & 1) << 2);
        }
        t
    }

    #[test]
    fn pack_bases_is_sam_parse1s_loop() {
        for n in 0..=200 {
            for from in 0..20 {
                // any bytes, and a read's letters
                let letters: Vec<u8> = bytes(n, from).iter().map(|&b| b"ACGTNacgtn=RYKM."[b as usize % 16]).collect();
                for seq in [bytes(n, from), letters] {
                    let (mut out, mut pairs) = (b"kept".to_vec(), Vec::new());
                    pack_bases(&seq, &mut out);
                    assert_eq!(out[..4], *b"kept");
                    assert_eq!(out[4..], c_pack(&seq), "n={n}");
                    pack_pairs(&seq, &mut pairs);
                    assert_eq!(pairs, c_pack(&seq), "n={n}");
                }
            }
        }
        // every byte, as the first and as the second base of a pair
        for shift in 0..2 {
            let all: Vec<u8> = (0..258).map(|i| (i + shift) as u8).collect();
            let mut out = Vec::new();
            pack_bases(&all, &mut out);
            assert_eq!(out, c_pack(&all));
        }
    }

    #[test]
    fn quals_there_and_back() {
        for n in 0..=200usize {
            let q: Vec<u8> = (0..n).map(|i| (i % 94) as u8).collect();
            let (mut text, mut back) = (b"kept".to_vec(), b"kept".to_vec());
            push_quals(&q, &mut text);
            assert!(text[4..].iter().zip(&q).all(|(&t, &q)| t == q + 33));
            assert!(push_quals_from_text(&text[4..], &mut back));
            assert_eq!((&back[..4], &back[4..]), (&b"kept"[..], &q[..]));
            // One bad character anywhere fails the line; COPY_MINUS_N looks at the top bit after the subtraction.
            for i in 0..n {
                for (c, ok) in [(b' ', false), (0, false), (b'!', true), (b'~', true), (0x7f, true), (160, true), (161, false), (255, false)] {
                    let mut t = text[4..].to_vec();
                    t[i] = c;
                    assert_eq!(push_quals_from_text(&t, &mut Vec::new()), ok, "n={n} i={i} c={c}");
                }
            }
        }
    }
}
