//! htscodecs rANS_static32x16pr_neon.c: the NEON encoders htslib picks for rANS Nx16 with 32 states on arm64, the
//! loops of `rans_compress_O0_32x16_neon` and `rans_compress_O1_32x16_neon` (one here: they differ in where a
//! symbol's table entry is). Four states to a vector: the lanes above their symbol's x_max put 16 bits out, moved
//! together by a byte shuffle (the C's `vtab`), and the division is the C's multiplication by a reciprocal. Of that
//! product the C shifts all 64 bits, on the scalar side or in two vectors; since the shift is never below 32 (rans_enc.rs
//! `sym_init`), the upper halves are enough here, in one vector.

use std::arch::aarch64::*;

use super::rans_enc::Sym;

/// `vtab`: for the lanes that put a word out (lane k is bit 1 << k), the low two bytes of each, at the end of the
/// eight; 99 (out of range) gives zero.
static WORDS: [[u8; 8]; 16] = {
    let mut t = [[99u8; 8]; 16];
    let mut m = 0;
    while m < 16 {
        let (mut at, mut lane) = (8, 4);
        while lane > 0 {
            lane -= 1;
            if m & (1 << lane) != 0 {
                at -= 2;
                t[m][at] = 4 * lane;
                t[m][at + 1] = 4 * lane + 1;
            }
        }
        m += 1;
    }
    t
};

/// `nbits`: how many bytes those are.
static BYTES: [u8; 16] = [0, 2, 2, 4, 2, 4, 4, 6, 2, 4, 4, 6, 4, 6, 6, 8];

/// RansEncPutSymbol for four states, the last one's output first (at the higher address).
///
/// SAFETY: the 8 bytes below `ptr` can be written.
#[inline(always)]
unsafe fn put4(x: uint32x4_t, s: [&Sym; 4], ptr: &mut *mut u8) -> uint32x4_t {
    // SAFETY: a Sym is 16 bytes of integers without padding; the 8 bytes stored are the caller's.
    unsafe {
        let [a, b, c, d] = s.map(|s| vld1q_u32((&raw const *s).cast()));
        // Four entries of four words each: a vector of each word.
        let pairs = |x, y| (vreinterpretq_u64_u32(vtrn1q_u32(x, y)), vreinterpretq_u64_u32(vtrn2q_u32(x, y)));
        let ((ab1, ab2), (cd1, cd2)) = (pairs(a, b), pairs(c, d));
        let x_max = vreinterpretq_u32_u64(vtrn1q_u64(ab1, cd1));
        let rcp_freq = vreinterpretq_u32_u64(vtrn1q_u64(ab2, cd2));
        let bias = vreinterpretq_u32_u64(vtrn2q_u64(ab1, cd1));
        let shift_cmpl = vreinterpretq_u32_u64(vtrn2q_u64(ab2, cd2));

        // x > x_max: the low 16 bits go out.
        let over = vcgtq_u32(x, x_max);
        let m = vaddvq_u32(vandq_u32(over, vld1q_u32([1u32, 2, 4, 8].as_ptr()))) as usize & 15;
        vst1_u8(ptr.sub(8), vqtbl1_u8(vreinterpretq_u8_u32(x), vld1_u8(WORDS[m].as_ptr())));
        *ptr = ptr.sub(BYTES[m] as usize);
        let x = vbslq_u32(over, vshrq_n_u32::<16>(x), x);

        // q = (x * rcp_freq) >> rcp_shift; vshlq takes its count from the low byte of each lane alone (neg_shift).
        let lo = vreinterpretq_u32_u64(vmull_u32(vget_low_u32(x), vget_low_u32(rcp_freq)));
        let hi = vreinterpretq_u32_u64(vmull_high_u32(x, rcp_freq));
        let q = vshlq_u32(vuzp2q_u32(lo, hi), vreinterpretq_s32_u32(shift_cmpl));
        // x + bias + q * cmpl_freq
        vaddq_u32(x, vmlaq_u32(bias, q, vshrq_n_u32::<16>(shift_cmpl)))
    }
}

/// Up to `n` blocks of a symbol for each of the 32 states: `sym(c, z)` is state z's in block c. Returns the new `ptr`.
///
/// SAFETY: the 64 * n bytes below `ptr` can be written.
#[inline(always)]
pub(super) unsafe fn put_blocks<'a, B: Copy>(
    r: &mut [u32; 32],
    n: usize,
    blocks: impl Iterator<Item = B>,
    mut ptr: *mut u8,
    sym: impl Fn(B, usize) -> &'a Sym,
) -> *mut u8 {
    let r = r.as_chunks_mut::<4>().0;
    // SAFETY: the vectors are r's own; each put4 writes the 8 bytes below ptr and moves it down by at most 8, and a
    // block takes eight of them.
    unsafe {
        let mut v: [uint32x4_t; 8] = std::array::from_fn(|k| vld1q_u32(r[k].as_ptr()));
        for c in blocks.take(n) {
            for k in (0..8).rev() {
                v[k] = put4(v[k], std::array::from_fn(|j| sym(c, 4 * k + j)), &mut ptr);
            }
        }
        for k in 0..8 {
            vst1q_u32(r[k].as_mut_ptr(), v[k]);
        }
    }
    ptr
}
