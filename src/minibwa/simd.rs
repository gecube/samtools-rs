//! The 128-bit vector operations ksw2 uses, with the semantics of the SSE intrinsics the C names (its NEON build maps
//! them through s2n-lite.h): NEON on aarch64, SSE2/SSE4.1 on x86-64, and a scalar version of the same lanes. The
//! kernels are written once against this trait, so every implementation computes the same bytes.

pub trait V: Copy {
    unsafe fn load(p: *const u8) -> Self;
    unsafe fn store(self, p: *mut u8);
    fn set1(x: i8) -> Self;
    fn zero() -> Self;
    fn or(self, b: Self) -> Self;
    fn and(self, b: Self) -> Self;
    /// !self & b (_mm_andnot_si128(self, b))
    fn andnot(self, b: Self) -> Self;
    /// _mm_slli_si128(a, 1): every byte one lane up, lane 0 zero
    fn shl1(self) -> Self;
    /// _mm_srli_si128(a, 15): lane 15 to lane 0, the rest zero
    fn shr15(self) -> Self;
    /// _mm_slli_si128(a, 2)
    fn shl2(self) -> Self;
    /// _mm_blendv_epi8(a, b, mask): b where the mask byte's top bit is set
    fn blendv(a: Self, b: Self, mask: Self) -> Self;
    fn add8(self, b: Self) -> Self;
    fn sub8(self, b: Self) -> Self;
    fn adds_u8(self, b: Self) -> Self;
    fn subs_u8(self, b: Self) -> Self;
    fn cmpeq8(self, b: Self) -> Self;
    fn cmpgt8(self, b: Self) -> Self;
    fn max_i8(self, b: Self) -> Self;
    fn min_i8(self, b: Self) -> Self;
    fn max_u8(self, b: Self) -> Self;
    fn min_u8(self, b: Self) -> Self;
    fn set1_32(x: i32) -> Self;
    /// _mm_cvtsi32_si128: lane 0 (32 bits) = x, the rest zero
    fn cvtsi32(x: i32) -> Self;
    fn setr32(a: i32, b: i32, c: i32, d: i32) -> Self;
    unsafe fn i8x4_to_i32x4(p: *const i8) -> Self;
    fn add32(self, b: Self) -> Self;
    fn sub32(self, b: Self) -> Self;
    fn cmpgt32(self, b: Self) -> Self;
    fn max32(self, b: Self) -> Self;
    fn set1_16(x: i16) -> Self;
    fn max16(self, b: Self) -> Self;
    fn adds16(self, b: Self) -> Self;
    fn subs_u16(self, b: Self) -> Self;
    fn hmax_u8(self) -> i32;
    fn hmax_i16(self) -> i32;
    /// every byte of a <= the one of b (unsigned)
    fn le_u8(a: Self, b: Self) -> bool;
    /// every i16 of a <= the one of b (signed)
    fn le_i16(a: Self, b: Self) -> bool;
}

/// The scalar reference (the fallback where neither NEON nor SSE4.1 is there).
#[derive(Clone, Copy)]
#[allow(dead_code)]
pub struct Scalar(pub [u8; 16]);

#[allow(dead_code)]
impl Scalar {
    #[inline(always)]
    fn map2(self, b: Self, f: impl Fn(u8, u8) -> u8) -> Self {
        let mut r = [0u8; 16];
        for i in 0..16 {
            r[i] = f(self.0[i], b.0[i]);
        }
        Scalar(r)
    }
    #[inline(always)]
    fn i32s(self) -> [i32; 4] {
        let mut r = [0i32; 4];
        for (i, x) in r.iter_mut().enumerate() {
            *x = i32::from_le_bytes(self.0[i * 4..i * 4 + 4].try_into().unwrap());
        }
        r
    }
    #[inline(always)]
    fn from_i32s(v: [i32; 4]) -> Self {
        let mut r = [0u8; 16];
        for i in 0..4 {
            r[i * 4..i * 4 + 4].copy_from_slice(&v[i].to_le_bytes());
        }
        Scalar(r)
    }
    #[inline(always)]
    fn i16s(self) -> [i16; 8] {
        let mut r = [0i16; 8];
        for (i, x) in r.iter_mut().enumerate() {
            *x = i16::from_le_bytes(self.0[i * 2..i * 2 + 2].try_into().unwrap());
        }
        r
    }
    #[inline(always)]
    fn from_i16s(v: [i16; 8]) -> Self {
        let mut r = [0u8; 16];
        for i in 0..8 {
            r[i * 2..i * 2 + 2].copy_from_slice(&v[i].to_le_bytes());
        }
        Scalar(r)
    }
    #[inline(always)]
    fn map32(self, b: Self, f: impl Fn(i32, i32) -> i32) -> Self {
        let (x, y) = (self.i32s(), b.i32s());
        Scalar::from_i32s([f(x[0], y[0]), f(x[1], y[1]), f(x[2], y[2]), f(x[3], y[3])])
    }
    #[inline(always)]
    fn map16(self, b: Self, f: impl Fn(i16, i16) -> i16) -> Self {
        let (x, y) = (self.i16s(), b.i16s());
        let mut r = [0i16; 8];
        for i in 0..8 {
            r[i] = f(x[i], y[i]);
        }
        Scalar::from_i16s(r)
    }
}

#[allow(dead_code)]
impl V for Scalar {
    #[inline(always)]
    unsafe fn load(p: *const u8) -> Self {
        // SAFETY: the caller gives 16 readable bytes.
        Scalar(unsafe { std::ptr::read_unaligned(p as *const [u8; 16]) })
    }
    #[inline(always)]
    unsafe fn store(self, p: *mut u8) {
        // SAFETY: the caller gives 16 writable bytes.
        unsafe { std::ptr::write_unaligned(p as *mut [u8; 16], self.0) }
    }
    #[inline(always)]
    fn set1(x: i8) -> Self {
        Scalar([x as u8; 16])
    }
    #[inline(always)]
    fn zero() -> Self {
        Scalar([0; 16])
    }
    #[inline(always)]
    fn or(self, b: Self) -> Self {
        self.map2(b, |x, y| x | y)
    }
    #[inline(always)]
    fn and(self, b: Self) -> Self {
        self.map2(b, |x, y| x & y)
    }
    #[inline(always)]
    fn andnot(self, b: Self) -> Self {
        self.map2(b, |x, y| !x & y)
    }
    #[inline(always)]
    fn shl1(self) -> Self {
        let mut r = [0u8; 16];
        r[1..16].copy_from_slice(&self.0[0..15]);
        Scalar(r)
    }
    #[inline(always)]
    fn shr15(self) -> Self {
        let mut r = [0u8; 16];
        r[0] = self.0[15];
        Scalar(r)
    }
    #[inline(always)]
    fn shl2(self) -> Self {
        let mut r = [0u8; 16];
        r[2..16].copy_from_slice(&self.0[0..14]);
        Scalar(r)
    }
    #[inline(always)]
    fn blendv(a: Self, b: Self, mask: Self) -> Self {
        let mut r = [0u8; 16];
        for i in 0..16 {
            r[i] = if mask.0[i] & 0x80 != 0 { b.0[i] } else { a.0[i] };
        }
        Scalar(r)
    }
    #[inline(always)]
    fn add8(self, b: Self) -> Self {
        self.map2(b, |x, y| x.wrapping_add(y))
    }
    #[inline(always)]
    fn sub8(self, b: Self) -> Self {
        self.map2(b, |x, y| x.wrapping_sub(y))
    }
    #[inline(always)]
    fn adds_u8(self, b: Self) -> Self {
        self.map2(b, |x, y| x.saturating_add(y))
    }
    #[inline(always)]
    fn subs_u8(self, b: Self) -> Self {
        self.map2(b, |x, y| x.saturating_sub(y))
    }
    #[inline(always)]
    fn cmpeq8(self, b: Self) -> Self {
        self.map2(b, |x, y| if x == y { 0xff } else { 0 })
    }
    #[inline(always)]
    fn cmpgt8(self, b: Self) -> Self {
        self.map2(b, |x, y| if (x as i8) > (y as i8) { 0xff } else { 0 })
    }
    #[inline(always)]
    fn max_i8(self, b: Self) -> Self {
        self.map2(b, |x, y| (x as i8).max(y as i8) as u8)
    }
    #[inline(always)]
    fn min_i8(self, b: Self) -> Self {
        self.map2(b, |x, y| (x as i8).min(y as i8) as u8)
    }
    #[inline(always)]
    fn max_u8(self, b: Self) -> Self {
        self.map2(b, |x, y| x.max(y))
    }
    #[inline(always)]
    fn min_u8(self, b: Self) -> Self {
        self.map2(b, |x, y| x.min(y))
    }
    #[inline(always)]
    fn set1_32(x: i32) -> Self {
        Scalar::from_i32s([x; 4])
    }
    #[inline(always)]
    fn cvtsi32(x: i32) -> Self {
        Scalar::from_i32s([x, 0, 0, 0])
    }
    #[inline(always)]
    fn setr32(a: i32, b: i32, c: i32, d: i32) -> Self {
        Scalar::from_i32s([a, b, c, d])
    }
    #[inline(always)]
    unsafe fn i8x4_to_i32x4(p: *const i8) -> Self {
        // SAFETY: 4 readable bytes.
        unsafe { Scalar::from_i32s([*p as i32, *p.add(1) as i32, *p.add(2) as i32, *p.add(3) as i32]) }
    }
    #[inline(always)]
    fn add32(self, b: Self) -> Self {
        self.map32(b, |x, y| x.wrapping_add(y))
    }
    #[inline(always)]
    fn sub32(self, b: Self) -> Self {
        self.map32(b, |x, y| x.wrapping_sub(y))
    }
    #[inline(always)]
    fn cmpgt32(self, b: Self) -> Self {
        self.map32(b, |x, y| if x > y { -1 } else { 0 })
    }
    #[inline(always)]
    fn max32(self, b: Self) -> Self {
        self.map32(b, |x, y| x.max(y))
    }
    #[inline(always)]
    fn set1_16(x: i16) -> Self {
        Scalar::from_i16s([x; 8])
    }
    #[inline(always)]
    fn max16(self, b: Self) -> Self {
        self.map16(b, |x, y| x.max(y))
    }
    #[inline(always)]
    fn adds16(self, b: Self) -> Self {
        self.map16(b, |x, y| x.saturating_add(y))
    }
    #[inline(always)]
    fn subs_u16(self, b: Self) -> Self {
        self.map16(b, |x, y| (x as u16).saturating_sub(y as u16) as i16)
    }
    #[inline(always)]
    fn hmax_u8(self) -> i32 {
        *self.0.iter().max().unwrap() as i32
    }
    #[inline(always)]
    fn hmax_i16(self) -> i32 {
        *self.i16s().iter().max().unwrap() as i32
    }
    #[inline(always)]
    fn le_u8(a: Self, b: Self) -> bool {
        (0..16).all(|i| a.0[i] <= b.0[i])
    }
    #[inline(always)]
    fn le_i16(a: Self, b: Self) -> bool {
        let (x, y) = (a.i16s(), b.i16s());
        (0..8).all(|i| x[i] <= y[i])
    }
}

#[cfg(target_arch = "aarch64")]
pub mod neon {
    use super::V;
    use std::arch::aarch64::*;

    #[derive(Clone, Copy)]
    pub struct Neon(pub uint8x16_t);

    // SAFETY (for every method): NEON is part of the aarch64 baseline.
    impl V for Neon {
        #[inline(always)]
        unsafe fn load(p: *const u8) -> Self {
            Neon(unsafe { vld1q_u8(p) })
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut u8) {
            unsafe { vst1q_u8(p, self.0) }
        }
        #[inline(always)]
        fn set1(x: i8) -> Self {
            Neon(unsafe { vdupq_n_u8(x as u8) })
        }
        #[inline(always)]
        fn zero() -> Self {
            Neon(unsafe { vdupq_n_u8(0) })
        }
        #[inline(always)]
        fn or(self, b: Self) -> Self {
            Neon(unsafe { vorrq_u8(self.0, b.0) })
        }
        #[inline(always)]
        fn and(self, b: Self) -> Self {
            Neon(unsafe { vandq_u8(self.0, b.0) })
        }
        #[inline(always)]
        fn andnot(self, b: Self) -> Self {
            Neon(unsafe { vbicq_u8(b.0, self.0) })
        }
        #[inline(always)]
        fn shl1(self) -> Self {
            Neon(unsafe { vextq_u8::<15>(vdupq_n_u8(0), self.0) })
        }
        #[inline(always)]
        fn shr15(self) -> Self {
            Neon(unsafe { vextq_u8::<15>(self.0, vdupq_n_u8(0)) })
        }
        #[inline(always)]
        fn shl2(self) -> Self {
            Neon(unsafe { vextq_u8::<14>(vdupq_n_u8(0), self.0) })
        }
        #[inline(always)]
        fn blendv(a: Self, b: Self, mask: Self) -> Self {
            Neon(unsafe { vbslq_u8(vreinterpretq_u8_s8(vshrq_n_s8::<7>(vreinterpretq_s8_u8(mask.0))), b.0, a.0) })
        }
        #[inline(always)]
        fn add8(self, b: Self) -> Self {
            Neon(unsafe { vaddq_u8(self.0, b.0) })
        }
        #[inline(always)]
        fn sub8(self, b: Self) -> Self {
            Neon(unsafe { vsubq_u8(self.0, b.0) })
        }
        #[inline(always)]
        fn adds_u8(self, b: Self) -> Self {
            Neon(unsafe { vqaddq_u8(self.0, b.0) })
        }
        #[inline(always)]
        fn subs_u8(self, b: Self) -> Self {
            Neon(unsafe { vqsubq_u8(self.0, b.0) })
        }
        #[inline(always)]
        fn cmpeq8(self, b: Self) -> Self {
            Neon(unsafe { vceqq_u8(self.0, b.0) })
        }
        #[inline(always)]
        fn cmpgt8(self, b: Self) -> Self {
            Neon(unsafe { vcgtq_s8(vreinterpretq_s8_u8(self.0), vreinterpretq_s8_u8(b.0)) })
        }
        #[inline(always)]
        fn max_i8(self, b: Self) -> Self {
            Neon(unsafe { vreinterpretq_u8_s8(vmaxq_s8(vreinterpretq_s8_u8(self.0), vreinterpretq_s8_u8(b.0))) })
        }
        #[inline(always)]
        fn min_i8(self, b: Self) -> Self {
            Neon(unsafe { vreinterpretq_u8_s8(vminq_s8(vreinterpretq_s8_u8(self.0), vreinterpretq_s8_u8(b.0))) })
        }
        #[inline(always)]
        fn max_u8(self, b: Self) -> Self {
            Neon(unsafe { vmaxq_u8(self.0, b.0) })
        }
        #[inline(always)]
        fn min_u8(self, b: Self) -> Self {
            Neon(unsafe { vminq_u8(self.0, b.0) })
        }
        #[inline(always)]
        fn set1_32(x: i32) -> Self {
            Neon(unsafe { vreinterpretq_u8_s32(vdupq_n_s32(x)) })
        }
        #[inline(always)]
        fn cvtsi32(x: i32) -> Self {
            Neon(unsafe { vreinterpretq_u8_s32(vsetq_lane_s32::<0>(x, vdupq_n_s32(0))) })
        }
        #[inline(always)]
        fn setr32(a: i32, b: i32, c: i32, d: i32) -> Self {
            let x = [a, b, c, d];
            Neon(unsafe { vld1q_u8(x.as_ptr() as *const u8) })
        }
        #[inline(always)]
        unsafe fn i8x4_to_i32x4(p: *const i8) -> Self {
            unsafe {
                let v = std::ptr::read_unaligned(p as *const u32) as u64;
                Neon(vreinterpretq_u8_s32(vmovl_s16(vget_low_s16(vmovl_s8(vcreate_s8(v))))))
            }
        }
        #[inline(always)]
        fn add32(self, b: Self) -> Self {
            Neon(unsafe { vreinterpretq_u8_s32(vaddq_s32(vreinterpretq_s32_u8(self.0), vreinterpretq_s32_u8(b.0))) })
        }
        #[inline(always)]
        fn sub32(self, b: Self) -> Self {
            Neon(unsafe { vreinterpretq_u8_s32(vsubq_s32(vreinterpretq_s32_u8(self.0), vreinterpretq_s32_u8(b.0))) })
        }
        #[inline(always)]
        fn cmpgt32(self, b: Self) -> Self {
            Neon(unsafe { vreinterpretq_u8_u32(vcgtq_s32(vreinterpretq_s32_u8(self.0), vreinterpretq_s32_u8(b.0))) })
        }
        #[inline(always)]
        fn max32(self, b: Self) -> Self {
            Neon(unsafe { vreinterpretq_u8_s32(vmaxq_s32(vreinterpretq_s32_u8(self.0), vreinterpretq_s32_u8(b.0))) })
        }
        #[inline(always)]
        fn set1_16(x: i16) -> Self {
            Neon(unsafe { vreinterpretq_u8_s16(vdupq_n_s16(x)) })
        }
        #[inline(always)]
        fn max16(self, b: Self) -> Self {
            Neon(unsafe { vreinterpretq_u8_s16(vmaxq_s16(vreinterpretq_s16_u8(self.0), vreinterpretq_s16_u8(b.0))) })
        }
        #[inline(always)]
        fn adds16(self, b: Self) -> Self {
            Neon(unsafe { vreinterpretq_u8_s16(vqaddq_s16(vreinterpretq_s16_u8(self.0), vreinterpretq_s16_u8(b.0))) })
        }
        #[inline(always)]
        fn subs_u16(self, b: Self) -> Self {
            Neon(unsafe { vreinterpretq_u8_u16(vqsubq_u16(vreinterpretq_u16_u8(self.0), vreinterpretq_u16_u8(b.0))) })
        }
        #[inline(always)]
        fn hmax_u8(self) -> i32 {
            unsafe { vmaxvq_u8(self.0) as i32 }
        }
        #[inline(always)]
        fn hmax_i16(self) -> i32 {
            unsafe { vmaxvq_s16(vreinterpretq_s16_u8(self.0)) as i32 }
        }
        #[inline(always)]
        fn le_u8(a: Self, b: Self) -> bool {
            unsafe { vmaxvq_u8(vqsubq_u8(a.0, b.0)) == 0 }
        }
        #[inline(always)]
        fn le_i16(a: Self, b: Self) -> bool {
            unsafe { vmaxvq_u16(vcgtq_s16(vreinterpretq_s16_u8(a.0), vreinterpretq_s16_u8(b.0))) == 0 }
        }
    }
}

#[cfg(target_arch = "x86_64")]
pub mod sse {
    use super::V;
    use std::arch::x86_64::*;

    /// SSE4.1 (used only after runtime detection: the kernels that take it are compiled with the feature).
    #[derive(Clone, Copy)]
    pub struct Sse(pub __m128i);

    // SAFETY (for every method): SSE2 is part of the x86-64 baseline; the SSE4.1 operations run only inside
    // functions compiled with that feature, entered after is_x86_feature_detected!("sse4.1").
    impl V for Sse {
        #[inline(always)]
        unsafe fn load(p: *const u8) -> Self {
            Sse(unsafe { _mm_loadu_si128(p as *const __m128i) })
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut u8) {
            unsafe { _mm_storeu_si128(p as *mut __m128i, self.0) }
        }
        #[inline(always)]
        fn set1(x: i8) -> Self {
            Sse(unsafe { _mm_set1_epi8(x) })
        }
        #[inline(always)]
        fn zero() -> Self {
            Sse(unsafe { _mm_setzero_si128() })
        }
        #[inline(always)]
        fn or(self, b: Self) -> Self {
            Sse(unsafe { _mm_or_si128(self.0, b.0) })
        }
        #[inline(always)]
        fn and(self, b: Self) -> Self {
            Sse(unsafe { _mm_and_si128(self.0, b.0) })
        }
        #[inline(always)]
        fn andnot(self, b: Self) -> Self {
            Sse(unsafe { _mm_andnot_si128(self.0, b.0) })
        }
        #[inline(always)]
        fn shl1(self) -> Self {
            Sse(unsafe { _mm_slli_si128::<1>(self.0) })
        }
        #[inline(always)]
        fn shr15(self) -> Self {
            Sse(unsafe { _mm_srli_si128::<15>(self.0) })
        }
        #[inline(always)]
        fn shl2(self) -> Self {
            Sse(unsafe { _mm_slli_si128::<2>(self.0) })
        }
        #[inline(always)]
        fn blendv(a: Self, b: Self, mask: Self) -> Self {
            Sse(unsafe { _mm_blendv_epi8(a.0, b.0, mask.0) })
        }
        #[inline(always)]
        fn add8(self, b: Self) -> Self {
            Sse(unsafe { _mm_add_epi8(self.0, b.0) })
        }
        #[inline(always)]
        fn sub8(self, b: Self) -> Self {
            Sse(unsafe { _mm_sub_epi8(self.0, b.0) })
        }
        #[inline(always)]
        fn adds_u8(self, b: Self) -> Self {
            Sse(unsafe { _mm_adds_epu8(self.0, b.0) })
        }
        #[inline(always)]
        fn subs_u8(self, b: Self) -> Self {
            Sse(unsafe { _mm_subs_epu8(self.0, b.0) })
        }
        #[inline(always)]
        fn cmpeq8(self, b: Self) -> Self {
            Sse(unsafe { _mm_cmpeq_epi8(self.0, b.0) })
        }
        #[inline(always)]
        fn cmpgt8(self, b: Self) -> Self {
            Sse(unsafe { _mm_cmpgt_epi8(self.0, b.0) })
        }
        #[inline(always)]
        fn max_i8(self, b: Self) -> Self {
            Sse(unsafe { _mm_max_epi8(self.0, b.0) })
        }
        #[inline(always)]
        fn min_i8(self, b: Self) -> Self {
            Sse(unsafe { _mm_min_epi8(self.0, b.0) })
        }
        #[inline(always)]
        fn max_u8(self, b: Self) -> Self {
            Sse(unsafe { _mm_max_epu8(self.0, b.0) })
        }
        #[inline(always)]
        fn min_u8(self, b: Self) -> Self {
            Sse(unsafe { _mm_min_epu8(self.0, b.0) })
        }
        #[inline(always)]
        fn set1_32(x: i32) -> Self {
            Sse(unsafe { _mm_set1_epi32(x) })
        }
        #[inline(always)]
        fn cvtsi32(x: i32) -> Self {
            Sse(unsafe { _mm_cvtsi32_si128(x) })
        }
        #[inline(always)]
        fn setr32(a: i32, b: i32, c: i32, d: i32) -> Self {
            Sse(unsafe { _mm_setr_epi32(a, b, c, d) })
        }
        #[inline(always)]
        unsafe fn i8x4_to_i32x4(p: *const i8) -> Self {
            unsafe { Sse(_mm_cvtepi8_epi32(_mm_cvtsi32_si128(std::ptr::read_unaligned(p as *const i32)))) }
        }
        #[inline(always)]
        fn add32(self, b: Self) -> Self {
            Sse(unsafe { _mm_add_epi32(self.0, b.0) })
        }
        #[inline(always)]
        fn sub32(self, b: Self) -> Self {
            Sse(unsafe { _mm_sub_epi32(self.0, b.0) })
        }
        #[inline(always)]
        fn cmpgt32(self, b: Self) -> Self {
            Sse(unsafe { _mm_cmpgt_epi32(self.0, b.0) })
        }
        #[inline(always)]
        fn max32(self, b: Self) -> Self {
            Sse(unsafe { _mm_max_epi32(self.0, b.0) })
        }
        #[inline(always)]
        fn set1_16(x: i16) -> Self {
            Sse(unsafe { _mm_set1_epi16(x) })
        }
        #[inline(always)]
        fn max16(self, b: Self) -> Self {
            Sse(unsafe { _mm_max_epi16(self.0, b.0) })
        }
        #[inline(always)]
        fn adds16(self, b: Self) -> Self {
            Sse(unsafe { _mm_adds_epi16(self.0, b.0) })
        }
        #[inline(always)]
        fn subs_u16(self, b: Self) -> Self {
            Sse(unsafe { _mm_subs_epu16(self.0, b.0) })
        }
        #[inline(always)]
        fn hmax_u8(self) -> i32 {
            unsafe {
                let mut x = self.0;
                x = _mm_max_epu8(x, _mm_srli_si128::<8>(x));
                x = _mm_max_epu8(x, _mm_srli_si128::<4>(x));
                x = _mm_max_epu8(x, _mm_srli_si128::<2>(x));
                x = _mm_max_epu8(x, _mm_srli_si128::<1>(x));
                _mm_extract_epi16::<0>(x) & 0xff
            }
        }
        #[inline(always)]
        fn hmax_i16(self) -> i32 {
            unsafe {
                let mut x = self.0;
                x = _mm_max_epi16(x, _mm_srli_si128::<8>(x));
                x = _mm_max_epi16(x, _mm_srli_si128::<4>(x));
                x = _mm_max_epi16(x, _mm_srli_si128::<2>(x));
                _mm_extract_epi16::<0>(x) as i16 as i32
            }
        }
        #[inline(always)]
        fn le_u8(a: Self, b: Self) -> bool {
            unsafe { _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_subs_epu8(a.0, b.0), _mm_setzero_si128())) == 0xffff }
        }
        #[inline(always)]
        fn le_i16(a: Self, b: Self) -> bool {
            unsafe { _mm_movemask_epi8(_mm_cmpgt_epi16(a.0, b.0)) == 0 }
        }
    }
}
