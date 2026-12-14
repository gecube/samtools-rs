//! htscodecs rANS_static32x16pr_neon.c: the NEON decoders htslib picks for rANS Nx16 with 32 states on arm64
//! (`rans_uncompress_O0_32x16_neon`, `rans_uncompress_O1_32x16_neon`). The 32 states are updated four to a vector and
//! renormalised without branches: the lanes below RANS_BYTE_L take the next 16-bit words of the input, put in place
//! by a byte shuffle (`vqtbl1_u8` with the C's `idx`/`idx2` tables). The table lookups stay scalar, as in the C (NEON
//! has no gather).
//!
//! Like the C, the order-0 decoder reads zeros past the end of its input (the `overflow` buffer) and fills the last
//! out_sz % 32 bytes from the states' final symbols; the order-1 one stops its vector loop 64 bytes before the end and
//! finishes with the scalar code (rans.rs). On valid data both give what the scalar decoders give.

use std::arch::aarch64::*;

/// `idx`: for the lanes of one vector needing a word (lane k <-> bit 8 >> k), the byte pairs of the words in order;
/// 99 (out of range) gives zero.
const fn idx_table() -> [[u8; 8]; 16] {
    let mut t = [[99u8; 8]; 16];
    let mut m = 0;
    while m < 16 {
        let mut j = 0u8;
        let mut k = 0;
        while k < 4 {
            if m & (8 >> k) != 0 {
                t[m][2 * k] = 2 * j;
                t[m][2 * k + 1] = 2 * j + 1;
                j += 1;
            }
            k += 1;
        }
        m += 1;
    }
    t
}

/// `idx2`: the second vector's shuffle, its words following those the first vector (the high nibble) took.
const fn idx2_table() -> [[u8; 8]; 256] {
    let mut t = [[99u8; 8]; 256];
    let mut m = 0;
    while m < 256 {
        let hi = m >> 4;
        let lo = m & 15;
        let mut j = 2 * ((hi & 1) + ((hi >> 1) & 1) + ((hi >> 2) & 1) + ((hi >> 3) & 1)) as u8;
        let mut k = 0;
        while k < 4 {
            if lo & (8 >> k) != 0 {
                t[m][2 * k] = j;
                t[m][2 * k + 1] = j + 1;
                j += 2;
            }
            k += 1;
        }
        m += 1;
    }
    t
}

static IDX: [[u8; 8]; 16] = idx_table();
static IDX2: [[u8; 8]; 256] = idx2_table();

const RANS_BYTE_L: u32 = 1 << 15;

/// Renormalises the four vectors of 16 states (lanes below RANS_BYTE_L take the next words at `*p`).
///
/// SAFETY: base + *p .. base + *p + 32 must be readable.
#[inline(always)]
unsafe fn renorm16(rv: [uint32x4_t; 4], base: *const u8, p: &mut usize) -> [uint32x4_t; 4] {
    unsafe {
        let lv = vdupq_n_u32(RANS_BYTE_L);
        let bit: uint32x4_t = vld1q_u32([8u32, 4, 2, 1].as_ptr());
        let lt = [vcltq_u32(rv[0], lv), vcltq_u32(rv[1], lv), vcltq_u32(rv[2], lv), vcltq_u32(rv[3], lv)];
        let im = [
            vaddvq_u32(vandq_u32(lt[0], bit)) as usize,
            vaddvq_u32(vandq_u32(lt[1], bit)) as usize,
            vaddvq_u32(vandq_u32(lt[2], bit)) as usize,
            vaddvq_u32(vandq_u32(lt[3], bit)) as usize,
        ];
        let n12 = vld1q_u8(base.add(*p));
        *p += 2 * (im[0].count_ones() + im[1].count_ones()) as usize;
        let n34 = vld1q_u8(base.add(*p));
        *p += 2 * (im[2].count_ones() + im[3].count_ones()) as usize;
        let w = [
            vreinterpret_u16_u8(vqtbl1_u8(n12, vld1_u8(IDX[im[0]].as_ptr()))),
            vreinterpret_u16_u8(vqtbl1_u8(n12, vld1_u8(IDX2[(im[0] << 4) | im[1]].as_ptr()))),
            vreinterpret_u16_u8(vqtbl1_u8(n34, vld1_u8(IDX[im[2]].as_ptr()))),
            vreinterpret_u16_u8(vqtbl1_u8(n34, vld1_u8(IDX2[(im[2] << 4) | im[3]].as_ptr()))),
        ];
        let mut out = rv;
        for i in 0..4 {
            let sl = vaddw_u16(vshlq_n_u32::<16>(rv[i]), w[i]);
            out[i] = vbslq_u32(lt[i], sl, rv[i]);
        }
        out
    }
}

/// rans_uncompress_O0_32x16_neon's decoding loop. `s3[m]` = (freq & 0xfff) << 20 | bias << 8 | symbol; `r` the 32
/// states, `inp[cp..]` the renormalisation words. Writes all out_sz bytes of `out`.
pub fn o0_x32(inp: &[u8], cp: usize, s3: &[u32; 4096], r: &mut [u32; 32], out: &mut [u8]) {
    let out_sz = out.len();
    let out_end = out_sz & !31;
    let mask = 4095u32;
    // The C copies the input's last bytes into a zeroed buffer of 128 once fewer than 64 remain.
    let mut overflow = [0u8; 128];
    let mut in_ovf = false;
    let mut end = inp.len();
    let mut sp = cp;
    // SAFETY: lookups index s3 with 12-bit values; the loads read 32 bytes at sp, which stays at least 64 below `end`
    // in the input, or inside the 128-byte overflow buffer (at most 64 bytes are taken per round); out[i..i + 32] is
    // in bounds for i < out_end.
    unsafe {
        let maskv = vdupq_n_u32(mask);
        let mut i = 0;
        while i < out_end {
            let mut sv = [vdupq_n_u32(0); 8];
            for (v, s) in sv.iter_mut().enumerate() {
                let z = 4 * v;
                let a = [
                    *s3.get_unchecked((r[z] & mask) as usize),
                    *s3.get_unchecked((r[z + 1] & mask) as usize),
                    *s3.get_unchecked((r[z + 2] & mask) as usize),
                    *s3.get_unchecked((r[z + 3] & mask) as usize),
                ];
                *s = vld1q_u32(a.as_ptr());
            }
            let mut rv = [vdupq_n_u32(0); 8];
            for v in 0..8 {
                let f = vshrq_n_u32::<20>(sv[v]);
                let b = vandq_u32(vshrq_n_u32::<8>(sv[v]), maskv);
                let x = vshrq_n_u32::<12>(vld1q_u32(r.as_ptr().add(4 * v)));
                rv[v] = vmlaq_u32(b, f, x);
            }
            // memmove(overflow, sp, cp_end - sp): the first time from the input into the zeroed buffer, then within it
            // (its tail keeping what it held).
            if end - sp < 64 {
                let n = end - sp;
                if in_ovf {
                    overflow.copy_within(sp..sp + n, 0);
                } else {
                    overflow[..n].copy_from_slice(&inp[sp..sp + n]);
                    in_ovf = true;
                }
                sp = 0;
                end = overflow.len();
            }
            let buf = if in_ovf { overflow.as_ptr() } else { inp.as_ptr() };
            let a = renorm16([rv[0], rv[1], rv[2], rv[3]], buf, &mut sp);
            let b = renorm16([rv[4], rv[5], rv[6], rv[7]], buf, &mut sp);
            for v in 0..4 {
                vst1q_u32(r.as_mut_ptr().add(4 * v), a[v]);
                vst1q_u32(r.as_mut_ptr().add(16 + 4 * v), b[v]);
            }
            let p12 = vmovn_u16(vcombine_u16(vmovn_u32(sv[0]), vmovn_u32(sv[1])));
            let p34 = vmovn_u16(vcombine_u16(vmovn_u32(sv[2]), vmovn_u32(sv[3])));
            let p56 = vmovn_u16(vcombine_u16(vmovn_u32(sv[4]), vmovn_u32(sv[5])));
            let p78 = vmovn_u16(vcombine_u16(vmovn_u32(sv[6]), vmovn_u32(sv[7])));
            vst1q_u8(out.as_mut_ptr().add(i), vcombine_u8(p12, p34));
            vst1q_u8(out.as_mut_ptr().add(i + 16), vcombine_u8(p56, p78));
            i += 32;
        }
    }
    for z in (0..out_sz & 31).rev() {
        out[out_end + z] = s3[(r[z] & mask) as usize] as u8;
    }
}

/// rans_uncompress_O1_32x16_neon's vector loop: rounds of 32 symbols, state z writing out[z * isz + k], while more
/// than 64 input bytes remain and k < isz. As in the C, the tables have a row per context: `sfb[ctx * 4096 + m]` is
/// the symbol for slot m, `fb[ctx * 256 + c]` its freq << 16 | start (rows of contexts without a table are zero).
/// The contexts start at 0. Returns the rounds done (the caller's scalar loop finishes, taking each state's context
/// from what it wrote last).
///
/// SAFETY: `out` must be valid for writes of 32 * isz bytes; sfb must hold 256 * 4096 entries and fb 256 * 256.
#[allow(clippy::too_many_arguments)]
pub unsafe fn o1_x32(inp: &[u8], cp: &mut usize, r: &mut [u32; 32], out: *mut u8, isz: usize, sfb: &[u8], fb: &[u32], shift: u32) -> usize {
    assert!(sfb.len() >= 256 * 4096 && fb.len() >= 256 * 256);
    unsafe { if shift == 12 { o1_loop::<12>(inp, cp, r, out, isz, sfb, fb) } else { o1_loop::<10>(inp, cp, r, out, isz, sfb, fb) } }
}

#[inline(always)]
unsafe fn o1_loop<const SHIFT: i32>(inp: &[u8], cp: &mut usize, r: &mut [u32; 32], out: *mut u8, isz: usize, sfb: &[u8], fb: &[u32]) -> usize {
    let mask = (1u32 << SHIFT) - 1;
    let mut l = [0usize; 32];
    let base = inp.as_ptr();
    let mut p = *cp;
    let mut k = 0;
    // SAFETY: l[z] < 256 and m < 1 << SHIFT <= 4096 index sfb, l[z] * 256 + c (c < 256) fb; z * isz + k < 32 * isz;
    // a round starts with more than 64 bytes left and takes at most 64, and each load reads 16 bytes at most 48 past
    // the round's start.
    unsafe {
        let maskv = vdupq_n_u32(mask);
        let lo16 = vdupq_n_u32(0xffff);
        while k < isz && inp.len() - p > 64 {
            for z0 in [0usize, 16] {
                let mut f32 = [0u32; 16];
                for i in 0..16 {
                    let z = z0 + i;
                    let m = (r[z] & mask) as usize;
                    let c = *sfb.get_unchecked((l[z] << 12) + m) as usize;
                    f32[i] = *fb.get_unchecked((l[z] << 8) + c);
                    *out.add(z * isz + k) = c as u8;
                    l[z] = c;
                }
                let mut rv = [vdupq_n_u32(0); 4];
                for v in 0..4 {
                    let x = vld1q_u32(r.as_ptr().add(z0 + 4 * v));
                    let s = vld1q_u32(f32.as_ptr().add(4 * v));
                    let f = vshrq_n_u32::<16>(s);
                    let b = vsubq_u32(vandq_u32(x, maskv), vandq_u32(s, lo16));
                    rv[v] = vmlaq_u32(b, f, vshlq_u32(x, vdupq_n_s32(-SHIFT)));
                }
                let rv = renorm16(rv, base, &mut p);
                for v in 0..4 {
                    vst1q_u32(r.as_mut_ptr().add(z0 + 4 * v), rv[v]);
                }
            }
            k += 1;
        }
    }
    *cp = p;
    k
}

#[cfg(test)]
mod tests {
    //! The NEON decoders against the scalar ones: random data put through a small rANS Nx16 encoder (32 states,
    //! order 0 and order 1 at both shifts), and every rANS Nx16 and name-tokeniser block of the corpus CRAMs
    //! (hts-conformance, found through HTS_CONFORMANCE or ~/src/hts-conformance; skipped when absent).

    use super::super::rans::{nx16_decode, nx16_decode_scalar};

    fn rng(s: &mut u64) -> u64 {
        *s ^= *s << 13;
        *s ^= *s >> 7;
        *s ^= *s << 17;
        *s
    }

    /// var_put_u32: 7-bit groups, most significant first.
    fn put_var(out: &mut Vec<u8>, v: u32) {
        let mut g = vec![(v & 127) as u8];
        let mut v = v >> 7;
        while v != 0 {
            g.push((v & 127) as u8 | 128);
            v >>= 7;
        }
        out.extend(g.iter().rev());
    }

    /// encode_alphabet
    fn put_alphabet(out: &mut Vec<u8>, f: &[u32; 256]) {
        let mut rle = 0usize;
        for j in 0..256 {
            if f[j] == 0 {
                continue;
            }
            if rle > 0 {
                rle -= 1;
                continue;
            }
            out.push(j as u8);
            if j > 0 && f[j - 1] != 0 {
                let mut k = j + 1;
                while k < 256 && f[k] != 0 {
                    k += 1;
                }
                rle = k - (j + 1);
                out.push(rle as u8);
            }
        }
        out.push(0);
    }

    /// Counts scaled to sum to `tot`, every present symbol at least 1.
    fn normalise(c: &[u32; 256], tot: u32) -> [u32; 256] {
        let sum: u64 = c.iter().map(|&x| x as u64).sum();
        let mut f = [0u32; 256];
        if sum == 0 {
            return f;
        }
        let mut t = 0u32;
        let mut big = 0;
        for j in 0..256 {
            if c[j] != 0 {
                f[j] = ((c[j] as u64 * tot as u64 / sum) as u32).max(1);
                t += f[j];
                if f[j] > f[big] {
                    big = j;
                }
            }
        }
        // Adjust the most frequent symbol (keeping the rest at least 1).
        while t > tot {
            let j = (0..256).filter(|&j| f[j] > 1).max_by_key(|&j| f[j]).unwrap();
            f[j] -= 1;
            t -= 1;
        }
        f[big] += tot - t;
        f
    }

    fn starts(f: &[u32; 256]) -> [u32; 256] {
        let mut s = [0u32; 256];
        let mut x = 0;
        for j in 0..256 {
            s[j] = x;
            x += f[j];
        }
        s
    }

    /// RansEncPutSymbol (16-bit renormalisation): words go to `w` in encoding order (the decoder reads them reversed).
    fn put(x: &mut u32, w: &mut Vec<u16>, start: u32, freq: u32, shift: u32) {
        let x_max = (((1u32 << 15) >> shift) << 16) * freq;
        if *x >= x_max {
            w.push(*x as u16);
            *x >>= 16;
        }
        *x = ((*x / freq) << shift) + (*x % freq) + start;
    }

    fn finish(head: Vec<u8>, r: &[u32; 32], w: Vec<u16>) -> Vec<u8> {
        let mut out = head;
        for s in r {
            out.extend_from_slice(&s.to_le_bytes());
        }
        for v in w.iter().rev() {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out
    }

    /// An order-0 rANS Nx16 stream with 32 states (flags X32).
    fn enc_o0(d: &[u8]) -> Vec<u8> {
        let mut c = [0u32; 256];
        for &b in d {
            c[b as usize] += 1;
        }
        let f = normalise(&c, 4096);
        let st = starts(&f);
        let mut head = vec![0x04];
        put_var(&mut head, d.len() as u32);
        put_alphabet(&mut head, &f);
        for j in 0..256 {
            if f[j] != 0 {
                put_var(&mut head, f[j]);
            }
        }
        let mut r = [1u32 << 15; 32];
        let mut w = Vec::new();
        let end = d.len() & !31;
        for i in (end..d.len()).rev() {
            let s = d[i] as usize;
            put(&mut r[i - end], &mut w, st[s], f[s], 12);
        }
        for i in (0..end).rev() {
            let s = d[i] as usize;
            put(&mut r[i & 31], &mut w, st[s], f[s], 12);
        }
        finish(head, &r, w)
    }

    /// An order-1 rANS Nx16 stream with 32 states at `shift` (10 or 12), its table not compressed.
    fn enc_o1(d: &[u8], shift: u32) -> Vec<u8> {
        let n = d.len();
        let isz = n / 32;
        // The decoding order: (state, context, symbol).
        let mut steps = Vec::with_capacity(n);
        let mut l = [0u8; 32];
        for k in 0..isz {
            for z in 0..32 {
                let s = d[z * isz + k];
                steps.push((z, l[z], s));
                l[z] = s;
            }
        }
        for &s in &d[32 * isz..] {
            steps.push((31, l[31], s));
            l[31] = s;
        }
        let mut c = vec![[0u32; 256]; 256];
        let mut f0 = [0u32; 256];
        for &(_, x, s) in &steps {
            c[x as usize][s as usize] += 1;
            f0[x as usize] = 1;
            f0[s as usize] = 1;
        }
        let tot = 1u32 << shift;
        let f: Vec<[u32; 256]> = c.iter().map(|ci| normalise(ci, tot)).collect();
        let st: Vec<[u32; 256]> = f.iter().map(starts).collect();
        let mut head = vec![0x05];
        put_var(&mut head, n as u32);
        head.push((shift << 4) as u8);
        put_alphabet(&mut head, &f0);
        for i in 0..256 {
            if f0[i] == 0 {
                continue;
            }
            let syms: Vec<usize> = (0..256).filter(|&j| f0[j] != 0).collect();
            let mut k = 0;
            while k < syms.len() {
                let v = f[i][syms[k]];
                put_var(&mut head, v);
                k += 1;
                if v == 0 {
                    let mut run = 0;
                    while k < syms.len() && run < 255 && f[i][syms[k]] == 0 {
                        run += 1;
                        k += 1;
                    }
                    head.push(run as u8);
                }
            }
        }
        let mut r = [1u32 << 15; 32];
        let mut w = Vec::new();
        for &(z, x, s) in steps.iter().rev() {
            let (x, s) = (x as usize, s as usize);
            put(&mut r[z], &mut w, st[x][s], f[x][s], shift);
        }
        finish(head, &r, w)
    }

    fn data(s: &mut u64, n: usize) -> Vec<u8> {
        let kind = rng(s) % 4;
        let nsym = 2 + (rng(s) % 60) as u8;
        let mut prev = 0u8;
        (0..n)
            .map(|i| {
                let v = match kind {
                    0 => (rng(s) % nsym as u64) as u8,
                    // skewed, quality-like
                    1 => {
                        let r = rng(s) % 100;
                        if r < 70 { 37 } else if r < 90 { 25 } else { 2 + (rng(s) % 40) as u8 }
                    }
                    // runs that make order 1 matter
                    2 => {
                        if rng(s) % 8 == 0 {
                            prev = (rng(s) % nsym as u64) as u8;
                        }
                        prev
                    }
                    _ => [b'A', b'C', b'G', b'T', b'N'][((i * 7 + (rng(s) % 3) as usize) % 5)],
                };
                if i == 0 && kind != 3 { 1 } else { v }
            })
            .collect()
    }

    #[test]
    fn random_streams() {
        let mut s = 0x9e3779b97f4a7c15u64;
        let mut sizes: Vec<usize> = (0..70).collect();
        sizes.extend([95, 96, 97, 127, 128, 129, 1000, 1023, 4097, 10000, 65536, 100_003, 1 << 20]);
        for &n in &sizes {
            for _ in 0..3 {
                let d = data(&mut s, n);
                if d.iter().all(|&b| b == d[0]) {
                    continue;
                }
                let e = enc_o0(&d);
                assert_eq!(nx16_decode_scalar(&e, None).as_deref(), Some(&d[..]), "o0 scalar n={n}");
                assert_eq!(nx16_decode(&e, None).as_deref(), Some(&d[..]), "o0 neon n={n}");
                for shift in [10, 12] {
                    let e = enc_o1(&d, shift);
                    assert_eq!(nx16_decode_scalar(&e, None).as_deref(), Some(&d[..]), "o1/{shift} scalar n={n}");
                    assert_eq!(nx16_decode(&e, None).as_deref(), Some(&d[..]), "o1/{shift} neon n={n}");
                }
            }
        }
    }

    /// Timing of the rANS Nx16 blocks of a CRAM (BENCH_CRAM), NEON and scalar: cargo test --release bench_blocks
    /// -- --ignored --nocapture
    #[test]
    #[ignore]
    fn bench_blocks() {
        use super::super::io::{Block, Input, RANSPR, ReadCont, read_container, read_sam_header};
        let Ok(path) = std::env::var("BENCH_CRAM") else { return };
        let mut inp = Input::new(crate::hts::open_src(&path).unwrap());
        let mut def = [0u8; 26];
        assert!(inp.read_exact(&mut def));
        let mut fc = 0u64;
        read_sam_header(&mut inp, def[4], def[5], &mut fc).unwrap();
        let (mut empty, mut eof) = (false, 0);
        let mut blocks: Vec<Vec<u8>> = Vec::new();
        while let ReadCont::Ok(c) = read_container(&mut inp, def[4], def[5], &mut empty, &mut eof) {
            for _ in 0..c.num_blocks {
                let Some(b) = Block::read(&mut inp, def[4]) else { break };
                if b.method == RANSPR {
                    blocks.push(b.data);
                }
            }
        }
        let mut kinds: Vec<u8> = blocks.iter().map(|b| b[0]).collect();
        kinds.sort();
        kinds.dedup();
        for order in kinds {
            let sel: Vec<&Vec<u8>> = blocks.iter().filter(|b| b[0] == order).collect();
            let bytes: usize = sel.iter().map(|b| nx16_decode(b, None).map_or(0, |v| v.len())).sum();
            for scalar in [false, true] {
                let t = std::time::Instant::now();
                for b in &sel {
                    let v = if scalar { nx16_decode_scalar(b, None) } else { nx16_decode(b, None) };
                    std::hint::black_box(v);
                }
                let e = t.elapsed().as_secs_f64();
                eprintln!("flags {order:#04x} {}: {} blocks, {:.1} MB in {:.3} s, {:.0} MB/s", if scalar { "scalar" } else { "neon" }, sel.len(), bytes as f64 / 1e6, e, bytes as f64 / 1e6 / e);
            }
        }
    }

    #[test]
    fn corpus_blocks() {
        use super::super::io::{Block, Input, RANSPR, ReadCont, TOK3, read_container, read_sam_header};
        let root = std::env::var("HTS_CONFORMANCE").unwrap_or_else(|_| format!("{}/src/hts-conformance", std::env::var("HOME").unwrap_or_default()));
        let dir = format!("{root}/corpus/data/cram");
        let Ok(rd) = std::fs::read_dir(&dir) else {
            eprintln!("corpus_blocks: no {dir}, skipped");
            return;
        };
        let (mut nr, mut nt) = (0, 0);
        for e in rd.flatten() {
            let p = e.path();
            if p.extension().and_then(|x| x.to_str()) != Some("cram") {
                continue;
            }
            let Ok(src) = crate::hts::open_src(p.to_str().unwrap()) else { continue };
            let mut inp = Input::new(src);
            let mut def = [0u8; 26];
            if !inp.read_exact(&mut def) || def[4] < 3 {
                continue;
            }
            let (major, minor) = (def[4], def[5]);
            let mut fc = 0u64;
            if read_sam_header(&mut inp, major, minor, &mut fc).is_none() {
                continue;
            }
            let (mut empty, mut eof) = (false, 0);
            while let ReadCont::Ok(c) = read_container(&mut inp, major, minor, &mut empty, &mut eof) {
                for _ in 0..c.num_blocks {
                    let Some(b) = Block::read(&mut inp, major) else { break };
                    if b.method == RANSPR {
                        let v = nx16_decode(&b.data, None);
                        assert_eq!(v, nx16_decode_scalar(&b.data, None), "{}", p.display());
                        nr += 1;
                    } else if b.method == TOK3 {
                        let v = super::super::tok3::tok3_decode(&b.data);
                        let w = super::super::rans::with_scalar(|| super::super::tok3::tok3_decode(&b.data));
                        assert_eq!(v, w, "{}", p.display());
                        nt += 1;
                    }
                }
            }
        }
        eprintln!("corpus_blocks: {nr} rANS Nx16 blocks, {nt} name-tokeniser blocks");
    }
}
