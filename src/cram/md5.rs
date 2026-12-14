//! MD5 (RFC 1321), for the slice reference checksums CRAM slices carry (hts_md5 in cram_decode_slice).

const S: [u32; 64] = [
    7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 5, 9, 14, 20, 5, 9, 14, 20, 5, 9, 14, 20, 5, 9, 14, 20, 4,
    11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21,
];

const K: [u32; 64] = {
    // floor(abs(sin(i + 1)) * 2^32), spelled out
    [
        0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501, 0x698098d8, 0x8b44f7af,
        0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821, 0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa,
        0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8, 0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8,
        0x676f02d9, 0x8d2a4c8a, 0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
        0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665, 0xf4292244, 0x432aff97,
        0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1, 0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1,
        0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391,
    ]
};

/// One 64-byte block, the 64 steps written out (the loop with its per-step round selection ran at half the speed).
#[inline(always)]
fn block(st: &mut [u32; 4], c: &[u8]) {
    let mut m = [0u32; 16];
    for (i, w) in m.iter_mut().enumerate() {
        *w = u32::from_le_bytes([c[4 * i], c[4 * i + 1], c[4 * i + 2], c[4 * i + 3]]);
    }
    let [mut a, mut b, mut cc, mut d] = *st;
    macro_rules! step {
        ($f:expr, $a:ident, $b:ident, $c:ident, $d:ident, $i:expr, $g:expr) => {
            $a = $b.wrapping_add($a.wrapping_add($f($b, $c, $d)).wrapping_add(K[$i]).wrapping_add(m[$g]).rotate_left(S[$i]));
        };
    }
    let f = |x: u32, y: u32, z: u32| (x & y) | (!x & z);
    let g = |x: u32, y: u32, z: u32| (z & x) | (!z & y);
    let h = |x: u32, y: u32, z: u32| x ^ y ^ z;
    let ii = |x: u32, y: u32, z: u32| y ^ (x | !z);
    macro_rules! round4 {
        ($fun:expr, $i:expr, $g0:expr, $g1:expr, $g2:expr, $g3:expr) => {
            step!($fun, a, b, cc, d, $i, $g0);
            step!($fun, d, a, b, cc, $i + 1, $g1);
            step!($fun, cc, d, a, b, $i + 2, $g2);
            step!($fun, b, cc, d, a, $i + 3, $g3);
        };
    }
    round4!(f, 0, 0, 1, 2, 3);
    round4!(f, 4, 4, 5, 6, 7);
    round4!(f, 8, 8, 9, 10, 11);
    round4!(f, 12, 12, 13, 14, 15);
    round4!(g, 16, 1, 6, 11, 0);
    round4!(g, 20, 5, 10, 15, 4);
    round4!(g, 24, 9, 14, 3, 8);
    round4!(g, 28, 13, 2, 7, 12);
    round4!(h, 32, 5, 8, 11, 14);
    round4!(h, 36, 1, 4, 7, 10);
    round4!(h, 40, 13, 0, 3, 6);
    round4!(h, 44, 9, 12, 15, 2);
    round4!(ii, 48, 0, 7, 14, 5);
    round4!(ii, 52, 12, 3, 10, 1);
    round4!(ii, 56, 8, 15, 6, 13);
    round4!(ii, 60, 4, 11, 2, 9);
    st[0] = st[0].wrapping_add(a);
    st[1] = st[1].wrapping_add(b);
    st[2] = st[2].wrapping_add(cc);
    st[3] = st[3].wrapping_add(d);
}

pub fn md5(data: &[u8]) -> [u8; 16] {
    let mut st = [0x67452301u32, 0xefcdab89, 0x98badcfe, 0x10325476];
    let mut chunks = data.chunks_exact(64);
    for c in &mut chunks {
        block(&mut st, c);
    }
    let rem = chunks.remainder();
    let mut tail = [0u8; 128];
    tail[..rem.len()].copy_from_slice(rem);
    tail[rem.len()] = 0x80;
    let n = if rem.len() < 56 { 64 } else { 128 };
    tail[n - 8..n].copy_from_slice(&((data.len() as u64).wrapping_mul(8)).to_le_bytes());
    block(&mut st, &tail[..64]);
    if n == 128 {
        block(&mut st, &tail[64..128]);
    }
    let mut out = [0u8; 16];
    for (i, w) in st.iter().enumerate() {
        out[4 * i..4 * i + 4].copy_from_slice(&w.to_le_bytes());
    }
    out
}

#[cfg(test)]
mod tests {
    use super::md5;

    fn hex(d: [u8; 16]) -> String {
        d.iter().map(|b| format!("{b:02x}")).collect()
    }

    #[test]
    fn vectors() {
        assert_eq!(hex(md5(b"")), "d41d8cd98f00b204e9800998ecf8427e");
        assert_eq!(hex(md5(b"abc")), "900150983cd24fb0d6963f7d28e17f72");
        assert_eq!(hex(md5(b"12345678901234567890123456789012345678901234567890123456789012345678901234567890")), "57edf4a22be3c955ac49da2e2107b67a");
    }
}
