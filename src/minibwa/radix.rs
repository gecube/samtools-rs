//! ksort.h's KRADIX_SORT: in-place MSD radix sort on 8-bit digits (insertion sort for runs of up to 64), as the C
//! instantiates it. It is not stable: elements with equal keys end up in the order this exact algorithm leaves them,
//! which the outputs depend on, so it is ported as is.

const RS_MIN_SIZE: usize = 64;
const RS_MAX_BITS: u32 = 8;

pub trait RKey: Copy {
    fn rkey(&self) -> u64;
}

impl RKey for u64 {
    #[inline(always)]
    fn rkey(&self) -> u64 {
        *self
    }
}

/// mb128_t sorted by x
#[derive(Clone, Copy, Default, Debug)]
pub struct M128 {
    pub x: u64,
    pub y: u64,
}

impl RKey for M128 {
    #[inline(always)]
    fn rkey(&self) -> u64 {
        self.x
    }
}

#[inline]
fn insertsort<T: RKey>(a: &mut [T]) {
    for i in 1..a.len() {
        // SAFETY: indices below a.len().
        unsafe {
            if a.get_unchecked(i).rkey() < a.get_unchecked(i - 1).rkey() {
                let tmp = *a.get_unchecked(i);
                let kt = tmp.rkey();
                let mut j = i;
                while j > 0 && kt < a.get_unchecked(j - 1).rkey() {
                    *a.get_unchecked_mut(j) = *a.get_unchecked(j - 1);
                    j -= 1;
                }
                *a.get_unchecked_mut(j) = tmp;
            }
        }
    }
}

fn rs_sort<T: RKey>(a: &mut [T], n_bits: u32, mut s: u32) {
    // A level whose digit every key shares moves nothing (each element is already in its bucket) and recurses into
    // the whole slice: start at the first level whose digits differ, which leaves the elements as the C does; keys
    // that are all equal stay as they are. (Levels are multiples of n_bits from the top.)
    let k0 = a[0].rkey();
    let d = a.iter().fold(0u64, |d, x| d | (x.rkey() ^ k0));
    if d == 0 {
        return;
    }
    let top = (63 - d.leading_zeros()) / n_bits * n_bits;
    if top < s {
        s = top;
    }
    let size = 1usize << n_bits;
    let m = (size - 1) as u64;
    let mut bb = [0usize; 1 << RS_MAX_BITS];
    let mut be = [0usize; 1 << RS_MAX_BITS];
    for x in a.iter() {
        be[(x.rkey() >> s & m) as usize] += 1;
    }
    for k in 1..size {
        be[k] += be[k - 1];
        bb[k] = be[k - 1];
    }
    let mut k = 0usize;
    // SAFETY: bb[k] < be[k] <= a.len() inside the loop.
    unsafe {
        while k < size {
            if bb[k] != be[k] {
                let mut l = (a.get_unchecked(bb[k]).rkey() >> s & m) as usize;
                if l != k {
                    let mut tmp = *a.get_unchecked(bb[k]);
                    loop {
                        let swap = tmp;
                        tmp = *a.get_unchecked(bb[l]);
                        *a.get_unchecked_mut(bb[l]) = swap;
                        bb[l] += 1;
                        l = (tmp.rkey() >> s & m) as usize;
                        if l == k {
                            break;
                        }
                    }
                    *a.get_unchecked_mut(bb[k]) = tmp;
                    bb[k] += 1;
                } else {
                    bb[k] += 1;
                }
            } else {
                k += 1;
            }
        }
    }
    bb[0] = 0;
    for k in 1..size {
        bb[k] = be[k - 1];
    }
    if s != 0 {
        s = if s > n_bits { s - n_bits } else { 0 };
        for k in 0..size {
            let n = be[k] - bb[k];
            if n > RS_MIN_SIZE {
                rs_sort(&mut a[bb[k]..be[k]], n_bits, s);
            } else if n > 1 {
                insertsort(&mut a[bb[k]..be[k]]);
            }
        }
    }
}

/// radix_sort_<name>(beg, end) for an 8-byte key.
pub fn radix_sort<T: RKey>(a: &mut [T]) {
    if a.len() <= RS_MIN_SIZE {
        insertsort(a);
    } else {
        rs_sort(a, RS_MAX_BITS, (8 - 1) * RS_MAX_BITS);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// ksort.h's KRADIX_SORT as the C has it (no level skipped), the reference.
    fn rs_sort_c<T: RKey>(a: &mut [T], n_bits: u32, mut s: u32) {
        let size = 1usize << n_bits;
        let m = (size - 1) as u64;
        let mut bb = [0usize; 1 << RS_MAX_BITS];
        let mut be = [0usize; 1 << RS_MAX_BITS];
        for x in a.iter() {
            be[(x.rkey() >> s & m) as usize] += 1;
        }
        for k in 1..size {
            be[k] += be[k - 1];
            bb[k] = be[k - 1];
        }
        let mut k = 0usize;
        while k < size {
            if bb[k] != be[k] {
                let mut l = (a[bb[k]].rkey() >> s & m) as usize;
                if l != k {
                    let mut tmp = a[bb[k]];
                    loop {
                        let swap = tmp;
                        tmp = a[bb[l]];
                        a[bb[l]] = swap;
                        bb[l] += 1;
                        l = (tmp.rkey() >> s & m) as usize;
                        if l == k {
                            break;
                        }
                    }
                    a[bb[k]] = tmp;
                    bb[k] += 1;
                } else {
                    bb[k] += 1;
                }
            } else {
                k += 1;
            }
        }
        bb[0] = 0;
        for k in 1..size {
            bb[k] = be[k - 1];
        }
        if s != 0 {
            s = if s > n_bits { s - n_bits } else { 0 };
            for k in 0..size {
                let n = be[k] - bb[k];
                if n > RS_MIN_SIZE {
                    rs_sort_c(&mut a[bb[k]..be[k]], n_bits, s);
                } else if n > 1 {
                    insertsort(&mut a[bb[k]..be[k]]);
                }
            }
        }
    }

    /// Skipping the levels every key shares leaves the elements in the C's order, equal keys included: random arrays
    /// of 65 to 5,000 elements whose keys share 0 to 7 top bytes, with many duplicates.
    #[test]
    fn skip_matches_c() {
        let mut st = 0x5eedu64;
        for it in 0..4000 {
            let n = 65 + (crate::util::splitmix64(&mut st) % 5000) as usize;
            let shared = (it % 8) as u32 * 8;
            let prefix = crate::util::splitmix64(&mut st);
            let span = 1 + crate::util::splitmix64(&mut st) % (if it % 3 == 0 { 50 } else { 1 << 40 });
            let mask = if shared == 0 { u64::MAX } else { u64::MAX >> shared };
            let mut a: Vec<M128> = (0..n)
                .map(|i| {
                    let low = (crate::util::splitmix64(&mut st) % span) & mask;
                    M128 { x: (prefix & !mask) | low, y: i as u64 }
                })
                .collect();
            let mut b = a.clone();
            rs_sort(&mut a, RS_MAX_BITS, (8 - 1) * RS_MAX_BITS);
            rs_sort_c(&mut b, RS_MAX_BITS, (8 - 1) * RS_MAX_BITS);
            assert!(a.iter().zip(&b).all(|(p, q)| p.x == q.x && p.y == q.y), "it {it}: n {n}, shared {shared}");
        }
    }
}
