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
