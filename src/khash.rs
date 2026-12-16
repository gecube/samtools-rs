//! klib khash.h for 32-bit integer keys (KHASH_MAP_INIT_INT), ported literally: the BAI writer
//! emits bins in bucket order, so the table must grow, rehash and delete exactly as htslib's.
//! findings/noodles-bai-bin-order.md

const HASH_UPPER: f64 = 0.77;

#[derive(Clone)]
pub struct KHash<V: Default> {
    pub n_buckets: u32,
    pub size: u32,
    n_occupied: u32,
    upper_bound: u32,
    flags: Vec<u32>,
    pub keys: Vec<u32>,
    pub vals: Vec<V>,
}

#[inline]
fn fsize(m: u32) -> usize {
    if m < 16 { 1 } else { (m >> 4) as usize }
}
#[inline]
fn isempty(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 2 != 0
}
#[inline]
fn isdel(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 1 != 0
}
#[inline]
fn iseither(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 3 != 0
}
#[inline]
fn set_isempty_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(2u32 << ((i & 0xf) << 1));
}
#[inline]
fn set_isboth_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(3u32 << ((i & 0xf) << 1));
}
#[inline]
fn set_isdel_true(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] |= 1u32 << ((i & 0xf) << 1);
}
#[inline]
fn roundup32(mut x: u32) -> u32 {
    x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

impl<V: Default> Default for KHash<V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<V: Default> KHash<V> {
    pub fn new() -> Self {
        KHash { n_buckets: 0, size: 0, n_occupied: 0, upper_bound: 0, flags: Vec::new(), keys: Vec::new(), vals: Vec::new() }
    }

    /// kh_get: bucket index, or n_buckets when absent.
    pub fn get(&self, key: u32) -> u32 {
        if self.n_buckets == 0 {
            return 0;
        }
        let mask = self.n_buckets - 1;
        let mut i = key & mask;
        let last = i;
        let mut step = 0u32;
        while !isempty(&self.flags, i) && (isdel(&self.flags, i) || self.keys[i as usize] != key) {
            step += 1;
            i = (i + step) & mask;
            if i == last {
                return self.n_buckets;
            }
        }
        if iseither(&self.flags, i) { self.n_buckets } else { i }
    }

    fn resize(&mut self, new_n_buckets: u32) {
        let mut new_n = roundup32(new_n_buckets);
        if new_n < 4 {
            new_n = 4;
        }
        if self.size >= (new_n as f64 * HASH_UPPER + 0.5) as u32 {
            return; // requested size is too small
        }
        let mut new_flags = vec![0xaaaa_aaaau32; fsize(new_n)];
        if self.n_buckets < new_n {
            self.keys.resize(new_n as usize, 0);
            self.vals.resize_with(new_n as usize, V::default);
        }
        let new_mask = new_n - 1;
        for j in 0..self.n_buckets {
            if !iseither(&self.flags, j) {
                let mut key = self.keys[j as usize];
                let mut val = std::mem::take(&mut self.vals[j as usize]);
                set_isdel_true(&mut self.flags, j);
                loop {
                    let mut i = key & new_mask;
                    let mut step = 0u32;
                    while !isempty(&new_flags, i) {
                        step += 1;
                        i = (i + step) & new_mask;
                    }
                    set_isempty_false(&mut new_flags, i);
                    if i < self.n_buckets && !iseither(&self.flags, i) {
                        std::mem::swap(&mut self.keys[i as usize], &mut key);
                        std::mem::swap(&mut self.vals[i as usize], &mut val);
                        set_isdel_true(&mut self.flags, i);
                    } else {
                        self.keys[i as usize] = key;
                        self.vals[i as usize] = val;
                        break;
                    }
                }
            }
        }
        if self.n_buckets > new_n {
            self.keys.truncate(new_n as usize);
            self.vals.truncate(new_n as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n;
        self.n_occupied = self.size;
        self.upper_bound = (self.n_buckets as f64 * HASH_UPPER + 0.5) as u32;
    }

    /// kh_put: (bucket, ret) with ret 1 = new, 2 = reused deleted slot, 0 = present.
    pub fn put(&mut self, key: u32) -> (u32, i32) {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > (self.size << 1) {
                self.resize(self.n_buckets - 1);
            } else {
                self.resize(self.n_buckets + 1);
            }
        }
        let mask = self.n_buckets - 1;
        let mut x = self.n_buckets;
        let mut site = self.n_buckets;
        let mut i = key & mask;
        if isempty(&self.flags, i) {
            x = i;
        } else {
            let last = i;
            let mut step = 0u32;
            while !isempty(&self.flags, i) && (isdel(&self.flags, i) || self.keys[i as usize] != key) {
                if isdel(&self.flags, i) {
                    site = i;
                }
                step += 1;
                i = (i + step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == self.n_buckets {
                if isempty(&self.flags, i) && site != self.n_buckets {
                    x = site;
                } else {
                    x = i;
                }
            }
        }
        if isempty(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            self.n_occupied += 1;
            (x, 1)
        } else if isdel(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            (x, 2)
        } else {
            (x, 0)
        }
    }

    pub fn del(&mut self, x: u32) {
        if x != self.n_buckets && !iseither(&self.flags, x) {
            set_isdel_true(&mut self.flags, x);
            self.size -= 1;
        }
    }

    #[inline]
    pub fn exists(&self, i: u32) -> bool {
        !iseither(&self.flags, i)
    }
}
