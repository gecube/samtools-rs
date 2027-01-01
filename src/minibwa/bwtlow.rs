//! `index -l`: the BWT of both strands built with little memory, written for this port (the C uses bwtgen, GPL'd).
//! The text T (forward then reverse-complement strand) is taken in blocks from its end. With U the part already
//! indexed and X the next block to its left, each suffix X[m..]U is ranked among U's suffixes by backward search on
//! U's BWT (g(m) = 1 + C[c] + rank_c(g(m+1)), from g = U's own row); then the block's suffixes are sorted among
//! themselves by suffix-sorting the string W[m] = 3*X[m] + 2*[X[m..]U > U] + 1 followed by 3*U[0] + 2 (comparing W
//! orders two block suffixes as T's suffixes do: a tie past the block end is decided by the flag, U's first symbol
//! placing the terminator between the flags); last, the sorted block suffixes are merged into U's BWT. Every
//! (1<<sa_bit)-th suffix array value then comes from LF walks, one per block, started at the rows of the block starts
//! (tracked through the merges) and run interleaved on several threads; the C walks once over the whole text.

use crate::bwt::{Bwt, Encoder};
use crate::l2b::L2b;
use crate::util::prefetch;

struct Text<'a> {
    l2b: &'a L2b,
    half: u64,
}

impl Text<'_> {
    #[inline(always)]
    fn at(&self, p: u64) -> u8 {
        if p < self.half { self.l2b.get0(p) } else { 3 - self.l2b.get0(2 * self.half - 1 - p) }
    }
}

/// The symbols of a $-removed BWT (bwt.data) read in order.
struct SymReader<'a> {
    data: &'a [u64],
    i: u64,
    w: u64,
    left: u32,
}

impl<'a> SymReader<'a> {
    fn new(data: &'a [u64]) -> Self {
        SymReader { data, i: 0, w: 0, left: 0 }
    }
    #[inline(always)]
    fn next(&mut self) -> u8 {
        if self.left == 0 {
            let k = self.i;
            self.w = self.data[((k >> 7 << 3) + 4 + ((k & 127) >> 5)) as usize];
            self.left = 32;
        }
        let c = (self.w & 3) as u8;
        self.w >>= 2;
        self.left -= 1;
        self.i += 1;
        c
    }
}

/// The BWT (and sampled SA) of l2b's both strands; block is the block size (-b), threads the LF-walk threads.
pub fn build(l2b: &L2b, sa_bit: u32, block: i64, threads: usize) -> Bwt {
    let half = l2b.tot_len;
    let n = half * 2;
    let text = Text { l2b, half };
    // one block per 1/64 of the text at least, so the merges (each a pass over the BWT so far) stay few
    let bsize = (block.max(1 << 16) as u64).max(n.div_ceil(64)).max(1);
    // two buffers for the BWT so far and the merged one, at their final size: freshly mapped zero pages, resident
    // only as written (new allocations per block would leave the allocator's freed blocks resident)
    let full = crate::bwt::data_len(n) as usize;
    let mut spare: Vec<u64> = vec![0u64; full];
    let mut cur = Encoder::with_buf(vec![0u64; full], 0).finish(0); // the BWT of "" (only the sentinel)
    // rows of the suffixes at the block starts, as (text position, row), updated through the merges
    let mut starts: Vec<(u64, u64)> = Vec::new();
    let mut j = n;
    let mut x: Vec<u8> = Vec::new();
    let mut g: Vec<u64> = Vec::new();
    let mut w: Vec<u8> = Vec::new();
    let mut sa: Vec<i32> = Vec::new();
    while j > 0 {
        let st = j.saturating_sub(bsize);
        let b = (j - st) as usize;
        x.clear();
        x.extend((st..j).map(|p| text.at(p)));
        // ranks among U's suffixes, right to left
        g.clear();
        g.resize(b, 0);
        let mut r = cur.primary;
        for m in (0..b).rev() {
            let c = x[m];
            r = 1 + cur.l2[c as usize] + cur.rank11(r, c);
            g[m] = r;
        }
        let u_empty = cur.seq_len == 0 && j == n;
        // the block's suffixes sorted among themselves
        w.clear();
        w.extend((0..b).map(|m| 3 * x[m] + 2 * (g[m] > cur.primary) as u8 + 1));
        if !u_empty {
            w.push(3 * text.at(j) + 2);
        }
        let wl = w.len();
        sa.clear();
        sa.resize(wl + 1024, 0);
        crate::libsais::libsais(&w, &mut sa[..], 1024);
        sa.truncate(wl);
        if !u_empty {
            sa.retain(|&p| p as usize != b);
        }
        debug_assert_eq!(sa.len(), b);
        // merged into U's BWT
        let old_len = cur.seq_len;
        let old_primary = cur.primary;
        let mut enc = Encoder::with_buf(std::mem::take(&mut spare), old_len + b as u64);
        let mut rd = SymReader::new(&cur.data);
        let mut row: u64 = 0;
        let mut new_primary = 0u64;
        let mut k = 0usize;
        for r in 0..=old_len {
            while k < b && g[sa[k] as usize] == r {
                let m = sa[k] as usize;
                if m == 0 {
                    new_primary = row;
                } else {
                    enc.push(x[m - 1]);
                }
                row += 1;
                k += 1;
            }
            if r == old_primary {
                // U's own row: preceded now by the block's last symbol (by the sentinel before)
                enc.push(x[b - 1]);
            } else {
                enc.push(rd.next());
            }
            row += 1;
        }
        while k < b {
            let m = sa[k] as usize;
            debug_assert_eq!(g[m], old_len + 1);
            if m == 0 {
                new_primary = row;
            } else {
                enc.push(x[m - 1]);
            }
            row += 1;
            k += 1;
        }
        // tracked rows move down by the number of new suffixes before them
        for s in starts.iter_mut() {
            let (mut lo, mut hi) = (0usize, b);
            while lo < hi {
                let mid = (lo + hi) / 2;
                if g[sa[mid] as usize] <= s.1 {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            s.1 += lo as u64;
        }
        starts.push((st, new_primary));
        let old = std::mem::replace(&mut cur, enc.finish(new_primary));
        spare = old.data.into_vec();
        j = st;
    }
    drop(spare);
    let mut data = std::mem::take(&mut cur.data).into_vec();
    data.truncate(full);
    cur.data = data.into();
    gen_sa_chains(&mut cur, sa_bit, &starts, n, threads);
    cur
}

/// mb_bwt_gen_sa's samples, by LF walks from each block start back to the previous one, interleaved.
fn gen_sa_chains(bwt: &mut Bwt, sa_bit: u32, starts: &[(u64, u64)], n: u64, threads: usize) {
    bwt.sa_bit = sa_bit;
    bwt.n_sa = (bwt.seq_len + (1u64 << sa_bit)) >> sa_bit;
    let mut sa = vec![0u64; bwt.n_sa as usize];
    let mask = (1u64 << sa_bit) - 1;
    // chains: (row, position) of each block's right end, walking left to the block start
    let mut chains: Vec<(u64, u64, u64)> = Vec::new(); // (row, pos, steps)
    let mut ends: Vec<(u64, u64)> = starts.to_vec();
    ends.sort_unstable_by_key(|s| s.0);
    // right end of each block: the next start, or n (row 0, the sentinel suffix)
    for (i, s) in ends.iter().enumerate() {
        let (end_pos, end_row) = if i + 1 < ends.len() { ends[i + 1] } else { (n, 0) };
        chains.push((end_row, end_pos, end_pos - s.0));
    }
    let nt = threads.max(1).min(chains.len().max(1));
    let shared = SaOut(sa.as_mut_ptr(), sa.len());
    let bwt_ref: &Bwt = bwt;
    std::thread::scope(|sc| {
        for t in 0..nt {
            let chains = &chains;
            let shared = &shared;
            sc.spawn(move || {
                const G: usize = 16;
                let mine: Vec<(u64, u64, u64)> = chains.iter().enumerate().filter(|(i, _)| i % nt == t).map(|(_, c)| *c).collect();
                for grp in mine.chunks(G) {
                    let mut st: Vec<(u64, u64, u64)> = grp.to_vec();
                    loop {
                        let mut active = false;
                        for c in st.iter_mut() {
                            if c.2 == 0 {
                                continue;
                            }
                            active = true;
                            let row = bwt_ref.inv_psi(c.0);
                            c.0 = row;
                            c.1 -= 1;
                            c.2 -= 1;
                            if row & mask == 0 {
                                shared.set((row >> sa_bit) as usize, c.1);
                            }
                            bwt_ref.block_prefetch(row);
                            if row > 0 {
                                let x = row - (row > bwt_ref.primary) as u64;
                                prefetch(bwt_ref.data.as_ptr().wrapping_add(((x >> 7) << 3) as usize + 4));
                            }
                        }
                        if !active {
                            break;
                        }
                    }
                }
            });
        }
    });
    sa[0] = u64::MAX;
    bwt.sa = crate::bwt::SaStore::Wide(sa.into());
}

struct SaOut(*mut u64, usize);
unsafe impl Sync for SaOut {}
impl SaOut {
    #[inline(always)]
    fn set(&self, i: usize, v: u64) {
        assert!(i < self.1);
        // SAFETY: every row is reached by exactly one walk.
        unsafe { *self.0.add(i) = v }
    }
}
