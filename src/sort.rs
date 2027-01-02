//! samtools sort and merge (bam_sort.c): bam_sort_core_ext (memory-bounded chunks, blocks per
//! thread, radix sort for coordinates, ks_mergesort for names, heap merges with file/record-index
//! tie-breaking), set_sort_order, bam_merge_core2 with trans_tbl header merging and bam_translate.
//! Chunks that samtools spills to temporary files are kept in memory; the merge order is the same.

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

use crate::bam::{BAM_FREVERSE, Header, Record, skip_aux};
use crate::sortmem::{Chunk, Recs, View, on_chunk};
use crate::getopt::{HasArg::*, getopt_long, lo, parse_int, strtol};
use crate::hts::Bgzf;
use crate::out::{BgzfOut, open_out};
use crate::tempfile::TempFile;
use crate::view::{Rd, sam_read1};

#[derive(Clone, Copy, PartialEq)]
enum Order {
    Coordinate,
    QueryName { natural: bool },
    /// -t TAG (TagCoordinate, or TagQueryName with `name` = Some(natural)): g_sort_tag, as bam_sort_core_ext keeps
    /// the first two bytes of the argument (the second only when the first is not NUL).
    Tag { tag: [u8; 2], name: Option<bool> },
}

/// strnum_cmp
fn strnum_cmp(a: &[u8], b: &[u8], natural: bool) -> i32 {
    #[inline(always)]
    fn at(s: &[u8], i: usize) -> u8 {
        if i < s.len() { s[i] } else { 0 }
    }
    if !natural {
        // strcmp
        let mut i = 0;
        loop {
            let (x, y) = (at(a, i), at(b, i));
            if x != y || x == 0 {
                return x as i32 - y as i32;
            }
            i += 1;
        }
    }
    let isd = |c: u8| c.is_ascii_digit();
    let (mut pa, mut pb) = (0usize, 0usize);
    while at(a, pa) != 0 && at(b, pb) != 0 {
        if !isd(at(a, pa)) || !isd(at(b, pb)) {
            if at(a, pa) != at(b, pb) {
                return at(a, pa) as i32 - at(b, pb) as i32;
            }
            pa += 1;
            pb += 1;
        } else {
            while at(a, pa) == b'0' {
                pa += 1;
            }
            while at(b, pb) == b'0' {
                pb += 1;
            }
            while isd(at(a, pa)) && at(a, pa) == at(b, pb) {
                pa += 1;
                pb += 1;
            }
            let diff = at(a, pa) as i32 - at(b, pb) as i32;
            while isd(at(a, pa)) && isd(at(b, pb)) {
                pa += 1;
                pb += 1;
            }
            if isd(at(a, pa)) {
                return 1;
            } else if isd(at(b, pb)) {
                return -1;
            } else if diff != 0 {
                return diff;
            }
        }
    }
    if at(a, pa) != 0 {
        1
    } else if at(b, pb) != 0 {
        -1
    } else {
        0
    }
}

/// The stored query name (without its NUL padding). strnum_cmp stops at a NUL byte like the C
/// string compare, so an embedded NUL needs no scan here.
fn flag_key(f: u16) -> i32 {
    let f = f as i32;
    ((f & 0xc0) << 8) | ((f & 0x100) << 3) | ((f & 0x800) >> 3)
}

/// bam1_cmp_core for query names.
fn name_cmp(a: &View, b: &View, natural: bool) -> i32 {
    let t = strnum_cmp(a.qname(), b.qname(), natural);
    if t != 0 {
        return t;
    }
    flag_key(a.flag) - flag_key(b.flag)
}

/// bam1_cmp_core: by name (TagQueryName, `name` = Some(natural)) or by (tid as unsigned, pos + 1, strand).
fn core_cmp(name: Option<bool>, a: &View, b: &View) -> i32 {
    match name {
        Some(natural) => name_cmp(a, b, natural),
        None => {
            let key = |r: &View| (r.tid as i64 as u64, (r.pos + 1) as u64, r.flag & BAM_FREVERSE != 0);
            match key(a).cmp(&key(b)) {
                Ordering::Less => -1,
                Ordering::Equal => 0,
                Ordering::Greater => 1,
            }
        }
    }
}

/// normalize_type
fn normalize_type(t: u8) -> u8 {
    match t {
        b'c' | b'C' | b's' | b'S' | b'i' | b'I' => b'c',
        b'f' | b'd' => b'f',
        b'H' | b'Z' => b'H',
        t => t,
    }
}

/// bam_aux2f: a float tag's value, an integer tag's as a double, 0 for other types.
fn aux2f(d: &[u8], s: usize) -> f64 {
    match d[s] {
        b'd' => f64::from_le_bytes(d[s + 1..s + 9].try_into().unwrap()),
        b'f' => f32::from_le_bytes(d[s + 1..s + 5].try_into().unwrap()) as f64,
        _ => crate::bam::aux2i(d, s) as f64,
    }
}

/// bam1_cmp_by_tag: `ta`/`tb` are the tag's type byte offsets (bam_aux_get), None when the record has no such tag.
/// Records without the tag come first; then by type letter when the types cannot be compared, else by value; then
/// bam1_cmp_core.
fn tag_cmp(name: Option<bool>, a: &View, ta: Option<usize>, b: &View, tb: Option<usize>) -> i32 {
    let (sa, sb) = match (ta, tb) {
        (None, Some(_)) => return -1,
        (Some(_), None) => return 1,
        (None, None) => return core_cmp(name, a, b),
        (Some(x), Some(y)) => (x, y),
    };
    let (at, bt) = (normalize_type(a.data[sa]), normalize_type(b.data[sb]));
    // An integer against a float compares as floats (bam_aux2f reads the integer).
    let ty = match (at, bt) {
        _ if at == bt => at,
        (b'c', b'f') | (b'f', b'c') => b'f',
        _ => return if at < bt { -1 } else { 1 },
    };
    match ty {
        b'c' => {
            let (va, vb) = (crate::bam::aux2i(a.data, sa), crate::bam::aux2i(b.data, sb));
            if va != vb {
                return if va < vb { -1 } else { 1 };
            }
        }
        b'f' => {
            let (va, vb) = (aux2f(a.data, sa), aux2f(b.data, sb));
            if va != vb {
                return if va < vb { -1 } else { 1 };
            }
        }
        b'A' => {
            let (va, vb) = (a.data[sa + 1], b.data[sb + 1]);
            if va != vb {
                return if va < vb { -1 } else { 1 };
            }
        }
        b'H' => {
            let t = strnum_cmp(a.aux_z(sa).unwrap_or(&[]), b.aux_z(sb).unwrap_or(&[]), false);
            if t != 0 {
                return t;
            }
        }
        _ => {}
    }
    core_cmp(name, a, b)
}

/// heap_lt's key comparison (before the file/record index tie-break).
fn heap_cmp(order: Order, a: &View, b: &View) -> Ordering {
    match order {
        Order::Tag { tag, name } => tag_cmp(name, a, a.aux_find(tag), b, b.aux_find(tag)).cmp(&0),
        Order::Coordinate => {
            let ka = (a.tid as u32, (a.pos + 1) as u64 & (u64::MAX >> 1), (a.flag & BAM_FREVERSE != 0) as u8);
            let kb = (b.tid as u32, (b.pos + 1) as u64 & (u64::MAX >> 1), (b.flag & BAM_FREVERSE != 0) as u8);
            ka.cmp(&kb)
        }
        Order::QueryName { natural } => name_cmp(a, b, natural).cmp(&0),
    }
}

/// ks_mergesort(sort, ...) with bam1_lt (stable bottom-up merge sort, ported for identical results
/// even with a comparator that is not a strict weak order). One buffer besides `a`, as ksort.h's.
fn ks_mergesort<T: Copy, F: Fn(&T, &T) -> bool>(a: &mut [T], lt: F) {
    let n = a.len();
    if n < 2 {
        return;
    }
    let mut tmp: Vec<T> = a.to_vec();
    let mut curr = 0;
    let mut shift = 0;
    while (1usize << shift) < n {
        let (x, y): (&[T], &mut [T]) = if curr == 0 { (&*a, &mut tmp[..]) } else { (&tmp[..], &mut *a) };
        if shift == 0 {
            let mut p = 0;
            let mut i = 0;
            while i < n {
                if i == n - 1 {
                    y[p] = x[i];
                    p += 1;
                } else if lt(&x[i + 1], &x[i]) {
                    y[p] = x[i + 1];
                    y[p + 1] = x[i];
                    p += 2;
                } else {
                    y[p] = x[i];
                    y[p + 1] = x[i + 1];
                    p += 2;
                }
                i += 2;
            }
        } else {
            let step = 1usize << shift;
            let mut i = 0;
            while i < n {
                let (ea, eb) = if n < i + step { (n, 0) } else { (i + step, n.min(i + (step << 1))) };
                let (mut j, mut k, mut p) = (i, i + step, i);
                while j < ea && k < eb {
                    if lt(&x[k], &x[j]) {
                        y[p] = x[k];
                        k += 1;
                    } else {
                        y[p] = x[j];
                        j += 1;
                    }
                    p += 1;
                }
                y[p..p + (ea - j)].copy_from_slice(&x[j..ea]);
                p += ea - j;
                if k < eb {
                    y[p..p + (eb - k)].copy_from_slice(&x[k..eb]);
                }
                i += step << 1;
            }
        }
        curr = 1 - curr;
        shift += 1;
    }
    if curr == 1 {
        a.copy_from_slice(&tmp);
    }
}

/// A query name's place in strnum_cmp's order (natural, -n) or strcmp's (-N), then flag_key's, as 20 bytes that
/// compare as numbers (memcmp order): the name after `skip` bytes every name of the sort shares, cut at its first
/// NUL; with -n each digit run is its length without leading zeros as 0x30 + length (below 9), else 0x39 and the
/// length, then the digits two to a byte (strnum_cmp compares runs by value and a run's first digit with any other
/// byte; 0x30..=0x39 are between the bytes below '0' and those above '9'), other bytes as they are; then 0x00 (the
/// end, below every name byte) and flag_key (2 bytes).
/// Byte 19 is 1 when all of that fits in bytes 0..19 (the key is the whole comparison), else 0 and keys that tie
/// fall back to name_cmp. Keys that differ order as name_cmp does.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Default)]
struct NKey(u64, u64, u32);

impl NKey {
    #[inline]
    fn complete(&self) -> bool {
        self.2 & 0xff != 0
    }
}

/// The name up to its first NUL (where strnum_cmp and strcmp stop).
#[inline]
fn eff_name<'a>(b: &View<'a>) -> &'a [u8] {
    let q = b.qname();
    match q.iter().position(|&c| c == 0) {
        Some(p) => &q[..p],
        None => q,
    }
}

fn name_key(b: &View, skip: usize, natural: bool) -> NKey {
    let name = &eff_name(b)[skip..];
    let mut k = [0u8; 20];
    let mut n = 0usize;
    let mut i = 0;
    let len = name.len();
    // At most 19 bytes of name, then (when they fit) the end and flag_key.
    while i < len && n < 19 {
        let c = name[i];
        if !natural || !c.is_ascii_digit() {
            k[n] = c;
            n += 1;
            i += 1;
            continue;
        }
        let mut j = i;
        while j < len && name[j] == b'0' {
            j += 1;
        }
        let mut e = j;
        while e < len && name[e].is_ascii_digit() {
            e += 1;
        }
        let l = e - j;
        if l < 9 {
            k[n] = 0x30 + l as u8;
            n += 1;
        } else {
            k[n] = 0x39;
            n += 1;
            if n < 19 {
                k[n] = l as u8;
                n += 1;
            }
        }
        let mut d = j;
        while d < e && n < 19 {
            let hi = name[d] - b'0';
            let lo = if d + 1 < e { name[d + 1] - b'0' } else { 0 };
            k[n] = (hi << 4) | lo;
            n += 1;
            d += 2;
        }
        if d < e {
            // Cut inside the digits.
            i = len + 1;
            break;
        }
        i = e;
    }
    if i == len && n + 3 <= 19 {
        let fk = flag_key(b.flag) as u16;
        k[n + 1] = (fk >> 8) as u8;
        k[n + 2] = fk as u8;
        k[19] = 1;
    }
    NKey(
        u64::from_be_bytes(k[0..8].try_into().unwrap()),
        u64::from_be_bytes(k[8..16].try_into().unwrap()),
        u32::from_be_bytes(k[16..20].try_into().unwrap()),
    )
}

/// The query-name comparison by keys, name_cmp's only where they tie short of the whole name.
#[inline]
fn nkey_cmp<'a>(ka: &NKey, a: impl Fn() -> View<'a>, kb: &NKey, b: impl Fn() -> View<'a>, natural: bool) -> Ordering {
    match ka.cmp(kb) {
        Ordering::Equal if !ka.complete() => name_cmp(&a(), &b(), natural).cmp(&0),
        o => o,
    }
}

/// How many leading bytes of `m` every record's name (to its first NUL) in `recs` starts with, on threads; with
/// `natural` cut back to before a trailing digit run, so the rest of each name starts a strnum_cmp token.
fn common_name_prefix<M: Recs>(recs: &M, m: &[u8], natural: bool, threads: usize) -> usize {
    let n = recs.len();
    let threads = if n < 1 << 14 { 1 } else { threads.max(1) };
    let part = n.div_ceil(threads).max(1);
    let mut l = crate::conc::thread::scope(|sc| {
        let hs: Vec<_> = (0..n)
            .step_by(part)
            .map(|st| {
                sc.spawn(move || {
                    (st..(st + part).min(n)).fold(m.len(), |l, i| {
                        let q = eff_name(&recs.view(i));
                        let q = &q[..q.len().min(l)];
                        q.iter().zip(m).take_while(|(x, y)| x == y).count()
                    })
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).min().unwrap_or(m.len())
    });
    if natural {
        while l > 0 && m[l - 1].is_ascii_digit() {
            l -= 1;
        }
    }
    l
}

/// Sorts one block (worker()): LSD radix by (tid with -1 last, pos+1, strand) for coordinates,
/// ks_mergesort for names. Works on indices into `recs`.
fn sort_block<M: Recs>(order: Order, recs: &M, idx: &mut [u32], nref: u32) {
    match order {
        Order::Coordinate => {
            // A stable sort by the radix key is the LSD radix sort's result.
            idx.sort_by_key(|&i| {
                let b = recs.view(i as usize);
                let tid = if b.tid == -1 { nref } else { b.tid as u32 };
                let pos = ((b.pos + 1) as u64).wrapping_shl(1) | (b.flag & BAM_FREVERSE != 0) as u64;
                (tid, pos)
            });
        }
        Order::QueryName { natural } => {
            ks_mergesort(idx, |x: &u32, y: &u32| name_cmp(&recs.view(*x as usize), &recs.view(*y as usize), natural) < 0);
        }
        Order::Tag { tag, name } => {
            // bam_sort_core_ext keeps each record's bam_aux_get result: taken once here.
            let mut v: Vec<(u32, u32)> =
                idx.iter().map(|&i| (i, recs.view(i as usize).aux_find(tag).map_or(u32::MAX, |s| s as u32))).collect();
            let off = |s: u32| if s == u32::MAX { None } else { Some(s as usize) };
            ks_mergesort(&mut v, |x: &(u32, u32), y: &(u32, u32)| {
                tag_cmp(name, &recs.view(x.0 as usize), off(x.1), &recs.view(y.0 as usize), off(y.1)) < 0
            });
            for (d, s) in idx.iter_mut().zip(v) {
                *d = s.0;
            }
        }
    }
}

/// sort_blocks: splits into n_threads contiguous blocks (one when fewer than n_threads*64
/// records) and sorts each; returns the runs, their name keys (-n/-N, for the merge) and the number of blocks
/// samtools reports.
/// Coordinate blocks come back as one run: samtools' blocks are LSD radix sorted (stable) and merged by
/// (key, block), which is a stable sort of the whole chunk by the radix key, done here at once on threads.
fn sort_blocks<M: Recs>(order: Order, recs: &M, from: usize, to: usize, n_threads: usize, nref: u32, nskip: usize) -> Sorted {
    let k = to - from;
    let n_blocks = if k < n_threads * 64 { 1 } else { n_threads.max(1) };
    if order == Order::Coordinate {
        return Sorted { runs: vec![coord_sort(recs, from, to, nref, n_threads.max(1))], nkeys: Vec::new(), n_blocks };
    }
    let n_threads = n_blocks;
    let mut runs: Vec<Vec<u32>> = Vec::with_capacity(n_threads);
    let mut pos = from;
    let mut rest = k;
    for i in 0..n_threads {
        let len = rest / (n_threads - i);
        runs.push((pos as u32..(pos + len) as u32).collect());
        pos += len;
        rest -= len;
    }
    let one = |r: &mut Vec<u32>| match order {
        Order::QueryName { natural } => name_sort(recs, r, nskip, natural),
        _ => {
            sort_block(order, recs, r, nref);
            Vec::new()
        }
    };
    let mut nkeys: Vec<Vec<NKey>> = if n_threads == 1 {
        vec![one(&mut runs[0])]
    } else {
        crate::conc::thread::scope(|sc| {
            let hs: Vec<_> = runs.iter_mut().map(|r| sc.spawn(move || one(r))).collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        })
    };
    if !matches!(order, Order::QueryName { .. }) {
        nkeys.clear();
    }
    Sorted { runs, nkeys, n_blocks }
}

/// sort_blocks' result.
struct Sorted {
    runs: Vec<Vec<u32>>,
    /// name_key of each run's records in run order (-n/-N only).
    nkeys: Vec<Vec<NKey>>,
    /// The number of blocks samtools sorts (and reports in its merge message).
    n_blocks: usize,
}

/// A block's ks_mergesort by name, comparing name_key's keys (taken once per record) and the records only where
/// they tie short of the whole name: the same comparisons' results, so the same order.
fn name_sort<M: Recs>(recs: &M, idx: &mut [u32], skip: usize, natural: bool) -> Vec<NKey> {
    #[derive(Clone, Copy)]
    struct Ent {
        k: (u64, u64),
        k2: u32,
        i: u32,
    }
    let mut v: Vec<Ent> = idx
        .iter()
        .map(|&i| {
            let k = name_key(&recs.view(i as usize), skip, natural);
            Ent { k: (k.0, k.1), k2: k.2, i }
        })
        .collect();
    ks_mergesort(&mut v, |x: &Ent, y: &Ent| match (x.k, x.k2).cmp(&(y.k, y.k2)) {
        Ordering::Less => true,
        Ordering::Greater => false,
        Ordering::Equal => x.k2 & 0xff == 0 && name_cmp(&recs.view(x.i as usize), &recs.view(y.i as usize), natural) < 0,
    });
    idx.iter_mut().zip(&v).map(|(d, e)| {
        *d = e.i;
        NKey(e.k.0, e.k.1, e.k2)
    }).collect()
}

/// The name bytes left out of name keys (-n/-N): `m`, the prefix every name so far starts with, cut to this
/// chunk's names too; 0 for other orders.
fn name_skip<M: Recs>(m: &mut Option<Vec<u8>>, chunk: &M, order: Order, threads: usize) -> usize {
    let Order::QueryName { natural } = order else { return 0 };
    if chunk.len() == 0 {
        return m.as_ref().map_or(0, |m| m.len());
    }
    let m = m.get_or_insert_with(|| eff_name(&chunk.view(0)).to_vec());
    let l = common_name_prefix(chunk, m, natural, threads);
    m.truncate(l);
    l
}

/// A pointer shared by threads that write disjoint parts of one buffer.
#[derive(Clone, Copy)]
struct SharedMut<T>(*mut T);
unsafe impl<T> Send for SharedMut<T> {}
unsafe impl<T> Sync for SharedMut<T> {}

/// ks_radixsort's key (tid with -1 as nref, ((pos + 1) << 1) | reverse) for recs[from..to], sorted stably on
/// `threads` threads: an LSD radix sort of (key, index) packed in a u64 (only the key's bits are digits, the index
/// keeps the order of equal keys), or a sort of (key, index) as u128 when they do not fit in 64 bits.
fn coord_sort<M: Recs>(recs: &M, from: usize, to: usize, nref: u32, threads: usize) -> Vec<u32> {
    let n = to - from;
    if n == 0 {
        return Vec::new();
    }
    let key = |i: usize| -> (u32, u64) {
        let b = recs.view(from + i);
        let tid = if b.tid == -1 { nref } else { b.tid as u32 };
        (tid, ((b.pos + 1) as u64).wrapping_shl(1) | (b.flag & BAM_FREVERSE != 0) as u64)
    };
    let threads = if n < 1 << 16 { 1 } else { threads.min(n >> 14).max(1) };
    let part = n.div_ceil(threads);
    // Maxima of tid and pos, on threads.
    let (max_tid, max_pos) = crate::conc::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|t| {
                let r = (t * part).min(n)..((t + 1) * part).min(n);
                sc.spawn(move || r.fold((0u32, 0u64), |(a, b), i| {
                    let (t, p) = key(i);
                    (a.max(t), b.max(p))
                }))
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).fold((0, 0), |(a, b), (c, d)| (a.max(c), b.max(d)))
    });
    let bits = |v: u64| 64 - v.leading_zeros();
    let (tid_bits, pos_bits, idx_bits) = (bits(max_tid as u64), bits(max_pos), bits((n - 1) as u64));
    if tid_bits + pos_bits + idx_bits > 64 {
        let mut v: Vec<u128> = (0..n)
            .map(|i| {
                let (t, p) = key(i);
                ((t as u128) << 96) | ((p as u128) << 32) | i as u128
            })
            .collect();
        // Large positions: tid in the top 32 bits, pos in the next 64, the index (unique) in the low 32.
        v.sort_unstable();
        return v.into_iter().map(|x| (x as u32) + from as u32).collect();
    }
    let key_bits = tid_bits + pos_bits;
    let mut a: Vec<u64> = vec![0; n];
    let mut b: Vec<u64> = vec![0; n];
    {
        let pa = SharedMut(a.as_mut_ptr());
        crate::conc::thread::scope(|sc| {
            for t in 0..threads {
                let (s, e) = ((t * part).min(n), ((t + 1) * part).min(n));
                sc.spawn(move || {
                    let pa = pa;
                    for i in s..e {
                        let (tid, pos) = key(i);
                        let k = ((tid as u64) << pos_bits) | pos;
                        // SAFETY: each thread writes its own range s..e of `a`.
                        unsafe { *pa.0.add(i) = (k << idx_bits) | i as u64 };
                    }
                });
            }
        });
    }
    const DIGIT: u32 = 11;
    const NB: usize = 1 << DIGIT;
    let mut shift = idx_bits;
    let end = idx_bits + key_bits;
    let mut counts = vec![[0usize; NB]; threads];
    while shift < end {
        let width = DIGIT.min(end - shift);
        let mask = (1u64 << width) - 1;
        // Histograms per thread part.
        crate::conc::thread::scope(|sc| {
            for (t, c) in counts.iter_mut().enumerate() {
                let src = &a[(t * part).min(n)..((t + 1) * part).min(n)];
                sc.spawn(move || {
                    c.fill(0);
                    for &x in src {
                        c[((x >> shift) & mask) as usize] += 1;
                    }
                });
            }
        });
        // A digit every key shares needs no pass.
        let d0 = ((a[0] >> shift) & mask) as usize;
        if counts.iter().map(|c| c[d0]).sum::<usize>() == n {
            shift += width;
            continue;
        }
        // Offsets: by digit, then by thread part (stable).
        let mut off = 0;
        for d in 0..NB {
            for c in counts.iter_mut() {
                let x = c[d];
                c[d] = off;
                off += x;
            }
        }
        let pb = SharedMut(b.as_mut_ptr());
        let a_ref = &a;
        crate::conc::thread::scope(|sc| {
            for (t, c) in counts.iter_mut().enumerate() {
                let src = &a_ref[(t * part).min(n)..((t + 1) * part).min(n)];
                sc.spawn(move || {
                    let pb = pb;
                    for &x in src {
                        let d = ((x >> shift) & mask) as usize;
                        // SAFETY: the offsets give each (thread, digit) its own range of `b`.
                        unsafe { *pb.0.add(c[d]) = x };
                        c[d] += 1;
                    }
                });
            }
        });
        std::mem::swap(&mut a, &mut b);
        shift += width;
    }
    drop(b);
    let idx_mask = if idx_bits == 0 { 0 } else { (1u64 << idx_bits) - 1 };
    let mut out: Vec<u32> = vec![0; n];
    let po = SharedMut(out.as_mut_ptr());
    let a_ref = &a;
    crate::conc::thread::scope(|sc| {
        for t in 0..threads {
            let (s, e) = ((t * part).min(n), ((t + 1) * part).min(n));
            sc.spawn(move || {
                let po = po;
                for i in s..e {
                    // SAFETY: each thread writes its own range s..e of `out`.
                    unsafe { *po.0.add(i) = (a_ref[i] & idx_mask) as u32 + from as u32 };
                }
            });
        }
    });
    out
}

/// heap_cmp's coordinate key as one number: (tid as u32, (pos + 1) masked, strand) in that order of significance.
#[inline]
fn coord_key(b: &View) -> u128 {
    ((b.tid as u32 as u128) << 72) | ((((b.pos + 1) as u64 & (u64::MAX >> 1)) as u128) << 8) | (b.flag & BAM_FREVERSE != 0) as u128
}

/// Writes `mem`'s records in `order` to a BAM sink as `sink.write` one by one would, the records turned into BAM
/// bytes on `threads` threads a batch at a time (the blocks are cut and compressed from those bytes as before).
/// `each` runs for every record before its bytes are written (the index checks). A batch with a record write_bam
/// refuses is written one by one, so the error and its message come where they would.
fn write_ordered<M: Recs>(
    h: &Header,
    mem: &M,
    order: &[u32],
    threads: usize,
    sink: &mut Sink,
    has_each: bool,
    each: &mut dyn FnMut(&Header, &Record) -> Result<(), ()>,
) -> Result<(), String> {
    write_each(h, order.len(), &Ordered { mem, order }, threads, sink, has_each, each, &mut Vec::new())
}

/// The records write_each writes, by their place in the output.
trait Get: Sync {
    /// The k-th; `tmp` is there to be filled and lent when it is not held as a Record.
    fn get<'t>(&'t self, k: usize, tmp: &'t mut Record) -> &'t Record;
    /// Before the k-th: prefetches some places on.
    fn ahead(&self, k: usize);
}

/// How many records ahead `Get::ahead` prefetches, times the step.
const AHEAD_RECS: usize = 6;

struct Ordered<'a, M> {
    mem: &'a M,
    order: &'a [u32],
}

impl<M: Recs> Get for Ordered<'_, M> {
    #[inline(always)]
    fn get<'t>(&'t self, k: usize, tmp: &'t mut Record) -> &'t Record {
        self.mem.load(self.order[k] as usize, tmp)
    }
    #[inline(always)]
    fn ahead(&self, k: usize) {
        for step in 1..=M::STEPS {
            if let Some(&i) = self.order.get(k + step * AHEAD_RECS) {
                self.mem.prefetch(i as usize, step);
            }
        }
    }
}

/// write_ordered for the records `get` gives for 0..n, encoded into `bufs` (kept for the next call).
#[allow(clippy::too_many_arguments)]
fn write_each<G: Get>(
    h: &Header,
    n: usize,
    get: &G,
    threads: usize,
    sink: &mut Sink,
    has_each: bool,
    each: &mut dyn FnMut(&Header, &Record) -> Result<(), ()>,
    bufs: &mut Vec<Vec<u8>>,
) -> Result<(), String> {
    let mut tmp = Record::default();
    if threads < 2 || !matches!(sink, Sink::Bam(..)) {
        for k in 0..n {
            get.ahead(k);
            let b = get.get(k, &mut tmp);
            sink.write(h, b).and_then(|_| each(h, b)).map_err(|_| "write".to_string())?;
        }
        return Ok(());
    }
    // Parts of PART records encoded on `threads` threads (part p on thread p % threads, each a few parts ahead),
    // written here in order while the next parts are encoded and the blocks compressed.
    const PART: usize = 4096;
    const AHEAD: usize = 2;
    let part = PART.min(n.div_ceil(threads).max(1));
    let nparts = n.div_ceil(part);
    let nw = threads.min(nparts);
    let per_record = has_each || matches!(sink, Sink::Bam(w, _) if w.otf_on());
    crate::conc::thread::scope(|sc| {
        let mut rxs = Vec::with_capacity(nw);
        let mut backs = Vec::with_capacity(nw);
        let mut hs = Vec::with_capacity(nw);
        for w in 0..nw {
            let (tx, rx) = crate::conc::sync::mpsc::sync_channel::<(Vec<u8>, bool)>(AHEAD);
            let (btx, brx) = crate::conc::sync::mpsc::channel::<Vec<u8>>();
            let mine: Vec<Vec<u8>> = (0..AHEAD + 2).filter_map(|_| bufs.pop()).collect();
            for v in mine {
                let _ = btx.send(v);
            }
            hs.push(sc.spawn(move || {
                let mut p = w;
                let mut tmp = Record::default();
                while p < nparts {
                    let mut buf = brx.try_recv().unwrap_or_default();
                    buf.clear();
                    let (from, to) = (p * part, ((p + 1) * part).min(n));
                    let ok = (from..to).all(|i| {
                        get.ahead(i);
                        let b = get.get(i, &mut tmp);
                        b.bam_writable() && b.write_bam(&mut buf).is_ok()
                    });
                    if tx.send((buf, ok)).is_err() {
                        break;
                    }
                    p += nw;
                }
                drop(tx);
                brx.into_iter().collect::<Vec<Vec<u8>>>()
            }));
            rxs.push(rx);
            backs.push(btx);
        }
        let r = (|| -> Result<(), String> {
            for p in 0..nparts {
                let (buf, ok) = rxs[p % nw].recv().map_err(|_| "write".to_string())?;
                let (from, to) = (p * part, ((p + 1) * part).min(n));
                if !ok {
                    for i in from..to {
                        let b = get.get(i, &mut tmp);
                        sink.write(h, b).and_then(|_| each(h, b)).map_err(|_| "write".to_string())?;
                    }
                } else if !per_record {
                    sink.write_serialized(&buf).map_err(|_| "write".to_string())?;
                } else {
                    let mut end = 0;
                    for i in from..to {
                        let b = get.get(i, &mut tmp);
                        sink.note(b);
                        end += 4 + u32::from_le_bytes([buf[end], buf[end + 1], buf[end + 2], buf[end + 3]]) as usize;
                        if each(h, b).is_err() {
                            // As one by one: the record is written, then its check fails.
                            let _ = sink.write_serialized(&buf[..end]);
                            return Err("write".to_string());
                        }
                    }
                    sink.write_serialized(&buf).map_err(|_| "write".to_string())?;
                }
                if let Err(e) = backs[p % nw].send(buf) {
                    bufs.push(e.0);
                }
            }
            Ok(())
        })();
        drop(rxs);
        drop(backs);
        for hd in hs {
            bufs.extend(hd.join().unwrap());
        }
        r
    })
}

/// sam_hdr_update_sort + removal of GO/SS (set_sort_order for coordinate and queryname).
/// A header text that does not parse fails sam_hdr_update_line's sam_hdr_fill_hrecs, then sam_hdr_add_line's
/// (which parses and reports again), and set_sort_order prints which fields it could not set.
fn set_sort_order(h: &mut Header, order: Order) -> Result<(), ()> {
    let qn = |natural: bool| if natural { &b"queryname:natural"[..] } else { &b"queryname:lexicographical"[..] };
    let (so, ss): (&[u8], Option<Vec<u8>>) = match order {
        Order::Coordinate => (b"coordinate", None),
        Order::QueryName { natural } => (b"queryname", Some(qn(natural).to_vec())),
        Order::Tag { tag, name } => {
            // snprintf "unsorted:%c%c:%s": a NUL tag byte ends the string there.
            let mut s = b"unsorted:".to_vec();
            s.extend_from_slice(&tag);
            s.push(b':');
            s.extend_from_slice(name.map_or(&b"coordinate"[..], qn));
            if let Some(p) = s.iter().position(|&c| c == 0) {
                s.truncate(p);
            }
            (b"unsorted", Some(s))
        }
    };
    let ss = ss.as_deref();
    let r = set_sort_fields(h, so, ss);
    if r.is_err() {
        let so = String::from_utf8_lossy(so);
        match ss {
            None => eprintln!("samtools sort: failed to change sort order header to 'SO:{so}'\n"),
            Some(ss) => eprintln!(
                "samtools sort: failed to change sort order header to 'SO:{so} SS:{}'\n",
                String::from_utf8_lossy(ss)
            ),
        }
    }
    r
}

/// sam_hdr_update_sort, then the removal of GO (and SS when not set).
fn set_sort_fields(h: &mut Header, so: &[u8], ss: Option<&[u8]>) -> Result<(), ()> {
    if h.fill_hrecs().is_err() {
        let _ = h.fill_hrecs();
        return Err(());
    }
    let hr = h.hrecs_mut()?;
    let mut kv: Vec<(&[u8], &[u8])> = vec![(b"SO", so)];
    if let Some(ss) = ss {
        kv.push((b"SS", ss));
    }
    match hr.find_type_id(b"HD", None, b"") {
        Some(hd) => hr.vupdate(hd, &kv),
        None => {
            let mut all: Vec<(&[u8], &[u8])> = vec![(b"VN", b"1.6")];
            all.extend(kv.iter().copied());
            hr.vadd(*b"HD", &[], &all)?;
        }
    }
    let hd = hr.find_type_id(b"HD", None, b"").ok_or(())?;
    hr.remove_key(hd, b"GO");
    if ss.is_none() {
        hr.remove_key(hd, b"SS");
    }
    Ok(())
}

enum Sink {
    Bam(BgzfOut, Vec<u8>),
    Sam(crate::out::TextOut),
    /// BGZF-compressed SAM: the header then a flush, each record a unit (sam_write1's bgzf_flush_try).
    SamGz(BgzfOut, Vec<u8>),
    /// CRAM (-O cram or a .cram name): alnout's writer, records one by one.
    Cram(crate::alnout::AlnOut),
}

#[inline]
fn self_note(w: &mut BgzfOut, b: &Record) {
    if w.otf_on() {
        w.otf_record(b.tid, b.pos, b.endpos(), b.flag & crate::bam::BAM_FUNMAP == 0);
    }
}

/// The output format: -O (hts_parse_format), else the output name's extension (sam_open_mode), else BAM.
#[derive(Clone, Copy, PartialEq)]
enum OutFmt {
    Auto,
    Bam,
    Sam,
    SamGz,
    Cram,
}

impl Sink {
    /// `sam_bgzf`: SAM output is BGZF SAM (ga->out.compression, see alnout::OutOpts).
    fn open(fnout: &str, fmt: OutFmt, level: Option<u8>, threads: usize, sam_bgzf: bool, cram: Option<(&crate::alnout::OutOpts, Option<String>)>) -> Result<Sink, String> {
        // CRAM by -O, or with no -O by the name (sam_open_mode); its options and the reference from `cram`
        if let Some((oo, r)) = cram
            && (fmt == OutFmt::Cram || (fmt == OutFmt::Auto && crate::alnout::ext_is_cram(fnout)))
        {
            return crate::alnout::AlnOut::open_cram(fnout, level, threads, oo, r).map(Sink::Cram);
        }
        // hts_open: "out.bam##idx##out.bam.bai" opens out.bam; the extension is the file's.
        let (fnout, _) = crate::alnout::split_idx(fnout);
        let w = open_out(Some(fnout)).map_err(|e| e.to_string())?;
        let fmt = match fmt {
            OutFmt::Auto if fnout != "-" => {
                let l = fnout.to_ascii_lowercase();
                if l.ends_with(".sam") {
                    OutFmt::Sam
                } else if l.ends_with(".sam.gz") {
                    OutFmt::SamGz
                } else {
                    OutFmt::Bam
                }
            }
            f => f,
        };
        let fmt = if fmt == OutFmt::Sam && sam_bgzf { OutFmt::SamGz } else { fmt };
        Ok(match fmt {
            OutFmt::Sam => Sink::Sam(crate::out::TextOut::new(w)),
            OutFmt::SamGz => Sink::SamGz(BgzfOut::new(w, level, threads), Vec::new()),
            _ => Sink::Bam(BgzfOut::new(w, level, threads), Vec::with_capacity(1 << 20)),
        })
    }

    /// BAM or BGZF SAM: an output htslib can index.
    fn is_bgzf(&self) -> bool {
        !matches!(self, Sink::Sam(_) | Sink::Cram(_))
    }

    fn header(&mut self, h: &Header) -> Result<(), ()> {
        match self {
            Sink::Bam(w, _) => {
                let mut b = Vec::new();
                h.write_bam(&mut b).map_err(|_| ())?;
                w.write_all(&b).map_err(|_| ())?;
                w.flush_block().map_err(|_| ())?;
                w.otf_header_end();
                Ok(())
            }
            Sink::Sam(t) => {
                h.write_sam(&mut t.buf);
                Ok(())
            }
            Sink::SamGz(w, _) => {
                let mut b = Vec::new();
                h.write_sam(&mut b);
                w.write_all(&b).map_err(|_| ())?;
                w.flush_block().map_err(|_| ())
            }
            Sink::Cram(o) => o.header(h),
        }
    }

    /// A record about to be written as bytes (`write_serialized`): the on-the-fly index's entry.
    #[inline]
    fn note(&mut self, b: &Record) {
        if let Sink::Bam(w, _) = self {
            self_note(w, b);
        }
    }

    /// Records already made BAM bytes (BAM sinks only), after what `write` has buffered.
    fn write_serialized(&mut self, bytes: &[u8]) -> Result<(), ()> {
        if let Sink::Bam(w, buf) = self {
            if !buf.is_empty() {
                let r = w.write_bam_records(buf);
                buf.clear();
                r.map_err(|_| ())?;
            }
            return w.write_bam_records(bytes).map_err(|_| ());
        }
        Err(())
    }

    /// auto_index for a CRAM output (NAME.crai or the ##idx## name), after the header; None for the others.
    fn cram_auto_index(&mut self, fn_out: &str) -> Option<Result<(), ()>> {
        match self {
            Sink::Cram(o) => o.cram_auto_index(fn_out),
            _ => None,
        }
    }

    /// For --write-index to a BAI of a BAM: the index built as the records are written (before the header).
    fn index_on_the_fly(&mut self, fn_out: &str, n_ref: usize) {
        if let Sink::Bam(w, _) = self {
            crate::alnout::otf_for(w, fn_out, n_ref);
        }
    }

    /// close, then the on-the-fly index saved: Ok(true) when it was, Ok(false) when it is still to be built.
    fn close_index(self) -> Result<bool, ()> {
        match self {
            Sink::Bam(mut w, buf) => {
                w.write_bam_records(&buf).map_err(|_| ())?;
                w.finish_index().map_err(|_| ())
            }
            Sink::Cram(o) => o.close_index(),
            s => s.close().map(|_| false),
        }
    }

    #[inline]
    fn write(&mut self, h: &Header, b: &Record) -> Result<(), ()> {
        match self {
            Sink::Bam(w, buf) => {
                self_note(w, b);
                b.write_bam(buf)?;
                if buf.len() >= 1 << 20 {
                    let r = w.write_bam_records(buf);
                    buf.clear();
                    r.map_err(|_| ())?;
                }
                Ok(())
            }
            Sink::Sam(t) => {
                crate::samfmt::format1(h, b, &mut t.buf)?;
                t.buf.push(b'\n');
                t.maybe_flush().map_err(|_| ())
            }
            Sink::SamGz(w, line) => {
                line.clear();
                crate::samfmt::format1(h, b, line)?;
                line.push(b'\n');
                w.write_unit(line).map_err(|_| ())
            }
            Sink::Cram(o) => o.write(h, b),
        }
    }

    fn close(self) -> Result<(), ()> {
        match self {
            Sink::Bam(mut w, buf) => {
                w.write_bam_records(&buf).map_err(|_| ())?;
                w.finish().map_err(|_| ())
            }
            Sink::Sam(mut t) => t.flush().map_err(|_| ()),
            Sink::SamGz(w, _) => w.finish().map_err(|_| ()),
            Sink::Cram(o) => o.close(),
        }
    }
}

pub fn sort_main(args: &[Vec<u8>]) -> i32 {
    let longs = [
        lo("threads", Required, b'@' as i32),
        lo("no-PG", No, 1),
        lo("template-coordinate", No, 2),
        lo("output-fmt", Required, b'O' as i32),
        lo("input-fmt", Required, 1000),
        lo("input-fmt-option", Required, 1005),
        lo("reference", Required, 1001),
        lo("write-index", No, 1002),
        lo("verbosity", Required, 1003),
        lo("output-fmt-option", Required, 1004),
    ];
    // --rs-also-output and its two companions (this port only)
    let longs: Vec<_> = longs.into_iter().chain(crate::alnout::AlsoOpts::longs()).collect();
    let mut also_opts = crate::alnout::AlsoOpts::default();
    // --reference is an output option too (sam_opts.c adds it to ga.out): a CRAM output's reference
    let mut out_ref: Option<String> = None;
    let usage = || eprint!("{}", crate::usage::sort());
    let mut oo = crate::alnout::OutOpts::default();
    let p = match getopt_long(args, "l:m:nNo:O:T:@:t:MI:K:uRw:H", &longs) {
        Ok(p) => p,
        Err(_) => {
            usage();
            return 1;
        }
    };
    let mut fnout = "-".to_string();
    let mut order = Order::Coordinate;
    let mut natural = true;
    let mut max_mem: usize = 768 << 20;
    let mut level: i64 = -1;
    let mut no_pg = false;
    let mut write_index = false;
    let mut nthreads = 0usize;
    let mut tmp_prefix: Option<String> = None;
    let mut reference: Option<String> = None;
    let mut filter: Option<Vec<u8>> = None;
    let mut out_fmt = OutFmt::Auto;
    // sam_order as the options leave it: -M, -I and --template-coordinate (which this port does not sort by) set
    // `other` to the option's name, -n/-N clear it; -t then turns QueryName into TagQueryName, the rest into
    // TagCoordinate.
    let mut other: Option<&str> = None;
    let mut sort_tag: Option<[u8; 2]> = None;
    let mut minimiser_ref = false;
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        match c {
            c if c == b'o' as i32 => fnout = String::from_utf8_lossy(&a).into_owned(),
            c if c == b'N' as i32 => {
                natural = false;
                order = Order::QueryName { natural };
                other = None;
            }
            c if c == b'n' as i32 => {
                order = Order::QueryName { natural };
                other = None;
            }
            c if c == b't' as i32 => {
                let t0 = a.first().copied().unwrap_or(0);
                sort_tag = Some([t0, if t0 != 0 { a.get(1).copied().unwrap_or(0) } else { 0 }]);
            }
            2 => {
                order = Order::Coordinate;
                other = Some("--template-coordinate");
            }
            c if c == b'M' as i32 => {
                order = Order::Coordinate;
                other = Some("-M");
            }
            c if c == b'I' as i32 => {
                order = Order::Coordinate;
                other = Some("-M");
                minimiser_ref = true;
            }
            c if c == b'R' as i32 || c == b'H' as i32 => {}
            c if c == b'K' as i32 || c == b'w' as i32 => {
                if parse_int(&a).filter(|v| i32::try_from(*v).is_ok()).is_none() {
                    eprintln!("{}", if c == b'K' as i32 { "Invalid kmer" } else { "Invalid window" });
                    usage();
                    return 1;
                }
            }
            c if c == b'm' as i32 => {
                let (v, n) = strtol(&a, 0);
                let mut m = v as usize;
                match a.get(n).copied() {
                    Some(b'k' | b'K') => m <<= 10,
                    Some(b'm' | b'M') => m <<= 20,
                    Some(b'g' | b'G') => m <<= 30,
                    _ => {}
                }
                max_mem = m;
            }
            c if c == b'T' as i32 => tmp_prefix = Some(String::from_utf8_lossy(&a).into_owned()),
            c if c == b'l' as i32 => match parse_int(&a).filter(|v| i32::try_from(*v).is_ok()) {
                Some(v) => level = v,
                None => {
                    eprintln!("Invalid compression level");
                    usage();
                    return 1;
                }
            },
            c if c == b'u' as i32 => level = 0,
            1 => no_pg = true,
            c if c == b'@' as i32 => match parse_int(&a).filter(|v| i32::try_from(*v).is_ok()) {
                Some(v) => nthreads = v.max(0) as usize,
                None => {
                    eprintln!("Invalid threads value.");
                    usage();
                    return 1;
                }
            },
            c if c == b'O' as i32 => {
                // hts_parse_format: the name up to a ',', then its options (the output level).
                if oo.output_fmt(&a).is_err() {
                    usage();
                    return 1;
                }
                let l = a.to_ascii_lowercase();
                let l = l.split(|&c| c == b',').next().unwrap_or(&[]).to_vec();
                out_fmt = match l.as_slice() {
                    b"bam" => OutFmt::Bam,
                    b"sam" => OutFmt::Sam,
                    b"sam.gz" => OutFmt::SamGz,
                    b"cram" => OutFmt::Cram,
                    _ => {
                        let name = l.split(|&c| c == b',').next().unwrap_or(&[]);
                        let known = [&b"sam"[..], b"sam.gz", b"bam", b"cram", b"vcf", b"bcf", b"fastq", b"fq", b"fastq.gz", b"fq.gz", b"fasta", b"fa", b"fasta.gz", b"fa.gz"];
                        if known.contains(&name) {
                            eprintln!("samtools sort: output format not supported by this port");
                        } else {
                            usage();
                        }
                        return 1;
                    }
                };
            }
            1001 => {
                reference = Some(String::from_utf8_lossy(&a).into_owned());
                out_ref = reference.clone();
            }
            3001..=3003 => {
                also_opts.take(c, &a);
            }
            // --input-fmt is declared with '-' in SAM_OPT_GLOBAL_OPTIONS: getopt_long returns '?' for it.
            1000 => {
                usage();
                return 1;
            }
            1005 => match crate::alnout::input_fmt_option("sort", &a, &mut reference, &mut filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => {
                    usage();
                    return 1;
                }
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            },
            1002 => write_index = true,
            1003 => {
                if !crate::hts::parse_verbosity(&a) {
                    usage();
                    return 1;
                }
            }
            1004 => {
                if oo.output_fmt_option(&a).is_err() {
                    usage();
                    return 1;
                }
            }
            _ => {
                eprintln!("samtools sort: option not supported by this port");
                return 1;
            }
        }
    }
    if minimiser_ref {
        // build_minhash_index runs before anything else is checked.
        eprintln!("samtools sort: option -I not supported by this port");
        return 1;
    }
    if let Order::QueryName { .. } = order {
        order = Order::QueryName { natural };
    }
    if let Some(tag) = sort_tag {
        order = Order::Tag { tag, name: if let Order::QueryName { .. } = order { Some(natural) } else { None } };
        other = None;
    }
    if p.operands.is_empty() && std::io::IsTerminal::is_terminal(&std::io::stdin()) {
        return crate::usage::print(&crate::usage::sort(), true, 0);
    }
    if p.operands.len() >= 2 {
        // exactly two: probably the legacy <out.prefix>
        if p.operands.len() == 2 {
            eprintln!("[bam_sort] Use -T PREFIX / -o FILE to specify temporary and final output files");
        }
        usage();
        return 1;
    }
    if write_index && !matches!(order, Order::Coordinate) {
        eprintln!("[W::bam_sort] Ignoring --write-index as it only works for position sorted files.");
        write_index = false;
    }
    if max_mem < (1 << 20) {
        complain_about_memory_setting(max_mem);
        return 1;
    }
    if let Some(o) = other {
        eprintln!("samtools sort: option {o} not supported by this port");
        return 1;
    }
    let fn_in = p.operands.first().map(|v| String::from_utf8_lossy(v).into_owned()).unwrap_or_else(|| "-".into());
    let n_threads = nthreads.max(1);
    let max_mem = max_mem * n_threads;

    let (mut rd, mut h) = match crate::view::open_bam_or_cram(&fn_in, if n_threads > 1 { n_threads } else { 0 }, reference.as_deref()) {
        Ok(x) => x,
        Err((0, e)) => {
            eprintln!("samtools sort: can't open \"{fn_in}\": {e}");
            return 1;
        }
        Err((2, _)) => {
            eprintln!("samtools sort: can't open \"{fn_in}\": {}", crate::hts::strerror_text(crate::hts::bad_reference(&fn_in)));
            return 1;
        }
        Err(_) => {
            eprintln!("samtools sort: failed to read header from \"{fn_in}\"");
            return 1;
        }
    };
    // samtools opens its temporary files with the filter too; every record in them has passed it.
    rd.set_filter(filter.as_deref());
    // bam_sort_core_ext: a pool of n_threads on the input when n_threads > 1.
    if n_threads > 1 {
        rd.set_cram_threads(n_threads, crate::cram::qsize_pool(n_threads));
    }
    let nref = h.names.len() as u32;
    // Temporary file prefix (bam_sort): -T, else <out>.tmp or "." for stdout; a directory gets
    // samtools.<pid>.<rand>.tmp inside it.
    let mut prefix = match tmp_prefix {
        Some(t) => t,
        None if fnout != "-" => {
            let base = match fnout.find("##idx##") {
                Some(p) => &fnout[..p],
                None => &fnout[..],
            };
            format!("{base}.tmp")
        }
        None => ".".to_string(),
    };
    // bam_sort's stat(tmpprefix) leaves errno ENOENT when the prefix does not exist (<out>.tmp, not "." for
    // stdout): print_error_errno's suffix below depends on it on Linux; macOS has ENOENT from an earlier lookup.
    let enoent = cfg!(target_os = "macos") || std::fs::metadata(&prefix).is_err();
    if std::fs::metadata(&prefix).map(|m| m.is_dir()).unwrap_or(false) {
        if !prefix.ends_with('/') {
            prefix.push('/');
        }
        let t = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0) as u32;
        prefix.push_str(&format!("samtools.{}.{}.tmp", std::process::id(), t % 10000));
    }
    let threads_io = if n_threads > 1 { n_threads } else { 0 };
    let mut tmp = TmpFiles { files: Vec::new(), counter: 0 };
    let mut chunk = Chunk::new(crate::accel::dense());
    let mut b = Record::default();
    let mut n_big_files = 0usize;
    let mut mem_off = 0usize;
    // The name bytes every record so far starts with (-n/-N), which the name keys leave out.
    let mut name_prefix: Option<Vec<u8>> = None;
    loop {
        match rd.read(&h, &mut b) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => {
                eprintln!("samtools sort: truncated file. Aborting");
                return 1;
            }
        }
        let need = 80 + b.data.len();
        let mem_full = mem_off + need >= max_mem;
        if !mem_full {
            mem_off = (mem_off + need + 7) & !7;
        }
        chunk.push(&mut b);
        if mem_full {
            // sort_blocks, then bam_merge_simple into a temporary file (with consolidation of
            // earlier ones once there are many).
            let (nskip, sorted) = on_chunk!(&chunk, c => {
                let nskip = name_skip(&mut name_prefix, c, order, n_threads);
                (nskip, sort_blocks(order, c, 0, c.len(), n_threads, nref, nskip))
            });
            let Sorted { runs, nkeys, .. } = sorted;
            let n_files = tmp.files.len();
            let consolidate_from = if n_files - n_big_files >= MAX_TMP_FILES / 2 {
                n_big_files
            } else if n_files >= MAX_TMP_FILES {
                0
            } else {
                n_files
            };
            let (file, w) = match tmp.create(&prefix) {
                Ok(x) => x,
                Err(e) => {
                    eprintln!("samtools sort: failed to create temporary file: {e}");
                    return 1;
                }
            };
            let mut sink = Sink::Bam(BgzfOut::new(w, Some(1), threads_io), Vec::with_capacity(1 << 20));
            let srcs = tmp.files.split_off(consolidate_from);
            let r = sink.header(&h).map_err(|_| "write".to_string()).and_then(|_| on_chunk!(&chunk, chunk => {
                if srcs.is_empty() && order == Order::Coordinate && n_threads > 1 {
                    // One run: sort_blocks sorts a coordinate chunk at once.
                    write_ordered(&h, chunk, &runs[0], n_threads, &mut sink, false, &mut |_, _| Ok(()))
                } else if threads_io > 0 {
                    merge_sources_mt(order, &h, &srcs, chunk, &runs, &nkeys, nskip, threads_io, &mut sink, false, &mut |_, _| Ok(()))
                } else {
                    merge_sources(order, &h, &srcs, chunk, &runs, threads_io, &mut |hh, b| sink.write(hh, b))
                }
            }));
            if let Err(e) = r.and_then(|_| sink.close().map_err(|_| "close".to_string())) {
                eprintln!("samtools sort: failed to write temporary file \"{file}\": {e}");
                return 1;
            }
            if consolidate_from < n_files {
                n_big_files = consolidate_from + 1;
            }
            tmp.files.push(file);
            chunk.clear();
            mem_off = 0;
        }
    }
    let (nskip, sorted) = on_chunk!(&chunk, c => {
        let nskip = name_skip(&mut name_prefix, c, order, n_threads);
        let sorted = if c.len() > 0 {
            sort_blocks(order, c, 0, c.len(), n_threads, nref, nskip)
        } else {
            Sorted { runs: Vec::new(), nkeys: Vec::new(), n_blocks: 0 }
        };
        (nskip, sorted)
    });
    let Sorted { runs, nkeys, n_blocks: num_in_mem } = sorted;
    chunk.trim();
    if set_sort_order(&mut h, order).is_err() {
        return 1;
    }
    let lvl = oo.level(if level >= 0 { Some(level.min(9) as u8) } else { None });
    let single = tmp.files.is_empty() && num_in_mem < 2;
    if !single {
        // bam_sort_core_ext, before bam_merge_simple opens the output (at hts_verbose >= 2).
        if crate::hts::log_enabled(2) {
            eprintln!("[bam_sort_core] merging from {} files and {} in-memory blocks...", tmp.files.len(), num_in_mem);
        }
    }
    let mut sink = match Sink::open(&fnout, out_fmt, lvl, threads_io, oo.sam_bgzf, Some((&oo, out_ref.clone()))) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("samtools sort: failed to create \"{fnout}\": {e}");
            return 1;
        }
    };
    // --rs-also-output: the same header and records into a second file (this port only)
    let mut also = match crate::alnout::AlsoOut::open("sort", &also_opts, threads_io, out_ref.clone(), write_index) {
        Ok(a) => a,
        Err(()) => return 1,
    };
    if !no_pg && h.add_pg_line(Some(&crate::arg_list())).is_err() {
        eprintln!("samtools sort: failed to add PG line to the header");
        return 1;
    }
    if write_index {
        sink.index_on_the_fly(&fnout, h.names.len());
    }
    if sink.header(&h).is_err() {
        eprintln!("samtools sort: failed to write header to \"{fnout}\"");
        return 1;
    }
    if let Some(a) = also.as_mut()
        && a.header(&h).is_err()
    {
        return 1;
    }
    // write_buffer (one block in memory) fails to bam_sort_core_ext's "failed to create", with the errno suffix
    // when errno is still ENOENT (`enoent`); bam_merge_simple fails without a message.
    let single_failed = |single: bool| {
        if single && enoent {
            eprintln!("samtools sort: failed to create \"{fnout}\": No such file or directory");
        } else if single {
            eprintln!("samtools sort: failed to create \"{fnout}\"");
        }
    };
    let idx = if !write_index {
        None
    } else if let Some(r) = sink.cram_auto_index(&fnout) {
        // a CRAM's .crai: kept by the writer and written at close
        if r.is_err() {
            let _ = sink.close();
            single_failed(single);
            return 1;
        }
        None
    } else {
        match crate::alnout::auto_index(&fnout, sink.is_bgzf(), enoent) {
            Some(i) => Some(i),
            None => {
                let _ = sink.close();
                single_failed(single);
                return 1;
            }
        }
    };
    let mut check = idx.as_ref().map(|i| crate::alnout::IdxCheck::new(&h, i.1, matches!(sink, Sink::Bam(..))));
    // each record after it is written: the index checks, and the second output
    let has_check = check.is_some() || also.is_some();
    let mut each = |hh: &Header, b: &Record| -> Result<(), ()> {
        if let Some(c) = check.as_mut() {
            c.push(hh, b)?;
        }
        if let Some(a) = also.as_mut() {
            a.write(hh, b)?;
        }
        Ok(())
    };
    let r = on_chunk!(&chunk, chunk => if single {
        // write_buffer: a single block in memory.
        let ord = runs.first().map(|v| v.as_slice()).unwrap_or(&[]);
        write_ordered(&h, chunk, ord, n_threads, &mut sink, has_check, &mut each)
    } else if tmp.files.is_empty() && order == Order::Coordinate && n_threads > 1 {
        write_ordered(&h, chunk, &runs[0], n_threads, &mut sink, has_check, &mut each)
    } else if threads_io > 0 {
        let srcs = std::mem::take(&mut tmp.files);
        merge_sources_mt(order, &h, &srcs, chunk, &runs, &nkeys, nskip, threads_io, &mut sink, has_check, &mut each)
    } else {
        let srcs = std::mem::take(&mut tmp.files);
        merge_sources(order, &h, &srcs, chunk, &runs, threads_io, &mut |hh, b| {
            sink.write(hh, b)?;
            each(hh, b)
        })
    });
    if let Err(e) = r {
        eprintln!("samtools sort: failed writing to \"{fnout}\": {e}");
        let _ = sink.close();
        return 1;
    }
    let indexed = match sink.close_index() {
        Ok(i) => i,
        Err(()) => {
            eprintln!("samtools sort: error closing output file \"{fnout}\"");
            return 1;
        }
    };
    if let Some(idx) = idx.as_ref().filter(|_| !indexed)
        // bam_sort_core_ext threads its output only with more than one thread.
        && crate::alnout::save_index("merge: writing index failed", &fnout, idx, if n_threads > 1 { n_threads } else { 0 }).is_err()
    {
        single_failed(single);
        return 1;
    }
    // the second output (--rs-also-output) closed after the first, its index written as the first one's
    if let Some(a) = also.take()
        && a.close("merge: writing index failed").is_err()
    {
        return 1;
    }
    // The records are no longer needed; skip freeing them one by one.
    std::mem::forget(chunk);
    0
}

/// complain_about_memory_setting
fn complain_about_memory_setting(mut max_mem: usize) {
    let mut suffix = "";
    const NINE_K: usize = 9 << 10;
    if max_mem > NINE_K {
        max_mem >>= 10;
        suffix = "K";
    }
    if max_mem > NINE_K {
        max_mem >>= 10;
        suffix = "M";
    }
    eprint!(
        "[bam_sort] -m setting ({max_mem}{suffix} bytes) is less than the minimum required (1M).\n\n\
Trying to run with -m too small can lead to the creation of a very large number\n\
of temporary files.  This may make sort fail due to it exceeding limits on the\n\
number of files it can have open at the same time.\n\n\
Please check your -m parameter.  It should be an integer followed by one of the\n\
letters K (for kilobytes), M (megabytes) or G (gigabytes).  You should ensure it\n\
is at least the minimum above, and much higher if you are sorting a large file.\n"
    );
}

const MAX_TMP_FILES: usize = 64;

/// Temporary files of a sort ("<prefix>.%04d.bam", "-%03d" on a name clash).
struct TmpFiles {
    files: Vec<TempFile>,
    counter: u32,
}

impl TmpFiles {
    fn create(&mut self, prefix: &str) -> std::io::Result<(TempFile, Box<dyn std::io::Write + Send>)> {
        let n = self.counter;
        self.counter += 1;
        for tries in 0..=1000 {
            let path = if tries > 0 { format!("{prefix}.{n:04}-{tries:03}.bam") } else { format!("{prefix}.{n:04}.bam") };
            match TempFile::create(&path) {
                Ok((t, f)) => return Ok((t, Box::new(f))),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e),
            }
        }
        Err(std::io::Error::from(std::io::ErrorKind::AlreadyExists))
    }
}

/// bam_merge_simple: heap merge of temporary files (sources 0..n, read back as BAM) and in-memory
/// blocks (sources n..), smallest (key, source) first.
fn merge_sources<M: Recs>(
    order: Order,
    h: &Header,
    files: &[TempFile],
    mem: &M,
    runs: &[Vec<u32>],
    threads: usize,
    emit: &mut dyn FnMut(&Header, &Record) -> Result<(), ()>,
) -> Result<(), String> {
    let nf = files.len();
    let ns = nf + runs.len();
    let mut readers = Vec::with_capacity(nf);
    let mut cur: Vec<Record> = Vec::with_capacity(nf);
    let mut pos = vec![0usize; runs.len()];
    let mut live = vec![false; ns];
    for f in files {
        let src = f.read().map_err(|e| format!("fail to open \"{f}\": {e}"))?;
        let mut rd = Bgzf::new(src, threads);
        Header::read(&mut rd).map_err(|_| format!("failed to read header from \"{f}\""))?;
        readers.push(rd);
    }
    for i in 0..nf {
        let mut b = Record::default();
        live[i] = sam_read1(&mut readers[i], h, &mut b).map_err(|_| format!("failed to read first record from \"{}\"", files[i]))?;
        cur.push(b);
    }
    for (j, r) in runs.iter().enumerate() {
        live[nf + j] = !r.is_empty();
    }
    let less = |a: usize, b: usize, cur: &[Record], pos: &[usize]| -> bool {
        let rec = |i: usize| if i < nf { View::of(&cur[i]) } else { mem.view(runs[i - nf][pos[i - nf]] as usize) };
        heap_cmp(order, &rec(a), &rec(b)).then(a.cmp(&b)) == Ordering::Less
    };
    let mut heap: Vec<usize> = (0..ns).filter(|&i| live[i]).collect();
    // heapify
    let sift_down = |heap: &mut Vec<usize>, mut i: usize, cur: &[Record], pos: &[usize]| {
        let n = heap.len();
        loop {
            let l = 2 * i + 1;
            if l >= n {
                break;
            }
            let mut m = l;
            if l + 1 < n && less(heap[l + 1], heap[l], cur, pos) {
                m = l + 1;
            }
            if less(heap[m], heap[i], cur, pos) {
                heap.swap(m, i);
                i = m;
            } else {
                break;
            }
        }
    };
    for i in (0..heap.len() / 2).rev() {
        sift_down(&mut heap, i, &cur, &pos);
    }
    let mut tmp = Record::default();
    while let Some(&top) = heap.first() {
        let r = if top < nf { &cur[top] } else { mem.load(runs[top - nf][pos[top - nf]] as usize, &mut tmp) };
        emit(h, r).map_err(|_| "write".to_string())?;
        let more = if top < nf {
            sam_read1(&mut readers[top], h, &mut cur[top]).map_err(|_| format!("Error reading \"{}\"", files[top]))?
        } else {
            pos[top - nf] += 1;
            pos[top - nf] < runs[top - nf].len()
        };
        if !more {
            let last = heap.pop().unwrap();
            if !heap.is_empty() {
                heap[0] = last;
            }
        }
        if !heap.is_empty() {
            sift_down(&mut heap, 0, &cur, &pos);
        }
    }
    Ok(())
}

/// A temporary file's next records, read and decompressed by its reader thread (`read_batch`).
struct FileBatch {
    /// The file's reader, handed back for its next batch while there is more to read.
    rd: Option<Bgzf>,
    recs: Vec<Record>,
    /// coord_key of each record (coordinate order only).
    keys: Vec<u128>,
    /// name_key of each record (-n/-N only).
    nkeys: Vec<NKey>,
    /// The batch ends at the end of the file.
    end: bool,
    /// The batch ends at a record that could not be read.
    err: bool,
}

const BATCH_RECS: usize = 2048;
const BATCH_BYTES: usize = 1 << 19;

/// sam_read1 on a temporary file until a batch is full, the file ends or a read fails.
/// Records written already, kept for read_batch to read into (their buffers reused).
type Spare = crate::conc::sync::Arc<crate::conc::sync::Mutex<Vec<Record>>>;
const SPARE_MAX: usize = 1 << 16;

fn read_batch(mut rd: Bgzf, n_targets: i32, coord: bool, nk: Option<(usize, bool)>, spare: &Spare) -> FileBatch {
    let mut f = FileBatch { rd: None, recs: Vec::with_capacity(BATCH_RECS), keys: Vec::new(), nkeys: Vec::new(), end: false, err: false };
    if nk.is_some() {
        f.nkeys.reserve(BATCH_RECS);
    }
    if coord {
        f.keys.reserve(BATCH_RECS);
    }
    let mut old = {
        let mut sp = spare.lock().unwrap_or_else(|e| e.into_inner());
        let n = sp.len();
        sp.split_off(n.saturating_sub(BATCH_RECS))
    };
    let mut bytes = 0;
    while f.recs.len() < BATCH_RECS && bytes < BATCH_BYTES {
        let mut b = old.pop().unwrap_or_default();
        match b.read(&mut rd) {
            Ok(true) if b.tid < n_targets && b.tid >= -1 && b.mtid < n_targets && b.mtid >= -1 => {}
            Ok(false) => {
                f.end = true;
                break;
            }
            _ => {
                f.err = true;
                break;
            }
        }
        bytes += 36 + b.data.len();
        if coord {
            f.keys.push(coord_key(&View::of(&b)));
        }
        if let Some((skip, natural)) = nk {
            f.nkeys.push(name_key(&View::of(&b), skip, natural));
        }
        f.recs.push(b);
    }
    if !f.end && !f.err {
        f.rd = Some(rd);
    }
    f
}

/// A merged record on its way to the output: from a temporary file, or an in-memory record by index.
enum Item {
    Own(Record),
    Mem(u32),
}

/// A batch of merged records, as write_each reads it.
struct MergedBatch<'a, M> {
    mem: &'a M,
    batch: &'a [Item],
}

impl<M: Recs> Get for MergedBatch<'_, M> {
    #[inline(always)]
    fn get<'t>(&'t self, k: usize, tmp: &'t mut Record) -> &'t Record {
        match &self.batch[k] {
            Item::Own(r) => r,
            Item::Mem(i) => self.mem.load(*i as usize, tmp),
        }
    }
    #[inline(always)]
    fn ahead(&self, k: usize) {
        for step in 1..=M::STEPS {
            if let Some(Item::Mem(i)) = self.batch.get(k + step * AHEAD_RECS) {
                self.mem.prefetch(*i as usize, step);
            }
        }
    }
}

/// The sources' current records, as merge_sources_mt's heap compares them.
struct Heads<'a, M> {
    order: Order,
    mem: &'a M,
    runs: &'a [Vec<u32>],
    /// coord_key of the in-memory runs' records (coordinate order only).
    mkeys: Vec<Vec<u128>>,
    /// name_key of the in-memory runs' records (-n/-N only).
    nkeys: &'a [Vec<NKey>],
    pos: Vec<usize>,
    cur: Vec<FileBatch>,
    at: Vec<usize>,
}

impl<M: Recs> Heads<'_, M> {
    #[inline]
    fn rec(&self, i: usize) -> View<'_> {
        let nf = self.cur.len();
        if i < nf { View::of(&self.cur[i].recs[self.at[i]]) } else { self.mem.view(self.runs[i - nf][self.pos[i - nf]] as usize) }
    }

    #[inline]
    fn less(&self, a: usize, b: usize) -> bool {
        if self.order == Order::Coordinate {
            let nf = self.cur.len();
            let key = |i: usize| if i < nf { self.cur[i].keys[self.at[i]] } else { self.mkeys[i - nf][self.pos[i - nf]] };
            (key(a), a) < (key(b), b)
        } else if let Order::QueryName { natural } = self.order {
            let nf = self.cur.len();
            let key = |i: usize| if i < nf { &self.cur[i].nkeys[self.at[i]] } else { &self.nkeys[i - nf][self.pos[i - nf]] };
            nkey_cmp(key(a), || self.rec(a), key(b), || self.rec(b), natural).then(a.cmp(&b)) == Ordering::Less
        } else {
            heap_cmp(self.order, &self.rec(a), &self.rec(b)).then(a.cmp(&b)) == Ordering::Less
        }
    }
}

/// coord_key of every record of the in-memory runs, a run per thread.
fn run_keys<M: Recs>(mem: &M, runs: &[Vec<u32>]) -> Vec<Vec<u128>> {
    crate::conc::thread::scope(|sc| {
        let hs: Vec<_> = runs.iter().map(|r| sc.spawn(move || r.iter().map(|&i| coord_key(&mem.view(i as usize))).collect::<Vec<u128>>())).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    })
}

/// merge_sources with `threads` threads (bam_merge_simple with its thread pool): the temporary files read and
/// decompressed in batches on a thread each (FILE_AHEAD batches ahead), the merge on this thread (a loser tree that
/// picks what the heap's top would be), and the merged records written to `sink` on a thread
/// of their own as write_ordered writes them (encoded on threads, the blocks cut from those bytes as before). The
/// same records in the same order, and the same errors after the same records.
#[allow(clippy::too_many_arguments)]
fn merge_sources_mt<M: Recs>(
    order: Order,
    h: &Header,
    files: &[TempFile],
    mem: &M,
    runs: &[Vec<u32>],
    run_nkeys: &[Vec<NKey>],
    nskip: usize,
    threads: usize,
    sink: &mut Sink,
    has_each: bool,
    each: &mut (dyn FnMut(&Header, &Record) -> Result<(), ()> + Send),
) -> Result<(), String> {
    let nf = files.len();
    let ns = nf + runs.len();
    let coord = order == Order::Coordinate;
    let nk = if let Order::QueryName { natural } = order { Some((nskip, natural)) } else { None };
    let nt = h.n_targets();
    let spare: Spare = Default::default();
    let mut rds = Vec::with_capacity(nf);
    for f in files {
        let src = f.read().map_err(|e| format!("fail to open \"{f}\": {e}"))?;
        let mut rd = Bgzf::new_pooled(src);
        Header::read(&mut rd).map_err(|_| format!("failed to read header from \"{f}\""))?;
        rds.push(rd);
    }
    let out_len = 4096 * threads.max(1);
    crate::conc::thread::scope(|sc| {
        // A reader thread per file, a few batches ahead.
        let mut rxs = Vec::with_capacity(nf);
        for rd in rds {
            let (ftx, frx) = crate::conc::sync::mpsc::sync_channel::<FileBatch>(FILE_AHEAD);
            let sp = &spare;
            sc.spawn(move || {
                let mut rd = rd;
                loop {
                    let mut b = read_batch(rd, nt, coord, nk, sp);
                    let next = b.rd.take();
                    if ftx.send(b).is_err() {
                        break;
                    }
                    match next {
                        Some(r) => rd = r,
                        None => break,
                    }
                }
            });
            rxs.push(frx);
        }
        let mut hd = Heads {
            order,
            mem,
            runs,
            mkeys: if coord { run_keys(mem, runs) } else { Vec::new() },
            nkeys: run_nkeys,
            pos: vec![0; runs.len()],
            cur: Vec::with_capacity(nf),
            at: vec![0; nf],
        };
        for (i, rx) in rxs.iter().enumerate() {
            let b = rx.recv().unwrap();
            if b.recs.is_empty() && b.err {
                return Err(format!("failed to read first record from \"{}\"", files[i]));
            }
            hd.cur.push(b);
        }
        let live: Vec<bool> = (0..ns).map(|i| if i < nf { !hd.cur[i].recs.is_empty() } else { !runs[i - nf].is_empty() }).collect();
        let mut lt = LoserTree::new(&hd, live);
        let (tx, rx) = crate::conc::sync::mpsc::sync_channel::<Vec<Item>>(1);
        let (btx, brx) = crate::conc::sync::mpsc::channel::<Vec<Item>>();
        let spare = &spare;
        let w = sc.spawn(move || -> Result<(), String> {
            let mut bufs = Vec::new();
            for mut batch in rx {
                write_each(h, batch.len(), &MergedBatch { mem, batch: &batch }, threads, sink, has_each, each, &mut bufs)?;
                let mut sp = spare.lock().unwrap_or_else(|e| e.into_inner());
                for it in batch.drain(..) {
                    if let Item::Own(r) = it
                        && sp.len() < SPARE_MAX
                    {
                        sp.push(r);
                    }
                }
                drop(sp);
                let _ = btx.send(batch);
            }
            Ok(())
        });
        let mut out: Vec<Item> = Vec::with_capacity(out_len);
        let send = |out: &mut Vec<Item>| -> Result<(), String> {
            let fresh = brx.try_recv().unwrap_or_else(|_| Vec::with_capacity(out_len));
            tx.send(std::mem::replace(out, fresh)).map_err(|_| "write".to_string())
        };
        let r = (|| -> Result<(), String> {
            while let Some(top) = lt.winner() {
                let more = if top < nf {
                    let r = std::mem::take(&mut hd.cur[top].recs[hd.at[top]]);
                    out.push(Item::Own(r));
                    hd.at[top] += 1;
                    loop {
                        let c = &hd.cur[top];
                        if hd.at[top] < c.recs.len() {
                            break true;
                        }
                        if c.err {
                            // As sam_read1 after the record before: what is merged so far is written first.
                            send(&mut out)?;
                            return Err(format!("Error reading \"{}\"", files[top]));
                        }
                        if c.end {
                            break false;
                        }
                        hd.cur[top] = rxs[top].recv().map_err(|_| format!("Error reading \"{}\"", files[top]))?;
                        hd.at[top] = 0;
                    }
                } else {
                    let j = top - nf;
                    out.push(Item::Mem(runs[j][hd.pos[j]]));
                    hd.pos[j] += 1;
                    hd.pos[j] < runs[j].len()
                };
                if out.len() >= out_len {
                    send(&mut out)?;
                }
                lt.replay(&hd, more);
            }
            if !out.is_empty() {
                send(&mut out)?;
            }
            Ok(())
        })();
        drop(tx);
        drop(rxs);
        match w.join().unwrap() {
            Err(e) => Err(e),
            Ok(()) => r,
        }
    })
}

/// Batches a temporary file's reader thread may have ready ahead of the merge.
const FILE_AHEAD: usize = 2;

/// A tournament (loser) tree over the merge's sources: the winner is the smallest (key, source) of the live
/// sources, as the heap's top is; replaying the winner's path after it advances takes one comparison per level.
struct LoserTree {
    /// Leaves rounded up to a power of two.
    k: usize,
    /// tree[0]: the winner; tree[1..k]: the loser at each inner node.
    tree: Vec<usize>,
    live: Vec<bool>,
}

impl LoserTree {
    fn new<M: Recs>(hd: &Heads<M>, live: Vec<bool>) -> Self {
        let n = live.len();
        let k = n.next_power_of_two().max(2);
        let mut lt = LoserTree { k, tree: vec![usize::MAX; k], live };
        // Winners of each node, bottom up.
        let mut win = vec![usize::MAX; 2 * k];
        for i in 0..k {
            win[k + i] = if i < n { i } else { usize::MAX };
        }
        for node in (1..k).rev() {
            let (a, b) = (win[2 * node], win[2 * node + 1]);
            if lt.less(hd, b, a) {
                win[node] = b;
                lt.tree[node] = a;
            } else {
                win[node] = a;
                lt.tree[node] = b;
            }
        }
        lt.tree[0] = win[1];
        lt
    }

    /// Source `a` before `b`: a dead or padding source never is.
    #[inline]
    fn less<M: Recs>(&self, hd: &Heads<M>, a: usize, b: usize) -> bool {
        let la = a < self.live.len() && self.live[a];
        let lb = b < self.live.len() && self.live[b];
        match (la, lb) {
            (false, _) => false,
            (true, false) => true,
            (true, true) => hd.less(a, b),
        }
    }

    #[inline]
    fn winner(&self) -> Option<usize> {
        let w = self.tree[0];
        (w < self.live.len() && self.live[w]).then_some(w)
    }

    /// After the winner took its next record (`more`) or ran out.
    fn replay<M: Recs>(&mut self, hd: &Heads<M>, more: bool) {
        let mut w = self.tree[0];
        if !more {
            self.live[w] = false;
        }
        let mut node = (w + self.k) / 2;
        while node >= 1 {
            let t = self.tree[node];
            if self.less(hd, t, w) {
                self.tree[node] = w;
                w = t;
            }
            node /= 2;
        }
        self.tree[0] = w;
    }
}

// ---------------------------------------------------------------- merge

/// POSIX srand48/lrand48 (48-bit LCG), as hts_srand48/hts_lrand48 use on Unix.
struct Rand48(u64);

impl Rand48 {
    fn new(seed: i64) -> Self {
        Rand48((((seed as u64) & 0xffff_ffff) << 16) | 0x330e)
    }
    fn lrand48(&mut self) -> u64 {
        self.0 = (0x5_deec_e66du64.wrapping_mul(self.0).wrapping_add(0xb)) & 0xffff_ffff_ffff;
        self.0 >> 17
    }
}

struct Trans {
    tid_trans: Vec<i32>,
    rg_trans: HashMap<Vec<u8>, Option<Vec<u8>>>,
    pg_trans: HashMap<Vec<u8>, Option<Vec<u8>>>,
    lost_coord_sort: bool,
}

struct Merged {
    hdr: Header,
    out_rg: Vec<u8>,
    out_pg: Vec<u8>,
    out_co: Vec<u8>,
    rg_ids: HashSet<Vec<u8>>,
    pg_ids: HashSet<Vec<u8>>,
    have_hd: bool,
}

/// gen_unique_id
fn gen_unique_id(prefix: &[u8], existing: &HashSet<Vec<u8>>, always: bool, rng: &mut Rand48) -> Vec<u8> {
    if !always && !existing.contains(prefix) {
        return prefix.to_vec();
    }
    loop {
        let mut d = prefix.to_vec();
        d.extend_from_slice(format!("-{:08X}", rng.lrand48()).as_bytes());
        if !existing.contains(&d) {
            return d;
        }
    }
}

/// sam_hdr_add_lines on the merged header.
fn add_lines(h: &mut Header, lines: &[u8]) -> Result<(), ()> {
    if lines.is_empty() {
        return Ok(());
    }
    h.hrecs_mut()?.parse_lines(lines)?;
    h.rebuild_target_arrays();
    Ok(())
}

/// trans_rg_pg: returns the translated header lines.
fn trans_rg_pg(
    is_rg: bool,
    tr: &mut Header,
    merge: bool,
    known: &mut HashSet<Vec<u8>>,
    map: &mut HashMap<Vec<u8>, Option<Vec<u8>>>,
    rng: &mut Rand48,
) -> Result<Vec<Vec<u8>>, ()> {
    let ty: &[u8] = if is_rg { b"RG" } else { b"PG" };
    let hr = tr.hrecs_mut()?;
    let n = hr.count_lines(ty);
    let mut lines = Vec::new();
    for i in 0..n {
        let line = hr.find_type_pos(ty, i).ok_or(())?;
        let orig = hr.tag_value(line, b"ID").ok_or(())?;
        let mut not_found = !known.contains(&orig);
        let (transformed, changed) = if not_found || merge {
            (orig.clone(), false)
        } else {
            not_found = true;
            (gen_unique_id(&orig, known, true, rng), true)
        };
        if not_found {
            let l = hr.find_type_id(ty, Some(b"ID"), &orig).ok_or(())?;
            let mut text = hr.line_text(l);
            if changed {
                let p = text.windows(4).position(|w| w == b"\tID:").ok_or(())? + 4;
                let mut e = p;
                while e < text.len() && text[e] >= b'\n' {
                    e += 1;
                }
                text.splice(p..e, transformed.iter().copied());
            }
            lines.push(text);
            known.insert(transformed.clone());
        }
        map.insert(orig, Some(transformed));
    }
    Ok(lines)
}

/// finish_rg_pg: fixes PG:/PP: references and appends the lines.
fn finish_rg_pg(is_rg: bool, lines: Vec<Vec<u8>>, pg_map: &HashMap<Vec<u8>, Option<Vec<u8>>>, out: &mut Vec<u8>) {
    let search: &[u8] = if is_rg { b"\tPG:" } else { b"\tPP:" };
    for line in lines {
        let lc = match line.iter().position(|&c| c == 0) {
            Some(p) => &line[..p],
            None => &line[..],
        };
        let mut pos = None;
        if let Some(p) = lc.windows(4).position(|w| w == search) {
            let id0 = p + 4;
            let e = lc[id0..].iter().position(|&c| c == b'\t').map(|x| id0 + x).unwrap_or(lc.len());
            match pg_map.get(&lc[id0..e]) {
                Some(Some(new)) => pos = Some((id0, e, new.clone())),
                Some(None) => pos = Some((id0, e, Vec::new())),
                None => eprintln!(
                    "[W::finish_rg_pg] Tag {}{} not found in @PG records",
                    String::from_utf8_lossy(&search[1..]),
                    String::from_utf8_lossy(&lc[id0..e])
                ),
            }
        }
        match pos {
            Some((a, b, new)) => {
                out.extend_from_slice(&lc[..a]);
                out.extend_from_slice(&new);
                out.extend_from_slice(&lc[b..]);
            }
            None => out.extend_from_slice(lc),
        }
        out.push(b'\n');
    }
}

/// trans_tbl_init
fn trans_tbl_init(m: &mut Merged, tr: &mut Header, merge_rg: bool, merge_pg: bool, rng: &mut Rand48) -> Result<Trans, ()> {
    let mut t = Trans { tid_trans: Vec::new(), rg_trans: HashMap::new(), pg_trans: HashMap::new(), lost_coord_sort: false };
    // trans_tbl_add_hd
    if !m.have_hd {
        let hr = tr.hrecs_mut()?;
        if let Some(hd) = hr.find_type_id(b"HD", None, b"") {
            let line = hr.line_text(hd);
            add_lines(&mut m.hdr, &line)?;
            m.have_hd = true;
        }
    }
    // trans_tbl_add_sq
    let n = tr.hrecs_mut()?.nref();
    let mut min_tid = -1;
    for i in 0..n {
        let hr = tr.hrecs_mut()?;
        let line = hr.find_type_pos(b"SQ", i).ok_or(())?;
        let Some(sn) = hr.tag_value(line, b"SN") else {
            eprintln!("samtools merge: failed to get @SQ SN #{} from header", i + 1);
            return Err(());
        };
        let mut trans_tid = m.hdr.name2tid(&sn);
        if trans_tid < -1 {
            return Err(());
        }
        if trans_tid < 0 {
            let l = hr.find_type_id(b"SQ", Some(b"SN"), &sn).ok_or(())?;
            let text = hr.line_text(l);
            trans_tid = m.hdr.hrecs_mut()?.nref() as i32;
            add_lines(&mut m.hdr, &text)?;
        }
        t.tid_trans.push(trans_tid);
        if trans_tid > min_tid {
            min_tid = trans_tid;
        } else {
            t.lost_coord_sort = true;
        }
    }
    let rg_lines = trans_rg_pg(true, tr, merge_rg, &mut m.rg_ids, &mut t.rg_trans, rng)?;
    let pg_lines = trans_rg_pg(false, tr, merge_pg, &mut m.pg_ids, &mut t.pg_trans, rng)?;
    finish_rg_pg(true, rg_lines, &t.pg_trans, &mut m.out_rg);
    finish_rg_pg(false, pg_lines, &t.pg_trans, &mut m.out_pg);
    let hr = tr.hrecs_mut()?;
    let nco = hr.count_lines(b"CO");
    for i in 0..nco {
        let l = hr.find_type_pos(b"CO", i).ok_or(())?;
        m.out_co.extend_from_slice(&hr.line_text(l));
        m.out_co.push(b'\n');
    }
    Ok(t)
}

/// bam_aux_del + bam_aux_append("XX", 'Z', value) when `new` is Some; plain delete when None.
fn aux_replace_z(b: &mut Record, at: usize, key: [u8; 2], new: Option<&[u8]>) {
    let end = b.data.len();
    let next = skip_aux(&b.data, at, end).unwrap_or(end);
    b.data.drain(at - 2..next);
    if let Some(v) = new {
        b.data.extend_from_slice(&key);
        b.data.push(b'Z');
        b.data.extend_from_slice(v);
        b.data.push(0);
    }
}

/// bam_translate
fn bam_translate(b: &mut Record, t: &mut Trans) {
    if b.tid >= 0 {
        b.tid = t.tid_trans[b.tid as usize];
    }
    if b.mtid >= 0 {
        b.mtid = t.tid_trans[b.mtid as usize];
    }
    for (key, which) in [(*b"RG", 0), (*b"PG", 1)] {
        let Ok(Some(at)) = b.aux_get(key) else { continue };
        let ty = b.data[at];
        let decoded = if ty == b'Z' || ty == b'H' {
            let v = &b.data[at + 1..];
            Some(v[..v.iter().position(|&c| c == 0).unwrap_or(v.len())].to_vec())
        } else {
            None
        };
        let table = if which == 0 { &mut t.rg_trans } else { &mut t.pg_trans };
        let Some(dec) = decoded else { continue };
        match table.get(&dec) {
            Some(tr) => {
                let tr = tr.clone();
                aux_replace_z(b, at, key, tr.as_deref());
            }
            None => {
                eprintln!(
                    "[bam_translate] {} tag \"{}\" on read \"{}\" encountered with no corresponding entry in header, tag lost. Unknown tags are only reported once per input file for each tag ID.",
                    String::from_utf8_lossy(&key),
                    String::from_utf8_lossy(&dec),
                    String::from_utf8_lossy(b.qname())
                );
                table.insert(dec, None);
                aux_replace_z(b, at, key, None);
            }
        }
    }
}

pub fn merge_main(args: &[Vec<u8>]) -> i32 {
    let longs = [
        lo("threads", Required, b'@' as i32),
        lo("no-PG", No, 1),
        lo("template-coordinate", No, 2),
        lo("output-fmt", Required, b'O' as i32),
        lo("input-fmt", Required, 1000),
        lo("input-fmt-option", Required, 1005),
        lo("reference", Required, 1001),
        lo("write-index", No, 1002),
        lo("verbosity", Required, 1003),
        lo("output-fmt-option", Required, 1004),
    ];
    let usage = || eprint!("{}", crate::usage::merge());
    let mut oo = crate::alnout::OutOpts::default();
    let mut out_fmt = OutFmt::Auto;
    if args.len() == 1 {
        return crate::usage::print(&crate::usage::merge(), true, 0);
    }
    let p = match getopt_long(args, "h:nNru1R:o:f@:l:cps:b:O:t:XL:", &longs) {
        Ok(p) => p,
        Err(_) => {
            usage();
            return 1;
        }
    };
    let mut fnout: Option<String> = None;
    let mut order = Order::Coordinate;
    let mut natural = true;
    let (mut merge_rg, mut merge_pg, mut force, mut uncomp) = (false, false, false, false);
    let mut level: i64 = -1;
    let mut no_pg = false;
    let mut write_index = false;
    let mut nthreads = 0usize;
    let mut filter: Option<Vec<u8>> = None;
    // --reference is the CRAM inputs' reference, and a CRAM output's (sam_opts.c adds it to ga.in and ga.out)
    let mut reference: Option<String> = None;
    let mut out_ref: Option<String> = None;
    let mut seed: i64 = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs() as i64).unwrap_or(0);
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        match c {
            c if c == b'o' as i32 => fnout = Some(String::from_utf8_lossy(&a).into_owned()),
            c if c == b'N' as i32 => {
                natural = false;
                order = Order::QueryName { natural };
            }
            c if c == b'n' as i32 => order = Order::QueryName { natural },
            c if c == b'f' as i32 => force = true,
            c if c == b'1' as i32 => level = 1,
            c if c == b'u' as i32 => {
                uncomp = true;
                level = 0;
            }
            c if c == b'l' as i32 => match parse_int(&a).filter(|v| i32::try_from(*v).is_ok()) {
                Some(v) => level = v,
                None => {
                    eprintln!("Invalid compression level");
                    return 1;
                }
            },
            c if c == b'c' as i32 => merge_rg = true,
            c if c == b'p' as i32 => merge_pg = true,
            c if c == b's' as i32 => {
                let (v, n) = strtol(&a, 10);
                if n == 0 || n != a.len() {
                    eprintln!("Invalid random seed");
                    return 1;
                }
                seed = v;
            }
            1 => no_pg = true,
            c if c == b'@' as i32 => match parse_int(&a).filter(|v| i32::try_from(*v).is_ok()) {
                Some(v) => nthreads = v.max(0) as usize,
                None => {
                    eprintln!("Invalid threads value.");
                    return 1;
                }
            },
            1002 => write_index = true,
            1003 => {
                if !crate::hts::parse_verbosity(&a) {
                    usage();
                    return 1;
                }
            }
            1004 => {
                if oo.output_fmt_option(&a).is_err() {
                    usage();
                    return 1;
                }
            }
            1005 => match crate::alnout::input_fmt_option("merge", &a, &mut reference, &mut filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => {
                    usage();
                    return 1;
                }
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            },
            c if c == b'O' as i32 => {
                if oo.output_fmt(&a).is_err() {
                    usage();
                    return 1;
                }
                out_fmt = match oo.fmt.as_deref() {
                    Some(b"bam") => OutFmt::Bam,
                    Some(b"sam") => OutFmt::Sam,
                    Some(b"sam.gz") => OutFmt::SamGz,
                    Some(b"cram") => OutFmt::Cram,
                    _ => {
                        eprintln!("samtools merge: output format not supported by this port");
                        return 1;
                    }
                };
            }
            // --input-fmt is declared with '-' in SAM_OPT_GLOBAL_OPTIONS: getopt_long returns '?' for it.
            1000 => {
                usage();
                return 1;
            }
            1001 => {
                reference = Some(String::from_utf8_lossy(&a).into_owned());
                out_ref = reference.clone();
            }
            _ => {
                eprintln!("samtools merge: option not supported by this port");
                return 1;
            }
        }
    }
    if let Order::QueryName { .. } = order {
        order = Order::QueryName { natural };
    }
    let mut operands: Vec<String> = p.operands.iter().map(|v| String::from_utf8_lossy(v).into_owned()).collect();
    if fnout.is_none() && !operands.is_empty() {
        fnout = Some(operands.remove(0));
    }
    let Some(fnout) = fnout else {
        eprintln!("samtools merge: You must at least specify the output file");
        usage();
        return 1;
    };
    let arg_list = crate::arg_list();
    let mut rng = Rand48::new(seed);
    if !force && fnout != "-" && std::fs::metadata(&fnout).map(|m| m.is_file()).unwrap_or(false) {
        eprintln!("[bam_merge] File '{fnout}' exists. Please apply '-f' to overwrite. Abort.");
        return 1;
    }
    if operands.is_empty() {
        eprintln!("samtools merge: You must specify at least one (and usually two or more) input files");
        usage();
        return 1;
    }
    if crate::alnout::output_is_input("merge", &fnout, operands.iter().map(String::as_str)) {
        return 1;
    }
    let n = operands.len();
    let mut merged = Merged {
        hdr: Header::empty(),
        out_rg: Vec::new(),
        out_pg: Vec::new(),
        out_co: Vec::new(),
        rg_ids: HashSet::new(),
        pg_ids: HashSet::new(),
        have_hd: false,
    };
    let mut readers = Vec::with_capacity(n);
    let mut hdrs = Vec::with_capacity(n);
    let mut trans = Vec::with_capacity(n);
    let mut resetorder = false;
    let (mut refs, mut refs_out): (Option<std::sync::Arc<crate::cram::refs::Refs>>, _) = (None, None);
    let mut refs_out_shared = true;
    for f in &operands {
        let (kind, compressed, mut src) = match crate::textin::open_detect(f) {
            Ok(s) => s,
            Err(e) => {
                let e = crate::cram::writer::strerror(&e);
                hts_err!("[E::hts_open_format] Failed to open file \"{f}\" : {e}");
                eprintln!("samtools merge: fail to open \"{f}\": {e}");
                return 1;
            }
        };
        let cram = src.peek(6).map(crate::cram::is_cram).unwrap_or(false);
        // samtools decompresses merge inputs on the calling thread; with -@ the port also reads them
        // with the multithreaded reader (same records, faster).
        let th = nthreads.min(2);
        let hin = if cram {
            // Decoded on this thread, as in samtools: a slice that fails is then reported when the merge comes to it.
            let c = crate::cram::CramReader::open(src, f).and_then(|mut c| match &reference {
                Some(r) if c.set_reference(r).is_err() => Err(crate::hts::bad_reference(f)),
                _ => Ok(c),
            });
            match c {
                Ok(c) => Some((c.header(), Rd::Cram(Box::new(c)))),
                Err(e) => {
                    eprintln!("samtools merge: fail to open \"{f}\": {}", crate::hts::strerror_text(e));
                    return 1;
                }
            }
        } else if kind == crate::textin::Kind::Sam {
            // SAM is parsed as samtools parses merge inputs: on one thread (sam_set_threads would change how a
            // line that does not parse is lost).
            crate::samin::SamIn::with_threads(src, compressed, 0).ok().and_then(|mut s| s.read_header().ok().map(|h| (h, Rd::Sam(s))))
        } else {
            let mut rd = Bgzf::new_st_errors(src, th);
            Header::read(&mut rd).ok().map(|h| (h, Rd::Bam(rd)))
        };
        let (mut hin, mut rd) = match hin {
            Some(h) => h,
            None => {
                eprintln!("samtools merge: failed to read header from \"{f}\"");
                return 1;
            }
        };
        let t = match trans_tbl_init(&mut merged, &mut hin, merge_rg, merge_pg, &mut rng) {
            Ok(t) => t,
            Err(_) => return 1,
        };
        if t.lost_coord_sort && order == Order::Coordinate {
            eprintln!("[bam_merge_core] Order of targets in file {f} caused coordinate sort to be lost");
            resetorder = true;
        }
        rd.set_filter(filter.as_deref());
        // CRAM files with the same targets share their reference sequences (CRAM_OPT_SHARED_REF), and if all the
        // inputs have them, so does a CRAM output.
        if (t.lost_coord_sort && order == Order::Coordinate) || trans.first().is_some_and(|t0: &Trans| t0.tid_trans != t.tid_trans) {
            refs = None;
            refs_out_shared = false;
        } else {
            if let Rd::Cram(c) = &mut rd {
                match &refs {
                    Some(r) => c.share_refs(r),
                    None => refs = Some(c.refs().clone()),
                }
            }
            if refs_out.is_none() {
                refs_out = refs.clone();
            }
        }
        trans.push(t);
        hdrs.push(hin);
        readers.push(rd);
    }
    if !merged.have_hd {
        eprintln!("[W::bam_merge_core2] No @HD tag found.");
    }
    // finish_merged_header
    {
        let h = &mut merged.hdr;
        if resetorder && merged.have_hd {
            let Ok(hr) = h.hrecs_mut() else { return 1 };
            if let Some(hd) = hr.find_type_id(b"HD", None, b"") {
                hr.remove_key(hd, b"SS");
                hr.remove_key(hd, b"GO");
                hr.vupdate(hd, &[(b"SO", b"unsorted")]);
            }
        }
        let (rg, pg, co) = (std::mem::take(&mut merged.out_rg), std::mem::take(&mut merged.out_pg), std::mem::take(&mut merged.out_co));
        if add_lines(h, &rg).is_err() || add_lines(h, &pg).is_err() || add_lines(h, &co).is_err() {
            return 1;
        }
    }
    let mut hout = merged.hdr;
    // First record of each file.
    let mut heads: Vec<Option<Record>> = Vec::with_capacity(n);
    let mut idx = 0u64;
    let mut hidx: Vec<u64> = vec![0; n];
    for i in 0..n {
        let mut b = Record::default();
        match readers[i].read(&hdrs[i], &mut b) {
            Ok(true) => {
                bam_translate(&mut b, &mut trans[i]);
                hidx[i] = idx;
                idx += 1;
                heads.push(Some(b));
            }
            Ok(false) => heads.push(None),
            Err(_) => {
                eprintln!("samtools merge: failed to read first record from \"{}\"", operands[i]);
                return 1;
            }
        }
    }
    let lvl = oo.level(if level >= 0 { Some(level.min(9) as u8) } else { None });
    let threads = if uncomp { 0 } else { nthreads };
    let mut sink = match Sink::open(&fnout, out_fmt, lvl, threads, oo.sam_bgzf, Some((&oo, out_ref))) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("samtools merge: failed to create \"{fnout}\": {e}");
            return 1;
        }
    };
    if !no_pg && hout.add_pg_line(Some(&arg_list)).is_err() {
        eprintln!("samtools merge: failed to add PG line to the header of \"{fnout}\"");
        return 1;
    }
    if sink.header(&hout).is_err() {
        eprintln!("samtools merge: failed to write header to \"{fnout}\"");
        return 1;
    }
    // auto_index: no message of merge's own when there is no index to write (standard output).
    let out_idx = if !write_index {
        None
    } else if let Some(r) = sink.cram_auto_index(&fnout) {
        // a CRAM's .crai: kept by the writer and written at close
        if r.is_err() {
            let _ = sink.close();
            return 1;
        }
        None
    } else {
        match crate::alnout::auto_index(&fnout, sink.is_bgzf(), true) {
            Some(i) => Some(i),
            None => {
                let _ = sink.close();
                return 1;
            }
        }
    };
    if let (Sink::Cram(o), true, Some(r)) = (&mut sink, refs_out_shared, &refs_out) {
        o.share_refs(r);
    }
    let mut check = out_idx.as_ref().map(|i| crate::alnout::IdxCheck::new(&hout, i.1, matches!(sink, Sink::Bam(..))));
    // Heap merge: smallest (key, file, record index) first.
    loop {
        let mut best: Option<usize> = None;
        for i in 0..n {
            let Some(b) = &heads[i] else { continue };
            best = match best {
                None => Some(i),
                Some(j) => {
                    let bj = heads[j].as_ref().unwrap();
                    let c = heap_cmp(order, &View::of(b), &View::of(bj)).then(i.cmp(&j)).then(hidx[i].cmp(&hidx[j]));
                    if c == Ordering::Less { Some(i) } else { Some(j) }
                }
            };
        }
        let Some(i) = best else { break };
        let b = heads[i].as_mut().unwrap();
        if sink.write(&hout, b).is_err() || check.as_mut().is_some_and(|c| c.push(&hout, b).is_err()) {
            eprintln!("samtools merge: failed writing to \"{fnout}\"");
            let _ = sink.close();
            return 1;
        }
        match readers[i].read(&hdrs[i], b) {
            Ok(true) => {
                bam_translate(b, &mut trans[i]);
                hidx[i] = idx;
                idx += 1;
            }
            Ok(false) => heads[i] = None,
            Err(_) => {
                eprintln!("samtools merge: \"{}\" is truncated", operands[i]);
                let _ = sink.close();
                return 1;
            }
        }
    }
    hout.hrecs.as_ref();
    if sink.close().is_err() {
        eprintln!("samtools merge: error closing output file \"{fnout}\"");
        return 1;
    }
    if let Some(oi) = &out_idx
        && crate::alnout::save_index("merge: writing index failed", &fnout, oi, threads).is_err()
    {
        return 1;
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    // Two contigs of 200 bases, c and d.
    const C: &str = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCA\
        CGTCAATACGGTTCAATGCCCTACTGCATGCTCTTGTGGTTCATCTGCATGGAGAGGGTGGGCATGGGTGGGGGTGCTGGCCCGTGATCTGGACCTCCCA";
    const D: &str = "TCCACAGCTCATTGTACCGAGTGTAGAGAGGGGCTTGTCCTTCCAGATAGCGTTTCTGTTTCGGTGTAGGTGCTAATCGACTATGCTACTGCGGTTAACG\
        GGGATGGCAAGTACATTTTTTCGTAGATGTGCCTTGCTAACGAAAGTATTAAACACGTCCCTCACAATAGAATCATAGTTGGACGCGCGACGGCCGTTCC";

    fn run(main: fn(&[Vec<u8>]) -> i32, a: &[&str]) -> i32 {
        main(&a.iter().map(|s| s.as_bytes().to_vec()).collect::<Vec<_>>())
    }

    /// A directory with two sorted files of three reads each as 1/2.sam, .bam, .cram (against a.fa) and .nr.cram
    /// (without a reference), and b.fa, which has the two contigs' sequences the other way round.
    fn merge_inputs(name: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("samtools-rs-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        for (f, c, d) in [("a.fa", C, D), ("b.fa", D, C)] {
            std::fs::write(p(f), format!(">c\n{c}\n>d\n{d}\n")).unwrap();
            std::fs::write(p(&format!("{f}.fai")), "c\t200\t3\t200\t201\nd\t200\t207\t200\t201\n").unwrap();
        }
        for (i, sm, reads) in [(1, "x", [("r1", "c", 1), ("r2", "c", 50), ("r3", "d", 7)]), (2, "y", [("q1", "c", 20), ("q2", "d", 1), ("q3", "d", 90)])] {
            let mut t = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:200\n@SQ\tSN:d\tLN:200\n@RG\tID:g\tSM:{sm}\n");
            for (n, c, pos) in reads {
                t += &format!("{}\tRG:Z:g\n", line(n, c, pos));
            }
            let sam = p(&format!("{i}.sam"));
            std::fs::write(&sam, t).unwrap();
            let view = |o: String, a: &[&str]| assert_eq!(run(crate::view::main, &[&["view", "--no-PG", "-o", &o], a, &[&sam]].concat()), 0);
            view(p(&format!("{i}.bam")), &["-b"]);
            view(p(&format!("{i}.cram")), &["-C", "-T", &p("a.fa")]);
            view(p(&format!("{i}.nr.cram")), &["-C", "--output-fmt-option", "no_ref=1"]);
        }
        d
    }

    /// A read's SAM line up to the tags.
    fn line(n: &str, c: &str, pos: usize) -> String {
        let seq = if c == "c" { C } else { D };
        format!("{n}\t0\t{c}\t{pos}\t60\t20M\t*\t0\t0\t{}\t{}", &seq[pos - 1..pos + 19], "I".repeat(20))
    }

    /// merge reads CRAM, alone and together with BAM and SAM: the header and records are samtools 1.25's (MD and NM
    /// computed for the reads that come from a CRAM, M5 and UR when the first file has them).
    #[test]
    fn merge_reads_cram() {
        let d = merge_inputs("mergecram");
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        let reads = [("r1", "c", 1), ("q1", "c", 20), ("r2", "c", 50), ("q2", "d", 1), ("r3", "d", 7), ("q3", "d", 90)];
        for (a, b) in [("1.cram", "2.cram"), ("1.cram", "2.bam"), ("1.bam", "2.cram"), ("1.sam", "2.cram"), ("1.nr.cram", "2.cram"), ("1.bam", "2.sam")] {
            let m5 = |m: &str| if a == "1.cram" { format!("\tM5:{m}\tUR:{}", p("a.fa")) } else { String::new() };
            let (mc, md) = (m5("e8ecb131ae930d437fd93bdff81342a5"), m5("a045f65a079531ebd501aa91334056e0"));
            let mut want = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:200{mc}\n@SQ\tSN:d\tLN:200{md}\n@RG\tID:g\tSM:x\n@RG\tID:g-055424A4\tSM:y\n");
            for (n, c, pos) in reads {
                let (f, rg) = if n.starts_with('r') { (a, "g") } else { (b, "g-055424A4") };
                let md = if f.len() == 6 && f.ends_with(".cram") { "\tMD:Z:20\tNM:i:0" } else { "" };
                want += &format!("{}{md}\tRG:Z:{rg}\n", line(n, c, pos));
            }
            for extra in [&[][..], &["--reference", &p("a.fa")], &["-@", "2"]] {
                let o = p("o.sam");
                assert_eq!(run(merge_main, &[&["merge", "--no-PG", "-s", "1", "-f", "-o", &o], extra, &[&p(a), &p(b)]].concat()), 0);
                assert_eq!(std::fs::read_to_string(&o).unwrap(), want, "{a} {b} {extra:?}");
            }
        }
        // the wrong reference, none at all, and --input-fmt, which is merge's usage
        let (c1, c2) = (p("1.cram"), p("2.cram"));
        for bad in [["--reference", &p("b.fa")], ["--reference", &p("nope.fa")], ["--input-fmt", "cram"]] {
            assert_eq!(run(merge_main, &["merge", "-f", bad[0], bad[1], "-o", &p("o.sam"), &c1, &c2]), 1, "{bad:?}");
        }
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// merge writing CRAM: the bytes of samtools 1.25's files, but for the file definition's id (the output's name).
    #[test]
    fn merge_writes_cram() {
        let d = merge_inputs("mergecramout");
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        let merge = |a: &[&str]| run(merge_main, &[&["merge", "--no-PG", "-s", "1", "-f", "-o", &p("o.cram")], a].concat());
        for (a, len, md5) in [(&["--write-index", "--output-fmt-option", "no_ref=1"][..], 965, "8ae5bbd3dd9502892b40299d96af4fe6"), (&[], 1016, "7f6c5b652aafae6c1de64ed6fa2fa1ce")] {
            for threads in [&[][..], &["-@", "2"]] {
                assert_eq!(merge(&[a, threads, &[&p("1.nr.cram"), &p("2.nr.cram")]].concat()), 0);
                let mut o = std::fs::read(p("o.cram")).unwrap();
                o[6..26].fill(0);
                let hex: String = crate::cram::md5::md5(&o).iter().map(|x| format!("{x:02x}")).collect();
                assert_eq!((o.len(), hex.as_str()), (len, md5), "{a:?} {threads:?}");
            }
        }
        let mut crai = String::new();
        std::io::Read::read_to_string(&mut crate::textin::Gunzip::new(std::fs::File::open(p("o.cram.crai")).unwrap()).unwrap(), &mut crai).unwrap();
        assert_eq!(crai, "0\t1\t69\t209\t189\t152\n1\t1\t109\t568\t189\t152\n");
        // The output is encoded against the first CRAM's reference when every input has the same targets, whatever
        // reference= it was given for itself: with b.fa the header keeps the input's M5 and the file is a.fa's.
        let out = format!("reference={}", p("b.fa"));
        let out = ["--output-fmt-option", out.as_str()];
        assert_eq!(merge(&[&out[..], &[&p("1.cram"), &p("2.bam")]].concat()), 0);
        for (r, want) in [("a.fa", 0), ("b.fa", 1)] {
            assert_eq!(run(crate::view::main, &["view", "-T", &p(r), "-o", &p("v.sam"), &p("o.cram")]), want, "{r}");
        }
        // a BAM first: the header has b.fa's M5, which the CRAM's reference does not match
        assert_eq!(merge(&[&out[..], &[&p("1.bam"), &p("2.cram")]].concat()), 1);
        assert_eq!(merge(&[&out[..], &[&p("1.bam"), &p("2.bam")]].concat()), 0);
        std::fs::remove_dir_all(&d).unwrap();
    }

    fn rec(tid: i32, pos: i64, flag: u16) -> Record {
        Record { tid, pos, flag, ..Default::default() }
    }

    fn named(name: &[u8], flag: u16) -> Record {
        let mut data = name.to_vec();
        data.push(0);
        let l = data.len();
        let extra = (4 - l % 4) % 4;
        data.resize(l + extra, 0);
        Record { l_qname: (l + extra) as u16, l_extranul: extra as u8, flag, data, ..Default::default() }
    }

    fn dense(recs: &[Record]) -> crate::sortmem::Dense {
        let mut d = crate::sortmem::Dense::default();
        recs.iter().for_each(|r| d.push(r));
        d
    }

    /// name keys order pairs as name_cmp does wherever they differ, and tie fully only where name_cmp ties.
    #[test]
    fn name_keys_agree_with_name_cmp() {
        let mut x: u64 = 0x1234_5678_9abc_def1;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let alpha = b"0000123456789:/-_AZaz.\x01\xff";
        for natural in [true, false] {
            for prefix in [&b""[..], b"A00742:381:H", b"r0", b"x9:"] {
                let fixed = [
                    &b"123456789012"[..], b"12345678", b"123456789", b"0000000001", b"1", b"01", b"", b":", b"-", b"9", b"A",
                    b"1234567890123456789012", b"99999999:1", b"100000000:1", b"0:0:0:0:0:0:0:0:0:0", b"2:2559:19176:24341",
                ];
                let mut recs: Vec<Record> = fixed
                    .iter()
                    .flat_map(|t| {
                        let mut nm = prefix.to_vec();
                        nm.extend_from_slice(t);
                        [named(&nm, 0x40), named(&nm, 0x80)]
                    })
                    .collect();
                recs.extend((0..600)
                    .map(|_| {
                        let len = (next() % 30) as usize;
                        let mut nm = prefix.to_vec();
                        for _ in 0..len {
                            nm.push(alpha[(next() % alpha.len() as u64) as usize]);
                        }
                        if next() % 9 == 0 {
                            nm.push(0);
                            nm.push(b'q');
                        }
                        let f = [0u16, 0x40, 0x80, 0x100, 0x800, 0x41, 0x81][(next() % 7) as usize];
                        named(&nm, f)
                    }));
                let skip = {
                    let mut m = None;
                    name_skip(&mut m, &recs, Order::QueryName { natural }, 3)
                };
                let keys: Vec<NKey> = recs.iter().map(|r| name_key(&View::of(r), skip, natural)).collect();
                for i in 0..recs.len() {
                    for j in 0..recs.len() {
                        let (a, b) = (View::of(&recs[i]), View::of(&recs[j]));
                        let want = name_cmp(&a, &b, natural).cmp(&0);
                        let got = nkey_cmp(&keys[i], || a, &keys[j], || b, natural);
                        assert_eq!(got, want, "{:?} {:?} skip {skip}", a.qname(), b.qname());
                    }
                }
                // The keyed block sort gives ks_mergesort's order with name_cmp.
                let mut want: Vec<u32> = (0..recs.len() as u32).collect();
                sort_block(Order::QueryName { natural }, &recs, &mut want, 0);
                let mut got: Vec<u32> = (0..recs.len() as u32).collect();
                let k = name_sort(&recs, &mut got, skip, natural);
                assert_eq!(got, want);
                assert!(k.iter().zip(&got).all(|(k, &i)| *k == keys[i as usize]));
                // and the same from packed records
                let d = dense(&recs);
                let mut got: Vec<u32> = (0..recs.len() as u32).collect();
                name_sort(&d, &mut got, skip, natural);
                assert_eq!(got, want);
                assert_eq!(name_skip(&mut None, &d, Order::QueryName { natural }, 3), skip);
            }
        }
    }

    /// coord_sort gives the stable sort by ks_radixsort's key, on any thread count and key width.
    #[test]
    fn coord_sort_is_stable_radix_order() {
        let mut x: u64 = 0x9e3779b97f4a7c15;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for (n, nref, span) in [(1usize, 3u32, 10i64), (100, 3, 10), (70000, 5, 1000), (300000, 70000, 1 << 20), (200000, 2, 1 << 40), (100000, 4, 1 << 55)] {
            let recs: Vec<Record> = (0..n)
                .map(|_| {
                    let r = next();
                    let tid = if r % 17 == 0 { -1 } else { (r % nref as u64) as i32 };
                    let pos = if r % 23 == 0 { -1 - ((r >> 8) % 3) as i64 } else { ((r >> 12) % span as u64) as i64 };
                    rec(tid, pos, if r & (1 << 40) != 0 { BAM_FREVERSE } else { 0 })
                })
                .collect();
            let mut want: Vec<u32> = (0..n as u32).collect();
            sort_block(Order::Coordinate, &recs, &mut want, nref);
            for th in [1, 3, 8] {
                assert_eq!(coord_sort(&recs, 0, n, nref, th), want, "n={n} threads={th}");
                assert_eq!(coord_sort(&dense(&recs), 0, n, nref, th), want, "n={n} threads={th}, packed");
            }
            if n > 10 {
                let want2: Vec<u32> = {
                    let mut w: Vec<u32> = (5..n as u32).collect();
                    sort_block(Order::Coordinate, &recs, &mut w, nref);
                    w
                };
                assert_eq!(coord_sort(&recs, 5, n, nref, 4), want2);
            }
        }
    }

    fn dir(what: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("samtools-rs-sort-{what}-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn names(d: &std::path::Path) -> Vec<String> {
        let mut v: Vec<String> = std::fs::read_dir(d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
        v.sort();
        v
    }

    /// SAM of n reads at shuffled positions: about 300 bytes a read in memory.
    fn sam(n: usize) -> Vec<u8> {
        let mut t = b"@HD\tVN:1.6\n@SQ\tSN:c\tLN:100000000\n".to_vec();
        let (seq, qual) = ("ACGT".repeat(32), "I".repeat(128));
        for i in 0..n {
            let k = i * 7919 % n;
            t.extend_from_slice(format!("r{k}\t0\tc\t{}\t60\t128M\t*\t0\t0\t{seq}\t{qual}\n", k / 3 + 1).as_bytes());
        }
        t
    }

    /// The process the tests below kill: sort of stdin to stdout, its temporary files in SORT_TEST_DIR.
    #[test]
    fn child() {
        let Some(d) = std::env::var_os("SORT_TEST_DIR") else { return };
        unsafe extern "C" {
            fn signal(sig: i32, handler: usize) -> usize;
        }
        // SAFETY: as main() does, SIGPIPE gets its default action back, which the test harness took away.
        unsafe { signal(13, 0) };
        let prefix = format!("{}/t", d.to_string_lossy());
        let args = ["sort", "-m", "1M", "-u", "-T", &prefix, "-"].map(|a| a.as_bytes().to_vec());
        std::process::exit(sort_main(&args));
    }

    /// Runs `child` on n reads; `stop` gets the process once the reads are in and before its input ends, so after it
    /// made its temporary files. The signal that ended it, and the names left.
    fn killed(what: &str, n: usize, stop: impl FnOnce(&mut std::process::Child)) -> (Option<i32>, Vec<String>) {
        use std::io::Write;
        use std::os::unix::process::ExitStatusExt;
        use std::process::{Command, Stdio};
        let d = dir(what);
        let mut p = Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "sort::tests::child", "--nocapture"])
            .env("SORT_TEST_DIR", &d)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        // far more than the pipe and the reader's buffer hold: once it is written, records have been read
        p.stdin.as_mut().unwrap().write_all(&sam(n)).unwrap();
        stop(&mut p);
        let st = p.wait().unwrap();
        let left = names(&d);
        std::fs::remove_dir_all(&d).unwrap();
        (st.signal(), left)
    }

    /// Killed once it has temporary files, sort leaves none (samtools leaves them all).
    #[test]
    fn nothing_is_left_when_killed() {
        for (name, signal) in [("-INT", 2), ("-TERM", 15), ("-KILL", 9)] {
            let stop = |p: &mut std::process::Child| {
                assert!(std::process::Command::new("kill").args([name, &p.id().to_string()]).status().unwrap().success());
            };
            assert_eq!(killed(&name[1..], 20_000, stop), (Some(signal), vec![]), "{name}");
        }
    }

    /// The reader of its output gone (`sort | head`): killed by SIGPIPE, as samtools is, and nothing left.
    #[test]
    fn nothing_is_left_when_the_output_is_closed() {
        let stop = |p: &mut std::process::Child| {
            p.stdout.take();
            p.stdin.take();
        };
        assert_eq!(killed("pipe", 20_000, stop), (Some(13), vec![]));
    }

    /// Through temporary files, merged into one on the way when there are 32, the records come in the order they get in
    /// memory; only the output is left, and a file that has a temporary file's name.
    #[test]
    fn temporary_files_give_the_order_of_memory() {
        let d = dir("run");
        let at = |n: &str| d.join(n).to_str().unwrap().to_string();
        let run = |more: &[&str]| {
            let (i, o, t) = (at("in.sam"), at("out.sam"), at("t"));
            let a: Vec<Vec<u8>> = [&["sort", "--no-PG", "-T", &t, "-o", &o], more, &[&i]].concat().iter().map(|a| a.as_bytes().to_vec()).collect();
            (sort_main(&a), std::fs::read(&o).unwrap_or_default())
        };
        std::fs::write(at("t.0001.bam"), b"mine").unwrap();
        let text = sam(130_000);
        std::fs::write(at("in.sam"), &text).unwrap();
        for by in [&[][..], &["-n"]] {
            let want = run(by);
            assert_eq!((want.0, want.1.len()), (0, text.len() + if by.is_empty() { 14 } else { 34 }));
            for threads in ["0", "2"] {
                assert!(run(&[by, &["-m", "1M", "-@", threads]].concat()) == want, "{by:?} -@ {threads}");
                assert_eq!(names(&d), ["in.sam", "out.sam", "t.0001.bam"]);
            }
        }
        std::fs::write(at("in.sam"), [&text[..], b"r1\tnot a flag\n"].concat()).unwrap();
        std::fs::remove_file(at("out.sam")).unwrap();
        assert_eq!(run(&["-m", "1M"]).0, 1);
        assert_eq!(names(&d), ["in.sam", "t.0001.bam"]);
        assert_eq!(std::fs::read(at("t.0001.bam")).unwrap(), b"mine");
        std::fs::remove_dir_all(&d).unwrap();
    }
}

/// sort under shuttle's schedulers (`RUSTFLAGS="--cfg shuttle" cargo test shuttle_`): with -@ 2 and -m 1M the
/// records go to temporary files, which are merged on their reader threads; the BAM written is the one written
/// without threads, byte for byte, under every schedule tried, and every thread ends.
#[cfg(all(test, shuttle))]
mod shuttle_tests {
    fn arg(s: &str) -> Vec<u8> {
        s.as_bytes().to_vec()
    }

    #[test]
    fn shuttle_sort_merge_temporary_files() {
        let dir = std::env::temp_dir().join(format!("srs-shuttle-{}-sort", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let _tmp = crate::conc::TmpPath(dir.clone());
        let input = dir.join("in.sam");
        let mut t = String::from("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:10000000\n@SQ\tSN:c2\tLN:10000000\n");
        let q = "I".repeat(60);
        for i in 0..24_000u64 {
            let k = (i * 7919) % 24_000; // a fixed shuffle
            let seq: String = (0..60).map(|j| b"ACGT"[((k + j) % 4) as usize] as char).collect();
            t += &format!("r{k}\t0\tc{}\t{}\t60\t60M\t*\t0\t0\t{seq}\t{q}\n", 1 + k % 2, (k * 37) % 9_000_000 + 1);
        }
        std::fs::write(&input, t).unwrap();
        let p = move |n: &str| dir.join(n).to_str().unwrap().to_string();
        let run = move |threads: &str, out: &str| {
            let args: Vec<Vec<u8>> =
                ["sort", "-@", threads, "-m", "1M", "-T", &p(&format!("tmp{threads}")), "--no-PG", "-o", &p(out), &p("in.sam")]
                    .iter()
                    .map(|s| arg(s))
                    .collect();
            assert_eq!(super::sort_main(&args), 0);
            std::fs::read(p(out)).unwrap()
        };
        shuttle::check_pct(
            move || {
                let want = run("0", "want.bam");
                let got = run("2", "got.bam");
                assert!(got == want, "-@ 2 wrote {} bytes against {}", got.len(), want.len());
            },
            12,
            3,
        );
    }
}
