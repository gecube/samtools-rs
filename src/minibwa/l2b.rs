//! l2bit.c: the 2-bit reference (.l2b): FASTA import with seeded replacement of ambiguous bases, save, load,
//! sequence retrieval, and the .pac writer for the low-memory builder's input layout.

use crate::kseq::{GzFile, KSeq};
use crate::util::{splitmix64, NT4};
use crate::words::{Map, Words};
use std::io::{self, Read, Write};
use std::sync::Arc;

#[derive(Clone, Copy, Default)]
pub struct Intv {
    pub st: u64,
    pub en: u64,
}

pub struct Ctg {
    pub name: Vec<u8>,
    pub comm: Option<Vec<u8>>,
    pub len: u64,
    pub off: u64,
}

#[derive(Default)]
pub struct L2b {
    pub tot_len: u64,
    pub ctg: Vec<Ctg>,
    pub n_pac: u64,
    pub pac: Words,
    pub ambi: Vec<Intv>,
    pub mask: Vec<Intv>,
}

#[inline(always)]
pub fn get0(pac: &[u64], i: u64) -> u8 {
    // SAFETY: callers stay below tot_len, and pac holds (tot_len + 31) / 32 words.
    (unsafe { *pac.get_unchecked((i >> 5) as usize) } >> ((i & 31) << 1) & 3) as u8
}

impl L2b {
    #[inline(always)]
    pub fn get0(&self, i: u64) -> u8 {
        get0(&self.pac, i)
    }

    fn pos2cid(&self, s: i64, len: i64, cst: &mut i64) -> i64 {
        let (mut lo, mut hi) = (0i64, self.ctg.len() as i64);
        while lo < hi {
            let mid = (lo + hi) / 2;
            let c = &self.ctg[mid as usize];
            let (off, l) = (c.off as i64, c.len as i64);
            if off <= s && s < off + l {
                *cst = s - off;
                return if s + len <= off + l { mid } else { -1 };
            } else if s < off {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        -1
    }

    /// l2b_intv2cid: the contig of [st,en) in the doubled (forward + reverse) coordinates.
    pub fn intv2cid(&self, st: u64, en: u64, cst: &mut i64, rev: &mut i32) -> i64 {
        debug_assert!(st < en);
        let tot = self.tot_len;
        if en > tot * 2 {
            return -3;
        }
        if st < tot && tot < en {
            return -2;
        }
        *rev = (st >= tot) as i32;
        let s = if st < tot { st as i64 } else { (tot * 2 - en) as i64 };
        self.pos2cid(s, (en - st) as i64, cst)
    }

    /// l2b_getambi: the first ambiguous interval overlapping [st,en) of contig tid and their count.
    pub fn getambi(&self, tid: i64, mut st: i64, mut en: i64, n_ambi: &mut i32) -> i64 {
        *n_ambi = 0;
        if tid < 0 || tid >= self.ctg.len() as i64 {
            return -1;
        }
        let c = &self.ctg[tid as usize];
        if st < 0 {
            st = 0;
        }
        if en > c.len as i64 {
            en = c.len as i64;
        }
        if st >= en {
            return -1;
        }
        let g_beg = c.off + st as u64;
        let g_end = c.off + en as u64;
        let (mut lo, mut hi) = (0usize, self.ambi.len());
        while lo < hi {
            let mid = (lo + hi) / 2;
            if self.ambi[mid].en > g_beg {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        let i_st = lo;
        let (mut lo, mut hi) = (i_st, self.ambi.len());
        while lo < hi {
            let mid = (lo + hi) / 2;
            if self.ambi[mid].st >= g_end {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        let i_en = lo;
        *n_ambi = (i_en - i_st) as i32;
        if *n_ambi == 0 {
            return -1;
        }
        i_st as i64
    }

    /// l2b_getseq: bases 0..3 of [st,en) of contig tid, 4 at ambiguous bases; returns the length.
    pub fn getseq(&self, tid: i64, mut st: i64, mut en: i64, seq: &mut [u8]) -> i64 {
        if tid < 0 || tid >= self.ctg.len() as i64 {
            return -1;
        }
        let c = &self.ctg[tid as usize];
        if st < 0 {
            st = 0;
        }
        if en > c.len as i64 {
            en = c.len as i64;
        }
        let off = c.off as i64;
        let (gst, gnd) = (st + off, en + off);
        if gnd > gst {
            get_bases(&self.pac, gst as u64, &mut seq[..(gnd - gst) as usize]);
        }
        let mut n_ambi = 0;
        let aid = self.getambi(tid, gst - off, gnd - off, &mut n_ambi);
        if aid >= 0 {
            for i in 0..n_ambi as usize {
                let iv = &self.ambi[aid as usize + i];
                let (mut s, mut e) = (iv.st as i64, iv.en as i64);
                if s < gst {
                    s = gst;
                }
                if e > gnd {
                    e = gnd;
                }
                if s < e {
                    for x in &mut seq[(s - gst) as usize..(e - gst) as usize] {
                        *x = 4;
                    }
                }
            }
        }
        gnd - gst
    }

}

/// 2-bit bases [st, st+out.len()) of pac, a word at a time.
fn get_bases(pac: &[u64], st: u64, out: &mut [u8]) {
    let mut i = st;
    let mut k = 0usize;
    let n = out.len();
    while k < n {
        let m = (32 - (i & 31) as usize).min(n - k);
        if m == 32 {
            word_bases(pac[(i >> 5) as usize], &mut out[k..k + 32]);
        } else {
            let mut x = pac[(i >> 5) as usize] >> ((i & 31) << 1);
            for o in &mut out[k..k + m] {
                *o = (x & 3) as u8;
                x >>= 2;
            }
        }
        k += m;
        i += m as u64;
    }
}

/// The 32 bases of a pac word, base j at bits 2j..2j+1.
#[inline(always)]
fn word_bases(w: u64, out: &mut [u8]) {
    #[cfg(target_arch = "aarch64")]
    // SAFETY: NEON is part of the aarch64 baseline; out holds 32 bytes.
    unsafe {
        use std::arch::aarch64::*;
        // lane j of a half takes byte j / 4 of its 32 bits and shifts it right by 2 * (j % 4)
        const IDX: [u8; 16] = [0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3];
        const SHR: [i8; 16] = [0, -2, -4, -6, 0, -2, -4, -6, 0, -2, -4, -6, 0, -2, -4, -6];
        assert!(out.len() >= 32);
        let t = vcombine_u8(vcreate_u8(w), vdup_n_u8(0));
        let (idx, shr, three) = (vld1q_u8(IDX.as_ptr()), vld1q_s8(SHR.as_ptr()), vdupq_n_u8(3));
        let lo = vandq_u8(vshlq_u8(vqtbl1q_u8(t, idx), shr), three);
        let hi = vandq_u8(vshlq_u8(vqtbl1q_u8(t, vaddq_u8(idx, vdupq_n_u8(4))), shr), three);
        vst1q_u8(out.as_mut_ptr(), lo);
        vst1q_u8(out.as_mut_ptr().add(16), hi);
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        let mut x = w;
        for o in &mut out[..32] {
            *o = (x & 3) as u8;
            x >>= 2;
        }
    }
}

/// l2b_format_seq: 2-bit code, bit 2 for an ambiguous base (with a random base from the seeded generator), bit 3 for a
/// soft-masked (non-uppercase) one.
fn format_seq(seq: &mut [u8], rng: &mut u64) {
    for x in seq.iter_mut() {
        let b = *x;
        let mut c = NT4[b as usize];
        if c > 4 {
            c = 4;
        }
        if c == 4 {
            c |= (splitmix64(rng) & 3) as u8;
        }
        if !(b'A'..=b'Z').contains(&b) {
            c |= 1 << 3;
        }
        *x = c;
    }
}

impl L2b {
    fn add_seq(&mut self, seq: &[u8], name: &[u8], comm: Option<&[u8]>) {
        let len = seq.len() as u64;
        let off = self.tot_len;
        self.ctg.push(Ctg { name: name.to_vec(), comm: comm.map(|c| c.to_vec()), len, off });
        self.tot_len += len;
        self.n_pac = self.tot_len.div_ceil(32);
        let mut pac = std::mem::take(&mut self.pac).into_vec();
        if pac.len() < self.n_pac as usize {
            pac.resize(self.n_pac as usize, 0);
        }
        let (mut ambi_len, mut mask_len) = (0u64, 0u64);
        for (i, &c) in seq.iter().enumerate() {
            let x = off + i as u64;
            if c & 8 != 0 {
                mask_len += 1;
            } else if mask_len > 0 {
                self.mask.push(Intv { st: x - mask_len, en: x });
                mask_len = 0;
            }
            if c & 4 != 0 {
                ambi_len += 1;
            } else if ambi_len > 0 {
                self.ambi.push(Intv { st: x - ambi_len, en: x });
                ambi_len = 0;
            }
            pac[(x >> 5) as usize] |= ((c & 3) as u64) << ((x & 31) * 2);
        }
        self.pac = pac.into();
    }

    /// l2b_import: every record of a FASTA (plain or gzip, "-" for stdin); None when it cannot be opened.
    pub fn import(path: &[u8], seed: u64) -> Option<L2b> {
        let f = GzFile::open(path)?;
        let mut ks = KSeq::new(f);
        let mut l2b = L2b::default();
        let mut rng = seed;
        while ks.read() >= 0 {
            let mut s = std::mem::take(&mut ks.seq);
            format_seq(&mut s, &mut rng);
            let comm = if ks.comment.is_empty() { None } else { Some(ks.comment.clone()) };
            l2b.add_seq(&s, &ks.name, comm.as_deref());
            ks.seq = s;
        }
        Some(l2b)
    }

    fn name_comm_lens(&self) -> (u64, u64) {
        let mut ln = 0u64;
        let mut lc = 0u64;
        for c in &self.ctg {
            ln += cstrlen(&c.name) as u64 + 1;
            lc += c.comm.as_ref().map(|x| cstrlen(x) as u64 + 1).unwrap_or(1);
        }
        (ln, lc)
    }

    /// l2b_save
    pub fn save(&self, path: &[u8]) -> io::Result<()> {
        let f = std::fs::File::create(crate::util::os(path))?;
        let mut w = io::BufWriter::with_capacity(1 << 20, f);
        let (len_name, len_comm) = self.name_comm_lens();
        w.write_all(b"L2B\x01")?;
        w.write_all(&0u32.to_le_bytes())?;
        for v in [self.ctg.len() as u64, self.tot_len, self.ambi.len() as u64, self.mask.len() as u64, len_name, len_comm, self.n_pac] {
            w.write_all(&v.to_le_bytes())?;
        }
        for c in &self.ctg {
            w.write_all(&c.len.to_le_bytes())?;
        }
        for iv in self.ambi.iter().chain(self.mask.iter()) {
            w.write_all(&iv.st.to_le_bytes())?;
            w.write_all(&iv.en.to_le_bytes())?;
        }
        write_u64s(&mut w, &self.pac[..self.n_pac as usize])?;
        for c in &self.ctg {
            w.write_all(&c.name[..cstrlen(&c.name)])?;
            w.write_all(&[0])?;
        }
        for c in &self.ctg {
            if let Some(cm) = &c.comm {
                w.write_all(&cm[..cstrlen(cm)])?;
            }
            w.write_all(&[0])?;
        }
        w.flush()
    }

    /// l2b_load; None when the file is missing or not an .l2b. Read straight into the arrays (as the C's freads), not
    /// through a copy of the whole file: the packed sequence is most of an index's size.
    pub fn load(path: &[u8]) -> Option<L2b> {
        let f = std::fs::File::open(crate::util::os(path)).ok()?;
        let file_len = f.metadata().ok()?.len();
        let mut r = io::BufReader::with_capacity(1 << 16, f);
        let mut magic = [0u8; 4];
        if r.read_exact(&mut magic).is_err() || &magic != b"L2B\x01" {
            return None;
        }
        let mut p = 8u64;
        let _ = r.read_exact(&mut magic);
        // a field past the end of the file reads as 0, as from the whole file read into memory
        let rd = |r: &mut io::BufReader<std::fs::File>, p: &mut u64| -> u64 {
            let mut b = [0u8; 8];
            let v = if *p + 8 <= file_len && r.read_exact(&mut b).is_ok() { u64::from_le_bytes(b) } else { 0 };
            *p += 8;
            v
        };
        let n_ctg = rd(&mut r, &mut p);
        let tot_len = rd(&mut r, &mut p);
        let n_ambi = rd(&mut r, &mut p);
        let n_mask = rd(&mut r, &mut p);
        let len_name = rd(&mut r, &mut p);
        let len_comm = rd(&mut r, &mut p);
        let n_pac = rd(&mut r, &mut p);
        let mut l2b = L2b { tot_len, n_pac, ..Default::default() };
        let mut off = 0u64;
        let mut lens = Vec::with_capacity(n_ctg as usize);
        for _ in 0..n_ctg {
            let l = rd(&mut r, &mut p);
            lens.push((l, off));
            off = off.wrapping_add(l);
        }
        if off != tot_len {
            return None;
        }
        let mut read_iv = |n: u64, p: &mut u64| -> Vec<Intv> {
            (0..n).map(|_| Intv { st: rd(&mut r, p), en: rd(&mut r, p) }).collect()
        };
        l2b.ambi = read_iv(n_ambi, &mut p);
        l2b.mask = read_iv(n_mask, &mut p);
        let np = n_pac as usize;
        if p + np as u64 * 8 > file_len {
            return None;
        }
        // one spare word: get_bases may read the word after the last base
        let mut pac = vec![0u64; np + 1];
        // SAFETY: the u64s viewed as bytes (little-endian host; swapped below otherwise).
        let bytes = unsafe { std::slice::from_raw_parts_mut(pac.as_mut_ptr() as *mut u8, np * 8) };
        r.read_exact(bytes).ok()?;
        if cfg!(target_endian = "big") {
            for x in pac.iter_mut() {
                *x = u64::from_le(*x);
            }
        }
        l2b.pac = pac.into();
        // the names and comments, the rest of the file
        let mut data = Vec::new();
        r.read_to_end(&mut data).ok()?;
        l2b.set_ctgs(&data, lens, len_name, len_comm)?;
        Some(l2b)
    }

    /// l2b_load_mmap: the packed sequence stays in the mapped file, as do the soft-masked stretches, which
    /// mapping does not use (mask is left empty); the rest is small and copied. None as from load, and unless the file is as long as its header says.
    pub fn load_mmap(path: &[u8], preload: bool) -> Option<L2b> {
        let m = Arc::new(Map::open(path, preload)?);
        if m.bytes().get(..4)? != b"L2B\x01" {
            return None;
        }
        let mut h = [0u64; 7];
        for (i, x) in h.iter_mut().enumerate() {
            *x = m.u64_at(8 + i * 8)?;
        }
        let [n_ctg, tot_len, n_ambi, n_mask, len_name, len_comm, n_pac] = h;
        // where each part ends, as far as the numbers can be right
        let mut end = 64u64;
        let mut part = |n: u64, size: u64| -> Option<usize> {
            let st = end;
            end = end.checked_add(n.checked_mul(size)?)?;
            usize::try_from(st).ok()
        };
        let (ctgs, ambi, _mask) = (part(n_ctg, 8)?, part(n_ambi, 16)?, part(n_mask, 16)?);
        let (pac, names) = (part(n_pac, 8)?, part(len_name, 1)?);
        part(len_comm, 1)?;
        if end != m.bytes().len() as u64 {
            return None;
        }
        let mut lens = Vec::with_capacity(n_ctg as usize);
        let mut off = 0u64;
        for i in 0..n_ctg as usize {
            let l = m.u64_at(ctgs + i * 8)?;
            lens.push((l, off));
            off = off.wrapping_add(l);
        }
        if off != tot_len || n_pac < tot_len.div_ceil(32) {
            return None;
        }
        let iv = |i: usize| Some(Intv { st: m.u64_at(ambi + i * 16)?, en: m.u64_at(ambi + i * 16 + 8)? });
        let mut l2b = L2b { tot_len, n_pac, ..Default::default() };
        l2b.ambi = (0..n_ambi as usize).map(iv).collect::<Option<_>>()?;
        l2b.pac = Words::mapped(&m, pac, n_pac as usize)?;
        l2b.set_ctgs(&m.bytes()[names..], lens, len_name, len_comm)?;
        Some(l2b)
    }

    /// The contigs from their lengths and offsets and the names and comments, NUL-terminated, in data.
    fn set_ctgs(&mut self, data: &[u8], lens: Vec<(u64, u64)>, len_name: u64, len_comm: u64) -> Option<()> {
        let mut p = 0usize;
        let names = data.get(p..p + len_name as usize)?;
        p += len_name as usize;
        let comms = data.get(p..p + len_comm as usize)?;
        let (mut pn, mut pc) = (0usize, 0usize);
        for (l, o) in lens {
            let e = names[pn..].iter().position(|&c| c == 0).map(|k| pn + k)?;
            let name = names[pn..e].to_vec();
            pn = e + 1;
            let comm = if pc < comms.len() && comms[pc] != 0 {
                let e2 = comms[pc..].iter().position(|&c| c == 0).map(|k| pc + k)?;
                let c = comms[pc..e2].to_vec();
                pc = e2 + 1;
                Some(c)
            } else {
                pc += 1;
                None
            };
            self.ctg.push(Ctg { name, comm, len: l, off: o });
        }
        (pn as u64 == len_name && pc as u64 == len_comm).then_some(())
    }

    /// l2b_save_pac(fn, l2b, 1): both strands, 2 bits per base most significant first, as the C writes it for its
    /// low-memory builder (the file left behind when that builder crashes on an empty genome).
    pub fn save_pac(&self, path: &[u8]) -> io::Result<()> {
        let n = self.tot_len * 2;
        let n_pac = n.div_ceil(4) as usize;
        let mut pac = vec![0u8; n_pac];
        let mut x = 0u64;
        for i in 0..self.tot_len {
            pac[(x >> 2) as usize] |= self.get0(i) << ((!x & 3) * 2);
            x += 1;
        }
        for i in (0..self.tot_len).rev() {
            pac[(x >> 2) as usize] |= (3 - self.get0(i)) << ((!x & 3) * 2);
            x += 1;
        }
        let mut out = pac[..((x >> 2) + if x & 3 == 0 { 0 } else { 1 }) as usize].to_vec();
        if x % 4 == 0 {
            out.push(0);
        }
        out.push((x % 4) as u8);
        std::fs::write(crate::util::os(path), out)
    }
}

/// strlen() of a name: the C keeps names as C strings, so a NUL inside one ends it.
fn cstrlen(s: &[u8]) -> usize {
    s.iter().position(|&c| c == 0).unwrap_or(s.len())
}

pub fn write_u64s<W: Write>(w: &mut W, v: &[u64]) -> io::Result<()> {
    for ch in v.chunks(1 << 16) {
        let mut b = Vec::with_capacity(ch.len() * 8);
        for x in ch {
            b.extend_from_slice(&x.to_le_bytes());
        }
        w.write_all(&b)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// get_bases, a word at a time, gives the bases the plain loop does, at every start and length.
    #[test]
    fn get_bases_matches_plain() {
        let mut st = 7u64;
        let pac: Vec<u64> = (0..64).map(|_| crate::util::splitmix64(&mut st)).collect();
        for s0 in 0..200u64 {
            for n in [0usize, 1, 5, 31, 32, 33, 63, 64, 65, 100, 500, 1000] {
                if s0 as usize + n > pac.len() * 32 {
                    continue;
                }
                let mut a = vec![9u8; n];
                get_bases(&pac, s0, &mut a);
                let b: Vec<u8> = (s0..s0 + n as u64).map(|i| (pac[(i >> 5) as usize] >> ((i & 31) << 1) & 3) as u8).collect();
                assert_eq!(a, b, "st {s0}, n {n}");
            }
        }
    }
}
