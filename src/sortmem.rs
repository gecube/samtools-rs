//! The records `samtools sort` holds in memory, and what its comparisons read of them: a Vec of Records (the
//! default), or with SAMTOOLS_RS_ACCEL=dense records packed one after another in large blocks. A Record is 72 bytes
//! and a malloc block of its own; packed it is 40 bytes and its data, and 8 for where it starts.

use crate::bam::Record;

/// What sort compares of a record.
#[derive(Clone, Copy)]
pub struct View<'a> {
    pub tid: i32,
    pub flag: u16,
    pub pos: i64,
    /// Record::qname_len
    name: u32,
    aux_off: u32,
    pub data: &'a [u8],
}

impl<'a> View<'a> {
    #[inline(always)]
    pub fn of(r: &'a Record) -> View<'a> {
        View { tid: r.tid, flag: r.flag, pos: r.pos, name: (r.l_qname as u32).wrapping_sub(1 + r.l_extranul as u32), aux_off: r.aux_off() as u32, data: &r.data }
    }

    #[inline(always)]
    pub fn qname(&self) -> &'a [u8] {
        &self.data[..self.name as usize]
    }

    /// Record::aux_find
    pub fn aux_find(&self, tag: [u8; 2]) -> Option<usize> {
        crate::bam::aux_get(self.data, self.aux_off as usize, tag).ok().flatten()
    }

    /// Record::aux_z
    pub fn aux_z(&self, s: usize) -> Option<&'a [u8]> {
        crate::bam::aux_z(self.data, s)
    }
}

/// A chunk of records in memory, in the order they were read.
pub trait Recs: Sync {
    fn len(&self) -> usize;
    fn view(&self, i: usize) -> View<'_>;
    /// Record i: the one held, or `tmp` filled from it.
    fn load<'t>(&'t self, i: usize, tmp: &'t mut Record) -> &'t Record;
    /// Prefetches what `load` of record i will read, in STEPS steps from the STEPS-th down to the first, each with
    /// what the one before brought.
    const STEPS: usize;
    fn prefetch(&self, i: usize, step: usize);
}

/// The cache lines of `n` bytes from `p`.
#[inline(always)]
fn prefetch_lines(p: *const u8, n: usize) {
    for k in (0..n).step_by(64) {
        let p = p.wrapping_add(k);
        // SAFETY: a prefetch reads nothing the program sees and cannot fault.
        #[cfg(target_arch = "aarch64")]
        unsafe {
            std::arch::asm!("prfm pldl1keep, [{0}]", in(reg) p, options(nostack, preserves_flags, readonly));
        }
        #[cfg(target_arch = "x86_64")]
        unsafe {
            std::arch::x86_64::_mm_prefetch(p as *const i8, std::arch::x86_64::_MM_HINT_T0);
        }
        #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
        let _ = p;
    }
}

impl Recs for Vec<Record> {
    #[inline(always)]
    fn len(&self) -> usize {
        Vec::len(self)
    }
    #[inline(always)]
    fn view(&self, i: usize) -> View<'_> {
        View::of(&self[i])
    }
    #[inline(always)]
    fn load<'t>(&'t self, i: usize, _: &'t mut Record) -> &'t Record {
        &self[i]
    }
    const STEPS: usize = 2;
    #[inline(always)]
    fn prefetch(&self, i: usize, step: usize) {
        if step == 2 {
            prefetch_lines(self.as_ptr().wrapping_add(i) as *const u8, size_of::<Record>());
        } else {
            prefetch_lines(self[i].data.as_ptr(), self[i].data.len().min(512));
        }
    }
}

/// Packed records: each the fixed fields, the high halves of the positions when one does not fit 32 bits, and the
/// data. Nothing moves when more come; clear keeps the blocks for the next chunk.
#[derive(Default)]
pub struct Dense {
    blocks: Vec<Vec<u8>>,
    /// The block being filled.
    cur: usize,
    /// Each record's block << 32 | offset in it.
    at: Vec<u64>,
}

/// A little under 1 MB: a size bigalloc's 1 MB blocks hold.
const BLOCK: usize = (1 << 20) - 256;
const FIXED: usize = 40;
const HIGH: usize = 12;
/// Set in l_extranul's byte (0 to 3) when the high halves follow.
const WIDE: u8 = 0x80;

impl Dense {
    pub fn push(&mut self, r: &Record) {
        let wide = [r.pos, r.mpos, r.isize].iter().any(|&v| v != v as i32 as i64);
        let need = FIXED + if wide { HIGH } else { 0 } + r.data.len();
        while self.blocks.get(self.cur).is_some_and(|b| b.capacity() - b.len() < need) {
            self.cur += 1;
        }
        if self.cur == self.blocks.len() {
            self.blocks.push(Vec::with_capacity(need.max(BLOCK)));
        }
        let b = &mut self.blocks[self.cur];
        self.at.push((self.cur as u64) << 32 | b.len() as u64);
        let mut f = [0u8; FIXED];
        f[0..4].copy_from_slice(&r.tid.to_le_bytes());
        f[4..8].copy_from_slice(&(r.pos as u32).to_le_bytes());
        f[8..10].copy_from_slice(&r.flag.to_le_bytes());
        f[10..12].copy_from_slice(&r.l_qname.to_le_bytes());
        f[12] = r.l_extranul | if wide { WIDE } else { 0 };
        f[13] = r.qual;
        f[14..16].copy_from_slice(&r.bin.to_le_bytes());
        f[16..20].copy_from_slice(&r.n_cigar.to_le_bytes());
        f[20..24].copy_from_slice(&r.l_qseq.to_le_bytes());
        f[24..28].copy_from_slice(&(r.data.len() as u32).to_le_bytes());
        f[28..32].copy_from_slice(&r.mtid.to_le_bytes());
        f[32..36].copy_from_slice(&(r.mpos as u32).to_le_bytes());
        f[36..40].copy_from_slice(&(r.isize as u32).to_le_bytes());
        b.extend_from_slice(&f);
        if wide {
            for v in [r.pos, r.mpos, r.isize] {
                b.extend_from_slice(&((v >> 32) as i32).to_le_bytes());
            }
        }
        b.extend_from_slice(&r.data);
    }

    pub fn clear(&mut self) {
        // a block made for one long record is not kept
        self.blocks.retain(|b| b.capacity() <= 2 * BLOCK);
        self.blocks.iter_mut().for_each(Vec::clear);
        self.cur = 0;
        self.at.clear();
    }

    /// No more records will come: the blocks left over from a longer chunk are freed.
    fn trim(&mut self) {
        self.blocks.truncate(self.cur + 1);
    }

    /// Record i's fixed fields, its positions (pos, mpos, isize) and its data.
    #[inline(always)]
    fn raw(&self, i: usize) -> (&[u8; FIXED], impl Fn(usize) -> i64 + '_, &[u8]) {
        let at = self.at[i];
        let b = &self.blocks[(at >> 32) as usize][at as u32 as usize..];
        let f: &[u8; FIXED] = b[..FIXED].try_into().unwrap();
        let wide = f[12] & WIDE != 0;
        let st = FIXED + if wide { HIGH } else { 0 };
        let pos = move |k: usize| {
            let lo = le32(f, [4, 32, 36][k]);
            let hi = if wide { le32(b, FIXED + 4 * k) as i32 } else { lo as i32 >> 31 };
            (hi as i64) << 32 | lo as i64
        };
        (f, pos, &b[st..st + le32(f, 24) as usize])
    }
}

#[inline(always)]
fn le32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes(b[o..o + 4].try_into().unwrap())
}

#[inline(always)]
fn le16(b: &[u8], o: usize) -> u16 {
    u16::from_le_bytes(b[o..o + 2].try_into().unwrap())
}

impl Recs for Dense {
    fn len(&self) -> usize {
        self.at.len()
    }

    #[inline(always)]
    fn view(&self, i: usize) -> View<'_> {
        let (f, pos, data) = self.raw(i);
        let (l_qname, l_qseq) = (le16(f, 10) as u32, le32(f, 20));
        View {
            tid: le32(f, 0) as i32,
            flag: le16(f, 8),
            pos: pos(0),
            name: l_qname - 1 - (f[12] & !WIDE) as u32,
            aux_off: l_qname + 4 * le32(f, 16) + l_qseq.div_ceil(2) + l_qseq,
            data,
        }
    }

    fn load<'t>(&'t self, i: usize, r: &'t mut Record) -> &'t Record {
        let (f, pos, data) = self.raw(i);
        r.tid = le32(f, 0) as i32;
        r.pos = pos(0);
        r.flag = le16(f, 8);
        r.l_qname = le16(f, 10);
        r.l_extranul = f[12] & !WIDE;
        r.qual = f[13];
        r.bin = le16(f, 14);
        r.n_cigar = le32(f, 16);
        r.l_qseq = le32(f, 20) as i32;
        r.mtid = le32(f, 28) as i32;
        r.mpos = pos(1);
        r.isize = pos(2);
        r.data.clear();
        r.data.extend_from_slice(data);
        r
    }

    const STEPS: usize = 2;
    #[inline(always)]
    fn prefetch(&self, i: usize, step: usize) {
        if step == 2 {
            prefetch_lines(self.at.as_ptr().wrapping_add(i) as *const u8, 1);
        } else {
            let at = self.at[i];
            prefetch_lines(self.blocks[(at >> 32) as usize].as_ptr().wrapping_add(at as u32 as usize), 320);
        }
    }
}

/// sort's chunk, one or the other (`on_chunk!` runs the same code on each).
pub enum Chunk {
    Recs(Vec<Record>),
    Dense(Dense),
}

impl Chunk {
    pub fn new(dense: bool) -> Chunk {
        if dense { Chunk::Dense(Dense::default()) } else { Chunk::Recs(Vec::new()) }
    }

    /// Takes the record; `b` is ready to be read into again.
    #[inline]
    pub fn push(&mut self, b: &mut Record) {
        match self {
            Chunk::Recs(v) => v.push(std::mem::take(b)),
            Chunk::Dense(d) => d.push(b),
        }
    }

    /// After the last record.
    pub fn trim(&mut self) {
        if let Chunk::Dense(d) = self {
            d.trim();
        }
    }

    pub fn clear(&mut self) {
        match self {
            Chunk::Recs(v) => v.clear(),
            Chunk::Dense(d) => d.clear(),
        }
    }
}

macro_rules! on_chunk {
    ($c:expr, $v:ident => $e:expr) => {
        match $c {
            $crate::sortmem::Chunk::Recs($v) => $e,
            $crate::sortmem::Chunk::Dense($v) => $e,
        }
    };
}
pub(crate) use on_chunk;

#[cfg(test)]
mod tests {
    use super::*;

    /// Records come back from Dense as they went in, positions past 32 bits and a record longer than a block
    /// included, and again after clear.
    #[test]
    fn dense_keeps_records() {
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut recs: Vec<Record> = Vec::new();
        for i in 0..40_000u64 {
            let l = if i == 20_000 { BLOCK + 5 } else { (next() % 300) as usize };
            let name = 4 * (1 + next() % 8) as u16;
            let l_qseq = (next() % 100) as i32;
            let n_cigar = (next() % 5) as u32;
            let fixed = name as usize + 4 * n_cigar as usize + (l_qseq as usize).div_ceil(2) + l_qseq as usize;
            let far = |v: u64| match v % 5 {
                0 => -1,
                1 => (v >> 3) as i64 % (1 << 40),
                2 => -((v >> 3) as i64 % (1 << 40)),
                3 => [i32::MAX as i64, i32::MAX as i64 + 1, i32::MIN as i64, i32::MIN as i64 - 1][(v >> 3) as usize % 4],
                _ => (v >> 3) as i64 % (1 << 28),
            };
            recs.push(Record {
                tid: (next() % 30) as i32 - 1,
                pos: if i % 3 == 0 { far(next()) } else { 5 },
                bin: next() as u16,
                qual: next() as u8,
                l_qname: name,
                l_extranul: (next() % 4) as u8,
                flag: next() as u16,
                n_cigar,
                l_qseq,
                mtid: (next() % 30) as i32 - 1,
                mpos: if i % 7 == 0 { far(next()) } else { -1 },
                isize: if i % 11 == 0 { far(next()) } else { -300 },
                data: (0..fixed + l).map(|k| (k as u64 ^ i) as u8).collect(),
            });
        }
        let fields = |r: &Record| {
            (
                (r.tid, r.pos, r.bin, r.qual, r.l_qname, r.l_extranul, r.flag),
                (r.n_cigar, r.l_qseq, r.mtid, r.mpos, r.isize, r.data.clone()),
            )
        };
        let mut d = Dense::default();
        for round in 0..2 {
            for r in &recs[round..] {
                d.push(r);
            }
            assert_eq!(d.len(), recs.len() - round);
            let mut tmp = Record::default();
            for (i, r) in recs[round..].iter().enumerate() {
                assert!(fields(d.load(i, &mut tmp)) == fields(r), "record {i}");
                let (a, b) = (d.view(i), View::of(r));
                assert!((a.tid, a.flag, a.pos, a.name, a.aux_off, a.data) == (b.tid, b.flag, b.pos, b.name, b.aux_off, b.data), "view {i}");
            }
            d.clear();
            assert_eq!(d.len(), 0);
            assert!(d.blocks.iter().all(|b| b.capacity() <= 2 * BLOCK));
        }
    }
}
