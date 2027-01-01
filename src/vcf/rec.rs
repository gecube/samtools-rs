//! bcf1_t: fixed fields plus the BCF-typed "shared" and "indiv" blocks, as htslib keeps a record.
//! Ported from htslib 1.25 vcf.c, following the Go port's internal/vcf/rec.go.

pub const BT_NULL: u8 = 0;
pub const BT_INT8: u8 = 1;
pub const BT_INT16: u8 = 2;
pub const BT_INT32: u8 = 3;
pub const BT_INT64: u8 = 4;
pub const BT_FLOAT: u8 = 5;
pub const BT_CHAR: u8 = 7;

pub const INT8_MISSING: i8 = -128;
pub const INT8_VEC_END: i8 = -127;
pub const INT16_MISSING: i16 = -32768;
pub const INT16_VEC_END: i16 = -32767;
pub const INT32_MISSING: i32 = i32::MIN;
pub const INT32_VEC_END: i32 = i32::MIN + 1;
pub const FLOAT_MISSING: u32 = 0x7F800001;
pub const FLOAT_VEC_END: u32 = 0x7F800002;
const MAX_BT_INT8: i32 = 0x7f;
const MIN_BT_INT8: i32 = -120;
const MAX_BT_INT16: i32 = 0x7fff;
const MIN_BT_INT16: i32 = -32760;

pub const ERR_CTG_UNDEF: i32 = 1;
pub const ERR_TAG_UNDEF: i32 = 2;
pub const ERR_NCOLS: i32 = 4;
pub const ERR_LIMITS: i32 = 8;
pub const ERR_CHAR: i32 = 16;
pub const ERR_CTG_INVALID: i32 = 32;
pub const ERR_TAG_INVALID: i32 = 64;

pub const TYPE_SHIFT: [u32; 8] = [0, 0, 1, 2, 3, 2, 0, 0];

#[derive(Clone, Debug, Default)]
pub struct InfoField {
    pub key: i32,
    pub typ: u8,
    pub len: usize,
    pub data: Vec<u8>,
}

#[derive(Clone, Debug, Default)]
pub struct FmtField {
    pub id: i32,
    pub typ: u8,
    pub n: usize,
    pub data: Vec<u8>,
}

impl FmtField {
    pub fn size(&self) -> usize {
        self.n << TYPE_SHIFT[self.typ as usize]
    }
}

#[derive(Clone, Debug, Default)]
pub struct Record {
    pub rid: i32,
    pub pos: i64,
    pub rlen: i64,
    pub qual: u32,
    pub n_allele: usize,
    pub n_info: usize,
    pub n_fmt: usize,
    pub n_sample: usize,
    pub shared: Vec<u8>,
    pub indiv: Vec<u8>,
    pub errcode: i32,
    /// BCF_IS_64BIT: POS past INT32_MAX (htslib refuses to write such a record as BCF).
    pub is_64bit: bool,

    pub unpacked: bool,
    pub id: Vec<u8>,
    pub alleles: Vec<Vec<u8>>,
    pub al_len: Vec<usize>,
    pub flt: Vec<i32>,
    pub info: Vec<InfoField>,
    pub fmt: Vec<FmtField>,
    /// Fields (and allele buffers) no longer in use, kept with their allocations for the next unpack or update.
    pub info_pool: Vec<InfoField>,
    pub fmt_pool: Vec<FmtField>,
    pub al_pool: Vec<Vec<u8>>,
}

pub fn enc_size(s: &mut Vec<u8>, size: usize, typ: u8) {
    if size < 15 {
        s.push((size << 4) as u8 | typ);
        return;
    }
    s.push(15 << 4 | typ);
    if size < 128 {
        s.push(1 << 4 | BT_INT8);
        s.push(size as u8);
    } else if size < 32768 {
        s.push(1 << 4 | BT_INT16);
        s.extend_from_slice(&(size as u16).to_le_bytes());
    } else {
        s.push(1 << 4 | BT_INT32);
        s.extend_from_slice(&(size as u32).to_le_bytes());
    }
}

pub fn enc_int1(s: &mut Vec<u8>, x: i32) {
    if x == INT32_VEC_END {
        s.extend_from_slice(&[1 << 4 | BT_INT8, 0x81]);
    } else if x == INT32_MISSING {
        s.extend_from_slice(&[1 << 4 | BT_INT8, 0x80]);
    } else if x <= MAX_BT_INT8 && x >= MIN_BT_INT8 {
        s.extend_from_slice(&[1 << 4 | BT_INT8, x as i8 as u8]);
    } else if x <= MAX_BT_INT16 && x >= MIN_BT_INT16 {
        s.push(1 << 4 | BT_INT16);
        s.extend_from_slice(&(x as i16).to_le_bytes());
    } else {
        s.push(1 << 4 | BT_INT32);
        s.extend_from_slice(&x.to_le_bytes());
    }
}

/// bcf_enc_vint (wsize <= 0: the array's length).
pub fn enc_vint(s: &mut Vec<u8>, a: &[i32], wsize: i64) {
    let n = a.len();
    if n == 0 {
        enc_size(s, 0, BT_NULL);
        return;
    }
    if n == 1 {
        enc_int1(s, a[0]);
        return;
    }
    let wsize = if wsize <= 0 { n } else { wsize as usize };
    let mut max = i32::MIN;
    let mut min = i32::MAX;
    for &v in a {
        if max < v {
            max = v;
        }
        if min > v && v > i32::MIN + 1 {
            min = v;
        }
    }
    if max <= MAX_BT_INT8 && min >= MIN_BT_INT8 {
        enc_size(s, wsize, BT_INT8);
        for &v in a {
            s.push(match v {
                INT32_VEC_END => 0x81,
                INT32_MISSING => 0x80,
                _ => v as i8 as u8,
            });
        }
    } else if max <= MAX_BT_INT16 && min >= MIN_BT_INT16 {
        enc_size(s, wsize, BT_INT16);
        for &v in a {
            let x: i16 = match v {
                INT32_VEC_END => INT16_VEC_END,
                INT32_MISSING => INT16_MISSING,
                _ => v as i16,
            };
            s.extend_from_slice(&x.to_le_bytes());
        }
    } else {
        enc_size(s, wsize, BT_INT32);
        for &v in a {
            s.extend_from_slice(&v.to_le_bytes());
        }
    }
}

pub fn enc_vfloat(s: &mut Vec<u8>, a: &[u32]) {
    enc_size(s, a.len(), BT_FLOAT);
    for &v in a {
        s.extend_from_slice(&v.to_le_bytes());
    }
}

pub fn enc_vchar(s: &mut Vec<u8>, a: &[u8]) {
    enc_size(s, a.len(), BT_CHAR);
    s.extend_from_slice(a);
}

/// (size, type, bytes used)
pub fn dec_size(p: &[u8]) -> (usize, u8, usize) {
    let typ = p[0] & 0xf;
    let size = (p[0] >> 4) as usize;
    if size != 15 {
        return (size, typ, 1);
    }
    let (v, m) = dec_typed_int1(&p[1..]);
    (v as usize, typ, 1 + m)
}

pub fn dec_typed_int1(p: &[u8]) -> (i32, usize) {
    match p[0] & 0xf {
        BT_INT8 => (p[1] as i8 as i32, 2),
        BT_INT16 => (i16::from_le_bytes([p[1], p[2]]) as i32, 3),
        BT_INT32 => (i32::from_le_bytes([p[1], p[2], p[3], p[4]]), 5),
        BT_INT64 => (i64::from_le_bytes(p[1..9].try_into().unwrap()) as i32, 9),
        _ => (0, 1),
    }
}

/// Value i of a typed array as i64 (missing/vector end mapped to the int32 ones).
pub fn get_int(typ: u8, d: &[u8], i: usize) -> i64 {
    match typ {
        BT_INT8 => {
            let v = d[i] as i8;
            if v == INT8_MISSING {
                INT32_MISSING as i64
            } else if v == INT8_VEC_END {
                INT32_VEC_END as i64
            } else {
                v as i64
            }
        }
        BT_INT16 => {
            let v = i16::from_le_bytes([d[2 * i], d[2 * i + 1]]);
            if v == INT16_MISSING {
                INT32_MISSING as i64
            } else if v == INT16_VEC_END {
                INT32_VEC_END as i64
            } else {
                v as i64
            }
        }
        BT_INT32 => i32::from_le_bytes(d[4 * i..4 * i + 4].try_into().unwrap()) as i64,
        BT_INT64 => i64::from_le_bytes(d[8 * i..8 * i + 8].try_into().unwrap()),
        BT_FLOAT => u32::from_le_bytes(d[4 * i..4 * i + 4].try_into().unwrap()) as i64,
        BT_CHAR => d[i] as i64,
        _ => 0,
    }
}

pub fn get_float_bits(d: &[u8], i: usize) -> u32 {
    u32::from_le_bytes(d[4 * i..4 * i + 4].try_into().unwrap())
}

impl Record {
    pub fn qual_f(&self) -> f32 {
        f32::from_bits(self.qual)
    }

    /// bcf_unpack(BCF_UN_ALL).
    /// An empty record with this one's buffers.
    pub fn reset(&mut self) {
        (self.rid, self.pos, self.rlen, self.qual) = (0, 0, 0, 0);
        (self.n_allele, self.n_info, self.n_fmt, self.n_sample) = (0, 0, 0, 0);
        (self.errcode, self.is_64bit, self.unpacked) = (0, false, false);
        self.shared.clear();
        self.indiv.clear();
    }

    pub fn unpack(&mut self) {
        self.unpack_samples(None);
    }

    /// bcf_unpack, and with `keep` bcf_subset_format: only the samples marked get into the FORMAT fields.
    pub fn unpack_samples(&mut self, keep: Option<&[bool]>) {
        if self.unpacked {
            return;
        }
        self.unpacked = true;
        let sh = std::mem::take(&mut self.shared);
        let mut p: &[u8] = &sh;
        let (n, t, m) = dec_size(p);
        p = &p[m..];
        let ln = n << TYPE_SHIFT[t as usize];
        self.id.clear();
        super::text::fmt_array(&mut self.id, n, t, &p[..ln]);
        p = &p[ln..];
        // the alleles, INFO and FORMAT fields reuse the buffers the record had (or its pools)
        self.al_len.clear();
        for i in 0..self.n_allele {
            let (n, t, m) = dec_size(p);
            p = &p[m..];
            let ln = n << TYPE_SHIFT[t as usize];
            self.al_len.push(n);
            if i == self.alleles.len() {
                let a = self.al_pool.pop().unwrap_or_default();
                self.alleles.push(a);
            }
            let a = &mut self.alleles[i];
            a.clear();
            super::text::fmt_array(a, n, t, &p[..ln]);
            p = &p[ln..];
        }
        while self.alleles.len() > self.n_allele {
            let a = self.alleles.pop().unwrap();
            self.al_pool.push(a);
        }
        self.flt.clear();
        if p[0] >> 4 != 0 {
            let (n, t, m) = dec_size(p);
            p = &p[m..];
            for i in 0..n {
                self.flt.push(get_int(t, p, i) as i32);
            }
            p = &p[n << TYPE_SHIFT[t as usize]..];
        } else {
            p = &p[1..];
        }
        for i in 0..self.n_info {
            let (key, m1) = dec_typed_int1(p);
            p = &p[m1..];
            let (n, t, m) = dec_size(p);
            p = &p[m..];
            let ln = n << TYPE_SHIFT[t as usize];
            if i == self.info.len() {
                let f = self.info_pool.pop().unwrap_or_default();
                self.info.push(f);
            }
            let f = &mut self.info[i];
            f.key = key;
            f.typ = t;
            f.len = n;
            f.data.clear();
            f.data.extend_from_slice(&p[..ln]);
            p = &p[ln..];
        }
        while self.info.len() > self.n_info {
            let f = self.info.pop().unwrap();
            self.info_pool.push(f);
        }
        let ind = std::mem::take(&mut self.indiv);
        let mut q: &[u8] = &ind;
        let mut i = 0;
        while i < self.n_fmt && !q.is_empty() {
            let (id, m1) = dec_typed_int1(q);
            q = &q[m1..];
            let (n, t, m) = dec_size(q);
            q = &q[m..];
            let ln = self.n_sample * (n << TYPE_SHIFT[t as usize]);
            if i == self.fmt.len() {
                let f = self.fmt_pool.pop().unwrap_or_default();
                self.fmt.push(f);
            }
            let f = &mut self.fmt[i];
            f.id = id;
            f.typ = t;
            f.n = n;
            f.data.clear();
            match keep {
                Some(keep) if ln > 0 => {
                    for (x, _) in q[..ln].chunks_exact(f.size()).zip(keep).filter(|(_, k)| **k) {
                        f.data.extend_from_slice(x);
                    }
                }
                _ => f.data.extend_from_slice(&q[..ln]),
            }
            q = &q[ln..];
            i += 1;
        }
        if let Some(keep) = keep {
            self.n_sample = keep.iter().take(self.n_sample).filter(|&&k| k).count();
        }
        while self.fmt.len() > i {
            let f = self.fmt.pop().unwrap();
            self.fmt_pool.push(f);
        }
        self.indiv = ind;
        self.shared = sh;
    }

    /// bcf1_sync: shared/indiv rebuilt from the unpacked fields.
    pub fn repack(&mut self) {
        let mut s = std::mem::take(&mut self.shared);
        s.clear();
        if self.id == b"." || self.id.is_empty() {
            enc_size(&mut s, 0, BT_CHAR);
        } else {
            enc_vchar(&mut s, &self.id);
        }
        for a in &self.alleles {
            enc_vchar(&mut s, a);
        }
        if self.flt.is_empty() {
            enc_size(&mut s, 0, BT_NULL);
        } else {
            enc_vint(&mut s, &self.flt, -1);
        }
        for f in &self.info {
            enc_int1(&mut s, f.key);
            enc_size(&mut s, f.len, f.typ);
            s.extend_from_slice(&f.data);
        }
        let mut d = std::mem::take(&mut self.indiv);
        d.clear();
        for f in &self.fmt {
            enc_int1(&mut d, f.id);
            enc_size(&mut d, f.n, f.typ);
            d.extend_from_slice(&f.data);
        }
        self.shared = s;
        self.indiv = d;
        self.n_allele = self.alleles.len();
        self.n_info = self.info.len();
        self.n_fmt = self.fmt.len();
        self.unpacked = false;
        self.unpack();
    }

    /// bcf1_sync after bcf_update_filter: FILTER written again from `flt` (the record is unpacked), the other fields
    /// left as they are.
    pub fn sync_filter(&mut self) {
        let field = |p: &[u8]| {
            let (n, t, m) = dec_size(p);
            m + (n << type_shift(t))
        };
        let mut at = field(&self.shared);
        for _ in 0..self.n_allele {
            at += field(&self.shared[at..]);
        }
        let end = at + field(&self.shared[at..]);
        let mut f = Vec::with_capacity(8);
        enc_vint(&mut f, &self.flt, -1);
        self.shared.splice(at..end, f);
        if self.rlen == 0 && self.n_allele > 0 {
            self.rlen = self.alleles[0].len() as i64;
        }
    }

    /// An INFO field to fill (from the pool when there is one).
    pub fn new_info(&mut self) -> InfoField {
        self.info_pool.pop().unwrap_or_default()
    }
    /// A FORMAT field to fill (from the pool when there is one).
    pub fn new_fmt(&mut self) -> FmtField {
        self.fmt_pool.pop().unwrap_or_default()
    }
    /// Drops INFO field i, keeping its buffer.
    pub fn remove_info_at(&mut self, i: usize) {
        let f = self.info.remove(i);
        self.info_pool.push(f);
        self.n_info = self.info.len();
    }
    /// Drops FORMAT field i, keeping its buffer.
    pub fn remove_fmt_at(&mut self, i: usize) {
        let f = self.fmt.remove(i);
        self.fmt_pool.push(f);
        self.n_fmt = self.fmt.len();
    }

    pub fn find_info(&self, id: i32) -> Option<&InfoField> {
        self.info.iter().find(|f| f.key == id)
    }
    pub fn find_fmt(&self, id: i32) -> Option<&FmtField> {
        self.fmt.iter().find(|f| f.id == id)
    }

    /// The record as BCF bytes (bcf_write1's body).
    pub fn append_bcf(&self, dst: &mut Vec<u8>) {
        dst.extend_from_slice(&((self.shared.len() + 24) as u32).to_le_bytes());
        dst.extend_from_slice(&(self.indiv.len() as u32).to_le_bytes());
        dst.extend_from_slice(&(self.rid as u32).to_le_bytes());
        dst.extend_from_slice(&(self.pos as i32 as u32).to_le_bytes());
        dst.extend_from_slice(&(self.rlen as i32 as u32).to_le_bytes());
        dst.extend_from_slice(&self.qual.to_le_bytes());
        dst.extend_from_slice(&(self.n_info as u32 | (self.n_allele as u32) << 16).to_le_bytes());
        dst.extend_from_slice(&(self.n_sample as u32 | (self.n_fmt as u32) << 24).to_le_bytes());
        dst.extend_from_slice(&self.shared);
        dst.extend_from_slice(&self.indiv);
    }
}

/// bcf_dec_typed_int1_safe: one integer with its type byte, None past the end or of another type.
fn take_int1(p: &mut &[u8]) -> Option<i32> {
    let (&t, d) = p.split_first()?;
    let (v, n) = match t & 0xf {
        BT_INT8 => (*d.first()? as i8 as i32, 1),
        BT_INT16 => (i16::from_le_bytes(d.get(..2)?.try_into().unwrap()) as i32, 2),
        BT_INT32 => (i32::from_le_bytes(d.get(..4)?.try_into().unwrap()), 4),
        _ => return None,
    };
    *p = &d[n..];
    Some(v)
}

/// bcf_dec_size_safe: a field's number of values and their type.
#[inline(always)]
fn take_size(p: &mut &[u8]) -> Option<(usize, u8)> {
    let (&b, d) = p.split_first()?;
    *p = d;
    let n = if b >> 4 == 15 { usize::try_from(take_int1(p)?).ok()? } else { (b >> 4) as usize };
    Some((n, b & 0xf))
}

/// What `Record::check` asks of a header, kept from one record to the next.
pub struct Known {
    /// how many tags the header had
    n_ids: usize,
    /// GT's number, -1 from VCF 4.4 on and when there is none
    gt: i32,
    /// the tags below 128 that are defined, one bit each
    low: u128,
}

impl Known {
    pub const NONE: Known = Known { n_ids: 0, gt: -1, low: 0 };

    pub fn update(&mut self, h: &super::hdr::Header) {
        if self.n_ids != h.ids.len() {
            let gt = if h.version < super::hdr::VCF44 { h.id(b"GT") } else { -1 };
            *self = Known { n_ids: h.ids.len(), gt, low: (0..128).fold(0, |m, i| m | (h.id_defined(i) as u128) << i) };
        }
    }

    /// Takes an INFO or FORMAT field there is nothing to say about, as nearly all are: a key of one byte that is
    /// defined, of a usual type with fewer than 15 values, all there. Its key, type, number of values and data's length.
    #[inline(always)]
    fn take_usual(&self, p: &mut &[u8], n_sample: usize) -> Option<(i32, usize, u8, usize)> {
        let &[0x11, k, b, ref rest @ ..] = *p else { return None };
        let (n, t) = ((b >> 4) as usize, b & 0xf);
        let bytes = (n * n_sample) << type_shift(t);
        if !(1 << 4..15 << 4).contains(&b) || k >= 128 || self.low >> k & 1 == 0 || !is_field_type(t, n) || bytes > rest.len() {
            return None;
        }
        *p = &rest[bytes..];
        Some((k as i32, n, t, bytes))
    }
}

#[inline(always)]
fn take_bytes<'a>(p: &mut &'a [u8], n: usize) -> Option<&'a [u8]> {
    let (a, b) = p.split_at_checked(n)?;
    *p = b;
    Some(a)
}

/// bcf_type_shift, for the types there are not too.
#[inline(always)]
fn type_shift(t: u8) -> u32 {
    // two bits for each type
    0xb90 >> (2 * (t & 0xf)) & 3
}

const fn is_int_type(t: u8) -> bool {
    matches!(t, BT_INT8 | BT_INT16 | BT_INT32)
}

/// A type a field may have: no values are of no type (BT_NULL).
const fn is_field_type(t: u8, n: usize) -> bool {
    const ALL: u32 = 1 << BT_INT8 | 1 << BT_INT16 | 1 << BT_INT32 | 1 << BT_FLOAT | 1 << BT_CHAR;
    ALL >> t & 1 != 0 || t == BT_NULL && n == 0
}

fn type_name(t: u8) -> &'static str {
    match t {
        BT_NULL => "null",
        BT_INT8 => "int (8-bit)",
        BT_INT16 => "int (16 bit)",
        BT_INT32 => "int (32 bit)",
        BT_FLOAT => "float",
        BT_CHAR => "char",
        _ => "unknown",
    }
}

/// updatephasing: the first allele of each genotype is phased when it is the only one and called, or when all the
/// others are. Only the lowest byte of a value holds the bit. Genotypes of no values, which no VCF makes, are the
/// caller's.
fn update_phasing(gt: &mut [u8], n: usize, typ: u8) {
    let w = 1usize << type_shift(typ);
    match n {
        0 => {}
        1 => gt.iter_mut().step_by(w).for_each(|a| *a |= (*a != 0) as u8),
        2 => gt.chunks_exact_mut(2 * w).for_each(|g| g[0] |= g[w] & 1),
        _ => gt.chunks_exact_mut(n * w).for_each(|g| g[0] |= g.iter().skip(w).step_by(w).fold(1, |a, &b| a & b)),
    }
}

impl Record {
    /// bcf_record_check, for a record as it was read from a BCF: its contig and tags are in the header, its fields
    /// have types they may have and end inside it; else it is reported and the read fails. Genotypes of a file older
    /// than VCF 4.4 get the first allele's phasing as the C sets it, and a negative rlen is made again.
    /// `known` is of this header.
    pub fn check(&mut self, h: &super::hdr::Header, known: &Known) -> Result<(), ()> {
        use crate::hts::{hts_log_warning, log_enabled};
        let place = |r: &Record| {
            let name = h.ctg_name(r.rid);
            let name = if name.is_empty() { "(unknown)".into() } else { String::from_utf8_lossy(name) };
            format!("Bad BCF record at {name}:{}", r.pos + 1)
        };
        let say = |m: String| hts_log_warning(if m.contains(": Invalid FORMAT ") { "bcf_record_check_err" } else { "bcf_record_check" }, &m);
        let mut ok = true;
        // the first of a kind is reported
        let report = |reports: &mut u32, m: &dyn Fn() -> String| {
            if *reports == 0 || log_enabled(5) {
                say(m());
            }
            *reports += 1;
        };
        if h.ctg_name(self.rid).is_empty() {
            say(format!("Bad BCF record at {}: Invalid CONTIG id {}", self.pos + 1, self.rid));
            ok = false;
        }
        let shared = || -> Option<()> {
            let p = &mut &self.shared[..];
            let (n, t) = take_size(p)?;
            if t != BT_CHAR {
                say(format!("{}: Invalid ID type {t} ({})", place(self), type_name(t)));
                ok = false;
            }
            take_bytes(p, n << type_shift(t))?;
            if self.n_allele < 1 {
                say(format!("{}: No REF allele", place(self)));
                ok = false;
            }
            let mut reports = 0;
            for _ in 0..self.n_allele {
                let (n, t) = take_size(p)?;
                if t != BT_CHAR {
                    report(&mut reports, &|| format!("{}: Invalid REF/ALT type {t} ({})", place(self), type_name(t)));
                    ok = false;
                }
                take_bytes(p, n << type_shift(t))?;
            }
            let (n, t) = take_size(p)?;
            let d = if n > 0 && !is_int_type(t) {
                say(format!("{}: Invalid FILTER type {t} ({})", place(self), type_name(t)));
                ok = false;
                take_bytes(p, n << type_shift(t))?;
                &[][..]
            } else {
                take_bytes(p, n << type_shift(t))?
            };
            let mut reports = 0;
            for v in d.chunks_exact(1 << type_shift(t)) {
                let key = match t {
                    BT_INT8 => v[0] as i8 as i32,
                    BT_INT16 => i16::from_le_bytes([v[0], v[1]]) as i32,
                    _ => i32::from_le_bytes(v.try_into().unwrap()),
                };
                if !h.id_defined(key) {
                    report(&mut reports, &|| format!("{}: Invalid FILTER id {key}", place(self)));
                    ok = false;
                }
            }
            let mut reports = 0;
            for _ in 0..self.n_info {
                if known.take_usual(p, 1).is_some() {
                    continue;
                }
                let key = take_int1(p)?;
                if !h.id_defined(key) {
                    report(&mut reports, &|| format!("{}: Invalid INFO id {key}", place(self)));
                    ok = false;
                }
                let (n, t) = take_size(p)?;
                if !is_field_type(t, n) {
                    report(&mut reports, &|| format!("{}: Invalid INFO type {t} ({})", place(self), type_name(t)));
                    ok = false;
                }
                take_bytes(p, n << type_shift(t))?;
            }
            Some(())
        }();
        let bad = |r: &Record, what: &str| {
            hts_err!("[E::bcf_record_check] {} - {what}", place(r));
            Err(())
        };
        if shared.is_none() {
            return bad(self, "shared section malformed or too short");
        }
        let (mut at, mut reports) = (0, 0);
        for _ in 0..self.n_fmt {
            let p = &mut &self.indiv[at..];
            if let Some((key, n, t, bytes)) = known.take_usual(p, self.n_sample) {
                let end = self.indiv.len() - p.len();
                if key == known.gt {
                    update_phasing(&mut self.indiv[end - bytes..end], n, t);
                }
                at = end;
                continue;
            }
            let Some(key) = take_int1(p) else { return bad(self, "individuals section malformed or too short") };
            if !h.id_defined(key) {
                report(&mut reports, &|| format!("{}: Invalid FORMAT id {key}", place(self)));
                ok = false;
            }
            let Some((n, t)) = take_size(p) else { return bad(self, "individuals section malformed or too short") };
            if !is_field_type(t, n) {
                report(&mut reports, &|| format!("{}: Invalid FORMAT type {t}", place(self)));
                ok = false;
            }
            let n_data = n as u64 * self.n_sample as u64;
            if n_data > i32::MAX as u64 >> type_shift(t) {
                return bad(self, "individuals section data too large");
            }
            let bytes = (n_data as usize) << type_shift(t);
            at = self.indiv.len() - p.len();
            if p.len() < bytes {
                return bad(self, "individuals section malformed or too short");
            }
            if key == known.gt && key >= 0 {
                update_phasing(&mut self.indiv[at..at + bytes], n, t);
                // the C takes the byte after genotypes of no values for their first allele
                if let (0, 1.., Some(b)) = (n, self.n_sample, self.indiv.get_mut(at)) {
                    *b |= 1;
                }
            }
            at += bytes;
        }
        if !ok {
            return Err(());
        }
        if self.rlen < 0 {
            static WARNED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
            if !WARNED.swap(true, std::sync::atomic::Ordering::Relaxed) {
                let at = place(self).replacen("Bad BCF", "BCF", 1);
                say(format!("{at} has invalid RLEN ({}). Only one invalid RLEN will be reported.", self.rlen));
            }
            self.rlen = h.get_rlen(self).max(0);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::hdr::Header;
    use super::*;

    fn header(version: &str) -> Header {
        let t = format!(
            "##fileformat=VCFv{version}\n##contig=<ID=c>\n##INFO=<ID=N,Number=.,Type=Integer,Description=\"n\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\n"
        );
        Header::parse(t.as_bytes()).unwrap()
    }

    fn known(h: &Header) -> Known {
        let mut k = Known::NONE;
        k.update(h);
        k
    }

    fn rec(h: &mut Header, format: &str) -> Record {
        let mut r = Record::default();
        let line = format!("c\t7\tx\tA\tC,G\t.\tPASS\tN=1,2,300\t{format}");
        h.parse_vcf_line(line.as_bytes(), &mut r, 0).unwrap();
        r
    }

    /// A genotype's first allele is phased as in htslib when a BCF older than VCF 4.4 is read. Reading the text sets
    /// the same bits, but for a missing haploid among diploid ones: the end mark after it counts as a phased allele.
    /// From 4.4 on they stay as they are in the file.
    #[test]
    fn first_allele_phasing() {
        for gts in ["1\t.\t0\t2", "0|1\t0/1\t.|.\t./.", "0|1|1\t0|1/1\t0/1|1\t1|1", "1\t0|1\t0/1\t."] {
            for (version, kept) in [("4.2", false), ("4.3", false), ("4.4", true)] {
                let mut h = header(version);
                let mut want = rec(&mut h, &format!("GT\t{gts}"));
                let mut r = want.clone();
                if let [.., a @ 0, 0x81] = &mut want.indiv[..] {
                    *a = 1;
                }
                // the field: its key, its size, then the values of one byte
                let n = (r.indiv[2] >> 4) as usize;
                r.indiv[3..].iter_mut().step_by(n).for_each(|a| *a = if *a == 0x81 { *a } else { *a & !1 });
                let cleared = r.indiv.clone();
                r.check(&h, &known(&h)).unwrap();
                assert_eq!(r.indiv, if kept { cleared } else { want.indiv }, "{version} {gts}");
            }
        }
        // values of two and four bytes, three alleles: the low byte of the first
        for (typ, w) in [(BT_INT16, 2), (BT_INT32, 4)] {
            let gt = |a: [u8; 3]| a.iter().flat_map(|&x| [vec![x], vec![0; w - 1]].concat()).collect::<Vec<u8>>();
            let mut d = [gt([2, 5, 5]), gt([2, 5, 4])].concat();
            update_phasing(&mut d, 3, typ);
            assert_eq!(d, [gt([3, 5, 5]), gt([2, 5, 4])].concat());
        }
        assert!((0..16).all(|t| type_shift(t) == TYPE_SHIFT.get(t as usize).copied().unwrap_or(0)));
    }

    /// What bcf_record_check refuses, and what it lets through.
    #[test]
    fn damaged_records() {
        let mut h = header("4.2");
        let good = rec(&mut h, "GT:DP\t0/1:1\t0/1:2\t0/1:3\t0/1:4");
        let k = known(&h);
        assert_eq!(h.id(b"GT"), 2);
        // ID "x", REF, two ALT, FILTER 0, N's key, its three values of two bytes
        assert_eq!(good.shared, [0x17, b'x', 0x17, b'A', 0x17, b'C', 0x17, b'G', 0x11, 0, 0x11, 1, 0x32, 1, 0, 2, 0, 44, 1]);
        assert_eq!(good.indiv[..3], [0x11, 2, 0x21]);
        let ok = |f: &dyn Fn(&mut Record)| {
            let mut r = good.clone();
            f(&mut r);
            r.check(&h, &k).is_ok()
        };
        assert!(ok(&|_| ()));
        // a contig, tags and types there are not
        assert!(!ok(&|r| r.rid = 1));
        assert!(!ok(&|r| r.rid = -1));
        assert!(!ok(&|r| r.n_allele = 0));
        for (at, bad) in [(0, 0x11), (4, 0x15), (8, 0x15), (9, 9), (9, 0xff), (11, 9), (11, 0x80), (12, 0x36), (12, 0x10), (12, 0x42), (10, 0x15)] {
            assert!(!ok(&|r| r.shared[at] = bad), "shared {at} {bad}");
        }
        for (at, bad) in [(0, 0x15), (1, 77), (2, 0x26), (2, 0xf1), (11, 0x15), (12, 0xff), (13, 0x21)] {
            assert!(!ok(&|r| r.indiv[at] = bad), "indiv {at} {bad}");
        }
        // genotypes of no values: the next field's type byte takes the phasing bit, here 1 to 1, or 2 to 3
        let mut r = good.clone();
        r.indiv[2] = 0x01;
        r.indiv.truncate(3);
        r.indiv.extend([0x12, 3, 0, 0x11, 9, 9, 9, 9]);
        assert!(r.check(&h, &k).is_err());
        assert_eq!(r.indiv[3], 0x13);
        for n in 0..good.shared.len() {
            assert!(!ok(&|r| r.shared.truncate(n)), "shared {n}");
        }
        for n in 0..good.indiv.len() {
            assert!(!ok(&|r| r.indiv.truncate(n)), "indiv {n}");
        }
        // more than 2 GB of values in one field
        assert!(!ok(&|r| r.n_sample = 0xffffff));
        // a field of no type and no values, and bytes nobody asks for
        assert!(ok(&|r| r.shared[12] = 0));
        assert!(ok(&|r| r.indiv.extend([1, 2, 3])));
        // a negative length is made again: REF's, or up to END
        let mut r = good.clone();
        r.rlen = -5;
        r.check(&h, &k).unwrap();
        assert_eq!(r.rlen, 1);
    }

    /// FILTER alone is written again: the bytes before and after stay, whatever a new encoding would make of them.
    #[test]
    fn only_filter_changes() {
        let mut h = header("4.2");
        let mut r = rec(&mut h, "GT\t0/1\t0/1\t0/1\t0/1");
        // ID "x", REF of a zero byte, N's values in four bytes
        r.shared = vec![0x17, b'x', 0x17, 0, 0x17, b'C', 0x17, b'G', 0x11, 0, 0x11, 1, 0x13, 1, 0, 0, 0];
        for (flt, want) in [(vec![], vec![0]), (vec![0], vec![0x11, 0]), (vec![1, 300], vec![0x22, 1, 0, 44, 1]), (vec![1], vec![0x11, 1])] {
            r.rlen = 0;
            r.unpacked = false;
            r.unpack();
            r.flt = flt;
            r.sync_filter();
            let whole = [&[0x17, b'x', 0x17, 0, 0x17, b'C', 0x17, b'G'][..], &want, &[0x11, 1, 0x13, 1, 0, 0, 0]].concat();
            assert_eq!(r.shared, whole);
            assert_eq!(r.rlen, 0, "REF is empty");
        }
        let mut r = rec(&mut h, "GT\t0/1\t0/1\t0/1\t0/1");
        (r.rlen, r.flt) = (0, vec![1]);
        r.unpack();
        r.sync_filter();
        assert_eq!(r.rlen, 1);
    }

    /// The tags are looked up again when the header gets another one.
    #[test]
    fn tags_added_later() {
        let mut h = header("4.2");
        let mut k = known(&h);
        let mut r = rec(&mut h, "GT:DP\t0/1:1\t0/1:2\t0/1:3\t0/1:4");
        let new = h.ids.len() as u8;
        r.shared[11] = new;
        assert!(r.clone().check(&h, &k).is_err());
        h.append(b"##INFO=<ID=NEW,Number=1,Type=Integer,Description=\"n\">");
        k.update(&h);
        assert!(r.check(&h, &k).is_ok());
    }
}
