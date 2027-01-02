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
