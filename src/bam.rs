//! BAM header and records with htslib's in-memory layout (bam1_t), so the C logic ports as is.
//! Ports bam_hdr_read + sam_hdr_sanitise, bam_read1 (qname NUL fix-up, CG tag to CIGAR, CIGAR/SEQ
//! check), bam_write1 and bam_hdr_write, bam_endpos, bam_aux_get.

use std::collections::HashMap;
use std::io::{self, Write};

use crate::hts::Bgzf;

pub const BAM_FPAIRED: u16 = 1;
pub const BAM_FPROPER_PAIR: u16 = 2;
pub const BAM_FUNMAP: u16 = 4;
pub const BAM_FMUNMAP: u16 = 8;
pub const BAM_FREAD1: u16 = 64;
pub const BAM_FREAD2: u16 = 128;
pub const BAM_FSECONDARY: u16 = 256;
pub const BAM_FQCFAIL: u16 = 512;
pub const BAM_FDUP: u16 = 1024;
pub const BAM_FSUPPLEMENTARY: u16 = 2048;

pub const BAM_CSOFT_CLIP: u32 = 4;
pub const BAM_CREF_SKIP: u32 = 3;

/// bam_cigar_type: bit 1 consumes query, bit 2 consumes reference.
#[inline]
pub fn cigar_type(op: u32) -> u32 {
    (0x3C1A7u32 >> (op << 1)) & 3
}

pub struct Header {
    /// h->text after sanitising; exactly l_text bytes (may hold NUL padding).
    pub text: Vec<u8>,
    /// Target names as C strings (up to the first NUL).
    pub names: Vec<Vec<u8>>,
    pub lens: Vec<u32>,
    name_map: Option<HashMap<Vec<u8>, i32>>,
}

pub enum HdrErr {
    /// Not BAM, truncated or invalid.
    Invalid,
}

fn read_exact_or(r: &mut Bgzf, buf: &mut [u8]) -> Result<(), HdrErr> {
    match r.read_full(buf) {
        Ok(n) if n == buf.len() => Ok(()),
        _ => Err(HdrErr::Invalid),
    }
}

impl Header {
    /// bam_hdr_read + sam_hdr_sanitise.
    pub fn read(r: &mut Bgzf) -> Result<Header, HdrErr> {
        let mut magic = [0u8; 4];
        match r.read_full(&mut magic) {
            Ok(4) if &magic == b"BAM\x01" => {}
            _ => return Err(HdrErr::Invalid),
        }
        let mut b4 = [0u8; 4];
        read_exact_or(r, &mut b4)?;
        let l_text = u32::from_le_bytes(b4) as usize;
        let mut text = Vec::new();
        // Read in pieces so a corrupt huge l_text fails on EOF rather than on allocation.
        while text.len() < l_text {
            let want = (l_text - text.len()).min(1 << 20);
            let old = text.len();
            text.resize(old + want, 0);
            read_exact_or(r, &mut text[old..])?;
        }
        read_exact_or(r, &mut b4)?;
        let n_targets = i32::from_le_bytes(b4);
        if n_targets < 0 {
            return Err(HdrErr::Invalid);
        }
        let mut names = Vec::with_capacity((n_targets as usize).min(1 << 20));
        let mut lens = Vec::with_capacity((n_targets as usize).min(1 << 20));
        for _ in 0..n_targets {
            read_exact_or(r, &mut b4)?;
            let name_len = i32::from_le_bytes(b4);
            if name_len <= 0 {
                return Err(HdrErr::Invalid);
            }
            let mut name = Vec::new();
            let mut left = name_len as usize;
            while left > 0 {
                let want = left.min(1 << 20);
                let old = name.len();
                name.resize(old + want, 0);
                read_exact_or(r, &mut name[old..])?;
                left -= want;
            }
            if let Some(p) = name.iter().position(|&c| c == 0) {
                name.truncate(p);
            }
            read_exact_or(r, &mut b4)?;
            names.push(name);
            lens.push(u32::from_le_bytes(b4));
        }
        let mut h = Header { text, names, lens, name_map: None };
        if !h.sanitise() {
            return Err(HdrErr::Invalid);
        }
        Ok(h)
    }

    /// sam_hdr_sanitise: rejects "\n[^@]", adds a missing trailing newline.
    fn sanitise(&mut self) -> bool {
        let l_text = self.text.len();
        if l_text == 0 {
            return true;
        }
        let mut last = b'\n';
        let mut i = 0;
        while i < l_text {
            let c = self.text[i];
            if c == 0 {
                break;
            }
            if last == b'\n' && c != b'@' {
                eprintln!("[E::sam_hdr_sanitise] Malformed SAM header");
                return false;
            }
            last = c;
            i += 1;
        }
        if last != b'\n' {
            if i < l_text {
                self.text[i] = b'\n';
            } else {
                self.text.push(b'\n');
            }
        }
        true
    }

    /// A copy with the target names (for formatting on other threads).
    pub fn clone_for_format(&self) -> Header {
        Header { text: Vec::new(), names: self.names.clone(), lens: self.lens.clone(), name_map: None }
    }

    pub fn n_targets(&self) -> i32 {
        self.names.len() as i32
    }

    /// The text as C sees it for strstr(): up to the first NUL.
    pub fn text_cstr(&self) -> &[u8] {
        match self.text.iter().position(|&c| c == 0) {
            Some(p) => &self.text[..p],
            None => &self.text,
        }
    }

    /// bam_name2id / sam_hdr_name2tid: names from the targets plus @SQ AN alternative names.
    pub fn name2tid(&mut self, name: &[u8]) -> i32 {
        if self.name_map.is_none() {
            let mut m: HashMap<Vec<u8>, i32> = HashMap::new();
            for (i, n) in self.names.iter().enumerate() {
                m.entry(n.clone()).or_insert(i as i32);
            }
            // @SQ AN:alt1,alt2 (header.c sam_hrecs_update_hashes): alternative names map to the
            // same reference unless already taken.
            let text = self.text_cstr().to_vec();
            for line in text.split(|&c| c == b'\n') {
                if !line.starts_with(b"@SQ\t") {
                    continue;
                }
                let mut sn: Option<&[u8]> = None;
                let mut an: Option<&[u8]> = None;
                for f in line.split(|&c| c == b'\t').skip(1) {
                    if let Some(v) = f.strip_prefix(b"SN:") {
                        sn = Some(v);
                    } else if let Some(v) = f.strip_prefix(b"AN:") {
                        an = Some(v);
                    }
                }
                if let (Some(sn), Some(an)) = (sn, an)
                    && let Some(&tid) = m.get(sn)
                {
                    for alt in an.split(|&c| c == b',') {
                        if !alt.is_empty() {
                            m.entry(alt.to_vec()).or_insert(tid);
                        }
                    }
                }
            }
            self.name_map = Some(m);
        }
        *self.name_map.as_ref().unwrap().get(name).unwrap_or(&-1)
    }

    /// bam_hdr_write (no hrecs: text and targets as read).
    pub fn write_bam<W: Write>(&self, w: &mut W) -> io::Result<()> {
        let mut b = Vec::with_capacity(self.text.len() + 16 + self.names.len() * 16);
        b.extend_from_slice(b"BAM\x01");
        b.extend_from_slice(&(self.text.len() as u32).to_le_bytes());
        b.extend_from_slice(&self.text);
        b.extend_from_slice(&(self.names.len() as i32).to_le_bytes());
        for (n, l) in self.names.iter().zip(&self.lens) {
            b.extend_from_slice(&((n.len() + 1) as i32).to_le_bytes());
            b.extend_from_slice(n);
            b.push(0);
            b.extend_from_slice(&l.to_le_bytes());
        }
        w.write_all(&b)
    }

    /// sam_hdr_write for SAM text: the text as is (l_text bytes), then @SQ lines from the targets
    /// when the text has no "@SQ\t" line.
    pub fn write_sam(&self, out: &mut Vec<u8>) {
        let t = self.text_cstr();
        let mut no_sq = true;
        let mut p = 0;
        while let Some(off) = find(&t[p..], b"@SQ\t") {
            let at = p + off;
            if at == 0 || t[at - 1] == b'\n' {
                no_sq = false;
                break;
            }
            p = at + 4;
        }
        out.extend_from_slice(&self.text);
        if no_sq {
            for (n, &l) in self.names.iter().zip(&self.lens) {
                out.extend_from_slice(b"@SQ\tSN:");
                out.extend_from_slice(n);
                out.extend_from_slice(b"\tLN:");
                crate::numfmt::put_i64(out, l as i32 as i64);
                out.push(b'\n');
            }
        }
    }
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    h.windows(n.len()).position(|w| w == n)
}

/// bam1_t: core fields plus data laid out as qname (NUL-padded to 4), cigar, seq, qual, aux.
#[derive(Default, Clone)]
pub struct Record {
    pub tid: i32,
    pub pos: i64,
    pub bin: u16,
    pub qual: u8,
    pub l_qname: u16,
    pub l_extranul: u8,
    pub flag: u16,
    pub n_cigar: u32,
    pub l_qseq: i32,
    pub mtid: i32,
    pub mpos: i64,
    pub isize: i64,
    pub data: Vec<u8>,
}

/// bam_read1 result codes.
#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum ReadErr {
    /// Truncated length field (-2).
    Truncated,
    /// Short core (-3).
    Short,
    /// Invalid record (-4).
    Invalid,
    /// BGZF/IO error while reading (htslib also returns -2/-4 here).
    Io,
}

#[inline]
fn le32(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes([b[o], b[o + 1], b[o + 2], b[o + 3]])
}

impl Record {
    #[inline]
    pub fn qname_len(&self) -> usize {
        self.l_qname as usize - 1 - self.l_extranul as usize
    }
    #[inline]
    pub fn cigar_off(&self) -> usize {
        self.l_qname as usize
    }
    #[inline]
    pub fn seq_off(&self) -> usize {
        self.l_qname as usize + 4 * self.n_cigar as usize
    }
    #[inline]
    pub fn qual_off(&self) -> usize {
        self.seq_off() + ((self.l_qseq as usize + 1) >> 1)
    }
    #[inline]
    pub fn aux_off(&self) -> usize {
        self.qual_off() + self.l_qseq as usize
    }
    #[inline]
    pub fn cigar(&self, i: usize) -> u32 {
        le32(&self.data, self.l_qname as usize + 4 * i)
    }

    /// bam_cigar2rlen
    pub fn cigar2rlen(&self) -> i64 {
        let mut l = 0i64;
        for k in 0..self.n_cigar as usize {
            let c = self.cigar(k);
            if cigar_type(c & 0xf) & 2 != 0 {
                l += (c >> 4) as i64;
            }
        }
        l
    }

    /// bam_endpos
    #[inline]
    pub fn endpos(&self) -> i64 {
        let mut rlen = if self.flag & BAM_FUNMAP != 0 { 0 } else { self.cigar2rlen() };
        if rlen == 0 {
            rlen = 1;
        }
        self.pos + rlen
    }

    /// bam_read1: Ok(false) at a clean EOF.
    pub fn read(&mut self, r: &mut Bgzf) -> Result<bool, ReadErr> {
        let mut b4 = [0u8; 4];
        match r.read_full(&mut b4) {
            Ok(0) => return Ok(false),
            Ok(4) => {}
            Ok(_) => return Err(ReadErr::Truncated),
            Err(_) => return Err(ReadErr::Io),
        }
        let block_len = i32::from_le_bytes(b4);
        if block_len < 32 {
            return Err(ReadErr::Invalid);
        }
        let mut x = [0u8; 32];
        match r.read_full(&mut x) {
            Ok(32) => {}
            Ok(_) => return Err(ReadErr::Short),
            Err(_) => return Err(ReadErr::Io),
        }
        self.tid = le32(&x, 0) as i32;
        self.pos = le32(&x, 4) as i32 as i64;
        let x2 = le32(&x, 8);
        self.bin = (x2 >> 16) as u16;
        self.qual = (x2 >> 8) as u8;
        let mut l_qname = (x2 & 0xff) as u16;
        let mut l_extranul: u8 = if l_qname % 4 != 0 { (4 - l_qname % 4) as u8 } else { 0 };
        let x3 = le32(&x, 12);
        self.flag = (x3 >> 16) as u16;
        self.n_cigar = x3 & 0xffff;
        self.l_qseq = le32(&x, 16) as i32;
        self.mtid = le32(&x, 20) as i32;
        self.mpos = le32(&x, 24) as i32 as i64;
        self.isize = le32(&x, 28) as i32 as i64;

        let new_l_data = (block_len as u32).wrapping_sub(32).wrapping_add(l_extranul as u32);
        if new_l_data > i32::MAX as u32 || self.l_qseq < 0 || l_qname < 1 {
            return Err(ReadErr::Invalid);
        }
        let need = ((self.n_cigar as u64) << 2)
            + l_qname as u64
            + l_extranul as u64
            + ((self.l_qseq as u64 + 1) >> 1)
            + self.l_qseq as u64;
        if need > new_l_data as u64 {
            return Err(ReadErr::Invalid);
        }
        let mut l_data = new_l_data as usize;
        self.data.clear();
        self.data.resize(l_data, 0);
        let lq = l_qname as usize;
        match r.read_full(&mut self.data[..lq]) {
            Ok(n) if n == lq => {}
            Ok(_) => return Err(ReadErr::Invalid),
            Err(_) => return Err(ReadErr::Io),
        }
        if self.data[lq - 1] != 0 {
            // fixup_missing_qname_nul
            if l_extranul > 0 {
                self.data[l_qname as usize] = 0;
                l_qname += 1;
                l_extranul -= 1;
            } else {
                l_data += 4;
                self.data.resize(l_data, 0);
                self.data[l_qname as usize] = 0;
                l_qname += 1;
                l_extranul = 3;
            }
        }
        for i in 0..l_extranul as usize {
            self.data[l_qname as usize + i] = 0;
        }
        l_qname += l_extranul as u16;
        self.l_qname = l_qname;
        self.l_extranul = l_extranul;
        if l_data < l_qname as usize {
            return Err(ReadErr::Invalid);
        }
        let rest = l_data - l_qname as usize;
        match r.read_full(&mut self.data[l_qname as usize..]) {
            Ok(n) if n == rest => {}
            Ok(_) => return Err(ReadErr::Invalid),
            Err(_) => return Err(ReadErr::Io),
        }
        let t2c = self.tag2cigar();
        if t2c < 0 {
            return Err(ReadErr::Invalid);
        }
        if self.n_cigar > 0 {
            let (mut rlen, qlen) = self.cigar2rqlens();
            if self.flag & BAM_FUNMAP != 0 || rlen == 0 {
                rlen = 1;
            }
            self.bin = reg2bin(self.pos, self.pos + rlen, 14, 5) as u16;
            if t2c == 0 && self.l_qseq > 0 && self.flag & BAM_FUNMAP == 0 && qlen != self.l_qseq as i64 {
                eprintln!(
                    "[E::bam_read1] CIGAR and query sequence lengths differ for {}",
                    String::from_utf8_lossy(&self.data[..self.qname_len()])
                );
                return Err(ReadErr::Invalid);
            }
        }
        Ok(true)
    }

    fn cigar2rqlens(&self) -> (i64, i64) {
        let (mut r, mut q) = (0i64, 0i64);
        for k in 0..self.n_cigar as usize {
            let c = self.cigar(k);
            let t = cigar_type(c & 0xf);
            let l = (c >> 4) as i64;
            if t & 1 != 0 {
                q += l;
            }
            if t & 2 != 0 {
                r += l;
            }
        }
        (r, q)
    }

    fn cigar2qlen(&self) -> i64 {
        self.cigar2rqlens().1
    }

    /// bam_aux_get: Ok(Some(offset of the type byte)), Ok(None) when absent, Err on corrupt aux.
    pub fn aux_get(&self, tag: [u8; 2]) -> Result<Option<usize>, ()> {
        let end = self.data.len();
        let mut s = self.aux_off();
        if end as isize - s as isize <= 2 {
            return Ok(None);
        }
        s += 2;
        loop {
            if self.data[s - 2] == tag[0] && self.data[s - 1] == tag[1] {
                let e = skip_aux(&self.data, s, end).ok_or(())?;
                let t = self.data[s];
                if (t == b'Z' || t == b'H') && self.data[e - 1] != 0 {
                    return Err(());
                }
                return Ok(Some(s));
            }
            let next = skip_aux(&self.data, s, end).ok_or(())?;
            if end as isize - next as isize <= 2 {
                return Ok(None);
            }
            s = next + 2;
        }
    }

    /// bam_tag2cigar(b, 0, 0): 0 untouched, 1 replaced from CG, <0 error.
    fn tag2cigar(&mut self) -> i32 {
        let test_cg = BAM_CSOFT_CLIP | ((self.l_qseq as u32) << 4);
        if self.n_cigar == 0 || test_cg != self.cigar(0) {
            return 0;
        }
        if self.tid < 0 || self.pos < 0 {
            return 0;
        }
        let cg = match self.aux_get(*b"CG") {
            Ok(Some(o)) => o,
            Ok(None) => return 0,
            Err(()) => return -1,
        };
        let d = &self.data;
        if d[cg] != b'B' || !(d[cg + 1] == b'I' || d[cg + 1] == b'i') {
            return 0;
        }
        let cg_len = le32(d, cg + 2);
        if cg_len < self.n_cigar || cg_len >= 1 << 29 {
            return 0;
        }
        let cigar_st = self.l_qname as usize;
        let fake_bytes = self.n_cigar as usize * 4;
        let n_cigar4 = cg_len as usize * 4;
        let cg_st = cg - 2;
        let cg_en = cg_st + 8 + n_cigar4;
        let mut nd = Vec::with_capacity(d.len() + n_cigar4);
        nd.extend_from_slice(&d[..cigar_st]);
        nd.extend_from_slice(&d[cg_st + 8..cg_en]);
        nd.extend_from_slice(&d[cigar_st + fake_bytes..cg_st]);
        if d.len() > cg_en {
            nd.extend_from_slice(&d[cg_en..]);
        }
        self.data = nd;
        self.n_cigar = cg_len;
        if self.l_qseq != 0 && self.n_cigar != 0 && self.cigar2qlen() != self.l_qseq as i64 {
            eprintln!("[E::bam_tag2cigar] CIGAR and query sequence are of different length");
            return -1;
        }
        1
    }

    /// bam_write1 into a byte buffer (a CIGAR over 65535 operations goes to a CG:B,I tag).
    pub fn write_bam(&self, out: &mut Vec<u8>) -> Result<(), ()> {
        let lq = self.l_qname as usize - self.l_extranul as usize;
        if lq > 255 {
            eprintln!("[E::bam_write1] QNAME is longer than 254 characters");
            return Err(());
        }
        if self.pos > i32::MAX as i64 || self.mpos > i32::MAX as i64 || self.isize < i32::MIN as i64 || self.isize > i32::MAX as i64 {
            eprintln!("[E::bam_write1] Positional data is too large for BAM format");
            return Err(());
        }
        let long_cigar = self.n_cigar > 0xffff;
        let mut block_len = (self.data.len() - self.l_extranul as usize + 32) as u32;
        if long_cigar {
            block_len += 16;
        }
        out.extend_from_slice(&block_len.to_le_bytes());
        out.extend_from_slice(&(self.tid as u32).to_le_bytes());
        out.extend_from_slice(&(self.pos as i32 as u32).to_le_bytes());
        out.extend_from_slice(&(((self.bin as u32) << 16) | ((self.qual as u32) << 8) | lq as u32).to_le_bytes());
        let x3 = if long_cigar { ((self.flag as u32) << 16) | 2 } else { ((self.flag as u32) << 16) | (self.n_cigar & 0xffff) };
        out.extend_from_slice(&x3.to_le_bytes());
        out.extend_from_slice(&(self.l_qseq as u32).to_le_bytes());
        out.extend_from_slice(&(self.mtid as u32).to_le_bytes());
        out.extend_from_slice(&(self.mpos as i32 as u32).to_le_bytes());
        out.extend_from_slice(&(self.isize as i32 as u32).to_le_bytes());
        out.extend_from_slice(&self.data[..lq]);
        let cst = self.l_qname as usize;
        if !long_cigar {
            out.extend_from_slice(&self.data[cst..]);
        } else {
            let cigreflen = self.cigar2rlen();
            if cigreflen >= 1 << 28 {
                eprintln!("[E::bam_write1] Record with too many CIGAR ops cannot be written in BAM");
                return Err(());
            }
            let cen = cst + self.n_cigar as usize * 4;
            out.extend_from_slice(&(((self.l_qseq as u32) << 4) | BAM_CSOFT_CLIP).to_le_bytes());
            out.extend_from_slice(&(((cigreflen as u32) << 4) | BAM_CREF_SKIP).to_le_bytes());
            out.extend_from_slice(&self.data[cen..]);
            out.extend_from_slice(b"CGBI");
            out.extend_from_slice(&self.n_cigar.to_le_bytes());
            out.extend_from_slice(&self.data[cst..cen]);
        }
        Ok(())
    }
}

#[inline]
fn aux_type2size(t: u8) -> u32 {
    match t {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' | b'B' => t as u32,
        _ => 0,
    }
}

/// htslib/samtools skip_aux: `s` points at the type byte; returns the offset after the value.
pub fn skip_aux(d: &[u8], s: usize, end: usize) -> Option<usize> {
    if s >= end {
        return Some(end);
    }
    let size = aux_type2size(d[s]);
    let s = s + 1;
    match size {
        0x5a | 0x48 => match d[s.min(end)..end].iter().position(|&c| c == 0) {
            Some(p) => Some(s + p + 1),
            None => Some(end),
        },
        0x42 => {
            if (end as isize) - (s as isize) < 5 {
                return None;
            }
            let sz = aux_type2size(d[s]);
            let n = le32(d, s + 1);
            let s = s + 5;
            let tot = sz.wrapping_mul(n);
            if sz == 0 || ((end - s) as i64) < tot as i64 {
                return None;
            }
            Some(s + tot as usize)
        }
        0 => None,
        _ => {
            if ((end as isize) - (s as isize)) < size as isize {
                return None;
            }
            Some(s + size as usize)
        }
    }
}

/// hts_reg2bin
pub fn reg2bin(beg: i64, end: i64, min_shift: i32, n_lvls: i32) -> i32 {
    let mut s = min_shift;
    let mut t: i32 = ((1 << ((n_lvls << 1) + n_lvls)) - 1) / 7;
    let end = end - 1;
    let mut l = n_lvls;
    while l > 0 {
        if beg >> s == end >> s {
            return t + (beg >> s) as i32;
        }
        l -= 1;
        s += 3;
        t -= 1 << ((l << 1) + l);
    }
    0
}
