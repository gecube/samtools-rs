//! `--rs-output-fmt bam`: fmt_rec's fields made a BAM record directly, as samtools' sam_parse1 (samparse.rs) makes one
//! from the SAM line those fields print, without the line: RNAME and RNEXT looked up as the first @SQ of the name, the
//! position and mapping quality as printed (%d), the CIGAR, bin, sequence and quality as sam_parse1 encodes them, each
//! :i: tag in the narrowest type aux_parse picks, and the text the C appends as it is (cs, a FASTQ comment) through
//! aux_parse itself. Its warnings are sam_parse1's; where sam_parse1 refuses the line, the run ends (status 1), as the
//! chain ends when samtools cannot read it. The tests compare every record with what sam_parse1 makes of SamLine's line.

use crate::bam::{Header, Record, reg2bin};
use crate::format::{RecOut, cs};
use crate::l2b::L2b;
use crate::util::COMP;

/// The index's contigs as the header's targets: sam_parse1 takes the first @SQ of a name (-1: none, "unrecognized").
pub struct BamCtx {
    tid: Vec<i32>,
}

impl BamCtx {
    pub fn new(l2b: &L2b, h: &Header) -> BamCtx {
        let mut first: std::collections::HashMap<&[u8], i32> = std::collections::HashMap::new();
        for (i, n) in h.names.iter().enumerate() {
            first.entry(n.as_slice()).or_insert(i as i32);
        }
        BamCtx { tid: l2b.ctg.iter().map(|c| first.get(cs(&c.name)).copied().unwrap_or(-1)).collect() }
    }
}

fn die(msg: &str) -> ! {
    hts_err!("[E::sam_parse1] {msg}");
    eprintln!("[E::main_map] a record could not be made BAM as samtools reads SAM");
    std::process::exit(1);
}

/// The records of a chunk: `out[..n]` filled, the Records past `n` kept for their buffers.
pub struct BamRecs<'a> {
    pub out: &'a mut Vec<Record>,
    pub n: usize,
    ctx: &'a BamCtx,
    l2b: &'a L2b,
    /// Where the open :Z: value starts in the record's data.
    z0: usize,
    /// An empty field of the C's own text was printed: sam_parse1 refuses any field after it.
    empty_aux: bool,
}

impl<'a> BamRecs<'a> {
    pub fn new(out: &'a mut Vec<Record>, ctx: &'a BamCtx, l2b: &'a L2b) -> Self {
        BamRecs { out, n: 0, ctx, l2b, z0: 0, empty_aux: false }
    }

    #[inline]
    fn b(&mut self) -> &mut Record {
        &mut self.out[self.n - 1]
    }

    fn name(&self, tid: i64) -> String {
        String::from_utf8_lossy(cs(&self.l2b.ctg[tid as usize].name)).into_owned()
    }

    #[inline]
    fn aux_ok(&self) {
        if self.empty_aux {
            die("invalid aux tag id");
        }
    }
}

/// An :i: value as aux_parse stores it: the narrowest of c, s, i for a negative one, of C, S, I otherwise.
fn int_value(data: &mut Vec<u8>, x: i32) {
    if x < 0 {
        if x >= i8::MIN as i32 {
            data.push(b'c');
            data.push(x as i8 as u8);
        } else if x >= i16::MIN as i32 {
            data.push(b's');
            data.extend_from_slice(&(x as i16).to_le_bytes());
        } else {
            data.push(b'i');
            data.extend_from_slice(&x.to_le_bytes());
        }
    } else {
        let x = x as u32;
        if x <= u8::MAX as u32 {
            data.push(b'C');
            data.push(x as u8);
        } else if x <= u16::MAX as u32 {
            data.push(b'S');
            data.extend_from_slice(&(x as u16).to_le_bytes());
        } else {
            data.push(b'I');
            data.extend_from_slice(&x.to_le_bytes());
        }
    }
}

/// The number %d prints, as str2uint reads it back: a negative one is not a number to it.
#[inline]
fn printed_uint(v: i64) -> i64 {
    let x = v as i32;
    if x < 0 {
        die("number outside allowed range");
    }
    x as i64
}

impl RecOut for BamRecs<'_> {
    fn qname(&mut self, name: &[u8]) {
        if self.n == self.out.len() {
            self.out.push(Record::default());
        }
        self.n += 1;
        self.empty_aux = false;
        let b = self.b();
        let mut data = std::mem::take(&mut b.data);
        *b = Record::default();
        data.clear();
        if name.is_empty() {
            hts_warn!("[W::sam_parse1] empty query name");
        }
        if name.len() + 1 > 255 {
            die("query name too long");
        }
        data.extend_from_slice(name);
        data.push(0);
        let extranul = (4 - (data.len() & 3)) & 3;
        data.extend(std::iter::repeat_n(0u8, extranul));
        b.l_extranul = extranul as u8;
        b.l_qname = (name.len() + 1 + extranul) as u16;
        b.data = data;
    }

    #[inline]
    fn flag(&mut self, flag: i32) {
        if !(0..=0xffff).contains(&flag) {
            die("number outside allowed range");
        }
        self.b().flag = flag as u16;
    }

    fn place(&mut self, tid: i64, pos1: i64, mapq: i64) {
        let t = if tid < 0 { -1 } else { self.ctx.tid[tid as usize] };
        if tid >= 0 && t < 0 {
            hts_warn!("[W::sam_parse1] unrecognized reference name \"{}\"; treated as unmapped", self.name(tid));
        }
        let pos = if tid < 0 { -1 } else { printed_uint(pos1) - 1 };
        let q = if tid < 0 { 0 } else { printed_uint(mapq) };
        if q > 255 {
            die("number outside allowed range");
        }
        let b = self.b();
        b.tid = t;
        b.pos = pos;
        if b.pos < 0 && b.tid >= 0 {
            hts_warn!("[W::sam_parse1] mapped query cannot have zero coordinate; treated as unmapped");
            b.tid = -1;
        }
        if b.tid < 0 {
            b.flag |= 4;
        }
        b.qual = q as u8;
    }

    fn cigar(&mut self, c: Option<(u32, &[u32], u32, u8)>) {
        let b = self.b();
        let cigreflen;
        match c {
            None => {
                if b.flag & 4 == 0 {
                    hts_warn!("[W::sam_parse1] mapped query must have a CIGAR; treated as unmapped");
                }
                b.flag |= 4;
                cigreflen = 1;
            }
            Some((c0, ops, c1, clip)) => {
                let clip_op = if clip == b'H' { 5u32 } else { 4u32 };
                let mut rlen: i64 = 0;
                let mut n = 0u32;
                let mut put = |len: u32, op: u32, b: &mut Record| {
                    if len >= 1 << 28 {
                        hts_err!("[E::parse_cigar] CIGAR length invalid");
                        die("a CIGAR length beyond 2^28");
                    }
                    if (0x3C1A7u32 >> (op << 1)) & 2 != 0 {
                        rlen += len as i64;
                    }
                    b.data.extend_from_slice(&((len << 4) | op).to_le_bytes());
                    n += 1;
                };
                if c0 != 0 {
                    put(c0, clip_op, b);
                }
                for &o in ops {
                    if o & 0xf >= 10 {
                        // the SAM line has no letter for it (the text path stops on it too)
                        crate::util::die_abort();
                    }
                    put(o >> 4, o & 0xf, b);
                }
                if c1 != 0 {
                    put(c1, clip_op, b);
                }
                if n == 0 {
                    hts_err!("[E::parse_cigar] No CIGAR operations");
                    die("an empty CIGAR");
                }
                b.n_cigar = n;
                let r = if b.flag & 4 == 0 { rlen } else { 1 };
                cigreflen = if r == 0 { 1 } else { r };
            }
        }
        if (1i64 << 62) - 1 - cigreflen <= b.pos {
            die("read ends beyond highest supported position");
        }
        b.bin = reg2bin(b.pos, b.pos + cigreflen, 14, 5) as u16;
    }

    fn mate(&mut self, mtid: i64, same: bool, mpos1: i64, tlen: i32) {
        let mt = if mtid < 0 {
            -1
        } else if same {
            self.b().tid
        } else {
            let t = self.ctx.tid[mtid as usize];
            if t < 0 {
                hts_warn!("[W::sam_parse1] unrecognized mate reference name \"{}\"; treated as unmapped", self.name(mtid));
            }
            t
        };
        let mpos = if mtid < 0 { -1 } else { printed_uint(mpos1) - 1 };
        let b = self.b();
        b.mtid = mt;
        b.mpos = mpos;
        if b.mpos < 0 && b.mtid >= 0 {
            hts_warn!("[W::sam_parse1] mapped mate cannot have zero coordinate; treated as unmapped");
            b.mtid = -1;
        }
        b.isize = tlen as i64;
    }

    fn seq_qual(&mut self, seq: &[u8], rev: bool, comp: bool, qual: Option<&[u8]>) {
        let b = self.b();
        let l = seq.len();
        // the base printed at i
        let at = |i: usize| -> u8 {
            if rev {
                let c = seq[l - 1 - i];
                if c < 128 && comp { COMP[c as usize] } else { c }
            } else {
                seq[i]
            }
        };
        // a sequence printed as "*" is no sequence to sam_parse1
        let lq = if l == 1 && at(0) == b'*' { 0 } else { l };
        b.l_qseq = lq as i32;
        let nt = |c: u8| crate::samparse::nt16(c);
        let mut i = 0;
        while i + 1 < lq {
            b.data.push((nt(at(i)) << 4) | nt(at(i + 1)));
            i += 2;
        }
        if i < lq {
            b.data.push(nt(at(i)) << 4);
        }
        match qual {
            // QUAL printed as "*" (none, or a one-base read whose quality is '*')
            None => b.data.extend(std::iter::repeat_n(0xffu8, lq)),
            Some(q) if q.len() == 1 && q[0] == b'*' => b.data.extend(std::iter::repeat_n(0xffu8, lq)),
            Some(q) => {
                if q.len() != lq {
                    die("SEQ and QUAL are of different length");
                }
                let mut uflow = 0u8;
                if rev {
                    for &c in q.iter().rev() {
                        let v = c.wrapping_sub(33);
                        uflow |= v;
                        b.data.push(v);
                    }
                } else {
                    for &c in q {
                        let v = c.wrapping_sub(33);
                        uflow |= v;
                        b.data.push(v);
                    }
                }
                if uflow & 0x80 != 0 {
                    die("invalid QUAL character");
                }
            }
        }
    }

    #[inline]
    fn seq_qual_star(&mut self) {
        self.b().l_qseq = 0;
    }

    fn tag_i(&mut self, tag: &[u8; 2], v: i64) {
        self.aux_ok();
        let b = self.b();
        b.data.extend_from_slice(tag);
        int_value(&mut b.data, v as i32);
    }

    fn tag_z(&mut self, tag: &[u8; 2]) -> &mut Vec<u8> {
        self.aux_ok();
        let b = self.b();
        b.data.extend_from_slice(tag);
        b.data.push(b'Z');
        self.z0 = b.data.len();
        &mut self.b().data
    }

    fn tag_z_end(&mut self) {
        let z0 = self.z0;
        let b = self.b();
        // the value ends at a tab or a NUL, as aux_parse reads it; what follows a tab is fields of its own
        match b.data[z0..].iter().position(|&c| c == b'\t' || c == 0) {
            None => b.data.push(0),
            Some(k) if b.data[z0 + k] == 0 => die("invalid aux tag id"),
            Some(k) => {
                let rest = b.data[z0 + k + 1..].to_vec();
                b.data.truncate(z0 + k);
                b.data.push(0);
                self.aux_text(&rest);
            }
        }
    }

    fn aux_text(&mut self, text: &[u8]) {
        self.aux_ok();
        if text.is_empty() {
            self.empty_aux = true;
            return;
        }
        let b = self.b();
        if crate::samparse::aux_parse(text, b, false, None).is_err() {
            die("an aux field sam_parse1 refuses");
        }
    }

    fn end(&mut self) {
        let b = self.b();
        let t2c = b.tag2cigar_pub();
        if t2c == 0 {
            if b.l_qseq != 0 && b.n_cigar != 0 {
                let ql: i64 = (0..b.n_cigar as usize)
                    .filter(|&i| (0x3C1A7u32 >> ((b.cigar(i) & 0xf) << 1)) & 1 != 0)
                    .map(|i| (b.cigar(i) >> 4) as i64)
                    .sum();
                if ql != b.l_qseq as i64 {
                    die("CIGAR and query sequence are of different length");
                }
            }
        } else if t2c < 0 {
            die("a CG tag that does not fit");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every :i: value at the edges of the types comes out as aux_parse makes it from its text.
    #[test]
    fn int_tags_as_aux_parse() {
        for x in [i32::MIN, -32769, -32768, -32767, -129, -128, -127, -1, 0, 1, 254, 255, 256, 65534, 65535, 65536, i32::MAX] {
            let mut want = Record::default();
            crate::samparse::aux_parse(format!("XX:i:{x}").as_bytes(), &mut want, false, None).unwrap();
            let mut got = b"XX".to_vec();
            int_value(&mut got, x);
            assert_eq!(got, want.data, "{x}");
        }
    }
}
