//! htslib's sam_parse1: one SAM text line into a BAM record, with its warnings and errors, and the aux fields
//! (aux_parse). Shared by the samtools tree and minibwa's `--rs-fixmate`, so it needs only bam.rs, getopt's strtol
//! and numfmt's strtod.

use crate::bam::{Header, Record, reg2bin};
use crate::seqtext::{NT16, find_byte, pack_bases, push_quals_from_text};

pub fn nt16(c: u8) -> u8 {
    NT16[c as usize]
}

/// hts_str2uint: digits (a leading '+' allowed), saturating with `overflow` past `bits`.
fn str2uint(s: &[u8], p: &mut usize, bits: u32, overflow: &mut bool) -> u64 {
    let limit: u64 = if bits >= 64 { u64::MAX } else { (1u64 << bits) - 1 };
    if *p < s.len() && s[*p] == b'+' {
        *p += 1;
    }
    let mut n: u64 = 0;
    while *p < s.len() && s[*p].is_ascii_digit() {
        let d = (s[*p] - b'0') as u64;
        if n > (limit - d) / 10 {
            *overflow = true;
            n = limit;
            while *p < s.len() && s[*p].is_ascii_digit() {
                *p += 1;
            }
            return n;
        }
        n = n * 10 + d;
        *p += 1;
    }
    n
}

fn str2int(s: &[u8], p: &mut usize, bits: u32, overflow: &mut bool) -> i64 {
    let limit: u64 = (1u64 << (bits - 1)) - 1;
    let neg = *p < s.len() && s[*p] == b'-';
    if neg {
        *p += 1;
        let v = str2uint(s, p, 64, overflow);
        if v > limit + 1 {
            *overflow = true;
            return -((limit + 1) as i128) as i64;
        }
        -(v as i128) as i64
    } else {
        let v = str2uint(s, p, 64, overflow);
        if v > limit {
            *overflow = true;
            return limit as i64;
        }
        v as i64
    }
}

/// _read_token
fn token<'a>(s: &'a [u8], p: &mut usize) -> Option<&'a [u8]> {
    let t = find_byte(&s[*p..], b'\t')?;
    Some(field(s, p, t))
}

/// As `token`, for the fields of a few bytes, where a call of memchr costs more than looking at each.
#[inline]
fn short_token<'a>(s: &'a [u8], p: &mut usize) -> Option<&'a [u8]> {
    let t = s[*p..].iter().position(|&c| c == b'\t')?;
    Some(field(s, p, t))
}

#[inline]
fn field<'a>(s: &'a [u8], p: &mut usize, len: usize) -> &'a [u8] {
    let st = *p;
    *p = st + len + 1;
    &s[st..st + len]
}

/// hts_strprint: `s` between `quote`s as it fits a C buffer of `size` bytes, what is not printable escaped, "..." after
/// the closing quote when it was cut.
fn strprint(size: usize, quote: u8, s: &[u8]) -> String {
    let mut t = String::from(quote as char);
    for &c in s {
        let (c, n) = match c {
            b'\n' => (b'n', 2),
            b'\r' => (b'r', 2),
            b'\t' => (b't', 2),
            0 => (b'0', 2),
            b'\\' => (c, 2),
            _ if c == quote => (c, 2),
            b' '..=b'~' => (c, 1),
            _ => (c, 4),
        };
        if t.len() + n + 1 >= size {
            while t.len() + 3 + 1 >= size {
                t.pop();
            }
            t.push(quote as char);
            t.push_str("...");
            return t;
        }
        if n == 4 {
            t.push_str(&format!("\\x{c:02X}"));
        } else {
            if n == 2 {
                t.push('\\');
            }
            t.push(c as char);
        }
    }
    t.push(quote as char);
    t
}

const CIGAR_OPS: &[u8] = b"MIDNSHP=XB";

fn parse_flag(s: &[u8], p: &mut usize, overflow: &mut bool) -> u16 {
    let c = s.get(*p).copied().unwrap_or(0);
    if (b'1'..=b'9').contains(&c) {
        str2uint(s, p, 16, overflow) as u16
    } else if c == b'0' {
        if s.get(*p + 1) == Some(&b'\t') {
            *p += 1;
            0
        } else {
            let (v, n) = crate::getopt::strtol(&s[*p..], 0);
            *p += n.max(1);
            if v > 65535 || v < 0 {
                *overflow = true;
                65535
            } else {
                v as u16
            }
        }
    } else {
        0
    }
}

/// sam_parse1 for one line (no trailing newline).
pub fn sam_parse1(s: &[u8], h: &Header, b: &mut Record) -> Result<(), ()> {
    let err = |m: &str| {
        hts_err!("[E::sam_parse1] {m}");
    };
    let mut ov = false;
    let mut p = 0usize;
    // The references of the record before, likely those of this one.
    let last = (b.tid, b.mtid);
    // The record's buffer is used again, as bam1_t's is.
    let mut data = std::mem::take(&mut b.data);
    data.clear();
    *b = Record::default();
    let qname = token(s, &mut p).ok_or(())?;
    if qname.is_empty() {
        hts_warn!("[W::sam_parse1] empty query name");
    }
    if qname.len() + 1 > 255 {
        err("query name too long");
        return Err(());
    }
    data.reserve_exact(s.len());
    data.extend_from_slice(qname);
    data.push(0);
    let extranul = (4 - (data.len() & 3)) & 3;
    data.extend(std::iter::repeat_n(0u8, extranul));
    b.l_extranul = extranul as u8;
    b.l_qname = (qname.len() + 1 + extranul) as u16;
    b.flag = parse_flag(s, &mut p, &mut ov);
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    let rname = short_token(s, &mut p).ok_or(())?;
    if rname != b"*" {
        if h.names.is_empty() {
            err("no SQ lines present in the header");
            return Err(());
        }
        b.tid = h.parsed_name2tid(rname, last.0);
        if b.tid < 0 {
            hts_warn!("[W::sam_parse1] unrecognized reference name {}; treated as unmapped", strprint(40, b'"', rname));
        }
    } else {
        b.tid = -1;
    }
    b.pos = str2uint(s, &mut p, 62, &mut ov) as i64 - 1;
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    if b.pos < 0 && b.tid >= 0 {
        hts_warn!("[W::sam_parse1] mapped query cannot have zero coordinate; treated as unmapped");
        b.tid = -1;
    }
    if b.tid < 0 {
        b.flag |= 4;
    }
    b.qual = str2uint(s, &mut p, 8, &mut ov) as u8;
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    let cigreflen: i64;
    if s.get(p) != Some(&b'*') {
        let end = s[p..].iter().position(|&c| c == b'\t').map(|x| p + x).ok_or(())?;
        let n_cigar = s[p..end].iter().filter(|c| !c.is_ascii_digit()).count();
        if n_cigar == 0 {
            hts_err!("[E::parse_cigar] No CIGAR operations");
            return Err(());
        }
        let mut rlen: i64 = 0;
        for _ in 0..n_cigar {
            let st = p;
            let len = str2uint(s, &mut p, 28, &mut ov) as u32;
            if p == st || ov {
                hts_err!("[E::parse_cigar] CIGAR length invalid");
                return Err(());
            }
            let op = CIGAR_OPS.iter().position(|&c| c == s[p]).ok_or_else(|| hts_err!("[E::parse_cigar] Unrecognized CIGAR operator"))? as u32;
            p += 1;
            if (0x3C1A7u32 >> (op << 1)) & 2 != 0 {
                rlen += len as i64;
            }
            data.extend_from_slice(&((len << 4) | op).to_le_bytes());
        }
        b.n_cigar = n_cigar as u32;
        if s.get(p) != Some(&b'\t') {
            return Err(());
        }
        p += 1;
        let r = if b.flag & 4 == 0 { rlen } else { 1 };
        cigreflen = if r == 0 { 1 } else { r };
    } else {
        if b.flag & 4 == 0 {
            hts_warn!("[W::sam_parse1] mapped query must have a CIGAR; treated as unmapped");
        }
        b.flag |= 4;
        token(s, &mut p).ok_or(())?;
        cigreflen = 1;
    }
    if (1i64 << 62) - 1 - cigreflen <= b.pos {
        err("read ends beyond highest supported position");
        return Err(());
    }
    b.bin = reg2bin(b.pos, b.pos + cigreflen, 14, 5) as u16;
    let rnext = short_token(s, &mut p).ok_or(())?;
    if rnext == b"=" {
        b.mtid = b.tid;
    } else if rnext == b"*" {
        b.mtid = -1;
    } else {
        b.mtid = h.parsed_name2tid(rnext, last.1);
        if b.mtid < 0 {
            hts_warn!("[W::sam_parse1] unrecognized mate reference name {}; treated as unmapped", strprint(40, b'"', rnext));
        }
    }
    b.mpos = str2uint(s, &mut p, 62, &mut ov) as i64 - 1;
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    if b.mpos < 0 && b.mtid >= 0 {
        hts_warn!("[W::sam_parse1] mapped mate cannot have zero coordinate; treated as unmapped");
        b.mtid = -1;
    }
    b.isize = str2int(s, &mut p, 63, &mut ov);
    if s.get(p) != Some(&b'\t') {
        return Err(());
    }
    p += 1;
    if ov {
        err("number outside allowed range");
        return Err(());
    }
    let seq = token(s, &mut p).ok_or(())?;
    if seq != b"*" {
        b.l_qseq = seq.len() as i32;
        pack_bases(seq, &mut data);
    } else {
        b.l_qseq = 0;
    }
    let lq = b.l_qseq as usize;
    if s.get(p) == Some(&b'*') && matches!(s.get(p + 1), Some(&b'\t') | None) {
        data.extend(std::iter::repeat_n(0xffu8, lq));
        p += 2;
    } else {
        if s.len() - p < lq || !matches!(s.get(p + lq), Some(&b'\t') | None) {
            err("SEQ and QUAL are of different length");
            return Err(());
        }
        if !push_quals_from_text(&s[p..p + lq], &mut data) {
            err("invalid QUAL character");
            return Err(());
        }
        p += lq + 1;
    }
    let p = p.min(s.len());
    b.data = data;
    aux_parse(&s[p..], b, false, None).map_err(|_| ())?;
    let t2c = b.tag2cigar_pub();
    if t2c == 0 {
        if b.l_qseq != 0 && b.n_cigar != 0 {
            let ql: i64 = (0..b.n_cigar as usize).filter(|&i| (0x3C1A7u32 >> ((b.cigar(i) & 0xf) << 1)) & 1 != 0).map(|i| (b.cigar(i) >> 4) as i64).sum();
            if ql != b.l_qseq as i64 {
                err("CIGAR and query sequence are of different length");
                return Err(());
            }
        }
    } else if t2c < 0 {
        return Err(());
    }
    Ok(())
}

/// aux_parse: SAM-text aux fields ("XX:T:value", tab separated) appended to b. `lenient` skips fields it cannot
/// read (FASTQ comments); `whitelist` keeps only those tags.
pub fn aux_parse(s: &[u8], b: &mut Record, lenient: bool, whitelist: Option<&std::collections::HashSet<u16>>) -> Result<(), ()> {
    let mut q = 0usize;
    let p = s.len();
    let mut overflow = false;
    let isspace = |c: u8| c == b' ' || (b'\t'..=b'\r').contains(&c);
    let at = |i: usize| -> u8 { s.get(i).copied().unwrap_or(0) };
    'outer: while q < p {
        let checkpoint = b.data.len();
        macro_rules! perr {
            ($cond:expr, $msg:expr) => {
                if $cond {
                    if lenient {
                        while q < p && !isspace(s[q]) {
                            q += 1;
                        }
                        while q < p && isspace(s[q]) {
                            q += 1;
                        }
                        b.data.truncate(checkpoint);
                        continue 'outer;
                    } else {
                        hts_err!("[E::aux_parse] {}", $msg);
                        return Err(());
                    }
                }
            };
        }
        if p - q < 5 {
            if lenient {
                break;
            }
            hts_err!("[E::aux_parse] Incomplete aux field");
            return Err(());
        }
        perr!(s[q] < b'!' || s[q + 1] < b'!', "invalid aux tag id");
        if lenient && (s[q + 2] | s[q + 4]) != b':' {
            while q < p && !isspace(s[q]) {
                q += 1;
            }
            while q < p && isspace(s[q]) {
                q += 1;
            }
            continue;
        }
        if let Some(w) = whitelist {
            let tt = (s[q] as u16) * 256 + s[q + 1] as u16;
            if !w.contains(&tt) {
                while q < p && s[q] != b'\t' {
                    q += 1;
                }
                continue;
            }
        }
        b.data.extend_from_slice(&s[q..q + 2]);
        q += 3;
        let ty = s[q];
        q += 2;
        if ty != b'Z' && ty != b'H' {
            perr!(at(q) <= b'\t', "incomplete aux field");
        }
        match ty {
            b'A' | b'a' | b'c' | b'C' => {
                b.data.push(b'A');
                b.data.push(at(q));
                q += 1;
            }
            b'i' | b'I' => {
                if at(q) == b'-' {
                    let x = str2int(s, &mut q, 32, &mut overflow) as i32;
                    if x >= i8::MIN as i32 {
                        b.data.push(b'c');
                        b.data.push(x as i8 as u8);
                    } else if x >= i16::MIN as i32 {
                        b.data.push(b's');
                        b.data.extend_from_slice(&(x as i16).to_le_bytes());
                    } else {
                        b.data.push(b'i');
                        b.data.extend_from_slice(&x.to_le_bytes());
                    }
                } else {
                    let x = str2uint(s, &mut q, 32, &mut overflow) as u32;
                    if x <= u8::MAX as u32 {
                        b.data.push(b'C');
                        b.data.push(x as u8);
                    } else if x <= u16::MAX as u32 {
                        b.data.push(b'S');
                        b.data.extend_from_slice(&(x as u16).to_le_bytes());
                    } else {
                        b.data.push(b'I');
                        b.data.extend_from_slice(&x.to_le_bytes());
                    }
                }
            }
            b'f' | b'd' => {
                let (v, n) = crate::numfmt::c_strtod(&s[q.min(p)..]);
                q += n;
                if ty == b'f' {
                    b.data.push(b'f');
                    b.data.extend_from_slice(&(v as f32).to_le_bytes());
                } else {
                    b.data.push(b'd');
                    b.data.extend_from_slice(&v.to_le_bytes());
                }
            }
            b'Z' | b'H' => {
                let st = q.min(p);
                // strchr(q, '\t') / strlen(q): a NUL ends the value too.
                let end = s[st..].iter().position(|&c| c == b'\t' || c == 0).map_or(p, |x| st + x);
                perr!(ty == b'H' && (end - st) & 1 != 0, "hex field does not have an even number of digits");
                b.data.push(ty);
                b.data.extend_from_slice(&s[st..end]);
                b.data.push(0);
                q = end;
            }
            b'B' => {
                let sub = at(q);
                q += 1;
                perr!(at(q) != 0 && at(q) != b',' && at(q) != b'\t', "B aux field type not followed by ','");
                parse_b_vals(sub, s, &mut q, b, &mut overflow)?;
            }
            _ => {
                perr!(true, format!("unrecognized type {}", strprint(40, b'\'', &[ty])));
            }
        }
        while q < p && s[q] > b'\t' {
            q += 1;
        }
        q += 1;
    }
    if !lenient && overflow {
        hts_err!("[E::aux_parse] numeric value out of allowed range");
        return Err(());
    }
    Ok(())
}

/// sam_parse_B_vals: q points at the ',' after the subtype (or the end).
fn parse_b_vals(ty: u8, s: &[u8], q: &mut usize, b: &mut Record, overflow: &mut bool) -> Result<(), ()> {
    let size = match ty {
        b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        _ => {
            hts_err!("[E::sam_parse_B_vals] unrecognized type B:{}", ty as char);
            return Err(());
        }
    };
    let end = s[*q..].iter().position(|&c| c == b'\t').map_or(s.len(), |x| *q + x);
    let n = s[*q..end].iter().filter(|&&c| c == b',').count();
    b.data.push(b'B');
    b.data.push(ty);
    b.data.extend_from_slice(&(n as u32).to_le_bytes());
    let _ = size;
    let mut p = *q;
    for _ in 0..n {
        p += 1; // the ','
        match ty {
            b'c' => {
                let v = str2int(s, &mut p, 8, overflow);
                b.data.push(v as i8 as u8);
            }
            b'C' => {
                let v = str2uint(s, &mut p, 8, overflow);
                b.data.push(v as u8);
            }
            b's' => {
                let v = str2int(s, &mut p, 16, overflow);
                b.data.extend_from_slice(&(v as i16).to_le_bytes());
            }
            b'S' => {
                let v = str2uint(s, &mut p, 16, overflow);
                b.data.extend_from_slice(&(v as u16).to_le_bytes());
            }
            b'i' => {
                let v = str2int(s, &mut p, 32, overflow);
                b.data.extend_from_slice(&(v as i32).to_le_bytes());
            }
            b'I' => {
                let v = str2uint(s, &mut p, 32, overflow);
                b.data.extend_from_slice(&(v as u32).to_le_bytes());
            }
            _ => {
                let (v, k) = crate::numfmt::c_strtod(&s[p..]);
                p += k;
                b.data.extend_from_slice(&(v as f32).to_le_bytes());
            }
        }
        // Skip anything else up to the next ',' or the end of the field.
        while p < end && s[p] != b',' {
            p += 1;
        }
    }
    *q = p;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn same(a: &Record, b: &Record) -> bool {
        let core = |r: &Record| (r.tid, r.pos, r.bin, r.qual, r.l_qname, r.l_extranul, r.flag, r.n_cigar, r.l_qseq, r.mtid, r.mpos, r.isize);
        core(a) == core(b) && a.data == b.data
    }

    /// A record that has held other lines, longer, shorter or refused, parses a line as a new one does.
    #[test]
    fn a_used_record_parses_as_a_new_one() {
        let h = crate::hrecs::sam_text_header(b"@SQ\tSN:c1\tLN:5000\n@SQ\tSN:c2\tLN:5000\n").ok().unwrap();
        let read = |n: usize| format!("{}\t{}", "ACGTN".repeat(n), "!5?I~".repeat(n));
        let lines = [
            format!("long\t99\tc1\t100\t60\t500M\t=\t300\t700\t{}\tNM:i:3\tXB:B:S,1,2,65535\tRG:Z:g", read(100)),
            format!("s\t16\tc2\t7\t0\t2S3M\t*\t0\t0\t{}", read(1)),
            "noseq\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tXZ:Z:".to_string(),
            "noqual\t0\tc1\t1\t9\t3M\tc2\t5\t-7\tACG\t*".to_string(),
            // refused: lengths that differ, a quality below '!', a CIGAR of another length, a cut line, a bad tag
            "r\t0\tc1\t1\t9\t3M\t*\t0\t0\tACG\tII".to_string(),
            "r\t0\tc1\t1\t9\t3M\t*\t0\t0\tACG\tI I".to_string(),
            "r\t0\tc1\t1\t9\t4M\t*\t0\t0\tACG\tIII".to_string(),
            "r".to_string(),
            "r\t0\tc1\t1\t9\t3M".to_string(),
            "r\t0\tc1\t1\t9\t3M\t*\t0\t0\tACG".to_string(),
            "r\t0\tc1\t1\t9\t3M\t*\t0\t0\tACG\tIII\tNM:i".to_string(),
        ];
        let mut used = Record::default();
        for i in 0..lines.len() * lines.len() {
            for l in [&lines[i / lines.len()], &lines[i % lines.len()]] {
                let mut new = Record::default();
                let want = sam_parse1(l.as_bytes(), &h, &mut new);
                assert_eq!(want.is_ok(), lines[..4].contains(l), "{l}");
                assert_eq!(sam_parse1(l.as_bytes(), &h, &mut used), want, "{l}");
                assert!(same(&used, &new), "{l}");
            }
        }
        assert!(sam_parse1(lines[0].as_bytes(), &h, &mut used).is_ok());
        assert_eq!((used.l_qseq, used.data[used.qual_off()]), (500, 0));
    }

    /// RNAME and RNEXT as `samtools view` 1.25 resolves them: an SN: name before an AN: one, of two AN: the first.
    #[test]
    fn alternative_reference_names() {
        let h = b"@SQ\tSN:chr1\tLN:5000\tAN:1,x,,m\n@SQ\tSN:x\tLN:5000\n@SQ\tSN:chr2\tLN:5000\tAN:1,chr1,2,chr3\n@SQ\tAN:late,x\tSN:chr3\tLN:5000\n";
        let h = crate::hrecs::sam_text_header(h).ok().unwrap();
        let want = [("chr1", 0), ("1", 0), ("x", 1), ("m", 0), ("chr2", 2), ("2", 2), ("chr3", 3), ("late", 3), ("", -1), ("none", -1)];
        let mut used = Record::default();
        // the tid of the read before, which each name is tried against first
        for last in -1..5 {
            for (name, tid) in want {
                (used.tid, used.mtid) = (last, 3 - last);
                let l = format!("r\t0\t{name}\t5\t9\t4M\t{name}\t7\t0\tACGT\tIIII");
                assert!(sam_parse1(l.as_bytes(), &h, &mut used).is_ok());
                assert_eq!((used.tid, used.mtid, used.flag), (tid, tid, if tid < 0 { 4 } else { 0 }), "{name} after {last}");
            }
        }
    }

    /// The names of samtools' warnings (hts_strprint with a buffer of 40 bytes).
    #[test]
    fn strprint_is_hts_strprint() {
        let n = |k: usize, rest: &str| "n".repeat(k) + rest;
        let t = |s: &[u8]| strprint(40, b'"', s);
        assert_eq!(t(b""), "\"\"");
        assert_eq!(t(b"a b\"c\\d'"), r#""a b\"c\\d'""#);
        assert_eq!(t(b"t\x01\xff"), r#""t\x01\xFF""#);
        assert_eq!(t(n(37, "").as_bytes()), format!("\"{}\"", n(37, "")));
        assert_eq!(t(n(33, "\x01").as_bytes()), format!("\"{}\"", n(33, "\\x01")));
        for long in [n(38, ""), n(34, "\x01\x02"), n(36, "\""), n(37, "\"")] {
            assert_eq!(t(long.as_bytes()), format!("\"{}\"...", n(34, "")));
        }
        assert_eq!(strprint(40, b'\'', b"'"), r"'\''");
        assert_eq!(strprint(40, b'\'', b"\0"), r"'\0'");
    }
}
