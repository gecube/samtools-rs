//! samtools fixmate's record work (bam_mate.c): mate fields, TLEN, MC/MQ/ms/ct tags, the record sanitizer, and a
//! template's fixing. Shared by `samtools fixmate` and minibwa's `--rs-fixmate`, so it needs only bam.rs.

use crate::bam::{Header, Record};

pub const BAM_FPAIRED: u16 = 1;
const BAM_FPROPER_PAIR: u16 = 2;
pub const BAM_FUNMAP: u16 = 4;
pub const BAM_FMUNMAP: u16 = 8;
pub const BAM_FREVERSE: u16 = 16;
pub const BAM_FMREVERSE: u16 = 32;
pub const BAM_FREAD1: u16 = 64;
pub const BAM_FREAD2: u16 = 128;
pub const BAM_FSECONDARY: u16 = 256;
pub const BAM_FSUPPLEMENTARY: u16 = 2048;
pub const MD_MIN_QUALITY: u8 = 15;

pub const FIX_POS: i32 = 2;
pub const FIX_MQUAL: i32 = 4;
pub const FIX_UNMAP: i32 = 8;
pub const FIX_CIGAR: i32 = 16;
pub const FIX_AUX: i32 = 32;
pub const FIX_CIGDUP: i32 = 64;
pub const FIX_CIGARX: i32 = 128;
pub const FIX_ALL: i32 = 127;

const CIGAR_STR: &[u8] = b"MIDNSHP=XB";

fn put_cigar(b: &Record, out: &mut Vec<u8>) {
    for i in 0..b.n_cigar as usize {
        let c = b.cigar(i);
        let (mut d, mut k, mut v) = ([0u8; 10], 10, c >> 4);
        loop {
            k -= 1;
            d[k] = b'0' + (v % 10) as u8;
            v /= 10;
            if v == 0 {
                break;
            }
        }
        out.extend_from_slice(&d[k..]);
        out.push(*CIGAR_STR.get((c & 0xf) as usize).unwrap_or(&b'?'));
    }
}

/// bam_template_cigar: the ct tag, on the leftmost read.
fn template_cigar(recs: &mut [Record], i1: usize, i2: usize) {
    let (b1, b2) = (&recs[i1], &recs[i2]);
    if b1.tid != b2.tid || b1.tid < 0 || b1.pos < 0 || b2.pos < 0 || b1.flag & BAM_FUNMAP != 0 || b2.flag & BAM_FUNMAP != 0 {
        return;
    }
    let (i1, i2) = if b1.pos > b2.pos { (i2, i1) } else { (i1, i2) };
    let (b1, b2) = (&recs[i1], &recs[i2]);
    let mut s = Vec::new();
    s.push(if b1.flag & BAM_FREAD1 != 0 { b'1' } else { b'2' });
    s.push(if b1.flag & BAM_FREVERSE != 0 { b'R' } else { b'F' });
    put_cigar(b1, &mut s);
    let end = b1.endpos();
    s.extend_from_slice(((b2.pos - end) as i32).to_string().as_bytes());
    s.push(b'T');
    s.push(if b2.flag & BAM_FREAD1 != 0 { b'1' } else { b'2' });
    s.push(if b2.flag & BAM_FREVERSE != 0 { b'R' } else { b'F' });
    put_cigar(b2, &mut s);
    s.push(0);
    for &i in &[i1, i2] {
        if let Some(t) = recs[i].aux_find(*b"ct") {
            recs[i].aux_del(t);
        }
    }
    recs[i1].aux_append(*b"ct", b'Z', &s);
}

fn sync_unmapped_pos_inner(src: &Record, dest: &mut Record) {
    if dest.flag & BAM_FUNMAP != 0 && src.flag & BAM_FUNMAP == 0 {
        dest.tid = src.tid;
        dest.pos = src.pos;
    }
}

pub fn sync_mate_inner(src: &Record, dest: &mut Record) {
    dest.mtid = src.tid;
    dest.mpos = src.pos;
    if src.flag & BAM_FREVERSE != 0 {
        dest.flag |= BAM_FMREVERSE;
    } else {
        dest.flag &= !BAM_FMREVERSE;
    }
    if src.flag & BAM_FUNMAP != 0 {
        dest.flag |= BAM_FMUNMAP;
    }
}

fn plausibly_properly_paired(a: &Record, b: &Record) -> bool {
    if a.flag & BAM_FUNMAP != 0 || b.flag & BAM_FUNMAP != 0 {
        return false;
    }
    if a.tid != b.tid {
        return false;
    }
    let a_pos = if a.flag & BAM_FREVERSE != 0 { a.endpos() } else { a.pos };
    let b_pos = if b.flag & BAM_FREVERSE != 0 { b.endpos() } else { b.pos };
    let (first, second) = if a_pos > b_pos { (b, a) } else { (a, b) };
    first.flag & BAM_FREVERSE == 0 && second.flag & BAM_FREVERSE != 0
}

pub fn sync_mq_mc(src: &Record, dest: &mut Record) {
    if src.flag & BAM_FUNMAP == 0 {
        let mq = src.qual as u32;
        if let Some(t) = dest.aux_find(*b"MQ") {
            dest.aux_del(t);
        }
        dest.aux_append(*b"MQ", b'i', &mq.to_le_bytes());
    }
    if src.flag & BAM_FUNMAP == 0 || dest.flag & BAM_FUNMAP == 0 {
        if let Some(t) = dest.aux_find(*b"MC") {
            dest.aux_del(t);
        }
        // bam_aux_append(dest, "MC", 'Z', ...), the value written in place.
        dest.data.extend_from_slice(b"MCZ");
        if src.n_cigar == 0 {
            dest.data.push(b'*');
        } else {
            put_cigar(src, &mut dest.data);
        }
        dest.data.push(0);
    }
}

fn two_mut(v: &mut [Record], a: usize, b: usize) -> (&mut Record, &mut Record) {
    assert!(a != b);
    if a < b {
        let (x, y) = v.split_at_mut(b);
        (&mut x[a], &mut y[0])
    } else {
        let (x, y) = v.split_at_mut(a);
        (&mut y[0], &mut x[b])
    }
}

fn sync_mate(recs: &mut [Record], a: usize, b: usize) {
    let (ra, rb) = two_mut(recs, a, b);
    sync_unmapped_pos_inner(ra, rb);
    sync_unmapped_pos_inner(rb, ra);
    sync_mate_inner(ra, rb);
    sync_mate_inner(rb, ra);
    sync_mq_mc(ra, rb);
    sync_mq_mc(rb, ra);
}

pub fn calc_mate_score(b: &Record) -> u32 {
    let q = &b.data[b.qual_off()..b.qual_off() + b.l_qseq.max(0) as usize];
    let mut score: u32 = 0;
    for &x in q {
        if x >= MD_MIN_QUALITY {
            score = score.wrapping_add(x as u32);
        }
    }
    score
}

fn add_mate_score(src: &Record, dest: &mut Record) {
    let ms = calc_mate_score(src);
    if let Some(t) = dest.aux_find(*b"ms") {
        dest.aux_del(t);
    }
    dest.aux_append(*b"ms", b'i', &ms.to_le_bytes());
}

fn clear_cigar(b: &mut Record) {
    let c = b.cigar_off();
    b.data.drain(c..c + 4 * b.n_cigar as usize);
    b.n_cigar = 0;
}

fn set_cigar(b: &mut Record, i: usize, v: u32) {
    let o = b.cigar_off() + 4 * i;
    b.data[o..o + 4].copy_from_slice(&v.to_le_bytes());
}

fn cigar_type(op: u32) -> u32 {
    (0x3C1A7u32 >> (op << 1)) & 3
}

/// bam_trim: trim the CIGAR to end at reference position `end`, the rest becoming soft clips.
fn bam_trim(b: &mut Record, end: i64) {
    let mut pos = b.pos;
    let n_cigar = b.n_cigar as usize;
    let mut i = 0;
    let (mut op, mut oplen) = (0u32, 0i64);
    while i < n_cigar {
        let c = b.cigar(i);
        op = c & 0xf;
        oplen = (c >> 4) as i64;
        if cigar_type(op) & 2 == 0 {
            i += 1;
            continue;
        }
        pos += oplen;
        if pos > end {
            break;
        }
        i += 1;
    }
    if i == n_cigar {
        return;
    }
    let mut old_i = i;
    let mut newc: Vec<u32> = Vec::new();
    if pos - oplen < end {
        set_cigar(b, old_i, (((end - (pos - oplen)) as u32) << 4) | op);
        old_i += 1;
        newc.push((((pos - end) as u32) << 4) | 4);
    } else if pos > end {
        b.flag |= BAM_FUNMAP;
        b.flag &= !BAM_FPROPER_PAIR;
    } else {
        newc.push(((oplen as u32) << 4) | 4);
    }
    i += 1;
    while i < n_cigar {
        let c = b.cigar(i);
        let op = c & 0xf;
        if op == 5 {
            newc.push(c);
        } else if let Some(last) = newc.last_mut() {
            *last = (((*last >> 4) + (c >> 4)) << 4) | 4;
        }
        i += 1;
    }
    let co = b.cigar_off();
    let mut cig: Vec<u8> = b.data[co..co + 4 * old_i].to_vec();
    for c in &newc {
        cig.extend_from_slice(&c.to_le_bytes());
    }
    b.data.splice(co..co + 4 * n_cigar, cig);
    b.n_cigar = (old_i + newc.len()) as u32;
}

/// bam_sanitize_options.
pub fn sanitize_options(s: &[u8]) -> Result<i32, ()> {
    let mut opt = 0;
    let mut p = 0;
    while p < s.len() {
        while p < s.len() && s[p] == b',' {
            p += 1;
        }
        let st = p;
        while p < s.len() && s[p] != b',' {
            p += 1;
        }
        let w = &s[st..];
        let has = |k: &[u8]| w.starts_with(k);
        if st == s.len() {
            break;
        }
        if has(b"all") || w[0] == b'*' {
            opt = FIX_ALL;
        } else if has(b"none") || has(b"off") {
            opt = 0;
        } else if has(b"on") {
            opt = FIX_MQUAL | FIX_UNMAP | FIX_CIGAR | FIX_AUX;
        } else if has(b"pos") {
            opt |= FIX_POS;
        } else if has(b"mqual") {
            opt |= FIX_MQUAL;
        } else if has(b"unmap") {
            opt |= FIX_UNMAP;
        } else if has(b"cigdup") {
            opt |= FIX_CIGDUP;
        } else if has(b"cigarx") {
            opt |= FIX_CIGARX | FIX_CIGDUP;
        } else if has(b"cigar") {
            opt |= FIX_CIGAR;
        } else if has(b"aux") {
            opt |= FIX_AUX;
        } else {
            eprintln!("samtools sanitize: Unrecognised keyword {}", String::from_utf8_lossy(&s[st..p]));
            return Err(());
        }
    }
    Ok(opt)
}

/// bam_sanitize; Err on a corrupt aux block.
pub fn sanitize(h: &Header, b: &mut Record, flags: i32) -> Result<(), ()> {
    if flags & FIX_POS != 0 && b.tid < 0 {
        b.pos = -1;
        if flags & FIX_UNMAP != 0 {
            b.flag |= BAM_FUNMAP;
        }
    }
    if flags & FIX_CIGAR != 0 && b.flag & BAM_FUNMAP == 0 {
        if b.pos < 0 && flags & FIX_UNMAP != 0 {
            b.flag |= BAM_FUNMAP;
        } else {
            let rlen: i64 = if b.tid >= 0 && (b.tid as usize) < h.lens.len() { h.lens[b.tid as usize] as i64 } else { 0 };
            if b.pos >= rlen && flags & FIX_UNMAP != 0 {
                b.flag |= BAM_FUNMAP;
                if flags & FIX_POS != 0 {
                    b.tid = -1;
                    b.pos = -1;
                }
            } else if b.endpos() > rlen {
                bam_trim(b, rlen);
            }
        }
    }
    if b.flag & BAM_FUNMAP != 0 {
        if flags & FIX_CIGAR != 0 && b.n_cigar > 0 {
            clear_cigar(b);
        }
        if flags & FIX_MQUAL != 0 {
            b.qual = 0;
        }
        if flags & FIX_AUX != 0 {
            // bam_aux_first / bam_aux_next walk: `from` is just after a key; the last tag runs to the end of the
            // data (trailing bytes too short for a tag stay with it).
            let end = b.data.len();
            let s0 = b.aux_off();
            if end - s0 > 2 {
                let mut from = s0 + 2;
                let mut out = Vec::with_capacity(end - s0);
                loop {
                    let next = match crate::bam::skip_aux(&b.data, from, end) {
                        None => return Err(()),
                        Some(n) if end - n <= 2 => None,
                        Some(n) => Some(n + 2),
                    };
                    let key = &b.data[from - 2..from];
                    if !(key == b"NM" || key == b"MD" || key == b"CG" || key == b"SM") {
                        out.extend_from_slice(&b.data[from - 2..next.map_or(end, |n| n - 2)]);
                    }
                    match next {
                        Some(n) => from = n,
                        None => break,
                    }
                }
                b.data.truncate(s0);
                b.data.extend_from_slice(&out);
            }
        }
    }
    if flags & FIX_CIGARX != 0 && b.flag & BAM_FUNMAP == 0 {
        for i in 0..b.n_cigar as usize {
            let c = b.cigar(i);
            let op = c & 0xf;
            if op == 7 || op == 8 {
                set_cigar(b, i, c & !0xf);
            }
        }
    }
    if flags & FIX_CIGDUP != 0 && b.flag & BAM_FUNMAP == 0 {
        let nc = b.n_cigar as usize;
        let cig: Vec<u32> = (0..nc).map(|i| b.cigar(i)).collect();
        let mut out: Vec<u32> = Vec::with_capacity(nc);
        let (mut last_op, mut last_len) = (u32::MAX, 0u32);
        for &c in &cig {
            let op = c & 0xf;
            let mut len = c >> 4;
            if op == last_op {
                if last_len + len >= 1 << 28 {
                    let j = out.len();
                    out[j - 1] = (((1u32 << 28) - 1) << 4) | op;
                    len -= (1 << 28) - 1;
                    out.push((len << 4) | op);
                } else {
                    len += last_len;
                    let j = out.len();
                    out[j - 1] = (len << 4) | op;
                }
            } else if len > 0 {
                out.push(c);
            }
            if len > 0 {
                last_op = op;
                last_len = len;
            }
        }
        if out.len() != nc {
            let co = b.cigar_off();
            let mut bytes = Vec::with_capacity(out.len() * 4);
            for c in &out {
                bytes.extend_from_slice(&c.to_le_bytes());
            }
            b.data.splice(co..co + 4 * nc, bytes);
            b.n_cigar = out.len() as u32;
        }
    }
    Ok(())
}

pub fn process_template(set: &mut [Record], ppcheck: bool, add_ct: bool, mate_score: bool, remove: bool) {
    let (mut pre, mut cur): (Option<usize>, Option<usize>) = (None, None);
    let mut rnum: [Option<usize>; 2] = [None, None];
    let mut pre_end: i64 = 0;
    for n in 0..set.len() {
        if set[n].flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0 {
            continue;
        }
        let Some(p) = pre else {
            pre = Some(n);
            rnum[(set[n].flag & BAM_FREAD2 != 0) as usize] = Some(n);
            pre_end = if set[n].flag & BAM_FUNMAP == 0 { set[n].endpos() } else { 0 };
            continue;
        };
        cur = Some(n);
        rnum[(set[n].flag & BAM_FREAD2 != 0) as usize] = Some(n);
        let cur_end = if set[n].flag & BAM_FUNMAP == 0 { set[n].endpos() } else { 0 };
        set[p].flag |= BAM_FPAIRED;
        set[n].flag |= BAM_FPAIRED;
        sync_mate(set, p, n);
        {
            let (pr, cr) = two_mut(set, p, n);
            if pr.tid == cr.tid && cr.flag & (BAM_FUNMAP | BAM_FMUNMAP) == 0 && pr.flag & (BAM_FUNMAP | BAM_FMUNMAP) == 0 {
                let cur5 = if cr.flag & BAM_FREVERSE != 0 { cur_end } else { cr.pos };
                let pre5 = if pr.flag & BAM_FREVERSE != 0 { pre_end } else { pr.pos };
                cr.isize = pre5 - cur5;
                pr.isize = cur5 - pre5;
            } else {
                cr.isize = 0;
                pr.isize = 0;
            }
        }
        if add_ct {
            template_cigar(set, p, n);
        }
        if ppcheck && !plausibly_properly_paired(&set[p], &set[n]) {
            set[p].flag &= !BAM_FPROPER_PAIR;
            set[n].flag &= !BAM_FPROPER_PAIR;
        }
        if mate_score {
            let (pr, cr) = two_mut(set, p, n);
            add_mate_score(pr, cr);
            add_mate_score(cr, pr);
        }
        if remove {
            let (pr, cr) = two_mut(set, p, n);
            if pr.flag & BAM_FUNMAP != 0 {
                cr.flag &= !(BAM_FMREVERSE | BAM_FPROPER_PAIR);
            }
            if cr.flag & BAM_FUNMAP != 0 {
                pr.flag &= !(BAM_FMREVERSE | BAM_FPROPER_PAIR);
            }
        }
    }
    if cur.is_none() {
        if let Some(p) = pre {
            let b = &mut set[p];
            b.mtid = -1;
            b.mpos = -1;
            b.isize = 0;
            b.flag &= !(BAM_FMREVERSE | BAM_FPROPER_PAIR);
        }
    }
    for n in 0..set.len() {
        if set[n].flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) == 0 {
            continue;
        }
        let is_r2 = (set[n].flag & BAM_FREAD2 != 0) as usize;
        if set[n].flag & BAM_FSUPPLEMENTARY != 0 && set[n].flag & BAM_FPAIRED != 0 {
            if let Some(m) = rnum[1 - is_r2] {
                let (mp, b) = two_mut(set, m, n);
                sync_mate_inner(mp, b);
                sync_mq_mc(mp, b);
            }
        }
    }
}

/// bam_mating_core's loop, for records handed over one by one: consecutive records with the same query name are one
/// template; each template is fixed (process_template) and its records given to `emit` in their order (with
/// `remove`, not the secondary and unmapped ones). Records go in sanitized, as the C sanitizes each one it reads.
/// `samtools fixmate` reads into `spare()` records; minibwa's `--rs-fixmate` hands over the ones it made.
pub struct Mating {
    set: Vec<Record>,
    /// Records of earlier templates, kept for their buffers (at most SPARE).
    spare: Vec<Record>,
    pub ppcheck: bool,
    pub add_ct: bool,
    pub mate_score: bool,
    pub remove: bool,
}

const SPARE: usize = 64;

impl Mating {
    pub fn new(ppcheck: bool, add_ct: bool, mate_score: bool, remove: bool) -> Mating {
        Mating { set: Vec::new(), spare: Vec::new(), ppcheck, add_ct, mate_score, remove }
    }

    /// A record to read the next one into.
    #[inline]
    pub fn spare(&mut self) -> Record {
        self.spare.pop().unwrap_or_default()
    }

    /// The next record: when its name differs from the template's, the template is fixed and emitted first.
    #[inline]
    pub fn push(&mut self, b: Record, emit: &mut dyn FnMut(&Record) -> Result<(), ()>) -> Result<(), ()> {
        if self.set.first().is_some_and(|f| f.qname() != b.qname()) {
            self.flush(emit)?;
        }
        self.set.push(b);
        Ok(())
    }

    /// The template so far fixed and emitted (at the end of the records, the last one).
    pub fn flush(&mut self, emit: &mut dyn FnMut(&Record) -> Result<(), ()>) -> Result<(), ()> {
        if self.set.is_empty() {
            return Ok(());
        }
        process_template(&mut self.set, self.ppcheck, self.add_ct, self.mate_score, self.remove);
        for b in &self.set {
            if self.remove && b.flag & (BAM_FSECONDARY | BAM_FUNMAP) != 0 {
                continue;
            }
            emit(b)?;
        }
        let room = SPARE.saturating_sub(self.spare.len());
        self.spare.extend(self.set.drain(..).take(room));
        self.set.clear();
        Ok(())
    }
}
