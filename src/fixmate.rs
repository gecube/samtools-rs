//! samtools fixmate (bam_mate.c): mate fields, TLEN, MC/MQ/ms/ct tags and the record sanitizer.

use crate::alnout::{AlnOut, OutOpts, ext_is_bam, global_longs, parse_out_fmt};
use crate::bam::{Header, Record};
use crate::getopt::{HasArg::*, getopt_long, lo, parse_int};
use crate::samin::AlnIn;

const BAM_FPAIRED: u16 = 1;
const BAM_FPROPER_PAIR: u16 = 2;
const BAM_FUNMAP: u16 = 4;
const BAM_FMUNMAP: u16 = 8;
const BAM_FREVERSE: u16 = 16;
const BAM_FMREVERSE: u16 = 32;
const BAM_FREAD1: u16 = 64;
const BAM_FREAD2: u16 = 128;
const BAM_FSECONDARY: u16 = 256;
const BAM_FSUPPLEMENTARY: u16 = 2048;
const MD_MIN_QUALITY: u8 = 15;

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

fn usage() {
    eprint!("{}", crate::usage::fixmate());
}

pub fn fixmate_main(args: &[Vec<u8>]) -> i32 {
    if args.len() == 1 {
        return crate::usage::print(&crate::usage::fixmate(), true, 0);
    }
    let mut longs = global_longs(b'@' as i32, b'O' as i32);
    longs.push(lo("no-PG", No, 1));
    let p = match getopt_long(args, "rpcmMO:@:uz:", &longs) {
        Ok(p) => p,
        Err(_) => {
            usage();
            return 1;
        }
    };
    let (mut remove, mut ppcheck, mut add_ct, mut mate_score, mut no_pg) = (false, true, false, false, false);
    let mut uncompressed = false;
    let mut sanitize_flags = FIX_ALL;
    let mut out_fmt: Option<bool> = None;
    let mut oo = OutOpts::default();
    let mut nthreads = 0usize;
    let mut reference: Option<String> = None;
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        match c {
            c if c == b'r' as i32 => remove = true,
            c if c == b'p' as i32 => ppcheck = false,
            c if c == b'c' as i32 => add_ct = true,
            c if c == b'm' as i32 => mate_score = true,
            c if c == b'u' as i32 => uncompressed = true,
            1 => no_pg = true,
            c if c == b'z' as i32 => match sanitize_options(&a) {
                Ok(f) => sanitize_flags = f,
                Err(()) => std::process::exit(1),
            },
            c if c == b'@' as i32 => match parse_int(&a) {
                Some(v) => nthreads = v.max(0) as usize,
                None => {
                    usage();
                    return 1;
                }
            },
            c if c == b'O' as i32 => {
                if oo.output_fmt(&a).is_err() {
                    usage();
                    return 1;
                }
                match parse_out_fmt(&a) {
                    Some(f) => out_fmt = Some(f),
                    None => {
                        eprintln!("samtools fixmate: output format not supported by this port");
                        return 1;
                    }
                }
            }
            2004 if oo.output_fmt_option(&a).is_err() => {
                usage();
                return 1;
            }
            c if c == b'M' as i32 => {
                eprintln!("samtools fixmate: -M is not supported by this port");
                return 1;
            }
            2002 | 2005 => {
                if let Some(r) = crate::alnout::in_reference(c, &a) {
                    reference = Some(r);
                }
            }
            2008 if !crate::hts::parse_verbosity(&a) => {
                usage();
                return 1;
            }
            2007 | 2008 | 2001 | 2004 => {}
            _ => {
                usage();
                return 1;
            }
        }
    }
    if p.operands.len() < 2 {
        usage();
        return 1;
    }
    let fn_in = String::from_utf8_lossy(&p.operands[0]).into_owned();
    let fn_out = String::from_utf8_lossy(&p.operands[1]).into_owned();
    let mut rd = match AlnIn::open_ref(&fn_in, nthreads, reference.as_deref()) {
        Ok(r) => r,
        Err(crate::samin::OpenErr::Io(e)) => {
            eprintln!("samtools fixmate: cannot open input file: {}", crate::hts::strerror_text(e.raw_os_error().unwrap_or(2)));
            return 1;
        }
    };
    if nthreads > 0 {
        rd.set_cram_threads(nthreads, crate::cram::qsize_pool(nthreads));
    }
    // wmode "wb" (+"0" with -u), then sam_open_mode by extension; .bam/.sam overwrite the level digit.
    let ext = ext_is_bam(&fn_out);
    let bam = out_fmt.unwrap_or(ext != Some(false));
    let level = if uncompressed && ext.is_none() { Some(0) } else { None };
    let mut out = match AlnOut::open_opts(&fn_out, bam, level, nthreads, &oo) {
        Ok(o) => o,
        Err(e) => {
            eprintln!("samtools fixmate: cannot open output file: {e}");
            return 1;
        }
    };
    let res = mating_core(&mut rd, &mut out, remove, ppcheck, add_ct, mate_score, no_pg, sanitize_flags);
    if out.close().is_err() {
        eprintln!("[bam_mating] error while closing output file");
        return 1;
    }
    res
}

#[allow(clippy::too_many_arguments)]
fn mating_core(
    rd: &mut AlnIn,
    out: &mut AlnOut,
    remove: bool,
    ppcheck: bool,
    add_ct: bool,
    mate_score: bool,
    no_pg: bool,
    sflags: i32,
) -> i32 {
    let mut h = match rd.read_header() {
        Ok(h) => h,
        Err(_) => {
            eprintln!("[bam_mating_core] ERROR: Couldn't read header");
            return 1;
        }
    };
    let so = h.hrecs_mut().ok().and_then(|hr| hr.find_type_id(b"HD", None, b"").and_then(|hd| hr.tag_value(hd, b"SO")));
    if so.as_deref() == Some(&b"coordinate"[..]) {
        eprintln!("[bam_mating_core] ERROR: Coordinate sorted, require grouped/sorted by queryname.");
        return 1;
    }
    if !no_pg && h.add_pg_line(Some(&crate::arg_list())).is_err() {
        return 1;
    }
    if out.header(&h).is_err() {
        eprintln!("samtools fixmate: Couldn't write to output file");
        return 1;
    }
    let mut set: Vec<Record> = Vec::new();
    // Records of earlier templates, reused so their buffers are not allocated again for every read.
    let mut spare: Vec<Record> = Vec::new();
    let mut next: Option<Record> = None;
    let mut eof = false;
    let read_fail = || {
        eprintln!("samtools fixmate: Couldn't read from input file");
        1
    };
    loop {
        // next_template
        if eof {
            break;
        }
        spare.append(&mut set);
        match next.take() {
            Some(b) => set.push(b),
            None => {
                let mut b = spare.pop().unwrap_or_default();
                match rd.read(&h, &mut b) {
                    Ok(true) => {}
                    Ok(false) => break,
                    Err(_) => return read_fail(),
                }
                if sanitize(&h, &mut b, sflags).is_err() {
                    return read_fail();
                }
                set.push(b);
            }
        }
        loop {
            let mut b = spare.pop().unwrap_or_default();
            match rd.read(&h, &mut b) {
                Ok(true) => {}
                Ok(false) => {
                    eof = true;
                    break;
                }
                Err(_) => return read_fail(),
            }
            if sanitize(&h, &mut b, sflags).is_err() {
                return read_fail();
            }
            if b.qname() != set[0].qname() {
                next = Some(b);
                break;
            }
            set.push(b);
        }
        process_template(&mut set, ppcheck, add_ct, mate_score, remove);
        for b in &set {
            if remove && b.flag & (BAM_FSECONDARY | BAM_FUNMAP) != 0 {
                continue;
            }
            if out.write(&h, b).is_err() {
                eprintln!("samtools fixmate: Couldn't write to output file");
                return 1;
            }
        }
    }
    0
}

fn process_template(set: &mut [Record], ppcheck: bool, add_ct: bool, mate_score: bool, remove: bool) {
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
