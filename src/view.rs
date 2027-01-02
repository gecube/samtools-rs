//! samtools view (sam_view.c main_samview, process_aln, adjust_tags, stream_view,
//! multi_region_view) for BAM and CRAM input.

use std::collections::HashSet;

use crate::bam::{Header, ReadErr, Record, skip_aux};
use crate::expr::Filter;
use crate::getopt::{GetoptError, HasArg::*, getopt_long_quiet, lo, longopt, parse_int};
use crate::hts::Bgzf;
use crate::idxload::Index;
use crate::out::{BgzfOut, TextOut, open_out};
use crate::parsam::ParSam;
use crate::region::parse_region;
use crate::samfmt::format1;

struct Settings {
    flag_on: u16,
    flag_off: u16,
    flag_anyon: u16,
    flag_alloff: u16,
    min_mapq: i64,
    min_qlen: i64,
    keep_tag: Option<HashSet<u16>>,
    remove_tag: Option<HashSet<u16>>,
    add_flag: u16,
    remove_flag: u16,
    is_count: bool,
    count: i64,
    /// -N: read names and whether they are excluded (file given as ^FILE).
    rnhash: Option<(HashSet<Vec<u8>>, bool)>,
    filter: Option<Filter>,
    /// CRAM_OPT_REQUIRED_FIELDS for -c (count_rf)
    count_rf: u32,
    /// --write-index: the index's checks on each record written.
    idx_check: Option<crate::alnout::IdxCheck>,
    /// -o as given (writing errors name it).
    fn_out: Option<String>,
    /// -L / --region-file: the BED region lists (bedidx).
    bed: Option<crate::bedidx::RegHash>,
    /// -M (and --region-file): the multi-region iterator, each read once.
    multi_region: bool,
}

/// bam_str2flag
pub fn str2flag(s: &[u8]) -> i64 {
    let (v, n) = crate::getopt::strtol(s, 0);
    if n > 0 {
        return v as i32 as i64;
    }
    let mut flag = 0i64;
    for name in s.split(|&c| c == b',') {
        // STRNCMP(literal, beg, end-beg): a prefix of the name matches (empty matches PAIRED).
        let names: [(&[u8], i64); 12] = [
            (b"PAIRED", 1),
            (b"PROPER_PAIR", 2),
            (b"UNMAP", 4),
            (b"MUNMAP", 8),
            (b"REVERSE", 16),
            (b"MREVERSE", 32),
            (b"READ1", 64),
            (b"READ2", 128),
            (b"SECONDARY", 256),
            (b"QCFAIL", 512),
            (b"DUP", 1024),
            (b"SUPPLEMENTARY", 2048),
        ];
        match names.iter().find(|(n, _)| n.starts_with(name)) {
            Some((_, f)) => flag |= f,
            None => return -1,
        }
    }
    flag
}

fn parse_aux_list(set: &mut Option<HashSet<u16>>, arg: &[u8]) -> bool {
    let h = set.get_or_insert_with(HashSet::new);
    let mut a = arg;
    while a.len() >= 2 {
        h.insert(((a[0] as i8 as i32) << 8 | (a[1] as i8 as i32)) as u16);
        a = &a[2..];
        if a.first() == Some(&b',') {
            a = &a[1..];
        } else if !a.is_empty() {
            break;
        }
    }
    if !a.is_empty() {
        eprintln!("main_samview: Error parsing option, auxiliary tags should be exactly two characters long.");
        return false;
    }
    true
}

fn usage_err() -> i32 {
    crate::usage::print(&crate::usage::view_short(), false, 1)
}

enum Out {
    Sam(TextOut),
    /// BGZF SAM (-O sam.gz, or -O sam with a level option): each line a unit, as sam_write1 with bgzf_flush_try.
    SamGz(BgzfOut, Vec<u8>),
    SamPar(ParSam),
    Bam(BgzfOut, Vec<u8>),
    Cram(Box<crate::cram::writer::CramWriter>),
    None,
}

impl Out {
    /// sam_write1. Err(()) on a formatting or writing failure.
    #[inline]
    fn write(&mut self, h: &Header, b: &mut Record) -> Result<(), ()> {
        match self {
            Out::SamPar(p) => p.push(b),
            Out::SamGz(w, line) => {
                line.clear();
                format1(h, b, line)?;
                line.push(b'\n');
                w.write_unit(line).map_err(|_| ())
            }
            Out::Sam(t) => {
                format1(h, b, &mut t.buf)?;
                t.buf.push(b'\n');
                t.maybe_flush().map_err(|_| ())
            }
            Out::Bam(w, buf) => {
                b.write_bam(buf)?;
                if buf.len() >= 1 << 20 {
                    let r = w.write_bam_records(buf);
                    buf.clear();
                    r.map_err(|_| ())?;
                }
                Ok(())
            }
            Out::Cram(w) => w.put(b),
            Out::None => Ok(()),
        }
    }

    fn close(self) -> bool {
        match self {
            Out::Sam(mut t) => t.flush().is_ok(),
            Out::SamPar(p) => p.finish(),
            Out::SamGz(w, _) => w.finish().is_ok(),
            Out::Bam(mut w, buf) => {
                let ok = w.write_bam_records(&buf).is_ok();
                w.finish().is_ok() && ok
            }
            Out::Cram(mut w) => w.close().is_ok(),
            Out::None => true,
        }
    }
}

/// populate_lookup_from_file: whitespace-separated tokens (fscanf "%1023s").
fn read_name_list(fname: &str, set: &mut HashSet<Vec<u8>>) -> Result<(), ()> {
    let data = match std::fs::read(fname) {
        Ok(d) => d,
        Err(e) => {
            eprintln!("samtools view: failed to open \"{fname}\" for reading: {e}");
            return Err(());
        }
    };
    for tok in data.split(|c| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')) {
        for piece in tok.chunks(1023) {
            if !piece.is_empty() {
                set.insert(piece.to_vec());
            }
        }
    }
    Ok(())
}

/// process_aln: Ok(true) keep, Ok(false) filtered out, Err on a filter error.
fn process_aln(s: &mut Settings, h: &mut Header, b: &Record) -> Result<bool, ()> {
    if let Some(f) = s.filter.as_mut()
        && !f.passes(h, b)?
    {
        return Ok(false);
    }
    if s.min_qlen > 0 {
        let mut qlen = 0i64;
        for k in 0..b.n_cigar as usize {
            let c = b.cigar(k);
            let op = c & 0xf;
            if crate::bam::cigar_type(op) & 1 != 0 || op == 5 {
                qlen += (c >> 4) as i64;
            }
        }
        if qlen < s.min_qlen {
            return Ok(false);
        }
    }
    if (b.qual as i64) < s.min_mapq || (b.flag & s.flag_on) != s.flag_on || (b.flag & s.flag_off) != 0 {
        return Ok(false);
    }
    if s.flag_alloff != 0 && (b.flag & s.flag_alloff) == s.flag_alloff {
        return Ok(false);
    }
    if s.flag_anyon != 0 && (b.flag & s.flag_anyon) == 0 {
        return Ok(false);
    }
    if !s.multi_region
        && let Some(bed) = &s.bed
        && (b.tid < 0 || !crate::bedidx::overlap(bed, &h.names[b.tid as usize], b.pos, b.endpos()))
    {
        return Ok(false);
    }
    if let Some((set, discard)) = &s.rnhash {
        let q = &b.data[..b.qname_len()];
        let q = match q.iter().position(|&c| c == 0) {
            Some(p) => &q[..p],
            None => q,
        };
        if !set.contains(q) != *discard {
            return Ok(false);
        }
    }
    Ok(true)
}

/// adjust_tags: --keep-tag / -x. Err on malformed aux.
fn adjust_tags(s: &Settings, b: &mut Record) -> Result<(), ()> {
    let (set, keep) = match (&s.keep_tag, &s.remove_tag) {
        (Some(k), _) => (k, true),
        (None, Some(r)) => (r, false),
        _ => return Ok(()),
    };
    let end = b.data.len();
    let mut from = b.aux_off();
    let mut to = from;
    while from < end {
        let x = ((b.data[from] as i32) << 8 | *b.data.get(from + 1).unwrap_or(&0) as i32) as u16;
        let Some(next) = skip_aux(&b.data, from + 2, end) else {
            eprintln!(
                "[view] malformed aux data for record \"{}\"",
                String::from_utf8_lossy(&b.data[..b.qname_len()])
            );
            return Err(());
        };
        if set.contains(&x) == keep {
            if to != from {
                b.data.copy_within(from..next, to);
            }
            to += next - from;
        }
        from = next;
    }
    b.data.truncate(to);
    Ok(())
}

/// Why process_one_record returned -1: a write error also sets the exit status; other failures
/// (filter, tag editing) only stop the current loop.
#[derive(PartialEq)]
enum Stop {
    Other,
    Write,
}

/// process_one_record
#[inline]
fn process_one(s: &mut Settings, h: &mut Header, b: &mut Record, out: &mut Out) -> Result<(), Stop> {
    if process_aln(s, h, b).map_err(|_| Stop::Other)? {
        if !s.is_count {
            if s.add_flag != 0 {
                b.flag |= s.add_flag;
            }
            if s.remove_flag != 0 {
                b.flag &= !s.remove_flag;
            }
            adjust_tags(s, b).map_err(|_| Stop::Other)?;
            if out.write(h, b).is_err() || s.idx_check.as_mut().is_some_and(|c| c.push(h, b).is_err()) {
                match &s.fn_out {
                    Some(f) => eprintln!("samtools view: writing to \"{f}\" failed"),
                    None => eprintln!("samtools view: writing to standard output failed"),
                }
                return Err(Stop::Write);
            }
        }
        s.count += 1;
    }
    Ok(())
}

/// The input: BAM through BGZF, CRAM, or SAM text (plain, gzip or BGZF).
pub enum Rd {
    Bam(Bgzf),
    Cram(Box<crate::cram::CramReader>),
    Sam(crate::samin::SamIn),
}

impl Rd {
    /// sam_read1
    #[inline]
    pub fn read(&mut self, h: &Header, b: &mut Record) -> Result<bool, ReadErr> {
        match self {
            Rd::Bam(r) => sam_read1(r, h, b),
            Rd::Cram(c) => c.read(b),
            Rd::Sam(s) => s.read(h, b),
        }
    }

    /// HTS_OPT_FILTER: reads pass over the records `expr` is not true for (None: no filter).
    pub fn set_filter(&mut self, expr: Option<&[u8]>) {
        let f = expr.map(crate::expr::InFilter::new);
        match self {
            Rd::Bam(r) => r.filter = f,
            Rd::Cram(c) => c.filter = f,
            Rd::Sam(s) => s.filter = f,
        }
    }

    /// The errno the filter's tag lookups have left (0: none, or no filter).
    fn filter_errno(&self) -> i32 {
        let f = match self {
            Rd::Bam(r) => &r.filter,
            Rd::Cram(c) => &c.filter,
            Rd::Sam(s) => &s.filter,
        };
        f.as_ref().map_or(0, |f| f.errno())
    }

    /// bgzf_seek for an index query (BAM, or BGZF-compressed SAM).
    pub fn seek(&mut self, off: u64) -> std::io::Result<()> {
        match self {
            Rd::Bam(r) => r.seek(off),
            Rd::Sam(s) => s.seek(off),
            Rd::Cram(_) => Err(std::io::Error::from(std::io::ErrorKind::Unsupported)),
        }
    }

    /// bgzf_tell (BAM, or BGZF-compressed SAM).
    pub fn tell(&mut self) -> u64 {
        match self {
            Rd::Bam(r) => r.tell(),
            Rd::Sam(s) => s.bgzf().map(|b| b.tell()).unwrap_or(0),
            Rd::Cram(_) => 0,
        }
    }

    /// A thread pool (or hts_set_threads) on a CRAM input: decoding on `n` threads, results queue `qsize`.
    pub fn set_cram_threads(&mut self, n: usize, qsize: usize) {
        if let Rd::Cram(c) = self {
            c.set_threads(n, qsize);
        }
    }
}

/// Opens an alignment file as BAM or CRAM (sam_open + sam_hdr_read), with a CRAM's reference when given. `Err`
/// carries what failed: 0 open, 1 header, 2 reference.
pub fn open_bam_or_cram(path: &str, threads: usize, reference: Option<&str>) -> Result<(Rd, Header), (i32, String)> {
    open_bam_or_cram_fai(path, threads, reference, None)
}

/// open_bam_or_cram with hts_set_fai_filename's `fai` for a SAM input (@SQ lines from it when the header has none).
pub fn open_bam_or_cram_fai(
    path: &str,
    threads: usize,
    reference: Option<&str>,
    fai: Option<&str>,
) -> Result<(Rd, Header), (i32, String)> {
    let (kind, compressed, src) = crate::textin::open_detect(path).map_err(|e| (0, e.to_string()))?;
    // An empty input is htslib's empty_format: sam_hdr_read fails before any BGZF read (no truncation warning).
    if kind == crate::textin::Kind::Empty && !compressed {
        return Err((1, String::new()));
    }
    if kind == crate::textin::Kind::Sam {
        let mut s = crate::samin::SamIn::with_threads(src, compressed, threads).map_err(|e| (0, e.to_string()))?;
        let h = s.read_header_aux(fai).map_err(|_| (1, String::new()))?;
        return Ok((Rd::Sam(s), h));
    }
    let mut src = src;
    let cram = src.peek(6).map(crate::cram::is_cram).unwrap_or(false);
    if !cram && kind == crate::textin::Kind::Other && !compressed {
        if src.peek(1024).map(crate::hts::is_unknown_binary).unwrap_or(false) {
            return Err((0, crate::hts::refuse_unknown_format(path)));
        }
        // text_format: sam_hdr_read fails without reading it as BGZF
        return Err((1, String::new()));
    }
    if cram {
        let mut c = crate::cram::CramReader::open(src, path).map_err(|e| (0, crate::hts::strerror_text(e)))?;
        if let Some(r) = reference
            && c.set_reference(r).is_err()
        {
            return Err((2, String::new()));
        }
        let h = c.header();
        return Ok((Rd::Cram(Box::new(c)), h));
    }
    let mut rd = Bgzf::new_batched(src, threads);
    let h = Header::read(&mut rd).map_err(|_| (1, String::new()))?;
    Ok((Rd::Bam(rd), h))
}

/// sam_read1 for BAM: bam_read1 plus the tid/mtid range check, and the input's filter when it has one.
#[inline]
pub fn sam_read1(r: &mut Bgzf, h: &Header, b: &mut Record) -> Result<bool, ReadErr> {
    let ok = sam_read1_bam(r, h, b)?;
    if ok && r.filter.is_some() { filtered(r, h, b) } else { Ok(ok) }
}

/// sam_read1's loop once `b` is read and there is a filter: records are read until one passes.
#[cold]
fn filtered(r: &mut Bgzf, h: &Header, b: &mut Record) -> Result<bool, ReadErr> {
    while let Some(f) = r.filter.as_mut() {
        if f.passes(|| h.copy(), b)? {
            break;
        }
        if !sam_read1_bam(r, h, b)? {
            return Ok(false);
        }
    }
    Ok(true)
}

#[inline]
fn sam_read1_bam(r: &mut Bgzf, h: &Header, b: &mut Record) -> Result<bool, ReadErr> {
    let ok = b.read(r)?;
    if ok && (b.tid >= h.n_targets() || b.tid < -1 || b.mtid >= h.n_targets() || b.mtid < -1) {
        return Err(ReadErr::Range);
    }
    Ok(ok)
}

/// main_samview's `goto view_end` on a -q or -m that is no number: ret is still 0, so the exit status is 0, and a -c
/// seen before it prints its count, 0. With -o seen before it too, samtools writes to a file it has not opened (a
/// segmentation fault): here that is a failure, exit status 1.
fn bad_number(is_count: bool, has_out: bool) -> i32 {
    if !is_count {
        return 0;
    }
    if has_out {
        return 1;
    }
    match open_out(None).and_then(|mut w| w.write_all(b"0\n").and_then(|()| w.flush())) {
        Ok(()) => 0,
        Err(_) => 1,
    }
}

pub fn main(args: &[Vec<u8>]) -> i32 {
    if args.len() == 1 && std::io::IsTerminal::is_terminal(&std::io::stdin()) {
        return crate::usage::print(&crate::usage::view_short(), true, 0);
    }
    let longs = [
        lo("input-fmt", Required, longopt(b'-') + 1000),
        lo("input-fmt-option", Required, 1001),
        lo("output-fmt", Required, b'O' as i32),
        lo("output-fmt-option", Required, 1002),
        lo("reference", Required, b'T' as i32),
        lo("threads", Required, b'@' as i32),
        lo("write-index", No, 1003),
        lo("verbosity", Required, 1004),
        lo("add-flags", Required, longopt(b'a')),
        lo("bam", No, b'b' as i32),
        lo("count", No, b'c' as i32),
        lo("cram", No, b'C' as i32),
        lo("excl-flags", Required, b'F' as i32),
        lo("exclude-flags", Required, b'F' as i32),
        lo("fast", No, b'1' as i32),
        lo("header-only", No, b'H' as i32),
        lo("help", No, longopt(b'?')),
        lo("incl-flags", Required, longopt(b'g')),
        lo("include-flags", Required, longopt(b'g')),
        lo("rf", Required, longopt(b'g')),
        lo("keep-tag", Required, longopt(b'x')),
        lo("min-MQ", Required, b'q' as i32),
        lo("min-mq", Required, b'q' as i32),
        lo("min-qlen", Required, b'm' as i32),
        lo("no-header", No, longopt(b'H')),
        lo("no-PG", No, longopt(b'P')),
        lo("output", Required, b'o' as i32),
        lo("remove-flags", Required, longopt(b'r')),
        lo("remove-tag", Required, b'x' as i32),
        lo("require-flags", Required, b'f' as i32),
        lo("uncompressed", No, b'u' as i32),
        lo("with-header", No, b'h' as i32),
        lo("region-file", Required, longopt(b'L')),
        lo("regions-file", Required, longopt(b'L')),
        lo("target-file", Required, b'L' as i32),
        lo("targets-file", Required, b'L' as i32),
        lo("use-index", No, b'M' as i32),
    ];
    let parsed = match getopt_long_quiet(args, "SbBcCt:h1Ho:O:q:f:F:G:ul:r:T:R:N:d:D:L:s:@:m:x:U:MXe:pPz:n", &longs) {
        Ok(p) => p,
        // sam_view.c runs getopt_long with opterr = 0 and reports the error itself; '-?' is the long help
        Err(GetoptError::Unknown(c, _)) if c == b'?' as i32 => return crate::usage::print(&crate::usage::view_long(), true, 0),
        Err(GetoptError::Unknown(0, s)) => {
            eprintln!("samtools view: unrecognised option '{s}'");
            return usage_err();
        }
        // optopt: the option, or a long option's value, printed as one byte by %c
        Err(GetoptError::Unknown(c, _) | GetoptError::MissingArg(c) | GetoptError::NoArgAllowed(c)) => {
            let mut m = b"samtools view: invalid option -- '".to_vec();
            m.extend_from_slice(&[c as u8, b'\'', b'\n']);
            let _ = std::io::Write::write_all(&mut std::io::stderr(), &m);
            return usage_err();
        }
    };
    let mut s = Settings {
        flag_on: 0,
        flag_off: 0,
        flag_anyon: 0,
        flag_alloff: 0,
        min_mapq: 0,
        min_qlen: 0,
        keep_tag: None,
        remove_tag: None,
        add_flag: 0,
        remove_flag: 0,
        is_count: false,
        count: 0,
        rnhash: None,
        filter: None,
        count_rf: crate::cram::SAM_FLAG,
        idx_check: None,
        fn_out: None,
        bed: None,
        multi_region: false,
    };
    let mut reference: Option<String> = None;
    // --input-fmt-option filter=: applied as records are read, before view's own -e
    let mut in_filter: Option<Vec<u8>> = None;
    // --input-fmt-option required_fields=: the fields a CRAM input is decoded for
    let mut required_fields: Option<u32> = None;
    let mut fn_fai: Option<String> = None;
    let mut ga_reference: Option<String> = None;
    let mut no_pg = false;
    let mut is_header = false;
    let mut is_header_only = false;
    let mut out_format: u8 = 0;
    let mut compress_level: i32 = -1;
    let mut oo = crate::alnout::OutOpts::default();
    let mut fn_out: Option<String> = None;
    let mut nthreads: usize = 0;
    let mut write_index = false;
    for (c, arg) in parsed.opts {
        let a = arg.unwrap_or_default();
        let flag = |a: &[u8]| -> Option<u16> {
            let f = str2flag(a);
            if f < 0 {
                eprintln!("samtools view: Unknown flag '{}'", String::from_utf8_lossy(a));
                None
            } else {
                Some(f as u16)
            }
        };
        match c {
            c if c == b'c' as i32 => s.is_count = true,
            c if c == b'S' as i32 => {}
            c if c == b't' as i32 => fn_fai = Some(String::from_utf8_lossy(&a).into_owned()),
            c if c == b'b' as i32 => out_format = b'b',
            c if c == b'C' as i32 => out_format = b'c',
            c if c == b'h' as i32 => is_header = true,
            c if c == b'H' as i32 => is_header_only = true,
            c if c == longopt(b'H') => {
                is_header = false;
                is_header_only = false
            }
            c if c == b'o' as i32 => fn_out = Some(String::from_utf8_lossy(&a).into_owned()),
            c if c == b'f' as i32 => match flag(&a) {
                Some(f) => {
                    s.flag_on |= f;
                    s.count_rf |= crate::cram::SAM_FLAG | crate::cram::SAM_RNEXT;
                }
                None => return 1,
            },
            c if c == b'F' as i32 => match flag(&a) {
                Some(f) => {
                    s.flag_off |= f;
                    s.count_rf |= crate::cram::SAM_FLAG | crate::cram::SAM_RNEXT;
                }
                None => return 1,
            },
            c if c == longopt(b'g') => match flag(&a) {
                Some(f) => {
                    s.flag_anyon |= f;
                    s.count_rf |= crate::cram::SAM_FLAG | crate::cram::SAM_RNEXT;
                }
                None => return 1,
            },
            c if c == b'G' as i32 => match flag(&a) {
                Some(f) => {
                    s.flag_alloff |= f;
                    s.count_rf |= crate::cram::SAM_FLAG | crate::cram::SAM_RNEXT;
                }
                None => return 1,
            },
            c if c == longopt(b'r') => match flag(&a) {
                Some(f) => s.remove_flag |= f,
                None => return 1,
            },
            c if c == longopt(b'a') => match flag(&a) {
                Some(f) => s.add_flag |= f,
                None => return 1,
            },
            c if c == b'q' as i32 => match parse_int(&a).filter(|v| i32::try_from(*v).is_ok()) {
                Some(v) => {
                    s.min_mapq = v;
                    s.count_rf |= crate::cram::SAM_MAPQ;
                }
                None => {
                    eprintln!("samtools view: Incorrect min_mapQ \"{}\"", String::from_utf8_lossy(&a));
                    return bad_number(s.is_count, fn_out.is_some());
                }
            },
            c if c == b'm' as i32 => match parse_int(&a).filter(|v| i32::try_from(*v).is_ok()) {
                Some(v) => {
                    s.min_qlen = v;
                    s.count_rf |= crate::cram::SAM_SEQ;
                }
                None => {
                    eprintln!("samtools view: Incorrect min_qlen \"{}\"", String::from_utf8_lossy(&a));
                    return bad_number(s.is_count, fn_out.is_some());
                }
            },
            c if c == b'u' as i32 => compress_level = 0,
            c if c == b'1' as i32 => compress_level = 1,
            c if c == b'x' as i32 => {
                let ok = if a.first() == Some(&b'^') {
                    parse_aux_list(&mut s.keep_tag, &a[1..])
                } else {
                    parse_aux_list(&mut s.remove_tag, &a)
                };
                if !ok {
                    return usage_err();
                }
            }
            c if c == longopt(b'x') => {
                if !parse_aux_list(&mut s.keep_tag, &a) {
                    return usage_err();
                }
            }
            c if c == longopt(b'P') => no_pg = true,
            c if c == b'L' as i32 || c == longopt(b'L') => {
                if c == longopt(b'L') {
                    s.multi_region = true;
                }
                let f = String::from_utf8_lossy(&a).into_owned();
                match crate::bedidx::read(&f) {
                    Ok(h) => s.bed = Some(h),
                    Err(e) => {
                        // print_error_errno: no ": strerror" after a parse error (errno 0)
                        if e != 0 {
                            eprintln!("samtools view: Could not read file \"{f}\": {}", crate::hts::strerror_text(e));
                        } else {
                            eprintln!("samtools view: Could not read file \"{f}\"");
                        }
                        return 1;
                    }
                }
                s.count_rf |= crate::cram::SAM_POS | crate::cram::SAM_RNAME | crate::cram::SAM_CIGAR;
            }
            c if c == b'M' as i32 => s.multi_region = true,
            c if c == b'N' as i32 => {
                let discard = a.first() == Some(&b'^');
                if let Some((_, d)) = &s.rnhash
                    && *d != discard
                {
                    eprintln!("samtools view: cannot mix include and exclude read-name files in the same command line");
                    return 1;
                }
                let set = &mut s.rnhash.get_or_insert_with(|| (HashSet::new(), discard)).0;
                let fname = String::from_utf8_lossy(&a[discard as usize..]).into_owned();
                if read_name_list(&fname, set).is_err() {
                    return 1;
                }
                s.rnhash.as_mut().unwrap().1 = discard;
                s.count_rf |= crate::cram::SAM_QNAME;
            }
            c if c == b'e' as i32 => {
                s.filter = Some(Filter::new(&a));
                s.count_rf = crate::cram::ALL_FIELDS;
            }
            c if c == b'T' as i32 => {
                reference = Some(String::from_utf8_lossy(&a).into_owned());
                ga_reference = reference.clone();
            }
            1001 => match crate::alnout::input_fmt_option_rf("view", &a, &mut reference, &mut in_filter, Some(&mut required_fields)) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => return usage_err(),
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            },
            c if c == b'@' as i32 => match parse_int(&a).filter(|v| i32::try_from(*v).is_ok()) {
                Some(v) => nthreads = v.max(0) as usize,
                None => {
                    eprintln!("Invalid threads value.");
                    return usage_err();
                }
            },
            c if c == b'O' as i32 => {
                if oo.output_fmt(&a).is_err() {
                    return usage_err();
                }
                // ga.out.format: it decides the format written; -b (out_format) still decides the header
                if !matches!(oo.fmt.as_deref(), Some(b"sam" | b"sam.gz" | b"bam" | b"cram")) {
                    eprintln!("samtools view: output format \"{}\" not supported by this port", String::from_utf8_lossy(&a));
                    return 1;
                }
            }
            c if c == longopt(b'?') => return crate::usage::print(&crate::usage::view_long(), true, 0),
            1004 => {
                if !crate::hts::parse_verbosity(&a) {
                    return usage_err();
                }
            }
            1002 => {
                if oo.output_fmt_option(&a).is_err() {
                    return usage_err();
                }
            }
            1003 => write_index = true,
            // --input-fmt: '-' in SAM_OPT_GLOBAL_OPTIONS, getopt_long's '?'
            c if c == longopt(b'-') + 1000 => return usage_err(),
            _ => {
                eprintln!("samtools view: option not supported by this port");
                return 1;
            }
        }
    }
    if fn_fai.is_none()
        && let Some(r) = &ga_reference
    {
        fn_fai = crate::faidx::fai_path(r);
    }
    if is_header_only {
        is_header = true;
    }
    // Output mode: explicit format, else -u/-1 imply BAM unless the name says .sam, else from the
    // file name extension (sam_open_mode), else SAM.
    // hts_open: "out.bam##idx##out.bam.bai" writes out.bam (its extension decides) and names its index.
    let file_out: Option<String> = fn_out.as_deref().map(|f| crate::alnout::split_idx(f).0.to_string());
    s.fn_out = fn_out.clone();
    let ext_fmt = file_out.as_deref().and_then(|f| {
        let l = f.to_ascii_lowercase();
        if l.ends_with(".bam") {
            Some(b'b')
        } else if l.ends_with(".sam") {
            Some(b's')
        } else if l.ends_with(".sam.gz") {
            Some(b'z')
        } else if l.ends_with(".cram") {
            Some(b'c')
        } else {
            None
        }
    });
    // CRAM: -O cram, else -C, else a .cram name (out_mode[1] == 'c')
    let cram_out = match oo.fmt.as_deref() {
        Some(f) => f == b"cram",
        None => out_format == b'c' || (out_format == 0 && ext_fmt == Some(b'c')),
    };
    // out_mode[1]: 'b' from -b, else the extension's letter, else 'b' with -1/-u
    let mode_b = if out_format == b'b' {
        true
    } else if compress_level >= 0 {
        ext_fmt.is_none() || ext_fmt == Some(b'b')
    } else {
        ext_fmt == Some(b'b')
    };
    // the format written: -O's (hts_open_format's fmt), else the mode's
    let (bam_out, sam_gz) = match oo.fmt.as_deref() {
        Some(b"bam") => (true, false),
        Some(_) => (false, oo.sam_bgzf),
        None => (mode_b, !mode_b && ext_fmt == Some(b'z')),
    };
    // sam_hdr_write unless SAM without -h: -b (or a BAM mode), or a -O format other than SAM
    let hdr_always = mode_b || oo.fmt.as_deref() == Some(b"bam") || cram_out;
    let cram_opts = if cram_out && !s.is_count {
        match crate::cram::writer::CramOpts::from_options(&oo.list, if compress_level >= 0 { Some(compress_level) } else { None }) {
            Ok(x) => Some(x),
            Err(m) => {
                if m.starts_with("[E::") {
                    eprintln!("{m}");
                    eprintln!("[E::hts_open_format] Failed to open file \"{}\" : Invalid argument", file_out.as_deref().unwrap_or("-"));
                    eprintln!(
                        "samtools view: failed to open \"{}\" for writing: Invalid argument",
                        fn_out.as_deref().unwrap_or("standard output")
                    );
                } else {
                    eprintln!("samtools view: {m}");
                }
                return 1;
            }
        }
    } else {
        None
    };

    let operands = parsed.operands;
    let fn_in = operands.first().map(|v| String::from_utf8_lossy(v).into_owned()).unwrap_or_else(|| "-".to_string());
    if crate::alnout::output_is_input("view", fn_out.as_deref().unwrap_or("-"), [fn_in.as_str()]) {
        return 1;
    }
    // hts_set_fai_filename on the input: a CRAM's reference is the .fai's FASTA (cram_load_reference drops ".fai").
    let fai_ref = fn_fai.as_deref().map(|f| f.strip_suffix(".fai").unwrap_or(f).to_string());
    let in_ref = fai_ref.clone().or_else(|| reference.clone());
    let (mut rd, mut h) = match open_bam_or_cram_fai(&fn_in, nthreads, in_ref.as_deref(), fn_fai.as_deref()) {
        Ok(x) => x,
        Err((0, e)) => {
            eprintln!("samtools view: failed to open \"{fn_in}\" for reading: {e}");
            return 1;
        }
        Err((2, _)) if fai_ref.is_none() => {
            eprintln!("samtools view: failed to open \"{fn_in}\" for reading: {}", crate::hts::strerror_text(crate::hts::bad_reference(&fn_in)));
            return 1;
        }
        Err((2, _)) => {
            eprintln!("[main_samview] failed to use reference \"{}\".", fn_fai.clone().unwrap_or_else(|| format!("{}.fai", reference.as_deref().unwrap_or(""))));
            return 1;
        }
        Err(_) => {
            eprintln!("[main_samview] fail to read the header from \"{fn_in}\".");
            return 1;
        }
    };
    rd.set_filter(in_filter.as_deref());
    // hts_opt_apply as the file opens; -c sets its own fields later (count_rf)
    if let (Some(rf), Rd::Cram(c)) = (required_fields, &mut rd) {
        c.set_required_fields(rf);
    }
    if nthreads > 0 {
        rd.set_cram_threads(nthreads, crate::cram::qsize_pool(nthreads));
    }

    let mut out = if s.is_count {
        Out::None
    } else {
        let w = match open_out(file_out.as_deref()) {
            Ok(w) => w,
            Err(e) => {
                eprintln!("samtools view: failed to open \"{}\" for writing: {e}", fn_out.as_deref().unwrap_or("standard output"));
                return 1;
            }
        };
        let lvl = oo.level(if compress_level >= 0 { Some(compress_level as u8) } else { None });
        if let Some((co, opt_ref)) = &cram_opts {
            // hts_open_format: the reference option (-O reference=, else --reference) is loaded as the file opens
            if let Some(r) = opt_ref.as_ref().or(ga_reference.as_ref())
                && crate::cram::writer::CramWriter::check_reference(r).is_err()
            {
                eprintln!("[E::hts_open_format] Failed to open file \"{}\" : Invalid argument", file_out.as_deref().unwrap_or("-"));
                eprintln!("samtools view: failed to open \"{}\" for writing: Invalid argument", fn_out.as_deref().unwrap_or("standard output"));
                return 1;
            }
            let name = file_out.as_deref().unwrap_or("-");
            // hts_set_fai_filename on the output; on failure the output is closed (cram_close's EOF container)
            let loaded = opt_ref.as_ref().or(ga_reference.as_ref()).map(|r| r.strip_suffix(".fai").filter(|_| r.len() > 4).unwrap_or(r));
            if let Some(f) = &fn_fai
                && crate::cram::writer::CramWriter::check_fai(f, loaded).is_err()
            {
                eprintln!("[main_samview] failed to use reference \"{f}\".");
                let _ = crate::cram::writer::CramWriter::new(w, name, co.clone()).close();
                return 1;
            }
            let mut cw = crate::cram::writer::CramWriter::new(w, name, co.clone());
            cw.set_threads(nthreads);
            Out::Cram(Box::new(cw))
        } else if bam_out {
            Out::Bam(BgzfOut::new(w, lvl, nthreads), Vec::with_capacity(1 << 20 | 1 << 16))
        } else if sam_gz {
            Out::SamGz(BgzfOut::new(w, lvl, nthreads), Vec::new())
        } else {
            Out::Sam(TextOut::new(w))
        }
    };
    let mut ret = 0;
    if !s.is_count && !no_pg && h.add_pg_line(Some(&crate::arg_list())).is_err() {
        eprintln!("samtools view: failed to add PG line to the header");
        let _ = out.close();
        return 1;
    }
    if !s.is_count && (is_header || hdr_always || write_index) {
        let ok = match &mut out {
            Out::Sam(t) => {
                h.write_sam(&mut t.buf);
                t.flush().is_ok()
            }
            Out::Bam(w, _) => {
                let mut b = Vec::new();
                h.write_bam(&mut b).is_ok() && w.write_all(&b).is_ok() && w.flush_block().is_ok()
            }
            Out::SamGz(w, _) => {
                let mut b = Vec::new();
                h.write_sam(&mut b);
                w.write_all(&b).is_ok() && w.flush_block().is_ok()
            }
            Out::Cram(w) => {
                // hts_set_fai_filename on the output overrides the -O option's reference
                let out_ref = fai_ref.clone().or_else(|| cram_opts.as_ref().and_then(|x| x.1.clone())).or_else(|| reference.clone());
                w.write_header(&h, out_ref.as_deref()).is_ok()
            }
            Out::SamPar(_) => true,
            Out::None => true,
        };
        if !ok {
            eprintln!("[main_samview] failed to write the SAM header");
            ret = 1;
        }
    }

    // auto_index after the header; standard output has none, and view fails without a message of its own.
    let mut out_idx = None;
    let mut cram_idx: Option<String> = None;
    if write_index && !s.is_count && ret == 0 && let Out::Cram(w) = &mut out {
        // auto_index for CRAM: NAME.crai (or the ##idx## name), opened now, written by cram_close
        let fo = fn_out.as_deref().unwrap_or("-");
        if fo != "-" {
            let name = match crate::alnout::split_idx(fo) {
                (_, Some(i)) => i.to_string(),
                (f, None) => format!("{f}.crai"),
            };
            match std::fs::File::create(&name) {
                Ok(_) if w.enable_index().is_ok() => cram_idx = Some(name),
                Ok(_) => ret = 1,
                Err(e) => {
                    eprintln!("samtools auto_index: failed to open index \"{name}\" for writing: {}", crate::cram::writer::strerror(&e));
                    ret = 1;
                }
            }
        } else {
            ret = 1;
        }
    } else if write_index && !s.is_count && ret == 0 {
        out_idx = crate::alnout::auto_index(fn_out.as_deref().unwrap_or("-"), !matches!(out, Out::Sam(_)), cfg!(target_os = "macos"));
        match &out_idx {
            Some((_, ms)) => {
                let mut c = crate::alnout::IdxCheck::new(&h, *ms, matches!(out, Out::Bam(..)));
                c.mt = nthreads > 0;
                s.idx_check = Some(c);
            }
            None => ret = 1,
        }
    }
    if nthreads > 0 && ret == 0 && !is_header_only && matches!(out, Out::Sam(_)) {
        // Formatting on nthreads workers, as htslib's threaded SAM writer.
        if let Out::Sam(t) = std::mem::replace(&mut out, Out::None) {
            out = Out::SamPar(ParSam::new(&h, t.into_inner(), nthreads));
        }
    }
    if ret == 0 && !is_header_only {
        let regs = &operands[operands.len().min(1)..];
        let mut b = Record::default();
        if s.multi_region {
            if let Rd::Cram(c) = &mut rd {
                if fn_in == "-" || !c.load_index(&fn_in, None) {
                    eprintln!("samtools view: Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.");
                    ret = 1;
                } else {
                    if s.is_count {
                        let rf = if regs.is_empty() { s.count_rf } else { s.count_rf | crate::cram::SAM_POS | crate::cram::SAM_RNAME | crate::cram::SAM_CIGAR };
                        c.set_required_fields(rf);
                    }
                    ret = match multi_region_init(&mut s, &mut h, regs) {
                        Err(r) => r,
                        Ok(rl) => multi_region_cram(&mut s, &mut h, c, &rl, &mut b, &mut out),
                    };
                }
            } else {
                match Index::load_for_logged(&fn_in) {
                    None => {
                        eprintln!("samtools view: Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.");
                        ret = 1;
                    }
                    Some(idx) => {
                        ret = match multi_region_init(&mut s, &mut h, regs) {
                            Err(r) => r,
                            Ok(rl) => multi_region_view(&mut s, &mut h, &mut rd, &idx, &rl, &mut b, &mut out),
                        }
                    }
                }
            }
        } else if regs.is_empty() {
            if s.is_count
                && let Rd::Cram(c) = &mut rd
            {
                c.set_required_fields(s.count_rf);
            }
            // stream_view
            loop {
                match rd.read(&h, &mut b) {
                    Ok(true) => {
                        if process_one(&mut s, &mut h, &mut b, &mut out).is_err() {
                            eprintln!("samtools view: error reading file \"{fn_in}\"");
                            ret = 1;
                            break;
                        }
                    }
                    Ok(false) => break,
                    Err(e) => {
                        // print_error_errno: sam_read1_bam's ERANGE for a tid/mtid past the targets, in the platform's
                        // words ("Result too large" on macOS, "Numerical result out of range" with glibc), or what the
                        // input filter's tag lookups left.
                        let errno = if matches!(e, ReadErr::Range) { 34 } else { rd.filter_errno() };
                        let why = if errno != 0 { format!(": {}", crate::hts::strerror_text(errno)) } else { String::new() };
                        eprintln!("samtools view: error reading file \"{fn_in}\"{why}");
                        ret = 1;
                        break;
                    }
                }
            }
        } else if let Rd::Cram(c) = &mut rd {
            if fn_in == "-" || !c.load_index(&fn_in, None) {
                eprintln!("samtools view: Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.");
                ret = 1;
            } else {
                if s.is_count {
                    // main_samview: with regions the count needs positions and CIGARs too (the overlap test).
                    c.set_required_fields(s.count_rf | crate::cram::SAM_POS | crate::cram::SAM_RNAME | crate::cram::SAM_CIGAR);
                }
                for reg in regs {
                    let Some(go) = cram_query(c, &mut h, reg) else {
                        eprintln!(
                            "[main_samview] region \"{}\" specifies an invalid region or unknown reference. Continue anyway.",
                            String::from_utf8_lossy(reg)
                        );
                        continue;
                    };
                    if go && cram_region_view(&mut s, &mut h, c, &mut b, &mut out).is_err() {
                        ret = 1;
                        break;
                    }
                }
            }
        } else {
            let idx = Index::load_for_logged(&fn_in);
            match idx {
                None => {
                    eprintln!("samtools view: Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.");
                    ret = 1;
                }
                Some(idx) => {
                    for reg in regs {
                        let it = query_region(&idx, &mut h, reg);
                        let Some(it) = it else {
                            eprintln!(
                                "[main_samview] region \"{}\" specifies an invalid region or unknown reference. Continue anyway.",
                                String::from_utf8_lossy(reg)
                            );
                            continue;
                        };
                        if region_view(&mut s, &mut h, &mut rd, it, &mut b, &mut out).is_err() {
                            ret = 1;
                            break;
                        }
                    }
                }
            }
        }
    }
    if let Out::Cram(w) = out {
        let mut w = *w;
        let r = w.close();
        if let (Some(name), Some(bytes)) = (&cram_idx, w.take_index())
            && std::fs::write(name, bytes).is_err()
        {
            ret = 1;
        }
        if r.is_err() {
            eprintln!("samtools view: error closing \"{}\": -1", fn_out.as_deref().unwrap_or("-"));
            ret = 1;
        }
    } else if !out.close() && ret == 0 {
        eprintln!("samtools view: error closing output");
        ret = 1;
    }
    if s.idx_check.as_ref().is_some_and(|c| c.deferred_failed) {
        // check_sam_close: the threaded writer's index error comes back from sam_close too.
        eprintln!("samtools view: error closing \"{}\": -1", fn_out.as_deref().unwrap_or("-"));
        ret = 1;
    }
    if let Some(oi) = &out_idx
        && ret == 0
        && crate::alnout::save_index("view: writing index failed", fn_out.as_deref().unwrap_or("-"), oi, nthreads).is_err()
    {
        ret = 1;
    }
    if s.is_count && ret == 0 {
        let line = format!("{}\n", s.count);
        let mut w = match open_out(fn_out.as_deref()) {
            Ok(w) => w,
            Err(_) => return 1,
        };
        if w.write_all(line.as_bytes()).is_err() {
            ret = 1;
        }
    }
    // check_sam_close on the input.
    let closed = match &rd {
        Rd::Sam(si) => si.close_status(),
        Rd::Bam(b) if b.failed() => Err(-1),
        _ => Ok(()),
    };
    if let Err(r) = closed {
        eprintln!("samtools view: error closing \"{fn_in}\": {r}");
        ret = 1;
    }
    ret
}

pub enum Iter {
    /// read_rest from a virtual offset (0: from where the reader is).
    Rest(u64),
    Chunks { tid: i32, beg: i64, end: i64, off: Vec<(u64, u64)> },
    Finished,
}

/// sam_itr_querys
pub fn query_region(idx: &Index, h: &mut Header, reg: &[u8]) -> Option<Iter> {
    if reg == b"." {
        let off = idx.start_off();
        return if off == u64::MAX { None } else { Some(Iter::Rest(off)) };
    }
    if reg == b"*" {
        let off = idx.nocoor_off();
        return if off == u64::MAX { None } else { Some(Iter::Rest(off)) };
    }
    let (tid, beg, end) = parse_region(reg, h)?;
    if tid < 0 || tid as usize >= idx.refs.len() {
        return Some(Iter::Finished);
    }
    match idx.query(tid, beg, end) {
        Some(off) => Some(Iter::Chunks { tid, beg: beg.max(0), end, off }),
        None => Some(Iter::Finished),
    }
}

/// sam_itr_querys on a CRAM with its .crai (cram_itr_query): None for an invalid region, else whether there is
/// anything to read (the range is set and the file positioned).
pub fn cram_query(c: &mut crate::cram::CramReader, h: &mut Header, reg: &[u8]) -> Option<bool> {
    let (tid, beg, end) = if reg == b"." {
        (-3, 0, 0)
    } else if reg == b"*" {
        (-2, 0, 0)
    } else {
        parse_region(reg, h)?
    };
    if tid < 0 && tid != -2 && tid != -3 {
        return None;
    }
    c.set_range(tid, beg, end).ok()
}

/// multi_region_view over a CRAM iterator: records until the range ends (hts_itr_next with read_rest).
fn cram_region_view(s: &mut Settings, h: &mut Header, c: &mut crate::cram::CramReader, b: &mut Record, out: &mut Out) -> Result<(), ()> {
    loop {
        match c.read(b) {
            Ok(true) => match process_one(s, h, b, out) {
                Ok(()) => {}
                Err(Stop::Write) => return Err(()),
                Err(Stop::Other) => return Ok(()),
            },
            Ok(false) => return Ok(()),
            Err(_) => {
                eprintln!("samtools view: retrieval of region #{} failed", b.tid);
                return Err(());
            }
        }
    }
}

/// multi_region_init and multi_region_view with the multi-region iterator (sam_itr_regions: hts_itr_regions,
/// hts_itr_multi_bam, hts_itr_multi_next): the region lists of -L cut to the command line's regions (or the
/// regions alone, or the BED alone), and each read that overlaps one of them written once, in the file's order. The
/// iterator reads the index chunks of every interval in the order of their offsets, only ever forwards, and keeps a
/// read when it overlaps an interval of its reference; a read in a chunk overlaps the interval the chunk is for or
/// one of the same reference that a chunk further on is for, so reading the chunks forwards and testing every read
/// against its reference's (sorted, unified) intervals keeps the same reads.
/// The region lists by reference: (tid, sorted and unified intervals), in compare_regions' order.
type RegionLists = Vec<(i32, Vec<(i64, i64)>)>;

/// multi_region_init up to the iterator's region list (hts_itr_regions): Err(exit status) after its message.
fn multi_region_init(s: &mut Settings, h: &mut Header, regs: &[Vec<u8>]) -> Result<RegionLists, i32> {
    use crate::bedidx::{ALL, FILTERED};
    let (hash, state) = if !regs.is_empty() {
        let filtering = s.bed.is_some();
        match crate::bedidx::hash_regions(s.bed.take(), regs) {
            Ok((hs, filtered)) => (hs, if filtered { FILTERED } else { ALL }),
            Err(()) => {
                eprintln!("samtools view: Couldn't {} region list: {}", if filtering { "filter" } else { "build" }, crate::hts::strerror_text(12));
                return Err(1);
            }
        }
    } else {
        match s.bed.take() {
            Some(mut hs) => {
                crate::bedidx::unify(&mut hs);
                (hs, ALL)
            }
            None => {
                eprintln!("samtools view: No regions or BED file have been provided. Aborting.");
                return Err(1);
            }
        }
    };
    let Some(list) = crate::bedidx::reglist(&hash, state) else {
        eprintln!("samtools view: Region list is empty or could not be created. Aborting.");
        return Err(1);
    };
    // hts_itr_regions: the names as ids, warning in the list's order, then sorted by compare_regions (references in
    // order, then HTS_IDX_START, HTS_IDX_NOCOOR and the unknown ones)
    let mut rl: Vec<(i32, Vec<(i64, i64)>)> = Vec::with_capacity(list.len());
    for (name, iv) in list {
        let tid = if name == b"." {
            -3
        } else if name == b"*" {
            -2
        } else {
            let t = h.name2tid(&name);
            if t < -1 {
                hts_err!("[E::hts_itr_regions] Failed to parse header");
                eprintln!("samtools view: Iterator could not be created. Aborting.");
                return Err(1);
            }
            if t == -1 {
                hts_warn!("[W::hts_itr_regions] Region '{}' specifies an unknown reference name. Continue anyway", String::from_utf8_lossy(&name));
            }
            t
        };
        rl.push((tid, iv));
    }
    rl.sort_by_key(|r| (r.0 < 0, r.0));
    Ok(rl)
}

/// Whether the record overlaps one of the intervals (sorted and apart: the first one ending after its start is the
/// only candidate), as hts_itr_multi_next tests it.
fn overlaps(iv: &[(i64, i64)], b: &Record) -> bool {
    let (beg, end) = (b.pos, b.endpos());
    let k = iv.partition_point(|&(_, e)| e <= beg);
    k < iv.len() && iv[k].0 < end
}

/// multi_region_view over a BAM's multi-region iterator (hts_itr_multi_bam, hts_itr_multi_next).
fn multi_region_view(s: &mut Settings, h: &mut Header, rd: &mut Rd, idx: &Index, rl: &RegionLists, b: &mut Record, out: &mut Out) -> i32 {
    // hts_itr_multi_bam
    let mut chunks: Vec<(u64, u64)> = Vec::new();
    let (mut rest, mut nocoor): (Option<u64>, Option<u64>) = (None, None);
    for (tid, iv) in rl {
        if *tid < 0 {
            match *tid {
                -3 => {
                    // HTS_IDX_START: everything from the first read
                    if let Some(Iter::Rest(off)) = query_region(idx, h, b".") {
                        rest = Some(off);
                        break;
                    }
                }
                -2 => {
                    let off = idx.nocoor_off();
                    if off != u64::MAX {
                        nocoor = Some(off);
                    }
                }
                _ => {}
            }
            continue;
        }
        for &(beg, end) in iv {
            if end < beg {
                continue;
            }
            if let Some(c) = idx.query(*tid, beg, end) {
                chunks.extend(c);
            }
        }
    }
    let fail = |tid: i32| eprintln!("samtools view: retrieval of region #{tid} failed");
    let mut emit = |s: &mut Settings, h: &mut Header, b: &mut Record| -> Result<(), i32> {
        match process_one(s, h, b, out) {
            Ok(()) => Ok(()),
            Err(Stop::Write) => Err(1),
            Err(Stop::Other) => Err(0),
        }
    };
    // HTS_IDX_START, or the unmapped reads after the chunks: read to the end
    let read_rest = |s: &mut Settings, h: &mut Header, rd: &mut Rd, b: &mut Record, emit: &mut dyn FnMut(&mut Settings, &mut Header, &mut Record) -> Result<(), i32>, skip_mapped: bool| -> i32 {
        let mut skipping = skip_mapped;
        loop {
            match rd.read(h, b) {
                Ok(true) => {
                    if skipping && b.tid >= 0 {
                        continue;
                    }
                    skipping = false;
                    if let Err(r) = emit(s, h, b) {
                        return r;
                    }
                }
                Ok(false) => return 0,
                Err(_) => {
                    fail(b.tid);
                    return 1;
                }
            }
        }
    };
    if let Some(off) = rest {
        if off != 0 && rd.seek(off).is_err() {
            fail(0);
            return 1;
        }
        return read_rest(s, h, rd, b, &mut emit, false);
    }
    chunks.sort_by_key(|c| c.0);
    let find = |tid: i32| rl.iter().find(|r| r.0 == tid).map(|r| &r.1[..]);
    let mut cur: Option<u64> = None;
    // iter->curr_tid: 0, then the last reference of the list a record was read from
    let mut curr_tid = 0;
    let mut eof = false;
    'chunks: for &(u, v) in &chunks {
        if cur.is_some_and(|c| c >= v) {
            continue;
        }
        if cur.is_none_or(|c| c < u) {
            if rd.seek(u).is_err() {
                fail(curr_tid);
                return 1;
            }
            cur = Some(u);
        }
        while cur.is_some_and(|c| c < v) {
            match rd.read(h, b) {
                Ok(true) => {
                    cur = Some(rd.tell());
                    let Some(iv) = find(b.tid) else { continue };
                    curr_tid = b.tid;
                    if overlaps(iv, b) && let Err(r) = emit(s, h, b) {
                        return r;
                    }
                }
                Ok(false) => {
                    eof = true;
                    break 'chunks;
                }
                Err(_) => {
                    fail(curr_tid);
                    return 1;
                }
            }
        }
    }
    if let (Some(off), false) = (nocoor, eof) {
        if rd.seek(off).is_err() {
            fail(curr_tid);
            return 1;
        }
        return read_rest(s, h, rd, b, &mut emit, true);
    }
    0
}

/// multi_region_view over a CRAM (hts_itr_multi_cram): each reference's intervals read as one range, from the first
/// interval's start to the last one's end, keeping the reads that overlap an interval; then the unplaced reads for
/// "*". In a sorted file that is the reads of the BAM iterator, in the file's order. "." reads the whole file.
fn multi_region_cram(s: &mut Settings, h: &mut Header, c: &mut crate::cram::CramReader, rl: &RegionLists, b: &mut Record, out: &mut Out) -> i32 {
    let mut emit = |s: &mut Settings, h: &mut Header, b: &mut Record| -> Result<(), i32> {
        match process_one(s, h, b, out) {
            Ok(()) => Ok(()),
            Err(Stop::Write) => Err(1),
            Err(Stop::Other) => Err(0),
        }
    };
    let mut read_range = |s: &mut Settings, h: &mut Header, c: &mut crate::cram::CramReader, b: &mut Record, iv: Option<&[(i64, i64)]>, mut curr_tid: Option<i32>| -> Result<(), i32> {
        loop {
            match c.read(b) {
                Ok(true) => {
                    curr_tid = None;
                    if iv.is_none_or(|iv| overlaps(iv, b)) {
                        emit(s, h, b)?;
                    }
                }
                Ok(false) => return Ok(()),
                Err(_) => {
                    eprintln!("samtools view: retrieval of region #{} failed", curr_tid.unwrap_or(b.tid));
                    return Err(1);
                }
            }
        }
    };
    // hts_itr_multi_cram: an unknown reference is an error it reports and passes over
    for _ in rl.iter().filter(|r| r.0 == -1) {
        hts_err!("[E::hts_itr_multi_cram] Query with tid=-1 not implemented for CRAM files");
    }
    let ranges: Vec<(i32, Option<&[(i64, i64)]>)> = if rl.iter().any(|r| r.0 == -3) {
        vec![(-3, None)]
    } else {
        let mut v: Vec<(i32, Option<&[(i64, i64)]>)> = rl.iter().filter(|r| r.0 >= 0 && !r.1.is_empty()).map(|r| (r.0, Some(&r.1[..]))).collect();
        if rl.iter().any(|r| r.0 == -2) {
            v.push((-2, None));
        }
        v
    };
    for (tid, iv) in ranges {
        let (beg, end) = iv.map_or((0, 0), |iv| (iv[0].0, iv[iv.len() - 1].1));
        match c.set_range(tid, beg, end) {
            Ok(true) => {}
            Ok(false) | Err(()) => continue,
        }
        // iter->curr_tid is 0 in the list's first region until a record has been read from it
        let curr_tid = (iv.is_some() && rl.first().is_some_and(|r| r.0 == tid)).then_some(0);
        if let Err(r) = read_range(s, h, c, b, iv, curr_tid) {
            return r;
        }
    }
    0
}

/// multi_region_view over one hts_itr_t (hts_itr_next).
fn region_view(s: &mut Settings, h: &mut Header, rd: &mut Rd, it: Iter, b: &mut Record, out: &mut Out) -> Result<(), ()> {
    let fail = |tid: i32| {
        eprintln!("samtools view: retrieval of region #{tid} failed");
    };
    match it {
        Iter::Finished => Ok(()),
        Iter::Rest(off) => {
            if off != 0 && rd.seek(off).is_err() {
                fail(0);
                return Err(());
            }
            loop {
                match rd.read(h, b) {
                    Ok(true) => match process_one(s, h, b, out) {
                        Ok(()) => {}
                        Err(Stop::Write) => return Err(()),
                        Err(Stop::Other) => return Ok(()),
                    },
                    Ok(false) => return Ok(()),
                    Err(_) => {
                        fail(b.tid);
                        return Err(());
                    }
                }
            }
        }
        Iter::Chunks { tid, beg, end, off } => {
            let mut i: isize = -1;
            let mut curr_off: u64 = 0;
            // iter->curr_tid: 0 until a record of the region has been returned
            let mut curr_tid = 0;
            loop {
                if curr_off == 0 || curr_off >= off[i as usize].1 {
                    if i == off.len() as isize - 1 {
                        return Ok(());
                    }
                    if i < 0 || off[i as usize].1 != off[(i + 1) as usize].0 {
                        if rd.seek(off[(i + 1) as usize].0).is_err() {
                            fail(curr_tid);
                            return Err(());
                        }
                    }
                    i += 1;
                }
                match rd.read(h, b) {
                    Ok(true) => {
                        curr_off = rd.tell();
                        let (rtid, rbeg) = (b.tid, b.pos);
                        if rtid != tid || rbeg >= end {
                            return Ok(());
                        }
                        let rend = b.endpos();
                        if rend > beg && end > rbeg {
                            curr_tid = tid;
                            match process_one(s, h, b, out) {
                                Ok(()) => {}
                                Err(Stop::Write) => return Err(()),
                                Err(Stop::Other) => return Ok(()),
                            }
                        }
                    }
                    Ok(false) => return Ok(()),
                    Err(_) => {
                        fail(curr_tid);
                        return Err(());
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    /// An input's filter: the reads it is true for come back from every kind of input, and one it cannot be evaluated
    /// for is an error after the reads before it, not the end of the data.
    #[test]
    fn input_filter_passes_over_reads() {
        use crate::bam::{ReadErr, Record};
        let d = std::env::temp_dir().join(format!("samtools-rs-rdfilter-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        let mut t = String::from("@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\n@RG\tID:g\tLB:lib\n@RG\tID:h\tLB:x\n");
        for (i, mq, rg) in [(1, 60, "g"), (2, 5, "h"), (3, 30, "h"), (4, 0, "g"), (5, 9, "g")] {
            let xx = if i == 3 { "i:7" } else { "Z:ab" };
            t += &format!("r{i}\t0\tc\t{i}\t{mq}\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:{rg}\tXX:{xx}\n");
        }
        std::fs::write(p("i.sam"), t).unwrap();
        for (o, f) in [("i.bam", "-b"), ("i.cram", "-C")] {
            let a = ["view", "--no-PG", f, "--output-fmt-option", if f == "-C" { "no_ref=1" } else { "level=1" }, "-o", &p(o), &p("i.sam")];
            assert_eq!(super::main(&a.iter().map(|s| s.as_bytes().to_vec()).collect::<Vec<_>>()), 0);
        }
        for f in ["i.sam", "i.bam", "i.cram"] {
            for (expr, want, end) in [
                (None, "r1 r2 r3 r4 r5", Ok(false)),
                (Some("mapq>8"), "r1 r3 r5", Ok(false)),
                (Some("library==\"x\""), "r2 r3", Ok(false)),
                (Some("0"), "", Ok(false)),
                (Some("1"), "r1 r2 r3 r4 r5", Ok(false)),
                // length() of a number, in r3
                (Some("length([XX])==2"), "r1 r2", Err(ReadErr::Filter)),
                (Some("([YY]||1)&&length([XX])==2"), "r1 r2", Err(ReadErr::Filter)),
                (Some(""), "", Err(ReadErr::Filter)),
            ] {
                let (mut rd, h) = super::open_bam_or_cram(&p(f), 0, None).unwrap();
                rd.set_filter(expr.map(str::as_bytes));
                let (mut b, mut got) = (Record::default(), Vec::new());
                let r = loop {
                    match rd.read(&h, &mut b) {
                        Ok(true) => got.push(String::from_utf8(b.qname().to_vec()).unwrap()),
                        r => break r,
                    }
                };
                assert_eq!((got.join(" ").as_str(), r), (want, end), "{f} {expr:?}");
                // view's "error reading file" ends in the ENOENT of a tag that was not there, and in nothing without one
                let missed = expr.is_some_and(|e| e.contains("YY"));
                assert_eq!(rd.filter_errno(), if missed { 2 } else { 0 }, "{f} {expr:?}");
            }
        }
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// htslib's iterator over a region with a filter on the input, when the region's reads lie in two chunks of the
    /// file and the filter passes over all from the end of the first into the second: the first read found is
    /// returned, then the iterator goes to the second chunk's start and returns it again. samtools 1.25 writes it
    /// twice (2996 reads here, 2995 with `-q 30` or with -M), and so does the port.
    #[test]
    fn region_with_a_filter_as_htslib() {
        let d = std::env::temp_dir().join(format!("samtools-rs-itfilter-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        let mut x = 88172645463325252u64;
        let mut rec = |n: String, pos: u32, cig: &str, mq: u32| {
            let (mut s, mut q) = (String::new(), String::new());
            for _ in 0..100 {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                s.push(b"ACGT"[(x % 4) as usize] as char);
                q.push((35 + (x >> 20) % 36) as u8 as char);
            }
            format!("{n}\t0\tc\t{pos}\t{mq}\t{cig}\t*\t0\t0\t{s}\t{q}\n")
        };
        let mut t = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000000\n");
        t += &rec("long".into(), 10000, "50M15000N50M", 5);
        t.extend((0..3000).map(|i| rec(format!("gap{i}"), 12000 + i, "100M", 5)));
        t.extend((0..3000).map(|i| rec(format!("in{i}"), 20000 + i, "100M", if i < 5 { 5 } else { 60 })));
        std::fs::write(p("i.sam"), t).unwrap();
        let run = |a: &[&str]| {
            let a: Vec<Vec<u8>> = [&["view", "--no-PG", "-o", &p("o.sam")], a].concat().iter().map(|s| s.as_bytes().to_vec()).collect();
            assert_eq!(super::main(&a), 0);
            std::fs::read_to_string(p("o.sam")).unwrap().lines().map(|l| l.split('\t').next().unwrap().to_string()).collect::<Vec<_>>()
        };
        let bam = p("i.bam");
        assert_eq!(super::main(&["view", "--no-PG", "-b", "-o", &bam, &p("i.sam")].map(|s| s.as_bytes().to_vec())), 0);
        assert_eq!(crate::cmds::index(&["index", &bam].map(|s| s.as_bytes().to_vec())), 0);
        let (flt, reg) = (["--input-fmt-option", "filter=mapq>30"], "c:20000-30000");
        let got = run(&[flt[0], flt[1], &bam, reg]);
        assert_eq!((got.len(), &got[..3]), (2996, &["in5", "in5", "in6"].map(String::from)[..]));
        assert_eq!(run(&["-q", "30", &bam, reg]).len(), 2995);
        assert_eq!(run(&["-M", flt[0], flt[1], &bam, reg]).len(), 2995);
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// A -q or -m that is no number: exit status 0 as in samtools, but 1 where samtools would write the count to an
    /// output it has not opened (-c and -o before it), and that output is not made.
    #[test]
    fn bad_number_exit_status() {
        let out = std::env::temp_dir().join(format!("samtools-rs-badnum-{}.txt", std::process::id()));
        let o = out.to_str().unwrap();
        let run = |a: &[&str]| super::main(&a.iter().map(|s| s.as_bytes().to_vec()).collect::<Vec<_>>());
        for opt in ["-q", "-m"] {
            assert_eq!(run(&["view", opt, "X", "none.bam"]), 0);
            assert_eq!(run(&["view", "-c", opt, "X", "none.bam"]), 0);
            assert_eq!(run(&["view", "-c", "-o", o, opt, "X", "none.bam"]), 1);
        }
        assert!(!out.exists());
    }
}
