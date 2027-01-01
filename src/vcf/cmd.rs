//! bcftools 1.25 commands (view, query, index, sort, concat, filter): the Rust side of the Go port's
//! cmd/bcftools. This file: dispatch, option parsing, shared pieces, the input source and view.

use super::csi::{find_index, Chunks, Loaded};
use super::filter::*;
use super::hdr::*;
use super::io::*;
use super::rec::*;
use super::regions::*;
use std::collections::{HashMap, HashSet};


pub fn main(args: Vec<String>) -> i32 {
    if args.is_empty() {
        return super::usage::fail("", super::usage::MAIN, 1);
    }
    // main.c: "bcftools help" prints the usage on stdout; "bcftools help CMD [...]" runs "bcftools CMD" alone
    let mut args = args;
    if matches!(args[0].as_str(), "help" | "--help" | "-h") {
        if args.len() == 1 {
            print!("{}", super::usage::MAIN);
            return 0;
        }
        args = vec![args[1].clone()];
    }
    CMD.with(|c| *c.borrow_mut() = args[0].clone());
    match args[0].as_str() {
        "view" => main_view(&args),
        "query" => super::query::main_query(&args),
        "index" => super::cmd2::main_index(&args),
        "sort" => super::sort::main_sort(&args),
        "concat" => super::cmd2::main_concat(&args),
        "filter" => super::cmd2::main_filter(&args),
        "convert" => super::convert::main_convert(&args),
        "call" => super::call::main_call(&args),
        "mpileup" => super::mpileup::main_mpileup(&args),
        "mpileup-call" => super::fuse::main_mpileup_call(&args),
        "consensus" => super::consensus::main_consensus(&args),
        "--version" => {
            println!(
                "bcftools 1.25 (samtools-rs {})\nA Rust port of bcftools 1.25's command-line interface (view, query, index, \
                 sort, concat, filter, convert --gvcf2vcf, mpileup, call, consensus; mpileup-call is the port's own), its output checked against bcftools 1.25 \
                 (https://github.com/gecube/hts-conformance).\nNo htslib inside.\nLicense: MIT \
                 (https://github.com/gecube/samtools-rs).",
                env!("CARGO_PKG_VERSION")
            );
            0
        }
        "--version-only" => {
            println!("1.25+htslib-1.25");
            0
        }
        c => {
            eprintln!("[E::main] unrecognized command '{}'", c);
            1
        }
    }
}

/// bcftools' error(): message and exit status 255.
pub fn fail(msg: &str) -> i32 {
    eprint!("{}", msg);
    255
}

/// apply_verbosity (version.c): strtol of the whole argument (an empty one is 0), negative refused; only a level
/// above 3 is applied, so bcftools' --verbosity cannot quieten htslib. Err is error()'s message.
pub fn apply_verbosity(a: &str) -> Result<(), String> {
    let (v, n) = crate::getopt::strtol(a.as_bytes(), 10);
    if (n == 0 && !a.is_empty()) || (n != 0 && n != a.len()) || v < 0 {
        return Err(format!("Could not parse argument: --verbosity {}\n", a));
    }
    if v > 3 {
        crate::hts::set_log_level(v as i32);
    }
    Ok(())
}

/// A message and status 1 (usage errors).
pub fn fail1(msg: &str) -> i32 {
    eprint!("{}", msg);
    1
}

pub struct Opt {
    pub short: u8,
    pub long: &'static str,
    pub has_arg: bool,
}

pub const fn o(short: u8, long: &'static str, has_arg: bool) -> Opt {
    Opt { short, long, has_arg }
}

/// A getopt_long subset: (name, arg) pairs and the remaining arguments. Long options match exactly or by an unambiguous
/// prefix; an error is getopt's message as macOS libc prints it ("bcftools: unrecognized option `--bogus'"), with its
/// newline, for the caller to print before the command's usage.
/// macOS: BSD libc's getopt_long messages; elsewhere glibc's.
const BSD: bool = cfg!(target_os = "macos");

std::thread_local! {
    /// argv[0] as bcftools' main passes it to a command (argv+1: the command's name), for glibc's messages.
    static CMD: std::cell::RefCell<String> = const { std::cell::RefCell::new(String::new()) };
}

/// A getopt_long message as the platform's C library words it: "bcftools: ..." (BSD), "view: ..." (glibc).
fn libc_msg(m: &str) -> String {
    if BSD { format!("bcftools: {m}\n") } else { CMD.with(|c| format!("{}: {m}\n", c.borrow())) }
}

/// An option in the platform's quotes: `--x' (BSD), '--x' (glibc).
fn q(t: &str) -> String {
    if BSD { format!("`{t}'") } else { format!("'{t}'") }
}

/// A short option in a message: Z (BSD), 'Z' (glibc).
fn qc(c: char) -> String {
    if BSD { c.to_string() } else { format!("'{c}'") }
}

pub fn getopt(args: &[String], opts: &[Opt]) -> Result<(Vec<(String, String)>, Vec<String>), String> {
    let mut out = Vec::new();
    let mut rest = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        if a == "--" {
            rest.extend_from_slice(&args[i + 1..]);
            break;
        }
        if a.starts_with("--") && a.len() > 2 {
            let (name, val, has) = match a[2..].split_once('=') {
                Some((n, v)) => (n.to_string(), v.to_string(), true),
                None => (a[2..].to_string(), String::new(), false),
            };
            let named = || opts.iter().rev().filter(|x| !x.long.is_empty());
            let found = match named().find(|x| x.long == name) {
                Some(x) => x,
                None => {
                    // several prefixes of one option (the same short option and argument) are not ambiguous
                    let cands: Vec<&Opt> = named().filter(|x| x.long.starts_with(name.as_str())).collect();
                    let Some(&first) = cands.last() else {
                        return Err(libc_msg(&format!("unrecognized option {}", q(a))));
                    };
                    let same = |x: &&Opt| x.has_arg == first.has_arg && x.short == first.short && (x.short != 0 || x.long == first.long);
                    if !cands.iter().all(same) {
                        if BSD {
                            return Err(libc_msg(&format!("option `--{}' is ambiguous", name)));
                        }
                        // glibc: the candidates in table order, the first and each later one that differs from it
                        let mut list = String::new();
                        let mut first: Option<&Opt> = None;
                        for x in opts.iter().filter(|x| !x.long.is_empty() && x.long.starts_with(name.as_str())) {
                            let differs = first.is_none_or(|f| x.has_arg != f.has_arg || x.short != f.short || (x.short == 0 && x.long != f.long));
                            if differs {
                                first.get_or_insert(x);
                                list.push_str(&format!(" '--{}'", x.long));
                            }
                        }
                        return Err(libc_msg(&format!("option '{}' is ambiguous; possibilities:{}", a, list)));
                    }
                    first
                }
            };
            // --write-index[=FMT] and --progress[=...] take an optional argument
            if has && !found.has_arg && found.long != "write-index" && found.long != "progress" {
                let n = if BSD { name.as_str() } else { found.long };
                return Err(libc_msg(&format!("option {} doesn't allow an argument", q(&format!("--{n}")))));
            }
            let key = if found.short != 0 { (found.short as char).to_string() } else { found.long.to_string() };
            let mut val = val;
            if found.has_arg && !has {
                if i + 1 >= args.len() {
                    let w = if BSD { a.clone() } else { format!("--{}", found.long) };
                    return Err(libc_msg(&format!("option {} requires an argument", q(&w))));
                }
                i += 1;
                val = args[i].clone();
            }
            out.push((key, val));
            i += 1;
            continue;
        }
        if a.starts_with('-') && a.len() > 1 {
            let b = a.as_bytes();
            let mut j = 1;
            while j < b.len() {
                let Some(found) = opts.iter().rev().find(|x| x.short == b[j] && x.short != 0) else {
                    return Err(libc_msg(&format!("invalid option -- {}", qc(b[j] as char))));
                };
                if found.has_arg {
                    let mut val = a[j + 1..].to_string();
                    if val.is_empty() {
                        if i + 1 >= args.len() {
                            return Err(libc_msg(&format!("option requires an argument -- {}", qc(b[j] as char))));
                        }
                        i += 1;
                        val = args[i].clone();
                    }
                    out.push(((found.short as char).to_string(), val));
                    break;
                }
                // -W[=FMT]: what follows in the same argument is its value
                let val = if found.long == "write-index" { &a[j + 1..] } else { "" };
                out.push(((found.short as char).to_string(), val.to_string()));
                if !val.is_empty() {
                    break;
                }
                j += 1;
            }
            i += 1;
            continue;
        }
        rest.push(a.clone());
        i += 1;
    }
    Ok((out, rest))
}

unsafe extern "C" {
    fn time(t: *mut i64) -> i64;
    fn ctime_r(t: *const i64, buf: *mut u8) -> *mut u8;
}

fn ctime_now() -> String {
    let mut b = [0u8; 64];
    // SAFETY: ctime_r writes at most 26 bytes into the 64-byte buffer.
    unsafe {
        let t = time(std::ptr::null_mut());
        ctime_r(&t, b.as_mut_ptr());
    }
    let n = b.iter().position(|&c| c == 0).unwrap_or(0);
    String::from_utf8_lossy(&b[..n]).trim_end_matches('\n').to_string()
}

/// bcf_hdr_append_version.
pub fn append_version(h: &mut Header, args: &[String], cmd: &str) {
    h.append(format!("##bcftools_{}Version=1.25+htslib-1.25", cmd).as_bytes());
    let line = format!("##bcftools_{}Command={}; Date={}", cmd, args.join(" "), ctime_now());
    h.append(line.as_bytes());
}

/// set_wmode: the -O type (and level) or the type the file name implies.
/// bcftools' -O argument: a type letter (b u z v) with an optional level digit, or a bare level.
/// Returns what it sets: the type, the level.
pub fn parse_otype(a: &str) -> Result<(Option<char>, Option<i32>), String> {
    parse_otype_named(a, "--compression-level")
}

/// parse_otype with the option name its "Could not parse argument" message gives (mpileup says --output-type).
pub fn parse_otype_named(a: &str, opt: &str) -> Result<(Option<char>, Option<i32>), String> {
    let level = |s: &str| s.parse::<i32>().ok().filter(|l| (0..=9).contains(l));
    match a.chars().next() {
        None => Ok((None, None)),
        Some(c @ ('b' | 'u' | 'z' | 'v')) => {
            let rest = &a[1..];
            if rest.is_empty() {
                return Ok((Some(c), None));
            }
            match level(rest) {
                Some(l) => Ok((Some(c), Some(l))),
                None => Err(format!("Could not parse argument: {} {}\n", opt, rest)),
            }
        }
        Some(_) => match level(a) {
            Some(l) => Ok((None, Some(l))),
            None => Err(format!("The output type \"{}\" not recognised\n", a)),
        },
    }
}

/// set_wmode (bcftools version.c): the output file's extension wins over -O: .bcf is BCF (uncompressed only with
/// -Ou), .vcf plain VCF, .vcf.gz and .vcf.bgz compressed VCF; other names keep -O's type. The name ends at "##idx##".
/// A level 0-9 is an error only for uncompressed BCF: set_wmode looks for 'v' or 'u' in hts_bcf_wmode's mode string,
/// which is "w" for plain VCF (no 'v'), so plain VCF with a level is written as plain VCF.
pub fn set_wmode(m: char, fname: &str, clevel: i32) -> Result<(char, i32), String> {
    let base = fname.split("##idx##").next().unwrap_or(fname);
    let l = base.to_ascii_lowercase();
    let m = if l.ends_with(".bcf") {
        if m == 'u' || m == 'b' { m } else { 'b' }
    } else if l.ends_with(".vcf") {
        'v'
    } else if l.ends_with(".vcf.gz") || l.ends_with(".vcf.bgz") {
        'z'
    } else {
        m
    };
    if (0..=9).contains(&clevel) && m == 'u' {
        return Err(format!("Error: compression level ({}) cannot be set on uncompressed streams ({})\n", clevel, fname));
    }
    Ok((m, clevel))
}

/// The output mode of a command whose only output options are -O and -o (default type v).
pub fn out_mode(otype: &str, fname: &str) -> Result<(char, i32), String> {
    let (m, l) = parse_otype(otype)?;
    set_wmode(m.unwrap_or('v'), fname, l.unwrap_or(-1))
}

pub fn read_list(s: &str, is_file: bool) -> Option<Vec<Vec<u8>>> {
    if !is_file {
        return Some(s.split(',').map(|x| x.as_bytes().to_vec()).collect());
    }
    let data = std::fs::read(s).ok()?;
    let mut out = Vec::new();
    for l in data.split(|&c| c == b'\n') {
        let mut l = l;
        while l.last() == Some(&b'\r') {
            l = &l[..l.len() - 1];
        }
        if l.is_empty() {
            continue;
        }
        out.push(l.to_vec());
    }
    Some(out)
}

/// One input with -r/-R (index jumps) or -t/-T (streaming filter).
pub struct Source {
    pub r: Reader,
    regions: Option<Regions>,
    targets: Option<Regions>,
    t_exclude: bool,
    pub err: bool,
    ri: i64,
    /// What is left to read of the sequence `ri` of `regions`.
    chunks: Option<Chunks>,
    idx: Option<(Loaded, Option<Vec<Vec<u8>>>)>,
    /// --regions-overlap and --targets-overlap: 0 POS in the region, 1 the record overlaps, 2 the variant overlaps
    /// (htslib's BCF_SR_REGIONS_OVERLAP, BCF_SR_TARGETS_OVERLAP); 1 and 0 by default.
    pub reg_overlap: u8,
    pub tgt_overlap: u8,
    /// reader_fill_buffer's buffer when streaming: the records read and not yet handed on, the data's end seen,
    /// records to reuse.
    look: std::collections::VecDeque<Record>,
    look_eof: bool,
    spare: Vec<Record>,
}

/// parse_overlap_option (version.c), with the commands' error.
pub fn parse_overlap(opt: &str, a: &str) -> Result<u8, String> {
    match a.to_ascii_lowercase().as_str() {
        "pos" | "0" => Ok(0),
        "record" | "1" => Ok(1),
        "variant" | "2" => Ok(2),
        _ => Err(format!("Could not parse: --{opt} {a}\n")),
    }
}

/// The span bcf_sr checks against regions or targets for an overlap mode (0 POS, 1 record, 2 variant:
/// _set_variant_boundaries, the record without the bases every ALT shares with REF at its start).
pub fn overlap_span(rec: &mut Record, mode: u8) -> (i64, i64) {
    match mode {
        0 => (rec.pos, rec.pos),
        1 => (rec.pos, rec.pos + rec.rlen - 1),
        _ => {
            let mut off = 0;
            if rec.n_allele > 0 {
                off = rec.rlen;
                rec.unpack();
                let r = &rec.alleles[0];
                for alt in &rec.alleles[1..] {
                    let j = r.iter().zip(alt.iter()).take_while(|(a, b)| a == b).count() as i64;
                    if off > j {
                        off = j;
                    }
                    if off == 0 {
                        break;
                    }
                }
            }
            (rec.pos + off, rec.pos + rec.rlen - 1)
        }
    }
}

impl Source {
    pub fn open(fname: &str, regions: &str, reg_is_file: bool, targets: &str, tgt_is_file: bool) -> Result<Source, String> {
        // view, query, filter and call name "-" so in their "Failed to read from" error
        let shown = if fname == "-" { "standard input" } else { fname };
        let r = match Reader::open_sr(fname) {
            Ok(r) => r,
            Err((_, OpenErr::Empty)) | Err((_, OpenErr::Format)) => {
                return Err(format!("Failed to read from {}: unknown file type", shown));
            }
            Err((r, OpenErr::Io(e))) => {
                let m = super::convert::strerror(&e);
                if r.is_none() {
                    warn(&format!("[E::hts_open_format] Failed to open file \"{fname}\" : {m}"));
                }
                return Err(format!("Failed to read from {}: {}", shown, m));
            }
        };
        let mut s = Source {
            r,
            regions: None,
            targets: None,
            t_exclude: false,
            err: false,
            ri: -1,
            chunks: None,
            idx: None,
            reg_overlap: 1,
            tgt_overlap: 0,
            look: std::collections::VecDeque::new(),
            look_eof: false,
            spare: Vec::new(),
        };
        if !regions.is_empty() {
            if s.r.comp != Comp::Bgzf {
                return Err(format!("Failed to read from {}: not compressed with bgzip", shown));
            }
            let rs = if reg_is_file { read_region_file(regions) } else { parse_region_string(regions.as_bytes()) };
            let Some(rs) = rs else { return Err(format!("Failed to read the regions: {}", regions)) };
            let Some(ip) = find_index(fname, s.r.is_bcf) else {
                return Err(format!("Failed to read from {}: could not load index", shown));
            };
            crate::index::idx_stale_check(fname, &ip);
            let Some(l) = Loaded::load(&ip) else {
                return Err(format!("Failed to read from {}: could not load index", shown));
            };
            let names = l.tbx_names();
            s.idx = Some((l, names));
            s.regions = Some(rs);
        }
        if !targets.is_empty() {
            let mut t = targets;
            if let Some(x) = t.strip_prefix('^') {
                s.t_exclude = true;
                t = x;
            }
            let ts = if tgt_is_file { read_region_file(t) } else { parse_region_string(t.as_bytes()) };
            let Some(ts) = ts else { return Err(format!("Failed to read the targets: {}", t)) };
            s.targets = Some(ts);
        }
        Ok(s)
    }

    /// The parts of the file with the records of the regions on sequence `name`.
    fn region_chunks(&self, name: &[u8]) -> Option<Chunks> {
        let (l, names) = self.idx.as_ref()?;
        let tid = match names {
            Some(ns) => ns.iter().rposition(|n| n == name).map(|i| i as i32).unwrap_or(-1),
            None => self.r.header.rid(name),
        };
        Some(l.chunks(tid, self.regions.as_ref()?.regs.get(name)?))
    }

    /// The next record when streaming, as the synced reader hands it on (reader_fill_buffer): the records of one
    /// position go out once the first record of the next position or contig has been read, or the data has ended; a read or
    /// parse error drops what is buffered.
    fn read_buffered(&mut self, rec: &mut Record) -> Result<bool, ()> {
        let full = |l: &std::collections::VecDeque<Record>| l.len() >= 2 && l.back().map(|r| r.pos) != l.front().map(|r| r.pos);
        if !full(&self.look) && !self.look_eof {
            loop {
                let mut r = self.spare.pop().unwrap_or_default();
                match self.r.read(&mut r) {
                    Err(()) => {
                        self.spare.push(r);
                        self.spare.extend(self.look.drain(..));
                        return Err(());
                    }
                    Ok(false) => {
                        self.spare.push(r);
                        self.look_eof = true;
                        break;
                    }
                    Ok(true) => {
                        // another contig's record ends the buffer too, even at the same position
                        let other = self.look.front().is_some_and(|f| f.rid != r.rid);
                        self.look.push_back(r);
                        if other || full(&self.look) {
                            break;
                        }
                    }
                }
            }
        }
        match self.look.pop_front() {
            None => Ok(false),
            Some(r) => {
                self.spare.push(std::mem::replace(rec, r));
                Ok(true)
            }
        }
    }

    /// The next record passing regions/targets.
    pub fn next(&mut self, rec: &mut Record) -> bool {
        loop {
            if self.regions.is_some() {
                loop {
                    match self.chunks.as_mut().map(|c| c.advance(&mut self.r)) {
                        Some(Ok(true)) => break,
                        Some(Err(_)) => {
                            self.err = true;
                            return false;
                        }
                        Some(Ok(false)) | None => {}
                    }
                    self.ri += 1;
                    let n = self.regions.as_ref().unwrap().names.len() as i64;
                    if self.ri >= n {
                        return false;
                    }
                    let name = self.regions.as_ref().unwrap().names[self.ri as usize].clone();
                    self.chunks = self.region_chunks(&name);
                }
                match self.r.read(rec) {
                    Err(()) => {
                        self.err = true;
                        return false;
                    }
                    Ok(ok) => {
                        let rs = self.regions.as_ref().unwrap();
                        let name = &rs.names[self.ri as usize];
                        if !ok || self.r.header.ctg_name(rec.rid) != name.as_slice() {
                            self.chunks = None;
                            continue;
                        }
                        if rec.pos > rs.last_end(name) {
                            self.chunks = None;
                            continue;
                        }
                        let (beg, end) = if self.reg_overlap == 1 {
                            (rec.pos, (rec.pos + rec.rlen - 1).max(rec.pos))
                        } else {
                            overlap_span(rec, self.reg_overlap)
                        };
                        if !rs.overlaps(name, beg, end) {
                            continue;
                        }
                    }
                }
            } else {
                match self.read_buffered(rec) {
                    Err(()) => {
                        self.err = true;
                        return false;
                    }
                    Ok(false) => return false,
                    Ok(true) => {}
                }
            }
            if let Some(t) = &self.targets {
                let (beg, end) = overlap_span(rec, self.tgt_overlap);
                let inside = t.overlaps(self.r.header.ctg_name(rec.rid), beg, end);
                if inside == self.t_exclude {
                    continue;
                }
            }
            return true;
        }
    }

    /// The reader's state at the end as bcftools reports it: view returns the synced reader's errnum
    /// (vcf_parse_error 8, bcf_read_error 9, no_eof 6), the other commands call error() (255).
    pub fn finish(&self, is_view: bool) -> i32 {
        let (code, msg) = if self.err && self.r.read_err {
            (9, "BCF read error")
        } else if self.err {
            (8, "VCF parse error")
        } else if self.r.no_eof {
            (6, "no BGZF EOF marker; file may be truncated")
        } else {
            (0, "")
        };
        if code == 0 {
            return 0;
        }
        eprintln!("Error: {}", msg);
        if !is_view {
            return 255;
        }
        // bcf_sr_destroy: hts_close fails on a BGZF stream that could not be read.
        if self.r.bgzf_failed() {
            eprintln!("[E::bcf_sr_destroy1] Error on closing {}", self.r.name);
        }
        code
    }
}

/// bcf_subset: keep samples imap (old indexes) in FORMAT data.
pub fn subset_fmt(rec: &mut Record, imap: &[usize]) {
    rec.unpack();
    if imap.is_empty() {
        rec.fmt.clear();
        rec.n_sample = 0;
        rec.repack();
        rec.n_sample = 0;
        return;
    }
    for f in rec.fmt.iter_mut() {
        let sz = f.size();
        let mut d = Vec::with_capacity(sz * imap.len());
        for &j in imap {
            d.extend_from_slice(&f.data[j * sz..(j + 1) * sz]);
        }
        f.data = d;
    }
    rec.n_sample = imap.len();
    rec.repack();
}

#[derive(Default, Clone, Copy)]
struct Vtype {
    mask: i32,
    rf: bool,
}

fn parse_vtypes(s: &str) -> Vtype {
    let mut v = Vtype::default();
    for t in s.split(',') {
        match t {
            "snps" | "snp" => v.mask |= VAR_SNP,
            "mnps" | "mnp" => v.mask |= VAR_MNP,
            "indels" | "indel" => v.mask |= VAR_INDEL,
            "other" => v.mask |= VAR_OTHER,
            "bnd" => v.mask |= VAR_BND,
            "ref" => v.rf = true,
            "overlap" => v.mask |= VAR_OVERLAP,
            _ => {
                eprintln!("[E::{}] unknown type. Accepted types are snps, indels, mnps, ref, bnd, other, overlap", t);
                std::process::exit(1);
            }
        }
    }
    v
}

fn has_vtype(r: &mut Record, v: Vtype) -> bool {
    let t = variant_types(r);
    if v.rf && t == 0 {
        return true;
    }
    v.mask != 0 && t & v.mask != 0
}

pub fn raw_miss(t: u8) -> i64 {
    match t {
        BT_INT8 => -128,
        BT_INT16 => -32768,
        _ => INT32_MISSING as i64,
    }
}

/// An int32 array typed as bcf_enc_vint would (the smallest type).
pub fn enc_ints(a: &[i32]) -> (Vec<u8>, u8) {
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
    let mut out = Vec::new();
    if max <= 127 && min >= -120 {
        for &v in a {
            out.push(match v {
                INT32_VEC_END => 0x81,
                INT32_MISSING => 0x80,
                _ => v as i8 as u8,
            });
        }
        return (out, BT_INT8);
    }
    if max <= 32767 && min >= -32760 {
        for &v in a {
            let x: i16 = match v {
                INT32_VEC_END => -32767,
                INT32_MISSING => -32768,
                _ => v as i16,
            };
            out.extend_from_slice(&x.to_le_bytes());
        }
        return (out, BT_INT16);
    }
    for &v in a {
        out.extend_from_slice(&v.to_le_bytes());
    }
    (out, BT_INT32)
}


fn is_missing_val(t: u8, d: &[u8]) -> bool {
    if t == BT_FLOAT {
        return get_float_bits(d, 0) == FLOAT_MISSING;
    }
    get_int(t, d, 0) == INT32_MISSING as i64
}

fn vec_end_bytes(t: u8) -> &'static [u8] {
    match t {
        BT_INT8 => &[0x81],
        BT_INT16 => &[0x01, 0x80],
        BT_INT32 => &[0x01, 0x00, 0x00, 0x80],
        BT_FLOAT => &[0x02, 0x00, 0x80, 0x7f],
        _ => &[0],
    }
}

pub fn size_of(t: u8) -> usize {
    match t {
        BT_INT16 => 2,
        BT_INT32 | BT_FLOAT => 4,
        BT_INT64 => 8,
        _ => 1,
    }
}

/// bcf_trim_alleles: remove ALT alleles no GT uses.
fn trim_alleles(h: &Header, r: &mut Record) -> Result<(), ()> {
    r.unpack();
    let gt_id = h.id(b"GT");
    let Some(gt) = r.find_fmt(gt_id) else { return Ok(()) };
    let mut ac = vec![0usize; r.n_allele];
    for s in 0..r.n_sample {
        for k in 0..gt.n {
            let mut v = get_int(gt.typ, &gt.data, s * gt.n + k);
            if v == INT32_VEC_END as i64 {
                break;
            }
            if v == INT32_MISSING as i64 {
                v = raw_miss(gt.typ);
            }
            if v >> 1 == 0 {
                continue;
            }
            let a = (v >> 1) - 1;
            if a >= r.n_allele as i64 {
                return Err(());
            }
            if a >= 0 {
                ac[a as usize] += 1;
            }
        }
    }
    let mut rm = vec![false; r.n_allele];
    let mut n = 0;
    for i in 1..r.n_allele {
        if ac[i] == 0 {
            rm[i] = true;
            n += 1;
        }
    }
    if n == 0 {
        return Ok(());
    }
    remove_alleles(h, r, &rm)
}

fn is_special_info_type(name: &[u8]) -> usize {
    match name {
        b"CICN" | b"CIEND" | b"CILEN" | b"CIPOS" => 2,
        b"MEINFO" | b"METRANS" => 4,
        _ => 1,
    }
}

/// Raw first value of a typed array is its type's missing value.
fn raw_is_missing(t: u8, d: &[u8]) -> bool {
    match t {
        BT_INT8 => d[0] as i8 == INT8_MISSING,
        BT_INT16 => i16::from_le_bytes([d[0], d[1]]) == INT16_MISSING,
        BT_INT32 => i32::from_le_bytes(d[..4].try_into().unwrap()) == INT32_MISSING,
        BT_FLOAT => get_float_bits(d, 0) == FLOAT_MISSING,
        _ => false,
    }
}

/// A value as bcf_get_*_values returns it: int32 (missing and vector end mapped) or float bits.
fn get_val(t: u8, d: &[u8], i: usize) -> u32 {
    if t == BT_FLOAT { get_float_bits(d, i) } else { get_int(t, d, i) as i32 as u32 }
}

fn val_is_vec_end(ht: u32, v: u32) -> bool {
    if ht == HT_REAL { v == FLOAT_VEC_END } else { v as i32 == INT32_VEC_END }
}

/// bcf_update_info with typed values (n == 0 removes the tag; ints re-typed as bcf_enc_vint does).
fn set_info_vals(f: &mut InfoField, ht: u32, vals: &[u32]) -> bool {
    if vals.is_empty() {
        return false;
    }
    if ht == HT_REAL {
        f.typ = BT_FLOAT;
        f.len = vals.len();
        f.data = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
    } else {
        let a: Vec<i32> = vals.iter().map(|&v| v as i32).collect();
        let mut s = Vec::new();
        enc_vint(&mut s, &a, -1);
        let (n, t, m) = dec_size(&s);
        f.typ = t;
        f.len = n;
        f.data = s[m..].to_vec();
    }
    true
}

/// bcf_update_format with typed values: ints re-typed with the per-sample count.
fn set_fmt_vals(f: &mut FmtField, ht: u32, vals: &[u32], n_sample: usize) -> bool {
    if vals.is_empty() {
        return false;
    }
    let nps = vals.len() / n_sample;
    if ht == HT_REAL {
        f.typ = BT_FLOAT;
        f.n = nps;
        f.data = vals.iter().flat_map(|v| v.to_le_bytes()).collect();
    } else {
        let a: Vec<i32> = vals.iter().map(|&v| v as i32).collect();
        let mut s = Vec::new();
        enc_vint(&mut s, &a, nps as i64);
        let (n, t, m) = dec_size(&s);
        f.typ = t;
        f.n = n;
        f.data = s[m..].to_vec();
    }
    true
}

/// bcf_remove_allele_set (htslib vcfutils.c) for Number=A/R/G INFO and FORMAT and GT; the local-allele (LAA) and
/// <CNV:TR> parts are not ported.
fn remove_alleles(h: &Header, r: &mut Record, rm: &[bool]) -> Result<(), ()> {
    r.unpack();
    let n_r_ori = r.n_allele;
    let mut map = vec![0i64; n_r_ori];
    let mut al = vec![r.alleles[0].clone()];
    let mut nrm = 0;
    let mut j = 1;
    for i in 1..n_r_ori {
        if rm[i] {
            map[i] = -1;
            nrm += 1;
            continue;
        }
        al.push(r.alleles[i].clone());
        map[i] = j;
        j += 1;
    }
    if nrm == 0 {
        return Ok(());
    }
    let n_r_new = n_r_ori - nrm;
    let n_a_ori = n_r_ori - 1;
    let n_a_new = n_r_new - 1;
    let n_g_ori = n_r_ori * (n_r_ori + 1) / 2;
    let n_g_new = n_r_new * (n_r_new + 1) / 2;
    let rmx = |k: usize| k < rm.len() && rm[k];
    r.alleles = al;
    r.n_allele = n_r_new;
    // INFO
    let mut drop_info = vec![false; r.info.len()];
    for ii in 0..r.info.len() {
        let key = r.info[ii].key;
        let info = h.id_info(key, HL_INFO);
        let mut vlen = length_of(info);
        let multiple = if vlen == VL_VAR { is_special_info_type(&h.ids[key as usize]) } else { 1 };
        if multiple > 1 {
            vlen = VL_A;
        }
        if vlen != VL_A && vlen != VL_G && vlen != VL_R {
            continue;
        }
        let ht = type_of(info);
        if ht == HT_FLAG {
            continue;
        }
        let f = &mut r.info[ii];
        let nret = f.len;
        if nret == 0 {
            continue;
        }
        if ht == HT_STR {
            let mut d = f.data[..f.len.min(f.data.len())].to_vec();
            d.push(0);
            let s0 = d[0];
            let mut out: Vec<u8> = Vec::new();
            let (mut ss, mut se) = (0usize, 0usize);
            if vlen == VL_A || vlen == VL_R {
                let (nexp, inc) = if vlen == VL_A { (n_a_ori * multiple, 1) } else { (n_r_ori, 0) };
                let mut jj = 0;
                while jj < nexp {
                    if d[se] == 0 {
                        break;
                    }
                    while d[se] != 0 && d[se] != b',' {
                        se += 1;
                    }
                    if rmx(jj / multiple + inc) {
                        if d[se] != 0 {
                            se += 1;
                        }
                        ss = se;
                        jj += 1;
                        continue;
                    }
                    if !out.is_empty() {
                        out.push(b',');
                    }
                    out.extend_from_slice(&d[ss..se]);
                    if d[se] != 0 {
                        se += 1;
                    }
                    ss = se;
                    jj += 1;
                }
                if jj == 1 && s0 == b'.' {
                    continue;
                }
                if jj != nexp {
                    return Err(());
                }
            } else {
                let mut n = 0;
                'outer: for a in 0..n_r_ori {
                    for b in 0..=a {
                        if d[se] == 0 {
                            break;
                        }
                        while d[se] != 0 && d[se] != b',' {
                            se += 1;
                        }
                        n += 1;
                        if rmx(a) || rmx(b) {
                            if d[se] != 0 {
                                se += 1;
                            }
                            ss = se;
                            continue;
                        }
                        if !out.is_empty() {
                            out.push(b',');
                        }
                        out.extend_from_slice(&d[ss..se]);
                        if d[se] != 0 {
                            se += 1;
                        }
                        ss = se;
                    }
                    if d[se] == 0 {
                        break 'outer;
                    }
                }
                if n == 1 && s0 == b'.' {
                    continue;
                }
                if n != n_g_ori {
                    return Err(());
                }
            }
            if out.is_empty() {
                drop_info[ii] = true;
            } else {
                f.typ = BT_CHAR;
                f.len = out.len();
                f.data = out;
            }
            continue;
        }
        if nret == 1 && raw_is_missing(f.typ, &f.data) {
            continue;
        }
        let mut dat: Vec<u32> = (0..nret).map(|k| get_val(f.typ, &f.data, k)).collect();
        let ndat;
        if vlen == VL_A || vlen == VL_R {
            let (ntop, inc);
            if vlen == VL_A {
                if nret != n_a_ori * multiple {
                    return Err(());
                }
                ntop = n_a_ori * multiple;
                ndat = n_a_new * multiple;
                inc = 1;
            } else {
                if nret != n_r_ori {
                    return Err(());
                }
                ntop = n_r_ori;
                ndat = n_r_new;
                inc = 0;
            }
            let mut k = 0;
            for jj in 0..ntop {
                if val_is_vec_end(ht, dat[jj]) {
                    dat[k] = dat[jj];
                    break;
                }
                if rmx(jj / multiple + inc) {
                    continue;
                }
                dat[k] = dat[jj];
                k += 1;
            }
        } else {
            if nret != n_g_ori {
                return Err(());
            }
            ndat = n_g_new;
            let mut l_ori: i64 = -1;
            let mut l_new = 0usize;
            for a in 0..n_r_ori {
                for b in 0..=a {
                    l_ori += 1;
                    if val_is_vec_end(ht, dat[l_ori as usize]) {
                        dat[l_new] = dat[l_ori as usize];
                        break;
                    }
                    if rmx(a) || rmx(b) {
                        continue;
                    }
                    dat[l_new] = dat[l_ori as usize];
                    l_new += 1;
                }
            }
        }
        dat.truncate(ndat.min(dat.len()));
        if !set_info_vals(f, ht, &dat) {
            drop_info[ii] = true;
        }
    }
    let mut k = 0;
    r.info.retain(|_| {
        let keep = !drop_info[k];
        k += 1;
        keep
    });
    let ns = r.n_sample;
    // GT
    if (1..n_r_ori).any(|i| map[i] != i as i64) {
        let gt_id = h.id(b"GT");
        if let Some(gi) = r.fmt.iter().position(|f| f.id == gt_id) {
            let f = &mut r.fmt[gi];
            let n = f.n;
            if n > 0 && ns > 0 {
                let mut vals: Vec<i32> = (0..ns * n).map(|k| get_int(f.typ, &f.data, k) as i32).collect();
                for smp in 0..ns {
                    for jj in 0..n {
                        let v = vals[smp * n + jj];
                        if v >> 1 == 0 {
                            continue;
                        }
                        if v == INT32_VEC_END {
                            break;
                        }
                        let a = (v >> 1) - 1;
                        if a < 0 {
                            continue; // int32-missing: undefined behaviour in C (map[negative])
                        }
                        if a as usize >= n_r_ori {
                            return Err(());
                        }
                        let m = map[a as usize];
                        vals[smp * n + jj] = (if m < 0 { 0 } else { ((m + 1) << 1) as i32 }) | (v & 1);
                    }
                }
                let mut s = Vec::new();
                enc_vint(&mut s, &vals, n as i64);
                let (nn, t, m) = dec_size(&s);
                f.typ = t;
                f.n = nn;
                f.data = s[m..].to_vec();
            }
        }
    }
    // Local alleles: LAA renumbered, and per sample a map from old LAA slots (0 = REF) to new ones.
    let mut laa_map: Option<(Vec<i64>, usize, Vec<usize>)> = None;
    let laa_id = h.id(b"LAA");
    if let Some(li) = r.fmt.iter().position(|f| f.id == laa_id && laa_id >= 0) {
        let f = &mut r.fmt[li];
        let nv = f.n;
        if f.typ != BT_FLOAT && f.typ != BT_CHAR && nv > 0 && ns > 0 {
            let mut laa: Vec<i32> = (0..ns * nv).map(|k| get_int(f.typ, &f.data, k) as i32).collect();
            let stride = nv + 1;
            let mut lmap = vec![0i64; stride * ns];
            let mut lr_orig = vec![0usize; ns];
            let mut max_k = 0;
            let mut changed = false;
            for i in 0..ns {
                let sl = &mut laa[i * nv..(i + 1) * nv];
                let sm = &mut lmap[i * stride..(i + 1) * stride];
                sm[0] = 0;
                let mut k = 0;
                let mut jj = 0;
                while jj < nv {
                    if sl[jj] == INT32_VEC_END || sl[jj] == INT32_MISSING {
                        break;
                    }
                    let allele = if sl[jj] > 0 && (sl[jj] as usize) < n_r_ori { sl[jj] as usize } else { 0 };
                    if allele == 0 || map[allele] < 0 {
                        sm[jj + 1] = -1;
                        changed = true;
                        jj += 1;
                        continue;
                    }
                    if allele as i64 != map[allele] {
                        changed = true;
                    }
                    sl[k] = map[allele] as i32;
                    k += 1;
                    sm[jj + 1] = k as i64;
                    jj += 1;
                }
                lr_orig[i] = jj + 1;
                max_k = max_k.max(k);
                for x in jj..nv {
                    sm[x + 1] = -1;
                }
                for x in k..nv {
                    sl[x] = if x > 0 { INT32_VEC_END } else { INT32_MISSING };
                }
            }
            if changed {
                let mut per = nv;
                if max_k < nv {
                    if max_k > 0 {
                        for i in 1..ns {
                            for x in 0..max_k {
                                laa[i * max_k + x] = laa[i * nv + x];
                            }
                        }
                        laa.truncate(ns * max_k);
                        per = max_k;
                    } else {
                        for i in 0..ns {
                            laa[i] = INT32_MISSING;
                        }
                        laa.truncate(ns);
                        per = 1;
                    }
                }
                let mut sb = Vec::new();
                enc_vint(&mut sb, &laa, per as i64);
                let (nn, t, m) = dec_size(&sb);
                f.typ = t;
                f.n = nn;
                f.data = sb[m..].to_vec();
            }
            laa_map = Some((lmap, stride, lr_orig));
        }
    }
    let mut n_g_new = n_g_new;
    // FORMAT
    let mut drop_fmt = vec![false; r.fmt.len()];
    for fi in 0..r.fmt.len() {
        let id = r.fmt[fi].id;
        let info = h.id_info(id, HL_FMT);
        let vlen = length_of(info);
        if !matches!(vlen, VL_A | VL_G | VL_R | VL_LA | VL_LG | VL_LR) {
            continue;
        }
        let is_local = matches!(vlen, VL_LA | VL_LG | VL_LR);
        let ht = type_of(info);
        if ht == HT_FLAG {
            continue;
        }
        if is_local && laa_map.is_none() {
            return Err(());
        }
        // sample_map[k] for sample smp: the global map, or that sample's LAA map
        let smap = |smp: usize, k: usize| -> i64 {
            match (&laa_map, is_local) {
                (Some((lm, stride, _)), true) => lm[smp * stride + k],
                _ => map[k],
            }
        };
        let lr = |smp: usize| -> usize { laa_map.as_ref().map(|l| l.2[smp]).unwrap_or(0) };
        let f = &mut r.fmt[fi];
        let nret = ns * f.n;
        if nret == 0 {
            continue;
        }
        if ht == HT_STR {
            let size = f.n;
            let mut out: Vec<u8> = Vec::new();
            for smp in 0..ns {
                let sd = &f.data[smp * size..(smp + 1) * size];
                let at = |p: usize| if p < size { sd[p] } else { 0 };
                let s0 = sd[0];
                let l0 = out.len();
                let (mut ss, mut ptr) = (0usize, 0usize);
                let mut k_dst = 0;
                if matches!(vlen, VL_A | VL_R | VL_LA | VL_LR) {
                    let (mut nexp, inc) = match vlen {
                        VL_A => (n_a_ori, 1),
                        VL_R => (n_r_ori, 0),
                        VL_LA => (0, 1),
                        _ => (0, 0),
                    };
                    if is_local {
                        nexp = lr(smp).saturating_sub(inc);
                    }
                    let mut k_src = 0;
                    while k_src < nexp {
                        if ptr >= size || at(ptr) == 0 {
                            break;
                        }
                        while ptr < size && at(ptr) != 0 && at(ptr) != b',' {
                            ptr += 1;
                        }
                        if smap(smp, k_src + inc) < 0 {
                            ptr += 1;
                            ss = ptr;
                            k_src += 1;
                            continue;
                        }
                        if k_dst > 0 {
                            out.push(b',');
                        }
                        out.extend_from_slice(&sd[ss..ptr.min(size)]);
                        ptr += 1;
                        ss = ptr;
                        k_dst += 1;
                        k_src += 1;
                    }
                    if k_src != nexp && !(k_src == 1 && s0 == b'.') {
                        return Err(());
                    }
                    let mut l = out.len() - l0;
                    while l < size {
                        out.push(if l == 0 { b'.' } else { 0 });
                        l += 1;
                    }
                } else {
                    let mut nexp = 0;
                    while ptr < size {
                        if at(ptr) == 0 {
                            break;
                        }
                        if at(ptr) == b',' {
                            nexp += 1;
                        }
                        ptr += 1;
                    }
                    if ptr != 0 {
                        nexp += 1;
                    }
                    let s_nr = if is_local { lr(smp) } else { n_r_ori };
                    let s_ng = if is_local { s_nr * (s_nr + 1) / 2 } else { n_g_ori };
                    if nexp != s_ng && nexp != s_nr && !(nexp == 1 && s0 == b'.') {
                        return Err(());
                    }
                    ptr = 0;
                    if nexp == 1 && s0 == b'.' {
                        out.push(b'.');
                    } else if nexp == s_ng {
                        'dip: for ia in 0..s_nr {
                            for ib in 0..=ia {
                                if ptr >= size || at(ptr) == 0 {
                                    break;
                                }
                                while ptr < size && at(ptr) != 0 && at(ptr) != b',' {
                                    ptr += 1;
                                }
                                if smap(smp, ia) < 0 || smap(smp, ib) < 0 {
                                    ptr += 1;
                                    ss = ptr;
                                    continue;
                                }
                                if k_dst > 0 {
                                    out.push(b',');
                                }
                                out.extend_from_slice(&sd[ss..ptr.min(size)]);
                                ptr += 1;
                                ss = ptr;
                                k_dst += 1;
                            }
                            if ptr >= size || at(ptr) == 0 {
                                break 'dip;
                            }
                        }
                    } else {
                        let mut k_src = 0;
                        while k_src < s_nr {
                            if ptr >= size || at(ptr) == 0 {
                                break;
                            }
                            while ptr < size && at(ptr) != 0 && at(ptr) != b',' {
                                ptr += 1;
                            }
                            if smap(smp, k_src) < 0 {
                                ptr += 1;
                                ss = ptr;
                                k_src += 1;
                                continue;
                            }
                            if k_dst > 0 {
                                out.push(b',');
                            }
                            out.extend_from_slice(&sd[ss..ptr.min(size)]);
                            ptr += 1;
                            ss = ptr;
                            k_dst += 1;
                            k_src += 1;
                        }
                        if k_src != n_r_ori {
                            return Err(());
                        }
                    }
                    let mut l = out.len() - l0;
                    while l < size {
                        out.push(0);
                        l += 1;
                    }
                }
            }
            if out.is_empty() {
                drop_fmt[fi] = true;
            } else {
                f.typ = BT_CHAR;
                f.n = out.len() / ns;
                f.data = out;
            }
            continue;
        }
        let nori = f.n;
        if nori == 1 && !(vlen == VL_A && nori == n_a_ori) {
            let sz = f.size();
            if (0..ns).all(|smp| raw_is_missing(f.typ, &f.data[smp * sz..])) {
                continue;
            }
        }
        let dat: Vec<u32> = (0..nret).map(|k| get_val(f.typ, &f.data, k)).collect();
        let missing = if ht == HT_REAL { FLOAT_MISSING } else { INT32_MISSING as u32 };
        let vec_end = if ht == HT_REAL { FLOAT_VEC_END } else { INT32_VEC_END as u32 };
        let mut out: Vec<u32>;
        if matches!(vlen, VL_A | VL_R | VL_LA | VL_LR) || (vlen == VL_G && nori == n_r_ori) {
            let (nnew, inc) = match vlen {
                VL_LA => (nori, 1),
                VL_LR => (nori, 0),
                VL_A => {
                    if nori != n_a_ori {
                        return Err(());
                    }
                    (n_a_new, 1)
                }
                VL_R => {
                    if nori != n_r_ori {
                        return Err(());
                    }
                    (n_r_new, 0)
                }
                _ => (n_r_new, 0),
            };
            out = Vec::with_capacity(nnew * ns);
            for smp in 0..ns {
                let src = &dat[smp * nori..(smp + 1) * nori];
                let start = out.len();
                let s_nori = if is_local { lr(smp).saturating_sub(inc).min(nori) } else { nori };
                for k_src in 0..s_nori {
                    if val_is_vec_end(ht, src[k_src]) {
                        break;
                    }
                    if smap(smp, k_src + inc) < 0 {
                        continue;
                    }
                    out.push(src[k_src]);
                }
                if out.len() == start {
                    out.push(missing);
                }
                while out.len() - start < nnew {
                    out.push(vec_end);
                }
                out.truncate(start + nnew.max(0));
            }
            if nnew == 0 {
                out.clear();
            }
        } else {
            if !is_local && nori != n_g_ori {
                return Err(());
            }
            if is_local {
                n_g_new = nori; // as in C, this sticks for the fields after it
            }
            out = Vec::with_capacity(n_g_new * ns);
            for smp in 0..ns {
                let src = &dat[smp * nori..(smp + 1) * nori];
                let start = out.len();
                let s_nr = if is_local { lr(smp) } else { n_r_ori };
                let s_ng = if is_local { s_nr * (s_nr + 1) / 2 } else { n_g_ori };
                let nset = src.iter().take(s_ng).take_while(|&&v| !val_is_vec_end(ht, v)).count();
                if nset == s_nr {
                    for k_src in 0..s_nr.min(src.len()) {
                        if smap(smp, k_src) < 0 {
                            continue;
                        }
                        out.push(src[k_src]);
                    }
                } else {
                    let mut k_src: i64 = -1;
                    'g: for ia in 0..s_nr {
                        for ib in 0..=ia {
                            k_src += 1;
                            if k_src as usize >= src.len() {
                                break 'g;
                            }
                            if val_is_vec_end(ht, src[k_src as usize]) {
                                out.push(src[k_src as usize]);
                                break 'g;
                            }
                            if smap(smp, ia) < 0 || smap(smp, ib) < 0 {
                                continue;
                            }
                            out.push(src[k_src as usize]);
                        }
                    }
                }
                while out.len() - start < n_g_new {
                    out.push(vec_end);
                }
                out.truncate(start + n_g_new);
            }
        }
        if !set_fmt_vals(f, ht, &out, ns) {
            drop_fmt[fi] = true;
        }
    }
    let mut k = 0;
    r.fmt.retain(|_| {
        let keep = !drop_fmt[k];
        k += 1;
        keep
    });
    r.repack();
    Ok(())
}

fn raw_val(t: u8, d: &[u8], i: usize) -> i64 {
    match t {
        BT_INT8 => d[i] as i8 as i64,
        BT_INT16 => i16::from_le_bytes([d[2 * i], d[2 * i + 1]]) as i64,
        BT_INT32 => i32::from_le_bytes(d[4 * i..4 * i + 4].try_into().unwrap()) as i64,
        _ => get_int(t, d, i),
    }
}

/// bcf_calc_ac: from INFO AC/AN when asked and present, else from GT.
fn calc_acs(h: &Header, r: &mut Record, use_info: bool, use_fmt: bool) -> Vec<i64> {
    r.unpack();
    let mut ac = vec![0i64; r.n_allele];
    if use_info {
        let an_id = h.id(b"AN");
        let ac_id = h.id(b"AC");
        let mut an = -1i64;
        let mut acf: Option<&InfoField> = None;
        if an_id >= 0 && ac_id >= 0 {
            for z in &r.info {
                if z.key == an_id {
                    // z->v1.i: the raw value (an int8 missing is -128)
                    an = if z.len == 1 { raw_val(z.typ, &z.data, 0) } else { 0 };
                } else if z.key == ac_id {
                    acf = Some(z);
                }
            }
        }
        if let (true, Some(acf)) = (an >= 0, acf) {
            if acf.len != r.n_allele - 1 {
                return ac;
            }
            let mut nac = 0;
            for i in 0..acf.len {
                // the raw values, as bcf_calc_ac's BRANCH_INT reads them
                let v = raw_val(acf.typ, &acf.data, i);
                ac[i + 1] = v;
                nac += v;
            }
            if an < nac {
                eprintln!(
                    "[E::bcf_calc_ac] Incorrect AN/AC counts at {}:{}",
                    String::from_utf8_lossy(h.ctg_name(r.rid)),
                    r.pos + 1
                );
                std::process::exit(1);
            }
            ac[0] = an - nac;
            return ac;
        }
    }
    if use_fmt {
        let gt_id = h.id(b"GT");
        if gt_id < 0 {
            return ac;
        }
        let Some(gt) = r.find_fmt(gt_id) else { return ac };
        for s in 0..r.n_sample {
            for k in 0..gt.n {
                let mut v = get_int(gt.typ, &gt.data, s * gt.n + k);
                if v == INT32_VEC_END as i64 {
                    break;
                }
                if v == INT32_MISSING as i64 {
                    v = raw_miss(gt.typ);
                }
                if v >> 1 == 0 {
                    continue;
                }
                if (v as u32) >> 1 > r.n_allele as u32 {
                    eprintln!(
                        "[E::bcf_calc_ac] Incorrect allele (\"{}\") in ? at {}:{}",
                        (v >> 1) - 1,
                        String::from_utf8_lossy(h.ctg_name(r.rid)),
                        r.pos + 1
                    );
                    std::process::exit(1);
                }
                if v >> 1 >= 1 {
                    ac[((v >> 1) - 1) as usize] += 1;
                }
            }
        }
    }
    ac
}

/// bcf_update_info_int32: replace in place, append, or remove (no values).
pub fn update_info_int(h: &Header, r: &mut Record, tag: &[u8], vals: &[i32]) {
    let id = h.id(tag);
    if id < 0 {
        return;
    }
    r.unpack();
    let idx = r.info.iter().rposition(|f| f.key == id);
    if vals.is_empty() {
        if let Some(i) = idx {
            r.remove_info_at(i);
            r.repack();
        }
        return;
    }
    let (d, t) = enc_ints(vals);
    let i = idx.unwrap_or_else(|| {
        let f = r.new_info();
        r.info.push(f);
        r.info.len() - 1
    });
    let f = &mut r.info[i];
    (f.key, f.typ, f.len) = (id, t, vals.len());
    f.data.clear();
    f.data.extend_from_slice(&d);
    r.repack();
}

fn subset_header(h: &Header, keep: &[Vec<u8>]) -> (Header, Vec<usize>) {
    let (mut n, _) = h.subset(&[]);
    let mut imap = Vec::new();
    for s in keep {
        n.add_sample(s);
        imap.push(h.sample_index(s) as usize);
    }
    (n, imap)
}

pub fn main_view(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'O', "output-type", true),
        o(b'o', "output", true),
        o(b'h', "header-only", false),
        o(b'H', "no-header", false),
        // -I/--no-update and -n/--novel are refused, but listed in vcfview.c's order: glibc names every candidate of an
        // ambiguous long option ("--no").
        o(b'I', "no-update", false),
        o(b'n', "novel", false),
        o(0, "no-version", false),
        o(b'r', "regions", true),
        o(b'R', "regions-file", true),
        o(b't', "targets", true),
        o(b'T', "targets-file", true),
        o(b's', "samples", true),
        o(b'S', "samples-file", true),
        o(b'G', "drop-genotypes", false),
        o(b'v', "types", true),
        o(b'V', "exclude-types", true),
        o(b'm', "min-alleles", true),
        o(b'M', "max-alleles", true),
        o(b'f', "apply-filters", true),
        o(b'a', "trim-alt-alleles", false),
        o(b'i', "include", true),
        o(b'e', "exclude", true),
        o(0, "threads", true),
        o(b'l', "compression-level", true),
        o(0, "force-samples", false),
        o(b'@', "", true),
        o(0, "regions-overlap", true),
        o(0, "targets-overlap", true),
        o(b'W', "write-index", false),
        o(0, "verbosity", true),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return super::usage::fail(&e, super::usage::VIEW, 1),
    };
    let (mut out, mut regions, mut targets, mut samples) = (String::new(), String::new(), String::new(), String::new());
    // -O and -l in the order given, as vcfview.c takes them: -l sets the level and makes the type compressed.
    let (mut otc, mut clevel, mut index) = ('v', -1i32, None);
    let (mut types, mut xtypes, mut apply_f, mut incl, mut excl) = (String::new(), String::new(), String::new(), String::new(), String::new());
    let (mut reg_file, mut tgt_file, mut smpl_file, mut header_only, mut no_header, mut no_version, mut drop_gt, mut trim, mut force) =
        (false, false, false, false, false, false, false, false, false);
    let (mut min_al, mut max_al) = (0usize, 0usize);
    let mut n_threads = 0i32;
    let (mut reg_ov, mut tgt_ov) = (1, 0);
    for (n, a) in ps {
        match n.as_str() {
            "O" => match parse_otype(&a) {
                Ok((m, l)) => {
                    otc = m.unwrap_or(otc);
                    clevel = l.unwrap_or(clevel);
                }
                Err(e) => return fail(&e),
            },
            "l" => match a.parse::<i32>() {
                Ok(l) => {
                    clevel = l;
                    otc = match otc {
                        'v' => 'z',
                        'u' => 'b',
                        c => c,
                    };
                }
                Err(_) => return fail(&format!("Could not parse argument: --compression-level {}\n", a)),
            },
            "o" => out = a,
            "h" => header_only = true,
            "H" => no_header = true,
            "no-version" => no_version = true,
            "r" => (regions, reg_file) = (a, false),
            "R" => (regions, reg_file) = (a, true),
            "t" => (targets, tgt_file) = (a, false),
            "T" => (targets, tgt_file) = (a, true),
            "s" => (samples, smpl_file) = (a, false),
            "S" => (samples, smpl_file) = (a, true),
            "G" => drop_gt = true,
            "v" => types = a,
            "V" => xtypes = a,
            "m" => min_al = a.parse().unwrap_or(0),
            "M" => max_al = a.parse().unwrap_or(0),
            "f" => apply_f = a,
            "a" => trim = true,
            "i" => incl = a,
            "e" => excl = a,
            "regions-overlap" | "targets-overlap" => match parse_overlap(&n, &a) {
                Ok(x) if n == "regions-overlap" => reg_ov = x,
                Ok(x) => tgt_ov = x,
                Err(e) => return fail(&e),
            },
            "force-samples" => force = true,
            "W" => match IndexFmt::parse(&a) {
                Ok(f) => index = Some(f),
                Err(e) => return fail(&e),
            },
            "I" | "n" => return fail(&format!("bcftools view: -{n} is not supported by this port\n")),
            "threads" => n_threads = crate::getopt::strtol(a.as_bytes(), 10).0 as i32,
            "verbosity" => {
                if let Err(m) = apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            _ => {}
        }
    }
    if rest.is_empty() && super::usage::stdin_is_tty() {
        return super::usage::fail("", super::usage::VIEW, 1);
    }
    let fname = rest.first().cloned().unwrap_or_else(|| "-".into());
    let mut src = match Source::open(&fname, &regions, reg_file, &targets, tgt_file) {
        Ok(s) => s,
        Err(e) => return fail(&format!("{}\n", e)),
    };
    src.r.set_threads(n_threads);
    (src.reg_overlap, src.tgt_overlap) = (reg_ov, tgt_ov);
    let calc_ac = trim || !samples.is_empty();
    if calc_ac {
        src.r.header.append(b"##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">");
        src.r.header.append(b"##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">");
    }
    if !no_version {
        append_version(&mut src.r.header, args, "view");
    }
    let mut filt = None;
    if !incl.is_empty() || !excl.is_empty() {
        let e = if incl.is_empty() { &excl } else { &incl };
        match Filter::new(&src.r.header, e.as_bytes()) {
            Ok(f) => filt = Some(f),
            Err(e) => return fail(&format!("{}\n", e)),
        }
    }
    let mut out_h: Option<Header> = None;
    let mut imap = Vec::new();
    let mut subset = false;
    if !samples.is_empty() {
        let plain = samples.trim_start_matches('^');
        let Some(list) = read_list(plain, smpl_file) else {
            return fail(&format!("Could not read the list: \"{}\"\n", plain));
        };
        let h = &src.r.header;
        let mut keep: Vec<Vec<u8>> = Vec::new();
        if samples.starts_with('^') {
            let mut ex = HashSet::new();
            for s in &list {
                if h.sample_index(s) < 0 && !force {
                    return fail(&format!(
                        "Error: exclude called for sample that does not exist in header: \"{}\". Use \"--force-samples\" to ignore this error.\n",
                        String::from_utf8_lossy(s)
                    ));
                }
                ex.insert(s.clone());
            }
            for s in &h.samples {
                if !ex.contains(s) {
                    keep.push(s.clone());
                }
            }
        } else {
            for s in &list {
                if h.sample_index(s) < 0 {
                    if force {
                        eprintln!(
                            "Warn: subset called for sample that does not exist in header: \"{}\"... skipping",
                            String::from_utf8_lossy(s)
                        );
                        continue;
                    }
                    return fail(&format!(
                        "Error: subset called for sample that does not exist in header: \"{}\". Use \"--force-samples\" to ignore this error.\n",
                        String::from_utf8_lossy(s)
                    ));
                }
                keep.push(s.clone());
            }
        }
        if !keep.is_empty() {
            let (nh, m) = subset_header(h, &keep);
            out_h = Some(nh);
            imap = m;
            subset = true;
        } else {
            eprintln!("Warn: subsetting has removed all samples");
            drop_gt = true;
        }
    }
    if drop_gt {
        let mut nh = src.r.header.remove_samples();
        nh.hrecs.retain(|r| r.typ != HL_FMT as i32);
        out_h = Some(nh);
    }
    let inc = if types.is_empty() { Vtype::default() } else { parse_vtypes(&types) };
    let exc = if xtypes.is_empty() { Vtype::default() } else { parse_vtypes(&xtypes) };
    let (mode, level) = match set_wmode(otc, &out, clevel) {
        Ok(x) => x,
        Err(e) => return fail(&e),
    };
    let mut w = match Writer::create(&out, mode, level, n_threads) {
        Ok(w) => w,
        Err(e) => return fail(&format!("{}: {}\n", out, e)),
    };
    w.will_index(index);
    let hh = out_h.as_ref().unwrap_or(&src.r.header);
    if !no_header {
        let _ = w.write_header(hh);
    } else if matches!(mode, 'b' | 'u') {
        w.abandon();
        return fail("BCF output requires header, cannot proceed with -H\n");
    }
    if let Err(e) = w.init_index(hh, &out, "(null)") {
        w.abandon();
        return fail(&e);
    }
    let not_closed = format!("Error: close failed {}\n", if out.is_empty() { "stdout" } else { &out });
    if header_only {
        return match w.index_done(&not_closed) {
            Ok(w) => {
                let _ = w.close();
                0
            }
            Err(e) => fail(&e),
        };
    }
    let mut flt_set: Option<HashSet<i32>> = None;
    let mut flt_dot = false;
    if !apply_f.is_empty() {
        let mut set = HashSet::new();
        for f in apply_f.split(',') {
            if f == "." {
                flt_dot = true;
                continue;
            }
            let id = src.r.header.id(f.as_bytes());
            if id < 0 {
                eprintln!("The filter \"{}\" not present in the VCF header", f);
                continue;
            }
            set.insert(id);
        }
        flt_set = Some(set);
    }
    let mut rec = Record::default();
    while src.next(&mut rec) {
        if rec.errcode != 0 && out_h.is_some() {
            std::mem::forget(w);
            return fail("Undefined tags in the header, cannot proceed in the sample subset mode.\n");
        }
        if (min_al > 0 && rec.n_allele < min_al) || (max_al > 0 && rec.n_allele > max_al) {
            continue;
        }
        if let Some(set) = &flt_set {
            rec.unpack();
            let ok = (rec.flt.is_empty() && flt_dot) || rec.flt.iter().any(|f| set.contains(f));
            if !ok {
                continue;
            }
        }
        if (inc.mask != 0 || inc.rf) && !has_vtype(&mut rec, inc) {
            continue;
        }
        if (exc.mask != 0 || exc.rf) && has_vtype(&mut rec, exc) {
            continue;
        }
        if let Some(f) = filt.as_mut() {
            let pass = f.test(&src.r.header, &mut rec);
            if (!incl.is_empty() && !pass) || (!excl.is_empty() && pass) {
                continue;
            }
        }
        let h = &src.r.header;
        let mut ac = Vec::new();
        let mut update_ac = calc_ac;
        if calc_ac {
            ac = calc_acs(h, &mut rec, true, true);
        }
        if subset {
            subset_fmt(&mut rec, &imap);
            let oh = out_h.as_ref().unwrap();
            if calc_ac && rec.find_fmt(h.id(b"GT")).is_none() {
                update_ac = false;
            }
            if update_ac {
                ac = calc_acs(oh, &mut rec, false, true);
            }
        }
        let oh = out_h.as_ref().unwrap_or(h);
        if update_ac {
            let an: i64 = ac.iter().sum();
            let a: Vec<i32> = ac[1..].iter().map(|&v| v as i32).collect();
            update_info_int(oh, &mut rec, b"AC", &a);
            update_info_int(oh, &mut rec, b"AN", &[an as i32]);
        }
        if trim && trim_alleles(oh, &mut rec).is_err() {
            std::mem::forget(w);
            return fail(&format!(
                "Error: Could not trim alleles at {}:{}\n",
                String::from_utf8_lossy(oh.ctg_name(rec.rid)),
                rec.pos + 1
            ));
        }
        if drop_gt {
            subset_fmt(&mut rec, &[]);
        }
        if w.write(oh, &mut rec).is_err() {
            // error() exits without hts_close: what htslib still had buffered never reaches the output.
            std::mem::forget(w);
            eprintln!("[main_vcfview] Error: cannot write to {}", if out.is_empty() { "(null)" } else { &out });
            return 255;
        }
    }
    let w = match w.index_done(&not_closed) {
        Ok(w) => w,
        Err(e) => return fail(&e),
    };
    let cerr = w.close();
    let c = src.finish(true);
    if c != 0 {
        return c;
    }
    if cerr.is_err() {
        return 255;
    }
    0
}

pub type StrMap = HashMap<Vec<u8>, usize>;

#[cfg(test)]
mod tests {
    use super::*;

    const VCF: &[u8] = b"##fileformat=VCFv4.2\n##contig=<ID=c,length=100000>\n\
##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
c\t10\ta\tACGT\tA\t.\t.\t.\nc\t12\tb\tA\tC\t.\t.\t.\nc\t15\tc\tA\t<DEL>\t.\t.\tEND=40\nc\t20\td\tTTA\tTT\t.\t.\t.\n\
c\t30\te\tG\tT\t.\t.\t.\nc\t38\tf\tGAC\tG,GA\t.\t.\t.\n";

    /// The records bcftools 1.25 view gives with -r (and with -t) and --regions-overlap (--targets-overlap) 0, 1, 2.
    #[test]
    fn overlap_modes() {
        let want = [
            ("c:11-11,c:22-30", ["e", "acde", "acde"]),
            ("c:12", ["b", "ab", "ab"]),
            ("c:21", ["", "cd", "c"]),
            ("c:39-40", ["", "cf", "cf"]),
            ("c:13-14,c:35", ["", "ac", "ac"]),
        ];
        let p = std::env::temp_dir().join(format!("overlap{}.vcf.gz", std::process::id()));
        let p = p.to_str().unwrap();
        let mut w = crate::out::BgzfOut::new(Box::new(std::fs::File::create(p).unwrap()), None, 0);
        w.write_all(VCF).unwrap();
        w.finish().unwrap();
        let tbi = format!("{p}.tbi");
        super::super::csi::write_index_file(&tbi, &super::super::csi::build_index(p, 0, 0).unwrap()).unwrap();
        for (regs, ids) in want {
            for (mode, want) in ids.iter().enumerate() {
                for (r, t) in [(regs, ""), ("", regs)] {
                    let mut s = Source::open(p, r, false, t, false).unwrap();
                    (s.reg_overlap, s.tgt_overlap) = (mode as u8, mode as u8);
                    let (mut rec, mut got) = (Record::default(), String::new());
                    while s.next(&mut rec) {
                        rec.unpack();
                        got.push_str(&String::from_utf8_lossy(&rec.id));
                    }
                    assert_eq!(got, *want, "-r '{r}' -t '{t}' overlap {mode}");
                }
            }
        }
        std::fs::remove_file(p).unwrap();
        std::fs::remove_file(tbi).unwrap();
        assert_eq!(parse_overlap("x", "Variant"), Ok(2));
        assert_eq!(parse_overlap("regions-overlap", "3"), Err("Could not parse: --regions-overlap 3\n".into()));
    }

    /// What goes out before a record that cannot be read, as from bcftools view: the records of a position wait for
    /// the next position's or contig's first one, so those on the damaged record's own position are lost with it.
    #[test]
    fn records_before_a_damaged_one() {
        let p = std::env::temp_dir().join(format!("damaged{}.vcf", std::process::id()));
        let p = p.to_str().unwrap();
        for (recs, want) in [
            ("a:1 b:1 !", "a1"),
            ("a:1 a:2 !", "a1"),
            ("a:1 a:1 !", ""),
            ("a:1 a:2 a:2 !", "a1"),
            ("a:1 a:2 a:3 !", "a1a2"),
            ("a:1 b:1 b:1 !", "a1"),
            ("a:1 b:1 b:2 b:3", "a1b1b2b3"),
        ] {
            let mut t = String::from("##fileformat=VCFv4.2\n##contig=<ID=a>\n##contig=<ID=b>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
            for r in recs.split(' ') {
                t += &r.split_once(':').map_or("a\tx\n".into(), |(c, p)| format!("{c}\t{p}\t.\tA\tC\t.\t.\t.\n"));
            }
            std::fs::write(p, t).unwrap();
            let mut s = Source::open(p, "", false, "", false).unwrap();
            let (mut r, mut got) = (Record::default(), String::new());
            while s.next(&mut r) {
                got += &format!("{}{}", String::from_utf8_lossy(s.r.header.ctg_name(r.rid)), r.pos + 1);
            }
            assert_eq!(got, want, "{recs}");
            assert_eq!(s.err, recs.contains('!'));
        }
        std::fs::remove_file(p).unwrap();
    }

    /// A VCF of two contigs without lengths that `call` takes too.
    fn two_contigs() -> String {
        let mut t = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=a>\n##contig=<ID=b>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##INFO=<ID=QS,Number=R,Type=Float,Description=\"q\">\n##INFO=<ID=I16,Number=16,Type=Float,Description=\"i\">\n\
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"p\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n",
        );
        for i in 0..6000 {
            let (c, pos) = (if i < 4000 { 'a' } else { 'b' }, 1 + i % 4000 * 97);
            t += &format!("{c}\t{pos}\t.\tA\tC\t{}\t.\tDP=9;QS=0.5,0.5;I16=2,2,2,2,99,999,99,999,99,999,99,999,9,99,9,99\tPL\t{},0,90\n", i % 50, i * 7919 % 255);
        }
        t
    }

    /// -W of every command that writes through `Writer` (mpileup is checked by the conformance cases): the files are
    /// bcftools 1.25's by their hashes, whether one thread writes or three.
    #[test]
    fn write_index_is_the_c_one() {
        use super::super::{call, cmd2, convert};
        let dir = std::env::temp_dir().join(format!("samtools-rs-windex-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
        std::fs::write(p("in.vcf"), two_contigs()).unwrap();
        let hash = |f: &str| std::fs::read(f).unwrap().iter().fold(0xcbf29ce484222325u64, |h, &b| (h ^ b as u64).wrapping_mul(0x100000001b3));
        type Main = fn(&[String]) -> i32;
        let cmds: [(&str, Main, u64, u64); 5] = [
            ("view", main_view, 0xacc3524600015d05, 0xd2d1820f1a8ae976),
            ("filter -i QUAL>25", cmd2::main_filter, 0x66b4bc72b67e5d78, 0x3e3364e739602ac2),
            ("concat", cmd2::main_concat, 0xacc3524600015d05, 0xd2d1820f1a8ae976),
            ("convert", convert::main_convert, 0xacc3524600015d05, 0xd2d1820f1a8ae976),
            ("call -mv", call::main_call, 0x576230fee6538e22, 0x2685edab28787472),
        ];
        for (cmd, main, csi, tbi) in cmds {
            for (o, threads, ext, want) in [("b", "0", "csi", csi), ("b", "3", "csi", csi), ("z", "0", "tbi", tbi), ("z", "3", "tbi", tbi)] {
                let mut a: Vec<String> = cmd.split(' ').map(String::from).collect();
                a.extend(["--no-version", "--threads", threads, &format!("-O{o}"), &format!("-W={ext}"), "-o", &p("o"), &p("in.vcf")].map(String::from));
                assert_eq!(main(&a), 0, "{a:?}");
                let idx = p(&format!("o.{ext}"));
                assert_eq!((cmd, o, threads, hash(&idx)), (cmd, o, threads, want));
                std::fs::remove_file(idx).unwrap();
            }
        }
        let no_header = ["view", "-H", "-Ob", "-o", &p("o"), &p("in.vcf")].map(String::from);
        assert_eq!(main_view(&no_header), 255);
        std::fs::remove_dir_all(dir).unwrap();
    }
}
