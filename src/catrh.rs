//! samtools cat (bam_cat.c: header from the first file plus missing @RG lines, then a block-level
//! copy of each input without its EOF block) and reheader (bam_reheader.c: new header, then the
//! input's blocks as they are); the SAM-text header reader (sam_hdr_build_from_sam_file).

use std::io::{Read, Write};

use crate::bam::Header;
use crate::getopt::{getopt_long, lo, HasArg::*};
use crate::hts::{BGZF_EOF, Bgzf, Format, Src, detect_path, open_src};
use crate::out::{bgzf_blocks, open_out};

/// Why read_header_file failed: sam_open (with the errno it leaves) or sam_hdr_read.
pub enum HdrFileErr {
    Open(i32),
    Read,
}

/// sam_open + sam_hdr_read on a path: the format as hts_open detects it (BAM, CRAM, plain or BGZF SAM; an empty
/// file is an empty header; other text is not read).
pub fn read_header_file(path: &str) -> Result<Header, HdrFileErr> {
    use crate::textin::Kind;
    let (kind, compressed, mut src) = match crate::textin::open_detect(path) {
        Ok(x) => x,
        Err(e) => {
            let errno = e.raw_os_error().unwrap_or(crate::hts::EINVAL);
            hts_err!("[E::hts_open_format] Failed to open file \"{path}\" : {}", crate::hts::strerror_text(errno));
            return Err(HdrFileErr::Open(errno));
        }
    };
    match kind {
        Kind::Bam => Header::read(&mut Bgzf::new(src, 0)).map_err(|_| HdrFileErr::Read),
        Kind::Cram => crate::cram::CramReader::open(src, path).map(|c| c.header()).map_err(HdrFileErr::Open),
        Kind::Sam => crate::samin::SamIn::with_threads(src, compressed, 0)
            .map_err(|_| HdrFileErr::Read)?
            .read_header()
            .map_err(|_| HdrFileErr::Read),
        Kind::Empty => Ok(Header::empty()),
        Kind::Other if !compressed && src.peek(1024).map(crate::hts::is_unknown_binary).unwrap_or(false) => {
            crate::hts::refuse_unknown_format(path);
            Err(HdrFileErr::Open(crate::hts::ENOEXEC))
        }
        _ => Err(HdrFileErr::Read),
    }
}


/// An input as sam_open gives it to cat: the format hts_hopen detected (opening a CRAM reads its file definition
/// and header, as cram_dopen does).
enum Opened {
    Bam(Src),
    Cram(Box<crate::cram::CramReader>),
    Other,
}

/// sam_open(f, "r"): Err(errno) after htslib's messages. A BAM or CRAM file is recognised from its first bytes
/// (detect_path) and opened afresh; stdin, and a file of another kind, through textin's detection.
fn sam_open(f: &str) -> Result<Opened, i32> {
    use crate::textin::Kind;
    let failed = |e: std::io::Error| {
        let errno = e.raw_os_error().unwrap_or(crate::hts::EINVAL);
        hts_err!("[E::hts_open_format] Failed to open file \"{f}\" : {}", crate::hts::strerror_text(errno));
        errno
    };
    if f != "-" {
        match detect_path(f).map_err(failed)?.0 {
            Format::Bam => return open_src(f).map(Opened::Bam).map_err(failed),
            Format::Cram => {
                let src = open_src(f).map_err(failed)?;
                return crate::cram::CramReader::open(src, f).map(|c| Opened::Cram(Box::new(c)));
            }
            _ => {}
        }
    }
    let (kind, compressed, mut src) = crate::textin::open_detect(f).map_err(failed)?;
    match kind {
        Kind::Bam => Ok(Opened::Bam(src)),
        Kind::Cram => crate::cram::CramReader::open(src, f).map(|c| Opened::Cram(Box::new(c))),
        Kind::Other if !compressed && src.peek(1024).map(crate::hts::is_unknown_binary).unwrap_or(false) => {
            crate::hts::refuse_unknown_format(f);
            Err(crate::hts::ENOEXEC)
        }
        _ => Ok(Opened::Other),
    }
}

/// cat_check_merge_hdr's merge of one input's header into the output's: each @RG line whose ID the output lacks is
/// added; for CRAM, an input with more than one @RG whose list is as long as the output's must have them in the
/// same order. Err after its message.
fn merge_rg(nh: &mut Header, old: &mut Header, f: &str, cram: bool) -> Result<(), ()> {
    let Ok(ohr) = old.hrecs_mut() else { return Ok(()) };
    let old_names = ohr.rg_names();
    for (ki, name) in old_names.iter().enumerate() {
        let Ok(nhr) = nh.hrecs_mut() else { return Ok(()) };
        if nhr.rg_index(name).is_some() {
            continue;
        }
        let text = ohr.find_type_pos(b"RG", ki).map(|l| ohr.line_text(l));
        if text.is_none_or(|t| nhr.parse_lines(&t).is_err()) {
            eprintln!(
                "[cat_check_merge_hdr] ERROR: failed to add @RG line 'ID:{}' from file '{f}'",
                String::from_utf8_lossy(name)
            );
            return Err(());
        }
        nh.rebuild_target_arrays();
    }
    if cram && old_names.len() > 1 {
        let new_names = nh.hrecs_mut().map(|h| h.rg_names()).unwrap_or_default();
        if new_names.len() == old_names.len() && new_names != old_names {
            eprintln!("[cat_check_merge_hdr] ERROR: Same size @RG lists but differing order / contents");
            return Err(());
        }
    }
    Ok(())
}

pub fn cat_main(args: &[Vec<u8>]) -> i32 {
    // SAM_OPT_GLOBAL_OPTIONS('-', '-', '-', 0, '-', '-'): of the global options cat takes --output-fmt-option
    // (CRAM output), --write-index (ignored) and --verbosity; the others are '?', the usage.
    let longs = [
        lo("input-fmt", Required, 2001),
        lo("input-fmt-option", Required, 2002),
        lo("output-fmt", Required, 2003),
        lo("output-fmt-option", Required, 2004),
        lo("reference", Required, 2005),
        lo("threads", Required, 2006),
        lo("write-index", No, 2007),
        lo("verbosity", Required, 1002),
        lo("no-PG", No, 1),
    ];
    let usage = || eprint!("{}", crate::usage::cat());
    let p = match getopt_long(args, "h:o:b:r:p:qf", &longs) {
        Ok(p) => p,
        Err(_) => {
            usage();
            return 1;
        }
    };
    let mut outfn = "-".to_string();
    let mut no_pg = false;
    let mut hfile: Option<Header> = None;
    let mut infns: Vec<String> = Vec::new();
    let mut oo = crate::alnout::OutOpts::default();
    let (mut want_usage, mut ret) = (false, 0);
    // -r, -p, -f and -q: CRAM only (bam_cat ignores them)
    let (mut reg, mut part, mut fast, mut query) = (None::<Vec<u8>>, None::<Vec<u8>>, false, false);
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        let s = String::from_utf8_lossy(&a).into_owned();
        match c {
            c if c == b'o' as i32 => outfn = s,
            1 => no_pg = true,
            c if c == b'h' as i32 => match read_header_file(&s) {
                Ok(h) => hfile = Some(h),
                Err(HdrFileErr::Open(_)) => {
                    eprintln!("[main_cat] ERROR: fail to read the header from '{s}'.");
                    return 1;
                }
                Err(HdrFileErr::Read) => {
                    eprintln!("[main_cat] ERROR: failed to read the header from '{s}'.");
                    return 1;
                }
            },
            c if c == b'b' as i32 => match std::fs::read(&s) {
                Ok(d) => {
                    for l in d.split(|&c| c == b'\n') {
                        if !l.is_empty() {
                            infns.push(String::from_utf8_lossy(l).into_owned());
                        }
                    }
                }
                Err(_) => {
                    eprintln!("samtools cat: Invalid file list \"{s}\"");
                    ret = 1;
                }
            },
            c if c == b'r' as i32 => reg = Some(a.clone()),
            c if c == b'p' as i32 => part = Some(a.clone()),
            c if c == b'f' as i32 => fast = true,
            c if c == b'q' as i32 => query = true,
            1002 => want_usage |= !crate::hts::parse_verbosity(&a),
            2004 => want_usage |= oo.output_fmt_option(&a).is_err(),
            2007 => {}
            _ => want_usage = true,
        }
    }
    infns.extend(p.operands.iter().map(|v| String::from_utf8_lossy(v).into_owned()));
    if infns.is_empty() || want_usage {
        usage();
        return 1;
    }
    if !query && crate::alnout::output_is_input("cat", &outfn, infns.iter().map(String::as_str)) {
        return 1;
    }
    let first = match sam_open(&infns[0]) {
        Ok(x) => x,
        Err(errno) => {
            eprintln!("samtools cat: failed to open file '{}': {}", infns[0], crate::hts::strerror_text(errno));
            return 1;
        }
    };
    let r = match first {
        Opened::Bam(src) => bam_cat(src, &infns, hfile, &outfn, no_pg),
        Opened::Cram(c) if query => {
            drop(c);
            cram_query_ncont(&infns, reg.as_deref())
        }
        Opened::Cram(c) => {
            let f = crate::cram::cat::Filter { reg: reg.as_deref(), part: part.as_deref(), fast };
            cram_cat(*c, &infns, hfile, &outfn, &oo, no_pg, &f)
        }
        Opened::Other => {
            eprintln!("[main_cat] ERROR: input is not BAM or CRAM");
            1
        }
    };
    if r != 0 { r } else { ret }
}

/// bam_cat: the header from the first file (or -h) plus missing @RG lines, then a block-level copy of each input
/// without its EOF block.
fn bam_cat(first: Src, infns: &[String], h: Option<Header>, outfn: &str, no_pg: bool) -> i32 {
    // cat_check_merge_hdr
    let mut new_h: Option<Header> = h;
    let mut inputs = Vec::new();
    let mut first = Some(first);
    for f in infns {
        let src = match first.take() {
            Some(s) => s,
            None => match sam_open(f) {
                Ok(Opened::Bam(s)) => s,
                Ok(_) => {
                    eprintln!("samtools cat: File {f} is of different format!");
                    return 1;
                }
                Err(errno) => {
                    eprintln!("samtools cat: fail to open file '{f}': {}", crate::hts::strerror_text(errno));
                    return 1;
                }
            },
        };
        let mut rd = Bgzf::new(src, 0);
        let Ok(mut old) = Header::read(&mut rd) else {
            eprintln!("[cat_check_merge_hdr] ERROR: header reading for file '{f}' filed.");
            return 1;
        };
        match new_h.as_mut() {
            None => new_h = Some(old),
            Some(nh) => {
                if merge_rg(nh, &mut old, f, false).is_err() {
                    return 1;
                }
            }
        }
        inputs.push((f.clone(), rd));
    }
    let mut nh = new_h.unwrap();
    let mut out = match open_out(Some(outfn)) {
        Ok(w) => w,
        Err(e) => {
            eprintln!("samtools cat: fail to open output file '{outfn}': {e}");
            return 1;
        }
    };
    if !no_pg && nh.add_pg_line(Some(&crate::arg_list())).is_err() {
        return 1;
    }
    let mut hb = Vec::new();
    if nh.write_bam(&mut hb).is_err() || bgzf_blocks(&hb).and_then(|b| out.write_all(&b)).is_err() {
        eprintln!("samtools cat: Couldn't write header");
        return 1;
    }
    for (f, rd) in inputs {
        let Some((rem, mut raw)) = rd.into_remainder_and_raw() else { return 1 };
        if bgzf_blocks(&rem).and_then(|b| out.write_all(&b)).is_err() {
            return 1;
        }
        // bam_cat copies the raw blocks a piece at a time and holds back the last 28 bytes (the EOF block).
        const ES: usize = 28;
        const PIECE: usize = 1 << 20;
        let mut work = vec![0u8; ES + PIECE];
        let (mut held, mut total) = (0usize, 0usize);
        loop {
            let n = match raw.read(&mut work[held..held + PIECE]) {
                Ok(n) => n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(_) => return 1,
            };
            if n == 0 {
                break;
            }
            held += n;
            total += n;
            if held > ES {
                if out.write_all(&work[..held - ES]).is_err() {
                    return 1;
                }
                work.copy_within(held - ES..held, 0);
                held = ES;
            }
        }
        if total < ES {
            // The first raw read was shorter than an EOF block.
            eprintln!("[bam_cat] ERROR: truncated file?: '{f}'.");
            return 1;
        }
        let last = &work[..ES];
        let isize = u32::from_le_bytes([last[24], last[25], last[26], last[27]]);
        if last[0] != 0x1f || last[1] != 0x8b || isize != 0 {
            eprintln!("[bam_cat] WARNING: Unexpected block structure in file '{f}'. Possible output corruption.");
            if out.write_all(last).is_err() {
                return 1;
            }
        }
    }
    if out.write_all(&BGZF_EOF).is_err() || out.flush().is_err() {
        return 1;
    }
    0
}

/// hts_close of cram_cat's inputs: the others (cram_cat's closefiles), then the first (main_cat), each with
/// htslib's warning when its data ended without the EOF container.
fn close_inputs(mut files: Vec<crate::cram::CramReader>) {
    let first = if files.is_empty() { None } else { Some(files.remove(0)) };
    drop(files);
    drop(first);
}

/// A CRAM version string cram_set_option(CRAM_OPT_VERSION) takes: cat sets the inputs' version over it.
fn cram_version_ok(v: &[u8]) -> bool {
    match crate::cram::writer::CramOpts::from_options(&[(b"version".to_vec(), v.to_vec())], None) {
        Ok(_) => true,
        Err(m) => !m.starts_with("[E::"),
    }
}

/// samtools cat -q (cram_query_ncont): for each input, its name, number of containers, first and last container
/// (of REG with -r) on stdout; the first failure ends it with samtools' message.
fn cram_query_ncont(infns: &[String], reg: Option<&[u8]>) -> i32 {
    use std::io::Write;
    for f in infns {
        let mut c = match sam_open(f) {
            Ok(Opened::Cram(c)) => *c,
            Ok(_) => return 1,
            Err(errno) => {
                eprintln!("samtools cat: Couldn't open file {f}: {}", crate::hts::strerror_text(errno));
                return 1;
            }
        };
        match c.cat_query(f, reg) {
            Ok(line) => {
                let _ = std::io::stdout().lock().write_all(line.as_bytes());
            }
            Err(()) => return 1,
        }
    }
    0
}

/// cram_cat: the inputs' versions must agree and their headers merge (cat_check_merge_hdr); the output, opened as
/// sam_open_format(out, "wc1") with the output options and set to the inputs' version, gets the merged header (with
/// @PG unless --no-PG) and each input's containers as CramReader::cat_copy copies them (CramReader::cat_filtered
/// with -r or -p), then the EOF container.
fn cram_cat(
    first: crate::cram::CramReader,
    infns: &[String],
    h: Option<Header>,
    outfn: &str,
    oo: &crate::alnout::OutOpts,
    no_pg: bool,
    f: &crate::cram::cat::Filter,
) -> i32 {
    let mut files = vec![first];
    let r = cram_cat_files(&mut files, infns, h, outfn, oo, no_pg, f);
    close_inputs(files);
    r
}

fn cram_cat_files(
    files: &mut Vec<crate::cram::CramReader>,
    infns: &[String],
    h: Option<Header>,
    outfn: &str,
    oo: &crate::alnout::OutOpts,
    no_pg: bool,
    filt: &crate::cram::cat::Filter,
) -> i32 {
    use crate::cram::cat::CatErr;
    use crate::cram::writer::{CramOpts, CramWriter, strerror};
    // cat_check_merge_hdr
    let mut new_h = h;
    let (mut vmaj, mut vmin) = (-1i32, -1i32);
    for (i, f) in infns.iter().enumerate() {
        if i > 0 {
            match sam_open(f) {
                Ok(Opened::Cram(c)) => files.push(*c),
                Ok(_) => {
                    eprintln!("samtools cat: File {f} is of different format!");
                    return 1;
                }
                Err(errno) => {
                    eprintln!("samtools cat: fail to open file '{f}': {}", crate::hts::strerror_text(errno));
                    return 1;
                }
            }
        }
        let c = files.last().unwrap();
        let (maj, min) = (c.major as i32, c.minor as i32);
        if (vmaj != -1 && vmaj != maj) || (vmin != -1 && vmin != min) {
            eprintln!("[cat_check_merge_hdr] ERROR: input files have differing version numbers.");
            return 1;
        }
        (vmaj, vmin) = (maj, min);
        let mut old = c.header();
        match new_h.as_mut() {
            None => new_h = Some(old),
            Some(nh) => {
                if merge_rg(nh, &mut old, f, true).is_err() {
                    return 1;
                }
            }
        }
    }
    let mut nh = new_h.unwrap();

    // sam_open_format(outcram, "wc1", &ga->out): level 1 unless an option sets another; the version the inputs have
    // replaces any version= given (only a malformed one fails).
    let list: Vec<(Vec<u8>, Vec<u8>)> = oo.list.iter().filter(|(k, v)| !(k == b"version" && cram_version_ok(v))).cloned().collect();
    let opts = CramOpts::from_options(&list, Some(1));
    if let Err(m) = &opts
        && !m.starts_with("[E::")
    {
        eprintln!("samtools cat: {m}");
        return 1;
    }
    // hopen creates the file before the options are applied (a bad one leaves it empty)
    let w = match open_out(Some(outfn)) {
        Ok(w) => w,
        Err(e) => {
            let m = strerror(&e);
            hts_err!("[E::hts_open_format] Failed to open file \"{outfn}\" : {m}");
            eprintln!("samtools cat: fail to open output file '{outfn}': {m}");
            return 1;
        }
    };
    let (mut co, opt_ref) = match opts {
        Ok(x) => x,
        Err(m) => {
            eprintln!("{m}");
            eprintln!("[E::hts_open_format] Failed to open file \"{outfn}\" : Invalid argument");
            eprintln!("samtools cat: fail to open output file '{outfn}': Invalid argument");
            return 1;
        }
    };
    if let Some(rf) = opt_ref.as_ref()
        && CramWriter::check_reference(rf).is_err()
    {
        eprintln!("[E::hts_open_format] Failed to open file \"{outfn}\" : Invalid argument");
        eprintln!("samtools cat: fail to open output file '{outfn}': Invalid argument");
        return 1;
    }
    co.set_version(vmaj, vmin);
    let mut cw = CramWriter::new(w, outfn, co);
    // cram_cat's closefiles: the output closed (its EOF container written) whatever happened, its result unused.
    let fail = |mut cw: CramWriter| {
        let _ = cw.close();
        1
    };
    if !no_pg && nh.add_pg_line(Some(&crate::arg_list())).is_err() {
        return fail(cw);
    }
    if cw.write_header(&nh, opt_ref.as_deref()).is_err() {
        eprintln!("samtools cat: Couldn't write header");
        return fail(cw);
    }
    for (c, f) in files.iter_mut().zip(infns) {
        // The RG renumbering an input with one @RG needs: its index in the output header.
        let mut old = c.header();
        let new_rg = match old.hrecs_mut() {
            Ok(oh) if oh.count_lines(b"RG") == 1 => {
                let name = oh.rg_names().swap_remove(0);
                match nh.hrecs_mut().ok().and_then(|h| h.rg_index(&name)) {
                    Some(i) => i as i32,
                    None => {
                        eprintln!("samtools cat: fail to find @RG line '{}' in the new header", String::from_utf8_lossy(&name));
                        return fail(cw);
                    }
                }
            }
            _ => 0,
        };
        let r = if filt.reg.is_some() || filt.part.is_some() {
            c.cat_filtered(f, &mut old, new_rg, filt, &mut cw)
        } else {
            c.cat_copy(new_rg, &mut |b| cw.write_raw(b))
        };
        match r {
            Ok(()) => {}
            Err(CatErr::Rg) => {
                eprintln!("samtools cat: Cannot change RG number\n");
                return fail(cw);
            }
            Err(CatErr::Fail) => return fail(cw),
            // -p past the containers: nothing to do, success, the inputs after this one not read
            Err(CatErr::Done) => {
                let _ = cw.close();
                return 0;
            }
        }
    }
    let _ = cw.close();
    0
}

pub fn reheader_main(args: &[Vec<u8>]) -> i32 {
    let longs = [lo("help", No, b'h' as i32), lo("in-place", No, b'i' as i32), lo("no-PG", No, b'P' as i32), lo("command", Required, b'c' as i32)];
    let usage = || eprint!("{}", crate::usage::REHEADER);
    let p = match getopt_long(args, "hiPc:", &longs) {
        Ok(p) => p,
        Err(_) => {
            eprintln!("Invalid option '?'");
            usage();
            return 1;
        }
    };
    let (mut inplace, mut no_pg) = (false, false);
    for (c, _) in &p.opts {
        match *c as u8 {
            b'P' => no_pg = true,
            b'i' => inplace = true,
            b'h' => return crate::usage::print(crate::usage::REHEADER, true, 0),
            _ => {
                eprintln!("samtools reheader: -c is not supported by this port");
                return 1;
            }
        }
    }
    if p.operands.len() != 2 {
        usage();
        return 1;
    }
    let hpath = String::from_utf8_lossy(&p.operands[0]).into_owned();
    let inpath = String::from_utf8_lossy(&p.operands[1]).into_owned();
    let mut h = match read_header_file(&hpath) {
        Ok(h) => h,
        Err(HdrFileErr::Open(errno)) => {
            eprintln!("samtools reheader: fail to read the header from '{hpath}': {}", crate::hts::strerror_text(errno));
            return 1;
        }
        Err(HdrFileErr::Read) => {
            // bam_reheader.c names argv[1] here, which is the first option when there is one.
            eprintln!("[main_reheader] failed to read the header for '{}'.", String::from_utf8_lossy(&args[1]));
            return 1;
        }
    };
    let fmt = match detect_path(&inpath) {
        Ok((f, _)) => f,
        Err(e) => {
            eprintln!("samtools reheader: fail to open file '{inpath}': {e}");
            return 1;
        }
    };
    if fmt == Format::Cram {
        eprintln!("samtools reheader: CRAM input is not supported by this port");
        return 1;
    }
    if fmt != Format::Bam {
        eprintln!("samtools reheader: input file '{inpath}' must be BAM or CRAM");
        return 1;
    }
    if inplace {
        eprintln!("samtools reheader: cannot reheader BAM '{inpath}' in-place");
        return 1;
    }
    let Ok(src) = open_src(&inpath) else { return 1 };
    let mut rd = Bgzf::new(src, 0);
    if Header::read(&mut rd).is_err() {
        eprintln!("Couldn't read header");
        return 1;
    }
    let mut out = match open_out(None) {
        Ok(w) => w,
        Err(_) => return 1,
    };
    if !no_pg && h.add_pg_line(Some(&crate::arg_list())).is_err() {
        return 1;
    }
    let mut hb = Vec::new();
    if h.write_bam(&mut hb).is_err() || bgzf_blocks(&hb).and_then(|b| out.write_all(&b)).is_err() {
        eprintln!("samtools reheader: Couldn't write header");
        return 1;
    }
    let Some((rem, mut raw)) = rd.into_remainder_and_raw() else { return 1 };
    if bgzf_blocks(&rem).and_then(|b| out.write_all(&b)).is_err() {
        return 1;
    }
    let mut buf = vec![0u8; 1 << 16];
    loop {
        match raw.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => {
                if out.write_all(&buf[..n]).is_err() {
                    eprintln!("samtools reheader: Error writing to output file");
                    return 1;
                }
            }
            Err(_) => {
                eprintln!("[bam_reheader] Error reading input file");
                return 1;
            }
        }
    }
    if out.write_all(&BGZF_EOF).is_err() || out.flush().is_err() {
        return 1;
    }
    0
}

#[cfg(test)]
mod tests {
    /// An output that is also an input is refused before it is opened, whatever name it goes by, and the input keeps
    /// its bytes; sort, which reads everything first, still sorts a file in place.
    #[test]
    fn output_that_is_an_input_is_refused() {
        type Main = fn(&[Vec<u8>]) -> i32;
        let run = |main: Main, a: &[&str]| main(&a.iter().map(|s| s.as_bytes().to_vec()).collect::<Vec<_>>());
        let d = std::env::temp_dir().join(format!("samtools-rs-inout-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:100\nr\t0\tc\t1\t10\t4M\t*\t0\t0\tACGT\tIIII\n";
        std::fs::write(p("a.sam"), sam).unwrap();
        std::fs::write(p("a.fq"), "@r\nACGT\n+\nIIII\n").unwrap();
        let (x, link, hard, other) = (p("x.bam"), p("link.bam"), p("hard.bam"), p("other.bam"));
        for f in [&x, &other] {
            assert_eq!(run(crate::view::main, &["view", "-b", "--no-PG", "-o", f, &p("a.sam")]), 0);
        }
        std::os::unix::fs::symlink(&x, &link).unwrap();
        std::fs::hard_link(&x, &hard).unwrap();
        let bytes = std::fs::read(&x).unwrap();
        let idx = format!("{x}##idx##{}", p("x.csi"));
        for o in [&x, &link, &hard, &idx] {
            let cases: [(Main, Vec<&str>); 9] = [
                (super::cat_main, vec!["cat", "-o", o, &other, &x]),
                (crate::sort::merge_main, vec!["merge", "-f", "-o", o, &x, &other]),
                (crate::sort::merge_main, vec!["merge", "-f", o, &other, &x]),
                (crate::view::main, vec!["view", "-b", "-o", o, &x]),
                (crate::collate::collate_main, vec!["collate", "-o", o, &x]),
                (crate::fixmate::fixmate_main, vec!["fixmate", &x, o]),
                (crate::markdup::markdup_main, vec!["markdup", &x, o]),
                (crate::markdup::markdup_main, vec!["markdup", "--rs-also-output", o, &x, "/dev/null"]),
                (crate::fastq::fastq_main, vec!["fastq", "-0", o, &x]),
            ];
            for (main, a) in cases {
                assert_eq!(run(main, &a), 1, "{a:?}");
                assert_eq!(std::fs::read(&x).unwrap(), bytes, "{a:?}");
            }
        }
        assert_eq!(run(crate::collate::collate_main, &["collate", &x, &p("x")]), 1, "PREFIX.bam is the input");
        assert_eq!(run(crate::import::import_main, &["import", "-0", &p("a.fq"), "-o", &p("a.fq")]), 1);
        assert_eq!(std::fs::read(&x).unwrap(), bytes);
        assert_eq!(std::fs::read(p("a.fq")).unwrap(), b"@r\nACGT\n+\nIIII\n");
        assert_eq!(run(super::cat_main, &["cat", "-o", &p("new.bam"), &x, &x]), 0, "an input twice is no output");
        assert_eq!(run(crate::sort::sort_main, &["sort", "--no-PG", "-o", &x, &x]), 0);
        std::fs::remove_dir_all(&d).unwrap();
    }
}
