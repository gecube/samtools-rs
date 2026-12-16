//! samtools cat (bam_cat.c: header from the first file plus missing @RG lines, then a block-level
//! copy of each input without its EOF block) and reheader (bam_reheader.c: new header, then the
//! input's blocks as they are); the SAM-text header reader (sam_hdr_build_from_sam_file).

use std::io::{Read, Write};

use crate::bam::Header;
use crate::getopt::{getopt_long, lo, HasArg::*};
use crate::hrecs::Hrecs;
use crate::hts::{BGZF_EOF, Bgzf, Format, Src, detect_path, open_src};
use crate::out::open_out;

/// BGZF-compresses `data` into blocks (default level), without an EOF block.
fn bgzf_blocks(data: &[u8]) -> Vec<u8> {
    if data.is_empty() {
        return Vec::new();
    }
    let mut w = noodles_bgzf::io::Writer::new(Vec::new());
    let _ = w.write_all(data);
    let _ = w.flush();
    w.into_inner()
}

/// sam_hdr_read on a path: BAM header (sanitised) or SAM text header lines.
pub fn read_header_file(path: &str) -> Result<Header, ()> {
    match detect_path(path) {
        Ok((Format::Bam, _)) => {
            let src = open_src(path).map_err(|_| ())?;
            Header::read(&mut Bgzf::new(src, 0)).map_err(|_| ())
        }
        Ok((Format::Cram, _)) => {
            let src = open_src(path).map_err(|_| ())?;
            crate::cram::CramReader::open(src, path).map(|c| c.header()).map_err(|_| ())
        }
        Ok(_) => {
            let data = std::fs::read(path).map_err(|_| ())?;
            if data.first().is_some_and(|&c| c == 0x1f) {
                return Err(());
            }
            sam_text_header(&data)
        }
        Err(_) => Err(()),
    }
}

/// sam_hdr_build_from_sam_file (no reference fai).
pub fn sam_text_header(data: &[u8]) -> Result<Header, ()> {
    let mut hr = Hrecs::new();
    let mut text = Vec::new();
    let mut lines = Vec::new();
    let mut pos = 0;
    while pos < data.len() {
        let e = data[pos..].iter().position(|&c| c == b'\n').map(|x| pos + x).unwrap_or(data.len());
        let mut line = data[pos..e].to_vec();
        pos = e + 1;
        if line.len() > 1 && line.last() == Some(&b'\r') {
            line.pop();
        }
        lines.push(line);
    }
    let mut parsed = Vec::new();
    let loud = crate::hts::log_enabled(1);
    for (lno, mut line) in lines.into_iter().enumerate() {
        if line.first() != Some(&b'@') {
            break;
        }
        if line.len() < 3 || !line[1].is_ascii_alphabetic() || !line[2].is_ascii_alphabetic() {
            // sam_hrecs_error: the line quoted up to MAX_ERROR_QUOTE (320) bytes.
            if loud {
                let q = &line[..line.len().min(320)];
                hts_err!(
                    "[E::sam_hrecs_error] Header line does not have a two character key at line {}: \"{}\"",
                    lno + 1,
                    String::from_utf8_lossy(q)
                );
            }
            return Err(());
        }
        if line.len() == 3 && &line[..3] == b"@CO" {
            line.push(b'\t');
        }
        let valid = line.len() >= 4
            && line[3] == b'\t'
            && matches!(&line[1..3], b"HD" | b"SQ" | b"RG" | b"PG" | b"CO");
        if !valid {
            if loud {
                hts_err!("[E::sam_hdr_build_from_sam_file] Invalid header line: must start with @HD/@SQ/@RG/@PG/@CO");
                warn_if_known_stderr(&line);
            }
            return Err(());
        }
        parsed.push(line.clone());
        text.extend_from_slice(&line);
        text.push(b'\n');
    }
    // Parsing the lines one at a time and then updating the hashes is what parse_lines does with
    // the whole text, so reuse it.
    if !text.is_empty() {
        hr.parse_lines(&text)?;
    }
    let mut h = Header::empty();
    h.text = text;
    h.hrecs = Some(hr);
    let hr = h.hrecs.as_mut().unwrap();
    hr.refs_changed = if hr.nref() > 0 { 0 } else { -1 };
    h.rebuild_target_arrays();
    let _ = parsed;
    Ok(h)
}

/// htslib's warn_if_known_stderr: an aligner's progress messages captured as the header.
fn warn_if_known_stderr(line: &[u8]) {
    let has = |n: &[u8]| line.windows(n.len()).any(|w| w == n);
    let (tool, hint) = if has(b"M::bwa_idx_load_from_disk") {
        ("bwa", "Use `bwa mem -o file.sam ...` or `bwa sampe -f file.sam ...` instead of `bwa ... > file.sam`")
    } else if has(b"M::mem_pestat") {
        ("bwa", "Use `bwa mem -o file.sam ...` instead of `bwa mem ... > file.sam`")
    } else if has(b"loaded/built the index") {
        ("minimap2", "Use `minimap2 -o file.sam ...` instead of `minimap2 ... > file.sam`")
    } else {
        return;
    };
    crate::hts::hts_log_warning("known_stderr", &format!("SAM file corrupted by embedded {tool} error/log message"));
    crate::hts::hts_log_warning("known_stderr", hint);
}

/// The format of a cat input; "-" (stdin) is detected from its first bytes, read into the source kept in `stdin`
/// for the read that follows (once: a second "-" reads what is left).
fn cat_detect(f: &str, stdin: &mut Option<Src>) -> std::io::Result<Format> {
    if f != "-" {
        return detect_path(f).map(|(k, _)| k);
    }
    if stdin.is_some() {
        return Ok(Format::Bam);
    }
    let (kind, _, src) = crate::textin::open_detect(f)?;
    *stdin = Some(src);
    Ok(match kind {
        crate::textin::Kind::Bam => Format::Bam,
        crate::textin::Kind::Cram => Format::Cram,
        crate::textin::Kind::Empty => Format::Empty,
        _ => Format::Other,
    })
}

pub fn cat_main(args: &[Vec<u8>]) -> i32 {
    // SAM_OPT_GLOBAL_OPTIONS as bam_cat.c lists them (for getopt's messages); the port takes --verbosity of them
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
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        let s = String::from_utf8_lossy(&a).into_owned();
        match c {
            c if c == b'o' as i32 => outfn = s,
            1 => no_pg = true,
            c if c == b'h' as i32 => match read_header_file(&s) {
                Ok(h) => hfile = Some(h),
                Err(_) => {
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
                    return 1;
                }
            },
            1002 => {
                if !crate::hts::parse_verbosity(&a) {
                    usage();
                    return 1;
                }
            }
            2001..=2007 => {
                eprintln!("samtools cat: option not supported by this port");
                return 1;
            }
            _ => {
                eprintln!("samtools cat: CRAM options are not supported by this port");
                return 1;
            }
        }
    }
    infns.extend(p.operands.iter().map(|v| String::from_utf8_lossy(v).into_owned()));
    if infns.is_empty() {
        usage();
        return 1;
    }
    // "-" is stdin: detected from its first bytes, which stay buffered for the read that follows.
    let mut stdin_src: Option<Src> = None;
    match cat_detect(&infns[0], &mut stdin_src).map(|k| (k, ())) {
        Ok((Format::Bam, _)) => {}
        Ok((Format::Cram, _)) => {
            eprintln!("samtools cat: CRAM input is not supported by this port");
            return 1;
        }
        Ok(_) => {
            eprintln!("[main_cat] ERROR: input is not BAM or CRAM");
            return 1;
        }
        Err(e) => {
            eprintln!("samtools cat: failed to open file '{}': {e}", infns[0]);
            return 1;
        }
    }
    // cat_check_merge_hdr
    let mut new_h: Option<Header> = hfile;
    let mut inputs = Vec::new();
    for f in &infns {
        if !matches!(cat_detect(f, &mut stdin_src), Ok(Format::Bam)) {
            eprintln!("samtools cat: File {f} is of different format!");
            return 1;
        }
        let src = match stdin_src.take() {
            Some(src) if f == "-" => Ok(src),
            other => {
                stdin_src = other;
                open_src(f)
            }
        };
        let Ok(src) = src else {
            eprintln!("samtools cat: fail to open file '{f}'");
            return 1;
        };
        let mut rd = Bgzf::new(src, 0);
        let Ok(mut old) = Header::read(&mut rd) else {
            eprintln!("[cat_check_merge_hdr] ERROR: header reading for file '{f}' filed.");
            return 1;
        };
        match new_h.as_mut() {
            None => new_h = Some(old),
            Some(nh) => {
                if let Ok(ohr) = old.hrecs_mut() {
                    let n = ohr.count_lines(b"RG");
                    for ki in 0..n {
                        let Some(line) = ohr.find_type_pos(b"RG", ki) else { continue };
                        let name = ohr.tag_value(line, b"ID").unwrap_or_default();
                        let text = ohr.line_text(line);
                        match nh.hrecs_mut() {
                            Ok(nhr) => {
                                if nhr.find_type_id(b"RG", Some(b"ID"), &name).is_none() {
                                    if nhr.parse_lines(&text).is_err() {
                                        eprintln!("[cat_check_merge_hdr] ERROR: failed to add @RG line from file '{f}'");
                                        return 1;
                                    }
                                    nh.rebuild_target_arrays();
                                }
                            }
                            Err(_) => {}
                        }
                    }
                }
            }
        }
        inputs.push((f.clone(), rd));
    }
    let mut nh = new_h.unwrap();
    let mut out = match open_out(Some(&outfn)) {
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
    if nh.write_bam(&mut hb).is_err() || out.write_all(&bgzf_blocks(&hb)).is_err() {
        eprintln!("samtools cat: Couldn't write header");
        return 1;
    }
    for (f, rd) in inputs {
        let Some((rem, mut raw)) = rd.into_remainder_and_raw() else { return 1 };
        if out.write_all(&bgzf_blocks(&rem)).is_err() {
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
        Err(_) => {
            eprintln!("[main_reheader] failed to read the header for '{hpath}'.");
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
    if h.write_bam(&mut hb).is_err() || out.write_all(&bgzf_blocks(&hb)).is_err() {
        eprintln!("samtools reheader: Couldn't write header");
        return 1;
    }
    let Some((rem, mut raw)) = rd.into_remainder_and_raw() else { return 1 };
    if out.write_all(&bgzf_blocks(&rem)).is_err() {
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
