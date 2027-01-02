//! samtools fixmate (bam_mate.c): mate fields, TLEN, MC/MQ/ms/ct tags and the record sanitizer.

use crate::alnout::{AlnOut, OutOpts, ext_is_bam, global_longs, parse_out_fmt};
use crate::bam::Record;
use crate::getopt::{HasArg::*, getopt_long, lo, parse_int};
use crate::samin::AlnIn;
use crate::fixmate_core::*;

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
    let mut filter: Option<Vec<u8>> = None;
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
            2002 => match crate::alnout::input_fmt_option("fixmate", &a, &mut reference, &mut filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => {
                    usage();
                    return 1;
                }
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            },
            2005 => reference = Some(String::from_utf8_lossy(&a).into_owned()),
            2008 if !crate::hts::parse_verbosity(&a) => {
                usage();
                return 1;
            }
            2007 | 2008 | 2004 => {}
            // --input-fmt too: '-' in SAM_OPT_GLOBAL_OPTIONS, getopt_long's '?'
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
    if crate::alnout::output_is_input("fixmate", &fn_out, [fn_in.as_str()]) {
        return 1;
    }
    let mut rd = match AlnIn::open_ref(&fn_in, nthreads, reference.as_deref()) {
        Ok(r) => r,
        Err(crate::samin::OpenErr::Io(e)) => {
            eprintln!("samtools fixmate: cannot open input file: {}", crate::hts::strerror_text(e.raw_os_error().unwrap_or(2)));
            return 1;
        }
    };
    rd.set_filter(filter.as_deref());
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
    let mut m = Mating::new(ppcheck, add_ct, mate_score, remove);
    let mut emit = |b: &Record| out.write(&h, b);
    let read_fail = || {
        eprintln!("samtools fixmate: Couldn't read from input file");
        1
    };
    let write_fail = || {
        eprintln!("samtools fixmate: Couldn't write to output file");
        1
    };
    loop {
        let mut b = m.spare();
        match rd.read(&h, &mut b) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => return read_fail(),
        }
        if sanitize(&h, &mut b, sflags).is_err() {
            return read_fail();
        }
        if m.push(b, &mut emit).is_err() {
            return write_fail();
        }
    }
    if m.flush(&mut emit).is_err() {
        return write_fail();
    }
    0
}
