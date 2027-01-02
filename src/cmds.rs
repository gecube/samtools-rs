//! flagstat (bam_stat.c), idxstats and index (bam_index.c, sam.c sam_index), quickcheck
//! (bam_quickcheck.c), for BAM and CRAM.

use std::io::Write;

use crate::bam::*;
use crate::getopt::{HasArg::*, getopt_long, lo, parse_int};
use crate::hts::{Bgzf, open_src};
use crate::idxload::Index;
use crate::index::{IdxBuilder, PushErr};
use crate::out::open_out;
use crate::textin::Kind;
use crate::view::{Rd, open_bam_or_cram};

fn arg_str(v: &[u8]) -> String {
    String::from_utf8_lossy(v).into_owned()
}

fn threads_arg(a: &[u8]) -> Option<usize> {
    parse_int(a).filter(|v| i32::try_from(*v).is_ok()).map(|v| v.max(0) as usize)
}

#[derive(Default)]
struct FlagStat {
    n_reads: [i64; 2],
    n_mapped: [i64; 2],
    n_pair_all: [i64; 2],
    n_pair_map: [i64; 2],
    n_pair_good: [i64; 2],
    n_sgltn: [i64; 2],
    n_read1: [i64; 2],
    n_read2: [i64; 2],
    n_dup: [i64; 2],
    n_diffchr: [i64; 2],
    n_diffhigh: [i64; 2],
    n_secondary: [i64; 2],
    n_supp: [i64; 2],
    n_primary: [i64; 2],
    n_pmapped: [i64; 2],
    n_pdup: [i64; 2],
}

impl FlagStat {
    #[inline]
    fn add(&mut self, c: &Record) {
        let f = c.flag;
        let w = (f & BAM_FQCFAIL != 0) as usize;
        self.n_reads[w] += 1;
        if f & BAM_FSECONDARY != 0 {
            self.n_secondary[w] += 1;
        } else if f & BAM_FSUPPLEMENTARY != 0 {
            self.n_supp[w] += 1;
        } else {
            self.n_primary[w] += 1;
            if f & BAM_FPAIRED != 0 {
                self.n_pair_all[w] += 1;
                if f & BAM_FPROPER_PAIR != 0 && f & BAM_FUNMAP == 0 {
                    self.n_pair_good[w] += 1;
                }
                if f & BAM_FREAD1 != 0 {
                    self.n_read1[w] += 1;
                }
                if f & BAM_FREAD2 != 0 {
                    self.n_read2[w] += 1;
                }
                if f & BAM_FMUNMAP != 0 && f & BAM_FUNMAP == 0 {
                    self.n_sgltn[w] += 1;
                }
                if f & BAM_FUNMAP == 0 && f & BAM_FMUNMAP == 0 {
                    self.n_pair_map[w] += 1;
                    if c.mtid != c.tid {
                        self.n_diffchr[w] += 1;
                        if c.qual >= 5 {
                            self.n_diffhigh[w] += 1;
                        }
                    }
                }
            }
            if f & BAM_FUNMAP == 0 {
                self.n_pmapped[w] += 1;
            }
            if f & BAM_FDUP != 0 {
                self.n_pdup[w] += 1;
            }
        }
        if f & BAM_FUNMAP == 0 {
            self.n_mapped[w] += 1;
        }
        if f & BAM_FDUP != 0 {
            self.n_dup[w] += 1;
        }
    }
}

/// percent(): sprintf("%.2f%%", (float)n / total * 100.0)
fn percent(n: i64, total: i64) -> String {
    if total != 0 {
        let v = (n as f32 / total as f32) as f64 * 100.0;
        format!("{}%", crate::numfmt::fmt_2f(v))
    } else {
        "N/A".to_string()
    }
}

pub fn flagstat(args: &[Vec<u8>]) -> i32 {
    let longs = [
        // SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', '-', '-', '@')
        lo("input-fmt", Required, b'?' as i32),
        lo("input-fmt-option", Required, 1002),
        lo("output-fmt", Required, b'O' as i32),
        lo("output-fmt-option", Required, b'?' as i32),
        lo("reference", Required, b'?' as i32),
        lo("threads", Required, b'@' as i32),
        lo("write-index", No, 1003),
        lo("verbosity", Required, 1001),
    ];
    let p = match getopt_long(args, "@:O:", &longs) {
        Ok(p) => p,
        Err(_) => return crate::usage::print(&crate::usage::flagstat(), false, 1),
    };
    let mut nthreads = 0;
    let mut fmt = b"default".to_vec();
    let (mut reference, mut filter) = (None, None);
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        if c == b'@' as i32 {
            match threads_arg(&a) {
                Some(n) => nthreads = n,
                None => {
                    eprintln!("Invalid threads value.");
                    return 1;
                }
            }
        } else if c == b'O' as i32 {
            fmt = a;
        } else if c == 1002 {
            match crate::alnout::input_fmt_option("flagstat", &a, &mut reference, &mut filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => return crate::usage::print(&crate::usage::flagstat(), false, 1),
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            }
        } else if c == b'?' as i32 || c == 1001 && !crate::hts::parse_verbosity(&a) {
            return crate::usage::print(&crate::usage::flagstat(), false, 1);
        }
    }
    if p.operands.len() != 1 {
        // no file: the usage on stdout and success, as usage_exit(stdout, EXIT_SUCCESS)
        let none = p.operands.is_empty();
        return crate::usage::print(&crate::usage::flagstat(), none, if none { 0 } else { 1 });
    }
    let fname = arg_str(&p.operands[0]);
    let (mut rd, h) = match open_bam_or_cram(&fname, nthreads, reference.as_deref()) {
        Ok(x) => x,
        Err((2, _)) => {
            let e = crate::hts::strerror_text(crate::hts::bad_reference(&fname));
            eprintln!("samtools flagstat: Cannot open input file \"{fname}\": {e}");
            return 1;
        }
        Err((0, e)) => {
            eprintln!("samtools flagstat: Cannot open input file \"{fname}\": {e}");
            return 1;
        }
        Err(_) => {
            eprintln!("Failed to read header for \"{fname}\"");
            return 1;
        }
    };
    rd.set_filter(filter.as_deref());
    if let Rd::Cram(c) = &mut rd {
        // hts_set_threads (CRAM_OPT_NTHREADS), then the required fields.
        if nthreads > 0 {
            c.set_threads(nthreads, crate::cram::qsize_nthreads(nthreads));
        }
        c.set_required_fields(crate::cram::SAM_FLAG | crate::cram::SAM_MAPQ | crate::cram::SAM_RNEXT);
        c.decode_md = 0;
    }
    let mut s = FlagStat::default();
    let mut b = Record::default();
    loop {
        match rd.read(&h, &mut b) {
            Ok(true) => s.add(&b),
            Ok(false) => break,
            Err(_) => {
                eprintln!("samtools flagstat: error reading from \"{fname}\"");
                return 1;
            }
        }
    }
    let mut o = String::new();
    use std::fmt::Write as _;
    let pr = |o: &mut String, a: [i64; 2], what: &str| {
        let _ = writeln!(o, "{} + {} {}", a[0], a[1], what);
    };
    match fmt.as_slice() {
        b"json" | b"JSON" => {
            let pj = |n: i64, t: i64| if t != 0 { crate::numfmt::fmt_2f((n as f32 / t as f32) as f64 * 100.0) } else { "null".into() };
            let sec = |o: &mut String, w: usize, name: &str, last: bool| {
                let _ = write!(
                    o,
                    " \"{name}\": {{ \n  \"total\": {}, \n  \"primary\": {}, \n  \"secondary\": {}, \n  \"supplementary\": {}, \n  \"duplicates\": {}, \n  \"primary duplicates\": {}, \n  \"mapped\": {}, \n  \"mapped %\": {}, \n  \"primary mapped\": {}, \n  \"primary mapped %\": {}, \n  \"paired in sequencing\": {}, \n  \"read1\": {}, \n  \"read2\": {}, \n  \"properly paired\": {}, \n  \"properly paired %\": {}, \n  \"with itself and mate mapped\": {}, \n  \"singletons\": {}, \n  \"singletons %\": {}, \n  \"with mate mapped to a different chr\": {}, \n  \"with mate mapped to a different chr (mapQ >= 5)\": {} \n }}{}",
                    s.n_reads[w],
                    s.n_primary[w],
                    s.n_secondary[w],
                    s.n_supp[w],
                    s.n_dup[w],
                    s.n_pdup[w],
                    s.n_mapped[w],
                    pj(s.n_mapped[w], s.n_reads[w]),
                    s.n_pmapped[w],
                    pj(s.n_pmapped[w], s.n_primary[w]),
                    s.n_pair_all[w],
                    s.n_read1[w],
                    s.n_read2[w],
                    s.n_pair_good[w],
                    pj(s.n_pair_good[w], s.n_pair_all[w]),
                    s.n_pair_map[w],
                    s.n_sgltn[w],
                    pj(s.n_sgltn[w], s.n_pair_all[w]),
                    s.n_diffchr[w],
                    s.n_diffhigh[w],
                    if last { "\n" } else { "," }
                );
            };
            o.push_str("{\n");
            sec(&mut o, 0, "QC-passed reads", false);
            o.push('\n');
            sec(&mut o, 1, "QC-failed reads", true);
            o.push_str("}\n");
        }
        b"tsv" | b"TSV" => {
            let t = |o: &mut String, a: [i64; 2], what: &str| {
                let _ = writeln!(o, "{}\t{}\t{}", a[0], a[1], what);
            };
            let tp = |o: &mut String, n: [i64; 2], d: [i64; 2], what: &str| {
                let _ = writeln!(o, "{}\t{}\t{}", percent(n[0], d[0]), percent(n[1], d[1]), what);
            };
            t(&mut o, s.n_reads, "total (QC-passed reads + QC-failed reads)");
            t(&mut o, s.n_primary, "primary");
            t(&mut o, s.n_secondary, "secondary");
            t(&mut o, s.n_supp, "supplementary");
            t(&mut o, s.n_dup, "duplicates");
            t(&mut o, s.n_pdup, "primary duplicates");
            t(&mut o, s.n_mapped, "mapped");
            tp(&mut o, s.n_mapped, s.n_reads, "mapped %");
            t(&mut o, s.n_pmapped, "primary mapped");
            tp(&mut o, s.n_pmapped, s.n_primary, "primary mapped %");
            t(&mut o, s.n_pair_all, "paired in sequencing");
            t(&mut o, s.n_read1, "read1");
            t(&mut o, s.n_read2, "read2");
            t(&mut o, s.n_pair_good, "properly paired");
            tp(&mut o, s.n_pair_good, s.n_pair_all, "properly paired %");
            t(&mut o, s.n_pair_map, "with itself and mate mapped");
            t(&mut o, s.n_sgltn, "singletons");
            tp(&mut o, s.n_sgltn, s.n_pair_all, "singletons %");
            t(&mut o, s.n_diffchr, "with mate mapped to a different chr");
            t(&mut o, s.n_diffhigh, "with mate mapped to a different chr (mapQ>=5)");
        }
        _ => {
            let pp = |o: &mut String, n: [i64; 2], d: [i64; 2], what: &str| {
                let _ = writeln!(o, "{} + {} {} ({} : {})", n[0], n[1], what, percent(n[0], d[0]), percent(n[1], d[1]));
            };
            pr(&mut o, s.n_reads, "in total (QC-passed reads + QC-failed reads)");
            pr(&mut o, s.n_primary, "primary");
            pr(&mut o, s.n_secondary, "secondary");
            pr(&mut o, s.n_supp, "supplementary");
            pr(&mut o, s.n_dup, "duplicates");
            pr(&mut o, s.n_pdup, "primary duplicates");
            pp(&mut o, s.n_mapped, s.n_reads, "mapped");
            pp(&mut o, s.n_pmapped, s.n_primary, "primary mapped");
            pr(&mut o, s.n_pair_all, "paired in sequencing");
            pr(&mut o, s.n_read1, "read1");
            pr(&mut o, s.n_read2, "read2");
            pp(&mut o, s.n_pair_good, s.n_pair_all, "properly paired");
            pr(&mut o, s.n_pair_map, "with itself and mate mapped");
            pp(&mut o, s.n_sgltn, s.n_pair_all, "singletons");
            pr(&mut o, s.n_diffchr, "with mate mapped to a different chr");
            pr(&mut o, s.n_diffhigh, "with mate mapped to a different chr (mapQ>=5)");
        }
    }
    let mut w = open_out(None).unwrap();
    if w.write_all(o.as_bytes()).and_then(|_| w.flush()).is_err() {
        return 1;
    }
    0
}

pub fn idxstats(args: &[Vec<u8>]) -> i32 {
    let longs = [
        // SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', '-', '@')
        lo("input-fmt", Required, b'?' as i32),
        lo("input-fmt-option", Required, 1002),
        lo("output-fmt", Required, b'?' as i32),
        lo("output-fmt-option", Required, b'?' as i32),
        lo("reference", Required, b'?' as i32),
        lo("threads", Required, b'@' as i32),
        lo("write-index", No, 1003),
        lo("verbosity", Required, 1001),
    ];
    let p = match getopt_long(args, "@:X", &longs) {
        Ok(p) => p,
        Err(_) => return crate::usage::print(&crate::usage::idxstats(), false, 1),
    };
    let mut nthreads = 0;
    let mut has_index_file = false;
    let (mut reference, mut filter) = (None, None);
    for (c, a) in p.opts {
        if c == b'@' as i32 {
            match threads_arg(&a.unwrap_or_default()) {
                Some(n) => nthreads = n,
                None => return 1,
            }
        } else if c == b'X' as i32 {
            has_index_file = true;
        } else if c == 1002 {
            match crate::alnout::input_fmt_option("idxstats", &a.unwrap_or_default(), &mut reference, &mut filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => return crate::usage::print(&crate::usage::idxstats(), false, 1),
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            }
        } else if c == b'?' as i32 || c == 1001 && !crate::hts::parse_verbosity(&a.unwrap_or_default()) {
            return crate::usage::print(&crate::usage::idxstats(), false, 1);
        }
    }
    let want = if has_index_file { 2 } else { 1 };
    if p.operands.len() != want {
        let none = p.operands.is_empty();
        return crate::usage::print(&crate::usage::idxstats(), none, if none { 0 } else { 1 });
    }
    let fname = arg_str(&p.operands[0]);
    let (mut rd0, h) = match open_bam_or_cram(&fname, 0, reference.as_deref()) {
        Ok(x) => x,
        Err((2, _)) => {
            let e = crate::hts::strerror_text(crate::hts::bad_reference(&fname));
            eprintln!("samtools idxstats: failed to open \"{fname}\": {e}");
            return 1;
        }
        Err((0, e)) => {
            eprintln!("samtools idxstats: failed to open \"{fname}\": {e}");
            return 1;
        }
        Err(_) => {
            eprintln!("samtools idxstats: failed to read header for \"{fname}\"");
            return 1;
        }
    };
    rd0.set_filter(filter.as_deref());
    let rd = match rd0 {
        Rd::Bam(r) => r,
        rd0 => {
            // Not BAM: straight to slow_idxstats on the open file (with hts_set_threads's decoding threads).
            let mut rd = match rd0 {
                Rd::Cram(mut c) => {
                    if nthreads > 0 {
                        c.set_threads(nthreads, crate::cram::qsize_nthreads(nthreads));
                    }
                    c.set_required_fields(crate::cram::SAM_RNAME | crate::cram::SAM_FLAG);
                    Rd::Cram(c)
                }
                rd0 => rd0,
            };
            return match slow_idxstats(&mut rd, &h) {
                Some(o) => {
                    let mut w = open_out(None).unwrap();
                    if w.write_all(&o).and_then(|_| w.flush()).is_err() { 1 } else { 0 }
                }
                None => {
                    eprintln!("samtools idxstats: failed to process \"{fname}\"");
                    1
                }
            };
        }
    };
    let idx = if has_index_file { Index::load_named(&fname, &arg_str(&p.operands[1])) } else { Index::load_for_logged(&fname) };
    let mut o: Vec<u8> = Vec::new();
    match idx {
        Some(idx) => {
            for i in 0..h.names.len() {
                o.extend_from_slice(&h.names[i]);
                let (m, u) = if i < idx.refs.len() { idx.stat(i) } else { (0, 0) };
                o.extend_from_slice(format!("\t{}\t{}\t{}\n", h.lens[i] as i64, m, u).as_bytes());
            }
            o.extend_from_slice(format!("*\t0\t0\t{}\n", idx.n_no_coor).as_bytes());
        }
        None => {
            eprintln!("samtools idxstats: fail to load index for \"{fname}\", reverting to slow method");
            // samtools reads on from the handle it opened; the port reopens a file (for the decoding threads), so its
            // header is read again, and the missing EOF block is not reported twice. Stdin cannot be reopened: it is
            // read on from where the header ended.
            let mut rd = if fname == "-" {
                rd
            } else {
                drop(rd);
                let src = match open_src(&fname) {
                    Ok(s) => s,
                    Err(_) => return 1,
                };
                let mut rd = Bgzf::new(src, nthreads);
                if Header::read_again(&mut rd).is_err() {
                    return 1;
                }
                rd.filter = filter.as_deref().map(crate::expr::InFilter::new);
                rd
            };
            // slow_idxstats
            let n = h.names.len();
            let mut counts = vec![[0u64; 2]; n + 1];
            let mut last_tid: i32 = -2;
            let mut b = Record::default();
            loop {
                match crate::view::sam_read1(&mut rd, &h, &mut b) {
                    Ok(true) => {}
                    Ok(false) => break,
                    Err(_) => {
                        eprintln!("samtools idxstats: failed to process \"{fname}\"");
                        return 1;
                    }
                }
                let ci = (b.tid + 1) as usize;
                if b.tid != last_tid {
                    if last_tid >= -1 && counts[ci][0] + counts[ci][1] != 0 {
                        eprintln!("samtools idxstats: file is not position sorted");
                        eprintln!("samtools idxstats: failed to process \"{fname}\"");
                        return 1;
                    }
                    last_tid = b.tid;
                }
                counts[ci][(b.flag & BAM_FUNMAP != 0) as usize] += 1;
            }
            for i in 0..n {
                o.extend_from_slice(&h.names[i]);
                o.extend_from_slice(format!("\t{}\t{}\t{}\n", h.lens[i] as i64, counts[i + 1][0], counts[i + 1][1]).as_bytes());
            }
            o.extend_from_slice(format!("*\t0\t{}\t{}\n", counts[0][0], counts[0][1]).as_bytes());
        }
    }
    let mut w = open_out(None).unwrap();
    if w.write_all(&o).and_then(|_| w.flush()).is_err() {
        return 1;
    }
    0
}

/// slow_idxstats over sam_read1: the per-reference mapped/unmapped counts, None on failure.
fn slow_idxstats(rd: &mut Rd, h: &Header) -> Option<Vec<u8>> {
    let n = h.names.len();
    let mut counts = vec![[0u64; 2]; n + 1];
    let mut last_tid: i32 = -2;
    let mut b = Record::default();
    if let Rd::Cram(c) = rd
        && c.filter.is_none()
    {
        c.set_count_only();
    }
    loop {
        // A CRAM record is only checked, not built: the counts need its tid and flag (a filter needs the record).
        let (tid, flag) = match rd {
            Rd::Cram(c) if c.filter.is_none() => match c.read_tid_flag(&mut b) {
                Ok(Some(r)) => r,
                Ok(None) => break,
                Err(_) => return None,
            },
            _ => match rd.read(h, &mut b) {
                Ok(true) => (b.tid, b.flag),
                Ok(false) => break,
                Err(_) => return None,
            },
        };
        if tid >= n as i32 || tid < -1 {
            return None;
        }
        let ci = (tid + 1) as usize;
        if tid != last_tid {
            if last_tid >= -1 && counts[ci][0] + counts[ci][1] != 0 {
                eprintln!("samtools idxstats: file is not position sorted");
                return None;
            }
            last_tid = tid;
        }
        counts[ci][(flag & BAM_FUNMAP != 0) as usize] += 1;
    }
    let mut o = Vec::new();
    for i in 0..n {
        o.extend_from_slice(&h.names[i]);
        o.extend_from_slice(format!("\t{}\t{}\t{}\n", h.lens[i] as i64, counts[i + 1][0], counts[i + 1][1]).as_bytes());
    }
    o.extend_from_slice(format!("*\t0\t{}\t{}\n", counts[0][0], counts[0][1]).as_bytes());
    Some(o)
}

pub fn index(args: &[Vec<u8>]) -> i32 {
    let longs = [
        lo("threads", Required, b'@' as i32),
        lo("output", Required, b'o' as i32),
        lo("bai", No, b'b' as i32),
        lo("csi", No, b'c' as i32),
        lo("min-shift", Required, b'm' as i32),
    ];
    let usage = || {
        eprint!("{}", crate::usage::INDEX);
    };
    let p = match getopt_long(args, "bcm:Mo:@:", &longs) {
        Ok(p) => p,
        Err(_) => {
            usage();
            return 1;
        }
    };
    let mut fn_idx: Option<String> = None;
    let mut nthreads = 0usize;
    let mut multiple = false;
    let (mut csi, mut min_shift) = (false, crate::index::MIN_SHIFT);
    // errno as samtools index finds it when it prints it after a failure that does not set it: ENOENT from the
    // process's start on macOS, 0 on Linux; parse_int_value (-m, -@) clears it.
    let mut errno = if cfg!(target_os = "macos") { crate::hts::ENOENT } else { 0 };
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        match c as u8 {
            b'b' => csi = false,
            b'c' => csi = true,
            b'm' => {
                csi = true;
                errno = 0;
                match parse_int(&a).and_then(|v| i32::try_from(v).ok()) {
                    Some(v) => min_shift = v,
                    None => {
                        eprintln!("samtools index: invalid min_shift");
                        usage();
                        return 1;
                    }
                }
            }
            b'M' => multiple = true,
            b'o' => fn_idx = Some(arg_str(&a)),
            b'@' => {
                errno = 0;
                match threads_arg(&a) {
                    Some(v) => nthreads = v,
                    None => {
                        eprintln!("samtools index: invalid thread count");
                        usage();
                        return 1;
                    }
                }
            }
            _ => {
                usage();
                return 1;
            }
        }
    }
    let mut files: Vec<String> = p.operands.iter().map(|v| arg_str(v)).collect();
    if files.is_empty() {
        return crate::usage::print(crate::usage::INDEX, true, 0);
    }
    if files.len() == 2 && fn_idx.is_none() {
        // nonexistent_or_index: the older "in.bam out.index"
        let index = crate::textin::is_index_file(&files[1]).unwrap_or_else(|e| {
            errno = e.raw_os_error().unwrap_or(errno);
            true
        });
        if index {
            fn_idx = files.pop();
        }
    }
    if files.len() > 1 && !multiple {
        eprintln!("samtools index: use -M to enable indexing more than one alignment file");
        return 1;
    }
    if fn_idx.is_some() && files.len() > 1 {
        eprintln!("samtools index: can't use -o with multiple input alignment files");
        return 1;
    }
    if let Some(o) = &fn_idx
        && crate::alnout::output_is_input("index", o, files.iter().map(|f| f.as_str()))
    {
        return 1;
    }
    // A min_shift of 0 or less is a BAI, whatever -c said (sam_index_build3).
    let min_shift = if csi { min_shift.max(0) } else { 0 };
    for f in &files {
        let Err(e) = build_index_ms(f, fn_idx.as_deref(), min_shift, nthreads, None) else { continue };
        let with = |errno: i32| if errno == 0 { String::new() } else { format!(": {}", crate::hts::strerror_text(errno)) };
        match e {
            IdxFail::Open(errno) => eprintln!("samtools index: failed to open \"{f}\"{}", with(errno)),
            IdxFail::Format => eprintln!("samtools index: \"{f}\" is in a format that cannot be usefully indexed"),
            IdxFail::Write => match &fn_idx {
                Some(p) => eprintln!("samtools index: failed to create or write index \"{p}\""),
                None => eprintln!("samtools index: failed to create or write index"),
            },
            IdxFail::Input(e) => eprintln!("samtools index: failed to create index for \"{f}\"{}", with(e.unwrap_or(errno))),
            IdxFail::MinShift => eprintln!("samtools index: min_shift {min_shift} is too large: at most {MAX_MIN_SHIFT}"),
            IdxFail::LongRef => eprintln!("samtools index: \"{f}\" has a reference longer than a CSI index can hold"),
        }
        return 1;
    }
    0
}

/// Why no index was written: sam_index_build3's -2, -3, -4 and -1, each with the errno samtools index prints, and two
/// of the port's own.
pub enum IdxFail {
    Open(i32),
    Format,
    Write,
    /// The errno the failure left, None when it leaves the one before it.
    Input(Option<i32>),
    /// -m above MAX_MIN_SHIFT.
    MinShift,
    /// A reference no shift of a 64-bit number covers.
    LongRef,
}

/// The index being built: BAI, or CSI (hts_idx_init with HTS_FMT_CSI).
enum AnyIdx {
    Bai(IdxBuilder),
    Csi(crate::vcf::csi::Index),
}

/// A BAI (min_shift 0) or CSI (min_shift > 0, its levels from the longest reference as sam_idx_init and
/// sam_index_build3 set them) of a BAM or BGZF SAM file, written to `fn_idx`.
/// `otf`: the offsets sam_write1 pushes while writing BGZF SAM without threads (sam_end_offsets).
pub fn build_index_as(fname: &str, fn_idx: &str, min_shift: i32, nthreads: usize, otf: bool) -> Result<(), IdxFail> {
    build_index_ms(fname, Some(fn_idx), min_shift, nthreads, Some(otf))
}

/// The largest min_shift whose 9 levels (hts_adjust_csi_settings's limit) cover a length a signed 64-bit number holds.
/// samtools shifts past the number with a larger one: -m 36 never ends, and -m 37 writes an index of min_shift 65.
const MAX_MIN_SHIFT: i32 = 35;
const ERANGE: i32 = 34;

/// The record end offsets an unthreaded sam_write1 gives its index where they differ from a reader's: keyed by the
/// address of a block B, the end of the block A before it. sam_write1 calls bgzf_flush_try before writing a line and
/// pushes bgzf_tell after it, so a line that ends block A (A not full: it was flushed because the next line did not
/// fit) is pushed as A's end, (A << 16 | isize A), where reading the file gives (B << 16). A full block (BGZF_BLOCK_SIZE
/// bytes) is flushed inside bgzf_write, so its last line's tell is already (B << 16); BAM's bam_write_idx1 amends
/// the offset after bgzf_flush_try, and a threaded writer's bgzf_idx_flush moves it to the next block, as a reader
/// does. The last record's end is only used by hts_idx_finish, which gets the offset after the final flush.
fn sam_end_offsets(fname: &str) -> std::io::Result<std::collections::HashMap<u64, u64>> {
    use std::io::{Read, Seek, SeekFrom};
    let mut f = std::io::BufReader::new(std::fs::File::open(fname)?);
    let mut map = std::collections::HashMap::new();
    let (mut addr, mut prev): (u64, Option<(u64, u32)>) = (0, None);
    let mut head = [0u8; 18];
    loop {
        match f.read_exact(&mut head) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
            Err(e) => return Err(e),
        }
        let bsize = u16::from_le_bytes([head[16], head[17]]) as u64 + 1;
        if let Some((a, isize)) = prev
            && isize > 0
            && isize < 0xff00
        {
            map.insert(addr, a << 16 | isize as u64);
        }
        f.seek(SeekFrom::Current(bsize as i64 - 18 - 4))?;
        let mut tail = [0u8; 4];
        f.read_exact(&mut tail)?;
        prev = Some((addr, u32::from_le_bytes(tail)));
        addr += bsize;
    }
    Ok(map)
}

/// `written`: for --write-index (build_index_as), with its `otf`.
fn build_index_ms(fname: &str, fn_idx: Option<&str>, min_shift: i32, nthreads: usize, written: Option<bool>) -> Result<(), IdxFail> {
    // hts_open
    let (kind, compressed, mut src) =
        crate::textin::open_detect(fname).map_err(|e| IdxFail::Open(crate::hts::log_open_failure(fname, &e)))?;
    if kind == Kind::Cram && !compressed {
        // cram_index_build: the .crai is created first, so it is left behind on failure too. A CRAM that cram_dopen
        // refuses: errno EINVAL (htslib#2240's fix; NOTES.md, "Deliberate differences")
        let mut c = crate::cram::CramReader::open(src, fname).map_err(|_| IdxFail::Open(crate::hts::EINVAL))?;
        if nthreads > 0 {
            c.set_threads(nthreads, crate::cram::qsize_nthreads(nthreads));
        }
        let out = match fn_idx {
            Some(p) => p.to_string(),
            None => format!("{fname}.crai"),
        };
        let (bytes, r) = c.build_index();
        if let Err(e) = std::fs::write(&out, &bytes) {
            eprintln!("{out}: {}", crate::cram::writer::strerror(&e));
            return Err(IdxFail::Write);
        }
        return match r {
            0 => Ok(()),
            -4 => Err(IdxFail::Write),
            _ => Err(IdxFail::Input(Some(0))),
        };
    }
    if kind == Kind::Other && !compressed && src.peek(1024).map(crate::hts::is_unknown_binary).unwrap_or(false) {
        crate::hts::refuse_unknown_format(fname);
        return Err(IdxFail::Open(crate::hts::ENOEXEC));
    }
    // SAM text is indexed as BAM when BGZF-compressed (sam_index; offsets into the compressed text).
    let sam = kind == Kind::Sam;
    if kind != Kind::Bam && !sam {
        return Err(IdxFail::Format);
    }
    let bgzf = compressed && src.peek(18).map(|h| h.len() >= 18 && h[3] & 4 != 0 && &h[12..16] == b"BC\x02\x00").unwrap_or(false);
    if !bgzf {
        hts_err!("[E::sam_index_build3] {} file \"{fname}\" not BGZF compressed", if sam { "SAM" } else { "BAM" });
        return Err(IdxFail::Input(None));
    }
    let open = |e: std::io::Error| IdxFail::Open(e.raw_os_error().unwrap_or(0));
    let (mut rd, h) = if sam {
        let mut s = crate::samin::SamIn::with_threads(src, compressed, nthreads).map_err(open)?;
        let h = s.read_header().map_err(|_| IdxFail::Input(None))?;
        (Rd::Sam(s), h)
    } else {
        // a file afresh, without the bytes read ahead; stdin can be read once only
        let src = if fname == "-" {
            src
        } else {
            drop(src);
            open_src(fname).map_err(open)?
        };
        let mut rd = Bgzf::new(src, nthreads);
        let h = Header::read(&mut rd).map_err(|_| IdxFail::Input(None))?;
        (Rd::Bam(rd), h)
    };
    let ends = if written == Some(true) && sam {
        sam_end_offsets(fname).map_err(open)?
    } else {
        Default::default()
    };
    let tell = |rd: &mut Rd| rd.tell();
    let mut last_tell = match &rd {
        Rd::Sam(s) => s.first_off,
        _ => tell(&mut rd),
    };
    let mut idx = if min_shift > 0 {
        if min_shift > MAX_MIN_SHIFT {
            return Err(IdxFail::MinShift);
        }
        // sam_index asks sam_hdr_tid2len, sam_idx_init (--write-index) the 32 bits of target_len
        let len = |i| if written.is_some() { h.lens[i] as i64 } else { h.tid2len(i) };
        let max_len = (0..h.lens.len()).map(len).max().unwrap_or(0);
        // hts_adjust_csi_settings never ends on a longer one
        if max_len > (1 << 62) - 256 {
            return Err(IdxFail::LongRef);
        }
        let (ms, nl) = crate::vcf::csi::adjust_csi(max_len, min_shift, 0);
        AnyIdx::Csi(crate::vcf::csi::Index::new(h.names.len(), last_tell, ms, nl))
    } else {
        AnyIdx::Bai(IdxBuilder::new(h.names.len(), last_tell))
    };
    let mut b = Record::default();
    loop {
        match rd.read(&h, &mut b) {
            Ok(true) => {}
            Ok(false) => break,
            Err(crate::bam::ReadErr::Range) => return Err(IdxFail::Input(Some(ERANGE))),
            Err(_) => return Err(IdxFail::Input(None)),
        }
        last_tell = tell(&mut rd);
        let off = if last_tell & 0xffff == 0 { ends.get(&(last_tell >> 16)).copied().unwrap_or(last_tell) } else { last_tell };
        let (pushed, fmt) = match &mut idx {
            AnyIdx::Bai(i) => (i.push(b.tid, b.pos, b.endpos(), off, b.flag & BAM_FUNMAP == 0), "bai"),
            AnyIdx::Csi(i) => (i.push(b.tid, b.pos, b.endpos(), off, b.flag & BAM_FUNMAP == 0), "csi"),
        };
        if let Err(e) = pushed {
            e.log(fmt);
            hts_err!(
                "[E::sam_index] Read '{}' with ref_name='{}', ref_length={}, flags={}, pos={} cannot be indexed",
                String::from_utf8_lossy(&b.data[..b.qname_len()]),
                if b.tid >= 0 { String::from_utf8_lossy(&h.names[b.tid as usize]).into_owned() } else { "(null)".into() },
                if b.tid >= 0 { h.tid2len(b.tid as usize) } else { 0 },
                b.flag,
                b.pos + 1
            );
            // hts_idx_check_range sets errno
            return Err(IdxFail::Input(matches!(e, PushErr::Range(..)).then_some(ERANGE)));
        }
    }
    // findings/noodles-bgzf-eof-virtual-position.md
    // htslib's bgzf_tell after the EOF read is still the offset after the last record (the EOF
    // marker block does not move block_address); noodles' virtual position has moved past the
    // EOF block by then, so use the offset taken after the last record.
    let out = match fn_idx {
        Some(p) => p.to_string(),
        None => format!("{fname}.{}", if min_shift > 0 { "csi" } else { "bai" }),
    };
    let written = match &mut idx {
        AnyIdx::Bai(i) => {
            i.finish(last_tell);
            std::fs::write(&out, i.bai_bytes())
        }
        AnyIdx::Csi(i) => {
            i.finish(last_tell);
            crate::vcf::csi::write_index_file(&out, &i.csi_bytes(&[]))
        }
    };
    written.map_err(|_| IdxFail::Write)
}

pub fn quickcheck(args: &[Vec<u8>]) -> i32 {
    // plain getopt(3): no long options, options end at the first file
    let p = match crate::getopt::getopt_plain(args, "vqu") {
        Ok(p) => p,
        Err(_) => return crate::usage::print(crate::usage::QUICKCHECK, false, 1),
    };
    let (mut verbose, mut quiet, mut unmapped) = (0, false, false);
    for (c, _) in p.opts {
        match c as u8 {
            b'v' => verbose += 1,
            b'q' => quiet = true,
            b'u' => unmapped = true,
            _ => {}
        }
    }
    if p.operands.is_empty() {
        return crate::usage::print(crate::usage::QUICKCHECK, true, 1);
    }
    if verbose >= 2 {
        eprintln!("verbosity set to {verbose}");
    }
    // hts_verbose = 0 (3 from -vvvv): htslib's warnings, the missing EOF block among them, are not printed.
    crate::hts::set_log_level(if verbose >= 4 { 3 } else { 0 });
    let mut ret = 0;
    let mut stdout = open_out(None).unwrap();
    for f in &p.operands {
        let fname = arg_str(f);
        let mut state = 0;
        let mut err = |st: i32, msg: String| {
            state |= st;
            if !quiet || verbose >= 2 {
                eprintln!("{msg}");
            }
        };
        let note = |msg: String| {
            if verbose >= 3 {
                eprintln!("{msg}");
            }
        };
        note(format!("checking {fname}"));
        // hts_open: "-" is stdin, read once, so the format, the header and the EOF block all come from one open.
        match crate::textin::open_detect(&fname) {
            Err(_) => err(2, format!("{fname} could not be opened for reading.")),
            Ok((kind, compressed, mut src)) => {
                let bgzf = compressed
                    && src.peek(18).map(|h| h.len() >= 18 && h[3] & 4 != 0 && &h[12..16] == b"BC\x02\x00").unwrap_or(false);
                // hts_check_EOF: bgzf_check_EOF on BGZF, cram_check_EOF on CRAM, 3 (no EOF block) for the rest.
                let mut eof = if bgzf { src.check_eof().unwrap_or(-1) } else { 3 };
                let mut opened = true;
                if kind == Kind::Cram && !compressed {
                    match crate::cram::CramReader::open(src, &fname) {
                        Err(_) => {
                            opened = false;
                            err(2, format!("{fname} could not be opened for reading."));
                        }
                        Ok(mut c) => {
                            note(format!("opened {fname}"));
                            note(format!("{fname} is sequence data"));
                            let n = c.header().n_targets();
                            if !unmapped && n <= 0 {
                                err(8, format!("{fname} had no targets in header."));
                            } else {
                                note(format!("{fname} has {n} targets in header."));
                            }
                            eof = c.check_eof();
                        }
                    }
                } else if kind == Kind::Other && !compressed && src.peek(1024).map(crate::hts::is_unknown_binary).unwrap_or(false) {
                    // hts_hopen refuses an unknown binary format (EFTYPE)
                    crate::hts::refuse_unknown_format(&fname);
                    opened = false;
                    err(2, format!("{fname} could not be opened for reading."));
                } else {
                    note(format!("opened {fname}"));
                    // SAM text and FASTQ/FASTA are sequence data too: a SAM header is read as such, the others give
                    // an empty one.
                    if !matches!(kind, Kind::Sam | Kind::Fastq | Kind::Fasta) && !(kind == Kind::Bam && bgzf) {
                        err(4, format!("{fname} was not identified as sequence data."));
                    } else {
                        note(format!("{fname} is sequence data"));
                        let n = match kind {
                            Kind::Bam => Header::read(&mut Bgzf::new(src, 0)).ok().map(|h| h.n_targets()),
                            Kind::Sam => crate::samin::SamIn::with_threads(src, compressed, 0)
                                .ok()
                                .and_then(|mut s| s.read_header().ok())
                                .map(|h| h.n_targets()),
                            _ => Some(0),
                        };
                        match n {
                            None => err(8, format!("{fname} caused an error whilst reading its header.")),
                            Some(n) if !unmapped && n <= 0 => err(8, format!("{fname} had no targets in header.")),
                            Some(n) => note(format!("{fname} has {n} targets in header.")),
                        }
                    }
                }
                if opened {
                    match eof {
                        r if r < 0 => err(16, format!("{fname} caused an error whilst checking for EOF block.")),
                        0 => err(16, format!("{fname} was missing EOF block when one should be present.")),
                        1 => note(format!("{fname} has good EOF block.")),
                        2 => note(format!("{fname} cannot be checked for EOF block as it is not seekable.")),
                        _ => note(format!("{fname} cannot be checked for EOF block because its filetype does not contain one.")),
                    }
                }
            }
        }
        if state > 0 && verbose >= 1 {
            let _ = stdout.write_all(format!("{fname}\n").as_bytes());
        }
        ret |= state;
    }
    ret
}

#[cfg(all(test, not(shuttle)))]
mod index_tests {
    use super::index;
    use crate::index::PushErr;

    /// Sixteen reads on c1 (249 Mb), c2 (70 kb) and without a position, written by samtools view -b.
    const BAM: &str = "1f8b08040000000000ff06004243020076007372f4650c65606070f070e10cf3b332d433e30cf6b74acecf2f4ac9cc4b2c49e572\
        080ee40cf6b34a36e4f4f1b33232b1340003b8b01148d81c45c8182464081261061a0cc2c9860c0e05d7f9c04c238602414688a8\
        31c30b660606001c372d4f820000001f8b08040000000000ff060042430200e4009dd2cf09c2301406f0af7f3cc49364802ee0c5\
        366daca77a6cd5831b78700317a862c7f0e02eddc61544220945a5bc3e8a0f4220e4f7e52544e35b81a8a407600ac07465d74f31\
        ee0064294b693ea53b75e464c2c967e1a44f4ac549c3c9949393b5951bbadb8c93c5cdca2d2d35275fc6b3dd82944b4ed64d8440\
        b4f4993927cf9c5c515275f2d24408452b8190f8098b3e2b0077b1d00e51c9003382c5d803b8e69e9b0722e61e17918c8930b58b\
        f0e9083526e2f0b011bb812e522e42fd6c0f4539f084d97f4cf7d91b8ac71704bb0300001f8b08040000000000ff060042430200\
        1b0003000000000000000000";
    /// The same reads as BGZF SAM (samtools view -h -O sam,level=6).
    const SAMGZ: &str = "1f8b08040000000000ff060042430200560073f070e10cf3b332d433e30cf6b74acecf2f4ac9cc4b2c49e572080ee40cf6b34a36\
        e4f4f1b33232b1340003b8b01148d81c45c8182464686060c00500eefa7a78550000001f8b08040000000000ff060042430200a5\
        0085d02b12c3300c0450bc3d8ad1ca1fd9869d82a214f506b941ee0f3a13ab4d41220321bdd991761310ab40d0215c104010f7c7\
        f33d06e1b64523a48392214dcd63f960d961e5c7ba97a68365d2bdad5a5a1256cfb5e1223909ecffd0ab4e887cc8888e70ee04a2\
        58230a3aca5248beca4564349af61327387d71acdae63c1b572b60c20bf2beb87c4b7df0015d88ffe77e0200001f8b0804000000\
        0000ff0600424302001b0003000000000000000000";

    fn unhex(s: &str) -> Vec<u8> {
        (0..s.len()).step_by(2).map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap()).collect()
    }

    struct Dir(std::path::PathBuf);

    impl Dir {
        fn new(name: &str) -> Dir {
            let d = std::env::temp_dir().join(format!("samtools-rs-index-{name}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&d);
            std::fs::create_dir_all(&d).unwrap();
            Dir(d)
        }

        fn path(&self, name: &str) -> String {
            self.0.join(name).to_str().unwrap().to_string()
        }

        fn write(&self, name: &str, data: &[u8]) -> String {
            std::fs::write(self.path(name), data).unwrap();
            self.path(name)
        }

        fn read(&self, name: &str) -> Option<Vec<u8>> {
            std::fs::read(self.path(name)).ok()
        }

        /// `samtools index ARGS`, each name that holds a '.' in this directory.
        fn index(&self, args: &str) -> i32 {
            let arg = |a: &str| if a.contains('.') { self.path(a) } else { a.to_string() };
            index(&["index"].into_iter().map(String::from).chain(args.split(' ').map(arg)).map(String::into_bytes).collect::<Vec<_>>())
        }
    }

    impl Drop for Dir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    /// The .csi files samtools 1.25 writes, byte for byte, for -c and for bins of 2, 32, 2^14 and 2^20 bases (9, 8, 5
    /// and 3 levels); -@ changes nothing.
    #[test]
    fn csi_as_samtools() {
        let d = Dir::new("csi");
        d.write("t.bam", &unhex(BAM));
        d.write("t.sam.gz", &unhex(SAMGZ));
        let c14 = "1f8b08040000000000ff0600424302006600730ef664e46360606065800066283e2cc4c0308db11c2cc6c880603b324168af490c\
        70c0042651e539a1728c50da13490d23121b662ec80c4f26847e4624b37c99b1db892ecfc2800998a034003944b986e80000001f\
        8b08040000000000ff0600424302001b0003000000000000000000";
        let want = [
            ("-c t.bam", "t.bam.csi", c14),
            ("-c -@ 3 -o a.csi t.bam", "a.csi", c14),
            ("-b -m 14 t.bam b.csi", "b.csi", c14),
            (
                "-m 1 -o c.csi t.bam",
                "c.csi",
                "1f8b08040000000000ff060042430200a200730ef66464646060e06480006620e60062ff492a0c560ce56031903c8c5d02a51b27\
        b330283122e461ec18283db14a8d611a92fc0528db9109427b8249843ccc5c981e4fa0fdc8f23036cc1daf6632a0980f63c3ecf1\
        9aa402f3120313927e98fd30494628ed394d05ee0690d80b281be62f90199e4c08fd8c4866f93263b7135d9e8501133041690088\
        cb6873880100001f8b08040000000000ff0600424302001b0003000000000000000000",
            ),
            (
                "--min-shift 5 -o d.csi t.bam",
                "d.csi",
                "1f8b08040000000000ff0600424302009a00730ef66464656060e060800066206607e2a79358189418cbc1628c400c63c74069cf\
        492a4012210f635b4169af492a106120604292776482d09c503998224f243520b112287b1ad43e1fa07d5648f230364cddd90d2c\
        70b58c48fa60f6794e5181ab05c9bf80b261fe02b9d19309a19e1149af2f33763fa1cbb330600226280d00cdf0a498680100001f\
        8b08040000000000ff0600424302001b0003000000000000000000",
            ),
            (
                "-m 20 -c -o e.csi t.bam",
                "e.csi",
                "1f8b08040000000000ff0600424302005f00730ef66414616060606680006628f604f3cac12423127b1a2384f642623322b11d99\
        a0f24c0c70c084a41f26cf0995634452e38924cf88c4f665c66e26ba3c0b032680690100f23165a6e80000001f8b080400000000\
        00ff0600424302001b0003000000000000000000",
            ),
            (
                "--csi t.sam.gz",
                "t.sam.gz.csi",
                "1f8b08040000000000ff0600424302006500730ef664e46360606065800066283e2cc4c0c0c3180e16636440b0dba0b4d7240638\
        600293a8f29c50394628ed89a48611890d331764862713423f239259364cd8ed44976761c0044c501a009acd1c1de80000001f8b\
        08040000000000ff0600424302001b0003000000000000000000",
            ),
        ];
        for (args, file, hex) in want {
            assert_eq!(d.index(args), 0, "{args}");
            assert!(d.read(file) == Some(unhex(hex)), "{args}: not the file samtools writes");
        }
        assert!(d.read("t.bam.bai").is_none());
    }

    /// The last of -b, -c and -m decides, and a min_shift of 0 or less is a BAI; a min_shift samtools shifts out of its
    /// 64 bits is refused, as is a number that is none.
    #[test]
    fn format_and_limits() {
        let d = Dir::new("format");
        d.write("t.bam", &unhex(BAM));
        for args in ["t.bam", "-c -b t.bam", "-m 5 -b t.bam", "-c -m 0 t.bam", "-m -4 t.bam"] {
            assert_eq!(d.index(args), 0, "{args}");
            assert_eq!(d.read("t.bam.bai").unwrap()[..4], *b"BAI\x01", "{args}");
            std::fs::remove_file(d.path("t.bam.bai")).unwrap();
            assert!(d.read("t.bam.csi").is_none(), "{args}");
        }
        for m in ["36", "37", "64", "2147483647", "2147483648", "x", "14x"] {
            assert_eq!(d.index(&format!("-m {m} -o a.csi t.bam")), 1, "-m {m}");
            assert!(d.read("a.csi").is_none(), "-m {m}");
        }
        assert_eq!(d.index("-m 35 -o a.csi t.bam"), 0);
        // samtools's loop over a reference of 5e18 bases never ends; the levels of one of 1e11 come from its length, which
        // BAM's 32 bits do not hold
        let sam = |len: u64| format!("@SQ\tSN:c\tLN:{len}\nr\t0\tc\t60\t0\t5M\t*\t0\t0\tACGTA\t*\n");
        crate::vcf::csi::write_index_file(&d.path("huge.sam.gz"), sam(5_000_000_000_000_000_000).as_bytes()).unwrap();
        assert_eq!(d.index("-c huge.sam.gz"), 1);
        crate::vcf::csi::write_index_file(&d.path("long.sam.gz"), sam(100_000_000_000).as_bytes()).unwrap();
        assert_eq!(d.index("-c long.sam.gz"), 0);
        let (_, _, src) = crate::textin::open_detect(&d.path("long.sam.gz.csi")).unwrap();
        let mut head = [0; 12];
        std::io::Read::read_exact(&mut crate::textin::Gunzip::new(src).unwrap(), &mut head).unwrap();
        assert_eq!(head, *b"CSI\x01\x0e\0\0\0\x08\0\0\0");
    }

    /// Two operands without -M: the second is the index to write only when it does not exist or is an index, as
    /// samtools 1.25 answered for each of these files; another file, a second BAM above all, keeps its bytes.
    #[test]
    fn second_operand() {
        let gz = |d: &[u8]| {
            let mut z = libdeflater::Compressor::new(libdeflater::CompressionLvl::default());
            let mut o = vec![0; z.gzip_compress_bound(d.len())];
            let n = z.gzip_compress(d, &mut o).unwrap();
            o.truncate(n);
            o
        };
        let d = Dir::new("second");
        d.write("t.bam", &unhex(BAM));
        crate::vcf::csi::write_index_file(&d.path("crai.bgz"), b"0\t1\t100\t300\t4\t500\n").unwrap();
        let bgzf = d.read("crai.bgz").unwrap();
        let fai = b"c\t10\t3\t60\t61\n";
        let files: [(&str, Vec<u8>, bool); 31] = [
            ("b.bam", unhex(BAM), false),
            ("s.sam.gz", unhex(SAMGZ), false),
            ("a.bai", b"BAI\x01xxxx".to_vec(), true),
            ("a.x", b"CSI\x01".to_vec(), true),
            ("a.tbi", b"TBI\x01".to_vec(), true),
            ("b.bai", b"BAI\x02xxxx".to_vec(), false),
            ("c.csi", gz(b"CSI\x01yyyy"), true),
            ("d.csi", gz(b"BAM\x01yyyy"), false),
            ("empty.bai", Vec::new(), false),
            ("short.bai", b"CS".to_vec(), false),
            ("a.gzi", vec![1, 0, 0, 0, 0, 0, 0, 0], true),
            ("a.gz", vec![1, 0, 0, 0, 0, 0, 0, 0], false),
            ("bcf.gzi", b"BCF\x02\x02\0".to_vec(), false),
            ("bam.gzi", b"BAM\x01zzz".to_vec(), false),
            ("h.fai", fai.to_vec(), true),
            ("h.fai.gz", fai.to_vec(), true),
            ("gz.fai", gz(fai), true),
            ("h.faidx12", fai.to_vec(), true),
            ("h.txt", fai.to_vec(), false),
            ("cut.fa.fai", b"c\t10\t3\t60\t61".to_vec(), false),
            ("six.fai", b"c\t10\t3\t60\t61\t9\n".to_vec(), false),
            ("cigar.fai", b"c\t10\t3\t60\t61M\n".to_vec(), false),
            ("fasta.fai", b">c\t10\t3\t60\t61\n".to_vec(), false),
            ("i.fqi", b"c\t10\t3\t60\t61\t90\n".to_vec(), true),
            ("n.fqi", b"1\t10\t3\t60\t61\t90\n".to_vec(), true),
            ("crlf.fai", b"c d\t10\t3\t60\t61\r\n".to_vec(), true),
            ("a.crai", gz(b"0\t-1\t+5\t300\t4\t500\n"), true),
            ("b.crai", b"0\t1\t100\t300\t4\t500\n".to_vec(), false),
            ("c.crai", bgzf, false),
            ("d.crai", gz(b"0\t-1\t100\t300\t4\t500\t7\n"), false),
            ("nine.longer123", b"CSI\x01".to_vec(), true),
        ];
        for (name, data, is_index) in files {
            d.write(name, &data);
            assert_eq!(d.index(&format!("t.bam {name}")), !is_index as i32, "{name}");
            assert_eq!(d.read(name).unwrap() != data, is_index, "{name}");
        }
        assert_eq!(d.index("t.bam new.bai"), 0);
        assert!(d.read("new.bai").is_some());
        // samtools writes the index over its input here
        assert_eq!(d.index("-o b.bam b.bam"), 1);
        assert_eq!(d.read("b.bam"), Some(unhex(BAM)));
    }

    /// hts_idx_push's messages as samtools 1.25 printed them.
    #[test]
    fn refusals_as_htslib() {
        let bai = "[E::hts_idx_check_range] Region 599999999..600000004 cannot be stored in a bai index. Try using a csi index";
        assert_eq!(PushErr::Range(599_999_999, 600_000_004).message("bai"), bai);
        let csi = "[E::hts_idx_check_range] Region 59999..60004 cannot be stored in a csi index with these parameters. Please use a larger min_shift or depth";
        assert_eq!(PushErr::Range(59_999, 60_004).message("csi"), csi);
        let mut b = crate::index::IdxBuilder::new(2, 0);
        let mut c = crate::vcf::csi::Index::new(2, 0, 14, 0);
        let mut push = |tid, beg, end| {
            let (x, y) = (b.push(tid, beg, end, 1 << 16, true), c.push(tid, beg, end, 1 << 16, true));
            (x.err().map(|e| e.message("csi")), y.err().map(|e| e.message("csi")))
        };
        let same = |got: (Option<String>, Option<String>), want: &str| {
            assert_eq!(got.0.as_deref().unwrap_or(""), want);
            assert_eq!(got.1, got.0);
        };
        same(push(0, 99, 104), "");
        same(push(0, 59, 64), "[E::hts_idx_push] Unsorted positions on sequence #1: 100 followed by 60");
        same(push(1, 70, 60), "[E::hts_idx_push] Invalid record on sequence #2: end 60 < begin 71");
        same(push(1, 100, 105), "");
        same(push(0, 59, 64), "[E::hts_idx_push] Chromosome blocks not continuous");
        same(push(-1, -1, 0), "");
        same(push(0, 59, 64), "[E::hts_idx_push] NO_COOR reads not in a single block at the end 0 -1");
    }
}
