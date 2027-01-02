//! samtools coverage (coverage.c of samtools 1.25): per-contig depth and breadth from htslib's multi-pileup
//! (bam_mplp_*, without overlap detection), as a table or as a histogram.

use crate::bam::{Header, Record, cigar_type};
use crate::getopt::{GetoptError, HasArg, getopt_long_quiet, lo};
use crate::idxload::Index;
use crate::numfmt::c_fmt;
use crate::region::{HTS_POS_MAX, parse_region};
use crate::vcf::mpileup::{InFile, ItState, itr_querys};
use crate::vcf::plp::{Feeder, Mplp};
use crate::view::Rd;
use std::io::Write;

const BAM_FUNMAP: u32 = 4;
const BAM_FSECONDARY: u32 = 0x100;
const BAM_FQCFAIL: u32 = 0x200;
const BAM_FDUP: u32 = 0x400;

const BLOCK_CHARS8: [&str; 8] = ["\u{2581}", "\u{2582}", "\u{2583}", "\u{2584}", "\u{2585}", "\u{2586}", "\u{2587}", "\u{2588}"];
const BLOCK_CHARS2: [&str; 2] = [".", ":"];
const VERTICAL_LINE: &str = "\u{2502}";

/// stats_aux_t
#[derive(Default, Clone)]
struct Stats {
    n_covered_bases: u64,
    summed_coverage: u64,
    summed_baseq: u64,
    summed_mapq: u64,
    quality_bases: u64,
    n_reads: u32,
    n_selected_reads: u32,
    covered: bool,
    beg: i64,
    end: i64,
    bin_width: i64,
}

fn usage() -> i32 {
    let mut o = std::io::stdout().lock();
    let _ = o.write_all(
        b"Usage: samtools coverage [options] in1.bam [in2.bam [...]]\n\n\
Input options:\n\
\x20 -b, --bam-list FILE     list of input BAM filenames, one per line\n\
\x20 -l, --min-read-len INT  ignore reads shorter than INT bp [0]\n\
\x20 -q, --min-MQ INT        mapping quality threshold [0]\n\
\x20 -Q, --min-BQ INT        base quality threshold [0]\n\
\x20 --rf <int|str>          required flags: skip reads with mask bits unset []\n\
\x20 --ff <int|str>          filter flags: skip reads with mask bits set \n\
\x20                                     [UNMAP,SECONDARY,QCFAIL,DUP]\n\
\x20 -d, --depth INT         maximum allowed coverage depth [1000000].\n\
\x20                         If 0, depth is set to the maximum integer value,\n\
\x20                         effectively removing any depth limit.\n\
\x20     --min-depth INT     minimum coverage depth below which a position \n\
\x20                         to be ignored [1]\n\
Output options:\n\
\x20 -m, --histogram         show histogram instead of tabular output\n\
\x20 -D, --plot-depth        plot depth instead of tabular output\n\
\x20 -A, --ascii             show only ASCII characters in histogram\n\
\x20 -o, --output FILE       write output to FILE [stdout]\n\
\x20 -H, --no-header         don't print a header in tabular mode\n\
\x20 -w, --n-bins INT        number of bins in histogram [terminal width - 40]\n\
\x20 -r, --region REG        show specified region. Format: chr:start-end. \n\
\x20 -h, --help              help (this page)\n\
\nGeneric options:\n\
\x20     --input-fmt-option OPT[=VAL]\n\
\x20              Specify a single input file format option in the form\n\
\x20              of OPTION or OPTION=VALUE\n\
\x20     --reference FILE\n\
\x20              Reference sequence FASTA FILE [null]\n\
\x20     --verbosity INT\n\
\x20              Set level of verbosity\n\
\nSee https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS\nfor more details.\n\
\nSee manpage for additional details.\n\
\x20 rname       Reference name / chromosome\n\
\x20 startpos    Start position\n\
\x20 endpos      End position (or sequence length)\n\
\x20 numreads    Number reads aligned to the region (after filtering)\n\
\x20 covbases    Number of covered bases with depth >= 1\n\
\x20 coverage    Percentage of covered bases [0..100]\n\
\x20 meandepth   Mean depth of coverage\n\
\x20 meanbaseq   Mean baseQ in covered region\n\
\x20 meanmapq    Mean mapQ of selected reads\n",
    );
    let _ = o.flush();
    0
}

/// atoi: strtol base 10, truncated to int.
fn atoi(s: &[u8]) -> i32 {
    crate::getopt::strtol(s, 10).0 as i32
}

unsafe extern "C" {
    fn strerror(errnum: i32) -> *const std::ffi::c_char;
    fn ioctl(fd: i32, req: u64, ...) -> i32;
}

fn errstr(errno: i32) -> String {
    // SAFETY: strerror returns a NUL-terminated string, copied at once.
    unsafe { std::ffi::CStr::from_ptr(strerror(errno)) }.to_string_lossy().into_owned()
}

/// An io::Error's text as strerror words it (without Rust's " (os error N)").
fn io_errstr(e: &str) -> String {
    match e.rfind(" (os error ") {
        Some(p) => e[..p].to_string(),
        None => e.to_string(),
    }
}

const ENOENT: i32 = 2;
const ENOEXEC: i32 = 8;
const EINVAL: i32 = 22;
const ENOTTY: i32 = 25;
const EPIPE: i32 = 32;

/// read_file_list (bam_plcmd.c): the names, or the errno coverage reports after the list's own message.
fn read_file_list(list: &str) -> Result<Vec<String>, i32> {
    let data = match std::fs::read(list) {
        Ok(d) => d,
        Err(e) => {
            let errno = e.raw_os_error().unwrap_or(ENOENT);
            eprintln!("{list}: {}", errstr(errno));
            return Err(errno);
        }
    };
    let mut files = Vec::new();
    // fgets with a 1024-byte buffer: longer lines come in pieces
    let mut lines: Vec<&[u8]> = Vec::new();
    for l in data.split_inclusive(|&c| c == b'\n') {
        for piece in l.chunks(1023) {
            lines.push(piece);
        }
    }
    for l in lines {
        let mut len = l.len();
        while len > 0 && matches!(l[len - 1], b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r') {
            len -= 1;
        }
        if len == 0 {
            continue;
        }
        let name = &l[..len];
        let s = String::from_utf8_lossy(name).into_owned();
        let is_url = name.windows(3).any(|w| w == b"://");
        if !(is_url || std::fs::metadata(&s).is_ok()) {
            if name.iter().all(|&c| (32..127).contains(&c)) {
                eprintln!("The file list \"{list}\" appears broken, could not locate: {s}");
            } else {
                eprintln!("Does the file \"{list}\" really contain a list of files and do all exist?");
            }
            return Err(ENOENT);
        }
        files.push(s);
    }
    if files.is_empty() {
        eprintln!("No files read from {list}");
        // errno left by stdio's first read of the list (isatty on a regular file)
        return Err(ENOTTY);
    }
    Ok(files)
}

/// One input (bam_aux_t).
struct Input {
    f: InFile,
    hdr: Header,
}

struct Inputs {
    files: Vec<Input>,
    stats: Vec<Stats>,
    min_mapq: i32,
    min_len: i32,
    fail_flags: u32,
    required_flags: u32,
}

impl Feeder for Inputs {
    /// read_bam
    fn read(&mut self, file: usize, b: &mut Record) -> i32 {
        let inp = &mut self.files[file];
        let nref = inp.hdr.n_targets();
        let ret;
        loop {
            let r = inp.f.next(&inp.hdr, b);
            if r < 0 {
                ret = r;
                break;
            }
            let in_range = b.tid >= 0 && b.tid < nref && (b.tid as usize) < self.stats.len();
            if in_range {
                let s = &mut self.stats[b.tid as usize];
                s.n_reads = s.n_reads.wrapping_add(1);
            }
            let flag = b.flag as u32;
            if self.fail_flags != 0 && flag & self.fail_flags != 0 {
                continue;
            }
            if self.required_flags != 0 && flag & self.required_flags == 0 {
                continue;
            }
            if (b.qual as i32) < self.min_mapq {
                continue;
            }
            if self.min_len != 0 && cigar2qlen(b) < self.min_len as i64 {
                continue;
            }
            if in_range {
                let s = &mut self.stats[b.tid as usize];
                s.n_selected_reads = s.n_selected_reads.wrapping_add(1);
                s.summed_mapq += b.qual as u64;
            }
            ret = r;
            break;
        }
        ret
    }

    fn construct(&mut self, _file: usize, _b: &Record) -> i64 {
        0
    }
}

/// bam_cigar2qlen
fn cigar2qlen(b: &Record) -> i64 {
    let mut l = 0i64;
    for k in 0..b.n_cigar as usize {
        let c = b.cigar(k);
        if cigar_type(c & 0xf) & 1 != 0 {
            l += (c >> 4) as i64;
        }
    }
    l
}

fn g(d: f64) -> String {
    let mut v = Vec::new();
    crate::numfmt::put_g(&mut v, d);
    String::from_utf8(v).unwrap_or_default()
}

/// readable_bps
fn readable_bps(mut bp: f64) -> String {
    const UNITS: [&str; 5] = ["", "K", "M", "G", "T"];
    let mut i = 0;
    while bp >= 1000.0 && i < UNITS.len() - 1 {
        bp /= 1000.0;
        i += 1;
    }
    let f = match i {
        0 => c"%.0f",
        1 => c"%.1f",
        2 => c"%.2f",
        3 => c"%.3f",
        _ => c"%.4f",
    };
    format!("{}{}", c_fmt(f, bp), UNITS[i])
}

/// center_text(text, buf, 10)
fn center_text(text: &str) -> String {
    let len = text.len() as i32;
    let width = 10;
    let padding = (width - len) / 2;
    let padding_ex = (width - len) % 2;
    if padding >= 1 {
        let w2 = (padding - 1 + padding_ex).max(1) as usize;
        format!(" {:>w1$}{:>w2$}", text, " ", w1 = (len + padding) as usize, w2 = w2)
    } else {
        text.to_string()
    }
}

fn tabular_line(o: &mut Vec<u8>, h: &Header, s: &Stats, tid: usize, header: &mut bool) {
    if *header {
        o.extend_from_slice(b"#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n");
        *header = false;
    }
    o.extend_from_slice(&h.names[tid]);
    let region_len = (s.end - s.beg) as f64;
    let bq = if s.quality_bases > 0 { s.summed_baseq as f64 / s.quality_bases as f64 } else { 0.0 };
    let mq = if s.n_selected_reads > 0 { s.summed_mapq as f64 / s.n_selected_reads as f64 } else { 0.0 };
    let _ = writeln!(
        o,
        "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        s.beg + 1,
        s.end,
        s.n_selected_reads,
        s.n_covered_bases,
        g(100.0 * s.n_covered_bases as f64 / region_len),
        g(s.summed_coverage as f64 / region_len),
        c_fmt(c"%.3g", bq),
        c_fmt(c"%.3g", mq)
    );
}

#[allow(clippy::too_many_arguments)]
fn print_hist(o: &mut Vec<u8>, h: &Header, s: &Stats, tid: usize, hist: &[u32], hist_size: i64, full_utf: bool, plot: bool) {
    let n_rows = 10;
    let blocks: &[&str] = if full_utf { &BLOCK_CHARS8 } else { &BLOCK_CHARS2 };
    let blen = blocks.len() as f64;
    let region_len = (s.end - s.beg) as f64;
    let hist_size = hist_size.max(0) as usize;
    let mut data = vec![0f64; hist_size];
    let mut max_val = 0.0f64;
    for i in 0..hist_size {
        data[i] = (if plot { 1.0 } else { 100.0 }) * hist[i] as f64 / s.bin_width as f64;
        if data[i] > max_val {
            max_val = data[i];
        }
    }
    let _ = writeln!(o, "{} ({}bp)", String::from_utf8_lossy(&h.names[tid]), readable_bps(h.lens[tid] as f64));
    let row_bin_size = max_val / n_rows as f64;
    let vl = if full_utf { VERTICAL_LINE } else { "|" };
    for i in (0..n_rows).rev() {
        let current_bin = row_bin_size * i as f64;
        if plot {
            let _ = write!(o, ">{} ", c_fmt(c"%8.1f", i as f64 * row_bin_size));
        } else {
            let _ = write!(o, ">{}% ", c_fmt(c"%7.2f", current_bin));
        }
        o.extend_from_slice(vl.as_bytes());
        for &d in &data {
            let mut diff = double_to_int((blen * (d - current_bin) / row_bin_size).round() - 1.0);
            if diff < 0 {
                o.push(b' ');
            } else {
                if diff >= blocks.len() as i32 {
                    diff = blocks.len() as i32 - 1;
                }
                o.extend_from_slice(blocks[diff as usize].as_bytes());
            }
        }
        o.extend_from_slice(vl.as_bytes());
        o.push(b' ');
        match i {
            9 => {
                let _ = write!(o, "Number of reads: {}", s.n_selected_reads);
            }
            8 => {
                if s.n_reads != s.n_selected_reads {
                    let _ = write!(o, "    ({} filtered)", s.n_reads.wrapping_sub(s.n_selected_reads) as i32);
                }
            }
            7 => {
                let _ = write!(o, "Covered bases:   {}bp", readable_bps(s.n_covered_bases as f64));
            }
            6 => {
                let _ = write!(o, "Percent covered: {}%", c_fmt(c"%.4g", 100.0 * s.n_covered_bases as f64 / region_len));
            }
            5 => {
                let _ = write!(o, "Mean coverage:   {}x", c_fmt(c"%.3g", s.summed_coverage as f64 / region_len));
            }
            4 => {
                let bq = if s.quality_bases > 0 { s.summed_baseq as f64 / s.quality_bases as f64 } else { 0.0 };
                let _ = write!(o, "Mean baseQ:      {}", c_fmt(c"%.3g", bq));
            }
            3 => {
                let _ = write!(o, "Mean mapQ:       {}", c_fmt(c"%.3g", s.summed_mapq as f64 / s.n_selected_reads as f64));
            }
            1 => {
                let _ = write!(o, "Histo bin width: {}bp", readable_bps(s.bin_width as f64));
            }
            0 => {
                if plot {
                    let _ = write!(o, "Histo max cov:   {}", c_fmt(c"%.5g", max_val));
                } else {
                    let _ = write!(o, "Histo max bin:   {}%", c_fmt(c"%.5g", max_val));
                }
            }
            _ => {}
        }
        o.push(b'\n');
    }
    let _ = write!(o, "     {}", center_text(&readable_bps((s.beg + 1) as f64)));
    let mut rest = 10;
    while rest < 10 * (hist_size / 10) {
        let _ = write!(o, "{}", center_text(&readable_bps((s.beg + s.bin_width * rest as i64) as f64)));
        rest += 10;
    }
    let last_padding = (hist_size % 10).max(1);
    let _ = writeln!(o, "{:>w$}{}", " ", center_text(&readable_bps(s.end as f64)), w = last_padding);
}

/// C's (int) of a double as the hardware does it: an empty histogram divides 0 by 0, and NaN becomes 0 on arm64
/// (saturating, as Rust's `as`) but INT_MIN on x86-64 (cvttsd2si), where the bar is then left blank.
#[inline]
fn double_to_int(x: f64) -> i32 {
    #[cfg(target_arch = "x86_64")]
    if x.is_nan() || x >= 2147483648.0 || x < -2147483648.0 {
        return i32::MIN;
    }
    x as i32
}

/// The terminal width coverage sizes its histogram to: $COLUMNS, else the window of stderr.
fn terminal_columns() -> i32 {
    match std::env::var_os("COLUMNS") {
        Some(v) => atoi(std::os::unix::ffi::OsStrExt::as_bytes(v.as_os_str())),
        None => {
            #[repr(C)]
            struct Winsize {
                row: u16,
                col: u16,
                x: u16,
                y: u16,
            }
            let mut w = Winsize { row: 0, col: 0, x: 0, y: 0 };
            #[cfg(target_os = "macos")]
            const TIOCGWINSZ: u64 = 0x4008_7468;
            #[cfg(not(target_os = "macos"))]
            const TIOCGWINSZ: u64 = 0x5413;
            // SAFETY: TIOCGWINSZ fills a struct winsize.
            if unsafe { ioctl(2, TIOCGWINSZ, &mut w as *mut Winsize) } == 0 { w.col as i32 } else { 0 }
        }
    }
}

fn err(msg: &str) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools coverage: {msg}");
}

pub fn coverage_main(args: &[Vec<u8>]) -> i32 {
    let longs = [
        lo("input-fmt", HasArg::Required, b'?' as i32),
        lo("input-fmt-option", HasArg::Required, 2002),
        lo("output-fmt", HasArg::Required, b'?' as i32),
        lo("output-fmt-option", HasArg::Required, b'?' as i32),
        lo("reference", HasArg::Required, 2005),
        lo("threads", HasArg::Required, b'?' as i32),
        lo("write-index", HasArg::No, 2007),
        lo("verbosity", HasArg::Required, 2008),
        lo("rf", HasArg::Required, 1),
        lo("ff", HasArg::Required, 2),
        lo("incl-flags", HasArg::Required, 1),
        lo("excl-flags", HasArg::Required, 2),
        lo("bam-list", HasArg::Required, b'b' as i32),
        lo("min-read-len", HasArg::Required, b'l' as i32),
        lo("min-MQ", HasArg::Required, b'q' as i32),
        lo("min-mq", HasArg::Required, b'q' as i32),
        lo("min-BQ", HasArg::Required, b'Q' as i32),
        lo("min-bq", HasArg::Required, b'Q' as i32),
        lo("histogram", HasArg::No, b'm' as i32),
        lo("ascii", HasArg::No, b'A' as i32),
        lo("plot-depth", HasArg::No, b'D' as i32),
        lo("output", HasArg::Required, b'o' as i32),
        lo("no-header", HasArg::No, b'H' as i32),
        lo("n-bins", HasArg::Required, b'w' as i32),
        lo("region", HasArg::Required, b'r' as i32),
        lo("help", HasArg::No, b'h' as i32),
        lo("depth", HasArg::Required, b'd' as i32),
        lo("min-depth", HasArg::Required, 3),
    ];
    let short = "Ao:l:q:Q:hHw:r:b:md:D";
    // opterr = 0: bam_coverage reports a bad option itself.
    let parsed = match getopt_long_quiet(args, short, &longs) {
        Ok(p) => p,
        Err(e) => {
            match e {
                GetoptError::Unknown(0, text) => {
                    if text.starts_with("--") {
                        err(&format!("unrecognised option '{text}'"));
                    }
                }
                GetoptError::Unknown(c, _) => {
                    if c != b'?' as i32 {
                        err(&format!("invalid option -- '{}'", c as u8 as char));
                    }
                }
                // getopt's optopt: the short option, or the long option's value
                GetoptError::MissingArg(c) | GetoptError::NoArgAllowed(c) => {
                    if c != b'?' as i32 {
                        let last = args.last().cloned().unwrap_or_default();
                        if c != 0 {
                            err(&format!("invalid option -- '{}'", c as u8 as char));
                        } else if last.starts_with(b"--") {
                            err(&format!("unrecognised option '{}'", String::from_utf8_lossy(&last)));
                        }
                    }
                }
            }
            return usage();
        }
    };

    let mut max_depth: i32 = 1000000;
    let mut min_baseq = 0i32;
    let mut min_mapq = 0i32;
    let mut min_len = 0i32;
    let mut opt_n_bins = 50i32;
    let mut full_width = true;
    let mut output: Option<String> = None;
    let mut reg: Option<Vec<u8>> = None;
    let mut file_list: Option<String> = None;
    let mut fail_flags: u32 = BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP;
    let mut required_flags: u32 = 0;
    let mut mindepth: u64 = 1;
    let mut print_header = true;
    let mut print_tabular = true;
    let mut print_histogram = false;
    let mut plot_coverage = false;
    let mut full_utf = true;
    let mut reference: Option<String> = None;
    let mut filter: Option<Vec<u8>> = None;

    for (c, a) in parsed.opts {
        let a = a.unwrap_or_default();
        let s = || String::from_utf8_lossy(&a).into_owned();
        match c {
            1 => {
                let f = crate::view::str2flag(&a);
                if f < 0 {
                    eprintln!("Could not parse --rf {}", s());
                    return 1;
                }
                required_flags = f as u32;
            }
            2 => {
                let f = crate::view::str2flag(&a);
                if f < 0 {
                    eprintln!("Could not parse --ff {}", s());
                    return 1;
                }
                fail_flags = f as u32;
            }
            3 => {
                let i = atoi(&a);
                if i > 0 {
                    mindepth = i as u64;
                }
            }
            0x6f => {
                output = Some(s());
                full_width = false;
            }
            0x6c => min_len = atoi(&a),
            0x71 => min_mapq = atoi(&a),
            0x51 => min_baseq = atoi(&a),
            0x64 => max_depth = atoi(&a),
            0x77 => {
                opt_n_bins = atoi(&a);
                full_width = false;
                print_histogram = true;
                print_tabular = false;
            }
            0x72 => reg = Some(a.clone()),
            0x62 => file_list = Some(s()),
            0x6d => {
                print_histogram = true;
                print_tabular = false;
            }
            0x41 => {
                full_utf = false;
                print_histogram = true;
                print_tabular = false;
            }
            0x44 => {
                print_histogram = true;
                print_tabular = false;
                plot_coverage = true;
            }
            0x48 => print_header = false,
            0x68 => return usage(),
            2002 => match crate::alnout::input_fmt_option("coverage", &a, &mut reference, &mut filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => return usage(),
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            },
            2005 => reference = Some(String::from_utf8_lossy(&a).into_owned()),
            2007 => {}
            2008 => {
                if !crate::hts::parse_verbosity(&a) {
                    return usage();
                }
            }
            // the global options coverage turns off ('-' in SAM_OPT_GLOBAL_OPTIONS): getopt returns '?' with optopt
            // still '?', so no message
            _ => return usage(),
        }
    }
    if parsed.operands.is_empty() && file_list.is_none() {
        return usage();
    }

    // output file
    let mut out_file: Option<std::fs::File> = None;
    if let Some(o) = output.as_deref()
        && o != "-"
    {
        match std::fs::File::create(o) {
            Ok(f) => out_file = Some(f),
            Err(e) => {
                err(&format!("Cannot open \"{o}\" for writing.: {}", errstr(e.raw_os_error().unwrap_or(EINVAL))));
                return 1;
            }
        }
    }

    if opt_n_bins <= 0 || full_width {
        let columns = terminal_columns();
        opt_n_bins = if columns > 60 { columns - 40 } else { 40 };
    }

    let names: Vec<String> = match &file_list {
        Some(l) => match read_file_list(l) {
            Ok(v) => v,
            Err(errno) => {
                err(&format!("Cannot open file list \"{l}\".: {}", errstr(errno)));
                return 1;
            }
        },
        None => parsed.operands.iter().map(|a| String::from_utf8_lossy(a).into_owned()).collect(),
    };

    // open every input; the region's iterator on each
    let mut files: Vec<Input> = Vec::new();
    // data[0]->iter: (tid, beg, end) as the iterator keeps them
    let mut iter0: Option<(i32, i64, i64)> = None;
    for name in &names {
        let (mut rd, mut hdr) = match crate::view::open_bam_or_cram(name, 0, reference.as_deref()) {
            Ok(x) => x,
            Err((0, e)) => {
                // hts_open_format's line: printed by the open itself when hts_hopen failed (an io::Error's text
                // otherwise, with Rust's "(os error N)")
                if e.contains(" (os error ") {
                    hts_err!("[E::hts_open_format] Failed to open file \"{name}\" : {}", io_errstr(&e));
                }
                let e = io_errstr(&e);
                err(&format!("Could not open \"{name}\": {e}"));
                return 1;
            }
            Err((2, _)) => {
                hts_err!("[E::hts_open_format] Failed to open file \"{name}\" : Invalid argument");
                err(&format!("Could not open \"{name}\": Invalid argument"));
                return 1;
            }
            Err(_) => {
                let errno = header_errno(name);
                err(&format!("Could not read header for \"{name}\": {}", errstr(errno)));
                return 1;
            }
        };
        rd.set_filter(filter.as_deref());
        if let Rd::Cram(c) = &mut rd {
            let mut rf = crate::cram::SAM_FLAG
                | crate::cram::SAM_RNAME
                | crate::cram::SAM_POS
                | crate::cram::SAM_MAPQ
                | crate::cram::SAM_CIGAR
                | crate::cram::SAM_SEQ;
            if min_baseq != 0 {
                rf |= crate::cram::SAM_QUAL;
            }
            c.set_required_fields(rf);
            c.decode_md = 0;
        }
        let mut f = InFile { rd, it: None, idx: None };
        if let Some(r) = &reg {
            let bad_region = || {
                err(&format!(
                    "Failed to parse region \"{}\". Check the region format or region name presence in the file \"{name}\"",
                    String::from_utf8_lossy(r)
                ));
            };
            let no_index = |errno| err(&format!("Failed to load index for \"{name}\": {}", errstr(errno)));
            let it_pos;
            if let Rd::Cram(c) = &mut f.rd {
                if !c.load_index(name, None) {
                    no_index(ENOENT);
                    return 1;
                }
                // cram_itr_query keeps the parsed tid/beg/end (the special regions too)
                let p = match r.as_slice() {
                    b"." => Some((-3, 0, 0)),
                    b"*" => Some((-2, 0, 0)),
                    _ => parse_region(r, &mut hdr),
                };
                match crate::view::cram_query(c, &mut hdr, r) {
                    Some(true) => f.it = Some(ItState::Cram),
                    Some(false) => f.it = Some(ItState::Finished),
                    None => {
                        bad_region();
                        return 1;
                    }
                }
                it_pos = p.unwrap_or((0, 0, 0));
            } else {
                let idx = match Index::load_for(name) {
                    Ok(idx) => idx,
                    Err(errno) => {
                        no_index(errno);
                        return 1;
                    }
                };
                let p = match r.as_slice() {
                    b"." | b"*" => (0, 0, 0),
                    _ => match parse_region(r, &mut hdr) {
                        Some((tid, beg, end)) => {
                            if tid >= 0 && (tid as usize) >= idx.refs.len() {
                                (0, 0, 0)
                            } else {
                                let beg = beg.max(0);
                                if end < beg {
                                    bad_region();
                                    return 1;
                                }
                                (tid, beg, end)
                            }
                        }
                        None => (0, 0, 0),
                    },
                };
                match itr_querys(&idx, &mut hdr, r) {
                    Some(it) => f.it = Some(it),
                    None => {
                        bad_region();
                        return 1;
                    }
                }
                f.idx = Some(idx);
                it_pos = p;
            }
            if iter0.is_none() {
                iter0 = Some(it_pos);
            }
        }
        files.push(Input { f, hdr });
    }

    let h = files[0].hdr.clone_for_format();
    let n_targets = h.n_targets();
    let mut stats = vec![Stats::default(); n_targets.max(0) as usize];

    let mut n_bins: i64 = opt_n_bins as i64;
    if let Some((tid, beg, end)) = iter0
        && tid >= 0
        && (tid as usize) < stats.len()
    {
        let s = &mut stats[tid as usize];
        s.beg = beg;
        s.end = end;
        if s.end == HTS_POS_MAX {
            s.end = h.lens[tid as usize] as i64;
        }
        if opt_n_bins as i64 > s.end - s.beg {
            n_bins = s.end - s.beg;
        }
        s.bin_width = (s.end - s.beg).checked_div(if n_bins > 0 { n_bins } else { 1 }).unwrap_or(0);
    }

    let n_files = files.len();
    let mut mplp = Mplp::new(n_files);
    if max_depth > 0 {
        mplp.set_maxcnt(max_depth);
    } else if max_depth == 0 {
        mplp.set_maxcnt(i32::MAX);
    }
    let mut inputs = Inputs { files, stats, min_mapq, min_len, fail_flags, required_flags };

    let mut hist = vec![0u32; opt_n_bins.max(0) as usize];
    let mut n_plp = vec![0i32; n_files];
    let mut o: Vec<u8> = Vec::with_capacity(1 << 16);
    let mut status = 0;
    let mut tid: i32 = -1;
    let mut old_tid: i32 = -1;
    let mut pos: i64 = 0;
    let mut current_bin: i64 = 0;
    let mut value_warning = false;
    let mut header = print_header;

    let ret = loop {
        let ret = mplp.auto(&mut inputs, &mut tid, &mut pos, &mut n_plp);
        if ret <= 0 {
            break ret;
        }
        if tid < 0 || tid >= n_targets {
            continue;
        }
        let t = tid as usize;
        if tid != old_tid {
            if old_tid >= 0 {
                let ot = old_tid as usize;
                if print_histogram {
                    print_hist(&mut o, &h, &inputs.stats[ot], ot, &hist, n_bins, full_utf, plot_coverage);
                    o.push(b'\n');
                } else if print_tabular {
                    tabular_line(&mut o, &h, &inputs.stats[ot], ot, &mut header);
                }
                if print_histogram {
                    hist.iter_mut().for_each(|x| *x = 0);
                }
            }
            let s = &mut inputs.stats[t];
            s.covered = true;
            if reg.is_none() {
                s.end = h.lens[t] as i64;
            }
            if print_histogram {
                n_bins = if opt_n_bins as i64 > s.end - s.beg { s.end - s.beg } else { opt_n_bins as i64 };
                s.bin_width = (s.end - s.beg).checked_div(n_bins).unwrap_or(0);
            }
            old_tid = tid;
        }
        let (sbeg, send, bw) = {
            let s = &inputs.stats[t];
            (s.beg, s.end, s.bin_width)
        };
        if pos < sbeg || pos >= send {
            continue;
        }
        if print_histogram {
            current_bin = (pos - sbeg).checked_div(bw).unwrap_or(0);
        }
        let mut count_base = false;
        let mut summed_baseq: u64 = 0;
        let mut quality_bases: u64 = 0;
        let mut depth: u64 = 0;
        for (i, &np) in n_plp.iter().enumerate() {
            let mut depth_at_pos = np;
            for p in mplp.column(i, np.max(0) as usize) {
                let b = &mplp.slab.nodes[p.node].b;
                if p.is_del || p.is_refskip {
                    depth_at_pos -= 1;
                } else if p.qpos < b.l_qseq {
                    let q = b.data[b.qual_off() + p.qpos as usize];
                    if (q as i32) < min_baseq {
                        depth_at_pos -= 1;
                    } else {
                        summed_baseq += q as u64;
                        quality_bases += 1;
                    }
                } else {
                    value_warning = true;
                }
            }
            if depth_at_pos > 0 {
                count_base = true;
                depth += depth_at_pos as u64;
            }
            if current_bin < n_bins && plot_coverage {
                let hb = &mut hist[current_bin as usize];
                *hb = hb.wrapping_add(depth_at_pos as u32);
            }
        }
        if count_base && depth >= mindepth {
            let s = &mut inputs.stats[t];
            s.summed_coverage += depth;
            s.summed_baseq += summed_baseq;
            s.quality_bases += quality_bases;
            s.n_covered_bases += 1;
            if print_histogram && current_bin < n_bins && !plot_coverage {
                hist[current_bin as usize] += 1;
            }
        }
        if o.len() >= 1 << 16 {
            if write_out(&mut out_file, &o).is_err() {
                return 1;
            }
            o.clear();
        }
    };

    if ret < 0 {
        status = 1;
    } else {
        if tid == -1
            && let Some(r) = &reg
            && r.first() != Some(&b'*')
        {
            tid = iter0.map(|x| x.0).unwrap_or(-1);
        }
        if tid >= 0 && tid < n_targets {
            let t = tid as usize;
            if print_histogram {
                print_hist(&mut o, &h, &inputs.stats[t], t, &hist, n_bins, full_utf, plot_coverage);
            } else if print_tabular {
                tabular_line(&mut o, &h, &inputs.stats[t], t, &mut header);
            }
        }
        if reg.is_none() && print_tabular {
            for i in 0..n_targets as usize {
                if !inputs.stats[i].covered {
                    inputs.stats[i].end = h.lens[i] as i64;
                    tabular_line(&mut o, &h, &inputs.stats[i], i, &mut header);
                }
            }
        }
    }
    if write_out(&mut out_file, &o).is_err() {
        return 1;
    }
    if status == 0 && value_warning {
        err("Warning:  Missing quality values in alignments.  Mean base quality calculated only on available values.");
    }
    drop(inputs);
    status
}

fn write_out(f: &mut Option<std::fs::File>, o: &[u8]) -> std::io::Result<()> {
    match f {
        Some(f) => f.write_all(o),
        None => {
            let mut s = std::io::stdout().lock();
            s.write_all(o)?;
            s.flush()
        }
    }
}

/// The errno sam_hdr_read leaves when the header cannot be read: EPIPE for an empty file, ENOEXEC for a format
/// that holds no alignments, and for SAM text the ENOTTY stdio left behind.
fn header_errno(name: &str) -> i32 {
    if name == "-" {
        return ENOEXEC;
    }
    match crate::textin::open_detect(name) {
        Ok((crate::textin::Kind::Empty, false, _)) => EPIPE,
        Ok((crate::textin::Kind::Sam, _, _)) => ENOTTY,
        _ => ENOEXEC,
    }
}
