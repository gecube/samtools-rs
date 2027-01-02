//! samtools 1.25 (slice 1: view, index, idxstats, flagstat, quickcheck) over noodles.

/// hts_log_error / hts_log_warning / hts_log_info: eprintln! when hts_verbose lets the severity through.
macro_rules! hts_err {
    ($($t:tt)*) => { if crate::htslog::log_enabled(1) { eprintln!($($t)*) } };
}
macro_rules! hts_warn {
    ($($t:tt)*) => { if crate::htslog::log_enabled(3) { eprintln!($($t)*) } };
}
macro_rules! hts_info {
    ($($t:tt)*) => { if crate::htslog::log_enabled(4) { eprintln!($($t)*) } };
}

#[cfg(target_os = "macos")]
#[global_allocator]
static ALLOC: bigalloc::Big = bigalloc::Big::new();

mod accel;
mod alnout;
mod bam;
mod bedidx;
#[cfg(target_os = "macos")]
mod bigalloc;
mod bgzf_mt;
mod catrh;
mod cmds;
mod collate;
mod conc;
mod coverage;
mod cram;
mod expr;
mod faidx;
mod fastq;
mod fixmate;
mod fixmate_core;
mod getopt;
mod hrecs;
mod hts;
mod htslog;
mod idxload;
mod import;
mod index;
mod khash;
mod markdup;
mod numfmt;
mod out;
mod parsam;
mod plcmd;
mod posixre;
mod region;
mod samfmt;
mod samin;
mod samparse;
mod seqtext;
mod sort;
mod sortmem;
mod tempfile;
mod textin;
mod tmpfile;
mod tpool;
mod usage;
mod vcf;
mod view;

use std::os::unix::ffi::OsStrExt;
use std::sync::OnceLock;

static ARGV: OnceLock<Vec<Vec<u8>>> = OnceLock::new();

/// stringify_argv(argc+1, argv-1): the whole command line, tabs turned into spaces (for @PG CL).
pub fn arg_list() -> Vec<u8> {
    let mut o = Vec::new();
    for (i, a) in ARGV.get().map(|v| v.as_slice()).unwrap_or(&[]).iter().enumerate() {
        if i > 0 {
            o.push(b' ');
        }
        o.extend(a.iter().map(|&c| if c == b'\t' { b' ' } else { c }));
    }
    o
}

unsafe extern "C" {
    fn signal(sig: i32, handler: usize) -> usize;
}

fn main() {
    // Like the C tool, die on SIGPIPE (`samtools view | head`) instead of failing writes with EPIPE.
    // SAFETY: SIGPIPE (13) back to SIG_DFL (0) before any thread or I/O exists.
    unsafe {
        signal(13, 0);
    }
    // SAMTOOLS_RS_ACCEL, read once at startup
    accel::init();
    let args: Vec<Vec<u8>> = std::env::args_os().map(|a| a.as_bytes().to_vec()).collect();
    let _ = ARGV.set(args.clone());
    // One binary, two tools: built as `samtools` and as `bcftools` (Cargo.toml), dispatched on argv[0] as the
    // harness and a shell call them.
    if args.first().map(|a| a.rsplit(|&c| c == b'/').next() == Some(b"bcftools".as_slice())).unwrap_or(false) {
        let rest: Vec<String> = args[1..].iter().map(|a| String::from_utf8_lossy(a).into_owned()).collect();
        std::process::exit(vcf::cmd::main(rest));
    }
    if args.len() < 2 {
        std::process::exit(usage::print(usage::MAIN, false, 1));
    }
    // bamtk.c: "samtools help" prints the usage on stdout; "samtools help CMD [...]" runs "samtools CMD" alone, whose
    // usage the command prints
    let mut args = args;
    if args[1].as_slice() == b"help" || args[1].as_slice() == b"--help" {
        if args.len() == 2 {
            std::process::exit(usage::print(usage::MAIN, true, 0));
        }
        args = vec![args[0].clone(), args[2].clone()];
    }
    let sub = &args[1..];
    let code = match args[1].as_slice() {
        b"view" => view::main(sub),
        b"index" => cmds::index(sub),
        b"idxstats" => cmds::idxstats(sub),
        b"flagstat" => cmds::flagstat(sub),
        b"quickcheck" => cmds::quickcheck(sub),
        b"sort" => sort::sort_main(sub),
        b"cat" => catrh::cat_main(sub),
        b"faidx" => faidx::faidx_main(sub),
        b"reheader" => catrh::reheader_main(sub),
        b"merge" => sort::merge_main(sub),
        b"fixmate" => fixmate::fixmate_main(sub),
        b"collate" => collate::collate_main(sub),
        b"fastq" | b"fasta" | b"bam2fq" => fastq::fastq_main(sub),
        b"import" => import::import_main(sub),
        b"markdup" => markdup::markdup_main(sub),
        b"coverage" => coverage::coverage_main(sub),
        b"mpileup" => plcmd::mpileup_main(sub),
        b"version" | b"--version" => {
            println!(
                "samtools 1.25 (samtools-rs {})\nA Rust port of samtools 1.25's command-line interface, its output checked against \
                 samtools 1.25 (https://github.com/gecube/hts-conformance).\nNo htslib inside: BGZF through noodles and \
                 libdeflate 1.27.\nLicense: MIT (https://github.com/gecube/samtools-rs).\nExtensions: markdup sort --rs-also-output",
                env!("CARGO_PKG_VERSION")
            );
            0
        }
        other => {
            eprintln!("[main] unrecognized command '{}'", String::from_utf8_lossy(other));
            1
        }
    };
    std::process::exit(code);
}
