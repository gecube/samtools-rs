//! minibwa r429 (lh3/minibwa 18bd00a, "0.7-r429-dirty") in Rust: `index` and `map`, their output byte for byte the C's.
//! This binary shares no code with the samtools/bcftools one built from src/main.rs.

mod align;
mod bwt;
mod bwtlow;
#[path = "../conc.rs"]
mod conc;
mod cs;
mod format;
mod hit;
mod index;
mod ketopt;
mod kseq;
mod ksw2;
mod l2b;
mod lchain;
mod libsais;
mod mapmain;
mod opt;
mod pe;
mod radix;
mod seed;
mod simd;
mod util;

/// The version the C reports, and writes into @PG VN.
pub const MB_VERSION: &str = "0.7-r429-dirty";

/// kom_verbose: the C's default (3) prints the [M::] progress lines to stderr.
pub const VERBOSE: i32 = 3;

/// What `minibwa version` and `map --version` print: the C's version, naming the port.
pub fn version() -> String {
    format!("{} (samtools-rs {})", MB_VERSION, env!("CARGO_PKG_VERSION"))
}

fn usage(to_stdout: bool, long: bool) -> i32 {
    let mut s = String::from("Usage: minibwa <command> <arguments>\nCommands:\n");
    if long {
        s += "  General:\n    index      index reference FASTA\n    map        read alignment\n    mem        legacy bwa-mem CLI (not recommended)\n    version    print the version number\n";
        s += "  Separate indexing routines:\n    fa2bit     convert FASTA to the long-2bit format\n    genraw     generate BWT from pac with the BWT-SW algorithm\n    raw2bwt    recode bwtgen raw BWT\n    gensa      generate sampled SA from BWT\n    genbwt     generate BWT+SSA from long-2bit with libsais\n";
        s += "  Debugging:\n    bench      performance evaluation\n    fastmap    test seeding strategies\n    getref     get the reference genome from .l2b\n  Help:\n    --help     print this help message\n";
    } else {
        s += "  index      index reference FASTA\n  map        read alignment\n  mem        legacy bwa-mem CLI (not recommended)\n  version    print the version number\n";
    }
    if to_stdout {
        print!("{s}");
        0
    } else {
        eprint!("{s}");
        1
    }
}

fn main() {
    util::realtime();
    util::sigpipe_default();
    let args: Vec<Vec<u8>> = {
        use std::os::unix::ffi::OsStringExt;
        std::env::args_os().map(|a| a.into_vec()).collect()
    };
    if args.len() == 1 {
        std::process::exit(usage(true, false));
    }
    let sub: Vec<Vec<u8>> = args[1..].to_vec();
    let ret = match args[1].as_slice() {
        b"index" => index::main_index(sub),
        b"map" => mapmain::main_map(sub),
        b"--help" => std::process::exit(usage(true, true)),
        b"version" => {
            println!("{}", version());
            std::process::exit(0);
        }
        b"mem" | b"fa2bit" | b"genraw" | b"raw2bwt" | b"genbwt" | b"gensa" | b"getref" | b"bench" | b"fastmap" => {
            eprintln!("minibwa {}: command not supported by this port", String::from_utf8_lossy(&args[1]));
            1
        }
        other => {
            eprintln!("ERROR: unknown command '{}'", String::from_utf8_lossy(format::cs(other)));
            1
        }
    };
    if VERBOSE >= 3 && args.len() > 2 && ret == 0 {
        let mut cmd = String::new();
        for a in &args {
            cmd.push(' ');
            cmd += &String::from_utf8_lossy(a);
        }
        eprintln!("[M::main] Version: {}", MB_VERSION);
        eprintln!("[M::main] CMD:{}", cmd);
        eprintln!(
            "[M::main] Real time: {:.3} sec; CPU: {:.3} sec; Peak RSS: {:.3} GB",
            util::realtime(),
            util::cputime(),
            util::peakrss() as f64 / 1024.0 / 1024.0 / 1024.0
        );
    }
    std::process::exit(ret);
}
