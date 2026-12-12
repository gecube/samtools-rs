//! samtools 1.25 (slice 1: view, index, idxstats, flagstat, quickcheck) over noodles.

mod bam;
mod cmds;
mod getopt;
mod hts;
mod index;
mod khash;
mod numfmt;
mod out;
mod parsam;
mod region;
mod samfmt;
mod view;

use std::os::unix::ffi::OsStrExt;

unsafe extern "C" {
    fn signal(sig: i32, handler: usize) -> usize;
}

fn main() {
    // Like the C tool, die on SIGPIPE (`samtools view | head`) instead of failing writes with EPIPE.
    // SAFETY: SIGPIPE (13) back to SIG_DFL (0) before any thread or I/O exists.
    unsafe {
        signal(13, 0);
    }
    let args: Vec<Vec<u8>> = std::env::args_os().map(|a| a.as_bytes().to_vec()).collect();
    if args.len() < 2 {
        eprintln!("\nProgram: samtools (Tools for alignments in the SAM format)\nVersion: 1.25 (Rust port)\n\nUsage:   samtools <command> [options]\n");
        std::process::exit(1);
    }
    let sub = &args[1..];
    let code = match args[1].as_slice() {
        b"view" => view::main(sub),
        b"index" => cmds::index(sub),
        b"idxstats" => cmds::idxstats(sub),
        b"flagstat" => cmds::flagstat(sub),
        b"quickcheck" => cmds::quickcheck(sub),
        b"version" | b"--version" => {
            println!("samtools 1.25 (Rust port over noodles)");
            0
        }
        other => {
            eprintln!("[main] unrecognized command '{}'", String::from_utf8_lossy(other));
            1
        }
    };
    std::process::exit(code);
}
