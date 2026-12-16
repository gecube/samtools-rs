//! samtools fastq-parts (not in samtools): GenACGT's unpack of a BAM or CRAM in parts, in one read of the input.
//!
//! GenACGT runs, for each part i of N, `view -u -e <part i's key range> in | collate -u -O -n K - collate<i> |
//! fastq -n -F 0x900 -c 1 -1 part<i>_R1.fastq.gz -2 part<i>_R2.fastq.gz -0 /dev/null -s part<i>_single.fastq.gz -`:
//! N readers each decoding the whole file. Here the file is decoded once, each read goes to the part its pair key
//! picks (the same key: the smaller of pos and mpos, 1-based as `view -e` reads them, modulo 100, on the same edges),
//! into that part's own set of collate temporary files (`collate<i>.NNNN.bam`, K of them, the same hash), and each
//! part's second pass runs collate's sort and fastq's writer in one thread per part. A part's reads reach its
//! collate in the order its `view -e` would have given them, so its files are the same, byte for byte.

use std::sync::Mutex;

use crate::bam::Record;
use crate::collate::Bins;
use crate::fastq::FastqWriter;
use crate::getopt::{GetoptError, HasArg::*, getopt_long, lo};
use crate::samin::AlnIn;

fn usage() -> i32 {
    eprint!(
        "Usage: samtools fastq-parts [options...] <in.bam|in.cram> <outdir>\n\n\
         Writes <outdir>/part<i>_R1.fastq.gz, part<i>_R2.fastq.gz and part<i>_single.fastq.gz, i = 1..N, as GenACGT's\n\
         per-part `view -e | collate | fastq` would, reading the input once.\n\n\
         Options:\n\
         \x20 -p INT     Number of parts (1-20) [1]\n\
         \x20 --unplaced-share FLOAT\n\
         \x20            Share of reads with no position (part 1's extra) [0]\n\
         \x20 -n INT     Collate temporary files per part [64]\n\
         \x20 -T DIR     Directory for the temporary files collate<i>.NNNN.bam [outdir]\n\
         \x20 -@ INT     Threads decoding the input and compressing temporary files [0]\n\
         \x20 --fastq-threads INT\n\
         \x20            Threads compressing each part's FASTQ (fastq -@) [2]\n\
         \x20 -c INT     FASTQ gzip level (fastq -c) [1]\n\
         \x20 --reference FILE\n\
         \x20            Reference for a CRAM input\n"
    );
    1
}

/// Pipelines.unpackEdges: the edges of the parts on the key's 100 values; part 1 takes fewer when it also gets the
/// unplaced pairs (key 0).
pub fn edges(parts: usize, unplaced_share: f64) -> Vec<i64> {
    let n = parts.clamp(1, 20) as i64;
    let u = unplaced_share.clamp(0.0, 0.9);
    if n <= 1 {
        return vec![0, 100];
    }
    let first = ((100.0 * (1.0 / n as f64 - u) / (1.0 - u)).round() as i64).max(1).min(100 - (n - 1));
    let mut e = vec![0];
    e.extend((0..n).map(|i| first + (100 - first) * i / (n - 1)));
    e
}

/// Pipelines.pairKey, `((pos < mpos) * pos + (pos >= mpos) * mpos) % 100` with pos and mpos as `view -e` gives them.
pub fn pair_key(b: &Record) -> i64 {
    let (p, m) = (b.pos as i64 + 1, b.mpos as i64 + 1);
    (if p < m { p } else { m }) % 100
}

/// The part (0-based) of `key`: [edges[i], edges[i + 1]), the first below edges[1], the last from edges[n - 1].
fn part_of(key: i64, e: &[i64]) -> usize {
    let n = e.len() - 1;
    (1..n).take_while(|&i| key >= e[i]).count()
}

#[cfg(target_os = "macos")]
const RLIMIT_NOFILE: i32 = 8;
#[cfg(not(target_os = "macos"))]
const RLIMIT_NOFILE: i32 = 7;

#[repr(C)]
struct Rlimit {
    cur: u64,
    max: u64,
}

unsafe extern "C" {
    fn getrlimit(resource: i32, rlp: *mut Rlimit) -> i32;
    fn setrlimit(resource: i32, rlp: *const Rlimit) -> i32;
}

/// N parts × K temporary files open at once: the descriptor limit raised toward its hard limit when it is short.
fn raise_nofile(need: u64) {
    let mut r = Rlimit { cur: 0, max: 0 };
    // SAFETY: plain libc calls on a struct of the C layout.
    unsafe {
        if getrlimit(RLIMIT_NOFILE, &mut r) != 0 || r.cur >= need {
            return;
        }
        let want = Rlimit { cur: need.max(10240).min(r.max), max: r.max };
        if setrlimit(RLIMIT_NOFILE, &want) != 0 {
            eprintln!("samtools fastq-parts: {need} files must be open at once and the limit is {}", r.cur);
        }
    }
}

pub fn fastq_parts_main(args: &[Vec<u8>]) -> i32 {
    let longs = vec![lo("reference", Required, 2005), lo("unplaced-share", Required, 3001), lo("fastq-threads", Required, 3002), lo("samtools", Required, 3003)];
    let p = match getopt_long(args, "p:n:T:@:c:", &longs) {
        Ok(p) => p,
        Err(GetoptError::Unknown(..)) | Err(GetoptError::MissingArg) => return usage(),
    };
    let (mut parts, mut share, mut n_files, mut threads, mut fq_threads, mut level) = (1usize, 0f64, 64usize, 0usize, 2usize, 1u8);
    let mut tmp: Option<String> = None;
    let mut reference: Option<String> = None;
    let mut samtools: Option<String> = None;
    let num = |a: &[u8]| String::from_utf8_lossy(a).trim().parse::<f64>().ok();
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        let v = num(&a);
        match c {
            c if c == b'p' as i32 => parts = v.unwrap_or(0.0) as usize,
            c if c == b'n' as i32 => n_files = v.unwrap_or(0.0) as usize,
            c if c == b'@' as i32 => threads = v.unwrap_or(0.0).max(0.0) as usize,
            c if c == b'c' as i32 => level = v.unwrap_or(1.0).clamp(0.0, 9.0) as u8,
            c if c == b'T' as i32 => tmp = Some(String::from_utf8_lossy(&a).into_owned()),
            2005 => reference = Some(String::from_utf8_lossy(&a).into_owned()),
            3001 => share = v.unwrap_or(0.0),
            3002 => fq_threads = v.unwrap_or(0.0).max(0.0) as usize,
            3003 => samtools = Some(String::from_utf8_lossy(&a).into_owned()),
            _ => return usage(),
        }
    }
    if p.operands.len() != 2 || !(1..=20).contains(&parts) || n_files < 1 {
        return usage();
    }
    let input = String::from_utf8_lossy(&p.operands[0]).into_owned();
    let outdir = String::from_utf8_lossy(&p.operands[1]).into_owned();
    let tmp = tmp.unwrap_or_else(|| outdir.clone());
    let e = edges(parts, share);
    raise_nofile((parts * (n_files + 4) + 64) as u64);

    let mut rd = match AlnIn::open_ref(&input, threads, reference.as_deref()) {
        Ok(r) => r,
        Err(_) => {
            eprintln!("samtools fastq-parts: Cannot open input file \"{input}\"");
            return 1;
        }
    };
    if threads > 0 {
        rd.set_cram_threads(threads, crate::cram::qsize_pool(threads));
    }
    let Ok(h) = rd.read_header() else {
        eprintln!("Couldn't read header for '{input}'");
        return 1;
    };
    let mut hdr = Vec::new();
    if h.write_bam(&mut hdr).is_err() {
        return 1;
    }
    // The first pass: one reader, every part's temporary files on one compressing pool.
    let pool = if threads > 0 { Some(crate::out::Deflater::shared(threads, Some(1))) } else { None };
    let mut sets: Vec<Bins> = Vec::with_capacity(parts);
    for i in 0..parts {
        match Bins::create(&format!("{tmp}/collate{}", i + 1), n_files, &hdr, pool.as_ref()) {
            Ok(b) => sets.push(b),
            Err(()) => {
                sets.iter_mut().for_each(Bins::abandon);
                return 1;
            }
        }
    }
    let mut b = Record::default();
    let mut counts = vec![0u64; parts];
    loop {
        match rd.read(&h, &mut b) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => {
                eprintln!("Error reading input file");
                sets.iter_mut().for_each(Bins::abandon);
                return 1;
            }
        }
        let i = part_of(pair_key(&b), &e);
        counts[i] += 1;
        if sets[i].push(&b).is_err() {
            sets.iter_mut().for_each(Bins::abandon);
            return 1;
        }
    }
    for s in sets.iter_mut() {
        if s.close().is_err() {
            return 1;
        }
    }
    drop(rd);
    drop(pool);
    eprintln!("[fastq-parts] edges {e:?}, reads per part {counts:?}");

    // The second pass: each part's collate order straight into its fastq writer, the parts side by side.
    let failed = Mutex::new(false);
    std::thread::scope(|sc| {
        for (i, mut set) in sets.into_iter().enumerate() {
            let failed = &failed;
            let outdir = &outdir;
            let samtools = samtools.as_deref();
            let hdr = &hdr;
            sc.spawn(move || {
                let f = |s: &str| format!("{outdir}/part{}_{s}.fastq.gz", i + 1).into_bytes();
                let fq: Vec<Vec<u8>> = vec![
                    b"fastq".to_vec(),
                    b"-n".to_vec(),
                    b"-F".to_vec(),
                    b"0x900".to_vec(),
                    b"-@".to_vec(),
                    fq_threads.to_string().into_bytes(),
                    b"-c".to_vec(),
                    level.to_string().into_bytes(),
                    b"-1".to_vec(),
                    f("R1"),
                    b"-2".to_vec(),
                    f("R2"),
                    b"-0".to_vec(),
                    b"/dev/null".to_vec(),
                    b"-s".to_vec(),
                    f("single"),
                    b"-".to_vec(),
                ];
                let ok = match samtools {
                    Some(exe) => pipe_to(exe, &fq, hdr, &mut set),
                    None => match FastqWriter::new(&fq) {
                        Ok(w) => w.run(&mut |r: &mut Record| set.next_into(0, r)),
                        Err(_) => false,
                    },
                };
                if !ok {
                    *failed.lock().unwrap() = true;
                }
            });
        }
    });
    if *failed.lock().unwrap() { 1 } else { 0 }
}

/// A part's collated reads as `collate -u -O` writes them (uncompressed BGZF BAM) into `exe fastq ...`'s input.
fn pipe_to(exe: &str, fq: &[Vec<u8>], hdr: &[u8], set: &mut Bins) -> bool {
    use std::os::unix::ffi::OsStrExt;
    let args: Vec<&std::ffi::OsStr> = fq.iter().map(|a| std::ffi::OsStr::from_bytes(a)).collect();
    let mut child = match std::process::Command::new(exe).args(&args).stdin(std::process::Stdio::piped()).spawn() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("samtools fastq-parts: cannot run {exe}: {e}");
            return false;
        }
    };
    let stdin = child.stdin.take().unwrap();
    let mut out = crate::out::BgzfOut::new(Box::new(std::io::BufWriter::with_capacity(1 << 16, stdin)), Some(0), 0);
    let mut fed = out.write_all(hdr).and_then(|_| out.flush_block()).is_ok();
    let mut buf = Vec::with_capacity(1 << 17);
    let mut b = Record::default();
    while fed {
        match set.next_into(0, &mut b) {
            Ok(true) => {}
            Ok(false) => break,
            Err(()) => {
                fed = false;
                break;
            }
        }
        fed = b.write_bam(&mut buf).is_ok();
        if buf.len() >= 1 << 16 {
            fed = fed && out.write_bam_records(&buf).is_ok();
            buf.clear();
        }
    }
    fed = fed && out.write_bam_records(&buf).is_ok() && out.finish().is_ok();
    let status = child.wait().map(|s| s.success()).unwrap_or(false);
    fed && status
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn edges_as_genacgt() {
        // Pipelines.unpackEdges: 6 parts, no unplaced reads; 4 parts with 8% unplaced.
        assert_eq!(edges(6, 0.0), vec![0, 17, 33, 50, 66, 83, 100]);
        assert_eq!(edges(1, 0.0), vec![0, 100]);
        assert_eq!(edges(2, 0.0), vec![0, 50, 100]);
        assert_eq!(edges(4, 0.08), vec![0, 18, 45, 72, 100]);
        for n in 2..=20 {
            let e = edges(n, 0.3);
            assert_eq!((e.len(), e[0], e[n]), (n + 1, 0, 100));
            assert!(e.windows(2).all(|w| w[0] < w[1]));
            for k in 0..100 {
                let i = part_of(k, &e);
                assert!(e[i] <= k && k < e[i + 1]);
            }
        }
    }
}
