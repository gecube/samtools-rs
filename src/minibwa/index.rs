//! index.c: `minibwa index`: the .l2b, then the BWT and sampled suffix array of both strands (.mbw). The default
//! builder sorts suffixes in memory (libsais.rs); -l builds the BWT in blocks with little memory (bwtlow.rs). Both give
//! the C's bytes, which depend on the sequence only.

use crate::bwt::{Bwt, Encoder};
use crate::ketopt::{ketopt, Ketopt, LongOpt, NO_ARG};
use crate::l2b::L2b;
use crate::util::{c_atoi, c_atol, die_abort, die_div_zero, die_segv, parse_num};

/// sa_to_bwt + mb_bwt_init_from_raw over the suffix array of seq (both strands): the BWT symbols replace seq,
/// every (1<<sa_bit)-th SA value is kept.
fn bwt_from_sa<I: crate::libsais::SInt>(seq: &mut Vec<u8>, sa_bit: u32) -> Bwt {
    const FS: usize = 10000;
    let len = seq.len();
    // as the C: len + fs + 1 entries, the suffix array from a[1], a[0] = len (the sentinel suffix)
    let mut a: Vec<I> = vec![I::w(0); len + FS + 1];
    crate::libsais::libsais(seq, &mut a[1..], FS);
    a[0] = I::w(len as isize);
    let n_ssa = (len + (1usize << sa_bit)) >> sa_bit;
    let mut ssa = vec![0u64; n_ssa];
    let mask = (1usize << sa_bit) - 1;
    let mut primary = usize::MAX;
    // sa_to_bwt: a[i] becomes the BWT symbol of row i, then the symbols (all rows but the primary) into seq
    for i in 0..=len {
        let v = a[i].r() as usize;
        if i & mask == 0 {
            ssa[i >> sa_bit] = v as u64;
        }
        if v == 0 {
            primary = i;
        } else {
            a[i] = I::w(seq[v - 1] as isize);
        }
    }
    ssa[0] = u64::MAX;
    assert!(primary != usize::MAX);
    let mut k = 0usize;
    for i in 0..=len {
        if i != primary {
            seq[k] = a[i].r() as u8;
            k += 1;
        }
    }
    drop(a);
    let mut enc = Encoder::new(len as u64);
    for &c in seq.iter() {
        enc.push(c);
    }
    let mut bwt = enc.finish(primary as u64);
    bwt.sa_bit = sa_bit;
    bwt.n_sa = n_ssa as u64;
    bwt.sa = crate::bwt::SaStore::Wide(ssa.into());
    bwt
}

/// mb_bwt_libsais (non-methylation): forward then reverse-complement strand, sorted in memory.
pub fn bwt_default(l2b: &L2b, sa_bit: u32) -> Bwt {
    const FS: usize = 10000;
    let tot = l2b.tot_len as usize;
    let len = tot * 2;
    let mut seq = vec![0u8; len];
    for i in 0..tot {
        seq[i] = l2b.get0(i as u64);
    }
    for i in 0..tot {
        seq[tot + i] = 3 - l2b.get0((tot - 1 - i) as u64);
    }
    if len + FS < i32::MAX as usize {
        bwt_from_sa::<i32>(&mut seq, sa_bit)
    } else {
        bwt_from_sa::<i64>(&mut seq, sa_bit)
    }
}

fn usage_index(to_stdout: bool, seed: u64, sa_bit: i32) -> i32 {
    let s = format!(
        "Usage: minibwa index [options] <in.fasta> [out.prefix]\nOptions:\n  -s INT    random seed for amibiguous bases [{}]\n  -u INT    SA sample rate at 1/(1<<INT) [{}]\n  -l        low-memory GPL'd algorithm for BWT construction\n  -b NUM    block size (effective with -l) [10m]\n  --meth    build FM-index for BS-seq mapping\n  --help    print this help message\n",
        seed, sa_bit
    );
    if to_stdout {
        print!("{s}");
        0
    } else {
        eprint!("{s}");
        1
    }
}

/// main_index
pub fn main_index(mut argv: Vec<Vec<u8>>) -> i32 {
    let lo = [LongOpt { name: b"help", has_arg: NO_ARG, val: 901 }, LongOpt { name: b"meth", has_arg: NO_ARG, val: 902 }];
    let mut o = Ketopt::new();
    let (mut low_mem, mut sa_bit, mut n_thread) = (false, 4i32, 4i32);
    let mut block_size: i64 = 10000000;
    let mut seed: u64 = 11;
    loop {
        let c = ketopt(&mut o, &mut argv, true, b"ls:u:b:t:", &lo);
        if c < 0 {
            break;
        }
        let arg = o.arg.clone().unwrap_or_default();
        match c {
            x if x == b't' as i32 => n_thread = c_atoi(&arg),
            x if x == b'l' as i32 => low_mem = true,
            x if x == b'b' as i32 => block_size = parse_num(&arg).0,
            x if x == b'u' as i32 => sa_bit = c_atoi(&arg),
            x if x == b's' as i32 => seed = c_atol(&arg) as u64,
            901 => return usage_index(true, seed, sa_bit),
            902 => {
                eprintln!("minibwa index: option not supported by this port");
                return 1;
            }
            _ => {}
        }
    }
    if argv.len() - o.ind == 0 {
        return usage_index(false, seed, sa_bit);
    }
    let prefix = if o.ind + 1 < argv.len() { argv[o.ind + 1].clone() } else { argv[o.ind].clone() };
    let fn_l2b = [crate::format::cs(&prefix), b".l2b"].concat();
    let fn_bwt = [crate::format::cs(&prefix), b".mbw"].concat();
    let l2b = match L2b::import(&argv[o.ind], seed) {
        Some(x) => x,
        None => {
            eprintln!("[E::main_index] failed to read the genome FASTA. ABORT!");
            die_abort();
        }
    };
    if !(0..=63).contains(&sa_bit) {
        die_abort();
    }
    let sa_bit = sa_bit as u32;
    if low_mem {
        // The C's bwtgen fails on tiny texts, after writing its .pac input under the .l2b name: it crashes on an
        // empty one, and on 18 symbols; with a first block (the -b size as an unsigned int, capped by the text
        // length; 0 for no cap) under 16 symbols it gives up with exit 1. Mirrored here; the rest of its crashes on
        // tiny inputs with tiny -b values are not (NOTES.md).
        let tl = l2b.tot_len * 2;
        let b = block_size as i32 as u32 as u64;
        if l2b.tot_len == 0 {
            let _ = l2b.save_pac(&fn_l2b);
            die_div_zero();
        }
        if b != 0 && tl == 18 {
            let _ = l2b.save_pac(&fn_l2b);
            die_segv();
        }
        if b != 0 && b.min(tl) < 16 {
            let _ = l2b.save_pac(&fn_l2b);
            eprintln!("BWTIncSetBuildSizeAndTextAddr(): Not enough space allocated to continue construction!");
            std::process::exit(1);
        }
        // the C ignores failures to write (exit 0)
        let _ = l2b.save(&fn_l2b);
        let bwt = crate::bwtlow::build(&l2b, sa_bit, block_size, n_thread.max(1) as usize);
        let _ = bwt.save(&fn_bwt);
    } else {
        let _ = l2b.save(&fn_l2b);
        let bwt = bwt_default(&l2b, sa_bit);
        let _ = bwt.save(&fn_bwt);
    }
    0
}
