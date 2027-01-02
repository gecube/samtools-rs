//! Opt-in accelerations, chosen by the environment variable SAMTOOLS_RS_ACCEL: a comma-separated list of names
//! (`neon`: the NEON SIMD kernels; `gvcf`: reserved for a gVCF fast path; `bgzf`: BAM and BGZF input read by the
//! port's own multithreaded reader, crate::bgzf_mt, with -@: batches of blocks inflated with libdeflate on the
//! threads, read ahead in proportion to -@; `dense`: `samtools sort` holds its records packed, crate::sortmem;
//! `all`: every one). Unset, empty or
//! unknown names leave the scalar code exactly as it is. Every acceleration gives the same output, stderr and exit
//! status as the scalar code; the switch is not a command-line option so that the samtools/bcftools CLIs stay as
//! they are. The variable is read once, at startup.

use std::sync::OnceLock;

pub const NEON: u32 = 1 << 0;
pub const GVCF: u32 = 1 << 1;
pub const BGZF: u32 = 1 << 2;
pub const DENSE: u32 = 1 << 3;

static FLAGS: OnceLock<u32> = OnceLock::new();

/// The flags a SAMTOOLS_RS_ACCEL value asks for (names are case-insensitive; surrounding spaces are ignored).
pub fn parse(v: &str) -> u32 {
    let mut f = 0;
    for name in v.split(',') {
        match name.trim().to_ascii_lowercase().as_str() {
            "neon" => f |= NEON,
            "gvcf" => f |= GVCF,
            "bgzf" => f |= BGZF,
            "dense" => f |= DENSE,
            "all" => f |= NEON | GVCF | BGZF | DENSE,
            _ => {}
        }
    }
    f
}

/// Reads SAMTOOLS_RS_ACCEL (once; later calls return the first answer).
pub fn init() -> u32 {
    *FLAGS.get_or_init(|| std::env::var("SAMTOOLS_RS_ACCEL").map(|v| parse(&v)).unwrap_or(0))
}

/// BGZF input with -@ read by crate::bgzf_mt (without the flag: noodles' multithreaded reader).
pub fn bgzf() -> bool {
    init() & BGZF != 0
}

/// samtools sort's records packed in memory (crate::sortmem::Dense).
pub fn dense() -> bool {
    init() & DENSE != 0
}

/// The NEON kernels: asked for, and the target has NEON (elsewhere the scalar code runs).
pub fn neon() -> bool {
    cfg!(target_arch = "aarch64") && init() & NEON != 0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names() {
        assert_eq!(parse(""), 0);
        assert_eq!(parse("neon"), NEON);
        assert_eq!(parse(" NEON , gvcf"), NEON | GVCF);
        assert_eq!(parse("all"), NEON | GVCF | BGZF | DENSE);
        assert_eq!(parse("Bgzf"), BGZF);
        assert_eq!(parse("dense"), DENSE);
        assert_eq!(parse("avx2,foo,,"), 0);
    }
}
