//! VCF/BCF and the bcftools commands of slice 4 (bcftools 1.25 over htslib 1.25's vcf.c), ported from htslib and
//! bcftools following the Go port's internal/vcf and cmd/bcftools.

pub mod cmd;
pub mod cmd2;
pub mod csi;
pub mod filter;
pub mod hdr;
pub mod io;
pub mod rec;
pub mod regions;
pub mod text;
