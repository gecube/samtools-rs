//! VCF/BCF and the bcftools commands of slice 4 (bcftools 1.25 over htslib 1.25's vcf.c), ported from htslib and
//! bcftools following the Go port's internal/vcf and cmd/bcftools.

pub mod b2b;
pub mod b2b_indel;
pub mod baq;
#[cfg(target_arch = "aarch64")]
pub mod baq_neon;
pub mod bcfupd;
pub mod call;
pub mod cmd;
pub mod cmd2;
pub mod consensus;
pub mod convert;
pub mod csi;
pub mod filter;
pub mod fuse;
pub mod gvcf;
pub mod hdr;
pub mod io;
pub mod mcall;
pub mod mpileup;
pub mod ploidy;
pub mod plp;
pub mod query;
pub mod rec;
pub mod regidx;
pub mod regions;
pub mod sort;
pub mod text;
pub mod usage;
