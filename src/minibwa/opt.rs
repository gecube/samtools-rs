//! minibwa.h (mb_opt_t, flags) and options.c: defaults, presets and the length-adaptive options.

use crate::util::{fmadd, fmsub};

pub const F_PAF: u64 = 0x1;
pub const F_NO_UNMAP: u64 = 0x2;
pub const F_COPY_COMMENT: u64 = 0x4;
pub const F_PE: u64 = 0x8;
pub const F_LONG: u64 = 0x10;
pub const F_EQX: u64 = 0x20;
pub const F_NO_KALLOC: u64 = 0x40;
pub const F_NO_ALN: u64 = 0x80;
pub const F_PE_PREDEF: u64 = 0x100;
pub const F_WRITE_DS: u64 = 0x200;
pub const F_WRITE_CS: u64 = 0x400;
pub const F_WRITE_MD: u64 = 0x800;
pub const F_2ND_SEQ: u64 = 0x1000;
pub const F_SUPP_SOFT: u64 = 0x2000;
pub const F_ADAP: u64 = 0x4000;
pub const F_PRIMARY5: u64 = 0x8000;
pub const F_NO_PAIRING: u64 = 0x10000;
pub const F_METH: u64 = 0x20000;

#[derive(Clone, Copy, Debug, Default)]
pub struct Opt {
    pub flag: u64,
    pub min_len: i32,
    pub max_sub_occ: i32,
    pub max_occ: i32,
    pub bw: i32,
    pub bw_long: i32,
    pub max_gap: i32,
    pub max_sr_len: i32,
    pub max_chain_skip: i32,
    pub max_chain_iter: i32,
    pub min_chain_score: i32,
    pub chain_gap_scale: f32,
    pub mask_level: f32,
    pub mask_len: i32,
    pub pri_ratio: f32,
    pub best_n: i32,
    pub a: i32,
    pub b: i32,
    pub b_ts: i32,
    pub b_ambi: i32,
    pub q: i32,
    pub q2: i32,
    pub e: i32,
    pub e2: i32,
    pub end_bonus: i32,
    pub min_dp_max: i32,
    pub zdrop: i32,
    pub zdrop_inv: i32,
    pub min_ksw_len: i32,
    pub max_pe_ins: i32,
    pub max_rescue: i32,
    pub pen_unpair: i32,
    pub pe_avg: i32,
    pub pe_std: i32,
    pub pe_lo: i32,
    pub pe_hi: i32,
    pub sb_len: i32,
    pub sb_seq: i32,
    pub n_thread: i32,
    pub out_n: i32,
    pub out_s: f32,
    pub seed: i32,
    pub xa_max: i32,
    pub mb_size: i64,
    pub max_mb_size: i64,
    pub max_sw_mat: i64,
}

impl Opt {
    fn reset() -> Opt {
        Opt {
            min_len: 19,
            max_sr_len: 325,
            max_sub_occ: 10,
            max_occ: 250,
            max_chain_skip: 25,
            max_chain_iter: 5000,
            chain_gap_scale: 0.8,
            bw_long: 20000,
            pri_ratio: 0.5,
            mask_level: 0.5,
            mask_len: 0x7fffffff,
            a: 2,
            b: 8,
            q: 12,
            q2: 23,
            e: 2,
            e2: 1,
            b_ambi: 1,
            max_pe_ins: 10000,
            max_rescue: 10,
            pen_unpair: 17,
            pe_avg: 400,
            pe_std: 100,
            pe_lo: 50,
            pe_hi: 800,
            sb_len: 1000000,
            sb_seq: 24,
            n_thread: 1,
            seed: 11,
            out_s: 0.8,
            xa_max: 5,
            max_sw_mat: 100000000,
            max_mb_size: 1000000000,
            // built with mimalloc, the C defines no HAVE_KALLOC
            flag: F_NO_KALLOC,
            ..Default::default()
        }
    }

    /// mb_opt_init
    pub fn init() -> Opt {
        let mut o = Opt::reset();
        let _ = o.preset(b"adap");
        o
    }

    /// mb_opt_preset; Err for an unknown preset.
    pub fn preset(&mut self, p: &[u8]) -> Result<(), ()> {
        *self = Opt::reset();
        if p == b"sr" || p == b"adap" {
            self.flag |= F_PE;
            if p == b"adap" {
                self.flag |= F_ADAP;
            }
            self.min_dp_max = 30;
            self.bw = 100;
            self.max_gap = 100;
            self.zdrop = 80;
            self.zdrop_inv = 80;
            self.best_n = 50;
            self.end_bonus = 10;
            self.min_chain_score = 25;
            self.min_ksw_len = 20;
            self.mb_size = 100000000;
        } else if p == b"lr" {
            self.flag |= F_LONG;
            self.flag &= !F_PE;
            self.min_dp_max = 50;
            self.bw = 500;
            self.max_gap = 5000;
            self.zdrop = 400;
            self.zdrop_inv = 240;
            self.best_n = 5;
            self.end_bonus = -1;
            self.min_chain_score = 40;
            self.min_ksw_len = 200;
            self.mb_size = 500000000;
        } else {
            return Err(());
        }
        Ok(())
    }

    /// mb_opt_adap: options moved toward the long-read values as the query grows.
    pub fn adap(&self, len: i32) -> Opt {
        let mut o = *self;
        if self.flag & F_ADAP == 0 {
            return o;
        }
        let min_len = 100;
        // -a = log(0.5) / (mid_len - min_len), folded by the compiler to this constant
        let neg_a = f64::from_bits(0xbf37e89182f09d4d);
        let x = (if len > min_len { len } else { min_len }) - min_len;
        let b = (neg_a * x as f64).exp();
        if self.max_gap < 5000 {
            o.max_gap = (fmsub((5000 - self.max_gap) as f64, b, 5000.0) + 0.499) as i32;
            if o.max_gap > len {
                o.max_gap = len;
            }
        }
        if self.bw < 500 {
            o.bw = (fmsub((500 - self.bw) as f64, b, 500.0) + 0.499) as i32;
        }
        if o.bw_long > len.wrapping_mul(5) {
            o.bw_long = len.wrapping_mul(5);
        }
        if o.bw_long < o.bw {
            o.bw_long = o.bw;
        }
        if self.zdrop < 400 {
            o.zdrop = (fmsub((400 - self.zdrop) as f64, b, 400.0) + 0.499) as i32;
        }
        if self.zdrop_inv < 240 {
            o.zdrop_inv = (fmsub((240 - self.zdrop_inv) as f64, b, 240.0) + 0.499) as i32;
        }
        if self.best_n > 5 {
            o.best_n = (fmadd((self.best_n - 5) as f64, b, 5.0) + 0.499) as i32;
        }
        if self.min_dp_max < 50 {
            o.min_dp_max = (fmsub((50 - self.min_dp_max) as f64, b, 50.0) + 0.499) as i32;
        }
        if self.min_chain_score < 40 {
            o.min_chain_score = (fmsub((40 - self.min_chain_score) as f64, b, 40.0) + 0.499) as i32;
        }
        o
    }

    /// mb_is_sr_mode
    #[inline]
    pub fn is_sr(&self, qlen: i32) -> bool {
        !((self.flag & F_LONG) != 0 || ((self.flag & F_ADAP) != 0 && qlen > self.max_sr_len))
    }
}
