//! Genotype likelihoods and site annotations of bcftools 1.25 mpileup: bam2bcf.c (bcf_call_glfgen,
//! bcf_call_combine, bcf_call2bcf and the bias tests), htslib errmod.c (errmod_cal) and kfunc.c (kf_erfc).
//!
//! Floating point follows the C build exactly: f32 where C has float, the same evaluation order, and fused
//! multiply-adds where Apple clang -O2 contracted them (read off the disassembly of bam2bcf.o, errmod.o, kfunc.o).

use super::baq::{SEQ_NT16_INT, qat, seqi};
use super::plp::{Node, Pileup1};
use crate::bam::{BAM_FREVERSE, BAM_FUNMAP, Record};

pub const B2B_FMT_DP: u32 = 1 << 0;
pub const B2B_FMT_SP: u32 = 1 << 1;
pub const B2B_FMT_DV: u32 = 1 << 2;
pub const B2B_FMT_DP4: u32 = 1 << 3;
pub const B2B_FMT_DPR: u32 = 1 << 4;
pub const B2B_INFO_DPR: u32 = 1 << 5;
pub const B2B_FMT_AD: u32 = 1 << 6;
pub const B2B_FMT_ADF: u32 = 1 << 7;
pub const B2B_FMT_ADR: u32 = 1 << 8;
pub const B2B_INFO_AD: u32 = 1 << 9;
pub const B2B_INFO_ADF: u32 = 1 << 10;
pub const B2B_INFO_ADR: u32 = 1 << 11;
pub const B2B_INFO_SCR: u32 = 1 << 12;
pub const B2B_FMT_SCR: u32 = 1 << 13;
pub const B2B_INFO_VDB: u32 = 1 << 14;
pub const B2B_FMT_QS: u32 = 1 << 15;
pub const B2B_FMT_NMBZ: u32 = 1 << 16;
pub const B2B_INFO_NMBZ: u32 = 1 << 17;
pub const B2B_INFO_BQBZ: u32 = 1 << 18;
pub const B2B_INFO_MQBZ: u32 = 1 << 19;
pub const B2B_INFO_MQSBZ: u32 = 1 << 20;
pub const B2B_INFO_RPBZ: u32 = 1 << 21;
pub const B2B_INFO_SCBZ: u32 = 1 << 22;
pub const B2B_INFO_SGB: u32 = 1 << 23;
pub const B2B_FMT_QM: u32 = 1 << 24;
pub const B2B_INFO_NM: u32 = 1 << 25;
pub const B2B_INFO_MQ0F: u32 = 1 << 26;
pub const B2B_INFO_IDV: u32 = 1 << 27;
pub const B2B_INFO_IMF: u32 = 1 << 28;
pub const B2B_INFO_FS: u32 = 1 << 29;

pub const B2B_MAX_ALLELES: usize = 5;
pub const B2B_INDEL_NULL: i32 = 10000;

unsafe extern "C" {
    fn lgamma(x: f64) -> f64;
    fn log1p(x: f64) -> f64;
    fn __exp10(x: f64) -> f64;
    fn drand48() -> f64;
    fn srand48(seed: std::ffi::c_long);
}

/// hts_srand48 (srand48 on macOS)
pub fn hts_srand48(seed: i64) {
    // SAFETY: plain libc calls.
    unsafe { srand48(seed as std::ffi::c_long) }
}

pub fn exp10(x: f64) -> f64 {
    // SAFETY: libm function.
    unsafe { __exp10(x) }
}

/// errmod_t (depcorr 0.17, eta 0.03); the beta table is filled per (q, n) row on first use.
pub struct Errmod {
    fk: [f64; 256],
    lc: Vec<f64>,
    beta: Vec<f64>,
    beta_done: Vec<bool>,
    lhet: Vec<f64>,
    le: [f64; 64],
    le1: [f64; 64],
}

impl Errmod {
    pub fn new(depcorr: f64) -> Errmod {
        let eta = 0.03f64;
        let mut fk = [0f64; 256];
        fk[0] = 1.0;
        let base = 1. - depcorr;
        for (n, v) in fk.iter_mut().enumerate().skip(1) {
            *v = base.powf(n as f64).mul_add(1.0 - eta, eta);
        }
        let mut lc = vec![0f64; 256 * 256];
        for n in 1..256usize {
            // SAFETY: libm lgamma.
            let lfn = unsafe { lgamma((n + 1) as f64) };
            for k in 1..=n {
                lc[n << 8 | k] = unsafe { lfn - lgamma((k + 1) as f64) - lgamma((n - k + 1) as f64) };
            }
        }
        let mut le = [0f64; 64];
        let mut le1 = [0f64; 64];
        for q in 1..64 {
            let e = exp10(-(q as f64) / 10.0);
            le[q] = e.ln();
            le1[q] = (1.0 - e).ln();
        }
        let ln2 = f64::from_bits(0x3fe62e42fefa39ef);
        let mut lhet = vec![0f64; 256 * 256];
        for n in 0..256usize {
            for k in 0..256usize {
                lhet[n << 8 | k] = (-ln2).mul_add(n as f64, lc[n << 8 | k]);
            }
        }
        Errmod { fk, lc, beta: vec![0f64; 64 * 256 * 256], beta_done: vec![false; 64 * 256], lhet, le, le1 }
    }

    fn beta_row(&mut self, q: usize, n: usize) {
        if self.beta_done[q << 8 | n] {
            return;
        }
        self.beta_done[q << 8 | n] = true;
        let (le, le1) = (self.le[q], self.le1[q]);
        let m10 = f64::from_bits(0xc0115f2ced384f28); // -10. / M_LN10
        let row = q << 16 | n << 8;
        let mut sum1 = (n as f64).mul_add(le, self.lc[n << 8 | n]);
        self.beta[row + n] = f64::INFINITY;
        let mut k = n as i64 - 1;
        while k >= 0 {
            let ku = k as usize;
            let t = ((n - ku) as f64).mul_add(le1, (ku as f64).mul_add(le, self.lc[n << 8 | ku])) - sum1;
            // SAFETY: libm log1p.
            let sum = sum1 + unsafe { log1p(t.exp()) };
            self.beta[row + ku] = m10 * (sum1 - sum);
            sum1 = sum;
            k -= 1;
        }
    }

    /// errmod_cal(em, n, m, bases, q)
    pub fn cal(&mut self, n: usize, m: usize, bases: &mut [u16], q: &mut [f32; 25]) {
        for v in q.iter_mut().take(m * m) {
            *v = 0.;
        }
        if n == 0 {
            return;
        }
        let mut n = n;
        if n > 255 {
            let mut i = n;
            while i > 1 {
                // SAFETY: libc drand48.
                let j = (unsafe { drand48() } * i as f64) as i32 as usize;
                bases.swap(j, i - 1);
                i -= 1;
            }
            n = 255;
        }
        bases[..n].sort_unstable();
        let mut w = [0usize; 32];
        let mut fsum = [0f64; 16];
        let mut bsum = [0f64; 16];
        let mut c = [0u32; 16];
        for j in (0..n).rev() {
            let b = bases[j];
            let mut qual = if (b >> 5) < 4 { 4 } else { (b >> 5) as usize };
            if qual > 63 {
                qual = 63;
            }
            let basestrand = (b & 0x1f) as usize;
            let base = (b & 0xf) as usize;
            self.beta_row(qual, n);
            let fk = self.fk[w[basestrand]];
            fsum[base] += fk;
            bsum[base] = fk.mul_add(self.beta[qual << 16 | n << 8 | c[base] as usize], bsum[base]);
            c[base] += 1;
            w[basestrand] += 1;
        }
        let _ = fsum;
        for j in 0..m {
            let mut tmp1 = 0f32;
            let mut tmp2 = 0u32;
            for k in 0..m {
                if k == j {
                    continue;
                }
                tmp1 = (tmp1 as f64 + bsum[k]) as f32;
                tmp2 += c[k];
            }
            if tmp2 != 0 {
                q[j * m + j] = tmp1;
            }
            for k in j + 1..m {
                let cjk = (c[j] + c[k]) as usize;
                let mut tmp1 = 0f32;
                let mut tmp2 = 0u32;
                for i in 0..m {
                    if i == j || i == k {
                        continue;
                    }
                    tmp1 = (tmp1 as f64 + bsum[i]) as f32;
                    tmp2 += c[i];
                }
                let lh = self.lhet[cjk << 8 | c[k] as usize];
                let v = if tmp2 != 0 { lh.mul_add(-4.343, tmp1 as f64) as f32 } else { (lh * -4.343) as f32 };
                q[j * m + k] = v;
                q[k * m + j] = v;
            }
            for k in 0..m {
                if q[j * m + k] < 0.0 {
                    q[j * m + k] = 0.0;
                }
            }
        }
    }
}

/// bcf_callaux_t (the fields mpileup's default paths use).
pub struct CallAux {
    pub fmt_flag: u32,
    pub capq: i32,
    pub min_baseq: i32,
    pub max_baseq: i32,
    pub delta_baseq: i32,
    pub openq: i32,
    pub extq: i32,
    pub tandemq: i32,
    pub min_support: u32,
    pub max_support: u32,
    pub min_frac: f64,
    pub max_frac: f32,
    pub per_sample_flt: bool,
    pub npos: usize,
    pub nqual: usize,
    pub ref_pos: Vec<i32>,
    pub alt_pos: Vec<i32>,
    pub iref_pos: Vec<i32>,
    pub ialt_pos: Vec<i32>,
    pub ref_mq: Vec<i32>,
    pub alt_mq: Vec<i32>,
    pub iref_mq: Vec<i32>,
    pub ialt_mq: Vec<i32>,
    pub ref_bq: Vec<i32>,
    pub alt_bq: Vec<i32>,
    pub fwd_mqs: Vec<i32>,
    pub rev_mqs: Vec<i32>,
    pub ref_scl: [i32; 100],
    pub alt_scl: [i32; 100],
    pub iref_scl: [i32; 100],
    pub ialt_scl: [i32; 100],
    pub indel_types: [i32; 4],
    pub indel_win_size: i32,
    pub maxins: i32,
    pub indelreg: i32,
    pub inscns: Vec<u8>,
    pub bases: Vec<u16>,
    pub e: Errmod,
    pub indel_bias: f32,
}

impl CallAux {
    /// bcf_call_init(-1., min_baseQ, max_baseQ, delta_baseQ)
    pub fn new(min_baseq: i32, max_baseq: i32, delta_baseq: i32) -> CallAux {
        let theta = 0.83f64;
        CallAux {
            fmt_flag: 0,
            capq: 60,
            min_baseq,
            max_baseq,
            delta_baseq,
            openq: 40,
            extq: 20,
            tandemq: 100,
            min_support: 1,
            max_support: 0,
            min_frac: 0.002,
            max_frac: 0.,
            per_sample_flt: false,
            npos: 100,
            nqual: 60,
            ref_pos: vec![0; 100],
            alt_pos: vec![0; 100],
            iref_pos: vec![0; 100],
            ialt_pos: vec![0; 100],
            ref_mq: vec![0; 60],
            alt_mq: vec![0; 60],
            iref_mq: vec![0; 60],
            ialt_mq: vec![0; 60],
            ref_bq: vec![0; 60],
            alt_bq: vec![0; 60],
            fwd_mqs: vec![0; 60],
            rev_mqs: vec![0; 60],
            ref_scl: [0; 100],
            alt_scl: [0; 100],
            iref_scl: [0; 100],
            ialt_scl: [0; 100],
            indel_types: [0; 4],
            indel_win_size: 110,
            maxins: 0,
            indelreg: 0,
            inscns: Vec::new(),
            bases: Vec::new(),
            e: Errmod::new(1. - theta),
            indel_bias: 1.0,
        }
    }
}

/// bcf_callret1_t
#[derive(Clone, Default)]
pub struct CallRet {
    pub ori_depth: u32,
    pub mq0: u32,
    pub adf: [i32; B2B_MAX_ALLELES],
    pub adr: [i32; B2B_MAX_ALLELES],
    pub qs: [i32; B2B_MAX_ALLELES],
    pub anno: [f64; 16],
    pub p: [f32; 25],
}

/// bcf_call_t (persistent across sites, as mpileup keeps it: the bias values of the last site that computed
/// them stay until overwritten).
#[derive(Default)]
pub struct Call {
    pub tid: i32,
    pub pos: i64,
    pub a: [i32; 5],
    pub qsum: [f32; B2B_MAX_ALLELES],
    pub n: usize,
    pub n_alleles: usize,
    pub ori_ref: i32,
    pub unseen: i32,
    pub anno: [f64; 16],
    pub depth: u32,
    pub ori_depth: u32,
    pub mq0: u32,
    pub pl: Vec<i32>,
    pub dp4: Vec<i32>,
    pub adf: Vec<i32>,
    pub adr: Vec<i32>,
    pub vdb: f32,
    pub mwu_pos: f32,
    pub mwu_mq: f32,
    pub mwu_bq: f32,
    pub mwu_mqs: f32,
    pub mwu_sc: f32,
    pub seg_bias: f32,
}

/// bcf_callaux_clean
pub fn callaux_clean(bca: &mut CallAux, call: &mut Call, rets: &mut [CallRet]) {
    for v in [
        &mut bca.ref_pos,
        &mut bca.alt_pos,
        &mut bca.iref_pos,
        &mut bca.ialt_pos,
        &mut bca.ref_mq,
        &mut bca.alt_mq,
        &mut bca.iref_mq,
        &mut bca.ialt_mq,
        &mut bca.ref_bq,
        &mut bca.alt_bq,
        &mut bca.fwd_mqs,
        &mut bca.rev_mqs,
    ] {
        v.iter_mut().for_each(|x| *x = 0);
    }
    for v in call.adf.iter_mut().chain(call.adr.iter_mut()) {
        *v = 0;
    }
    for r in rets.iter_mut() {
        r.adf = [0; 5];
        r.adr = [0; 5];
        r.qs = [0; 5];
    }
    bca.ref_scl = [0; 100];
    bca.alt_scl = [0; 100];
    bca.iref_scl = [0; 100];
    bca.ialt_scl = [0; 100];
}

/// get_position: (edist, len, sc_len, sc_dist) with sc_len/sc_dist left as given when C leaves them unset.
fn get_position(p: &Pileup1, b: &Record, sc_len: &mut i32, sc_dist: &mut i32) -> (i32, i32) {
    let mut edist = p.qpos + 1;
    let (mut sc_left, mut sc_right) = (0i32, 0i32);
    let (mut sc_left_dist, mut sc_right_dist) = (-1i32, -1i32);
    let n = b.n_cigar as i32;
    let mut i = 0;
    while i < n {
        let c = b.cigar(i as usize);
        let cig = c & 0xf;
        if cig == 5 {
            i += 1;
            continue;
        } else if cig == 4 {
            sc_left += (c >> 4) as i32;
        } else {
            break;
        }
        i += 1;
    }
    if sc_left != 0 {
        sc_left_dist = p.qpos + 1 - sc_left;
    }
    edist -= sc_left;
    let mut j = n - 1;
    while j >= i {
        let c = b.cigar(j as usize);
        let cig = c & 0xf;
        if cig == 5 {
            j -= 1;
            continue;
        } else if cig == 4 {
            sc_right += (c >> 4) as i32;
        } else {
            break;
        }
        j -= 1;
    }
    if sc_right != 0 {
        sc_right_dist = b.l_qseq - sc_right - p.qpos;
    }
    if sc_left_dist >= 0 {
        if sc_right_dist < 0 || sc_left_dist < sc_right_dist {
            *sc_len = sc_left;
            *sc_dist = sc_left_dist;
        }
    } else if sc_right_dist >= 0 {
        *sc_len = sc_right;
        *sc_dist = sc_right_dist;
    } else {
        *sc_len = 0;
        *sc_dist = 0;
    }
    (edist, b.l_qseq - sc_left - sc_right)
}

/// bcf_call_glfgen: ref_base is the 4-bit reference base, or -1 for an indel site.
pub fn glfgen(pl: &[Pileup1], nodes: &[Node], ref_base: i32, bca: &mut CallAux, r: &mut CallRet) -> i32 {
    r.ori_depth = 0;
    r.mq0 = 0;
    r.anno = [0.; 16];
    r.p = [0.; 25];
    let (ref4, is_indel) = if ref_base >= 0 { (SEQ_NT16_INT[ref_base as usize] as i32, false) } else { (4, true) };
    let n_in = pl.len();
    if n_in == 0 {
        return -1;
    }
    if bca.bases.len() < n_in {
        bca.bases.resize(n_in, 0);
    }
    let nqual_over_60 = bca.nqual as f64 / 60.0;
    let mut n = 0usize;
    let mut ori_depth = 0u32;
    for p in pl {
        let node = &nodes[p.node];
        let b = &node.b;
        if p.is_refskip || b.flag & BAM_FUNMAP != 0 {
            continue;
        }
        if p.is_del && !is_indel {
            continue;
        }
        ori_depth += 1;
        let rev = b.flag & BAM_FREVERSE != 0;
        let (base, mut q, seq_q, base_q, is_diff);
        if is_indel {
            let mut bb = (p.aux >> 16 & 0x3f) as i32;
            let mut qq = (p.aux & 0xff) as i32;
            let mut sq = qq;
            if p.indel == 0 && (qq < n_in as i32 / 2 || n_in > 20) {
                bb = 0;
                qq = qat(b, p.qpos as usize) as i32;
                sq = (3 * sq + 2 * qq) / 8;
            }
            if n_in > 20 && sq > 40 {
                sq = 40;
            }
            is_diff = bb != 0;
            if qq < bca.min_baseq {
                continue;
            }
            base = bb;
            q = qq;
            seq_q = sq;
            base_q = (p.aux >> 8 & 0xff) as i32;
        } else {
            let s = seqi(b, p.qpos as usize) as i32;
            let bb = SEQ_NT16_INT[if s != 0 { s } else { ref_base } as usize] as i32;
            let mut qq = qat(b, p.qpos as usize) as i32;
            if p.qpos > 0 && qq > qat(b, p.qpos as usize - 1) as i32 + bca.delta_baseq {
                qq = qat(b, p.qpos as usize - 1) as i32 + bca.delta_baseq;
            }
            if p.qpos + 1 < b.l_qseq && qq > qat(b, p.qpos as usize + 1) as i32 + bca.delta_baseq {
                qq = qat(b, p.qpos as usize + 1) as i32 + bca.delta_baseq;
            }
            if qq < bca.min_baseq {
                continue;
            }
            if qq > bca.max_baseq {
                qq = bca.max_baseq;
            }
            base = bb;
            q = qq;
            base_q = qq;
            seq_q = 99;
            is_diff = !(ref4 < 4 && bb == ref4);
        }
        let mut map_q = if b.qual < 255 { b.qual as i32 } else { 20 };
        if map_q == 0 {
            r.mq0 += 1;
        }
        if q > seq_q {
            q = seq_q;
        }
        map_q = if map_q < bca.capq { map_q } else { bca.capq };
        if q > map_q {
            q = map_q;
        }
        if q > 63 {
            q = 63;
        }
        if q < 4 {
            q = 4;
        }
        bca.bases[n] = (q << 5 | (rev as i32) << 4 | base) as u16;
        n += 1;
        if base < 4 {
            r.qs[base as usize] += q;
            if rev {
                r.adr[base as usize] += 1;
            } else {
                r.adf[base as usize] += 1;
            }
        }
        let d = is_diff as usize;
        r.anno[d << 1 | rev as usize] += 1.;
        let mut min_dist = b.l_qseq - 1 - p.qpos;
        if min_dist > p.qpos {
            min_dist = p.qpos;
        }
        if min_dist > 25 {
            min_dist = 25;
        }
        r.anno[1 << 2 | d << 1] += base_q as f64;
        r.anno[1 << 2 | d << 1 | 1] += (base_q * base_q) as f64;
        r.anno[2 << 2 | d << 1] += map_q as f64;
        r.anno[2 << 2 | d << 1 | 1] += (map_q * map_q) as f64;
        r.anno[3 << 2 | d << 1] += min_dist as f64;
        r.anno[3 << 2 | d << 1 | 1] += (min_dist * min_dist) as f64;
        let base_q = if base_q > 59 { 59 } else { base_q };
        let map_q = if map_q > 59 { 59 } else { map_q };
        let mut epos = 0i32;
        let mut sc_len = 0i32;
        let mut sc_dist = 0i32;
        if bca.fmt_flag & (B2B_INFO_RPBZ | B2B_INFO_VDB | B2B_INFO_SCBZ) != 0 {
            let (pos, len) = get_position(p, b, &mut sc_len, &mut sc_dist);
            epos = (pos as f64 / (len + 1) as f64 * (bca.npos - 1) as f64) as i32;
            if sc_len != 0 {
                sc_len = (15.0 * sc_len as f64 / (sc_dist + 1) as f64) as i32;
                if sc_len > 99 {
                    sc_len = 99;
                }
            }
            if !(epos >= 0 && (epos as usize) < bca.npos) {
                eprintln!(
                    "Assertion failed: (epos>=0 && epos<bca->npos), function bcf_call_glfgen, file bam2bcf.c, line 503."
                );
                std::process::abort();
            }
            if !(sc_len >= 0 && (sc_len as usize) < bca.npos) {
                eprintln!(
                    "Assertion failed: (sc_len>=0 && sc_len<bca->npos), function bcf_call_glfgen, file bam2bcf.c, line 504."
                );
                std::process::abort();
            }
        }
        let imq = (map_q as f64 * nqual_over_60) as usize;
        let ibq = (base_q as f64 * nqual_over_60) as usize;
        if rev {
            bca.rev_mqs[imq] += 1;
        } else {
            bca.fwd_mqs[imq] += 1;
        }
        if !is_diff {
            bca.ref_pos[epos as usize] += 1;
            bca.ref_bq[ibq] += 1;
            bca.ref_mq[imq] += 1;
            bca.ref_scl[sc_len as usize] += 1;
        } else {
            bca.alt_pos[epos as usize] += 1;
            bca.alt_bq[ibq] += 1;
            bca.alt_mq[imq] += 1;
            bca.alt_scl[sc_len as usize] += 1;
        }
    }
    r.ori_depth = ori_depth;
    let mut bases = std::mem::take(&mut bca.bases);
    bca.e.cal(n, 5, &mut bases, &mut r.p);
    bca.bases = bases;
    n as i32
}

/// kf_erfc (polynomials contracted to fma chains, as compiled)
pub fn kf_erfc(x: f64) -> f64 {
    const P0: f64 = 220.2068679123761;
    const P1: f64 = 221.2135961699311;
    const P2: f64 = 112.0792914978709;
    const P3: f64 = 33.912866078383;
    const P4: f64 = 6.37396220353165;
    const P5: f64 = 0.7003830644436881;
    const P6: f64 = 0.03526249659989109;
    const Q0: f64 = 440.4137358247522;
    const Q1: f64 = 793.8265125199484;
    const Q2: f64 = 637.3336333788311;
    const Q3: f64 = 296.5642487796737;
    const Q4: f64 = 86.78073220294608;
    const Q5: f64 = 16.06417757920695;
    const Q6: f64 = 1.755667163182642;
    const Q7: f64 = 0.08838834764831844;
    let z = x.abs() * std::f64::consts::SQRT_2;
    if z > 37. {
        return if x > 0. { 0. } else { 2. };
    }
    let expntl = (z * z * -0.5).exp();
    let p = if z < 10. / std::f64::consts::SQRT_2 {
        let num = z.mul_add(P6, P5).mul_add(z, P4).mul_add(z, P3).mul_add(z, P2).mul_add(z, P1).mul_add(z, P0);
        let den =
            z.mul_add(Q7, Q6).mul_add(z, Q5).mul_add(z, Q4).mul_add(z, Q3).mul_add(z, Q2).mul_add(z, Q1).mul_add(z, Q0);
        expntl * num / den
    } else {
        expntl / 2.506628274631001 / (z + 1. / (z + 2. / (z + 3. / (z + 4. / (z + 0.65)))))
    };
    if x > 0. { 2. * p } else { 2. * (1. - p) }
}

/// calc_vdb
pub fn calc_vdb(pos: &[i32]) -> f64 {
    const READLEN: i32 = 100;
    const PARAM: [[f32; 3]; 15] = [
        [3., 0.079, 18.],
        [4., 0.09, 19.8],
        [5., 0.1, 20.5],
        [6., 0.11, 21.5],
        [7., 0.125, 21.6],
        [8., 0.135, 22.],
        [9., 0.14, 22.2],
        [10., 0.153, 22.3],
        [15., 0.19, 22.8],
        [20., 0.22, 23.2],
        [30., 0.26, 23.4],
        [40., 0.29, 23.5],
        [50., 0.35, 23.65],
        [100., 0.5, 23.7],
        [200., 0.7, 23.7],
    ];
    let npos = pos.len();
    let mut dp = 0i32;
    let mut mean_pos = 0f32;
    let mut mean_diff = 0f32;
    for (i, &v) in pos.iter().enumerate().take(npos) {
        if v == 0 {
            continue;
        }
        dp += v;
        mean_pos += (v * i as i32) as f32;
    }
    if dp < 2 {
        return f64::INFINITY;
    }
    mean_pos /= dp as u32 as f32;
    for (i, &v) in pos.iter().enumerate().take(npos) {
        if v == 0 {
            continue;
        }
        let ad = ((i as u32 as f32) - mean_pos).abs() as f64;
        mean_diff = (v as f64).mul_add(ad, mean_diff as f64) as f32;
    }
    mean_diff /= dp as u32 as f32;
    let ipos = mean_diff as i32;
    if dp == 2 {
        return ((2 * READLEN - 2 * (ipos + 1) - 1) * (ipos + 1) / (READLEN - 1)) as f64 / (READLEN as f64 * 0.5);
    }
    let nparam = PARAM.len();
    let mut i;
    if dp >= 200 {
        i = nparam;
    } else {
        i = 0;
        while i < nparam {
            if PARAM[i][0] >= dp as f32 {
                break;
            }
            i += 1;
        }
    }
    let (pscale, pshift): (f32, f32);
    if i == nparam {
        pscale = PARAM[nparam - 1][1];
        pshift = PARAM[nparam - 1][2];
    } else if i > 0 && PARAM[i][0] != dp as f32 {
        pscale = (PARAM[i - 1][1] + PARAM[i][1]) * 0.5;
        pshift = (PARAM[i - 1][2] + PARAM[i][2]) * 0.5;
    } else {
        pscale = PARAM[i][1];
        pshift = PARAM[i][2];
    }
    0.5 * kf_erfc((-(mean_diff - pshift) * pscale) as f64)
}

/// calc_mwu_biasZ(a, b, n, left_only, do_Z=1)
pub fn mwu_bias_z(a: &[i32], b: &[i32]) -> f64 {
    let n = a.len();
    if !b[..n].iter().any(|&x| x != 0) {
        return f64::INFINITY;
    }
    let (mut e, mut l, mut na, mut nb) = (0i64, 0i64, 0i64, 0i64);
    let mut d = 0f64;
    for i in (0..n).rev() {
        e += a[i] as i64 * b[i] as i64;
        l += a[i] as i64 * nb;
        let s = na + nb;
        let p = a[i] as i64 + b[i] as i64;
        d = (3.0 * s as f64 * p as f64).mul_add((s + p) as f64, d);
        na += a[i] as i64;
        nb += b[i] as i64;
    }
    if na == 0 {
        return f64::INFINITY;
    }
    let nn = (na + nb) as f64;
    let u = (e as f64).mul_add(0.5, l as f64);
    let m = na as f64 * nb as f64 / 2.0;
    let var2 = na as f64 * nb as f64 * d / (12.0 * nn * (nn - 1.));
    if var2 <= 0. {
        return 0.;
    }
    (u - m) / var2.sqrt()
}

fn logsumexp2(a: f64, b: f64) -> f64 {
    if a > b { (1. + (b - a).exp()).ln() + a } else { (1. + (a - b).exp()).ln() + b }
}

/// calc_SegBias
pub fn calc_seg_bias(bcr: &[CallRet], call: &mut Call) {
    call.seg_bias = f32::INFINITY;
    let nr = (call.anno[2] + call.anno[3]) as i32;
    if nr == 0 {
        return;
    }
    let n = call.n as f64;
    let avg_dp = ((call.anno[0] + call.anno[1] + nr as f64) / n) as i32;
    let mut mm = (nr as f64 / avg_dp as f64 + 0.5).floor();
    if mm > n {
        mm = n;
    } else if mm == 0. {
        mm = 1.;
    }
    let f = mm / 2. / n;
    let p = nr as f64 / n;
    let q = nr as f64 / mm;
    let mut sum = 0f64;
    let log2 = f64::from_bits(0x3fe62e42fefa39ef);
    let log_f = f.ln();
    let log_2_1f = (2. * (1. - f)).ln();
    let log_qp = (q / p).ln();
    for r in bcr.iter().take(call.n) {
        let oi = (r.anno[2] + r.anno[3]) as i32;
        let tmp;
        if oi != 0 {
            let oif = oi as f64;
            let t = logsumexp2(log_2_1f, oif.mul_add(log2, log_f) - q);
            tmp = t + ((oif.mul_add(log_qp, log_f) - q) + p);
        } else {
            let a = 2. * f * (1. - f);
            let x = (f * f) * (-2. * q).exp();
            tmp = (1. - f).mul_add(1. - f, a.mul_add((-q).exp(), x)).ln() + p;
        }
        sum += tmp;
    }
    call.seg_bias = sum as f32;
}

/// bcf_call_combine: -1 when an indel site has no alternative allele.
pub fn call_combine(calls: &mut [CallRet], bca: &CallAux, ref_base: i32, call: &mut Call) -> i32 {
    let n = call.n;
    let ref4: i32;
    if ref_base >= 0 {
        let r = SEQ_NT16_INT[ref_base as usize] as i32;
        call.ori_ref = r;
        ref4 = if r > 4 { 4 } else { r };
    } else {
        call.ori_ref = -1;
        ref4 = 0;
    }
    let mut qsum = [0f32; 5];
    for c in calls.iter().take(n) {
        let mut sum = 0f32;
        for j in 0..4 {
            sum += c.qs[j] as f32;
        }
        if sum != 0. {
            for j in 0..4 {
                qsum[j] += c.qs[j] as f32 / sum;
            }
        }
    }
    let mut ptr = [0usize, 1, 2, 3, 4];
    for i in 1..4 {
        let mut j = i;
        while j > 0 && qsum[ptr[j]] < qsum[ptr[j - 1]] {
            ptr.swap(j, j - 1);
            j -= 1;
        }
    }
    call.a = [-1; 5];
    call.qsum = [0.; 5];
    call.unseen = -1;
    call.a[0] = ref4;
    let mut j = 1usize;
    let mut i: i32 = 3;
    while i >= 0 {
        let ipos = ptr[i as usize];
        if ipos as i32 == ref4 {
            call.qsum[0] = qsum[ipos];
        } else {
            if qsum[ipos] == 0. {
                break;
            }
            call.qsum[j] = qsum[ipos];
            call.a[j] = ipos as i32;
            j += 1;
        }
        i -= 1;
    }
    if ref_base >= 0 {
        if ((ref4 < 4 && j < 4) || (ref4 == 4 && j < 5)) && i >= 0 {
            call.unseen = j as i32;
            call.a[j] = ptr[i as usize] as i32;
            j += 1;
        }
        call.n_alleles = j;
    } else {
        call.n_alleles = j;
        if call.n_alleles == 1 {
            return -1;
        }
    }
    let has_alt = !(call.n_alleles == 2 && call.unseen != -1);
    let na = call.n_alleles;
    let x = na * (na + 1) / 2;
    let mut g = [0usize; 15];
    let mut z = 0;
    for i in 0..na {
        for j in 0..=i {
            g[z] = (call.a[j] * 5 + call.a[i]) as usize;
            z += 1;
        }
    }
    call.pl.clear();
    for r in calls.iter().take(n) {
        let mut min = f32::MAX;
        for &gj in g.iter().take(x) {
            if min > r.p[gj] {
                min = r.p[gj];
            }
        }
        for &gj in g.iter().take(x) {
            let mut y = ((r.p[gj] - min) as f64 + 0.499) as i32;
            if y > 255 {
                y = 255;
            }
            call.pl.push(y);
        }
    }
    call.dp4.clear();
    for r in calls.iter().take(n) {
        for k in 0..4 {
            call.dp4.push(r.anno[k] as i32);
        }
    }
    // ADF/ADR: totals in the first B2B_MAX_ALLELES slots, then each sample's counts in the site's allele order
    call.adf.clear();
    call.adr.clear();
    call.adf.resize(B2B_MAX_ALLELES, 0);
    call.adr.resize(B2B_MAX_ALLELES, 0);
    for r in calls.iter().take(n) {
        for j in 0..na {
            let t = r.adr[call.a[j] as usize];
            call.adr[j] += t;
        }
        for j in 0..na {
            call.adr.push(r.adr[call.a[j] as usize]);
        }
        for j in 0..na {
            let t = r.adf[call.a[j] as usize];
            call.adf[j] += t;
        }
        for j in 0..na {
            call.adf.push(r.adf[call.a[j] as usize]);
        }
    }
    call.anno = [0.; 16];
    call.ori_depth = 0;
    call.depth = 0;
    call.mq0 = 0;
    for r in calls.iter().take(n) {
        call.depth = call.depth.wrapping_add((r.anno[0] + r.anno[1] + r.anno[2] + r.anno[3]) as u32);
        call.ori_depth += r.ori_depth;
        call.mq0 += r.mq0;
        for j in 0..16 {
            call.anno[j] += r.anno[j];
        }
    }
    if !has_alt {
        return 0;
    }
    let ff = bca.fmt_flag;
    if ff & B2B_INFO_SGB != 0 {
        calc_seg_bias(calls, call);
    }
    if call.ori_ref < 0 {
        if ff & B2B_INFO_RPBZ != 0 {
            call.mwu_pos = mwu_bias_z(&bca.iref_pos, &bca.ialt_pos) as f32;
        }
        if ff & B2B_INFO_MQBZ != 0 {
            call.mwu_mq = mwu_bias_z(&bca.iref_mq, &bca.ialt_mq) as f32;
        }
        if ff & B2B_INFO_SCBZ != 0 {
            call.mwu_sc = mwu_bias_z(&bca.iref_scl, &bca.ialt_scl) as f32;
        }
    } else {
        if ff & B2B_INFO_RPBZ != 0 {
            call.mwu_pos = mwu_bias_z(&bca.ref_pos, &bca.alt_pos) as f32;
        }
        if ff & B2B_INFO_MQBZ != 0 {
            call.mwu_mq = mwu_bias_z(&bca.ref_mq, &bca.alt_mq) as f32;
        }
        if ff & B2B_INFO_BQBZ != 0 {
            call.mwu_bq = mwu_bias_z(&bca.ref_bq, &bca.alt_bq) as f32;
        }
        if ff & B2B_INFO_MQSBZ != 0 {
            call.mwu_mqs = mwu_bias_z(&bca.fwd_mqs, &bca.rev_mqs) as f32;
        }
        if ff & B2B_INFO_SCBZ != 0 {
            call.mwu_sc = mwu_bias_z(&bca.ref_scl, &bca.alt_scl) as f32;
        }
    }
    if ff & B2B_INFO_VDB != 0 {
        call.vdb = calc_vdb(&bca.alt_pos) as f32;
    }
    0
}
