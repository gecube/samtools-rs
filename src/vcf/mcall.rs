//! bcftools 1.25 mcall.c: the multiallelic caller (call -m). The arithmetic follows the C types (float vs double)
//! and expression order; the fused multiply-adds are where clang -O2 put them in the oracle's mcall.o
//! (mcall_find_best_alleles only: the two- and three-allele mixture likelihoods).

use super::bcfupd::*;
use super::hdr::*;
use super::rec::*;

pub const CALL_KEEPALT: u32 = 1;
pub const CALL_VARONLY: u32 = 1 << 1;
pub const CALL_CONSTR_TRIO: u32 = 1 << 2;
pub const CALL_CONSTR_ALLELES: u32 = 1 << 3;
pub const CALL_KEEP_UNSEEN: u32 = 1 << 4;
pub const CALL_FMT_PV4: u32 = 1 << 5;
pub const CALL_FMT_GQ: u32 = 1 << 6;
pub const CALL_FMT_GP: u32 = 1 << 7;

const GT_MISSING: i32 = 0;

fn gt_unphased(a: i32) -> i32 {
    (a + 1) << 1
}
fn gt_allele(x: i32) -> i32 {
    (x >> 1) - 1
}
fn alleles2gt(a: i32, b: i32) -> i32 {
    if a > b { a * (a + 1) / 2 + b } else { b * (b + 1) / 2 + a }
}
fn gt2alleles(igt: i32) -> (i32, i32) {
    let (mut k, mut dk) = (0, 1);
    while k < igt {
        dk += 1;
        k += dk;
    }
    let b = dk - 1;
    (igt - k + b, b)
}

/// vcmp.c: allele comparison across records with REFs of different lengths.
#[derive(Default)]
pub struct Vcmp {
    dref: Vec<u8>,
    ndref: i32,
}

impl Vcmp {
    /// vcmp_set_ref: 0 when one REF is a (case-insensitive) prefix of the other, -1 otherwise.
    pub fn set_ref(&mut self, ref1: &[u8], ref2: &[u8]) -> i32 {
        self.ndref = 0;
        let mut i = 0;
        while i < ref1.len() && i < ref2.len() && ref1[i].to_ascii_uppercase() == ref2[i].to_ascii_uppercase() {
            i += 1;
        }
        if i == ref1.len() && i == ref2.len() {
            return 0;
        }
        if i < ref1.len() && i < ref2.len() {
            return -1;
        }
        if i < ref1.len() {
            self.dref = ref1[i..].iter().map(|c| c.to_ascii_uppercase()).collect();
            self.ndref = self.dref.len() as i32;
            return 0;
        }
        self.dref = ref2[i..].iter().map(|c| c.to_ascii_uppercase()).collect();
        self.ndref = -(self.dref.len() as i32);
        0
    }

    /// vcmp_find_allele: the index of al2 in als1, or -1.
    pub fn find_allele(&self, als1: &[Vec<u8>], al2: &[u8]) -> i32 {
        for (i, a1) in als1.iter().enumerate() {
            let mut k = 0;
            while k < a1.len() && k < al2.len() && a1[k].to_ascii_uppercase() == al2[k].to_ascii_uppercase() {
                k += 1;
            }
            let (a, b) = (&a1[k..], &al2[k..]);
            if !a.is_empty() && !b.is_empty() {
                continue;
            }
            if self.ndref == 0 {
                if a.is_empty() && b.is_empty() {
                    return i as i32;
                }
                continue;
            }
            if !a.is_empty() {
                if self.ndref < 0 {
                    continue;
                }
                let nd = self.ndref as usize;
                let mut j = 0;
                while j < nd {
                    if j >= a.len() || a[j].to_ascii_uppercase() != self.dref[j] {
                        break;
                    }
                    j += 1;
                }
                if j != nd || j < a.len() {
                    continue;
                }
                return i as i32;
            }
            if self.ndref > 0 {
                continue;
            }
            let nd = (-self.ndref) as usize;
            let mut j = 0;
            while j < nd {
                if j >= b.len() || b[j].to_ascii_uppercase() != self.dref[j] {
                    break;
                }
                j += 1;
            }
            if j != nd || j < b.len() {
                continue;
            }
            return i as i32;
        }
        -1
    }
}

/// a*b + c as the oracle computes it: clang -O2 on arm64 contracts these sums into fmadd (mcall.o); an x86-64
/// build (no FMA in the baseline ISA, gcc or clang) rounds the product first.
#[inline(always)]
fn fmadd(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(target_arch = "aarch64")]
    {
        a.mul_add(b, c)
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        a * b + c
    }
}

#[cfg(target_os = "macos")]
unsafe extern "C" {
    fn __exp10(x: f64) -> f64;
}

/// pow(10., x): Apple clang turns it into __exp10 (mcall.o calls ___exp10), which differs from pow in the last
/// place for some x (e.g. -0.4); elsewhere the C build keeps pow, so the base is hidden from LLVM's same rewrite.
#[inline(always)]
fn pow10(x: f64) -> f64 {
    #[cfg(target_os = "macos")]
    {
        // SAFETY: a pure libm function.
        unsafe { __exp10(x) }
    }
    #[cfg(not(target_os = "macos"))]
    {
        std::hint::black_box(10f64).powf(x)
    }
}

/** log(exp(a)+exp(b)) */
fn logsumexp2(a: f64, b: f64) -> f64 {
    if a > b { (1.0 + (b - a).exp()).ln() + a } else { (1.0 + (a - b).exp()).ln() + b }
}

/// smpl_grp_t
#[derive(Default)]
pub struct SmplGrp {
    pub ref_lk: f64,
    pub max_lk: f64,
    pub lk_sum: f64,
    pub qsum: Vec<f32>,
    pub smpl: Vec<usize>,
    pub nals: u32,
    pub als: u32,
}

/// call_t (the -m parts).
pub struct Call {
    pub flag: u32,
    pub output_tags: u32,
    pub theta: f64,
    pub unseen: u8,
    pub ploidy: Vec<u8>,
    pub pl2p: [f64; 256],
    pub grps: Vec<SmplGrp>,
    pub als_map: Vec<i32>,
    pub pl_map: Vec<i32>,
    pub nals_new: i32,
    pub als_new: i32,
    pub gts: Vec<i32>,
    pub ac: Vec<i32>,
    pub pdg: Vec<f64>,
    pub gps: Vec<f32>,
    pub gqs: Vec<i32>,
    /// The ids of QS and I16 in the input header (removed from the output header but not from its dictionary).
    pub qs_id: i32,
    pub i16_id: i32,
    /// -C alleles: the -T alleles matched to this record.
    pub tgt_als: Option<Vec<Vec<u8>>>,
    pls_buf: Vec<i32>,
    f32_buf: Vec<f32>,
    /// The output header's tag ids (set once the header is final).
    pub ids: TagIds,
}

/// set_pdg: PLs to normalized P(D|G); PLs may be rewritten (missing values filled), as in C.
pub fn set_pdg(pl2p: &[f64; 256], pls: &mut [i32], pdg: &mut [f64], n_smpl: usize, n_gt: usize, unseen: i32) {
    let (_, b) = gt2alleles(n_gt as i32 - 1);
    let nals = (b + 1) as usize;
    let p = |v: i32| -> f64 { if v < 256 { pl2p[v as usize] } else { pow10(-v as f64 / 10.0) } };
    for i in 0..n_smpl {
        let pl = &mut pls[i * n_gt..(i + 1) * n_gt];
        let pd = &mut pdg[i * n_gt..(i + 1) * n_gt];
        let mut sum: f64 = 0.0;
        let mut j = 0;
        while j < n_gt {
            if pl[j] == INT32_VEC_END {
                j = 0;
                break;
            }
            if pl[j] == INT32_MISSING {
                break;
            }
            pd[j] = p(pl[j]);
            sum += pd[j];
            j += 1;
        }
        if j == 0 {
            j = n_gt;
            sum = n_gt as f64;
        } else if j < n_gt && unseen < 0 {
            sum = 0.0;
            for j in 0..n_gt {
                if pl[j] == INT32_MISSING {
                    pl[j] = 255;
                }
                pd[j] = p(pl[j]);
                sum += pd[j];
            }
            j = n_gt;
        }
        if j < n_gt {
            let mut jj = 0usize;
            sum = 0.0;
            for ia in 0..nals as i32 {
                for ib in 0..=ia {
                    if pl[jj] == INT32_MISSING {
                        let mut k = alleles2gt(ia, unseen) as usize;
                        if pl[k] == INT32_MISSING {
                            k = alleles2gt(ib, unseen) as usize;
                        }
                        if pl[k] == INT32_MISSING {
                            k = alleles2gt(unseen, unseen) as usize;
                        }
                        if pl[k] == INT32_MISSING {
                            pl[jj] = 255;
                        } else {
                            pl[jj] = pl[k];
                        }
                    }
                    pd[jj] = pl2p.get(pl[jj] as usize).copied().unwrap_or(0.0);
                    sum += pd[jj];
                    jj += 1;
                }
            }
        }
        if sum == n_gt as f64 {
            for x in pd.iter_mut() {
                *x = 0.0;
            }
        } else {
            for x in pd.iter_mut() {
                *x /= sum;
            }
        }
    }
}

impl Call {
    pub fn new(flag: u32, output_tags: u32, theta: f64) -> Call {
        let mut pl2p = [0f64; 256];
        for (i, x) in pl2p.iter_mut().enumerate() {
            *x = pow10(-(i as i32) as f64 / 10.0);
        }
        Call {
            flag,
            output_tags,
            theta,
            unseen: 0,
            ploidy: Vec::new(),
            pl2p,
            grps: Vec::new(),
            als_map: Vec::new(),
            pl_map: Vec::new(),
            nals_new: 0,
            als_new: 0,
            gts: Vec::new(),
            ac: Vec::new(),
            pdg: Vec::new(),
            gps: Vec::new(),
            gqs: Vec::new(),
            qs_id: -1,
            i16_id: -1,
            tgt_als: None,
            pls_buf: Vec::new(),
            f32_buf: Vec::new(),
            ids: TagIds::new(&Header::new()),
        }
    }

    /// mcall_init: header lines and the prior (header lines are added by the caller, as they go in order).
    pub fn init(&mut self, h: &mut Header) {
        let nsmpl = h.n_samples();
        // init_sample_groups: standard pooled calling, all samples in the same group
        self.grps = vec![SmplGrp { smpl: (0..nsmpl).collect(), ..Default::default() }];
        self.gts = vec![0; nsmpl * 2];
        h.append(b"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");
        if self.output_tags & CALL_FMT_GQ != 0 {
            h.append(b"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Phred-scaled Genotype Quality\">");
        }
        if self.output_tags & CALL_FMT_GP != 0 {
            h.append(b"##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype posterior probabilities in the range 0 to 1\">");
        }
        if self.output_tags & (CALL_FMT_GQ | CALL_FMT_GP) != 0 {
            self.gqs = vec![0; nsmpl];
        }
        h.append(b"##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes for each ALT allele, in the same order as listed\">");
        h.append(b"##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">");
        h.append(b"##INFO=<ID=DP4,Number=4,Type=Integer,Description=\"Number of high-quality ref-forward , ref-reverse, alt-forward and alt-reverse bases\">");
        h.append(b"##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Average mapping quality\">");
        if self.output_tags & CALL_FMT_PV4 != 0 {
            h.append(b"##INFO=<ID=PV4,Number=4,Type=Float,Description=\"P-values for strand bias, baseQ bias, mapQ bias and tail distance bias\">\n");
        }
        if self.theta > 0.0 {
            let mut n: i32 = 0;
            for i in 0..nsmpl {
                n += self.ploidy[i] as i32;
            }
            let mut a_m: f64 = 1.0;
            let mut i = 2;
            while i < n {
                a_m += 1.0 / i as f64;
                i += 1;
            }
            self.theta *= a_m;
            if self.theta >= 1.0 {
                eprintln!("The prior is too big (theta*aM={}), going with 0.99", fmt_2f(self.theta));
                self.theta = 0.99;
            }
            self.theta = self.theta.ln();
        }
    }

    fn init_allele_trimming_maps(&mut self, nals_ori: usize, als_out: i32) {
        let mut nout = 0;
        for i in 0..nals_ori {
            if als_out & (1 << i) != 0 {
                self.als_map[i] = nout;
                nout += 1;
            } else {
                self.als_map[i] = -1;
            }
        }
        let (mut k, mut l) = (0usize, 0i32);
        for i in 0..nals_ori {
            for j in 0..=i {
                if als_out & (1 << i) != 0 && als_out & (1 << j) != 0 {
                    self.pl_map[k] = l;
                    k += 1;
                }
                l += 1;
            }
        }
    }

    /// mcall_find_best_alleles for group `g`.
    fn find_best_alleles(&mut self, nals: usize, g: usize) -> u32 {
        let theta = self.theta;
        let grp = &self.grps[g];
        let mut max_als: u32 = 0;
        let mut ref_lk = f64::NEG_INFINITY;
        let mut max_lk = f64::NEG_INFINITY;
        let mut lk_sum = f64::NEG_INFINITY;
        let ngts = nals * (nals + 1) / 2;
        let q = &grp.qsum;
        let pdg = &self.pdg;
        let ploidy = &self.ploidy;
        macro_rules! update {
            ($lk_tot:expr, $set:expr, $als:expr, $sum:expr) => {
                if max_lk < $lk_tot && $set {
                    max_lk = $lk_tot;
                    max_als = $als;
                }
                if $sum {
                    lk_sum = logsumexp2($lk_tot, lk_sum);
                }
            };
        }
        // Single allele
        for ia in 0..nals {
            let mut lk_tot: f64 = 0.0;
            let mut set = false;
            let iaa = (ia + 1) * (ia + 2) / 2 - 1;
            for &ismpl in &grp.smpl {
                let p = pdg[ismpl * ngts + iaa];
                if p != 0.0 {
                    lk_tot += p.ln();
                    set = true;
                }
            }
            if ia == 0 {
                ref_lk = lk_tot;
            } else {
                lk_tot += theta;
            }
            update!(lk_tot, set, 1u32 << ia, ia > 0 && set);
        }
        // Two alleles
        if nals > 1 {
            for ia in 0..nals {
                if q[ia] == 0.0 {
                    continue;
                }
                let iaa = (ia + 1) * (ia + 2) / 2 - 1;
                for ib in 0..ia {
                    if q[ib] == 0.0 {
                        continue;
                    }
                    let mut lk_tot: f64 = 0.0;
                    let mut set = false;
                    let fa = (q[ia] / (q[ia] + q[ib])) as f64;
                    let fb = (q[ib] / (q[ia] + q[ib])) as f64;
                    let fa2 = fa * fa;
                    let fb2 = fb * fb;
                    let fab = 2.0 * fa * fb;
                    let ibb = (ib + 1) * (ib + 2) / 2 - 1;
                    let iab = iaa - ia + ib;
                    for &ismpl in &grp.smpl {
                        let p = &pdg[ismpl * ngts..];
                        let mut val: f64 = 0.0;
                        if ploidy[ismpl] == 2 {
                            val = fmadd(fab, p[iab], fmadd(fa2, p[iaa], fb2 * p[ibb]));
                        } else if ploidy[ismpl] == 1 {
                            val = fmadd(fa, p[iaa], fb * p[ibb]);
                        }
                        if val != 0.0 {
                            lk_tot += val.ln();
                            set = true;
                        }
                    }
                    if ia != 0 {
                        lk_tot += theta;
                    }
                    if ib != 0 {
                        lk_tot += theta;
                    }
                    update!(lk_tot, set, (1u32 << ia) | (1u32 << ib), set);
                }
            }
        }
        // Three alleles
        if nals > 2 {
            for ia in 0..nals {
                if q[ia] == 0.0 {
                    continue;
                }
                let iaa = (ia + 1) * (ia + 2) / 2 - 1;
                for ib in 0..ia {
                    if q[ib] == 0.0 {
                        continue;
                    }
                    let ibb = (ib + 1) * (ib + 2) / 2 - 1;
                    let iab = iaa - ia + ib;
                    for ic in 0..ib {
                        if q[ic] == 0.0 {
                            continue;
                        }
                        let mut lk_tot: f64 = 0.0;
                        let mut set = false;
                        let fa = (q[ia] / (q[ia] + q[ib] + q[ic])) as f64;
                        let fb = (q[ib] / (q[ia] + q[ib] + q[ic])) as f64;
                        let fc = (q[ic] / (q[ia] + q[ib] + q[ic])) as f64;
                        let fa2 = fa * fa;
                        let fb2 = fb * fb;
                        let fc2 = fc * fc;
                        let fab = 2.0 * fa * fb;
                        let fac = 2.0 * fa * fc;
                        let fbc = 2.0 * fb * fc;
                        let icc = (ic + 1) * (ic + 2) / 2 - 1;
                        let iac = iaa - ia + ic;
                        let ibc = ibb - ib + ic;
                        for &ismpl in &grp.smpl {
                            let p = &pdg[ismpl * ngts..];
                            let mut val: f64 = 0.0;
                            if ploidy[ismpl] == 2 {
                                let v = fmadd(fa2, p[iaa], fb2 * p[ibb]);
                                let v = fmadd(fc2, p[icc], v);
                                let v = fmadd(fab, p[iab], v);
                                let v = fmadd(fac, p[iac], v);
                                val = fmadd(fbc, p[ibc], v);
                            } else if ploidy[ismpl] == 1 {
                                let v = fmadd(fa, p[iaa], fb * p[ibb]);
                                val = fmadd(fc, p[icc], v);
                            }
                            if val != 0.0 {
                                lk_tot += val.ln();
                                set = true;
                            }
                        }
                        if ia != 0 {
                            lk_tot += theta;
                        }
                        if ib != 0 {
                            lk_tot += theta;
                        }
                        if ic != 0 {
                            lk_tot += theta;
                        }
                        update!(lk_tot, set, (1u32 << ia) | (1u32 << ib) | (1u32 << ic), set);
                    }
                }
            }
        }
        let mut n = 0;
        for i in 0..nals {
            if max_als & (1 << i) != 0 {
                n += 1;
            }
        }
        let grp = &mut self.grps[g];
        grp.max_lk = max_lk;
        grp.ref_lk = ref_lk;
        grp.lk_sum = lk_sum;
        grp.als = max_als;
        grp.nals = n;
        n
    }

    /// mcall_set_ref_genotypes
    fn set_ref_genotypes(&mut self, nals_ori: usize, nsmpl: usize) {
        let ngts = nals_ori * (nals_ori + 1) / 2;
        for i in 0..nals_ori {
            self.ac[i] = 0;
        }
        for isample in 0..nsmpl {
            let ploidy = self.ploidy[isample] as i32;
            let pdg = &self.pdg[isample * ngts..(isample + 1) * ngts];
            let all0 = pdg.iter().all(|&x| x == 0.0);
            let gts = &mut self.gts[isample * 2..isample * 2 + 2];
            if all0 || ploidy == 0 {
                gts[0] = GT_MISSING;
                gts[1] = if ploidy == 2 { GT_MISSING } else { INT32_VEC_END };
            } else {
                gts[0] = gt_unphased(0);
                gts[1] = if ploidy == 2 { gt_unphased(0) } else { INT32_VEC_END };
                self.ac[0] += ploidy;
            }
        }
    }

    /// mcall_call_genotypes for group g.
    fn call_genotypes(&mut self, nals_ori: usize, g: usize) {
        let ngts_ori = nals_ori * (nals_ori + 1) / 2;
        let ngts_new = (self.nals_new * (self.nals_new + 1) / 2) as usize;
        let grp = &self.grps[g];
        let q = &grp.qsum;
        for &ismpl in &grp.smpl {
            let pdg = &self.pdg[ismpl * ngts_ori..(ismpl + 1) * ngts_ori];
            let gb = ismpl * ngts_new;
            let ploidy = self.ploidy[ismpl] as i32;
            let gts = &mut self.gts[ismpl * 2..ismpl * 2 + 2];
            if ploidy == 0 {
                gts[0] = GT_MISSING;
                gts[1] = INT32_VEC_END;
                self.gps[gb] = -1.0;
                continue;
            }
            if pdg.iter().all(|&x| x == 0.0) {
                gts[0] = GT_MISSING;
                gts[1] = if ploidy == 2 { GT_MISSING } else { INT32_VEC_END };
                self.gps[gb] = -1.0;
                continue;
            }
            gts[0] = gt_unphased(0);
            gts[1] = if ploidy == 2 { gt_unphased(0) } else { INT32_VEC_END };
            let mut best_lk: f64 = 0.0;
            for ia in 0..nals_ori {
                if grp.als & (1 << ia) == 0 {
                    continue;
                }
                let iaa = (ia + 1) * (ia + 2) / 2 - 1;
                let lk: f64 = if ploidy == 2 { pdg[iaa] * q[ia] as f64 * q[ia] as f64 } else { pdg[iaa] * q[ia] as f64 };
                let m = self.als_map[ia];
                let igt = if ploidy == 2 { alleles2gt(m, m) } else { m };
                self.gps[(gb as i64 + igt as i64) as usize] = lk as f32;
                if best_lk < lk {
                    best_lk = lk;
                    gts[0] = gt_unphased(m);
                }
            }
            if ploidy == 2 {
                gts[1] = gts[0];
                for ia in 0..nals_ori {
                    if grp.als & (1 << ia) == 0 {
                        continue;
                    }
                    let iaa = (ia + 1) * (ia + 2) / 2 - 1;
                    for ib in 0..ia {
                        if grp.als & (1 << ib) == 0 {
                            continue;
                        }
                        let iab = iaa - ia + ib;
                        let lk: f64 = 2.0 * pdg[iab] * q[ia] as f64 * q[ib] as f64;
                        let igt = alleles2gt(self.als_map[ia], self.als_map[ib]);
                        self.gps[(gb as i64 + igt as i64) as usize] = lk as f32;
                        if best_lk < lk {
                            best_lk = lk;
                            gts[0] = gt_unphased(self.als_map[ib]);
                            gts[1] = gt_unphased(self.als_map[ia]);
                        }
                    }
                }
            } else {
                gts[1] = INT32_VEC_END;
            }
            let (g0, g1) = (gts[0], gts[1]);
            self.ac[gt_allele(g0) as usize] += 1;
            if g1 != INT32_VEC_END {
                self.ac[gt_allele(g1) as usize] += 1;
            }
        }
        if self.output_tags & (CALL_FMT_GQ | CALL_FMT_GP) == 0 {
            return;
        }
        let grp = &self.grps[g];
        for &ismpl in &grp.smpl {
            let gb = ismpl * ngts_new;
            let nmax = match self.ploidy[ismpl] {
                2 => ngts_new,
                1 => grp.nals as usize,
                _ => 0,
            };
            let mut max: f64 = self.gps[gb] as f64;
            if max < 0.0 || nmax == 0 {
                if self.output_tags & CALL_FMT_GP != 0 {
                    let mut nmax = nmax;
                    for i in 0..nmax {
                        self.gps[gb + i] = 0.0;
                    }
                    if nmax == 0 {
                        self.gps[gb] = f32::from_bits(FLOAT_MISSING);
                        nmax += 1;
                    }
                    if nmax < ngts_new {
                        self.gps[gb + nmax] = f32::from_bits(FLOAT_VEC_END);
                    }
                }
                self.gqs[ismpl] = 0;
                continue;
            }
            let mut sum: f64 = self.gps[gb] as f64;
            for i in 1..nmax {
                if max < self.gps[gb + i] as f64 {
                    max = self.gps[gb + i] as f64;
                }
                sum += self.gps[gb + i] as f64;
            }
            max = -4.34294 * (1.0 - max / sum).ln();
            self.gqs[ismpl] = if max <= i8::MAX as f64 { max as i32 } else { i8::MAX as i32 };
            if self.output_tags & CALL_FMT_GP != 0 {
                let mut i = 0;
                while i < nmax {
                    self.gps[gb + i] = (self.gps[gb + i] as f64 / sum) as f32;
                    i += 1;
                }
                while i < ngts_new {
                    self.gps[gb + i] = f32::from_bits(FLOAT_VEC_END);
                    i += 1;
                }
            }
        }
    }

    /// mcall_trim_and_update_PLs (in place, as C does it).
    fn trim_and_update_pls(&self, h: &Header, rec: &mut Record, pls: &mut Vec<i32>, nals_ori: usize, nals_new: usize, nsmpl: usize) {
        let npls_src = nals_ori * (nals_ori + 1) / 2;
        let npls_dst = nals_new * (nals_new + 1) / 2;
        let (mut src, mut dst) = (0usize, 0usize);
        for isample in 0..nsmpl {
            let ploidy = self.ploidy[isample];
            if ploidy == 2 {
                for ia in 0..npls_dst {
                    pls[dst + ia] = pls[src + self.pl_map[ia] as usize];
                }
            } else if ploidy == 1 {
                let mut ia = 0;
                while ia < nals_new {
                    let isrc = (ia + 1) * (ia + 2) / 2 - 1;
                    pls[dst + ia] = pls[src + self.pl_map[isrc] as usize];
                    ia += 1;
                }
                if ia < npls_dst {
                    pls[dst + ia] = INT32_VEC_END;
                }
            } else {
                pls[dst] = INT32_MISSING;
                pls[dst + 1] = INT32_VEC_END;
            }
            src += npls_src;
            dst += npls_dst;
        }
        update_format_i32_id(h, rec, self.ids.pl, &pls[..npls_dst * nsmpl]);
    }

    /// mcall_trim_and_update_numberR
    fn trim_and_update_number_r(&self, h: &Header, rec: &mut Record, nals_ori: usize, nals_new: usize) {
        if nals_ori == nals_new {
            return;
        }
        // INFO fields (QS is gone already; a float Number=R tag is written back as int32 bits, as C does).
        // Rewriting a tag keeps its place in the list, so the index walk sees every tag once.
        let mut i = 0;
        while i < rec.info.len() {
            let key = rec.info[i].key;
            i += 1;
            if length_of(h.id_info(key, HL_INFO)) != VL_R {
                continue;
            }
            let vals: Vec<i32> = match type_of(h.id_info(key, HL_INFO)) {
                HT_INT => match get_info_i32_id(h, rec, key) {
                    Ok(v) if !v.is_empty() => v,
                    _ => continue,
                },
                HT_REAL => match get_info_f32_id(h, rec, key) {
                    Ok(v) if !v.is_empty() => v.iter().map(|x| x.to_bits() as i32).collect(),
                    _ => continue,
                },
                _ => continue,
            };
            if nals_new == 1 {
                update_info_id(h, rec, key, Some(InfoVals::Int(&vals[..1])));
            } else {
                let mut out = vec![0i32; nals_new];
                for j in 0..nals_ori {
                    let k = self.als_map[j];
                    if k == -1 {
                        continue;
                    }
                    out[k as usize] = if j < vals.len() { vals[j] } else { 0 };
                }
                update_info_id(h, rec, key, Some(InfoVals::Int(&out)));
            }
        }
        // FORMAT fields
        let nsmpl = h.n_samples();
        let mut v: Vec<i32> = Vec::new();
        let mut i = 0;
        while i < rec.fmt.len() {
            let id = rec.fmt[i].id;
            i += 1;
            if length_of(h.id_info(id, HL_FMT)) != VL_R {
                continue;
            }
            match type_of(h.id_info(id, HL_FMT)) {
                HT_INT => {
                    match get_format_i32_into(h, rec, id, &mut v) {
                        Ok(n) if n > 0 => {}
                        _ => continue,
                    }
                }
                HT_REAL => {
                    let Some(x) = get_format_f32_bits(h, rec, id) else { continue };
                    v = x;
                }
                _ => continue,
            }
            let mut out = vec![0i32; nals_new * nsmpl];
            for j in 0..nsmpl {
                for k in 0..nals_ori {
                    let l = self.als_map[k];
                    if l == -1 {
                        continue;
                    }
                    out[j * nals_new + l as usize] = v[j * nals_ori + k];
                }
            }
            // written with bcf_update_format_int32 for either type, as C does
            update_format_i32_id(h, rec, id, &out);
        }
    }

    /// mcall_constrain_alleles: the record's alleles replaced by the -T ones (an allele the record lacks takes
    /// the unseen allele's likelihoods), PL, QS and the Number=R FORMAT tags mapped to them.
    fn constrain_alleles(&mut self, h: &Header, rec: &mut Record, unseen: &mut i32) -> Result<(), String> {
        let tgt = self.tgt_als.clone().unwrap();
        let tn = tgt.len();
        if self.als_map.len() < tn + 1 {
            self.als_map.resize(tn + 1, 0);
        }
        let npm = (tn + 1) * (tn + 2) / 2;
        if self.pl_map.len() < npm {
            self.pl_map.resize(npm, 0);
        }
        for i in 1..self.als_map.len() {
            self.als_map[i] = -1;
        }
        let mut vcmp = Vcmp::default();
        if vcmp.set_ref(&rec.alleles[0], &tgt[0]) < 0 {
            return Err(format!(
                "The reference alleles are not compatible at {}:{} .. {} vs {}\n",
                String::from_utf8_lossy(h.ctg_name(rec.rid)),
                rec.pos + 1,
                String::from_utf8_lossy(&tgt[0]),
                String::from_utf8_lossy(&rec.alleles[0])
            ));
        }
        let mut als: Vec<Vec<u8>> = vec![tgt[0].clone()];
        self.als_map[0] = 0;
        let mut has_new = false;
        let mut nals = 1usize;
        for i in 1..tn {
            als.push(tgt[i].clone());
            let j = vcmp.find_allele(&rec.alleles[1..], &tgt[i]);
            if j >= 0 {
                self.als_map[nals] = j + 1;
            } else {
                self.als_map[nals] = if *unseen >= 0 { *unseen } else { rec.n_allele as i32 - 1 };
                has_new = true;
            }
            nals += 1;
        }
        if *unseen != 0 {
            if self.als_map.len() < nals + 1 {
                self.als_map.resize(nals + 1, -1);
            }
            self.als_map[nals] = *unseen;
            als.push(rec.alleles[*unseen as usize].clone());
            nals += 1;
        }
        if !has_new && nals == rec.n_allele {
            return Ok(());
        }
        update_alleles(rec, als);
        let mut k = 0;
        for i in 0..nals {
            for j in 0..=i {
                let (a, b) = (self.als_map[i], self.als_map[j]);
                if k >= self.pl_map.len() {
                    self.pl_map.resize(k + 1, 0);
                }
                self.pl_map[k] = if a > b { a * (a + 1) / 2 + b } else { b * (b + 1) / 2 + a };
                k += 1;
            }
        }
        let nsmpl = h.n_samples();
        let ori = get_format_i32_id(h, rec, self.ids.pl).unwrap_or_default();
        let npls_ori = if nsmpl > 0 { ori.len() / nsmpl } else { 0 };
        let npls_new = k;
        let mut newpl = vec![0i32; npls_new * nsmpl];
        for i in 0..nsmpl {
            let op = &ori[i * npls_ori..];
            for k in 0..npls_new {
                let mut v = op[self.pl_map[k] as usize];
                if v == INT32_MISSING && *unseen >= 0 {
                    let (ia, ib) = gt2alleles(self.pl_map[k]);
                    let mut k_ori = alleles2gt(ia, *unseen) as usize;
                    if op[k_ori] == INT32_MISSING {
                        k_ori = alleles2gt(ib, *unseen) as usize;
                    }
                    if op[k_ori] == INT32_MISSING {
                        k_ori = alleles2gt(*unseen, *unseen) as usize;
                    }
                    v = op[k_ori];
                }
                if k == 0 && v == INT32_VEC_END {
                    v = INT32_MISSING;
                }
                newpl[i * npls_new + k] = v;
            }
        }
        update_format_i32_id(h, rec, self.ids.pl, &newpl);
        // QS
        let qs = get_info_f32_id(h, rec, self.ids.qs);
        let nqs: i32 = match &qs {
            Ok(v) => v.len() as i32,
            Err(e) => *e,
        };
        {
            let q = &mut self.grps[0].qsum;
            if let Ok(v) = &qs {
                if q.len() < v.len() {
                    q.resize(v.len(), 0.0);
                }
                q[..v.len()].copy_from_slice(v);
            }
        }
        let mut nq = vec![0f32; nals];
        for i in 0..nals {
            nq[i] = if self.als_map[i] < nqs { self.grps[0].qsum[self.als_map[i] as usize] } else { 0.0 };
        }
        update_info_id(h, rec, self.ids.qs, Some(InfoVals::Float(&nq)));
        // Number=R FORMAT tags (int or float, copied as 4-byte values)
        let ids: Vec<(i32, usize)> = rec.fmt.iter().map(|f| (f.id, f.n)).collect();
        for (id, fn_) in ids {
            if length_of(h.id_info(id, HL_FMT)) != VL_R {
                continue;
            }
            let typ = type_of(h.id_info(id, HL_FMT));
            let name = h.ids[id as usize].clone();
            if typ == HT_INT {
                let Ok(v) = get_format_i32(h, rec, &name) else { continue };
                if v.is_empty() {
                    continue;
                }
                let mut out = vec![0i32; nsmpl * nals];
                for j in 0..nsmpl {
                    for k in 0..nals {
                        out[j * nals + k] = v[j * fn_ + self.als_map[k] as usize];
                    }
                }
                update_format_i32(h, rec, &name, &out);
            } else if typ == HT_REAL {
                let Some(v) = get_format_f32_bits(h, rec, id) else { continue };
                let mut out = vec![0f32; nsmpl * nals];
                for j in 0..nsmpl {
                    for k in 0..nals {
                        out[j * nals + k] = f32::from_bits(v[j * fn_ + self.als_map[k] as usize] as u32);
                    }
                }
                update_format_f32(h, rec, &name, &out);
            }
        }
        if *unseen != 0 {
            *unseen = nals as i32 - 1;
        }
        Ok(())
    }

    /// mcall: -2 skip the site, 0 not a variant, 1 a reference site, else the number of alleles.
    pub fn mcall(&mut self, h: &Header, rec: &mut Record) -> Result<i32, String> {
        let mut unseen = self.unseen as i32;
        if self.flag & CALL_CONSTR_ALLELES != 0 {
            self.constrain_alleles(h, rec, &mut unseen)?;
        }
        let unseen = unseen;
        let nsmpl = h.n_samples();
        let nals_ori = rec.n_allele;
        if self.ac.len() < nals_ori {
            self.ac.resize(nals_ori, 0);
        }
        if self.als_map.len() < nals_ori {
            self.als_map.resize(nals_ori, 0);
        }
        let npl = nals_ori * (nals_ori + 1) / 2;
        if self.pl_map.len() < npl {
            self.pl_map.resize(npl, 0);
        }

        let mut pls = std::mem::take(&mut self.pls_buf);
        let n_pls: i64 = match get_format_i32_into(h, rec, self.ids.pl, &mut pls) {
            Ok(n) => n as i64,
            Err(e) => e as i64,
        };
        if n_pls != (nsmpl * npl) as i64 && n_pls != (nsmpl * nals_ori) as i64 {
            return Err(format!("Wrong number of PL fields? nals={} npl={}\n", nals_ori, n_pls));
        }
        let ret = self.mcall_body(h, rec, pls_take(&mut pls), nsmpl, nals_ori, npl, unseen);
        self.pls_buf = pls;
        ret
    }

    fn mcall_body(&mut self, h: &Header, rec: &mut Record, pls: &mut Vec<i32>, nsmpl: usize, nals_ori: usize, npl: usize, unseen: i32) -> Result<i32, String> {
        let ngts_ori = npl;
        if pls.len() < nsmpl * ngts_ori {
            pls.resize(nsmpl * ngts_ori, INT32_VEC_END);
        }
        self.pdg.clear();
        self.pdg.resize(nsmpl * ngts_ori, 0.0);
        set_pdg(&self.pl2p, pls, &mut self.pdg, nsmpl, ngts_ori, unseen);

        // QS: f_x = QS/N
        let qs = info_f32_into(h, rec, self.ids.qs, &mut self.f32_buf);
        let nqs = match qs {
            Ok(n) => n as i32,
            Err(e) => e,
        };
        if nqs <= 0 {
            return Err(format!(
                "The QS annotation not present at {}:{}\n",
                String::from_utf8_lossy(h.ctg_name(rec.rid)),
                rec.pos + 1
            ));
        }
        {
            let q = &mut self.grps[0].qsum;
            let v = &self.f32_buf;
            if q.len() < v.len() {
                q.resize(v.len(), 0.0);
            }
            q[..v.len()].copy_from_slice(v);
            if (nqs as usize) < nals_ori {
                if q.len() < nals_ori {
                    q.resize(nals_ori, 0.0);
                }
                for i in nqs as usize..nals_ori {
                    q[i] = 0.0;
                }
            }
        }
        for g in &mut self.grps {
            let mut sum: f32 = 0.0;
            for i in 0..nals_ori {
                sum += g.qsum[i];
            }
            if sum != 0.0 {
                for i in 0..nals_ori {
                    g.qsum[i] /= sum;
                }
            }
        }
        if self.qs_id >= 0 {
            remove_info_id(rec, self.qs_id);
        }

        if nals_ori > 32 {
            eprintln!("Too many alleles at {}:{}, skipping.", String::from_utf8_lossy(h.ctg_name(rec.rid)), rec.pos + 1);
            return Ok(0);
        }

        self.als_new = 0;
        let (mut ref_lk, mut lk_sum, mut max_qual) = (f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for j in 0..self.grps.len() {
            self.find_best_alleles(nals_ori, j);
            let grp = &self.grps[j];
            self.als_new |= grp.als as i32;
            if grp.max_lk == f64::NEG_INFINITY {
                continue;
            }
            let qual = -4.343 * (grp.ref_lk - logsumexp2(grp.lk_sum, grp.ref_lk));
            if max_qual < qual {
                max_qual = qual;
                lk_sum = grp.lk_sum;
                ref_lk = grp.ref_lk;
            }
        }
        if self.als_new & 1 == 0 {
            self.als_new |= 1;
        }
        let is_variant = self.als_new != 1;
        if self.flag & CALL_VARONLY != 0 && !is_variant {
            return Ok(0);
        }

        self.nals_new = 0;
        for i in 0..nals_ori {
            if self.flag & CALL_KEEP_UNSEEN != 0 && i as i32 == unseen && self.nals_new == 1 {
                self.nals_new += 1;
                self.als_new |= 1 << i;
            }
            if i > 0 && i as i32 == unseen {
                continue;
            }
            if self.flag & CALL_KEEPALT != 0 {
                self.als_new |= 1 << i;
            }
            if self.als_new & (1 << i) != 0 {
                self.nals_new += 1;
            }
        }
        self.init_allele_trimming_maps(nals_ori, self.als_new);
        let nals_new = self.nals_new as usize;

        let mut n_ac: i32 = 0;
        if self.als_new == 1 {
            self.set_ref_genotypes(nals_ori, nsmpl);
            update_format_i32_id(h, rec, self.ids.pl, &[]);
        } else if !is_variant {
            self.set_ref_genotypes(nals_ori, nsmpl);
            self.trim_and_update_pls(h, rec, pls, nals_ori, nals_new, nsmpl);
        } else {
            let ngts_new = nals_new * (nals_new + 1) / 2;
            // room for the indexes C may write past the per-sample block (an allele mapped beyond nals_new)
            let need = ngts_new * nsmpl + ngts_ori + 1;
            if self.gps.len() < need {
                self.gps.resize(need, 0.0);
            }
            for i in 0..nals_new {
                self.ac[i] = 0;
            }
            if self.flag & CALL_CONSTR_TRIO != 0 && nals_new > 4 {
                eprintln!("Too many alleles at {}:{}, skipping.", String::from_utf8_lossy(h.ctg_name(rec.rid)), rec.pos + 1);
                return Ok(0);
            }
            if self.output_tags & (CALL_FMT_GQ | CALL_FMT_GP) != 0 {
                for x in self.gps[..nsmpl * ngts_new].iter_mut() {
                    *x = 0.0;
                }
                for x in self.gqs.iter_mut() {
                    *x = 0;
                }
            }
            for i in 0..self.grps.len() {
                if self.flag & CALL_CONSTR_TRIO != 0 {
                    return Err("todo: constrained trio calling temporarily disabled\n".into());
                }
                self.call_genotypes(nals_ori, i);
            }
            for i in 1..nals_new {
                n_ac += self.ac[i];
            }
            if n_ac == 0 && self.flag & CALL_VARONLY != 0 {
                return Ok(0);
            }
            if self.output_tags & CALL_FMT_GP != 0 {
                let v = self.gps[..nsmpl * ngts_new].to_vec();
                update_format_f32_id(h, rec, self.ids.gp, &v);
            }
            if self.output_tags & CALL_FMT_GQ != 0 {
                let v = self.gqs.clone();
                update_format_i32_id(h, rec, self.ids.gq, &v);
            }
            self.trim_and_update_pls(h, rec, pls, nals_ori, nals_new, nsmpl);
        }
        if nals_ori != nals_new {
            self.trim_and_update_number_r(h, rec, nals_ori, nals_new);
        }

        // QUAL
        if n_ac != 0 {
            rec.qual = (max_qual as f32).to_bits();
        } else if lk_sum != f64::NEG_INFINITY {
            rec.qual = ((-4.343 * (lk_sum - logsumexp2(lk_sum, ref_lk))) as f32).to_bits();
        } else if self.ac[0] != 0 {
            let q = if self.theta != 0.0 { -4.343 * self.theta } else { 0.0 };
            rec.qual = (q as f32).to_bits();
        } else {
            rec.qual = FLOAT_MISSING;
        }

        // AC, AN
        if nals_new > 1 {
            update_info_id(h, rec, self.ids.ac, Some(InfoVals::Int(&self.ac[1..nals_new])));
        }
        n_ac += self.ac[0];
        update_info_id(h, rec, self.ids.an, Some(InfoVals::Int(&[n_ac])));

        // Remove unused alleles
        let mut keep = [0usize; 32];
        for i in 0..nals_ori {
            let m = self.als_map[i];
            if m >= 0 && (m as usize) < nals_new {
                keep[m as usize] = i;
            }
        }
        keep_alleles(rec, &keep[..nals_new]);
        update_format_i32_id(h, rec, self.ids.gt, &self.gts[..nsmpl * 2]);

        // DP4 and PV4 tags
        if self.i16_id >= 0 {
            let mut a = [0f32; 16];
            if info_f32_16(rec, self.i16_id, &mut a) {
                {
                    let dp = [a[0] as i32, a[1] as i32, a[2] as i32, a[3] as i32];
                    update_info_id(h, rec, self.ids.dp4, Some(InfoVals::Int(&dp)));
                    let dp4_sum: f32 = a[0] + a[1] + a[2] + a[3];
                    let mq: f32 = if dp4_sum > 0.0 { (a[8] + a[10]) / dp4_sum } else { 0.0 };
                    update_info_id(h, rec, self.ids.mq, Some(InfoVals::Float(&[mq])));
                }
            }
            remove_info_id(rec, self.i16_id);
        }
        Ok(if is_variant { self.nals_new } else { 1 })
    }
}

/// %.2f of a double (the prior warning).
fn fmt_2f(v: f64) -> String {
    format!("{:.2}", v)
}

/// A FORMAT float tag's values (bits as int32), as bcf_get_format_values(BCF_HT_REAL) fills them.
fn get_format_f32_bits(h: &Header, r: &Record, id: i32) -> Option<Vec<i32>> {
    let f = r.fmt.iter().find(|f| f.id == id)?;
    if f.typ != BT_FLOAT {
        return None;
    }
    let nsmpl = h.n_samples();
    let mut out = Vec::with_capacity(nsmpl * f.n);
    for i in 0..nsmpl {
        let mut j = 0;
        while j < f.n {
            let b = get_float_bits(&f.data, i * f.n + j);
            if b == FLOAT_VEC_END {
                out.push(b as i32);
                j += 1;
                break;
            }
            out.push(b as i32);
            j += 1;
        }
        while j < f.n {
            out.push(FLOAT_VEC_END as i32);
            j += 1;
        }
    }
    Some(out)
}

pub fn remove_info_id(r: &mut Record, id: i32) {
    if let Some(i) = r.info.iter().position(|f| f.key == id) {
        r.remove_info_at(i);
    }
}

fn pls_take(v: &mut Vec<i32>) -> &mut Vec<i32> {
    v
}

/// bcf_get_info_float by id into a buffer: Ok(number of values) or the error code.
fn info_f32_into(h: &Header, r: &Record, id: i32, out: &mut Vec<f32>) -> Result<usize, i32> {
    out.clear();
    if !idinfo_exists(h, HL_INFO, id) {
        return Err(-1);
    }
    if type_of(h.id_info(id, HL_INFO)) != HT_REAL {
        return Err(-2);
    }
    let Some(f) = r.info.iter().find(|f| f.key == id) else { return Err(-3) };
    for j in 0..f.len {
        match f.typ {
            BT_FLOAT => {
                let b = get_float_bits(&f.data, j);
                if b == FLOAT_VEC_END {
                    break;
                }
                out.push(f32::from_bits(b));
            }
            BT_INT8 | BT_INT16 | BT_INT32 => {
                let v = get_int(f.typ, &f.data, j);
                if v == INT32_VEC_END as i64 {
                    break;
                }
                out.push(f32::from_bits(v as i32 as u32));
            }
            _ => return Err(-2),
        }
    }
    Ok(out.len())
}

/// info_f32_by_id when the tag has exactly 16 values (I16), without allocating.
fn info_f32_16(r: &Record, id: i32, a: &mut [f32; 16]) -> bool {
    let Some(f) = r.info.iter().find(|f| f.key == id) else { return false };
    let mut n = 0;
    for j in 0..f.len {
        let x = match f.typ {
            BT_FLOAT => {
                let b = get_float_bits(&f.data, j);
                if b == FLOAT_VEC_END {
                    break;
                }
                f32::from_bits(b)
            }
            BT_INT8 | BT_INT16 | BT_INT32 => {
                let v = get_int(f.typ, &f.data, j);
                if v == INT32_VEC_END as i64 {
                    break;
                }
                f32::from_bits(v as i32 as u32)
            }
            _ => return false,
        };
        if n == 16 {
            return false;
        }
        a[n] = x;
        n += 1;
    }
    n == 16
}
