//! align.c: base-level alignment of each chain (left extension, gap filling between anchors, right extension) with
//! ksw2, Z-drop and inversion tests, CIGAR fix-ups, alignment scores, and the long-read DP-score recalibration.

use crate::hit::{cal_mblen, filter_hits, hit_sort, split_hit, Hit, PARENT_TMP_PRI, PARENT_UNSET};
use crate::gpu::{D2Task, D2_OUT_N, D2_QLEN_MAX, D2_TLEN_MAX};
use crate::ksw2::{self, Ez, KswBuf};
use crate::l2b::L2b;
use crate::opt::{Opt, F_EQX, F_METH, F_WRITE_CS, F_WRITE_DS, F_WRITE_MD};
use crate::seed::{Anchor, SEED_IGNORE, SEED_LONG_JOIN};
use crate::util::{fmadd, fmsub, mb_log2};

pub const CIGAR_MATCH: u32 = 0;
pub const CIGAR_INS: u32 = 1;
pub const CIGAR_DEL: u32 = 2;
pub const CIGAR_N_SKIP: u32 = 3;
pub const CIGAR_EQ_MATCH: u32 = 7;
pub const CIGAR_X_MISMATCH: u32 = 8;

#[derive(Default)]
pub struct AlignBuf {
    pub ksw: KswBuf,
    pub ez: Ez,
    tseq: Vec<u8>,
    qseq: Vec<u8>,
    pub d2: D2Ctx,
}

/// The extension DP on the GPU (gpu.rs, mapmain.rs): what align_pair does with a ksw2::extd2 call.
#[derive(Clone, Copy, Default, PartialEq, Eq, Debug)]
pub enum D2Mode {
    /// Computes it.
    #[default]
    Off,
    /// Records it (inputs and sequences) and stands it in as "no Z-drop, no CIGAR", which leaves the inputs of the
    /// later calls of the hit as they will be (except after a Z-drop in gap filling).
    Collect,
    /// Takes the GPU's answer when the call is the read's recorded one, byte for byte; computes it otherwise.
    Replay,
}

/// A batch's calls, their bytes and the GPU's answers, during the replay pass (owned by mapmain's batch).
#[derive(Clone, Copy)]
pub struct D2Batch {
    pub task: *const D2Task,
    pub n_task: usize,
    pub seq: *const u8,
    pub n_seq: usize,
    pub out: *const i32, // D2_OUT_N per task; null: no answers
}

impl Default for D2Batch {
    fn default() -> D2Batch {
        D2Batch { task: std::ptr::null(), n_task: 0, seq: std::ptr::null(), n_seq: 0, out: std::ptr::null() }
    }
}

// SAFETY: the batch outlives the replay pass, and the pass only reads it.
unsafe impl Send for D2Batch {}
unsafe impl Sync for D2Batch {}

/// A thread's state for the extension DP on the GPU.
#[derive(Default)]
pub struct D2Ctx {
    pub mode: D2Mode,
    /// The scoring the GPU was set up with: other calls stay on the CPU.
    pub mat: [i8; 25],
    pub gap: [i8; 4],
    /// Collect: the calls, and their bytes (query then target).
    pub tasks: Vec<D2Task>,
    pub seq: Vec<u8>,
    /// Replay: the batch, and the read's calls in it.
    pub batch: D2Batch,
    pub rpos: usize,
    pub rend: usize,
    pub n_gpu: u64,
    pub n_cpu: u64,
    pub n_miss: u64,
    pub n_left: u64,
}

/// align_pair's ksw2::extd2 call through d2 (D2Mode): true if ez holds the answer, false if the CPU is to compute it.
#[allow(clippy::too_many_arguments)]
fn d2_hook(d2: &mut D2Ctx, qseq: &[u8], tseq: &[u8], mat: &[i8; 25], gap: [i8; 4], w: i32, zdrop: i32, end_bonus: i32, flag: i32, ez: &mut Ez) -> bool {
    let (qlen, tlen) = (qseq.len(), tseq.len());
    let r16 = |x: i32| (i16::MIN as i32..=i16::MAX as i32).contains(&x);
    if d2.mode == D2Mode::Off
        || flag & (ksw2::EZ_SCORE_ONLY | ksw2::EZ_GENERIC_SC | ksw2::EZ_APPROX_DROP) != 0
        || qlen == 0
        || tlen == 0
        || qlen > D2_QLEN_MAX as usize
        || tlen > D2_TLEN_MAX as usize
        || !(r16(w) && r16(zdrop) && r16(end_bonus))
        || gap != d2.gap
        || *mat != d2.mat
    {
        return false;
    }
    let task = D2Task { q_off: 0, t_off: 0, qlen: qlen as u16, tlen: tlen as u16, w: w as i16, zdrop: zdrop as i16, end_bonus: end_bonus as i16, flag: flag as u16 };
    if d2.mode == D2Mode::Collect {
        let off = d2.seq.len() as u32;
        d2.tasks.push(D2Task { q_off: off, t_off: off + qlen as u32, ..task });
        d2.seq.extend_from_slice(qseq);
        d2.seq.extend_from_slice(tseq);
        ez.reset();
        ez.score = 0;
        return true;
    }
    let b = d2.batch;
    if b.out.is_null() || d2.rend > b.n_task {
        d2.n_miss += 1;
        return false;
    }
    // SAFETY: the batch lives through the replay pass (D2Batch).
    let (tasks, seq) = unsafe { (std::slice::from_raw_parts(b.task, b.n_task), std::slice::from_raw_parts(b.seq, b.n_seq)) };
    // the read's next recorded call, or one a little further if the collect pass took another path
    let mut k = d2.rpos;
    while k < d2.rend && k < d2.rpos + 4 {
        let t = &tasks[k];
        let (q0, t0) = (t.q_off as usize, t.t_off as usize);
        if (D2Task { q_off: 0, t_off: 0, ..*t }) == task && seq.get(q0..q0 + qlen) == Some(qseq) && seq.get(t0..t0 + tlen) == Some(tseq) {
            break;
        }
        k += 1;
    }
    if k >= d2.rend || k >= d2.rpos + 4 {
        d2.n_miss += 1;
        return false;
    }
    d2.rpos = k + 1;
    // SAFETY: the job wrote D2_OUT_N int32 for each of its n_task calls.
    let o = unsafe { std::slice::from_raw_parts(b.out.add(k * D2_OUT_N), D2_OUT_N) };
    if o[10] < 0 {
        if o[10] == crate::gpu::D2_LEFT {
            d2.n_left += 1; // the GPU did not get to it
        } else {
            d2.n_cpu += 1; // the CIGAR did not fit
        }
        return false;
    }
    ez.reset();
    ez.max = o[0] as u32;
    ez.zdropped = o[1] != 0;
    ez.max_q = o[2];
    ez.max_t = o[3];
    ez.mqe = o[4];
    ez.mqe_t = o[5];
    ez.mte = o[6];
    ez.mte_q = o[7];
    ez.score = o[8];
    ez.reach_end = o[9] != 0;
    ez.cigar.extend(o[11..11 + o[10] as usize].iter().map(|&c| c as u32));
    d2.n_gpu += 1;
    true
}

#[inline(always)]
fn min32(a: i32, b: i32) -> i32 {
    if a < b { a } else { b }
}

#[allow(clippy::too_many_arguments)]
fn update_max_zdrop(score: i32, i: i32, j: i32, max: &mut i32, max_i: &mut i32, max_j: &mut i32, e: i32, max_zdrop: &mut i32, pos: &mut [[i32; 2]; 2]) {
    if score < *max {
        let li = i - *max_i;
        let lj = j - *max_j;
        let diff = if li > lj { li - lj } else { lj - li };
        let z = *max - score - diff * e;
        if z > *max_zdrop {
            *max_zdrop = z;
            pos[0][0] = *max_i;
            pos[0][1] = i;
            pos[1][0] = *max_j;
            pos[1][1] = j;
        }
    } else {
        *max = score;
        *max_i = i;
        *max_j = j;
    }
}

/// mm_test_zdrop: 1 for a Z-drop, 2 for a likely inversion in the worst stretch, 0 otherwise.
fn test_zdrop(opt: &Opt, qseq: &[u8], tseq: &[u8], cigar: &[u32], mat: &[i8; 25], is_sr: bool) -> i32 {
    let (mut score, mut max, mut max_i, mut max_j) = (0i32, i32::MIN, -1i32, -1i32);
    let (mut i, mut j, mut max_zdrop) = (0i32, 0i32, 0i32);
    let mut pos = [[-1i32, -1], [-1, -1]];
    for &c in cigar {
        let (op, len) = (c & 0xf, (c >> 4) as i32);
        if op == CIGAR_MATCH {
            for l in 0..len {
                score += mat[tseq[(i + l) as usize] as usize * 5 + qseq[(j + l) as usize] as usize] as i32;
                update_max_zdrop(score, i + l, j + l, &mut max, &mut max_i, &mut max_j, opt.e, &mut max_zdrop, &mut pos);
            }
            i += len;
            j += len;
        } else if op == CIGAR_INS || op == CIGAR_DEL || op == CIGAR_N_SKIP {
            score -= opt.q + opt.e * len;
            if op == CIGAR_INS {
                j += len;
            } else {
                i += len;
            }
            update_max_zdrop(score, i, j, &mut max, &mut max_i, &mut max_j, opt.e, &mut max_zdrop, &mut pos);
        }
    }
    let q_len = pos[1][1] - pos[1][0];
    let t_len = pos[0][1] - pos[0][0];
    if !is_sr && max_zdrop > opt.zdrop_inv && q_len < opt.max_gap && t_len < opt.max_gap {
        let mut qseq2 = vec![0u8; q_len.max(0) as usize];
        for ii in 0..q_len {
            let c = qseq[(pos[1][1] - ii - 1) as usize];
            qseq2[ii as usize] = if c >= 4 { 4 } else { 3 - c };
        }
        let mut qp = ksw2::ll_qinit(2, q_len, &qseq2, 5, mat);
        let (mut q_off, mut t_off) = (0, 0);
        let sc = ksw2::ll_i16(&mut qp, t_len, &tseq[pos[0][0] as usize..], opt.q, opt.e, &mut q_off, &mut t_off);
        if sc >= opt.min_chain_score * opt.a && sc >= opt.min_dp_max * opt.a {
            return 2;
        }
    }
    if max_zdrop > opt.zdrop { 1 } else { 0 }
}

/// mb_fix_cigar: indels left-aligned, I/D runs merged, zero-length operations removed, a leading I/D dropped (the
/// shifts of the query and target starts returned).
fn fix_cigar(r: &mut Hit, qseq: &[u8], tseq: &[u8], qshift: &mut i32, tshift: &mut i32) {
    *qshift = 0;
    *tshift = 0;
    let rev = r.rev;
    let p = r.p.as_mut().unwrap();
    if p.cigar.len() <= 1 {
        return;
    }
    let cg = &mut p.cigar;
    let n = cg.len();
    let (mut toff, mut qoff, mut to_shrink) = (0i32, 0i32, false);
    for k in 0..n {
        let (op, len) = (cg[k] & 0xf, (cg[k] >> 4) as i32);
        if len == 0 {
            to_shrink = true;
        }
        if op == CIGAR_MATCH {
            toff += len;
            qoff += len;
        } else if op == CIGAR_INS || op == CIGAR_DEL {
            if k > 0 && k < n - 1 && cg[k - 1] & 0xf == 0 && cg[k + 1] & 0xf == 0 {
                let prev_len = (cg[k - 1] >> 4) as i32;
                let mut l = 0;
                if op == CIGAR_INS {
                    while l < prev_len {
                        if qseq[(qoff - 1 - l) as usize] != qseq[(qoff + len - 1 - l) as usize] {
                            break;
                        }
                        l += 1;
                    }
                } else {
                    while l < prev_len {
                        if tseq[(toff - 1 - l) as usize] != tseq[(toff + len - 1 - l) as usize] {
                            break;
                        }
                        l += 1;
                    }
                }
                if l > 0 {
                    cg[k - 1] = cg[k - 1].wrapping_sub((l as u32) << 4);
                    cg[k + 1] = cg[k + 1].wrapping_add((l as u32) << 4);
                    qoff -= l;
                    toff -= l;
                }
                if l == prev_len {
                    to_shrink = true;
                }
            }
            if op == CIGAR_INS {
                qoff += len;
            } else {
                toff += len;
            }
        } else if op == CIGAR_N_SKIP {
            toff += len;
        }
    }
    let _ = (qoff, toff);
    let mut k = 0usize;
    while n >= 2 && k < n - 2 {
        let opk = cg[k] & 0xf;
        if opk > 0 && opk + (cg[k + 1] & 0xf) == 3 {
            let mut s = [0u32; 3];
            let mut l = k;
            while l < n {
                let op = cg[l] & 0xf;
                if op == CIGAR_INS || op == CIGAR_DEL || cg[l] >> 4 == 0 {
                    s[op as usize] += cg[l] >> 4;
                } else {
                    break;
                }
                l += 1;
            }
            if s[1] > 0 && s[2] > 0 && l - k > 2 {
                cg[k] = s[1] << 4 | CIGAR_INS;
                cg[k + 1] = s[2] << 4 | CIGAR_DEL;
                k += 2;
                while k < l {
                    cg[k] &= 0xf;
                    k += 1;
                }
                to_shrink = true;
            }
            k = l;
        }
        k += 1;
    }
    if to_shrink {
        cg.retain(|&c| c >> 4 != 0);
        let n = cg.len();
        let mut l = 0usize;
        for k in 0..n {
            if k == n - 1 || cg[k] & 0xf != cg[k + 1] & 0xf {
                cg[l] = cg[k];
                l += 1;
            } else {
                cg[k + 1] = cg[k + 1].wrapping_add(cg[k] >> 4 << 4);
            }
        }
        cg.truncate(l);
    }
    if !cg.is_empty() && (cg[0] & 0xf == CIGAR_INS || cg[0] & 0xf == CIGAR_DEL) {
        let l = (cg[0] >> 4) as i32;
        if cg[0] & 0xf == CIGAR_INS {
            if rev {
                r.qe -= l;
            } else {
                r.qs += l;
            }
            *qshift = l;
        } else {
            r.ts += l as i64;
            *tshift = l;
        }
        r.p.as_mut().unwrap().cigar.remove(0);
    }
}

/// mm_update_cigar_eqx (--eqx)
fn update_cigar_eqx(r: &mut Hit, qseq: &[u8], tseq: &[u8]) {
    let p = match r.p.as_mut() {
        Some(p) => p,
        None => return,
    };
    let mut n_x = 0;
    let (mut toff, mut qoff) = (0usize, 0usize);
    for &c in &p.cigar {
        let (op, mut len) = (c & 0xf, (c >> 4) as usize);
        if op == CIGAR_MATCH {
            while len > 0 {
                let mut l = 0;
                while l < len && qseq[qoff + l] == tseq[toff + l] && qseq[qoff + l] < 4 {
                    l += 1;
                }
                len -= l;
                toff += l;
                qoff += l;
                let mut l = 0;
                while l < len && !(qseq[qoff + l] == tseq[toff + l] && qseq[qoff + l] < 4) {
                    l += 1;
                }
                if l > 0 {
                    n_x += 1;
                }
                len -= l;
                toff += l;
                qoff += l;
            }
        } else if op == CIGAR_INS {
            qoff += len;
        } else if op == CIGAR_DEL || op == CIGAR_N_SKIP {
            toff += len;
        }
    }
    if n_x == 0 {
        for c in p.cigar.iter_mut() {
            if *c & 0xf == CIGAR_MATCH {
                *c = (*c >> 4) << 4 | CIGAR_EQ_MATCH;
            }
        }
        return;
    }
    let mut out = Vec::with_capacity(p.cigar.len() * 2);
    let (mut toff, mut qoff) = (0usize, 0usize);
    for &c in &p.cigar {
        let (op, mut len) = (c & 0xf, (c >> 4) as usize);
        if op == CIGAR_MATCH {
            while len > 0 {
                let mut l = 0;
                while l < len && qseq[qoff + l] == tseq[toff + l] && qseq[qoff + l] < 4 {
                    l += 1;
                }
                if l > 0 {
                    out.push((l as u32) << 4 | CIGAR_EQ_MATCH);
                }
                len -= l;
                toff += l;
                qoff += l;
                let mut l = 0;
                while l < len && !(qseq[qoff + l] == tseq[toff + l] && qseq[qoff + l] < 4) {
                    l += 1;
                }
                if l > 0 {
                    out.push((l as u32) << 4 | CIGAR_X_MISMATCH);
                }
                len -= l;
                toff += l;
                qoff += l;
            }
            continue;
        } else if op == CIGAR_INS {
            qoff += len;
        } else if op == CIGAR_DEL || op == CIGAR_N_SKIP {
            toff += len;
        }
        out.push(c);
    }
    p.cigar = out;
}

/// mb_update_extra: CIGAR fixed up, then blen/mlen, ambiguous bases and the max-scoring segment from the alignment.
#[allow(clippy::too_many_arguments)]
pub fn update_extra(r: &mut Hit, qseq: &[u8], tseq: &[u8], mat: &[i8; 25], q: i8, e: i8, opt_flag: u64, log_gap: bool) {
    if r.p.is_none() {
        return;
    }
    let (mut qshift, mut tshift) = (0, 0);
    fix_cigar(r, qseq, tseq, &mut qshift, &mut tshift);
    let qseq = &qseq[qshift as usize..];
    let tseq = &tseq[tshift as usize..];
    r.blen = 0;
    r.mlen = 0;
    let (mut toff, mut qoff) = (0usize, 0usize);
    let (mut s, mut max) = (0.0f64, 0.0f64);
    let (qd, ed) = (q as i32 as f64, e as i32 as f64);
    // the score of a match if the same for A/C/G/T
    let diag = if mat[0] == mat[6] && mat[0] == mat[12] && mat[0] == mat[18] { mat[0] as i64 } else { 0 };
    let p = r.p.as_mut().unwrap();
    for k in 0..p.cigar.len() {
        let c = p.cigar[k];
        let (op, len) = (c & 0xf, (c >> 4) as usize);
        if op == CIGAR_MATCH {
            let (mut n_ambi, mut n_diff) = (0i32, 0i32);
            let si0 = s as i64;
            if s < 4503599627370496.0 && si0 as f64 == s {
                // apple-speed 9a9d154: s is a whole number (always without log_gap): the same sums in integers, and
                // eight A/C/G/T matches in a row at once when the four matches score the same (s only rises)
                let (mut si, mut mi) = (si0, 0i64);
                let (qs, ts) = (&qseq[qoff..qoff + len], &tseq[toff..toff + len]);
                let mut l = 0;
                while l < len {
                    if diag > 0 && l + 8 <= len {
                        let x = u64::from_ne_bytes(qs[l..l + 8].try_into().unwrap());
                        let y = u64::from_ne_bytes(ts[l..l + 8].try_into().unwrap());
                        if x == y && x & 0xfcfcfcfcfcfcfcfc == 0 {
                            si += 8 * diag;
                            l += 8;
                            mi = mi.max(si);
                            continue;
                        }
                    }
                    let (cq, ct) = (qs[l] as usize, ts[l] as usize);
                    if ct > 3 || cq > 3 {
                        n_ambi += 1;
                    } else if ct != cq {
                        n_diff += (mat[ct * 5 + cq] < 0) as i32;
                    }
                    si += mat[ct * 5 + cq] as i64;
                    if si < 0 {
                        si = 0;
                    } else {
                        mi = mi.max(si);
                    }
                    l += 1;
                }
                s = si as f64;
                max = if max > mi as f64 { max } else { mi as f64 };
            } else {
                for l in 0..len {
                    let (cq, ct) = (qseq[qoff + l] as usize, tseq[toff + l] as usize);
                    if ct > 3 || cq > 3 {
                        n_ambi += 1;
                    } else if ct != cq {
                        n_diff += (mat[ct * 5 + cq] < 0) as i32;
                    }
                    s += mat[ct * 5 + cq] as f64;
                    if s < 0.0 {
                        s = 0.0;
                    } else {
                        max = if max > s { max } else { s };
                    }
                }
            }
            r.blen += len as i32 - n_ambi;
            r.mlen += len as i32 - (n_ambi + n_diff);
            p.n_ambi = (p.n_ambi as i32 + n_ambi) as u32 & 0x7fffffff;
            toff += len;
            qoff += len;
        } else if op == CIGAR_INS || op == CIGAR_DEL {
            let sq = if op == CIGAR_INS { &qseq[qoff..qoff + len] } else { &tseq[toff..toff + len] };
            let n_ambi = sq.iter().filter(|&&c| c > 3).count() as i32;
            r.blen += len as i32 - n_ambi;
            p.n_ambi = (p.n_ambi as i32 + n_ambi) as u32 & 0x7fffffff;
            if log_gap {
                s -= fmadd(ed, mb_log2((1.0 + len as f64) as f32) as f64, qd);
            } else {
                s -= qd + ed;
            }
            if s < 0.0 {
                s = 0.0;
            }
            if op == CIGAR_INS {
                qoff += len;
            } else {
                toff += len;
            }
        }
    }
    p.dp_max = (max + 0.499) as i32;
    p.dp_max0 = p.dp_max;
    if opt_flag & F_EQX != 0 {
        update_cigar_eqx(r, qseq, tseq);
    }
    if opt_flag & (F_WRITE_DS | F_WRITE_CS | F_WRITE_MD) != 0 {
        let mut s = Vec::with_capacity(256);
        if opt_flag & (F_WRITE_DS | F_WRITE_CS) != 0 {
            crate::cs::write_cs_ds(&mut s, tseq, qseq, r, opt_flag & F_WRITE_DS != 0);
        } else {
            crate::cs::write_md(&mut s, tseq, qseq, r);
        }
        let p = r.p.as_mut().unwrap();
        p.cs = true;
        p.cs_str = s;
    }
}

/// mb_append_cigar (allocates the alignment on first use)
pub fn append_cigar(r: &mut Hit, cigar: &[u32]) {
    if cigar.is_empty() {
        return;
    }
    let p = r.p.get_or_insert_with(Default::default);
    if let Some(last) = p.cigar.last_mut()
        && *last & 0xf == cigar[0] & 0xf
    {
        *last = last.wrapping_add(cigar[0] >> 4 << 4);
        p.cigar.extend_from_slice(&cigar[1..]);
        return;
    }
    p.cigar.extend_from_slice(cigar);
}

fn max_bw_from_mm(opt: &Opt, mm: i32) -> i32 {
    let x = mm * (opt.a + opt.b);
    let (mut max1, mut max2) = (0, 0);
    if x >= opt.q + opt.e {
        max1 = (x - opt.q + opt.e - 1) / opt.e;
    }
    if x >= opt.q2 + opt.e2 {
        max2 = (x - opt.q2 + opt.e2 - 1) / opt.e2;
    }
    if max1 > max2 { max1 } else { max2 }
}

/// mb_align_pair: ungapped shortcuts, then ksw_extz2 (affine) or ksw_extd2 (dual affine).
#[allow(clippy::too_many_arguments)]
fn align_pair(kb: &mut KswBuf, d2: &mut D2Ctx, opt: &Opt, qlen: i32, qseq: &[u8], tlen: i32, tseq: &[u8], mat: &[i8; 25], mut w: i32, end_bonus: i32, zdrop: i32, mut ksw_flag: i32, ez: &mut Ez) {
    const MAX_BW_ADJ_LEN: i32 = 100;
    let mut n_mm = -1i32;
    if (opt.b_ts != 0 && opt.b != opt.b_ts) || (opt.flag & F_METH) != 0 {
        ksw_flag |= ksw2::EZ_GENERIC_SC;
    }
    if ksw_flag & ksw2::EZ_EXTZ_ONLY != 0 && tlen >= qlen {
        ez.reset();
        ez.score = 0;
        ez.max = 0;
        n_mm = 0;
        for j in 0..qlen as usize {
            let sc = mat[tseq[j] as usize * 5 + qseq[j] as usize] as i32;
            ez.score += sc;
            n_mm += (tseq[j] > 3 || qseq[j] > 3 || sc < 0) as i32;
            if (ez.max as i32) < ez.score {
                ez.max = ez.score as u32 & 0x7fffffff;
                ez.max_q = j as i32;
                ez.max_t = j as i32;
            }
        }
        if n_mm <= 1 {
            ez.mqe = ez.score;
            ez.mqe_t = qlen - 1;
            if ez.mqe + end_bonus >= ez.max as i32 {
                ez.reach_end = true;
                ksw2::push_cigar(&mut ez.cigar, CIGAR_MATCH, qlen);
                return;
            }
        }
    } else if qlen == tlen && ksw_flag & ksw2::EZ_EXTZ_ONLY == 0 {
        let max_gapped_score = (qlen - 2) * opt.a - 2 * (opt.q + opt.e);
        ez.reset();
        ez.score = 0;
        n_mm = 0;
        for j in 0..qlen as usize {
            let sc = mat[tseq[j] as usize * 5 + qseq[j] as usize] as i32;
            ez.score += sc;
            n_mm += (tseq[j] > 3 || qseq[j] > 3 || sc < 0) as i32;
        }
        if n_mm <= 3 || ez.score > max_gapped_score {
            ksw2::push_cigar(&mut ez.cigar, CIGAR_MATCH, qlen);
            return;
        }
    }
    if n_mm >= 0 && min32(qlen, tlen) < MAX_BW_ADJ_LEN {
        let max_bw = max_bw_from_mm(opt, n_mm);
        if w > max_bw + 4 {
            w = max_bw + 4;
        }
    }
    if opt.max_sw_mat > 0 && tlen as i64 * qlen as i64 > opt.max_sw_mat {
        ez.reset();
        ez.zdropped = true;
    } else if opt.q == opt.q2 && opt.e == opt.e2 {
        ksw2::extz2(kb, qlen, qseq, tlen, tseq, 5, mat, opt.q as i8, opt.e as i8, w, zdrop * opt.a, end_bonus, ksw_flag, ez);
    } else {
        let gap = [opt.q as i8, opt.e as i8, opt.q2 as i8, opt.e2 as i8];
        if !d2_hook(d2, &qseq[..qlen as usize], &tseq[..tlen as usize], mat, gap, w, zdrop * opt.a, end_bonus, ksw_flag, ez) {
            ksw2::extd2(kb, qlen, qseq, tlen, tseq, 5, mat, opt.q as i8, opt.e as i8, opt.q2 as i8, opt.e2 as i8, w, zdrop * opt.a, end_bonus, ksw_flag, ez);
        }
    }
}

fn collect_long_gaps(a: &[Anchor], as1: usize, cnt1: usize, min_gap: i64) -> Vec<usize> {
    let mut k = Vec::new();
    let gap = |i: usize| (a[as1 + i].qpos as i64 - a[as1 + i - 1].qpos as i64) - (a[as1 + i].tpos - a[as1 + i - 1].tpos);
    let n = (1..cnt1).filter(|&i| {
        let g = gap(i);
        g < -min_gap || g > min_gap
    });
    k.extend(n);
    if k.len() <= 1 {
        k.clear();
    }
    k
}

/// mm_filter_bad_seeds: e.g. 1000I20M1000D
fn filter_bad_seeds(a: &mut [Anchor], as1: usize, cnt1: usize, min_gap: i64, diff_thres: i32, max_ext_len: i32, max_ext_cnt: i32) {
    let kk = collect_long_gaps(a, as1, cnt1, min_gap);
    if kk.is_empty() {
        return;
    }
    let n = kk.len() as i32;
    let (mut max, mut max_st, mut max_en) = (0i32, -1i32, -1i32);
    let mut k = 0i32;
    loop {
        if k == n || k >= max_en {
            if max_en > 0 {
                for i in kk[max_st as usize]..kk[max_en as usize] {
                    a[as1 + i].flag |= SEED_IGNORE;
                }
            }
            max = 0;
            max_st = -1;
            max_en = -1;
            if k == n {
                break;
            }
        }
        let i = kk[k as usize];
        let gap = ((a[as1 + i].qpos as i64 - a[as1 + i - 1].qpos as i64) - (a[as1 + i].tpos - a[as1 + i - 1].tpos)) as i32;
        let (mut n_ins, mut n_del) = (0i32, 0i32);
        if gap > 0 {
            n_ins += gap;
        } else {
            n_del += -gap;
        }
        let qs = a[as1 + i - 1].qpos;
        let ts = a[as1 + i - 1].tpos;
        let (mut max_diff, mut max_diff_l) = (0i32, -1i32);
        let mut l = k + 1;
        while l < n && l <= k + max_ext_cnt {
            let j = kk[l as usize];
            if a[as1 + j].qpos - a[as1 + j].len - qs > max_ext_len || a[as1 + j].tpos - a[as1 + j].len as i64 - ts > max_ext_len as i64 {
                break;
            }
            let gap = ((a[as1 + j].qpos as i64 - a[as1 + j - 1].qpos as i64) - (a[as1 + j].tpos - a[as1 + j - 1].tpos)) as i32;
            if gap > 0 {
                n_ins += gap;
            } else {
                n_del += -gap;
            }
            let diff = n_ins + n_del - (n_ins - n_del).abs();
            if max_diff < diff {
                max_diff = diff;
                max_diff_l = l;
            }
            l += 1;
        }
        if max_diff > diff_thres && max_diff > max {
            max = max_diff;
            max_st = k;
            max_en = max_diff_l;
        }
        k += 1;
    }
}

/// mm_filter_bad_seeds_alt: e.g. 1000I20M2000I
fn filter_bad_seeds_alt(a: &mut [Anchor], as1: usize, cnt1: usize, min_gap: i64, max_ext: i32) {
    let kk = collect_long_gaps(a, as1, cnt1, min_gap);
    if kk.is_empty() {
        return;
    }
    let n = kk.len();
    let mut k = 0usize;
    while k < n {
        let i = kk[k];
        let mut gap1 = ((a[as1 + i].qpos as i64 - a[as1 + i - 1].qpos as i64) - (a[as1 + i].tpos - a[as1 + i - 1].tpos)) as i32;
        let mut te1 = a[as1 + i].tpos;
        let mut qe1 = a[as1 + i].qpos;
        let mut left_len = a[as1 + i].len;
        gap1 = if gap1 > 0 { gap1 } else { -gap1 };
        let mut l = k + 1;
        while l < n {
            let j = kk[l];
            if a[as1 + j].qpos - qe1 > max_ext || a[as1 + j].tpos - te1 > max_ext as i64 {
                break;
            }
            let mut gap2 = ((a[as1 + j].qpos as i64 - a[as1 + j - 1].qpos as i64) - (a[as1 + j].tpos - a[as1 + j - 1].tpos)) as i32;
            let m_t = a[as1 + j - 1].tpos - te1 + left_len as i64;
            let m_q = a[as1 + j - 1].qpos - qe1 + left_len;
            let m = if m_t < m_q as i64 { m_t as i32 } else { m_q };
            gap2 = if gap2 > 0 { gap2 } else { -gap2 };
            if m > gap1 + gap2 {
                break;
            }
            te1 = a[as1 + j].tpos;
            qe1 = a[as1 + j].qpos;
            left_len = a[as1 + j].len;
            gap1 = gap2;
            l += 1;
        }
        if l > k + 1 {
            let end = kk[l - 1];
            for j in kk[k]..end {
                a[as1 + j].flag |= SEED_IGNORE;
            }
            a[as1 + end].flag |= SEED_LONG_JOIN;
        }
        k = l;
    }
}

/// mm_fix_bad_ends: poorly supported chain ends trimmed (long reads).
fn fix_bad_ends(r: &Hit, a: &[Anchor], bw: i32, min_match: i32, as_: &mut i32, cnt: &mut i32) {
    *as_ = r.as_;
    *cnt = r.cnt;
    if r.cnt < 3 {
        return;
    }
    let mut l = a[r.as_ as usize].len;
    let mut m = l;
    let mut i = r.as_ + 1;
    while i < r.as_ + r.cnt - 1 {
        let ai = &a[i as usize];
        let q_span = ai.len;
        if ai.flag & SEED_LONG_JOIN != 0 {
            break;
        }
        let lr = (ai.tpos - a[i as usize - 1].tpos) as i32;
        let lq = ai.qpos - a[i as usize - 1].qpos;
        let min = if lr < lq { lr } else { lq };
        let max = if lr > lq { lr } else { lq };
        if max - min > l >> 1 {
            *as_ = i;
        }
        l += min;
        m += if min < q_span { min } else { q_span };
        if l >= bw << 1 || (m >= min_match && m >= bw) || m >= r.mlen >> 1 {
            break;
        }
        i += 1;
    }
    *cnt = r.as_ + r.cnt - *as_;
    let last = (r.as_ + r.cnt - 1) as usize;
    let mut l = a[last].len;
    let mut m = l;
    let mut i = r.as_ + r.cnt - 2;
    while i > *as_ {
        let iu = i as usize;
        let q_span = a[iu].len;
        if a[iu + 1].flag & SEED_LONG_JOIN != 0 {
            break;
        }
        let lr = (a[iu + 1].tpos - a[iu].tpos - a[iu + 1].len as i64 + a[iu].len as i64) as i32;
        let lq = a[iu + 1].qpos - a[iu].qpos - a[iu + 1].len + a[iu].len;
        let min = if lr < lq { lr } else { lq };
        let max = if lr > lq { lr } else { lq };
        if max - min > l >> 1 {
            *cnt = i + 1 - *as_;
        }
        l += min;
        m += if min < q_span { min } else { q_span };
        if l >= bw << 1 || (m >= min_match && m >= bw) || m >= r.mlen >> 1 {
            break;
        }
        i -= 1;
    }
}

/// mb_max_stretch: the best ungapped run of anchors (short reads).
fn max_stretch(r: &Hit, a: &[Anchor], as_: &mut i32, cnt: &mut i32) {
    *as_ = r.as_;
    *cnt = r.cnt;
    if r.cnt < 2 {
        return;
    }
    let (mut max_score, mut max_i, mut max_len) = (-1i32, -1i32, 0i32);
    let mut score = a[r.as_ as usize].len;
    let mut len = 1i32;
    let mut i = r.as_ + 1;
    while i < r.as_ + r.cnt {
        let iu = i as usize;
        let lr = (a[iu].tpos - a[iu - 1].tpos) as i32;
        let lq = a[iu].qpos - a[iu - 1].qpos;
        if lq == lr {
            score += if lq < a[iu].len { lq } else { a[iu].len };
            len += 1;
        } else {
            if score > max_score {
                max_score = score;
                max_len = len;
                max_i = i - len;
            }
            score = a[iu].len;
            len = 1;
        }
        i += 1;
    }
    if score > max_score {
        max_len = len;
        max_i = i - len;
    }
    *as_ = max_i;
    *cnt = max_len;
}

#[inline]
fn meth_rev(mt: i32) -> i32 {
    match mt {
        0 => 0,
        1 => 2,
        _ => 1,
    }
}

/// mb_align1: one chain to a base alignment; r2 receives the part after a Z-drop when long enough.
#[allow(clippy::too_many_arguments)]
fn align1(opt: &Opt, l2b: &L2b, qlen: i32, qseq0: &mut [Vec<u8>; 2], mt0: i32, r: &mut Hit, r2: &mut Hit, a: &mut [Anchor], ab: &mut AlignBuf) {
    let is_sr = opt.is_sr(qlen);
    let max_back = if is_sr { 0 } else { 10 };
    r2.cnt = 0;
    if r.cnt == 0 {
        return;
    }
    let rev = (a[r.as_ as usize].sid & 1) as usize;
    let tid = (a[r.as_ as usize].sid >> 1) as i64;
    let mut mt = mt0;
    if r.rev {
        mt = meth_rev(mt);
    }
    let mut mat = [0i8; 25];
    ksw2::gen_nt4_mat(&mut mat, opt.a as i8, opt.b as i8, opt.b_ts as i8, opt.b_ambi as i8, mt);
    let bw = fmadd(opt.bw as f64, 1.5, 1.0) as i32;
    let bw_long = if !is_sr {
        let x = fmadd(opt.bw_long as f64, 1.5, 1.0) as i32;
        if x < bw { bw } else { x }
    } else {
        bw
    };
    let (mut as1, mut cnt1) = (0i32, 0i32);
    if is_sr {
        max_stretch(r, a, &mut as1, &mut cnt1);
    } else {
        fix_bad_ends(r, a, opt.bw, opt.min_chain_score * 2, &mut as1, &mut cnt1);
        filter_bad_seeds(a, as1 as usize, cnt1 as usize, 10, 40, opt.max_gap >> 1, 10);
        filter_bad_seeds_alt(a, as1 as usize, cnt1 as usize, 30, opt.max_gap >> 1);
    }
    let a1 = a[as1 as usize];
    let al = a[(as1 + cnt1 - 1) as usize];
    let mut ts: i64 = a1.tpos + 1 - a1.len as i64 + min32(a1.len >> 1, max_back) as i64;
    let mut qs: i32 = a1.qpos + 1 - a1.len + min32(a1.len >> 1, max_back);
    let mut te: i64 = al.tpos + 1 - min32(al.len >> 1, max_back) as i64;
    let mut qe: i32 = al.qpos + 1 - min32(al.len >> 1, max_back);
    assert!(cnt1 > 0);
    let ctg_len = l2b.ctg[tid as usize].len as i64;
    let (ts0, te0): (i64, i64);
    let (qs0, qe0): (i32, i32);
    if is_sr {
        qs0 = 0;
        qe0 = qlen;
        let mut l = qs as i64;
        l += if l * opt.a as i64 + opt.end_bonus as i64 > opt.q as i64 { (l * opt.a as i64 + opt.end_bonus as i64 - opt.q as i64) / opt.e as i64 } else { 0 };
        ts0 = if ts - l > 0 { ts - l } else { 0 };
        let mut l = (qlen - qe) as i64;
        l += if l * opt.a as i64 + opt.end_bonus as i64 > opt.q as i64 { (l * opt.a as i64 + opt.end_bonus as i64 - opt.q as i64) / opt.e as i64 } else { 0 };
        te0 = if te + l < ctg_len { te + l } else { ctg_len };
    } else {
        let ar = a[r.as_ as usize];
        let mut t0 = ar.tpos + 1 - ar.len as i64;
        let mut q0 = ar.qpos + 1 - ar.len;
        if t0 < 0 {
            t0 = 0;
        }
        assert!(q0 >= 0);
        let (mut ts1, mut qs1) = (0i64, 0i32);
        if qs > 0 && ts > 0 {
            let mut l = (if qs < opt.max_gap { qs } else { opt.max_gap }) as i64;
            qs1 = if qs1 as i64 > qs as i64 - l { qs1 } else { (qs as i64 - l) as i32 };
            q0 = if q0 < qs1 { q0 } else { qs1 };
            l += if l * opt.a as i64 > opt.q as i64 { (l * opt.a as i64 - opt.q as i64) / opt.e as i64 } else { 0 };
            l = if l < opt.max_gap as i64 { l } else { opt.max_gap as i64 };
            l = if l < ts { l } else { ts };
            ts1 = if ts1 > ts - l { ts1 } else { ts - l };
            t0 = if t0 < ts1 { t0 } else { ts1 };
            t0 = if t0 < ts { t0 } else { ts };
        } else {
            t0 = ts;
            q0 = qs;
        }
        let _ = (ts1, qs1);
        let az = a[(r.as_ + r.cnt - 1) as usize];
        let mut t1 = az.tpos + 1;
        let mut q1 = az.qpos + 1;
        let (mut te1, mut qe1) = (ctg_len, qlen);
        if qe < qlen && te < ctg_len {
            let mut l = (if qlen - qe < opt.max_gap { qlen - qe } else { opt.max_gap }) as i64;
            qe1 = if (qe1 as i64) < qe as i64 + l { qe1 } else { (qe as i64 + l) as i32 };
            q1 = if q1 > qe1 { q1 } else { qe1 };
            l += if l * opt.a as i64 > opt.q as i64 { (l * opt.a as i64 - opt.q as i64) / opt.e as i64 } else { 0 };
            l = if l < opt.max_gap as i64 { l } else { opt.max_gap as i64 };
            l = if l < ctg_len - te { l } else { ctg_len - te };
            te1 = if te1 < te + l { te1 } else { te + l };
            t1 = if t1 > te1 { t1 } else { te1 };
        } else {
            t1 = te;
            q1 = qe;
        }
        let _ = (te1, qe1);
        ts0 = t0;
        qs0 = q0;
        te0 = t1;
        qe0 = q1;
    }
    assert!(te0 > ts0);
    let tseq = &mut ab.tseq;
    if (tseq.len() as i64) < te0 - ts0 {
        tseq.resize((te0 - ts0) as usize, 0);
    }
    let ez = &mut ab.ez;
    let kb = &mut ab.ksw;
    let d2 = &mut ab.d2;
    let (ts1, qs1): (i64, i32);
    if qs > 0 && ts > 0 {
        let ql = (qs - qs0) as usize;
        let tl = (ts - ts0) as usize;
        if tseq.len() < tl {
            tseq.resize(tl, 0);
        }
        l2b.getseq(tid, ts0, ts, tseq);
        let qseq = &mut qseq0[rev][qs0 as usize..qs0 as usize + ql];
        qseq.reverse();
        tseq[..tl].reverse();
        let zd = if r.split_inv { opt.zdrop_inv } else { opt.zdrop };
        align_pair(kb, d2, opt, ql as i32, qseq, tl as i32, &tseq[..tl], &mat, bw, opt.end_bonus, zd, ksw2::EZ_EXTZ_ONLY | ksw2::EZ_RIGHT | ksw2::EZ_REV_CIGAR, ez);
        if !ez.cigar.is_empty() {
            append_cigar(r, &ez.cigar);
            let p = r.p.as_mut().unwrap();
            p.dp_score += if ez.reach_end { ez.mqe } else { ez.max as i32 };
        }
        ts1 = ts - if ez.reach_end { ez.mqe_t as i64 + 1 } else { ez.max_t as i64 + 1 };
        qs1 = qs - if ez.reach_end { qs - qs0 } else { ez.max_q + 1 };
        qseq.reverse();
    } else {
        ts1 = ts;
        qs1 = qs;
    }
    assert!(qs1 >= 0 && ts1 >= 0);
    let mut te1: i64;
    let mut qe1: i32;
    {
        te = a1.tpos + 1 - min32(a1.len >> 1, max_back) as i64;
        qe = a1.qpos + 1 - min32(a1.len >> 1, max_back);
        te1 = te;
        qe1 = qe;
        assert!(te - ts == (qe - qs) as i64 && te >= ts);
        let cigar0 = ((te - ts) as u32) << 4 | CIGAR_MATCH;
        append_cigar(r, &[cigar0]);
        r.p.as_mut().unwrap().dp_score += opt.a * (te - ts) as i32;
        ts = te;
        qs = qe;
    }
    let mut dropped = false;
    let mut i = 1;
    while i < cnt1 {
        let ai = a[(as1 + i) as usize];
        if ai.flag & SEED_IGNORE != 0 && i != cnt1 - 1 {
            i += 1;
            continue;
        }
        te1 = ai.tpos + 1 - min32(ai.len >> 1, max_back) as i64;
        qe1 = ai.qpos + 1 - min32(ai.len >> 1, max_back);
        if i == cnt1 - 1 || ai.flag & SEED_LONG_JOIN != 0 || (qe1 - qs >= opt.min_ksw_len && te1 - ts >= opt.min_ksw_len as i64) {
            let mut bw1 = bw_long;
            let mut d1: i64 = 0;
            if ai.len > opt.min_len * 2 {
                d1 = te1 - (ai.tpos + 1 - ai.len as i64);
                d1 = if d1 < (qe1 - qs) as i64 { d1 } else { (qe1 - qs) as i64 };
                d1 = if d1 < te1 - ts { d1 } else { te1 - ts };
                d1 -= opt.min_len as i64;
                if d1 < opt.min_len as i64 {
                    d1 = 0;
                }
            }
            te = te1 - d1;
            qe = qe1 - d1 as i32;
            if ai.flag & SEED_LONG_JOIN != 0 {
                bw1 = if (qe - qs) as i64 > te - ts { qe - qs } else { (te - ts) as i32 };
            }
            let ql = (qe - qs) as usize;
            let tl = (te - ts) as usize;
            if tseq.len() < tl {
                tseq.resize(tl, 0);
            }
            l2b.getseq(tid, ts, te, tseq);
            let qseq = &qseq0[rev][qs as usize..qs as usize + ql];
            align_pair(kb, d2, opt, ql as i32, qseq, tl as i32, &tseq[..tl], &mat, bw1, -1, opt.zdrop, ksw2::EZ_APPROX_MAX, ez);
            let zdrop_code = test_zdrop(opt, qseq, &tseq[..tl], &ez.cigar, &mat, is_sr);
            if zdrop_code != 0 {
                let zd = if zdrop_code == 2 { opt.zdrop_inv } else { opt.zdrop };
                align_pair(kb, d2, opt, ql as i32, qseq, tl as i32, &tseq[..tl], &mat, bw1, -1, zd, 0, ez);
            }
            if !ez.cigar.is_empty() {
                append_cigar(r, &ez.cigar);
            }
            if ez.zdropped {
                if r.p.is_none() {
                    r.p = Some(Box::default());
                }
                let mut j = i - 1;
                while j >= 0 {
                    if a[(as1 + j) as usize].tpos <= ts + ez.max_t as i64 {
                        break;
                    }
                    j -= 1;
                }
                dropped = true;
                if j < 0 {
                    j = 0;
                }
                r.p.as_mut().unwrap().dp_score += ez.max as i32;
                te1 = ts + (ez.max_t as i64 + 1);
                qe1 = qs + (ez.max_q + 1);
                let mut blen = 0;
                let st = (as1 + j + 1) as usize;
                let en = (as1 + cnt1) as usize;
                let mlen = cal_mblen(&a[st..en], &mut blen);
                if mlen >= opt.min_chain_score {
                    split_hit(r, r2, as1 + j + 1 - r.as_, qlen, a);
                    if zdrop_code == 2 {
                        r2.split_inv = true;
                    }
                }
                break;
            } else {
                r.p.as_mut().unwrap().dp_score += ez.score;
            }
            if d1 > 0 {
                let cigar0 = (d1 as u32) << 4 | CIGAR_MATCH;
                append_cigar(r, &[cigar0]);
                r.p.as_mut().unwrap().dp_score += opt.a * d1 as i32;
                te = te1;
                qe = qe1;
            }
            ts = te;
            qs = qe;
        }
        i += 1;
    }
    if !dropped && qe < qe0 && te < te0 {
        let ql = (qe0 - qe) as usize;
        let tl = (te0 - te) as usize;
        if tseq.len() < tl {
            tseq.resize(tl, 0);
        }
        l2b.getseq(tid, te, te0, tseq);
        let qseq = &qseq0[rev][qe as usize..qe as usize + ql];
        align_pair(kb, d2, opt, ql as i32, qseq, tl as i32, &tseq[..tl], &mat, bw, opt.end_bonus, opt.zdrop, ksw2::EZ_EXTZ_ONLY, ez);
        if !ez.cigar.is_empty() {
            append_cigar(r, &ez.cigar);
            r.p.as_mut().unwrap().dp_score += if ez.reach_end { ez.mqe } else { ez.max as i32 };
        }
        te1 = te + if ez.reach_end { ez.mqe_t as i64 + 1 } else { ez.max_t as i64 + 1 };
        qe1 = qe + if ez.reach_end { qe0 - qe } else { ez.max_q + 1 };
    }
    if d2.mode == D2Mode::Collect {
        return; // the calls are recorded: nothing after them makes more
    }
    assert!(qe1 <= qlen);
    r.ts = ts1;
    r.te = te1;
    if rev == 0 {
        r.qs = qs1;
        r.qe = qe1;
    } else {
        r.qs = qlen - qe1;
        r.qe = qlen - qs1;
    }
    assert!(te1 - ts1 <= te0 - ts0);
    if r.p.is_some() {
        let tl = (te1 - ts1) as usize;
        if tseq.len() < tl {
            tseq.resize(tl, 0);
        }
        l2b.getseq(tid, ts1, te1, tseq);
        let rr = r.rev as usize;
        let qseq = &qseq0[rr][qs1 as usize..];
        update_extra(r, qseq, &tseq[..tl], &mat, opt.q as i8, opt.e as i8, opt.flag, !is_sr);
    }
}

/// mb_align1_inv: an inversion between two parts of a split hit.
#[allow(clippy::too_many_arguments)]
fn align1_inv(opt: &Opt, l2b: &L2b, qlen: i32, qseq0: &mut [Vec<u8>; 2], mt0: i32, r1: &Hit, r2: &Hit, r_inv: &mut Hit, ab: &mut AlignBuf) -> bool {
    *r_inv = Hit::default();
    if r1.split & 1 == 0 || r2.split & 2 == 0 {
        return false;
    }
    if r1.id != r1.parent && r1.parent != PARENT_TMP_PRI {
        return false;
    }
    if r2.id != r2.parent && r2.parent != PARENT_TMP_PRI {
        return false;
    }
    if r1.tid != r2.tid || r1.rev != r2.rev {
        return false;
    }
    let ql = if r1.rev { r1.qs - r2.qe } else { r2.qs - r1.qe };
    let tl = (r2.ts - r1.te) as i32;
    if ql < opt.min_chain_score || ql > opt.max_gap {
        return false;
    }
    if tl < opt.min_chain_score || tl > opt.max_gap {
        return false;
    }
    let mut mt = mt0;
    if !r1.rev {
        mt = meth_rev(mt);
    }
    let mut mat = [0i8; 25];
    ksw2::gen_nt4_mat(&mut mat, opt.a as i8, opt.b as i8, opt.b_ts as i8, opt.b_ambi as i8, mt);
    let mut tseq = vec![0u8; tl as usize];
    l2b.getseq(r1.tid, r1.te, r2.ts, &mut tseq);
    let (qi, qoff0) = if r1.rev { (0usize, r2.qe as usize) } else { (1usize, (qlen - r2.qs) as usize) };
    let qseq = &mut qseq0[qi][qoff0..qoff0 + ql as usize];
    qseq.reverse();
    tseq.reverse();
    let mut qp = ksw2::ll_qinit(2, ql, qseq, 5, &mat);
    let (mut q_off, mut t_off) = (0, 0);
    let score = ksw2::ll_i16(&mut qp, tl, &tseq, opt.q, opt.e, &mut q_off, &mut t_off);
    qseq.reverse();
    tseq.reverse();
    if score < opt.min_dp_max * opt.a {
        return false;
    }
    let q_off = ql - (q_off + 1);
    let t_off = tl - (t_off + 1);
    let ez = &mut ab.ez;
    align_pair(&mut ab.ksw, &mut ab.d2, opt, ql - q_off, &qseq[q_off as usize..], tl - t_off, &tseq[t_off as usize..], &mat, (opt.bw as f64 * 1.5) as i32, -1, opt.zdrop, ksw2::EZ_EXTZ_ONLY, ez);
    if ez.cigar.is_empty() {
        return false;
    }
    append_cigar(r_inv, &ez.cigar);
    r_inv.p.as_mut().unwrap().dp_score = ez.max as i32;
    r_inv.id = -1;
    r_inv.parent = PARENT_UNSET;
    r_inv.inv = true;
    r_inv.rev = !r1.rev;
    r_inv.tid = r1.tid;
    if !r_inv.rev {
        r_inv.qs = r2.qe + q_off;
        r_inv.qe = r_inv.qs + ez.max_q + 1;
    } else {
        r_inv.qe = r2.qs - q_off;
        r_inv.qs = r_inv.qe - (ez.max_q + 1);
    }
    r_inv.ts = r1.te + t_off as i64;
    r_inv.te = r_inv.ts + ez.max_t as i64 + 1;
    let qs2 = qseq[q_off as usize..].to_vec();
    update_extra(r_inv, &qs2, &tseq[t_off as usize..], &mat, opt.q as i8, opt.e as i8, opt.flag, opt.is_sr(qlen));
    true
}

fn count_gaps(r: &Hit) -> (i32, i32) {
    match &r.p {
        None => (-1, -1),
        Some(p) => {
            let (mut n_gap, mut n_gapo) = (0i32, 0i32);
            for &c in &p.cigar {
                let (op, len) = (c & 0xf, (c >> 4) as i32);
                if op == CIGAR_INS || op == CIGAR_DEL {
                    n_gapo += 1;
                    n_gap += len;
                }
            }
            (n_gap, n_gapo)
        }
    }
}

fn event_identity(r: &Hit) -> f64 {
    match &r.p {
        None => -1.0,
        Some(p) => {
            let (n_gap, n_gapo) = count_gaps(r);
            r.mlen as f64 / (r.blen + p.n_ambi as i32 - n_gap + n_gapo) as f64
        }
    }
}

fn recal_max_dp(r: &Hit, b2: f64, match_sc: i32, qlen: i32) -> i32 {
    let p = match &r.p {
        None => return -1,
        Some(p) => p,
    };
    let mut n_gap = 0i32;
    let mut gap_cost = 0.0f64;
    for &c in &p.cigar {
        let (op, len) = (c & 0xf, (c >> 4) as i32);
        if op == CIGAR_INS || op == CIGAR_DEL {
            gap_cost = fmadd(b2, mb_log2((1.0 + len as f64) as f32) as f64, gap_cost);
            n_gap += len;
        }
    }
    let mut n_mis = r.blen + p.n_ambi as i32 - r.mlen - n_gap;
    n_mis += ((qlen - (r.qe - r.qs)) as f64 / b2 + 0.499) as i32;
    fmadd(match_sc as f64, fmsub(b2, n_mis as f64, r.mlen as f64) - gap_cost, 0.499) as i32
}

/// mb_update_dp_max: alignment scores recomputed with a divergence-aware mismatch cost (long reads).
fn update_dp_max(qlen: i32, regs: &mut [Hit], frac: f64, a: i32, b: i32) {
    if regs.len() < 2 {
        return;
    }
    let (mut max, mut max2, mut max_i, mut max2_i) = (-1i32, -1i32, -1i32, -1i32);
    for (i, r) in regs.iter().enumerate() {
        let p = match &r.p {
            None => continue,
            Some(p) => p,
        };
        if p.dp_max > max {
            max2 = max;
            max2_i = max_i;
            max = p.dp_max;
            max_i = i as i32;
        } else if p.dp_max > max2 {
            max2 = p.dp_max;
            max2_i = i as i32;
        }
    }
    if max_i < 0 || max2_i < 0 {
        return;
    }
    let (rm, rm2) = (&regs[max_i as usize], &regs[max2_i as usize]);
    if ((rm.qe - rm.qs) as f64) < qlen as f64 * frac {
        return;
    }
    if ((rm2.qe - rm2.qs) as f64) < (rm.qe - rm.qs) as f64 * frac.sqrt() {
        return;
    }
    let mut div = 1.0 - event_identity(rm);
    if div < 0.02 {
        div = 0.02;
    }
    let mut b2 = 0.5 / div;
    if b2 * (a as f64) < b as f64 {
        b2 = a as f64 / b as f64;
    }
    for r in regs.iter_mut() {
        if r.p.is_none() {
            continue;
        }
        let v = recal_max_dp(r, b2, a, qlen);
        let p = r.p.as_mut().unwrap();
        p.dp_max = v;
        if p.dp_max < 0 {
            p.dp_max = 0;
        }
    }
}

/// D2Mode::Collect: the base alignment run on copies of the hits and anchors (squeezed already), to record its
/// ksw2::extd2 calls; nothing else changes.
pub fn align_skeleton_collect(opt: &Opt, l2b: &L2b, qlen: i32, qseq: &[u8], regs: &[Hit], a: &[Anchor], ab: &mut AlignBuf) {
    if ab.d2.mode != D2Mode::Collect || regs.is_empty() {
        return;
    }
    let mut r: Vec<Hit> = regs.to_vec();
    for h in r.iter_mut() {
        h.p = None; // not aligned yet
    }
    let mut a = a.to_vec(); // long reads flag anchors in align1
    align_skeleton_sq(opt, l2b, qlen, qseq, &mut r, &mut a, ab);
}

/// mb_align_skeleton on hits whose anchors squeeze_a has packed already (hit.rs map_sai_pre): every hit aligned;
/// split parts and inversions inserted after their hit.
pub fn align_skeleton_sq(opt: &Opt, l2b: &L2b, qlen: i32, qseq: &[u8], regs: &mut Vec<Hit>, a: &mut [Anchor], ab: &mut AlignBuf) {
    let mt = 0i32;
    let mut q0 = std::mem::take(&mut ab.qseq);
    q0.clear();
    q0.extend_from_slice(&qseq[..qlen as usize]);
    let mut q1: Vec<u8> = q0.iter().rev().map(|&c| if c < 4 { 3 - c } else { 4 }).collect();
    let mut qseq0 = [q0, std::mem::take(&mut q1)];
    let mut i = 0usize;
    while i < regs.len() {
        let mut r2 = Hit::default();
        {
            let r = &mut regs[i];
            align1(opt, l2b, qlen, &mut qseq0, mt, r, &mut r2, a, ab);
        }
        if r2.cnt > 0 {
            regs.insert(i + 1, r2);
        }
        if i > 0 && regs[i].split_inv {
            let mut rinv = Hit::default();
            let ok = {
                let (lo, hi) = regs.split_at(i);
                align1_inv(opt, l2b, qlen, &mut qseq0, mt, &lo[i - 1], &hi[0], &mut rinv, ab)
            };
            if ok {
                regs.insert(i + 1, rinv);
                i += 1;
            }
        }
        i += 1;
    }
    let [q0, _] = qseq0;
    ab.qseq = q0;
    if ab.d2.mode == D2Mode::Collect {
        return;
    }
    filter_hits(opt, regs);
    if !opt.is_sr(qlen) {
        update_dp_max(qlen, regs, 0.9, opt.a, opt.b);
        filter_hits(opt, regs);
    }
    hit_sort(regs);
}
