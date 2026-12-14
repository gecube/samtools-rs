//! lchain.c: chaining of anchors by dynamic programming (minimap2's), backtracking into chains, and the chains'
//! anchors gathered and sorted by target position.

use crate::l2b::L2b;
use crate::radix::{radix_sort, M128};
use crate::seed::Anchor;
use crate::util::{fmaddf, mb_log2};

/// Scratch reused across reads.
#[derive(Default)]
pub struct ChainBuf {
    f: Vec<i32>,
    p: Vec<i64>,
    t: Vec<i32>,
    v: Vec<i32>,
    z: Vec<M128>,
    b: Vec<Anchor>,
    w: Vec<M128>,
    u2: Vec<u64>,
}

fn chain_bk_end(max_drop: i32, z: &[M128], f: &[i32], p: &[i64], t: &mut [i32], k: usize) -> i64 {
    let mut i = z[k].y as i64;
    let mut end_i: i64;
    let mut max_i = i;
    let mut max_s = 0i32;
    if i < 0 || t[i as usize] != 0 {
        return i;
    }
    loop {
        t[i as usize] = 2;
        i = p[i as usize];
        end_i = i;
        let s = if i < 0 { z[k].x as i32 } else { (z[k].x as i32).wrapping_sub(f[i as usize]) };
        if s > max_s {
            max_s = s;
            max_i = i;
        } else if max_s - s > max_drop {
            break;
        }
        if !(i >= 0 && t[i as usize] == 0) {
            break;
        }
    }
    let mut i = z[k].y as i64;
    while i >= 0 && i != end_i {
        t[i as usize] = 0;
        i = p[i as usize];
    }
    max_i
}

/// mb_chain_backtrack: chains (score<<32 | #anchors) in u, their anchor indices (last first) in v.
#[allow(clippy::too_many_arguments)]
fn chain_backtrack(n: usize, f: &[i32], p: &[i64], v: &mut Vec<i32>, t: &mut [i32], min_sc: i32, max_drop: i32, z: &mut Vec<M128>, u: &mut Vec<u64>) {
    u.clear();
    v.clear();
    z.clear();
    for i in 0..n {
        if f[i] >= min_sc {
            z.push(M128 { x: f[i] as i64 as u64, y: i as u64 });
        }
    }
    if z.is_empty() {
        return;
    }
    radix_sort(z.as_mut_slice());
    for x in t[..n].iter_mut() {
        *x = 0;
    }
    // the C counts first, then fills; one pass with the same decisions gives the same u[] and v[]
    for k in (0..z.len()).rev() {
        if t[z[k].y as usize] == 0 {
            let n_v0 = v.len();
            let end_i = chain_bk_end(max_drop, z, f, p, t, k);
            let mut i = z[k].y as i64;
            while i != end_i {
                v.push(i as i32);
                t[i as usize] = 1;
                i = p[i as usize];
            }
            let sc = if i < 0 { z[k].x as i32 } else { (z[k].x as i32).wrapping_sub(f[i as usize]) };
            if sc >= min_sc && v.len() > n_v0 {
                u.push((sc as u32 as u64) << 32 | (v.len() - n_v0) as u64);
            } else {
                v.truncate(n_v0);
            }
        }
    }
}

/// compact_a: the chains' anchors (in chain order, first anchor first), chains sorted by the target position of their
/// first anchor; a is replaced by the result.
fn compact_a(l2b: &L2b, u: &mut [u64], v: &[i32], a: &mut Vec<Anchor>, cb_b: &mut Vec<Anchor>, w: &mut Vec<M128>, u2: &mut Vec<u64>) {
    let n_u = u.len();
    cb_b.clear();
    let mut k = 0usize;
    for &ui in u.iter() {
        let k0 = k;
        let ni = ui as u32 as usize;
        for j in 0..ni {
            cb_b.push(a[v[k0 + (ni - j - 1)] as usize]);
        }
        k += ni;
    }
    w.clear();
    let mut k = 0usize;
    for (i, &ui) in u.iter().enumerate() {
        let b0 = &cb_b[k];
        let ctg = &l2b.ctg[(b0.sid >> 1) as usize];
        w.push(M128 { x: (b0.tpos as u64).wrapping_add(ctg.off * 2 + ctg.len * (b0.sid & 1) as u64), y: (k as u64) << 32 | i as u64 });
        k += ui as u32 as usize;
    }
    radix_sort(w.as_mut_slice());
    u2.clear();
    a.clear();
    for wi in w.iter() {
        let j = wi.y as u32 as usize;
        let n = u[j] as u32 as usize;
        u2.push(u[j]);
        let st = (wi.y >> 32) as usize;
        a.extend_from_slice(&cb_b[st..st + n]);
    }
    u[..n_u].copy_from_slice(u2);
}

/// comput_sc
#[inline(always)]
fn comput_sc(ai: &Anchor, aj: &Anchor, max_dist_x: i32, max_dist_y: i32, bw: i32, chn_pen_gap: f32) -> i32 {
    let dq = ai.qpos as i64 - aj.qpos as i64;
    if dq <= 0 || dq > max_dist_y as i64 + ai.len as i64 {
        return i32::MIN;
    }
    if ai.sid != aj.sid {
        return i32::MIN;
    }
    let dr = ai.tpos - aj.tpos;
    if dr <= 0 || dq > max_dist_x as i64 + ai.len as i64 {
        return i32::MIN;
    }
    let dd = if dr > dq { dr - dq } else { dq - dr };
    if dd > bw as i64 {
        return i32::MIN;
    }
    let dg = if dr < dq { dr } else { dq };
    let mut sc = if (ai.len as i64) < dg { ai.len as i64 } else { dg };
    if dd != 0 {
        let lin_pen = chn_pen_gap * dd as f32;
        let log_pen = if dd >= 1 { mb_log2((dd + 1) as f32) } else { 0.0 };
        sc -= fmaddf(0.5, log_pen, lin_pen) as i32 as i64;
    }
    sc as i32
}

/// mb_lchain_dp: chains of a[] (sorted by target position); returns the chains' anchors (a is consumed) and fills u
/// with score<<32 | #anchors per chain.
#[allow(clippy::too_many_arguments)]
pub fn lchain_dp(
    l2b: &L2b,
    mut max_dist_x: i32,
    mut max_dist_y: i32,
    bw: i32,
    max_skip: i32,
    max_iter: i32,
    min_sc: i32,
    chn_pen_gap: f32,
    a: &mut Vec<Anchor>,
    u: &mut Vec<u64>,
    cb: &mut ChainBuf,
) {
    u.clear();
    let n = a.len();
    let max_drop = bw;
    if n == 0 {
        a.clear();
        return;
    }
    if max_dist_x < bw {
        max_dist_x = bw;
    }
    if max_dist_y < bw {
        max_dist_y = bw;
    }
    cb.f.clear();
    cb.f.resize(n, 0);
    cb.p.clear();
    cb.p.resize(n, 0);
    cb.t.clear();
    cb.t.resize(n, 0);
    cb.v.clear();
    cb.v.resize(n, 0);
    let (f, p, t, v) = (&mut cb.f, &mut cb.p, &mut cb.t, &mut cb.v);
    let mut max_ii: i64 = -1;
    for i in 0..n {
        let ai = a[i];
        let mut max_j: i64 = -1;
        let mut max_f = ai.len;
        let mut n_skip = 0i32;
        let mut j = i as i64 - 1;
        while j >= 0 && j >= i as i64 - max_iter as i64 {
            let aj = &a[j as usize];
            if ai.tpos - aj.tpos >= max_dist_x as i64 + ai.len as i64 {
                break;
            }
            let sc = comput_sc(&ai, aj, max_dist_x, max_dist_y, bw, chn_pen_gap);
            if sc == i32::MIN {
                j -= 1;
                continue;
            }
            let sc = sc.wrapping_add(f[j as usize]);
            if sc > max_f {
                max_f = sc;
                max_j = j;
                if n_skip > 0 {
                    n_skip -= 1;
                }
            } else if t[j as usize] == i as i32 {
                n_skip += 1;
                if n_skip > max_skip {
                    break;
                }
            }
            if p[j as usize] >= 0 {
                t[p[j as usize] as usize] = i as i32;
            }
            j -= 1;
        }
        let end_j = j;
        if max_ii < 0 || ai.tpos - a[max_ii as usize].tpos > max_dist_x as i64 + ai.len as i64 {
            let mut max = i32::MIN;
            max_ii = -1;
            let mut j = i as i64 - 1;
            while j >= end_j && j >= 0 {
                if max < f[j as usize] {
                    max = f[j as usize];
                    max_ii = j;
                }
                j -= 1;
            }
        }
        if max_ii >= 0 && max_ii < end_j {
            let tmp = comput_sc(&ai, &a[max_ii as usize], max_dist_x, max_dist_y, bw, chn_pen_gap);
            if tmp != i32::MIN && max_f < tmp.wrapping_add(f[max_ii as usize]) {
                max_f = tmp.wrapping_add(f[max_ii as usize]);
                max_j = max_ii;
            }
        }
        f[i] = max_f;
        p[i] = max_j;
        v[i] = if max_j >= 0 && v[max_j as usize] > max_f { v[max_j as usize] } else { max_f };
        if max_ii < 0 || (ai.tpos - a[max_ii as usize].tpos <= max_dist_x as i64 + ai.len as i64 && f[max_ii as usize] < f[i]) {
            max_ii = i as i64;
        }
    }
    let mut vv = std::mem::take(&mut cb.v);
    chain_backtrack(n, &cb.f, &cb.p, &mut vv, &mut cb.t, min_sc, max_drop, &mut cb.z, u);
    if u.is_empty() {
        a.clear();
        cb.v = vv;
        return;
    }
    compact_a(l2b, u, &vv, a, &mut cb.b, &mut cb.w, &mut cb.u2);
    cb.v = vv;
}
