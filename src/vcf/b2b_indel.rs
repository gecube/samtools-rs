//! The original indel model of bcftools 1.25 mpileup: bam2bcf_indel.c (bcf_call_gap_prep and its parts) and
//! str_finder.c (find_STR). Fused multiply-adds where clang contracted them (bam2bcf_indel.o): the STR score
//! `(score&0xff)*.8 + iscore*2` and the indelQ reduction `(1. - tmp/111.) * indelQ + .499`.

use super::b2b::{B2B_INDEL_NULL, CallAux};
use super::baq::{ProbalnPar, SEQ_NT16_INT, SEQ_NT16_TABLE, probaln_glocal, qat, seqi};
use super::plp::{Node, Pileup1};
use crate::bam::{BAM_FUNMAP, Record};

const MINUS_CONST: u32 = 0x10000000;
const MAX_TYPES: usize = 64;

/// `ref[i]` with htslib's NUL past the end.
#[inline]
fn r(rf: &[u8], i: i64) -> u8 {
    if i >= 0 && (i as usize) < rf.len() { rf[i as usize] } else { 0 }
}

/// tpos2qpos: (query position, *_tpos)
pub fn tpos2qpos(b: &Record, tpos: i32, is_left: bool) -> (i32, i32) {
    let (mut x, mut y, mut last_y) = (b.pos as i32, 0i32, 0i32);
    let mut out_tpos = b.pos as i32;
    for k in 0..b.n_cigar as usize {
        let c = b.cigar(k);
        let (op, l) = (c & 0xf, (c >> 4) as i32);
        if op == 0 || op == 7 || op == 8 {
            if b.pos as i32 > tpos {
                return (y, out_tpos);
            }
            if x + l > tpos {
                out_tpos = tpos;
                return (y + (tpos - x), out_tpos);
            }
            x += l;
            y += l;
            last_y = y;
        } else if op == 1 || op == 4 {
            y += l;
        } else if op == 2 || op == 3 {
            if x + l > tpos {
                out_tpos = if is_left { x } else { x + l };
                return (y, out_tpos);
            }
            x += l;
        }
    }
    out_tpos = x;
    (last_y, out_tpos)
}

fn est_seq_q(bca: &CallAux, l: i32, l_run: i32) -> i32 {
    let q = bca.openq + bca.extq * (l.abs() - 1);
    let qh = if l_run >= 3 { (bca.tandemq as f64 * l.abs() as f64 / l_run as f64 + 0.499) as i32 } else { 1000 };
    if q < qh { q } else { qh }
}

fn est_indelreg(pos: i32, rf: &[u8], l: i32, ins4: Option<&[u8]>) -> i32 {
    let (mut max, mut max_i, mut score) = (0i32, pos, 0i32);
    let l = l.abs();
    let mut i = pos + 1;
    let mut j = 0i32;
    while r(rf, i as i64) != 0 {
        let c = r(rf, i as i64).to_ascii_uppercase();
        let other = match ins4 {
            Some(ins) => b"ACGTN"[ins[(j % l) as usize] as usize],
            None => r(rf, (pos + 1 + j % l) as i64).to_ascii_uppercase(),
        };
        score += if c != other { -10 } else { 1 };
        if score < 0 {
            break;
        }
        if max < score {
            max = score;
            max_i = i;
        }
        i += 1;
        j += 1;
    }
    max_i - pos
}

/// get_pos: (sc_len, slen, epos, end)
fn get_pos(bca: &CallAux, p: &Pileup1, b: &Record) -> (i32, i32, i32) {
    let (mut sc_len, mut sc_dist, mut at_left) = (0i32, -1i32, true);
    let mut epos = p.qpos;
    let mut slen = b.l_qseq;
    for k in 0..b.n_cigar as usize {
        let c = b.cigar(k);
        let op = c & 0xf;
        if op == 4 {
            slen -= (c >> 4) as i32;
            if at_left {
                sc_len += (c >> 4) as i32;
                epos -= sc_len;
                sc_dist = epos;
            } else {
                let srlen = (c >> 4) as i32;
                let rd = b.l_qseq - srlen - p.qpos;
                if sc_dist < 0 || sc_dist > rd {
                    sc_dist = rd;
                    sc_len = srlen;
                }
            }
        } else if op != 5 {
            at_left = false;
        }
    }
    if p.indel > 0 && slen - (epos + p.indel) < epos {
        epos += p.indel - 1;
    }
    let epos_r = (epos as f64 / (slen + 1) as f64 * bca.npos as f64) as i32;
    let sc_len_r = if sc_len != 0 {
        let v = (15.0 * sc_len as f64 / (sc_dist + 1) as f64) as i32;
        if v > 99 { 99 } else { v }
    } else {
        0
    };
    (sc_len_r, slen, epos_r)
}

fn cigar2qlen(b: &Record) -> i32 {
    let mut l = 0i32;
    for k in 0..b.n_cigar as usize {
        let c = b.cigar(k);
        if crate::bam::cigar_type(c & 0xf) & 1 != 0 {
            l += (c >> 4) as i32;
        }
    }
    l
}

/// bcf_cgp_find_types: (types, max_rd_len, ref_type, N) or None.
fn find_types(
    plps: &[Vec<Pileup1>],
    nodes: &[Node],
    pos: i32,
    bca: &mut CallAux,
    rf: &[u8],
) -> Option<(Vec<i32>, i32, usize, usize)> {
    let n_total: usize = plps.iter().map(|v| v.len()).sum();
    bca.max_support = 0;
    bca.max_frac = 0.;
    let mut aux: Vec<u32> = Vec::with_capacity(n_total + 1);
    aux.push(MINUS_CONST);
    let mut max_rd_len = 0i32;
    let (mut n_alt, mut n_tot) = (0i32, 0i32);
    let mut indel_support_ok = false;
    for s in plps {
        let (mut na, mut nt) = (0i32, 0i32);
        for p in s {
            nt += 1;
            if p.indel != 0 {
                na += 1;
                aux.push(MINUS_CONST.wrapping_add(p.indel as u32));
            }
            let j = cigar2qlen(&nodes[p.node].b);
            if j > max_rd_len {
                max_rd_len = j;
            }
        }
        let frac = na as f64 / nt as f64;
        if !indel_support_ok && na as u32 >= bca.min_support && frac >= bca.min_frac {
            indel_support_ok = true;
        }
        if na as u32 > bca.max_support && frac > 0. {
            bca.max_support = na as u32;
            bca.max_frac = frac as f32;
        }
        n_alt += na;
        n_tot += nt;
    }
    aux.sort_unstable();
    let mut n_types = 1usize;
    for i in 1..aux.len() {
        if aux[i] != aux[i - 1] {
            n_types += 1;
        }
    }
    if !bca.per_sample_flt {
        indel_support_ok = !((n_alt as f64 / n_tot as f64) < bca.min_frac || (n_alt as u32) < bca.min_support);
    }
    if n_types == 1 || !indel_support_ok {
        return None;
    }
    if n_types >= MAX_TYPES {
        eprintln!("[bcf_cgp_find_types] excessive INDEL alleles at position {}. Skip the position.", pos + 1);
        return None;
    }
    let win2 = 2 * bca.indel_win_size;
    let i_end = pos + if win2 < max_rd_len { win2 } else { max_rd_len };
    let mut n_n = 0i32;
    let mut i = pos;
    while i < i_end && r(rf, i as i64) != 0 {
        if r(rf, i as i64) == b'N' {
            n_n += 1;
        }
        i += 1;
    }
    if n_n * 2 > i - pos {
        return None;
    }
    let mut types = Vec::with_capacity(n_types);
    types.push(aux[0].wrapping_sub(MINUS_CONST) as i32);
    for i in 1..aux.len() {
        if aux[i] != aux[i - 1] {
            types.push(aux[i].wrapping_sub(MINUS_CONST) as i32);
        }
    }
    let ref_type = types.iter().position(|&t| t == 0).unwrap_or(n_types);
    Some((types, max_rd_len, ref_type, n_total))
}

/// bcf_cgp_ref_sample: a consensus reference per sample (masking frequent mismatches with N=15).
fn ref_sample(plps: &[Vec<Pileup1>], nodes: &[Node], rf: &[u8], left: i32, right: i32) -> Vec<Vec<u8>> {
    let ll = (right - left + 1).max(0) as usize;
    let w = (right - left).max(0) as usize;
    let mut ref0 = vec![0u8; ll];
    for i in 0..w {
        ref0[i] = SEQ_NT16_TABLE[r(rf, (i as i32 + left) as i64) as usize];
    }
    let mut out = Vec::with_capacity(plps.len());
    let mut cns = vec![0u32; ll];
    for s in plps {
        let mut rs = vec![0u8; ll];
        cns.iter_mut().for_each(|c| *c = 0);
        for p in s {
            let b = &nodes[p.node].b;
            let (mut x, mut y) = (b.pos as i32, 0i32);
            for k in 0..b.n_cigar as usize {
                let c = b.cigar(k);
                let (op, l) = (c & 0xf, (c >> 4) as i32);
                if op == 0 || op == 7 || op == 8 {
                    if x + l >= left {
                        let mut j = if left - x > 0 { left - x } else { 0 };
                        let j_end = if right - x < l { right - x } else { l };
                        while j < j_end {
                            let idx = (x + j - left) as usize;
                            cns[idx] =
                                cns[idx].wrapping_add(if seqi(b, (y + j) as usize) == ref0[idx] { 1 } else { 1 << 16 });
                            j += 1;
                        }
                    }
                    x += l;
                    y += l;
                } else if op == 2 || op == 3 {
                    x += l;
                } else if op == 1 || op == 4 {
                    y += l;
                }
                if x > right {
                    break;
                }
            }
        }
        rs[..w].copy_from_slice(&ref0[..w]);
        let (mut max, mut max2) = (0u32, 0u32);
        let (mut max_i, mut max2_i) = (-1i32, -1i32);
        for i in 0..w {
            if cns[i] >> 16 >= max >> 16 {
                max2 = max;
                max2_i = max_i;
                max = cns[i];
                max_i = i as i32;
            } else if cns[i] >> 16 >= max2 >> 16 {
                max2 = cns[i];
                max2_i = i as i32;
            }
        }
        let frac = |m: u32| (m & 0xffff) as f64 / ((m & 0xffff) + (m >> 16)) as f64;
        if frac(max) >= 0.7 {
            max_i = -1;
        }
        if frac(max2) >= 0.7 {
            max2_i = -1;
        }
        if max_i >= 0 {
            rs[max_i as usize] = 15;
        }
        if max2_i >= 0 {
            rs[max2_i as usize] = 15;
        }
        out.push(rs);
    }
    out
}

/// bcf_cgp_l_run
fn l_run(rf: &[u8], pos: i32) -> i32 {
    let c = SEQ_NT16_TABLE[r(rf, (pos + 1) as i64) as usize];
    if c == 15 {
        return 1;
    }
    let mut i = pos + 2;
    while r(rf, i as i64) != 0 {
        if SEQ_NT16_TABLE[r(rf, i as i64) as usize] != c {
            break;
        }
        i += 1;
    }
    let mut l_run = i;
    let mut i = pos;
    while i >= 0 {
        if SEQ_NT16_TABLE[r(rf, i as i64) as usize] != c {
            break;
        }
        i -= 1;
    }
    l_run -= i + 1;
    l_run
}

/// bcf_cgp_calc_cons: the insertion consensus per type (types with an N in it become 0).
fn calc_cons(plps: &[Vec<Pileup1>], nodes: &[Node], types: &mut [i32], max_ins: i32) -> Vec<u8> {
    let n_types = types.len();
    let mi = max_ins as usize;
    let mut ia = vec![0i32; 5 * n_types * mi];
    for t in 0..n_types {
        if types[t] > 0 {
            for s in plps {
                for p in s {
                    if p.indel == types[t] {
                        let b = &nodes[p.node].b;
                        for k in 1..=p.indel {
                            let c = SEQ_NT16_INT[seqi(b, (p.qpos + k) as usize) as usize] as usize;
                            ia[(t * mi + (k as usize - 1)) * 5 + c] += 1;
                        }
                    }
                }
            }
        }
    }
    let mut inscns = vec![0u8; n_types * mi];
    for t in 0..n_types {
        let mut j = 0;
        while j < types[t] {
            let base = (t * mi + j as usize) * 5;
            let (mut max, mut max_k) = (0i32, -1i32);
            for k in 0..5 {
                if ia[base + k] > max {
                    max = ia[base + k];
                    max_k = k as i32;
                }
            }
            inscns[t * mi + j as usize] = if max != 0 { max_k as u8 } else { 4 };
            if max_k == 4 {
                types[t] = 0;
                break;
            }
            j += 1;
        }
    }
    inscns
}

#[derive(Clone, Copy)]
struct Rep {
    start: i32,
    end: i32,
    rep_len: i32,
}

fn add_rep(list: &mut Vec<Rep>, cons: &[u8], clen: i32, pos: i32, rlen: i32) {
    if let Some(t) = list.last()
        && t.start <= pos - rlen * 2 + 1
        && t.end >= pos
    {
        return;
    }
    let at = |i: i32| -> u8 { if i >= 0 && (i as usize) < cons.len() { cons[i as usize] } else { 0 } };
    let mut cp2 = pos + 1;
    let mut cp1 = pos;
    let mut i = 1;
    while i < rlen {
        if at(cp1) != b'*' {
            i += 1;
        }
        cp1 -= 1;
    }
    while at(cp1) == b'*' {
        cp1 -= 1;
    }
    while cp2 < clen {
        if at(cp1) != at(cp2) {
            break;
        }
        cp1 += 1;
        cp2 += 1;
    }
    let end = pos + cp2 - (pos + 1);
    let mut p = pos + 1;
    let mut rl = rlen;
    while rl > 0 {
        rl -= 1;
        loop {
            p -= 1;
            if at(p) != b'*' {
                break;
            }
        }
        loop {
            p -= 1;
            if at(p) != b'*' {
                break;
            }
        }
    }
    while p > 1 && at(p - 1) == b'*' {
        p -= 1;
    }
    let el = Rep { start: p, end, rep_len: rlen };
    let mut k = list.len();
    while k > 0 {
        k -= 1;
        if list[k].end < el.start {
            break;
        }
        if list[k].start >= el.start {
            list.remove(k);
        }
    }
    list.push(el);
}

/// find_STR(cons, len, 0)
fn find_str(cons: &[u8], len: i32) -> Vec<Rep> {
    let mut reps = Vec::new();
    let mut w: u32 = 0;
    let (mut i, mut j) = (0i32, 0i32);
    let at = |i: i32| cons[i as usize];
    while i < len && j < 15 {
        if at(i) == b'*' {
            i += 1;
            continue;
        }
        w <<= 2;
        w |= at(i) as u32;
        if j >= 1 && (w & 0x0003) == ((w >> 2) & 0x0003) {
            add_rep(&mut reps, cons, len, i, 1);
        }
        if j >= 3 && (w & 0x000f) == ((w >> 4) & 0x000f) {
            add_rep(&mut reps, cons, len, i, 2);
        }
        if j >= 5 && (w & 0x003f) == ((w >> 6) & 0x003f) {
            add_rep(&mut reps, cons, len, i, 3);
        }
        if j >= 7 && (w & 0x00ff) == ((w >> 8) & 0x00ff) {
            add_rep(&mut reps, cons, len, i, 4);
        }
        if j >= 9 && (w & 0x03ff) == ((w >> 10) & 0x03ff) {
            add_rep(&mut reps, cons, len, i, 5);
        }
        if j >= 11 && (w & 0x0fff) == ((w >> 12) & 0x0fff) {
            add_rep(&mut reps, cons, len, i, 6);
        }
        if j >= 13 && (w & 0x3fff) == ((w >> 14) & 0x3fff) {
            add_rep(&mut reps, cons, len, i, 7);
        }
        j += 1;
        i += 1;
    }
    while i < len {
        if at(i) == b'*' {
            i += 1;
            continue;
        }
        w <<= 2;
        w |= at(i) as u32;
        if (w & 0xffff) == ((w >> 16) & 0xffff) {
            add_rep(&mut reps, cons, len, i, 8);
        } else if (w & 0x3fff) == ((w >> 14) & 0x3fff) {
            add_rep(&mut reps, cons, len, i, 7);
        } else if (w & 0x0fff) == ((w >> 12) & 0x0fff) {
            add_rep(&mut reps, cons, len, i, 6);
        } else if (w & 0x03ff) == ((w >> 10) & 0x03ff) {
            add_rep(&mut reps, cons, len, i, 5);
        } else if (w & 0x00ff) == ((w >> 8) & 0x00ff) {
            add_rep(&mut reps, cons, len, i, 4);
        } else if (w & 0x003f) == ((w >> 6) & 0x003f) {
            add_rep(&mut reps, cons, len, i, 3);
        } else if (w & 0x000f) == ((w >> 4) & 0x000f) {
            add_rep(&mut reps, cons, len, i, 2);
        } else if (w & 0x0003) == ((w >> 2) & 0x0003) {
            add_rep(&mut reps, cons, len, i, 1);
        }
        i += 1;
    }
    reps
}

/// bcf_cgp_align_score: the packed score (unnormalised << 8 | length-normalised and STR-adjusted).
#[allow(clippy::too_many_arguments)]
fn align_score(
    b: &Record,
    bca: &CallAux,
    typ: i32,
    seg: &[u8],
    query: &[u8],
    r_start: i32,
    r_end: i32,
    long_read: bool,
    tbeg: i32,
    qbeg: i32,
    qend: i32,
    qpos: i32,
) -> i32 {
    let mut apf = ProbalnPar { d: 1e-4, e: 1e-2, bw: 10 };
    if long_read {
        apf.d = 1e-3;
        apf.e = 1e-1;
    }
    let typ = typ.abs();
    apf.bw = typ + 3;
    let zq = b.aux_find(*b"ZQ");
    let mut qq = Vec::with_capacity((qend - qbeg).max(0) as usize);
    for l in qbeg..qend {
        let q = qat(b, l as usize) as i32;
        let mut qval = match zq {
            Some(t) => q + (b.data.get(t + 1 + l as usize).copied().unwrap_or(0) as i32 - 64),
            None => q,
        };
        if qval > 30 {
            qval = 30;
        }
        if qval < 7 {
            qval = 7;
        }
        qq.push(qval as u8);
    }
    let sc = probaln_glocal(seg, &query[..(qend - qbeg) as usize], &qq, &apf, None);
    if sc < 0 {
        return 0xffffff;
    }
    let l = ((100. * sc as f64 / (qend - qbeg) as f64 + 0.499) as i32 as f32 * bca.indel_bias) as i32;
    let mut score = sc << 8 | if 255 < l { 255 } else { l };
    let reps = find_str(seg, seg.len() as i32);
    let mut iscore = 0i32;
    for e in &reps {
        if e.start <= qpos && e.end >= qpos {
            iscore += (e.end - e.start) / e.rep_len;
            if e.start + tbeg <= r_start || e.end + tbeg >= r_end {
                iscore += 2 * (e.end - e.start);
            }
        }
    }
    let l = ((score & 0xff) as f64).mul_add(0.8, (iscore * 2) as f64) as i32;
    score = (score & !0xff) | if 255 < l { 255 } else { l };
    score
}

/// bcf_cgp_compute_indelQ: n_alt
#[allow(clippy::too_many_arguments)]
fn compute_indel_q(
    plps: &mut [Vec<Pileup1>],
    bca: &mut CallAux,
    inscns: &[u8],
    l_run: i32,
    max_ins: i32,
    ref_type: usize,
    types: &[i32],
    score: &[i32],
) -> i32 {
    let n_types = types.len();
    let mut sumq = [0i32; MAX_TYPES];
    let mut sc = [0i32; MAX_TYPES];
    let mut kk = 0usize;
    for s in plps.iter_mut() {
        for p in s.iter_mut() {
            let sct = &score[kk * n_types..kk * n_types + n_types];
            kk += 1;
            for t in 0..n_types {
                sc[t] = sct[t] << 6 | t as i32;
            }
            for t in 1..n_types {
                let mut j = t;
                while j > 0 && sc[j] < sc[j - 1] {
                    sc.swap(j, j - 1);
                    j -= 1;
                }
            }
            let (mut indel_q, seq_q0);
            if (sc[0] & 0x3f) as usize == ref_type {
                indel_q = (sc[1] >> 14) - (sc[0] >> 14);
                seq_q0 = est_seq_q(bca, types[(sc[1] & 0x3f) as usize], l_run);
            } else {
                let mut t = 0;
                while t < n_types {
                    if (sc[t] & 0x3f) as usize == ref_type {
                        break;
                    }
                    t += 1;
                }
                indel_q = (sc[t] >> 14) - (sc[0] >> 14);
                seq_q0 = est_seq_q(bca, types[(sc[0] & 0x3f) as usize], l_run);
            }
            let mut seq_q = seq_q0;
            let tmp = sc[0] >> 6 & 0xff;
            indel_q = if tmp > 111 { 0 } else { (1. - tmp as f64 / 111.).mul_add(indel_q as f64, 0.499) as i32 };
            if indel_q > seq_q {
                indel_q = seq_q;
            }
            if indel_q > 255 {
                indel_q = 255;
            }
            if seq_q > 255 {
                seq_q = 255;
            }
            p.aux = ((sc[0] & 0x3f) << 16 | seq_q << 8 | indel_q) as u32;
            sumq[(sc[0] & 0x3f) as usize] += if indel_q < seq_q { indel_q } else { seq_q };
        }
    }
    bca.maxins = max_ins;
    bca.inscns.clear();
    bca.inscns.resize((max_ins.max(0) * 4) as usize, 0);
    for t in 0..n_types {
        sumq[t] = sumq[t] << 6 | t as i32;
    }
    for t in 1..n_types {
        let mut j = t;
        while j > 0 && sumq[j] > sumq[j - 1] {
            sumq.swap(j, j - 1);
            j -= 1;
        }
    }
    let mut t = 0;
    while t < n_types {
        if (sumq[t] & 0x3f) as usize == ref_type {
            break;
        }
        t += 1;
    }
    if t > 0 {
        let tmp = sumq[t];
        while t > 0 {
            sumq[t] = sumq[t - 1];
            t -= 1;
        }
        sumq[0] = tmp;
    }
    bca.indel_types = [B2B_INDEL_NULL; 4];
    let mi = max_ins.max(0) as usize;
    for t in 0..4.min(n_types) {
        let src = (sumq[t] & 0x3f) as usize;
        bca.indel_types[t] = types[src];
        if mi > 0 {
            bca.inscns[t * mi..t * mi + mi].copy_from_slice(&inscns[src * mi..src * mi + mi]);
        }
    }
    let mut n_alt = 0;
    for s in plps.iter_mut() {
        for p in s.iter_mut() {
            let x = types[(p.aux >> 16 & 0x3f) as usize];
            let mut j = 0;
            while j < 4 {
                if x == bca.indel_types[j] {
                    break;
                }
                j += 1;
            }
            p.aux = (j as u32) << 16 | if j == 4 { 0 } else { p.aux & 0xffff };
            if (p.aux >> 16 & 0x3f) > 0 {
                n_alt += 1;
            }
        }
    }
    n_alt
}

/// bcf_call_gap_prep: 0 when the site has an indel to call (p.aux set for every read), -1 otherwise.
/// `rf` is the whole reference sequence (htslib reads a NUL past its end).
pub fn gap_prep(plps: &mut [Vec<Pileup1>], nodes: &[Node], pos: i32, bca: &mut CallAux, rf: &[u8]) -> i32 {
    if !plps.iter().any(|s| s.iter().any(|p| p.indel != 0)) {
        return -1;
    }
    let Some((mut types, max_rd_len, ref_type, n_reads)) = find_types(plps, nodes, pos, bca, rf) else {
        return -1;
    };
    let n_types = types.len();
    let left = if pos > bca.indel_win_size { pos - bca.indel_win_size } else { 0 };
    let mut right = pos + bca.indel_win_size;
    if types[0] < 0 {
        right -= types[0];
    }
    let mut i = pos;
    while i < right {
        if r(rf, i as i64) == 0 {
            break;
        }
        i += 1;
    }
    right = i;
    let ref_sample = ref_sample(plps, nodes, rf, left, right);
    let l_run = l_run(rf, pos);
    let max_ins = types[n_types - 1];
    let inscns = if max_ins > 0 { calc_cons(plps, nodes, &mut types, max_ins) } else { Vec::new() };
    let mi = max_ins.max(0) as usize;
    let max_ref2 = (right - left + 2 + 2 * if max_ins > -types[0] { max_ins } else { -types[0] }) as usize;
    let mut ref2 = vec![0u8; max_ref2];
    let mut query = vec![0u8; (right - left + max_rd_len + max_ins + 2).max(0) as usize];
    let mut score = vec![0i32; n_reads * n_types];
    bca.indelreg = 0;
    let nqual_over_60 = bca.nqual as f64 / 60.0;
    for t in 0..n_types {
        let ir = if types[t] == 0 {
            0
        } else if types[t] > 0 {
            est_indelreg(pos, rf, types[t], Some(&inscns[t * mi..]))
        } else {
            est_indelreg(pos, rf, -types[t], None)
        };
        if ir > bca.indelreg {
            bca.indelreg = ir;
        }
        let mut kk = 0usize;
        for (s, plp) in plps.iter().enumerate() {
            let rs = &ref_sample[s];
            let mut k = 0usize;
            let mut j = left;
            while j <= pos {
                ref2[k] = SEQ_NT16_INT[rs[(j - left) as usize] as usize];
                k += 1;
                j += 1;
            }
            if types[t] <= 0 {
                j += -types[t];
            } else {
                for l in 0..types[t] as usize {
                    ref2[k] = inscns[t * mi + l];
                    k += 1;
                }
            }
            while j < right && r(rf, j as i64) != 0 {
                ref2[k] = SEQ_NT16_INT[rs[(j - left) as usize] as usize];
                k += 1;
                j += 1;
            }
            while k < max_ref2 {
                ref2[k] = 4;
                k += 1;
            }
            if right > j {
                right = j;
            }
            for p in plp {
                let cur = kk;
                kk += 1;
                let b = &nodes[p.node].b;
                let mut imq = if b.qual > 59 { 59 } else { b.qual as i32 };
                imq = (imq as f64 * nqual_over_60) as i32;
                if t == 0 {
                    let (sc_len, _slen, epos) = get_pos(bca, p, b);
                    if !(epos >= 0 && (epos as usize) < bca.npos) || !(0..100).contains(&sc_len) {
                        eprintln!(
                            "Assertion failed: (epos >= 0 && epos < bca->npos), function bcf_call_gap_prep, file bam2bcf_indel.c, line 838."
                        );
                        std::process::abort();
                    }
                    if p.indel != 0 {
                        bca.ialt_mq[imq as usize] += 1;
                        bca.ialt_scl[sc_len as usize] += 1;
                        bca.ialt_pos[epos as usize] += 1;
                    } else {
                        bca.iref_mq[imq as usize] += 1;
                        bca.iref_scl[sc_len as usize] += 1;
                        bca.iref_pos[epos as usize] += 1;
                    }
                }
                if b.flag & BAM_FUNMAP != 0 {
                    continue;
                }
                if (0..b.n_cigar as usize).any(|kk| b.cigar(kk) & 0xf == 3) {
                    continue;
                }
                let (mut left2, mut right2) = (left, right);
                if b.l_qseq > 1000 {
                    if pos - left >= bca.indel_win_size {
                        left2 += bca.indel_win_size / 2;
                    }
                    if right - pos >= bca.indel_win_size {
                        right2 -= bca.indel_win_size / 2;
                    }
                }
                let r_start = b.pos as i32;
                let r_end = b.cigar2rlen() as i32 - 1 + r_start;
                let (qbeg, mut tbeg) = tpos2qpos(b, left2, false);
                let (qp, _) = tpos2qpos(b, pos, false);
                let qpos = qp - qbeg;
                let (qend, tend) = tpos2qpos(b, right2, true);
                if types[t] < 0 {
                    let l = -types[t];
                    tbeg = if tbeg - l > left { tbeg - l } else { left };
                }
                for l in qbeg..qend {
                    query[(l - qbeg) as usize] = SEQ_NT16_INT[seqi(b, l as usize) as usize];
                }
                let long_read = b.l_qseq > 1000;
                if tend > tbeg {
                    let off = (tbeg - left) as usize;
                    let seg_len = (tend - tbeg + types[t].abs()) as usize;
                    let seg = &ref2[off..off + seg_len];
                    score[cur * n_types + t] =
                        align_score(b, bca, types[t], seg, &query, r_start, r_end, long_read, tbeg, qbeg, qend, qpos);
                } else {
                    score[cur * n_types + t] = 0xffffff;
                }
            }
        }
    }
    let n_alt = compute_indel_q(plps, bca, &inscns, l_run, max_ins, ref_type, &types, &score);
    if n_alt > 0 { 0 } else { -1 }
}
