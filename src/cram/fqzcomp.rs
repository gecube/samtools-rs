//! htscodecs fqzcomp_qual.c, the decoder: `fqz_read_parameters`, `read_array`, `fqz_update_ctx`,
//! `decompress_new_read` and `uncompress_block_fqz2f` (CRAM 3.1's quality codec, method 7).

use super::arith::{Model2, Model256, Rc};
use super::rans::var_get_u32;

const CTX_BITS: u32 = 16;
const CTX_SIZE: usize = 1 << CTX_BITS;
const FQZ_VERS: u8 = 5;

const GFLAG_MULTI_PARAM: u32 = 1;
const GFLAG_HAVE_STAB: u32 = 2;
const GFLAG_DO_REV: u32 = 4;
const PFLAG_DO_DEDUP: u32 = 2;
const PFLAG_DO_LEN: u32 = 4;
const PFLAG_DO_SEL: u32 = 8;
const PFLAG_HAVE_QMAP: u32 = 16;
const PFLAG_HAVE_PTAB: u32 = 32;
const PFLAG_HAVE_DTAB: u32 = 64;
const PFLAG_HAVE_QTAB: u32 = 128;

struct Param {
    context: u32,
    do_sel: bool,
    do_dedup: bool,
    fixed_len: bool,
    max_sym: u32,
    qbits: u32,
    qshift: u32,
    qloc: u32,
    sloc: u32,
    ploc: u32,
    dloc: u32,
    qmask: u32,
    qmap: [u32; 256],
    qtab: [u32; 256],
    ptab: [u32; 1024],
    dtab: [u32; 256],
}

/// read_array: two levels of run-length coding. Returns the bytes used.
fn read_array(inp: &[u8], array: &mut [u32], size: usize) -> Option<usize> {
    let size = size.min(1024);
    let mut r = [0u8; 1024];
    let (mut i, mut j, mut z) = (0usize, 0usize, 0usize);
    let mut last: i32 = -1;
    while z < size && i < inp.len() {
        let run = inp[i];
        r[j] = run;
        j += 1;
        z += run as usize;
        if run as i32 == last {
            if i + 1 >= inp.len() {
                return None;
            }
            i += 1;
            let mut copy = inp[i] as i32;
            z += run as usize * copy as usize;
            while copy > 0 && z <= size && j < 1024 {
                copy -= 1;
                r[j] = run;
                j += 1;
            }
        }
        if j >= 1024 {
            return None;
        }
        last = run as i32;
        i += 1;
    }
    let nb = i;
    let r_max = j;
    let (mut i, mut j, mut z) = (0u32, 0usize, 0usize);
    while j < size {
        let mut run_len = 0usize;
        let mut part;
        if z >= r_max {
            return None;
        }
        loop {
            part = r[z];
            z += 1;
            run_len += part as usize;
            if !(part == 255 && z < r_max) {
                break;
            }
        }
        if part == 255 {
            return None;
        }
        while run_len > 0 && j < size {
            run_len -= 1;
            array[j] = i;
            j += 1;
        }
        i += 1;
    }
    Some(nb)
}

/// fqz_read_parameters1
fn read_param(inp: &[u8]) -> Option<(Param, usize)> {
    if inp.len() < 7 {
        return None;
    }
    let mut k = 0usize;
    let context = inp[0] as u32 | (inp[1] as u32) << 8;
    k += 2;
    let pflags = inp[k] as u32;
    k += 1;
    let max_sym = inp[k] as u32;
    k += 1;
    let qbits = (inp[k] >> 4) as u32;
    let qshift = (inp[k] & 15) as u32;
    k += 1;
    let qloc = (inp[k] >> 4) as u32;
    let sloc = (inp[k] & 15) as u32;
    k += 1;
    let ploc = (inp[k] >> 4) as u32;
    let dloc = (inp[k] & 15) as u32;
    k += 1;
    let mut p = Param {
        context,
        do_sel: pflags & PFLAG_DO_SEL != 0,
        do_dedup: pflags & PFLAG_DO_DEDUP != 0,
        fixed_len: pflags & PFLAG_DO_LEN != 0,
        max_sym,
        qbits,
        qshift,
        qloc,
        sloc,
        ploc,
        dloc,
        qmask: (1u32 << qbits).wrapping_sub(1),
        qmap: [0; 256],
        qtab: [0; 256],
        ptab: [0; 1024],
        dtab: [0; 256],
    };
    if pflags & PFLAG_HAVE_QMAP != 0 {
        p.qmap = [i32::MAX as u32; 256];
        if k + max_sym as usize > inp.len() {
            return None;
        }
        for i in 0..max_sym as usize {
            p.qmap[i] = inp[k] as u32;
            k += 1;
        }
    } else {
        for (i, v) in p.qmap.iter_mut().enumerate() {
            *v = i as u32;
        }
    }
    if p.qbits != 0 {
        if pflags & PFLAG_HAVE_QTAB != 0 {
            k += read_array(&inp[k..], &mut p.qtab, 256)?;
        } else {
            for (i, v) in p.qtab.iter_mut().enumerate() {
                *v = i as u32;
            }
        }
    }
    if pflags & PFLAG_HAVE_PTAB != 0 {
        k += read_array(&inp[k..], &mut p.ptab, 1024)?;
    }
    if pflags & PFLAG_HAVE_DTAB != 0 {
        k += read_array(&inp[k..], &mut p.dtab, 256)?;
    }
    Some((p, k))
}

struct State {
    qctx: u32,
    p: u32,
    delta: u32,
    prevq: u32,
    s: u32,
    first_len: bool,
    last_len: u32,
    rec: usize,
    ctx: u32,
}

/// fqz_update_ctx
#[inline]
fn update_ctx(pm: &Param, st: &mut State, q: u32) -> u32 {
    let mut last = 0u32;
    st.qctx = (st.qctx << pm.qshift).wrapping_add(pm.qtab[q as usize]);
    last = last.wrapping_add((st.qctx & pm.qmask) << pm.qloc);
    last = last.wrapping_add(pm.ptab[st.p.min(1023) as usize]);
    last = last.wrapping_add(pm.dtab[st.delta.min(255) as usize]);
    last = last.wrapping_add(st.s << pm.sloc);
    st.delta += u32::from(st.prevq != q);
    st.prevq = q;
    st.p = st.p.wrapping_sub(1);
    last & (CTX_SIZE as u32 - 1)
}

/// uncompress_block_fqz2f (fqz_decompress with no lengths array).
pub fn fqz_decode(inp: &[u8]) -> Option<Vec<u8>> {
    let (len, mut ii) = var_get_u32(inp);
    let len = len as usize;
    // fqz_read_parameters
    let gp_in = &inp[ii..];
    if gp_in.len() < 10 {
        return None;
    }
    let mut k = 0usize;
    if gp_in[k] != FQZ_VERS {
        return None;
    }
    k += 1;
    let gflags = gp_in[k] as u32;
    k += 1;
    let nparam = if gflags & GFLAG_MULTI_PARAM != 0 {
        let v = gp_in[k] as usize;
        k += 1;
        v
    } else {
        1
    };
    if nparam == 0 {
        return None;
    }
    let mut max_sel = if nparam > 1 { nparam } else { 0 };
    let mut stab = [0u32; 256];
    if gflags & GFLAG_HAVE_STAB != 0 {
        max_sel = gp_in[k] as usize;
        k += 1;
        k += read_array(&gp_in[k..], &mut stab, 256)?;
    } else {
        for (i, v) in stab.iter_mut().enumerate() {
            *v = if i < nparam { i as u32 } else { nparam as u32 - 1 };
        }
    }
    let mut params = Vec::with_capacity(nparam);
    let mut max_sym = 0u32;
    for _ in 0..nparam {
        let (p, used) = read_param(&gp_in[k..])?;
        if p.do_sel && max_sel == 0 {
            return None;
        }
        k += used;
        max_sym = max_sym.max(p.max_sym);
        params.push(p);
    }
    ii += k;
    // The shifts of ptab and dtab are folded into the tables.
    for p in params.iter_mut() {
        let (pl, dl) = (p.ploc, p.dloc);
        for v in p.ptab.iter_mut() {
            *v <<= pl;
        }
        for v in p.dtab.iter_mut() {
            *v <<= dl;
        }
    }
    // fqz_create_models
    let mut qual: Vec<Model256> = vec![Model256::new(max_sym as usize + 1); CTX_SIZE];
    let mut mlen: [Model256; 4] = [Model256::new(256), Model256::new(256), Model256::new(256), Model256::new(256)];
    let mut revcomp = Model2::new(2);
    let mut dup = Model2::new(2);
    let mut sel = if max_sel > 0 { Model256::new(max_sel + 1) } else { Model256::new(0) };

    let mut rc = Rc::new(&inp[ii..]);
    let mut out = vec![0u8; len];
    let mut rev_a: Vec<bool> = Vec::new();
    let mut len_a: Vec<u32> = Vec::new();
    let mut st = State { qctx: 0, p: 0, delta: 0, prevq: 0, s: 0, first_len: true, last_len: 0, rec: 0, ctx: 0 };
    let mut rev = false;
    let mut last = 0u32;
    // The main loop keeps the first parameter block for contexts and the quality map, as the C does (its
    // decompress_new_read picks a block by selector into a local copy of the pointer).
    let pm0 = &params[0];
    let mut i = 0usize;
    while i < len {
        if st.p == 0 {
            // decompress_new_read
            st.s = if pm0.do_sel { sel.decode(&mut rc) as u32 } else { 0 };
            let x = if gflags & GFLAG_HAVE_STAB != 0 { stab[st.s.min(255) as usize] as usize } else { st.s as usize };
            if x >= nparam {
                return None;
            }
            let pm = &params[x];
            let mut rlen = st.last_len;
            if !pm.fixed_len || st.first_len {
                rlen = mlen[0].decode(&mut rc) as u32;
                rlen |= (mlen[1].decode(&mut rc) as u32) << 8;
                rlen |= (mlen[2].decode(&mut rc) as u32) << 16;
                rlen |= (mlen[3].decode(&mut rc) as u32) << 24;
                st.first_len = false;
                st.last_len = rlen;
            }
            if rlen as usize > len - i || rlen == 0 {
                return None;
            }
            if gflags & GFLAG_DO_REV != 0 {
                rev = revcomp.decode(&mut rc) != 0;
                if rev_a.len() <= st.rec {
                    rev_a.resize(st.rec + 1, false);
                    len_a.resize(st.rec + 1, 0);
                }
                rev_a[st.rec] = rev;
                len_a[st.rec] = rlen;
            }
            if pm.do_dedup && dup.decode(&mut rc) != 0 {
                let rl = rlen as usize;
                if rl > i {
                    return None;
                }
                out.copy_within(i - rl..i, i);
                i += rl;
                st.p = 0;
                st.rec += 1;
                continue;
            }
            st.rec += 1;
            st.p = rlen;
            st.delta = 0;
            st.prevq = 0;
            st.qctx = 0;
            st.ctx = pm.context;
            last = st.ctx;
        }
        loop {
            let q = qual[last as usize].decode(&mut rc) as u32;
            last = update_ctx(pm0, &mut st, q);
            out[i] = pm0.qmap[q as usize] as u8;
            i += 1;
            if !(st.p != 0 && i < len) {
                break;
            }
        }
    }
    if gflags & GFLAG_DO_REV != 0 {
        if rev_a.len() <= st.rec {
            rev_a.resize(st.rec + 1, false);
            len_a.resize(st.rec + 1, 0);
        }
        rev_a[st.rec] = rev;
        len_a[st.rec] = len as u32;
        let mut i = 0usize;
        let mut rec = 0usize;
        while i < len && rec < rev_a.len() {
            let l = len_a[rec] as usize;
            if rev_a[rec] {
                let e = (i + l).min(len);
                out[i..e].reverse();
            }
            i += l;
            rec += 1;
        }
    }
    if rc.err {
        return None;
    }
    Some(out)
}
