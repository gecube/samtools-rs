//! htscodecs' adaptive arithmetic coder: c_range_coder.h (the decoder half), c_simple_model.h (the adaptive
//! frequency model, kept approximately sorted by swapping with its neighbour) and arith_dynamic.c
//! `arith_uncompress_to` (order 0/1, RLE, PACK, CAT, STRIPE and the bzip2 "EXT" variant).

use super::rans::{stripe_parts, unpack, unpack_meta, unstripe, var_get_u32};

const TOP: u32 = 1 << 24;

/// RangeCoder, decoding.
pub struct Rc<'a> {
    range: u32,
    code: u32,
    inp: &'a [u8],
    pos: usize,
    pub err: bool,
}

impl<'a> Rc<'a> {
    /// RC_SetInput + RC_StartDecode
    pub fn new(inp: &'a [u8]) -> Self {
        let mut rc = Rc { range: 0xFFFF_FFFF, code: 0, inp, pos: 0, err: false };
        if inp.len() < 5 {
            rc.pos = inp.len();
            return rc;
        }
        for _ in 0..5 {
            rc.code = (rc.code << 8) | inp[rc.pos] as u32;
            rc.pos += 1;
        }
        rc
    }

    #[inline]
    fn get_freq(&mut self, tot: u32) -> u32 {
        if tot != 0 && self.range >= tot {
            self.range /= tot;
            self.code / self.range
        } else {
            0
        }
    }

    #[inline]
    fn decode(&mut self, cum: u32, freq: u32) {
        self.code = self.code.wrapping_sub(cum.wrapping_mul(self.range));
        self.range = self.range.wrapping_mul(freq);
        while self.range < TOP {
            if self.pos >= self.inp.len() {
                self.err = true;
                return;
            }
            self.code = (self.code << 8).wrapping_add(self.inp[self.pos] as u32);
            self.pos += 1;
            self.range <<= 8;
        }
    }
}

const MAX_FREQ: u32 = (1 << 16) - 17;
const STEP: u16 = 16;

/// SIMPLE_MODEL(N): f[0] is the sentinel (MAX_FREQ, never swapped past), f[1..=N] the symbols, f[N+1] the
/// zero-frequency terminator of normalize(), f[N+2] the terminal.
#[derive(Clone)]
pub struct Model<const M: usize> {
    tot: u32,
    freq: [u16; M],
    sym: [u16; M],
}

impl<const M: usize> Model<M> {
    /// SIMPLE_MODEL(N,_init)(m, max_sym), with M = N + 3.
    pub fn new(max_sym: usize) -> Self {
        let n = M - 3;
        let mut m = Model { tot: max_sym as u32, freq: [0; M], sym: [0; M] };
        m.freq[0] = MAX_FREQ as u16;
        for i in 0..n {
            m.sym[i + 1] = i as u16;
            m.freq[i + 1] = u16::from(i < max_sym);
        }
        m.freq[n + 1] = 0;
        m.freq[n + 2] = MAX_FREQ as u16;
        m
    }

    #[inline]
    fn normalize(&mut self) {
        self.tot = 0;
        let mut i = 1;
        while self.freq[i] != 0 {
            self.freq[i] -= self.freq[i] >> 1;
            self.tot += self.freq[i] as u32;
            i += 1;
        }
    }

    /// SIMPLE_MODEL(N,_decodeSymbol)
    #[inline]
    pub fn decode(&mut self, rc: &mut Rc) -> u16 {
        let f = rc.get_freq(self.tot);
        if f > MAX_FREQ {
            return 0;
        }
        let mut acc = 0u32;
        let mut i = 1usize;
        loop {
            acc += self.freq[i] as u32;
            if acc > f {
                break;
            }
            i += 1;
            if i >= M {
                return 0;
            }
        }
        if i - 1 > M - 3 {
            return 0;
        }
        acc -= self.freq[i] as u32;
        rc.decode(acc, self.freq[i] as u32);
        self.freq[i] += STEP;
        self.tot += STEP as u32;
        if self.tot > MAX_FREQ {
            self.normalize();
        }
        if self.freq[i] > self.freq[i - 1] {
            self.freq.swap(i, i - 1);
            self.sym.swap(i, i - 1);
            return self.sym[i - 1];
        }
        self.sym[i]
    }
}

pub type Model256 = Model<259>;
type Model258 = Model<261>;
pub type Model2 = Model<5>;

fn o0(inp: &[u8], out_sz: usize) -> Option<Vec<u8>> {
    let m = if inp[0] != 0 { inp[0] as usize } else { 256 };
    let mut model = Box::new(Model256::new(m));
    let mut rc = Rc::new(&inp[1..]);
    let mut out = vec![0u8; out_sz];
    for o in out.iter_mut() {
        *o = model.decode(&mut rc) as u8;
    }
    if rc.err { None } else { Some(out) }
}

fn o1(inp: &[u8], out_sz: usize) -> Option<Vec<u8>> {
    let m = if inp[0] != 0 { inp[0] as usize } else { 256 };
    let mut models: Vec<Model256> = (0..256).map(|_| Model256::new(m)).collect();
    let mut rc = Rc::new(&inp[1..]);
    let mut out = vec![0u8; out_sz];
    let mut last = 0u8;
    for o in out.iter_mut() {
        *o = models[last as usize].decode(&mut rc) as u8;
        last = *o;
    }
    if rc.err { None } else { Some(out) }
}

const MAX_RUN: usize = 4;

/// arith_uncompress_O0_RLE / _O1_RLE: a literal, then run lengths in pieces of up to MAX_RUN-1.
fn rle(inp: &[u8], out_sz: usize, order1: bool) -> Option<Vec<u8>> {
    let m = if inp[0] != 0 { inp[0] as usize } else { 256 };
    let mut bytes: Vec<Model256> = (0..if order1 { 256 } else { 1 }).map(|_| Model256::new(m)).collect();
    let mut runs: Vec<Model258> = (0..258).map(|_| Model258::new(MAX_RUN)).collect();
    let mut rc = Rc::new(&inp[1..]);
    let mut out = vec![0u8; out_sz];
    let mut last = 0u8;
    let mut i = 0usize;
    while i < out_sz {
        let ctx = if order1 { last as usize } else { 0 };
        let c = bytes[ctx].decode(&mut rc) as u8;
        out[i] = c;
        last = c;
        let mut run = 0usize;
        let mut rctx = c as usize;
        loop {
            let r = runs[rctx].decode(&mut rc) as usize;
            if rctx == last as usize {
                rctx = 256;
            } else {
                rctx += usize::from(rctx < 257);
            }
            run += r;
            if !(r == MAX_RUN - 1 && run < out_sz) {
                break;
            }
        }
        while run > 0 && i + 1 < out_sz {
            run -= 1;
            i += 1;
            out[i] = last;
        }
        i += 1;
    }
    if rc.err { None } else { Some(out) }
}

const X_PACK: u8 = 0x80;
const X_RLE: u8 = 0x40;
const X_CAT: u8 = 0x20;
const X_NOSZ: u8 = 0x10;
const X_STRIPE: u8 = 0x08;
const X_EXT: u8 = 0x04;

/// arith_uncompress_to, with the output size unknown (or known, for NOSZ stripes).
pub fn arith_decode(inp: &[u8], known: Option<usize>) -> Option<Vec<u8>> {
    if inp.is_empty() {
        return None;
    }
    if inp[0] & X_STRIPE != 0 {
        let (ulen, parts, mut c) = stripe_parts(inp, known)?;
        let mut outs = Vec::with_capacity(parts.len());
        for &(cl, ul) in &parts {
            let o = arith_decode(&inp[c..], Some(ul))?;
            if o.len() != ul {
                return None;
            }
            outs.push(o);
            c += cl;
        }
        return Some(unstripe(&outs, ulen));
    }
    let flags = inp[0];
    let mut p = 1usize;
    let osz = if flags & X_NOSZ == 0 {
        let (v, k) = var_get_u32(&inp[p..]);
        p += k;
        if let Some(w) = known
            && w < v as usize
        {
            return None;
        }
        v as usize
    } else {
        known?
    };
    if osz >= i32::MAX as usize {
        return None;
    }
    let mut tmp1_size = osz;
    let mut pack = None;
    if flags & X_PACK != 0 {
        let (used, nsym, map) = unpack_meta(&inp[p..])?;
        p += used;
        let (v, k) = var_get_u32(&inp[p.min(inp.len())..]);
        p += k;
        if v as usize > tmp1_size {
            return None;
        }
        tmp1_size = v as usize;
        pack = Some((nsym, map));
    }
    let data = &inp[p.min(inp.len())..];
    let tmp1 = if !data.is_empty() {
        if flags & X_CAT != 0 {
            if tmp1_size > data.len() || tmp1_size > osz {
                return None;
            }
            data[..tmp1_size].to_vec()
        } else if flags & X_EXT != 0 {
            super::bz2::decompress(data, tmp1_size)?
        } else if flags & X_RLE != 0 {
            rle(data, tmp1_size, flags & 3 == 1)?
        } else if flags & 3 == 1 {
            o1(data, tmp1_size)?
        } else {
            o0(data, tmp1_size)?
        }
    } else {
        Vec::new()
    };
    match pack {
        // one symbol a byte: the bytes as they are (hts_unpack's memcpy), without a copy
        Some((1, _)) => Some(tmp1),
        Some((nsym, map)) => unpack(&tmp1, osz, nsym, &map),
        None => Some(tmp1),
    }
}
