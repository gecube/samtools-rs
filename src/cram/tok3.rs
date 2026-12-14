//! htscodecs tokenise_name3.c, the decoder (`tok3_decode_names`, `decode_name` and its token readers): CRAM 3.1's
//! read-name codec (method 8). Token streams are rANS Nx16 or arith blocks.

use super::arith::arith_decode;
use super::rans::{nx16_decode, var_get_u32};

const MAX_TOKENS: usize = 128;
const MAX_TBLOCKS: usize = MAX_TOKENS << 4;

const N_ALPHA: u8 = 1;
const N_CHAR: u8 = 2;
const N_DIGITS0: u8 = 3;
const N_DZLEN: u8 = 4;
const N_DUP: u8 = 5;
const N_DIGITS: u8 = 7;
const N_DDELTA: u8 = 8;
const N_DDELTA0: u8 = 9;
const N_MATCH: u8 = 10;
const N_NOP: u8 = 11;
const N_END: u8 = 12;

#[derive(Default, Clone)]
struct Desc {
    buf: Option<Vec<u8>>,
    l: usize,
}

impl Desc {
    fn a(&self) -> usize {
        self.buf.as_ref().map_or(0, |b| b.len())
    }
}

#[derive(Clone, Copy, Default)]
struct Tok {
    ty: u8,
    int: i64,
    str_: i64,
}

/// ctx->lc[i]: where the name starts in the output, its token count, and where its tokens start in `Ctx::toks`
/// (a duplicate shares those of the name it copies).
#[derive(Default, Clone, Copy)]
struct Last {
    name: usize,
    ntok: usize,
    tok: usize,
}

struct Ctx {
    desc: Vec<Desc>,
    lc: Vec<Last>,
    /// The tokens of every name decoded, each name's run ending at its N_END.
    toks: Vec<Tok>,
    counter: usize,
    max_tok: usize,
    max_names: usize,
}

impl Ctx {
    fn token_type(&mut self, ntok: usize) -> i32 {
        let d = &mut self.desc[ntok << 4];
        if d.l >= d.a() {
            return -1;
        }
        let v = d.buf.as_ref().unwrap()[d.l];
        d.l += 1;
        v as i32
    }

    fn token_int(&mut self, ntok: usize, ty: u8) -> Option<u32> {
        let d = &mut self.desc[(ntok << 4) | ty as usize];
        if d.l + 4 > d.a() {
            return None;
        }
        let b = d.buf.as_ref().unwrap();
        let v = u32::from_le_bytes([b[d.l], b[d.l + 1], b[d.l + 2], b[d.l + 3]]);
        d.l += 4;
        Some(v)
    }

    fn token_int1(&mut self, ntok: usize, ty: u8) -> Option<u32> {
        let d = &mut self.desc[(ntok << 4) | ty as usize];
        if d.l >= d.a() {
            return None;
        }
        let v = d.buf.as_ref().unwrap()[d.l];
        d.l += 1;
        Some(v as u32)
    }
}

/// append_uint32_fixed: exactly l digits (the first may run past '9' when the value does not fit, as in C).
fn put_fixed(out: &mut Vec<u8>, mut i: u32, l: u32) {
    if l > 9 {
        // The C writes nothing for these and still counts them: leave zeros in their place.
        out.extend(std::iter::repeat_n(0u8, l as usize));
        return;
    }
    let mut p = 10u32.pow(l.saturating_sub(1));
    for _ in 0..l {
        out.push((i / p) as u8 + b'0');
        i %= p;
        p /= 10;
    }
}

/// append_uint32_var: decimal without leading zeros, and nothing at all for 0.
fn put_var(out: &mut Vec<u8>, mut i: u32) {
    let mut d = [0u8; 10];
    let mut p = 10;
    while i != 0 {
        p -= 1;
        d[p] = b'0' + (i % 10) as u8;
        i /= 10;
    }
    out.extend_from_slice(&d[p..]);
}

/// decode_name: one name appended to out (NUL-terminated); Ok(len incl. NUL), Ok(0) at the end, Err on failure.
/// `cur` holds the tokens of the name being decoded (the C mallocs MAX_TOKENS of them per name; here entries are
/// cleared as they are reached, so what a token leaves unset reads as zero).
fn decode_name(ctx: &mut Ctx, out: &mut Vec<u8>, name_len: usize, cur: &mut [Tok; MAX_TOKENS]) -> Result<usize, ()> {
    let t0 = ctx.token_type(0);
    let cnum = ctx.counter;
    ctx.counter += 1;
    if cnum >= ctx.max_names {
        return Err(());
    }
    if t0 < 0 || t0 as usize >= ctx.max_tok * 16 {
        return Ok(0);
    }
    let dist = ctx.token_int(0, t0 as u8).ok_or(())? as usize;
    if dist > cnum {
        return Err(());
    }
    let pnum = cnum - dist;
    let start = out.len();
    if t0 as u8 == N_DUP {
        if pnum == cnum {
            return Err(());
        }
        let pn = ctx.lc[pnum].name;
        let plen = out[pn..].iter().position(|&c| c == 0).unwrap_or(out.len() - pn);
        if plen + 1 >= name_len {
            return Err(());
        }
        out.extend_from_within(pn..pn + plen);
        out.push(0);
        let prev = ctx.lc[pnum];
        ctx.lc[cnum] = Last { name: start, ntok: prev.ntok, tok: prev.tok };
        return Ok(plen + 1);
    }
    decode_tokens(ctx, out, name_len, cnum, pnum, start, cur)
}

/// The tokens of a name that is not a duplicate (decode_name's loop).
fn decode_tokens(ctx: &mut Ctx, out: &mut Vec<u8>, name_len: usize, cnum: usize, pnum: usize, start: usize, toks: &mut [Tok; MAX_TOKENS]) -> Result<usize, ()> {
    toks[0] = Tok::default();
    let mut len = 0usize;
    let mut ntok = 1;
    while ntok < MAX_TOKENS && ntok < ctx.max_tok {
        let tok = ctx.token_type(ntok);
        ctx.lc[cnum].ntok = 0;
        toks[ntok] = Tok::default();
        let prev_ok = |ctx: &Ctx| ntok < ctx.lc[pnum].ntok;
        let ptok = |ctx: &Ctx| ctx.toks[ctx.lc[pnum].tok + ntok];
        match tok {
            t if t == N_CHAR as i32 => {
                if len + 1 >= name_len {
                    return Err(());
                }
                let c = ctx.token_int1(ntok, N_CHAR).ok_or(())? as u8;
                out.push(c);
                toks[ntok] = Tok { ty: N_CHAR, int: c as i8 as i64, str_: 0 };
                len += 1;
            }
            t if t == N_ALPHA as i32 => {
                // decode_token_alpha: up to and including a NUL, at most name_len - len bytes
                let max_len = name_len.saturating_sub(len);
                let d = &mut ctx.desc[(ntok << 4) | N_ALPHA as usize];
                if d.l >= d.a() {
                    return Err(());
                }
                let a = d.a();
                let b = d.buf.as_ref().unwrap();
                let mut n = 0usize;
                loop {
                    let c = b[d.l];
                    d.l += 1;
                    out.push(c);
                    n += 1;
                    if !(c != 0 && n < max_len && d.l < a) {
                        break;
                    }
                }
                let len2 = n - 1;
                // The NUL (if any) is overwritten by what follows.
                out.truncate(start + len + len2);
                toks[ntok] = Tok { ty: N_ALPHA, int: len2 as i64, str_: len as i64 };
                len += len2;
            }
            t if t == N_DIGITS0 as i32 => {
                let vl = ctx.token_int1(ntok, N_DZLEN).ok_or(())?;
                let v = ctx.token_int(ntok, N_DIGITS0).ok_or(())?;
                if len + 20 + vl as usize >= name_len {
                    return Err(());
                }
                put_fixed(out, v, vl);
                len += vl as usize;
                toks[ntok] = Tok { ty: N_DIGITS0, int: v as i64, str_: vl as i64 };
            }
            t if t == N_DDELTA0 as i32 => {
                if !prev_ok(ctx) {
                    return Err(());
                }
                let d = ctx.token_int1(ntok, N_DDELTA0).ok_or(())?;
                let pt = ptok(ctx);
                let v = d.wrapping_add(pt.int as u32);
                if len + pt.str_ as usize + 1 >= name_len {
                    return Err(());
                }
                put_fixed(out, v, pt.str_ as u32);
                len += pt.str_ as usize;
                toks[ntok] = Tok { ty: N_DIGITS0, int: v as i64, str_: pt.str_ };
            }
            t if t == N_DIGITS as i32 => {
                let v = ctx.token_int(ntok, N_DIGITS).ok_or(())?;
                if len + 20 >= name_len {
                    return Err(());
                }
                let b = out.len();
                put_var(out, v);
                len += out.len() - b;
                toks[ntok] = Tok { ty: N_DIGITS, int: v as i64, str_: 0 };
            }
            t if t == N_DDELTA as i32 => {
                if !prev_ok(ctx) {
                    return Err(());
                }
                let d = ctx.token_int1(ntok, N_DDELTA).ok_or(())?;
                let v = d.wrapping_add(ptok(ctx).int as u32);
                if len + 20 >= name_len {
                    return Err(());
                }
                let b = out.len();
                put_var(out, v);
                len += out.len() - b;
                toks[ntok] = Tok { ty: N_DIGITS, int: v as i64, str_: 0 };
            }
            t if t == N_NOP as i32 => {
                toks[ntok] = Tok { ty: N_NOP, ..toks[ntok] };
            }
            t if t == N_MATCH as i32 => {
                if !prev_ok(ctx) {
                    return Err(());
                }
                let pt = ptok(ctx);
                match pt.ty {
                    N_CHAR => {
                        if len + 1 >= name_len {
                            return Err(());
                        }
                        out.push(pt.int as u8);
                        len += 1;
                        toks[ntok] = Tok { ty: N_CHAR, int: pt.int, str_: toks[ntok].str_ };
                    }
                    N_ALPHA => {
                        if pt.int < 0 || len + pt.int as usize >= name_len {
                            return Err(());
                        }
                        let src = ctx.lc[pnum].name + pt.str_ as usize;
                        out.extend_from_within(src..src + pt.int as usize);
                        toks[ntok] = Tok { ty: N_ALPHA, int: pt.int, str_: len as i64 };
                        len += pt.int as usize;
                    }
                    N_DIGITS => {
                        if len + 20 >= name_len {
                            return Err(());
                        }
                        let b = out.len();
                        put_var(out, pt.int as u32);
                        len += out.len() - b;
                        toks[ntok] = Tok { ty: N_DIGITS, int: pt.int, str_: toks[ntok].str_ };
                    }
                    N_DIGITS0 => {
                        if len + pt.str_ as usize >= name_len {
                            return Err(());
                        }
                        put_fixed(out, pt.int as u32, pt.str_ as u32);
                        len += pt.str_ as usize;
                        toks[ntok] = Tok { ty: N_DIGITS0, int: pt.int, str_: pt.str_ };
                    }
                    _ => return Err(()),
                }
            }
            _ => {
                // N_END, or an elided one
                if len + 1 >= name_len {
                    return Err(());
                }
                out.push(0);
                len += 1;
                toks[ntok].ty = N_END;
                let tok = ctx.toks.len();
                ctx.toks.extend_from_slice(&toks[..ntok + 1]);
                ctx.lc[cnum] = Last { name: start, ntok, tok };
                return Ok(len);
            }
        }
        ntok += 1;
    }
    Err(())
}

/// tok3_decode_names: the NUL-separated names.
pub fn tok3_decode(inp: &[u8]) -> Option<Vec<u8>> {
    if inp.len() < 9 {
        return None;
    }
    let ulen = u32::from_le_bytes([inp[0], inp[1], inp[2], inp[3]]) as usize;
    if ulen >= i32::MAX as usize - 1024 {
        return None;
    }
    let nreads = u32::from_le_bytes([inp[4], inp[5], inp[6], inp[7]]) as usize;
    let use_arith = inp[8] != 0;
    if nreads == 0 || nreads as f64 > 1e7 {
        return None;
    }
    let mut ctx = Ctx {
        desc: vec![Desc::default(); MAX_TBLOCKS],
        lc: vec![Last::default(); nreads + 1],
        toks: Vec::new(),
        counter: 0,
        max_tok: 1,
        max_names: nreads + 1,
    };
    let mut o = 9usize;
    let mut tnum: i64 = -1;
    let sz = inp.len();
    let type_stream = |ttype: u8| -> Vec<u8> {
        let mut b = vec![N_MATCH; nreads];
        b[0] = ttype & 15;
        b
    };
    while o < sz {
        let ttype = inp[o];
        o += 1;
        if ttype & 64 != 0 {
            if o + 2 > sz {
                return None;
            }
            let j = ((inp[o] as usize) << 4) + inp[o + 1] as usize;
            o += 2;
            if ttype & 128 != 0 {
                tnum += 1;
                if tnum as usize >= MAX_TOKENS {
                    return None;
                }
                ctx.max_tok = tnum as usize + 1;
                for d in &mut ctx.desc[(tnum as usize) << 4..((tnum as usize) << 4) + 16] {
                    *d = Desc::default();
                }
            }
            if ttype & 15 != 0 && ttype & 128 != 0 {
                ctx.desc[(tnum as usize) << 4] = Desc { buf: Some(type_stream(ttype)), l: 0 };
            }
            if tnum < 0 {
                return None;
            }
            let i = ((tnum as usize) << 4) | (ttype & 15) as usize;
            if j >= i || ctx.desc[j].buf.is_none() {
                return None;
            }
            ctx.desc[i] = Desc { buf: ctx.desc[j].buf.clone(), l: 0 };
            continue;
        }
        if ttype & 128 != 0 {
            tnum += 1;
            if tnum as usize >= MAX_TOKENS {
                return None;
            }
            ctx.max_tok = tnum as usize + 1;
            for d in &mut ctx.desc[(tnum as usize) << 4..((tnum as usize) << 4) + 16] {
                *d = Desc::default();
            }
        }
        if ttype & 15 != 0 && ttype & 128 != 0 {
            if tnum < 0 {
                return None;
            }
            ctx.desc[(tnum as usize) << 4] = Desc { buf: Some(type_stream(ttype)), l: 0 };
        }
        // uncompressed_size: the stream's own size field, after the clen varint and its flags byte
        let (clen, nb) = var_get_u32(&inp[o..]);
        let (u, _) = var_get_u32(&inp[(o + nb + 1).min(sz)..]);
        let ulen_i = u as usize;
        if tnum < 0 {
            return None;
        }
        let i = ((tnum as usize) << 4) | (ttype & 15) as usize;
        if i >= MAX_TBLOCKS {
            return None;
        }
        let data = &inp[o + nb..];
        let dec = if use_arith { arith_decode(data, Some(ulen_i))? } else { nx16_decode(data, Some(ulen_i))? };
        if dec.len() != ulen_i {
            return None;
        }
        ctx.desc[i] = Desc { buf: Some(dec), l: 0 };
        o += clen as usize + nb;
    }
    let mut out = Vec::with_capacity(ulen + 1024);
    let mut room = ulen + 1024;
    let mut cur = [Tok::default(); MAX_TOKENS];
    ctx.toks.reserve(nreads * 8);
    loop {
        match decode_name(&mut ctx, &mut out, room, &mut cur) {
            Ok(0) => break,
            Ok(n) => room -= n,
            Err(()) => return None,
        }
    }
    Some(out)
}
