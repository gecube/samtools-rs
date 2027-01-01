//! The name tokeniser encoder, byte for byte as htscodecs 1.25's tokenise_name3.c `tok3_encode_names` writes it:
//! the prefix trie that picks the name to compare against, the per-token ALPHA / CHAR / DIGITS / DIGITS0 / DELTA /
//! MATCH / DUP choices, the dropped all-MATCH type streams, the per-stream brute force over the level's rANS Nx16
//! (or adaptive arithmetic) methods, and the de-duplication of identical compressed streams.

use super::rans_enc::{hts_pack, nx16_encode_cap, put_u32};

const MAX_TOKENS: usize = 128;
const MAX_TBLOCKS: usize = MAX_TOKENS << 4;

const N_TYPE: u8 = 0;
const N_ALPHA: u8 = 1;
const N_CHAR: u8 = 2;
const N_DIGITS0: u8 = 3;
const N_DZLEN: u8 = 4;
const N_DUP: u8 = 5;
const N_DIFF: u8 = 6;
const N_DIGITS: u8 = 7;
const N_DDELTA: u8 = 8;
const N_DDELTA0: u8 = 9;
const N_MATCH: u8 = 10;
const N_END: u8 = 12;

/// last_context_tok.
#[derive(Clone, Copy, Default)]
struct Tok {
    ty: u8,
    int: i32,
    str_: i32,
}

/// Trie node; children are a sibling list as in the C (`n` is the last name seen through this node).
#[derive(Clone, Copy)]
struct Node {
    next: u32,
    sibling: u32,
    n: i32,
    c: u8,
}

const NIL: u32 = u32::MAX;

struct Ctx<'a> {
    blk: &'a [u8],
    /// Per name: (start in blk, len, ntok, offset of its tokens in `toks`).
    lc: Vec<(u32, u32, u32, u32)>,
    toks: Vec<Tok>,
    trie: Vec<Node>,
    desc: Vec<Vec<u8>>,
    dcount: [i32; MAX_TOKENS],
    icount: [i32; MAX_TOKENS],
    max_tok: usize,
}

impl<'a> Ctx<'a> {
    #[inline]
    fn ttype(&mut self, ntok: usize, t: u8) {
        self.desc[ntok << 4].push(t);
    }
    #[inline]
    fn int(&mut self, ntok: usize, t: u8, v: u32) {
        self.ttype(ntok, t);
        self.desc[(ntok << 4) | t as usize].extend_from_slice(&v.to_le_bytes());
    }
    #[inline]
    fn int1(&mut self, ntok: usize, t: u8, v: u32) {
        self.ttype(ntok, t);
        self.desc[(ntok << 4) | t as usize].push(v as u8);
    }
    #[inline]
    fn alpha(&mut self, ntok: usize, s: &[u8]) {
        self.ttype(ntok, N_ALPHA);
        let d = &mut self.desc[(ntok << 4) | N_ALPHA as usize];
        d.extend_from_slice(s);
        d.push(0);
    }
    #[inline]
    fn chr(&mut self, ntok: usize, c: u8) {
        self.ttype(ntok, N_CHAR);
        self.desc[(ntok << 4) | N_CHAR as usize].push(c);
    }

    fn build_trie(&mut self, name: &[u8], n: i32) {
        let mut t = 0usize;
        for &c in name {
            let c = c & 127;
            let mut x = self.trie[t].next;
            let mut l = NIL;
            while x != NIL && self.trie[x as usize].c != c {
                l = x;
                x = self.trie[x as usize].sibling;
            }
            if x == NIL {
                x = self.trie.len() as u32;
                self.trie.push(Node { next: NIL, sibling: NIL, n, c });
                if l == NIL {
                    self.trie[t].next = x;
                } else {
                    self.trie[l as usize].sibling = x;
                }
            }
            t = x as usize;
        }
    }

    /// search_trie: (pnum or -1, exact, is_fixed, fixed_len).
    fn search_trie(&mut self, name: &[u8], n: i32) -> (i32, bool, bool, usize) {
        let len = name.len();
        let at = |k: usize| if k < len { name[k] } else { 0 };
        let (mut fixed_len, is_fixed);
        let prefix_len: usize;
        let (d0, l) = if at(0) == b'@' { (1usize, len.wrapping_sub(1)) } else { (0, len) };
        let d = |k: usize| at(d0 + k);
        let f = if at(0) == b'>' { 1 } else { 0 };
        let xd = |k: usize| d(f + k).is_ascii_hexdigit();
        fixed_len = 0;
        if l > 70 && l != usize::MAX && d(f) == b'm' && d(7) == b'_' && d(f + 14) == b'_' && d(f + 61) == b'/' {
            prefix_len = 60;
            is_fixed = false;
        } else if l == 17 && d(f + 5) == b':' && d(f + 11) == b':' {
            prefix_len = 6;
            fixed_len = 6;
            is_fixed = true;
        } else if l >= 36
            && l != usize::MAX
            && d(f + 8) == b'-'
            && d(f + 13) == b'-'
            && d(f + 18) == b'-'
            && d(f + 23) == b'-'
            && xd(0)
            && xd(7)
            && xd(9)
            && xd(12)
            && xd(14)
            && xd(17)
            && xd(19)
            && xd(22)
            && xd(24)
            && xd(35)
        {
            prefix_len = 36;
            fixed_len = 36;
            is_fixed = true;
        } else {
            let mut i = 0;
            while i < len && name[i] > b' ' {
                i += 1;
            }
            let mut colons = 0;
            while i > 0 && colons < 4 {
                i -= 1;
                if name[i] == b':' {
                    colons += 1;
                }
            }
            if colons == 4 {
                fixed_len = i + 1;
                prefix_len = i + 1;
                is_fixed = true;
            } else {
                prefix_len = usize::MAX;
                is_fixed = false;
            }
        }

        let (mut from, mut p3, mut from_punct) = (-1i32, -1i32, -1i32);
        let mut t = 0usize;
        for (k, &c) in name.iter().enumerate() {
            let c = c & 127;
            let mut x = self.trie[t].next;
            while self.trie[x as usize].c != c {
                x = self.trie[x as usize].sibling;
            }
            t = x as usize;
            let tn = self.trie[t].n;
            from = tn;
            if (c.is_ascii_punctuation() || c == b' ') && tn != n {
                from_punct = tn;
            }
            if k + 1 == prefix_len {
                p3 = tn;
            }
            self.trie[t].n = n;
        }
        let exact = n != from && len > 0;
        (if exact { from } else if p3 != -1 { p3 } else { from_punct }, exact, is_fixed, fixed_len)
    }

    fn grow(&mut self, ntok: usize) -> Option<()> {
        if ntok >= self.max_tok {
            if self.max_tok >= MAX_TOKENS {
                return None;
            }
            self.dcount[self.max_tok] = 0;
            self.icount[self.max_tok] = 0;
            self.max_tok = ntok + 1;
        }
        Some(())
    }

    /// encode_name (mode 1). `start..start+len` is the name in blk.
    fn encode_name(&mut self, start: usize, len: usize, cur: &mut [Tok; MAX_TOKENS]) -> Option<()> {
        let blk = self.blk;
        let name = &blk[start..start + len];
        let cnum = self.lc.len() as i32;
        let (mut pnum, exact, mut is_fixed, fixed_len) = self.search_trie(name, cnum);
        if pnum < 0 {
            pnum = if cnum > 0 { cnum - 1 } else { 0 };
        }
        let (p_start, p_len, p_ntok, p_tok) =
            if pnum < cnum { self.lc[pnum as usize] } else { (start as u32, len as u32, 0, 0) };

        if exact && len == p_len as usize {
            self.int(0, N_DUP, (cnum - pnum) as u32);
            self.lc.push((start as u32, len as u32, p_ntok, p_tok));
            return Some(());
        }
        self.int(0, N_DIFF, (cnum - pnum) as u32);
        let prev = pnum < cnum;
        let p_name = &blk[p_start as usize..(p_start + p_len) as usize];
        let ptok = |toks: &Vec<Tok>, ntok: usize| -> Option<Tok> {
            if prev && ntok < p_ntok as usize { Some(toks[p_tok as usize + ntok]) } else { None }
        };
        let mut ntok = 1usize;
        let mut i;
        if fixed_len == 36 {
            if 37 >= self.max_tok {
                loop {
                    let m = self.max_tok;
                    self.dcount[m] = 0;
                    self.icount[m] = 0;
                    self.max_tok += 1;
                    if m >= 37 {
                        break;
                    }
                }
            }
            for k in 0..36 {
                self.chr(ntok, name[k]);
                cur[ntok] = Tok { ty: N_CHAR, int: name[k] as i32, str_: 0 };
                ntok += 1;
            }
            is_fixed = false;
            i = 36;
        } else if is_fixed {
            if ntok >= self.max_tok {
                self.dcount[self.max_tok] = 0;
                self.icount[self.max_tok] = 0;
                self.max_tok = ntok + 1;
            }
            match ptok(&self.toks, ntok) {
                Some(t) if t.ty == N_ALPHA => {
                    if t.int as usize == fixed_len && name[..fixed_len] == p_name[..fixed_len.min(p_name.len())] {
                        self.ttype(ntok, N_MATCH);
                    } else {
                        self.alpha(ntok, &name[..fixed_len]);
                    }
                }
                _ => self.alpha(ntok, &name[..fixed_len]),
            }
            cur[ntok] = Tok { ty: N_ALPHA, int: fixed_len as i32, str_: 0 };
            ntok += 1;
            i = fixed_len;
        } else {
            i = 0;
        }
        let _ = is_fixed;

        while i < len {
            self.grow(ntok)?;
            let c = name[i];
            let mut handled = false;
            if c.is_ascii_alphabetic() {
                let mut s = i + 1;
                while s < len && (name[s].is_ascii_alphabetic() || name[s].is_ascii_punctuation()) {
                    s += 1;
                }
                if s - i != 1 {
                    let w = &name[i..s];
                    match ptok(&self.toks, ntok) {
                        Some(t) if t.ty == N_ALPHA => {
                            let ps = t.str_ as usize;
                            if (s - i) as i32 == t.int && p_name.get(ps..ps + (s - i)) == Some(w) {
                                self.ttype(ntok, N_MATCH);
                            } else {
                                self.alpha(ntok, w);
                            }
                        }
                        _ => self.alpha(ntok, w),
                    }
                    cur[ntok] = Tok { ty: N_ALPHA, int: (s - i) as i32, str_: i as i32 };
                    i = s - 1;
                    handled = true;
                }
            } else if c.is_ascii_digit() {
                let mut s = i;
                let mut v = 0u32;
                while s < len && name[s].is_ascii_digit() && s - i < 9 {
                    v = v * 10 + (name[s] - b'0') as u32;
                    s += 1;
                }
                let pt = ptok(&self.toks, ntok);
                let dig0 = c == b'0' || matches!(pt, Some(t) if t.ty == N_DIGITS0 && t.str_ == (s - i) as i32);
                if dig0 {
                    match pt {
                        Some(t) if t.ty == N_DIGITS0 => {
                            let d = v.wrapping_sub(t.int as u32) as i32;
                            if d == 0 && t.str_ == (s - i) as i32 {
                                self.ttype(ntok, N_MATCH);
                            } else if (0..256).contains(&d) && t.str_ == (s - i) as i32 {
                                self.int1(ntok, N_DDELTA0, d as u32);
                            } else {
                                self.desc[(ntok << 4) | N_DZLEN as usize].push((s - i) as u8);
                                self.int(ntok, N_DIGITS0, v);
                            }
                        }
                        _ => {
                            self.desc[(ntok << 4) | N_DZLEN as usize].push((s - i) as u8);
                            self.int(ntok, N_DIGITS0, v);
                        }
                    }
                    cur[ntok] = Tok { ty: N_DIGITS0, int: v as i32, str_: (s - i) as i32 };
                } else {
                    match pt {
                        Some(t) if t.ty == N_DIGITS => {
                            let d = v.wrapping_sub(t.int as u32) as i32;
                            if d == 0 {
                                self.ttype(ntok, N_MATCH);
                            } else if (0..256).contains(&d) && 5 + self.dcount[ntok] > self.icount[ntok] {
                                self.int1(ntok, N_DDELTA, d as u32);
                                self.dcount[ntok] += 1;
                            } else {
                                self.int(ntok, N_DIGITS, v);
                                self.icount[ntok] += 1;
                            }
                        }
                        _ => self.int(ntok, N_DIGITS, v),
                    }
                    // token_str is left as it was (uninitialised in the C, never read for DIGITS).
                    cur[ntok] = Tok { ty: N_DIGITS, int: v as i32, str_: cur[ntok].str_ };
                }
                i = s - 1;
                handled = true;
            }
            if !handled {
                match ptok(&self.toks, ntok) {
                    Some(t) if t.ty == N_CHAR => {
                        if c as i32 == t.int {
                            self.ttype(ntok, N_MATCH);
                        } else {
                            self.chr(ntok, c);
                        }
                    }
                    _ => self.chr(ntok, c),
                }
                cur[ntok] = Tok { ty: N_CHAR, int: c as i32, str_: cur[ntok].str_ };
            }
            ntok += 1;
            i += 1;
        }
        self.grow(ntok)?;
        self.ttype(ntok, N_END);
        let off = self.toks.len() as u32;
        self.toks.extend_from_slice(&cur[..ntok]);
        self.lc.push((start as u32, len as u32, ntok as u32, off));
        Some(())
    }
}

/// compress()'s R[level][type] method lists (tokenise_name3.c).
const R: [[&[u32]; 13]; 5] = [
    [&[128], &[129], &[0], &[8], &[0], &[8], &[8], &[8], &[0], &[128], &[0], &[0], &[0]],
    [&[192, 0], &[129, 1], &[0], &[128 + 8, 0], &[0], &[192 + 8], &[128 + 8], &[192 + 8], &[0], &[128], &[0], &[0], &[0]],
    [&[192, 0], &[1, 128, 0, 129], &[0], &[200, 0], &[0], &[200], &[192, 200], &[132, 201], &[0], &[128], &[0], &[0], &[0]],
    [&[193, 0, 1], &[128, 1, 128, 0, 129], &[1, 0], &[200, 0], &[0], &[201], &[192, 200], &[132, 201], &[0], &[128], &[0], &[0], &[0]],
    [
        &[192, 0, 1, 65, 193, 132],
        &[132, 1, 0, 129],
        &[1, 0, 192],
        &[201, 0, 192, 64],
        &[0, 128, 1],
        &[201],
        &[192, 201, 65],
        &[132, 201, 1, 192, 129, 193],
        &[1, 0, 192],
        &[192, 1, 0],
        &[0],
        &[0],
        &[0],
    ],
];

/// compress(): the smallest of the level's methods for this token type, as varint(len) + stream.
fn compress(inp: &[u8], ty: usize, level: i32, use_arith: bool, cap: u64) -> Option<Vec<u8>> {
    let level = ((level - 1) / 2).clamp(0, 4) as usize;
    let mut best: Option<Vec<u8>> = None;
    for (k, &m0) in R[level][ty].iter().enumerate() {
        let mut m = m0;
        if use_arith && level == 1 && ty == N_DIGITS as usize && k == 0 {
            m = 201;
        }
        if !use_arith && m & 4 != 0 {
            m &= !4;
        }
        if inp.len() % 4 != 0 && m & 8 != 0 {
            continue;
        }
        let olen = (cap as u32).wrapping_sub(6);
        let data = if use_arith {
            arith_compress_to(inp, m, olen)?
        } else {
            nx16_encode_cap(inp, m, olen)?
        };
        let mut out = Vec::with_capacity(data.len() + 5);
        put_u32(&mut out, data.len() as u32);
        out.extend_from_slice(&data);
        if best.as_ref().is_none_or(|b| b.len() > out.len()) {
            best = Some(out);
        }
    }
    best
}

/// arith_compress_bound(size, 1).
fn arith_bound1(size: usize) -> u32 {
    (1.05 * size as f64 + (257 * 257 * 3 + 4 + 257 * 3 + 4) as f64 + 5.0) as u32
}

/// tokenise_name3.c tok3_encode_names(names, len, level, use_arith, &out_len, NULL): names separated (and
/// terminated) by '\0' or '\n', printable ASCII; a trailing unterminated name is left out as in the C. None where the
/// C returns NULL (no names, other bytes, more than 128 tokens in a name, over 10 million names).
pub fn tok3_encode(names: &[u8], level: i32, use_arith: bool) -> Option<Vec<u8>> {
    let len = names.len();
    // The C compares `char`s, which are signed on arm64 and x86-64 Linux alike for these tests: bytes >= 0x80
    // count as separators here and are refused below.
    let sep = |c: u8| (c as i8) <= b'\n' as i8;
    let nreads = names.iter().filter(|&&c| sep(c)).count();
    if nreads == 0 || nreads as f64 > 1e7 {
        return None;
    }
    let mut ctx = Ctx {
        blk: names,
        lc: Vec::with_capacity(nreads),
        toks: Vec::with_capacity(nreads * 16),
        trie: Vec::with_capacity(1024 + len / 4),
        desc: vec![Vec::new(); MAX_TBLOCKS],
        dcount: [0; MAX_TOKENS],
        icount: [0; MAX_TOKENS],
        max_tok: 1,
    };
    ctx.trie.push(Node { next: NIL, sibling: NIL, n: 0, c: 0 });

    let mut last_start = 0usize;
    let mut ctr = 0i32;
    let mut i = 0usize;
    while i < len {
        let j = i;
        while i < len && !sep(names[i]) {
            i += 1;
        }
        if i >= len {
            break;
        }
        last_start = i + 1;
        ctx.build_trie(&names[j..i], ctr);
        ctr += 1;
        i += 1;
    }

    let mut cur = [Tok::default(); MAX_TOKENS];
    let mut i = 0usize;
    while i < len {
        let j = i;
        while i < len && (names[i] as i8) >= b' ' as i8 {
            i += 1;
        }
        if i >= len {
            break;
        }
        if names[i] != 0 && names[i] != b'\n' {
            return None;
        }
        ctx.encode_name(j, i - j, &mut cur)?;
        i += 1;
    }

    let max_tok = ctx.max_tok;
    let desc = &mut ctx.desc;
    // Drop N_TYPE blocks that are all MATCH after the first, when the token has other data.
    for t in (0..max_tok * 16).step_by(16) {
        let b = &desc[t];
        if b.is_empty() {
            continue;
        }
        if b[1..].iter().all(|&x| x == N_MATCH) && (1..16).any(|k| !desc[t + k].is_empty()) {
            desc[t] = Vec::new();
        }
    }

    let mut out = Vec::with_capacity(len / 4 + 64);
    out.extend_from_slice(&(last_start as u32).to_le_bytes());
    out.extend_from_slice(&(nreads as u32).to_le_bytes());
    out.push(use_arith as u8);
    let mut comp: Vec<Option<Vec<u8>>> = vec![None; max_tok * 16];
    let mut last_tnum = -1i32;
    for t in 0..max_tok * 16 {
        if desc[t].is_empty() {
            continue;
        }
        let cap = (1.5 * arith_bound1(desc[t].len()) as f64) as u64;
        let c = compress(&desc[t], t & 15, level, use_arith, cap)?;
        let dup = (0..t).find(|&j| matches!(&comp[j], Some(b) if c.len() > 4 && b.len() == c.len() && *b == c));
        let mut ttype8 = (t & 15) as u8;
        if (t >> 4) as i32 != last_tnum {
            ttype8 |= 128;
            last_tnum = (t >> 4) as i32;
        }
        if let Some(j) = dup {
            out.push(ttype8 | 64);
            out.push((j >> 4) as u8);
            out.push((j & 15) as u8);
        } else {
            out.push(ttype8);
            out.extend_from_slice(&c);
        }
        comp[t] = Some(c);
    }
    let _ = N_TYPE;
    Some(out)
}

// ------------------------------------------------------------------------------------------ arith_dynamic.c encoder

const TOP: u32 = 1 << 24;
const THRES: u32 = 255 * TOP;
const MAX_FREQ: u32 = (1 << 16) - 17;
const STEP: u16 = 16;

/// c_range_coder.h encoder (RC_SetOutputEnd'd: `cap` bytes from the start of `out`, which may hold a header).
struct RcEnc {
    low: u32,
    range: u32,
    ff_num: u32,
    cache: u32,
    carry: u32,
    out: Vec<u8>,
    cap: usize,
    err: bool,
}

impl RcEnc {
    fn new(out: Vec<u8>, cap: usize) -> RcEnc {
        RcEnc { low: 0, range: 0xFFFF_FFFF, ff_num: 0, cache: 0, carry: 0, out, cap, err: false }
    }
    #[inline]
    fn shift_low(&mut self) {
        if self.low < THRES || self.carry != 0 {
            if self.ff_num as usize >= self.cap.saturating_sub(self.out.len()) {
                self.err = true;
                return;
            }
            self.out.push((self.cache + self.carry) as u8);
            while self.ff_num > 0 {
                self.out.push(self.carry.wrapping_sub(1) as u8);
                self.ff_num -= 1;
            }
            self.cache = self.low >> 24;
            self.carry = 0;
        } else {
            self.ff_num += 1;
        }
        self.low <<= 8;
    }
    #[inline]
    fn encode(&mut self, cum: u32, freq: u32, tot: u32) {
        let tmp = self.low;
        self.range /= tot;
        self.low = self.low.wrapping_add(cum.wrapping_mul(self.range));
        self.range = self.range.wrapping_mul(freq);
        self.carry += (self.low < tmp) as u32;
        while self.range < TOP {
            self.range <<= 8;
            self.shift_low();
        }
    }
    fn finish(mut self) -> Option<Vec<u8>> {
        for _ in 0..5 {
            self.shift_low();
        }
        if self.err { None } else { Some(self.out) }
    }
}

/// c_simple_model.h for NSYM = M - 3: [0] sentinel, [1..=NSYM] symbols, [NSYM+1] zero terminator, [NSYM+2] terminal.
#[derive(Clone)]
struct EncModel<const M: usize> {
    tot: u32,
    freq: [u16; M],
    sym: [u16; M],
}

impl<const M: usize> EncModel<M> {
    fn new(max_sym: usize) -> Self {
        let n = M - 3;
        let mut m = EncModel { tot: max_sym as u32, freq: [0; M], sym: [0; M] };
        m.freq[0] = MAX_FREQ as u16;
        for i in 0..n {
            m.sym[i + 1] = i as u16;
            m.freq[i + 1] = u16::from(i < max_sym);
        }
        m.freq[n + 2] = MAX_FREQ as u16;
        m
    }
    #[inline]
    fn encode(&mut self, rc: &mut RcEnc, sym: u16) {
        let mut i = 1usize;
        let mut acc = 0u32;
        while self.sym[i] != sym {
            acc += self.freq[i] as u32;
            i += 1;
        }
        rc.encode(acc, self.freq[i] as u32, self.tot);
        self.freq[i] += STEP;
        self.tot += STEP as u32;
        if self.tot > MAX_FREQ {
            self.tot = 0;
            let mut k = 1;
            while self.freq[k] != 0 {
                self.freq[k] -= self.freq[k] >> 1;
                self.tot += self.freq[k] as u32;
                k += 1;
            }
        }
        if self.freq[i] > self.freq[i - 1] {
            self.freq.swap(i, i - 1);
            self.sym.swap(i, i - 1);
        }
    }
}

type Model256 = EncModel<259>;
type Model258 = EncModel<261>;
const MAX_RUN: usize = 4;

fn arith_bound(size: u32, order: u32) -> u32 {
    let mut n = (order >> 8) & 0xff;
    if n == 0 {
        n = 4;
    }
    let mut sz = if order == 0 {
        1.05 * size as f64 + (257 * 3 + 4) as f64
    } else {
        1.05 * size as f64 + (257 * 257 * 3 + 4 + 257 * 3 + 4) as f64
    };
    sz += 5.0;
    sz += if order & 0x80 != 0 { 1.0 } else { 0.0 };
    sz += if order & 0x40 != 0 { (1 + 257 * 3 + 4) as f64 } else { 0.0 };
    sz += if order & 0x08 != 0 { (7 + 5 * n) as f64 } else { 0.0 };
    sz as u32
}

/// arith_compress_O0 / O1 / O0_RLE / O1_RLE into a buffer of `cap` bytes.
fn arith_enc(inp: &[u8], o1: bool, rle: bool, cap: u32) -> Option<Vec<u8>> {
    if arith_bound(inp.len() as u32, 0) - 5 > cap {
        return None;
    }
    let m = inp.iter().copied().max().map_or(0, |v| v as usize) + 1;
    let mut rc = RcEnc::new(vec![m as u8], cap as usize);
    let nb = if o1 { 256 } else { 1 };
    let mut bm = vec![Model256::new(m); nb];
    if !rle {
        let mut last = 0usize;
        for &c in inp {
            bm[if o1 { last } else { 0 }].encode(&mut rc, c as u16);
            last = c as usize;
        }
    } else {
        let mut rm = vec![Model258::new(MAX_RUN); 258];
        let mut last = 0usize;
        let mut i = 0;
        while i < inp.len() {
            bm[if o1 { last } else { 0 }].encode(&mut rc, inp[i] as u16);
            let mut run = 0usize;
            last = inp[i] as usize;
            i += 1;
            while i < inp.len() && inp[i] as usize == last {
                run += 1;
                i += 1;
            }
            let mut rctx = last;
            loop {
                let c = run.min(MAX_RUN - 1);
                rm[rctx].encode(&mut rc, c as u16);
                run -= c;
                if rctx == last {
                    rctx = 256;
                } else {
                    rctx += (rctx < 257) as usize;
                }
                if c == MAX_RUN - 1 && run == 0 {
                    rm[rctx].encode(&mut rc, 0);
                }
                if run == 0 {
                    break;
                }
            }
        }
    }
    rc.finish()
}

/// arith_dynamic.c arith_compress_to with an output buffer of `cap` bytes (no X_EXT: bzip2 is not ported).
fn arith_compress_to(inp: &[u8], mut order: u32, cap: u32) -> Option<Vec<u8>> {
    let in_size = inp.len() as u32;
    if cap == 0 || in_size > i32::MAX as u32 {
        return None;
    }
    let mut osz = cap;
    let out_end = cap;
    if in_size <= 20 {
        order &= !0x08;
    }
    let mut out = Vec::with_capacity(inp.len() + 16);
    if order & 0x20 != 0 {
        out.push(0x20);
        put_u32(&mut out, in_size);
        if out.len() as u64 + in_size as u64 > osz as u64 {
            return None;
        }
        out.extend_from_slice(inp);
        return Some(out);
    }
    if order & 0x08 != 0 {
        let mut n = ((order >> 8) & 0xff) as usize;
        if n == 0 {
            n = 4;
        }
        n = n.min(inp.len());
        out.push((order & !0x10) as u8);
        put_u32(&mut out, in_size);
        if out.len() as u32 >= osz {
            return None;
        }
        out.push(n as u8);
        let mut body = Vec::with_capacity(inp.len() + 64);
        let mut part = Vec::with_capacity(inp.len() / n + 1);
        const M: [&[u32]; 4] = [&[1, 64, 0], &[1, 0], &[1, 128], &[1, 128]];
        for i in 0..n {
            part.clear();
            part.extend(inp[i..].iter().step_by(n));
            let out2 = 7 + 5 * n as u64 + body.len() as u64;
            let mut best: Option<Vec<u8>> = None;
            for &m in M[i.min(3)] {
                if out2 > osz as u64 {
                    continue;
                }
                let olen2 = (osz as u64 - out2) as u32;
                if order & 3 == 0 && m & 1 != 0 {
                    continue;
                }
                if let Some(r) = arith_compress_to(&part, m | 0x10, olen2) {
                    if !r.is_empty() && best.as_ref().is_none_or(|b| b.len() > r.len()) {
                        best = Some(r);
                    }
                }
            }
            let best = best?;
            put_u32(&mut out, best.len() as u32);
            body.extend_from_slice(&best);
        }
        out.extend_from_slice(&body);
        return Some(out);
    }
    let do_pack = order & 0x80 != 0;
    let do_rle = order & 0x40 != 0;
    let no_size = (order & 0x10) as u8;
    if order & 0x04 != 0 {
        return None; // X_EXT (bzip2) not ported
    }
    out.push(order as u8);
    if no_size == 0 {
        put_u32(&mut out, in_size);
    }
    order &= 3;
    let mut data: &[u8] = inp;
    let packed;
    if do_pack && !data.is_empty() {
        if out.len() as u64 + 256 > osz as u64 {
            return None;
        }
        match hts_pack(data) {
            None => out[0] &= !0x80,
            Some((meta, p)) => {
                packed = p;
                data = &packed;
                out.extend_from_slice(&meta);
                let l0 = out.len();
                put_u32(&mut out, data.len() as u32);
                osz = osz.wrapping_sub((out.len() - l0) as u32);
            }
        }
    } else if do_pack {
        out[0] &= !0x80;
    }
    if do_rle && data.is_empty() {
        out[0] &= !0x40;
    }
    let c_meta_len = out.len() as u32;
    osz = osz.wrapping_sub(c_meta_len);
    if order != 0 && data.len() < 8 {
        out[0] &= !3;
        order &= !3;
    }
    let enc = if do_rle { arith_enc(data, order != 0, true, osz) } else { arith_enc(data, order == 1, false, osz) }?;
    if enc.len() >= data.len() {
        out[0] &= !(3 | 0x04);
        out[0] |= 0x20 | no_size;
        if c_meta_len as u64 + data.len() as u64 > out_end as u64 {
            return None;
        }
        out.extend_from_slice(data);
    } else {
        out.extend_from_slice(&enc);
    }
    Some(out)
}
