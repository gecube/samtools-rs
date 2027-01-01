//! bcftools -i/-e expressions (a subset of filter.c, following the Go port's internal/vcf/expr.go): columns
//! (CHROM POS ID REF ALT QUAL FILTER), INFO/FORMAT tags, TYPE, GT, N_ALT, N_SAMPLES, computed AF/AC/AN/MAF/MAC;
//! numbers and quoted strings; == = != < <= > >= ~ !~; + - * /; & && | ||; parentheses.

use super::hdr::*;
use super::rec::*;
use super::text::{fmt_array, format_gt};

pub const VAR_REF: i32 = 0;
pub const VAR_SNP: i32 = 1;
pub const VAR_MNP: i32 = 2;
pub const VAR_INDEL: i32 = 4;
pub const VAR_OTHER: i32 = 8;
pub const VAR_BND: i32 = 16;
pub const VAR_OVERLAP: i32 = 32;
const VAR_INS: i32 = 64;
const VAR_DEL: i32 = 128;

#[derive(Debug)]
enum Node {
    Bin(String, Box<Node>, Box<Node>),
    Neg(Box<Node>),
    Const(Const),
    Field(Field),
}

#[derive(Debug)]
struct Const {
    num: f64,
    s: Vec<u8>,
    is_str: bool,
}

#[derive(Debug)]
struct Field {
    kind: &'static str,
    id: i32,
    is_str: bool,
    idx: i64,
}

#[derive(Default, Clone, Debug)]
struct Value {
    is_str: bool,
    smpl: bool,
    nums: Vec<f64>,
    strs: Vec<Vec<u8>>,
    snums: Vec<Vec<f64>>,
    sstrs: Vec<Vec<Vec<u8>>>,
    is_bool: bool,
    pass: bool,
    spass: Option<Vec<bool>>,
    gt: bool,
    typ: i32,
    is_type: bool,
    flt: bool,
    flt_ids: Vec<Vec<u8>>,
}

pub struct Filter {
    root: Node,
    pub smpl_pass: Option<Vec<bool>>,
}

#[derive(Clone, Debug)]
struct Tok {
    t: &'static str,
    v: Vec<u8>,
}

struct Parser<'a> {
    s: &'a [u8],
    h: &'a Header,
    toks: Vec<Tok>,
    pos: usize,
}

fn err_expr(s: &[u8]) -> String {
    format!("Could not parse the expression: {}", String::from_utf8_lossy(s))
}

/// TAG[n] of a FORMAT tag is the tag of sample n.
fn one_sample(name: &[u8]) -> String {
    format!("Error: {}: a sample's number in square brackets is not supported by this port", String::from_utf8_lossy(name))
}

fn undefined_tag(tag: &[u8]) -> String {
    format!("[filter.c:3621 filters_init1] Error: the tag \"{}\" is not defined in the VCF header", String::from_utf8_lossy(tag))
}

impl<'a> Parser<'a> {
    fn lex(&mut self) {
        let s = self.s;
        let mut i = 0;
        while i < s.len() {
            let c = s[i];
            if c == b' ' || c == b'\t' {
                i += 1;
            } else if c == b'(' || c == b')' {
                self.toks.push(Tok { t: if c == b'(' { "(" } else { ")" }, v: vec![c] });
                i += 1;
            } else if c == b'"' || c == b'\'' {
                let mut j = i + 1;
                while j < s.len() && s[j] != c {
                    j += 1;
                }
                self.toks.push(Tok { t: "str", v: s[i + 1..j.min(s.len())].to_vec() });
                i = j + 1;
            } else if b"=!<>~&|+-*/".contains(&c) {
                for op in ["&&", "||", "==", "!=", "<=", ">=", "!~", "=", "<", ">", "~", "&", "|", "+", "-", "*", "/", "!"] {
                    if s[i..].starts_with(op.as_bytes()) {
                        self.toks.push(Tok { t: "op", v: op.as_bytes().to_vec() });
                        i += op.len();
                        break;
                    }
                }
            } else if c.is_ascii_digit() || (c == b'.' && i + 1 < s.len() && s[i + 1].is_ascii_digit()) {
                let mut j = i;
                while j < s.len()
                    && (s[j].is_ascii_digit()
                        || s[j] == b'.'
                        || s[j] == b'e'
                        || s[j] == b'E'
                        || ((s[j] == b'-' || s[j] == b'+') && j > i && (s[j - 1] == b'e' || s[j - 1] == b'E')))
                {
                    j += 1;
                }
                self.toks.push(Tok { t: "num", v: s[i..j].to_vec() });
                i = j;
            } else {
                let mut j = i;
                while j < s.len() && !b" \t()=!<>~&|+*\"'".contains(&s[j]) {
                    if s[j] == b'-' && !s[i..j].contains(&b'[') {
                        break;
                    }
                    if s[j] == b'/' {
                        let w = &s[i..j];
                        if !(w.eq_ignore_ascii_case(b"INFO") || w.eq_ignore_ascii_case(b"FMT") || w.eq_ignore_ascii_case(b"FORMAT"))
                        {
                            break;
                        }
                    }
                    j += 1;
                }
                if j == i {
                    j = i + 1;
                }
                self.toks.push(Tok { t: "id", v: s[i..j].to_vec() });
                i = j;
            }
        }
    }

    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos)
    }

    fn parse_bin(&mut self, ops: &[&str], next: fn(&mut Self) -> Result<Node, String>) -> Result<Node, String> {
        let mut a = next(self)?;
        loop {
            let Some(t) = self.peek() else { return Ok(a) };
            if t.t != "op" || !ops.iter().any(|o| o.as_bytes() == t.v.as_slice()) {
                return Ok(a);
            }
            let op = String::from_utf8_lossy(&t.v).into_owned();
            self.pos += 1;
            let b = next(self)?;
            a = Node::Bin(op, Box::new(a), Box::new(b));
        }
    }

    fn parse_or(&mut self) -> Result<Node, String> {
        self.parse_bin(&["||", "|"], Self::parse_and)
    }
    fn parse_and(&mut self) -> Result<Node, String> {
        self.parse_bin(&["&&", "&"], Self::parse_cmp)
    }
    fn parse_cmp(&mut self) -> Result<Node, String> {
        self.parse_bin(&["==", "=", "!=", "<", "<=", ">", ">=", "~", "!~"], Self::parse_add)
    }
    fn parse_add(&mut self) -> Result<Node, String> {
        self.parse_bin(&["+", "-"], Self::parse_mul)
    }
    fn parse_mul(&mut self) -> Result<Node, String> {
        self.parse_bin(&["*", "/"], Self::parse_unary)
    }

    fn parse_unary(&mut self) -> Result<Node, String> {
        let Some(t) = self.peek().cloned() else { return Err(err_expr(self.s)) };
        if t.t == "op" && t.v == b"-" {
            self.pos += 1;
            let a = self.parse_unary()?;
            return Ok(Node::Neg(Box::new(a)));
        }
        if t.t == "(" {
            self.pos += 1;
            let n = self.parse_or()?;
            match self.peek() {
                Some(q) if q.t == ")" => {}
                _ => return Err(err_expr(self.s)),
            }
            self.pos += 1;
            return Ok(n);
        }
        self.pos += 1;
        match t.t {
            "num" => {
                let v: f64 = std::str::from_utf8(&t.v).ok().and_then(|x| x.parse().ok()).ok_or_else(|| err_expr(self.s))?;
                Ok(Node::Const(Const { num: v, s: Vec::new(), is_str: false }))
            }
            "str" => Ok(Node::Const(Const { num: 0.0, s: t.v.clone(), is_str: true })),
            "id" => self.field(&t.v),
            _ => Err(err_expr(self.s)),
        }
    }

    fn field(&mut self, name: &[u8]) -> Result<Node, String> {
        let mut f = Field { kind: "", id: -1, is_str: false, idx: -1 };
        let mut base = name;
        if let Some(i) = name.iter().position(|&c| c == b'[') {
            if name.last() == Some(&b']') {
                let sub = &name[i + 1..name.len() - 1];
                base = &name[..i];
                if sub != b"*" && !sub.is_empty() {
                    let n: i64 =
                        std::str::from_utf8(sub).ok().and_then(|x| x.parse().ok()).ok_or_else(|| err_expr(self.s))?;
                    f.idx = n;
                }
            }
        }
        let up = base.to_ascii_uppercase();
        match up.as_slice() {
            b"QUAL" | b"POS" | b"N_ALT" | b"N_SAMPLES" => {
                f.kind = match up.as_slice() {
                    b"QUAL" => "QUAL",
                    b"POS" => "POS",
                    b"N_ALT" => "N_ALT",
                    _ => "N_SAMPLES",
                };
                return Ok(Node::Field(f));
            }
            b"ID" | b"REF" | b"ALT" | b"CHROM" | b"FILTER" | b"%FILTER" => {
                f.kind = match up.as_slice() {
                    b"ID" => "ID",
                    b"REF" => "REF",
                    b"ALT" => "ALT",
                    b"CHROM" => "CHROM",
                    _ => "FILTER",
                };
                f.is_str = true;
                return Ok(Node::Field(f));
            }
            b"TYPE" | b"%TYPE" => {
                f.kind = "TYPE";
                return Ok(Node::Field(f));
            }
            b"GT" | b"FMT/GT" | b"FORMAT/GT" => {
                f.kind = "GT";
                f.id = self.h.id(b"GT");
                if f.id < 0 || self.h.id_info(f.id, HL_FMT) == INFO_UNDEF {
                    return Err(undefined_tag(b"GT"));
                }
                if f.idx >= 0 {
                    return Err(one_sample(name));
                }
                return Ok(Node::Field(f));
            }
            _ => {}
        }
        let (tag, mut kind): (&[u8], &str) = if up.starts_with(b"INFO/") {
            (&base[5..], "INFO")
        } else if up.starts_with(b"FMT/") {
            (&base[4..], "FMT")
        } else if up.starts_with(b"FORMAT/") {
            (&base[7..], "FMT")
        } else {
            (base, "")
        };
        let id = self.h.id(tag);
        if kind.is_empty() {
            let defined = |hl| id >= 0 && self.h.id_info(id, hl) != INFO_UNDEF;
            kind = match (defined(HL_INFO), defined(HL_FMT)) {
                (true, true) => {
                    let t = String::from_utf8_lossy(tag);
                    return Err(format!(
                        "Error: ambiguous filtering expression, both INFO/{t} and FORMAT/{t} are defined in the VCF header."
                    ));
                }
                (true, false) => "INFO",
                (false, true) => "FMT",
                (false, false) => "",
            };
        }
        let hl = if kind == "FMT" { HL_FMT } else { HL_INFO };
        let undefined = kind.is_empty() || id < 0 || self.h.id_info(id, hl) == INFO_UNDEF;
        if undefined {
            let calc = match up.as_slice() {
                b"AF" => Some("CALC_AF"),
                b"AC" => Some("CALC_AC"),
                b"AN" => Some("CALC_AN"),
                b"MAF" => Some("CALC_MAF"),
                b"MAC" => Some("CALC_MAC"),
                _ => None,
            };
            if let Some(c) = calc {
                f.kind = c;
                return Ok(Node::Field(f));
            }
            return Err(undefined_tag(tag));
        }
        if kind == "FMT" && f.idx >= 0 {
            if self.h.id_info(id, hl) >> 12 != 1 {
                let t = String::from_utf8_lossy(tag);
                return Err(format!("The FORMAT tag {t} can have multiple subfields, run as {t}[sample:subfield]"));
            }
            return Err(one_sample(name));
        }
        f.kind = if kind == "FMT" { "FMT" } else { "INFO" };
        f.id = id;
        let t = type_of(self.h.id_info(id, hl));
        f.is_str = t == HT_STR;
        if t == HT_FLAG {
            f.kind = "FLAG";
        }
        Ok(Node::Field(f))
    }
}

fn bool_of(v: &Value) -> bool {
    if v.is_bool {
        return v.pass;
    }
    v.nums.iter().any(|x| !x.is_nan() && *x != 0.0)
}

fn first(x: &[f64]) -> f64 {
    x.first().copied().unwrap_or(f64::NAN)
}

fn first2(s: &[Vec<u8>]) -> &[u8] {
    s.first().map(|v| v.as_slice()).unwrap_or(b"")
}

fn pick(v: &Value, i: usize) -> Vec<f64> {
    if v.smpl {
        return v.snums.get(i).cloned().unwrap_or_default();
    }
    v.nums.clone()
}

fn cmp_num(op: &str, x: f64, y: f64) -> bool {
    if x.is_nan() || y.is_nan() {
        return false;
    }
    // the C compares as floats
    let (x, y) = (x as f32, y as f32);
    match op {
        "==" | "=" => x == y,
        "!=" => x != y,
        "<" => x < y,
        "<=" => x <= y,
        ">" => x > y,
        ">=" => x >= y,
        _ => false,
    }
}

fn contains_ci(a: &[u8], b: &[u8]) -> bool {
    let a = a.to_ascii_lowercase();
    let b = b.to_ascii_lowercase();
    b.is_empty() || a.windows(b.len()).any(|w| w == b.as_slice())
}

fn cmp_str(op: &str, a: &[u8], b: &[u8]) -> bool {
    match op {
        "=" | "==" => a.eq_ignore_ascii_case(b),
        "!=" => !a.eq_ignore_ascii_case(b),
        "~" => contains_ci(a, b),
        "!~" => !contains_ci(a, b),
        _ => false,
    }
}

fn type_bits(b: &Value) -> i32 {
    match first2(&b.strs).to_ascii_lowercase().as_slice() {
        b"snp" | b"snps" => VAR_SNP << 1,
        b"indel" | b"indels" => VAR_INDEL << 1,
        b"mnp" | b"mnps" => VAR_MNP << 1,
        b"other" => VAR_OTHER << 1,
        b"bnd" => VAR_BND << 1,
        b"overlap" => VAR_OVERLAP << 1,
        b"ref" => 1,
        _ => -1,
    }
}

/// _filters_set_genotype: whether the genotype is of the class `want` names, or the genotype it spells out. Without
/// one (`g` empty) it is of no class and only equal to ".".
fn gt_match(g: &[u8], want: &[u8]) -> bool {
    if g.is_empty() {
        return want == b".";
    }
    let mut al = g.split(|&c| c == b'/' || c == b'|').filter(|p| !p.is_empty());
    let first = al.next().unwrap_or(b".");
    let (mut n, mut missing, mut has_ref, mut is_het) = (1, first == b".", first == b"0", false);
    for a in al {
        n += 1;
        missing |= a == b".";
        has_ref |= a == b"0";
        is_het |= a != first;
    }
    let (hap, hom, het) = (!missing && n == 1, !missing && n > 1 && !is_het, !missing && is_het);
    match want.to_ascii_lowercase().as_slice() {
        b"mis" => missing,
        b"het" => het,
        b"hom" => hom,
        b"hap" => hap,
        b"ref" => !missing && has_ref && !is_het,
        b"alt" => !missing && (!has_ref || is_het),
        b"rr" => hom && has_ref,
        b"ra" | b"ar" => het && has_ref,
        b"aa" if want == b"aA" || want == b"Aa" => het && !has_ref,
        b"aa" => hom && !has_ref,
        b"r" => hap && has_ref,
        b"a" => hap && !has_ref,
        _ => g.eq_ignore_ascii_case(want),
    }
}

/// Value i of a typed array: NaN for missing, +Inf for the vector end.
fn num_at(t: u8, d: &[u8], i: usize) -> f64 {
    if t == BT_FLOAT {
        let b = get_float_bits(d, i);
        if b == FLOAT_MISSING {
            return f64::NAN;
        }
        if b == FLOAT_VEC_END {
            return f64::INFINITY;
        }
        return f32::from_bits(b) as f64;
    }
    let v = get_int(t, d, i);
    if v == INT32_MISSING as i64 {
        return f64::NAN;
    }
    if v == INT32_VEC_END as i64 {
        return f64::INFINITY;
    }
    v as f64
}

/// bcf_set_variant_type for one ALT.
fn allele_type(r: &[u8], a: &[u8]) -> i32 {
    let at = |s: &[u8], i: usize| if i < s.len() { s[i] } else { 0 };
    let up = |c: u8| c.to_ascii_uppercase();
    let (rf, alt) = (r, a);
    if at(alt, 1) == 0 {
        if at(alt, 0) == b'*' {
            return VAR_OVERLAP;
        }
        if at(alt, 0) == b'.' {
            return VAR_REF;
        }
        if at(rf, 1) == 0 {
            if at(rf, 0) == at(alt, 0) || at(alt, 0) == b'X' {
                return VAR_REF;
            }
            return VAR_SNP;
        }
    }
    if at(alt, 0) == b'<' {
        if (at(alt, 1) == b'X' && at(alt, 2) == b'>') || (at(alt, 1) == b'*' && at(alt, 2) == b'>') || &alt[1..] == b"NON_REF>" {
            return VAR_REF;
        }
        return VAR_OTHER;
    }
    if at(alt, 0) == b']' || at(alt, 0) == b'[' || at(alt, 0) == b'.' {
        return VAR_BND;
    }
    let (mut ri, mut ai) = (0usize, 0usize);
    while at(rf, ri) != 0 && at(alt, ai) != 0 && up(rf[ri]) == up(alt[ai]) {
        ri += 1;
        ai += 1;
    }
    if at(alt, ai) != 0 && at(rf, ri) == 0 {
        let last = alt[alt.len() - 1];
        if last == b']' || last == b'[' || last == b'.' {
            return VAR_BND;
        }
        return VAR_INDEL | VAR_INS;
    } else if at(rf, ri) != 0 && at(alt, ai) == 0 {
        return VAR_INDEL | VAR_DEL;
    } else if at(rf, ri) == 0 && at(alt, ai) == 0 {
        return VAR_REF;
    }
    let (mut re, mut ae) = (rf.len() - 1, alt.len() - 1);
    if alt[ae] == b']' || alt[ae] == b'[' || alt[ae] == b'.' {
        return VAR_BND;
    }
    while re > ri && ae > ai && up(rf[re]) == up(alt[ae]) {
        re -= 1;
        ae -= 1;
    }
    if ae == ai {
        if re == ri {
            return VAR_SNP;
        }
        if up(rf[re]) == up(alt[ae]) {
            return VAR_INDEL | VAR_DEL;
        }
        return VAR_OTHER;
    } else if re == ri {
        if up(rf[re]) == up(alt[ae]) {
            return VAR_INDEL | VAR_INS;
        }
        return VAR_OTHER;
    }
    if re - ri == ae - ai {
        return VAR_MNP;
    }
    VAR_OTHER
}

/// bcf_get_variant_types (the OR over the ALT alleles).
pub fn variant_types(r: &mut Record) -> i32 {
    r.unpack();
    let mut t = 0;
    for i in 1..r.n_allele {
        t |= allele_type(&r.alleles[0], &r.alleles[i]) & 0x3f;
    }
    t
}

fn raw_int(t: u8, d: &[u8], i: usize) -> i64 {
    match t {
        BT_INT8 => d[i] as i8 as i64,
        BT_INT16 => i16::from_le_bytes([d[2 * i], d[2 * i + 1]]) as i64,
        BT_INT32 => i32::from_le_bytes(d[4 * i..4 * i + 4].try_into().unwrap()) as i64,
        _ => 0,
    }
}

/// htslib's bcf_calc_ac with BCF_UN_INFO: AC from INFO/AN and INFO/AC; None when they are not there (or AC has the
/// wrong length); exit(1) on AN < sum(AC), as htslib does.
fn calc_ac_info(h: &Header, r: &Record) -> Option<Vec<i64>> {
    let an_id = h.id(b"AN");
    let ac_id = h.id(b"AC");
    if an_id < 0 || ac_id < 0 {
        return None;
    }
    let mut an: i64 = -1;
    let mut acf: Option<&InfoField> = None;
    for z in &r.info {
        if z.key == an_id {
            an = if z.len == 1 { raw_int(z.typ, &z.data, 0) } else { 0 };
        } else if z.key == ac_id {
            acf = Some(z);
        }
    }
    let acf = acf?;
    if an < 0 {
        return None;
    }
    if acf.len != r.n_allele - 1 {
        super::text::warn_once(
            "acfields",
            &format!(
                "[E::bcf_calc_ac] Incorrect number of AC fields at {}:{}. (This message is printed only once.)\n",
                String::from_utf8_lossy(h.ctg_name(r.rid)),
                r.pos + 1
            ),
        );
        return None;
    }
    let mut ac = vec![0i64; r.n_allele];
    let mut nac = 0i64;
    for i in 0..r.n_allele - 1 {
        if !matches!(acf.typ, BT_INT8 | BT_INT16 | BT_INT32) {
            eprintln!(
                "[E::bcf_calc_ac] Unexpected type {} at {}:{}",
                acf.typ,
                String::from_utf8_lossy(h.ctg_name(r.rid)),
                r.pos + 1
            );
            std::process::exit(1);
        }
        let v = raw_int(acf.typ, &acf.data, i);
        ac[i + 1] = v;
        nac += v;
    }
    if an < nac {
        eprintln!("[E::bcf_calc_ac] Incorrect AN/AC counts at {}:{}", String::from_utf8_lossy(h.ctg_name(r.rid)), r.pos + 1);
        std::process::exit(1);
    }
    ac[0] = an - nac;
    Some(ac)
}

/// filters_cache_AC_stats: (AC per allele, AN, AF per allele), or None when a GT allele is out of range.
fn ac_stats(h: &Header, r: &Record) -> Option<(Vec<i64>, i64, Vec<f64>)> {
    if let Some(ac) = calc_ac_info(h, r) {
        let an: i64 = ac.iter().sum();
        let af = ac.iter().map(|&a| if an != 0 { a as f64 / an as f64 } else { 0.0 }).collect();
        return Some((ac, an, af));
    }
    let mut ac = vec![0i64; r.n_allele];
    let mut an = 0i64;
    if let Some(gt) = r.find_fmt(h.id(b"GT")) {
        for s in 0..r.n_sample {
            for j in 0..gt.n {
                let v = get_int(gt.typ, &gt.data, s * gt.n + j);
                let raw = if v == INT32_MISSING as i64 { raw_int(gt.typ, &gt.data, s * gt.n + j) } else { v };
                if raw >> 1 == 0 {
                    continue;
                }
                if v == INT32_VEC_END as i64 {
                    break;
                }
                let ial = (raw >> 1) - 1;
                if ial >= r.n_allele as i64 {
                    super::text::warn_once(
                        "alidx",
                        &format!(
                            "The allele index too large ({}), skipping GT parsing at this site {}:{}. (This warning is printed only once.)",
                            ial,
                            String::from_utf8_lossy(h.ctg_name(r.rid)),
                            r.pos + 1
                        ),
                    );
                    return None;
                }
                if ial < 0 {
                    // an int32-missing allele passes bcf_gt_is_missing; it is no allele to count
                    continue;
                }
                ac[ial as usize] += 1;
                an += 1;
            }
        }
    }
    let af = ac.iter().map(|&a| if an != 0 { a as f64 / an as f64 } else { 0.0 }).collect();
    Some((ac, an, af))
}

fn node_unpack(n: &Node, h: &Header) -> u8 {
    match n {
        Node::Bin(_, a, b) => node_unpack(a, h) | node_unpack(b, h),
        Node::Neg(a) => node_unpack(a, h),
        Node::Const(_) => 0,
        Node::Field(f) => match f.kind {
            "FILTER" => 2,
            "INFO" | "FLAG" => 4,
            "FMT" | "GT" | "CALC_AN" | "CALC_AC" => 8,
            "CALC_AF" | "CALC_MAF" | "CALC_MAC" => {
                // max_ac_an_unpack
                let ok = |t: &[u8]| {
                    let id = h.id(t);
                    id >= 0 && h.id_info(id, HL_INFO) != INFO_UNDEF
                };
                if ok(b"AC") && ok(b"AN") { 4 } else { 8 }
            }
            _ => 1,
        },
    }
}

fn node_uses_type(n: &Node) -> bool {
    match n {
        Node::Bin(_, a, b) => node_uses_type(a) || node_uses_type(b),
        Node::Neg(a) => node_uses_type(a),
        Node::Const(_) => false,
        Node::Field(f) => f.kind == "TYPE",
    }
}

impl Filter {
    /// filter_max_unpack: the parts of a record the expression reads (BCF_UN_STR always).
    pub fn max_unpack(&self, h: &Header) -> u8 {
        1 | node_unpack(&self.root, h)
    }

    /// Whether the expression reads TYPE: filters_set_type has htslib work out the record's variant types
    /// (bcf_get_variant_types), which the record then keeps for later callers (consensus).
    pub fn uses_type(&self) -> bool {
        node_uses_type(&self.root)
    }

    pub fn new(h: &Header, expr: &[u8]) -> Result<Filter, String> {
        let mut p = Parser { s: expr, h, toks: Vec::new(), pos: 0 };
        p.lex();
        let n = p.parse_or()?;
        if p.pos < p.toks.len() {
            return Err(err_expr(expr));
        }
        Ok(Filter { root: n, smpl_pass: None })
    }

    /// Evaluates the expression on r: whether the site passes; smpl_pass per sample.
    pub fn test(&mut self, h: &Header, r: &mut Record) -> bool {
        r.unpack();
        let v = eval(&self.root, h, r);
        self.smpl_pass = v.spass.clone();
        if v.is_bool {
            return v.pass;
        }
        v.nums.iter().any(|x| !x.is_nan() && *x != 0.0)
    }
}

fn eval(n: &Node, h: &Header, r: &Record) -> Value {
    match n {
        Node::Const(c) => {
            if c.is_str {
                Value { is_str: true, strs: vec![c.s.clone()], ..Default::default() }
            } else {
                Value { nums: vec![c.num], ..Default::default() }
            }
        }
        Node::Field(f) => field_value(f, h, r),
        Node::Neg(a) => {
            let mut a = eval(a, h, r);
            for x in a.nums.iter_mut() {
                *x = -*x;
            }
            for s in a.snums.iter_mut() {
                for x in s.iter_mut() {
                    *x = -*x;
                }
            }
            a
        }
        Node::Bin(op, a, b) => {
            let a = eval(a, h, r);
            let b = eval(b, h, r);
            match op.as_str() {
                "&&" | "&" | "||" | "|" => logic(op, &a, &b, r.n_sample),
                "+" | "-" | "*" | "/" => arith(op, &a, &b),
                _ => compare(op, a, b),
            }
        }
    }
}

/// vector_logic_and and vector_logic_or. && and || may be true in different samples and then pick the samples of both
/// sides, for || all of them; & and | look at each sample alone.
fn logic(op: &str, a: &Value, b: &Value, ns: usize) -> Value {
    let (pa, pb) = (bool_of(a), bool_of(b));
    let and = op == "&&" || op == "&";
    let mut out = Value { is_bool: true, pass: if and { pa && pb } else { pa || pb }, ..Default::default() };
    let n = a.spass.as_ref().or(b.spass.as_ref()).map_or(ns, |p| p.len());
    let each = |f: &dyn Fn(bool, bool) -> bool, a: &[bool], b: &[bool]| a.iter().zip(b).map(|(&a, &b)| f(a, b)).collect();
    out.spass = match (&a.spass, &b.spass) {
        (None, None) => None,
        _ if !out.pass => Some(vec![false; n]),
        (Some(s), None) | (None, Some(s)) if op != "||" || !(if a.spass.is_some() { pb } else { pa }) => Some(s.clone()),
        (Some(a), Some(b)) if op == "&&" || op == "|" => Some(each(&|a, b| a || b, a, b)),
        (Some(a), Some(b)) if op == "&" => Some(each(&|a, b| a && b, a, b)),
        _ => Some(vec![true; n]),
    };
    if op == "&" && a.spass.is_some() && b.spass.is_some() {
        out.pass = out.spass.as_ref().is_some_and(|s| s.contains(&true));
    }
    out
}

fn arith(op: &str, a: &Value, b: &Value) -> Value {
    let f = |x: f64, y: f64| match op {
        "+" => x + y,
        "-" => x - y,
        "*" => x * y,
        _ => x / y,
    };
    if a.smpl || b.smpl {
        let ns = a.snums.len().max(b.snums.len());
        let mut out = Value { smpl: true, ..Default::default() };
        for i in 0..ns {
            out.snums.push(vec![f(first(&pick(a, i)), first(&pick(b, i)))]);
        }
        return out;
    }
    Value { nums: vec![f(first(&a.nums), first(&b.nums))], ..Default::default() }
}

fn compare(op: &str, a: Value, b: Value) -> Value {
    let (mut a, mut b, mut op) = (a, b, op);
    if !a.smpl && !a.is_type && !a.gt && !a.flt && (b.smpl || b.is_type || b.gt || b.flt) {
        std::mem::swap(&mut a, &mut b);
        op = match op {
            "<" => ">",
            ">" => "<",
            "<=" => ">=",
            ">=" => "<=",
            o => o,
        };
    }
    let mut out = Value { is_bool: true, ..Default::default() };
    if a.is_type {
        let t = type_bits(&b);
        out.pass = match op {
            "=" | "==" => a.typ == t,
            "!=" => a.typ != t,
            "~" => a.typ & t != 0,
            "!~" => a.typ & t == 0,
            _ => false,
        };
        return out;
    }
    if a.flt {
        let bs = first2(&b.strs).to_vec();
        let want: Vec<Vec<u8>> = bs.split(|&c| c == b';').map(|w| w.to_ascii_lowercase()).collect();
        let has: Vec<Vec<u8>> = a.flt_ids.iter().map(|f| f.to_ascii_lowercase()).collect();
        let mut all = want.iter().all(|w| has.contains(w));
        let mut exact = all && want.len() == a.flt_ids.len();
        if bs == b"." {
            exact = a.flt_ids.is_empty();
            all = exact;
        }
        out.pass = match op {
            "=" | "==" => exact,
            "!=" => !exact,
            "~" => all,
            "!~" => !all,
            _ => false,
        };
        return out;
    }
    if a.smpl && a.sstrs.is_empty() && a.snums.is_empty() {
        // a file without samples
        out.pass = (first2(&b.strs) == b".") == !op.starts_with('!') && !op.starts_with(['<', '>']);
        return out;
    }
    if a.gt {
        let want = first2(&b.strs);
        let mut sp = Vec::with_capacity(a.sstrs.len());
        for g in &a.sstrs {
            let mut ok = gt_match(&g[0], &want);
            if op == "!=" || op == "!~" {
                ok = !ok;
            }
            sp.push(ok);
            out.pass = out.pass || ok;
        }
        out.spass = Some(sp);
        return out;
    }
    if a.smpl {
        let bs = first2(&b.strs).to_vec();
        if a.is_str {
            let mut sp = Vec::new();
            for vs in &a.sstrs {
                let ok = vs.iter().any(|s| cmp_str(op, s, &bs));
                sp.push(ok);
                out.pass = out.pass || ok;
            }
            out.spass = Some(sp);
            return out;
        }
        let mut sp = Vec::new();
        for (i, vs) in a.snums.iter().enumerate() {
            let mut ok = false;
            let ys = pick(&b, i);
            for &x in vs {
                for &y in &ys {
                    if cmp_num(op, x, y) {
                        ok = true;
                    }
                }
                if b.is_str && bs == b"." && (((op == "=" || op == "==") && x.is_nan()) || (op == "!=" && !x.is_nan())) {
                    ok = true;
                }
            }
            sp.push(ok);
            out.pass = out.pass || ok;
        }
        out.spass = Some(sp);
        return out;
    }
    if a.is_str {
        let bs = first2(&b.strs);
        if a.strs.iter().any(|s| cmp_str(op, s, bs)) {
            out.pass = true;
        }
        if a.strs.is_empty() && matches!(op, "=" | "==" | "!=") {
            out.pass = (bs == b".") == (op != "!=");
        }
        return out;
    }
    if b.is_str && first2(&b.strs) == b"." {
        let miss = a.nums.is_empty() || a.nums.iter().any(|x| x.is_nan());
        out.pass = (op == "=" || op == "==") == miss;
        return out;
    }
    for &x in &a.nums {
        for &y in &b.nums {
            if cmp_num(op, x, y) {
                out.pass = true;
            }
        }
    }
    out
}

fn field_value(f: &Field, h: &Header, r: &Record) -> Value {
    let num = |x: f64| Value { nums: vec![x], ..Default::default() };
    match f.kind {
        "QUAL" => {
            if r.qual == FLOAT_MISSING {
                num(f64::NAN)
            } else {
                num(r.qual_f() as f64)
            }
        }
        "POS" => num((r.pos + 1) as f64),
        "N_ALT" => num(r.n_allele as f64 - 1.0),
        "N_SAMPLES" => num(h.n_samples() as f64),
        "ID" => {
            if r.id == b"." {
                Value { is_str: true, ..Default::default() }
            } else {
                Value { is_str: true, strs: r.id.split(|&c| c == b';').map(|x| x.to_vec()).collect(), ..Default::default() }
            }
        }
        "REF" => Value { is_str: true, strs: vec![r.alleles[0].clone()], ..Default::default() },
        "ALT" => {
            let mut v = Value { is_str: true, ..Default::default() };
            if r.n_allele > 1 {
                v.strs = r.alleles[1..].to_vec();
            }
            if f.idx >= 0 {
                v.strs = if (f.idx as usize) + 1 < r.n_allele { vec![r.alleles[f.idx as usize + 1].clone()] } else { Vec::new() };
            }
            v
        }
        "CHROM" => Value { is_str: true, strs: vec![h.ctg_name(r.rid).to_vec()], ..Default::default() },
        "FILTER" => Value {
            flt: true,
            flt_ids: r.flt.iter().map(|&id| h.ids.get(id as usize).cloned().unwrap_or_default()).collect(),
            ..Default::default()
        },
        "TYPE" => {
            let mut t = 0;
            for i in 1..r.n_allele {
                t |= allele_type(&r.alleles[0], &r.alleles[i]) & 0x3f;
            }
            Value { is_type: true, typ: if t == 0 { 1 } else { t << 1 }, ..Default::default() }
        }
        "GT" => {
            let mut v = Value { gt: true, smpl: true, ..Default::default() };
            let fm = r.find_fmt(f.id);
            for s in 0..if fm.is_some() { r.n_sample.min(h.n_samples()) } else { h.n_samples() } {
                let mut g = Vec::new();
                if let Some(fm) = fm {
                    format_gt(&mut g, None, fm, s);
                }
                v.sstrs.push(vec![g]);
            }
            v
        }
        "CALC_AF" | "CALC_AC" | "CALC_AN" | "CALC_MAF" | "CALC_MAC" => {
            // filters_set_ac / _an / _af / _mac / _maf
            let st = ac_stats(h, r);
            let vals = |v: Vec<f64>| Value { nums: v, ..Default::default() };
            if f.kind == "CALC_AN" {
                return num(st.map(|s| s.1 as f64).unwrap_or(0.0));
            }
            let Some((ac, an, af)) = st else { return vals(Vec::new()) };
            if an == 0 {
                return vals(Vec::new());
            }
            match f.kind {
                "CALC_AC" | "CALC_AF" => {
                    let src: Vec<f64> = if f.kind == "CALC_AC" { ac.iter().map(|&a| a as f64).collect() } else { af };
                    if f.idx >= 0 {
                        let i = f.idx as usize + 1;
                        vals(vec![if i < r.n_allele { src[i] } else { 0.0 }])
                    } else if r.n_allele == 1 {
                        vals(vec![0.0])
                    } else {
                        vals(src[1..].to_vec())
                    }
                }
                "CALC_MAC" => {
                    let min = ac.iter().copied().filter(|&a| a != 0).min().unwrap_or(0);
                    if min == 0 {
                        vals(Vec::new())
                    } else if min == an {
                        vals(vec![0.0])
                    } else {
                        vals(vec![min as f64])
                    }
                }
                _ => {
                    let min = af.iter().copied().filter(|&a| a != 0.0).fold(f64::INFINITY, f64::min);
                    if min == 0.0 {
                        vals(Vec::new())
                    } else if min == 1.0 {
                        vals(vec![0.0])
                    } else {
                        vals(vec![min])
                    }
                }
            }
        }
        "FLAG" => num(if r.find_info(f.id).is_some() { 1.0 } else { 0.0 }),
        "INFO" => {
            let Some(inf) = r.find_info(f.id) else {
                return if f.is_str { Value { is_str: true, ..Default::default() } } else { num(f64::NAN) };
            };
            if f.is_str {
                let mut s = Vec::new();
                fmt_array(&mut s, inf.len, inf.typ, &inf.data);
                let mut parts = vec![s.clone()];
                if s.contains(&b',') {
                    parts.extend(s.split(|&c| c == b',').map(|x| x.to_vec()));
                }
                return Value { is_str: true, strs: parts, ..Default::default() };
            }
            let mut nums: Vec<f64> = (0..inf.len).map(|i| num_at(inf.typ, &inf.data, i)).collect();
            // bcf_get_info_value: a value that is alone is taken whatever the subscript
            if f.idx >= 0 && nums.len() != 1 {
                nums = if (f.idx as usize) < nums.len() { vec![nums[f.idx as usize]] } else { vec![f64::NAN] };
            }
            Value { nums, ..Default::default() }
        }
        "FMT" => {
            let fm = r.find_fmt(f.id);
            let mut v = Value { smpl: true, is_str: f.is_str, ..Default::default() };
            for s in 0..r.n_sample.min(h.n_samples()) {
                let Some(fm) = fm else {
                    if f.is_str {
                        v.sstrs.push(Vec::new());
                    } else {
                        v.snums.push(vec![f64::NAN]);
                    }
                    continue;
                };
                let sz = fm.size();
                let d = &fm.data[s * sz..(s + 1) * sz];
                if f.is_str {
                    let mut st = Vec::new();
                    fmt_array(&mut st, fm.n, fm.typ, d);
                    v.sstrs.push(vec![st]);
                    continue;
                }
                let mut nums = Vec::new();
                for i in 0..fm.n {
                    let x = num_at(fm.typ, d, i);
                    if x == f64::INFINITY {
                        break;
                    }
                    nums.push(x);
                }
                if f.idx >= 0 {
                    nums = if (f.idx as usize) < nums.len() { vec![nums[f.idx as usize]] } else { vec![f64::NAN] };
                }
                v.snums.push(nums);
            }
            v
        }
        _ => Value::default(),
    }
}
