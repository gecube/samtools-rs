//! hts_parse_region (with HTS_PARSE_THOUSANDS_SEP, as hts_itr_querys calls it) and
//! hts_parse_decimal.

use crate::bam::Header;

pub const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

/// parse_decimal for other modules (bedidx's hts_parse_reg).
pub fn parse_decimal_pub(s: &[u8]) -> (i64, usize) {
    parse_decimal(s)
}

/// hts_parse_decimal with thousands separators; returns (value, index after the number), the
/// index being 0 ("strend = str_orig") when no digits were read.
fn parse_decimal(s: &[u8]) -> (i64, usize) {
    let mut n: u64 = 0;
    let mut digits = 0;
    let mut decimals = 0;
    let mut e: i64 = 0;
    let mut i = 0;
    while i < s.len() && (s[i] == b' ' || (b'\t'..=b'\r').contains(&s[i])) {
        i += 1;
    }
    let mut sign = b'+';
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        sign = s[i];
        i += 1;
    }
    let push = |n: u64, c: u8| n.wrapping_mul(10).wrapping_add((c - b'0') as u64);
    while i < s.len() {
        if s[i].is_ascii_digit() {
            digits += 1;
            n = push(n, s[i]);
            i += 1;
        } else if s[i] == b',' {
            i += 1;
        } else {
            break;
        }
    }
    if i < s.len() && s[i] == b'.' {
        i += 1;
        while i < s.len() && s[i].is_ascii_digit() {
            decimals += 1;
            digits += 1;
            n = push(n, s[i]);
            i += 1;
        }
    }
    if i < s.len() {
        match s[i] {
            b'e' | b'E' => {
                i += 1;
                let mut esign = b'+';
                if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
                    esign = s[i];
                    i += 1;
                }
                while i < s.len() && s[i].is_ascii_digit() {
                    e = e.wrapping_mul(10).wrapping_add((s[i] - b'0') as i64);
                    i += 1;
                }
                if esign == b'-' {
                    e = -e;
                }
            }
            b'k' | b'K' => {
                e += 3;
                i += 1;
            }
            b'm' | b'M' => {
                e += 6;
                i += 1;
            }
            b'g' | b'G' => {
                e += 9;
                i += 1;
            }
            _ => {}
        }
    }
    e -= decimals;
    while e > 0 && n != 0 {
        n = n.wrapping_mul(10);
        e -= 1;
    }
    while e < 0 && n != 0 {
        n /= 10;
        e += 1;
    }
    let v = if sign == b'+' { n as i64 } else { (n as i64).wrapping_neg() };
    (v, if digits > 0 { i } else { 0 })
}

/// Returns (tid, beg, end) or None (invalid region or unknown reference).
pub fn parse_region(s: &[u8], h: &mut Header) -> Option<(i32, i64, i64)> {
    parse_region_with(s, &mut |n: &[u8]| h.name2tid(n))
}

/// hts_parse_region with a name -> id lookup.
pub fn parse_region_with(s: &[u8], name2id: &mut dyn FnMut(&[u8]) -> i32) -> Option<(i32, i64, i64)> {
    let mut s_len = s.len();
    let mut quoted = 0usize;
    let mut colon: Option<usize> = None;
    let mut st = 0usize;
    if s.first() == Some(&b'{') {
        let close = s.iter().position(|&c| c == b'}')?;
        st = 1;
        s_len -= 1;
        if s.get(close + 1) == Some(&b':') {
            colon = Some(close + 1);
        }
        quoted = 1;
    } else {
        colon = s.iter().rposition(|&c| c == b':');
    }
    let body = &s[st..st + s_len];
    let Some(colon) = colon else {
        let name = &body[..s_len - quoted];
        let tid = name2id(name);
        return if tid >= 0 { Some((tid, 0, HTS_POS_MAX)) } else { None };
    };
    if quoted == 0 {
        let tid = name2id(body);
        if tid >= 0 {
            if name2id(&s[..colon]) >= 0 {
                hts_err!("[E::hts_parse_region] Range is ambiguous");
                return None;
            }
            return Some((tid, 0, HTS_POS_MAX));
        }
    }
    let name = &s[st..colon - quoted];
    let tid = name2id(name);
    if tid < 0 {
        return None;
    }
    let after = &s[colon + 1..];
    let (b, hy) = parse_decimal(after);
    let mut beg = b.wrapping_sub(1);
    let hyc = after.get(hy).copied();
    let mut end;
    if beg < 0 {
        if beg != -1 && hyc == Some(b'-') && !after.is_empty() {
            hts_err!("[E::hts_parse_region] Coordinates must be > 0");
            return None;
        }
        if hyc.is_some_and(|c| c.is_ascii_digit()) || hyc.is_none() || hyc == Some(b',') {
            end = if beg == -1 { HTS_POS_MAX } else { -(beg + 1) };
            beg = 0;
            return Some((tid, beg, end));
        } else if beg < -1 {
            return None;
        }
    }
    match hyc {
        None => end = HTS_POS_MAX,
        Some(b'-') => {
            let rest = &after[hy + 1..];
            let (e, n2) = parse_decimal(rest);
            end = e;
            let c = rest.get(n2).copied();
            if c.is_some() && c != Some(b',') {
                return None;
            }
        }
        _ => return None,
    }
    if end == 0 {
        end = HTS_POS_MAX;
    }
    if beg >= end {
        return None;
    }
    Some((tid, beg, end))
}
