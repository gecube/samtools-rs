//! A getopt_long work-alike (GNU/BSD semantics with argument permutation), enough for samtools'
//! option strings: clustered short options, "-x val" / "-xval", "--name val" / "--name=val",
//! unambiguous long-option prefixes, "--" ending options, "-" as an operand.

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum HasArg {
    No,
    Required,
}

pub struct LongOpt {
    pub name: &'static str,
    pub has_arg: HasArg,
    pub val: i32,
}

pub const fn lo(name: &'static str, has_arg: HasArg, val: i32) -> LongOpt {
    LongOpt { name, has_arg, val }
}

/// Long-option-only values, as samtools' LONGOPT(c) = c + 128.
pub const fn longopt(c: u8) -> i32 {
    c as i32 + 128
}

pub enum GetoptError {
    /// Unknown short option (the char) or unknown/ambiguous long option (0, with its text).
    Unknown(i32, String),
    /// Missing argument for an option: getopt's optopt (the short option, or the long option's value).
    MissingArg(i32),
    /// "--name=VAL" for a long option without an argument: optopt is the option's value.
    NoArgAllowed(i32),
}

pub struct Parsed {
    pub opts: Vec<(i32, Option<Vec<u8>>)>,
    pub operands: Vec<Vec<u8>>,
}

/// Parses `args` (args[0] is the command name) against `short` (getopt syntax, ':' after an option
/// taking an argument) and `longs`. An error is reported on stderr as the platform's getopt_long does with opterr set
/// (report_libc).
pub fn getopt_long(args: &[Vec<u8>], short: &str, longs: &[LongOpt]) -> Result<Parsed, GetoptError> {
    getopt_long_opterr(args, short, longs, true)
}

/// getopt_long with opterr = 0: the caller reports the error itself (samtools view).
pub fn getopt_long_quiet(args: &[Vec<u8>], short: &str, longs: &[LongOpt]) -> Result<Parsed, GetoptError> {
    getopt_long_opterr(args, short, longs, false)
}

fn getopt_long_opterr(args: &[Vec<u8>], short: &str, longs: &[LongOpt], opterr: bool) -> Result<Parsed, GetoptError> {
    getopt_core(args, short, longs, opterr, true)
}

/// `long_ok` false: glibc's getopt(3), where "--x" is a cluster of short options ('-' first, an invalid one).
fn getopt_core(args: &[Vec<u8>], short: &str, longs: &[LongOpt], opterr: bool, long_ok: bool) -> Result<Parsed, GetoptError> {
    // opterr: the C library prints its message (report_libc) before getopt_long returns '?' or ':'.
    let fail = |e: GetoptError| {
        if opterr {
            report_libc(args, longs, &e);
        }
        Err(e)
    };
    let short = short.as_bytes();
    let mut opts = Vec::new();
    let mut operands = Vec::new();
    let mut i = 1;
    while i < args.len() {
        let a = &args[i];
        if a.as_slice() == b"--" {
            operands.extend(args[i + 1..].iter().cloned());
            break;
        }
        if long_ok && a.len() > 2 && a.starts_with(b"--") {
            let body = &a[2..];
            let (name, inline) = match body.iter().position(|&c| c == b'=') {
                Some(p) => (&body[..p], Some(body[p + 1..].to_vec())),
                None => (body, None),
            };
            let exact: Vec<&LongOpt> = longs.iter().filter(|l| l.name.as_bytes() == name).collect();
            let cands: Vec<&LongOpt> = if !exact.is_empty() {
                exact
            } else {
                longs.iter().filter(|l| l.name.as_bytes().starts_with(name)).collect()
            };
            // Several prefixes mapping to the same option value are not ambiguous.
            let unique = !cands.is_empty() && cands.iter().all(|c| c.val == cands[0].val && c.has_arg == cands[0].has_arg);
            if !unique {
                return fail(GetoptError::Unknown(0, String::from_utf8_lossy(a).into_owned()));
            }
            let lo = cands[0];
            match lo.has_arg {
                HasArg::No if inline.is_some() => {
                    return fail(GetoptError::NoArgAllowed(lo.val));
                }
                HasArg::No => opts.push((lo.val, None)),
                HasArg::Required => {
                    if let Some(v) = inline {
                        opts.push((lo.val, Some(v)));
                    } else if i + 1 < args.len() {
                        i += 1;
                        opts.push((lo.val, Some(args[i].clone())));
                    } else {
                        return fail(GetoptError::MissingArg(lo.val));
                    }
                }
            }
            i += 1;
            continue;
        }
        if a.len() >= 2 && a[0] == b'-' {
            let mut j = 1;
            while j < a.len() {
                let c = a[j];
                let pos = short.iter().position(|&s| s == c && s != b':');
                let Some(p) = pos else {
                    return fail(GetoptError::Unknown(c as i32, String::new()));
                };
                let takes = short.get(p + 1) == Some(&b':');
                if takes {
                    if j + 1 < a.len() {
                        opts.push((c as i32, Some(a[j + 1..].to_vec())));
                    } else if i + 1 < args.len() {
                        i += 1;
                        opts.push((c as i32, Some(args[i].clone())));
                    } else {
                        return fail(GetoptError::MissingArg(c as i32));
                    }
                    break;
                }
                opts.push((c as i32, None));
                j += 1;
            }
            i += 1;
            continue;
        }
        operands.push(a.clone());
        i += 1;
    }
    Ok(Parsed { opts, operands })
}

/// getopt(3), as samtools quickcheck calls it. On macOS BSD's: short options only, no permutation (options end at the first
/// operand, "-" or "--"), and errors reported as "PROG: illegal option -- c" with the command's argv[0].
pub fn getopt_plain(args: &[Vec<u8>], short: &str) -> Result<Parsed, GetoptError> {
    if !cfg!(target_os = "macos") {
        // glibc's getopt is getopt_long without long options: it permutes, and reports as report_libc does.
        return getopt_core(args, short, &[], true, false);
    }
    let short = short.as_bytes();
    let prog = args.first().cloned().unwrap_or_default();
    let warn = |m: &[u8], c: u8| {
        let mut o = prog.clone();
        o.extend_from_slice(b": ");
        o.extend_from_slice(m);
        o.extend_from_slice(&[b' ', b'-', b'-', b' ', c, b'\n']);
        let _ = std::io::Write::write_all(&mut std::io::stderr(), &o);
    };
    let mut opts = Vec::new();
    let mut i = 1;
    while i < args.len() {
        let a = &args[i];
        if a.len() < 2 || a[0] != b'-' {
            break;
        }
        if a.as_slice() == b"--" {
            i += 1;
            break;
        }
        let mut j = 1;
        while j < a.len() {
            let c = a[j];
            let Some(p) = short.iter().position(|&s| s == c && s != b':') else {
                warn(b"illegal option", c);
                return Err(GetoptError::Unknown(c as i32, String::new()));
            };
            if short.get(p + 1) == Some(&b':') {
                if j + 1 < a.len() {
                    opts.push((c as i32, Some(a[j + 1..].to_vec())));
                } else if i + 1 < args.len() {
                    i += 1;
                    opts.push((c as i32, Some(args[i].clone())));
                } else {
                    warn(b"option requires an argument", c);
                    return Err(GetoptError::MissingArg(c as i32));
                }
                break;
            }
            opts.push((c as i32, None));
            j += 1;
        }
        i += 1;
    }
    Ok(Parsed { opts, operands: args[i.min(args.len())..].to_vec() })
}

/// The message the C library's getopt_long writes for `e` when opterr is set. macOS (BSD libc) names the program
/// "samtools" and quotes `like this', the option as typed; glibc names argv[0] as the program passed it (`args[0]`: a
/// samtools subcommand's own name, "mpileup"), quotes 'like this', names a long option it found by its full name, and
/// lists the candidates of an ambiguous one.
pub fn report_libc(args: &[Vec<u8>], longs: &[LongOpt], e: &GetoptError) {
    let bsd = cfg!(target_os = "macos");
    let mut o: Vec<u8> = if bsd { b"samtools".to_vec() } else { args.first().cloned().unwrap_or_default() };
    o.extend_from_slice(b": ");
    let q = |o: &mut Vec<u8>, t: &[u8]| {
        o.push(if bsd { b'`' } else { b'\'' });
        o.extend_from_slice(t);
        o.push(b'\'');
    };
    // the long option's word: "--name[=VAL]", its name, and the option it names
    let long_word = |pred: &dyn Fn(&[u8]) -> bool| args[1..].iter().rev().find(|a| a.starts_with(b"--") && a.len() > 2 && pred(a)).cloned();
    let name_of = |w: &[u8]| -> Vec<u8> { w[2..].split(|&c| c == b'=').next().unwrap_or(&[]).to_vec() };
    let full_name = |n: &[u8], val: i32| {
        longs.iter().find(|l| l.val == val && l.name.as_bytes() == n)
            .or_else(|| longs.iter().find(|l| l.val == val && l.name.as_bytes().starts_with(n)))
            .map_or(n.to_vec(), |l| l.name.as_bytes().to_vec())
    };
    match e {
        GetoptError::Unknown(c, _) if *c != 0 => {
            o.extend_from_slice(if bsd { b"invalid option -- " } else { b"invalid option -- '" });
            o.push(*c as u8);
            if !bsd {
                o.push(b'\'');
            }
        }
        GetoptError::Unknown(_, text) => {
            let w = text.as_bytes();
            let n = name_of(w);
            // glibc: candidates in table order, the first and each later one that differs from it
            let mut cands: Vec<&LongOpt> = Vec::new();
            for l in longs.iter().filter(|l| l.name.as_bytes().starts_with(&n)) {
                if cands.first().is_none_or(|f| f.val != l.val || f.has_arg != l.has_arg) {
                    cands.push(l);
                }
            }
            if cands.is_empty() || n.is_empty() {
                o.extend_from_slice(b"unrecognized option ");
                q(&mut o, w);
            } else if bsd {
                o.extend_from_slice(b"option `--");
                o.extend_from_slice(&n);
                o.extend_from_slice(b"' is ambiguous");
            } else {
                o.extend_from_slice(b"option ");
                q(&mut o, w);
                o.extend_from_slice(b" is ambiguous; possibilities:");
                for l in cands {
                    o.extend_from_slice(b" '--");
                    o.extend_from_slice(l.name.as_bytes());
                    o.push(b'\'');
                }
            }
        }
        GetoptError::MissingArg(val) => {
            // the option missing its argument is the last word
            let last = args.last().cloned().unwrap_or_default();
            if last.starts_with(b"--") && last.len() > 2 {
                o.extend_from_slice(b"option ");
                if bsd {
                    q(&mut o, &last);
                } else {
                    let mut t = b"--".to_vec();
                    t.extend_from_slice(&full_name(&last[2..], *val));
                    q(&mut o, &t);
                }
                o.extend_from_slice(b" requires an argument");
            } else {
                o.extend_from_slice(if bsd { b"option requires an argument -- " } else { b"option requires an argument -- '" });
                o.push(*val as u8);
                if !bsd {
                    o.push(b'\'');
                }
            }
        }
        GetoptError::NoArgAllowed(val) => {
            let w = long_word(&|a| a.contains(&b'=') && longs.iter().any(|l| l.val == *val && l.name.as_bytes().starts_with(&name_of(a)))).unwrap_or_default();
            let n = if w.is_empty() { Vec::new() } else { name_of(&w) };
            let mut t = b"--".to_vec();
            t.extend_from_slice(&if bsd { n } else { full_name(&n, *val) });
            o.extend_from_slice(b"option ");
            q(&mut o, &t);
            o.extend_from_slice(b" doesn't allow an argument");
        }
    }
    o.push(b'\n');
    let _ = std::io::Write::write_all(&mut std::io::stderr(), &o);
}

/// strtol(s, &end, base) on bytes: returns (value, bytes consumed). Saturates like strtol.
pub fn strtol(s: &[u8], base: u32) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && (s[i] == b' ' || (b'\t'..=b'\r').contains(&s[i])) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut base = base;
    if (base == 0 || base == 16) && i + 1 < s.len() && s[i] == b'0' && (s[i + 1] | 0x20) == b'x'
        && s.get(i + 2).is_some_and(|c| c.is_ascii_hexdigit())
    {
        i += 2;
        base = 16;
    } else if base == 0 && i < s.len() && s[i] == b'0' {
        base = 8;
    } else if base == 0 {
        base = 10;
    }
    let start = i;
    let mut v: i128 = 0;
    while i < s.len() {
        let d = match s[i] {
            c @ b'0'..=b'9' => (c - b'0') as u32,
            c @ b'a'..=b'z' => (c - b'a') as u32 + 10,
            c @ b'A'..=b'Z' => (c - b'A') as u32 + 10,
            _ => break,
        };
        if d >= base {
            break;
        }
        v = (v * base as i128 + d as i128).min(i64::MAX as i128 + 1);
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    let v = if neg { (-v).max(i64::MIN as i128) } else { v.min(i64::MAX as i128) };
    (v as i64, i)
}

/// samtools' parse_int_value / parse_long_value: strtol base 10 of the whole string.
pub fn parse_int(s: &[u8]) -> Option<i64> {
    let (v, n) = strtol(s, 10);
    if n == 0 || n != s.len() {
        return None;
    }
    Some(v)
}
