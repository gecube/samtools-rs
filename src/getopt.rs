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
    /// Missing argument for an option.
    MissingArg,
}

pub struct Parsed {
    pub opts: Vec<(i32, Option<Vec<u8>>)>,
    pub operands: Vec<Vec<u8>>,
}

/// Parses `args` (args[0] is the command name) against `short` (getopt syntax, ':' after an option
/// taking an argument) and `longs`.
pub fn getopt_long(args: &[Vec<u8>], short: &str, longs: &[LongOpt]) -> Result<Parsed, GetoptError> {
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
        if a.len() >= 2 && a.starts_with(b"--") {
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
                return Err(GetoptError::Unknown(0, String::from_utf8_lossy(a).into_owned()));
            }
            let lo = cands[0];
            match lo.has_arg {
                HasArg::No => opts.push((lo.val, None)),
                HasArg::Required => {
                    if let Some(v) = inline {
                        opts.push((lo.val, Some(v)));
                    } else if i + 1 < args.len() {
                        i += 1;
                        opts.push((lo.val, Some(args[i].clone())));
                    } else {
                        return Err(GetoptError::MissingArg);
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
                    return Err(GetoptError::Unknown(c as i32, String::new()));
                };
                let takes = short.get(p + 1) == Some(&b':');
                if takes {
                    if j + 1 < a.len() {
                        opts.push((c as i32, Some(a[j + 1..].to_vec())));
                    } else if i + 1 < args.len() {
                        i += 1;
                        opts.push((c as i32, Some(args[i].clone())));
                    } else {
                        return Err(GetoptError::MissingArg);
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

/// Prints the diagnostic the C library's getopt_long writes for `e` when samtools leaves opterr set.
/// macOS (BSD libc) names the program ("samtools") and quotes as `x'; glibc names argv[0] of the
/// subcommand (`args[0]`, e.g. "mpileup") and quotes as 'x'.
pub fn report_libc(args: &[Vec<u8>], longs: &[LongOpt], e: &GetoptError) {
    let bsd = cfg!(target_os = "macos");
    let prog = if bsd { "samtools".to_string() } else { String::from_utf8_lossy(args.first().map_or(&b""[..], |a| a)).into_owned() };
    match e {
        GetoptError::Unknown(c, _) if *c != 0 => {
            let c = *c as u8 as char;
            if bsd { eprintln!("{prog}: invalid option -- {c}") } else { eprintln!("{prog}: invalid option -- '{c}'") }
        }
        GetoptError::Unknown(_, text) => {
            if bsd {
                let name = text.split('=').next().unwrap_or(text);
                eprintln!("{prog}: unrecognized option `{name}'");
            } else {
                eprintln!("{prog}: unrecognized option '{text}'");
            }
        }
        GetoptError::MissingArg => {
            // The option missing its argument is the last word.
            let last = args.last().cloned().unwrap_or_default();
            if let Some(name) = last.strip_prefix(b"--") {
                let typed = String::from_utf8_lossy(name).into_owned();
                if bsd {
                    eprintln!("{prog}: option `--{typed}' requires an argument");
                } else {
                    let full = longs.iter().find(|l| l.name.as_bytes() == name)
                        .or_else(|| longs.iter().find(|l| l.name.as_bytes().starts_with(name)))
                        .map_or(typed, |l| l.name.to_string());
                    eprintln!("{prog}: option '--{full}' requires an argument");
                }
            } else {
                let c = last.last().copied().unwrap_or(b'?') as char;
                if bsd { eprintln!("{prog}: option requires an argument -- {c}") } else { eprintln!("{prog}: option requires an argument -- '{c}'") }
            }
        }
    }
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
