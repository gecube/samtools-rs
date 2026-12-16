//! ketopt.h: getopt_long-like parsing that permutes argv in place (options first), as minibwa's @PG CL shows.

pub const NO_ARG: i32 = 0;
pub const REQ_ARG: i32 = 1;
pub const OPT_ARG: i32 = 2;

/// Long options with values from here on are the port's own (minibwa map's memory settings): they match only when
/// spelled out, so that the C's abbreviations (`--k` for `--kalloc`, `--p` for `--pe`, ...) keep their meaning.
pub const PORT_ONLY: i32 = 700;

pub struct LongOpt {
    pub name: &'static [u8],
    pub has_arg: i32,
    pub val: i32,
}

#[derive(Clone)]
pub struct Ketopt {
    pub ind: usize,
    pub opt: i32,
    pub arg: Option<Vec<u8>>,
    pub longidx: i32,
    pub erri: i32,
    i: usize,
    pos: i32,
    n_args: usize,
}

impl Ketopt {
    pub fn new() -> Self {
        Ketopt { ind: 1, opt: 0, arg: None, longidx: -1, erri: -1, i: 1, pos: 0, n_args: 0 }
    }
}

fn permute(argv: &mut [Vec<u8>], j: usize, n: usize) {
    // move argv[j] over n elements to the left
    let p = std::mem::take(&mut argv[j]);
    for k in 0..n {
        argv[j - k] = std::mem::take(&mut argv[j - k - 1]);
    }
    argv[j - n] = p;
}

fn at(s: &[u8], i: usize) -> u8 {
    s.get(i).copied().unwrap_or(0)
}

/// One option per call: its character (or long value), -1 at the end, '?' for an unknown or ambiguous option,
/// ':' for a missing argument.
pub fn ketopt(s: &mut Ketopt, argv: &mut [Vec<u8>], permute_args: bool, ostr: &[u8], longopts: &[LongOpt]) -> i32 {
    let argc = argv.len();
    let mut opt: i32;
    if permute_args {
        while s.i < argc && (at(&argv[s.i], 0) != b'-' || at(&argv[s.i], 1) == 0) {
            s.i += 1;
            s.n_args += 1;
        }
    }
    s.arg = None;
    s.longidx = -1;
    s.erri = -1;
    let i0 = s.i;
    if s.i >= argc || at(&argv[s.i], 0) != b'-' || at(&argv[s.i], 1) == 0 {
        s.ind = s.i - s.n_args;
        return -1;
    }
    if at(&argv[s.i], 0) == b'-' && at(&argv[s.i], 1) == b'-' {
        if at(&argv[s.i], 2) == 0 {
            // a bare "--"
            permute(argv, s.i, s.n_args);
            s.i += 1;
            s.ind = s.i - s.n_args;
            return -1;
        }
        s.opt = 0;
        opt = b'?' as i32;
        s.pos = -1;
        if !longopts.is_empty() {
            let a = argv[s.i].clone();
            let mut j = 2;
            while at(&a, j) != 0 && at(&a, j) != b'=' {
                j += 1;
            }
            let name = &a[2..j];
            let (mut n_exact, mut n_partial) = (0, 0);
            let (mut o_exact, mut o_partial) = (0usize, 0usize);
            for (k, lo) in longopts.iter().enumerate() {
                // strncmp(&argv[i][2], name, j - 2) == 0
                let m = name.len();
                let pre = &lo.name[..m.min(lo.name.len())];
                if pre == name && lo.name.len() >= m {
                    if lo.name.len() == m {
                        n_exact += 1;
                        o_exact = k;
                    } else if lo.val < PORT_ONLY {
                        n_partial += 1;
                        o_partial = k;
                    }
                }
            }
            if n_exact > 1 || (n_exact == 0 && n_partial > 1) {
                s.erri = s.i as i32;
                s.i += 1;
                return b'?' as i32;
            }
            let o = if n_exact == 1 { Some(o_exact) } else if n_partial == 1 { Some(o_partial) } else { None };
            if let Some(oi) = o {
                let lo = &longopts[oi];
                opt = lo.val;
                s.opt = lo.val;
                s.longidx = oi as i32;
                if at(&a, j) == b'=' {
                    s.arg = Some(a[j + 1..].to_vec());
                }
                if lo.has_arg == 1 && at(&a, j) == 0 {
                    if s.i < argc - 1 {
                        s.i += 1;
                        s.arg = Some(argv[s.i].clone());
                    } else {
                        opt = b':' as i32;
                    }
                }
            } else {
                s.erri = s.i as i32;
            }
        }
    } else {
        // a short option
        if s.pos == 0 {
            s.pos = 1;
        }
        let c = at(&argv[s.i], s.pos as usize);
        s.pos += 1;
        opt = c as i32;
        s.opt = c as i32;
        let p = if c == 0 { None } else { ostr.iter().position(|&x| x == c) };
        match p {
            None => {
                s.erri = s.i as i32;
                opt = b'?' as i32;
            }
            Some(pi) if at(ostr, pi + 1) == b':' => {
                if at(&argv[s.i], s.pos as usize) == 0 {
                    if s.i < argc - 1 {
                        s.i += 1;
                        s.arg = Some(argv[s.i].clone());
                    } else {
                        opt = b':' as i32;
                    }
                } else {
                    s.arg = Some(argv[s.i][s.pos as usize..].to_vec());
                }
                s.pos = -1;
            }
            _ => {}
        }
    }
    if s.pos < 0 || at(&argv[s.i], s.pos as usize) == 0 {
        s.i += 1;
        s.pos = 0;
        if s.n_args > 0 {
            for j in i0..s.i {
                permute(argv, j, s.n_args);
            }
        }
        if s.erri >= 0 {
            s.erri -= s.n_args as i32;
        }
    }
    s.ind = s.i - s.n_args;
    opt
}
