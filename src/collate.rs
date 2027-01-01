//! samtools collate (bamshuf.c): reads spread over temporary BAMs by a hash of their name, each file then sorted by
//! (hash, name, read number) with htslib's ks_introsort and written out; -f pairs primary reads on the fly.

use std::collections::HashMap;
use std::io;

use crate::alnout::{AlnOut, OutOpts, ext_is_bam, global_longs, parse_out_fmt};
use crate::bam::{Header, Record};
use crate::getopt::{HasArg::*, getopt_long, lo, parse_int};
use crate::hts::{Bgzf, open_src};
use crate::samin::AlnIn;
use crate::out::BgzfOut;
use crate::view::sam_read1;

const DEF_CLEVEL: i64 = 1;

fn hash_wang(mut key: u32) -> u32 {
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key
}

/// hash_X31_Wang over a C string; `char` is signed on Apple platforms, so bytes over 0x7f count as negative.
pub fn hash_x31_wang(s: &[u8]) -> u32 {
    let ch = |c: u8| c as i8 as i32 as u32;
    if s.is_empty() {
        return 0;
    }
    let mut h = ch(s[0]);
    for &c in &s[1..] {
        h = (h << 5).wrapping_sub(h).wrapping_add(ch(c));
    }
    hash_wang(h)
}

fn insertsort<T>(a: &mut [T], lt: &dyn Fn(&T, &T) -> bool) {
    for i in 1..a.len() {
        let mut j = i;
        while j > 0 && lt(&a[j], &a[j - 1]) {
            a.swap(j, j - 1);
            j -= 1;
        }
    }
}

fn combsort<T>(a: &mut [T], lt: &dyn Fn(&T, &T) -> bool) {
    let shrink = 1.2473309501039786540366528676643f64;
    let n = a.len();
    let mut gap = n;
    loop {
        if gap > 2 {
            gap = (gap as f64 / shrink) as usize;
            if gap == 9 || gap == 10 {
                gap = 11;
            }
        }
        let mut do_swap = false;
        let mut i = 0;
        while i + gap < n {
            if lt(&a[i + gap], &a[i]) {
                a.swap(i, i + gap);
                do_swap = true;
            }
            i += 1;
        }
        if !(do_swap || gap > 2) {
            break;
        }
    }
    if gap != 1 {
        insertsort(a, lt);
    }
}

/// htslib ksort.h ks_introsort, step for step (it is not stable, so ties land where it puts them).
pub fn ks_introsort<T: Clone>(a: &mut [T], lt: &dyn Fn(&T, &T) -> bool) {
    let n = a.len();
    if n < 1 {
        return;
    }
    if n == 2 {
        if lt(&a[1], &a[0]) {
            a.swap(0, 1);
        }
        return;
    }
    let mut d: i32 = 2;
    while (1usize << d) < n {
        d += 1;
    }
    let mut stack: Vec<(isize, isize, i32)> = Vec::new();
    let (mut s, mut t): (isize, isize) = (0, n as isize - 1);
    d <<= 1;
    loop {
        if s < t {
            d -= 1;
            if d == 0 {
                combsort(&mut a[s as usize..=t as usize], lt);
                t = s;
                continue;
            }
            let (mut i, mut j) = (s, t);
            let mut k = i + ((j - i) >> 1) + 1;
            if lt(&a[k as usize], &a[i as usize]) {
                if lt(&a[k as usize], &a[j as usize]) {
                    k = j;
                }
            } else {
                k = if lt(&a[j as usize], &a[i as usize]) { i } else { j };
            }
            let rp = a[k as usize].clone();
            if k != t {
                a.swap(k as usize, t as usize);
            }
            loop {
                loop {
                    i += 1;
                    if !lt(&a[i as usize], &rp) {
                        break;
                    }
                }
                loop {
                    j -= 1;
                    if !(i <= j && lt(&rp, &a[j as usize])) {
                        break;
                    }
                }
                if j <= i {
                    break;
                }
                a.swap(i as usize, j as usize);
            }
            a.swap(i as usize, t as usize);
            if i - s > t - i {
                if i - s > 16 {
                    stack.push((s, i - 1, d));
                }
                s = if t - i > 16 { i + 1 } else { t };
            } else {
                if t - i > 16 {
                    stack.push((i + 1, t, d));
                }
                t = if i - s > 16 { i - 1 } else { s };
            }
        } else {
            match stack.pop() {
                None => {
                    insertsort(a, lt);
                    return;
                }
                Some((l, r, dd)) => {
                    s = l;
                    t = r;
                    d = dd;
                }
            }
        }
    }
}

struct Bin {
    path: String,
    out: Option<BgzfOut>,
    buf: Vec<u8>,
    count: usize,
}

impl Bin {
    fn write(&mut self, b: &Record) -> Result<(), ()> {
        b.write_bam(&mut self.buf)?;
        self.count += 1;
        if self.buf.len() >= 1 << 16 {
            let r = self.out.as_mut().unwrap().write_bam_records(&self.buf);
            self.buf.clear();
            r.map_err(|_| ())?;
        }
        Ok(())
    }
}

fn usage(n_files: i64, store: i64) -> i32 {
    crate::usage::print(&crate::usage::collate(n_files, store), false, 1)
}

fn atoi(a: &[u8]) -> i64 {
    crate::getopt::strtol(a, 10).0 as i32 as i64
}

pub fn collate_main(args: &[Vec<u8>]) -> i32 {
    let mut longs = global_longs(b'@' as i32, 2003);
    longs.push(lo("no-PG", No, 1));
    let (mut n_files, mut clevel, mut is_stdout, mut is_un, mut fast, mut store) = (64i64, DEF_CLEVEL, false, false, false, 10000i64);
    let mut no_pg = false;
    let mut output_file: Option<String> = None;
    let mut prefix: Option<String> = None;
    let mut out_fmt: Option<bool> = None;
    let mut oo = OutOpts::default();
    let mut nthreads = 0usize;
    let mut reference: Option<String> = None;
    let mut filter: Option<Vec<u8>> = None;
    let p = match getopt_long(args, "n:l:uOo:@:fr:T:", &longs) {
        Ok(p) => p,
        Err(_) => return usage(n_files, store),
    };
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        match c {
            c if c == b'n' as i32 => n_files = atoi(&a),
            c if c == b'l' as i32 => clevel = atoi(&a),
            c if c == b'u' as i32 => is_un = true,
            c if c == b'O' as i32 => is_stdout = true,
            c if c == b'o' as i32 => output_file = Some(String::from_utf8_lossy(&a).into_owned()),
            c if c == b'f' as i32 => fast = true,
            c if c == b'r' as i32 => store = atoi(&a),
            c if c == b'T' as i32 => prefix = Some(String::from_utf8_lossy(&a).into_owned()),
            1 => no_pg = true,
            c if c == b'@' as i32 => match parse_int(&a) {
                Some(v) => nthreads = v.max(0) as usize,
                None => return usage(n_files, store),
            },
            2003 => {
                if oo.output_fmt(&a).is_err() {
                    return usage(n_files, store);
                }
                match parse_out_fmt(&a) {
                    Some(f) => out_fmt = Some(f),
                    None => {
                        eprintln!("samtools collate: output format not supported by this port");
                        return 1;
                    }
                }
            }
            2004 if oo.output_fmt_option(&a).is_err() => return usage(n_files, store),
            2002 => match crate::alnout::input_fmt_option("collate", &a, &mut reference, &mut filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => return usage(n_files, store),
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            },
            2005 => reference = Some(String::from_utf8_lossy(&a).into_owned()),
            2008 => {
                if !crate::hts::parse_verbosity(&a) {
                    return usage(n_files, store);
                }
            }
            2004 | 2007 => {}
            // --input-fmt too: '-' in SAM_OPT_GLOBAL_OPTIONS, getopt_long's '?'
            _ => return usage(n_files, store),
        }
    }
    if is_un {
        clevel = 0;
    }
    let ops = &p.operands;
    if ops.len() >= 2 {
        prefix = Some(String::from_utf8_lossy(&ops[1]).into_owned());
    }
    if ops.is_empty() {
        // samtools collate alone on a terminal: the usage on stdout, without the message
        let err = args.len() > 1 || !std::io::IsTerminal::is_terminal(&std::io::stdin());
        if err {
            eprintln!("collate: no input filename specified.");
        }
        return crate::usage::print(&crate::usage::collate(n_files, store), !err, 1);
    }
    if !(prefix.is_some() || is_stdout || output_file.is_some()) {
        return usage(n_files, store);
    }
    if is_stdout && output_file.is_some() {
        eprintln!("collate: -o and -O options cannot be used together.");
        return usage(n_files, store);
    }
    if n_files < 1 {
        eprintln!("collate: -n number of files must be greater than 0.");
        return usage(n_files, store);
    }
    let prefix = match prefix {
        Some(p) => p,
        None => {
            let pid = std::process::id();
            match output_file.as_deref() {
                Some(o) if o != "-" => format!("{o}.collate{pid:x}"),
                _ => format!("{}/collate{pid:x}", std::env::var("TMPDIR").unwrap_or_else(|_| "/tmp".into())),
            }
        }
    };
    let fn_in = String::from_utf8_lossy(&ops[0]).into_owned();
    match bamshuf(&fn_in, n_files as usize, &prefix, clevel, is_stdout, output_file.as_deref(), fast, store, out_fmt, &oo, nthreads, no_pg, reference.as_deref(), filter.as_deref()) {
        Ok(()) => 0,
        Err(()) => 1,
    }
}

#[allow(clippy::too_many_arguments)]
fn bamshuf(
    fn_in: &str,
    n_files: usize,
    pre: &str,
    clevel: i64,
    is_stdout: bool,
    output_file: Option<&str>,
    fast: bool,
    store_max: i64,
    out_fmt: Option<bool>,
    oo: &OutOpts,
    nthreads: usize,
    no_pg: bool,
    reference: Option<&str>,
    filter: Option<&[u8]>,
) -> Result<(), ()> {
    let mut rd = AlnIn::open_ref(fn_in, nthreads, reference).map_err(|e| eprintln!("samtools collate: Cannot open input file \"{fn_in}\": {}", crate::hts::strerror_text(match &e { crate::samin::OpenErr::Io(e) => e.raw_os_error().unwrap_or(2) })))?;
    // samtools opens its temporary files with the filter too; every record in them has passed it.
    rd.set_filter(filter);
    if nthreads > 0 {
        rd.set_cram_threads(nthreads, crate::cram::qsize_pool(nthreads));
    }
    let mut h = rd.read_header().map_err(|_| eprintln!("Couldn't read header for '{fn_in}'"))?;
    {
        let hr = h.hrecs_mut().map_err(|_| eprintln!("samtools collate: failed to update HD line"))?;
        match hr.find_type_id(b"HD", None, b"") {
            Some(hd) => hr.vupdate(hd, &[(b"SO", b"unsorted"), (b"GO", b"query")]),
            None => hr
                .vadd(*b"HD", &[], &[(b"VN", b"1.6"), (b"SO", b"unsorted"), (b"GO", b"query")])
                .map_err(|_| eprintln!("samtools collate: failed to update HD line"))?,
        }
    }
    let level = if (0..=9).contains(&clevel) { clevel } else { DEF_CLEVEL } as u8;
    // The output: <prefix>.bam, the -o file (format from its extension, level appended), or stdout.
    let (path, bam): (String, bool) = if !is_stdout && output_file.is_none() {
        (format!("{pre}.{}", if out_fmt == Some(false) { "sam" } else { "bam" }), out_fmt.unwrap_or(true))
    } else if let Some(o) = output_file {
        // modew "w" + sam_open_mode(extension) + level: only a .bam name gives BAM; .sam, other names and "-" SAM.
        (o.to_string(), out_fmt.unwrap_or(ext_is_bam(o) == Some(true)))
    } else {
        ("-".to_string(), out_fmt.unwrap_or(true))
    };
    if crate::alnout::output_is_input("collate", &path, [fn_in]) {
        return Err(());
    }
    let mut fpw = AlnOut::open_opts(&path, bam, Some(level), nthreads, oo).map_err(|e| {
        if is_stdout {
            eprintln!("samtools collate: Cannot open standard output: {e}");
        } else {
            eprintln!("samtools collate: Cannot open output file \"{pre}.bam\": {e}");
        }
    })?;
    if !no_pg && h.add_pg_line(Some(&crate::arg_list())).is_err() {
        eprintln!("samtools collate: failed to add PG line to header");
        return Err(());
    }
    fpw.header(&h).map_err(|_| eprintln!("samtools collate: Couldn't write header"))?;
    let mut hdr_bytes = Vec::new();
    h.write_bam(&mut hdr_bytes).map_err(|_| ())?;
    let mut bins: Vec<Bin> = Vec::with_capacity(n_files);
    let mut counter = 0u32;
    // On failure samtools closes its temporary files and leaves them in place.
    let cleanup = |bins: &mut Vec<Bin>| {
        for b in bins.iter_mut() {
            if let Some(mut o) = b.out.take() {
                let _ = o.write_bam_records(&b.buf);
                let _ = o.finish();
            }
        }
    };
    // With -@ the temporary files share the thread pool (hts_set_opt(fpt[i], HTS_OPT_THREAD_POOL)). Without it they
    // are compressed on one thread beside the reading (the same blocks: only where the work is done differs).
    let pool = Some(crate::out::Deflater::shared(nthreads.max(1), Some(1)));
    for _ in 0..n_files {
        loop {
            let path = format!("{pre}.{counter:04}.bam");
            counter += 1;
            match std::fs::OpenOptions::new().write(true).create_new(true).open(&path) {
                Ok(f) => {
                    let w: Box<dyn io::Write + Send> = Box::new(io::BufWriter::with_capacity(1 << 16, f));
                    let mut out = match &pool {
                        Some(d) => BgzfOut::on(d, w),
                        None => BgzfOut::new(w, Some(1), 0),
                    };
                    if out.write_all(&hdr_bytes).and_then(|_| out.flush_block()).is_err() {
                        eprintln!("samtools collate: Couldn't write header to intermediate file \"{path}\"");
                        cleanup(&mut bins);
                        return Err(());
                    }
                    bins.push(Bin { path, out: Some(out), buf: Vec::new(), count: 0 });
                    break;
                }
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => {
                    eprintln!("samtools collate: Cannot open intermediate file \"{path}\": {e}");
                    cleanup(&mut bins);
                    return Err(());
                }
            }
        }
    }
    let to_bin = |bins: &mut Vec<Bin>, b: &Record| -> Result<(), ()> {
        let x = hash_x31_wang(b.qname()) as usize % n_files;
        bins[x].write(b).map_err(|_| eprintln!("samtools collate: Couldn't write to intermediate file \"{}\"", bins[x].path))
    };
    let mut read_err = false;
    if fast {
        let size = store_max.max(2) as usize;
        let mut items: Vec<Record> = vec![Record::default(); size];
        let mut written = vec![true; size];
        let mut index = 0usize;
        let mut stored: HashMap<Vec<u8>, usize> = HashMap::new();
        loop {
            match rd.read(&h, &mut items[index]) {
                Ok(true) => {}
                Ok(false) => break,
                Err(_) => {
                    read_err = true;
                    break;
                }
            }
            let flag = items[index].flag;
            let readflag = flag & 0xc0;
            if flag & 0x900 == 0 && (readflag == 0x40 || readflag == 0x80) {
                let name = items[index].qname().to_vec();
                match stored.get(&name).copied() {
                    None => {
                        stored.insert(name, index);
                        written[index] = false;
                        index += 1;
                        if index >= size {
                            index = 0;
                        }
                        if !written[index] {
                            if to_bin(&mut bins, &items[index]).is_err() {
                                cleanup(&mut bins);
                                return Err(());
                            }
                            written[index] = true;
                            if stored.remove(items[index].qname()).is_none() {
                                eprintln!("[collate] ERROR: stored value not in hash.");
                                cleanup(&mut bins);
                                return Err(());
                            }
                        }
                    }
                    Some(si) => {
                        let (r1, r2) = if flag & 0x40 != 0 { (index, si) } else { (si, index) };
                        if fpw.write(&h, &items[r1]).is_err() || fpw.write(&h, &items[r2]).is_err() {
                            eprintln!("[collate] ERROR: could not write r1 alignment.");
                            cleanup(&mut bins);
                            return Err(());
                        }
                        written[index] = true;
                        written[si] = true;
                        stored.remove(&name);
                    }
                }
            }
        }
        for i in 0..size {
            if !written[i] {
                if to_bin(&mut bins, &items[i]).is_err() {
                    cleanup(&mut bins);
                    return Err(());
                }
                stored.remove(items[i].qname());
            }
        }
    } else {
        let mut b = Record::default();
        loop {
            match rd.read(&h, &mut b) {
                Ok(true) => {}
                Ok(false) => break,
                Err(_) => {
                    read_err = true;
                    break;
                }
            }
            if to_bin(&mut bins, &b).is_err() {
                cleanup(&mut bins);
                return Err(());
            }
        }
    }
    if read_err {
        eprintln!("Error reading input file");
        cleanup(&mut bins);
        let _ = fpw.close();
        return Err(());
    }
    for bin in bins.iter_mut() {
        let mut out = bin.out.take().unwrap();
        let ok = out.write_bam_records(&bin.buf).is_ok() && out.finish().is_ok();
        bin.buf = Vec::new();
        if !ok {
            eprintln!("Error on closing '{}'", bin.path);
            return Err(());
        }
    }
    drop(rd);
    let lt = |x: &(u32, usize), y: &(u32, usize), recs: &[Record]| -> bool {
        if x.0 < y.0 {
            return true;
        }
        if x.0 == y.0 {
            let (a, b) = (&recs[x.1], &recs[y.1]);
            match a.qname().cmp(b.qname()) {
                std::cmp::Ordering::Less => return true,
                std::cmp::Ordering::Equal => return (a.flag >> 6 & 3) < (b.flag >> 6 & 3),
                _ => return false,
            }
        }
        false
    };
    for i in 0..bins.len() {
        let c = bins[i].count;
        let path = bins[i].path.clone();
        let src = open_src(&path).map_err(|e| eprintln!("samtools collate: Couldn't open \"{path}\": {e}"))?;
        let mut r = Bgzf::new(src, nthreads);
        let th = Header::read(&mut r).map_err(|_| eprintln!("Error reading '{path}'"))?;
        let mut recs: Vec<Record> = Vec::with_capacity(c);
        for _ in 0..c {
            let mut b = Record::default();
            match sam_read1(&mut r, &th, &mut b) {
                Ok(true) => recs.push(b),
                _ => {
                    eprintln!("Error reading '{path}'");
                    return Err(());
                }
            }
        }
        drop(r);
        let _ = std::fs::remove_file(&path);
        let mut a: Vec<(u32, usize)> = recs.iter().enumerate().map(|(j, b)| (hash_x31_wang(b.qname()), j)).collect();
        ks_introsort(&mut a, &|x, y| lt(x, y, &recs));
        for &(_, j) in &a {
            fpw.write(&h, &recs[j]).map_err(|_| eprintln!("samtools collate: Error writing to output"))?;
        }
    }
    fpw.close().map_err(|_| eprintln!("Error on closing output"))
}
