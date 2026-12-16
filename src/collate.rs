//! samtools collate (bamshuf.c): reads spread over temporary BAMs by a hash of their name, each file then sorted by
//! (hash, name, read number) with htslib's ks_introsort and written out; -f pairs primary reads on the fly.

use std::collections::HashMap;
use std::io;

use crate::alnout::{AlnOut, OutOpts, ext_is_bam, global_longs, parse_out_fmt};
use crate::bam::{Header, Record};
use crate::getopt::{GetoptError, HasArg::*, getopt_long, lo, parse_int};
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

/// Collate's temporary files: `n` BGZF BAMs `<prefix>.NNNN.bam` (level 1, or on a shared pool), a read going to the
/// one its name's hash picks; `drain` then reads each file back, sorts it by (hash, name, read number) and hands the
/// reads on in that order, deleting the file. `fastq-parts` keeps one set per part.
pub struct Bins {
    bins: Vec<Bin>,
    // the second pass: the file being given out, its order, the place in it, the next file
    recs: Vec<Record>,
    order: Vec<(u32, usize)>,
    at: usize,
    next_bin: usize,
}

impl Bins {
    pub fn create(pre: &str, n_files: usize, hdr_bytes: &[u8], pool: Option<&crate::out::SharedDeflater>) -> Result<Bins, ()> {
        let mut me = Bins { bins: Vec::with_capacity(n_files), recs: Vec::new(), order: Vec::new(), at: 0, next_bin: 0 };
        let mut counter = 0u32;
        for _ in 0..n_files {
            loop {
                let path = format!("{pre}.{counter:04}.bam");
                counter += 1;
                match std::fs::OpenOptions::new().write(true).create_new(true).open(&path) {
                    Ok(f) => {
                        let w: Box<dyn io::Write + Send> = Box::new(io::BufWriter::with_capacity(1 << 16, f));
                        let mut out = match pool {
                            Some(d) => BgzfOut::on(d, w),
                            None => BgzfOut::new(w, Some(1), 0),
                        };
                        if out.write_all(hdr_bytes).and_then(|_| out.flush_block()).is_err() {
                            eprintln!("samtools collate: Couldn't write header to intermediate file \"{path}\"");
                            me.abandon();
                            return Err(());
                        }
                        me.bins.push(Bin { path, out: Some(out), buf: Vec::new(), count: 0 });
                        break;
                    }
                    Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                    Err(e) => {
                        eprintln!("samtools collate: Cannot open intermediate file \"{path}\": {e}");
                        me.abandon();
                        return Err(());
                    }
                }
            }
        }
        Ok(me)
    }

    /// The read into the file of its name's hash.
    pub fn push(&mut self, b: &Record) -> Result<(), ()> {
        let n = self.bins.len();
        let x = hash_x31_wang(b.qname()) as usize % n;
        let bin = &mut self.bins[x];
        bin.write(b).map_err(|_| eprintln!("samtools collate: Couldn't write to intermediate file \"{}\"", bin.path))
    }

    /// On failure samtools closes its temporary files and leaves them in place.
    pub fn abandon(&mut self) {
        for b in self.bins.iter_mut() {
            if let Some(mut o) = b.out.take() {
                let _ = o.write_bam_records(&b.buf);
                let _ = o.finish();
            }
        }
    }

    /// The end of the first pass: every file written out and closed.
    pub fn close(&mut self) -> Result<(), ()> {
        for bin in self.bins.iter_mut() {
            let mut out = bin.out.take().unwrap();
            let ok = out.write_bam_records(&bin.buf).is_ok() && out.finish().is_ok();
            bin.buf = Vec::new();
            if !ok {
                eprintln!("Error on closing '{}'", bin.path);
                return Err(());
            }
        }
        Ok(())
    }

    /// The second pass: each file in turn read whole (on `nthreads`), deleted, sorted and given to `out` in order.
    pub fn drain(&mut self, nthreads: usize, out: &mut dyn FnMut(&Record) -> Result<(), ()>) -> Result<(), ()> {
        let mut b = Record::default();
        while self.next_into(nthreads, &mut b)? {
            out(&b)?;
        }
        Ok(())
    }

    /// The second pass one read at a time: the next read in collate's output order moved into `b`; Ok(false) after
    /// the last file.
    pub fn next_into(&mut self, nthreads: usize, b: &mut Record) -> Result<bool, ()> {
        while self.at == self.order.len() {
            if self.next_bin == self.bins.len() {
                self.recs = Vec::new();
                self.order = Vec::new();
                self.at = 0;
                return Ok(false);
            }
            self.recs = Vec::new(); // one file in memory at a time, as samtools
            self.load(self.next_bin, nthreads)?;
            self.next_bin += 1;
        }
        let j = self.order[self.at].1;
        self.at += 1;
        std::mem::swap(b, &mut self.recs[j]);
        Ok(true)
    }

    /// File `i` read back, deleted, and sorted by (hash, name, read number) with htslib's ks_introsort.
    fn load(&mut self, i: usize, nthreads: usize) -> Result<(), ()> {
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
        let c = self.bins[i].count;
        let path = self.bins[i].path.clone();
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
        self.recs = recs;
        self.order = a;
        self.at = 0;
        Ok(())
    }
}

fn usage(n_files: i64, store: i64) -> i32 {
    eprint!(
        "Usage: samtools collate [options...] <in.bam> [<prefix>]\n\nOptions:\n      -O       Output to stdout\n      -o       Output file name (use prefix if not set)\n      -u       Uncompressed BAM output\n      -f       Fast (only primary alignments)\n      -r       Working reads stored (with -f) [{store}]\n      -l INT   Compression level [{DEF_CLEVEL}]\n      -n INT   Number of temporary files [{n_files}]\n      -T PREFIX\n               Write temporary files to PREFIX.nnnn.bam\n      --no-PG  do not add a PG line\n  <prefix> is required unless the -o or -O options are used.\n"
    );
    1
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
    let p = match getopt_long(args, "n:l:uOo:@:fr:T:", &longs) {
        Ok(p) => p,
        Err(GetoptError::Unknown(..)) | Err(GetoptError::MissingArg) => return usage(n_files, store),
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
            2002 | 2005 => {
                if let Some(r) = crate::alnout::in_reference(c, &a) {
                    reference = Some(r);
                }
            }
            2008 => {
                if !crate::hts::parse_verbosity(&a) {
                    return usage(n_files, store);
                }
            }
            2001 | 2004 | 2007 => {}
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
        eprintln!("collate: no input filename specified.");
        return usage(n_files, store);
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
    match bamshuf(&fn_in, n_files as usize, &prefix, clevel, is_stdout, output_file.as_deref(), fast, store, out_fmt, &oo, nthreads, no_pg, reference.as_deref()) {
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
) -> Result<(), ()> {
    let mut rd = AlnIn::open_ref(fn_in, nthreads, reference).map_err(|_| eprintln!("samtools collate: Cannot open input file \"{fn_in}\": No such file or directory"))?;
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
    // With -@ the temporary files share the thread pool (hts_set_opt(fpt[i], HTS_OPT_THREAD_POOL)).
    let pool = if nthreads > 0 { Some(crate::out::Deflater::shared(nthreads, Some(1))) } else { None };
    let mut bins = Bins::create(pre, n_files, &hdr_bytes, pool.as_ref())?;
    let cleanup = |bins: &mut Bins| bins.abandon();
    let to_bin = |bins: &mut Bins, b: &Record| -> Result<(), ()> { bins.push(b) };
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
    bins.close()?;
    drop(rd);
    bins.drain(nthreads, &mut |b| fpw.write(&h, b).map_err(|_| eprintln!("samtools collate: Error writing to output")))?;
    fpw.close().map_err(|_| eprintln!("Error on closing output"))
}
