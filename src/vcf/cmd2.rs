//! bcftools index, sort, concat and filter (the Go port's cmd/bcftools other.go).

use super::cmd::*;
use super::csi::{build_index, find_index, write_index_file, Loaded};
use super::filter::*;
use super::hdr::*;
use super::io::*;
use super::rec::*;
use std::io::Write;

pub fn main_index(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'c', "csi", false),
        o(b't', "tbi", false),
        o(b'f', "force", false),
        o(b'm', "min-shift", true),
        o(b's', "stats", false),
        o(b'n', "nrecords", false),
        o(b'a', "all", false),
        o(0, "threads", true),
        o(b'v', "verbosity", true),
        o(b'o', "output", true),
        o(0, "output-file", true),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return super::usage::fail(&e, super::usage::INDEX, 1),
    };
    let (mut force, mut tbi) = (false, false);
    let mut min_shift = 14;
    let mut stats = 0;
    let mut out = String::new();
    let mut n_threads = 0i32;
    for (n, a) in ps {
        match n.as_str() {
            "c" => tbi = false,
            "t" => {
                tbi = true;
                min_shift = 0;
            }
            "f" => force = true,
            "m" => match a.parse() {
                Ok(v) => min_shift = v,
                Err(_) => return fail(&format!("Could not parse argument: --min-shift {}\n", a)),
            },
            "s" => stats |= 1,
            "n" => stats |= 2,
            "a" => stats |= 4,
            "o" | "output-file" => out = a,
            "threads" => n_threads = crate::getopt::strtol(a.as_bytes(), 10).0 as i32,
            "v" => {
                if let Err(m) = super::cmd::apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            _ => {}
        }
    }
    if min_shift == 0 {
        tbi = true;
    }
    if stats > 2 && stats & 1 != 0 && stats & 2 != 0 {
        return fail1("[E::main_vcfindex] expected only one of --stats or --nrecords options\n");
    }
    if tbi && min_shift > 0 {
        return fail1("[E::main_vcfindex] min-shift option only expected for CSI indices \n");
    }
    if !(0..=30).contains(&min_shift) {
        return fail1(&format!("[E::main_vcfindex] expected min_shift in range [0,30] ({})\n", min_shift));
    }
    // no file: the standard input, unless it is a terminal
    let fname = match rest.first() {
        Some(f) => f.clone(),
        None if super::usage::stdin_is_tty() => return super::usage::fail("", super::usage::INDEX, 1),
        None => "-".to_string(),
    };
    if stats != 0 {
        return index_stats(&fname, stats);
    }
    let mut idx_fn = out;
    if idx_fn.is_empty() {
        if fname == "-" {
            return fail1("[E::main_vcfindex] must specify an output path for index file when reading VCF/BCF from stdin\n");
        }
        idx_fn = format!("{}{}", fname, if tbi { ".tbi" } else { ".csi" });
    }
    if !force {
        if let (Ok(st), Ok(sf)) = (std::fs::metadata(&idx_fn), std::fs::metadata(&fname)) {
            if let (Ok(ti), Ok(tf)) = (st.modified(), sf.modified()) {
                if tf <= ti {
                    return fail1(&format!(
                        "[E::main_vcfindex] the index file exists. Please use '-f' to overwrite {}\n",
                        idx_fn
                    ));
                }
            }
        }
        // bgzf_open + bgzf_compression: the first bytes only, so that nothing is read (or reported) at the end of
        // the data before the check below.
        let head = crate::hts::open_src(&fname).and_then(|mut s| s.peek(18).map(|h| h.to_vec()));
        let Ok(head) = head else { return fail(&format!("index: failed to open {}\n", fname)) };
        if !(head.len() >= 18 && head[0] == 0x1f && head[1] == 0x8b && head[3] & 4 != 0 && &head[12..16] == b"BC\x02\x00") {
            return fail(&format!("index: the file is not BGZF compressed, cannot index: {}\n", fname));
        }
        if crate::hts::check_eof_path(&fname) != 1 {
            return fail(&format!("index: the input is probably truncated, use -f to index anyway: {}\n", fname));
        }
    }
    match build_index(&fname, min_shift, n_threads) {
        Err(-2) => fail(&format!("index: failed to open \"{}\"\n", fname)),
        Err(-3) => fail(&format!("index: \"{}\" is in a format that cannot be usefully indexed\n", fname)),
        Err(_) => fail(&format!("index: failed to create index for \"{}\"\n", fname)),
        Ok(data) => {
            if write_index_file(&idx_fn, &data).is_err() {
                return fail(&format!("index: failed to create index for \"{}\"\n", fname));
            }
            0
        }
    }
}

fn index_stats(fname: &str, stats: i32) -> i32 {
    let r = match Reader::open(fname) {
        Ok(r) => Some(r),
        Err((r, _)) => {
            if stats & 1 != 0 {
                return fail(&format!("Could not read {}\n", fname));
            }
            r
        }
    };
    // vcf_index_stats: bcf_index_load for a name ending in .bcf, tbx_index_load for one in .vcf.gz (both exact
    // case), else bcf_index_load and, when it fails, tbx_index_load; each finds its index as hts_idx_check_local
    // does and warns when it is older than the file (hts_idx_load3).
    let load = |tbi: bool| {
        let p = crate::index::idx_check_local(fname, if tbi { Some(".tbi") } else { None })?;
        crate::index::idx_stale_check(fname, &p);
        Loaded::load(&p)
    };
    let ext = fname.rfind('.');
    let (l, tbx) = if fname.ends_with(".bcf") {
        (load(false), false)
    } else if fname.ends_with(".vcf.gz") && ext.is_some_and(|e| e > 4) {
        (load(true), true)
    } else {
        match load(false) {
            Some(l) => (Some(l), false),
            None => (load(true), true),
        }
    };
    let Some(l) = l else {
        return fail(&format!("No index file could be found for '{}'. Use 'bcftools index' to create one\n", fname));
    };
    // the header is read only for -s: an index from bcf_index_load names no contigs without it
    if !tbx && stats & 1 == 0 {
        eprintln!("Warning: cannot determine contig names given the .csi index alone");
    }
    let names = l.tbx_names();
    let nseq = names.as_ref().map(|n| n.len()).unwrap_or(l.refs.len());
    let stdout = crate::out::open_out(None).unwrap();
    let mut w = std::io::BufWriter::new(stdout);
    let mut sum = 0u64;
    // vcf_index_stats reads the header only for -s: without it no contig is named from it, nor has a length
    let hdr = if stats & 1 != 0 { r.as_ref().map(|r| &r.header) } else { None };
    for tid in 0..nseq {
        let (recs, _, ok) = l.meta_bin_stats(tid as i32);
        sum += recs;
        if stats & 2 != 0 || (recs == 0 && stats & 4 == 0) {
            continue;
        }
        let name: Vec<u8> = match (&names, hdr) {
            (Some(ns), _) => ns[tid].clone(),
            (None, Some(h)) if tid < h.ctgs.len() => h.ctgs[tid].clone(),
            _ => b"n/a".to_vec(),
        };
        let mut length = b".".to_vec();
        if let Some(h) = hdr {
            for hr in &h.hrecs {
                if hr.typ == HL_CTG as i32 {
                    if let Some(k) = hr.find_key(b"ID") {
                        if hr.vals[k] == name {
                            if let Some(lk) = hr.find_key(b"length") {
                                length = hr.vals[lk].clone();
                            }
                        }
                    }
                }
            }
        }
        let _ = w.write_all(&name);
        let _ = w.write_all(b"\t");
        let _ = w.write_all(&length);
        if ok {
            let _ = writeln!(w, "\t{}", recs);
        } else {
            let _ = w.write_all(b"\t.\n");
        }
    }
    if stats & 2 != 0 {
        let _ = writeln!(w, "{}", sum);
    }
    let _ = w.flush();
    0
}


/// bcf_translate for headers with the same lines (ids may differ).
fn translate(src: &Header, dst: &Header, r: &mut Record) {
    if src.ids == dst.ids && src.ctgs == dst.ctgs {
        return;
    }
    r.rid = dst.rid(src.ctg_name(r.rid));
    for f in r.flt.iter_mut() {
        *f = dst.id(&src.ids[*f as usize]);
    }
    for f in r.info.iter_mut() {
        f.key = dst.id(&src.ids[f.key as usize]);
    }
    for f in r.fmt.iter_mut() {
        f.id = dst.id(&src.ids[f.id as usize]);
    }
    r.repack();
}

pub fn main_concat(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'a', "allow-overlaps", false),
        o(b'D', "remove-duplicates", false),
        o(b'd', "rm-dups", true),
        o(b'f', "file-list", true),
        o(b'n', "naive", false),
        o(0, "naive-force", false),
        o(b'o', "output", true),
        o(b'O', "output-type", true),
        o(0, "no-version", false),
        o(0, "threads", true),
        o(b'v', "verbose", true),
        o(b'v', "verbosity", true),
        o(b'W', "write-index", false),
        o(b'h', "", true),
        o(b'?', "", false),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return super::usage::fail(&e, super::usage::CONCAT, 1),
    };
    let (mut out, mut otype, mut flist) = (String::new(), String::new(), String::new());
    let (mut naive, mut no_version, mut trust, mut overlaps) = (false, false, false, false);
    // --naive's view of -O: whether one was given, and the type it last named (FT_VCF by default).
    let (mut explicit, mut naive_type) = (false, 'v');
    let mut verbose = true;
    let (mut remove_dups, mut n_threads, mut index) = (None::<String>, 0i32, None);
    for (n, a) in ps {
        match n.as_str() {
            "o" => out = a,
            "O" => {
                match parse_otype(&a) {
                    Ok((Some(c), _)) => naive_type = c,
                    Ok(_) => {}
                    Err(e) => return fail(&e),
                }
                explicit = true;
                otype = a
            }
            "f" => flist = a,
            "n" => naive = true,
            "naive-force" => (naive, trust) = (true, true),
            "a" => overlaps = true,
            "no-version" => no_version = true,
            "d" => remove_dups = Some(a),
            "D" => remove_dups = Some("exact".into()),
            "W" => match IndexFmt::parse(&a) {
                Ok(f) => index = Some(f),
                Err(e) => return fail(&e),
            },
            "threads" => n_threads = crate::getopt::strtol(a.as_bytes(), 0).0 as i32,
            // args->verbose (strtol base 0): 0 or 1 only; 1 prints the progress lines (concat_files).
            "v" => {
                let (v, k) = crate::getopt::strtol(a.as_bytes(), 0);
                if (k == 0 && !a.is_empty()) || (k != 0 && k != a.len()) || !(0..=1).contains(&v) {
                    return fail("Error: currently only --verbose 0 or --verbose 1 is supported\n");
                }
                verbose = v != 0;
            }
            "h" | "?" => return super::usage::fail("", super::usage::CONCAT, 1),
            _ => {}
        }
    }
    let mut files: Vec<String> = rest;
    if !flist.is_empty() {
        let Some(l) = read_list(&flist, true) else { return fail(&format!("Could not read the file: {}\n", flist)) };
        files = l.into_iter().map(|x| String::from_utf8_lossy(&x).into_owned()).collect();
    }
    if files.is_empty() {
        return super::usage::fail("", super::usage::CONCAT, 1);
    }
    if remove_dups.is_some() && !overlaps {
        return fail("The -D option is supported only with -a\n");
    }
    if naive {
        if index.is_some() {
            return fail(&format!("Error: cannot --write-index in the {} mode\n", if trust { "--naive-force" } else { "--naive" }));
        }
        if overlaps {
            return fail("The option --naive cannot be combined with --allow-overlaps\n");
        }
        let ot = explicit.then_some((naive_type == 'v' || naive_type == 'z', naive_type == 'z' || naive_type == 'b'));
        return concat_naive(&files, &out, trust, ot, verbose);
    }
    let o = ConcatOpts { out, otype, no_version, verbose, allow_overlaps: overlaps, remove_dups, n_threads, index };
    concat_files(args, &files, &o)
}

/// What failed in `open_with_header`: hts_open or bcf_hdr_read.
pub enum OpenStage {
    File,
    Header,
}

/// hts_open + bcf_hdr_read for concat and sort, with htslib's messages.
pub fn open_with_header(f: &str) -> Result<Reader, OpenStage> {
    match Reader::open(f) {
        Ok(r) => Ok(r),
        Err((None, OpenErr::Io(e))) => {
            if std::fs::metadata(f).is_ok_and(|m| m.is_dir()) {
                // it opens, and reading it fails
                warn(&format!("[E::hts_hopen] Failed to open file {f}"));
            }
            hts_open_error(f, &e);
            Err(OpenStage::File)
        }
        Err((None, _)) => Err(OpenStage::File),
        Err((Some(r), OpenErr::Format | OpenErr::Empty)) if !r.detected => {
            warn("[E::bcf_hdr_read] Input is not detected as bcf or vcf format");
            Err(OpenStage::Header)
        }
        Err((Some(_), _)) => Err(OpenStage::Header),
    }
}

/// open_with_header for concat: Err is the start of its own message.
fn concat_open(f: &str) -> Result<Reader, &'static str> {
    open_with_header(f).map_err(|e| match e {
        OpenStage::File => "Failed to open: ",
        OpenStage::Header => "Failed to parse header: ",
    })
}

struct ConcatOpts {
    out: String,
    otype: String,
    no_version: bool,
    verbose: bool,
    allow_overlaps: bool,
    remove_dups: Option<String>,
    n_threads: i32,
    index: Option<IndexFmt>,
}

/// vcfconcat.c init_data and concat() without --naive. The headers are read first ("Checking the headers ..."):
/// merged (bcf_hdr_merge), with the same samples in each. Each file is then copied as it is, its lines verbatim when
/// VCF goes to VCF, else as records translated to the merged header, and a chromosome met again after another one
/// stops it (error(), so what htslib still buffered of the output is lost). A read error ends a file quietly, as
/// hts_getline/bcf_read loops do. --verbose 1 (the default) names each file with the time it took.
fn concat_files(args: &[String], files: &[String], o: &ConcatOpts) -> i32 {
    if o.verbose {
        eprintln!("Checking the headers and starting positions of {} files", files.len());
    }
    let mut oh: Option<Header> = None;
    for f in files {
        let r = match concat_open(f) {
            Ok(r) => r,
            Err(m) => return fail(&format!("{m}{}\n", f)),
        };
        match oh.as_mut() {
            None => oh = Some(Header::parse(&r.header.format(false)).unwrap_or_else(|| r.header.dup())),
            Some(h) => h.merge(&r.header),
        }
        let h = oh.as_ref().unwrap();
        if r.header.n_samples() != h.n_samples() {
            return fail(&format!(
                "Different number of samples in {}. Perhaps \"bcftools merge\" is what you are looking for?\n",
                f
            ));
        }
        if r.header.samples != h.samples {
            return fail(&format!(
                "Different sample names in {}. Perhaps \"bcftools merge\" is what you are looking for?\n",
                f
            ));
        }
    }
    let mut h = oh.unwrap();
    if !o.no_version {
        append_version(&mut h, args, "concat");
    }
    let (mode, level) = match out_mode(&o.otype, &o.out) {
        Ok(x) => x,
        Err(e) => return fail(&e),
    };
    let mut w = match Writer::create(&o.out, mode, level, o.n_threads) {
        Ok(w) => w,
        Err(e) => return fail(&format!("{}: {}\n", o.out, e)),
    };
    w.will_index(o.index);
    let _ = w.write_header(&h);
    if let Err(e) = w.init_index(&h, &o.out, "-") {
        w.abandon();
        return fail(&e);
    }
    if o.allow_overlaps {
        if let Some(d) = &o.remove_dups
            && !matches!(d.as_str(), "snps" | "indels" | "both" | "any" | "all" | "none" | "exact")
        {
            w.abandon();
            return fail(&format!("The -D string \"{}\" not recognised.\n", d));
        }
        // bcf_sr_add_reader with require_index.
        for f in files {
            let why = match Reader::open_sr(f) {
                Err(_) => "unknown file type",
                Ok(r) if r.comp != Comp::Bgzf => "not compressed with bgzip",
                Ok(r) if find_index(f, r.is_bcf).is_none() => "could not load index",
                Ok(_) => continue,
            };
            w.abandon();
            return fail(&format!("Failed to open {}: {}\n", f, why));
        }
        w.abandon();
        return fail("concat: --allow-overlaps (-a) is not supported by this port\n");
    }
    let mut seen = vec![false; h.n_ctg()];
    let mut prev_chr = -1i32;
    let mut rec = Record::default();
    for f in files {
        let t0 = std::time::Instant::now();
        if o.verbose {
            eprint!("Concatenating {}", f);
        }
        let mut r = match concat_open(f) {
            Ok(r) => r,
            Err(m) => {
                w.abandon();
                return fail(&format!("\n{m}{}\n", f));
            }
        };
        r.set_threads(o.n_threads);
        if !r.is_bcf && matches!(mode, 'v' | 'z') && o.index.is_none() {
            // VCF to VCF: each line as it is (hts_getline), checked by its CHROM and POS only.
            let mut buf = Vec::new();
            while let Ok(Some(line)) = r.read_raw_line() {
                let tab = line.iter().position(|&c| c == b'\t').unwrap_or(line.len());
                let name = &line[..tab];
                let chr = h.rid(name);
                if chr < 0 {
                    w.abandon();
                    return fail(&format!(
                        "\nThe sequence \"{}\" not defined in the header: {}\n(Quick workaround: index the file.)\n",
                        String::from_utf8_lossy(name),
                        f
                    ));
                }
                if prev_chr != chr && seen[chr as usize] {
                    w.abandon();
                    return fail(&format!(
                        "\nThe chromosome block {} is not contiguous, consider running with -a.\n",
                        String::from_utf8_lossy(name)
                    ));
                }
                let (pos, used) = crate::getopt::strtol(line.get(tab + 1..).unwrap_or(&[]), 10);
                if used == 0 {
                    w.abandon();
                    return fail(&format!("Could not parse line: {}\n", String::from_utf8_lossy(line)));
                }
                // The C means to check the order here, but never sets prev_pos, which stays -1, and its pos is an int:
                // what stops is a position below zero, as one past 2^31 becomes.
                if ((pos as i32).wrapping_sub(1)) < -1 {
                    w.abandon();
                    return fail(&format!(
                        "\nThe chromosome block {} is not sorted, consider running with -a.\n",
                        String::from_utf8_lossy(name)
                    ));
                }
                seen[chr as usize] = true;
                prev_chr = chr;
                buf.clear();
                buf.extend_from_slice(line);
                buf.push(b'\n');
                if w.write_raw(&buf).is_err() {
                    w.abandon();
                    return fail(&format!("\nFailed to write {} bytes\n", buf.len() - 1));
                }
            }
        } else {
            while let Ok(true) = r.read(&mut rec) {
                rec.unpack();
                translate(&r.header, &h, &mut rec);
                if rec.rid >= 0 && (rec.rid as usize) < seen.len() {
                    if prev_chr != rec.rid && seen[rec.rid as usize] {
                        w.abandon();
                        return fail(&format!(
                            "\nThe chromosome block {} is not contiguous, consider running with -a.\n",
                            String::from_utf8_lossy(h.ctg_name(rec.rid))
                        ));
                    }
                    if rec.pos < -1 {
                        // as above, with the record's 64-bit position
                        w.abandon();
                        return fail(&format!(
                            "\nThe chromosome block {} is not sorted, consider running with -a.\n",
                            String::from_utf8_lossy(h.ctg_name(rec.rid))
                        ));
                    }
                    seen[rec.rid as usize] = true;
                }
                prev_chr = rec.rid;
                if w.write(&h, &mut rec).is_err() {
                    w.abandon();
                    return fail("\nFailed to write\n");
                }
            }
        }
        if o.verbose {
            eprintln!("\t{:.6} seconds", t0.elapsed().as_secs_f64());
        }
    }
    let w = match w.index_done(&format!("Error: close failed .. {}\n", if o.out.is_empty() { "-" } else { &o.out })) {
        Ok(w) => w,
        Err(e) => return fail(&e),
    };
    if w.close().is_err() {
        return 1;
    }
    0
}

/// hts_open's message for a file it cannot open, as htslib prints it.
pub fn hts_open_error(fname: &str, e: &std::io::Error) {
    let m = e.to_string();
    let m = match m.find(" (os error ") {
        Some(i) => m[..i].to_string(),
        None => m,
    };
    warn(&format!("[E::hts_open_format] Failed to open file \"{}\" : {}", fname, m));
}

/// _check_hrecs (vcfconcat.c): each FILTER/INFO/FORMAT/contig line of hdr0 must be in hdr at the same IDX.
fn naive_check_hrecs(hdr0: &Header, hdr: &Header, fname0: &str, fname: &str) -> Result<(), String> {
    for hrec0 in &hdr0.hrecs {
        let hl = hrec0.typ as usize;
        if hrec0.typ < 0 || !matches!(hl, HL_FLT | HL_INFO | HL_FMT | HL_CTG) {
            continue;
        }
        let Some(itag) = hrec0.find_key(b"ID") else { continue };
        let id = &hrec0.vals[itag];
        let typ = match hl {
            HL_FLT => "FILTER",
            HL_INFO => "INFO",
            HL_FMT => "FORMAT",
            _ => "contig",
        };
        let ids = String::from_utf8_lossy(id);
        let Some(hrec) = hdr.get_hrec_by_id(hl, id) else {
            return Err(format!("Cannot use --naive, incompatible headers, the tag {}/{} not present in {}\n", typ, ids, fname));
        };
        let (Some(idx0), Some(idx)) = (hrec0.find_key(b"IDX"), hrec.find_key(b"IDX")) else {
            return Err(format!("fixme: unexpected IDX<0 for {}/{} in {} or {}\n", typ, ids, fname0, fname));
        };
        if hrec0.vals[idx0] != hrec.vals[idx] {
            return Err(format!(
                "Cannot use --naive, use --naive-force instead: different order the tag {}/{} in {} vs {}\n",
                typ, ids, fname0, fname
            ));
        }
    }
    Ok(())
}

/// naive_concat_check_headers (vcfconcat.c): the same samples in the same order, every file BGZF-compressed, and the
/// FILTER/INFO/FORMAT/contig lines at the same dictionary index both ways, so the records need no translation.
fn naive_check_headers(files: &[String]) -> Result<(), String> {
    eprint!("Checking the headers of {} files.\n", files.len());
    let mut hdr0: Option<Header> = None;
    for fname in files {
        let r = match Reader::open(fname) {
            Ok(r) => r,
            Err((None, OpenErr::Io(e))) => {
                hts_open_error(fname, &e);
                return Err(format!("Failed to open: {}\n", fname));
            }
            Err((_, OpenErr::Empty)) | Err((_, OpenErr::Format)) => {
                warn("[E::bcf_hdr_read] Input is not detected as bcf or vcf format");
                return Err(format!("Failed to parse header: {}\n", fname));
            }
            Err(_) => return Err(format!("Failed to parse header: {}\n", fname)),
        };
        let Some(h0) = &hdr0 else {
            hdr0 = Some(r.header);
            continue;
        };
        let hdr = &r.header;
        if h0.n_samples() != hdr.n_samples() {
            return Err(format!(
                "Cannot concatenate, different number of samples: {} vs {} in {} vs {}\n",
                h0.n_samples(),
                hdr.n_samples(),
                files[0],
                fname
            ));
        }
        if h0.samples != hdr.samples {
            return Err(format!("Cannot concatenate, different samples in {} vs {}\n", files[0], fname));
        }
        if r.comp != Comp::Bgzf {
            return Err("The --naive option works only for compressed BCFs or VCFs, sorry :-/\n".into());
        }
        naive_check_hrecs(h0, hdr, &files[0], fname)?;
        naive_check_hrecs(hdr, h0, fname, &files[0])?;
    }
    eprint!("Done, the headers are compatible.\n");
    Ok(())
}

/// One input read as bgzf_read_block and bgzf_raw_read read it.
struct NaiveIn {
    f: std::io::BufReader<std::fs::File>,
    dec: libdeflater::Decompressor,
}

impl NaiveIn {
    /// The next block whole (None at the end of the file), as bgzf_raw_read takes it: the 18-byte header checked,
    /// then BSIZE+1 bytes. Err is the message (without its file name) of naive_concat's loop.
    fn raw_block(&mut self, buf: &mut Vec<u8>) -> Result<bool, String> {
        buf.clear();
        buf.resize(18, 0);
        let n = read_up_to(&mut self.f, &mut buf[..18]);
        if n == 0 {
            return Ok(false);
        }
        let h = &buf[..];
        let ok = n == 18
            && h[0] == 31
            && h[1] == 139
            && h[2] == 8
            && (h[3] & 4) != 0
            && u16::from_le_bytes([h[10], h[11]]) == 6
            && h[12] == b'B'
            && h[13] == b'C'
            && u16::from_le_bytes([h[14], h[15]]) == 2;
        if !ok {
            return Err("Could not parse the header of a bgzf block".into());
        }
        let nblock = u16::from_le_bytes([h[16], h[17]]) as usize + 1;
        if nblock < 18 {
            return Err(format!("malformed:{}", nblock));
        }
        buf.resize(nblock, 0);
        let k = read_up_to(&mut self.f, &mut buf[18..]);
        if 18 + k != nblock {
            return Err(format!("short:{}", nblock));
        }
        Ok(true)
    }

    /// bgzf_read_block: the next block decompressed (empty at the end of the file); None on an error.
    fn read_block(&mut self, raw: &mut Vec<u8>, out: &mut Vec<u8>) -> Option<()> {
        out.clear();
        if !self.raw_block(raw).ok()? {
            return Some(());
        }
        let n = raw.len();
        if n < 26 {
            return None;
        }
        let isize = u32::from_le_bytes([raw[n - 4], raw[n - 3], raw[n - 2], raw[n - 1]]) as usize;
        if isize > 65536 {
            return None;
        }
        let xlen = u16::from_le_bytes([raw[10], raw[11]]) as usize;
        let start = 12 + xlen;
        if start > n - 8 {
            return None;
        }
        out.resize(isize, 0);
        let k = self.dec.deflate_decompress(&raw[start..n - 8], out).ok()?;
        if k != isize || libdeflater::crc32(out) != u32::from_le_bytes([raw[n - 8], raw[n - 7], raw[n - 6], raw[n - 5]]) {
            return None;
        }
        Some(())
    }
}

fn read_up_to(f: &mut impl std::io::Read, buf: &mut [u8]) -> usize {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(_) => break,
        }
    }
    n
}

/// --naive and --naive-force (naive_concat, vcfconcat.c): after the header check (not with --naive-force), the first
/// file's header and the data each file's header block shares are compressed anew; the rest of every file is copied
/// block by block as it is, without its EOF blocks. `otype` is -O's (VCF, compressed) when one was given.
fn concat_naive(files: &[String], out: &str, trust: bool, otype: Option<(bool, bool)>, verbose: bool) -> i32 {
    if !trust && let Err(e) = naive_check_headers(files) {
        return fail(&e);
    }
    let path = if out.is_empty() || out == "-" { None } else { Some(out) };
    let sink: Box<dyn Write + Send> = match path {
        None => Box::new(crate::out::RawStdout::new()),
        Some(p) => match std::fs::File::create(p) {
            Ok(f) => Box::new(f),
            Err(e) => return fail(&format!("{}: {}\n", out, e)),
        },
    };
    let mut bw = crate::out::BgzfOut::new(Box::new(HFile::new(sink, path)), None, 0);
    // error(): bcftools exits without closing its output, so what hFILE still buffers is lost.
    let die = |bw: crate::out::BgzfOut, m: String| {
        std::mem::forget(bw);
        fail(&m)
    };
    let (mut raw, mut blk) = (Vec::new(), Vec::new());
    let mut file_types = 0;
    for (i, fname) in files.iter().enumerate() {
        let t0 = std::time::Instant::now();
        if verbose {
            eprint!("Concatenating {}", fname);
        }
        let f = match std::fs::File::open(fname) {
            Ok(f) => f,
            Err(e) => {
                hts_open_error(fname, &e);
                return die(bw, format!("\nFailed to open: {}\n", fname));
            }
        };
        let mut inp = NaiveIn { f: std::io::BufReader::with_capacity(1 << 16, f), dec: libdeflater::Decompressor::new() };
        // hts_open's detection: BGZF by the block header, VCF by the decompressed text, anything else is "BCF" here.
        let mut head = [0u8; 18];
        let n = read_up_to(&mut inp.f, &mut head);
        let bgzf = n >= 18 && head[0] == 0x1f && head[1] == 0x8b && head[3] & 4 != 0 && &head[12..16] == b"BC\x02\x00";
        if !bgzf {
            return die(bw, "\nThe --naive option works only for compressed BCFs or VCFs\n".into());
        }
        {
            use std::io::Seek;
            let _ = inp.f.seek(std::io::SeekFrom::Start(0));
        }
        let first = inp.read_block(&mut raw, &mut blk);
        let is_vcf = blk.starts_with(b"##fileformat=VCF");
        file_types |= if is_vcf { 1 } else { 2 };
        if file_types == 3 {
            return die(bw, "\nThe --naive option works only for compressed files of the same type, all BCFs or all VCFs\n".into());
        }
        if let Some((ovcf, ogz)) = otype {
            if ovcf != is_vcf {
                return die(bw, "\nThe --naive option works only for the output of the same type, all BCFs or all VCFs\n".into());
            }
            if !ogz {
                return die(bw, "\nThe --naive option works only for the output of the same compression type\n".into());
            }
        }
        if first.is_none() || blk.is_empty() {
            return die(bw, format!("\nFailed to read {}: Undefined error: 0\n", fname));
        }
        // nskip: where the data start in the current block (blk); blk empties where bgzf resets a block read to its end.
        let mut nskip;
        if !is_vcf {
            // bgzf_read of the magic and length, then of the header text, across blocks.
            let mut hdr: Vec<u8> = Vec::new();
            let mut pos = 0usize;
            let take = |want: usize, inp: &mut NaiveIn, raw: &mut Vec<u8>, blk: &mut Vec<u8>, pos: &mut usize, dst: &mut Vec<u8>| -> bool {
                let mut need = want;
                while need > 0 {
                    if *pos >= blk.len() {
                        if inp.read_block(raw, blk).is_none() || blk.is_empty() {
                            return false;
                        }
                        *pos = 0;
                    }
                    let k = need.min(blk.len() - *pos);
                    dst.extend_from_slice(&blk[*pos..*pos + k]);
                    *pos += k;
                    need -= k;
                }
                true
            };
            if !take(9, &mut inp, &mut raw, &mut blk, &mut pos, &mut hdr) {
                return die(bw, format!("\nFailed to read the BCF header in {}\n", fname));
            }
            if &hdr[..5] != b"BCF\x02\x02" {
                return die(bw, format!("\nInvalid BCF magic string in {}\n", fname));
            }
            let l = u32::from_le_bytes([hdr[5], hdr[6], hdr[7], hdr[8]]) as usize;
            if !take(l, &mut inp, &mut raw, &mut blk, &mut pos, &mut hdr) {
                return die(bw, format!("\nFailed to read the BCF header in {}\n", fname));
            }
            if i == 0 && bw.write_all(&hdr).is_err() {
                return die(bw, format!("\nFailed to write {} bytes to {}\n", 9, out));
            }
            if pos >= blk.len() {
                blk.clear();
                pos = 0;
            }
            nskip = pos;
        } else {
            // print_vcf_gz_header: up to the first line that does not start with '#'.
            let mut tmp: Vec<u8> = Vec::new();
            if blk[0] != b'#' {
                return die(bw, format!("Could not parse the header, expected '#', found '{}'\n", blk[0] as char));
            }
            nskip = 1;
            let mut err = false;
            loop {
                if blk[nskip] == b'\n' {
                    nskip += 1;
                    if nskip >= blk.len() {
                        tmp.extend_from_slice(&blk[..nskip]);
                        if inp.read_block(&mut raw, &mut blk).is_none() {
                            err = true;
                            break;
                        }
                        if blk.is_empty() {
                            break;
                        }
                        nskip = 0;
                    }
                    if blk[nskip] != b'#' {
                        tmp.extend_from_slice(&blk[..nskip]);
                        break;
                    }
                }
                nskip += 1;
                if nskip >= blk.len() {
                    tmp.extend_from_slice(&blk);
                    if inp.read_block(&mut raw, &mut blk).is_none() {
                        err = true;
                        break;
                    }
                    if blk.is_empty() {
                        break;
                    }
                    nskip = 0;
                }
            }
            if err {
                return die(bw, format!("\nError reading {}\n", fname));
            }
            if i == 0 && bw.write_all(&tmp).is_err() {
                return die(bw, format!("Failed to write {} bytes\n", tmp.len()));
            }
        }
        if blk.len() > nskip && bw.write_all(&blk[nskip..]).is_err() {
            return die(bw, "\nError: -1\n".into());
        }
        if bw.flush_block().is_err() {
            return die(bw, "\nError: -1\n".into());
        }
        loop {
            match inp.raw_block(&mut raw) {
                Ok(false) => break,
                Ok(true) => {}
                Err(e) => {
                    let m = if let Some(n) = e.strip_prefix("malformed:") {
                        format!(
                            "\nError: malformed bgzf block in {}: block size {} out of valid range [18,{}]\n",
                            fname, n, 0x10000
                        )
                    } else if let Some(n) = e.strip_prefix("short:") {
                        format!("\nCould not read {} bytes: {}\n", n, fname)
                    } else {
                        format!("\nCould not parse the header of a bgzf block: {}\n", fname)
                    };
                    return die(bw, m);
                }
            }
            if raw.len() == 28 && raw[..] == crate::hts::BGZF_EOF {
                continue;
            }
            if bw.write_raw(&raw).is_err() {
                return die(bw, format!("\nWrite failed, wrote -1 instead of {} bytes.\n", raw.len()));
            }
        }
        if verbose {
            eprint!("\t{:.6} seconds\n", t0.elapsed().as_secs_f64());
        }
    }
    if bw.finish().is_err() {
        return fail(&format!("Error: {}\n", "Input/output error"));
    }
    0
}

pub fn main_filter(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'e', "exclude", true),
        o(b'i', "include", true),
        o(b'S', "set-GTs", true),
        o(b's', "soft-filter", true),
        o(b'm', "mode", true),
        o(b'o', "output", true),
        o(b'O', "output-type", true),
        o(0, "no-version", false),
        o(b'r', "regions", true),
        o(b'R', "regions-file", true),
        o(b't', "targets", true),
        o(b'T', "targets-file", true),
        o(0, "regions-overlap", true),
        o(0, "targets-overlap", true),
        o(0, "threads", true),
        o(b'W', "write-index", false),
        o(b'v', "verbosity", true),
        o(b'h', "", false),
        o(b'?', "", false),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        Err(e) => return super::usage::fail(&e, super::usage::FILTER, 1),
    };
    let (mut incl, mut excl, mut set_gt, mut soft, mut mode, mut out, mut otype, mut regions, mut targets) = (
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
        String::new(),
    );
    let (mut reg_file, mut tgt_file, mut no_version, mut n_threads, mut index) = (false, false, false, 0i32, None);
    let (mut reg_ov, mut tgt_ov) = (1, 0);
    for (n, a) in ps {
        match n.as_str() {
            "threads" => n_threads = crate::getopt::strtol(a.as_bytes(), 0).0 as i32,
            "e" => excl = a,
            "i" => incl = a,
            "S" => set_gt = a,
            "s" => soft = a,
            "m" => mode = a,
            "o" => out = a,
            "O" => otype = a,
            "no-version" => no_version = true,
            "r" => (regions, reg_file) = (a, false),
            "R" => (regions, reg_file) = (a, true),
            "t" => (targets, tgt_file) = (a, false),
            "T" => (targets, tgt_file) = (a, true),
            "regions-overlap" | "targets-overlap" => match super::cmd::parse_overlap(&n, &a) {
                Ok(x) if n == "regions-overlap" => reg_ov = x,
                Ok(x) => tgt_ov = x,
                Err(e) => return fail(&e),
            },
            "W" => match IndexFmt::parse(&a) {
                Ok(f) => index = Some(f),
                Err(e) => return fail(&e),
            },
            "v" => {
                if let Err(m) = super::cmd::apply_verbosity(&a) {
                    return fail(&m);
                }
            }
            "h" | "?" => return super::usage::fail("", super::usage::FILTER, 1),
            _ => {}
        }
    }
    if rest.is_empty() && super::usage::stdin_is_tty() {
        return super::usage::fail("", super::usage::FILTER, 1);
    }
    let fname = rest.first().cloned().unwrap_or_else(|| "-".into());
    let mut src = match Source::open(&fname, &regions, reg_file, &targets, tgt_file) {
        Ok(s) => s,
        Err(e) => return fail(&format!("{}\n", e)),
    };
    src.r.inflate_on(n_threads);
    (src.reg_overlap, src.tgt_overlap) = (reg_ov, tgt_ov);
    let expr = if incl.is_empty() { excl.clone() } else { incl.clone() };
    let mut filt = None;
    if !expr.is_empty() {
        match Filter::new(&src.r.header, expr.as_bytes()) {
            Ok(f) => filt = Some(f),
            Err(e) => return fail(&format!("{}\n", e)),
        }
    }
    let mut fail_id = -1;
    if !soft.is_empty() && filt.is_some() {
        let h = &mut src.r.header;
        let mut name = soft.clone();
        if name == "+" {
            let mut i = 1;
            loop {
                name = format!("Filter{}", i);
                let id = h.id(name.as_bytes());
                if id < 0 || h.id_hrec(id, HL_FLT).is_none() {
                    break;
                }
                i += 1;
            }
        }
        let id = h.id(name.as_bytes());
        if id < 0 || h.id_hrec(id, HL_FLT).is_none() {
            let line = format!(
                "##FILTER=<ID={},Description=\"Set if {}: {}\">",
                name,
                if !excl.is_empty() { "true" } else { "not true" },
                expr
            );
            h.append(line.as_bytes());
        }
        fail_id = h.id(name.as_bytes());
    }
    if !no_version {
        append_version(&mut src.r.header, args, "filter");
    }
    let (md, level) = match out_mode(&otype, &out) {
        Ok(x) => x,
        Err(e) => return fail(&e),
    };
    let mut w = match Writer::create(&out, md, level, n_threads) {
        Ok(w) => w,
        Err(e) => return fail(&format!("{}: {}\n", out, e)),
    };
    w.will_index(index);
    let _ = w.write_header(&src.r.header);
    if let Err(e) = w.init_index(&src.r.header, &out, "-") {
        w.abandon();
        return fail(&e);
    }
    let mut rec = Record::default();
    while src.next(&mut rec) {
        let h = &src.r.header;
        let mut pass = true;
        let mut spass: Option<Vec<bool>> = None;
        if let Some(f) = filt.as_mut() {
            pass = f.test(h, &mut rec);
            spass = f.smpl_pass.clone();
            if !excl.is_empty() {
                pass = !pass;
            }
        }
        if !soft.is_empty() || !set_gt.is_empty() || pass {
            rec.unpack();
            if pass {
                if rec.flt.is_empty() {
                    rec.flt = vec![0];
                    rec.repack();
                }
            } else if !soft.is_empty() {
                if mode == "+" {
                    if !rec.flt.contains(&fail_id) {
                        let mut nf: Vec<i32> = rec.flt.iter().copied().filter(|&f| f != 0).collect();
                        nf.push(fail_id);
                        rec.flt = nf;
                    }
                } else {
                    rec.flt = vec![fail_id];
                }
                rec.repack();
            }
            if !set_gt.is_empty() {
                set_genotypes(h, &mut rec, pass, spass.as_deref(), !excl.is_empty(), &set_gt);
            }
            if w.write(h, &mut rec).is_err() {
                // error() exits before the output is closed
                w.abandon();
                eprintln!("[main_vcffilter] Error: cannot write to {}", if out.is_empty() { "-" } else { &out });
                return 255;
            }
        }
    }
    if src.err || src.r.no_eof {
        // error() exits before the output is closed: what htslib still had buffered never reaches it.
        w.abandon();
        return src.finish(false);
    }
    let w = match w.index_done(&format!("Error: close failed .. {}\n", if out.is_empty() { "-" } else { &out })) {
        Ok(w) => w,
        Err(e) => return fail(&e),
    };
    if w.close().is_err() {
        return 255;
    }
    src.finish(false)
}

/// vcffilter.c set_genotypes.
fn set_genotypes(h: &Header, r: &mut Record, pass_site: bool, spass: Option<&[bool]>, exclude: bool, mode: &str) {
    if h.n_samples() == 0 {
        return;
    }
    if let Some(sp) = spass {
        let np = sp.iter().filter(|&&p| p).count();
        if np == h.n_samples() && !exclude {
            return;
        }
        if np == 0 && exclude {
            return;
        }
    } else if pass_site {
        return;
    }
    r.unpack();
    let gt_id = h.id(b"GT");
    let Some(gi) = r.fmt.iter().position(|f| f.id == gt_id) else { return };
    let an_id = h.id(b"AN");
    let ac_id = h.id(b"AC");
    let mut an = 0i64;
    let mut has_an = false;
    if let Some(f) = r.info.iter().find(|f| f.key == an_id) {
        if f.len == 1 && f.typ != BT_FLOAT && f.typ != BT_CHAR {
            an = get_int(f.typ, &f.data, 0);
            has_an = an != INT32_MISSING as i64;
        }
    }
    let mut ac: Vec<i64> = Vec::new();
    let mut has_ac = false;
    if let Some(acf) = r.info.iter().find(|f| f.key == ac_id) {
        if acf.typ != BT_FLOAT && acf.typ != BT_CHAR && acf.len == r.n_allele - 1 {
            has_ac = true;
            ac = (0..acf.len).map(|k| get_int(acf.typ, &acf.data, k)).collect();
        }
    }
    let gt = &r.fmt[gi];
    let mut vals: Vec<i32> = (0..r.n_sample * gt.n)
        .map(|k| {
            let v = get_int(gt.typ, &gt.data, k) as i32;
            if gt.typ == BT_INT8 && v == INT32_MISSING { -128 } else { v }
        })
        .collect();
    let gn = gt.n;
    for s in 0..r.n_sample {
        if let Some(sp) = spass {
            let mut p = sp[s];
            if exclude {
                p = !p;
            }
            if p {
                continue;
            }
        }
        for j in 0..gn {
            let v = vals[s * gn + j];
            if v == INT32_VEC_END {
                break;
            }
            if mode == "." {
                if v >> 1 != 0 {
                    let ial = (v >> 1) - 1;
                    if has_ac && ial > 0 && (ial as usize) < r.n_allele {
                        ac[ial as usize - 1] -= 1;
                    }
                    an -= 1;
                }
                vals[s * gn + j] = 0;
            } else {
                let ial = (v >> 1) - 1;
                if v >> 1 == 0 {
                    an += 1;
                } else if has_ac && ial > 0 && (ial as usize) < r.n_allele {
                    ac[ial as usize - 1] -= 1;
                }
                vals[s * gn + j] = 2;
            }
        }
    }
    let (d, t) = enc_ints(&vals);
    r.fmt[gi].data = d;
    r.fmt[gi].typ = t;
    if has_an {
        let (d, t) = enc_ints(&[an as i32]);
        if let Some(f) = r.info.iter_mut().find(|f| f.key == an_id) {
            f.data = d;
            f.typ = t;
            f.len = 1;
        }
    }
    if has_ac {
        let a: Vec<i32> = ac.iter().map(|&v| v as i32).collect();
        let (d, t) = enc_ints(&a);
        if let Some(f) = r.info.iter_mut().find(|f| f.key == ac_id) {
            f.data = d;
            f.typ = t;
            f.len = a.len();
        }
    }
    r.repack();
}
