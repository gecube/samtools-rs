//! samtools faidx (faidx.c) over htslib faidx.c: fai_build_core (the FASTA/FASTQ state machine
//! and its line rules), fai_save, the .gzi of a BGZF FASTA (bgzf_index_dump), fai_read,
//! fai_get_val/fai_retrieve, reverse complement and line wrapping.

use std::collections::HashMap;
use std::io::{BufRead, Write};

use crate::getopt::{getopt_long, lo, strtol, HasArg::*};
use crate::hts::{Compression, detect_path};
use crate::out::open_out;
use crate::region::{HTS_POS_MAX, parse_region_with};

#[derive(Clone, Copy, PartialEq)]
enum Fmt {
    None,
    Fasta,
    Fastq,
}

#[derive(Clone)]
struct Ent {
    id: usize,
    len: u64,
    line_blen: u64,
    line_extra: u32,
    seq_offset: u64,
    qual_offset: u64,
}

struct Fai {
    names: Vec<Vec<u8>>,
    hash: HashMap<Vec<u8>, Ent>,
    format: Fmt,
}

impl Fai {
    fn new() -> Self {
        Fai { names: Vec::new(), hash: HashMap::new(), format: Fmt::None }
    }

    /// fai_insert_index
    fn insert(&mut self, name: &[u8], len: u64, line_len: u64, line_blen: u64, seq_offset: u64, qual_offset: u64) -> Result<(), ()> {
        let max = HTS_POS_MAX as u64;
        if line_len > max || line_blen > max {
            hts_err!("[E::fai_insert_index] Malformed line: length out of bounds");
            return Err(());
        }
        if line_len < line_blen {
            hts_err!("[E::fai_insert_index] Malformed line: width ({line_len}) less than base count ({line_blen})");
            return Err(());
        }
        if line_len - line_blen > u32::MAX as u64 {
            hts_err!("[E::fai_insert_index] Malformed line: difference between width and base count too large");
            return Err(());
        }
        if self.hash.contains_key(name) {
            hts_warn!(
                "[W::fai_insert_index] Ignoring duplicate sequence \"{}\" at byte offset {seq_offset}",
                String::from_utf8_lossy(name)
            );
            return Ok(());
        }
        let e = Ent { id: self.names.len(), len, line_blen, line_extra: (line_len - line_blen) as u32, seq_offset, qual_offset };
        self.names.push(name.to_vec());
        self.hash.insert(name.to_vec(), e);
        Ok(())
    }

    /// fai_save
    fn save(&self) -> Vec<u8> {
        let mut o = Vec::new();
        for n in &self.names {
            let x = &self.hash[n];
            o.extend_from_slice(n);
            let tail = if self.format == Fmt::Fasta {
                format!("\t{}\t{}\t{}\t{}\n", x.len, x.seq_offset, x.line_blen, x.line_blen + x.line_extra as u64)
            } else {
                format!(
                    "\t{}\t{}\t{}\t{}\t{}\n",
                    x.len,
                    x.seq_offset,
                    x.line_blen,
                    x.line_blen + x.line_extra as u64,
                    x.qual_offset
                )
            };
            o.extend_from_slice(tail.as_bytes());
        }
        o
    }
}

#[inline]
fn isgraph(c: u8) -> bool {
    c > b' ' && c <= b'~'
}
#[inline]
fn isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// fai_build_core over the (uncompressed) bytes.
fn build_core(d: &[u8]) -> Result<Fai, ()> {
    let mut idx = Fai::new();
    let mut p = 0usize;
    let getc = |p: &mut usize| -> i32 {
        if *p < d.len() {
            *p += 1;
            d[*p - 1] as i32
        } else {
            -1
        }
    };
    #[derive(PartialEq)]
    enum St {
        Out,
        Name,
        Seq,
        SeqEnd,
        Qual,
    }
    let mut state = St::Out;
    let mut read_done = false;
    let mut line_num = 1u64;
    let mut name: Vec<u8> = Vec::new();
    let (mut seq_offset, mut qual_offset, mut seq_len, mut qual_len) = (0u64, 0u64, 0u64, 0u64);
    let (mut char_len, mut cl, mut line_len, mut ll) = (0u64, 0u64, 0u64, 0u64);
    let fail = |m: String| -> Result<Fai, ()> {
        hts_err!("[E::fai_build_core] {m}");
        Err(())
    };
    loop {
        let mut c = getc(&mut p);
        if c < 0 {
            break;
        }
        match state {
            St::Out => match c as u8 {
                b'>' => {
                    if idx.format == Fmt::Fastq {
                        return fail(format!("Found '>' in a FASTQ file, error at line {line_num}"));
                    }
                    idx.format = Fmt::Fasta;
                    state = St::Name;
                }
                b'@' => {
                    if idx.format == Fmt::Fasta {
                        return fail(format!("Found '@' in a FASTA file, error at line {line_num}"));
                    }
                    idx.format = Fmt::Fastq;
                    state = St::Name;
                }
                b'\r' => {
                    if getc(&mut p) == b'\n' as i32 {
                        line_num += 1;
                    } else {
                        return fail(format!("Format error, carriage return not followed by new line at line {line_num}"));
                    }
                }
                b'\n' => line_num += 1,
                _ => return fail(format!("Format error, unexpected character at line {line_num}")),
            },
            St::Name => {
                if read_done {
                    idx.insert(&name, seq_len, line_len, char_len, seq_offset, qual_offset)?;
                    read_done = false;
                }
                name.clear();
                loop {
                    let ch = c as u8;
                    if !isspace(ch) {
                        name.push(ch);
                    } else if !name.is_empty() || ch == b'\n' {
                        break;
                    }
                    c = getc(&mut p);
                    if c < 0 {
                        break;
                    }
                }
                if c < 0 {
                    return fail(format!("The last entry '{}' has no sequence at line {line_num}", String::from_utf8_lossy(&name)));
                }
                if c != b'\n' as i32 {
                    loop {
                        c = getc(&mut p);
                        if c < 0 || c == b'\n' as i32 {
                            break;
                        }
                    }
                }
                state = St::Seq;
                seq_len = 0;
                qual_len = 0;
                char_len = 0;
                line_len = 0;
                seq_offset = p as u64;
                line_num += 1;
            }
            St::Seq => {
                if idx.format == Fmt::Fasta {
                    if c == b'\n' as i32 {
                        state = St::Out;
                        line_num += 1;
                        continue;
                    } else if c == b'>' as i32 {
                        state = St::Name;
                        continue;
                    }
                } else if idx.format == Fmt::Fastq {
                    if c == b'+' as i32 {
                        state = St::Qual;
                        loop {
                            c = getc(&mut p);
                            if c < 0 || c == b'\n' as i32 {
                                break;
                            }
                        }
                        qual_offset = p as u64;
                        line_num += 1;
                        continue;
                    } else if c == b'\n' as i32 {
                        return fail(format!("Inlined empty line is not allowed in sequence at line {line_num}"));
                    }
                }
                ll = 0;
                cl = 0;
                if idx.format == Fmt::Fasta {
                    read_done = true;
                }
                loop {
                    ll += 1;
                    if isgraph(c as u8) {
                        cl += 1;
                    }
                    c = getc(&mut p);
                    if c < 0 || c == b'\n' as i32 {
                        break;
                    }
                }
                ll += 1;
                seq_len += cl;
                if line_len == 0 {
                    line_len = ll;
                    char_len = cl;
                } else if line_len > ll {
                    state = if idx.format == Fmt::Fasta { St::Out } else { St::SeqEnd };
                } else if line_len < ll {
                    return fail(format!(
                        "Different line length in sequence '{}' at line {line_num}",
                        String::from_utf8_lossy(&name)
                    ));
                }
                line_num += 1;
            }
            St::SeqEnd => {
                if c == b'+' as i32 {
                    state = St::Qual;
                    loop {
                        c = getc(&mut p);
                        if c < 0 || c == b'\n' as i32 {
                            break;
                        }
                    }
                    qual_offset = p as u64;
                    line_num += 1;
                } else {
                    return fail(format!("Format error, expecting '+', got '{}' at line {line_num}", c as u8 as char));
                }
            }
            St::Qual => {
                if c == b'\n' as i32 {
                    if !read_done {
                        return fail(format!("Inlined empty line is not allowed in quality at line {line_num}"));
                    }
                    state = St::Out;
                    line_num += 1;
                    continue;
                } else if c == b'@' as i32 && read_done {
                    state = St::Name;
                    continue;
                }
                ll = 0;
                cl = 0;
                loop {
                    ll += 1;
                    if isgraph(c as u8) {
                        cl += 1;
                    }
                    c = getc(&mut p);
                    if c < 0 || c == b'\n' as i32 {
                        break;
                    }
                }
                ll += 1;
                qual_len += cl;
                if line_len < ll {
                    return fail(format!("Quality line length too long at line {line_num}"));
                } else if qual_len == seq_len {
                    read_done = true;
                } else if qual_len > seq_len {
                    return fail(format!("Quality length longer than sequence at line {line_num}"));
                } else if line_len > ll {
                    return fail(format!("Quality line length too short at line {line_num}"));
                }
                line_num += 1;
            }
        }
    }
    let _ = (ll, cl);
    if read_done {
        idx.insert(&name, seq_len, line_len, char_len, seq_offset, qual_offset)?;
    } else {
        return fail(format!("File truncated at line {line_num}"));
    }
    Ok(idx)
}

/// The FASTA bytes as htslib's bgzf reader yields them, and for BGZF the (compressed,
/// uncompressed) start of every non-empty block, and whether the last block had data (no EOF block).
fn load_bytes(path: &str) -> Result<(Vec<u8>, Option<Vec<(u64, u64)>>, bool), String> {
    let (_, comp) = detect_path(path).map_err(|e| e.to_string())?;
    match comp {
        Compression::None => std::fs::read(path).map(|d| (d, None, false)).map_err(|e| e.to_string()),
        Compression::Gzip => Err("Cannot index files compressed with gzip, please use bgzip".into()),
        Compression::Bgzf => {
            let f = std::fs::File::open(path).map_err(|e| e.to_string())?;
            let mut r = noodles_bgzf::io::Reader::new(f);
            let mut data = Vec::new();
            let mut offs = Vec::new();
            loop {
                let buf = r.fill_buf().map_err(|e| e.to_string())?;
                if buf.is_empty() {
                    break;
                }
                let n = buf.len();
                let caddr = r.virtual_position().compressed();
                offs.push((caddr, data.len() as u64));
                data.extend_from_slice(r.fill_buf().map_err(|e| e.to_string())?);
                r.consume(n);
            }
            // The last block's ISIZE, the file's last four bytes: 0 when it was empty, as the EOF block is.
            let mut isize = [0u8; 4];
            let len = r.get_ref().metadata().map_err(|e| e.to_string())?.len();
            let absent = len >= 4 && {
                use std::os::unix::fs::FileExt;
                r.get_ref().read_exact_at(&mut isize, len - 4).is_ok() && isize != [0; 4]
            };
            Ok((data, Some(offs), absent))
        }
    }
}

/// bgzf_index_dump: entry count, then (compressed, uncompressed) for every block but the first.
/// findings/noodles-bgzf-no-gzi-builder.md: noodles-bgzf cannot build a .gzi itself.
fn gzi_bytes(offs: &[(u64, u64)]) -> Vec<u8> {
    let mut o = Vec::new();
    let n = offs.len().saturating_sub(1) as u64;
    o.extend_from_slice(&n.to_le_bytes());
    for &(c, u) in offs.iter().skip(1) {
        o.extend_from_slice(&c.to_le_bytes());
        o.extend_from_slice(&u.to_le_bytes());
    }
    o
}

/// fai_path for a local reference: the part after `##idx##`, else `FA.fai`, built (fai_build3) when it is missing,
/// or when a `.gz`/`.bgzf` FASTA has no `.gzi` (hts_idx_check_local). None when the build fails.
pub fn fai_path(fa: &str) -> Option<String> {
    if let Some(i) = fa.find("##idx##") {
        return Some(fa[i + 7..].to_string());
    }
    let exists = |p: &str| std::fs::metadata(p).is_ok();
    let fai = format!("{fa}.fai");
    let gzi_ok = !(fa.ends_with(".gz") || fa.ends_with(".bgzf")) || exists(&format!("{fa}.gzi"));
    if !(exists(&fai) && gzi_ok) && build3(fa, Some(&fai), None).is_err() {
        hts_err!("[E::fai_path] Failed to build index file for reference file '{fa}'");
        return None;
    }
    Some(fai)
}

/// fai_build(fa): the .fai (and .gzi) next to the FASTA, with htslib's messages.
pub fn fai_build(fa: &str) -> Result<(), ()> {
    build3(fa, None, None)
}

/// fai_build3: writes the .fai (and .gzi for BGZF input), with htslib's messages.
fn build3(path: &str, fnfai: Option<&str>, fngzi: Option<&str>) -> Result<(), ()> {
    if let Err(e) = std::fs::File::open(path) {
        hts_err!("[E::fai_build3_core] Failed to open the file {path} : {}", strerror_of(&e));
        return Err(());
    }
    let (data, offs, eof_absent) = match load_bytes(path) {
        Ok(x) => x,
        Err(e) => {
            if e.starts_with("Cannot index files compressed with gzip") {
                // fai_build_core cannot read a gzip stream through the BGZF block index it builds
                hts_err!("[E::fai_build_core] File truncated at line 1");
            }
            hts_err!("[E::fai_build3_core] {e}");
            return Err(());
        }
    };
    let fai = build_core(&data)?;
    // fai_build_core reads through bgzf_getc to the end of the data, where bgzf_read_block reports a BGZF FASTA that
    // ends without the EOF block (after any warning about the sequences, before the index is written).
    if eof_absent {
        crate::hts::hts_log_warning("bgzf_read_block", "EOF marker is absent. The input may be truncated");
    }
    let fai_path = fnfai.map(|s| s.to_string()).unwrap_or_else(|| format!("{path}.fai"));
    let gzi_path = fngzi.map(|s| s.to_string()).unwrap_or_else(|| format!("{path}.gzi"));
    if let Some(offs) = &offs
        && let Err(e) = std::fs::write(&gzi_path, gzi_bytes(offs))
    {
        hts_err!("[E::bgzf_index_dump] Error opening {gzi_path} : {}", strerror_of(&e));
        hts_err!("[E::fai_build3_core] Failed to make bgzf index {gzi_path}");
        return Err(());
    }
    if let Err(e) = std::fs::write(&fai_path, fai.save()) {
        hts_err!("[E::fai_build3_core] Failed to open FASTA index {fai_path} : {}", strerror_of(&e));
        return Err(());
    }
    Ok(())
}

/// fai_read
fn fai_read(data: &[u8], fname: &str) -> Result<Fai, ()> {
    let mut fai = Fai::new();
    fai.format = Fmt::Fasta;
    let mut lnum = 1usize;
    for line in data.split_inclusive(|&c| c == b'\n') {
        let p = line.iter().position(|&c| c == 0 || isspace(c)).unwrap_or(line.len());
        let name = &line[..p];
        let rest = if p < line.len() { &line[p + 1..] } else { &[][..] };
        let rest = match rest.iter().position(|&c| c == 0) {
            Some(z) => &rest[..z],
            None => rest,
        };
        // sscanf("%llu%llu%llu%llu")
        let mut vals = [0u64; 4];
        let mut i = 0;
        let mut n = 0;
        while n < 4 {
            while i < rest.len() && isspace(rest[i]) {
                i += 1;
            }
            let (v, k) = strtol(&rest[i..], 10);
            if k == 0 {
                break;
            }
            vals[n] = v as u64;
            i += k;
            n += 1;
        }
        if n != 4 {
            hts_err!("[E::fai_read] Could not understand FASTA index {fname} line {lnum}");
            return Err(());
        }
        let [len, seq_offset, line_blen, line_len] = vals;
        fai.insert(name, len, line_len, line_blen, seq_offset, 0)?;
        if line.last() == Some(&b'\n') {
            lnum += 1;
        }
    }
    Ok(fai)
}

static COMP_BASE: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = i as u8;
        i += 1;
    }
    let from = b"ABCDGHKMNRSTUVWYabcdghkmnrstuvwy";
    let to = b"TVGHCDMKNYSAABWRtvghcdmknysaabwr";
    let mut j = 0;
    while j < from.len() {
        t[from[j] as usize] = to[j];
        j += 1;
    }
    t
};

pub fn faidx_main(args: &[Vec<u8>]) -> i32 {
    let longs = [
        lo("output", Required, b'o' as i32),
        lo("help", No, b'h' as i32),
        lo("length", Required, b'n' as i32),
        lo("continue", No, b'c' as i32),
        lo("region-file", Required, b'r' as i32),
        lo("fastq", No, b'f' as i32),
        lo("reverse-complement", No, b'i' as i32),
        lo("mark-strand", Required, 1000),
        lo("fai-idx", Required, 1001),
        lo("gzi-idx", Required, 1002),
        lo("threads", Required, b'@' as i32),
        lo("verbosity", Required, 1003),
    ];
    let usage = |to_err: bool| crate::usage::print(&crate::usage::faidx(), !to_err, 0);
    let p = match getopt_long(args, "ho:n:cr:fi@:", &longs) {
        Ok(p) => p,
        Err(_) => {
            usage(true);
            return 1;
        }
    };
    let mut line_len: i64 = -60;
    let mut ignore = false;
    let mut rev = false;
    let mut pos_name: Vec<u8> = Vec::new();
    let mut neg_name: Vec<u8> = b"/rc".to_vec();
    let mut fai_name: Option<String> = None;
    let mut gzi_name: Option<String> = None;
    let mut output: Option<String> = None;
    let mut region_file: Option<String> = None;
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        let s = String::from_utf8_lossy(&a).into_owned();
        match c {
            c if c == b'o' as i32 => output = Some(s),
            c if c == b'n' as i32 => {
                line_len = strtol(&a, 10).0;
                if line_len < 0 {
                    eprintln!("[faidx] bad line length '{s}', using default:60");
                    line_len = 60;
                }
            }
            c if c == b'c' as i32 => ignore = true,
            c if c == b'r' as i32 => region_file = Some(s),
            c if c == b'i' as i32 => rev = true,
            c if c == b'h' as i32 => {
                usage(false);
                return 0;
            }
            c if c == b'@' as i32 => {}
            1000 => match a.as_slice() {
                b"no" => {
                    pos_name.clear();
                    neg_name.clear();
                }
                b"sign" => {
                    pos_name = b"(+)".to_vec();
                    neg_name = b"(-)".to_vec();
                }
                b"rc" => {
                    pos_name.clear();
                    neg_name = b"/rc".to_vec();
                }
                x if x.starts_with(b"custom,") => {
                    let r = &x[7..];
                    let comma = r.iter().position(|&c| c == b',').unwrap_or(r.len());
                    pos_name = r[..comma].to_vec();
                    neg_name = if comma < r.len() { r[comma + 1..].to_vec() } else { Vec::new() };
                }
                _ => {
                    eprintln!("[faidx] Unknown --mark-strand option \"{s}\"");
                    usage(true);
                    return 1;
                }
            },
            1001 => fai_name = Some(s),
            1002 => gzi_name = Some(s),
            1003 => {
                if !crate::hts::parse_verbosity(&a) {
                    eprintln!("[faidx] Invalid option \"{s}\"");
                    return 1;
                }
            }
            _ => {
                eprintln!("samtools faidx: option not supported by this port");
                return 1;
            }
        }
    }
    if p.operands.is_empty() {
        usage(false);
        return 0;
    }
    let fasta = String::from_utf8_lossy(&p.operands[0]).into_owned();
    if p.operands.len() == 1 && region_file.is_none() {
        if output.is_some() && fai_name.is_none() {
            fai_name = output.clone();
        }
        if build3(&fasta, fai_name.as_deref(), gzi_name.as_deref()).is_err() {
            match &fai_name {
                Some(f) => eprint!("[faidx] Could not build fai index {f}"),
                None => eprint!("[faidx] Could not build fai index {fasta}.fai"),
            }
            match &gzi_name {
                Some(g) => eprintln!(" or compressed index {g}"),
                None => eprintln!(),
            }
            return 1;
        }
        return 0;
    }
    // fai_load3_format(fn, fai_name, gzi_name, FAI_CREATE, FAI_FASTA)
    let fai_path = fai_name.clone().unwrap_or_else(|| format!("{fasta}.fai"));
    let gzi_path = gzi_name.clone().unwrap_or_else(|| format!("{fasta}.gzi"));
    let load_fail = || {
        eprintln!("[faidx] Could not load fai index {fai_path}");
        1
    };
    let comp = match detect_path(&fasta) {
        Ok((_, c)) => c,
        Err(_) => return load_fail(),
    };
    let need_build = !std::path::Path::new(&fai_path).exists()
        || (comp == Compression::Bgzf && !std::path::Path::new(&gzi_path).exists());
    if need_build {
        hts_info!("[I::fai_load3_core] Build FASTA index");
        if build3(&fasta, Some(&fai_path), Some(&gzi_path)).is_err() {
            return load_fail();
        }
    }
    let Ok(fai_data) = std::fs::read(&fai_path) else { return load_fail() };
    let Ok(fai) = fai_read(&fai_data, &fai_path) else { return load_fail() };
    // An uncompressed FASTA is read region by region (pread), as htslib does, so memory stays small; a BGZF one
    // is decompressed whole.
    let data = match detect_path(&fasta) {
        Ok((_, Compression::None)) => match std::fs::File::open(&fasta) {
            Ok(f) => Source::File(f),
            Err(_) => return load_fail(),
        },
        _ => match load_bytes(&fasta) {
            Ok((d, _, _)) => Source::Mem(d),
            Err(_) => return load_fail(),
        },
    };
    if let Some(o) = &output {
        if o == &fasta {
            eprintln!("[faidx] Same input/output : {o}");
            return 1;
        }
        if [".gz", ".bgz", ".bgzf"].iter().any(|x| o.ends_with(x)) {
            eprintln!("samtools faidx: -o with compressed output is not supported by this port");
            return 1;
        }
    }
    let mut w = match open_out(output.as_deref()) {
        Ok(w) => w,
        Err(e) => {
            match &output {
                Some(o) => eprintln!("[faidx] Cannot open \"{o}\" for writing :{}.", strerror_of(&e)),
                None => eprintln!("[faidx] Cannot open output for writing :{}.", strerror_of(&e)),
            }
            return 1;
        }
    };
    let mut out = Vec::new();
    let mut regions: Vec<Vec<u8>> = Vec::new();
    let mut status = 0;
    if let Some(rf) = &region_file {
        match std::fs::read(rf) {
            Ok(d) => {
                for l in d.split(|&c| c == b'\n') {
                    regions.push(l.to_vec());
                }
                if d.ends_with(b"\n") {
                    regions.pop();
                }
            }
            Err(_) => {
                eprintln!("[faidx] Failed to open \"{rf}\" for reading.");
                status = 1;
            }
        }
    }
    if status == 0 {
        regions.extend(p.operands[1..].iter().cloned());
        for name in &regions {
            let r = write_output(&fai, &data, &mut out, name, ignore, line_len, rev, &pos_name, &neg_name);
            if w.write_all(&out).is_err() {
                return 1;
            }
            out.clear();
            if r.is_err() {
                status = 1;
                break;
            }
        }
    }
    if w.write_all(&out).and_then(|_| w.flush()).is_err() {
        return 1;
    }
    status
}

/// fai_get_val: Ok((entry, beg, end)) or Err(len) with -2 when the region does not parse.
fn get_val(fai: &Fai, s: &[u8]) -> Result<(Ent, i64, i64), i64> {
    let mut lookup = |n: &[u8]| fai.hash.get(n).map(|e| e.id as i32).unwrap_or(-1);
    let Some((id, mut beg, mut end)) = parse_region_with(s, &mut lookup) else {
        hts_warn!("[W::fai_get_val] Reference {} not found in FASTA file, returning empty sequence", String::from_utf8_lossy(s));
        return Err(-2);
    };
    let e = fai.hash[&fai.names[id as usize]].clone();
    let len = e.len as i64;
    if beg >= len {
        beg = len;
    }
    if end >= len {
        end = len;
    }
    if beg > end {
        beg = end;
    }
    Ok((e, beg, end))
}

/// fai_retrieve over the uncompressed bytes.
/// C's strerror text for an I/O error.
fn strerror_of(e: &std::io::Error) -> String {
    match e.raw_os_error() {
        Some(code) => {
            unsafe extern "C" {
                fn strerror(errnum: i32) -> *const std::ffi::c_char;
            }
            unsafe { std::ffi::CStr::from_ptr(strerror(code)) }.to_string_lossy().into_owned()
        }
        None => e.to_string(),
    }
}

/// The FASTA's bytes: in memory (BGZF, decompressed), or the file itself, read where needed.
enum Source {
    Mem(Vec<u8>),
    File(std::fs::File),
    /// BGZF with its .gzi: decompressed from the block holding the position on, as bgzf_useek/bgzf_read do
    Bgzf(std::cell::RefCell<BgzfAt>),
    /// plain gzip (fai_load accepts one when a .gzi is present, but htslib cannot seek in it)
    Gzip,
}

/// A BGZF file read at uncompressed positions through its .gzi.
struct BgzfAt {
    rd: noodles_bgzf::io::Reader<std::fs::File>,
    /// (compressed, uncompressed) start of the indexed blocks, (0, 0) first (bgzf_index_load)
    idx: Vec<(u64, u64)>,
    /// the reader's uncompressed position, when known
    upos: Option<u64>,
}

impl BgzfAt {
    /// bgzf_useek: the last indexed block starting at or before u, then on to u within it.
    fn seek(&mut self, u: u64) -> bool {
        use std::io::Read;
        let i = self.idx.partition_point(|&(_, ua)| ua <= u).saturating_sub(1);
        let (ca, ua) = self.idx[i];
        self.upos = None;
        if self.rd.seek(noodles_bgzf::VirtualPosition::from(ca << 16)).is_err() {
            return false;
        }
        let mut skip = u - ua;
        let mut buf = [0u8; 8192];
        while skip > 0 {
            let k = (skip as usize).min(buf.len());
            match self.rd.read(&mut buf[..k]) {
                Ok(0) | Err(_) => return false,
                Ok(got) => skip -= got as u64,
            }
        }
        self.upos = Some(u);
        true
    }

    fn read_at(&mut self, pos: usize, n: usize, out: &mut Vec<u8>) -> usize {
        use std::io::Read;
        if self.upos != Some(pos as u64) && !self.seek(pos as u64) {
            return 0;
        }
        let start = out.len();
        out.resize(start + n, 0);
        let mut got = 0;
        while got < n {
            match self.rd.read(&mut out[start + got..]) {
                Ok(0) | Err(_) => break,
                Ok(k) => got += k,
            }
        }
        out.truncate(start + got);
        self.upos = Some((pos + got) as u64);
        got
    }
}

impl Source {
    /// Appends up to n bytes from pos to out; the number appended.
    fn read_at(&self, pos: usize, n: usize, out: &mut Vec<u8>) -> usize {
        match self {
            Source::Mem(d) => {
                let avail = d.len().saturating_sub(pos).min(n);
                out.extend_from_slice(&d[pos.min(d.len())..pos.min(d.len()) + avail]);
                avail
            }
            Source::File(f) => {
                use std::os::unix::fs::FileExt;
                let start = out.len();
                out.resize(start + n, 0);
                let mut got = 0;
                while got < n {
                    match f.read_at(&mut out[start + got..], (pos + got) as u64) {
                        Ok(0) | Err(_) => break,
                        Ok(k) => got += k,
                    }
                }
                out.truncate(start + got);
                got
            }
            Source::Bgzf(b) => b.borrow_mut().read_at(pos, n, out),
            Source::Gzip => 0,
        }
    }
}

/// The largest read of a plain FASTA at once.
const WINDOW: usize = 1 << 20;

/// fai_retrieve's reads of one region, forward and line by line. A plain file is read through a window, as htslib
/// reads it through its buffer, and not with one pread a line: mpileup fetches a whole chromosome for each region,
/// and with many processes reading one FASTA a pread a line cost tens of seconds of system time each. The window
/// never reaches past the region's last byte (span_end), so many small regions do not read a window each.
struct Reader<'a> {
    data: &'a Source,
    span_end: usize,
    win: Vec<u8>,
    win_pos: usize,
}

impl Reader<'_> {
    /// Source::read_at, the same bytes.
    fn read_at(&mut self, pos: usize, n: usize, out: &mut Vec<u8>) -> usize {
        let Source::File(_) = self.data else { return self.data.read_at(pos, n, out) };
        if pos < self.win_pos || pos + n > self.win_pos + self.win.len() {
            self.win.clear();
            self.win_pos = pos;
            let want = self.span_end.saturating_sub(pos).min(WINDOW).max(n);
            self.data.read_at(pos, want, &mut self.win);
        }
        let off = pos - self.win_pos;
        let avail = self.win.len().saturating_sub(off).min(n);
        out.extend_from_slice(&self.win[off..off + avail]);
        avail
    }
}

/// bgzf_index_load: the .gzi's (compressed, uncompressed) block starts after the implicit (0, 0).
fn gzi_load(name: &str) -> Result<Vec<(u64, u64)>, ()> {
    let d = match std::fs::read(name) {
        Ok(d) => d,
        Err(e) => {
            hts_err!("[E::bgzf_index_load] Error opening {name} : {}", strerror_of(&e));
            return Err(());
        }
    };
    let u64_at = |i: usize| d.get(i..i + 8).map(|b| u64::from_le_bytes(b.try_into().unwrap()));
    let bad = || {
        hts_err!("[E::bgzf_index_load] Error reading {name} : {}", strerror_of(&std::io::Error::from_raw_os_error(0)));
    };
    let Some(n) = u64_at(0) else {
        bad();
        return Err(());
    };
    let mut idx = vec![(0u64, 0u64)];
    for k in 0..n as usize {
        match (u64_at(8 + 16 * k), u64_at(16 + 16 * k)) {
            (Some(c), Some(u)) => idx.push((c, u)),
            _ => {
                bad();
                return Err(());
            }
        }
    }
    Ok(idx)
}

/// A FASTA reference as bcftools opens it with fai_load(): the index, and the sequence read at its offsets
/// (an uncompressed file directly, a BGZF one through its .gzi, block by block).
pub struct Reference {
    fai: Fai,
    data: Source,
}

/// fai_load(fn), i.e. fai_load3(fn, NULL, NULL, FAI_CREATE) for FASTA: the .fai is built (with the .gzi of a BGZF
/// FASTA) when missing, and both are rebuilt when a BGZF FASTA has a .fai but no .gzi; htslib's messages.
pub fn fai_load(path: &str) -> Option<Reference> {
    use std::io::ErrorKind::NotFound;
    let fnfai = format!("{path}.fai");
    let fngzi = format!("{path}.gzi");
    let mut need_build = false;
    match std::fs::File::open(&fnfai) {
        Ok(_) => {
            let comp = match detect_path(path) {
                Ok((_, c)) => c,
                Err(_) => {
                    hts_err!("[E::fai_load3_core] Failed to open FASTA file {path}");
                    return None;
                }
            };
            if comp == Compression::Bgzf {
                if let Err(e) = std::fs::File::open(&fngzi) {
                    if e.kind() != NotFound {
                        hts_err!("[E::fai_load3_core] Failed to open FASTA index {fngzi}: {}", strerror_of(&e));
                        return None;
                    }
                    need_build = true;
                }
            }
        }
        Err(e) => {
            if e.kind() != NotFound {
                hts_err!("[E::fai_load3_core] Failed to open FASTA index {fnfai}: {}", strerror_of(&e));
                return None;
            }
            need_build = true;
        }
    }
    if need_build {
        hts_info!("[I::fai_load3_core] Build FASTA index");
        if build3(path, Some(&fnfai), Some(&fngzi)).is_err() {
            return None;
        }
    }
    let fai_data = match std::fs::read(&fnfai) {
        Ok(d) => d,
        Err(e) => {
            hts_err!("[E::fai_load3_core] Failed to open FASTA index {fnfai}: {}", strerror_of(&e));
            return None;
        }
    };
    let Ok(fai) = fai_read(&fai_data, &fnfai) else {
        hts_err!("[E::fai_load3_core] Failed to read FASTA index {fnfai}");
        return None;
    };
    let fail_open = || {
        hts_err!("[E::fai_load3_core] Failed to open FASTA file {path}");
        None
    };
    let Ok((_, comp)) = detect_path(path) else { return fail_open() };
    let Ok(file) = std::fs::File::open(path) else { return fail_open() };
    let data = match comp {
        Compression::None => Source::File(file),
        Compression::Bgzf | Compression::Gzip => {
            let Ok(idx) = gzi_load(&fngzi) else {
                hts_err!("[E::fai_load3_core] Failed to load .gzi index: {fngzi}");
                return None;
            };
            if comp == Compression::Gzip {
                Source::Gzip
            } else {
                Source::Bgzf(std::cell::RefCell::new(BgzfAt { rd: noodles_bgzf::io::Reader::new(file), idx, upos: None }))
            }
        }
    };
    Some(Reference { fai, data })
}

impl Reference {
    /// The sequences in .fai order, with their lengths (for CRAM's refs_load_fai).
    pub fn entries(&self) -> Vec<(Vec<u8>, u64)> {
        self.fai.names.iter().filter_map(|n| self.fai.hash.get(n).map(|e| (n.clone(), e.len))).collect()
    }

    /// faidx_fetch_seq(fai, name, 0, INT_MAX, &len): the whole sequence, or None (with htslib's message).
    pub fn fetch_seq(&self, name: &[u8]) -> Option<Vec<u8>> {
        let Some(v) = self.fai.hash.get(name) else {
            hts_err!("[E::faidx_adjust_position] The sequence \"{}\" was not found", String::from_utf8_lossy(name));
            return None;
        };
        // faidx_adjust_position(0, INT_MAX): from 0 to the end (INT_MAX past it)
        let len = v.len as i64;
        let end = if len <= i32::MAX as i64 { len - 1 } else { i32::MAX as i64 };
        let beg = 0;
        if v.line_blen == 0 {
            hts_err!("[E::fai_retrieve] Invalid line length in index: {}", v.line_blen);
            return None;
        }
        let seek_ok = match &self.data {
            Source::Gzip => false,
            Source::Bgzf(b) => b.borrow_mut().seek(v.seq_offset),
            _ => true,
        };
        if !seek_ok {
            hts_err!("[E::fai_retrieve] Failed to retrieve block. (Seeking in a compressed, .gzi unindexed, file?)");
            return None;
        }
        retrieve(&self.data, v, v.seq_offset, beg, end + 1).ok()
    }

    /// The length of a sequence in the index, None when the index has no such name.
    pub fn seq_len(&self, name: &[u8]) -> Option<i64> {
        self.fai.hash.get(name).map(|v| v.len as i64)
    }

    /// faidx_fetch_seq64(fai, name, beg, end, &len): bases beg..=end (0-based), clamped to the sequence as
    /// faidx_adjust_position does (a range past the end is empty), or None (with htslib's message).
    pub fn fetch_range(&self, name: &[u8], beg: i64, end: i64) -> Option<Vec<u8>> {
        let Some(v) = self.fai.hash.get(name) else {
            hts_err!("[E::faidx_adjust_position] The sequence \"{}\" was not found", String::from_utf8_lossy(name));
            return None;
        };
        let len = v.len as i64;
        let (mut beg, mut end) = (beg, end);
        if end < beg {
            beg = end;
        }
        if beg < 0 {
            beg = 0;
        } else if len <= beg {
            beg = len;
        }
        if end < 0 {
            end = 0;
        } else if len <= end {
            end = len - 1;
        }
        if v.line_blen == 0 {
            hts_err!("[E::fai_retrieve] Invalid line length in index: {}", v.line_blen);
            return None;
        }
        let blen = v.line_blen as i64;
        let at = (v.seq_offset as i64 + beg / blen * (blen + v.line_extra as i64) + beg % blen) as u64;
        let seek_ok = match &self.data {
            Source::Gzip => false,
            Source::Bgzf(b) => b.borrow_mut().seek(at),
            _ => true,
        };
        if !seek_ok {
            hts_err!("[E::fai_retrieve] Failed to retrieve block. (Seeking in a compressed, .gzi unindexed, file?)");
            return None;
        }
        if end + 1 <= beg {
            return Some(Vec::new());
        }
        retrieve(&self.data, v, v.seq_offset, beg, end + 1).ok()
    }
}

fn retrieve(data: &Source, v: &Ent, offset: u64, beg: i64, end: i64) -> Result<Vec<u8>, ()> {
    if v.line_blen == 0 {
        hts_err!("[E::fai_retrieve] Invalid line length in index: {}", v.line_blen);
        return Err(());
    }
    let blen = v.line_blen as i64;
    let line_len = blen + v.line_extra as i64;
    let mut pos = (offset as i64 + beg / blen * line_len + beg % blen) as usize;
    // the bytes read below: the bases and at most a line end for each line they touch, and one more
    let span = (end - beg).max(0) + ((end - beg).max(0) / blen + 2) * (line_len - blen);
    let mut src = Reader { data, span_end: pos + span as usize, win: Vec::new(), win_pos: pos };
    let mut read = |n: i64, out: &mut Vec<u8>| -> bool {
        let n = n as usize;
        let avail = src.read_at(pos, n, out);
        pos += avail;
        avail == n
    };
    let mut out = Vec::with_capacity((end - beg) as usize + 2);
    let mut remaining = end - beg;
    let firstline_blen = blen - beg % blen;
    let err = || {
        hts_err!("[E::fai_retrieve] Failed to retrieve block: unexpected end of file");
        Err(())
    };
    if remaining <= firstline_blen {
        if !read(remaining, &mut out) {
            return err();
        }
        return Ok(out);
    }
    let firstline_len = line_len - beg % blen;
    if !read(firstline_len, &mut out) {
        return err();
    }
    out.truncate(firstline_blen as usize);
    remaining -= firstline_blen;
    while remaining > blen {
        let keep = out.len();
        if !read(line_len, &mut out) {
            return err();
        }
        out.truncate(keep + blen as usize);
        remaining -= blen;
    }
    if remaining > 0 && !read(remaining, &mut out) {
        return err();
    }
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn write_output(
    fai: &Fai,
    data: &Source,
    out: &mut Vec<u8>,
    name: &[u8],
    ignore: bool,
    length: i64,
    rev: bool,
    pos_name: &[u8],
    neg_name: &[u8],
) -> Result<(), ()> {
    let mut wrap = length;
    if wrap < 0 {
        wrap = match get_val(fai, name) {
            Ok((e, _, _)) => e.line_blen as i64,
            Err(_) => -1,
        };
    }
    if wrap <= 0 {
        wrap = HTS_POS_MAX;
    }
    let (mut seq, seq_len): (Vec<u8>, i64) = match get_val(fai, name) {
        Ok((e, beg, end)) => match retrieve(data, &e, e.seq_offset, beg, end) {
            Ok(s) => {
                let l = s.len() as i64;
                (s, l)
            }
            Err(()) => (Vec::new(), -1),
        },
        Err(l) => (Vec::new(), l),
    };
    if rev && seq_len > 0 {
        seq.reverse();
        for c in seq.iter_mut() {
            *c = COMP_BASE[*c as usize];
        }
    }
    out.push(b'>');
    out.extend_from_slice(name);
    out.extend_from_slice(if rev { neg_name } else { pos_name });
    out.push(b'\n');
    let sname = String::from_utf8_lossy(name);
    if seq_len < 0 {
        eprintln!("[faidx] Failed to fetch sequence in {sname}");
        return if ignore && seq_len == -2 { Ok(()) } else { Err(()) };
    } else if seq_len == 0 {
        eprintln!("[faidx] Zero length sequence: {sname}");
    }
    let mut i = 0i64;
    while i < seq_len {
        let l = if i + wrap < seq_len { wrap } else { seq_len - i };
        out.extend_from_slice(&seq[i as usize..(i + l) as usize]);
        out.push(b'\n');
        i += wrap;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plain FASTA read through the window gives the bytes a read of the whole file gives: whole sequences longer
    /// than the window, regions across its edges, CRLF lines, and a file cut short after its .fai was made.
    #[test]
    fn windowed_reads_match_memory() {
        let dir = std::env::temp_dir().join(format!("samtools-rs-faidx-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("w.fa");
        let mut x: u64 = 1;
        let mut next = move || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            x >> 33
        };
        let mut fa = Vec::new();
        for (name, len, width, eol) in [("a", 3_000_000usize, 60usize, "\n"), ("b", 2_500_017, 70, "\r\n"), ("c", 5, 60, "\n")] {
            fa.extend_from_slice(format!(">{name}\n").as_bytes());
            let seq: Vec<u8> = (0..len).map(|_| b"ACGTN"[(next() % 5) as usize]).collect();
            for line in seq.chunks(width) {
                fa.extend_from_slice(line);
                fa.extend_from_slice(eol.as_bytes());
            }
        }
        std::fs::write(&path, &fa).unwrap();
        let r = fai_load(path.to_str().unwrap()).expect("fai_load");
        assert!(matches!(r.data, Source::File(_)));
        let w = WINDOW as i64;
        let mut compare = |data: &Source, mem: &Source| {
            for name in &r.fai.names {
                let e = &r.fai.hash[name];
                let len = e.len as i64;
                let mut regions = vec![(0, len), (0, 1), (len - 1, len), (59, 61), (w - 3, w + 200), (2 * w - 70, 3 * w)];
                for _ in 0..50 {
                    let b = (next() as i64) % len;
                    regions.push((b, b + (next() as i64) % (2 * w)));
                }
                for (b, end) in regions {
                    let (b, end) = (b.min(len), end.min(len));
                    assert_eq!(retrieve(data, e, e.seq_offset, b, end), retrieve(mem, e, e.seq_offset, b, end), "{b}-{end}");
                }
            }
        };
        compare(&r.data, &Source::Mem(fa.clone()));
        // cut short under the open file: both reads end at the same byte and fail alike
        let cut = &fa[..fa.len() - 1000];
        std::fs::write(&path, cut).unwrap();
        compare(&r.data, &Source::Mem(cut.to_vec()));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
