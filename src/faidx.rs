//! samtools faidx (faidx.c) over htslib faidx.c: fai_build_core (the FASTA/FASTQ state machine
//! and its line rules), fai_save, the .gzi of a BGZF FASTA (bgzf_index_dump), fai_read,
//! fai_get_val/fai_retrieve, reverse complement and line wrapping.

use std::io::{Read, Write};

use crate::getopt::{getopt_long, lo, strtol, HasArg::*};
use crate::cram::find_byte;
use crate::hts::{Bgzf, Compression, Src, detect_path, open_src};
use crate::out::open_out;
use crate::region::{HTS_POS_MAX, parse_region_with};

#[derive(Clone, Copy, PartialEq)]
enum Fmt {
    None,
    Fasta,
    Fastq,
}

#[derive(Clone, Copy)]
struct Ent {
    /// the name, in Fai::names
    name_at: usize,
    name_len: u32,
    line_extra: u32,
    len: u64,
    line_blen: u64,
    seq_offset: u64,
    qual_offset: u64,
}

/// The index, its entries in file order. The names are held once, one after another: a FASTQ has one a read.
struct Fai {
    names: Vec<u8>,
    ents: Vec<Ent>,
    /// An open hash of the names: entry numbers, NONE where free, a power of two of them and never over 3/4 full.
    slots: Vec<u32>,
    format: Fmt,
}

const NONE: u32 = u32::MAX;

/// Bytes as printf's %s prints them: up to the first NUL.
fn c_str(s: &[u8]) -> &[u8] {
    &s[..find_byte(s, 0).unwrap_or(s.len())]
}

fn text(s: &[u8]) -> std::borrow::Cow<'_, str> {
    String::from_utf8_lossy(c_str(s))
}

impl Fai {
    fn new() -> Self {
        Fai { names: Vec::new(), ents: Vec::new(), slots: vec![NONE; 16], format: Fmt::None }
    }

    fn name(&self, e: &Ent) -> &[u8] {
        &self.names[e.name_at..e.name_at + e.name_len as usize]
    }

    /// The slot holding `name`, or the free one where it would go.
    fn slot(&self, name: &[u8]) -> usize {
        const K: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut h = name.len() as u64;
        for w in name.chunks(8) {
            let mut b = [0u8; 8];
            b[..w.len()].copy_from_slice(w);
            h = (h ^ u64::from_le_bytes(b)).wrapping_mul(K);
            h ^= h >> 32;
        }
        let mask = self.slots.len() - 1;
        let mut i = h as usize & mask;
        while self.slots[i] != NONE && self.name(&self.ents[self.slots[i] as usize]) != name {
            i = (i + 1) & mask;
        }
        i
    }

    /// The number of the sequence called `name`.
    fn id(&self, name: &[u8]) -> Option<usize> {
        let k = self.slots[self.slot(name)];
        (k != NONE).then_some(k as usize)
    }

    fn get(&self, name: &[u8]) -> Option<&Ent> {
        self.id(name).map(|k| &self.ents[k])
    }

    /// fai_insert_index; Err is the line to report.
    fn insert(
        &mut self,
        name: &[u8],
        len: u64,
        line_len: u64,
        line_blen: u64,
        seq_offset: u64,
        qual_offset: u64,
    ) -> Result<(), String> {
        let max = HTS_POS_MAX as u64;
        if line_len > max || line_blen > max {
            return Err("[E::fai_insert_index] Malformed line: length out of bounds".into());
        }
        if line_len < line_blen {
            return Err(format!("[E::fai_insert_index] Malformed line: width ({line_len}) less than base count ({line_blen})"));
        }
        if line_len - line_blen > u32::MAX as u64 {
            return Err(format!(
                "[E::fai_insert_index] Malformed line: difference between width ({line_len}) and base count ({line_blen}) too large"
            ));
        }
        let name = c_str(name);
        let mut slot = self.slot(name);
        if self.slots[slot] != NONE {
            hts_warn!("[W::fai_insert_index] Ignoring duplicate sequence \"{}\" at byte offset {seq_offset}", text(name));
            return Ok(());
        }
        if (self.ents.len() + 1) * 4 > self.slots.len() * 3 {
            self.slots = vec![NONE; self.slots.len() * 2];
            for k in 0..self.ents.len() {
                let i = self.slot(self.name(&self.ents[k]));
                self.slots[i] = k as u32;
            }
            slot = self.slot(name);
        }
        self.slots[slot] = self.ents.len() as u32;
        self.ents.push(Ent {
            name_at: self.names.len(),
            name_len: name.len() as u32,
            line_extra: (line_len - line_blen) as u32,
            len,
            line_blen,
            seq_offset,
            qual_offset,
        });
        self.names.extend_from_slice(name);
        Ok(())
    }

    /// fai_save
    fn save(&self, w: &mut dyn Write) -> std::io::Result<()> {
        for x in &self.ents {
            w.write_all(self.name(x))?;
            write!(w, "\t{}\t{}\t{}\t{}", x.len, x.seq_offset, x.line_blen, x.line_blen + x.line_extra as u64)?;
            if self.format != Fmt::Fasta {
                write!(w, "\t{}", x.qual_offset)?;
            }
            w.write_all(b"\n")?;
        }
        Ok(())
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

/// How much of a plain FASTA is held while its index is built.
const PIECE: usize = 1 << 17;

enum TextSrc {
    Plain(Src),
    Bgzf(Box<Bgzf>),
}

/// A FASTA's or FASTQ's uncompressed bytes in order, a piece at a time: fai_build_core's bgzf_getc and bgzf_utell.
struct Text {
    src: TextSrc,
    /// The piece held is buf[..end], read up to pos; its first byte is the base-th of the text.
    buf: Vec<u8>,
    pos: usize,
    end: usize,
    base: u64,
    /// BGZF: the (compressed, uncompressed) start of every block read that was not empty
    blocks: Vec<(u64, u64)>,
    done: bool,
    /// fp->errcode: reading failed (it was reported, with this errno), which fai_build_core takes for the end of the text
    /// and bgzf_close then reports
    failed: Option<i32>,
}

impl Text {
    fn new(src: TextSrc) -> Self {
        let buf = if matches!(src, TextSrc::Plain(_)) { vec![0; PIECE] } else { Vec::new() };
        Text { src, buf, pos: 0, end: 0, base: 0, blocks: Vec::new(), done: false, failed: None }
    }

    /// bgzf_read_block: the next piece, once the last one is used up; false at the end of the text.
    #[cold]
    fn fill(&mut self) -> bool {
        self.base += self.end as u64;
        (self.pos, self.end) = (0, 0);
        if self.done {
            return false;
        }
        let r = match &mut self.src {
            TextSrc::Plain(f) => loop {
                match f.read(&mut self.buf) {
                    Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                    Err(e) => {
                        let msg = strerror_of(&e);
                        hts_err!("[E::bgzf_read_block] Failed to read uncompressed data at offset {}: {msg}", self.base);
                        break Err(e.raw_os_error().unwrap_or(0));
                    }
                    Ok(n) => break Ok(n),
                }
            },
            TextSrc::Bgzf(f) => match f.read_block(&mut self.buf) {
                Ok(at) => {
                    if !self.buf.is_empty() {
                        self.blocks.push((at, self.base));
                    }
                    Ok(self.buf.len())
                }
                Err(_) => Err(crate::hts::ENOENT),
            },
        };
        match r {
            Ok(n) => self.end = n,
            Err(errno) => self.failed = Some(errno),
        }
        self.done = self.end == 0;
        !self.done
    }

    #[inline]
    fn getc(&mut self) -> i32 {
        if self.pos == self.end && !self.fill() {
            return -1;
        }
        self.pos += 1;
        self.buf[self.pos - 1] as i32
    }

    /// bgzf_utell
    fn tell(&self) -> u64 {
        self.base + self.pos as u64
    }

    /// The rest of the line, its newline taken too: its length, and how many of its bytes are isgraph() (counted when
    /// GRAPH). `back`: from the byte getc returned last on.
    #[inline]
    fn line<const GRAPH: bool>(&mut self, back: bool) -> (u64, u64) {
        self.pos -= back as usize;
        let (mut n, mut graph) = (0, 0);
        while self.pos < self.end || self.fill() {
            let b = &self.buf[self.pos..self.end];
            let nl = find_byte(b, b'\n');
            let b = &b[..nl.unwrap_or(b.len())];
            n += b.len() as u64;
            if GRAPH {
                graph += count_graph(b);
            }
            self.pos += b.len();
            if nl.is_some() {
                self.pos += 1;
                break;
            }
        }
        (n, graph)
    }
}

/// How many of the bytes are isgraph(): in runs short enough for a count in one byte, which the compiler turns into
/// 16 bytes an instruction.
#[inline]
fn count_graph(b: &[u8]) -> u64 {
    let mut n = 0;
    for run in b.chunks(240) {
        n += run.iter().map(|&c| isgraph(c) as u8).sum::<u8>() as u64;
    }
    n
}

/// fai_build_core over the text; Err is the line to report. What bgzf_getc fails on ends the text, as in the C: see
/// Text::failed.
fn build_core(d: &mut Text) -> Result<Fai, String> {
    let mut idx = Fai::new();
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
    let (mut char_len, mut line_len) = (0u64, 0u64);
    let fail = |m: String| Err(format!("[E::fai_build_core] {m}"));
    loop {
        let mut c = d.getc();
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
                    if d.getc() == b'\n' as i32 {
                        line_num += 1;
                    } else {
                        return fail(format!("Format error, carriage return not followed by new line at line {line_num}"));
                    }
                }
                b'\n' => line_num += 1,
                ch if isgraph(ch) || ch == b' ' => {
                    return fail(format!("Format error, unexpected \"{}\" at line {line_num}", ch as char));
                }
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
                    c = d.getc();
                    if c < 0 {
                        break;
                    }
                }
                if c < 0 {
                    return fail(format!("The last entry '{}' has no sequence at line {line_num}", text(&name)));
                }
                if c != b'\n' as i32 {
                    d.line::<false>(false);
                }
                state = St::Seq;
                seq_len = 0;
                qual_len = 0;
                char_len = 0;
                line_len = 0;
                seq_offset = d.tell();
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
                        d.line::<false>(false);
                        qual_offset = d.tell();
                        line_num += 1;
                        continue;
                    } else if c == b'\n' as i32 {
                        return fail(format!(
                            "Inlined empty line is not allowed in sequence '{}' at line {line_num}",
                            text(&name)
                        ));
                    }
                }
                if idx.format == Fmt::Fasta {
                    read_done = true;
                }
                let (mut ll, cl) = d.line::<true>(true);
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
                        text(&name)
                    ));
                }
                line_num += 1;
            }
            St::SeqEnd => {
                if c == b'+' as i32 {
                    state = St::Qual;
                    d.line::<false>(false);
                    qual_offset = d.tell();
                    line_num += 1;
                } else {
                    return fail(format!("Format error, expecting '+', got '{}' at line {line_num}", c as u8 as char));
                }
            }
            St::Qual => {
                if c == b'\n' as i32 {
                    if !read_done {
                        return fail(format!(
                            "Inlined empty line is not allowed in quality of sequence '{}' at line {line_num}",
                            text(&name)
                        ));
                    }
                    state = St::Out;
                    line_num += 1;
                    continue;
                } else if c == b'@' as i32 && read_done {
                    state = St::Name;
                    continue;
                }
                let (mut ll, cl) = d.line::<true>(true);
                ll += 1;
                qual_len += cl;
                if line_len < ll {
                    return fail(format!("Quality line length too long in '{}' at line {line_num}", text(&name)));
                } else if qual_len == seq_len {
                    read_done = true;
                } else if qual_len > seq_len {
                    return fail(format!("Quality length longer than sequence in '{}' at line {line_num}", text(&name)));
                } else if line_len > ll {
                    return fail(format!("Quality line length too short in '{}' at line {line_num}", text(&name)));
                }
                line_num += 1;
            }
        }
    }
    if read_done {
        idx.insert(&name, seq_len, line_len, char_len, seq_offset, qual_offset)?;
    } else {
        return fail(format!("File truncated at line {line_num}"));
    }
    Ok(idx)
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
    let opened = open_src(path).and_then(|mut f| f.fill_pre(18).map(|_| f));
    let src = match opened {
        Ok(f) => f,
        Err(e) => {
            hts_err!("[E::fai_build3_core] Failed to open the file {path} : {}", strerror_of(&e));
            return Err(());
        }
    };
    // bgzf_read_init
    let head = src.pre_slice();
    let compressed = head.len() == 18 && head[..2] == [0x1f, 0x8b];
    if compressed && !(head[3] & 4 != 0 && head[12..16] == *b"BC\x02\0") {
        // fai_build_core cannot read a gzip stream through the BGZF block index it builds
        hts_err!("[E::fai_build_core] File truncated at line 1");
        hts_err!("[E::fai_build3_core] Cannot index files compressed with gzip, please use bgzip");
        return Err(());
    }
    // A BGZF text that ends without the EOF block is reported as it ends (bgzf_read_block), between fai_build_core's
    // warnings.
    let mut d = Text::new(if compressed { TextSrc::Bgzf(Box::new(Bgzf::new(src, 0))) } else { TextSrc::Plain(src) });
    let fai = build_core(&mut d).map_err(|e| hts_err!("{e}"))?;
    let fai_path = fnfai.map(|s| s.to_string()).unwrap_or_else(|| format!("{path}.fai"));
    let gzi_path = fngzi.map(|s| s.to_string()).unwrap_or_else(|| format!("{path}.gzi"));
    if compressed && let Err(e) = std::fs::write(&gzi_path, gzi_bytes(&d.blocks)) {
        hts_err!("[E::bgzf_index_dump] Error opening {gzi_path} : {}", strerror_of(&e));
        hts_err!("[E::fai_build3_core] Failed to make bgzf index {gzi_path}");
        return Err(());
    }
    if let Some(errno) = d.failed {
        hts_err!("[E::fai_build3_core] Error on closing {path} : {}", crate::hts::strerror_text(errno));
        return Err(());
    }
    drop(d);
    let kind = if fai.format == Fmt::Fasta { "FASTA" } else { "FASTQ" };
    let w = match std::fs::File::create(&fai_path) {
        Ok(f) => f,
        Err(e) => {
            hts_err!("[E::fai_build3_core] Failed to open {kind} index {fai_path} : {}", strerror_of(&e));
            return Err(());
        }
    };
    let mut w = std::io::BufWriter::with_capacity(1 << 16, w);
    if let Err(e) = fai.save(&mut w).and_then(|_| w.flush()) {
        hts_err!("[E::fai_build3_core] Failed to write {kind} index {fai_path} : {}", strerror_of(&e));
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
        fai.insert(name, len, line_len, line_blen, seq_offset, 0).map_err(|e| hts_err!("{e}"))?;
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
    let Some(Reference { fai, data }) = fai_load3(&fasta, fai_name.as_deref(), gzi_name.as_deref()) else {
        match &fai_name {
            Some(f) => eprint!("[faidx] Could not load fai index {f}"),
            None => eprint!("[faidx] Could not load fai index {fasta}.fai"),
        }
        match &gzi_name {
            Some(g) => eprintln!(" or compressed index {g}"),
            None => eprintln!(),
        }
        return 1;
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
    let listed;
    let mut regions: Vec<&[u8]> = Vec::new();
    let mut status = 0;
    if let Some(rf) = &region_file {
        match std::fs::read(rf) {
            Ok(d) => {
                listed = d;
                regions.extend(listed.split(|&c| c == b'\n'));
                if listed.ends_with(b"\n") {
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
        regions.extend(p.operands[1..].iter().map(|o| o.as_slice()));
        let mut ahead = Ahead::new(&fasta, &fai, &data, &regions);
        let mut o = Output {
            fai: &fai,
            w: &mut w,
            ignore,
            wrap: line_len,
            rev,
            pos_name: &pos_name,
            neg_name: &neg_name,
            bufs: Bufs::default(),
        };
        for (i, name) in regions.iter().enumerate() {
            match o.region(name, ahead.get(&fai, &data, &regions, i)) {
                Ok(()) => {}
                Err(Fail::Fetch) => {
                    status = 1;
                    break;
                }
                Err(Fail::Write) => return 1,
            }
        }
    }
    if w.flush().is_err() {
        return 1;
    }
    status
}

/// fai_get_val's answer: bases beg..end of sequence `id`.
struct Val {
    id: u32,
    beg: i64,
    end: i64,
    /// How many bases the region names, None when it names no end.
    asked: Option<i64>,
}

/// fai_get_val; None (its length -2) when the region does not parse.
fn get_val(fai: &Fai, s: &[u8]) -> Option<Val> {
    let mut lookup = |n: &[u8]| fai.id(n).map_or(-1, |k| k as i32);
    let Some((id, beg, end)) = parse_region_with(s, &mut lookup) else {
        hts_warn!("[W::fai_get_val] Reference {} not found in FASTA file, returning empty sequence", String::from_utf8_lossy(s));
        return None;
    };
    let len = fai.ents[id as usize].len as i64;
    let to = end.min(len);
    Some(Val { id: id as u32, beg: beg.min(len).min(to), end: to, asked: (end < HTS_POS_MAX).then_some(end - beg) })
}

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

/// The FASTA's bytes, read where needed.
enum Source {
    /// The uncompressed bytes, held
    Mem(Vec<u8>),
    File(std::fs::File),
    /// BGZF with its .gzi: decompressed from the block holding the position on, as bgzf_useek/bgzf_read do
    Bgzf(std::cell::RefCell<BgzfAt>),
    /// plain gzip (fai_load accepts one when a .gzi is present, but htslib cannot seek in it)
    Gzip,
}

/// A BGZF file read at uncompressed positions through its .gzi.
struct BgzfAt {
    rd: Bgzf,
    /// (compressed, uncompressed) start of the indexed blocks, (0, 0) first (bgzf_index_load)
    idx: Vec<(u64, u64)>,
    /// the block being read, its uncompressed start, and the next byte to take from it
    block: Vec<u8>,
    at: u64,
    off: usize,
    /// the block read before it and its start: regions in the file's order step back over a block's end and on again
    other: (Vec<u8>, u64),
    /// `other` is the one read last, where `rd` goes on from
    back: bool,
}

impl BgzfAt {
    fn new(f: Src, idx: Vec<(u64, u64)>) -> BgzfAt {
        BgzfAt { rd: Bgzf::new(f, 0), idx, block: Vec::new(), at: 0, off: 0, other: (Vec::new(), 0), back: false }
    }

    /// How long the text is, a block more or less.
    fn text_len(&self) -> u64 {
        self.idx.last().map_or(0, |i| i.1).saturating_add(1 << 16)
    }

    /// The whole text; None when a block is damaged or the .gzi names one that is not there, which then decides what the
    /// C reads.
    fn whole(mut self) -> Option<Vec<u8>> {
        let mut text = Vec::new();
        text.try_reserve_exact(self.text_len() as usize).ok()?;
        let mut idx = self.idx.iter().peekable();
        let mut b = Vec::new();
        let mut ca = self.rd.read_block_at(0, &mut b).ok()?;
        while !b.is_empty() {
            idx.next_if_eq(&&(ca, text.len() as u64));
            text.extend_from_slice(&b);
            ca = self.rd.read_block(&mut b).ok()?;
        }
        idx.next().is_none().then_some(text)
    }

    /// After a failed read: nothing held, and no position a read could go on from.
    fn lost(&mut self) {
        self.block.clear();
        self.other.0.clear();
        (self.at, self.off) = (u64::MAX, 0);
    }

    /// Changes `block` and `other` about.
    fn swap(&mut self) {
        std::mem::swap(&mut self.block, &mut self.other.0);
        std::mem::swap(&mut self.at, &mut self.other.1);
        self.back = !self.back;
    }

    fn has(&self, u: u64) -> bool {
        u >= self.at && u - self.at < self.block.len() as u64
    }

    /// bgzf_useek: in a block held, or in the last indexed one starting at or before u; false when u is past its end.
    fn seek(&mut self, u: u64) -> bool {
        if !self.has(u) {
            self.swap();
        }
        if !self.has(u) {
            // into the older of the two
            if !self.back {
                self.swap();
            }
            self.back = false;
            let i = self.idx.partition_point(|&(_, ua)| ua <= u).saturating_sub(1);
            let (ca, ua) = self.idx[i];
            self.off = 0;
            self.at = ua;
            if self.rd.read_block_at(ca, &mut self.block).is_err() {
                self.lost();
                return false;
            }
            if u.wrapping_sub(ua) > self.block.len() as u64 {
                self.rd.fail();
                self.lost();
                return false;
            }
        }
        self.off = (u - self.at) as usize;
        true
    }

    /// bgzf_read at `pos`: the number of bytes, fewer at the end of the data; None (reported) when a block is damaged.
    fn read_at(&mut self, pos: usize, n: usize, out: &mut Vec<u8>) -> Option<usize> {
        if self.at + self.off as u64 != pos as u64 && !self.seek(pos as u64) {
            return None;
        }
        let mut got = 0;
        while got < n {
            if self.off == self.block.len() {
                let next = self.at + self.off as u64;
                let ok = if self.back {
                    // it is in `other`, or `rd` has to go back to it
                    self.seek(next)
                } else {
                    self.swap();
                    self.back = false;
                    (self.at, self.off) = (next, 0);
                    self.rd.read_block(&mut self.block).is_ok()
                };
                if !ok {
                    self.lost();
                    self.rd.read_failed(got, n);
                    return None;
                }
                if self.block.is_empty() {
                    break;
                }
                continue;
            }
            let k = (self.block.len() - self.off).min(n - got);
            out.extend_from_slice(&self.block[self.off..self.off + k]);
            self.off += k;
            got += k;
        }
        Some(got)
    }
}

impl Source {
    /// Appends up to n bytes from pos to out; the number appended, None when a BGZF block is damaged.
    fn read_at(&self, pos: usize, n: usize, out: &mut Vec<u8>) -> Option<usize> {
        match self {
            Source::Mem(d) => {
                let avail = d.len().saturating_sub(pos).min(n);
                out.extend_from_slice(&d[pos.min(d.len())..pos.min(d.len()) + avail]);
                Some(avail)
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
                Some(got)
            }
            Source::Bgzf(b) => b.borrow_mut().read_at(pos, n, out),
            Source::Gzip => None,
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
    win: &'a mut Vec<u8>,
    win_pos: usize,
}

impl Reader<'_> {
    /// Source::read_at, the same bytes.
    fn read_at(&mut self, pos: usize, n: usize, out: &mut Vec<u8>) -> Option<usize> {
        let Source::File(_) = self.data else { return self.data.read_at(pos, n, out) };
        // A chromosome on one line: straight to where it goes, not by way of a window of its length.
        if n > WINDOW {
            return self.data.read_at(pos, n, out);
        }
        if pos < self.win_pos || pos + n > self.win_pos + self.win.len() {
            self.win.clear();
            self.win_pos = pos;
            let want = self.span_end.saturating_sub(pos).min(WINDOW).max(n);
            self.data.read_at(pos, want, self.win)?;
        }
        let off = pos - self.win_pos;
        let avail = self.win.len().saturating_sub(off).min(n);
        out.extend_from_slice(&self.win[off..off + avail]);
        Some(avail)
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
    fai_load3(path, None, None)
}

/// fai_load3(fn, fnfai, fngzi, FAI_CREATE)
fn fai_load3(path: &str, fnfai: Option<&str>, fngzi: Option<&str>) -> Option<Reference> {
    use std::io::ErrorKind::NotFound;
    let fnfai = fnfai.map_or_else(|| format!("{path}.fai"), |s| s.to_string());
    let fngzi = fngzi.map_or_else(|| format!("{path}.gzi"), |s| s.to_string());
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
    let data = match comp {
        Compression::None => match std::fs::File::open(path) {
            Ok(file) => Source::File(file),
            Err(_) => return fail_open(),
        },
        Compression::Bgzf | Compression::Gzip => {
            let Ok(idx) = gzi_load(&fngzi) else {
                hts_err!("[E::fai_load3_core] Failed to load .gzi index: {fngzi}");
                return None;
            };
            if comp == Compression::Gzip {
                Source::Gzip
            } else {
                let Ok(src) = open_src(path) else { return fail_open() };
                Source::Bgzf(std::cell::RefCell::new(BgzfAt::new(src, idx)))
            }
        }
    };
    Some(Reference { fai, data })
}

impl Reference {
    /// The sequences in .fai order, with their lengths (for CRAM's refs_load_fai).
    pub fn entries(&self) -> Vec<(Vec<u8>, u64)> {
        self.fai.ents.iter().map(|e| (self.fai.name(e).to_vec(), e.len)).collect()
    }

    /// faidx_fetch_seq(fai, name, 0, INT_MAX, &len): the whole sequence, or None (with htslib's message).
    pub fn fetch_seq(&self, name: &[u8]) -> Option<Vec<u8>> {
        let Some(v) = self.fai.get(name) else {
            hts_err!("[E::faidx_adjust_position] The sequence \"{}\" was not found", String::from_utf8_lossy(name));
            return None;
        };
        // faidx_adjust_position(0, INT_MAX): from 0 to the end (INT_MAX past it)
        let len = v.len as i64;
        let end = if len <= i32::MAX as i64 { len - 1 } else { i32::MAX as i64 };
        let beg = 0;
        retrieve(&self.data, v, beg, end + 1).ok()
    }

    /// The length of a sequence in the index, None when the index has no such name.
    pub fn seq_len(&self, name: &[u8]) -> Option<i64> {
        self.fai.get(name).map(|v| v.len as i64)
    }

    /// faidx_fetch_seq64(fai, name, beg, end, &len): bases beg..=end (0-based), clamped to the sequence as
    /// faidx_adjust_position does (a range past the end is empty), or None (with htslib's message).
    pub fn fetch_range(&self, name: &[u8], beg: i64, end: i64) -> Option<Vec<u8>> {
        let Some(v) = self.fai.get(name) else {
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
        retrieve(&self.data, v, beg, end + 1).ok()
    }
}

/// fai_retrieve: bases beg..end.
fn retrieve(data: &Source, v: &Ent, beg: i64, end: i64) -> Result<Vec<u8>, ()> {
    let mut out = Vec::new();
    retrieve_into(data, v, beg, end, &mut Vec::new(), &mut out).map(|_| out)
}

/// The same into `out` (emptied first), through the window `win`; both keep their memory for the next call.
fn retrieve_into(data: &Source, v: &Ent, beg: i64, end: i64, win: &mut Vec<u8>, out: &mut Vec<u8>) -> Result<(), ()> {
    out.clear();
    retrieve_onto(data, v, beg, end, win, out)
}

/// The same put after what `out` holds.
fn retrieve_onto(data: &Source, v: &Ent, beg: i64, end: i64, win: &mut Vec<u8>, out: &mut Vec<u8>) -> Result<(), ()> {
    if v.line_blen == 0 {
        hts_err!("[E::fai_retrieve] Invalid line length in index: {}", v.line_blen);
        return Err(());
    }
    let mut pos = v.offset_of(beg) as usize;
    let seek_ok = match data {
        Source::Gzip => false,
        Source::Bgzf(b) => b.borrow_mut().seek(pos as u64),
        _ => true,
    };
    if !seek_ok {
        hts_err!("[E::fai_retrieve] Failed to retrieve block. (Seeking in a compressed, .gzi unindexed, file?)");
        return Err(());
    }
    let blen = v.line_blen as i64;
    let line_len = blen + v.line_extra as i64;
    let mut remaining = (end - beg).max(0);
    // the bytes read below: the bases and at most a line end for each line they touch, and one more
    let span = remaining + (remaining / blen + 2) * (line_len - blen);
    win.clear();
    let mut src = Reader { data, span_end: pos + span as usize, win, win_pos: pos };
    let mut read = |n: i64, out: &mut Vec<u8>| -> Result<(), ()> {
        let got = src.read_at(pos, n as usize, out);
        pos += n as usize;
        if got == Some(n as usize) { Ok(()) } else { Err(retrieve_failed(got == Some(0))) }
    };
    if out.try_reserve_exact(remaining as usize + (line_len - blen) as usize).is_err() {
        return Err(());
    }
    let firstline_blen = blen - beg % blen;
    if remaining <= firstline_blen {
        return read(remaining, out);
    }
    let keep = out.len();
    read(line_len - beg % blen, out)?;
    out.truncate(keep + firstline_blen as usize);
    remaining -= firstline_blen;
    while remaining > blen {
        let keep = out.len();
        read(line_len, out)?;
        out.truncate(keep + blen as usize);
        remaining -= blen;
    }
    if remaining > 0 { read(remaining, out) } else { Ok(()) }
}

/// fai_retrieve's message for a read that came short: with nothing at all, or with fewer bytes than asked for.
fn retrieve_failed(nothing: bool) {
    let why = if nothing { "unexpected end of file" } else { "error reading file" };
    hts_err!("[E::fai_retrieve] Failed to retrieve block: {why}");
}

impl Ent {
    /// The place in the file of base i.
    fn offset_of(&self, i: i64) -> u64 {
        let blen = self.line_blen;
        self.seq_offset.wrapping_add((i as u64 / blen).wrapping_mul(blen + self.line_extra as u64)).wrapping_add(i as u64 % blen)
    }
}

/// How many bases of a region write_output holds at once.
const CHUNK: i64 = 1 << 18;

/// Buffers kept from one region to the next: fai_retrieve's window, the bases, and the lines to write.
#[derive(Default)]
struct Bufs {
    win: Vec<u8>,
    bases: Vec<u8>,
    out: Vec<u8>,
}

/// fai_fetch64 for write_output, which can give a long region of a plain file a CHUNK at a time. The C has the whole
/// sequence before it writes any of it and writes none when the file ends too early, so that is looked at first, with
/// fai_retrieve's message. A compressed file shows its damage only when it is unpacked: its region is held whole, as in
/// the C.
struct Fetch<'a> {
    data: &'a Source,
    e: &'a Ent,
    v: &'a Val,
    bases: Bases<'a>,
}

enum Bases<'a> {
    /// All of them.
    Held(&'a mut [u8]),
    /// To be read, a CHUNK at a time: a window and a buffer for that.
    File(&'a mut Vec<u8>, &'a mut Vec<u8>),
}

impl<'a> Fetch<'a> {
    fn new(data: &'a Source, e: &'a Ent, v: &'a Val, win: &'a mut Vec<u8>, buf: &'a mut Vec<u8>) -> Result<Self, ()> {
        let (beg, end) = (v.beg, v.end);
        let mut size = None;
        if let Source::File(f) = data
            && end - beg > CHUNK
            && e.line_blen > 0
        {
            size = f.metadata().ok().filter(|m| m.is_file()).map(|m| m.len());
        }
        let bases = match size {
            None => {
                retrieve_into(data, e, beg, end, win, buf)?;
                Bases::Held(buf)
            }
            // the last base is in the file, and with it all that fai_retrieve reads before it
            Some(size) if e.offset_of(end - 1) < size => Bases::File(win, buf),
            // fai_retrieve reads line by line: the file ends within a line, or before the line (the region) starts
            Some(size) => {
                let line_len = e.line_blen + e.line_extra as u64;
                retrieve_failed(size <= e.offset_of(beg) || (size - e.seq_offset) % line_len == 0);
                return Err(());
            }
        };
        Ok(Fetch { data, e, v, bases })
    }

    /// Hands the region over in pieces: from its start, or with `rev` its reverse complement.
    fn each(&mut self, rev: bool, mut f: impl FnMut(&[u8]) -> Result<(), Fail>) -> Result<(), Fail> {
        let len = self.v.end - self.v.beg;
        let mut done = 0;
        while done < len {
            let n = CHUNK.min(len - done);
            let at = if rev { len - done - n } else { done };
            let piece = match &mut self.bases {
                Bases::Held(b) => &mut b[at as usize..(at + n) as usize],
                Bases::File(win, buf) => {
                    let b = self.v.beg + at;
                    retrieve_into(self.data, self.e, b, b + n, win, buf).map_err(|_| Fail::Fetch)?;
                    &mut buf[..]
                }
            };
            if rev {
                piece.reverse();
                piece.iter_mut().for_each(|c| *c = COMP_BASE[*c as usize]);
            }
            f(piece)?;
            done += n;
        }
        Ok(())
    }
}

/// Regions of a BGZF FASTA read ahead in the order they have in the file. Each block is unpacked once a batch then, where
/// small regions given in any other order (`-r`) would unpack one each: the C does, and 20,000 of them cost it 35 times
/// what unpacking a 20 Mb FASTA once does. Where several batches would go over the file again and again, it is unpacked
/// once and held, the one case where a FASTA is.
struct Ahead {
    /// The FASTA once more, None when nothing is read ahead (any more). What fails here fails silently and ends it: the
    /// region is read again in its turn, and reported then.
    data: Option<Source>,
    /// The whole text, a Source::Mem.
    whole: Option<Source>,
    /// The batch: regions from..from + at.len(), and where in `bases` each is, if it was read.
    from: usize,
    at: Vec<Option<(Val, usize)>>,
    bases: Vec<u8>,
    win: Vec<u8>,
}

/// The most memory a batch may take, its bases and AHEAD_EACH a region; with a small FASTA, twice the FASTA.
const AHEAD: u64 = 1 << 26;
const AHEAD_EACH: u64 = 128;

/// What to read a region from, and when it has been read already where it is and its bases.
type Place<'a> = (&'a Source, Option<(Val, &'a mut [u8])>);

impl Ahead {
    fn new(path: &str, fai: &Fai, data: &Source, regions: &[&[u8]]) -> Ahead {
        let mut a = Ahead { data: None, whole: None, from: 0, at: Vec::new(), bases: Vec::new(), win: Vec::new() };
        if let Source::Bgzf(b) = data
            && regions.len() >= 16
            // not a pipe: it could not be read twice
            && std::fs::metadata(path).is_ok_and(|m| m.is_file())
            && let Ok(f) = open_src(path)
        {
            let b = BgzfAt::new(f, b.borrow().idx.clone());
            crate::htslog::quietly(|| {
                if scattered(fai, b.text_len(), regions) {
                    a.whole = b.whole().map(Source::Mem);
                } else {
                    a.data = Some(Source::Bgzf(std::cell::RefCell::new(b)));
                }
            });
        }
        a
    }

    /// For region i, the one after the last asked for, with `data` the FASTA as it is read without this.
    fn get<'a>(&'a mut self, fai: &Fai, data: &'a Source, regions: &[&[u8]], i: usize) -> Place<'a> {
        if self.data.is_some() && i >= self.from + self.at.len() {
            self.from = i;
            self.at.clear();
            self.bases.clear();
            if crate::htslog::quietly(|| self.batch(fai, &regions[i..])).is_err() {
                // the C reads nothing after the region that fails, whatever could still be read
                self.data = None;
                self.at.clear();
            }
        }
        if let Some(w) = &self.whole {
            return (w, None);
        }
        let read = self.at.get_mut(i - self.from).and_then(Option::take);
        let read = read.map(|(v, at)| {
            let n = (v.end - v.beg) as usize;
            (v, &mut self.bases[at..at + n])
        });
        (data, read)
    }

    fn batch(&mut self, fai: &Fai, regions: &[&[u8]]) -> Result<(), ()> {
        let Some(data @ Source::Bgzf(b)) = &self.data else { return Ok(()) };
        let most = AHEAD.min(b.borrow().text_len().saturating_mul(2));
        let (mut order, mut bases, mut extra) = (Vec::new(), 0, 0);
        for name in regions {
            let v = get_val(fai, name).filter(|v| (1..=CHUNK).contains(&(v.end - v.beg)) && fai.ents[v.id as usize].line_blen > 0);
            if let Some(v) = &v {
                let e = &fai.ents[v.id as usize];
                order.push((e.offset_of(v.beg), self.at.len() as u32));
                bases += (v.end - v.beg) as u64;
                extra = extra.max(e.line_extra.min(1 << 16) as usize);
            }
            self.at.push(v.map(|v| (v, 0)));
            if bases + AHEAD_EACH * self.at.len() as u64 >= most {
                break;
            }
        }
        order.sort_unstable();
        self.bases.reserve_exact(bases as usize + extra);
        for (_, k) in order {
            if let Some((v, at)) = &mut self.at[k as usize] {
                *at = self.bases.len();
                retrieve_onto(data, &fai.ents[v.id as usize], v.beg, v.end, &mut self.win, &mut self.bases)?;
            }
        }
        Ok(())
    }
}

/// Whether batches of these regions, with the long ones that are read in their turn, would unpack more than the whole
/// text (of `text` bytes) and a quarter: told from up to 4096 of them, by what the samples of a batch span.
fn scattered(fai: &Fai, text: u64, regions: &[&[u8]]) -> bool {
    const BLOCK: u128 = 1 << 16;
    let each = regions.len().div_ceil(4096);
    let step = each as u128;
    let (mut short, mut memory, mut unpacked) = (Vec::new(), 0, 0);
    for v in regions.iter().step_by(each).filter_map(|name| get_val(fai, name)) {
        let e = &fai.ents[v.id as usize];
        if v.beg >= v.end || e.line_blen == 0 {
            continue;
        }
        let (beg, end) = (e.offset_of(v.beg) as u128, e.offset_of(v.end) as u128);
        let len = end.saturating_sub(beg);
        if v.end - v.beg > CHUNK {
            unpacked += (len + BLOCK) * step;
        } else {
            short.push((beg, beg + len));
            memory += (len + AHEAD_EACH as u128) * step;
        }
    }
    let batch = short.len() as u128 * AHEAD.min(text.saturating_mul(2)) as u128 / memory.max(1);
    for b in short.chunks(batch.clamp(2, 1 << 20) as usize) {
        let (beg, end) = b.iter().fold((u128::MAX, 0), |(x, y), &(beg, end)| (x.min(beg), y.max(end)));
        let apart: u128 = b.iter().map(|&(beg, end)| (end - beg + BLOCK) * step).sum();
        unpacked += apart.min(end - beg);
    }
    unpacked > text as u128 + text as u128 / 4
}

/// Why a region's output stopped.
enum Fail {
    /// The sequence could not be read (reported).
    Fetch,
    /// The output could not be written.
    Write,
}

/// Where faidx writes its regions, and how.
struct Output<'a> {
    fai: &'a Fai,
    w: &'a mut dyn Write,
    ignore: bool,
    /// -n: bases a line, 0 for one line, below 0 for the lines of the FASTA
    wrap: i64,
    rev: bool,
    pos_name: &'a [u8],
    neg_name: &'a [u8],
    bufs: Bufs,
}

impl Output<'_> {
    /// write_output.
    fn region(&mut self, name: &[u8], (data, ready): Place) -> Result<(), Fail> {
        let Bufs { win, bases, out } = &mut self.bufs;
        let (mut val, ready) = ready.map_or_else(|| (get_val(self.fai, name), None), |(v, b)| (Some(v), Some(b)));
        let mut wrap = self.wrap;
        if wrap < 0 {
            // fai_line_length asks fai_get_val first, and fai_fetch64 again: what it reports is there twice
            wrap = val.as_ref().map_or(-1, |v| i64::try_from(self.fai.ents[v.id as usize].line_blen).unwrap_or(-1));
            if val.is_none() {
                val = get_val(self.fai, name);
            }
        }
        if wrap <= 0 {
            wrap = HTS_POS_MAX;
        }
        let seq = val.as_ref().map(|v| {
            let e = &self.fai.ents[v.id as usize];
            match ready {
                Some(b) => Ok(Fetch { data, e, v, bases: Bases::Held(b) }),
                None => Fetch::new(data, e, v, win, bases),
            }
        });
        out.clear();
        out.push(b'>');
        out.extend_from_slice(name);
        out.extend_from_slice(if self.rev { self.neg_name } else { self.pos_name });
        out.push(b'\n');
        // write_line
        let (Some(Ok(mut seq)), Some(v)) = (seq, &val) else {
            self.w.write_all(out).map_err(|_| Fail::Write)?;
            eprintln!("[faidx] Failed to fetch sequence in {}", text(name));
            return if self.ignore && val.is_none() { Ok(()) } else { Err(Fail::Fetch) };
        };
        let len = v.end - v.beg;
        if len == 0 {
            eprintln!("[faidx] Zero length sequence: {}", text(name));
        } else if v.asked.is_some_and(|n| n != len) {
            eprintln!("[faidx] Truncated sequence: {}", text(name));
        }
        let mut col = 0;
        seq.each(self.rev, |mut s| {
            while !s.is_empty() {
                let (line, rest) = s.split_at(s.len().min((wrap - col) as usize));
                out.extend_from_slice(line);
                col += line.len() as i64;
                if col == wrap {
                    out.push(b'\n');
                    col = 0;
                }
                s = rest;
            }
            let r = self.w.write_all(out).map_err(|_| Fail::Write);
            out.clear();
            r
        })?;
        if col > 0 {
            out.push(b'\n');
        }
        // the name line of an empty region, or the last line's end
        self.w.write_all(out).map_err(|_| Fail::Write)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rng(seed: u64) -> impl FnMut(u64) -> usize {
        let mut x = seed;
        move |n| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((x >> 33) % n) as usize
        }
    }

    /// htslib's fai_build_core, fai_insert_index and fai_save, a byte at a time over the whole text: the .fai, or the
    /// error line.
    fn c_build(d: &[u8]) -> Result<Vec<u8>, String> {
        #[derive(PartialEq)]
        enum St {
            OutRead,
            InName,
            InSeq,
            SeqEnd,
            InQual,
        }
        use St::*;
        let mut at = 0;
        macro_rules! getc {
            () => {{
                at += 1;
                if at <= d.len() { d[at - 1] as i32 } else { at = d.len(); -1 }
            }};
        }
        let nl = b'\n' as i32;
        let (mut state, mut read_done, mut line_num, mut fastq) = (OutRead, false, 1, None);
        let (mut seq_offset, mut qual_offset) = (0, 0);
        let (mut seq_len, mut qual_len, mut char_len, mut line_len) = (0u64, 0u64, 0u64, 0u64);
        let mut name: Vec<u8> = Vec::new();
        let mut rows: Vec<(Vec<u8>, String, usize)> = Vec::new();
        macro_rules! fail {
            ($($t:tt)*) => { return Err(format!("[E::fai_build_core] {}", format!($($t)*))) };
        }
        macro_rules! insert {
            () => {
                if line_len < char_len {
                    return Err(format!("[E::fai_insert_index] Malformed line: width ({line_len}) less than base count ({char_len})"));
                }
                let key = name.split(|&c| c == 0).next().unwrap().to_vec();
                if !rows.iter().any(|r| r.0 == key) {
                    rows.push((key, format!("\t{seq_len}\t{seq_offset}\t{char_len}\t{line_len}"), qual_offset));
                }
            };
        }
        loop {
            let mut c = getc!();
            if c < 0 {
                break;
            }
            let shown = |n: &[u8]| String::from_utf8_lossy(n.split(|&c| c == 0).next().unwrap()).into_owned();
            match state {
                OutRead => match c as u8 {
                    b'>' if fastq == Some(true) => fail!("Found '>' in a FASTQ file, error at line {line_num}"),
                    b'@' if fastq == Some(false) => fail!("Found '@' in a FASTA file, error at line {line_num}"),
                    b'>' | b'@' => {
                        fastq = Some(c == b'@' as i32);
                        state = InName;
                    }
                    b'\r' if getc!() == nl => line_num += 1,
                    b'\r' => fail!("Format error, carriage return not followed by new line at line {line_num}"),
                    b'\n' => line_num += 1,
                    32..127 => fail!("Format error, unexpected \"{}\" at line {line_num}", c as u8 as char),
                    _ => fail!("Format error, unexpected character at line {line_num}"),
                },
                InName => {
                    if read_done {
                        insert!();
                        read_done = false;
                    }
                    name.clear();
                    loop {
                        if !isspace(c as u8) {
                            name.push(c as u8);
                        } else if !name.is_empty() || c == nl {
                            break;
                        }
                        c = getc!();
                        if c < 0 {
                            fail!("The last entry '{}' has no sequence at line {line_num}", shown(&name));
                        }
                    }
                    while c >= 0 && c != nl {
                        c = getc!();
                    }
                    (state, seq_len, qual_len, char_len, line_len, seq_offset) = (InSeq, 0, 0, 0, 0, at);
                    line_num += 1;
                }
                InSeq | SeqEnd if c == b'+' as i32 && fastq == Some(true) => {
                    state = InQual;
                    while c >= 0 && c != nl {
                        c = getc!();
                    }
                    qual_offset = at;
                    line_num += 1;
                }
                SeqEnd => fail!("Format error, expecting '+', got '{}' at line {line_num}", c as u8 as char),
                InSeq if fastq == Some(false) && c == nl => {
                    state = OutRead;
                    line_num += 1;
                }
                InSeq if fastq == Some(false) && c == b'>' as i32 => state = InName,
                InSeq if c == nl => fail!("Inlined empty line is not allowed in sequence '{}' at line {line_num}", shown(&name)),
                InQual if c == nl && !read_done => {
                    fail!("Inlined empty line is not allowed in quality of sequence '{}' at line {line_num}", shown(&name))
                }
                InQual if c == nl => {
                    state = OutRead;
                    line_num += 1;
                }
                InQual if c == b'@' as i32 && read_done => state = InName,
                InSeq | InQual => {
                    let (mut ll, mut cl) = (0, 0);
                    while c >= 0 && c != nl {
                        ll += 1;
                        cl += (33..127).contains(&c) as u64;
                        c = getc!();
                    }
                    ll += 1;
                    if state == InSeq {
                        read_done |= fastq == Some(false);
                        seq_len += cl;
                        if line_len == 0 {
                            (line_len, char_len) = (ll, cl);
                        } else if line_len > ll {
                            state = if fastq == Some(false) { OutRead } else { SeqEnd };
                        } else if line_len < ll {
                            fail!("Different line length in sequence '{}' at line {line_num}", shown(&name));
                        }
                    } else {
                        qual_len += cl;
                        if line_len < ll {
                            fail!("Quality line length too long in '{}' at line {line_num}", shown(&name));
                        } else if qual_len == seq_len {
                            read_done = true;
                        } else if qual_len > seq_len {
                            fail!("Quality length longer than sequence in '{}' at line {line_num}", shown(&name));
                        } else if line_len > ll {
                            fail!("Quality line length too short in '{}' at line {line_num}", shown(&name));
                        }
                    }
                    line_num += 1;
                }
            }
        }
        if !read_done {
            fail!("File truncated at line {line_num}");
        }
        insert!();
        let mut o = Vec::new();
        for (n, r, q) in rows {
            o.extend_from_slice(&n);
            o.extend_from_slice(r.as_bytes());
            o.extend_from_slice(if fastq == Some(true) { format!("\t{q}\n") } else { "\n".into() }.as_bytes());
        }
        Ok(o)
    }

    /// A FASTA or FASTQ of a few records, LF or CRLF, then up to two bytes put in, changed or taken out, or its end cut.
    fn odd_text(rnd: &mut impl FnMut(u64) -> usize) -> Vec<u8> {
        let (mut t, fastq) = (Vec::new(), rnd(3) == 0);
        let eol: &[u8] = if rnd(4) == 0 { b"\r\n" } else { b"\n" };
        for i in 0..1 + rnd(4) {
            t.push(if fastq { b'@' } else { b'>' });
            t.extend_from_slice([format!("s{i}"), format!("s{i} some words"), "dup".into(), "n".repeat(40)][rnd(4)].as_bytes());
            t.extend_from_slice(eol);
            let width = [1, 7, 20, 33][rnd(4)];
            let len = [0, 1, width, 2 * width, 3 * width + rnd(width as u64)][rnd(5)];
            for part in 0..1 + fastq as usize {
                if part == 1 {
                    t.extend_from_slice(b"+");
                    t.extend_from_slice(eol);
                }
                let bases: Vec<u8> = (0..len).map(|_| if part == 1 { b"@+>I!~"[rnd(6)] } else { b"ACGTN"[rnd(5)] }).collect();
                for l in bases.chunks(width) {
                    t.extend_from_slice(l);
                    t.extend_from_slice(eol);
                }
            }
            if rnd(6) == 0 {
                t.extend_from_slice(eol);
            }
        }
        for _ in 0..[0, 0, 0, 1, 2][rnd(5)] {
            let (k, c) = (rnd(t.len() as u64), b"\n\r> @+\0\x7fA"[rnd(9)]);
            match rnd(4) {
                0 => t.insert(k, c),
                1 => t[k] = c,
                2 => drop(t.remove(k)),
                _ => t.truncate(k.max(1)),
            }
        }
        t
    }

    struct Dir(std::path::PathBuf);

    impl Dir {
        fn new(what: &str) -> Dir {
            let d = std::env::temp_dir().join(format!("samtools-rs-faidx-{what}-{}", std::process::id()));
            std::fs::create_dir_all(&d).unwrap();
            Dir(d)
        }
        fn file(&self, name: &str) -> String {
            self.0.join(name).to_str().unwrap().to_string()
        }
    }

    impl Drop for Dir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    /// `t` as BGZF, its blocks ending where `ends` says (an end given twice makes an empty block).
    fn write_bgzf(path: &str, t: &[u8], ends: &[usize]) {
        let f = std::fs::File::create(path).unwrap();
        let mut w = crate::out::BgzfOut::new(Box::new(f), Some(1), 0);
        let mut from = 0;
        for &e in ends {
            w.write_all(&t[from..e]).unwrap();
            w.flush_block().unwrap();
            from = e;
        }
        w.write_all(&t[from..]).unwrap();
        w.finish().unwrap();
    }

    /// The index built piece by piece is the C's, and so is the error line, wherever a piece ends: in a name, a line, a
    /// CRLF or a '+' line; the same for a BGZF text with blocks that end anywhere.
    #[test]
    fn index_in_pieces_is_the_c_index() {
        let dir = Dir::new("pieces");
        let (fa, gz) = (dir.file("t.fa"), dir.file("t.fa.gz"));
        let mut rnd = rng(7);
        let (mut good, mut bad) = (0, 0);
        let fai = |d: &mut Text| {
            build_core(d).map(|f| {
                let mut o = Vec::new();
                f.save(&mut o).unwrap();
                o
            })
        };
        for _ in 0..600 {
            let t = odd_text(&mut rnd);
            let want = c_build(&t);
            if want.is_ok() { good += 1 } else { bad += 1 }
            std::fs::write(&fa, &t).unwrap();
            for piece in [1, 2, 3, 5, 16, 61, PIECE] {
                let mut d = Text::new(TextSrc::Plain(open_src(&fa).unwrap()));
                d.buf.truncate(piece);
                assert_eq!(fai(&mut d), want, "pieces of {piece}: {:?}", String::from_utf8_lossy(&t));
            }
            let mut ends: Vec<usize> = (0..rnd(6)).map(|_| rnd(t.len() as u64 + 1)).collect();
            ends.sort();
            write_bgzf(&gz, &t, &ends);
            let mut d = Text::new(TextSrc::Bgzf(Box::new(Bgzf::new(open_src(&gz).unwrap(), 0))));
            assert_eq!(fai(&mut d), want, "blocks at {ends:?}: {:?}", String::from_utf8_lossy(&t));
        }
        assert!(good > 100 && bad > 100, "{good} good, {bad} bad");
    }

    /// Lines longer than a piece, and a name across the edge of one.
    #[test]
    fn long_lines_cross_pieces() {
        let dir = Dir::new("long");
        let fa = dir.file("t.fa");
        for (name, width) in [(PIECE - 5, 60), (5, PIECE - 7), (5, PIECE), (PIECE + 9, 2 * PIECE + 3), (1, 5 * PIECE)] {
            let mut t = vec![b'>'];
            t.extend(std::iter::repeat_n(b'n', name));
            t.extend_from_slice(b" words\n");
            let seq: Vec<u8> = (0..3 * width + 11).map(|i| b"ACGT"[i % 4]).collect();
            for l in seq.chunks(width) {
                t.extend_from_slice(l);
                t.push(b'\n');
            }
            t.extend_from_slice(b">b\nAC");
            std::fs::write(&fa, &t).unwrap();
            let mut d = Text::new(TextSrc::Plain(open_src(&fa).unwrap()));
            let mut o = Vec::new();
            build_core(&mut d).unwrap().save(&mut o).unwrap();
            assert!(d.buf.len() == PIECE);
            assert_eq!(Ok(o), c_build(&t), "{name} {width}");
        }
    }

    /// fai_fetch64, reverse_complement and write_line of samtools faidx.c over the whole text `t`: what it writes, and
    /// whether it fails (a file that ends too early: the name line alone).
    #[allow(clippy::too_many_arguments)]
    fn c_output(t: &[u8], e: &Ent, name: &str, beg: usize, end: usize, wrap: usize, rev: bool) -> (Vec<u8>, bool) {
        let (blen, llen) = (e.line_blen as usize, e.line_blen as usize + e.line_extra as usize);
        let mut o = format!(">{name}:{}-{end}{}\n", beg + 1, if rev { "/rc" } else { "" }).into_bytes();
        let mut seq = Vec::new();
        for i in beg..end {
            let Some(&c) = t.get(e.seq_offset as usize + i / blen * llen + i % blen) else { return (o, true) };
            seq.push(c);
        }
        if rev {
            seq.reverse();
            seq.iter_mut().for_each(|c| *c = COMP_BASE[*c as usize]);
        }
        let mut i = 0;
        while i < seq.len() {
            o.extend_from_slice(&seq[i..seq.len().min(i + wrap)]);
            o.push(b'\n');
            i += wrap;
        }
        (o, false)
    }

    fn output<'a>(r: &'a Reference, w: &'a mut Vec<u8>, wrap: i64, rev: bool) -> Output<'a> {
        Output { fai: &r.fai, w, ignore: false, wrap, rev, pos_name: b"", neg_name: b"/rc", bufs: Bufs::default() }
    }

    /// Many regions of a BGZF FASTA read ahead are the ones read one by one: in any order, over block ends, twice, unknown,
    /// empty and long ones between them; in one batch, in several, and from the whole text where the batches would go over
    /// the file again and again; and when a block is damaged, up to the region that needs it.
    #[test]
    fn regions_read_ahead_are_the_same() {
        let dir = Dir::new("ahead");
        let gz = dir.file("t.fa.gz");
        let mut rnd = rng(11);
        let mut t = Vec::new();
        for name in ["a", "b"] {
            t.extend_from_slice(format!(">{name}\n").as_bytes());
            let seq: Vec<u8> = (0..1_200_000).map(|_| b"ACGT"[rnd(4)]).collect();
            seq.chunks(70).for_each(|l| t.extend_from_slice(&[l, b"\n"].concat()));
        }
        write_bgzf(&gz, &t, &(1..t.len() / 9000).map(|k| k * 9000).collect::<Vec<_>>());
        let mut list = |n: usize, len: u64| -> Vec<(usize, usize, usize)> {
            let mut v: Vec<_> = (0..n).map(|_| (rnd(2), 1 + rnd(1_200_000), 1 + rnd(len))).collect();
            v.insert(n / 2, (1, 7, 263_000));
            v
        };
        let text = |v: &[(usize, usize, usize)]| {
            let mut v: Vec<_> = v.iter().map(|&(n, b, l)| format!("{}:{b}-{}", ["a", "b"][n], b + l - 1)).collect();
            for (i, more) in ["nope", "a:1200001-1200005", "b:1-20000", "a:5-5"].iter().enumerate() {
                v.insert(90 * i + 40, more.to_string());
                v.insert(90 * i + 70, more.to_string());
            }
            v.into_iter().map(String::into_bytes).collect::<Vec<_>>()
        };
        let (few, mut many) = (text(&list(500, 300)), list(4500, 3000));
        let any_order = text(&many);
        many.sort_unstable();
        let in_order = text(&many);
        let run = |r: &Reference, regions: &[Vec<u8>], ahead: bool| {
            let regions: Vec<&[u8]> = regions.iter().map(|r| &r[..]).collect();
            let mut ahead = Ahead::new(&gz, &r.fai, &r.data, &regions[..if ahead { regions.len() } else { 1 }]);
            let (mut o, mut fails) = (Vec::new(), Vec::new());
            for (i, name) in regions.iter().enumerate() {
                let from = ahead.get(&r.fai, &r.data, &regions, i);
                if let Err(Fail::Fetch) = output(r, &mut o, 60, false).region(name, from) {
                    fails.push(i);
                }
            }
            ((o, fails), ahead)
        };
        let good = fai_load(&gz).unwrap();
        for (regions, batches, whole) in [(&few, 1, false), (&in_order, 2, false), (&any_order, 1, true)] {
            let want = run(&good, regions, false).0;
            assert_eq!(want.1.len(), 2, "only the unknown name fails");
            let (got, ahead) = run(&good, regions, true);
            assert!(got == want);
            assert_eq!((ahead.whole.is_some(), ahead.data.is_some()), (whole, !whole));
            assert!(whole || (ahead.from > 0) == (batches > 1) && ahead.bases.len() > 50_000);
        }
        // a byte of a block in the middle changed
        let mut z = std::fs::read(&gz).unwrap();
        let at = z.len() / 2;
        z[at] ^= 0x55;
        std::fs::write(&gz, &z).unwrap();
        for regions in [&few, &in_order, &any_order] {
            let (one, two) = (fai_load(&gz).unwrap(), fai_load(&gz).unwrap());
            let want = run(&one, regions, false).0;
            let (got, ahead) = run(&two, regions, true);
            assert!(got == want && want.1.len() > 2 && ahead.data.is_none() && ahead.whole.is_none());
        }
    }

    /// Regions written out a CHUNK at a time, and those of a BGZF file, are the C's bytes: both strands, several widths,
    /// LF and CRLF, one long line, and a file cut short after its .fai was made, which gives no base at all.
    #[test]
    fn regions_in_chunks_are_the_c_output() {
        let dir = Dir::new("chunks");
        let (fa, gz) = (dir.file("t.fa"), dir.file("t.fa.gz"));
        let mut rnd = rng(3);
        let mut t = Vec::new();
        for (name, len, width, eol) in [("a", 700_001usize, 60usize, "\n"), ("b", 600_000, 71, "\r\n"), ("c", 1_200_000, 2_000_000, "\n")] {
            t.extend_from_slice(format!(">{name}\n").as_bytes());
            let seq: Vec<u8> = (0..len).map(|_| b"ACGTNacgt"[rnd(9)]).collect();
            for l in seq.chunks(width) {
                t.extend_from_slice(l);
                t.extend_from_slice(eol.as_bytes());
            }
        }
        std::fs::write(&fa, &t).unwrap();
        let ends: Vec<usize> = (1..t.len() / 50_000).map(|k| k * 50_000).collect();
        write_bgzf(&gz, &t, &ends);
        let (plain, packed) = (fai_load(&fa).unwrap(), fai_load(&gz).unwrap());
        assert!(matches!(packed.data, Source::Bgzf(_)));
        let run = |r: &Reference, name: &str, beg: usize, end: usize, wrap: usize, rev: bool| {
            let mut o = Vec::new();
            let region = format!("{name}:{}-{end}", beg + 1);
            let bad = output(r, &mut o, wrap as i64, rev).region(region.as_bytes(), (&r.data, None)).is_err();
            (o, bad)
        };
        let chunk = CHUNK as usize;
        let mut compare = |t: &[u8], r: &Reference, n: usize| {
            for e in &r.fai.ents {
                let (name, len) = (std::str::from_utf8(r.fai.name(e)).unwrap(), e.len as usize);
                let mut regions = vec![(0, len), (0, chunk), (0, chunk + 1), (1, 2 * chunk + 1), (len - chunk - 1, len), (59, 61)];
                regions.extend((0..n).map(|_| (rnd(len as u64), rnd(len as u64))).map(|(a, b)| (a.min(b), a.max(b) + 1)));
                for (beg, end) in regions {
                    let (wrap, rev) = ([60, 1, 71, 100_000, chunk, 3_000_000][rnd(6)], rnd(2) == 1);
                    let (got, want) = (run(r, name, beg, end, wrap, rev), c_output(t, e, name, beg, end, wrap, rev));
                    assert!(got == want, "{name}:{beg}-{end} wrap {wrap} rev {rev}: {} and {} bytes", got.0.len(), want.0.len());
                }
            }
        };
        compare(&t, &plain, 20);
        compare(&t, &packed, 20);
        // cut inside c, then inside b and a: a region is written whole or not at all
        for cut in [t.len() - 2, t.len() - 500_000, 1_000_000, 300_000, 61 * 4000 + 3] {
            std::fs::write(&fa, &t[..cut]).unwrap();
            compare(&t[..cut], &plain, 10);
        }
    }

    /// The names' hash: every name found, in file order, through many growths; one not there is not.
    #[test]
    fn names_are_found() {
        let mut f = Fai::new();
        for i in 0..5000u64 {
            f.insert(format!("read/{}", i * 7).as_bytes(), i, 1, 1, 0, 0).unwrap();
        }
        assert!((0..5000u64).all(|i| f.get(format!("read/{}", i * 7).as_bytes()).is_some_and(|e| e.len == i)));
        assert!(f.get(b"read/1").is_none() && f.get(b"").is_none());
        // a name already there is left out (with the C's warning)
        f.insert(b"read/7", 99, 1, 1, 0, 0).unwrap();
        assert!(f.ents.len() == 5000 && f.get(b"read/7").unwrap().len == 1);
    }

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
            for e in &r.fai.ents {
                let len = e.len as i64;
                let mut regions = vec![(0, len), (0, 1), (len - 1, len), (59, 61), (w - 3, w + 200), (2 * w - 70, 3 * w)];
                for _ in 0..50 {
                    let b = (next() as i64) % len;
                    regions.push((b, b + (next() as i64) % (2 * w)));
                }
                for (b, end) in regions {
                    let (b, end) = (b.min(len), end.min(len));
                    assert_eq!(retrieve(data, e, b, end), retrieve(mem, e, b, end), "{b}-{end}");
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
