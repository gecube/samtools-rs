//! Alignment output for the slice-3 commands: BAM (any level, threads) or SAM text, to a file or stdout, with an
//! optional BAI written after the BAM is closed (`--write-index` / `out.bam##idx##out.bam.bai`).

use std::io;

use crate::bam::{Header, Record};
use crate::out::{BgzfOut, TextOut, open_out};

pub enum AlnOut {
    Bam(BgzfOut, Vec<u8>),
    Sam(TextOut),
    /// BGZF-compressed SAM: the header then a flush, each line a unit (sam_write1's bgzf_flush_try).
    SamGz(BgzfOut, Vec<u8>),
    /// CRAM, with the reference for the header's M5/UR and the records (None: from the @SQ M5/UR, or unmapped), and the
    /// .crai to write at close (--write-index: cram_index).
    Cram(Box<crate::cram::writer::CramWriter>, Option<String>, Option<String>),
}

/// What sam_open_mode makes of a file name's extension: Some(true) BAM, Some(false) SAM, None unknown.
pub fn ext_is_bam(path: &str) -> Option<bool> {
    let base = match path.find("##idx##") {
        Some(p) => &path[..p],
        None => path,
    };
    if base == "-" {
        return None;
    }
    let name = base.rsplit('/').next().unwrap_or(base);
    let dot = name.rfind('.')?;
    let ext = &name[dot + 1..];
    if ext.eq_ignore_ascii_case("bam") {
        Some(true)
    } else if ext.eq_ignore_ascii_case("sam") {
        Some(false)
    } else {
        None
    }
}

/// hts_open_format's failure for an output: its log line, and the text for the command's own message.
pub fn open_error(path: &str, e: &io::Error) -> String {
    let m = crate::cram::writer::strerror(e);
    hts_err!("[E::hts_open_format] Failed to open file \"{path}\" : {m}");
    m
}

/// sam_open_mode's CRAM by extension: the file's (before any ##idx##) ends in .cram, either case.
pub fn ext_is_cram(path: &str) -> bool {
    let base = path.find("##idx##").map_or(path, |p| &path[..p]);
    let name = base.rsplit('/').next().unwrap_or(base);
    name.rfind('.').is_some_and(|d| name[d + 1..].eq_ignore_ascii_case("cram"))
}

/// -O's format name, the part before any comma.
pub fn fmt_name(a: &[u8]) -> &[u8] {
    a.split(|&c| c == b',').next().unwrap_or(a)
}

/// Splits "out.bam##idx##out.bam.bai" into the file and its index.
pub fn split_idx(path: &str) -> (&str, Option<&str>) {
    match path.find("##idx##") {
        Some(p) => (&path[..p], Some(&path[p + 7..])),
        None => (path, None),
    }
}

/// auto_index (samtools sam_utils.c), called after the header is written: the index file and its min_shift (0 BAI,
/// 14 CSI) for an output written with --write-index. "x.bam##idx##NAME" names it (BAI when NAME ends in .bai), else
/// it is the output's name plus ".csi". None for standard output (no message: the command fails quietly), and, after
/// sam_idx_init's refusal as samtools prints it, for an output that is not BGZF (plain SAM).
pub fn auto_index(fn_out: &str, bgzf: bool, enoent: bool) -> Option<(String, i32)> {
    if fn_out.is_empty() || fn_out == "-" {
        return None;
    }
    let (name, min_shift) = match split_idx(fn_out) {
        (_, Some(idx)) => (idx.to_string(), if idx.ends_with(".bai") { 0 } else { 14 }),
        (file, None) => (format!("{file}.csi"), 14),
    };
    if !bgzf {
        // print_error_errno adds strerror(errno) when errno is set. `enoent`: the caller's errno is still ENOENT
        // from an earlier failed lookup (always on macOS; on Linux after sort's stat of its absent temp prefix, and
        // in merge), else 0 and no suffix.
        if enoent {
            eprintln!("samtools auto_index: failed to open index \"{name}\" for writing: No such file or directory");
        } else {
            eprintln!("samtools auto_index: failed to open index \"{name}\" for writing");
        }
        return None;
    }
    Some((name, min_shift))
}

/// The on-the-fly BAI of `w` when `fn_out` names one (see AlnOut::index_on_the_fly).
pub fn otf_for(w: &mut crate::out::BgzfOut, fn_out: &str, n_ref: usize) {
    if let Some((name, 0)) = auto_index(fn_out, true, false) {
        w.index_on_the_fly(&name, n_ref);
    }
}

/// sam_idx_save, after the output is closed: the index built from the file as written, which gives the offsets
/// htslib's on-the-fly index records (the header ends a block; the end is the last block's end). `msg` is the
/// command's message on failure ("merge: writing index failed" for sort too, "markdup: error, writing index failed").
pub fn save_index(msg: &str, fn_out: &str, idx: &(String, i32), nthreads: usize) -> Result<(), ()> {
    let (file, _) = split_idx(fn_out);
    // Threads only for BAM: the threaded BGZF SAM reader's offsets are not the ones htslib's writer indexes. An
    // unthreaded BGZF SAM writer pushes some offsets differently from a reader (cmds::sam_end_offsets).
    let bam = matches!(crate::hts::detect_path(file), Ok((crate::hts::Format::Bam, _)));
    if crate::cmds::build_index_as(file, &idx.0, idx.1, if bam { nthreads } else { 0 }, !bam && nthreads == 0) != 0 {
        eprintln!("samtools {msg}");
        return Err(());
    }
    Ok(())
}

/// hts_idx_push's checks, made as each record is written with --write-index (sam_write1 pushes it to the index on
/// the fly); the index itself is built from the file afterwards (save_index). The checks need no offsets.
pub struct IdxCheck {
    maxpos: i64,
    csi: bool,
    seen: Vec<bool>,
    last_tid: i32,
    last_coor: i64,
    n_no_coor: u64,
    /// The function whose message names the read: bam_write_idx1 (BAM) or sam_write1 (BGZF SAM).
    func: &'static str,
    /// A threaded BGZF writer (bgzf_idx_push): only the range is checked at once; the rest of hts_idx_push runs as
    /// blocks are written, so its failure has no "cannot be indexed" message and also fails the close.
    pub mt: bool,
    pub deferred_failed: bool,
}

impl IdxCheck {
    pub fn new(h: &Header, min_shift: i32, bam: bool) -> IdxCheck {
        let (ms, nl) = if min_shift > 0 {
            let max_len = h.lens.iter().map(|&l| l as i64).max().unwrap_or(0);
            let max_len = max_len + 256;
            let mut nl = 0;
            while max_len > 1i64 << (min_shift + nl * 3) && nl < 9 {
                nl += 1;
            }
            (min_shift, nl)
        } else {
            (14, 5)
        };
        IdxCheck {
            maxpos: 1i64 << (ms + nl * 3),
            csi: min_shift > 0,
            seen: vec![false; h.names.len()],
            last_tid: -1,
            last_coor: 0xffff_ffff,
            n_no_coor: 0,
            func: if bam { "bam_write_idx1" } else { "sam_write1" },
            mt: false,
            deferred_failed: false,
        }
    }

    /// The record just written; Err after htslib's messages when the index cannot take it.
    pub fn push(&mut self, h: &Header, b: &Record) -> Result<(), ()> {
        match self.check(b.tid, b.pos, b.endpos()) {
            Ok(()) => return Ok(()),
            Err(false) if self.mt => {
                self.deferred_failed = true;
                return Err(());
            }
            Err(_) => {}
        }
        let (name, len) = if b.tid >= 0 && (b.tid as usize) < h.names.len() {
            (String::from_utf8_lossy(&h.names[b.tid as usize]).into_owned(), h.lens[b.tid as usize] as i64)
        } else {
            ("(null)".to_string(), 0)
        };
        hts_err!(
            "[E::{}] Read '{}' with ref_name='{}', ref_length={}, flags={}, pos={} cannot be indexed",
            self.func,
            String::from_utf8_lossy(&b.data[..b.qname_len()]),
            name,
            len,
            b.flag,
            b.pos + 1
        );
        Err(())
    }

    /// Err(true) for a range error (checked at once even when threaded).
    fn check(&mut self, tid: i32, mut beg: i64, mut end: i64) -> Result<(), bool> {
        if tid < 0 {
            beg = -1;
            end = 0;
        }
        if tid >= 0 && (beg > self.maxpos || end > self.maxpos) {
            if self.csi {
                hts_err!(
                    "[E::hts_idx_check_range] Region {beg}..{end} cannot be stored in a csi index with these parameters. Please use a larger min_shift or depth"
                );
            } else {
                hts_err!("[E::hts_idx_check_range] Region {beg}..{end} cannot be stored in a bai index. Try using a csi index");
            }
            return Err(true);
        }
        if tid >= 0 && tid as usize >= self.seen.len() {
            self.seen.resize(tid as usize + 1, false);
        }
        if self.last_tid != tid || (self.last_tid >= 0 && tid < 0) {
            if tid >= 0 && self.n_no_coor != 0 {
                hts_err!("[E::hts_idx_push] NO_COOR reads not in a single block at the end {} {}", tid, self.last_tid);
                return Err(false);
            }
            if tid >= 0 && self.seen[tid as usize] {
                hts_err!("[E::hts_idx_push] Chromosome blocks not continuous");
                return Err(false);
            }
            self.last_tid = tid;
        } else if tid >= 0 && self.last_coor > beg {
            hts_err!("[E::hts_idx_push] Unsorted positions on sequence #{}: {} followed by {}", tid + 1, self.last_coor + 1, beg + 1);
            return Err(false);
        }
        if end < beg {
            hts_err!("[E::hts_idx_push] Invalid record on sequence #{}: end {} < begin {}", tid + 1, end, beg + 1);
            return Err(false);
        }
        if tid >= 0 {
            self.seen[tid as usize] = true;
            if beg < 0 {
                beg = 0;
            }
        } else {
            self.n_no_coor += 1;
        }
        self.last_coor = beg;
        Ok(())
    }
}

impl AlnOut {
    pub fn open(path: &str, bam: bool, level: Option<u8>, threads: usize) -> io::Result<AlnOut> {
        let (file, _) = split_idx(path);
        let w = open_out(Some(file))?;
        Ok(if bam { AlnOut::Bam(BgzfOut::new(w, level, threads), Vec::with_capacity(1 << 20)) } else { AlnOut::Sam(TextOut::new(w)) })
    }

    /// open with what the output options say: their level overrides `level`, and SAM may be BGZF SAM.
    pub fn open_opts(path: &str, bam: bool, level: Option<u8>, threads: usize, oo: &OutOpts) -> io::Result<AlnOut> {
        let level = oo.level(level);
        if !bam && oo.sam_bgzf {
            let (file, _) = split_idx(path);
            let w = open_out(Some(file))?;
            return Ok(AlnOut::SamGz(BgzfOut::new(w, level, threads), Vec::new()));
        }
        Self::open(path, bam, level, threads)
    }

    /// CRAM output to `path` (hts_open_format: cram_dopen and the options): `oo`'s CRAM options and reference,
    /// `reference` (--reference) when the options name none. Err: from_options's text on a bad option, the
    /// open's error, or "Invalid argument" after htslib's messages when the reference cannot be loaded.
    pub fn open_cram(path: &str, level: Option<u8>, threads: usize, oo: &OutOpts, reference: Option<String>) -> Result<AlnOut, String> {
        let (co, r) = crate::cram::writer::CramOpts::from_options(&oo.list, level.map(|l| l as i32))?;
        let (file, _) = split_idx(path);
        let w = open_out(Some(file)).map_err(|e| {
            let m = crate::cram::writer::strerror(&e);
            hts_err!("[E::hts_open_format] Failed to open file \"{path}\" : {m}");
            m
        })?;
        if let Some(rf) = r.as_ref().or(reference.as_ref())
            && crate::cram::writer::CramWriter::check_reference(rf).is_err()
        {
            eprintln!("[E::hts_open_format] Failed to open file \"{path}\" : Invalid argument");
            return Err("Invalid argument".to_string());
        }
        let mut cw = crate::cram::writer::CramWriter::new(w, file, co);
        cw.set_threads(threads);
        Ok(AlnOut::Cram(Box::new(cw), r.or(reference), None))
    }

    /// BAM or BGZF SAM: an output htslib can index.
    pub fn is_bgzf(&self) -> bool {
        !matches!(self, AlnOut::Sam(_) | AlnOut::Cram(..))
    }

    /// For `--write-index` to a BAI of a BAM (`fn_out` as "out.bam##idx##out.bai" or auto_index names it): the index
    /// built as the records are written (BgzfOut::index_on_the_fly), before the header is written. Others are built
    /// from the file after it is closed (save_index).
    pub fn index_on_the_fly(&mut self, fn_out: &str, n_ref: usize) {
        if let AlnOut::Bam(w, _) = self {
            otf_for(w, fn_out, n_ref);
        }
    }

    /// auto_index for a CRAM output, after its header: NAME.crai, or the ##idx## name (the suffix decides nothing for
    /// CRAM), opened now as sam_idx_init opens it; the writer keeps the index and close writes it. None for an output
    /// that is not CRAM; Some(Err) after auto_index's message (standard output: none, as samtools).
    pub fn cram_auto_index(&mut self, fn_out: &str) -> Option<Result<(), ()>> {
        let AlnOut::Cram(w, _, idx) = self else { return None };
        if fn_out.is_empty() || fn_out == "-" {
            return Some(Err(()));
        }
        let name = match split_idx(fn_out) {
            (_, Some(i)) => i.to_string(),
            (f, None) => format!("{f}.crai"),
        };
        Some(match std::fs::File::create(&name) {
            Ok(_) if w.enable_index().is_ok() => {
                *idx = Some(name);
                Ok(())
            }
            Ok(_) => Err(()),
            Err(e) => {
                eprintln!("samtools auto_index: failed to open index \"{name}\" for writing: {}", crate::cram::writer::strerror(&e));
                Err(())
            }
        })
    }

    /// CRAM_OPT_SHARED_REF on a CRAM output, after its header; nothing for the others.
    pub fn share_refs(&mut self, of: &crate::cram::refs::Refs) {
        if let AlnOut::Cram(w, ..) = self {
            w.share_refs(of);
        }
    }

    /// close, then the on-the-fly index saved: Ok(true) when it was, Ok(false) when it is still to be built.
    pub fn close_index(self) -> Result<bool, ()> {
        match self {
            AlnOut::Bam(mut w, buf) => {
                w.write_bam_records(&buf).map_err(|_| ())?;
                w.finish_index().map_err(|_| ())
            }
            AlnOut::Cram(w, r, idx) => {
                let built = idx.is_some();
                AlnOut::Cram(w, r, idx).close().map(|_| built)
            }
            o => o.close().map(|_| false),
        }
    }

    pub fn header(&mut self, h: &Header) -> Result<(), ()> {
        match self {
            AlnOut::SamGz(w, _) => {
                let mut b = Vec::new();
                h.write_sam(&mut b);
                w.write_all(&b).map_err(|_| ())?;
                w.flush_block().map_err(|_| ())
            }
            AlnOut::Bam(w, _) => {
                let mut b = Vec::new();
                h.write_bam(&mut b).map_err(|_| ())?;
                w.write_all(&b).map_err(|_| ())?;
                w.flush_block().map_err(|_| ())?;
                w.otf_header_end();
                Ok(())
            }
            AlnOut::Sam(t) => {
                h.write_sam(&mut t.buf);
                t.maybe_flush().map_err(|_| ())
            }
            AlnOut::Cram(w, r, _) => w.write_header(h, r.as_deref()),
        }
    }

    #[inline]
    pub fn write(&mut self, h: &Header, b: &Record) -> Result<(), ()> {
        match self {
            AlnOut::Bam(w, buf) => {
                if w.otf_on() {
                    w.otf_record(b.tid, b.pos, b.endpos(), b.flag & crate::bam::BAM_FUNMAP == 0);
                }
                b.write_bam(buf)?;
                if buf.len() >= 1 << 20 {
                    let r = w.write_bam_records(buf);
                    buf.clear();
                    r.map_err(|_| ())?;
                }
                Ok(())
            }
            AlnOut::Sam(t) => {
                crate::samfmt::format1(h, b, &mut t.buf)?;
                t.buf.push(b'\n');
                t.maybe_flush().map_err(|_| ())
            }
            AlnOut::SamGz(w, line) => {
                line.clear();
                crate::samfmt::format1(h, b, line)?;
                line.push(b'\n');
                w.write_unit(line).map_err(|_| ())
            }
            AlnOut::Cram(w, _, _) => w.put(b),
        }
    }

    pub fn close(self) -> Result<(), ()> {
        match self {
            AlnOut::Bam(mut w, buf) => {
                w.write_bam_records(&buf).map_err(|_| ())?;
                w.finish().map_err(|_| ())
            }
            AlnOut::Sam(mut t) => t.flush().map_err(|_| ()),
            AlnOut::SamGz(w, _) => w.finish().map_err(|_| ()),
            AlnOut::Cram(mut w, _, idx) => {
                let r = w.close();
                // cram_close writes the index it built as the containers went out
                if let (Some(name), Some(bytes)) = (&idx, w.take_index())
                    && std::fs::write(name, bytes).is_err()
                {
                    return Err(());
                }
                r
            }
        }
    }
}

/// The global options samtools commands share (SAM_OPT_GLOBAL_OPTIONS), as the long options a command takes.
pub fn global_longs(threads: i32, out_fmt: i32) -> Vec<crate::getopt::LongOpt> {
    use crate::getopt::HasArg::*;
    use crate::getopt::lo;
    let mut v = vec![
        lo("input-fmt", Required, 2001),
        lo("input-fmt-option", Required, 2002),
        lo("output-fmt", Required, out_fmt),
        lo("output-fmt-option", Required, 2004),
        lo("reference", Required, 2005),
        lo("threads", Required, threads),
        lo("write-index", No, 2007),
        lo("verbosity", Required, 2008),
    ];
    v.retain(|_| true);
    v
}

/// Why --input-fmt-option was not taken.
#[derive(Debug, PartialEq, Eq)]
pub enum InOptErr {
    /// hts_opt_add refuses it (its message is printed): the command's usage, as in samtools.
    Bad,
    /// samtools takes it and this port does not (said on stderr): exit status 1.
    Unsupported,
}

/// --input-fmt-option OPT[=VAL] of the command `cmd` (parse_sam_global_opt, hts_opt_add on ga->in): `reference=FILE`
/// becomes the input's reference, `filter=EXPR` its filter (set_filter; the last one given counts, and the expression
/// is first looked at when a record is tested). The other options change how samtools reads, so they are refused here
/// and never ignored.
pub fn input_fmt_option(cmd: &str, a: &[u8], reference: &mut Option<String>, filter: &mut Option<Vec<u8>>) -> Result<(), InOptErr> {
    input_fmt_option_rf(cmd, a, reference, filter, None)
}

/// input_fmt_option for a command that also takes `required_fields=N` (CRAM_OPT_REQUIRED_FIELDS), kept in `rf`.
pub fn input_fmt_option_rf(
    cmd: &str,
    a: &[u8],
    reference: &mut Option<String>,
    filter: &mut Option<Vec<u8>>,
    rf: Option<&mut Option<u32>>,
) -> Result<(), InOptErr> {
    let mut o = OutOpts::default();
    o.output_fmt_option(a).map_err(|()| InOptErr::Bad)?;
    match o.list.pop() {
        Some((k, v)) if k == b"reference" => {
            *reference = Some(String::from_utf8_lossy(&v).into_owned());
            Ok(())
        }
        Some((k, v)) if k == b"filter" => {
            *filter = Some(v);
            Ok(())
        }
        // opt_add has checked the number: decimal digits, 0 to 0x1fff (htslib 1.25 reads base 10 only)
        Some((k, v)) if k == b"required_fields" && rf.is_some() => {
            if let Some(rf) = rf {
                *rf = Some(crate::getopt::strtol(&v, 10).0 as u32);
            }
            Ok(())
        }
        _ => {
            eprintln!(
                "samtools {cmd}: input format option \"{}\" not supported by this port",
                String::from_utf8_lossy(a)
            );
            Err(InOptErr::Unsupported)
        }
    }
}

/// -O / --output-fmt value: Some(true) BAM, Some(false) SAM (sam.gz too: OutOpts makes it BGZF), None for formats this
/// port does not write.
pub fn parse_out_fmt(a: &[u8]) -> Option<bool> {
    let name = a.split(|&c| c == b',').next().unwrap_or(a);
    if name.eq_ignore_ascii_case(b"bam") {
        Some(true)
    } else if name.eq_ignore_ascii_case(b"sam") || name.eq_ignore_ascii_case(b"sam.gz") {
        Some(false)
    } else {
        None
    }
}

/// hts_opt_add's option names (either case as written there), for the "Unknown option" check.
const HTS_OPT_NAMES: [&str; 40] = [
    "decode_md", "verbosity", "seqs_per_slice", "bases_per_slice", "slices_per_container", "embed_ref", "no_ref",
    "pos_delta", "ignore_md5", "use_bzip2", "use_rans", "use_lzma", "use_tok", "use_fqz", "use_arith", "fast",
    "normal", "small", "archive", "reference", "version", "multi_seq_per_slice", "nthreads", "cache_size",
    "required_fields", "lossy_names", "name_prefix", "store_md", "store_nm", "block_size", "level", "filter",
    "fastq_aux", "fastq_barcode", "fastq_rnum", "fastq_casava", "fastq_name2", "fastq_umi", "fastq_umi_regex",
    "remove_ur",
];

/// What samtools keeps in ga->out of -O/--output-fmt (hts_parse_format) and --output-fmt-option (hts_opt_add), as far
/// as the written bytes go: the BGZF compression level the options set (HTS_OPT_COMPRESSION_LEVEL, profiles) and
/// whether SAM output is BGZF-compressed (`sam.gz`, or `sam` with a level option: parse_sam_global_opt).
#[derive(Default, Clone)]
pub struct OutOpts {
    /// The format name given with -O (lower case, before the first ','), if any.
    pub fmt: Option<Vec<u8>>,
    /// fp->fp.bgzf->compress_level after hts_opt_apply, when an option sets it (-1 is the default level).
    pub level: Option<i32>,
    /// ga->out.compression == bgzf for a SAM output.
    pub sam_bgzf: bool,
    has_level_opt: bool,
    /// Every option in the order given (hts_opt list): key as given, value ("1" when none).
    pub list: Vec<(Vec<u8>, Vec<u8>)>,
}

/// get_int_kmg(str, min, max, 0): strtol base 10, no suffix, in range; hts_log_error on failure.
fn hts_get_int(s: &[u8], min: i64, max: i64) -> Result<i64, ()> {
    let (l, n) = crate::getopt::strtol(s, 10);
    if l < i32::MIN as i64 || l > i32::MAX as i64 {
        hts_err!("[E::get_int_kmg] Value of out range: expected >= {min}_val and <= {max}");
        return Err(());
    }
    if n < s.len() {
        hts_err!("[E::get_int_kmg] Unrecognised suffix '{}'", String::from_utf8_lossy(&s[n..]));
        return Err(());
    }
    if l < min || l > max {
        hts_err!("[E::get_int_kmg] Value of out range: expected >= {min}_val and <= {max}");
        return Err(());
    }
    Ok(l)
}

impl OutOpts {
    /// hts_opt_add for one "key[=value]".
    fn opt_add(&mut self, a: &[u8]) -> Result<(), ()> {
        let (key, val): (&[u8], &[u8]) = match a.iter().position(|&c| c == b'=') {
            Some(p) => (&a[..p], &a[p + 1..]),
            None => (a, b"1"),
        };
        let is = |n: &str| key == n.as_bytes() || key == n.to_ascii_uppercase().as_bytes();
        // the CRAM options' get_int ranges
        const RANGES: [(&str, i64, i64); 16] = [
            ("decode_md", 0, 1),
            ("seqs_per_slice", 1, i32::MAX as i64 / 512),
            ("bases_per_slice", 1, i32::MAX as i64),
            ("slices_per_container", 1, 512),
            ("embed_ref", -1, 2),
            ("no_ref", 0, 1),
            ("pos_delta", 0, 1),
            ("ignore_md5", 0, 1),
            ("use_bzip2", 0, 1),
            ("use_rans", 0, 1),
            ("use_lzma", 0, 1),
            ("use_tok", 0, 1),
            ("use_fqz", 0, 1),
            ("use_arith", 0, 1),
            ("multi_seq_per_slice", -1, 1),
            ("required_fields", 0, 0x1fff),
        ];
        for (n, lo, hi) in RANGES {
            if is(n) {
                hts_get_int(val, lo, hi)?;
            }
        }
        if HTS_OPT_NAMES.iter().any(|n| is(n)) {
            self.list.push((key.to_ascii_lowercase(), val.to_vec()));
        }
        if is("level") {
            self.level = Some(hts_get_int(val, -1, i32::MAX as i64)? as i32);
            self.has_level_opt = true;
        } else if is("fast") {
            // HTS_PROFILE_* with libdeflate
            self.level = Some(2);
        } else if is("normal") {
            self.level = Some(-1);
        } else if is("small") {
            self.level = Some(10);
        } else if is("archive") {
            self.level = Some(12);
        } else if !HTS_OPT_NAMES.iter().any(|n| is(n)) {
            hts_err!("[E::hts_opt_add] Unknown option '{}'", String::from_utf8_lossy(key));
            return Err(());
        }
        Ok(())
    }

    /// The end of parse_sam_global_opt: SAM output with a compression level option is SAM.bgzf.
    fn sam_check(&mut self) {
        let f = self.fmt.as_deref();
        self.sam_bgzf = f == Some(b"sam.gz") || (f == Some(b"sam") && self.has_level_opt);
    }

    /// --output-fmt-option.
    pub fn output_fmt_option(&mut self, a: &[u8]) -> Result<(), ()> {
        self.opt_add(a)?;
        self.sam_check();
        Ok(())
    }

    /// -O / --output-fmt: the format (scan_keyword: lower case, up to 8 characters), then its options.
    pub fn output_fmt(&mut self, a: &[u8]) -> Result<(), ()> {
        let end = a.iter().position(|&c| c == b',').unwrap_or(a.len());
        let mut name = a[..end].to_ascii_lowercase();
        name.truncate(8);
        let known: [&[u8]; 14] =
            [b"sam", b"sam.gz", b"bam", b"cram", b"vcf", b"bcf", b"fastq", b"fq", b"fastq.gz", b"fq.gz", b"fasta", b"fa", b"fasta.gz", b"fa.gz"];
        if !known.contains(&name.as_slice()) {
            return Err(());
        }
        self.fmt = Some(name);
        let mut rest = if end < a.len() { &a[end + 1..] } else { &[][..] };
        // hts_parse_opt_list
        while !rest.is_empty() {
            while rest.first() == Some(&b',') {
                rest = &rest[1..];
            }
            let e = rest.iter().position(|&c| c == b',').unwrap_or(rest.len());
            if e > 0 {
                self.opt_add(&rest[..e])?;
            }
            rest = if e < rest.len() { &rest[e + 1..] } else { &[][..] };
        }
        self.sam_check();
        Ok(())
    }

    /// The BGZF level a writer opened with mode level `mode` (None: the default) ends up with: an option's level,
    /// applied after the open, overrides it; levels above 9 compress as 9 (bgzf_compress's map).
    pub fn level(&self, mode: Option<u8>) -> Option<u8> {
        match self.level {
            Some(l) if l < 0 => None,
            Some(l) => Some(l.min(9) as u8),
            None => mode,
        }
    }
}

/// Whether the output `out` (perhaps FILE##idx##INDEX) is one of `inputs`: the same regular file by device and inode,
/// so another spelling of the path, a symbolic link or a hard link counts. Said on stderr for `samtools CMD`, whose
/// caller exits with 1 before it opens the output. samtools opens it, which empties the input it is still to read.
pub fn output_is_input<'a>(cmd: &str, out: &str, inputs: impl IntoIterator<Item = &'a str>) -> bool {
    use std::os::unix::fs::MetadataExt;
    let file = |p: &str| std::fs::metadata(p).ok().filter(|m| m.is_file()).map(|m| (m.dev(), m.ino()));
    let out = split_idx(out).0;
    if out == "-" {
        return false;
    }
    let Some(o) = file(out) else { return false };
    let same = inputs.into_iter().any(|i| i != "-" && file(i) == Some(o));
    if same {
        eprintln!("samtools {cmd}: output file \"{out}\" is also an input file; nothing was written");
    }
    same
}

/// Records for an AlnOut written as `AlnOut::write` one by one would, a BAM output's records written by a thread of
/// their own while the caller goes on: the BGZF writer moves to that thread, which turns each part of QUEUE_PART
/// records into BAM bytes and cuts its blocks from them with the same code (the blocks compressed on the -@ threads
/// as before, the on-the-fly index given each record's entry in order), so the file and its index are unchanged.
/// Other outputs, or fewer than two threads, write each record at once. A record BAM cannot hold is written by
/// `write` after what is queued, so its error comes where it would. `flush` (the writer back in the AlnOut) before
/// anything else is written to the output or it is closed.
pub struct RecQueue {
    on: bool,
    cur: Vec<Record>,
    writer: Option<QueueWriter>,
    /// Records of written parts, their buffers given back for reading into.
    spare: Vec<Record>,
}

struct QueueWriter {
    tx: crate::conc::sync::mpsc::SyncSender<Vec<Record>>,
    back: crate::conc::sync::mpsc::Receiver<Vec<Record>>,
    thread: crate::conc::thread::JoinHandle<(BgzfOut, io::Result<()>)>,
}

/// Records per part handed to the writer.
const QUEUE_PART: usize = 1024;
/// Parts waiting for the writer before the caller waits.
const QUEUE_DEPTH: usize = 8;

impl RecQueue {
    pub fn new(out: &AlnOut, threads: usize) -> Self {
        RecQueue { on: threads >= 2 && matches!(out, AlnOut::Bam(..)), cur: Vec::new(), writer: None, spare: Vec::new() }
    }

    /// Writes `b`, or queues it and leaves an empty record in its place.
    #[inline]
    pub fn write(&mut self, out: &mut AlnOut, h: &Header, b: &mut Record) -> Result<(), ()> {
        if !self.on {
            return out.write(h, b);
        }
        if !b.bam_writable() {
            self.flush(out)?;
            return out.write(h, b);
        }
        let fresh = self.fresh();
        self.cur.push(std::mem::replace(b, fresh));
        if self.cur.len() >= QUEUE_PART {
            self.send(out)?;
        }
        Ok(())
    }

    /// `*b = Record::default()`, keeping its buffer.
    #[inline]
    pub fn renew(b: &mut Record) {
        let mut data = std::mem::take(&mut b.data);
        data.clear();
        *b = Record { data, ..Record::default() };
    }

    #[inline]
    fn fresh(&mut self) -> Record {
        match self.spare.pop() {
            Some(mut r) => {
                Self::renew(&mut r);
                r
            }
            None => Record::default(),
        }
    }

    fn send(&mut self, out: &mut AlnOut) -> Result<(), ()> {
        if self.writer.is_none() {
            self.writer = Some(Self::start(out)?);
        }
        let wr = self.writer.as_ref().unwrap();
        while let Ok(mut done) = wr.back.try_recv() {
            if self.spare.len() < QUEUE_PART * QUEUE_DEPTH {
                self.spare.append(&mut done);
            }
        }
        let part = std::mem::replace(&mut self.cur, Vec::with_capacity(QUEUE_PART));
        // A writer that stopped has failed: its error comes back from flush.
        wr.tx.send(part).map_err(|_| ())
    }

    /// The BGZF writer moved to a thread, after what `AlnOut::write` has buffered.
    fn start(out: &mut AlnOut) -> Result<QueueWriter, ()> {
        let AlnOut::Bam(w, buf) = out else { return Err(()) };
        if !buf.is_empty() {
            let r = w.write_bam_records(buf);
            buf.clear();
            r.map_err(|_| ())?;
        }
        let mut w = std::mem::replace(w, BgzfOut::new(Box::new(io::sink()), Some(0), 0));
        let (tx, rx) = crate::conc::sync::mpsc::sync_channel::<Vec<Record>>(QUEUE_DEPTH);
        let (btx, back) = crate::conc::sync::mpsc::sync_channel::<Vec<Record>>(QUEUE_DEPTH + 2);
        let thread = crate::conc::thread::spawn(move || {
            let mut bytes = Vec::new();
            for part in rx {
                bytes.clear();
                let otf = w.otf_on();
                for b in &part {
                    if otf {
                        w.otf_record(b.tid, b.pos, b.endpos(), b.flag & crate::bam::BAM_FUNMAP == 0);
                    }
                    // bam_writable was checked when the record was queued.
                    let _ = b.write_bam(&mut bytes);
                }
                if let Err(e) = w.write_bam_records(&bytes) {
                    return (w, Err(e));
                }
                let _ = btx.try_send(part);
            }
            (w, Ok(()))
        });
        Ok(QueueWriter { tx, back, thread })
    }

    /// Writes what is queued; the BGZF writer is back in `out`.
    pub fn flush(&mut self, out: &mut AlnOut) -> Result<(), ()> {
        let mut r = Ok(());
        if !self.cur.is_empty() {
            r = self.send(out);
        }
        if let Some(wr) = self.writer.take() {
            drop(wr.tx);
            let (w, res) = wr.thread.join().map_err(|_| ())?;
            if let AlnOut::Bam(slot, _) = out {
                *slot = w;
            }
            r = r.and(res.map_err(|_| ()));
        }
        self.cur.clear();
        r
    }
}

/// `--rs-also-output FILE` (this port only, AGENTS.md rule 2): a second output with the command's header and records,
/// written as the command would write them with `-O FMT -o FILE` (FMT from `--rs-also-output-fmt`, else FILE's
/// extension: .cram CRAM, .sam SAM, else BAM), `--write-index` and `--reference` applying to it as to the first. With
/// `--rs-also-output-optional` a failure of this one is a warning: its partial file goes and the command goes on.
pub struct AlsoOut {
    out: Option<AlnOut>,
    /// Not failed yet.
    open: bool,
    /// The name as given (FILE##idx##INDEX allowed).
    pub path: String,
    optional: bool,
    write_index: bool,
    /// A BAM's index when not built on the fly (auto_index's name and min_shift).
    idx: Option<(String, i32)>,
    threads: usize,
    cmd: &'static str,
}

/// --rs-also-output's options as a command collects them.
#[derive(Default, Clone)]
pub struct AlsoOpts {
    pub path: Option<String>,
    pub fmt: Option<Vec<u8>>,
    pub optional: bool,
    /// --rs-also-output given twice: one second output only, for now.
    pub repeated: bool,
}

impl AlsoOpts {
    /// The long options, values 3001-3003.
    pub fn longs() -> [crate::getopt::LongOpt; 3] {
        use crate::getopt::HasArg::*;
        use crate::getopt::lo;
        [lo("rs-also-output", Required, 3001), lo("rs-also-output-fmt", Required, 3002), lo("rs-also-output-optional", No, 3003)]
    }

    /// Takes option `c` (with its value) when it is one of these.
    pub fn take(&mut self, c: i32, a: &[u8]) -> bool {
        match c {
            3001 => {
                self.repeated |= self.path.is_some();
                self.path = Some(String::from_utf8_lossy(a).into_owned());
            }
            3002 => self.fmt = Some(a.to_vec()),
            3003 => self.optional = true,
            _ => return false,
        }
        true
    }
}

impl AlsoOut {
    /// Opens the second output. Err after a message naming `cmd`.
    pub fn open(cmd: &'static str, o: &AlsoOpts, threads: usize, reference: Option<String>, write_index: bool) -> Result<Option<AlsoOut>, ()> {
        let Some(path) = o.path.clone() else {
            if o.fmt.is_some() || o.optional {
                eprintln!("samtools {cmd}: --rs-also-output-fmt and --rs-also-output-optional need --rs-also-output");
                return Err(());
            }
            return Ok(None);
        };
        if o.repeated {
            eprintln!("samtools {cmd}: --rs-also-output takes one file");
            return Err(());
        }
        let mut oo = OutOpts::default();
        if let Some(f) = &o.fmt
            && oo.output_fmt(f).is_err()
        {
            eprintln!("samtools {cmd}: --rs-also-output-fmt: unknown format \"{}\"", String::from_utf8_lossy(f));
            return Err(());
        }
        let kind = match oo.fmt.as_deref() {
            Some(f) => f.to_vec(),
            None if ext_is_cram(&path) => b"cram".to_vec(),
            None if ext_is_bam(&path) == Some(false) => b"sam".to_vec(),
            None => b"bam".to_vec(),
        };
        let opened = match kind.as_slice() {
            b"cram" => AlnOut::open_cram(&path, oo.level(None), threads, &oo, reference),
            b"bam" => AlnOut::open_opts(&path, true, None, threads, &oo).map_err(|e| open_error(&path, &e)),
            b"sam" | b"sam.gz" => AlnOut::open_opts(&path, false, None, threads, &oo).map_err(|e| open_error(&path, &e)),
            _ => {
                eprintln!("samtools {cmd}: --rs-also-output-fmt: not an alignment format");
                return Err(());
            }
        };
        match opened {
            Ok(out) => Ok(Some(AlsoOut { out: Some(out), open: true, path, optional: o.optional, write_index, idx: None, threads, cmd })),
            Err(e) if o.optional => {
                eprintln!("[W::{cmd}] --rs-also-output \"{path}\": failed to open: {e}; left out");
                Ok(None)
            }
            Err(e) => {
                eprintln!("samtools {cmd}: error, failed to open \"{path}\" for output: {e}");
                Err(())
            }
        }
    }

    /// The second output failed: Err for the command, or with --rs-also-output-optional a warning, the file removed.
    fn fail(&mut self, what: &str) -> Result<(), ()> {
        if !self.open {
            return Ok(());
        }
        self.open = false;
        self.out = None;
        let (file, idx) = split_idx(&self.path);
        if self.optional {
            eprintln!("[W::{}] --rs-also-output \"{}\": {what}; left out", self.cmd, self.path);
            let _ = std::fs::remove_file(file);
            let _ = std::fs::remove_file(idx.map(String::from).unwrap_or_else(|| format!("{file}.crai")));
            return Ok(());
        }
        eprintln!("samtools {}: error, {what} \"{}\"", self.cmd, self.path);
        Err(())
    }

    /// The header, after the first output's, with the index set up as `--write-index` sets up the first one's.
    pub fn header(&mut self, h: &Header) -> Result<(), ()> {
        let Some(out) = self.out.as_mut() else { return Ok(()) };
        if self.write_index {
            out.index_on_the_fly(&self.path, h.names.len());
        }
        if out.header(h).is_err() {
            return self.fail("failed writing the header to");
        }
        if self.write_index {
            let ok = match out.cram_auto_index(&self.path) {
                Some(r) => r.is_ok(),
                None => {
                    self.idx = auto_index(&self.path, out.is_bgzf(), true);
                    self.idx.is_some()
                }
            };
            if !ok {
                return self.fail("failed to index");
            }
        }
        Ok(())
    }

    #[inline]
    pub fn write(&mut self, h: &Header, b: &Record) -> Result<(), ()> {
        let failed = self.out.as_mut().is_some_and(|out| out.write(h, b).is_err());
        if failed { self.fail("failed writing to") } else { Ok(()) }
    }

    /// Closes it, and writes its index when --write-index asked for one.
    pub fn close(mut self, msg: &str) -> Result<(), ()> {
        let Some(out) = self.out.take() else { return Ok(()) };
        let indexed = match out.close_index() {
            Ok(i) => i,
            Err(()) => return self.fail("failed closing"),
        };
        if let Some(idx) = self.idx.as_ref().filter(|_| !indexed)
            && save_index(msg, &self.path, idx, self.threads).is_err()
        {
            return self.fail("failed writing the index of");
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// --input-fmt-option: reference= and filter= are kept, an option samtools refuses is its usage error, and one
    /// samtools takes but this port does not is refused, never ignored.
    #[test]
    fn input_fmt_option_is_taken_or_refused() {
        let (mut r, mut f) = (None, None);
        let mut add = |o: &[u8], r: &mut Option<String>| input_fmt_option("coverage", o, r, &mut f).map(|()| f.clone().unwrap_or_default());
        assert_eq!(add(b"reference=a.fa", &mut r), Ok(vec![]));
        assert_eq!(r.as_deref(), Some("a.fa"));
        for bad in [&b"nonsense=1"[..], b"required_fields=0x1FF", b"required_fields=8192", b"required_fields=-1", b"Filter=1"] {
            assert_eq!(add(bad, &mut r), Err(InOptErr::Bad), "{}", String::from_utf8_lossy(bad));
        }
        for no in [&b"required_fields=511"[..], b"decode_md=0", b"nthreads=2", b"level=1"] {
            assert_eq!(add(no, &mut r), Err(InOptErr::Unsupported), "{}", String::from_utf8_lossy(no));
        }
        // the last filter counts, "=" and "," are the expression's own, and no value is hts_opt_add's "1"
        for (o, want) in [(&b"filter=mapq>20"[..], &b"mapq>20"[..]), (b"FILTER=mapq==20,1", b"mapq==20,1"), (b"filter=", b""), (b"filter", b"1")] {
            assert_eq!(add(o, &mut r), Ok(want.to_vec()));
        }
        assert_eq!(r.as_deref(), Some("a.fa"));
        let mut rf = None;
        assert_eq!(input_fmt_option_rf("view", b"required_fields=511", &mut r, &mut None, Some(&mut rf)), Ok(()));
        assert_eq!(rf, Some(0x1ff));
    }

    /// Six reads, two of them of mapping quality 20 or less; the last is one.
    const READS: &str = "@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\n@RG\tID:g\tLB:lib\n\
        p1\t99\tc\t1\t60\t4M\t=\t11\t14\tACGT\tIIII\tRG:Z:g\n\
        p1\t147\tc\t11\t60\t4M\t=\t1\t-14\tACGT\tIIII\n\
        t2\t99\tc\t21\t10\t4M\t=\t31\t14\tCCGT\tIIII\n\
        t2\t147\tc\t31\t60\t4M\t=\t21\t-14\tACGG\tIIII\n\
        s1\t0\tc\t41\t60\t4M\t*\t0\t0\tTTTT\tIIII\tRG:Z:g\n\
        s2\t0\tc\t51\t5\t4M\t*\t0\t0\tGGGG\tIIII\tRG:Z:g\n";

    fn run(main: fn(&[Vec<u8>]) -> i32, a: &[&str]) -> i32 {
        main(&a.iter().map(|s| s.as_bytes().to_vec()).collect::<Vec<_>>())
    }

    /// The reads as SAM, BAM and CRAM (without a reference) in a directory of the test's own.
    fn inputs(name: &str) -> (std::path::PathBuf, Vec<String>) {
        let d = std::env::temp_dir().join(format!("samtools-rs-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().to_string();
        std::fs::write(p("i.sam"), READS).unwrap();
        assert_eq!(run(crate::view::main, &["view", "--no-PG", "-b", "-o", &p("i.bam"), &p("i.sam")]), 0);
        assert_eq!(run(crate::view::main, &["view", "--no-PG", "-C", "--output-fmt-option", "no_ref=1", "-o", &p("i.cram"), &p("i.sam")]), 0);
        let v = vec![p("i.sam"), p("i.bam"), p("i.cram")];
        (d, v)
    }

    /// Every command that reads alignments with --input-fmt-option filter= does so as samtools 1.25: the expected
    /// outputs are the C binary's, for SAM, BAM and CRAM input.
    #[test]
    fn commands_apply_a_filter() {
        let (d, files) = inputs("filter");
        let hd = |h: &str| format!("@HD\tVN:1.6{h}\n@SQ\tSN:c\tLN:100\n@RG\tID:g\tLB:lib\n");
        let (p1a, p1b) = ("p1\t99\tc\t1\t60\t4M\t=\t11\t14\tACGT\tIIII\tRG:Z:g", "p1\t147\tc\t11\t60\t4M\t=\t1\t-14\tACGT\tIIII");
        let (t2, s1) = ("t2\t147\tc\t31\t60\t4M\t=\t21\t-14\tACGG\tIIII\n", "s1\t0\tc\t41\t60\t4M\t*\t0\t0\tTTTT\tIIII\tRG:Z:g\n");
        let kept = format!("{p1a}\n{p1b}\n{t2}{s1}");
        type Main = fn(&[Vec<u8>]) -> i32;
        let (i, o) = ("IN", d.join("o.sam").to_str().unwrap().to_string());
        let o = o.as_str();
        let pileup: String = [(1, "^]A C G T$"), (11, "^]a c g t$"), (31, "^]a c g g$"), (41, "^]T T T T$")]
            .iter()
            .flat_map(|(p, b)| b.split(' ').enumerate().map(move |(k, b)| format!("c\t{}\tN\t1\t{b}\tI\n", p + k)))
            .collect();
        let cmds: [(Main, &[&str], String); 8] = [
            (crate::view::main, &["view", "--no-PG", "-h", "-o", o, i], hd("") + &kept),
            (crate::sort::sort_main, &["sort", "--no-PG", "-o", o, i], hd("\tSO:coordinate") + &kept),
            (crate::sort::merge_main, &["merge", "--no-PG", "-f", "-o", o, i], hd("") + &kept),
            (crate::collate::collate_main, &["collate", "--no-PG", "-o", o, i], hd("\tSO:unsorted\tGO:query") + &format!("{p1a}\n{p1b}\n{s1}{t2}")),
            (
                crate::fixmate::fixmate_main,
                &["fixmate", "--no-PG", i, o],
                hd("") + &format!("{p1a}\tMQ:i:60\tMC:Z:4M\n{p1b}\tMQ:i:60\tMC:Z:4M\nt2\t145\tc\t31\t60\t4M\t*\t0\t0\tACGG\tIIII\n{s1}"),
            ),
            (crate::fastq::fastq_main, &["fastq", "-o", o, "-0", o, i], String::new()),
            (
                crate::coverage::coverage_main,
                &["coverage", "-o", o, i],
                "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\nc\t1\t100\t4\t16\t16\t0.16\t40\t60\n".into(),
            ),
            (crate::plcmd::mpileup_main, &["mpileup", "-o", o, i], pileup),
        ];
        for f in &files {
            let cram = f.ends_with(".cram");
            for (main, a, want) in &cmds {
                let _ = std::fs::remove_file(o);
                let mut a: Vec<&str> = a.iter().map(|x| if *x == i { f.as_str() } else { x }).collect();
                let want = match a[0] {
                    "fastq" => {
                        // of a CRAM only the fields fastq needs are decoded, and every read passes: samtools does not
                        // look at what the filter needs
                        a[2] = "/dev/null";
                        if cram { "@s1\nTTTT\n+\nIIII\n@s2\nGGGG\n+\nIIII\n".to_string() } else { "@s1\nTTTT\n+\nIIII\n".to_string() }
                    }
                    "coverage" if cram => want.replace("\t40\t60", "\t255\t60"),
                    _ => want.clone(),
                };
                a.splice(1..1, ["--input-fmt-option", "filter=mapq>20"]);
                assert_eq!(run(*main, &a), 0, "{a:?}");
                assert_eq!(std::fs::read_to_string(o).unwrap(), want, "{a:?}");
                // one that cannot be evaluated: the read fails, and so does the command
                a[2] = "filter=mapq>";
                assert_eq!(run(*main, &a), 1, "{a:?}");
            }
        }
        std::fs::remove_dir_all(&d).unwrap();
    }
}
