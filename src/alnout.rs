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

/// Splits "out.bam##idx##out.bam.bai" into the file and its index.
pub fn split_idx(path: &str) -> (&str, Option<&str>) {
    match path.find("##idx##") {
        Some(p) => (&path[..p], Some(&path[p + 7..])),
        None => (path, None),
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
                w.flush_block().map_err(|_| ())
            }
            AlnOut::Sam(t) => {
                h.write_sam(&mut t.buf);
                t.maybe_flush().map_err(|_| ())
            }
        }
    }

    #[inline]
    pub fn write(&mut self, h: &Header, b: &Record) -> Result<(), ()> {
        match self {
            AlnOut::Bam(w, buf) => {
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

/// --reference FILE (2005) and --input-fmt-option reference=FILE (2002): the input's reference, if this option
/// names one.
pub fn in_reference(c: i32, a: &[u8]) -> Option<String> {
    match c {
        2005 => Some(String::from_utf8_lossy(a).into_owned()),
        2002 => a.strip_prefix(b"reference=").map(|r| String::from_utf8_lossy(r).into_owned()),
        _ => None,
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
