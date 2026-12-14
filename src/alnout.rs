//! Alignment output for the slice-3 commands: BAM (any level, threads) or SAM text, to a file or stdout, with an
//! optional BAI written after the BAM is closed (`--write-index` / `out.bam##idx##out.bam.bai`).

use std::io;

use crate::bam::{Header, Record};
use crate::out::{BgzfOut, TextOut, open_out};

pub enum AlnOut {
    Bam(BgzfOut, Vec<u8>),
    Sam(TextOut),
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

    pub fn header(&mut self, h: &Header) -> Result<(), ()> {
        match self {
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
        }
    }

    pub fn close(self) -> Result<(), ()> {
        match self {
            AlnOut::Bam(mut w, buf) => {
                w.write_bam_records(&buf).map_err(|_| ())?;
                w.finish().map_err(|_| ())
            }
            AlnOut::Sam(mut t) => t.flush().map_err(|_| ()),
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

/// -O / --output-fmt value: Some(true) BAM, Some(false) SAM, None for formats this port does not write.
pub fn parse_out_fmt(a: &[u8]) -> Option<bool> {
    let name = a.split(|&c| c == b',').next().unwrap_or(a);
    if name.eq_ignore_ascii_case(b"bam") {
        Some(true)
    } else if name.eq_ignore_ascii_case(b"sam") {
        Some(false)
    } else {
        None
    }
}
