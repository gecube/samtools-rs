//! `map --rs-output-fmt bam[,level=N]` and `map --rs-fixmate` (this port only): the SAM minibwa makes, written as BAM
//! by the same process. The bytes are what the C tools' chain writes,
//!
//!   minibwa map ... | samtools view -O bam,level=N -o OUT -
//!   minibwa map ... | samtools fixmate -m -u - - | samtools view -O bam,level=N -o OUT -     (with --rs-fixmate)
//!
//! but for the @PG lines samtools fixmate and view add (the header keeps minibwa's own, whose CL shows the options).
//! The work is samtools' own code: each SAM line is parsed by samparse.rs (sam_parse1), with --rs-fixmate sanitized and
//! its template fixed by fixmate_core.rs (fixmate -m: FIX_ALL, the proper-pair check, MC, MQ and ms), and the records are
//! written by out.rs's BGZF writer. A record the chain would fail on ends the run with an error (status 1).

use std::io::{self, Write};

use crate::bam::{Header, Record};
use crate::fixmate_core::{FIX_ALL, Mating, sanitize};
use crate::out::BgzfOut;

/// What --rs-output-fmt and --rs-fixmate ask for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BamOpt {
    /// The BGZF level (None: htslib's default, as `-O bam`).
    pub level: Option<u8>,
    /// samtools fixmate -m first.
    pub fixmate: bool,
}

/// --rs-output-fmt's value: Ok(None) for `sam` (the default output), Ok(Some(level)) for `bam` or `bam,level=N` (N from
/// 0 to 9, as `samtools view -O bam,level=N`), Err otherwise.
pub fn parse_fmt(a: &[u8]) -> Result<Option<Option<u8>>, ()> {
    let mut parts = a.split(|&c| c == b',');
    let name = parts.next().unwrap_or_default();
    if name.eq_ignore_ascii_case(b"sam") {
        return if parts.next().is_none() { Ok(None) } else { Err(()) };
    }
    if !name.eq_ignore_ascii_case(b"bam") {
        return Err(());
    }
    let mut level = None;
    for p in parts {
        match p.strip_prefix(b"level=") {
            Some(&[d]) if d.is_ascii_digit() => level = Some(d - b'0'),
            _ => return Err(()),
        }
    }
    Ok(Some(level))
}

/// The BAM writer the SAM text goes into: complete lines are parsed as they come (a line cut between two writes waits
/// for its end), and the records written in order.
pub struct BamSink {
    h: Header,
    w: Option<BgzfOut>,
    /// Records ready for the BGZF writer, written a megabyte at a time (as samtools' alignment output does).
    buf: Vec<u8>,
    /// The start of a line whose end has not come yet.
    rest: Vec<u8>,
    rec: Record,
    mating: Option<Mating>,
    lineno: u64,
}

fn die(msg: &str) -> ! {
    eprintln!("[E::main_map] {msg}");
    std::process::exit(1);
}

impl BamSink {
    /// The header (minibwa's SAM header text) parsed as samtools reads a SAM header, and written as BAM.
    pub fn new(hdr: &[u8], out: Box<dyn Write + Send>, o: &BamOpt, threads: usize) -> BamSink {
        let h = match crate::hrecs::sam_text_header(hdr) {
            Ok(h) => h,
            Err(()) => die("failed to read the SAM header as samtools would"),
        };
        let mut w = BgzfOut::new(out, o.level, threads);
        let mut b = Vec::new();
        if h.write_bam(&mut b).is_err() || w.write_all(&b).is_err() || w.flush_block().is_err() {
            die("failed to write the BAM header");
        }
        BamSink {
            h,
            w: Some(w),
            buf: Vec::with_capacity(1 << 21),
            rest: Vec::new(),
            rec: Record::default(),
            // samtools fixmate -m: the proper-pair check on, no ct tag, mate scores, nothing removed
            mating: o.fixmate.then(|| Mating::new(true, false, true, false)),
            lineno: 0,
        }
    }

    pub fn header(&self) -> &Header {
        &self.h
    }

    /// One SAM line (no newline; a trailing CR dropped as hts_getline drops it).
    fn line(&mut self, mut l: &[u8]) {
        self.lineno += 1;
        if l.last() == Some(&b'\r') {
            l = &l[..l.len() - 1];
        }
        let mut b = std::mem::take(&mut self.rec);
        if crate::samparse::sam_parse1(l, &self.h, &mut b).is_err() {
            hts_warn!("[W::sam_read1_sam] Parse error at line {}", self.lineno);
            die("a SAM line could not be made a BAM record");
        }
        self.put(b);
    }

    /// One record parsed from minibwa's SAM.
    pub fn put(&mut self, mut b: Record) {
        let Some(m) = self.mating.as_mut() else {
            Self::emit(&mut self.w, &mut self.buf, &b);
            self.rec = b;
            return;
        };
        if sanitize(&self.h, &mut b, FIX_ALL).is_err() {
            die("samtools fixmate's sanitizer refused a record");
        }
        let (w, buf) = (&mut self.w, &mut self.buf);
        let r = m.push(b, &mut |x| {
            Self::emit(w, buf, x);
            Ok(())
        });
        if r.is_err() {
            die("failed to write a BAM record");
        }
    }

    fn emit(w: &mut Option<BgzfOut>, buf: &mut Vec<u8>, b: &Record) {
        if b.write_bam(buf).is_err() {
            die("failed to write a BAM record");
        }
        if buf.len() >= 1 << 20 {
            let r = w.as_mut().unwrap().write_bam_records(buf);
            buf.clear();
            if r.is_err() {
                die("failed to write the BAM output");
            }
        }
    }

    /// The last template and the end of the file (its EOF block).
    fn finish(&mut self) -> io::Result<()> {
        if !self.rest.is_empty() {
            let l = std::mem::take(&mut self.rest);
            self.line(&l);
        }
        if let Some(m) = self.mating.as_mut() {
            let (w, buf) = (&mut self.w, &mut self.buf);
            let _ = m.flush(&mut |x| {
                Self::emit(w, buf, x);
                Ok(())
            });
        }
        let mut w = self.w.take().unwrap();
        w.write_bam_records(&self.buf)?;
        w.finish()
    }
}

/// The BAM is finished when the sink goes (map_file drops its output at the end); a failure then still ends the run
/// with status 1.
impl Drop for BamSink {
    fn drop(&mut self) {
        if self.w.is_some() && self.finish().is_err() {
            die("failed to write the BAM output");
        }
    }
}

impl Write for BamSink {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let mut s = 0;
        while let Some(p) = data[s..].iter().position(|&c| c == b'\n') {
            if self.rest.is_empty() {
                self.line(&data[s..s + p]);
            } else {
                let mut l = std::mem::take(&mut self.rest);
                l.extend_from_slice(&data[s..s + p]);
                self.line(&l);
            }
            s += p + 1;
        }
        self.rest.extend_from_slice(&data[s..]);
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn output_formats() {
        assert_eq!(parse_fmt(b"sam"), Ok(None));
        assert_eq!(parse_fmt(b"bam"), Ok(Some(None)));
        assert_eq!(parse_fmt(b"BAM,level=1"), Ok(Some(Some(1))));
        assert_eq!(parse_fmt(b"bam,level=0"), Ok(Some(Some(0))));
        assert!(parse_fmt(b"bam,level=10").is_err());
        assert!(parse_fmt(b"bam,level=").is_err());
        assert!(parse_fmt(b"bam,fast").is_err());
        assert!(parse_fmt(b"cram").is_err());
        assert!(parse_fmt(b"sam,level=1").is_err());
    }
}
