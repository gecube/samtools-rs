//! Output sinks: SAM text (buffered) or BAM through a noodles-bgzf writer.

use std::fs::File;
use std::io::{self, Write};
use std::num::NonZero;

use noodles_bgzf as bgzf;
use noodles_bgzf::io::writer::CompressionLevel;

/// htslib's BGZF_BLOCK_SIZE: the most uncompressed data one block it writes holds (0xff00, not 64 KiB).
const BLOCK: usize = 0xff00;

/// The libdeflate level htslib's bgzf_compress uses for a zlib-style level: the default (-1, and anything above 9)
/// is 6; 1-9 map to {1, 2, 3, 5, 6, 7, 8, 10, 12}, so the default is libdeflate's 7; 0 is stored blocks.
fn htslib_level(level: Option<u8>) -> u8 {
    const MAP: [u8; 10] = [0, 1, 2, 3, 5, 6, 7, 8, 10, 12];
    match level {
        Some(l) if l <= 9 => MAP[l as usize],
        _ => MAP[6],
    }
}

enum Inner {
    St(bgzf::io::Writer<Box<dyn Write + Send>>),
    Mt(bgzf::io::MultithreadedWriter<Box<dyn Write + Send>>),
}

/// BGZF output cut into blocks as htslib cuts them: at most BLOCK bytes each, a block ended after the header, and a
/// unit (a BAM record, a line of BGZF VCF) started in a new block when it does not fit in the current one
/// (bgzf_flush_try); with the same libdeflate and level, the bytes are htslib's.
pub struct BgzfOut {
    inner: Inner,
    stage: Vec<u8>,
}

impl BgzfOut {
    pub fn new(inner: Box<dyn Write + Send>, level: Option<u8>, threads: usize) -> Self {
        let lvl = CompressionLevel::new(htslib_level(level)).unwrap_or_default();
        let inner = match NonZero::new(threads) {
            None => Inner::St(bgzf::io::writer::Builder::default().set_compression_level(lvl).build_from_writer(inner)),
            Some(n) => Inner::Mt(
                bgzf::io::multithreaded_writer::Builder::default()
                    .set_compression_level(lvl)
                    .set_worker_count(n)
                    .build_from_writer(inner),
            ),
        };
        BgzfOut { inner, stage: Vec::with_capacity(BLOCK) }
    }

    /// The staged data as one block (it is never larger than BLOCK, below noodles' own limit, so noodles keeps it whole).
    fn emit(&mut self) -> io::Result<()> {
        if self.stage.is_empty() {
            return Ok(());
        }
        match &mut self.inner {
            Inner::St(w) => w.write_all(&self.stage).and_then(|_| w.flush()),
            Inner::Mt(w) => w.write_all(&self.stage).and_then(|_| w.flush()),
        }?;
        self.stage.clear();
        Ok(())
    }

    /// bgzf_write: fills the current block and starts the next where it is full, splitting the data there.
    pub fn write_all(&mut self, mut b: &[u8]) -> io::Result<()> {
        while !b.is_empty() {
            let n = (BLOCK - self.stage.len()).min(b.len());
            self.stage.extend_from_slice(&b[..n]);
            b = &b[n..];
            if self.stage.len() == BLOCK {
                self.emit()?;
            }
        }
        Ok(())
    }

    /// bgzf_flush_try then bgzf_write: a unit that does not fit in the current block starts a new one.
    pub fn write_unit(&mut self, b: &[u8]) -> io::Result<()> {
        if !self.stage.is_empty() && self.stage.len() + b.len() > BLOCK {
            self.emit()?;
        }
        self.write_all(b)
    }

    /// A run of BAM records, each with its block_size prefix, written one by one as bam_write1 does.
    pub fn write_bam_records(&mut self, mut b: &[u8]) -> io::Result<()> {
        while b.len() >= 4 {
            let n = (4 + u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize).min(b.len());
            self.write_unit(&b[..n])?;
            b = &b[n..];
        }
        self.write_all(b)
    }

    /// Ends the current block (bgzf_flush after the header).
    pub fn flush_block(&mut self) -> io::Result<()> {
        self.emit()
    }

    pub fn finish(mut self) -> io::Result<()> {
        self.emit()?;
        match self.inner {
            Inner::St(w) => w.finish().and_then(|mut i| i.flush()),
            Inner::Mt(w) => w.finish().and_then(|mut i| i.flush()),
        }
    }
}

/// File descriptor 1 without Rust's line buffering; never closed.
pub struct RawStdout(std::mem::ManuallyDrop<File>);

impl RawStdout {
    pub fn new() -> Self {
        use std::os::fd::FromRawFd;
        // SAFETY: fd 1 stays open for the life of the process; ManuallyDrop never closes it.
        RawStdout(std::mem::ManuallyDrop::new(unsafe { File::from_raw_fd(1) }))
    }
}

impl Write for RawStdout {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        (&*self.0).write(b)
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Output file or stdout, buffered so that BGZF frames (header, data, trailer) do not each cost a
/// write call. Buffers are flushed when the writer is dropped or flushed.
pub fn open_out(path: Option<&str>) -> io::Result<Box<dyn Write + Send>> {
    const CAP: usize = 1 << 18;
    match path {
        None | Some("-") => Ok(Box::new(io::BufWriter::with_capacity(CAP, RawStdout::new()))),
        Some(p) => Ok(Box::new(io::BufWriter::with_capacity(CAP, File::create(p)?))),
    }
}

/// Text sink with a large buffer, written through on demand.
pub struct TextOut {
    pub buf: Vec<u8>,
    w: Box<dyn Write + Send>,
    pub failed: bool,
}

const FLUSH_AT: usize = 1 << 20;

impl TextOut {
    pub fn new(w: Box<dyn Write + Send>) -> Self {
        TextOut { buf: Vec::with_capacity(FLUSH_AT + (1 << 16)), w, failed: false }
    }

    #[inline]
    pub fn maybe_flush(&mut self) -> io::Result<()> {
        if self.buf.len() >= FLUSH_AT { self.flush() } else { Ok(()) }
    }

    /// The writer, after flushing the buffer.
    pub fn into_inner(mut self) -> Box<dyn Write + Send> {
        let _ = self.flush();
        self.w
    }

    pub fn flush(&mut self) -> io::Result<()> {
        if !self.buf.is_empty() {
            let r = self.w.write_all(&self.buf);
            self.buf.clear();
            if r.is_err() {
                self.failed = true;
                return r;
            }
        }
        self.w.flush()
    }
}
