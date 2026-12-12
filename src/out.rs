//! Output sinks: SAM text (buffered) or BAM through a noodles-bgzf writer.

use std::fs::File;
use std::io::{self, Write};
use std::num::NonZero;

use noodles_bgzf as bgzf;
use noodles_bgzf::io::writer::CompressionLevel;

pub enum BgzfOut {
    St(bgzf::io::Writer<Box<dyn Write + Send>>),
    Mt(bgzf::io::MultithreadedWriter<Box<dyn Write + Send>>),
}

impl BgzfOut {
    pub fn new(inner: Box<dyn Write + Send>, level: Option<u8>, threads: usize) -> Self {
        let lvl = level.and_then(CompressionLevel::new).unwrap_or_default();
        match NonZero::new(threads) {
            None => BgzfOut::St(bgzf::io::writer::Builder::default().set_compression_level(lvl).build_from_writer(inner)),
            Some(n) => BgzfOut::Mt(
                bgzf::io::multithreaded_writer::Builder::default()
                    .set_compression_level(lvl)
                    .set_worker_count(n)
                    .build_from_writer(inner),
            ),
        }
    }

    pub fn write_all(&mut self, b: &[u8]) -> io::Result<()> {
        match self {
            BgzfOut::St(w) => w.write_all(b),
            BgzfOut::Mt(w) => w.write_all(b),
        }
    }

    /// Ends the current block (bgzf_flush after the header).
    pub fn flush_block(&mut self) -> io::Result<()> {
        match self {
            BgzfOut::St(w) => w.flush(),
            BgzfOut::Mt(w) => w.flush(),
        }
    }

    pub fn finish(self) -> io::Result<()> {
        match self {
            BgzfOut::St(w) => w.finish().and_then(|mut i| i.flush()),
            BgzfOut::Mt(w) => w.finish().and_then(|mut i| i.flush()),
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
