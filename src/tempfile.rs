//! A temporary file whose name is gone as soon as it is made, so that nothing is left of it however the process ends.

use std::cell::Cell;
use std::fs::File;
use std::io;
use std::sync::Arc;

/// Written and then read back through one handle. samtools removes its temporary files after reading them, and leaves
/// them all when it is killed (samtools#932).
pub struct TempFile {
    /// Shared with the writer; None once handed to the reader.
    file: Cell<Option<Arc<File>>>,
    /// For the messages.
    pub path: String,
    /// It still has its name: where the file system does not remove an open file, this does when it is dropped.
    named: bool,
}

impl TempFile {
    /// sam_open(path, "wx"): an error when there is a file of that name.
    pub fn create(path: &str) -> io::Result<(TempFile, Arc<File>)> {
        let f = Arc::new(std::fs::OpenOptions::new().read(true).write(true).create_new(true).open(path)?);
        let named = std::fs::remove_file(path).is_err();
        Ok((TempFile { file: Cell::new(Some(f.clone())), path: path.to_string(), named }, f))
    }

    /// The whole file, once the writer is done with it. No second handle is opened, so that a command holds no more of
    /// them than files. The space is given back when the reader is dropped.
    pub fn read(&self) -> io::Result<crate::hts::Src> {
        use std::io::Seek;
        let f = self.file.take().ok_or_else(|| io::Error::from(io::ErrorKind::NotFound))?;
        let mut f = Arc::try_unwrap(f).or_else(|f| f.try_clone())?;
        f.rewind()?;
        Ok(crate::hts::file_src(f))
    }
}

/// The name it had.
impl std::fmt::Display for TempFile {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.path)
    }
}

impl Drop for TempFile {
    fn drop(&mut self) {
        if self.named {
            let _ = std::fs::remove_file(&self.path);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Read, Write};

    /// Written through one handle and read back from the start through the same one; a name that exists is refused; and
    /// where the name could not be removed at once it goes with the file.
    #[test]
    fn temp_file_reads_back() {
        let d = std::env::temp_dir().join(format!("samtools-rs-tempfile-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let left = || std::fs::read_dir(&d).unwrap().count();
        let path = d.join("x").to_str().unwrap().to_string();
        let (t, mut f) = TempFile::create(&path).unwrap();
        assert!(left() == 0 && !t.named && t.to_string() == path);
        f.write_all(b"some bytes").unwrap();
        drop(f);
        let mut got = Vec::new();
        t.read().unwrap().read_to_end(&mut got).unwrap();
        assert_eq!(got, b"some bytes");
        std::fs::write(&path, b"mine").unwrap();
        assert_eq!(TempFile::create(&path).map(|_| ()).unwrap_err().kind(), io::ErrorKind::AlreadyExists);
        drop(TempFile { file: Cell::new(None), path, named: true });
        assert_eq!(left(), 0);
        std::fs::remove_dir_all(&d).unwrap();
    }
}
