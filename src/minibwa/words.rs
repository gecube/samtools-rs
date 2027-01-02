//! The index's large u64 arrays: in memory, or in a mapped index file (--mmap; kommon.c kom_mmap_file).

use std::ffi::{c_int, c_void};
use std::ops::Deref;
use std::sync::Arc;

unsafe extern "C" {
    fn mmap(addr: *mut c_void, len: usize, prot: c_int, flags: c_int, fd: c_int, offset: i64) -> *mut c_void;
    fn munmap(addr: *mut c_void, len: usize) -> c_int;
    fn madvise(addr: *mut c_void, len: usize, advice: c_int) -> c_int;
}
const PROT_READ: c_int = 1;
const MAP_SHARED: c_int = 1;
#[cfg(target_os = "linux")]
const MAP_POPULATE: c_int = 0x8000;
const MADV_RANDOM: c_int = 1;

/// A whole file mapped read-only, its pages shared with the page cache and every other process that maps it.
pub struct Map {
    base: *const u8,
    len: usize,
}

// SAFETY: the mapping is never written.
unsafe impl Send for Map {}
unsafe impl Sync for Map {}

impl Map {
    /// kom_mmap_file; None when the file cannot be opened or mapped, or is empty. preload (Linux only, as in the C):
    /// the file is read in now rather than page by page as it is used.
    pub fn open(path: &[u8], preload: bool) -> Option<Map> {
        use std::os::fd::AsRawFd;
        let f = std::fs::File::open(crate::util::os(path)).ok()?;
        let len = usize::try_from(f.metadata().ok()?.len()).ok().filter(|&n| n > 0)?;
        #[cfg(target_os = "linux")]
        let flags = if preload { MAP_SHARED | MAP_POPULATE } else { MAP_SHARED };
        #[cfg(not(target_os = "linux"))]
        let flags = {
            let _ = preload;
            MAP_SHARED
        };
        // SAFETY: a new read-only mapping of an open file, checked below; the advice changes no contents.
        unsafe {
            let base = mmap(std::ptr::null_mut(), len, PROT_READ, flags, f.as_raw_fd(), 0);
            if base as isize == -1 {
                return None;
            }
            madvise(base, len, MADV_RANDOM);
            Some(Map { base: base as *const u8, len })
        }
    }

    pub fn bytes(&self) -> &[u8] {
        // SAFETY: the mapping holds len bytes and lasts as long as self.
        unsafe { std::slice::from_raw_parts(self.base, self.len) }
    }

    /// The u64 at a byte offset, None past the end.
    pub fn u64_at(&self, off: usize) -> Option<u64> {
        let b = self.bytes().get(off..off.checked_add(8)?)?;
        Some(u64::from_le_bytes(b.try_into().unwrap()))
    }
}

impl Drop for Map {
    fn drop(&mut self) {
        // SAFETY: the mapping made by open, which no Words uses any more (each holds the Arc).
        unsafe { munmap(self.base as *mut c_void, self.len) };
    }
}

/// u64s read as a slice, from memory of their own or from a mapped file. The address and length are kept beside the
/// owner so that the rank functions read them without asking which it is.
pub struct Words {
    ptr: *const u64,
    len: usize,
    own: Own,
}

enum Own {
    Vec(Vec<u64>),
    Map(#[allow(dead_code)] Arc<Map>),
}

// SAFETY: ptr points into own, which is not changed while it is shared.
unsafe impl Send for Words {}
unsafe impl Sync for Words {}

impl Words {
    /// n u64s of the file from byte offset off. None when they are not all in the file, or not aligned to 8 (the
    /// index's arrays are), or the host is big-endian.
    pub fn mapped(m: &Arc<Map>, off: usize, n: usize) -> Option<Words> {
        let end = n.checked_mul(8)?.checked_add(off)?;
        if end > m.len || off % 8 != 0 || cfg!(target_endian = "big") {
            return None;
        }
        // SAFETY: off is within the mapping, which starts at a page.
        Some(Words { ptr: unsafe { m.base.add(off) } as *const u64, len: n, own: Own::Map(m.clone()) })
    }

    /// The vector (a copy when mapped).
    pub fn into_vec(self) -> Vec<u64> {
        match self.own {
            Own::Vec(v) => v,
            Own::Map(_) => self.to_vec(),
        }
    }
}

impl From<Vec<u64>> for Words {
    fn from(v: Vec<u64>) -> Words {
        Words { ptr: v.as_ptr(), len: v.len(), own: Own::Vec(v) }
    }
}

impl Default for Words {
    fn default() -> Words {
        Vec::new().into()
    }
}

impl Deref for Words {
    type Target = [u64];
    #[inline(always)]
    fn deref(&self) -> &[u64] {
        // SAFETY: ptr and len are of own's vector or of a part of its mapping, neither changed since.
        unsafe { std::slice::from_raw_parts(self.ptr, self.len) }
    }
}

#[cfg(test)]
mod tests {
    use crate::bwt::{Bwt, SaStore};
    use crate::l2b::{Intv, L2b};

    fn sa(s: &SaStore, n: usize) -> Vec<u64> {
        match s {
            SaStore::Wide(v) => v.to_vec(),
            SaStore::Packed(p) => (0..n).map(|i| p.value(i)).collect(),
        }
    }

    fn same_ref(a: &L2b, b: &L2b) {
        let ctgs = |l: &L2b| l.ctg.iter().map(|c| (c.name.clone(), c.comm.clone(), c.len, c.off)).collect::<Vec<_>>();
        let ivs = |v: &[Intv]| v.iter().map(|i| (i.st, i.en)).collect::<Vec<_>>();
        assert_eq!((a.tot_len, a.n_pac), (b.tot_len, b.n_pac));
        assert_eq!(ctgs(a), ctgs(b));
        assert_eq!(ivs(&a.ambi), ivs(&b.ambi));
        assert_eq!(a.pac[..a.n_pac as usize], b.pac[..a.n_pac as usize]);
    }

    /// An index mapped gives what the one read into memory does; cut short at any part, or longer than the
    /// reference's header says, it is refused.
    #[test]
    fn mapped_index_is_the_read_one() {
        let d = std::env::temp_dir().join(format!("samtools-rs-words-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let p = |n: &str| d.join(n).to_str().unwrap().as_bytes().to_vec();
        let mut st = 11u64;
        let mut fa = Vec::new();
        for (name, n) in [("one a comment", 1000), ("two", 33), ("three x", 4097)] {
            fa.extend_from_slice(format!(">{name}\n").as_bytes());
            fa.extend((0..n).map(|i| {
                let c = b"ACGT"[(crate::util::splitmix64(&mut st) & 3) as usize];
                if (100..140).contains(&i) {
                    b'N'
                } else if i % 500 > 450 {
                    c.to_ascii_lowercase()
                } else {
                    c
                }
            }));
            fa.push(b'\n');
        }
        std::fs::write(d.join("a.fa"), &fa).unwrap();
        let l = L2b::import(&p("a.fa"), 11).unwrap();
        l.save(&p("a.l2b")).unwrap();
        let b = crate::mbindex::bwt_default(&l, 3);
        b.save(&p("a.mbw")).unwrap();

        for preload in [false, true] {
            let (x, y) = (L2b::load(&p("a.l2b")).unwrap(), L2b::load_mmap(&p("a.l2b"), preload).unwrap());
            same_ref(&x, &y);
            same_ref(&l, &y);
            assert!(!x.mask.is_empty() && !y.ambi.is_empty());
            let (x, y) = (Bwt::load(&p("a.mbw")).unwrap(), Bwt::load_mmap(&p("a.mbw"), preload).unwrap());
            assert_eq!((x.sa_bit, x.primary, x.l2, x.seq_len, x.n_sa), (y.sa_bit, y.primary, y.l2, y.seq_len, y.n_sa));
            assert_eq!(x.data[..], y.data[..]);
            assert_eq!(sa(&x.sa, x.n_sa as usize), sa(&y.sa, y.n_sa as usize));
            assert!(matches!(y.sa, SaStore::Wide(_)));
        }

        let whole = std::fs::read(d.join("a.l2b")).unwrap();
        for cut in [0, 3, 40, 64, 80, 100, whole.len() / 2, whole.len() - 1] {
            std::fs::write(d.join("c.l2b"), &whole[..cut]).unwrap();
            assert!(L2b::load_mmap(&p("c.l2b"), false).is_none(), "{cut} bytes");
        }
        std::fs::write(d.join("c.l2b"), [&whole[..], b"x"].concat()).unwrap();
        assert!(L2b::load_mmap(&p("c.l2b"), false).is_none());
        // counts no file could hold
        for field in 1..8 {
            let mut w = whole.clone();
            w[field * 8..field * 8 + 8].copy_from_slice(&(u64::MAX / 2).to_le_bytes());
            std::fs::write(d.join("c.l2b"), &w).unwrap();
            assert!(L2b::load_mmap(&p("c.l2b"), false).is_none(), "field {field}");
        }
        let whole = std::fs::read(d.join("a.mbw")).unwrap();
        for cut in [0, 3, 47, 48, 1000, whole.len() - 8 * b.n_sa as usize - 8, whole.len() - 1] {
            std::fs::write(d.join("c.mbw"), &whole[..cut]).unwrap();
            assert!(Bwt::load_mmap(&p("c.mbw"), false).is_none(), "{cut} bytes");
        }
        let mut w = whole.clone();
        w[40..48].copy_from_slice(&(u64::MAX / 2).to_le_bytes());
        std::fs::write(d.join("c.mbw"), &w).unwrap();
        assert!(Bwt::load_mmap(&p("c.mbw"), false).is_none());
        assert!(Bwt::load_mmap(&p("missing"), false).is_none() && L2b::load_mmap(&p("missing"), false).is_none());
        std::fs::remove_dir_all(&d).unwrap();
    }
}
