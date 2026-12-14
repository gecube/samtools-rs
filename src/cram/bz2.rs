//! bzip2 blocks (CRAM method 2, and arith's EXT variant) through the platform's libbz2, as htslib links it.

use std::ffi::{c_char, c_int, c_uint};

#[link(name = "bz2")]
unsafe extern "C" {
    fn BZ2_bzBuffToBuffDecompress(dest: *mut c_char, dest_len: *mut c_uint, source: *mut c_char, source_len: c_uint, small: c_int, verbosity: c_int) -> c_int;
}

/// BZ2_bzBuffToBuffDecompress into a buffer of `cap` bytes; the decompressed bytes (possibly fewer), or None.
pub fn decompress(src: &[u8], cap: usize) -> Option<Vec<u8>> {
    let mut out = vec![0u8; cap];
    let mut len = cap as c_uint;
    // libbz2 only reads the source; its prototype is not const-qualified.
    let mut copy = src.to_vec();
    // SAFETY: out holds `len` bytes, copy holds src.len() bytes; both outlive the call.
    let r = unsafe {
        BZ2_bzBuffToBuffDecompress(out.as_mut_ptr() as *mut c_char, &mut len, copy.as_mut_ptr() as *mut c_char, copy.len() as c_uint, 0, 0)
    };
    if r != 0 {
        return None;
    }
    out.truncate(len as usize);
    Some(out)
}
