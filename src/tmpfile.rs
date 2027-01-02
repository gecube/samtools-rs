//! A temporary file of records (samtools' tmp_file.c): what markdup puts aside and reads back in the same order. The
//! file is deleted as soon as it is open, so nothing is left behind however the process ends. Records are kept as their
//! fields and bytes, as samtools keeps its bam1_t: BAM has no room for a position past 2^31. They are packed in blocks
//! with LZ4, ported from the copy samtools bundles (lz4/lz4.c). Nobody else reads the file; its layout is the port's.

use std::fs::File;
use std::io;
use std::os::unix::fs::{FileExt, OpenOptionsExt};

use crate::bam::Record;

/// Bytes of records gathered into one LZ4 block. Matches reach back 64 KB within a block.
const BLOCK: usize = 128 << 10;

pub struct TmpFile {
    file: File,
    /// Records not in the file yet.
    wbuf: Vec<u8>,
    wpos: u64,
    /// The block being read, from `rat` on.
    rbuf: Vec<u8>,
    rat: usize,
    rpos: u64,
    packed: Vec<u8>,
    table: Box<[u32; 1 << HASH_LOG]>,
}

impl TmpFile {
    /// tmp_file_open_write: PREFIX.N, N the first from 1 on that does not exist. The error is its message.
    pub fn create(prefix: &str) -> Result<TmpFile, String> {
        for count in 1..100000 {
            let name = format!("{prefix}.{count}");
            match std::fs::OpenOptions::new().read(true).write(true).create_new(true).mode(0o600).open(&name) {
                Ok(file) => {
                    let _ = std::fs::remove_file(&name);
                    return Ok(TmpFile {
                        file,
                        wbuf: Vec::with_capacity(BLOCK + 4096),
                        wpos: 0,
                        rbuf: Vec::new(),
                        rat: 0,
                        rpos: 0,
                        packed: Vec::new(),
                        table: Box::new([0; 1 << HASH_LOG]),
                    });
                }
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => {}
                Err(_) => return Err(format!("[tmp_file] Error: unable to create tmp file {name}.")),
            }
        }
        Err("[tmp_file] Error: unable to create unique temp file.".to_string())
    }

    /// Adds a record after those already written.
    pub fn push(&mut self, b: &Record) -> io::Result<()> {
        let w = &mut self.wbuf;
        let mut core = [0u8; CORE];
        core[0..4].copy_from_slice(&(b.data.len() as u32).to_le_bytes());
        core[4..8].copy_from_slice(&b.tid.to_le_bytes());
        core[8..16].copy_from_slice(&b.pos.to_le_bytes());
        core[16..18].copy_from_slice(&b.bin.to_le_bytes());
        core[18..20].copy_from_slice(&b.l_qname.to_le_bytes());
        core[20..22].copy_from_slice(&b.flag.to_le_bytes());
        core[22] = b.qual;
        core[23] = b.l_extranul;
        core[24..28].copy_from_slice(&b.n_cigar.to_le_bytes());
        core[28..32].copy_from_slice(&b.l_qseq.to_le_bytes());
        core[32..36].copy_from_slice(&b.mtid.to_le_bytes());
        core[36..44].copy_from_slice(&b.mpos.to_le_bytes());
        core[44..52].copy_from_slice(&b.isize.to_le_bytes());
        w.extend_from_slice(&core);
        w.extend_from_slice(&b.data);
        if w.len() >= BLOCK { self.flush() } else { Ok(()) }
    }

    /// The gathered records become a block of the file: its length, the length it packs to (the same when it does not
    /// get smaller and is stored as it is), the bytes.
    fn flush(&mut self) -> io::Result<()> {
        let n = self.wbuf.len();
        self.packed.resize(8 + bound(n), 0);
        let mut c = compress(&self.wbuf, &mut self.packed[8..], &mut self.table);
        if c >= n {
            self.packed[8..8 + n].copy_from_slice(&self.wbuf);
            c = n;
        }
        self.packed[..4].copy_from_slice(&(n as u32).to_le_bytes());
        self.packed[4..8].copy_from_slice(&(c as u32).to_le_bytes());
        self.file.write_all_at(&self.packed[..8 + c], self.wpos)?;
        self.wpos += 8 + c as u64;
        self.wbuf.clear();
        Ok(())
    }

    /// The next record in the order written, false when there is none left.
    pub fn pop(&mut self, b: &mut Record) -> io::Result<bool> {
        if self.rat == self.rbuf.len() && !self.next_block()? {
            return Ok(false);
        }
        let r = &self.rbuf[self.rat..];
        let core: &[u8; CORE] = r[..CORE].try_into().unwrap();
        let w4 = |i: usize| u32::from_le_bytes(core[i..i + 4].try_into().unwrap());
        let w8 = |i: usize| i64::from_le_bytes(core[i..i + 8].try_into().unwrap());
        let w2 = |i: usize| u16::from_le_bytes(core[i..i + 2].try_into().unwrap());
        let n = w4(0) as usize;
        b.tid = w4(4) as i32;
        b.pos = w8(8);
        b.bin = w2(16);
        b.l_qname = w2(18);
        b.flag = w2(20);
        b.qual = core[22];
        b.l_extranul = core[23];
        b.n_cigar = w4(24);
        b.l_qseq = w4(28) as i32;
        b.mtid = w4(32) as i32;
        b.mpos = w8(36);
        b.isize = w8(44);
        b.data.clear();
        b.data.extend_from_slice(&r[CORE..CORE + n]);
        self.rat += CORE + n;
        Ok(true)
    }

    /// The next block of the file, or what is not in the file yet, becomes the one read.
    fn next_block(&mut self) -> io::Result<bool> {
        self.rat = 0;
        if self.rpos == self.wpos {
            // all of the file has been read: it starts over, and its room on the disk is free
            if self.wpos > 0 {
                (self.rpos, self.wpos) = (0, 0);
                self.file.set_len(0)?;
            }
            self.rbuf.clear();
            std::mem::swap(&mut self.rbuf, &mut self.wbuf);
            return Ok(!self.rbuf.is_empty());
        }
        let bad = || io::Error::from(io::ErrorKind::InvalidData);
        let mut head = [0u8; 8];
        self.file.read_exact_at(&mut head, self.rpos)?;
        let n = u32::from_le_bytes(head[..4].try_into().unwrap()) as usize;
        let c = u32::from_le_bytes(head[4..].try_into().unwrap()) as usize;
        self.rbuf.resize(n, 0);
        if c == n {
            self.file.read_exact_at(&mut self.rbuf, self.rpos + 8)?;
        } else {
            self.packed.resize(c, 0);
            self.file.read_exact_at(&mut self.packed, self.rpos + 8)?;
            decompress(&self.packed, &mut self.rbuf).ok_or_else(bad)?;
        }
        self.rpos += 8 + c as u64;
        Ok(true)
    }
}

/// A record's fields before its bytes.
const CORE: usize = 52;

const HASH_LOG: u32 = 12;
const MIN_MATCH: usize = 4;
/// No match starts in the last 12 bytes, and the last 5 are literals.
const MF_LIMIT: usize = 12;
const LAST_LITERALS: usize = 5;
const MAX_DISTANCE: usize = 65535;

/// How soon the search for a match takes longer steps. samtools has 1; 2 takes less time and packs records as well.
const ACCELERATION: usize = 2;

/// LZ4_COMPRESSBOUND, and room for copies of 16 bytes at a time.
fn bound(n: usize) -> usize {
    n + n / 255 + 16 + 16
}

#[inline(always)]
fn r4(s: &[u8], i: usize) -> u32 {
    u32::from_le_bytes(s[i..i + 4].try_into().unwrap())
}

#[inline(always)]
fn r8(s: &[u8], i: usize) -> u64 {
    u64::from_le_bytes(s[i..i + 8].try_into().unwrap())
}

/// LZ4_hash5 on a little-endian machine.
#[inline(always)]
fn hash(s: &[u8], i: usize) -> usize {
    ((r8(s, i) << 24).wrapping_mul(889523592379) >> (64 - HASH_LOG)) as usize
}

/// LZ4_count: how many bytes from `i` on, before `end`, are equal to those from `m` on.
#[inline(always)]
fn count(s: &[u8], mut i: usize, mut m: usize, end: usize) -> usize {
    let start = i;
    while i + 8 <= end {
        let d = r8(s, m) ^ r8(s, i);
        if d != 0 {
            return i - start + (d.trailing_zeros() >> 3) as usize;
        }
        i += 8;
        m += 8;
    }
    while i < end && s[i] == s[m] {
        i += 1;
        m += 1;
    }
    i - start
}

/// Copies `n` bytes, 16 at a time when they fit in both (at most 16 bytes past the end are then overwritten).
#[inline(always)]
fn copy(src: &[u8], from: usize, dst: &mut [u8], to: usize, n: usize) {
    if n <= 16 && from + 16 <= src.len() && to + 16 <= dst.len() {
        let x: [u8; 16] = src[from..from + 16].try_into().unwrap();
        dst[to..to + 16].copy_from_slice(&x);
    } else {
        dst[to..to + n].copy_from_slice(&src[from..from + n]);
    }
}

/// A length's bytes after the 15 in the token.
#[inline(always)]
fn put_len(dst: &mut [u8], op: &mut usize, mut n: usize) {
    while n >= 255 {
        dst[*op] = 255;
        *op += 1;
        n -= 255;
    }
    dst[*op] = n as u8;
    *op += 1;
}

/// LZ4_compress_generic as LZ4_compress_fast runs it on a source of 64 KB or more (a table of u32, no dictionary):
/// `src` as one LZ4 block in `dst` (of at least `bound` bytes). Returns its length.
fn compress(src: &[u8], dst: &mut [u8], table: &mut [u32; 1 << HASH_LOG]) -> usize {
    let (mut anchor, mut op) = (0, 0);
    if src.len() > MF_LIMIT {
        table.fill(0);
        let mf_limit = src.len() - MF_LIMIT;
        let match_limit = src.len() - LAST_LITERALS;
        let mut ip = 1;
        let mut forward = hash(src, ip);
        'main: loop {
            // find a match
            let mut next = ip;
            let (mut step, mut tries) = (1, ACCELERATION << 6);
            let mut m;
            loop {
                let h = forward;
                ip = next;
                next += step;
                step = tries >> 6;
                tries += 1;
                if next > mf_limit {
                    break 'main;
                }
                m = table[h] as usize;
                forward = hash(src, next);
                table[h] = ip as u32;
                if m + MAX_DISTANCE >= ip && r4(src, m) == r4(src, ip) {
                    break;
                }
            }
            while ip > anchor && m > 0 && src[ip - 1] == src[m - 1] {
                ip -= 1;
                m -= 1;
            }
            // the literals before it
            let mut token = op;
            let lit = ip - anchor;
            op += 1;
            if lit >= 15 {
                dst[token] = 15 << 4;
                put_len(dst, &mut op, lit - 15);
            } else {
                dst[token] = (lit as u8) << 4;
            }
            copy(src, anchor, dst, op, lit);
            op += lit;
            // the match, and those that follow it at once
            loop {
                dst[op..op + 2].copy_from_slice(&((ip - m) as u16).to_le_bytes());
                op += 2;
                let n = count(src, ip + MIN_MATCH, m + MIN_MATCH, match_limit);
                ip += MIN_MATCH + n;
                if n >= 15 {
                    dst[token] += 15;
                    put_len(dst, &mut op, n - 15);
                } else {
                    dst[token] += n as u8;
                }
                anchor = ip;
                if ip > mf_limit {
                    break 'main;
                }
                table[hash(src, ip - 2)] = ip as u32 - 2;
                let h = hash(src, ip);
                m = table[h] as usize;
                table[h] = ip as u32;
                if m + MAX_DISTANCE < ip || r4(src, m) != r4(src, ip) {
                    break;
                }
                token = op;
                dst[token] = 0;
                op += 1;
            }
            ip += 1;
            forward = hash(src, ip);
        }
    }
    let lit = src.len() - anchor;
    if lit >= 15 {
        dst[op] = 15 << 4;
        op += 1;
        put_len(dst, &mut op, lit - 15);
    } else {
        dst[op] = (lit as u8) << 4;
        op += 1;
    }
    dst[op..op + lit].copy_from_slice(&src[anchor..]);
    op + lit
}

/// A length's bytes after the 15 in the token, added to it.
#[inline(always)]
fn get_len(src: &[u8], ip: &mut usize) -> Option<usize> {
    let mut n = 15;
    loop {
        let b = *src.get(*ip)?;
        *ip += 1;
        n += b as usize;
        if b != 255 {
            return Some(n);
        }
    }
}

/// An LZ4 block whose contents are as long as `dst`. None when it is not one.
fn decompress(src: &[u8], dst: &mut [u8]) -> Option<()> {
    let (mut ip, mut op) = (0, 0);
    loop {
        let token = *src.get(ip)? as usize;
        ip += 1;
        let mut lit = token >> 4;
        if lit == 15 {
            lit = get_len(src, &mut ip)?;
        }
        if lit > src.len() - ip || lit > dst.len() - op {
            return None;
        }
        copy(src, ip, dst, op, lit);
        ip += lit;
        op += lit;
        if ip == src.len() {
            return (op == dst.len()).then_some(());
        }
        let d = u16::from_le_bytes(src.get(ip..ip + 2)?.try_into().unwrap()) as usize;
        ip += 2;
        let mut n = token & 15;
        if n == 15 {
            n = get_len(src, &mut ip)?;
        }
        n += MIN_MATCH;
        if d == 0 || d > op || n > dst.len() - op {
            return None;
        }
        let end = op + n;
        let mut m = op - d;
        if d >= 16 && end + 16 <= dst.len() {
            // 16 bytes at a time, past the end when n is not a multiple
            while op < end {
                let x: [u8; 16] = dst[m..m + 16].try_into().unwrap();
                dst[op..op + 16].copy_from_slice(&x);
                m += 16;
                op += 16;
            }
        } else if d >= n {
            dst.copy_within(m..m + n, op);
        } else {
            while op < end {
                dst[op] = dst[m];
                m += 1;
                op += 1;
            }
        }
        op = end;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Random bytes, runs, and copies from up to 70000 bytes back (made by the same loop in C for the sums below).
    fn mixed(size: usize) -> Vec<u8> {
        let mut x = 88172645463325252u64;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut s: Vec<u8> = Vec::new();
        while s.len() < 300000 {
            let r = next();
            let len = ((r >> 8) % 300) as usize;
            match r & 3 {
                0 => s.extend((0..len).map(|_| (next() >> 32) as u8)),
                1 => s.extend((0..len).map(|_| (r >> 40) as u8)),
                _ => {
                    let d = ((r >> 20) % if s.len() < 70000 { s.len() as u64 + 1 } else { 70000 }) as usize + 1;
                    for i in 0..len {
                        s.push(if d <= s.len() { s[s.len() - d] } else { i as u8 });
                    }
                }
            }
        }
        s.truncate(size);
        s
    }

    fn pack(src: &[u8]) -> Vec<u8> {
        let mut out = vec![0; bound(src.len())];
        let n = compress(src, &mut out, &mut Box::new([7; 1 << HASH_LOG]));
        out.truncate(n);
        out
    }

    /// The lengths and FNV-1a sums of what LZ4_compress_fast(.., 2) of samtools 1.25's lz4.c makes of the same bytes.
    #[test]
    fn packs_as_lz4_does() {
        for (size, len, sum) in [
            (65547, 18985, 0x6e106ab9e7c5503f_u64),
            (65600, 18985, 0xb706cd1e73691566),
            (100001, 28952, 0xf97a2fbaae8de85a),
            (262144, 86733, 0x9b22a1fec4261b39),
            (300000, 100187, 0x66704c85ac5b9e45),
        ] {
            let p = pack(&mixed(size));
            let fnv = p.iter().fold(14695981039346656037u64, |h, &b| (h ^ b as u64).wrapping_mul(1099511628211));
            assert_eq!((p.len(), fnv), (len, sum), "{size}");
        }
    }

    /// Every length unpacks to what was packed, and a block cut short or changed gives None or other bytes, no panic.
    #[test]
    fn unpacks_what_it_packed() {
        let all = mixed(300000);
        let runs = [vec![b'a'; 70000], b"ab".repeat(900), b"abcdefghijklmnopq".repeat(70)];
        let cuts = (0..600).map(|n| &all[1000..1000 + n]).chain((0..40).map(|i| &all[i * 7000..i * 7000 + i * 501]));
        for src in cuts.chain(runs.iter().map(|r| &r[..])).chain([&all[..]]) {
            let p = pack(src);
            let mut back = vec![1; src.len()];
            assert_eq!(decompress(&p, &mut back), Some(()), "{}", src.len());
            assert!(back == src, "{}", src.len());
        }
        let src = &all[..2000];
        let p = pack(src);
        let mut back = vec![0; src.len()];
        for n in 0..p.len() {
            assert_eq!(decompress(&p[..n], &mut back), None, "{n}");
            let mut bad = p.clone();
            bad[n] ^= 0x5a;
            let _ = decompress(&bad, &mut back);
        }
        assert_eq!(decompress(&p, &mut vec![0; src.len() + 1]), None);
        assert_eq!(decompress(&p, &mut vec![0; src.len() - 1]), None);
    }

    fn rec(i: usize, len: usize) -> Record {
        let k = i as i64;
        Record {
            tid: i as i32 - 1,
            pos: k << 33,
            bin: i as u16 ^ 0x1234,
            qual: i as u8,
            l_qname: i as u16,
            l_extranul: i as u8 & 3,
            flag: !(i as u16),
            n_cigar: i as u32 * 70001,
            l_qseq: i as i32 * 3,
            mtid: -(i as i32),
            mpos: -(k << 34),
            isize: k << 35,
            data: mixed(len),
        }
    }

    /// Records come back in order with every field, also when reading begins before writing ends; one larger than a
    /// block too. The file has no name from the start.
    #[test]
    fn records_come_back_in_order() {
        let d = std::env::temp_dir().join(format!("samtools-rs-tmpfile-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let mut t = TmpFile::create(d.join("t").to_str().unwrap()).unwrap();
        assert_eq!(std::fs::read_dir(&d).unwrap().count(), 0);
        std::fs::remove_dir(&d).unwrap();
        let recs: Vec<Record> = (0..900).map(|i| rec(i, if i == 500 { 290000 } else { i * 3 })).collect();
        let mut b = Record::default();
        assert!(!t.pop(&mut b).unwrap());
        let (mut put, mut got) = (0, 0);
        // written in turns of 90 records, all but the last turn's read back after each
        while got < recs.len() {
            for r in &recs[put..(put + 90).min(recs.len())] {
                t.push(r).unwrap();
            }
            put = (put + 90).min(recs.len());
            while got < put && (put == recs.len() || got + 90 < put) {
                assert!(t.pop(&mut b).unwrap());
                let (x, y) = (&recs[got], &b);
                assert_eq!((x.tid, x.pos, x.bin, x.qual, x.l_qname, x.l_extranul), (y.tid, y.pos, y.bin, y.qual, y.l_qname, y.l_extranul));
                assert_eq!((x.flag, x.n_cigar, x.l_qseq, x.mtid, x.mpos, x.isize), (y.flag, y.n_cigar, y.l_qseq, y.mtid, y.mpos, y.isize));
                assert!(x.data == y.data, "{got}");
                got += 1;
            }
        }
        assert!(!t.pop(&mut b).unwrap());
        // read to its end, the file starts over
        assert_eq!((t.wpos, t.rpos, t.file.metadata().unwrap().len()), (0, 0, 0));
        t.push(&recs[500]).unwrap();
        t.push(&recs[1]).unwrap();
        assert!(t.wpos > 0);
        for i in [500, 1] {
            assert!(t.pop(&mut b).unwrap() && b.data == recs[i].data && b.pos == recs[i].pos);
        }
        assert!(!t.pop(&mut b).unwrap());
        assert_eq!((t.wpos, t.file.metadata().unwrap().len()), (0, 0));
    }

    #[test]
    fn a_name_taken_is_passed_over_and_a_failure_names_the_file() {
        let d = std::env::temp_dir().join(format!("samtools-rs-tmpname-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("t.1"), "kept").unwrap();
        assert!(TmpFile::create(d.join("t").to_str().unwrap()).is_ok());
        assert_eq!(std::fs::read(d.join("t.1")).unwrap(), b"kept");
        std::fs::remove_dir_all(&d).unwrap();
        let p = d.join("t");
        let p = p.to_str().unwrap();
        assert_eq!(TmpFile::create(p).err().unwrap(), format!("[tmp_file] Error: unable to create tmp file {p}.1."));
    }
}
