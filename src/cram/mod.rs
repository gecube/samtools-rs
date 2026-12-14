//! CRAM input (htslib 1.25's cram/ and htscodecs), decoded into the port's bam1_t records as sam_read1 does:
//! cram_io.c `cram_dopen` (file definition, SAM header, refs from @SQ), cram_decode.c `cram_first_slice`,
//! `cram_next_slice`, `cram_get_seq`, `cram_get_bam_seq` (single-threaded), cram_index.c `cram_seek_to_refpos`
//! (CRAM_OPT_RANGE, for sam_itr_querys over a .crai) and `cram_check_EOF`.

pub mod arith;
pub mod bz2;
pub mod codec;
pub mod fqzcomp;
pub mod index;
pub mod io;
pub mod md5;
pub mod rans;
pub mod refs;
pub mod slice;
pub mod tok3;

use crate::bam::{Header, ReadErr, Record};
use crate::hts::Src;
use io::{Block, COMPRESSION_HEADER, Container, Input, ReadCont, read_container};
use slice::{CompHdr, ContInfo, Ctx, Slice};

pub use slice::{ALL_FIELDS, SAM_AUX, SAM_CIGAR, SAM_FLAG, SAM_MAPQ, SAM_POS, SAM_QNAME, SAM_RNAME, SAM_RNEXT, SAM_SEQ};

/// cram_range: refid -2 none, -1 unmapped.
#[derive(Clone, Copy)]
struct Range {
    refid: i32,
    start: i64,
    end: i64,
}

/// A container being read: its header, compression header and slice counters.
struct Cont {
    c: Container,
    comp: Option<CompHdr>,
    curr_slice: i32,
    curr_slice_mt: i32,
    max_slice: i32,
    unsorted: bool,
}

pub struct CramReader {
    inp: Input,
    pub major: u8,
    pub minor: u8,
    /// The header as sam_hdr_read gives it (text rebuilt from the parsed header).
    hdr_text: Vec<u8>,
    ref_names: Vec<Vec<u8>>,
    ref_lens: Vec<i64>,
    rg_names: Vec<Vec<u8>>,
    refs: refs::Refs,
    prefix: Vec<u8>,
    required_fields: u32,
    pub decode_md: i32,
    first_container: u64,
    ctr: Option<Cont>,
    slice: Option<Slice>,
    range: Range,
    eof: i32,
    ooc: bool,
    empty_container: bool,
    unsorted: bool,
    index: Option<index::Crai>,
}

/// Peeks at a stream: is it CRAM (hts_detect_format's "CRAM" magic with a version byte)?
pub fn is_cram(head: &[u8]) -> bool {
    head.len() >= 6 && &head[..4] == b"CRAM" && head[4] >= 1 && head[4] <= 7 && head[5] <= 7
}

impl CramReader {
    /// cram_dopen for reading: file definition and SAM header; `path` names it for generated read names.
    pub fn open(src: Src, path: &str) -> Result<CramReader, ()> {
        let mut inp = Input::new(src);
        let mut def = [0u8; 26];
        if !inp.read_exact(&mut def) || &def[..4] != b"CRAM" {
            return Err(());
        }
        let (major, minor) = (def[4], def[5]);
        if major > 4 {
            eprintln!("[E::cram_read_file_def] CRAM version number mismatch. Expected 1.x, 2.x, 3.x or 4.x, got {major}.{minor}");
            return Err(());
        }
        if major == 1 || major == 4 {
            eprintln!("samtools: CRAM {major}.{minor} input is not supported by this port");
            return Err(());
        }
        let mut first_container = 26u64;
        let text = io::read_sam_header(&mut inp, major, minor, &mut first_container).ok_or(())?;
        // sam_hdr_add_lines into an empty header, then sam_hdr_dup: text rebuilt from the parsed lines.
        let mut h = Header { text, names: Vec::new(), lens: Vec::new(), hrecs: None };
        let parsed = if h.text.is_empty() { Ok(()) } else { h.fill_hrecs() };
        parsed?;
        let (hdr_text, ref_names, ref_lens, rg_names, m5, ur) = match &h.hrecs {
            Some(hr) => {
                let names: Vec<Vec<u8>> = hr.refs.iter().map(|r| r.name.clone()).collect();
                let lens: Vec<i64> = hr.refs.iter().map(|r| r.len).collect();
                let mut m5 = Vec::new();
                let mut ur = Vec::new();
                for n in &names {
                    let line = hr.find_type_id(b"SQ", Some(b"SN"), n);
                    m5.push(line.and_then(|l| hr.tag_value(l, b"M5")));
                    ur.push(line.and_then(|l| hr.tag_value(l, b"UR")));
                }
                (hr.rebuild_text(), names, lens, hr.rg_names(), m5, ur)
            }
            None => (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new()),
        };
        let prefix = path.rsplit('/').next().unwrap_or(path).as_bytes().to_vec();
        Ok(CramReader {
            inp,
            major,
            minor,
            hdr_text,
            refs: refs::Refs::new(ref_names.clone(), m5, ur),
            ref_names,
            ref_lens,
            rg_names,
            prefix,
            required_fields: ALL_FIELDS,
            decode_md: -1,
            first_container,
            ctr: None,
            slice: None,
            range: Range { refid: -2, start: 0, end: 0 },
            eof: 1,
            ooc: false,
            empty_container: false,
            unsorted: false,
            index: None,
        })
    }

    /// sam_hdr_read: the header with its targets.
    pub fn header(&self) -> Header {
        let mut lens: Vec<u32> = self.ref_lens.iter().map(|&l| if l < u32::MAX as i64 { l as u32 } else { u32::MAX }).collect();
        for &(i, l) in &self.refs.ln_fix {
            lens[i] = l as u32;
        }
        Header { text: self.hdr_text.clone(), names: self.ref_names.clone(), lens, hrecs: None }
    }

    /// CRAM_OPT_REFERENCE (hts_set_fai_filename, --reference, reference=): Err when it cannot be loaded.
    pub fn set_reference(&mut self, path: &str) -> Result<(), ()> {
        let r = self.refs.set_reference(path);
        self.sanitise_sq();
        r
    }

    /// sanitise_SQ_lines: an @SQ LN that disagrees with the loaded reference takes the reference's length.
    fn sanitise_sq(&mut self) {
        for i in 0..self.ref_names.len() {
            let l = self.refs.length(i as i32);
            if l != 0 && l != self.ref_lens[i] {
                eprintln!(
                    "[W::sanitise_SQ_lines] Header @SQ length mismatch for ref {}, {} vs {}",
                    String::from_utf8_lossy(&self.ref_names[i]),
                    self.ref_lens[i],
                    l as i32
                );
                self.ref_lens[i] = l;
                self.refs.ln_fix.push((i, l));
            }
        }
    }

    /// CRAM_OPT_REQUIRED_FIELDS
    pub fn set_required_fields(&mut self, rf: u32) {
        self.required_fields = rf;
        if self.range.refid != -2 {
            self.required_fields |= SAM_POS;
        }
    }

    pub fn eof(&self) -> i32 {
        self.eof
    }

    fn read_cont(&mut self) -> Option<Cont> {
        match read_container(&mut self.inp, self.major, self.minor, &mut self.empty_container, &mut self.eof) {
            ReadCont::Ok(c) => {
                let n = c.landmarks.len() as i32;
                Some(Cont { c, comp: None, curr_slice: 0, curr_slice_mt: 0, max_slice: n, unsorted: false })
            }
            _ => None,
        }
    }

    /// Reads and decodes a container's compression header block.
    fn read_comp(&mut self, c: &mut Cont) -> bool {
        let Some(mut b) = Block::read(&mut self.inp, self.major) else { return false };
        if b.content_type != COMPRESSION_HEADER {
            return false;
        }
        match slice::decode_comp_hdr(&mut b, self.major) {
            Some(h) => {
                c.comp = Some(h);
                true
            }
            None => false,
        }
    }

    /// cram_first_slice
    fn first_slice(&mut self) -> Option<Cont> {
        let mut c = loop {
            let c = self.read_cont()?;
            if c.c.length != 0 {
                break c;
            }
        };
        if self.range.refid != -2 {
            while c.c.ref_seq_id != -2
                && (c.c.ref_seq_id < self.range.refid
                    || (self.range.refid >= 0 && c.c.ref_seq_id == self.range.refid && c.c.ref_seq_start + c.c.ref_seq_span - 1 < self.range.start))
            {
                self.ooc = false;
                if !self.inp.skip(c.c.length as i64) {
                    return None;
                }
                c = loop {
                    let c = self.read_cont()?;
                    if c.c.length != 0 {
                        break c;
                    }
                };
            }
            if c.c.ref_seq_id != -2 && c.c.ref_seq_id != self.range.refid {
                self.eof = 1;
                return None;
            }
        }
        if !self.read_comp(&mut c) {
            return None;
        }
        Some(c)
    }

    /// cram_next_slice (no thread pool): Ok(true) with self.slice set, Ok(false) at the end, Err on failure.
    fn next_slice(&mut self) -> Result<bool, ()> {
        if self.ctr.is_none() {
            match self.first_slice() {
                Some(c) => self.ctr = Some(c),
                None => return Ok(false),
            }
        }
        self.slice = None;
        if let Some(c) = &self.ctr
            && c.curr_slice == c.max_slice
        {
            self.ctr = None;
        }
        loop {
            if self.ooc {
                break;
            }
            let need_new = match &self.ctr {
                None => true,
                Some(c) => c.curr_slice_mt == c.max_slice,
            };
            if need_new {
                let mut c = loop {
                    match self.read_cont() {
                        Some(c) if c.c.length != 0 => break c,
                        Some(_) => continue,
                        None => {
                            return Ok(false);
                        }
                    }
                };
                if self.range.refid != -2 && c.c.ref_seq_id != -2 {
                    if c.c.ref_seq_id != self.range.refid {
                        self.ctr = None;
                        self.ooc = true;
                        break;
                    }
                    if self.range.refid != -1 && c.c.ref_seq_start > self.range.end {
                        self.ctr = None;
                        self.ooc = true;
                        break;
                    }
                    if self.range.refid != -1 && c.c.ref_seq_start + c.c.ref_seq_span - 1 < self.range.start {
                        let skip = c.c.length as i64;
                        self.ctr = None;
                        self.ooc = false;
                        if !self.inp.skip(skip) {
                            return Err(());
                        }
                        continue;
                    }
                }
                if !self.read_comp(&mut c) {
                    return Err(());
                }
                self.ctr = Some(c);
            }
            if self.ctr.as_ref().unwrap().c.num_records == 0 {
                self.ctr = None;
                continue;
            }
            let mut s = slice::read_slice(&mut self.inp, self.major, self.decode_md).ok_or(())?;
            let c = self.ctr.as_mut().unwrap();
            c.curr_slice_mt += 1;
            s.slice_num = c.curr_slice_mt;
            s.curr_rec = 0;
            s.max_rec = s.hdr.num_records.max(0) as usize;
            if self.range.refid != -2 && s.hdr.ref_seq_id != -2 {
                if s.hdr.ref_seq_id != self.range.refid {
                    self.ooc = true;
                    break;
                }
                if self.range.refid != -1 && s.hdr.ref_seq_start > self.range.end {
                    self.ooc = true;
                    break;
                }
                if self.range.refid != -1 && s.hdr.ref_seq_start + s.hdr.ref_seq_span - 1 < self.range.start {
                    continue;
                }
            }
            // cram_decode_slice
            let c = self.ctr.as_mut().unwrap();
            let comp = c.comp.as_ref().unwrap();
            let mut ctx = Ctx {
                major: self.major,
                required_fields: self.required_fields,
                ref_lens: &self.ref_lens,
                ref_names: &self.ref_names,
                rg_names: &self.rg_names,
                refs: &mut self.refs,
                range_refid: self.range.refid,
                unsorted: &mut self.unsorted,
                ignore_md5: false,
            };
            let mut ci = ContInfo { comp, ref_seq_start: c.c.ref_seq_start, unsorted: &mut c.unsorted };
            if s.decode(&mut ctx, &mut ci).is_err() {
                eprintln!("[E::cram_next_slice] Failure to decode slice");
                return Err(());
            }
            c.curr_slice = s.slice_num;
            self.slice = Some(s);
            return Ok(true);
        }
        self.eof = 1;
        Ok(false)
    }

    /// cram_get_seq: the next record's index in the current slice.
    fn get_seq(&mut self) -> Result<Option<usize>, ()> {
        loop {
            let have = matches!(&self.slice, Some(s) if s.curr_rec < s.max_rec) && self.ctr.is_some();
            if !have {
                if !self.next_slice()? {
                    if self.slice.is_none() {
                        self.eof = 1;
                    }
                    return Ok(None);
                }
                continue;
            }
            let r = self.range;
            let s = self.slice.as_mut().unwrap();
            if r.refid != -2 {
                let cr = &s.crecs[s.curr_rec];
                if r.refid == -1 && cr.ref_id != -1 {
                    s.curr_rec += 1;
                    continue;
                }
                if cr.ref_id < r.refid && cr.ref_id != -1 {
                    s.curr_rec += 1;
                    continue;
                }
                if cr.ref_id != r.refid {
                    self.eof = 1;
                    self.slice = None;
                    return Ok(None);
                }
                if r.refid != -1 && cr.apos > r.end {
                    self.eof = 1;
                    self.slice = None;
                    return Ok(None);
                }
                if r.refid != -1 && cr.aend < r.start {
                    s.curr_rec += 1;
                    continue;
                }
            }
            s.curr_rec += 1;
            return Ok(Some(s.curr_rec - 1));
        }
    }

    /// sam_read1 on a CRAM: Ok(true) a record, Ok(false) EOF, Err on failure (htslib's -2).
    pub fn read(&mut self, b: &mut Record) -> Result<bool, ReadErr> {
        match self.get_seq() {
            Ok(Some(i)) => {
                let s = self.slice.as_mut().unwrap();
                if s.to_bam(i, self.required_fields, &self.prefix, &self.rg_names, b).is_err() {
                    return if self.eof != 0 { Ok(false) } else { Err(ReadErr::Invalid) };
                }
                Ok(true)
            }
            Ok(None) => {
                if self.eof != 0 {
                    Ok(false)
                } else {
                    Err(ReadErr::Invalid)
                }
            }
            Err(()) => {
                if self.eof != 0 {
                    Ok(false)
                } else {
                    Err(ReadErr::Invalid)
                }
            }
        }
    }

    /// cram_index_load (sam_index_load): the .crai beside the file, or the one named.
    pub fn load_index(&mut self, fn_cram: &str, fn_idx: Option<&str>) -> bool {
        if self.index.is_some() {
            return true;
        }
        let p = match fn_idx {
            Some(p) => p.to_string(),
            None => format!("{fn_cram}.crai"),
        };
        if std::fs::metadata(&p).is_err() {
            eprintln!("[E::cram_index_load] Could not retrieve index file for '{fn_cram}'");
            return false;
        }
        match index::Crai::load(&p, self.ref_names.len()) {
            Some(c) => {
                self.index = Some(c);
                true
            }
            None => false,
        }
    }

    /// cram_itr_query's CRAM_OPT_RANGE (cram_seek_to_refpos): Ok(true) to read the range, Ok(false) when it is
    /// empty (the iterator finished), Err on a seek failure.
    pub fn set_range(&mut self, tid: i32, beg: i64, end: i64) -> Result<bool, ()> {
        let r = Range { refid: tid, start: beg + 1, end };
        let ret = self.seek_to_refpos(r);
        if self.range.refid != -2 {
            self.required_fields |= SAM_POS;
        }
        ret
    }

    fn seek_to_refpos(&mut self, r: Range) -> Result<bool, ()> {
        if r.refid == -5 {
            self.range = r;
            return Ok(false);
        }
        let e = self.index.as_ref().and_then(|ix| ix.query(r.refid, r.start));
        let Some(e) = e else {
            self.range = r;
            return Ok(false);
        };
        self.ooc = false;
        if !self.inp.seek(e.offset as u64) {
            self.range = r;
            return Err(());
        }
        self.range = r;
        if r.refid == -2 {
            self.range.refid = -1;
            self.range.start = 0;
        } else if r.refid == -3 || r.refid == -4 {
            self.range.refid = -2;
        }
        if self.ctr.is_some() {
            self.ctr = None;
            self.slice = None;
            self.ooc = false;
            self.eof = 0;
        }
        Ok(true)
    }

    /// cram_check_EOF: 1 present, 0 absent, 2 not seekable, 3 no EOF block in this version, <0 error.
    pub fn check_eof(&mut self) -> i32 {
        const T21: [u8; 30] = [
            0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x01,
            0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
        ];
        const T3: [u8; 38] = [
            0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x05, 0xbd,
            0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
        ];
        let t: &[u8] = if self.major < 2 || (self.major == 2 && self.minor == 0) {
            return 3;
        } else if self.major == 2 && self.minor == 1 {
            &T21
        } else {
            &T3
        };
        match self.inp.tail(t.len()) {
            Ok(mut b) => {
                b[8] &= 0x0f;
                (b == t) as i32
            }
            Err(e) => e,
        }
    }

    /// cram_index_build: the .crai's bytes (gzip), or the error code (-1 read, -2 unsorted, -4 write).
    pub fn build_index(&mut self) -> (Vec<u8>, i32) {
        let rf = SAM_RNAME | SAM_POS | SAM_CIGAR;
        self.set_required_fields(rf);
        let Some(mut gz) = index::GzWriter::new() else { return (Vec::new(), -4) };
        let mut ret = 0;
        let mut last_ref: i64 = -9;
        let mut last_start: i64 = -9;
        let mut cpos = self.inp.pos;
        'outer: loop {
            let Some(mut c) = self.read_cont() else { break };
            let hpos = self.inp.pos;
            let Some(mut b) = Block::read(&mut self.inp, self.major) else {
                ret = -1;
                break;
            };
            if b.content_type != COMPRESSION_HEADER {
                eprintln!("[E::cram_index_build] Expected a compression header block at pos {hpos}");
                ret = -1;
                break;
            }
            match slice::decode_comp_hdr(&mut b, self.major) {
                Some(h) => c.comp = Some(h),
                None => {
                    ret = -1;
                    break;
                }
            }
            if c.c.ref_seq_id as i64 == last_ref && c.c.ref_seq_start < last_start {
                eprintln!("[E::cram_index_build] CRAM file is not sorted by chromosome / position");
                ret = -2;
                break;
            }
            last_ref = c.c.ref_seq_id as i64;
            last_start = c.c.ref_seq_start;
            // cram_index_container
            for j in 0..c.c.landmarks.len() {
                let spos = self.inp.pos;
                let lm = c.c.landmarks[j];
                if spos as i64 - cpos as i64 - c.c.offset as i64 != lm as i64 {
                    eprintln!(
                        "[E::cram_index_container] CRAM slice offset {} does not match landmark {} in container header ({})",
                        spos as i64 - cpos as i64 - c.c.offset as i64,
                        j,
                        lm
                    );
                    ret = -1;
                    break 'outer;
                }
                let Some(mut s) = slice::read_slice(&mut self.inp, self.major, self.decode_md) else {
                    ret = -1;
                    break 'outer;
                };
                let sz = self.inp.pos - spos;
                if sz > i32::MAX as u64 {
                    eprintln!("[E::cram_index_slice] CRAM slice is too big ({sz} bytes)");
                    ret = -1;
                    break 'outer;
                }
                if s.hdr.ref_seq_id == -2 {
                    // cram_index_build_multiref: decode the slice for its records' references.
                    s.max_rec = s.hdr.num_records.max(0) as usize;
                    let comp = c.comp.as_ref().unwrap();
                    let mut ctx = Ctx {
                        major: self.major,
                        required_fields: self.required_fields,
                        ref_lens: &self.ref_lens,
                        ref_names: &self.ref_names,
                        rg_names: &self.rg_names,
                        refs: &mut self.refs,
                        range_refid: self.range.refid,
                        unsorted: &mut self.unsorted,
                        ignore_md5: false,
                    };
                    let mut ci = ContInfo { comp, ref_seq_start: c.c.ref_seq_start, unsorted: &mut c.unsorted };
                    if s.decode(&mut ctx, &mut ci).is_err() {
                        ret = -1;
                        break 'outer;
                    }
                    let mut rf_ref: i32 = -2;
                    let mut ref_start: i64 = 0;
                    let mut ref_end: i64 = i32::MIN as i64;
                    let mut lr: i32 = -9;
                    let mut lp: i32 = -9;
                    for cr in &s.crecs {
                        if cr.ref_id == lr && (cr.apos as i32) < lp {
                            eprintln!("[E::cram_index_build_multiref] CRAM file is not sorted by chromosome / position");
                            ret = -2;
                            break 'outer;
                        }
                        lr = cr.ref_id;
                        lp = cr.apos as i32;
                        if cr.ref_id == rf_ref {
                            if ref_end < cr.aend {
                                ref_end = cr.aend;
                            }
                            continue;
                        }
                        if rf_ref != -2 {
                            let line = format!("{}\t{}\t{}\t{}\t{}\t{}\n", rf_ref, ref_start, ref_end - ref_start + 1, cpos, lm, sz as i32);
                            if gz.write(line.as_bytes()).is_err() {
                                ret = -4;
                                break 'outer;
                            }
                        }
                        rf_ref = cr.ref_id;
                        ref_start = cr.apos;
                        ref_end = cr.aend;
                    }
                    if rf_ref != -2 {
                        let line = format!("{}\t{}\t{}\t{}\t{}\t{}\n", rf_ref, ref_start, ref_end - ref_start + 1, cpos, lm, sz as i32);
                        if gz.write(line.as_bytes()).is_err() {
                            ret = -4;
                            break 'outer;
                        }
                    }
                } else {
                    let line = format!(
                        "{}\t{}\t{}\t{}\t{}\t{}\n",
                        s.hdr.ref_seq_id, s.hdr.ref_seq_start, s.hdr.ref_seq_span, cpos, lm, sz as i32
                    );
                    if gz.write(line.as_bytes()).is_err() {
                        ret = -4;
                        break 'outer;
                    }
                }
            }
            let next_cpos = self.inp.pos;
            if next_cpos != hpos + c.c.length as u64 {
                eprintln!(
                    "[E::cram_index_build] Length {} in container header at offset {} does not match block lengths ({})",
                    c.c.length,
                    cpos,
                    next_cpos as i64 - hpos as i64
                );
                ret = -1;
                break;
            }
            cpos = next_cpos;
        }
        match gz.finish() {
            Ok(bytes) => (bytes, ret),
            Err(()) => (Vec::new(), if ret == 0 { -4 } else { ret }),
        }
    }

    #[allow(dead_code)]
    pub fn first_container(&self) -> u64 {
        self.first_container
    }
}
