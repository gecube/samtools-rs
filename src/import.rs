//! samtools import (bam_import.c) with htslib's FASTQ reader (sam.c fastq_parse1).

use std::collections::HashSet;

use crate::alnout::{AlnOut, OutOpts, ext_is_bam, global_longs, parse_out_fmt};
use crate::bam::{Header, Record, reg2bin};
use crate::getopt::{HasArg::*, getopt_long, lo};
use crate::posixre::Re;
use crate::samin::{Text, aux_parse, nt16};
use crate::textin::{Kind, open_detect, text_reader};

/// One FASTQ (or FASTA) input with htslib's fastq_state options.
pub struct FastqIn {
    lines: Option<Text>,
    kind: Kind,
    nprefix: u8,
    pub casava: bool,
    pub aux: bool,
    pub tags: Option<HashSet<u16>>,
    pub bc: [u8; 2],
    pub umi: Vec<[u8; 2]>,
    pub sra_names: bool,
    regex: Option<Re>,
    name: Vec<u8>,
    line: Vec<u8>,
    /// Buffers kept between records (comment, sequence, qualities, read name).
    comment: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    qn: Vec<u8>,
    /// FASTA: the '>' line read while looking for the end of the previous sequence.
    pending: Option<Vec<u8>>,
    fasta_eof: bool,
}

pub enum FqErr {
    Eof,
    Bad,
}

impl FastqIn {
    /// `threads`: the -@ pool, which decompresses a BGZF input as htslib's reader on the pool does.
    pub fn open(path: &str, threads: usize) -> std::io::Result<FastqIn> {
        let (kind, compressed, mut src) = open_detect(path)?;
        let lines = match kind {
            Kind::Fastq | Kind::Fasta | Kind::Empty | Kind::Other | Kind::Sam | Kind::Cram => {
                // A BGZF file goes through htslib's BGZF reader (libdeflate, blocks on the pool); plain gzip
                // through zlib's stream, as in hts_open.
                let h = src.peek(18)?;
                let bgzf = compressed && h.len() >= 18 && h[3] & 4 != 0 && &h[12..16] == b"BC\x02\x00";
                Some(if bgzf { Text::Bgzf(crate::hts::Bgzf::new(src, threads)) } else { Text::Lines(text_reader(src, compressed)?) })
            }
            Kind::Bam => None,
        };
        Ok(FastqIn {
            lines,
            kind,
            nprefix: if kind == Kind::Fasta { b'>' } else { b'@' },
            casava: false,
            aux: false,
            tags: None,
            bc: *b"BC",
            umi: Vec::new(),
            sra_names: false,
            regex: Re::new(b"^[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([^:#/]+)"),
            name: Vec::new(),
            line: Vec::new(),
            comment: Vec::new(),
            seq: Vec::new(),
            qual: Vec::new(),
            qn: Vec::new(),
            pending: None,
            fasta_eof: false,
        })
    }

    pub fn kind(&self) -> Kind {
        self.kind
    }

    pub fn set_aux(&mut self, list: Option<&[u8]>) {
        self.aux = true;
        if let Some(tag) = list
            && tag != b"1"
        {
            let set = self.tags.get_or_insert_with(HashSet::new);
            let mut i = 0;
            while i + 3 <= tag.len() + 1 {
                let c = |k: usize| tag.get(k).copied().unwrap_or(0);
                if c(i) == b',' || c(i + 1) == b',' || !(c(i + 2) == b',' || c(i + 2) == 0) {
                    hts_warn!("[W::fastq_state_set] Bad tag format '{}'; skipping option", String::from_utf8_lossy(&tag[i..(i + 3).min(tag.len())]));
                    break;
                }
                set.insert(c(i) as u16 * 256 + c(i + 1) as u16);
                i += 3;
            }
        }
    }

    pub fn set_umi(&mut self, list: &[u8]) {
        let bc: &[u8] = if list == b"1" { b"RX" } else { list };
        self.umi.clear();
        let mut p = 0;
        let mut err = false;
        while p < bc.len() && self.umi.len() < 5 {
            let c0 = bc[p];
            let c1 = bc.get(p + 1).copied().unwrap_or(0);
            if !c0.is_ascii_alphabetic() || !c1.is_ascii_alphanumeric() {
                err = true;
                break;
            }
            self.umi.push([c0, c1]);
            p += 2;
            if p < bc.len() && bc[p] != b',' {
                err = true;
                break;
            }
            if p < bc.len() {
                p += 1;
            }
        }
        if err {
            hts_warn!("[W::fastq_state_set] Bad UMI tag list '{}'", String::from_utf8_lossy(list));
        }
    }

    fn getline(&mut self) -> Result<bool, ()> {
        let lines = self.lines.as_mut().ok_or(())?;
        let mut l = std::mem::take(&mut self.line);
        let r = lines.getline(&mut l);
        self.line = l;
        r.map_err(|_| ())
    }

    /// fastq_parse1.
    pub fn read(&mut self, b: &mut Record) -> Result<(), FqErr> {
        if self.lines.is_none() || !matches!(self.kind, Kind::Fastq | Kind::Fasta | Kind::Empty) {
            return Err(FqErr::Bad);
        }
        let fasta = self.kind == Kind::Fasta;
        if fasta {
            if let Some(p) = self.pending.take() {
                self.name = p;
            } else {
                if self.fasta_eof {
                    return Err(FqErr::Eof);
                }
                match self.getline() {
                    Ok(true) => std::mem::swap(&mut self.name, &mut self.line),
                    Ok(false) => return Err(FqErr::Eof),
                    Err(()) => return Err(FqErr::Bad),
                }
            }
        } else {
            match self.getline() {
                Ok(true) => std::mem::swap(&mut self.name, &mut self.line),
                Ok(false) => return Err(FqErr::Eof),
                Err(()) => return Err(FqErr::Bad),
            }
        }
        if self.name.first() != Some(&self.nprefix) {
            return Err(FqErr::Bad);
        }
        let isspace = |c: u8| c == b' ' || (b'\t'..=b'\r').contains(&c);
        let mut name_start = 1usize;
        let mut i = 0usize;
        if self.sra_names
            && let Some(cp) = self.name.iter().position(|&c| c == b' ' || c == b'\t')
        {
            let mut cp = cp;
            while cp < self.name.len() && (self.name[cp] == b' ' || self.name[cp] == b'\t') {
                cp += 1;
            }
            cp -= 1;
            self.name[cp] = b'@';
            i = cp;
            name_start = cp + 1;
        }
        let l = self.name.len();
        while i < l && !isspace(self.name[i]) {
            i += 1;
        }
        let mut name_l = l;
        if i < l {
            name_l = i;
            i += 1;
        }
        while i < l && isspace(self.name[i]) {
            i += 1;
        }
        let mut comment = std::mem::take(&mut self.comment);
        comment.clear();
        comment.extend_from_slice(&self.name[i..]);
        // Sequence lines up to the '+' line (FASTA: up to the next '>' or EOF).
        let mut seq = std::mem::take(&mut self.seq);
        seq.clear();
        loop {
            match self.getline() {
                Ok(true) => {}
                Ok(false) => {
                    if !fasta {
                        return Err(FqErr::Bad);
                    }
                    self.fasta_eof = true;
                    break;
                }
                Err(()) => return Err(FqErr::Bad),
            }
            let c = self.line.first().copied().unwrap_or(0);
            if c == if fasta { b'>' } else { b'+' } {
                if fasta {
                    self.pending = Some(self.line.clone());
                }
                break;
            }
            seq.extend_from_slice(&self.line);
        }
        let mut q = std::mem::take(&mut self.qual);
        q.clear();
        if !fasta {
            let mut remainder = seq.len();
            loop {
                match self.getline() {
                    Ok(true) => {}
                    _ => return Err(FqErr::Bad),
                }
                if self.line.len() > remainder {
                    return Err(FqErr::Bad);
                }
                q.extend_from_slice(&self.line);
                remainder -= self.line.len();
                if remainder == 0 {
                    break;
                }
            }
            for x in q.iter_mut() {
                *x = x.wrapping_sub(b'!');
            }
        }
        let mut flag: u16 = 4;
        let pflag: u16 = 8 | 1;
        if name_l > 2 && self.name[name_l - 2] == b'/' && self.name[name_l - 1].is_ascii_digit() {
            match self.name[name_l - 1] {
                b'1' => flag |= 0x40 | pflag,
                b'2' => flag |= 0x80 | pflag,
                _ => flag |= 0x40 | 0x80 | pflag,
            }
            name_l -= 2;
        }
        let mut name = std::mem::take(&mut self.qn);
        name.clear();
        name.extend_from_slice(&self.name[name_start.min(name_l)..name_l]);
        let mut umi_seq: Vec<u8> = Vec::new();
        if !self.umi.is_empty()
            && let Some(re) = &self.regex
        {
            // Matched against the whole name buffer from its prefix character's next byte (x->name.s).
            let full: Vec<u8> = self.name[..name_l].to_vec();
            if let Some(m) = re.exec(&full, 2)
                && m[0].0 >= 0
                && m[1].0 >= 0
            {
                let (so, eo) = (m[1].0 as usize, m[1].1 as usize);
                let ulen = eo - so;
                if ulen > 255 {
                    hts_err!("[E::fastq_parse1] SAM read name is too long");
                    return Err(FqErr::Bad);
                }
                for &c in &full[so..eo] {
                    umi_seq.push(if c.is_ascii_alphabetic() { c } else { b'-' });
                }
                if ulen > 0 {
                    umi_seq.push(0);
                    let mut nl = so;
                    if nl > 0 && full[nl - 1] == b':' {
                        nl -= 1;
                    }
                    let mut nn = full[..nl].to_vec();
                    nn.extend_from_slice(&full[eo..]);
                    name.clear();
                    name.extend_from_slice(&nn[name_start.min(nn.len())..]);
                }
            }
        }
        // bam_set1
        if name.is_empty() {
            name.push(b'*');
        }
        let lqn = name.len();
        let qn = &name;
        if lqn > 254 {
            hts_err!("[E::bam_set1] Query name too long");
            return Err(FqErr::Bad);
        }
        let nuls = 4 - lqn % 4;
        let mut data = std::mem::take(&mut b.data);
        data.clear();
        data.reserve(lqn + nuls + seq.len().div_ceil(2) + seq.len() + 64);
        *b = Record { tid: -1, pos: -1, mtid: -1, mpos: -1, data, ..Default::default() };
        b.bin = reg2bin(-1, 0, 14, 5) as u16;
        b.flag = flag;
        b.l_extranul = (nuls - 1) as u8;
        b.l_qname = (lqn + nuls) as u16;
        b.data.extend_from_slice(qn);
        b.data.extend(std::iter::repeat_n(0u8, nuls));
        b.l_qseq = seq.len() as i32;
        let mut k = 0;
        while k + 1 < seq.len() {
            b.data.push((nt16(seq[k]) << 4) | nt16(seq[k + 1]));
            k += 2;
        }
        if k < seq.len() {
            b.data.push(nt16(seq[k]) << 4);
        }
        if fasta {
            b.data.extend(std::iter::repeat_n(0xffu8, seq.len()));
        } else {
            b.data.extend_from_slice(&q);
        }
        self.qn = name;
        self.qual = q;
        let mut ok = true;
        if !umi_seq.is_empty() {
            b.aux_append(self.umi[0], b'Z', &umi_seq);
        }
        // CASAVA comment: <read>:<is_filtered>:<control>:<barcode>
        let mut barcode_len = 0usize;
        let kc = &mut comment;
        if self.casava && kc.len() > 6 && (kc[1] | kc[3]) == b':' && kc[0].is_ascii_digit() {
            let (v, n) = crate::getopt::strtol(&kc[4..], 10);
            let endptr = 4 + n;
            if v >= 0 && n > 0 && kc.get(endptr) == Some(&b':') {
                match kc[0] {
                    b'1' => b.flag |= 0x40 | pflag,
                    b'2' => b.flag |= 0x80 | pflag,
                    _ => b.flag |= 0x40 | 0x80 | pflag,
                }
                if kc[2] == b'Y' {
                    b.flag |= 0x200;
                }
                if !kc.get(endptr + 1).is_some_and(|c| c.is_ascii_digit()) {
                    let bstart = endptr + 1;
                    let mut j = bstart;
                    while j < kc.len() && !isspace(kc[j]) {
                        j += 1;
                    }
                    let mut val: Vec<u8> = kc[bstart.min(kc.len())..j.min(kc.len())].to_vec();
                    val.push(0);
                    barcode_len = j + 1 - bstart;
                    if j < kc.len() {
                        kc[j] = 0;
                    }
                    b.aux_append(self.bc, b'Z', &val);
                }
            }
        }
        if self.aux {
            // aux_parse(&kc->s[barcode_len], kc->s + kc->l): a NUL written into the comment ends a Z value there.
            let st = barcode_len.min(kc.len());
            let tags = self.tags.clone();
            if aux_parse_c(&kc[st..], b, tags.as_ref()).is_err() {
                ok = false;
            }
        }
        self.seq = seq;
        self.comment = comment;
        if ok { Ok(()) } else { Err(FqErr::Bad) }
    }
}

/// aux_parse in lenient mode on a comment that may hold NULs (C string functions stop there).
fn aux_parse_c(s: &[u8], b: &mut Record, tags: Option<&HashSet<u16>>) -> Result<(), ()> {
    aux_parse(s, b, true, tags)
}

fn usage(exit: i32) -> i32 {
    crate::usage::print(&crate::usage::import(), exit == 0, exit)
}

const FQ_I1: usize = 0;
const FQ_I2: usize = 1;
const FQ_R0: usize = 2;
const FQ_R1: usize = 3;
const FQ_R2: usize = 4;
const FQ_SINGLE: usize = 5;

pub fn import_main(args: &[Vec<u8>]) -> i32 {
    let mut longs = global_longs(b'@' as i32, b'O' as i32);
    longs.extend([
        lo("no-PG", No, 9),
        lo("i1", Required, 1),
        lo("i2", Required, 2),
        lo("r1", Required, b'1' as i32),
        lo("r2", Required, b'2' as i32),
        lo("rg", Required, b'R' as i32),
        lo("rg-line", Required, b'r' as i32),
        lo("order", Required, 3),
        lo("barcode-tag", Required, 4),
        lo("quality-tag", Required, 5),
        lo("UMI-tag", Required, 6),
        lo("name2", No, b'N' as i32),
        lo("umi", No, b'U' as i32),
        lo("allow-empty", No, b'E' as i32),
    ]);
    let p = match getopt_long(args, "1:2:s:0:bhiT:r:R:o:O:u@:NUE", &longs) {
        Ok(p) => p,
        Err(_) => return usage(1),
    };
    let s = |a: &[u8]| String::from_utf8_lossy(a).into_owned();
    let mut fns: [Option<String>; 6] = Default::default();
    let mut fn_out = "-".to_string();
    let (mut idx_both, mut casava, mut umi, mut name2, mut allow_empty, mut no_pg) = (false, false, false, false, false, false);
    let mut barcode_seq = b"BC".to_vec();
    let mut barcode_qual = b"QT".to_vec();
    let mut umi_tag = b"RX".to_vec();
    let mut aux: Option<Vec<u8>> = None;
    let mut rg: Option<Vec<u8>> = None;
    let mut rg_acc: Vec<u8> = Vec::new();
    let mut rg_line: Option<Vec<u8>> = None;
    let mut order: Option<Vec<u8>> = None;
    let mut order_str = 0i64;
    let mut compress_level: i32 = -1;
    let mut out_fmt: Option<bool> = None;
    let mut oo = OutOpts::default();
    let mut nthreads = 0usize;
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        match c {
            c if c == b'b' as i32 => idx_both = true,
            c if c == b'0' as i32 => fns[FQ_R0] = Some(s(&a)),
            c if c == b'1' as i32 => fns[FQ_R1] = Some(s(&a)),
            c if c == b'2' as i32 => fns[FQ_R2] = Some(s(&a)),
            1 => fns[FQ_I1] = Some(s(&a)),
            2 => fns[FQ_I2] = Some(s(&a)),
            c if c == b's' as i32 => fns[FQ_SINGLE] = Some(s(&a)),
            c if c == b'o' as i32 => fn_out = s(&a),
            c if c == b'i' as i32 => casava = true,
            c if c == b'U' as i32 => umi = true,
            4 => barcode_seq = a,
            5 => barcode_qual = a,
            6 => umi_tag = a,
            c if c == b'T' as i32 => aux = Some(a),
            c if c == b'u' as i32 => compress_level = 0,
            c if c == b'R' as i32 => rg = Some(a),
            c if c == b'r' as i32 => {
                if a.first() != Some(&b'@') && rg_acc.is_empty() {
                    rg_acc.extend_from_slice(b"@RG");
                }
                if !rg_acc.is_empty() {
                    rg_acc.push(b'\t');
                }
                rg_acc.extend_from_slice(&a);
                rg_line = Some(rg_acc.clone());
            }
            c if c == b'N' as i32 => name2 = true,
            c if c == b'E' as i32 => allow_empty = true,
            9 => no_pg = true,
            3 => {
                if a.len() > 3 && a[2] == b':' {
                    order_str = crate::getopt::strtol(&a[3..], 10).0 as i32 as i64;
                }
                order = Some(a);
            }
            c if c == b'h' as i32 => return usage(0),
            c if c == b'@' as i32 => match crate::getopt::parse_int(&a) {
                Some(v) => nthreads = v.max(0) as usize,
                None => return usage(1),
            },
            c if c == b'O' as i32 => {
                if oo.output_fmt(&a).is_err() {
                    return usage(1);
                }
                match parse_out_fmt(&a) {
                    Some(f) => out_fmt = Some(f),
                    None if oo.fmt.as_deref() == Some(b"cram") => out_fmt = None,
                    None => {
                        eprintln!("samtools import: output format not supported by this port");
                        return 1;
                    }
                }
            }
            2004 if oo.output_fmt_option(&a).is_err() => return usage(1),
            // --reference: parse_sam_global_opt fails on it here (usage)
            2005 => return usage(1),
            2008 if !crate::hts::parse_verbosity(&a) => return usage(1),
            // the FASTQ inputs take no reference, and sam_read1 does not test their records against the filter
            2002 => match crate::alnout::input_fmt_option("import", &a, &mut None, &mut None) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => return usage(1),
                Err(crate::alnout::InOptErr::Unsupported) => return 1,
            },
            2004 | 2007 | 2008 => {}
            // --input-fmt too: '-' in SAM_OPT_GLOBAL_OPTIONS, getopt_long's '?'
            _ => return usage(1),
        }
    }
    let ops = &p.operands;
    if ops.len() == 1 {
        fns[FQ_SINGLE] = Some(s(&ops[0]));
    } else {
        for i in 0..2 {
            if ops.len() > i {
                fns[FQ_R1 + i] = Some(s(&ops[i]));
            }
        }
    }
    let mut inputs: Vec<(usize, FastqIn)> = Vec::new();
    let mut read_str = Vec::new();
    let mut index_str = Vec::new();
    let mut ret = 0;
    for (i, f) in fns.iter().enumerate() {
        let Some(f) = f else { continue };
        let mut fq = match FastqIn::open(f, nthreads) {
            Ok(x) => x,
            Err(e) => {
                eprintln!("{f}: {e}");
                return 1;
            }
        };
        if name2 {
            fq.sra_names = true;
        }
        if casava {
            fq.casava = true;
        }
        if umi {
            fq.set_umi(&umi_tag);
        }
        fq.bc = [barcode_seq.first().copied().unwrap_or(0), barcode_seq.get(1).copied().unwrap_or(0)];
        if let Some(a) = &aux {
            fq.set_aux(if a.first() == Some(&b'*') || a.is_empty() { None } else { Some(a) });
        }
        match i {
            FQ_I1 => {
                read_str.extend_from_slice(b" --i1 I1.fastq");
                index_str.extend_from_slice(b"i*");
            }
            FQ_I2 => {
                read_str.extend_from_slice(b" --i2 I2.fastq");
                index_str.extend_from_slice(b"i*");
            }
            FQ_R0 => read_str.extend_from_slice(b" -0 unpaired.fastq"),
            FQ_R1 => read_str.extend_from_slice(b" -1 R1.fastq"),
            FQ_R2 => read_str.extend_from_slice(b" -2 R2.fastq"),
            _ => read_str.extend_from_slice(b" -n -o paired.fastq"),
        }
        inputs.push((i, fq));
    }
    if inputs.is_empty() {
        return usage(0);
    }
    if casava {
        read_str.extend_from_slice(b" -i");
        if index_str.is_empty() {
            read_str.extend_from_slice(b" --index-format 'i*i*'");
        }
    }
    if umi {
        read_str.extend_from_slice(b" -U --UMI-tag ");
        read_str.extend_from_slice(&umi_tag);
    }
    if crate::alnout::output_is_input("import", &fn_out, fns.iter().flatten().map(String::as_str)) {
        return 1;
    }
    // out_mode "w" [+ level digit] + sam_open_mode(extension): only a .bam name (or -O bam) gives BAM.
    let ext = ext_is_bam(&fn_out);
    let bam = out_fmt.unwrap_or(ext == Some(true));
    let level = if compress_level >= 0 { Some(compress_level as u8) } else { None };
    // CRAM: -O cram, else (no -O) a .cram name (sam_open_mode's "c")
    let cram = match oo.fmt.as_deref() {
        Some(f) => f == b"cram",
        None => crate::alnout::split_idx(&fn_out).0.to_ascii_lowercase().ends_with(".cram"),
    };
    let opened = if cram {
        AlnOut::open_cram(&fn_out, level, nthreads, &oo, None)
    } else {
        AlnOut::open_opts(&fn_out, bam, level, nthreads, &oo).map_err(|e| e.to_string())
    };
    let mut out = match opened {
        Ok(o) => o,
        // perror(fn_out); the failed CRAM open (its reference) leaves the exit status at 0
        Err(e) if e == "Invalid argument" && cram => {
            eprintln!("{fn_out}: {e}");
            return 0;
        }
        Err(e) => {
            eprintln!("{fn_out}: {e}");
            return 1;
        }
    };
    let mut text = Vec::new();
    if !read_str.is_empty() {
        let mut co = b"@CO\tReverse with: samtools fastq".to_vec();
        co.extend_from_slice(&read_str);
        if !index_str.is_empty() {
            co.extend_from_slice(b" --index-format=\"");
            co.extend_from_slice(&index_str);
            co.push(b'"');
        }
        co.push(b'\n');
        text = co;
    }
    let mut h = match crate::hrecs::sam_text_header(&text) {
        Ok(h) => h,
        Err(()) => return 1,
    };
    {
        let Ok(hr) = h.hrecs_mut() else { return 1 };
        if hr.vadd(*b"HD", &[], &[(b"VN", b"1.6"), (b"SO", b"unsorted"), (b"GO", b"query")]).is_err() {
            eprintln!("Could not set SO and GO in the header.");
            return 1;
        }
    }
    if !no_pg && h.add_pg_line(Some(&crate::arg_list())).is_err() {
        eprint!("Failed to add PG line to the header");
        return 1;
    }
    let mut rg_full: Vec<u8> = Vec::new();
    if let Some(l) = &rg_line {
        if l.first() != Some(&b'@') {
            rg_full.extend_from_slice(b"@RG\t");
        }
        rg_full.extend_from_slice(l);
    } else if let Some(r) = &rg {
        rg_full.extend_from_slice(b"@RG\tID:");
        rg_full.extend_from_slice(r);
    }
    let mut rg_id: Option<Vec<u8>> = rg.clone();
    if !rg_full.is_empty() {
        // sam_hdr_add_lines: the text with "\t" escapes as given (no unescaping) and one line.
        let mut line = rg_full.clone();
        line.push(b'\n');
        // Failures here leave `ret` at 0 in the C code: nothing written, exit status 0.
        if add_header_lines(&mut h, &line).is_err() {
            let _ = out.close();
            return 0;
        }
        let Some(pos) = find(&rg_full, b"\tID:") else {
            eprintln!("\"-r RG-LINE\" option contained no ID field");
            let _ = out.close();
            return 0;
        };
        let st = pos + 4;
        let mut e = st;
        while e < rg_full.len() && rg_full[e] != b'\t' {
            e += 1;
        }
        rg_id = Some(rg_full[st..e].to_vec());
    }
    if out.header(&h).is_err() {
        return close_fail(out);
    }
    let n = inputs.len();
    let ids: Vec<usize> = inputs.iter().map(|(i, _)| *i).collect();
    let mut read_num: u64 = 0;
    let mut b = Record::default();
    let mut res: i32;
    let mut eof = 0usize;
    loop {
        let mut idx_seq: Vec<u8> = Vec::new();
        let mut idx_qual: Vec<u8> = Vec::new();
        res = 0;
        for i in 0..n {
            let id = ids[i];
            let r = inputs[i].1.read(&mut b);
            match r {
                Ok(()) => {}
                Err(e) => {
                    let mut code = match e {
                        FqErr::Eof => -1,
                        FqErr::Bad => -2,
                    };
                    if allow_empty && inputs[i].1.kind() == Kind::Empty {
                        code = -1;
                    }
                    if inputs[i].1.kind() == Kind::Empty && code == -1 && !allow_empty {
                        // sam_read1 on an empty file is an error unless -E.
                        code = -2;
                    }
                    res = code;
                    if code == -1 {
                        eof += 1;
                        continue;
                    } else {
                        break;
                    }
                }
            }
            if id == FQ_I1 || id == FQ_I2 {
                append_index(&mut idx_seq, &mut idx_qual, &b);
                continue;
            }
            if !idx_seq.is_empty() && (idx_both || id == FQ_SINGLE || id == FQ_R0 || id == FQ_R1) {
                b.aux_append([barcode_seq[0], barcode_seq.get(1).copied().unwrap_or(0)], b'Z', &idx_seq);
                b.aux_append([barcode_qual[0], barcode_qual.get(1).copied().unwrap_or(0)], b'Z', &idx_qual);
            }
            match id {
                FQ_R1 => {
                    if b.flag & 0xc0 == 0 {
                        b.flag |= 0x40;
                    }
                    b.flag |= 1;
                    if i + 1 < n && ids[i + 1] == FQ_R2 {
                        b.flag |= 8;
                    }
                }
                FQ_R2 => {
                    b.flag |= 1 | 0x80;
                    if i > 0 && ids[i - 1] == FQ_R1 {
                        b.flag |= 8;
                    }
                }
                _ => {}
            }
            if let Some(r) = &rg_id {
                let mut v = r.clone();
                v.push(0);
                b.aux_append(*b"RG", b'Z', &v);
            }
            if let Some(ot) = &order {
                let tag = [ot[0], ot.get(1).copied().unwrap_or(0)];
                if order_str > 0 {
                    let v = format!("{:0width$}", read_num, width = order_str as usize);
                    read_num += 1;
                    if update_str(&mut b, tag, v.as_bytes()).is_err() {
                        ret = -1;
                        break;
                    }
                } else {
                    let v = read_num;
                    read_num += 1;
                    if update_int(&mut b, tag, v as i64).is_err() {
                        ret = -1;
                        break;
                    }
                    if read_num == u32::MAX as u64 {
                        eprintln!("Warning: --order tag has overflowed.  Consider using TAG:LENGTH instead");
                    }
                }
            }
            res = if out.write(&h, &b).is_ok() { 0 } else { -1 };
        }
        if res < 0 || ret != 0 {
            break;
        }
    }
    if ret == 0 {
        if res != -1 {
            eprintln!("samtools import: truncated file. Aborting");
            ret = res;
        } else if eof != n {
            eprintln!("samtools import: input files with differing number of records");
            ret = -1;
        }
    }
    if out.close().is_err() {
        ret = -1;
    }
    if ret != 0 { 1 } else { 0 }
}

fn close_fail(out: AlnOut) -> i32 {
    let _ = out.close();
    1
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    h.windows(n.len()).position(|w| w == n)
}

/// sam_hdr_add_lines for one header line given as text.
fn add_header_lines(h: &mut Header, line: &[u8]) -> Result<(), ()> {
    let hr = h.hrecs_mut()?;
    let mut text = hr.rebuild_text();
    text.extend_from_slice(line);
    let mut nh = crate::hrecs::sam_text_header(&text)?;
    std::mem::swap(h, &mut nh);
    Ok(())
}

fn append_index(s: &mut Vec<u8>, q: &mut Vec<u8>, b: &Record) {
    // The strings are NUL-terminated and joined with '-' (sequences) and ' ' (qualities).
    if !s.is_empty() {
        s.pop();
        s.push(b'-');
    }
    if !q.is_empty() {
        q.pop();
        q.push(b' ');
    }
    let so = b.seq_off();
    let qo = b.qual_off();
    for i in 0..b.l_qseq.max(0) as usize {
        let c = (b.data[so + (i >> 1)] >> ((!i & 1) << 2)) & 0xf;
        s.push(b"=ACMGRSVTWYHKDBN"[c as usize]);
        q.push(b.data[qo + i].wrapping_add(b'!'));
    }
    s.push(0);
    q.push(0);
}

fn update_str(b: &mut Record, tag: [u8; 2], v: &[u8]) -> Result<(), ()> {
    match b.aux_get(tag) {
        Ok(Some(s)) => {
            if b.data[s] != b'Z' {
                return Err(());
            }
            let e = b.data[s + 1..].iter().position(|&c| c == 0).map_or(b.data.len(), |x| s + 2 + x);
            let mut nv = v.to_vec();
            nv.push(0);
            b.data.splice(s + 1..e, nv);
            Ok(())
        }
        Ok(None) => {
            let mut nv = v.to_vec();
            nv.push(0);
            b.aux_append(tag, b'Z', &nv);
            Ok(())
        }
        Err(()) => Err(()),
    }
}

/// bam_aux_update_int: the smallest integer type that holds the value, replacing an integer tag in place.
fn update_int(b: &mut Record, tag: [u8; 2], v: i64) -> Result<(), ()> {
    let (ty, bytes): (u8, Vec<u8>) = if v < 0 {
        if v >= i8::MIN as i64 {
            (b'c', vec![v as i8 as u8])
        } else if v >= i16::MIN as i64 {
            (b's', (v as i16).to_le_bytes().to_vec())
        } else {
            (b'i', (v as i32).to_le_bytes().to_vec())
        }
    } else if v <= u8::MAX as i64 {
        (b'C', vec![v as u8])
    } else if v <= u16::MAX as i64 {
        (b'S', (v as u16).to_le_bytes().to_vec())
    } else {
        (b'I', (v as u32).to_le_bytes().to_vec())
    };
    match b.aux_get(tag) {
        Ok(Some(s)) => {
            let e = crate::bam::skip_aux(&b.data, s, b.data.len()).ok_or(())?;
            let mut nv = vec![ty];
            nv.extend_from_slice(&bytes);
            b.data.splice(s..e, nv);
            Ok(())
        }
        Ok(None) => {
            b.aux_append(tag, ty, &bytes);
            Ok(())
        }
        Err(()) => Err(()),
    }
}
