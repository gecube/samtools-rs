//! samtools fastq / fasta (bam_fastq.c) with htslib's FASTQ writer (sam.c fastq_format1).

use std::cell::Cell;
use std::collections::HashSet;
use std::io::Write;

use crate::bam::{Header, Record};
use crate::getopt::{HasArg::*, getopt_long, lo, longopt};
use crate::out::{BgzfOut, open_out};
use crate::samin::AlnIn;

const SEQ_NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
const SEQ_NT16_COMP: &[u8; 16] = b"!TGKCYSBAWRDMHVN";

thread_local! {
    /// A tag was looked for in a record that does not have it: bam_aux_get leaves ENOENT in errno then.
    static NO_TAG: Cell<bool> = const { Cell::new(false) };
}

/// bam_aux_get, with a note of a tag that is not there (see NO_TAG).
fn find_tag(b: &Record, tag: [u8; 2]) -> Option<usize> {
    let s = b.aux_find(tag);
    if s.is_none() {
        NO_TAG.set(true);
    }
    s
}

/// The errno samtools has when its main loop ends early: ERANGE (`range`), or ENOENT, or none.
fn left_errno(range: bool) -> i32 {
    if range {
        34
    } else if cfg!(target_os = "macos") || NO_TAG.get() {
        2
    } else {
        0
    }
}

/// One output file and htslib's FASTQ state for it.
pub struct FqOut {
    sink: Sink,
    pub nprefix: u8,
    pub rnum: bool,
    pub casava: bool,
    pub bc: [u8; 2],
    pub umi: Vec<[u8; 2]>,
    pub aux: bool,
    pub tags: Option<HashSet<u16>>,
    line: Vec<u8>,
}

enum Sink {
    Plain(Box<dyn Write + Send>),
    Bgzf(BgzfOut),
}

impl FqOut {
    pub fn open(path: &str, nprefix: u8, level: Option<u8>, threads: usize) -> std::io::Result<FqOut> {
        let w = open_out(Some(path))?;
        let sink = match level {
            Some(l) => Sink::Bgzf(BgzfOut::new(w, Some(l), threads)),
            None => Sink::Plain(w),
        };
        Ok(FqOut { sink, nprefix, rnum: false, casava: false, bc: *b"BC", umi: Vec::new(), aux: false, tags: None, line: Vec::new() })
    }

    /// FASTQ_OPT_AUX: None (or "1") for every tag, else a comma-separated list.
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

    /// FASTQ_OPT_UMI: up to five two-letter tags.
    pub fn set_umi(&mut self, list: Option<&[u8]>) {
        let bc: &[u8] = match list {
            None => b"RX",
            Some(b"1") => b"RX",
            Some(l) => l,
        };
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
            if p < bc.len() && bc[p] == b',' {
                p += 1;
            }
        }
        if err {
            hts_warn!("[W::fastq_state_set] Bad UMI tag list '{}'", String::from_utf8_lossy(bc));
        }
    }

    pub fn write(&mut self, b: &Record) -> Result<(), ()> {
        let mut s = std::mem::take(&mut self.line);
        s.clear();
        let r = self.format1(b, &mut s);
        let w = if r.is_ok() {
            match &mut self.sink {
                Sink::Plain(w) => w.write_all(&s).map_err(|_| ()),
                Sink::Bgzf(z) => z.write_all(&s).map_err(|_| ()),
            }
        } else {
            Err(())
        };
        self.line = s;
        w
    }

    pub fn close(self) -> Result<(), ()> {
        match self.sink {
            Sink::Plain(mut w) => w.flush().map_err(|_| ()),
            Sink::Bgzf(z) => z.finish().map_err(|_| ()),
        }
    }

    /// fastq_format1.
    fn format1(&self, b: &Record, s: &mut Vec<u8>) -> Result<(), ()> {
        let flag = b.flag;
        let len = b.l_qseq.max(0) as usize;
        s.push(self.nprefix);
        s.extend_from_slice(b.qname());
        if !self.umi.is_empty() {
            let mut l = s.len();
            // str->s[str->l] is the NUL kputs leaves after the name.
            let at = |s: &Vec<u8>, i: usize| if i < s.len() { s[i] } else { 0 };
            while l > 0 && at(s, l) != b':' && at(s, l) != b'#' {
                l -= 1;
            }
            let mut plex = Vec::new();
            if at(s, l) == b'#' && s.len() - l < 255 {
                plex.extend_from_slice(&s[l..]);
                s.truncate(l);
            }
            let mut bc = None;
            for t in &self.umi {
                bc = find_tag(b, *t);
                if bc.is_some() {
                    break;
                }
            }
            if let Some(o) = bc
                && b.data[o] == b'Z'
            {
                s.push(b':');
                let mut i = o + 1;
                while i < b.data.len() && b.data[i] != 0 {
                    let c = b.data[i];
                    s.push(if c.is_ascii_alphabetic() { c.to_ascii_uppercase() } else { b'+' });
                    i += 1;
                }
            }
            s.extend_from_slice(&plex);
        }
        if self.rnum && flag & 1 != 0 {
            match flag & 0xc0 {
                0x40 => s.extend_from_slice(b"/1"),
                0x80 => s.extend_from_slice(b"/2"),
                _ => {}
            }
        }
        if self.casava {
            let rnum = if flag & 0x40 != 0 {
                1
            } else if flag & 0x80 != 0 {
                2
            } else {
                0
            };
            let filtered = if flag & 0x200 != 0 { b'Y' } else { b'N' };
            let bc = find_tag(b, self.bc);
            s.extend_from_slice(format!(" {rnum}:{}:0:", filtered as char).as_bytes());
            match bc {
                Some(o) => {
                    // "%s" of bc+1: the bytes after the type up to a NUL.
                    let mut i = o + 1;
                    while i < b.data.len() && b.data[i] != 0 {
                        s.push(b.data[i]);
                        i += 1;
                    }
                    let vlen = i - (o + 1);
                    let first = b.data.get(o + 1).copied().unwrap_or(0);
                    if b.data[o] != b'Z' || !first.is_ascii_alphabetic() {
                        hts_warn!("[W::fastq_format1] BC tag starts with non-sequence base; using '0'");
                        // str->l -= strlen(bc) - 2 (strlen from the type byte), then the last byte becomes '0'; an
                        // empty value makes that "+= 1", taking in the NUL ksprintf left.
                        let strlen_bc = 1 + vlen;
                        if strlen_bc >= 2 {
                            let l = s.len() - (strlen_bc - 2);
                            s.truncate(l);
                        } else {
                            s.push(0);
                        }
                        if let Some(last) = s.last_mut() {
                            *last = b'0';
                        }
                    } else {
                        let l = vlen;
                        let st = s.len() - l;
                        for c in &mut s[st..] {
                            if !c.is_ascii_alphabetic() {
                                *c = b'+';
                            } else if c.is_ascii_lowercase() {
                                *c = c.to_ascii_uppercase();
                            }
                        }
                    }
                }
                None => s.push(b'0'),
            }
        }
        if self.aux {
            let end = b.data.len();
            let mut k = b.aux_off();
            while end >= k + 4 {
                let tt = b.data[k] as u16 * 256 + b.data[k + 1] as u16;
                if self.tags.as_ref().is_none_or(|t| t.contains(&tt)) {
                    s.push(b'\t');
                    k = crate::samfmt::format_aux1(&b.data, k, end, s).ok_or(())?;
                } else {
                    match crate::bam::skip_aux(&b.data, k + 2, end) {
                        Some(x) => k = x,
                        None => break,
                    }
                }
            }
        }
        s.push(b'\n');
        let seq = &b.data[b.seq_off()..];
        let base = |i: usize| (seq[i >> 1] >> ((!i & 1) << 2)) & 0xf;
        if flag & 0x10 != 0 {
            for i in (0..len).rev() {
                s.push(SEQ_NT16_COMP[base(i) as usize]);
            }
        } else {
            for i in 0..len {
                s.push(SEQ_NT16[base(i) as usize]);
            }
        }
        if self.nprefix == b'@' {
            s.extend_from_slice(b"\n+\n");
            let q = &b.data[b.qual_off()..b.qual_off() + len];
            if len > 0 && q[0] == 0xff || len == 0 && b.data.get(b.qual_off()) == Some(&0xff) && false {
                s.extend(std::iter::repeat_n(b'B', len));
            } else if flag & 0x10 != 0 {
                s.extend(q.iter().rev().map(|&x| x.wrapping_add(33)));
            } else {
                s.extend(q.iter().map(|&x| x.wrapping_add(33)));
            }
        }
        s.push(b'\n');
        Ok(())
    }
}

struct Opts {
    fnse: Option<String>,
    fnr: [Option<String>; 3],
    has12: bool,
    has12always: bool,
    use_oq: bool,
    copy_tags: bool,
    illumina_tag: bool,
    no_sc: bool,
    sc2aux: bool,
    flag_on: i32,
    flag_off: i32,
    flag_alloff: i32,
    flag_anyon: i32,
    fasta: bool,
    def_qual: i32,
    barcode_tag: Vec<u8>,
    quality_tag: Vec<u8>,
    index_file: [Option<String>; 2],
    index_format: Option<Vec<u8>>,
    extra_tags: Option<Vec<u8>>,
    compression_level: i32,
    filter_tag: Option<[u8; 2]>,
    filter_vals: Option<HashSet<Vec<u8>>>,
    scauxtag: Option<[u8; 2]>,
    umi: bool,
    umi_tag: Vec<u8>,
    nthreads: usize,
    fn_input: String,
    /// --reference / --input-fmt-option reference= (a CRAM input's reference)
    reference: Option<String>,
    /// --input-fmt-option filter=
    filter: Option<Vec<u8>>,
}

fn usage(cmd: &str) {
    eprint!("{}", crate::usage::fastq(cmd));
}

fn parse_long(a: &[u8], base: u32) -> Option<i64> {
    let (v, n) = crate::getopt::strtol(a, base);
    if n == 0 || n != a.len() {
        return None;
    }
    Some(v)
}

fn parse_opts(args: &[Vec<u8>]) -> Result<Opts, i32> {
    let cmd = String::from_utf8_lossy(&args[0]).into_owned();
    let mut o = Opts {
        fnse: None,
        fnr: [None, None, None],
        has12: true,
        has12always: false,
        use_oq: false,
        copy_tags: false,
        illumina_tag: false,
        no_sc: false,
        sc2aux: true,
        flag_on: 0,
        flag_off: 0x900,
        flag_alloff: 0,
        flag_anyon: 0,
        fasta: cmd.eq_ignore_ascii_case("fasta"),
        def_qual: 1,
        barcode_tag: b"BC".to_vec(),
        quality_tag: b"QT".to_vec(),
        index_file: [None, None],
        index_format: None,
        extra_tags: None,
        compression_level: 1,
        filter_tag: None,
        filter_vals: None,
        scauxtag: None,
        umi: false,
        umi_tag: b"OX,RX".to_vec(),
        nthreads: 0,
        fn_input: "-".into(),
        reference: None,
        filter: None,
    };
    let mut longs = crate::alnout::global_longs(b'@' as i32, 2003);
    longs.extend([
        lo("require-flags", Required, b'f' as i32),
        lo("excl-flags", Required, b'F' as i32),
        lo("exclude-flags", Required, b'F' as i32),
        lo("rf", Required, longopt(b'g')),
        lo("incl-flags", Required, longopt(b'g')),
        lo("include-flags", Required, longopt(b'g')),
        lo("i1", Required, 1),
        lo("I1", Required, 1),
        lo("i2", Required, 2),
        lo("I2", Required, 2),
        lo("if", Required, 3),
        lo("IF", Required, 3),
        lo("index-format", Required, 3),
        lo("barcode-tag", Required, b'b' as i32),
        lo("quality-tag", Required, b'q' as i32),
        lo("tag", Required, b'd' as i32),
        lo("tag-file", Required, b'D' as i32),
        lo("no-sc", No, 4),
        lo("no-sc-bkp", No, 5),
        lo("sc-aux", Required, 6),
        lo("UMI", No, b'U' as i32),
        lo("UMI-tag", Required, longopt(b'U')),
    ]);
    let p = match getopt_long(args, "0:1:2:o:f:F:G:niNOs:c:tT:v:@:d:D:U", &longs) {
        Ok(p) => p,
        Err(_) => {
            usage(&cmd);
            return Err(1);
        }
    };
    let s = |a: &[u8]| String::from_utf8_lossy(a).into_owned();
    for (c, a) in p.opts {
        let a = a.unwrap_or_default();
        match c {
            c if c == b'b' as i32 => o.barcode_tag = a,
            c if c == b'q' as i32 => o.quality_tag = a,
            1 => o.index_file[0] = Some(s(&a)),
            2 => o.index_file[1] = Some(s(&a)),
            3 => o.index_format = Some(a),
            c if c == b'0' as i32 => o.fnr[0] = Some(s(&a)),
            c if c == b'1' as i32 => o.fnr[1] = Some(s(&a)),
            c if c == b'2' as i32 => o.fnr[2] = Some(s(&a)),
            c if c == b'o' as i32 => {
                o.fnr[1] = Some(s(&a));
                o.fnr[2] = Some(s(&a));
            }
            c if c == b'f' as i32 || c == b'F' as i32 || c == b'G' as i32 || c == longopt(b'g') => {
                let Some(v) = parse_long(&a, 0) else {
                    eprintln!("samtools fastq: invalid -{} value \"{}\"", if c == b'F' as i32 { 'F' } else { 'f' }, s(&a));
                    return Err(1);
                };
                let v = v as i32;
                if c == b'f' as i32 {
                    o.flag_on |= v;
                } else if c == b'F' as i32 {
                    o.flag_off = v;
                } else if c == b'G' as i32 {
                    o.flag_alloff |= v;
                } else {
                    o.flag_anyon |= v;
                }
            }
            c if c == b'n' as i32 => o.has12 = false,
            c if c == b'N' as i32 => o.has12always = true,
            c if c == b'O' as i32 => o.use_oq = true,
            c if c == b's' as i32 => o.fnse = Some(s(&a)),
            c if c == b't' as i32 => o.copy_tags = true,
            c if c == b'i' as i32 => o.illumina_tag = true,
            c if c == b'U' as i32 => o.umi = true,
            c if c == longopt(b'U') => o.umi_tag = a,
            c if c == b'c' as i32 => {
                let v = crate::getopt::strtol(&a, 10).0 as i32;
                o.compression_level = v.clamp(0, 9);
            }
            c if c == b'T' as i32 => o.extra_tags = Some(a),
            c if c == b'v' as i32 => match parse_long(&a, 10).filter(|v| i32::try_from(*v).is_ok()) {
                Some(v) => o.def_qual = v as i32,
                None => {
                    eprintln!("samtools fastq: Invalid -v value: \"{}\"", s(&a));
                    return Err(1);
                }
            },
            c if c == b'd' as i32 || c == b'D' as i32 => {
                let bad = if c == b'd' as i32 { a.len() < 2 || (a.len() > 2 && a[2] != b':') } else { a.len() < 4 || (a[2] != b':' && a[2] != b';') };
                if bad {
                    eprintln!("samtools {}: Invalid \"tag:{}\" option: \"{}\"", if c == b'd' as i32 { "fastq" } else { "view" }, if c == b'd' as i32 { "value" } else { "file" }, s(&a));
                    return Err(1);
                }
                if let Some(t) = o.filter_tag
                    && t != [a[0], a[1]]
                {
                    eprintln!("samtools fastq: Different tag type specified to before");
                    return Err(1);
                }
                if a.len() >= 3 {
                    let vals = o.filter_vals.get_or_insert_with(HashSet::new);
                    if c == b'd' as i32 {
                        vals.insert(a[3..].to_vec());
                    } else {
                        let f = s(&a[3..]);
                        let Ok(data) = std::fs::read(&f) else {
                            eprintln!("samtools fastq: failed to open \"{f}\" for reading");
                            return Err(1);
                        };
                        for line in data.split(|&c| c == b'\n') {
                            let line = line.strip_suffix(b"\r").unwrap_or(line);
                            vals.insert(line.to_vec());
                        }
                        if data.ends_with(b"\n") {
                            // kfgetline yields no empty last line.
                            let _ = vals;
                        }
                    }
                }
                o.filter_tag = Some([a[0], a[1]]);
            }
            4 => o.no_sc = true,
            5 => o.sc2aux = false,
            6 => {
                if a.len() != 2 {
                    eprintln!("samtools {}: Invalid backup tag", if o.fasta { "fasta" } else { "fastq" });
                    return Err(1);
                }
                o.scauxtag = Some([a[0], a[1]]);
            }
            c if c == b'@' as i32 => match crate::getopt::parse_int(&a) {
                Some(v) => o.nthreads = v.max(0) as usize,
                None => {
                    usage(&cmd);
                    return Err(1);
                }
            },
            2002 => match crate::alnout::input_fmt_option(if o.fasta { "fasta" } else { "fastq" }, &a, &mut o.reference, &mut o.filter) {
                Ok(()) => {}
                Err(crate::alnout::InOptErr::Bad) => {
                    usage(&cmd);
                    return Err(1);
                }
                Err(crate::alnout::InOptErr::Unsupported) => return Err(1),
            },
            2005 => o.reference = Some(String::from_utf8_lossy(&a).into_owned()),
            2008 if !crate::hts::parse_verbosity(&a) => {
                usage(&cmd);
                return Err(1);
            }
            2007 | 2008 => {}
            // --input-fmt, --output-fmt and --output-fmt-option too: '-' in SAM_OPT_GLOBAL_OPTIONS, getopt_long's '?'
            _ => {
                usage(&cmd);
                return Err(1);
            }
        }
    }
    if o.fnr[1].is_some() || o.fnr[2].is_some() {
        o.has12 = false;
    }
    if o.has12always {
        o.has12 = true;
    }
    let n_index = o.index_format.as_ref().map_or(0, |f| f.iter().filter(|&&c| c == b'i').count());
    if n_index > 2 {
        eprintln!("Invalid index format: more than 2 indexes");
        usage(&cmd);
        return Err(1);
    }
    if o.index_file[1].is_some() && o.index_file[0].is_none() {
        eprintln!("Index one specified, but index two not given");
        usage(&cmd);
        return Err(1);
    }
    if o.illumina_tag && n_index == 0 {
        eprintln!("You must specify an index format (--index-format) with the Illumina Casava (-i) option");
        usage(&cmd);
        return Err(1);
    }
    if n_index == 0 && o.index_file[0].is_some() {
        eprintln!("index_format not specified, but index file given");
        usage(&cmd);
        return Err(1);
    }
    if o.def_qual < 0 || o.def_qual > 93 {
        eprintln!("Invalid -v default quality {}, allowed range 0 to 93", o.def_qual);
        usage(&cmd);
        return Err(1);
    }
    if p.operands.len() > 1 {
        eprintln!("Too many arguments.");
        usage(&cmd);
        return Err(1);
    }
    if p.operands.is_empty() && std::io::IsTerminal::is_terminal(&std::io::stdin()) {
        return Err(crate::usage::print(&crate::usage::fastq(&cmd), true, 0));
    }
    o.fn_input = p.operands.first().map(|v| s(v)).unwrap_or_else(|| "-".into());
    Ok(o)
}

struct State {
    fpse: Option<usize>,
    fpr: [usize; 3],
    fpi: [Option<usize>; 2],
    outs: Vec<FqOut>,
}

fn open_z(o: &Opts, path: &str) -> std::io::Result<FqOut> {
    let z = path.ends_with(".gz") && path.len() > 3 || path.ends_with(".bgz") && path.len() > 4 || path.ends_with(".bgzf") && path.len() > 5;
    let mut f = FqOut::open(path, if o.fasta { b'>' } else { b'@' }, if z { Some(o.compression_level as u8) } else { None }, o.nthreads)?;
    // set_sam_opts
    if o.has12 {
        f.rnum = true;
    }
    if o.illumina_tag {
        f.casava = true;
    }
    f.bc = [o.barcode_tag.first().copied().unwrap_or(0), o.barcode_tag.get(1).copied().unwrap_or(0)];
    if o.umi {
        f.set_umi(Some(&o.umi_tag));
    }
    match &o.extra_tags {
        Some(t) if t.first() == Some(&b'*') || t.is_empty() => f.set_aux(None),
        _ => {
            let mut list = Vec::new();
            if o.copy_tags {
                list.extend_from_slice(b"RG,BC,QT");
            }
            if let Some(t) = &o.extra_tags {
                if !list.is_empty() {
                    list.push(b',');
                }
                list.extend_from_slice(t);
            }
            if !list.is_empty() {
                f.set_aux(Some(&list));
            }
        }
    }
    Ok(f)
}

pub fn fastq_main(args: &[Vec<u8>]) -> i32 {
    let o = match parse_opts(args) {
        Ok(o) => o,
        Err(code) => return code,
    };
    let prg = if o.fasta { "fasta" } else { "fastq" };
    let outs = o.fnr.iter().chain(&o.index_file).chain([&o.fnse]).flatten();
    if outs.into_iter().any(|f| crate::alnout::output_is_input(prg, f, [o.fn_input.as_str()])) {
        return 1;
    }
    let mut rd = match AlnIn::open_ref(&o.fn_input, o.nthreads, o.reference.as_deref()) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("samtools bam2fq: Cannot read file \"{}\": {}", o.fn_input, crate::hts::strerror_text(match &e { crate::samin::OpenErr::Io(e) => e.raw_os_error().unwrap_or(2) }));
            return 1;
        }
    };
    rd.set_filter(o.filter.as_deref());
    // bam2fq_mainloop's pool: qsize nthreads*2.
    if o.nthreads > 0 {
        rd.set_cram_threads(o.nthreads, o.nthreads * 2);
    }
    // init_state's required fields. Without CRAM_OPT_DECODE_MD the tags are those stored in the file: no NM or MD
    // computed from the reference, for -T and -d.
    {
        use crate::cram::{SAM_AUX, SAM_FLAG, SAM_QNAME, SAM_QUAL, SAM_RGAUX, SAM_SEQ};
        let mut rf = SAM_QNAME | SAM_FLAG | SAM_SEQ | SAM_QUAL;
        if o.use_oq || o.extra_tags.is_some() || o.index_file[0].is_some() || o.illumina_tag || o.copy_tags {
            rf |= SAM_AUX;
        }
        match &o.filter_tag {
            Some(t) if t == b"RG" => rf |= SAM_RGAUX,
            Some(_) => rf |= SAM_AUX,
            None => {}
        }
        rd.set_cram_fields(rf);
    }
    let mut st = State { fpse: None, fpr: [0; 3], fpi: [None, None], outs: Vec::new() };
    let fail_open = |what: String| {
        eprintln!("samtools bam2fq: {what}");
        1
    };
    if let Some(f) = &o.fnse {
        match open_z(&o, f) {
            Ok(x) => {
                st.outs.push(x);
                st.fpse = Some(st.outs.len() - 1);
            }
            Err(e) => return fail_open(format!("Cannot open singleton file \"{f}\": {e}")),
        }
    }
    let mut hstdout: Option<usize> = None;
    for i in 0..3 {
        if let Some(f) = &o.fnr[i] {
            let j = (0..i).find(|&j| o.fnr[j].as_deref() == Some(f.as_str()));
            match j {
                Some(j) => st.fpr[i] = st.fpr[j],
                None => match open_z(&o, f) {
                    Ok(x) => {
                        st.outs.push(x);
                        st.fpr[i] = st.outs.len() - 1;
                    }
                    Err(e) => return fail_open(format!("Cannot open r{i} file \"{f}\": {e}")),
                },
            }
        } else {
            if hstdout.is_none() {
                match open_z(&o, "-") {
                    Ok(x) => {
                        st.outs.push(x);
                        hstdout = Some(st.outs.len() - 1);
                    }
                    Err(e) => return fail_open(format!("Cannot open STDOUT: {e}")),
                }
            }
            st.fpr[i] = hstdout.unwrap();
        }
    }
    for i in 0..2 {
        if let Some(f) = &o.index_file[i] {
            if let Some(j) = (0..3).find(|&j| o.fnr[j].as_deref() == Some(f.as_str())) {
                st.fpi[i] = Some(st.fpr[j]);
            } else if let Some(j) = (0..i).find(|&j| o.index_file[j].as_deref() == Some(f.as_str())) {
                st.fpi[i] = st.fpi[j];
            } else {
                match open_z(&o, f) {
                    Ok(x) => {
                        st.outs.push(x);
                        st.fpi[i] = Some(st.outs.len() - 1);
                    }
                    Err(e) => return fail_open(format!("Cannot open i{} file \"{f}\": {e}", i + 1)),
                }
            }
        }
    }
    let mut h = match rd.read_header() {
        Ok(h) => h,
        Err(()) => {
            eprintln!("Failed to read header for \"{}\"", o.fn_input);
            return 1;
        }
    };
    let so = h.hrecs_mut().ok().and_then(|hr| hr.find_type_id(b"HD", None, b"").and_then(|hd| hr.tag_value(hd, b"SO")));
    if so.as_deref() == Some(&b"coordinate"[..]) {
        eprintln!("samtools {prg}: Coordinate sorted file.  Read pairs may be out of order");
    }
    let ok = mainloop(&o, &mut st, &mut rd, &h);
    let mut valid = ok;
    let outs = std::mem::take(&mut st.outs);
    for f in outs {
        if f.close().is_err() {
            valid = false;
        }
    }
    if valid { 0 } else { 1 }
}

fn filter_it_out(b: &Record, o: &Opts) -> bool {
    if let Some(t) = o.filter_tag {
        let Some(s) = find_tag(b, t) else { return true };
        if let Some(vals) = &o.filter_vals {
            let d = &b.data;
            let val: Vec<u8> = match d[s] {
                b'i' | b'I' | b's' | b'S' | b'c' | b'C' => crate::bam::aux2i(d, s).to_string().into_bytes(),
                b'f' => format!("{:.6}", f32::from_le_bytes([d[s + 1], d[s + 2], d[s + 3], d[s + 4]])).into_bytes(),
                b'A' => vec![d[s + 1]],
                b'Z' | b'H' => {
                    let e = d[s + 1..].iter().position(|&c| c == 0).map_or(d.len(), |x| s + 1 + x);
                    d[s + 1..e].to_vec()
                }
                _ => return true,
            };
            if !vals.contains(&val) {
                return true;
            }
        }
    }
    let f = b.flag as i32;
    (f & o.flag_on) != o.flag_on
        || (f & o.flag_off) != 0
        || ((f & o.flag_anyon) == 0 && o.flag_anyon != 0)
        || (f & o.flag_alloff != 0 && (f & o.flag_alloff) == o.flag_alloff)
}

/// bam_aux_update_str with len = strlen(type+value), data = value: the value and its NUL.
fn aux_update_str(b: &mut Record, tag: [u8; 2], val: &[u8]) -> Result<(), ()> {
    match b.aux_get(tag) {
        Ok(Some(s)) => {
            if b.data[s] != b'Z' {
                hts_err!("[E::bam_aux_update_str] Called bam_aux_update_str for type '{}' instead of 'Z'", b.data[s] as char);
                return Err(());
            }
            let e = b.data[s + 1..].iter().position(|&c| c == 0).map_or(b.data.len(), |x| s + 1 + x + 1);
            let mut v = val.to_vec();
            v.push(0);
            b.data.splice(s + 1..e, v);
            Ok(())
        }
        Ok(None) => {
            let mut v = val.to_vec();
            v.push(0);
            b.aux_append(tag, b'Z', &v);
            Ok(())
        }
        Err(()) => Err(()),
    }
}

fn z_value(b: &Record, s: usize) -> Vec<u8> {
    let d = &b.data;
    let e = d[s + 1..].iter().position(|&c| c == 0).map_or(d.len(), |x| s + 1 + x);
    d[s + 1..e].to_vec()
}

/// write_index_rec: an index read built from a barcode part.
fn write_index_rec(out: &mut FqOut, b: &Record, o: &Opts, seq: &[u8], qual: Option<&[u8]>) -> Result<(), ()> {
    if seq.is_empty() {
        return Ok(());
    }
    let mut r = Record { tid: -1, pos: -1, mtid: -1, mpos: -1, ..Default::default() };
    r.flag = (b.flag | 4) & !0x10;
    let lq = b.l_qname as usize - b.l_extranul as usize;
    r.data.extend_from_slice(&b.data[..lq]);
    let extranul = (4 - (lq & 3)) & 3;
    r.data.extend(std::iter::repeat_n(0u8, extranul));
    r.l_qname = (lq + extranul) as u16;
    r.l_extranul = extranul as u8;
    r.l_qseq = seq.len() as i32;
    let mut i = 0;
    while i + 1 < seq.len() {
        r.data.push((crate::samin::nt16(seq[i]) << 4) | crate::samin::nt16(seq[i + 1]));
        i += 2;
    }
    if i < seq.len() {
        r.data.push(crate::samin::nt16(seq[i]) << 4);
    }
    match qual {
        // Bytes past the end of the record read as 0 (what the C code finds there in practice).
        Some(q) => r.data.extend((0..seq.len()).map(|i| q.get(i).copied().unwrap_or(0).wrapping_sub(b'!'))),
        None => r.data.extend(std::iter::repeat_n(o.def_qual as u8, seq.len())),
    }
    r.data.extend_from_slice(&b.data[b.aux_off()..]);
    out.write(&r)
}

fn output_index(st: &mut State, o: &Opts, b1: Option<&Record>, b2: Option<&Record>) -> Result<(), ()> {
    let b = b1.or(b2).unwrap();
    let ifmt: &[u8] = o.index_format.as_deref().unwrap_or(b"i*i*");
    let btag = [o.barcode_tag.first().copied().unwrap_or(0), o.barcode_tag.get(1).copied().unwrap_or(0)];
    let qtag = [o.quality_tag.first().copied().unwrap_or(0), o.quality_tag.get(1).copied().unwrap_or(0)];
    let mut bc_rec = b1.and_then(|r| find_tag(r, btag).map(|s| (r, s)));
    if bc_rec.is_none() {
        bc_rec = b2.and_then(|r| find_tag(r, btag).map(|s| (r, s)));
    }
    let Some((br, bs)) = bc_rec else { return Ok(()) };
    if br.data[bs] != b'Z' {
        return Ok(());
    }
    // bc and qt are pointers into the records: a format that steps past a value's NUL goes on into the bytes after
    // it (the next tags), as the C code does.
    let bc: Vec<u8> = br.data[bs + 1..].to_vec();
    let bc_len = z_value(br, bs).len();
    let mut qt_rec = b1.and_then(|r| find_tag(r, qtag).map(|s| (r, s)));
    if qt_rec.is_none() {
        qt_rec = b2.and_then(|r| find_tag(r, qtag).map(|s| (r, s)));
    }
    let qt: Option<Vec<u8>> = match qt_rec {
        Some((qr, qs)) if qr.data[qs] == b'Z' && z_value(qr, qs).len() == bc_len => Some(qr.data[qs + 1..].to_vec()),
        _ => None,
    };
    let (mut bp, mut qp) = (0usize, 0usize);
    let mut f = 0usize;
    let mut inum = 0;
    while inum < 2 {
        let Some(&fc) = ifmt.get(f) else { break };
        f += 1;
        let (len, mut rem): (i64, i64);
        if ifmt.get(f).is_some_and(|c| c.is_ascii_digit()) {
            let (v, n) = crate::getopt::strtol(&ifmt[f..], 10);
            f += n;
            len = v;
            rem = v;
        } else {
            f += 1;
            len = 0;
            rem = 0;
        }
        let at = |v: &Vec<u8>, i: usize| v.get(i).copied().unwrap_or(0);
        let (mut be, mut qe) = (bp, qp);
        loop {
            let go = if len != 0 {
                let c = at(&bc, be) != 0 && rem > 0;
                rem -= 1;
                c
            } else {
                at(&bc, be).is_ascii_alphabetic()
            };
            if !go {
                break;
            }
            be += 1;
            qe += 1;
        }
        let adv = (len == 0) as usize;
        match fc {
            b'n' => {
                bp = be + adv;
                qp = qe + adv;
            }
            b'i' => {
                if let Some(k) = st.fpi[inum] {
                    let seq: Vec<u8> = (bp..be).map(|i| at(&bc, i)).collect();
                    let qual: Option<Vec<u8>> = qt.as_ref().map(|q| (qp..qe).map(|i| at(q, i)).collect());
                    write_index_rec(&mut st.outs[k], b, o, &seq, qual.as_deref())?;
                }
                bp = be + adv;
                qp = qe + adv;
                inum += 1;
            }
            _ => {
                eprintln!("Unknown index-format code");
                return Err(());
            }
        }
    }
    Ok(())
}

fn flush_rec(st: &mut State, o: &Opts, b: &mut [Record; 4], score: &[i32; 3], best: &[i32; 3], n_single: &mut i64) -> Result<(), ()> {
    let btag = [o.barcode_tag.first().copied().unwrap_or(0), o.barcode_tag.get(1).copied().unwrap_or(0)];
    let qtag = [o.quality_tag.first().copied().unwrap_or(0), o.quality_tag.get(1).copied().unwrap_or(0)];
    if score[1] > 0 && score[2] > 0 {
        let (b1, b2) = (best[1] as usize, best[2] as usize);
        if o.illumina_tag {
            for tag in [btag, qtag] {
                if let Some(s) = find_tag(&b[b1], tag) {
                    // strlen(tag) bytes from tag+1: the value up to its NUL (the type byte counted as the NUL's place).
                    let d = &b[b1].data;
                    let e = d[s..].iter().position(|&c| c == 0).map_or(d.len(), |x| s + x);
                    let val = d[s + 1..e.max(s + 1)].to_vec();
                    aux_update_str(&mut b[b2], tag, &val)?;
                }
            }
        }
        st.outs[st.fpr[1]].write(&b[b1])?;
        st.outs[st.fpr[2]].write(&b[b2])?;
        let (r1, r2) = (b[b1].clone(), b[b2].clone());
        output_index(st, o, Some(&r1), Some(&r2))?;
    } else if score[1] > 0 || score[2] > 0 {
        let k = if score[1] > 0 { best[1] } else { best[2] } as usize;
        match st.fpse {
            Some(se) => {
                st.outs[se].write(&b[k])?;
                *n_single += 1;
            }
            None => {
                let f = if score[1] > 0 { st.fpr[1] } else { st.fpr[2] };
                st.outs[f].write(&b[k])?;
            }
        }
        let r = b[k].clone();
        if score[1] > 0 {
            output_index(st, o, Some(&r), None)?;
        } else {
            output_index(st, o, None, Some(&r))?;
        }
    }
    if score[0] > 0 {
        let k = best[0] as usize;
        st.outs[st.fpr[0]].write(&b[k])?;
        let r = b[k].clone();
        output_index(st, o, Some(&r), None)?;
    }
    Ok(())
}

/// htslib's sam_realloc_bam_data rounding: the capacity a bam1_t ends up with for `need` bytes.
fn grown_cap(cap: usize, need: usize) -> (usize, bool) {
    if need <= cap {
        return (cap, false);
    }
    let mut m = need as u32;
    m = m.wrapping_sub(1);
    m |= m >> 1;
    m |= m >> 2;
    m |= m >> 4;
    m |= m >> 8;
    m |= m >> 16;
    m = m.wrapping_add(1);
    ((m as usize) + 32, true)
}

fn mainloop(o: &Opts, st: &mut State, rd: &mut AlnIn, h: &Header) -> bool {
    let prg = if o.fasta { "fasta" } else { "fastq" };
    let mut b: [Record; 4] = Default::default();
    let mut caps = [0usize; 4];
    let mut n = 0usize;
    // current_qname is a pointer into one slot's data: rereading that slot in place changes the name it shows; a
    // reallocation leaves it on the old bytes.
    let mut cur_name: Option<Vec<u8>> = None;
    let mut cur_slot: Option<usize> = None;
    let mut score = [0i32; 3];
    let mut best = [-1i32; 3];
    let (mut n_reads, mut n_single) = (0i64, 0i64);
    let mut valid = false;
    let mut read_err = None;
    let mut clipbuf = Vec::new();
    NO_TAG.set(false);
    'main: loop {
        let res = rd.read(h, &mut b[n]);
        let at_eof = match res {
            Ok(true) => false,
            Ok(false) => true,
            Err(e) => {
                read_err = Some(e);
                eprintln!("samtools bam2fq: Failed to read bam record");
                break 'main;
            }
        };
        if !at_eof {
            let (c, moved) = grown_cap(caps[n], b[n].data.len());
            caps[n] = c;
            if cur_slot == Some(n) {
                if moved {
                    cur_slot = None;
                } else {
                    cur_name = Some(b[n].qname().to_vec());
                }
            }
        }
        if !at_eof && filter_it_out(&b[n], o) {
            continue;
        }
        if !at_eof {
            if o.use_oq
                && let Some(s) = find_tag(&b[n], *b"OQ")
                && b[n].data[s] == b'Z'
            {
                let oq = z_value(&b[n], s);
                let qo = b[n].qual_off();
                let lq = b[n].l_qseq.max(0) as usize;
                for i in 0..oq.len().min(lq) {
                    b[n].data[qo + i] = oq[i].wrapping_sub(b'!');
                }
            }
            if o.no_sc {
                if crate::fastq::remove_soft_clips(&mut b[n], if o.sc2aux { Some(&mut clipbuf) } else { None }, o.scauxtag).is_err() {
                    eprintln!("samtools {prg}: Failed to remove softclips");
                    break 'main;
                }
                if b[n].l_qseq == 0 {
                    continue;
                }
            }
            n_reads += 1;
        }
        let differs = match &cur_name {
            None => true,
            Some(c) => at_eof || c.as_slice() != b[n].qname(),
        };
        if at_eof || differs {
            if cur_name.is_some() && flush_rec(st, o, &mut b, &score, &best, &mut n_single).is_err() {
                break 'main;
            }
            if !at_eof {
                cur_name = Some(b[n].qname().to_vec());
                cur_slot = Some(n);
            }
            score = [0; 3];
            if at_eof {
                valid = true;
                break;
            }
        }
        let q0 = if b[n].l_qseq > 0 { b[n].data[b[n].qual_off()] } else { b[n].data.get(b[n].qual_off()).copied().unwrap_or(0) };
        let b_score = if q0 != 0xff { 2 } else { 1 };
        let f = b[n].flag;
        let rp = if f & 0x40 != 0 && f & 0x80 == 0 {
            1
        } else if f & 0x80 != 0 && f & 0x40 == 0 {
            2
        } else {
            0
        };
        if score[rp] < b_score {
            score[rp] = b_score;
            best[rp] = n as i32;
            let mut used = [false; 4];
            for &x in &best {
                if x >= 0 {
                    used[x as usize] = true;
                }
            }
            let mut i = 0;
            while i < 4 && used[i] {
                i += 1;
            }
            n = i;
        }
    }
    if !valid {
        // print_error_errno with the errno samtools has here: ENOENT once a tag was looked for in a record without it,
        // and before that what the process started with, ENOENT on macOS and nothing on Linux (for SAM with -@ too:
        // the port reads SAM text as without threads, NOTES.md); ERANGE for CRAM
        // (CHECK_RANGE in cram_set_voption refuses one of the options bam2fq sets on the input) and for a BAM record
        // whose tid or mtid is out of range (sam_read1_bam sets it); unless the "Failed to read bam record" before it
        // flushed a stdout that cannot be synced: print_error's hts_flush of samtools' stdout (opened unless -0, -1
        // and -2 are all given) ends in hflush's fdatasync (fsync on macOS), whose failure on a pipe (and /dev/null on
        // Linux) is ignored but leaves its errno, EINVAL.
        let range = matches!(read_err, Some(crate::bam::ReadErr::Range)) || matches!(rd, AlnIn::Cram(_));
        let mut errno = left_errno(range);
        if o.fnr.iter().any(|f| f.is_none())
            && let Err(e) = sync_stdout()
        {
            errno = e;
        }
        let msg = "samtools bam2fq: Error writing to FASTx files.";
        if errno == 0 {
            eprintln!("{msg}");
        } else {
            crate::hts::perror(msg, errno);
        }
    }
    eprintln!("[M::bam2fq_mainloop] discarded {n_single} singletons");
    eprintln!("[M::bam2fq_mainloop] processed {n_reads} reads");
    let _ = std::io::stderr().flush();
    valid
}

unsafe extern "C" {
    #[cfg(not(target_os = "macos"))]
    fn fdatasync(fd: i32) -> i32;
    #[cfg(target_os = "macos")]
    fn fsync(fd: i32) -> i32;
}

/// hfile.c fd_flush on fd 1: fdatasync where the platform has it (Linux), fsync on macOS; Err(errno) on failure.
fn sync_stdout() -> Result<(), i32> {
    // SAFETY: syncing fd 1, which stays open for the life of the process; no memory is passed.
    #[cfg(not(target_os = "macos"))]
    let r = unsafe { fdatasync(1) };
    #[cfg(target_os = "macos")]
    let r = unsafe { fsync(1) };
    if r < 0 { Err(std::io::Error::last_os_error().raw_os_error().unwrap_or(0)) } else { Ok(()) }
}

/// removesoftclips: drop soft-clipped bases (and their qualities) and the S operations, merging neighbouring
/// operations of one kind; with a buffer, the original CIGAR, bases and qualities go to a tag (s0 by default).
pub fn remove_soft_clips(b: &mut Record, clipbuf: Option<&mut Vec<u8>>, tag: Option<[u8; 2]>) -> Result<(), ()> {
    let nc = b.n_cigar as usize;
    if nc == 0 {
        return Ok(());
    }
    let cig: Vec<u32> = (0..nc).map(|i| b.cigar(i)).collect();
    let nsc = cig.iter().filter(|&&c| c & 0xf == 4).count();
    if nsc == 0 {
        return Ok(());
    }
    let tag = tag.unwrap_or(*b"s0");
    let rev = b.flag & 0x10 != 0;
    let lq = b.l_qseq.max(0) as usize;
    let seq_off = b.seq_off();
    let qual_off = b.qual_off();
    let base = |d: &[u8], i: usize| (d[seq_off + (i >> 1)] >> ((!i & 1) << 2)) & 0xf;
    let mut tagval: Option<Vec<u8>> = None;
    if clipbuf.is_some() {
        if let Some(t) = find_tag(b, tag) {
            b.aux_del(t);
        }
        let mut s = Vec::new();
        let order: Vec<usize> = if rev { (0..nc).rev().collect() } else { (0..nc).collect() };
        for j in order {
            s.extend_from_slice(format!("{}{}", cig[j] >> 4, b"MIDNSHP=XB"[(cig[j] & 0xf) as usize] as char).as_bytes());
        }
        s.push(b':');
        // Clipped bases (complemented and reversed for a reverse read), ':', their qualities.
        let mut cb = Vec::new();
        let mut cq = Vec::new();
        let mut slen = 0usize;
        for &c in &cig {
            let op = c & 0xf;
            if (0x3C1A7u32 >> (op << 1)) & 1 == 0 {
                continue;
            }
            let l = (c >> 4) as usize;
            if op == 4 {
                for j in 0..l {
                    let bb = base(&b.data, slen + j);
                    cb.push(if rev { SEQ_NT16_COMP[bb as usize] } else { SEQ_NT16[bb as usize] });
                    cq.push(33u8.wrapping_add(b.data[qual_off + slen + j]));
                }
            }
            slen += l;
        }
        if rev {
            cb.reverse();
            cq.reverse();
        }
        s.extend_from_slice(&cb);
        s.push(b':');
        s.extend_from_slice(&cq);
        s.push(0);
        tagval = Some(s);
    }
    // New sequence and qualities.
    let mut nseq: Vec<u8> = Vec::new();
    let mut nqual: Vec<u8> = Vec::new();
    let mut slen = 0usize;
    for &c in &cig {
        let op = c & 0xf;
        if (0x3C1A7u32 >> (op << 1)) & 1 == 0 {
            continue;
        }
        let l = (c >> 4) as usize;
        if op != 4 {
            for j in 0..l {
                nseq.push(base(&b.data, slen + j));
                nqual.push(b.data[qual_off + slen + j]);
            }
        }
        slen += l;
    }
    let _ = lq;
    // New CIGAR: S removed, adjacent equal operations merged.
    let mut ncig: Vec<u32> = Vec::new();
    let mut prevop = 0xffu32;
    for &c in &cig {
        let op = c & 0xf;
        if op == 4 {
            continue;
        }
        if op != prevop && prevop != 0xff {
            ncig.push(c);
        } else if let Some(last) = ncig.last_mut() {
            *last = ((((*last >> 4) + (c >> 4)) << 4) | op) & 0xffff_ffff;
        } else {
            ncig.push(c);
        }
        prevop = op;
    }
    let aux = b.data[b.aux_off()..].to_vec();
    let qn = b.l_qname as usize;
    b.data.truncate(qn);
    for c in &ncig {
        b.data.extend_from_slice(&c.to_le_bytes());
    }
    let mut i = 0;
    while i + 1 < nseq.len() {
        b.data.push((nseq[i] << 4) | nseq[i + 1]);
        i += 2;
    }
    if i < nseq.len() {
        b.data.push(nseq[i] << 4);
    }
    b.data.extend_from_slice(&nqual);
    b.data.extend_from_slice(&aux);
    b.n_cigar = ncig.len() as u32;
    b.l_qseq = nseq.len() as i32;
    if let (Some(buf), Some(v)) = (clipbuf, tagval) {
        buf.clear();
        buf.extend_from_slice(&v);
        b.aux_append(tag, b'Z', &v);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The errno in "Error writing to FASTx files.": a tag that is there does not change it, a missing one does.
    #[test]
    fn errno_after_a_missing_tag() {
        let start = if cfg!(target_os = "macos") { 2 } else { 0 };
        let mut b = Record::default();
        b.aux_append(*b"BC", b'Z', b"AC\0");
        NO_TAG.set(false);
        assert_eq!(left_errno(false), start);
        assert!(find_tag(&b, *b"BC").is_some());
        assert_eq!((NO_TAG.get(), left_errno(false)), (false, start));
        assert!(find_tag(&b, *b"QT").is_none());
        assert_eq!((NO_TAG.get(), left_errno(false), left_errno(true)), (true, 2, 34));
        NO_TAG.set(false);
    }
}
