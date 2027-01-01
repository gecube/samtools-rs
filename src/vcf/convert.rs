//! bcftools 1.25 convert (vcfconvert.c): the VCF/BCF to VCF/BCF copy (no mode) and --gvcf2vcf, which writes each
//! reference block of a gVCF (<*>, <X> or <NON_REF> with INFO/END) as one record a base, with the base of the
//! --fasta-ref. The other modes (gen/sample, hap/sample, hap/legend/sample, --tsv2vcf) are not ported.

use super::cmd::*;
use super::filter::*;
use super::hdr::*;
use super::io::*;
use super::rec::*;

unsafe extern "C" {
    fn isatty(fd: i32) -> i32;
}

const USAGE: &str = "\n\
About:   Converts VCF/BCF to other formats and back. See man page for file\n         \
formats details. When specifying output files explicitly instead\n         \
of with PREFIX, one can use '-' for stdout and '.' to suppress.\n\
Usage:   bcftools convert [OPTIONS] INPUT_FILE\n\
\n\
VCF input options:\n   \
-e, --exclude EXPR             Exclude sites for which the expression is true\n   \
-i, --include EXPR             Select sites for which the expression is true\n   \
-r, --regions REGION           Restrict to comma-separated list of regions\n   \
-R, --regions-file FILE        Restrict to regions listed in a file\n       \
--regions-overlap 0|1|2    Include if POS in the region (0), record overlaps (1), variant overlaps (2) [1]\n   \
-s, --samples LIST             List of samples to include\n   \
-S, --samples-file FILE        File of samples to include\n   \
-t, --targets REGION           Similar to -r but streams rather than index-jumps\n   \
-T, --targets-file FILE        Similar to -R but streams rather than index-jumps\n       \
--targets-overlap 0|1|2    Include if POS in the region (0), record overlaps (1), variant overlaps (2) [0]\n\
\n\
General options:\n       \
--no-version               Do not append version and command line to the header\n   \
-o, --output FILE              Output file name [stdout]\n   \
-O, --output-type u|b|v|z[0-9] u/b: un/compressed BCF, v/z: un/compressed VCF, 0-9: compression level [v]\n       \
--threads INT              Use multithreading with INT worker threads [0]\n   \
-v, --verbosity INT            Verbosity level\n   \
-W, --write-index[=FMT]        Automatically index the output files [off]\n\
\n\
GEN/SAMPLE conversion (input/output from IMPUTE2):\n   \
-G, --gensample2vcf ...        <PREFIX>|<GEN-FILE>,<SAMPLE-FILE>\n   \
-g, --gensample ...            <PREFIX>|<GEN-FILE>,<SAMPLE-FILE>\n       \
--3N6                      Use 3*N+6 column format instead of the old 3*N+5 column format\n       \
--tag STRING               Tag to take values for .gen file: GT,PL,GL,GP [GT]\n       \
--chrom                    Output chromosome in first column instead of CHROM:POS_REF_ALT\n       \
--keep-duplicates          Keep duplicate positions\n       \
--sex FILE                 Output sex column in the sample-file, input format is: Sample\\t[MF]\n       \
--vcf-ids                  Output VCF IDs in second column instead of CHROM:POS_REF_ALT\n\
\n\
gVCF conversion:\n       \
--gvcf2vcf                 Expand gVCF reference blocks\n   \
-f, --fasta-ref FILE           Reference sequence in fasta format\n\
\n\
HAP/SAMPLE conversion (output from SHAPEIT):\n       \
--hapsample2vcf ...        <PREFIX>|<HAP-FILE>,<SAMPLE-FILE>\n       \
--hapsample ...            <PREFIX>|<HAP-FILE>,<SAMPLE-FILE>\n       \
--haploid2diploid          Convert haploid genotypes to diploid homozygotes\n       \
--sex FILE                 Output sex column in the sample-file, input format is: Sample\\t[MF]\n       \
--vcf-ids                  Output VCF IDs instead of CHROM:POS_REF_ALT\n\
\n\
HAP/LEGEND/SAMPLE conversion:\n   \
-H, --haplegendsample2vcf ...  <PREFIX>|<HAP-FILE>,<LEGEND-FILE>,<SAMPLE-FILE>\n   \
-h, --haplegendsample ...      <PREFIX>|<HAP-FILE>,<LEGEND-FILE>,<SAMPLE-FILE>\n       \
--haploid2diploid          Convert haploid genotypes to diploid homozygotes\n       \
--sex FILE                 Output sex column in the sample-file, input format is: Sample\\t[MF]\n       \
--vcf-ids                  Output VCF IDs instead of CHROM:POS_REF_ALT\n\
\n\
TSV conversion:\n       \
--tsv2vcf FILE\n   \
-c, --columns STRING           Columns of the input tsv file, see man page for details [ID,CHROM,POS,AA]\n   \
-f, --fasta-ref FILE           Reference sequence in fasta format\n   \
-s, --samples LIST             List of sample names\n   \
-S, --samples-file FILE        File of sample names\n\
\n";

/// parse_overlap_option (version.c).
fn parse_overlap(a: &str) -> Option<u8> {
    if a.eq_ignore_ascii_case("pos") || a == "0" {
        Some(0)
    } else if a.eq_ignore_ascii_case("record") || a == "1" {
        Some(1)
    } else if a.eq_ignore_ascii_case("variant") || a == "2" {
        Some(2)
    } else {
        None
    }
}

/// An io::Error as strerror words it (Rust adds " (os error N)").
fn strerror(e: &std::io::Error) -> String {
    let s = e.to_string();
    match s.rfind(" (os error ") {
        Some(i) => s[..i].to_string(),
        None => s,
    }
}

#[derive(PartialEq)]
enum Mode {
    Copy,
    Gvcf,
    Other(&'static str),
}

struct Args {
    incl: bool,
    filter: String,
    regions: String,
    reg_file: bool,
    targets: String,
    tgt_file: bool,
    reg_overlap: u8,
    tgt_overlap: u8,
    out: String,
    otype: char,
    clevel: i32,
    fasta: Option<String>,
    no_version: bool,
    n_threads: i32,
}

pub fn main_convert(args: &[String]) -> i32 {
    const OPTS: &[Opt] = &[
        o(b'i', "include", true),
        o(b'e', "exclude", true),
        o(b'o', "output", true),
        o(b'O', "output-type", true),
        o(0, "threads", true),
        o(b'r', "regions", true),
        o(b'R', "regions-file", true),
        o(0, "regions-overlap", true),
        o(b't', "targets", true),
        o(b'T', "targets-file", true),
        o(0, "targets-overlap", true),
        o(b's', "samples", true),
        o(b'S', "samples-file", true),
        o(0, "sex", true),
        o(b'g', "gensample", true),
        o(b'G', "gensample2vcf", true),
        o(0, "tag", true),
        o(0, "chrom", false),
        o(0, "3N6", false),
        o(0, "tsv2vcf", true),
        o(0, "hapsample", true),
        o(0, "hapsample2vcf", true),
        o(0, "vcf-ids", false),
        o(0, "haploid2diploid", false),
        o(0, "gvcf2vcf", false),
        o(b'h', "haplegendsample", true),
        o(b'H', "haplegendsample2vcf", true),
        o(b'c', "columns", true),
        o(b'f', "fasta-ref", true),
        o(0, "no-version", false),
        o(0, "keep-duplicates", false),
        o(b'v', "verbosity", true),
        o(b'W', "write-index", false),
        o(b'?', "", false),
    ];
    let (ps, rest) = match getopt(&args[1..], OPTS) {
        Ok(x) => x,
        // the getopt message comes formatted as the platform's libc words it, then the usage, as vcfconvert.c's usage()
        Err(e) => return super::usage::fail(&e, USAGE, 1),
    };
    let mut a = Args {
        incl: false,
        filter: String::new(),
        regions: String::new(),
        reg_file: false,
        targets: String::new(),
        tgt_file: false,
        reg_overlap: 1,
        tgt_overlap: 0,
        out: "-".into(),
        otype: 'v',
        clevel: -1,
        fasta: None,
        no_version: false,
        n_threads: 0,
    };
    let mut mode = Mode::Copy;
    let mut infname: Option<String> = None;
    let mut samples = false;
    let mut write_index = false;
    let mut have_filter = false;
    for (n, v) in ps {
        match n.as_str() {
            "v" => {
                if let Err(m) = apply_verbosity(&v) {
                    return fail(&m);
                }
            }
            "e" | "i" => {
                if have_filter {
                    return fail("Error: only one -i or -e expression can be given, and they cannot be combined\n");
                }
                have_filter = true;
                a.incl = n == "i";
                a.filter = v;
            }
            "r" => (a.regions, a.reg_file) = (v, false),
            "R" => (a.regions, a.reg_file) = (v, true),
            "t" => (a.targets, a.tgt_file) = (v, false),
            "T" => (a.targets, a.tgt_file) = (v, true),
            "s" | "S" => samples = true,
            "g" => (mode, a.out) = (Mode::Other("--gensample"), v),
            "G" => (mode, infname) = (Mode::Other("--gensample2vcf"), Some(v)),
            "tsv2vcf" => (mode, infname) = (Mode::Other("--tsv2vcf"), Some(v)),
            "hapsample2vcf" => (mode, infname) = (Mode::Other("--hapsample2vcf"), Some(v)),
            "hapsample" => (mode, a.out) = (Mode::Other("--hapsample"), v),
            "gvcf2vcf" => mode = Mode::Gvcf,
            "chrom" => return fail("The --chrom option has been deprecated, please use --3N6 instead\n"),
            "W" => {
                // write_index_parse: none (csi), "csi" or "tbi"
                if !(v.is_empty() || v == "csi" || v == "tbi") {
                    return fail(&format!("Unsupported index format '{}'\n", v));
                }
                write_index = true;
            }
            "H" => (mode, infname) = (Mode::Other("--haplegendsample2vcf"), Some(v)),
            "h" => (mode, a.out) = (Mode::Other("--haplegendsample"), v),
            "f" => a.fasta = Some(v),
            "?" => return super::usage::fail("", USAGE, 1),
            "o" => a.out = v,
            "O" => match parse_otype(&v) {
                Ok((m, l)) => {
                    a.otype = m.unwrap_or(a.otype);
                    a.clevel = l.unwrap_or(a.clevel);
                }
                Err(e) => return fail(&e),
            },
            "no-version" => a.no_version = true,
            "threads" => a.n_threads = crate::getopt::strtol(v.as_bytes(), 0).0 as i32,
            "regions-overlap" => match parse_overlap(&v) {
                Some(x) => a.reg_overlap = x,
                None => return fail(&format!("Could not parse: --regions-overlap {}\n", v)),
            },
            "targets-overlap" => match parse_overlap(&v) {
                Some(x) => a.tgt_overlap = x,
                None => return fail(&format!("Could not parse: --targets-overlap {}\n", v)),
            },
            _ => {}
        }
    }
    if infname.is_none() {
        match rest.first() {
            Some(f) => infname = Some(f.clone()),
            // SAFETY: isatty on the standard input descriptor.
            None if unsafe { isatty(0) } == 0 => infname = Some("-".into()),
            None => {}
        }
    }
    let Some(infname) = infname else { return fail1(USAGE) };
    if let Mode::Other(m) = mode {
        return fail(&format!("bcftools convert: {} is not supported by this port\n", m));
    }
    if samples {
        return fail("bcftools convert: -s/-S (--samples, --samples-file) are not supported by this port\n");
    }
    if write_index {
        return fail("bcftools convert: -W (--write-index) is not supported by this port\n");
    }
    if mode == Mode::Gvcf { gvcf_to_vcf(args, &a, &infname) } else { vcf_to_vcf(&a, &infname) }
}

/// open_vcf: the reader with its regions and targets, and the filter.
fn open_vcf(a: &Args, infname: &str) -> Result<(Source, Option<Filter>), String> {
    let mut src = match Source::open(infname, &a.regions, a.reg_file, &a.targets, a.tgt_file) {
        Ok(s) => s,
        Err(e) => {
            // vcfconvert.c's "Failed to open %s" names stdin "-" (Source::open says "standard input")
            let e = match e.strip_prefix("Failed to read from ") {
                Some(r) => match r.strip_prefix("standard input:") {
                    Some(t) if infname == "-" => format!("Failed to open -:{}", t),
                    _ => format!("Failed to open {}", r),
                },
                None => e,
            };
            return Err(format!("{}\n", e));
        }
    };
    src.r.set_threads(a.n_threads);
    src.reg_overlap = a.reg_overlap;
    src.tgt_overlap = a.tgt_overlap;
    let mut filt = None;
    if !a.filter.is_empty() {
        filt = Some(Filter::new(&src.r.header, a.filter.as_bytes()).map_err(|e| format!("{}\n", e))?);
    }
    Ok((src, filt))
}

fn create_writer(a: &Args) -> Result<Writer, String> {
    let (mode, level) = set_wmode(a.otype, &a.out, a.clevel)?;
    Writer::create(&a.out, mode, level, a.n_threads).map_err(|e| format!("Can't write to \"{}\": {}\n", a.out, strerror(&e)))
}

/// The end of the input: the synced reader's errnum is an error() (the output is never closed).
fn finish(src: &Source, w: Writer) -> i32 {
    if src.err || src.r.no_eof {
        std::mem::forget(w);
        return src.finish(false);
    }
    if w.close().is_err() {
        return 255;
    }
    0
}

/// vcf_to_vcf: the records as they are (no version line), those the filter rejects left out.
fn vcf_to_vcf(a: &Args, infname: &str) -> i32 {
    let (mut src, mut filt) = match open_vcf(a, infname) {
        Ok(x) => x,
        Err(e) => return fail(&e),
    };
    let mut w = match create_writer(a) {
        Ok(w) => w,
        Err(e) => return fail(&e),
    };
    if w.write_header(&src.r.header).is_err() {
        std::mem::forget(w);
        return fail(&format!("[vcf_to_vcf] Error: cannot write to {}\n", a.out));
    }
    let mut rec = Record::default();
    while src.next(&mut rec) {
        if let Some(f) = filt.as_mut() {
            let pass = f.test(&src.r.header, &mut rec);
            if pass != a.incl {
                continue;
            }
        }
        if w.write(&src.r.header, &mut rec).is_err() {
            std::mem::forget(w);
            return fail(&format!("[vcf_to_vcf] Error: cannot write to {}\n", a.out));
        }
    }
    finish(&src, w)
}

/// bcf_get_info_int32(hdr, rec, "END", ...): the number of values (-1 no such INFO in the header, -2 not an
/// Integer, -3 not in the record) and the first one (missing is bcf_int32_missing).
fn info_end(h: &Header, end_id: i32, rec: &Record) -> (i32, i64) {
    let info = h.id_info(end_id, HL_INFO);
    if end_id < 0 || info & 0xf == 0xf {
        return (-1, 0);
    }
    if type_of(info) != HT_INT {
        return (-2, 0);
    }
    let Some(f) = rec.find_info(end_id) else { return (-3, 0) };
    let mut n = 0;
    let mut first = 0;
    while n < f.len {
        let v = get_int(f.typ, &f.data, n);
        let vec_end = match f.typ {
            BT_INT8 | BT_INT16 | BT_INT32 => v == INT32_VEC_END as i64,
            _ => false,
        };
        if vec_end {
            break;
        }
        if n == 0 {
            first = v;
        }
        n += 1;
    }
    (n as i32, first)
}

/// bcf_sr's own buffer in front of the Source: reader_fill_buffer reads every record at the next position and the
/// first one past it before it hands one on, so htslib's parse warnings come out that far ahead.
struct Ahead {
    q: std::collections::VecDeque<Record>,
    pool: Vec<Record>,
    eof: bool,
}

impl Ahead {
    fn new() -> Ahead {
        Ahead { q: std::collections::VecDeque::new(), pool: Vec::new(), eof: false }
    }

    fn read(&mut self, src: &mut Source) -> bool {
        if self.eof {
            return false;
        }
        let mut r = self.pool.pop().unwrap_or_default();
        if src.next(&mut r) {
            self.q.push_back(r);
            true
        } else {
            self.pool.push(r);
            self.eof = true;
            false
        }
    }

    fn next(&mut self, src: &mut Source, out: &mut Record) -> bool {
        let full = self.q.len() > 0 && self.q.back().unwrap().pos != self.q.front().unwrap().pos;
        if !full {
            while self.read(src) {
                if self.q.back().unwrap().pos != self.q.front().unwrap().pos {
                    break;
                }
            }
        }
        match self.q.pop_front() {
            Some(r) => {
                self.pool.push(std::mem::replace(out, r));
                true
            }
            None => false,
        }
    }
}

/// The window of the reference read last: the bases of [beg, beg+seq.len()) of a contig.
struct RefWin {
    rid: i32,
    beg: i64,
    seq: Vec<u8>,
    len: i64,
}

const REF_WIN: i64 = 1 << 20;

/// gvcf_to_vcf.
fn gvcf_to_vcf(args: &[String], a: &Args, infname: &str) -> i32 {
    let Some(fasta) = a.fasta.as_deref() else { return fail("--gvcf2vcf requires the --fasta-ref option\n") };
    let Some(fai) = crate::faidx::fai_load(fasta) else {
        return fail(&format!("Could not load the fai index for reference {}\n", fasta));
    };
    let (mut src, mut filt) = match open_vcf(a, infname) {
        Ok(x) => x,
        Err(e) => return fail(&e),
    };
    let mut w = match create_writer(a) {
        Ok(w) => w,
        Err(e) => return fail(&e),
    };
    if !a.no_version {
        append_version(&mut src.r.header, args, "convert");
    }
    if w.write_header(&src.r.header).is_err() {
        std::mem::forget(w);
        return fail(&format!("[gvcf_to_vcf] Error: cannot write to {}\n", a.out));
    }
    let werr = |w: Writer| {
        std::mem::forget(w);
        fail(&format!("[gvcf_to_vcf] Error: cannot write to {}\n", a.out))
    };
    // vcfbuf in its dummy mode: the record and the one after it (`peek`).
    let mut cur = Record::default();
    let mut peek = Record::default();
    let mut ahead = Ahead::new();
    let mut have_peek = ahead.next(&mut src, &mut peek);
    let mut eof = !have_peek;
    let mut warned = false;
    let mut win = RefWin { rid: -1, beg: 0, seq: Vec::new(), len: 0 };
    while have_peek {
        std::mem::swap(&mut cur, &mut peek);
        have_peek = !eof && ahead.next(&mut src, &mut peek);
        if !have_peek {
            eof = true;
        }
        let h = &src.r.header;

        // gvcf_next_line: a block is a record with one allele, or with <*>, <X> or <NON_REF> among its ALTs, and
        // one INFO/END value.
        let mut end1: i64 = 0;
        cur.unpack();
        let mut gallele = cur.n_allele == 1;
        if !gallele && cur.n_allele > 1 && cur.alleles[1].first() == Some(&b'<') {
            gallele = cur.alleles[1..].iter().any(|x| {
                (x.len() == 3 && (x[1] == b'*' || x[1] == b'X') && x[2] == b'>') || x.as_slice() == b"<NON_REF>"
            });
        }
        let end_id = h.id(b"END");
        if gallele {
            let (nend, v) = info_end(h, end_id, &cur);
            if nend == 1 {
                end1 = v;
                // END=. gives bcf_int32_missing (INT32_MIN), and C's int `(*end1)-1` then overflows: undefined
                // behaviour. gcc on x86-64 Linux wraps it to INT32_MAX, so the block "overlaps" the next record and
                // ends at it (one base written); clang on arm64 macOS compares in 64 bits, no overlap, and the
                // loop below writes nothing for the block.
                #[cfg(target_os = "linux")]
                let end1_m1 = (end1 as i32).wrapping_sub(1) as i64;
                #[cfg(not(target_os = "linux"))]
                let end1_m1 = end1 - 1;
                if have_peek && cur.rid == peek.rid && end1_m1 >= peek.pos {
                    if !warned {
                        crate::hts::hts_log_warning(
                            "gvcf_next_line",
                            &format!(
                                "Malformed gVCF: INFO/END at {}:{} overlaps the next record",
                                String::from_utf8_lossy(h.ctg_name(cur.rid)),
                                cur.pos + 1
                            ),
                        );
                        warned = true;
                    }
                    end1 = if cur.pos < peek.pos { peek.pos } else { 0 };
                }
            }
        }

        if let Some(f) = filt.as_mut() {
            if f.test(h, &mut cur) != a.incl {
                if w.write(h, &mut cur).is_err() {
                    return werr(w);
                }
                continue;
            }
        }
        if end1 == 0 {
            if w.write(h, &mut cur).is_err() {
                return werr(w);
            }
            continue;
        }

        // bcf_update_info_int32(END, NULL): the first END goes; then each base with REF's first letter from the
        // reference (strncpy of the fetched base: past the contig's end nothing is fetched and REF stays).
        if let Some(i) = cur.info.iter().position(|f| f.key == end_id) {
            cur.remove_info_at(i);
        }
        cur.repack();
        cur.rlen = h.get_rlen(&cur);
        let ref_off = {
            let sh = &cur.shared;
            let (n, t, m) = dec_size(sh);
            let p = m + (n << TYPE_SHIFT[t as usize]);
            let (n, _, m) = dec_size(&sh[p..]);
            if n > 0 { Some(p + m) } else { None }
        };
        let name = h.ctg_name(cur.rid).to_vec();
        let mut pos = cur.pos;
        while pos < end1 {
            cur.pos = pos;
            if win.rid != cur.rid || pos < win.beg || pos >= win.beg + win.seq.len() as i64 {
                if win.rid != cur.rid {
                    win.len = fai.seq_len(&name).unwrap_or(0);
                }
                let fetched = if pos >= win.len && fai.seq_len(&name).is_some() {
                    Some(Vec::new())
                } else {
                    fai.fetch_range(&name, pos, (pos + REF_WIN - 1).min(end1 - 1))
                };
                let Some(seq) = fetched else {
                    std::mem::forget(w);
                    return fail(&format!("faidx_fetch_seq failed at {}:{}\n", String::from_utf8_lossy(&name), pos + 1));
                };
                win = RefWin { rid: cur.rid, beg: pos, seq, len: win.len };
            }
            let k = pos - win.beg;
            if k >= 0 && (k as usize) < win.seq.len() {
                let b = win.seq[k as usize];
                if let Some(off) = ref_off {
                    cur.shared[off] = b;
                    cur.alleles[0][0] = b;
                }
            }
            if w.write(h, &mut cur).is_err() {
                return werr(w);
            }
            pos += 1;
        }
    }
    finish(&src, w)
}
