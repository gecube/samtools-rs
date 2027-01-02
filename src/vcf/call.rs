//! bcftools 1.25 vcfcall.c: `bcftools call` with the multiallelic caller (-m), gVCF blocks (--gvcf), ploidy
//! (--ploidy, --ploidy-file, -S), site filters (-v, -V, -T) and -C alleles. The consensus caller (-c) is not ported.

use super::bcfupd::*;
use super::cmd::{append_version, fail, getopt, o, read_list, Opt, Source};
use super::gvcf::Gvcf;
use super::hdr::*;
use super::io::{IndexFmt, Writer};
use super::mcall::*;
use super::ploidy::Ploidy;
use super::rec::*;
use super::regidx::RegIdx;
use std::collections::HashMap;
use std::io::Read;

const CF_INS_MISSED: u32 = 1 << 1;
const CF_CCALL: u32 = 1 << 2;
const CF_ACGT_ONLY: u32 = 1 << 6;
const CF_QCALL: u32 = 1 << 7;
const CF_MCALL: u32 = 1 << 11;
const CF_NO_INDEL: u32 = 1 << 9;
const CF_INDEL_ONLY: u32 = 1 << 14;

const PLOIDY_PREDEFS: &[(&str, &str, &str)] = &[
    (
        "GRCh37",
        "Human Genome reference assembly GRCh37 / hg19",
        "X 1 60000 M 1\nX 2699521 154931043 M 1\nY 1 59373566 M 1\nY 1 59373566 F 0\nMT 1 16569 M 1\nMT 1 16569 F 1\nchrX 1 60000 M 1\nchrX 2699521 154931043 M 1\nchrY 1 59373566 M 1\nchrY 1 59373566 F 0\nchrM 1 16569 M 1\nchrM 1 16569 F 1\n*  * *     M 2\n*  * *     F 2\n",
    ),
    (
        "GRCh38",
        "Human Genome reference assembly GRCh38 / hg38",
        "X 1 9999 M 1\nX 2781480 155701381 M 1\nY 1 57227415 M 1\nY 1 57227415 F 0\nMT 1 16569 M 1\nMT 1 16569 F 1\nchrX 1 9999 M 1\nchrX 2781480 155701381 M 1\nchrY 1 57227415 M 1\nchrY 1 57227415 F 0\nchrM 1 16569 M 1\nchrM 1 16569 F 1\n*  * *     M 2\n*  * *     F 2\n",
    ),
    ("X", "Treat male samples as haploid and female as diploid regardless of the chromosome name", "*  * *     M 1\n*  * *     F 2\n"),
    ("Y", "Treat male samples as haploid and female as no-copy, regardless of the chromosome name", "*  * *     M 1\n*  * *     F 0\n"),
    ("1", "Treat all samples as haploid", "*  * *     * 1\n"),
    ("2", "Treat all samples as diploid", "*  * *     * 2\n"),
];

const USAGE: &str = "\nAbout:   SNP/indel variant calling from VCF/BCF. To be used in conjunction with bcftools mpileup.\n         This command replaces the former \"bcftools view\" caller. Some of the original\n         functionality has been temporarily lost in the process of transition to htslib,\n         but will be added back on popular demand. The original calling model can be\n         invoked with the -c option.\nUsage:   bcftools call [options] <in.vcf.gz>\n\nFile format options:\n       --no-version                Do not append version and command line to the header\n   -o, --output FILE               Write output to a file [standard output]\n   -O, --output-type b|u|z|v       Output type: 'b' compressed BCF; 'u' uncompressed BCF; 'z' compressed VCF; 'v' uncompressed VCF [v]\n   -O, --output-type u|b|v|z[0-9]  u/b: un/compressed BCF, v/z: un/compressed VCF, 0-9: compression level [v]\n       --ploidy ASSEMBLY[?]        Predefined ploidy, 'list' to print available settings, append '?' for details [2]\n       --ploidy-file FILE          Space/tab-delimited list of CHROM,FROM,TO,SEX,PLOIDY\n   -r, --regions REGION            Restrict to comma-separated list of regions\n   -R, --regions-file FILE         Restrict to regions listed in a file\n       --regions-overlap 0|1|2     Include if POS in the region (0), record overlaps (1), variant overlaps (2) [1]\n   -s, --samples LIST              List of samples to include [all samples]\n   -S, --samples-file FILE         PED file or a file with an optional column with sex (see man page for details) [all samples]\n   -t, --targets REGION            Similar to -r but streams rather than index-jumps\n   -T, --targets-file FILE         Similar to -R but streams rather than index-jumps\n       --threads INT               Use multithreading with INT worker threads [0]\n\nInput/output options:\n   -A, --keep-alts                 Keep all possible alternate alleles at variant sites\n   -*, --keep-unseen-allele        Keep the unobserved allele <*> or <NON_REF>\n   -a, --annotate LIST             Optional tags to output (lowercase allowed); '?' to list available tags\n   -F, --prior-freqs AN,AC         Use prior allele frequencies, determined from these pre-filled tags\n   -G, --group-samples FILE|-      Group samples by population (file with \"sample\\tgroup\") or \"-\" for single-sample calling.\n                                   This requires FORMAT/QS or other Number=R,Type=Integer tag such as FORMAT/AD\n       --group-samples-tag TAG     The tag to use with -G, by default FORMAT/QS and FORMAT/AD are checked automatically\n   -g, --gvcf INT,[...]            Group non-variant sites into gVCF blocks by minimum per-sample DP\n   -i, --insert-missed             Output also sites missed by mpileup but present in -T\n   -M, --keep-masked-ref           Keep sites with masked reference allele (REF=N)\n   -V, --skip-variants TYPE        Skip indels/snps\n   -v, --variants-only             Output variant sites only\n       --verbosity INT             Verbosity level\n   -W, --write-index[=FMT]         Automatically index the output files [off]\n\nConsensus/variant calling options:\n   -c, --consensus-caller          The original calling method (conflicts with -m)\n   -C, --constrain STR             One of: alleles, trio (see manual)\n   -m, --multiallelic-caller       Alternative model for multiallelic and rare-variant calling (conflicts with -c)\n   -n, --novel-rate FLOAT,[...]    Likelihood of novel mutation for constrained trio calling, see man page for details [1e-8,1e-9,1e-9]\n   -p, --pval-threshold FLOAT      Variant if P(ref|D)<FLOAT with -c [0.5]\n   -P, --prior FLOAT               Mutation rate (use bigger for greater sensitivity), use with -m [1.1e-3]\n\nExample:\n   # See also http://samtools.github.io/bcftools/howtos/variant-calling.html\n   bcftools mpileup -Ou -f reference.fa alignments.bam | bcftools call -mv -Ob -o calls.bcf\n\n";

unsafe extern "C" {
    fn isatty(fd: i32) -> i32;
    fn signal(sig: i32, handler: usize) -> usize;
    fn raise(sig: i32) -> i32;
}

/// Where bcftools dereferences a pointer it never allocated: the C program dies of SIGSEGV (status 139 in a
/// shell), without flushing what htslib had buffered.
pub fn segfault() -> ! {
    // SAFETY: restores the default action for SIGSEGV and raises it; the process ends here.
    unsafe {
        signal(11, 0);
        raise(11);
    }
    std::process::abort()
}

/// A text file, gunzipped when it is gzip (hts_open + hts_getline read either).
pub fn read_text_file(fname: &str) -> Option<Vec<u8>> {
    let raw = std::fs::read(fname).ok()?;
    if raw.len() >= 2 && raw[0] == 0x1f && raw[1] == 0x8b {
        let mut g = crate::textin::Gunzip::new(std::io::Cursor::new(raw)).ok()?;
        let mut out = Vec::new();
        g.read_to_end(&mut out).ok()?;
        return Some(out);
    }
    Some(raw)
}

fn is_space(c: u8) -> bool {
    super::hdr::is_space(c)
}

/// -T sites (tgt_als_t when -C alleles): CHROM, POS and the alleles.
#[derive(Clone, Default)]
struct TgtAls {
    alleles: Vec<Vec<u8>>,
    used: bool,
}

/// tgt_parse: Ok(None) skips (a comment), Err(()) is a parse error (-2).
fn tgt_parse(line: &[u8], with_als: bool) -> Result<Option<(Vec<u8>, u32, TgtAls)>, String> {
    let lossy = String::from_utf8_lossy(line).into_owned();
    let mut ss = 0;
    while ss < line.len() && is_space(line[ss]) {
        ss += 1;
    }
    if ss >= line.len() {
        eprintln!("Could not parse the line: {}", lossy);
        return Err(String::new());
    }
    if line[ss] == b'#' {
        return Ok(None);
    }
    let mut se = ss;
    while se < line.len() && !is_space(line[se]) {
        se += 1;
    }
    let chr = line[ss..se].to_vec();
    if se >= line.len() {
        eprintln!("Could not parse the line: {}", lossy);
        return Err(String::new());
    }
    let ss = se + 1;
    let (v, n) = super::regidx::strtod_prefix(&line[ss.min(line.len())..]);
    if n == 0 {
        eprintln!("Could not parse tab line: {}", lossy);
        return Err(String::new());
    }
    let mut beg = super::regidx::d2u32(v);
    if beg == 0 {
        eprintln!("Could not parse tab line, expected 1-based coordinate: {}", lossy);
        return Err(String::new());
    }
    beg -= 1;
    let mut als = TgtAls::default();
    if !with_als {
        return Ok(Some((chr, beg, als)));
    }
    let se = ss + n;
    let mut ss = (se + 1).min(line.len());
    if se >= line.len() {
        ss = line.len();
    }
    while ss < line.len() {
        let mut se = ss;
        while se < line.len() && line[se] != b',' && !is_space(line[se]) {
            se += 1;
        }
        als.alleles.push(line[ss..se].to_vec());
        ss = se + 1;
        if se >= line.len() || is_space(line[se]) {
            break;
        }
    }
    if als.alleles.len() < 2 {
        return Err(format!(
            "Unable to parse the -T file; expected CHROM\\tPOS\\tREF,ALT with -C alleles but found instead:\n\t{}\n",
            lossy
        ));
    }
    Ok(Some((chr, beg, als)))
}

struct Targets {
    idx: RegIdx<TgtAls>,
}

impl Targets {
    fn load(fname: &str, with_als: bool) -> Result<Targets, String> {
        let mut idx = RegIdx::new();
        let Some(data) = read_text_file(fname) else {
            return Err(format!("Failed to read the targets: {}\n", fname));
        };
        let mut lines: Vec<&[u8]> = data.split(|&c| c == b'\n').collect();
        if data.last() == Some(&b'\n') {
            lines.pop();
        }
        for l in lines {
            let l = l.strip_suffix(b"\r").unwrap_or(l);
            if l.is_empty() {
                break;
            }
            match tgt_parse(l, with_als) {
                Ok(None) => {}
                Ok(Some((chr, beg, als))) => idx.push(&chr, beg, beg, als),
                Err(e) => {
                    if !e.is_empty() {
                        return Err(e);
                    }
                    return Err(format!("Failed to read the targets: {}\n", fname));
                }
            }
        }
        idx.finish();
        Ok(Targets { idx })
    }

    /// The -T sites at exactly this position (indexes into the sequence's list).
    fn at(&self, chr: &[u8], pos: i64) -> (usize, Vec<usize>) {
        let p = pos as u32;
        let (iseq, ov) = self.idx.overlaps(chr, p, p);
        if ov.is_empty() {
            return (iseq, ov);
        }
        let l = &self.idx.seqs[iseq];
        (iseq, ov.into_iter().filter(|&i| l.regs[i].0 as i64 == pos).collect())
    }
}

struct Args {
    flag: u32,
    output_type: char,
    clevel: i32,
    output_fname: String,
    index: Option<IndexFmt>,
    samples_fname: Option<String>,
    samples_is_file: bool,
    regions: String,
    regions_is_file: bool,
    regions_overlap: u8,
    targets: Option<String>,
    samples_map: Option<Vec<usize>>,
    nsamples: usize,
    sample2sex: Vec<i32>,
    sex2ploidy: Vec<i32>,
    sex2ploidy_prev: Vec<i32>,
    nsex: usize,
    record_cmd_line: bool,
    n_threads: i32,
}

/// parse_ped_samples: the "name sex" lines, or None when this is not a PED file.
fn parse_ped_samples(ploidy: &Ploidy, vals: &[Vec<u8>], nfams: &mut usize) -> Result<Option<Vec<Vec<u8>>>, String> {
    let mut lines: Vec<Vec<u8>> = Vec::new();
    let mut name2idx: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut add = |lines: &mut Vec<Vec<u8>>, name: &[u8], sex: &[u8]| {
        if name2idx.contains_key(name) {
            return;
        }
        let mut l = name.to_vec();
        l.push(b' ');
        l.extend_from_slice(sex);
        lines.push(l);
        name2idx.insert(name.to_vec(), lines.len() - 1);
    };
    let mut i = 0;
    while i < vals.len() {
        let s = &vals[i];
        // columns split at the first whitespace of each run (later runs are part of the next column's prefix)
        let mut starts: Vec<usize> = Vec::new();
        let mut ends: Vec<usize> = Vec::new();
        let mut t = 0;
        while t < s.len() && starts.len() < 5 {
            if is_space(s[t]) {
                ends.push(t);
                t += 1;
                while t < s.len() && is_space(s[t]) {
                    t += 1;
                }
                starts.push(t);
                continue;
            }
            t += 1;
        }
        if starts.len() < 4 {
            break;
        }
        let col = |k: usize| -> &[u8] {
            let b = starts[k];
            let e = ends.iter().copied().find(|&e| e >= b).unwrap_or(s.len());
            &s[b..e]
        };
        let name = col(0).to_vec();
        let father = col(1).to_vec();
        let mother = col(2).to_vec();
        let mut sex = col(3).to_vec();
        if ploidy.sex2id(&sex) < 0 {
            if sex == b"1" && ploidy.sex2id(b"M") >= 0 {
                sex = b"M".to_vec();
            } else if sex == b"2" && ploidy.sex2id(b"F") >= 0 {
                sex = b"F".to_vec();
            } else {
                return Err(format!(
                    "[E::parse_ped_samples] The sex \"{}\" has not been declared in --ploidy/--ploidy-file\n",
                    String::from_utf8_lossy(&sex)
                ));
            }
        }
        add(&mut lines, &name, &sex);
        if father != b"0" && mother != b"0" {
            *nfams += 1;
            add(&mut lines, &father, b"M");
            add(&mut lines, &mother, b"F");
        }
        i += 1;
    }
    if i != vals.len() {
        return Ok(None);
    }
    Ok(Some(lines))
}

/// set_samples
fn set_samples(args: &mut Args, ploidy: &mut Ploidy, hdr: &Header, fname: &str, is_file: bool) -> Result<Vec<Vec<u8>>, String> {
    let (negate, fname) = match fname.strip_prefix('^') {
        Some(f) => (true, f),
        None => (false, fname),
    };
    let Some(mut lines) = read_list(fname, is_file) else {
        return Err(format!("Could not read the file: {}\n", fname));
    };
    let mut nfams = 0;
    match parse_ped_samples(ploidy, &lines, &mut nfams)? {
        Some(s) if !s.is_empty() => lines = s,
        _ => {
            if is_file {
                eprintln!("Note: could not parse as PED: {}", fname);
            }
        }
    }
    let nhdr = hdr.n_samples();
    let mut samples_map = vec![0usize; nhdr];
    args.sample2sex = vec![ploidy.nsex as i32 - 1; nhdr];
    let mut old2new = vec![-1i64; nhdr];
    let mut nsmpl = 0usize;
    let mut map_needed = false;
    if !negate {
        for i in 0..lines.len() {
            let l = lines[i].clone();
            let mut ss = 0;
            while ss < l.len() && is_space(l[ss]) {
                ss += 1;
            }
            if ss >= l.len() {
                return Err(format!("Could not parse: {}\n", String::from_utf8_lossy(&l)));
            }
            if l[ss] == b'#' {
                continue;
            }
            let mut se = ss;
            while se < l.len() && !is_space(l[se]) {
                se += 1;
            }
            let name = l[ss..se].to_vec();
            lines[i] = name.clone(); // *se = 0, before the lookup
            let ismpl = hdr.sample_index(&name);
            if ismpl < 0 {
                eprintln!("Warning: No such sample in the VCF: {}", String::from_utf8_lossy(&name));
                continue;
            }
            let ismpl = ismpl as usize;
            if old2new[ismpl] != -1 {
                eprintln!("Warning: The sample is listed multiple times: {}", String::from_utf8_lossy(&name));
                continue;
            }
            let mut ss = if se < l.len() { se + 1 } else { se };
            while ss < l.len() && is_space(l[ss]) {
                ss += 1;
            }
            let sex: Vec<u8> = if ss >= l.len() { b"2".to_vec() } else { l[ss..].to_vec() };
            if ploidy.sex2id(&sex) < 0 {
                if sex.len() == 1 && (sex[0] == b'0' || sex[0] == b'1' || sex[0] == b'2') {
                    args.sample2sex[nsmpl] = -((sex[0] - b'0') as i32);
                } else {
                    return Err(format!(
                        "[E::set_samples] The sex \"{}\" has not been declared in --ploidy/--ploidy-file\n",
                        String::from_utf8_lossy(&sex)
                    ));
                }
            } else {
                args.sample2sex[nsmpl] = ploidy.add_sex(&sex) as i32;
            }
            if ismpl != nsmpl {
                map_needed = true;
            }
            samples_map[nsmpl] = ismpl;
            old2new[ismpl] = nsmpl as i64;
            nsmpl += 1;
        }
        if nsmpl != nhdr {
            map_needed = true;
        }
    } else {
        let mut keep = vec![true; nhdr];
        for l in &lines {
            let mut ss = 0;
            while ss < l.len() && is_space(l[ss]) {
                ss += 1;
            }
            if ss >= l.len() {
                return Err(format!("Could not parse: {}\n", String::from_utf8_lossy(l)));
            }
            if l[ss] == b'#' {
                continue;
            }
            let mut se = ss;
            while se < l.len() && !is_space(l[se]) {
                se += 1;
            }
            let ismpl = hdr.sample_index(&l[ss..se]);
            if ismpl < 0 {
                eprintln!("Warning: No such sample in the VCF: {}", String::from_utf8_lossy(&l[ss..se]));
                continue;
            }
            keep[ismpl as usize] = false;
        }
        lines = Vec::new();
        for i in 0..nhdr {
            if !keep[i] {
                continue;
            }
            lines.push(hdr.samples[i].clone());
            samples_map[nsmpl] = i;
            nsmpl += 1;
        }
        map_needed = true;
    }
    args.samples_map = if map_needed { Some(samples_map) } else { None };
    args.nsamples = nsmpl;
    Ok(lines)
}

/// init_ploidy: a predefined ploidy by its alias; the listing (and exit -1) otherwise.
fn init_ploidy(alias: &str) -> Result<Ploidy, i32> {
    let (alias, detailed) = match alias.strip_suffix('?') {
        Some(a) => (a, true),
        None => (alias, false),
    };
    let found = PLOIDY_PREDEFS.iter().find(|p| p.0.eq_ignore_ascii_case(alias));
    match found {
        None => {
            let mut s = String::from("\nPRE-DEFINED PLOIDY FILES\n\n");
            s += " * Columns are: CHROM,FROM,TO,SEX,PLOIDY\n";
            s += " * Coordinates are 1-based inclusive.\n";
            s += " * A '*' means any value not otherwise defined.\n\n";
            for p in PLOIDY_PREDEFS {
                s += &format!("{}\n   .. {}\n\n", p.0, p.1);
                if detailed {
                    s += &format!("{}\n", p.2);
                }
            }
            s += "Run as --ploidy <alias> (e.g. --ploidy GRCh37).\n";
            s += "To see the detailed ploidy definition, append a question mark (e.g. --ploidy GRCh37?).\n\n";
            eprint!("{}", s);
            Err(255)
        }
        Some(p) if detailed => {
            eprint!("{}", p.2);
            Err(255)
        }
        Some(p) => Ploidy::from_string(p.2.as_bytes(), 2).map_err(|e| fail(&e)),
    }
}

/// set_wmode: the file name's extension wins over -O.
fn wmode(output_type: char, fname: &str, clevel: i32) -> Result<(char, i32), String> {
    super::cmd::set_wmode(output_type, fname, clevel)
}

fn parse_output_tags(s: &str) -> Result<u32, ()> {
    let mut flag = 0;
    for t in s.split(',') {
        let tl = t.len();
        let m = |x: &str| tl <= x.len() && x[..tl].eq_ignore_ascii_case(t);
        if m("GQ") || m("FORMAT/GQ") || m("FMT/GQ") {
            flag |= CALL_FMT_GQ;
        } else if m("GP") || m("FORMAT/GP") || m("FMT/GP") {
            flag |= CALL_FMT_GP;
        } else if m("PV4") || m("INFO/PV4") {
            flag |= CALL_FMT_PV4;
        } else {
            eprintln!("Could not parse \"{}\"", s);
            return Err(());
        }
    }
    Ok(flag)
}

pub fn main_call(argv: &[String]) -> i32 {
    match run(argv, None) {
        Ok(c) => c,
        Err(e) => fail(&e),
    }
}

/// call's input: a VCF/BCF file or stream, or (bcftools mpileup-call) mpileup's records handed over in memory.
pub enum Input {
    File(Source),
    Fused(super::fuse::FusedIn),
}

/// What Input::next found.
pub enum Next {
    Rec,
    /// A SNP site the fused mpileup knows to end in a reference gVCF block (SAMTOOLS_RS_ACCEL=gvcf): FusedIn::site.
    Ref,
    Eof,
}

impl Input {
    pub fn header(&self) -> &Header {
        match self {
            Input::File(s) => &s.r.header,
            Input::Fused(f) => &f.header,
        }
    }
    pub fn header_mut(&mut self) -> &mut Header {
        match self {
            Input::File(s) => &mut s.r.header,
            Input::Fused(f) => &mut f.header,
        }
    }
    fn next(&mut self, rec: &mut Record) -> Next {
        match self {
            Input::File(s) => {
                if s.next(rec) {
                    Next::Rec
                } else {
                    Next::Eof
                }
            }
            Input::Fused(f) => f.next(rec),
        }
    }
}

fn usage() -> Result<i32, String> {
    eprint!("{}", USAGE);
    Ok(255)
}

/// bcftools call; `fused`: the in-memory input of mpileup-call (its header comes first, then the records).
pub fn run(argv: &[String], fused: Option<&mut super::fuse::CallLink>) -> Result<i32, String> {
    const OPTS: &[Opt] = &[
        o(b'h', "help", false),
        o(b'?', "", false),
        o(b'f', "format-fields", true),
        o(b'a', "annotate", true),
        o(b'F', "prior-freqs", true),
        o(b'g', "gvcf", true),
        o(b'G', "group-samples", true),
        o(0, "group-samples-tag", true),
        o(b'o', "output", true),
        o(b'O', "output-type", true),
        o(b'r', "regions", true),
        o(b'R', "regions-file", true),
        o(0, "regions-overlap", true),
        o(b's', "samples", true),
        o(b'S', "samples-file", true),
        o(b't', "targets", true),
        o(b'T', "targets-file", true),
        o(0, "threads", true),
        o(b'A', "keep-alts", false),
        o(b'*', "keep-unseen-allele", false),
        o(b'i', "insert-missed", false),
        o(b'N', "skip-Ns", false),
        o(b'M', "keep-masked-refs", false),
        o(b'V', "skip-variants", true),
        o(b'v', "variants-only", false),
        o(b'c', "consensus-caller", false),
        o(b'C', "constrain", true),
        o(b'm', "multiallelic-caller", false),
        o(b'p', "pval-threshold", true),
        o(b'P', "prior", true),
        o(b'n', "novel-rate", true),
        o(0, "ploidy", true),
        o(0, "ploidy-file", true),
        o(b'X', "chromosome-X", false),
        o(b'Y', "chromosome-Y", false),
        o(0, "no-version", false),
        o(b'W', "write-index", false),
        o(0, "verbosity", true),
    ];
    let (ps, rest) = match getopt(&argv[1..], OPTS) {
        Ok(x) => x,
        Err(e) => {
            eprint!("{}", e);
            return usage();
        }
    };
    let mut a = Args {
        flag: CF_ACGT_ONLY,
        output_type: 'v',
        clevel: -1,
        output_fname: "-".into(),
        index: None,
        samples_fname: None,
        samples_is_file: false,
        regions: String::new(),
        regions_is_file: false,
        regions_overlap: 1,
        targets: None,
        samples_map: None,
        nsamples: 0,
        sample2sex: Vec::new(),
        sex2ploidy: Vec::new(),
        sex2ploidy_prev: Vec::new(),
        nsex: 0,
        record_cmd_line: true,
        n_threads: 0,
    };
    let mut aux_flag: u32 = 0;
    let mut output_tags: u32 = 0;
    let mut theta: f64 = 1.1e-3;
    let mut ploidy_fname: Option<String> = None;
    let mut ploidy_alias: Option<String> = None;
    let mut gvcf: Option<Gvcf> = None;
    let mut sample_groups: Option<String> = None;
    let mut prior_an = false;
    for (n, v) in ps {
        match n.as_str() {
            "ploidy-file" => ploidy_fname = Some(v),
            "ploidy" => ploidy_alias = Some(v),
            "X" => {
                ploidy_alias = Some("X".into());
                eprintln!("Warning: -X will be deprecated, please use --ploidy instead.");
            }
            "Y" => {
                ploidy_alias = Some("Y".into());
                eprintln!("Warning: -Y will be deprecated, please use --ploidy instead.");
            }
            "G" => sample_groups = Some(v),
            "group-samples-tag" => {}
            "f" | "a" => {
                if n == "f" {
                    eprintln!("Warning: -f, --format-fields will be deprecated, please use -a, --annotate instead.");
                }
                if v.starts_with('?') {
                    eprint!("\nOptional INFO annotations available with -m (\"INFO/\" prefix is optional):\n  INFO/PV4   .. P-values for strand bias, baseQ bias, mapQ bias and tail distance bias (Number=4,Type=Float)\n\nOptional FORMAT annotations available with -m (\"FORMAT/\" prefix is optional):\n  FORMAT/GQ  .. Phred-scaled genotype quality (Number=1,Type=Integer)\n  FORMAT/GP  .. Phred-scaled genotype posterior probabilities (Number=G,Type=Float)\n\n");
                    return Ok(1);
                }
                match parse_output_tags(&v) {
                    Ok(f) => output_tags |= f,
                    Err(()) => return Ok(1),
                }
            }
            "M" => a.flag &= !CF_ACGT_ONLY,
            "N" => a.flag |= CF_ACGT_ONLY,
            "A" => aux_flag |= CALL_KEEPALT,
            "*" => aux_flag |= CALL_KEEP_UNSEEN,
            "c" => a.flag |= CF_CCALL,
            "i" => a.flag |= CF_INS_MISSED,
            "v" => aux_flag |= CALL_VARONLY,
            "F" => {
                if !v.contains(',') {
                    return Err(format!("Expected two tags with -F (e.g. AN,AC), got \"{}\"\n", v));
                }
                prior_an = true;
            }
            "g" => match Gvcf::new(&v) {
                Some(g) => gvcf = Some(g),
                None => return Err(format!("Could not parse: --gvcf {}\n", v)),
            },
            "o" => a.output_fname = v,
            "O" => {
                let b = v.as_bytes();
                match b.first() {
                    Some(b'b') => a.output_type = 'b',
                    Some(b'u') => a.output_type = 'u',
                    Some(b'z') => a.output_type = 'z',
                    Some(b'v') => a.output_type = 'v',
                    _ => match v.parse::<i32>() {
                        Ok(l) if (0..=9).contains(&l) => a.clevel = l,
                        _ => return Err(format!("The output type \"{}\" not recognised\n", v)),
                    },
                }
                if b.len() > 1 {
                    match v[1..].parse::<i32>() {
                        Ok(l) if (0..=9).contains(&l) => a.clevel = l,
                        _ => return Err(format!("Could not parse argument: --compression-level {}\n", &v[1..])),
                    }
                }
            }
            "C" => {
                if v.eq_ignore_ascii_case("alleles") {
                    aux_flag |= CALL_CONSTR_ALLELES;
                } else if v.eq_ignore_ascii_case("trio") {
                    aux_flag |= CALL_CONSTR_TRIO;
                } else {
                    return Err(format!("Unknown argument to -C: \"{}\"\n", v));
                }
            }
            "V" => {
                if v.eq_ignore_ascii_case("snps") {
                    a.flag |= CF_INDEL_ONLY;
                } else if v.eq_ignore_ascii_case("indels") {
                    a.flag |= CF_NO_INDEL;
                } else {
                    return Err(format!("Unknown skip category \"{}\" (-S argument must be \"snps\" or \"indels\")\n", v));
                }
            }
            "m" => a.flag |= CF_MCALL,
            "p" => {
                if v.parse::<f64>().is_err() {
                    return Err(format!("Could not parse: --pval-threshold {}\n", v));
                }
            }
            "P" => match v.trim_start().parse::<f64>() {
                Ok(x) => theta = x,
                Err(_) => return Err(format!("Could not parse, expected float argument: -P {}\n", v)),
            },
            "n" => {}
            "r" => (a.regions, a.regions_is_file) = (v, false),
            "R" => (a.regions, a.regions_is_file) = (v, true),
            "t" | "T" => a.targets = Some(v),
            "s" => (a.samples_fname, a.samples_is_file) = (Some(v), false),
            "S" => (a.samples_fname, a.samples_is_file) = (Some(v), true),
            "threads" => a.n_threads = crate::getopt::strtol(v.as_bytes(), 0).0 as i32,
            "no-version" => a.record_cmd_line = false,
            "regions-overlap" => a.regions_overlap = super::cmd::parse_overlap(&n, &v)?,
            "W" => a.index = Some(IndexFmt::parse(&v)?),
            "verbosity" => super::cmd::apply_verbosity(&v)?,
            _ => return usage(),
        }
    }

    let mut ploidy: Option<Ploidy> = None;
    if let Some(f) = &ploidy_fname {
        ploidy = Ploidy::from_file(f, 2)?;
    } else if let Some(al) = &ploidy_alias {
        match init_ploidy(al) {
            Ok(p) => ploidy = Some(p),
            Err(c) => return Ok(c),
        }
    }

    let bcf_fname = match rest.first() {
        Some(_) if fused.is_some() => {
            return Err("mpileup-call: the call part takes no input file (its input is mpileup's output)\n".into());
        }
        Some(f) => f.clone(),
        None if fused.is_some() => "-".to_string(),
        None => {
            // SAFETY: isatty on the standard input descriptor.
            if unsafe { isatty(0) } == 0 {
                "-".to_string()
            } else {
                return usage();
            }
        }
    };

    if gvcf.is_none() && aux_flag & CALL_VARONLY == 0 && a.flag & CF_MCALL != 0 {
        eprintln!("Warning: `bcftools call -m` emits all callable sites, not just variants; use -v for variants only");
    }
    if ploidy_fname.is_none() && ploidy_alias.is_none() {
        if !a.samples_is_file {
            eprintln!("Note: none of --samples-file, --ploidy or --ploidy-file given, assuming all sites are diploid");
        }
        ploidy = Some(Ploidy::from_string(b"* * * 0 0\n* * * 1 1\n* * * 2 2\n", 2)?);
    }
    let Some(mut ploidy) = ploidy else { return Err("Could not initialize ploidy\n".into()) };
    let nmodes = (a.flag & CF_CCALL != 0) as i32 + (a.flag & CF_MCALL != 0) as i32 + (a.flag & CF_QCALL != 0) as i32;
    if nmodes > 1 {
        return Err("Only one of -c or -m options can be given\n".into());
    }
    if nmodes == 0 {
        return Err("Expected -c or -m option\n".into());
    }
    if a.flag & CF_CCALL != 0 && gvcf.is_some() {
        return Err("gvcf -g option not functional with -c calling mode yet\n".into());
    }
    if aux_flag & CALL_CONSTR_ALLELES != 0 {
        if a.targets.is_none() {
            return Err("Expected -t or -T with \"-C alleles\"\n".into());
        }
        if a.flag & CF_MCALL == 0 {
            return Err("The \"-C alleles\" mode requires -m\n".into());
        }
    }
    if a.flag & CF_INS_MISSED != 0 && aux_flag & CALL_CONSTR_ALLELES == 0 {
        return Err("The -i option requires -C alleles\n".into());
    }
    if aux_flag & CALL_VARONLY != 0 && gvcf.is_some() {
        return Err("The two options cannot be combined: --variants-only and --gvcf\n".into());
    }
    if sample_groups.is_some() && a.flag & CF_MCALL == 0 {
        return Err("The -G feature is supported only with the -m calling mode\n".into());
    }
    if a.flag & CF_CCALL != 0 {
        return Err("The consensus caller (-c) is not supported by this port\n".into());
    }
    if output_tags & CALL_FMT_PV4 != 0 {
        return Err("INFO/PV4 (-a PV4) is not supported by this port\n".into());
    }
    if sample_groups.is_some() || prior_an || a.flag & CF_INS_MISSED != 0 {
        return Err("This option (-G, -F or -i) is not supported by this port\n".into());
    }

    // init_data
    let with_als = aux_flag & CALL_CONSTR_ALLELES != 0;
    let targets = match &a.targets {
        Some(t) => Some(Targets::load(t, with_als)?),
        None => None,
    };
    let mut fused = fused;
    let mut src = match fused.as_deref_mut() {
        Some(link) => {
            // the BCF stream's header (as bcf_hdr_read parses it); none: mpileup stopped before its output
            let Some(fin) = link.open() else { return Ok(super::fuse::NO_INPUT) };
            if !a.regions.is_empty() {
                // bcf_sr_set_regions on a stream: there is no index to jump with
                return Err("Failed to read from standard input: could not load index\n".into());
            }
            Input::Fused(fin)
        }
        None => match Source::open(&bcf_fname, &a.regions, a.regions_is_file, "", false) {
            Ok(mut s) => {
                s.r.inflate_on(a.n_threads);
                s.reg_overlap = a.regions_overlap;
                Input::File(s)
            }
            Err(e) => {
                let e = if bcf_fname == "-" { e.replacen("Failed to read from -:", "Failed to read from standard input:", 1) } else { e };
                return Err(format!("{}\n", e));
            }
        },
    };
    let mut samples: Vec<Vec<u8>> = Vec::new();
    if let Some(sf) = a.samples_fname.clone() {
        let h = src.header().clone();
        let is_file = a.samples_is_file;
        samples = set_samples(&mut a, &mut ploidy, &h, &sf, is_file)?;
        if aux_flag & CALL_CONSTR_TRIO != 0 {
            return Err("todo: constrained trio calling temporarily disabled\n".into());
        }
    }
    let mut call = Call::new(aux_flag, output_tags, theta);
    a.nsex = ploidy.nsex;
    a.sex2ploidy = vec![0; a.nsex];
    a.sex2ploidy_prev = vec![0; a.nsex];
    if a.nsamples == 0 {
        a.nsamples = src.header().n_samples();
        a.sample2sex = vec![a.nsex as i32 - 1; a.nsamples];
    }
    if a.nsamples > 0 {
        let pmax = ploidy.max_ploidy();
        call.ploidy = vec![pmax as u8; a.nsamples];
        for x in a.sex2ploidy_prev.iter_mut() {
            *x = pmax;
        }
        for i in 0..a.nsamples {
            if a.sample2sex[i] >= a.nsex as i32 {
                a.sample2sex[i] = a.nsex as i32 - 1;
            }
        }
    }
    if gvcf.is_some() {
        let h = src.header();
        let id = h.id(b"DP");
        if id < 0 || !idinfo_exists(h, HL_FMT, id) {
            return Err("--gvcf output mode requires FORMAT/DP tag, which is not present in the input header\n".into());
        }
        Gvcf::update_header(src.header_mut());
    }
    let mut hdr: Header;
    if let Some(map) = a.samples_map.as_mut() {
        // bcf_hdr_subset: the header text up to the first sample column, the listed samples found in it (imap
        // recomputed by name), parsed again
        let base = src.header();
        let txt = base.format(true);
        let n = a.nsamples;
        let mut s: Vec<u8>;
        let mut seen: HashMap<Vec<u8>, ()> = HashMap::new();
        if base.n_samples() > 0 {
            let chrom = txt.windows(7).rposition(|w| w == b"\n#CHROM").map(|i| i + 1).unwrap_or(0);
            let end = if n > 0 { 8 } else { 7 };
            // while ((p = strchr(p, '\t')) != 0 && i < end) ++i, ++p;
            let mut p = chrom;
            let mut i = 0;
            loop {
                match txt[p..].iter().position(|&c| c == b'\t') {
                    Some(k) => {
                        p += k;
                        if i >= end {
                            break;
                        }
                        i += 1;
                        p += 1;
                    }
                    None => break,
                }
            }
            if i != end {
                eprintln!("[E::bcf_hdr_subset] Wrong number of columns in header #CHROM line");
                return Err("Error occurred while subsetting samples\n".into());
            }
            s = txt[..p].to_vec();
            if map.len() < n {
                map.resize(n, 0);
            }
            for i in 0..n {
                // C reads args->samples[i] past the entries set_samples filled (all excluded): garbage
                let Some(nm) = samples.get(i).cloned() else { segfault() };
                if seen.contains_key(&nm) {
                    eprintln!("[E::bcf_hdr_subset] Duplicate sample name \"{}\"", String::from_utf8_lossy(&nm));
                    return Err("Error occurred while subsetting samples\n".into());
                }
                let im = base.sample_index(&nm);
                if im < 0 {
                    map[i] = usize::MAX;
                    continue;
                }
                map[i] = im as usize;
                s.push(b'\t');
                s.extend_from_slice(&nm);
                seen.insert(nm, ());
            }
        } else {
            s = txt.clone();
        }
        while let Some(&c) = s.last() {
            if c == 0 || c == b'\n' {
                s.pop();
            } else {
                break;
            }
        }
        s.push(b'\n');
        // bcf_hdr_parse_sample_line wants "\tFORMAT\t" after the mandatory columns (FORMAT without samples fails)
        {
            let chrom = s.windows(7).rposition(|w| w == b"\n#CHROM").map(|i| i + 1).unwrap_or(0);
            let line = &s[chrom..];
            let mand = b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
            if line.starts_with(mand) {
                let beg = &line[mand.len()..];
                if !beg.is_empty() && beg[0] != b'\n' && !beg.starts_with(b"\tFORMAT\t") {
                    eprintln!(
                        "[E::bcf_hdr_parse_sample_line] Could not parse the \"#CHROM..\" line, either FORMAT is missing or spaces are present instead of tabs:\n\t{}",
                        String::from_utf8_lossy(line)
                    );
                    return Err("Error occurred while subsetting samples\n".into());
                }
            }
        }
        let Some(nh) = Header::parse(&s) else { return Err("Error occurred while subsetting samples\n".into()) };
        for i in 0..n {
            if map[i] == usize::MAX {
                return Err(format!("No such sample: {}\n", String::from_utf8_lossy(&samples[i])));
            }
        }
        if nh.n_samples() == 0 {
            return Err("No matching sample found\n".into());
        }
        map.truncate(n);
        hdr = nh;
    } else {
        hdr = src.header().dup();
        if a.samples_fname.is_some() {
            for i in 0..a.nsamples {
                let Some(nm) = samples.get(i) else { segfault() };
                if hdr.sample_index(nm) < 0 {
                    return Err(format!("No such sample: {}\n", String::from_utf8_lossy(&samples[i])));
                }
            }
        }
    }

    let (mode, level) = wmode(a.output_type, &a.output_fname, a.clevel)?;
    // error() exits without hts_close: what htslib still had buffered never reaches the output, so the writer
    // is only closed on success (an early return leaves it unflushed).
    let mut w = std::mem::ManuallyDrop::new(match Writer::create(&a.output_fname, mode, level, a.n_threads) {
        Ok(w) => w,
        Err(e) => return Err(format!("Error: cannot write to \"{}\": {}\n", a.output_fname, e)),
    });

    call.init(&mut hdr);
    call.qs_id = hdr.id(b"QS");
    call.i16_id = hdr.id(b"I16");
    // bcf_hdr_remove(INFO/QS, INFO/I16): the lines go, the dictionary keeps the ids
    hdr.hrecs.retain(|r| {
        !(r.typ == HL_INFO as i32 && r.find_key(b"ID").map(|i| r.vals[i] == b"QS" || r.vals[i] == b"I16").unwrap_or(false))
    });
    call.ids = TagIds::new(&hdr);
    if let Some(g) = gvcf.as_mut() {
        g.set_ids(call.ids);
    }
    if a.record_cmd_line {
        append_version(&mut hdr, argv, "call");
    }
    w.will_index(a.index);
    if w.write_header(&hdr).is_err() {
        return Err(format!("[init_data] Error: cannot write the header to {}\n", a.output_fname));
    }
    w.init_index(&hdr, &a.output_fname, "-")?;

    let mut targets = targets;
    let mut rec = Record::default();
    let mut pending: Vec<Record> = Vec::new();
    // the in-memory input may take the gVCF fast path: it needs to know whether call's settings allow it
    if let Some(link) = fused.as_deref_mut() {
        let ok = gvcf.is_some()
            && aux_flag & (CALL_KEEP_UNSEEN | CALL_CONSTR_ALLELES | CALL_CONSTR_TRIO) == 0
            && targets.is_none()
            && a.samples_map.is_none()
            && a.nsamples == hdr.n_samples()
            && call.theta < 0.0;
        let cfg = super::fuse::FastCfg {
            drop_snps: a.flag & CF_INDEL_ONLY != 0,
            acgt_only: a.flag & CF_ACGT_ONLY != 0,
            gvcf: gvcf.as_ref().map(|g| g.clone_ranges()),
        };
        link.ready(if ok { Some(cfg) } else { None });
    }
    let mut gts: Vec<i32> = Vec::new();
    loop {
        // next_line
        let got = if with_als {
            match next_line_alleles(&mut src, targets.as_mut().unwrap(), &mut pending, &mut call, a.samples_map.as_deref()) {
                Some(r) => {
                    rec = r;
                    Next::Rec
                }
                None => Next::Eof,
            }
        } else {
            next_line(&mut src, targets.as_ref(), &mut rec, a.samples_map.as_deref())
        };
        match got {
            Next::Eof => break,
            Next::Rec => {}
            Next::Ref => {
                let Input::Fused(fin) = &src else { unreachable!() };
                let site = fin.site();
                // what the full path does with this REF-only SNP record (see fuse.rs): set_ploidy, then mcall's
                // REF-only genotypes (mcall_set_ref_genotypes) and the record taken into a gVCF block
                if a.nsex > 0 {
                    set_ploidy_at(&mut a, &ploidy, &hdr, site.rid, site.pos, &mut call.ploidy);
                }
                gts.clear();
                for s in 0..a.nsamples {
                    let ploidy = call.ploidy[s];
                    let missing = site.pl0[s] || ploidy == 0;
                    gts.push(if missing { 0 } else { 2 });
                    gts.push(if ploidy == 2 { if missing { 0 } else { 2 } } else { INT32_VEC_END });
                }
                gvcf.as_mut().unwrap().ref_site(&mut w, &hdr, site.rid, site.pos, site.refa, &site.dp, &gts)?;
                continue;
            }
        }
        if with_als && call_tgt_none(&call) {
            continue;
        }
        let is_indel = !is_snp(&rec);
        if a.flag & CF_INDEL_ONLY != 0 && !is_indel {
            continue;
        }
        if a.flag & CF_NO_INDEL != 0 && is_indel {
            continue;
        }
        if a.flag & CF_ACGT_ONLY != 0 && matches!(rec.alleles[0].first(), Some(b'N') | Some(b'n')) {
            continue;
        }
        call.unseen = 0;
        for i in 1..rec.n_allele {
            let al = &rec.alleles[i];
            let c = |k: usize| al.get(k).copied().unwrap_or(0);
            if c(0) == b'X' {
                call.unseen = i as u8;
                break;
            }
            if c(0) == b'<' {
                if c(1) == b'X' && c(2) == b'>' {
                    call.unseen = i as u8;
                    break;
                }
                if c(1) == b'*' && c(2) == b'>' {
                    call.unseen = i as u8;
                    break;
                }
            }
        }
        let is_ref = rec.n_allele == 1 || (rec.n_allele == 2 && call.unseen > 0);
        if is_ref && aux_flag & CALL_VARONLY != 0 {
            continue;
        }
        if a.nsex > 0 {
            set_ploidy(&mut a, &ploidy, &hdr, &rec, &mut call.ploidy);
        }
        let ret = call.mcall(&hdr, &mut rec)?;
        if ret == -1 {
            return Err("Something is wrong\n".into());
        } else if ret == -2 {
            continue;
        }
        if aux_flag & CALL_VARONLY != 0 && ret == 0 && gvcf.is_none() {
            continue;
        }
        let mut keep = true;
        if let Some(g) = gvcf.as_mut() {
            keep = g.write(&mut w, &hdr, Some(&mut rec), ret == 1)?;
        }
        if !keep {
            continue;
        }
        // bcf1_sync and rlen only for a record that goes out (gVCF blocks read the unpacked fields)
        finish(&hdr, &mut rec);
        if w.write(&hdr, &mut rec).is_err() {
            return Err(format!("[main_vcfcall] Error: failed to write to {}\n", a.output_fname));
        }
    }
    if let Some(g) = gvcf.as_mut() {
        g.write(&mut w, &hdr, None, false)?;
    }
    let w = std::mem::ManuallyDrop::into_inner(w).index_done(&format!("Error: close failed .. {}\n", a.output_fname))?;
    if w.close().is_err() {
        return Err(format!("[destroy_data] Error: close failed .. {}\n", a.output_fname));
    }
    Ok(0)
}

fn call_tgt_none(call: &Call) -> bool {
    call.tgt_als.is_none()
}

/// set_ploidy: the samples' ploidy at this position (updated only when the sexes' ploidy changed).
fn set_ploidy(a: &mut Args, ploidy: &Ploidy, h: &Header, rec: &Record, out: &mut [u8]) {
    set_ploidy_at(a, ploidy, h, rec.rid, rec.pos, out)
}

fn set_ploidy_at(a: &mut Args, ploidy: &Ploidy, h: &Header, rid: i32, pos: i64, out: &mut [u8]) {
    ploidy.query(h.ctg_name(rid), pos as i32 as u32, &mut a.sex2ploidy);
    let mut i = 0;
    while i < a.nsex {
        if a.sex2ploidy[i] != a.sex2ploidy_prev[i] {
            break;
        }
        i += 1;
    }
    if i == a.nsex {
        return;
    }
    for i in 0..a.nsamples {
        out[i] = if a.sample2sex[i] < 0 { (-a.sample2sex[i]) as u8 } else { a.sex2ploidy[a.sample2sex[i] as usize] as u8 };
    }
    std::mem::swap(&mut a.sex2ploidy, &mut a.sex2ploidy_prev);
}

/// next_line without -C alleles: the next record (at an exact -T position when -T is given), samples subset.
fn next_line(src: &mut Input, tg: Option<&Targets>, rec: &mut Record, map: Option<&[usize]>) -> Next {
    loop {
        match src.next(rec) {
            Next::Eof => return Next::Eof,
            Next::Ref => return Next::Ref,
            Next::Rec => {}
        }
        if let Some(t) = tg {
            let (_, hits) = t.at(src.header().ctg_name(rec.rid), rec.pos);
            if hits.is_empty() {
                continue;
            }
        }
        if let Some(m) = map {
            super::cmd::subset_fmt(rec, m);
        }
        rec.unpack();
        return Next::Rec;
    }
}

/// vcfcall.c is_indel (mpileup output: no MNPs, <*> only at SNP sites).
fn is_indel_als(als: &[Vec<u8>]) -> bool {
    if als.len() > 1 && als[1].first() == Some(&b'<') {
        return false;
    }
    for a in als {
        if a.first() == Some(&b'<') {
            continue;
        }
        if a.len() > 1 {
            return true;
        }
    }
    false
}

/// next_line with -C alleles: records at one position are buffered (vcfbuf) and the one best matching an unused
/// -T allele set is returned, with that set in call.tgt_als (None: no unused set left at this position).
fn next_line_alleles(src: &mut Input, tg: &mut Targets, buf: &mut Vec<Record>, call: &mut Call, map: Option<&[usize]>) -> Option<Record> {
    let nbuf = buf.len();
    let full = if nbuf <= 1 {
        false
    } else {
        let (a, b) = (&buf[0], &buf[nbuf - 1]);
        !(a.rid == b.rid && a.pos == b.pos)
    };
    if !full {
        loop {
            let mut rec = Record::default();
            match src.next(&mut rec) {
                Next::Rec => {}
                // no gVCF fast path with -C alleles
                Next::Ref | Next::Eof => break,
            }
            let (_, hits) = tg.at(src.header().ctg_name(rec.rid), rec.pos);
            if hits.is_empty() {
                continue;
            }
            if let Some(m) = map {
                super::cmd::subset_fmt(&mut rec, m);
            }
            rec.unpack();
            let (rid, pos) = (rec.rid, rec.pos);
            buf.push(rec);
            if buf[0].rid != rid || buf[0].pos != pos {
                break;
            }
        }
    }
    let nbuf = buf.len();
    if nbuf == 0 {
        return None;
    }
    let (rid0, pos0) = (buf[0].rid, buf[0].pos);
    let mut n = nbuf;
    while n > 1 {
        if buf[n - 1].rid == rid0 && buf[n - 1].pos == pos0 {
            break;
        }
        n -= 1;
    }
    let chr = src.header().ctg_name(rid0).to_vec();
    let (iseq, hits) = tg.idx.overlaps(&chr, pos0 as u32, pos0 as u32);
    let mut best: Option<(i32, usize, usize)> = None; // nmatch, ireg, ibuf
    for i in 0..n {
        let rec = &buf[i];
        let rec_indel: i32 = if is_indel_als(&rec.alleles) { 1 } else { -1 };
        for &ireg in &hits {
            let l = &tg.idx.seqs[iseq];
            if l.regs[ireg].0 as i64 != rec.pos {
                continue;
            }
            let als = &l.dat[ireg];
            if als.used {
                continue;
            }
            let mut nmatch: i32 = 0;
            let mut vcmp = Vcmp::default();
            if vcmp.set_ref(&rec.alleles[0], &als.alleles[0]) == 0 {
                nmatch += 1;
                if rec.n_allele > 1 && als.alleles.len() > 1 {
                    for j in 1..als.alleles.len() {
                        if vcmp.find_allele(&rec.alleles[1..], &als.alleles[j]) >= 0 {
                            nmatch += 1;
                        }
                    }
                }
            }
            let als_indel: i32 = if is_indel_als(&als.alleles) { 1 } else { -1 };
            nmatch *= rec_indel * als_indel;
            if best.is_none() || nmatch > best.unwrap().0 {
                best = Some((nmatch, ireg, i));
            }
        }
    }
    call.tgt_als = None;
    let mut ibuf = 0;
    if let Some((_, ireg, ib)) = best {
        let d = &mut tg.idx.seqs[iseq].dat[ireg];
        d.used = true;
        call.tgt_als = Some(d.alleles.clone());
        ibuf = ib;
    }
    Some(buf.remove(ibuf))
}
