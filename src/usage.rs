//! samtools 1.25's usage texts, as its commands print them on a bad option, a missing argument or no arguments.
//! The texts are samtools' own (bamtk.c, sam_view.c, bam_index.c, bam_stat.c, bam_quickcheck.c, bam_sort.c, bam_cat.c,
//! faidx.c, bam_reheader.c, bam_mate.c, bamshuf.c, bam_fastq.c, bam_import.c, bam_markdup.c) with their build-time
//! values filled in as the reference build prints them; the global options part is sam_global_opt_help.

use std::io::Write;

/// Prints `text` to stdout or stderr and returns `code`.
pub fn print(text: &str, to_stdout: bool, code: i32) -> i32 {
    if to_stdout {
        let mut o = std::io::stdout().lock();
        let _ = o.write_all(text.as_bytes()).and_then(|_| o.flush());
    } else {
        eprint!("{text}");
    }
    code
}

/// sam_global_opt_help (sam_opts.c): one entry per character of `shortopts` against SAM_OPT_GLOBAL_OPTIONS
/// ('-' leaves the option out, '.' a long option only, another character its short form).
pub fn global_opt_help(shortopts: &str) -> String {
    const OPTS: [(&str, &str); 8] = [
        ("input-fmt", "input-fmt FORMAT[,OPT[=VAL]]...\n               Specify input format (SAM, BAM, CRAM)\n"),
        (
            "input-fmt-option",
            "input-fmt-option OPT[=VAL]\n               Specify a single input file format option in the form\n               of OPTION or OPTION=VALUE\n",
        ),
        ("output-fmt", "output-fmt FORMAT[,OPT[=VAL]]...\n               Specify output format (SAM, BAM, CRAM)\n"),
        (
            "output-fmt-option",
            "output-fmt-option OPT[=VAL]\n               Specify a single output file format option in the form\n               of OPTION or OPTION=VALUE\n",
        ),
        ("reference", "reference FILE\n               Reference sequence FASTA FILE [null]\n"),
        ("threads", "threads INT\n               Number of additional threads to use [0]\n"),
        ("write-index", "write-index\n               Automatically index the output files [off]\n"),
        ("verbosity", "verbosity INT\n               Set level of verbosity\n"),
    ];
    let mut o = String::new();
    for (c, (_, text)) in shortopts.chars().zip(OPTS.iter()) {
        match c {
            '-' => continue,
            '.' => o.push_str("      --"),
            c => o.push_str(&format!("  -{c}, --")),
        }
        o.push_str(text);
    }
    o.push_str("\nSee https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS\nfor more details.\n");
    o
}

/// bam2fq_usage (bam_fastq.c) for `samtools fastq`, `fasta` or `bam2fq`.
pub fn fastq(cmd: &str) -> String {
    let fq = cmd != "fasta";
    let (ty, ext) = if fq { ("FASTQ", "fq") } else { ("FASTA", "fa") };
    let mut o = format!("Usage: samtools {cmd} [options...] <in.bam>\n");
    o += &format!(
        concat!(
            "\n",
            "Description:\n",
            "Converts a SAM, BAM or CRAM to {} format.\n",
            "\n",
            "Options:\n",
            "  -0 FILE      write reads designated READ_OTHER to FILE\n",
            "  -1 FILE      write reads designated READ1 to FILE\n",
            "  -2 FILE      write reads designated READ2 to FILE\n",
            "  -o FILE      write reads designated READ1 or READ2 to FILE\n",
            "               note: if a singleton file is specified with -s, only\n",
            "               paired reads will be written to the -1 and -2 files.\n",
            "  -d, --tag TAG[:VAL]\n",
            "               only include reads containing TAG, optionally with value VAL\n",
            "  -D, --tag-file STR:FILE\n",
            "               only include reads containing TAG, with a value listed in FILE\n",
            "  -f, --require-flags INT\n",
            "               only include reads with all  of the FLAGs in INT present [0]\n",
            "  -F, --excl[ude]-flags INT\n",
            "               only include reads with none of the FLAGs in INT present [0x900]\n",
            "      --rf, --incl[ude]-flags INT\n",
            "               only include reads with any  of the FLAGs in INT present [0]\n",
            "  -G INT       only EXCLUDE reads with all  of the FLAGs in INT present [0]\n",
            "  -n           don't append /1 and /2 to the read name\n",
            "  -N           always append /1 and /2 to the read name\n",
            "  --no-sc      Remove soft-clips from output\n",
            "  --sc-aux TAG Tag with which to backup the removed soft-clip data [s0]\n",
            "  --no-sc-bkp  Do not backup removed soft-clips as aux tags\n",
        ),
        ty
    );
    if fq {
        o += "  -O           output quality in the OQ tag if present\n";
    }
    o += "  -s FILE      write singleton reads designated READ1 or READ2 to FILE\n";
    o += &format!("  -t           copy RG, BC and QT tags to the {ty} header line\n");
    o += &format!("  -T TAGLIST   copy arbitrary tags to the {ty} header line, '*' for all\n");
    if fq {
        o += "  -v INT       default quality score if not given in file [1]\n";
    }
    o += concat!(
        "  -i           add Illumina Casava 1.8 format entry to header (eg 1:N:0:ATCACG)\n",
        "  -U, --UMI     add UMI to read name\n",
        "  --UMI-tag TAG-LIST\n",
        "               the list of aux tags to search for UMI barcode [RX,OX]\n",
        "  -c INT       compression level [0..9] to use when writing bgzf files [1]\n",
        "  --i1 FILE    write first index reads to FILE\n",
        "  --i2 FILE    write second index reads to FILE\n",
        "  --barcode-tag TAG\n",
        "               Barcode tag [BC]\n",
    );
    if fq {
        o += "  --quality-tag TAG\n               Quality tag [QT]\n";
    }
    o += "  --index-format STR\n               How to parse barcode and quality tags\n\n";
    o += &global_opt_help("-.--.@-.");
    o += "\n";
    o += "The files will be automatically compressed if the file names have a .gz\n";
    o += "or .bgzf extension.  The input to this program must be collated by name.\n";
    o += FASTQ_TAIL;
    o.replace("@CMD@", cmd).replace("@EXT@", ext)
}

/// The end of bam2fq_usage; @CMD@ is the command, @EXT@ fq or fa.
const FASTQ_TAIL: &str = concat!(
    "Run 'samtools collate' or 'samtools sort -n' to achieve this.\n",
    "\n",
    "Reads are designated READ1 if FLAG READ1 is set and READ2 is not set.\n",
    "Reads are designated READ2 if FLAG READ1 is not set and READ2 is set.\n",
    "Otherwise reads are designated READ_OTHER (both flags set or both flags unset).\n",
    "Run 'samtools flags' for more information on flag codes and meanings.\n",
    "\n",
    "The index-format string describes how to parse the barcode and quality tags.\n",
    "It is made up of 'i' or 'n' followed by a length or '*'.  For example:\n",
    "   i14i8       The first 14 characters are index 1, the next 8 are index 2\n",
    "   n8i14       Ignore the first 8 characters, and use the next 14 for index 1\n",
    "\n",
    "If the tag contains a separator, then the numeric part can be replaced with\n",
    "'*' to mean 'read until the separator or end of tag', for example:\n",
    "   i*i*        Break the tag at the separator into index 1 and index 2\n",
    "   n*i*        Ignore the left part of the tag until the separator,\n",
    "               then use the second part of the tag as index 1\n",
    "\n",
    "Examples:\n",
    "To get just the paired reads in separate files, use:\n",
    "   samtools @CMD@ -1 pair1.@EXT@ -2 pair2.@EXT@ -0 /dev/null -s /dev/null -n in.bam\n",
    "\n",
    "To get all non-supplementary/secondary reads in a single file, redirect\n",
    "the output:\n",
    "   samtools @CMD@ in.bam > all_reads.@EXT@\n",
);

pub fn view_short() -> String {
    format!("{}{}{}", concat!(
        "\n",
        "Usage: samtools view [options] <in.bam>|<in.sam>|<in.cram> [region ...]\n",
        "\n",
        "Output options:\n",
        "  -b, --bam                  Output BAM\n",
        "  -C, --cram                 Output CRAM (requires -T)\n",
        "  -1, --fast                 Use fast BAM compression (and default to --bam)\n",
        "  -u, --uncompressed         Uncompressed BAM output (and default to --bam)\n",
        "  -h, --with-header          Include header in SAM output\n",
        "  -H, --header-only          Print SAM header only (no alignments)\n",
        "      --no-header            Print SAM alignment records only [default]\n",
        "  -c, --count                Print only the count of matching records\n",
        "      --save-counts FILE     Write counts of passed/failed records to FILE\n",
        "  -o, --output FILE          Write output to FILE [standard output]\n",
        "  -U, --unoutput FILE, --output-unselected FILE\n",
        "                             Output reads not selected by filters to FILE\n",
        "  -p, --unmap                Set flag to UNMAP on reads not selected\n",
        "                             then write to output file.\n",
        "  -P, --fetch-pairs          Retrieve complete pairs even when outside of region\n",
        "      --remove-ur            Remove the UR tags from SQ header lines.\n",
        "\n",
        "Input options:\n",
        "  -t, --fai-reference FILE   FILE listing reference names and lengths\n",
        "  -M, --use-index            Use index and multi-region iterator for regions\n",
        "      --region[s]-file FILE  Use index to include only reads overlapping FILE\n",
        "  -X, --customized-index     Expect extra index file argument after <in.bam>\n",
        "\n",
        "Filtering options (Only include in output reads that...):\n",
        "  -L, --target[s]-file FILE  ...overlap (BED) regions in FILE\n",
        "  -N, --qname-file [^]FILE   ...whose read name is listed in FILE (\"^\" negates)\n",
        "  -r, --read-group STR       ...are in read group STR or in no read group\n",
        "  -R, --read-group-file [^]FILE\n",
        "                             ...are in a read group listed in FILE or in none\n",
        "  -n, --exclude-no-read_group\n",
        "                             ...have a read group, exclude those that have not\n",
        "  -d, --tag STR1[:STR2]      ...have a tag STR1 (with associated value STR2)\n",
        "  -D, --tag-file STR:FILE    ...have a tag STR whose value is listed in FILE\n",
        "  -q, --min-MQ INT           ...have mapping quality >= INT\n",
        "  -l, --library STR          ...are in library STR\n",
        "  -m, --min-qlen INT         ...cover >= INT query bases (as measured via CIGAR)\n",
        "  -e, --expr STR             ...match the filter expression STR\n",
        "  -f, --require-flags FLAG   ...have all of the FLAGs present\n",
        "  -F, --excl[ude]-flags FLAG ...have none of the FLAGs present\n",
        "      --rf, --incl-flags, --include-flags FLAG\n",
        "                             ...have some of the FLAGs present\n",
        "  -G FLAG                    EXCLUDE reads with all of the FLAGs present\n",
        "      --subsample FLOAT      Keep only FLOAT fraction of templates/read pairs\n",
        "      --subsample-seed INT|auto\n",
        "                             Seed used to influence WHICH reads are kept in\n",
        "                             subsampling.  \"auto\" derives the seed from a\n",
        "                             hash of the input header [auto]\n",
        "  -s INT.FRAC                Same as --subsample 0.FRAC --subsample-seed INT\n",
        "                             (INT may be \"auto\")\n",
        "\n",
        "Processing options:\n",
        "      --add-flags FLAG       Add FLAGs to reads\n",
        "      --remove-flags FLAG    Remove FLAGs from reads\n",
        "  -x, --remove-tag STR\n",
        "               Comma-separated read tags to strip (repeatable) [null]\n",
        "      --keep-tag STR\n",
        "               Comma-separated read tags to preserve (repeatable) [null].\n",
        "               Equivalent to \"-x ^STR\"\n",
        "  -B, --remove-B             Collapse the backward CIGAR operation\n",
        "  -z, --sanitize FLAGS       Perform sanitity checking and fixing on records.\n",
        "                             FLAGS is comma separated (see manual). [off]\n",
        "\n",
        "General options:\n",
        "  -?, --help   Print long help, including note about region specification\n",
        "  -S           Ignored (input format is auto-detected)\n",
        "      --no-PG  Do not add a PG line\n",
    ), global_opt_help("-.O.T@.."), "\n")
}

pub fn view_long() -> String {
    format!("{}{}{}", concat!(
        "\n",
        "Usage: samtools view [options] <in.bam>|<in.sam>|<in.cram> [region ...]\n",
        "\n",
        "Output options:\n",
        "  -b, --bam                  Output BAM\n",
        "  -C, --cram                 Output CRAM (requires -T)\n",
        "  -1, --fast                 Use fast BAM compression (and default to --bam)\n",
        "  -u, --uncompressed         Uncompressed BAM output (and default to --bam)\n",
        "  -h, --with-header          Include header in SAM output\n",
        "  -H, --header-only          Print SAM header only (no alignments)\n",
        "      --no-header            Print SAM alignment records only [default]\n",
        "  -c, --count                Print only the count of matching records\n",
        "      --save-counts FILE     Write counts of passed/failed records to FILE\n",
        "  -o, --output FILE          Write output to FILE [standard output]\n",
        "  -U, --unoutput FILE, --output-unselected FILE\n",
        "                             Output reads not selected by filters to FILE\n",
        "  -p, --unmap                Set flag to UNMAP on reads not selected\n",
        "                             then write to output file.\n",
        "  -P, --fetch-pairs          Retrieve complete pairs even when outside of region\n",
        "      --remove-ur            Remove the UR tags from SQ header lines.\n",
        "\n",
        "Input options:\n",
        "  -t, --fai-reference FILE   FILE listing reference names and lengths\n",
        "  -M, --use-index            Use index and multi-region iterator for regions\n",
        "      --region[s]-file FILE  Use index to include only reads overlapping FILE\n",
        "  -X, --customized-index     Expect extra index file argument after <in.bam>\n",
        "\n",
        "Filtering options (Only include in output reads that...):\n",
        "  -L, --target[s]-file FILE  ...overlap (BED) regions in FILE\n",
        "  -N, --qname-file [^]FILE   ...whose read name is listed in FILE (\"^\" negates)\n",
        "  -r, --read-group STR       ...are in read group STR or in no read group\n",
        "  -R, --read-group-file [^]FILE\n",
        "                             ...are in a read group listed in FILE or in none\n",
        "  -n, --exclude-no-read_group\n",
        "                             ...have a read group, exclude those that have not\n",
        "  -d, --tag STR1[:STR2]      ...have a tag STR1 (with associated value STR2)\n",
        "  -D, --tag-file STR:FILE    ...have a tag STR whose value is listed in FILE\n",
        "  -q, --min-MQ INT           ...have mapping quality >= INT\n",
        "  -l, --library STR          ...are in library STR\n",
        "  -m, --min-qlen INT         ...cover >= INT query bases (as measured via CIGAR)\n",
        "  -e, --expr STR             ...match the filter expression STR\n",
        "  -f, --require-flags FLAG   ...have all of the FLAGs present\n",
        "  -F, --excl[ude]-flags FLAG ...have none of the FLAGs present\n",
        "      --rf, --incl-flags, --include-flags FLAG\n",
        "                             ...have some of the FLAGs present\n",
        "  -G FLAG                    EXCLUDE reads with all of the FLAGs present\n",
        "      --subsample FLOAT      Keep only FLOAT fraction of templates/read pairs\n",
        "      --subsample-seed INT|auto\n",
        "                             Seed used to influence WHICH reads are kept in\n",
        "                             subsampling.  \"auto\" derives the seed from a\n",
        "                             hash of the input header [auto]\n",
        "  -s INT.FRAC                Same as --subsample 0.FRAC --subsample-seed INT\n",
        "                             (INT may be \"auto\")\n",
        "\n",
        "Processing options:\n",
        "      --add-flags FLAG       Add FLAGs to reads\n",
        "      --remove-flags FLAG    Remove FLAGs from reads\n",
        "  -x, --remove-tag STR\n",
        "               Comma-separated read tags to strip (repeatable) [null]\n",
        "      --keep-tag STR\n",
        "               Comma-separated read tags to preserve (repeatable) [null].\n",
        "               Equivalent to \"-x ^STR\"\n",
        "  -B, --remove-B             Collapse the backward CIGAR operation\n",
        "  -z, --sanitize FLAGS       Perform sanitity checking and fixing on records.\n",
        "                             FLAGS is comma separated (see manual). [off]\n",
        "\n",
        "General options:\n",
        "  -?, --help   Print long help, including note about region specification\n",
        "  -S           Ignored (input format is auto-detected)\n",
        "      --no-PG  Do not add a PG line\n",
    ), global_opt_help("-.O.T@.."), concat!(
        "\n",
        "Notes:\n",
        "\n",
        "1. This command now auto-detects the input format (BAM/CRAM/SAM).\n",
        "   Further control over the CRAM format can be specified by using the\n",
        "   --output-fmt-option, e.g. to specify the number of sequences per slice\n",
        "   and to use avoid reference based compression:\n",
        "\n",
        "\tsamtools view -C --output-fmt-option seqs_per_slice=5000 \\\n",
        "\t   --output-fmt-option no_ref -o out.cram in.bam\n",
        "\n",
        "   Options can also be specified as a comma separated list within the\n",
        "   --output-fmt value too.  For example this is equivalent to the above\n",
        "\n",
        "\tsamtools view --output-fmt cram,seqs_per_slice=5000,no_ref \\\n",
        "\t   -o out.cram in.bam\n",
        "\n",
        "2. The file supplied with `-t' is SPACE/TAB delimited with the first\n",
        "   two fields of each line consisting of the reference name and the\n",
        "   corresponding sequence length. The `.fai' file generated by \n",
        "   `samtools faidx' is suitable for use as this file. This may be an\n",
        "   empty file if reads are unaligned.\n",
        "\n",
        "3. SAM->BAM conversion:  samtools view -bT ref.fa in.sam.gz\n",
        "\n",
        "4. BAM->SAM conversion:  samtools view -h in.bam\n",
        "\n",
        "5. A region should be presented in one of the following formats:\n",
        "   `chr1', `chr2:1,000' and `chr3:1000-2,000'. When a region is\n",
        "   specified, the input alignment file must be a sorted and indexed\n",
        "   alignment (BAM/CRAM) file.\n",
        "\n",
        "6. Option `-u' is preferred over `-b' when the output is piped to\n",
        "   another samtools command.\n",
        "\n",
        "7. Option `-M`/`--use-index` causes overlaps with `-L` BED file regions and\n",
        "   command-line region arguments to be computed using the multi-region iterator\n",
        "   and an index. This increases speed, omits duplicates, and outputs the reads\n",
        "   as they are ordered in the input SAM/BAM/CRAM file.\n",
        "\n",
        "8. Options `-L`/`--target[s]-file` and `--region[s]-file` may not be used\n",
        "   together. `--region[s]-file FILE` is simply equivalent to `-M -L FILE`,\n",
        "   so using both causes one of the specified BED files to be ignored.\n",
        "\n",
    ))
}

pub const INDEX: &str = concat!(
        "Usage: samtools index -M [-bc] [-m INT] <in1.bam> <in2.bam>...\n",
        "   or: samtools index [-bc] [-m INT] <in.bam> [out.index]\n",
        "Options:\n",
        "  -b, --bai            Generate BAI-format index for BAM files [default]\n",
        "  -c, --csi            Generate CSI-format index for BAM files\n",
        "  -m, --min-shift INT  Set minimum interval size for CSI indices to 2^INT [14]\n",
        "  -M                   Interpret all filename arguments as files to be indexed\n",
        "  -o, --output FILE    Write index to FILE [alternative to <out.index> in args]\n",
        "  -@, --threads INT    Sets the number of additional threads [0]\n",
    );

pub fn idxstats() -> String {
    format!("{}{}{}", concat!(
        "Usage: samtools idxstats [options] <in.bam>\n",
        "  -X           Include customized index file\n",
    ), global_opt_help("-.---@-."), "")
}

pub fn flagstat() -> String {
    format!("{}{}{}", "Usage: samtools flagstat [options] <in.bam>\n", global_opt_help("-.---@-."), concat!(
        "  -O, --output-fmt FORMAT[,OPT[=VAL]]...\n",
        "               Specify output format (json, tsv)\n",
    ))
}

pub const QUICKCHECK: &str = concat!(
        "Usage: samtools quickcheck [options] <input> [...]\n",
        "Options:\n",
        "  -v              verbose output (repeat for more verbosity)\n",
        "  -q              suppress warning messages\n",
        "  -u              unmapped input (do not require targets in header)\n",
        "\n",
        "Notes:\n",
        "\n",
        "1. By default quickcheck will emit a warning message if and only if a file\n",
        "   fails the checks, in which case the exit status is non-zero.  Under normal\n",
        "   behaviour with valid data it will be silent and has a zero exit status.\n",
        "   The warning messages are purely for manual inspection and should not be \n",
        "   parsed by scripts.\n",
        "\n",
        "2. In order to use this command programmatically, you should check its exit\n",
        "   status.  One way to use quickcheck might be as a check that all BAM files in\n",
        "   a directory are okay:\n",
        "\n",
        "\tsamtools quickcheck *.bam && echo 'all ok' \\\n",
        "\t   || echo 'fail!'\n",
        "\n",
        "   The first level of verbosity lists only files that fail to stdout.\n",
        "   To obtain a parsable list of files that have failed, use this option:\n",
        "\n",
        "\tsamtools quickcheck -qv *.bam > bad_bams.fofn \\\n",
        "\t   && echo 'all ok' \\\n",
        "\t   || echo 'some files failed check, see bad_bams.fofn'\n",
    );

pub fn sort() -> String {
    format!("{}{}{}", concat!(
        "Usage: samtools sort [options...] [in.bam]\n",
        "Options:\n",
        "  -l INT     Set compression level, from 0 (uncompressed) to 9 (best)\n",
        "  -u         Output uncompressed data (equivalent to -l 0)\n",
        "  -m INT     Set maximum memory per thread; suffix K/M/G recognized [768M]\n",
        "  -M         Use minimiser for clustering unaligned/unplaced reads\n",
        "  -R         Do not use reverse strand (only compatible with -M)\n",
        "  -K INT     Kmer size to use for minimiser [20]\n",
        "  -I FILE    Order minimisers by their position in FILE FASTA\n",
        "  -w INT     Window size for minimiser indexing via -I ref.fa [100]\n",
        "  -H         Squash homopolymers when computing minimiser\n",
        "  -n         Sort by read name (natural): cannot be used with samtools index\n",
        "  -N         Sort by read name (ASCII): cannot be used with samtools index\n",
        "  -t TAG     Sort by value of TAG. Uses position as secondary index (or read name if -n is set)\n",
        "  -o FILE    Write final output to FILE rather than standard output\n",
        "  -T PREFIX  Write temporary files to PREFIX.nnnn.bam\n",
        "      --no-PG\n",
        "               Do not add a PG line\n",
        "      --template-coordinate\n",
        "               Sort by template-coordinate\n",
    ), global_opt_help("-.O..@.."), "")
}

pub fn cat() -> String {
    format!("{}{}{}", concat!(
        "Usage: samtools cat [options] <in1.bam>  [... <inN.bam>]\n",
        "       samtools cat [options] <in1.cram> [... <inN.cram>]\n",
        "\n",
        "Concatenate BAM or CRAM files, first those in <bamlist.fofn>, then those\n",
        "on the command line.\n",
        "\n",
        "Options: -b FILE  list of input BAM/CRAM file names, one per line\n",
        "         -h FILE  copy the header from FILE [default is 1st input file]\n",
        "         -o FILE  output BAM/CRAM\n",
        "         --no-PG  do not add a PG line\n",
        "\n",
        "CRAM only options for filtering:\n",
        "         -r REG   filter to region REG.\n",
        "                  REG can also be #:cstart-cend for specific container numbers\n",
        "         -p N/M   Specify part N of M (where N is 1 to M inclusive)\n",
        "         -f       Fast mode: don't filter containers to exactly match region\n",
        "         -q       Query the total number of indexed containers\n",
        "\n",
        "Standard options:\n",
    ), global_opt_help("---.---."), "")
}

pub fn faidx() -> String {
    format!("{}{}{}", concat!(
        "Usage: samtools faidx <file.fa|file.fa.gz> [<reg> [...]]\n",
        "Option: \n",
        "  -o, --output FILE        Write FASTA to file.\n",
        "  -n, --length INT         Length of FASTA sequence line. [60]\n",
        "  -c, --continue           Continue after trying to retrieve missing region.\n",
        "  -r, --region-file FILE   File of regions.  Format is chr:from-to. One per line.\n",
        "  -i, --reverse-complement Reverse complement sequences.\n",
        "      --mark-strand TYPE   Add strand indicator to sequence name\n",
        "                           TYPE = rc   for /rc on negative strand (default)\n",
        "                                  no   for no strand indicator\n",
        "                                  sign for (+) / (-)\n",
        "                                  custom,<pos>,<neg> for custom indicator\n",
        "      --fai-idx      FILE  name of the index file (default file.fa.fai).\n",
        "      --gzi-idx      FILE  name of compressed file index (default file.fa.gz.gzi).\n",
        "  -f, --fastq              File and index in FASTQ format.\n",
        "  -h, --help               This message.\n",
    ), global_opt_help("---.-@.-"), "")
}

pub const REHEADER: &str = concat!(
        "Usage: samtools reheader [-P] in.header.sam in.bam > out.bam\n",
        "   or  samtools reheader [-P] -i in.header.sam file.cram\n",
        "   or  samtools reheader -c CMD in.bam\n",
        "   or  samtools reheader -c CMD in.cram\n",
        "\n",
        "Options:\n",
        "    -P, --no-PG         Do not generate a @PG header line.\n",
        "    -i, --in-place      Modify the CRAM file directly, if possible.\n",
        "                        (Defaults to outputting to stdout.)\n",
        "    -c, --command CMD   Pass the header in SAM format to external program CMD.\n",
    );

pub fn merge() -> String {
    format!("{}{}{}", concat!(
        "Usage: samtools merge [options] -o <out.bam> [options] <in1.bam> ... <inN.bam>\n",
        "   or: samtools merge [options] <out.bam> <in1.bam> ... <inN.bam>\n",
        "\n",
        "Options:\n",
        "  -n         Input files are sorted by read name (natural)\n",
        "  -N         Input files are sorted by read name (ASCII)\n",
        "  -t TAG     Input files are sorted by TAG value\n",
        "  -r         Attach RG tag (inferred from file names)\n",
        "  -u         Uncompressed BAM output\n",
        "  -f         Overwrite the output BAM if exist\n",
        "  -o FILE    Specify output file via option instead of <out.bam> argument\n",
        "  -1         Compress level 1\n",
        "  -l INT     Compression level, from 0 to 9 [-1]\n",
        "  -R STR     Merge file in the specified region STR [all]\n",
        "  -h FILE    Copy the header in FILE to <out.bam> [in1.bam]\n",
        "  -c         Combine @RG headers with colliding IDs [alter IDs to be distinct]\n",
        "  -p         Combine @PG headers with colliding IDs [alter IDs to be distinct]\n",
        "  -s VALUE   Override random seed\n",
        "  -b FILE    List of input BAM filenames, one per line [null]\n",
        "  -X         Use customized index files\n",
        "  -L FILE    Specify a BED file for multiple region filtering [null]\n",
        "  --no-PG    do not add a PG line\n",
        "  --template-coordinate Input files are sorted by template-coordinate\n",
    ), global_opt_help("-.O..@.."), "")
}

pub fn fixmate() -> String {
    format!("{}{}{}", concat!(
        "Usage: samtools fixmate <in.nameSrt.bam> <out.nameSrt.bam>\n",
        "Options:\n",
        "  -r           Remove unmapped reads and secondary alignments\n",
        "  -p           Disable FR proper pair check\n",
        "  -c           Add template cigar ct tag\n",
        "  -m           Add mate score tag\n",
        "  -u           Uncompressed output\n",
        "  -z, --sanitize FLAG[,FLAG]\n",
        "               Sanitize alignment fields [defaults to all types]\n",
        "  -M           Fix base modification tags (MM/ML/MN)\n",
        "  --no-PG      do not add a PG line\n",
    ), global_opt_help("-.O..@-."), concat!(
        "\n",
        "As elsewhere in samtools, use '-' as the filename for stdin/stdout. The input\n",
        "file must be grouped by read name (e.g. sorted by name). Coordinated sorted\n",
        "input is not accepted.\n",
    ))
}

/// bamshuf.c usage(): the -r and -n values are the ones set so far.
pub fn collate(n_files: i64, reads_store: i64) -> String {
    format!(
        concat!(
            "Usage: samtools collate [options...] <in.bam> [<prefix>]\n",
            "\n",
            "Options:\n",
            "      -O       Output to stdout\n",
            "      -o       Output file name (use prefix if not set)\n",
            "      -u       Uncompressed BAM output\n",
            "      -f       Fast (only primary alignments)\n",
            "      -r       Working reads stored (with -f) [{}]\n",
            "      -l INT   Compression level [1]\n",
            "      -n INT   Number of temporary files [{}]\n",
            "      -T PREFIX\n",
            "               Write temporary files to PREFIX.nnnn.bam\n",
            "      --no-PG  do not add a PG line\n",
            "{}",
            "  <prefix> is required unless the -o or -O options are used.\n",
        ),
        reads_store as i32,
        n_files as i32,
        global_opt_help("-....@-.")
    )
}

pub fn import() -> String {
    format!("{}{}{}", concat!(
        "Usage: samtools import [options] [file.fastq ...]\n",
        "\n",
        "Options:\n",
        "  -s FILE      Read paired-ended data from single FILE\n",
        "  -0 FILE      Read single-ended data from FILE\n",
        "  -1 FILE      Read-1 from FILE\n",
        "  -2 FILE      Read-2 from FILE\n",
        "  --i1 FILE    Index-1 from FILE\n",
        "  --i2 FILE    Index-2 from FILE\n",
        "  -i           Parse CASAVA identifier\n",
        "  -U, --UMI    Parse UMI from read name\n",
        "  --UMI-tag TAG\n",
        "               Tag to use for UMI sequences [RX]\n",
        "  --barcode-tag TAG\n",
        "               Tag to use with barcode sequences [BC]\n",
        "  --quality-tag TAG\n",
        "               Tag to use with barcode qualities [QT]\n",
        "  -N, --name2  Use 2nd field as read name (SRA format)\n",
        "  -r STRING    Build up a complete @RG line\n",
        "  -R STRING    Add a simple RG line of \"@RG\\tID:STRING\"\n",
        "  -T TAGLIST   Parse tags in SAM format; list of '*' for all\n",
        "  -o FILE      Output to FILE instead of stdout\n",
        "  -u           Uncompressed output\n",
        "  --order TAG  Store Nth record count in TAG\n",
        "  -E, --allow-empty\n",
        "               Permit the input file to be empty\n",
        "\n",
        "      --no-PG  Do not add a PG line\n",
    ), global_opt_help("-.O.-@--"), concat!(
        "\n",
        "A single fastq file will be interpreted as -s, -0 or -1 depending on\n",
        "file contents, and a pair of fastq files as \"-1 FILE1 -2 FILE2\".\n",
    ))
}

pub fn markdup() -> String {
    format!("{}{}{}", concat!(
        "\n",
        "Usage:  samtools markdup <input.bam> <output.bam>\n",
        "\n",
        "Option: \n",
        "  -r                 Remove duplicate reads\n",
        "  -l INT             Max read length (default 300 bases)\n",
        "  -S                 Mark supplementary alignments of duplicates as duplicates (slower).\n",
        "  -s                 Report stats.\n",
        "  -f NAME            Write stats to named file.  Implies -s.\n",
        "  --json             Output stats in JSON.  Also implies -s\n",
        "  -T PREFIX          Write temporary files to PREFIX.samtools.nnnn.nnnn.tmp.\n",
        "  -d INT             Optical distance (if set, marks with dt tag)\n",
        "  -c                 Clear previous duplicate settings and tags.\n",
        "  -m --mode TYPE     Duplicate decision method for paired reads.\n",
        "                     TYPE = t measure positions based on template start/end (default).\n",
        "                            s measure positions based on sequence start.\n",
        "  -u                 Output uncompressed data\n",
        "  --include-fails    Include quality check failed reads.\n",
        "  --no-PG            Do not add a PG line\n",
        "  --no-multi-dup     Reduced duplicates of duplicates checking.\n",
        "  --read-coords STR  Regex for coords from read name.\n",
        "  --coords-order STR Order of regex elements. txy (default).  With t being a part of\n",
        "                     the read names that must be equal and x/y being coordinates.\n",
        "  --barcode-tag STR  Use barcode a tag that duplicates much match.\n",
        "  --barcode-name     Use the UMI/barcode in the read name (eighth colon-delimited part).\n",
        "  --barcode-rgx STR  Regex for barcode in the readname (alternative to --barcode-name).\n",
        "  --move-umi-to-tag  Move UMI from read name to RX tag (use with --barcode-name/--barcode-rgx).\n",
        "  --umi-separator CHAR   Separator for UMI (default ':').\n",
        "  --use-read-groups  Use the read group tags in duplicate matching.\n",
        "  -t                 Mark primary duplicates with the name of the original in a 'do' tag. Mainly for information and debugging.\n",
        "  --duplicate-count  Record the original primary read duplication count(include itself) in a 'dc' tag.\n",
    ), global_opt_help("-.O..@.."), concat!(
        "\n",
        "The input file must be coordinate sorted and must have gone through fixmates with the mate scoring option on.\n",
    ))
}

pub const MAIN: &str = concat!(
        "\n",
        "Program: samtools (Tools for alignments in the SAM format)\n",
        "Version: 1.25 (using htslib 1.25)\n",
        "\n",
        "Usage:   samtools <command> [options]\n",
        "\n",
        "Commands:\n",
        "  -- Indexing\n",
        "     dict           create a sequence dictionary file\n",
        "     faidx          index/extract FASTA\n",
        "     fqidx          index/extract FASTQ\n",
        "     index          index alignment\n",
        "\n",
        "  -- Editing\n",
        "     calmd          recalculate MD/NM tags and '=' bases\n",
        "     fixmate        fix mate information\n",
        "     reheader       replace BAM header\n",
        "     targetcut      cut fosmid regions (for fosmid pool only)\n",
        "     addreplacerg   adds or replaces RG tags\n",
        "     markdup        mark duplicates\n",
        "     ampliconclip   clip oligos from the end of reads\n",
        "\n",
        "  -- File operations\n",
        "     collate        shuffle and group alignments by name\n",
        "     cat            concatenate BAMs\n",
        "     consensus      produce a consensus Pileup/FASTA/FASTQ\n",
        "     merge          merge sorted alignments\n",
        "     mpileup        multi-way pileup\n",
        "     sort           sort alignment file\n",
        "     split          splits a file by read group\n",
        "     quickcheck     quickly check if SAM/BAM/CRAM file appears intact\n",
        "     fastq          converts a BAM to a FASTQ\n",
        "     fasta          converts a BAM to a FASTA\n",
        "     import         Converts FASTA or FASTQ files to SAM/BAM/CRAM\n",
        "     reference      Generates a reference from aligned data\n",
        "     reset          Reverts aligner changes in reads\n",
        "\n",
        "  -- Statistics\n",
        "     bedcov         read depth per BED region\n",
        "     coverage       alignment depth and percent coverage\n",
        "     depth          compute the depth\n",
        "     flagstat       simple stats\n",
        "     idxstats       BAM index stats\n",
        "     cram-size      list CRAM Content-ID and Data-Series sizes\n",
        "     phase          phase heterozygotes\n",
        "     stats          generate stats (former bamcheck)\n",
        "     ampliconstats  generate amplicon specific stats\n",
        "     checksum       produce order-agnostic checksums of sequence content\n",
        "\n",
        "  -- Viewing\n",
        "     flags          explain BAM flags\n",
        "     head           header viewer\n",
        "     tview          text alignment viewer\n",
        "     view           SAM<->BAM<->CRAM conversion\n",
        "     depad          convert padded BAM to unpadded BAM\n",
        "     samples        list the samples in a set of SAM/BAM/CRAM files\n",
        "\n",
        "  -- Misc\n",
        "     help [cmd]     display this help message or help for [cmd]\n",
        "     version        detailed version information\n",
        "\n",
    );

