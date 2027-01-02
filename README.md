# samtools-rs

An experimental port of [samtools](https://github.com/samtools/samtools) 1.25 to Rust, on top of
[noodles](https://github.com/zaeleus/noodles). It keeps samtools' command-line interface, and on the commands it covers
its output is byte for byte samtools' output.

It is an experiment, not a replacement for samtools, and not for clinical or diagnostic use.

## Status

| Slice | Commands | Conformance (hts-conformance) |
|---|---|---|
| 1 | `view` (`-L`, `-M` since 0.2.0), `index`, `idxstats`, `flagstat`, `quickcheck` | 51,390 / 51,390 |
| 2 | `sort`, `merge`, `cat`, `reheader`, `faidx`; `view -N`, `-e`, `@PG` | 32,089 / 32,089 |
| 3 | `collate`, `fixmate`, `markdup`, `fastq`/`fasta`, `import` | 25,770 / 25,779 (9 known: [samtools#2447](https://github.com/samtools/samtools/issues/2447)) |
| 4 | bcftools `view`, `query`, `index`, `sort`, `concat`, `filter`, `convert --gvcf2vcf`, `consensus` (every option) | 35,625 / 35,631 (6 known: [bcftools#2629](https://github.com/samtools/bcftools/issues/2629), [#2630](https://github.com/samtools/bcftools/issues/2630)) |
| 5 | bcftools `mpileup`, `call` (GenACGT's arguments: gVCF, ploidy, `-R` panels, `-V indels`), and `mpileup-call` (both in one process); samtools `mpileup` (the text pileup) | 820 / 820 |
| 6 | CRAM input: `view` (regions via .crai), `index` (.crai), `idxstats`, `flagstat`, `quickcheck`, `sort`, `collate` \| `fastq`, `fixmate`, `markdup`, `cat` (`-r`/`-p`/`-q` since 0.2.2), bcftools `mpileup` \| `call`, samtools `mpileup` | 11,776 / 11,776 |
| 7 | minibwa r429 (`0.7-r429-dirty`, GenACGT's aligner): `index` (default, `-l`, `-b`), `map` (GenACGT's arguments: `-t`, `-Y`, `-R`, `-H`, `-K`; paired files, one file, stdin), and its own BAM output (`--rs-fixmate`, `--rs-output-fmt`) against `minibwa | samtools fixmate | samtools view` | 106 / 106 |
| 8 | `coverage` (GenACGT's arguments: `-r` per contig, `--reference` for CRAM, `view -u \| coverage -`; the table, the histogram `-m`/`-A`/`-D`/`-w`, `-q`, `-Q`, `-l`, `-d`, `--min-depth`, `--ff`/`--rf`, `-H`, `-o`, `-b`, several inputs) | 7,220 / 7,220 |

The build gives three binaries: `samtools` and `bcftools` (one program under two names), and `minibwa`, a port of the
short-read aligner GenACGT ships, whose index and SAM are the C's byte for byte. BGZF output (BAM, compressed VCF,
BCF) is byte for byte htslib's: the same libdeflate levels and the same block boundaries. In mpileup and call the
floating point is the oracle's bit for bit (C's float/double types, its fused multiply-adds where Apple clang put them,
libm).

`bcftools mpileup-call <mpileup args> -- <call args>` is the port's own: mpileup and call in one process, the output the
pipe's byte for byte. `SAMTOOLS_RS_ACCEL=all` (or `neon`, `gvcf`, `bgzf`, `dense`) turns on NEON BAQ (bcftools and samtools mpileup)
and, in `mpileup-call --gvcf`, a fast path for reference-only positions; `bgzf` reads BAM and BGZF input with `-@`
through the port's own reader (batches of blocks inflated with libdeflate on the threads, read ahead in proportion to
`-@`) instead of noodles' multithreaded one; `dense` packs the records `sort` holds, for 14% less memory; the output is
the same either way. `SAMTOOLS_RS_ACCEL=gpu` (not part of
`all`) puts minibwa's mate rescue and its seed extension (`ksw_extd2`) on the Mac's GPU, `gpu-rescue` or `gpu-extd2`
one of them, for 0.7 to 3 GB more memory (docs/GENACGT.md: mate rescue gains on the whole genome, the seed
extension on M5-class Macs; since 0.2.3 a GPU too slow for the seed extension hands it back to the CPU after a few
batches); the SAM is the same. On
GenACGT's gVCF arguments (a synthetic 30x genome, 5 Mb, Apple M4 Pro) that is 1.9 s against bcftools' 5.3 s (2.2 s
against 7.8 s CPU).

Releases (macOS on Apple silicon) are on GitHub: `samtools-rs-VERSION-macos-arm64.tar.gz` with its SHA-256, made and
checked by `.github/workflows/release.yml` (`scripts/package.zsh`). Bundling it with GenACGT: `docs/GENACGT.md`.

CRAM input decodes on threads with `-@` where samtools gives its input threads (view, collate, fixmate, markdup, sort,
fastq, flagstat, idxstats, index), as htslib's thread pool does it, with htscodecs' NEON rANS decoders ported; the
output is samtools' byte for byte at every `-@` (on intact files: on a truncated one samtools' output with threads
depends on timing; NOTES.md). On a 10M-read CRAM 3.1 (Apple M4 Pro, medians of 3): `view -u -@ 8`
0.82 s against samtools' 1.03, `view -u -@ 1` 4.42 s against 4.96, `view -u` without `-@` 5.48 s against 4.87, and
GenACGT's `collate -@ 8 | fastq` 58 s against 69 (NOTES.md has the table).

`minibwa map` gives the C's SAM byte for byte. How much faster it is depends on the genome. On GRCh38 (1.5 million
real pairs with GenACGT's arguments at `-t 8`, an M1 Pro with 16 GB) it takes about 11% less CPU time and 11-15% less
wall time than r429, and 1.1 GB less memory (6.6 GB against 7.7 GB). On a 150 Mb synthetic genome it takes under half
the C's CPU time and about half its wall time at `-t 8` and 12, but a genome that small does not stand for a human
one. Its `--mem`/`--profile` settings trade memory for speed on the small genome; on GRCh38 they changed almost
nothing. GRCh38 is measured and made faster because most labs still deliver kits on it, but the main focus is
T2T-CHM13 (chm13v2.0), the more promising reference: complete, without GRCh38's gaps and falsely duplicated regions.
The latest changes were measured on both. NOTES.md and docs/GENACGT.md have the numbers. `minibwa index` builds the C's
index with libsais (ported) by default, and with `-l` by a low-memory builder of its own (the C's is GPL'd), faster
than the C's `-l`.
With `--rs-fixmate --rs-output-fmt bam,level=1 -o x.bam`, options of its own that the C refuses, it also does what
`| samtools fixmate -m -u - - | samtools view -b -1 -o x.bam -` would, in the same process: the file is that chain's
byte for byte but for the header's @PG lines (docs/GENACGT.md).

CRAM output (`view -O cram`/`-C`/a `.cram` name, `import -O cram`, `markdup` and `sort` with `-O cram` or a `.cram`
name, `--write-index` with a .crai) is samtools' byte for
byte: CRAM 3.0 and 3.1, the htscodecs encoders (rANS 4x8 and Nx16, the name tokeniser) and htslib's compression trials
ported, with `embed_ref`, `no_ref`, the slicing options, `multi_seq_per_slice`, `level`, `fast`/`normal`, `use_tok` and
`use_rans`. With `-@` containers are encoded on threads and their blocks compressed in parallel, and the bytes stay
those written without threads (samtools' own change from run to run at `-@ 2` and above). `embed_ref=2` (a reference built from the
reads, which samtools also falls back to when the reference lacks a sequence) is ported. Not ported: `small`, `archive`,
bzip2/lzma/fqzcomp/arithmetic codecs and CRAM 2.x output (but `cat` of CRAM 2.x inputs, which copies their containers);
each fails with "not supported by this port".

`cat` joins CRAM files (since 0.2.0), samtools' output byte for byte: a build's CRAM written in pieces side by side,
`samtools cat -o joined.cram piece1.cram piece2.cram ...` (`-o -`, `--no-PG`, `-h FILE`, `-b LIST` too). Each piece's
containers are copied as they are, the pieces' CRAM versions must agree, and a piece whose only @RG is not the
output's first has its read group renumbered as samtools does. From an indexed CRAM `cat -r REGION` (since 0.2.2)
cuts a region the way samtools does, also byte for byte: the containers inside it copied, the two at its ends decoded
and the region's reads encoded again (`-f` copies those whole instead); `-p N/M` takes part N of M of the containers,
`-r '#:A-B'` containers by number, and `-q` counts them.

Limits for now: input is BAM, CRAM (2.1, 3.0, 3.1; not for reheader), SAM text or FASTQ/FASTA, CRAM
output only from `view`, `import`, `markdup`, `sort` and `merge`. BAM indexes are read and written as BAI or CSI
(`index -c`, `index -m INT` since 0.2.5). minibwa: no `--meth`, PAF (`-f`), `--chain-only` or the subcommands
besides `index`, `map` and `version`. Of `--input-fmt-option`, `reference=` and `filter=` are taken by every command
that reads alignments, `required_fields=` by `view`; the others are refused. Speed matches samtools on the slice 1–2
commands measured, with the same `-@` (`STATUS.md` in hts-conformance); `view` from or to SAM text takes 11 to 48%
fewer cycles (NOTES.md), but SAM input with thousands of contigs in its header several times more.

`markdup` keeps every read at a position in memory until it has passed it, as samtools does: 40 million reads at one
position take tens of GB ([samtools#2296](https://github.com/samtools/samtools/issues/2296)).
`SAMTOOLS_RS_MARKDUP_MEM=SIZE` (bytes, or a number and K, M or G; off by default) bounds the record data held: past SIZE
the oldest waiting reads go to a temporary file named by `-T` and come back when they are written. About 90 bytes per
waiting read stay in memory (250 with `-t` or `-d`). The output, the statistics and the messages are the same.

`markdup` and `sort` take `--rs-also-output FILE [--rs-also-output-fmt FMT] [--rs-also-output-optional]`, options of
the port's that samtools refuses: a second output in the same run, the file the command would write with `-O FMT`
(FMT by default from FILE's extension), `--write-index` and `--reference` applying to it too. For GenACGT's last step
that is the BAM and its CRAM archive in one pass (docs/GENACGT.md).

## Build

```sh
cargo build --release        # target/release/samtools, bcftools and minibwa (Rust 2024 edition)
```

It is not pure Rust. Deflate goes through libdeflate (C, via noodles-bgzf's `libdeflate` feature), as htslib's does.
`%g`, `strtod` and `regcomp`/`regexec` come from the platform's libc, so that output and `-e` expressions match
samtools on the same platform. Plain gzip (text input, the .crai) and CRAM's bzip2 blocks use the platform's zlib and
libbz2, as htslib links them (on Debian or Ubuntu: `zlib1g-dev` and `libbz2-dev`; macOS has both).

## CI

`.github/workflows/ci.yml`: build and test on Linux and macOS, then the conformance harness against samtools 1.25 on
macOS and on Linux, against samtools built on each. Every run takes every input, the 1M-read BAM included, split
between parallel jobs (four on macOS, two on Linux).

The threaded code (the thread pool, BGZF reading and writing, sort, CRAM writing and reading, minibwa map) has tests
that run it under [shuttle](https://github.com/awslabs/shuttle)'s schedulers, which try many orders of its threads and
report a deadlock or a wrong result with the order that led to it. They need their own build, so CI runs them in a job
of their own on Linux:

```sh
RUSTFLAGS="--cfg shuttle" cargo test --release shuttle_
```

## Conformance

The tests live in [hts-conformance](https://github.com/gecube/hts-conformance), which compares the port with samtools
1.25 command by command:

```sh
git clone https://github.com/gecube/hts-conformance ../hts-conformance
cd ../hts-conformance
oracle/build.sh && corpus/gen.sh
python3 -I harness/diff.py --impl rs
```

`CONFORMANCE` names the hts-conformance commit that this port last passed. Paths like `findings/…` in comments and notes are in hts-conformance.

`NOTES.md` lists which C functions each file ports and the design decisions. Porting turned up bugs in noodles; they
are filed under [noodles#528](https://github.com/zaeleus/noodles/issues/528). Divergences we did not file are in
hts-conformance's `KNOWN_DISCREPANCIES.md`.

## Related projects

samtools-rs is the samtools/bcftools 1.25 command line in Rust, without htslib linked in, its output checked against
the C tools byte for byte by [hts-conformance](https://github.com/gecube/hts-conformance) on the calls
[GenACGT](https://github.com/Okungurov/GenACGT) makes, and faster than them where it pays (`mpileup-call`). Its Go
twin is [samtools-go](https://github.com/gecube/samtools-go). Nearby projects do other things:

| Project | What it is | How it differs |
|---|---|---|
| [htslib](https://github.com/samtools/htslib), [samtools](https://github.com/samtools/samtools), [bcftools](https://github.com/samtools/bcftools) | the C library and tools | the originals: samtools-rs takes their command-line interface and output as its specification (1.25) |
| [minibwa](https://github.com/lh3/minibwa) | Heng Li's short-read aligner, bwa-mem's successor, in C | the original of samtools-rs's `minibwa` (r429): its index and SAM are the specification |
| [noodles](https://github.com/zaeleus/noodles) | Rust libraries for bioinformatics formats (BAM, SAM, BGZF, CSI, VCF, BCF, CRAM, …) | libraries, no samtools/bcftools commands; samtools-rs uses its BGZF crate for part of its input and output |
| [rust-htslib](https://github.com/rust-bio/rust-htslib) | Rust bindings to the C htslib (through [hts-sys](https://github.com/rust-bio/hts-sys), which builds htslib from source) with a Rust API for BAM and BCF | the code that runs is htslib's C, with its speed and its quirks; samtools' and bcftools' own algorithms (sort, markdup, collate, mpileup, call, …) are not in htslib, so not in it |
| [rust-bio-tools](https://github.com/rust-bio/rust-bio-tools) | command-line tools on rust-bio and rust-htslib: `vcf-match`, `vcf-to-txt`, `fastq-split`, `bam-depth`, `collapse-reads-to-fragments`, HTML reports | other tools with their own interfaces, not samtools/bcftools commands; its last release is 0.42.2 (April 2024) |
| [opaqs-rusty-samtools](https://github.com/OpaqWorks/opaqs-rusty-samtools) | samtools 1.25 in pure Rust with no `unsafe` of its own, for Windows and Linux (not run on macOS); all of samtools' commands, no bcftools or minibwa; December 2026 | the nearest to this port, with another rule: where samtools loses data and still ends as a success, it keeps the data or stops, and samtools-rs gives samtools' bytes. Of 13,441 runs of hts-conformance, 2,139 of its release 1.25-R7 differed from samtools 1.25 (in those we looked at, its own name in @PG and the texts of errors) and none of samtools-rs 0.2.3's. Comparing the two turned up ten defects of samtools and htslib, all reported ([hts-conformance](https://github.com/gecube/hts-conformance/blob/main/KNOWN_DISCREPANCIES.md), rows 30-39) |
| [BenjaminDEMAILLE/samtools](https://github.com/BenjaminDEMAILLE/samtools) | a samtools fork with speed-ups in C (BAQ and MAPQ capping on the thread pool in `mpileup`, faster `stats` and `markdup`), offered upstream as pull requests | the C code itself, faster where those changes apply; they reach samtools if and when they are merged |
| [xsamtools](https://github.com/DataBiosphere/xsamtools) | htslib and bcftools in C, lightly modified to merge VCF streams without an index, packaged for pip, with Python pipes to Google Storage | the C code itself, built at install time; its last change is from July 2022 |
| [seqair](https://github.com/Softleif/seqair) | Rust library: BAM/SAM/CRAM/FASTA reading, a pileup engine, BCF and BAM writing; the I/O base of the methylation caller [rastair](https://github.com/bsbludwig/rastair); marked experimental | a library, not samtools/bcftools commands; its pileup is its own design, not `bcftools mpileup`. In our check its reads matched C byte for byte at about C's speed, with more memory; no `depth` |
| [mako](https://github.com/fg-labs/mako) | a fast SAM/BAM sorter in Rust, by the Fulcrum Genomics side (fg-labs) | one command (sort). Same record order as samtools sort except unmapped reads with tid -1 on reverse strand; in our runs it was 39% faster on coordinate and 73% on queryname sort, but used 1287 MB against C's 631 MB when spilling |
| [fgumi](https://github.com/fulcrumgenomics/fgumi) | Rust port of [fgbio](https://github.com/fulcrumgenomics/fgbio): high-performance UMI tools for NGS data (including its own `sort`) | other tools (UMI grouping, consensus), not samtools commands; its `sort` is checked against samtools without the order of equal records, so not byte for byte; CRAM goes through an embedded htslib |
| [gatk-rs](https://github.com/IPNP-BIPN/gatk-rs), [picard-rs](https://github.com/IPNP-BIPN/picard-rs), [htsjdk-rs](https://github.com/IPNP-BIPN/htsjdk-rs), [bwa-mem4](https://github.com/IPNP-BIPN/bwa-mem4) | Rust ports of GATK 4.7, Picard 3.5 (121 tools), htsjdk 5.0 and bwa-mem2, all aiming at byte-identical output; work in progress, largely written with Claude | the same idea on the Java side and for bwa-mem2: no samtools/bcftools port. htsjdk-rs is being retired in favour of noodles (htsjdk-rs#352); [RuHTSJDK](https://github.com/BioCode-Commons/RuHTSJDK) is a separate HTSJDK port for RuGATK/RuPicard |
| [SeqAn](https://github.com/seqan/seqan3) (SeqAn 3; [SeqAn 2](https://github.com/seqan/seqan)) | a C++ library of sequence-analysis algorithms (alignment, indices, search) and file I/O | building blocks for writing tools, not samtools/bcftools commands |

## How this was made

Most of the work (the port, the harness and the analysis) was done by Claude Opus 5.5 on my Mac; I directed it and
checked the results myself.

## License

MIT (`LICENSE`). Most of the logic is ported from htslib, samtools and bcftools (MIT/BSD) and minibwa (MIT), and
minibwa's default index builder from libsais (Apache-2.0, bundled with minibwa). Those parts keep their original
notices (`THIRD_PARTY_NOTICES.md`).
