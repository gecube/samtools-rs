# samtools-rs in GenACGT

samtools-rs is a Rust port of samtools and bcftools 1.25. It keeps their command-line interface, and on the commands
and arguments it covers its output is theirs byte for byte. This note is for bundling it with
[GenACGT](https://github.com/Okungurov/GenACGT) next to the stock tools: what is covered, how to use it for the
whole-genome gVCF step, what it gains there, and how to check it.

## What a release holds

`samtools-rs-VERSION-macos-arm64.tar.gz` (and its `.sha256`, as `shasum -a 256` prints it):

| File | What |
|---|---|
| `bin/samtools`, `bin/bcftools` | one program under two names; it chooses by the name it is run as (argv[0]), so keep these two names, in a folder of their own |
| `LICENSE` | MIT |
| `THIRD_PARTY_NOTICES.md` | the htslib/samtools/bcftools code the port derives from (MIT/BSD), file by file |
| `THIRD_PARTY_LICENSES.txt` | the Rust crates compiled in, and libdeflate, with their licence texts (MIT, Apache-2.0, Zlib, Unlicense) |
| `CONFORMANCE` | the hts-conformance commit it passed, and the counts |
| `docs/GENACGT.md` | this note |

The program links only macOS's own libraries (`/usr/lib/libz.1.dylib`, `/usr/lib/libSystem.B.dylib`; libdeflate 1.27
is built in), its minimum macOS is 26.0, and it is arm64. The release workflow checks all three before it publishes.
`samtools --version` and `bcftools --version` name the port and its version on the first line
(`bcftools 1.25 (samtools-rs VERSION)`), so GenACGT's Tools window can tell it from the stock tools.

## How it is checked

[hts-conformance](https://github.com/gecube/hts-conformance) runs every case on samtools/bcftools 1.25 built from
their release tarballs (the oracle) and on the port, and compares stdout, the files written (BAM decoded, BGZF text
decompressed), and exit codes. The cases are GenACGT's own calls, taken from its sources: the flags it passes, on
upstream test data and on synthetic data made for the purpose (a small genome with planted variants, a male and a
female sample, chrM at 600x; a bgzipped reference too). Slices 1-5 pass on macOS: 105,985 of 106,000 comparisons, the other 15 being known
misbehaviours of samtools/bcftools themselves (filed upstream). BGZF output (BAM, compressed VCF, BCF) is byte for
byte htslib's: the same libdeflate levels and the same block boundaries.

## What GenACGT calls, and what is covered

| Covered (GenACGT's arguments) | Not covered |
|---|---|
| samtools `view`, `index`, `idxstats`, `flagstat`, `quickcheck`, `sort`, `merge`, `cat`, `reheader`, `faidx`, `collate`, `fixmate`, `markdup`, `fastq`, `import` | samtools `mpileup` (the text pileup: Y and mtDNA haplogroups, alignment statistics, PersonSplit), samtools `coverage` |
| bcftools `view`, `query`, `index`, `sort`, `concat`, `filter`, `mpileup`, `call` | bcftools `consensus`, `convert` |
| BAM, CRAM 2.1/3.0/3.1 (read: view, index, idxstats, flagstat, quickcheck, sort, collate, fixmate, markdup, fastq, bcftools mpileup), SAM, FASTQ, FASTA, VCF, BCF | CRAM output; CRAM into merge, cat, reheader |

Outside the covered commands and arguments the port refuses with "not supported by this port" (exit 1) rather than
guess. So it does not replace the stock tools: use it where it is checked and where it pays, and keep samtools and
bcftools for the rest.

## The first use: the whole-genome gVCF pieces

GenACGT runs each piece of the genome as a pipe (PipelineExport, the gVCF export):

```
bcftools mpileup -f REF -r REGION -G readgroups.txt -q 20 -Q 20 -d 500 -a FORMAT/AD,FORMAT/DP -Ou INPUT \
  | bcftools call -m --gvcf 1,4,10 --ploidy-file ploidy.txt -S samples.txt -Oz -o piece.vcf.gz
```

The port has one subcommand of its own, `mpileup-call`, which runs both in one process with the same arguments:

```
SAMTOOLS_RS_ACCEL=all bcftools mpileup-call -f REF -r REGION -G readgroups.txt -q 20 -Q 20 -d 500 \
  -a FORMAT/AD,FORMAT/DP -Ou INPUT -- -m --gvcf 1,4,10 --ploidy-file ploidy.txt -S samples.txt -Oz -o piece.vcf.gz
```

Its output is the pipe's, byte for byte (`piece.vcf.gz` included), and its exit status is the pipe's as one process
gives it: mpileup's when mpileup fails, else call's. The mpileup part's `-O` is accepted and ignored; `-o` there is
refused. The input is a BAM with its .bai or a CRAM with its .crai, decoded against `-f`. The reference may be plain or
bgzipped (`.fa.gz` with its `.fai` and `.gzi`), as with bcftools; a missing index is built beside it as bcftools
builds it.

`SAMTOOLS_RS_ACCEL` turns on the port's accelerations; the output is the same with or without it (the release
workflow runs slice 5, mpileup and call, both ways):

| Value | What |
|---|---|
| unset or empty | the plain code |
| `neon` | BAQ for four reads at once with NEON (Apple silicon), bit for bit the scalar result |
| `gvcf` | in `mpileup-call` with `--gvcf`: a position where every passing base is the reference goes straight into call's gVCF block, without building the record mpileup would write and call would read; taken only where the full path is certain to end in that block |
| `all` | both |

`SAMTOOLS_RS_ACCEL_STATS=1` prints to stderr the share of positions the `gvcf` path took.

Measured on the synthetic 30x genome of hts-conformance's performance set, 5 Mb of one chromosome, GenACGT's
arguments, macOS on an Apple M4 Pro (best of three, interleaved, with background load 5-6):

| | wall | CPU |
|---|---|---|
| bcftools 1.25, the pipe | 5.29 s | 7.79 s |
| samtools-rs, the pipe | 5.17 s | 5.99 s |
| samtools-rs, `mpileup-call` | 4.09 s | 5.71 s |
| samtools-rs, `mpileup-call`, `SAMTOOLS_RS_ACCEL=all` | 1.91 s | 2.22 s |

GenACGT runs the pieces side by side on every core, so the CPU column is the one that scales: about 3.5 times less.
On the 30x kit timed in GenACGT's docs/PERFORMANCE.md (M5 Pro) the gVCF step took 10:57; at that ratio it would take
about 3-4 minutes. That is an estimate from synthetic data: real reads have more sequencing errors, so the fast path
takes fewer positions (about 95-99.6% of SNP sites on the synthetic and 1000 Genomes test data), while BAQ, which
NEON speeds up, weighs more on real data.

## Checking it in GenACGT

The gVCF made with the port must equal the one made with bcftools: run `tools/validate/hg002_chr20.sh` (or one export)
with the port off and on and compare the pieces (`bcftools view` of each, or the files' bytes, which are equal too).
Any difference is a bug in the port: please send the command and the input region.

## Limits of this release

- macOS on Apple silicon only.
- CRAM is read, not written; merge, cat and reheader take BAM only. CRAM decoding is single-threaded (`-@` does not
  split it). The reference is never fetched over the network: `-T`/`-f`, then REF_CACHE and local REF_PATH
  directories by the @SQ M5, then the @SQ UR file.
- bcftools itself computes BAQ differently on x86-64 and on arm64 (a read with zero alignment likelihood gets BAQ on
  arm64 and not on x86-64); the port follows the CPU it is built for, so this macOS build matches bcftools on
  Apple silicon.
