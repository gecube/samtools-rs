# samtools-rs in GenACGT

samtools-rs is a Rust port of samtools and bcftools 1.25, and of minibwa r429, the aligner GenACGT ships. It keeps
their command-line interface, and on the commands and arguments it covers its output is theirs byte for byte. This
note is for bundling it with [GenACGT](https://github.com/Okungurov/GenACGT) next to the stock tools: what is covered,
how to use it for the whole-genome gVCF step and for alignment, what it gains there, and how to check it.

## What a release holds

`samtools-rs-VERSION-macos-arm64.tar.gz` (and its `.sha256`, as `shasum -a 256` prints it):

| File | What |
|---|---|
| `bin/samtools`, `bin/bcftools` | one program under two names; it chooses by the name it is run as (argv[0]), so keep these two names, in a folder of their own |
| `bin/minibwa` | minibwa r429 (`index`, `map`), a program of its own |
| `LICENSE` | MIT |
| `THIRD_PARTY_NOTICES.md` | the htslib/samtools/bcftools and minibwa code the port derives from (MIT/BSD), file by file, and libsais (Apache-2.0) |
| `THIRD_PARTY_LICENSES.txt` | the Rust crates compiled in, and libdeflate, with their licence texts (MIT, Apache-2.0, Zlib, Unlicense) |
| `CONFORMANCE` | the hts-conformance commit it passed, and the counts |
| `docs/GENACGT.md` | this note |

The program links only macOS's own libraries (`/usr/lib/libz.1.dylib`, `/usr/lib/libSystem.B.dylib`; libdeflate 1.27
is built in), its minimum macOS is 26.0, and it is arm64. The release workflow checks all three before it publishes.
`samtools --version` and `bcftools --version` name the port and its version on the first line
(`bcftools 1.25 (samtools-rs VERSION)`), so GenACGT's Tools window can tell it from the stock tools; `minibwa version`
prints `0.7-r429-dirty (samtools-rs VERSION)` (the stock one prints `0.7-r429-dirty`), while the SAM's @PG keeps
`VN:0.7-r429-dirty`.

## How it is checked

[hts-conformance](https://github.com/gecube/hts-conformance) runs every case on samtools/bcftools 1.25 built from
their release tarballs (the oracle) and on the port, and compares stdout, the files written (BAM decoded, BGZF text
decompressed), and exit codes. The cases are GenACGT's own calls, taken from its sources: the flags it passes, on
upstream test data and on synthetic data made for the purpose (a small genome with planted variants, a male and a
female sample, chrM at 600x; a bgzipped reference too). Slices 1-5 pass on macOS: 105,985 of 106,000 comparisons, the other 15 being known
misbehaviours of samtools/bcftools themselves (filed upstream). BGZF output (BAM, compressed VCF, BCF) is byte for
byte htslib's: the same libdeflate levels and the same block boundaries.

minibwa (slice 7) is checked against minibwa r429 built as GenACGT builds it (`make omp=0`): `index` with the default
builder, `-l` and `-l -b 200k`, and `map` with no options and with GenACGT's (`-t 4 -Y -R ... -H file|string`, `-K 50m`,
`-K 2m`), on paired files, single-end and long reads, interleaved stdin and malformed read files: 75 of 75. The
index's bytes and the SAM's are compared (the @PG line included); `[M::...]` progress lines on stderr are not.

## What GenACGT calls, and what is covered

| Covered (GenACGT's arguments) | Not covered |
|---|---|
| samtools `view`, `index`, `idxstats`, `flagstat`, `quickcheck`, `sort`, `merge`, `cat`, `reheader`, `faidx`, `collate`, `fixmate`, `markdup`, `fastq`, `import` | samtools `mpileup` (the text pileup: Y and mtDNA haplogroups, alignment statistics, PersonSplit), samtools `coverage` |
| bcftools `view`, `query`, `index`, `sort`, `concat`, `filter`, `mpileup`, `call` | bcftools `consensus`, `convert` |
| BAM, CRAM 2.1/3.0/3.1 (read: view, index, idxstats, flagstat, quickcheck, sort, collate, fixmate, markdup, fastq, bcftools mpileup), SAM, FASTQ, FASTA, VCF, BCF | CRAM output; CRAM into merge, cat, reheader |
| minibwa `index` (default and `-l`, `-b`, `-s`, `-u`, `-t`), `map` (`-t`, `-Y`, `-R`, `-H`, `-K`, the defaults; two files, one, or `-`), `version` | minibwa `map --meth`, `-f` (PAF), `--chain-only`; `index --meth`; `mem`, `fastmap` and the other subcommands |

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

## CRAM input

GenACGT unpacks a lab's CRAM with `samtools collate -u -O -@ N --reference REF in.cram tmp | samtools fastq ...` and
converts one with `samtools view -@ N -b`. With `-@` the port decodes the CRAM's slices on threads as samtools does
(htslib's thread pool: slices read a few containers ahead, decoded on the threads, the records handed out in order),
and decodes rANS with NEON as htscodecs does. On intact files the output is samtools' byte for byte at every `-@`:
besides the contract's cases, every command that reads CRAM with threads was compared with samtools at `-@ 1`, 2 and
8 on CRAM 2.1, 3.0 and 3.1 files (multi-slice, multi-reference, name-sorted, region queries) and on the 10M-read file
below. (On a CRAM cut short inside a slice, samtools' own output with threads depends on timing; NOTES.md.)

On a 10M-read CRAM 3.1 (155 MB, 151 bp pairs), Apple M4 Pro, samtools and the port run alternately, medians of 3
(wall / CPU / peak memory):

| | samtools 1.25 | samtools-rs |
|---|---|---|
| `view -u -@ 8` | 1.03 s / 6.5 s / 325 MB | 0.82 s / 6.5 s / 366 MB |
| `view -u -@ 1` | 4.96 s / 5.7 s / 152 MB | 4.42 s / 5.8 s / 153 MB |
| `view -u` | 4.87 s / 4.9 s / 28 MB | 5.48 s / 5.5 s / 168 MB |
| `collate -@ 8 -u -O --reference REF` \| `fastq -n -F 0x900 -c 6 -1 -2 -0 -s` | 68.7 s / 87.5 s / 567 MB | 58.4 s / 79.4 s / 407 MB |

The pipeline's time is mostly fastq's gzip compression at level 6 (one thread in both) after collate's first pass.
Without `-@` samtools loads only the part of the reference a slice covers; the port, like samtools with threads,
loads whole sequences, hence its memory there.

## Unpacking in parts in one read (`fastq-parts`, a prototype)

GenACGT unpacks a BAM or CRAM in N parts with N chains, each reading and decoding the whole file:
`view -u -@ 2 -e '<pair key> in [edges[i], edges[i+1])' [-T REF] in | collate -u -O -@ 2 -n 64 - collate<i> |
fastq -n -F 0x900 -@ 2 -c 1 -1 part<i>_R1.fastq.gz -2 part<i>_R2.fastq.gz -0 /dev/null -s part<i>_single.fastq.gz -`
(pair key `((pos < mpos) * pos + (pos >= mpos) * mpos) % 100`, edges `Pipelines.unpackEdges`). `samtools fastq-parts
-p N [--unplaced-share F] -n 64 -@ T [--reference REF] in outdir` decodes the file once, sends each read to its part's
own collate temporary files (`collate<i>.NNNN.bam`) and runs each part's second pass (collate's sort, fastq's writer)
on a thread of its own. Each part's reads reach its collate in the order its `view -e` gives them, so the part files
decompress to the chains' bytes. The port's gzip is not zlib's, so the .gz bytes differ; with `--samtools PATH` each
part's collated reads go to `PATH fastq` with the same options as uncompressed BAM, and the .gz files are that
samtools' own bytes as well.

Checked against the chains run with samtools 1.25: N = 1, 2, 4, 6 on a BAM and CRAM 3.0/3.1 test file with lone
mates, secondary and supplementary reads, single-end reads, reads with no quality, unplaced pairs and pairs whose
mate fields disagree (sorted and unsorted), and on the corpus' pe small BAM and CRAM: every part file identical
decompressed, and compressed with `--samtools`. Timed on 10M 151 bp pairs, N = 6, M5 Pro shared (load 9-34), medians
of 3 (wall / CPU / peak memory of all processes):

| input | 6 chains (samtools 1.25) | `fastq-parts -@ 8` | `fastq-parts -@ 8 --samtools` |
|---|---|---|---|
| BAM, query-grouped, 923 MB | 13.1 s / 104.9 s / 191 MB | 4.4 s / 34.2 s / 209 MB | 6.0 s / 43.6 s / 252 MB |
| BAM, sorted, 590 MB | 12.9 s / 101.0 s / 189 MB | 5.0 s / 33.9 s / 210 MB | 6.3 s / 43.2 s / 249 MB |
| CRAM 3.1 of it, 156 MB | 14.4 s / 123.3 s / 1121 MB | 4.6 s / 37.7 s / 459 MB | 5.6 s / 47.6 s / 482 MB |

## minibwa

`bin/minibwa` takes GenACGT's calls unchanged:

```
minibwa index [-l] REF.fa REF.fa
minibwa map -t N -Y [-K 50m] -R '@RG\tID:...\tSM:...' [-H kitcard.txt] REF.fa R1.fq.gz R2.fq.gz > out.sam
```

(one read file, or `-` for interleaved reads on stdin, as well). The index it writes (`.l2b`, `.mbw`) is the C's byte
for byte, with or without `-l`, so either program can map with an index the other built; the SAM is the C's byte for
byte for every `-t` (only the @PG CL line differs when `-t` does, as in the C).

It is about as fast as the C, not faster: the work is the same FM-index search and SIMD alignment, ported as they are.
Measured with synthetic data on an Apple M4 Pro (the C and the port run alternately, medians; wall / CPU / peak memory):

| | minibwa r429 | samtools-rs |
|---|---|---|
| `index`, 200 Mb genome | 11.9 s / 11.5 s / 2.3 GB | 11.2 s / 11.0 s / 2.3 GB |
| `index -l`, 200 Mb genome | 116 s / 116 s / 560 MB | 100 s / 103 s / 518 MB |
| `map -t 8 -Y -R`, 1M pairs of 150 bp on that genome | 4.39 s / 30.6 s / 1.67 GB | 4.22 s / 29.7 s / 1.52 GB |
| `map -t 1 -Y -R`, same reads | 29.9 s / 29.8 s / 1.09 GB | 29.4 s / 29.3 s / 1.07 GB |

Options outside GenACGT's are ported too (presets, scoring, pairing, `-b cs|ds|MD`, ...) but checked only on the
synthetic sets; `map --meth`, `-f` (PAF), `--chain-only`, `index --meth` and the subcommands other than `index`, `map`
and `version` are refused.

## Checking it in GenACGT

The gVCF made with the port must equal the one made with bcftools: run `tools/validate/hg002_chr20.sh` (or one export)
with the port off and on and compare the pieces (`bcftools view` of each, or the files' bytes, which are equal too).
Any difference is a bug in the port: please send the command and the input region.

For minibwa: map one kit with the stock minibwa and with the port, same arguments, and compare the SAM files (`cmp`);
the index files can be compared the same way.

## Limits of this release

- macOS on Apple silicon only. (minibwa's x86-64 SSE4.1 code compiles but has not been run.)
- minibwa `index -l` on a genome of under 8 bases or of exactly 9 fails as the C's does (exit 1 or a crash), after
  writing the .l2b.
- CRAM is read, not written; merge, cat and reheader take BAM only. The reference is never fetched over the network:
  `-T`/`-f`, then REF_CACHE and local REF_PATH directories by the @SQ M5, then the @SQ UR file.
- bcftools itself computes BAQ differently on x86-64 and on arm64 (a read with zero alignment likelihood gets BAQ on
  arm64 and not on x86-64); the port follows the CPU it is built for, so this macOS build matches bcftools on
  Apple silicon.
