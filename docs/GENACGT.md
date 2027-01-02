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
prints `0.7-r429-dirty (samtools-rs VERSION)` (the stock one prints `0.7-r429-dirty`) and a second line,
`Extensions: rs-fixmate rs-output-fmt`, while the SAM's @PG keeps `VN:0.7-r429-dirty`.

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
| samtools `view` (`-L` and `-M`, the mixed-sample split's, since 0.2.0), `index` (BAI; CSI with `-c` and `-m` since 0.2.5), `idxstats`, `flagstat`, `quickcheck`, `sort`, `merge`, `cat`, `reheader`, `faidx`, `collate`, `fixmate`, `markdup`, `fastq`, `import`, `mpileup` (the text pileup: Y and mtDNA haplogroups, alignment statistics, PersonSplit; since 0.1.4, BAQ since 0.1.5), `coverage` (since 0.1.4) | |
| bcftools `view`, `query`, `index`, `sort`, `concat` (with `--naive`), `filter`, `mpileup`, `call`, `convert --gvcf2vcf` (since 0.1.4), `consensus` (since 0.2.0: the mitochondrion's sequence, every option) | the other `convert` modes; `query` of several files at once (`-v LIST` works) and with functions in its format (`%MAX(AD)`) |
| BAM, CRAM 2.1/3.0/3.1 (read: view, index, idxstats, flagstat, quickcheck, sort, collate, fixmate, markdup, fastq, bcftools mpileup, and `cat` since 0.2.0, with `-r`/`-p`/`-q` since 0.2.2; written by `view` and `import` since 0.1.5, by `markdup` since 0.1.7, by `sort` since 0.1.8, and read and written by `merge` after 0.2.4: 3.0 and 3.1, `embed_ref=0/1/2`, `no_ref`, `--write-index`), SAM, FASTQ, FASTA, VCF, BCF | CRAM output of the others, and the `small`/`archive` profiles; CRAM into reheader |
| minibwa `index` (default and `-l`, `-b`, `-s`, `-u`, `-t`), `map` (`-t`, `-Y`, `-R`, `-H`, `-K`, the defaults; two files, one, or `-`), `version` | minibwa `map --meth`, `-f` (PAF), `--chain-only`; `index --meth`; `mem`, `fastmap` and the other subcommands |

Outside the covered commands and arguments the port refuses with "not supported by this port" (exit 1) rather than
guess. So it does not replace the stock tools: use it where it is checked and where it pays, and keep samtools and
bcftools for the rest.

AlignmentStats reads a CRAM whose reference is missing with `view --input-fmt-option required_fields=0x1FF`. Since
0.2.4 the port's view takes `required_fields=`, but in base 10 only, because samtools 1.25 does (htslib 1.24 took hex
too): with 0x1FF both print `Unrecognised suffix 'x1FF'` and fail. `required_fields=511` is the same mask and works in
1.24, 1.25 and the port.

`--input-fmt-option 'filter=EXPR'` is taken by every command that reads alignments, merge among them (0.2.4 refused it
with "not supported by this port"): the command works as if the reads the expression is not true for were not in the
file, so `coverage --input-fmt-option 'filter=mapq>=20 && !flag.dup'` needs no `view -e ... |` before it. On CRAM,
samtools' fastq, idxstats and `view -c` do not decode every field, and the filter is tested on what they decode: with
`mapq>20` all reads pass there, in the port too. Use `view -e` into them, or BAM.
After 0.2.4 `bcftools sort` keeps to `-m` (768M by default, as bcftools) and puts temporary files where `-T` says; up to
0.2.4 it held the whole input in memory, 2 GB for 1.5M records. It prints bcftools' lines on stderr now (`Writing to
DIR`, `Merging N temporary files`, `Done`, `Cleaning`), and a sort that is killed leaves no temporary files behind.
`bcftools view`, `filter`, `concat` and `sort` also fail when the last piece of the output cannot be written (a full
disk); they used to end with exit status 0. After 0.2.4 `-W[=csi|tbi]` (`--write-index`) works
in `view`, `filter`, `concat`, `sort`, `call`, `mpileup` and `convert`: the index is written with the output, the same
bytes as bcftools', so `bcftools index` need not read the output again.

## The mitochondrion's sequence: `bcftools consensus` (since 0.2.0)

Haplogroups.findMT's `bcftools consensus -f ref.fa [-m thin.bed] -o chrM.fa chrM.vcf.gz`, which GenACGT ran on the stock
bcftools until now (0.1.9 and earlier answer `[E::main] unrecognized command 'consensus'`, exit 1), runs on the port;
with it every bcftools command GenACGT runs is covered. The FASTA, the stderr
(`Note: applying REF,ALT variants`, the `The site chrM:N overlaps with another variant, skipping...` lines,
`Applied N variants`) and the exit status are bcftools 1.25's, on its errors too (a REF that does not match the
reference, an unindexed or truncated VCF, a missing file): hts-conformance's `cons_*` cases, GenACGT's call with and
without the mask among them, compare all three and every file written.

Every option of consensus is ported, none is refused: `-m`/`--mask-with` (several masks; BED, tab-delimited or VCF by
the file's name), `-s`/`-S`, `-H`, `-I`, `-M`, `-a`, `--mark-del`/`--mark-ins`/`--mark-snv`, `-p`, `-c` (chain file),
`--regions-overlap`, and `-i`/`-e` with the expressions the port's `view` and `filter` take. As in the C, the VCF must
be bgzipped and indexed (.csi or .tbi; BCF with .csi), every sequence of the reference is written (those without
records as they are), and a reference cut by `samtools faidx REF chr:from-to` takes the records of that region.
On GenACGT's call (the corpus chrM, 133 records, the mask) both take under 10 ms, about 27 M instructions each, most of
it starting the process; on a 30 Mb sequence with 60,000 variants and 2,000 mask intervals the port takes 0.11 s (0.10 s
CPU, 4.0 MB) against bcftools' 0.17 s (0.15 s, 3.2 MB) (M4 Pro, load 8, medians of 5, the same FASTA).

One behaviour of bcftools 1.25 to know about: when the VCF has samples and `-s` is not given, consensus applies
IUPAC codes from each record's FORMAT/GT (`Note: applying IUPAC codes based on FORMAT/GT in sample S`), and a site
whose GT is `0` is applied as its REF and counted. GenACGT's majority-allele VCF is sites-only, so it gets the
REF,ALT variants (`-s -` asks for the same with a VCF that has samples).

## The BAM and its CRAM archive in one pass

GenACGT's build ends in `samtools markdup ... - x.bam##idx##x.bam.bai`, and its Make CRAM reads that BAM again:
`samtools view -@ 1 -O cram,version=3.1 -T REF --output-fmt-option embed_ref=1 -o x.cram x.bam`. The port's markdup
writes both at once:

```
samtools markdup -@ N --write-index -f stats.txt -T tmp --reference REF \
    --rs-also-output x.cram --rs-also-output-fmt cram,version=3.1,embed_ref=1 --rs-also-output-optional \
    - x.bam##idx##x.bam.bai
```

The BAM and its index are the ones markdup writes without the option. The CRAM and its .crai are the ones
`samtools markdup ... -O cram,version=3.1,embed_ref=1 - x.cram` would write, but for the @PG line's CL, which shows
the command that ran (hts-conformance's `also_*` cases compare every file, with --no-PG, against two runs of
samtools: byte for byte). A CRAM made from the finished BAM instead has one more @PG line, `samtools view`'s. `--rs-also-output-optional` makes a failure of the CRAM (a full disk,
a reference that does not load) a warning: its partial file is removed and markdup ends as it would have. Without
it the failure fails markdup, as an output failure does. `--write-index` and `--reference` apply to both outputs;
`--rs-also-output-fmt` takes -O's format and options (default: from the name, .cram, .sam, else BAM). One second
output for now; samtools refuses the options (`unrecognized option`, exit 1), and `samtools --version` lists them
(`Extensions: markdup sort --rs-also-output`) for GenACGT to check first. A build that marks no duplicates ends in
`samtools sort ... -o x.bam##idx##x.bam.bai`, which takes the same options.

What it saves is Make CRAM's reading of the finished BAM: on a 30x genome about 60-80 GB of BAM read and inflated
again, one to two minutes from an internal SSD, five or so from an external disk. The CRAM's own encoding is the same
work either way, now beside markdup on the same threads.

## markdup's memory at a very deep position

markdup holds all reads that start within a read's length of the one being read, so its memory follows the depth: a
few tens of MB on a 30x genome, GB where millions of reads share a position (amplicons, a collapsed repeat, chrM of a
deep sample). `SAMTOOLS_RS_MARKDUP_MEM=512M` in its environment bounds the records it holds; the rest of them wait in a
temporary file in the `-T` folder, deleted from it as soon as it is made, so nothing is left behind if the run is
killed. The files and the messages are the same with and without it. It is off by default, and slows nothing down until
the limit is reached. 6 million reads at one position took 2.5 GB without it and 0.7 GB with 512M, for 1.5 times the CPU
time and 0.5 GB of disk (M4 Pro; samtools 1.25: 4.5 GB). A value that is not a size stops markdup with exit status 1
before it opens a file.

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
builds it. Building it (`samtools faidx REF` too) takes about 2 MB of memory; up to 0.2.4 it took the FASTA's size, 3 GB
for a human genome.

`SAMTOOLS_RS_ACCEL` turns on the port's accelerations; the output is the same with or without it (the release
workflow runs slice 5, mpileup and call, both ways):

| Value | What |
|---|---|
| unset or empty | the plain code |
| `neon` | BAQ for four reads at once with NEON (Apple silicon), bit for bit the scalar result: in bcftools `mpileup` and `mpileup-call` the reads of a column, in samtools `mpileup` with `-f` and one input up to 64 reads taken ahead on the current reference |
| `gvcf` | in `mpileup-call` with `--gvcf`: a position where every passing base is the reference goes straight into call's gVCF block, without building the record mpileup would write and call would read; taken only where the full path is certain to end in that block |
| `bgzf` | every BAM and BGZF input read with `-@` (view, sort and merge inputs, markdup, collate, fixmate, fastq, flagstat, index, import of BGZF FASTQ) goes through the port's own reader: one thread reads batches of up to 8 blocks, the `-@` threads inflate them with libdeflate, about two batches per thread in flight (at most 32), starting small after an index seek; without `-@` the input is inflated on the calling thread as before. Damaged input (a block cut short, no EOF block, a bad block header) gives htslib's messages and exit status as without the flag |
| `dense` | `samtools sort` keeps its records packed in memory: about 14% less at the peak, the same speed (NOTES.md) |
| `all` | all four |
| `gpu` | `minibwa map` only, and not part of `all`: mate rescue's local alignments on the Mac's GPU (below, under minibwa) |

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

The `view -u` row was measured before the port unpacked rANS Nx16's packed symbols through a table, as htscodecs does.
On a CRAM 3.1 of 2M chr20 pairs (71 MB, written by samtools 1.25 `view -C`), Apple M4 Pro, medians of 5 run alternately:
`view -u -T REF x.cram chr20` took 2.00 s with samtools, 2.33 s with the port before and 1.94 s after (CPU the same as
wall); GenACGT's `view -u -T REF x.cram chr20 | flagstat -@ 8 -` 2.18 s with samtools and 2.10 s with the port.

### Joining CRAM pieces with `cat` (since 0.2.0)

`samtools cat -o joined.cram piece1.cram piece2.cram ...` (also `-o -`, `--no-PG`, `-h FILE`, `-b LIST`) runs on the
port, so a build's CRAM written in pieces side by side no longer needs the stock samtools: the joined file is samtools
1.25's byte for byte. As in samtools: the pieces' CRAM versions must agree ("input files have differing version
numbers", exit 1), BAM and CRAM do not mix; the header is the first piece's (or `-h`'s) with the other pieces' @RG
lines added and, unless `--no-PG`, a `@PG ID:samtools ... CL:samtools cat ...` line; each piece's containers are copied
as they are, so the record counters start again at each piece; the reference is not needed (the pieces' @SQ M5 are
kept); no .crai is written (`samtools index joined.cram` makes one). Pieces of one build share their @RG lines, and then
nothing is changed in them. A piece whose only @RG is not the first of the joined header's (pieces of different read
groups) has its RG renumbered in every container, which samtools can do only when the read group is the same for every
read of a container (all of them that @RG, or all of them none: then all get it); otherwise both fail with "Cannot
change RG number".

### Cutting a region out of a CRAM with `cat -r` (since 0.2.2)

`samtools cat -r chrY -o chrY.cram build.cram` (and `-r chrM`) runs on the port and gives samtools 1.25's file byte for
byte. It needs the CRAM's index (`build.cram.crai`; not from stdin). The containers inside the region are copied
without decoding; a container that is only partly inside (at most one at each end, or a multi-reference one with
several contigs) is decoded and the region's reads are encoded again as one container, so the reference must be found
as for `view` (the @SQ M5/UR, REF_PATH; there is no `--reference` for cat); `-f` copies those whole instead (faster, a
few reads outside the region). A whole contig of a sorted CRAM is mostly copied: the cut is near-instant on a whole
genome. The rest of samtools' options work too: `-r chr:beg-end`, `-r '*'` (unmapped), `-r '#:A-B'` (containers by
number), `-p N/M` (part N of M of the region's containers), `-q` (the number of containers, the first and the last),
`--no-PG`, `-o -`, `--output-fmt-option level=N` (for the containers encoded again). As in samtools, `-p` without `-r`
copies the whole file for `1/M` and nothing for higher N (a samtools quirk), and a contig with no reads in the index
fails with "Failed to query index".

## minibwa

`bin/minibwa` takes GenACGT's calls unchanged:

```
minibwa index [-l] REF.fa REF.fa
minibwa map -t N -Y [-K 50m] -R '@RG\tID:...\tSM:...' [-H kitcard.txt] REF.fa R1.fq.gz R2.fq.gz > out.sam
```

(one read file, or `-` for interleaved reads on stdin, as well). The index it writes (`.l2b`, `.mbw`) is the C's byte
for byte, with or without `-l`, so either program can map with an index the other built; the SAM is the C's byte for
byte for every `-t` (only the @PG CL line differs when `-t` does, as in the C).

`map` is faster than the C at the same output: it carries six speedups of the FM-index search, the suffix-array
lookups and the alignment scoring (from gecube/minibwa `apple-speed`, each of which keeps r429's SAM byte for byte),
reads the two FASTQ files on threads of their own, and formats the SAM on the mapping threads. `index` is the C's.
Measured on an Apple M4 Pro (14 cores, 24 GB) that was in use by other work (load 14 to 52), the programs run in turn,
medians of 5; wall / CPU / peak memory:

| | minibwa r429 | samtools-rs |
|---|---|---|
| `index`, 200 Mb genome | 11.9 s / 11.5 s / 2.3 GB | 11.2 s / 11.0 s / 2.3 GB |
| `index -l`, 200 Mb genome | 116 s / 116 s / 560 MB | 100 s / 103 s / 518 MB |
| `map -t 12 -Y -K 50m -R`, 5M pairs of 150 bp, 150 Mb genome | 10.3 s / 81.9 s / 853 MB | 4.9 s / 36.1 s / 1032 MB |
| `map -t 8 -Y -K 50m -R`, same | 10.8 s / 80.8 s / 906 MB | 5.6 s / 35.1 s / 956 MB |
| `map -t 1 -Y -K 50m -R`, same | 86.6 s / 80.8 s / 570 MB | 28.6 s / 27.8 s / 613 MB |

That genome is small. On GRCh38 the gain is much smaller: measured by GenACGT's maintainer on an M1 Pro with 16 GB
(macOS 27.3), the real GRCh38 index, 1.5 million real pairs, GenACGT's `map -t 8 -Y -K 50m`, 2 runs each:

| | wall | CPU | peak memory |
|---|---|---|---|
| minibwa r429 | 37.5-39.4 s | 285 s | 7.7 GB |
| samtools-rs 0.1.5, default | 33.5 s | 254 s | 6.6 GB |
| samtools-rs 0.1.5, `--mem=0` to `--mem=3`, `--profile=auto` | 33.7-34.5 s | 254-257 s | 6.4-6.6 GB |

The SAM was the C's every time. The memory saved is the packed suffix array (below). The speedups give less on a human
genome because its time goes elsewhere: in a `sample` profile of `map -t 14` on GRCh38 (9.5M HG002 pairs, an M4 Pro)
the seed extension (`ksw_extd2`) takes 32% of the busy CPU, mate rescue's local alignment 17%, the FM-index search and
SA lookups 24% (16% on a chr20-only index: an index of 6 GB misses the caches far more), the radix sorts 6%. Against
the small genome a read also has more candidate loci to extend. Four changes since aim at that (NOTES.md: faster
extension maxima, radix sort, reference unpacking, `ungap`); on those 9.5M pairs, two runs each in turn on a Mac in
use by other work, the SAM the same:

| `map -t 14 -Y -K 50m`, 9.5M pairs | instructions | cycles | wall |
|---|---|---|---|
| GRCh38 no-ALT | -9.5%, -8.8% | -10.9%, -5.0% | 83.7 -> 73.6 s, 97.1 -> 99.7 s |
| T2T-CHM13 | -9.5%, -8.9% | -12.5%, -8.1% | 76.7 -> 63.5 s, 73.9 -> 71.4 s |

GRCh38 is measured first because most labs still deliver kits on it, and the port is made faster there too. The main
focus, though, is T2T-CHM13: the more promising reference, complete and without GRCh38's gaps and falsely duplicated
regions. The four changes above were measured on both.

### minibwa, fixmate and view in one process

GenACGT's aligning step is three programs joined by pipes, the SAM text between the first two:

```
minibwa map -t N -Y -K 50m -R '@RG...' [-H kitcard.txt] REF R1 R2 | samtools fixmate -m -u - - | samtools view -b -1 -o unsorted.bam -
```

samtools-rs's minibwa (since 0.1.8) does all three itself, and writes the same file:

```
minibwa map -t N -Y -K 50m -R '@RG...' [-H kitcard.txt] --rs-fixmate --rs-output-fmt bam,level=1 -o unsorted.bam REF R1 R2
```

`--rs-output-fmt bam,level=N` writes BAM at that level (alone: `minibwa map | samtools view -O bam,level=N`);
`--rs-fixmate` adds `samtools fixmate -m`. Without `-o` the BAM goes to stdout: `bam,level=0` is what `fixmate -m -u
- -` writes into a pipe, for the YFull mode's `| samtools sort`. On the mapping threads the records are made BAM
directly, as samtools reads the SAM line (bamrec.rs); fixmate's own code then fixes each template, and the BGZF
blocks are compressed on two threads of their own.

The file is the chain's byte for byte after its header block (the C chain's, stock samtools 1.25; checked on 1M real
pairs on GRCh38 and T2T-CHM13, and on chr20 at `-t 1, 2, 3, 14` with `--outn`, `--xa`, `-b MD`, `-H`, single-end and
`--fmt-chunk` set either way). The header differs in its @PG lines only: the chain has minibwa's, then one for
`samtools fixmate` and one for `samtools view`; the one process has minibwa's only, its CL showing `--rs-fixmate
--rs-output-fmt ...`. **GenACGT reads those lines**: `LabProvenance.isAppBuild` (GenACGTKit/LabProvenance.swift) takes
a file for the app's own build when it has the @PG of a `samtools fixmate` run from the app bundle, or an aligner given
a header from a run's folder. A build in one process without a kit header has neither, and would be taken for the
lab's file (the mistake fixed there on 6 December 2026). Before GenACGT runs `--rs-fixmate`, isAppBuild has to know
the bundled minibwa's @PG line with `--rs-fixmate` in its CL as well.

The stock minibwa refuses both options (`[ERROR] unknown option`, exit 1). GenACGT can tell the binaries apart by the
second line of `minibwa version`, `Extensions: rs-fixmate rs-output-fmt`, and keep the chain for the stock one.

Speed, on 1M real pairs (GenACGT's `map -t 14 -Y -K 50m -R`), an M4 Pro in use by other work (load 11 to 21), the two
in turn, 5 runs each, medians; wall / CPU of all the processes / peak memory:

| | the chain | one process | |
|---|---|---|---|
| GRCh38 no-ALT | 8.50 s / 93.0 s / 6.69 GB | 8.37 s / 92.2 s / 6.71 GB | wall -1.5% (inside the chain's spread), CPU -0.9% |
| T2T-CHM13 | 8.31 s / 78.6 s / 6.84 GB | 7.92 s / 78.4 s / 6.92 GB | wall -4.7%, CPU -0.3% |

In the chain fixmate took 1.8 and `view -b -1` 3.0 of the CPU seconds. The one process saves the pipes, the SAM
text's printing and parsing and the second decoding, but these cost less than they seemed (about 1.5 s); the level 1
compression, 2.3 s, is the same work in both. The gain is mostly in wall time: the compression runs on two threads
of its own where `view` had one, and no stage waits on a pipe. Memory: the records of up to a batch wait for the
writer as BAM records, 20 to 80 MB more. The SAM mode is as fast as before (5 runs each against the previous build:
cycles +0.1% on both genomes, the SAM the same).

### Mate rescue on the GPU (`SAMTOOLS_RS_ACCEL=gpu-rescue`, or `gpu` with the seed extension below; since 0.1.9)

When one read of a pair maps and its mate does not map near it, minibwa looks for the mate in the window where the
insert size says it should be, with a local Smith-Waterman (`ksw_ll_u8_core`). With `SAMTOOLS_RS_ACCEL=gpu-rescue` on a Mac,
those alignments run on the GPU (Metal), reads of up to 160 bases; longer reads, and every read elsewhere than macOS,
align on the CPU. Pairing runs twice per batch: a first pass writes down the windows, the GPU aligns them while the next
batch maps, and a second pass pairs with its answers, which are the CPU's byte for byte (score, end, second best).
The SAM is r429's: hts-conformance slice 7 with the variable set (75 of 75; 2,020 and 3,791 rescues of its pairs go
to the GPU), and 9.5 million real pairs (HG002, chr20, GRCh38 and chr20 indexes) give the same SAM as without it.

It trades memory for CPU time. The GPU works alongside the mapping only with three batches in flight (`--inflight 3`,
the default), so a batch more is held, with the GPU's buffers: about 0.6 GB at `-K 50m`. Measured on an Apple M4 Pro
(14 cores, 24 GB), 9.5 million pairs of 150 bp, `map -t 14 -Y -K 50m`:

| | CPU | GPU |
|---|---|---|
| chr20 index: wall / CPU / peak memory | 42.8 s / 528 s / 1.26 GB | 37.2 s / 439 s / 1.82 GB |
| GRCh38 index: CPU time of pairing | 242 s | 39 s (first pass) + 74 s (second) |
| GRCh38 index: total CPU, peak memory | 886-958 s, 6.5 GB | 752-817 s, 7.1 GB |

On GRCh38 it is slower on that Mac as it is used: three rounds in turn, with other work running (load 27 to 42, 6.4
to 7.2 GB of compressed memory), took 94.6-126.0 s against 89.8-100.2 s, the SAM the same every time. The 0.6 GB and
the second pairing pass cost more than the GPU saves when memory and cores are short. With the machine quieter, an
earlier build of this code took 69-74 s against 74 s. Mate rescue is 16-18% of minibwa's CPU time on GRCh38 (all its alignment, 47-55%; the seed extension,
`ksw_extd2`, 28-33%).

### The seed extension on the GPU (`SAMTOOLS_RS_ACCEL=gpu-extd2`, or `gpu` with mate rescue; since 0.1.9)

minibwa extends each chain to the read's ends, and fills gaps between its anchors, with a banded dual-affine DP
(`ksw_extd2`, from minimap2's ksw2), which also gives the CIGAR: 35-38% of its CPU time (HG002 chr20 reads: 32.7 M
calls on the chr20 index, 58.9 M on GRCh38). With `SAMTOOLS_RS_ACCEL=gpu-extd2` on a Mac those calls run on the GPU
(`src/minibwa/extd2.metal`), CIGAR included, the answers the CPU's byte for byte: the kernel keeps the SSE code's
padding bytes (they leak into real cells) and its tie rule for each anti-diagonal's maximum, and lane 0 of each call
walks the direction bytes back. Calls longer than 192 by 256 bases, and CIGARs of more than 32 operations, stay on the
CPU (2,046 calls of 32.7 M on chr20).

The mapping runs in two passes per batch. The first maps each read up to the base alignment and runs the alignment
once on copies of its hits, writing down each `ksw_extd2` call instead of computing it (it stands in as "no Z-drop,
no CIGAR", which leaves the later calls of the hit as they will be); the GPU computes the batch's calls (in chunks
since 0.2.3, below; small jobs use it poorly: 5,400 calls take 0.84 µs each, a million 0.45 µs) while the next
batch's first pass runs;
the second pass finishes the reads, and a call takes the GPU's answer when its inputs and both sequences are the
recorded call's, byte for byte, and is computed on the CPU otherwise. Pairing follows the second pass. The reads wait
between the passes, so up to two batches are held: about 2.4 GB more at `-K 50m` until 0.2.4, and 1.3 GB since (chr20
index, 2 million pairs, `-t 14`, medians of 3: the CPU alone 894 MB; `gpu-extd2` 3188 MB before and 2197 after, `gpu`
2988 and 2165, with 1-2% fewer cycles). A waiting read now keeps its hits and anchors without the room they grew into,
and the calls are written once, into the memory the GPU reads, where there were three copies. The tables below are
from before.

Checked: a cargo test against `ksw2::extd2` on 6,700 random extension calls (Z-drop, the read's end and gaps among
them); hts-conformance slice 7 with `gpu` and with `gpu-extd2`; 9.5 million HG002 pairs give the CPU's SAM on the chr20
and GRCh38 indexes in every mode.

Apple M4 Pro (14 cores, 24 GB, 3.5 GB of swap in use, other work running), 9.5 million pairs of 150 bp,
`map -t 14 -Y -K 50m`, the modes in turn on 21.12 (wall / CPU / peak memory):

| | chr20 index | GRCh38 index |
|---|---|---|
| CPU (0.1.8 the same: 38.5-40.2 s, 67.9 s) | 38.8 s / 483 s / 1.25 GB | 68.1 s / 817 s / 6.6 GB |
| `gpu-rescue` | 33.6 s / 395 s / 1.94 GB | 59.4 s / 689 s / 7.4 GB |
| `gpu-extd2` | 35.4 s / 376 s / 3.59 GB | 93.8 s / 738 s / 9.6 GB |
| `gpu` (both) | 33.6 s / 276 s / 3.67 GB | 87.3 s / 582 s / 9.8 GB |

Mate rescue on the GPU is worth having on both. The seed extension saves CPU time, and wall time on the chr20 index,
but loses on GRCh38: not for the GPU (the threads waited less than a second for it in all), but for the 3 GB more
memory on a Mac already swapping, and the first pass, which reads each extension's stretch of the 3 Gb reference a
second time. `SAMTOOLS_RS_GPU_STATS=1` prints the jobs, the GPU's time on them and the threads' wait, on stderr at
the end. The GPU is shared: in two stretches of 20-30 minutes that night the same jobs took the GPU 2.6 times longer
(41 s instead of 16 on chr20; not heat, not the processes' priority, nothing seen in the GPU's counters), and the
modes with the seed extension took 57-60 s. The kernel alone does 15 GCUPS against 12.8 for the 14 CPU threads (the
C port: gecube/minibwa branch apple-gpu).

GenACGT measured the C port on two more Macs (Okungurov/GenACGT#31; GRCh38.d1.vd1, `map -Y -K 50m`, the SAM the
same in every mode). On an M5 Pro (18 cores, 24 GB, `-t 16`, 100 M pairs) the seed extension wins: CPU 335 s,
`gpu-extd2` 257 s (-23%), `gpu-rescue` 286 s (-15%), both 306 s (-9%; the C port then queued a batch's rescue
behind the next batch's extension job, which this port does not). On an M1 Pro (10 cores, 16 GB, `-t 8`, 1 M pairs)
the seed extension lost, 21.0 s against 15.1 and 49.8 s against 19.8 on the two kits, and rescue was even. So these
modes are per Mac for now: `gpu-extd2` on an M5-class Mac, none on an M1.

### A slow GPU (since 0.2.3)

Up to 0.2.2 a batch's extension calls went to the GPU as one job, and the threads waited for all of it however slow
the GPU was: on an M1 Pro the seed extension was up to 2.5 times slower than the CPU. Since 0.2.3:

- **Chunks.** The job goes to the GPU in chunks of about 200 ms of GPU time (`SAMTOOLS_RS_GPU_CHUNK_MS`), the
  costliest calls first, two chunks on the GPU at a time (a command buffer costs the GPU about 8 ms however big it
  is, so smaller chunks lose time). When the threads need the answers the job is closed: they wait only for the
  chunks already on the GPU and compute the rest themselves, as without the GPU. With mate rescue on the GPU too
  (`gpu`) the job is still sent whole: rescue jobs between its chunks made the GPU take 45% longer on it.
- **Back to the CPU.** Each batch is scored by the share of its calls' work the GPU did, times the share of the
  batch's time the threads did not spend waiting for it. When the average over three batches or more falls below
  0.7 (`SAMTOOLS_RS_GPU_MIN_SHARE`), the next batches map on the CPU as without the GPU, and the GPU is tried again
  after 16 of them (then 32, up to 256). The first two batches after each decision do not count.

The SAM is the same in every case: a call the GPU did not get to is computed on the CPU, as before. The C port
(gecube/minibwa apple-gpu 2fb00e0) has the chunks and judges by the work share alone; that missed a slow GPU which
finishes most of each job while the threads wait (0.73 of the work below, 43% slower than the CPU).

Measured on an Apple M4 Pro (14 cores, 24 GB; other work running, load 25-35), the chr20 index of GRCh38, 8 million
HG002 pairs (2 million, four times over; 49 batches), `map -t 14 -Y -K 50m`, `SAMTOOLS_RS_ACCEL=all,...`. A slow GPU
is this one held to 40 threadgroups of 640 (`SAMTOOLS_RS_GPU_GROUPS=40`, for measurements: one job of 0.2.2's kind
then takes 2.2 times the CPU's wall time, as GenACGT saw on the M1 Pro). Wall / CPU time:

| | 0.2.2 | 0.2.3 |
|---|---|---|
| CPU | 39.6 s / 389 s | 40.2 s / 388 s |
| `gpu-extd2` | 53.5 s / 346 s | 43.5 s / 331 s |
| `gpu` (both) | 46.5 s / 266 s | 43.7 s / 269 s |
| `gpu-extd2`, slow GPU | 72.3 s / 321 s (one job a batch) | 41.5 s / 370 s (37 of 49 batches on the CPU) |
| `gpu`, slow GPU | 91.7 s / 247 s (one job a batch) | 48.4 s / 304 s (the extension: 37 of 49 batches on the CPU) |

On a slow GPU the chunks alone gave 50.8 s; the score took it back to the CPU's time. The first batches, before the
score has three, and each later try pay the GPU's price: on 2 million pairs (13 batches) the slow GPU took 11.0 s
against 9.7 s for the CPU. With mate rescue on a slow GPU, rescue itself stays there (48.4 s): use neither mode on
such a Mac. `SAMTOOLS_RS_GPU_STATS=1` prints, at the end, the GPU's share of the work and the batches mapped
without it.

### Memory and speed settings

None of these changes the SAM: every level, profile and value gives r429's output byte for byte (checked on the
synthetic sets and hts-conformance slice 7). They trade memory for wall time.
The options are `--mem=0..3`, `--profile=small|medium|large|max|auto`, and `--kcache`, `--read-ahead`,
`--fmt-chunk`, `--inflight` and `--out-buf` (`minibwa map --help` lists them, last); `scripts/minibwa-tune.zsh`
(below) measures them on your own index and reads.

`--mem=0..3` sets everything at once (default 2):

| `map ... -K 50m`, 5M pairs, 150 Mb genome | `-t 1` | `-t 8` | `-t 12` |
|---|---|---|---|
| minibwa r429 | 86.6 s / 80.8 s / 570 MB | 10.8 s / 80.8 s / 906 MB | 10.3 s / 81.9 s / 853 MB |
| `--mem=0` (r429's cache and reading, below the C's memory) | 32.2 s / 29.6 s / 515 MB | 7.8 s / 34.7 s / 703 MB | 8.2 s / 36.1 s / 669 MB |
| `--mem=1` | 30.1 s / 29.1 s / 517 MB | 7.4 s / 36.1 s / 920 MB | 5.8 s / 37.6 s / 900 MB |
| `--mem=2` (default) | 28.6 s / 27.8 s / 613 MB | 5.6 s / 35.1 s / 956 MB | 4.9 s / 36.1 s / 1032 MB |
| `--mem=3` | 34.2 s / 29.5 s / 613 MB | 5.3 s / 34.9 s / 1018 MB | 4.5 s / 35.9 s / 1128 MB |

(1M pairs: NOTES.md. At `-t 1` only `--kcache` matters; the 34 s of `--mem=3` there is the shared machine.)

Each setting has its own option, which overrides `--mem` (and `--mem` overrides `--profile`). Spell them out in full:
they are the port's own, and minibwa's abbreviations of its own long options keep their meaning. `minibwa map --help`
lists them after r429's own lines, with their defaults. One at a time around the default, 5M pairs, 3 runs each (load 31 to
42, so differences under about 5% are noise):

| option | values (default) | memory | what it buys | `-t 8` | `-t 12` |
|---|---|---|---|---|---|
| (default) | | | | 4.8 s / 34.6 s / 934 MB | 4.7 s / 35.8 s / 1033 MB |
| `--kcache` | 0, 8..12 (11) | 4^k x 32 B: 10 = 32 MB (r429), 11 = 128 MB, 12 = 512 MB; not the genome's size | a rank step saved per backward pass of the seed search | 10: 5.1 s / 35.4 s / 845 MB; 12: 5.3 s / 33.7 s / 1339 MB | 10: 5.2 s / 36.7 s / 928 MB; 12: 5.1 s / 34.6 s / 1405 MB |
| `--read-ahead` | bytes per read file, 0 = as the C (8m) | the buffers themselves are small; with it the in-flight batches fill up (about +90 MB here) | gunzip and parsing off the batch thread, two threads per file | 0: 7.3 s / 34.4 s / 848 MB; 2m: 5.7 s / 926 MB; 32m: 4.8 s / 1007 MB | 0: 8.0 s / 35.0 s / 902 MB; 2m: 5.6 s / 919 MB; 32m: 4.3 s / 1095 MB |
| `--fmt-chunk` | fragments per chunk, 0 = the writer formats as the C (1024) | about a batch of SAM at most, if the output is slow | SAM formatting on the mapping threads | 0: 5.0 s / 1070 MB; 256: 4.95 s / 937 MB; 4096: 4.8 s / 971 MB | 0: 5.6 s / 1034 MB; 256: 4.9 s / 980 MB; 4096: 5.1 s / 976 MB |
| `--inflight` | 1..3 batches in memory (3) | one `-K` batch: about 100 to 200 MB at `-K 50m` | reading, mapping and writing overlap | 2: 6.7 s / 33.5 s / 840 MB | 2: 6.5 s / 34.8 s / 841 MB |
| `--out-buf` | bytes per write when the writer formats (1m) | itself | fewer writes | | |

Profiles (`--profile NAME`, or `--profile auto`, which picks by the Mac's memory and performance cores; with the
default verbosity it prints nothing extra) set the same values for a class of Mac. They are one table in
src/minibwa/opt.rs (`PROFILES`), a starting point from the measurements above, to be retuned:

| profile | auto picks it from | settings | as measured above |
|---|---|---|---|
| `small` | under 24 GB | `--mem=0` | below r429's memory |
| `medium` | 24 GB | `--mem=1` | |
| `large` | 36 GB, 8 performance cores | `--mem=2` | |
| `max` | 64 GB, 10 performance cores | `--mem=3` | |

On a real genome the index dominates: the BWT and the .l2b are the C's sizes, and the sampled suffix array is kept
in 5 bytes per value for GRCh38 instead of the C's 8 (about 1.2 GB less), so even the default maps below the C's
memory there. The k-mer cache does not grow with the genome; the batches (`-K`), the read-ahead and the SAM chunks
grow with `-K` and read length, the per-thread scratch with `-t` (a few MB per thread). Measured on GRCh38 (above),
the levels and profiles moved the time by under 3% and the memory by 0.2 GB: the numbers in this section are from the
150 Mb genome and do not carry over.

`--mmap`, r429's own option, leaves the index in its files and maps them: several `minibwa map` at once on one machine
then share one copy of it, and its pages count as file cache, which the system can drop when memory is short, rather
than as the process's own memory. The SAM is the same. Mapping took 8% more CPU cycles with it on a chr20 index (18%
more in the C), so it is off by default and worth it only for several processes or a machine short of memory; it has
not been measured on GRCh38. On Linux the files are read in at the start, and `--mmap=lite` reads only what is used.

`scripts/minibwa-tune.zsh` (in the source at each release's tag, not in the release archive) runs a grid of these on
your own index and reads with GenACGT's arguments, checks that every run's SAM (minus @PG) hashes the same as the
first, and prints wall, CPU and peak memory per setting, with suggested `PROFILES` lines (the fastest setting per
`-t`, and the leanest within 5% of it):

```
scripts/minibwa-tune.zsh -b bin/minibwa -x GRCh38.fa -1 R1.fq.gz -2 R2.fq.gz -t "8 12" -n 3 \
    kcache=10,11 read-ahead=0,8m,32m fmt-chunk=0,1024 inflight=2,3
```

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
- The GPU modes (`SAMTOOLS_RS_ACCEL=gpu`, `gpu-rescue`, `gpu-extd2`) are experimental and depend on the Mac: on an
  M1 Pro the seed extension was up to 2.5 times slower than the CPU in 0.2.2. Since 0.2.3 a slow GPU takes the
  extension back to the CPU after a few batches ("A slow GPU"); mate rescue (`gpu-rescue`) has no such guard.
- minibwa `index -l` on a genome of under 8 bases or of exactly 9 fails as the C's does (exit 1 or a crash), after
  writing the .l2b.
- CRAM is written by `view`, `import`, `markdup`, `sort` and `merge` only (and by `cat`, which copies its inputs' containers), and reheader takes BAM only. The reference is never fetched over the network:
  `-T`/`-f`, then REF_CACHE and local REF_PATH directories by the @SQ M5, then the @SQ UR file.
- bcftools itself computes BAQ differently on x86-64 and on arm64 (a read with zero alignment likelihood gets BAQ on
  arm64 and not on x86-64); the port follows the CPU it is built for, so this macOS build matches bcftools on
  Apple silicon.
