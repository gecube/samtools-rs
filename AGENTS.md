# Working on samtools-rs

The rules for any change here, made by a person or by an agent. `CLAUDE.md` points to this file.

samtools-rs is a Rust port of samtools 1.25, of the parts of bcftools GenACGT uses, and of minibwa r429. People run it
in place of the C tools, mostly inside [GenACGT](https://github.com/Okungurov/GenACGT) (docs/GENACGT.md). It has two
promises: the same bytes as the C tools, and more speed on the user's Mac. A change keeps the first and must not
break the second.

## 1. Bytes first

- For the same command line the output is the C tools' output byte for byte: the files, stdout, the exit status, and
  the stderr that [hts-conformance](https://github.com/gecube/hts-conformance) compares. hts-conformance
  (`harness/diff.py`) is the judge; the counts in README's slice table must not go down.
- What differs on purpose (`--version` naming the port, for one) is in NOTES.md with its reason.
- Speed never changes bytes. Settings that trade memory for speed (`--mem`, `--profile`, `SAMTOOLS_RS_ACCEL`) are
  checked to give the same bytes for every value.

## 2. Extensions: what the C tools do not have

1. An extension never changes what an existing option or command does, corner cases included: a repeated option
   (`-o` twice: the last one wins) and an abbreviated one (getopt_long and minibwa's ketopt take any unambiguous
   beginning: `--write` is `--write-index`, so a new `--write-also` would break it).
2. One that changes what is written (a second output, another format, a fused step) is a long option or a command
   whose name starts with `rs-`: `--rs-also-output`, `--rs-fixmate`. samtools and minibwa reject an unknown option
   or command with an error and exit status 1, so a command line written for samtools-rs fails loudly on the C tools
   instead of quietly writing something else. No samtools or minibwa long option starts with `rs`, so the prefix makes
   no abbreviation ambiguous.
3. One that changes only speed or memory, never bytes, may be an environment variable `SAMTOOLS_RS_*`: the C tools
   ignore it and write the same bytes. Never an environment variable for anything that changes the output: the C
   tools would ignore it without a word. (minibwa map's memory settings `--mem`, `--profile`, `--kcache` and the rest
   came before this rule and keep their names: GenACGT passes them.)
4. An extension's output is defined as the output of a chain of the C tools, and its tests compare with that chain:
   `minibwa map --rs-fixmate ...` against `minibwa map ... | samtools fixmate -m -u - - | samtools view -b -1 -`.
   What cannot be equal is named in NOTES.md.
5. @PG lines tell the truth: the command line that ran, never a line for a command that did not run. So a fused step's
   header has one @PG line where the chain has several; that is the one named difference of rule 4.
6. `samtools --version` and `minibwa version` list the extensions on an `Extensions:` line (from the first `rs-`
   extension on), so that a caller uses one only when the binary has it and runs the C tools' chain otherwise.
7. When GenACGT would see the change, docs/GENACGT.md says what changes for it, and section 5 below what in GenACGT
   depends on the old behaviour.

## 3. Speed

1. Every PR is measured against its base before it is called ready. The numbers go into the PR's description: the
   workload, base, PR, the change, and that the bytes are the same. A PR that changes no code path (docs, tests, CI)
   says so in place of numbers.
2. No PR makes anything slower. Slower is the PR's median worse than the base's by more than the base's own spread
   (and by at least 1%) in cycles or wall time, on any workload the change touches; or peak memory up by more than 5%.
3. A PR whose point is speed shows a gain beyond the base's spread on its target and no loss elsewhere. A minibwa
   change is measured on GRCh38 and on T2T-CHM13: they differ in repeats and centromeres, and a change can help one
   and hurt the other.
4. A change that has to cost speed (to make the output match the C tools) says what it costs, on what, and why
   nothing cheaper works; it is merged only when the owner agrees. Bytes come before speed.
5. Nightly speed runs: [samtools-rs-nightly](https://github.com/gecube/samtools-rs-nightly) measures every night main
   against the night before and every open PR against its merge base, on Linux arm64 (minibwa on GRCh38 and
   T2T-CHM13, cycles from perf), Linux x64 and macOS (the samtools commands); a slowdown, a differing SAM or exit
   status, or a PR that does not build opens an issue labelled `regression` there. It does not replace the PR's own
   measurement on a Mac; a run by hand (Actions › Nightly, base and head) compares any two commits.
6. Memory counts as much as time: GenACGT runs on Macs with 16 GB. (The GPU mate rescue of branch `gpu-rescue` gives
   the same bytes and is not merged: on a busy 24 GB Mac it held 0.6 GB more and lost time on GRCh38.)
7. How to measure:
   - runs interleaved (base, PR; PR, base; ...), at least 3 of each, 5 when the change is under 3%; the same input
     files, index and threads; one warm-up run of each not counted;
   - on macOS `/usr/bin/time -l`: cycles and instructions retired are steadier than wall time on a busy machine;
     give wall time too, and the load average;
   - samtools and bcftools commands: hts-conformance `harness/bench.py --case <the commands>`, first with the base's
     binary as `SAMTOOLS_RS` and `--update-baseline`, then with the PR's and `--regress 0.03`: no row `regress`,
     `over` or `error` (do not commit that baseline);
   - minibwa: `scripts/minibwa-ab.zsh -a <base binary> -b <PR binary> -x <GRCh38 index> -x <CHM13 index> -1 R1 -2 R2`,
     on at least 1M pairs of real 150 bp reads (not simulated: a random genome has no repeats); claims in README and
     docs need the whole set they quote.

## 4. Every PR

- One change per branch and PR, from main. Parallel work goes in separate worktrees, and files are staged by their
  paths, never `git add .` or `-A`: other sessions may have work in the same tree.
- New code comes with tests that compare with the C: a copy of the C function as the reference, or the C binary's
  output. Each new test is seen failing once with the code it guards broken, then passing again.
- Threaded code: the shuttle tests (`RUSTFLAGS="--cfg shuttle" cargo test --release shuttle_`).
- CI green: build and test on Linux and macOS, the conformance shards, shuttle. A runner lost or not acquired is
  GitHub's (rerun the job); anything else is ours.
- Docs in the same PR: NOTES.md's "What ports what" table for ported C, README for what a user sees, docs/GENACGT.md
  for what GenACGT sees, this file for a rule or a piece of work that changes.
- A new dependency: its licence in `scripts/licenses/` when needed, then `scripts/notices.py` regenerates
  THIRD_PARTY_LICENSES.txt.
- A security problem found here or in samtools or htslib never goes into a public issue, PR, commit or doc: it is
  reported to the maintainers privately first.

## 5. What GenACGT depends on

GenACGT runs these binaries as samtools, bcftools and minibwa. Besides the files they write it reads:

- the first line of `--version` (its tool catalogue);
- the @PG lines: `LabProvenance.isAppBuild` (Sources/GenACGTKit/LabProvenance.swift) tells the app's own builds from a
  lab's file by the @PG line of a `samtools fixmate` run from the app bundle (or a header file from a run's folder).
  **`--rs-fixmate` breaks this**: with fixmate inside minibwa that line is gone, and a build made without a kit header
  would be taken for the lab's file again (GenACGT fixed that mistake on 6 December 2026). Before GenACGT runs
  `--rs-fixmate`, isAppBuild must also know the bundled minibwa's @PG line with `--rs-fixmate` in it.

## 6. Work in progress

- **minibwa and fixmate in one process**: `minibwa map ... --rs-fixmate --rs-output-fmt bam,level=1 -o x.bam`, equal
  to `minibwa map ... | samtools fixmate -m -u - - | samtools view -b -1 -o x.bam -` but for the @PG lines. Measured
  on 1M real pairs (GRCh38 and T2T-CHM13, 14 threads, M4 Pro): about 1% less CPU and 2-5% less wall time than the
  chain (the SAM text and its parsing cost less than estimated; the compression stays), and no one-thread
  `view -b -1` left to hold a faster Mac back.
- **`--rs-also-output FILE`** on the commands that write alignments, and CRAM output in `markdup` and `sort`: one pass
  writes the BAM and its CRAM archive.
- Measured and not worth doing: one process for fixmate, sort and markdup to save the pipes between them (the pipes
  cost under 1% of a build), and a faster codec for sort's temporary files (about 0.3% of a build).
