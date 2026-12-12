# samtools-rs

An experimental port of [samtools](https://github.com/samtools/samtools) 1.25 to Rust, on top of
[noodles](https://github.com/zaeleus/noodles). It keeps samtools' command-line interface, and on the commands it covers
its output is byte for byte samtools' output.

It is an experiment, not a replacement for samtools, and not for clinical or diagnostic use.

## Status

| Slice | Commands | Conformance (hts-conformance) |
|---|---|---|
| 1 | `view`, `index`, `idxstats`, `flagstat`, `quickcheck` | 19,016 / 19,016 |
| 2 | `sort`, `merge`, `cat`, `reheader`, `faidx`; `view -N`, `-e`, `@PG` | 24,720 / 24,720 |

Next: slice 3 (`collate`, `fixmate`, `markdup`, `fastq`, `import`), then VCF/BCF and bcftools, `mpileup`/`call`, CRAM,
minibwa.

Limits for now: input is BAM only (no SAM or CRAM input), and indexes are BAI only (no CSI). Speed matches samtools on
the commands measured, with the same `-@` (`STATUS.md` in hts-conformance).

## Build

```sh
cargo build --release        # target/release/samtools (Rust 2024 edition)
```

It is not pure Rust. Deflate goes through libdeflate (C, via noodles-bgzf's `libdeflate` feature), as htslib's does.
`%g`, `strtod` and `regcomp`/`regexec` come from the platform's libc, so that output and `-e` expressions match
samtools on the same platform.

## CI

`.github/workflows/ci.yml`: build and test on Linux and macOS, then the conformance harness against samtools 1.25 on
macOS (required) and Linux (reported, allowed to fail). Pushes leave out the 1M-read BAM; the weekly run and a manual
run (`full`) include it.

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

## How this was made

Most of the work (the port, the harness and the analysis) was done by Claude Opus 5.5 on my Mac; I directed it and
checked the results myself.

## License

MIT (`LICENSE`). Most of the logic is ported from htslib and samtools. Those parts keep their original notices
(`THIRD_PARTY_NOTICES.md`).
