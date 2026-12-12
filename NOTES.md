# samtools-rs: notes

Rust port of samtools 1.25, slice 1 (`view`, `index`, `idxstats`, `flagstat`, `quickcheck`), BAM input only.
noodles is used for BGZF (noodles-bgzf with its `libdeflate` feature, single- and multi-threaded reader and
writer, virtual offsets, seeks) and for reading BAI files (noodles-bam `bai::fs::read`). Everything whose
bytes the contract compares is ported from the C.

## What ports what

| module | C source |
|---|---|
| `bam.rs` | sam.c `bam_hdr_read` + `sam_hdr_sanitise`, `bam_hdr_write`, `bam_read1` (qname NUL fix-up, `bam_tag2cigar`, bin recompute, CIGAR/SEQ check), `bam_write1` (long CIGAR to `CG:B,I`), `bam_endpos`, `bam_aux_get`, `skip_aux`, `hts_reg2bin`; `sam_hdr_write` for SAM (text as is incl. NUL padding, `@SQ` from targets when the text has none) |
| `samfmt.rs` | sam.c `sam_format1_append`, sam.h `sam_format_aux1` |
| `numfmt.rs` | kstring.c `kputd` (B:f elements); `%g` / `%.2f` through libc `snprintf` |
| `index.rs` | hts.c `hts_idx_init/push/finish`, `insert_to_b/l`, `update_loff`, `compress_binning`, `idx_save_core`; `hts_itr_query`, `hts_itr_off` |
| `khash.rs` | klib khash.h (int keys), needed for the BAI bin order |
| `region.rs` | hts.c `hts_parse_region` (braces `{name}`, whole-name-with-colon check), `hts_parse_decimal` |
| `parsam.rs` | sam.c threaded SAM writer (`sam_write1` batching: 1000 records or bam_mem > 192000, `sam_format_worker`, `sam_dispatcher_write`) |
| `view.rs` | sam_view.c `main_samview`, `process_aln`, `adjust_tags`, `stream_view`, `multi_region_view`; hts.c `hts_itr_next`, `hts_itr_querys` (`.`, `*`); sam.c `bam_str2flag`; sam_utils.c `parse_aux_list` |
| `cmds.rs` | bam_stat.c (flagstat default/json/tsv), bam_index.c (`bam_index`, `bam_idxstats`, `slow_idxstats`), sam.c `sam_index`/`sam_index_build3`, bam_quickcheck.c |
| `hts.rs` | `hts_detect_format2` (BAM subset), `bgzf_check_EOF`, `bgzf_tell` |
| `getopt.rs` | getopt_long with permutation, `strtol`, `parse_int_value` |

## Decisions

- Records keep htslib's in-memory layout (`bam1_t`: qname padded to 4, cigar, seq, qual, aux), so the C
  logic (fix-ups, tag removal, formatting) ports line for line; noodles' record types are not used.
- `%g` goes through the platform `snprintf`: macOS libc keeps a trailing zero after a round-half-even tie
  (`5.31240e+06`), and the oracle runs on it. On Linux this matches glibc-built samtools instead.
- The BAI is built by the ported htslib algorithm with an emulated khash, written uncompressed like htslib's
  ("wu"); `-c`/`-m` (CSI) are refused.
- The index's final offset is the offset after the last record, not noodles' position after the EOF read.
- A BGZF stream cut inside a block header is an error (noodles reports a clean EOF).
- `-@ N` switches noodles-bgzf to its multithreaded reader/writer and, for SAM output, formats in batches on N
  threads with htslib's batch rule: identical output, and on a corrupt record the same truncation as samtools
  (the whole batch holding it is dropped, unlike without `-@`).
- noodles-bgzf is built with its `libdeflate` feature (htslib also uses libdeflate); with the default zlib-rs
  backend most commands were 1.2-1.8x slower than samtools on synth_big, with it about 1.0-1.1x.
- SIGPIPE is reset to the default, so `samtools view | head` ends like the C tool.
- Region names resolve through the binary target names plus `@SQ AN:` alternatives. htslib parses the whole
  header (hrecs) for this and for `@PG`; the port does not. Without `--no-PG` the port adds no `@PG` line, which
  is visible only with `-h`/`-b` and no `--no-PG` (no contract case). Across the corpus, adding `@PG` never changed
  samtools' records or exit codes.
- Not supported: SAM or CRAM input, CRAM output, plain gzip or uncompressed BAM input, `--write-index`, and the view
  filters outside the contract that need extra data (`-L`, `-r/-R`, `-N`, `-d/-D`, `-e`, `-s`, `-P`, `-p`, `-U`,
  `-M`, `-X`); they exit 1 with a message.
