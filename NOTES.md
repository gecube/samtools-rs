# samtools-rs: notes

Rust port of samtools 1.25, slices 1 and 2 (`view` incl. `-N`/`-e`/@PG, `index`, `idxstats`, `flagstat`,
`quickcheck`, `sort`, `merge`, `cat`, `reheader`, `faidx`), BAM input only. noodles is used for BGZF
(noodles-bgzf with its `libdeflate` feature, single- and multi-threaded reader and writer, virtual offsets,
seeks) and for reading BAI files (noodles-bam `bai::fs::read`). Everything whose bytes the contract compares is
ported from the C.

## What ports what

| module | C source |
|---|---|
| `bam.rs` | sam.c `bam_hdr_read` + `sam_hdr_sanitise`, `bam_hdr_write`, `bam_read1` (qname NUL fix-up, `bam_tag2cigar`, bin recompute, CIGAR/SEQ check), `bam_write1` (long CIGAR to `CG:B,I`), `bam_endpos`, `bam_aux_get`, `skip_aux`, `hts_reg2bin`; `sam_hdr_write` for SAM (text as is incl. NUL padding, `@SQ` from targets when the text has none; rebuilt from hrecs once parsed); `sam_hdr_fill_hrecs`, target-array rebuild |
| `hrecs.rs` | header.c `sam_hrecs_*` (parse, `update_hashes`, `vadd`/`vupdate`, global/type line order, @SQ stubs from targets, `rebuild_text`), `sam_hdr_link_pg`, `sam_hdr_pg_id`, `sam_hdr_add_pg`; samtools `samtools_add_pg_line`, `stringify_argv` |
| `samfmt.rs` | sam.c `sam_format1_append`, sam.h `sam_format_aux1` |
| `numfmt.rs` | kstring.c `kputd` (B:f elements); `%g` / `%.2f` through libc `snprintf` |
| `index.rs` | hts.c `hts_idx_init/push/finish`, `insert_to_b/l`, `update_loff`, `compress_binning`, `idx_save_core`; `hts_itr_query`, `hts_itr_off` |
| `khash.rs` | klib khash.h (int keys), needed for the BAI bin order |
| `region.rs` | hts.c `hts_parse_region` (braces `{name}`, whole-name-with-colon check), `hts_parse_decimal` |
| `expr.rs` | hts_expr.c (whole grammar, NULL vs empty kstrings, undef/is_true rules, `hts_str2dbl`, regex cache) and sam.c `bam_sym_lookup`, `sam_passes_filter`, `bam_get_library` |
| `parsam.rs` | sam.c threaded SAM writer (`sam_write1` batching: 1000 records or bam_mem > 192000, `sam_format_worker`, `sam_dispatcher_write`) |
| `view.rs` | sam_view.c `main_samview`, `process_aln`, `adjust_tags`, `stream_view`, `multi_region_view`, `populate_lookup_from_file` (-N); hts.c `hts_itr_next`, `hts_itr_querys` (`.`, `*`); sam.c `bam_str2flag`; sam_utils.c `parse_aux_list` |
| `sort.rs` | bam_sort.c `bam_sort`, `bam_sort_core_ext` (chunks by bam_mem, `sort_blocks`, radix key, `ks_mergesort`, `strnum_cmp`, `heap_lt`, `bam_merge_simple`), `set_sort_order`; `bam_merge`, `bam_merge_core2`, `trans_tbl_init` (`trans_tbl_add_hd/sq`, `trans_rg_pg`, `finish_rg_pg`, `gen_unique_id`), `finish_merged_header`, `bam_translate`; POSIX `srand48`/`lrand48` |
| `catrh.rs` | bam_cat.c `bam_cat`, `cat_check_merge_hdr`; bam_reheader.c `bam_reheader`, `main_reheader`; header.c `sam_hdr_build_from_sam_file` |
| `faidx.rs` | samtools faidx.c `faidx_core`, `write_output`, reverse complement; htslib faidx.c `fai_build_core`, `fai_insert_index`, `fai_save`, `fai_read`, `fai_get_val`, `fai_retrieve`; bgzf.c `bgzf_index_dump` (.gzi) |
| `cmds.rs` | bam_stat.c (flagstat default/json/tsv), bam_index.c (`bam_index`, `bam_idxstats`, `slow_idxstats`), sam.c `sam_index`/`sam_index_build3`, bam_quickcheck.c |
| `hts.rs` | `hts_detect_format2` (BAM subset), `bgzf_check_EOF`, `bgzf_tell` |
| `getopt.rs` | getopt_long with permutation, `strtol`, `parse_int_value` |
| `vcf/hdr.rs` | vcf.c `bcf_hdr_parse_line`, `bcf_hdr_register_hrec` (IDX, PASS replacement), `bcf_hrec_check`, `bcf_hdr_add_hrec`, `bcf_hdr_parse`, `bcf_hdr_parse_sample_line`, `bcf_hdr_format`, `bcf_hdr_dup`, `bcf_hdr_subset` |
| `vcf/rec.rs` | vcf.c `bcf_enc_size`, `bcf_enc_int1`, `bcf_enc_vint`, `bcf_enc_vfloat`, `bcf_enc_vchar`, `bcf_dec_*`, `bcf_unpack`, `bcf1_sync`, `bcf_write1` body |
| `vcf/text.rs` | vcf.c `vcf_parse` (`vcf_parse_filter`, `vcf_parse_info`, `vcf_parse_format_*` dict2/max3/alloc4/fill5/gt6/check7), dummy header lines, `get_rlen`, `vcf_format`, `bcf_fmt_array`, `bcf_fmt_array1`, `bcf_format_gt_v2`; `hts_str2int`, `hts_str2uint` |
| `vcf/io.rs` | hts.c/vcf.c open and header read for VCF (plain, gzip, BGZF) and BCF, `bgzf_getline`/`bgzf_tell` virtual offsets (BGZF blocks read here with libdeflate, CRC checked), `bcf_read1`, `bcf_write`, `vcf_hdr_write`/`bcf_hdr_write` |
| `vcf/csi.rs` | hts.c `hts_idx_*` with min_shift/n_lvls, `hts_adjust_csi_settings`, CSI/TBI save, `bcf_index_build3`, tbx.c `tbx_index`, `tbx_parse1` (VCF preset), index load |
| `vcf/regions.rs` | synced_bcf_reader.c `bcf_sr_regions_init` (string and file), `_regions_parse_line`, `_regions_sort_and_merge` |
| `vcf/filter.rs` | bcftools filter.c, the subset the contract uses (as the Go port: columns, INFO/FORMAT, TYPE, GT classes, computed AF/AC/AN/MAF/MAC, per-sample `&`/`|`), vcfutils.c `bcf_set_variant_type` |
| `vcf/cmd.rs`, `vcf/cmd2.rs` | bcftools vcfview.c, vcfquery.c/convert.c (format elements), vcfindex.c, vcfsort.c, vcfconcat.c (`--naive`), vcffilter.c (`set_genotypes`), vcfutils.c `bcf_trim_alleles`, `bcf_remove_allele_set`, `bcf_calc_ac` |

## Decisions
- bcftools is the same program: Cargo.toml builds `src/main.rs` twice, as `samtools` and as `bcftools`, and
  `main()` dispatches on the basename of argv[0] (the harness and a shell call it by that name). A library crate with
  two thin binaries would compile the code once, but would have moved every `mod` out of main.rs.
- VCF/BCF is htslib's, not noodles-vcf/bcf: records are kept as BCF-typed blocks as htslib keeps them, so VCF
  text, BCF bytes, typing (int8/16/32 choice), dummy header lines for undefined tags and the error codes follow
  htslib. noodles-bcf's indexer cannot be used either: it builds every CSI with depth 5, which cannot hold a position
  past 2^29 (findings/noodles-bcf-index-long-contig.md in hts-conformance).

- Records keep htslib's in-memory layout (`bam1_t`: qname padded to 4, cigar, seq, qual, aux), so the C
  logic (fix-ups, tag removal, formatting) ports line for line; noodles' record types are not used.
- The header is parsed into a port of htslib's hrecs only where samtools does (@PG, sort order, merge, cat,
  `library`, region names); output text is then rebuilt from it, so line moves (@HD first), stub @SQ lines and
  @PG chaining match.
- `%g` goes through the platform `snprintf`: macOS libc keeps a trailing zero after a round-half-even tie
  (`5.31240e+06`), and the oracle runs on it. On Linux this matches glibc-built samtools instead.
- `=~` in `-e` uses the platform's POSIX `regcomp`/`regexec` (REG_EXTENDED | REG_NOSUB) via FFI, as htslib does:
  Rust regex crates are not POSIX ERE (leftmost-longest, bracket expressions, `{}` rules) and would accept or
  reject other patterns. Numbers that htslib hands to `strtod` (hex, `inf`, exponents) go to libc `strtod` too.
- sort keeps to `-m` like bam_sort.c: a chunk ends where samtools' bam_mem accounting (80 + l_data, 8-aligned)
  passes the limit, is sorted in per-thread blocks, merged and written as a level-1 BAM temporary file
  (`<-T prefix>.%04d.bam`, created exclusively, `-%03d` on a clash, consolidated past 32/64 files) and the last
  chunk stays in memory for the final heap merge. The radix key, `ks_mergesort`, `strnum_cmp` and the heap's
  (key, source) tie-break are ported, so the order is samtools' even where `strnum_cmp` ties.
- merge's random ID suffixes use a port of POSIX `srand48`/`lrand48` seeded like samtools (`-s`, else the time).
- cat and reheader copy BGZF blocks raw like samtools; the new header and the rest of the current block are
  recompressed.
- faidx reads the whole (decompressed) FASTA into memory and retrieves from it; `.gzi` entries come from the
  noodles-bgzf block positions.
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
- Not supported: SAM or CRAM input, CRAM output, plain gzip or uncompressed BAM input, `--write-index`, sort by tag,
  minhash or template-coordinate, merge `-R/-L/-b/-h/-r`, cat's CRAM options, reheader `-c`, faidx `-o` with regions
  and FASTQ mode, and the view filters outside the contract (`-L`, `-r/-R`, `-d/-D`, `-s`, `-P`, `-p`, `-U`, `-M`,
  `-X`); they exit 1 with a message.
