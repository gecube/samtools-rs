# samtools-rs: notes

Rust port of samtools 1.25, slices 1 and 2 (`view` incl. `-N`/`-e`/@PG, `index`, `idxstats`, `flagstat`,
`quickcheck`, `sort`, `merge`, `cat`, `reheader`, `faidx`), BAM input only; later slices add SAM, FASTQ and (slice 6) CRAM
input, the latter through a port of htslib's own CRAM decoder (src/cram). noodles is used for BGZF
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
| `cram/mod.rs` | cram_io.c `cram_dopen` (reading), `cram_read_file_def`, `cram_seek`, `cram_check_EOF`, CRAM_OPT_REQUIRED_FIELDS/RANGE; cram_decode.c `cram_first_slice`, `cram_next_slice`, `cram_get_seq`, `cram_get_bam_seq` (no thread pool); cram_index.c `cram_seek_to_refpos`, `cram_index_build`, `cram_index_container`, `cram_index_slice`, `cram_index_build_multiref`; sam.c `cram_itr_query`, `sam_hdr_dup` of the CRAM header |
| `cram/io.rs` | cram_io.c `itf8_decode_crc`, `ltf8_decode_crc`, `safe_itf8_get`, `safe_ltf8_get`, `cram_read_block`, `cram_uncompress_block` (block CRC32 check), `cram_read_container`, `cram_read_SAM_hdr` |
| `cram/codec.rs` | cram_codecs.c decoders: EXTERNAL, HUFFMAN (canonical codes, `code_sort`), BETA, SUBEXP, GAMMA, BYTE_ARRAY_LEN, BYTE_ARRAY_STOP (TOK3's NUL stop), `cram_codec_to_id`, `get_bits_MSB` and friends, `cram_not_enough_bits`; cram_io.h `cram_get_block_by_id` |
| `cram/slice.rs` | cram_decode.c `cram_decode_compression_header`, `cram_decode_TD`, `cram_decode_slice_header`, `cram_dependent_data_series`, `cram_decode_slice`, `cram_decode_seq` (CIGAR, bases from reference and features, MD/NM), `cram_decode_aux` (MD\*/NM\* placeholders, cF), `cram_decode_slice_xref`, `cram_to_bam` (generated names); cram_io.c `cram_read_slice`; sam.c `bam_set1` |
| `cram/refs.rs` | cram_io.c `refs_from_header`, `refs_load_fai`, `refs2id`, `sanitise_SQ_lines`, `cram_load_reference`, `cram_populate_ref`, `cram_get_ref`, `expand_cache_path`; open_trace_file.c `tokenise_search_path`, `expand_path` |
| `cram/index.rs` | cram_index.c `cram_index_load`, `cram_index_query`; bgzf.c mode "wg" writing (`bgzf_write`, `bgzf_gzip_compress`, `bgzf_close`) through the platform zlib |
| `cram/rans.rs` | htscodecs rANS_static.c `rans_uncompress` (4x8 order 0/1), rANS_static4x16pr.c and rANS_static32x16pr.c `rans_uncompress_to_4x16` with its order-0/1 4- and 32-way decoders, rANS_static16_int.h frequency tables, pack.c `hts_unpack_meta`/`hts_unpack`, rle.c `hts_rle_decode`, utils.h `unstripe`, varint.h `var_get_u32` |
| `cram/arith.rs` | htscodecs c_range_coder.h (decoding), c_simple_model.h, arith_dynamic.c `arith_uncompress_to` (order 0/1, RLE, PACK, CAT, STRIPE, bzip2 EXT) |
| `cram/fqzcomp.rs` | htscodecs fqzcomp_qual.c `fqz_decompress` (`fqz_read_parameters`, `read_array`, `fqz_update_ctx`, `decompress_new_read`) |
| `cram/tok3.rs` | htscodecs tokenise_name3.c `tok3_decode_names`, `decode_name` |
| `cram/bz2.rs`, `cram/md5.rs` | bzip2 blocks through the platform libbz2 (`BZ2_bzBuffToBuffDecompress`); MD5 for the slice reference checksums |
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
- A plain FASTA (faidx, and the reference of mpileup and CRAM) is read region by region through a window of up to
  1 MiB, as htslib reads it through its buffer. One pread a line, as before, cost a whole-genome gVCF tens of seconds
  of system time a piece: mpileup fetches the whole chromosome, and 16 processes reading one FASTA so contend in the
  kernel (16 fetches of hs37d5's X: 516 s of system time, now 5.6 s). A BGZF FASTA is decompressed whole into memory
  by the faidx command, and from the block its `.gzi` names by the others; `.gzi` entries come from the noodles-bgzf
  block positions.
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
- CRAM is htslib's own decoder ported (src/cram), not noodles-cram: noodles' record reconstruction differs from
  htslib on no_ref multi-reference slices (zaeleus/noodles#529), and its fqzcomp and name-tokeniser decoders are
  crate-private. The htscodecs decoders are ported too (scalar code; htslib picks NEON/AVX for rANS 32x16, with the
  same output), so the codecs, the data-series dependencies of required fields and the error paths are the C's.
- What CRAM decoding does by default is htslib's: `hts_open` sets CRAM_OPT_DECODE_MD to -1, which CHECK_RANGE
  rejects after the assignment, so MD and NM are regenerated for every mapped read with a reference (and placed as
  the C places them); generated read names are `<file basename>:<record number>`; the RG tag is appended last.
- Commands set required fields as samtools does (view -c, flagstat, idxstats, index), so they decode only the data
  series (and blocks) they need and do not load a reference for them.
- A CRAM's references: -T/--reference/`reference=` (its .fai, built when missing as htslib does), then by @SQ M5 in
  REF_CACHE and the REF_PATH directories, then the @SQ UR file. Unlike htslib, REF_PATH URLs are skipped (never
  any network access) and REF_CACHE is never written. Whole sequences are loaded (htslib's shared-ref mode) and
  upper-cased with toupper (htslib clears bit 5 when a region spans FASTA lines: the same for letters).
- bzip2 goes through the platform libbz2 (as the oracle links it), like zlib for gzip text: no new crates.
- The .crai is gzip from the platform zlib's deflate (level 6, BGZF_BLOCK_SIZE pieces with Z_PARTIAL_FLUSH, then
  Z_FINISH), as bgzf "wg" writes it, so it is byte-identical to `samtools index`.
- CRAM decoding is single-threaded (`-@` does not split it). CRAM 1.x and 4.0 and LZMA blocks are refused (the
  oracle is built without lzma too). On mp_synth_M.v31.cram (207k reads, Apple M4 Pro, medians of 9): `view -c`
  16 ms against samtools' 18, `view -u` 145 ms against 112 (htscodecs decodes rANS 32x16 with NEON, the port with
  scalar code), `bcftools mpileup -f` 1.28 s against 1.32.
- CRAM input: view, index, idxstats, flagstat, quickcheck, sort, collate, fastq/fasta, fixmate, markdup and
  bcftools mpileup/mpileup-call; merge, cat and reheader still take BAM only.
- Not supported: CRAM output, plain gzip or uncompressed BAM input, `--write-index`, sort by tag,
  minhash or template-coordinate, merge `-R/-L/-b/-h/-r`, cat's CRAM options, reheader `-c`, faidx `-o` with regions
  and FASTQ mode, and the view filters outside the contract (`-L`, `-r/-R`, `-d/-D`, `-s`, `-P`, `-p`, `-U`, `-M`,
  `-X`); they exit 1 with a message.
