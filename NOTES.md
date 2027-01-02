# samtools-rs: notes

Rust port of samtools 1.25, slices 1 and 2 (`view` incl. `-N`/`-e`/@PG, `index`, `idxstats`, `flagstat`,
`quickcheck`, `sort`, `merge`, `cat`, `reheader`, `faidx`), BAM input only; later slices add SAM, FASTQ and (slice 6) CRAM
input, the latter through a port of htslib's own CRAM decoder (src/cram). noodles is used for reading BGZF
(noodles-bgzf with its `libdeflate` feature, single- and multi-threaded reader, virtual offsets, seeks; the BGZF
blocks written are the port's own, out.rs). Everything whose bytes the contract compares is ported from the C.

## What ports what

| module | C source |
|---|---|
| `bam.rs` | sam.c `bam_hdr_read` + `sam_hdr_sanitise`, `bam_hdr_write`, `bam_read1` (qname NUL fix-up, `bam_tag2cigar`, bin recompute, CIGAR/SEQ check), `bam_write1` (long CIGAR to `CG:B,I`), `bam_endpos`, `bam_aux_get`, `skip_aux`, `hts_reg2bin`; `sam_hdr_write` for SAM (text as is incl. NUL padding, `@SQ` from targets when the text has none; rebuilt from hrecs once parsed); `sam_hdr_fill_hrecs`, target-array rebuild |
| `hrecs.rs` | header.c `sam_hrecs_*` (parse, `update_hashes`, `vadd`/`vupdate`, global/type line order, @SQ stubs from targets, `rebuild_text`), `sam_hdr_link_pg`, `sam_hdr_pg_id`, `sam_hdr_add_pg`; samtools `samtools_add_pg_line`, `stringify_argv` |
| `samfmt.rs` | sam.c `sam_format1_append`, sam.h `sam_format_aux1` |
| `numfmt.rs` | kstring.h `kputuw`/`kputll` (two digits at a time); kstring.c `kputd` (B:f elements); `%g` / `%.2f` through libc `snprintf` |
| `index.rs` | hts.c `hts_idx_init/push/finish`, `insert_to_b/l`, `update_loff`, `compress_binning`, `idx_save_core`, the messages of `hts_idx_push` and `hts_idx_check_range`; `hts_idx_check_local` (the index file lookup, BAM/SAM and VCF/BCF) and `hts_idx_load3`'s check of the index's age |
| `idxload.rs` | hts.c `idx_read`, `idx_read_core` (BAI and CSI), `hts_idx_load3`, `hts_idx_get_stat`, `hts_itr_query`, `reg2bins`, `hts_itr_off` |
| `khash.rs` | klib khash.h (int keys), needed for the BAI bin order |
| `region.rs` | hts.c `hts_parse_region` (braces `{name}`, whole-name-with-colon check), `hts_parse_decimal` |
| `expr.rs` | hts_expr.c (whole grammar, NULL vs empty kstrings, undef/is_true rules, `hts_str2dbl`, regex cache) and sam.c `bam_sym_lookup`, `sam_passes_filter`, `bam_get_library` |
| `parsam.rs` | sam.c threaded SAM writer (`sam_write1` batching: 1000 records or bam_mem > 192000, `sam_format_worker`, `sam_dispatcher_write`) |
| `view.rs` | sam_view.c `main_samview`, `process_aln`, `adjust_tags`, `stream_view`, `multi_region_view`, `multi_region_init` (-M, -L, --region-file), `populate_lookup_from_file` (-N); hts.c `hts_itr_next`, `hts_itr_querys` (`.`, `*`), `hts_itr_regions`, `hts_itr_multi_bam`, `hts_itr_multi_cram`, `hts_itr_multi_next` (see below); sam.c `bam_str2flag`; sam_utils.c `parse_aux_list` |
| `bedidx.rs` | samtools bedidx.c `bed_read`, `bed_index`, `bed_index_core`, `bed_minoff`, `bed_overlap`, `bed_unify`, `bed_insert`, `bed_filter`, `bed_hash_regions`, `bed_reglist`; htslib khash.h string tables (FNV-1a, the probing and resizing: the lists come out in the C's bucket order); hts.c `hts_parse_reg` |
| `sort.rs` | bam_sort.c `bam_sort`, `bam_sort_core_ext` (chunks by bam_mem, `sort_blocks`, radix key, `ks_mergesort`, `strnum_cmp`, `heap_lt`, `bam_merge_simple`), `set_sort_order`; `bam_merge`, `bam_merge_core2`, `trans_tbl_init` (`trans_tbl_add_hd/sq`, `trans_rg_pg`, `finish_rg_pg`, `gen_unique_id`), `finish_merged_header`, `bam_translate`; POSIX `srand48`/`lrand48` |
| `sortmem.rs` | not in the C: the records sort holds, as they are read or packed (`SAMTOOLS_RS_ACCEL=dense`) |
| `catrh.rs` | bam_cat.c `main_cat`, `bam_cat`, `cat_check_merge_hdr` (for BAM and CRAM: the CRAM versions, the @RG order check), `cram_cat`'s opening of the output and its RG mapping; bam_reheader.c `bam_reheader`, `main_reheader`; header.c `sam_hdr_build_from_sam_file`, `sam_hdr_line_index` for @RG |
| `cram/cat.rs` | bam_cat.c `cram_cat`'s copy loop (with `-r`, `-p` and `-f`), `cram_handle_region`, `cram_handle_cnum_region`, `cram_subdivide_part`, `cram_query_ncont`'s count for one input; cram_io.c `cram_write_container`, `cram_write_block`, `cram_block_size`, `cram_flush` (CramWriter::flush); cram_external.c `cram_copy_slice`, `cram_container_is_empty`, `cram_filter_container`, `cram_skip_container`, `cram_container_get_coords`, `cram_transcode_rg`, `cram_block_compression_hdr_set_rg`, `cram_block_compression_hdr_decoder2encoder`; cram_codecs.c `cram_codec_decoder2encoder`, `cram_huffman_decode_init`'s code order and the `cram_*_encode_store` functions; cram_encode.c `cram_encode_compression_header` (its preservation map for a reading fd) |
| `faidx.rs` | samtools faidx.c `faidx_core`, `write_output`, reverse complement; htslib faidx.c `fai_build_core`, `fai_insert_index`, `fai_save`, `fai_read`, `fai_get_val`, `fai_retrieve`; bgzf.c `bgzf_index_dump` (.gzi) |
| `cmds.rs` | bam_stat.c (flagstat default/json/tsv), bam_index.c (`bam_index`, `bam_idxstats`, `slow_idxstats`), sam.c `sam_index`/`sam_index_build3`, bam_quickcheck.c |
| `hts.rs` | `hts_detect_format2` (BAM subset), `bgzf_check_EOF`, `bgzf_read_block`'s report of a missing EOF block, `bgzf_tell` |
| `htslog.rs` | hts_log's level (`hts_verbose`), `hts_log_warning`, `perror`: apart from hts.rs so that minibwa's BAM output can take bam.rs and hrecs.rs without the input plumbing (bam.rs reads through a `BamRead` trait, hts.rs's `Bgzf` its implementation) |
| `samparse.rs` | sam.c `sam_parse1`, `aux_parse`, `sam_parse_B_vals`; hts.c `hts_str2uint`/`hts_str2int`; textutils.c `hts_strprint` (from samin.rs, for the same reason) |
| `seqtext.rs` | sam_internal.h `nibble2base_default`, simd.c `nibble2base_neon`, sam.c `add33` and sam_parse1's `COPY_MINUS_N` and base packing, hts.c `seq_nt16_table`/`seq_nt16_str` |
| `fixmate_core.rs` | bam_mate.c's record work (`sync_mate`, `sync_mq_mc`, `add_mate_score`, `template_coordinate`'s ct, the sanitizer `bam_sanitize`, a template's fixing) and `Mating`, bam_mating_core's grouping for records handed over one by one (fixmate.rs keeps the command) |
| `out.rs` | bgzf.c writing: `bgzf_write` (BGZF_BLOCK_SIZE blocks), `bgzf_flush_try` (a record starts a new block when it does not fit), `bgzf_compress` (libdeflate at htslib's level map), `bgzf_close` (EOF block); with threads `bgzf_mt` / `bgzf_thread_pool` (blocks deflated on a pool, written in order; several files on one pool) |
| `tpool.rs` | thread_pool.c, a pool with one process queue: `hts_tpool_init`, `hts_tpool_process_init`, `hts_tpool_dispatch2`, `hts_tpool_next_result_wait` (results in dispatch order), the `n_input` / `n_processing` / `n_output` counters (`hts_tpool_process_len`, `_sz`, `_empty`) |
| `tmpfile.rs` | samtools tmp_file.c (markdup's temporary file: `tmp_file_open_write`'s names, one record after another, written and read back in order) and the part of lz4/lz4.c it needs: `LZ4_compress_generic` without a dictionary on a table of u32, `LZ4_decompress_safe` |
| `getopt.rs` | getopt_long with permutation and the platform libc's error messages (opterr, `report_libc`: BSD on macOS, glibc elsewhere), getopt (quickcheck), `strtol`, `parse_int_value` |
| `usage.rs`, `vcf/usage.rs` | the usage texts: bamtk.c and main.c `usage`, sam_opts.c `sam_global_opt_help`, and each command's usage function (bam2fq_usage and bamshuf.c's usage as functions, the others as the reference build prints them) |
| `vcf/hdr.rs` | vcf.c `bcf_hdr_parse_line`, `bcf_hdr_register_hrec` (IDX, PASS replacement), `bcf_hrec_check`, `bcf_hdr_add_hrec`, `bcf_hdr_parse`, `bcf_hdr_parse_sample_line`, `bcf_hdr_format`, `bcf_hdr_dup`, `bcf_hdr_subset` |
| `vcf/rec.rs` | vcf.c `bcf_enc_size`, `bcf_enc_int1`, `bcf_enc_vint`, `bcf_enc_vfloat`, `bcf_enc_vchar`, `bcf_dec_*`, `bcf_unpack`, `bcf1_sync`, `bcf_write1` body |
| `vcf/text.rs` | vcf.c `vcf_parse` (`vcf_parse_filter`, `vcf_parse_info`, `vcf_parse_format_*` dict2/max3/alloc4/fill5/gt6/check7), dummy header lines, `get_rlen`, `vcf_format`, `bcf_fmt_array`, `bcf_fmt_array1`, `bcf_format_gt_v2`; `hts_str2int`, `hts_str2uint` |
| `vcf/io.rs` | hts.c/vcf.c open and header read for VCF (plain, gzip, BGZF) and BCF, `bgzf_getline`/`bgzf_tell` virtual offsets (BGZF blocks read here with libdeflate, CRC checked), `bcf_read1`, `bcf_write`, `vcf_hdr_write`/`bcf_hdr_write` |
| `vcf/csi.rs` | hts.c `hts_idx_*` with min_shift/n_lvls, `hts_adjust_csi_settings`, CSI/TBI save (also the CSI of a BAM or BGZF SAM: cmds.rs `build_index_ms`, sam.c `sam_index` and `sam_index_build3`), `bcf_index_build3`, tbx.c `tbx_index`, `tbx_parse1` (VCF preset), index load |
| `vcf/regions.rs` | synced_bcf_reader.c `bcf_sr_regions_init` (string and file), `_regions_parse_line`, `_regions_sort_and_merge` |
| `vcf/filter.rs` | bcftools filter.c, the subset the contract uses (as the Go port: columns, INFO/FORMAT, TYPE, GT classes, computed AF/AC/AN/MAF/MAC, per-sample `&`/`|`), vcfutils.c `bcf_set_variant_type` |
| `cram/mod.rs` | cram_io.c `cram_dopen` (reading), `cram_read_file_def`, `cram_seek` (draining the decode queue), `cram_check_EOF`, CRAM_OPT_REQUIRED_FIELDS/RANGE/NTHREADS/THREAD_POOL; cram_decode.c `cram_first_slice`, `cram_next_slice` (both loops: one slice at a time, and the thread pool's read-ahead with `job_pending` and fd->ctr / fd->ctr_mt), `cram_decode_slice_mt`, `cram_decode_slice_thread`, `cram_drain_rqueue`, `cram_get_seq`, `cram_get_bam_seq` (s->bl); cram_index.c `cram_seek_to_refpos`, `cram_index_build`, `cram_index_container`, `cram_index_slice`, `cram_index_build_multiref`; sam.c `cram_itr_query`, `sam_hdr_dup` of the CRAM header |
| `cram/io.rs` | cram_io.c `itf8_decode_crc`, `ltf8_decode_crc`, `safe_itf8_get`, `safe_ltf8_get`, `cram_read_block`, `cram_uncompress_block` (block CRC32 check), `cram_read_container`, `cram_read_SAM_hdr` |
| `cram/codec.rs` | cram_codecs.c decoders: EXTERNAL, HUFFMAN (canonical codes, `code_sort`), BETA, SUBEXP, GAMMA, BYTE_ARRAY_LEN, BYTE_ARRAY_STOP (TOK3's NUL stop), `cram_codec_to_id`, `get_bits_MSB` and friends, `cram_not_enough_bits`; cram_io.h `cram_get_block_by_id` |
| `cram/slice.rs` | cram_decode.c `cram_decode_compression_header`, `cram_decode_TD`, `cram_decode_slice_header`, `cram_dependent_data_series`, `cram_decode_slice`, `cram_decode_seq` (CIGAR, bases from reference and features, MD/NM), `cram_decode_aux` (MD\*/NM\* placeholders, cF), `cram_decode_slice_xref`, `cram_to_bam` (generated names), `bulk_cram_to_bam`; cram_io.c `cram_read_slice`; sam.c `bam_set1` |
| `cram/refs.rs` | cram_io.c `refs_from_header`, `refs_load_fai`, `refs2id`, `sanitise_SQ_lines`, `cram_load_reference`, `cram_populate_ref`, `cram_get_ref`, CRAM_OPT_SHARED_REF (`Refs::sharing`), `expand_cache_path`; open_trace_file.c `tokenise_search_path`, `expand_path` |
| `cram/index.rs` | cram_index.c `cram_index_load`, `link_index`, `cram_index_query` (from a previous entry too), `cram_index_query_last`, `cram_index_extents`, `cram_num_containers_between`, `cram_num_containers`, `cram_container_num2offset`, `cram_container_offset2num`; bgzf.c mode "wg" writing (`bgzf_write`, `bgzf_gzip_compress`, `bgzf_close`) through the platform zlib |
| `cram/rans.rs` | htscodecs rANS_static.c `rans_uncompress` (4x8 order 0/1), rANS_static4x16pr.c and rANS_static32x16pr.c `rans_uncompress_to_4x16` with its order-0/1 4- and 32-way decoders, rANS_static16_int.h frequency tables, pack.c `hts_unpack_meta`/`hts_unpack`, rle.c `hts_rle_decode`, utils.h `unstripe`, varint.h `var_get_u32`; `rans_dec_func` (the NEON decoders for 32 states on arm64) |
| `cram/rans_neon.rs` | htscodecs rANS_static32x16pr_neon.c `rans_uncompress_O0_32x16_neon`, the vector loop of `rans_uncompress_O1_32x16_neon` (both shifts), the `idx`/`idx2` shuffle tables |
| `cram/rans_enc_neon.rs` | htscodecs rANS_static32x16pr_neon.c, the vector loops of `rans_compress_O0_32x16_neon` and `rans_compress_O1_32x16_neon` with `vtab` and `nbits` (rans_enc.rs has the encoders around them) |
| `cram/arith.rs` | htscodecs c_range_coder.h (decoding), c_simple_model.h, arith_dynamic.c `arith_uncompress_to` (order 0/1, RLE, PACK, CAT, STRIPE, bzip2 EXT) |
| `cram/fqzcomp.rs` | htscodecs fqzcomp_qual.c `fqz_decompress` (`fqz_read_parameters`, `read_array`, `fqz_update_ctx`, `decompress_new_read`) |
| `cram/tok3.rs` | htscodecs tokenise_name3.c `tok3_decode_names`, `decode_name` |
| `cram/bz2.rs`, `cram/md5.rs` | bzip2 blocks through the platform libbz2 (`BZ2_bzBuffToBuffDecompress`); MD5 for the slice reference checksums |
| `vcf/query.rs` | bcftools vcfquery.c, convert.c's format expressions (without the functions of `-i`/`-e` and the tags only vcfconvert.c uses), smpl_ilist.c with SMPL_REORDER, kfunc.c `kf_betai` |
| `vcf/cmd.rs`, `vcf/cmd2.rs` | bcftools vcfview.c, vcfindex.c, vcfconcat.c (init_data's header checks with bcf_hdr_merge, the as-is concatenation with its contiguity checks, `--naive`), vcffilter.c (`set_genotypes`), vcfutils.c `bcf_trim_alleles`, `bcf_remove_allele_set`, `bcf_calc_ac` |
| `vcf/sort.rs` | bcftools vcfsort.c: `main_sort`, `parse_mem_string`, `init`, `buf_push` with `pack_bcf_data`'s sizes, `cmp_packed_bcf_pos_ref_alt_stable`, `buf_flush`, `do_partial_merge`, `merge_blocks` with `cmp_bcf_pos_ref_alt`, `merge_to_output`; reheader.c `init_tmp_prefix` |
| `vcf/consensus.rs` | bcftools consensus.c, all of it: `main_consensus` (options, usage), `init_data`, `init_region`, `next_vcf_line`, `unread_vcf_line`, `flush_fa_buffer`, `apply_absent`, `freeze_ref`, `mark_del`/`mark_ins`/`mark_snv`, `iupac_init`/`iupac_add_gt`/`iupac_set_allele`, `apply_variant`, `mask_region`, `consensus`, `init_chain`, `push_chain_gap`, `print_chain`; bcftools.h `iupac2bitmask`, `bitmask2iupac`; smpl_ilist.c `smpl_ilist_init`; regidx.c `regidx_init` (the parser its file name picks), `regidx_parse_bed`, `regidx_parse_vcf`, `regitr_overlap` (over regidx.rs); synced_bcf_reader.c with one reader and require_index: `bcf_sr_add_reader`'s checks in their order, `bcf_sr_set_regions` after the reader, `_readers_next_region`, `_reader_seek`, `reader_fill_buffer` (a position at a time, the regions overlap), `bcf_sr_next_line`, `bcf_sr_strerror`; vcf.c `bcf_set_variant_type` (with its length), `bcf_set_variant_types`, `bcf_get_variant_type`, `bcf_has_variant_types` (the types kept in the record), `bcf_update_alleles_str`; bcftools rbuf.h (`rbuf_append`, `rbuf_shift`); bcf_sr_sort.c `bcf_sr_sort_next` for one reader |
| `minibwa/main.rs` | minibwa r429 (lh3/minibwa 18bd00a) main.c: `main`, `usage`, `version` |
| `minibwa/mapmain.rs` | map-main.c `main_map` (both option passes), `mb_map_file`, `worker_pipeline` (batches and fragments, "/1" "/2" trimming, sub-batches, per-batch insert sizes, output loop), `worker_for_se_batch` (with apple-speed's sub-batch SA lookup), `worker_for_pe`, `mb_insert_hdr`, `set_ins_size`, `yes_or_no`, `usage_map`; map-algo.c `mb_idx_load`; kthread.c `kt_for`/`kt_pipeline` as threads and channels |
| `minibwa/index.rs` | index.c `main_index`, `mb_bwt_libsais`, `sa_to_bwt` |
| `minibwa/libsais.rs` | libsais.c/libsais64.c as minibwa bundles them: `libsais` (8-bit text, one thread) through `libsais_main_8u`, and of `libsais_main_32s_recursion` the 6k and 1k variants (the 4k and 2k ones fall back to 1k) |
| `minibwa/bwtlow.rs` | `index -l`: the port's own blockwise BWT builder (bwtgen.c is GPL-2 and not ported); `mb_bwt_gen_sa`'s samples by LF walks from the block starts |
| `minibwa/bwt.rs` | bwt.c: `mb_bwt_init_from_raw` (as an encoder fed in order), `mb_bwt_rank11/1a/2a` (`rank_half`, `rank1a_core`), `mb_bwt_extend`, `mb_bwt_smem_batch` (its queue and prefetches; `se_forward`, `se_forward_end`, `se_text_base` and stages 7 to 9), `bwt_invPsi`, `mb_bwt_sa_batch`, `mb_bwt_count_kmer`, `mb_bwt_cache`, `mb_bwt_load`, `mb_bwt_save` |
| `minibwa/l2b.rs` | l2bit.c: `l2b_import`, `l2b_format_seq` (the seeded base for ambiguous ones), `l2b_add_seq`, `l2b_save`, `l2b_load`, `l2b_save_pac`, `l2b_intv2cid`, `l2b_getseq`, `l2b_getambi` |
| `minibwa/words.rs` | kommon.c `kom_mmap_file`: the index's arrays in memory or in the mapped files (`--mmap`) |
| `minibwa/kseq.rs` | kseq.h (kstream, `ks_getuntil2`, `kseq_read`) over zlib's gzread, made here or ahead on a thread; bseq.c `mb_bseq_read`, `mb_bseq_read_frag`, `kseq2bseq`, `mb_qname_same` |
| `minibwa/ketopt.rs` | ketopt.h (argument permutation included: it shows in @PG CL) |
| `minibwa/opt.rs` | options.c (`mb_opt_init`, `mb_opt_preset`, `mb_opt_adap`), minibwa.h flags |
| `minibwa/seed.rs` | seed.c: `mb_seed_intv_batch`, `mb_seed_sort_dedup`, `mb_anchor_rows`, `mb_anchor_sa` (`mb_anchor`), `process_batch`, `mb_anchor_dedup`, `mb_anchor_sort` |
| `minibwa/lchain.rs` | lchain.c: `mb_lchain_dp`, `comput_sc`, `mb_chain_backtrack`, `mb_chain_bk_end`, `compact_a` |
| `minibwa/hit.rs` | map-algo.c: `mb_gen_hit`, `mb_hit_set_coor`, `mb_cal_mblen`, `mb_cal_high_cov`, `mb_split_hit`, `mb_sync_hits`, `mb_set_parent`, `mb_set_sam_pri`, `mb_select_sub`, `mb_hit_sort`, `mb_filter_hits`, `mb_squeeze_a`, `mb_set_mapq`, `mb_set_inv_mapq`, `mb_map_sai_sa` (`mb_map_sai`) |
| `minibwa/align.rs` | align.c: `mb_align_skeleton`, `mb_align1`, `mb_align1_inv`, `mb_align_pair`, `mm_test_zdrop`, `mb_fix_cigar`, `mm_update_cigar_eqx`, `mb_update_extra`, `mb_append_cigar`, `mm_fix_bad_ends`, `mm_filter_bad_seeds(_alt)`, `mb_max_stretch`, `mb_update_dp_max` |
| `minibwa/ksw2.rs`, `minibwa/simd.rs` | ksw2_extz2_sse.c, ksw2_extd2_sse.c, ksw2_ll_sse.c and ksw2.h (`ksw_backtrack`, `ksw_apply_zdrop`, `ksw_gen_nt4_mat`); s2n-lite.h, the C's mapping of the SSE intrinsics to NEON |
| `minibwa/pe.rs` | pe.c: `mb_pestat`, `mb_pair_hits`, `mb_pair_score`, `mb_matesw`, `mb_matesw_core`, `mb_matesw_align`, `mb_ungap`, `mb_hit_sum_score`, `mb_pair` |
| `minibwa/format.rs`, `minibwa/cs.rs` | format.c (`mb_fmt_sam_hdr`, `sam_write_rg_line`, `mb_escape`, `mb_fmt_sam` as `fmt_rec` over a field writer: `SamLine` writes the C's line, `write_sam_cigar`); cs.c (`-b cs/ds/MD`) |
| `minibwa/bamout.rs`, `minibwa/bamrec.rs` | not in the C: `map --rs-output-fmt bam[,level=N]` and `--rs-fixmate` (Deliberate differences from minibwa r429). bamrec.rs makes fmt_rec's fields a BAM record as sam_parse1 makes one from the line; bamout.rs parses the SAM text where the records are not made directly (-t 1 or 2, `--fmt-chunk=0`), runs fixmate_core's sanitizer and `Mating`, and writes through out.rs |
| `minibwa/radix.rs`, `minibwa/util.rs` | ksort.h `KRADIX_SORT_INIT` (not stable: ported as is, since equal keys end in its order); kommon.c tables and `kom_parse_num`, mbpriv.h `mb_log2` and the hashes |

## Deliberate differences from samtools 1.25

Where the port prints what samtools would print with a fix proposed upstream, rather than samtools 1.25's output.
hts-conformance holds the port to the fixed output (`spec/known.tsv` rows marked "expect", KNOWN_DISCREPANCIES.md).

- `markdup` and `sort`: `--rs-also-output FILE`, `--rs-also-output-fmt FMT[,OPT...]`, `--rs-also-output-optional`
  (alnout.rs `AlsoOut`, AGENTS.md rule 2): not in samtools, which refuses them (`unrecognized option`, exit 1). A second
  output with the header and records the command writes, as it would write them with `-O FMT` into FILE (sort gives
  each record to it with the index checks, after the first output has it); `--write-index` and
  `--reference` apply to it. With `-optional` its failure is a warning (`[W::markdup] --rs-also-output "FILE": ...;
  left out`, the partial file removed). One second output only (a repeat is an error), so that more can come
  without changing what one means. `samtools --version` ends with `Extensions: markdup sort --rs-also-output`.
  hts-conformance's `also_*` cases compare every file with two samtools runs.

- An output that is also an input is refused before it is opened: `samtools cat: output file "x.bam" is also an input
  file; nothing was written`, exit status 1 (alnout.rs `output_is_input`, by device and inode, so links and other
  spellings of the path count; cat, merge, view, collate, fixmate, markdup with `--rs-also-output`, fastq/fasta and
  import; since 0.2.5 index). samtools opens the output, which empties the input it is still reading: `cat -o x.bam
  x.bam y.bam` ends with exit status 0 and an unreadable x.bam, view, collate, fixmate and markdup with 1 and the
  input gone ([samtools#2462](https://github.com/samtools/samtools/issues/2462)). `sort -o x.bam x.bam` reads
  everything before it opens the output and works in both. `index -o x.bam x.bam` in samtools reads the BAM and then
  writes the index over it, with exit status 0. A shell redirection (`> x.bam`) empties the file before the program
  starts, and nothing here can see it.

- `collate` leaves no temporary files behind. samtools removes each of its `-n` files (64) after reading it back, so
  a collate that fails, or is killed by a signal (`collate -O in.bam prefix | head`: SIGPIPE), leaves those it has not
  read yet, hundreds of MB, and a full disk after a few such runs
  ([samtools#932](https://github.com/samtools/samtools/issues/932)). The port removes each file's name as soon as it has
  made it and reads the file back through the handle it wrote it with (collate.rs `TempFile`), so the space is given
  back however the process ends, by SIGKILL too; only a kill between the two calls, microseconds apart, leaves an empty
  file. The names, the messages that name them, the exit status, the signal it dies of and the output are samtools'; the
  files are open all along, no more of them at once than samtools has while it writes them (at macOS's default limit of
  256 open files both take `-n` up to 252, and fail with the same line above it). While it runs the files do not show in
  the folder (`lsof +L1` lists them). On a file system that does not remove an open file they keep their names, and go
  when they are read or collate fails.

- `markdup --input-fmt-option filter=EXPR` when the file's last records do not pass: samtools 1.25 still writes the
  last record it passed over (write_out_end_of_list goes by the name;
  [samtools#2464](https://github.com/samtools/samtools/issues/2464)): the BAM is broken, a CRAM output crashes it. The
  port writes the same record from SAM and CRAM input, and the same line, without its tags, from BAM input to SAM;
  from BAM input to BAM or CRAM, and with `-S`, it leaves the record out
  (`markdup::tests::filtered_reads_at_the_end`). A file whose last record passes has none of this.

- `markdup -t` or `-d` with a `-l` smaller than the soft clip at the start of a read (300 by default, so reads longer
  than that): samtools writes reads that are still in a chain of duplicates, frees them and then follows the chain to
  them. It reads freed memory, and mostly crashes or never ends
  ([samtools#2468](https://github.com/samtools/samtools/issues/2468)). The port does not crash. As long as samtools
  gets through, the output is samtools'; on 1,500 random inputs with `-l` 0, 5, 10, 20, 30, 50 and the default it was
  the same in all 10,242 runs in which samtools reads no freed memory and ends. Where samtools would read a freed
  record or go round in a circle the port leaves the read as it was marked when it was found to be a duplicate: its
  flag, its `do` tag (which then may name a read that is itself a duplicate) and its `dt` tag. From there to the end
  of the file it follows only links to reads that are still waiting (markdup.rs `KList::lost`). Every read is written
  once, and the output does not depend on `-@`. Duplicates may be missed, as with any `-l` that is too small; `-l` of
  at least the longest read finds them all.

- `sort` leaves no temporary files behind. samtools removes them once they are merged, so a sort that is killed, by a
  signal or by the reader of its output going away (`sort in.bam | head`), leaves all it has written: 12 files with
  124 MB of a 126 MB BAM with `-m 30M` ([samtools#932](https://github.com/samtools/samtools/issues/932) is the same in
  collate). The port removes each file's name as soon as it has made it and reads the file back through the handle it
  wrote it with (tempfile.rs `TempFile`), so the space is given back however the process ends, by SIGKILL too; only a
  kill between the two calls, microseconds apart, leaves an empty file. The names, the messages that name them, the
  exit status, the signal it dies of and the output are samtools'. While sort runs the files do not show in the folder
  (`lsof +L1` lists them). They stay open until they are merged, where samtools opens 32 or so at a time: never more
  than the 65 that samtools needs at the most, and the same least `ulimit -n` at `-m 30M` and `-m 2M`, but up to 31
  more than samtools at the peak of a sort that writes more than 65 of them. On a file system that does not remove an
  open file they keep their names, and go when they are merged or sort fails.

- A CRAM whose file definition or header container is cut short or damaged (cut inside the 26-byte file
  definition or the header container, nothing after the file definition, a major version above 4, a bad container
  or block CRC, no blocks, an unknown block compression method, a SAM header longer than its block, a container
  length past the end): cram_dopen fails without setting errno, so samtools 1.25 reports the errno left by whatever
  ran before: "No such file or directory" on macOS (left by the dynamic loader), nothing on Linux, nothing after an
  integer option such as `-@` (parse_int_value clears it), "Inappropriate ioctl for device" in coverage, and in
  `mpileup` "Undefined error: 0" (macOS) or "Success" (Linux). The port prints what the fix proposed in
  [htslib#2240](https://github.com/samtools/htslib/issues/2240) gives (cram_dopen sets EINVAL): the same lines in
  the same order, stream and exit status, `[E::hts_hopen] Failed to open file X`, `[E::hts_open_format] Failed to
  open file "X" : Invalid argument`, then the command's own line ending in ": Invalid argument", on every platform
  (`CramReader::open`, `hts::log_hopen_failure`). A wrong magic number (a version byte htslib does not take for
  CRAM, an unknown binary format) stays "Exec format error", as in samtools, which sets that errno itself.
- `samtools index -m INT` above 35 is refused ("min_shift 36 is too large: at most 35", exit status 1), and so is a CSI
  of a reference longer than 2^62 - 256 bases. hts_adjust_csi_settings compares the longest reference with
  1 << (min_shift + 27), which a 64-bit number no longer holds from 36 on. What samtools 1.25 does then is undefined: on
  this Mac `-m 36` and `-m 100` never end, and `-m 37` to `-m 64` end with exit status 0 and (for a 249 Mb contig) an
  index whose min_shift says 65.
- SAM text (plain, gzip or BGZF) read with `-@`/`--threads`, by any command: the port reads it as samtools 1.25 reads
  it without threads, the same on every run and at any `-@` (`samin::SamIn::with_threads`). htslib 1.25's
  multithreaded SAM reader (sam_set_threads: sam_dispatcher_read cuts the text into 240000-byte chunks at line ends,
  sam_parse_worker parses each chunk whole) handles a line that does not parse badly: the whole chunk that holds it is
  lost, so the records before that line in the chunk are never returned (149123 of 150001 on a 9 MB file whose line
  150003 is empty); there is no `[W::sam_read1_sam] Parse error at line N`; "error reading file" ends in
  ": Input/output error" or not with the thread that met the error first
  ([htslib#2241](https://github.com/samtools/htslib/issues/2241)); and closing the input then fails (view's
  "error closing ...: -5", exit 1 either way). The port returns every record before the bad line, prints the warning
  with its line number and the command's "error reading file" line as without threads, closes cleanly, and exits as
  samtools does without threads; fastq's "Error writing to FASTx files." carries ENOENT as without threads. On valid
  input the threaded reader differs from the serial one in one place, which the port does not follow either: when
  the text ends exactly where a full chunk read ends (the record text 240000 bytes, say) and the last line has no
  newline, it keeps that line for the next chunk, meets the end of the file and drops it, with exit 0. BGZF SAM is
  still decompressed on the `-@` threads, a damaged block reported as htslib's single-threaded reader reports it
  (a BGZF SAM cut inside a block gives bgzf_read_block's lines, as without threads). hts-conformance runs the
  oracle without its thread options for the cases it marks "expect serial SAM" (KNOWN_DISCREPANCIES.md row 27).
- CRAM read with `-@`/`--threads` (decoding threads) and cut short inside the file, by any command: the port returns
  what samtools 1.25 returns without threads, the same at any `-@` and on every run. htslib 1.25's threaded
  cram_next_slice reads containers and slices ahead of its decoding threads and, once it stops, loses why it stopped.
  A CRAM cut at a container boundary (no EOF container) is read to the end without `[W::hts_close] EOF marker is
  absent` ([htslib#2251](https://github.com/samtools/htslib/issues/2251)). One cut inside a container header ends as a
  clean end of file, every record before the cut and exit 0, where without threads it is "error reading file" and exit
  1 ([htslib#2238](https://github.com/samtools/htslib/issues/2238)). One cut inside a compression header or a slice is
  an error either way, but the slices already queued before the cut are dropped, how many depending on the threads
  ([htslib#2252](https://github.com/samtools/htslib/issues/2252)): 184,000 to 187,000 of the 199,000 records before
  the cut at `-@ 4` on a 400,000-record CRAM, none of 3,000 when the cut is in the first read-ahead. The port keeps
  how the reading ended (cram_read_container's eof when no container is left, a read error marked as one) and returns
  the queued slices before it (`cram::Ooc`), as the fix proposed upstream does
  ([gecube/hts-tla](https://github.com/gecube/hts-tla) `patches/cram-read-fix.diff`, linked from htslib#2238 and
  htslib#2252). It covers a slice or a compression header that cannot be read and a failed skip past a container
  before a range, as the port does. Slices are still decoded on the threads, and one that fails to decode still
  reports "Slice decode failure". hts-conformance runs the oracle without its thread options for the cases it marks
  "expect serial CRAM" (KNOWN_DISCREPANCIES.md row 29).

## Deliberate differences from minibwa r429

Where the port's minibwa prints what r429 does not, on purpose. hts-conformance holds the port to r429's output with
these changes applied (`spec/known.tsv` rows marked "expect", KNOWN_DISCREPANCIES.md row 25).

- `minibwa map`'s usage (without operands on stderr, exit 1; `--help` on stdout, exit 0) is r429's byte for byte,
  then a section of its own after r429's last line (`--help`), so that the port's speed and memory options can be
  found: `--mem`, `--profile`, `--kcache`, `--read-ahead`, `--fmt-chunk`, `--inflight` and `--out-buf`, one line
  each, with what it changes and the value in effect (the defaults are `--mem=2`'s; options given before `--help`
  show, as r429's own do), and that the SAM is the same at every setting (`mapmain.rs` `usage_map`, see Decisions,
  minibwa, memory settings). `minibwa` alone, `minibwa --help` and `map -h` (not an option of r429's map) are r429's.
  hts-conformance appends the same lines to the oracle's usage (`expect_mb_map_usage`); a change to them is a change
  there too.
- `map --rs-output-fmt bam[,level=N]` writes BAM, and with `--rs-fixmate` after `samtools fixmate -m`, in the one
  process: the bytes of `minibwa map ... [| samtools fixmate -m -u - -] | samtools view -O bam,level=N -o OUT -` (the
  C tools) after the header block, and the header's but for @PG: the chain adds a line per samtools program, the port
  keeps minibwa's only, whose CL shows the options (no line for a program that did not run). r429 refuses both as
  unknown options (exit 1), so a command line written for the port fails loudly on the C; like the memory settings they
  match only when spelled out (ketopt's `PORT_ONLY`). `--rs-fixmate` alone, a format other than sam or bam, or a level
  outside 0-9 is an error. The usage lists them in a section of their own, and `minibwa version` and `map --version`
  add a line `Extensions: rs-fixmate rs-output-fmt` after the version, for a caller to check before using them.
  hts-conformance holds them to the C chain in the `fuse_mb_*` cases (decoded, @PG aside); `bam_tests` in mapmain.rs
  holds the records made directly to the ones samtools' sam_parse1 makes of the SAM line.

## Decisions
- bcftools is the same program: Cargo.toml builds `src/main.rs` twice, as `samtools` and as `bcftools`, and
  `main()` dispatches on the basename of argv[0] (the harness and a shell call it by that name). A library crate with
  two thin binaries would compile the code once, but would have moved every `mod` out of main.rs.
- VCF/BCF is htslib's, not noodles-vcf/bcf: records are kept as BCF-typed blocks as htslib keeps them, so VCF
  text, BCF bytes, typing (int8/16/32 choice), dummy header lines for undefined tags and the error codes follow
  htslib. noodles-bcf's indexer cannot be used either: it builds every CSI with depth 5, which cannot hold a position
  past 2^29 (findings/noodles-bcf-index-long-contig.md in hts-conformance).

- Output level from the global options (alnout::OutOpts, for view, sort, merge, collate, fixmate, markdup, import):
  `--output-fmt-option level=N` and `-O FMT,level=N` (hts_opt_add, hts_parse_format) are applied after the file is
  opened, so they override -l/-1/-u wherever they stand on the command line; the last one wins; level=-1 is the default,
  10 and above compress as 9 (bgzf_compress maps both to libdeflate 12); the profiles fast/normal/small/archive set 2,
  default, 10, 12. A bad value prints get_int_kmg's error, an unknown key hts_opt_add's, and the command's usage. SAM
  output stays text, except that `-O sam` with a level option (and `-O sam.gz`) is BGZF SAM (parse_sam_global_opt);
  view writes its header for -b (out_mode 'b') even when -O makes the output SAM.
- `--input-fmt-option OPT[=VAL]` (alnout::input_fmt_option, for view, sort, merge, collate, fixmate, markdup,
  fastq/fasta, import, coverage, mpileup, flagstat, idxstats): `reference=FILE` is the CRAM input's reference,
  `filter=EXPR` chooses the records (the next item), and view also takes `required_fields=N`
  (CRAM_OPT_REQUIRED_FIELDS; with -c view sets its own fields, as in the C). An option hts_opt_add refuses (an unknown
  name, a bad value) prints its error and the command's usage. Every other option samtools takes is refused with "not
  supported by this port" and exit status 1, never ignored. `--input-fmt` is the usage in all of them, as in the C
  (SAM_OPT_GLOBAL_OPTIONS declares it '-', getopt_long's '?'), so `--input-fmt bam,filter=EXPR` is taken by none: in
  samtools 1.25 only ampliconstats, checksum and addreplacerg have it, which are not ported. htslib 1.25 reads the number of
  `required_fields=` in base 10 only (1.24 took 0x1FF too, [htslib#2263](https://github.com/samtools/htslib/issues/2263)),
  and so does the port: 511, not 0x1FF.
- `--input-fmt-option filter=EXPR` is htslib's fp->filter: the reader itself passes over the records the expression (the
  language of `-e`, expr.rs) is not true for, so the command never sees them (`hts::Bgzf`, `samin::SamIn` and
  `cram::CramReader` each keep an `expr::InFilter`, None without the option). As in htslib: the last one given counts,
  `filter` without a value is "1"; the expression is not looked at before the first record, so a bad one is
  `[E::sam_passes_filter] Couldn't process filter expression` and the command's own read-failure line (view's ends in the
  errno of the last tag the filter did not find: `Filter::errno`), and nothing at all on an input without records;
  import takes the option and its FASTQ records are not tested. idxstats with an index reads no records and counts all
  of them. Three things follow from where htslib tests the record, and are kept:
  - On CRAM a command that decodes only some fields tests the filter on those: fastq, idxstats and `view -c` do not
    decode the mapping quality, so `mapq>20` is true for every read there (255), as in samtools.
  - htslib's region iterator (hts_itr_next) checks whether the file position has left the index chunk before it reads,
    and one read can now pass over many records. When it passes over all from the end of one chunk into the next, the
    first record found is returned, and then the iterator goes to the start of the next chunk and returns it again:
    `view FILE REGION` has the read twice, coverage counts it twice; `-M` does not
    (`view::tests::region_with_a_filter_as_htslib`).
  - `retrieval of region #N failed` takes N from the iterator's current record, and a bad expression fails before there
    is one: it is #0 here. For a region of a CRAM, `.` and `*` samtools prints a variable that was never set (#1 in
    the builds tried).
- Records keep htslib's in-memory layout (`bam1_t`: qname padded to 4, cigar, seq, qual, aux), so the C
  logic (fix-ups, tag removal, formatting) ports line for line; noodles' record types are not used.
- The header is parsed into a port of htslib's hrecs only where samtools does (@PG, sort order, merge, cat,
  `library`, region names); output text is then rebuilt from it, so line moves (@HD first), stub @SQ lines and
  @PG chaining match.
- Header text errors print as header.c does, under its function names: `sam_hrecs_error` ("WHAT at line N: \"...\""):
  the line number counts lines from the start of the text (1 for "Header line too short"); the quote starts where
  the failing parse started (the line for "does not start with '@'" and "two character key", the byte after the
  two-letter type for "Missing tab" and "Malformed key:value pair") and is cut at 320 bytes (MAX_ERROR_QUOTE), then at
  the first newline, then at a NUL ("%.*s"); bytes are printed as they are, unprintable ones included. Missing tab and
  malformed pairs are followed by `warn_if_known_stderr` over the rest of the text. `sam_hrecs_update_hashes` names
  the @SQ (no SN:, bad or two different LN:, duplicate SN) and warns about duplicate @RG IDs, an SN: that is an earlier
  AN:, and @PG lines with two IDs; `sam_hrecs_add_ref_altnames` about an AN: of another @SQ; `sam_hdr_link_pg` about
  PP links to a missing @PG or to the same line; `sam_hdr_sanitise` gives the BAM line number and warns about NULs
  and a missing final newline; `bam_hdr_read` reports a truncated or invalid binary header. A SAM file's header is
  parsed a line at a time (sam_hdr_build_from_sam_file: a NUL ends that line only; @CO needs no tab after it).
  samtools reheader and cat -h read their header file with sam_open (format detection; CRAM, BGZF SAM; other text
  is a read failure) and tell an open failure ("fail to read") from a header read failure ("failed to read");
  reheader names argv[1] in the latter, the first option when there is one, as samtools does.
- A BAM record whose tid or mtid is past the header's targets or below -1 fails as sam_read1_bam fails it
  (`ReadErr::Range`, errno ERANGE): view adds ": Result too large" to its "error reading file" line, index to its
  "failed to create index" line (with or without -@); flagstat, idxstats, collate, fixmate, markdup, sort and
  bcftools mpileup print their own read-failure line without errno, as samtools does; quickcheck reads no records.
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
  `-t TAG` is `bam1_cmp_by_tag` (records without the tag first, `normalize_type`, integers against floats as
  floats, then `bam1_cmp_core` by position or with -n/-N by name) and `SS:unsorted:TAG:...`, cut at a NUL as
  snprintf leaves it for a one-letter tag. Not ported: `-M`/`-I` (minimiser order) and `--template-coordinate`
  (each says "not supported by this port", unless `-t` overrides the order as it does in samtools), and
  `--input-fmt-option` other than `reference=` and `filter=`; `-K`, `-w`, `-R`, `-H` are checked and have no effect without `-M`.
- sort speed, with samtools' order kept (every comparison gives samtools' result, or the order is one that any
  stable sort by the same total key gives): a coordinate chunk is one stable LSD radix sort of (key, index) on
  threads instead of per-thread blocks and a heap merge (the blocks' merge by (key, block) is that stable sort; the
  merge message still counts samtools' blocks); -n/-N sort and merge on 20-byte keys (the name after the prefix all
  names share, digit runs as length and packed digits, then flag_key) that order as `strnum_cmp`/strcmp do where they
  differ, falling back to `name_cmp` where they tie short of the whole name; the chunk vector is kept between spills
  (a new one each time doubled the RSS with -m that spills); output records are encoded on threads a few parts ahead
  of the BGZF writer; the final merge is a loser tree (the heap's winner, one comparison per level) with a reader
  thread per temporary file two batches ahead. Temporary files are still level-1 BAM as samtools writes them.
  Perf set (pe.bam, 5 M pairs of 151 bp; M4 Pro, -@ 8, load 5-12, medians, wall s / RSS MB), C samtools 1.25 /
  port 0.1.6 / now: `-m 1G -l 1` 2.59/4136, 2.56/4052, 1.99/3985 (5 runs); `-m 64M` 6.23/639, 6.46/1212,
  6.01/726 (5 runs); `-n -m 1G` 7.96/4169, 8.69/3899, 5.72/4323 (3 runs); `fixmate -m -u | sort -m 1G -l 1`
  6.84, 7.41, 6.11. The rest is mostly BGZF compression (level 7 by default) on the 8 threads, as in samtools; the
  -n keys cost about 240 MB (24 bytes a record) with all records in memory.
- sort's memory (sortmem.rs): a record in memory is a 72-byte Record and its data in a malloc block of its own. With
  `SAMTOOLS_RS_ACCEL=dense` (part of `all`) the records lie one after another in 1 MB blocks, 40 bytes of fixed fields
  (52 when a position does not fit 32 bits) and the data, and 8 bytes for where each starts; the sort reads what it
  compares from there, and a record is made a Record again when it is written. When a chunk spills is still counted
  as samtools counts it, 80 bytes and the data, so the temporary files and the messages are the same. With either
  storage the next records to be written are prefetched: they lie in memory in the input's order. 1.28M reads, Apple
  M4 Pro, medians of 5, Gcycles / peak footprint in MB, before, now, and with `dense`: `-@ 4` 20.2 / 447, 19.6 / 448,
  19.8 / 385; one thread 19.5 / 420, 19.1 / 420, 19.1 / 357; `-@ 8 -m 20M` (two temporary files) 26.9 / 244,
  26.4 / 245, 26.4 / 214; `-O cram -@ 4` 11.0 / 518, 10.6 / 524, 10.7 / 460.
- markdup's temporary file (`-S`; tmpfile.rs) holds the records' fields and bytes in LZ4 blocks of 128 KB, as samtools'
  holds its bam1_t in groups of 100 records, and is deleted as soon as it is open, as samtools deletes its own. Up to
  0.2.4 it was a level-1 BAM: almost two thirds of the cycles of `-S -u` went into it, a position past 2^31 in SAM
  input failed ("Positional data is too large for BAM format", where samtools goes on), and a killed run left it
  behind. On the harness's 1.28 M reads (M4 Pro, Gcycles, samtools / 0.2.4 / now): `-S -d 100 -@ 4` 28.6 / 31.0 /
  26.9, `-S -u` 7.9 / 10.1 / 6.1; the memory is 0.2.4's. The file takes 215 MB, samtools' 215, the level-1 BAM 146. Not
  compressed at all it takes 375 MB and `-S -u` 2.4 Gcycles less: on a whole genome that is hundreds of gigabytes of
  disk more than samtools needs, so LZ4 stays.
- markdup's memory at a deep position ([samtools#2296](https://github.com/samtools/samtools/issues/2296), 40 million
  reads at one place). All reads from the one being read back to the first that may still be marked wait in memory, in
  samtools too. `SAMTOOLS_RS_MARKDUP_MEM=SIZE` (off by default; markdup.rs `Spill`) bounds their records, each counted
  as 80 bytes and its data: past SIZE the oldest go to a temporary file (tmpfile.rs) until half of SIZE is left. The
  oldest are also the first to be written, so the file is read in the order it was written. It starts over whenever
  all of it has been read back, so it grows to the size of one deep stretch, and at most to that of a chromosome's reads
  when SIZE is below what ordinary coverage holds. The decisions need little of a record: the keys, the links of a
  chain and the score are in its node, and of the record itself its name, its flag and the tags ms, do, dt, SA and XA
  (`kept_part`); without `-t` or `-d` not even those, if neither hash points at it. The flag and the tags it got while
  it waited are put on it when it comes back (`take_back`). A record whose tags do not parse to the end stays in memory.
  The nodes, 96 bytes each, and the hashes' keys are not bounded.
  6 M reads (3 M pairs) with one end at one position, `-u -@ 4`, M4 Pro, medians of 3, MB / Gcycles: samtools 4523 /
  17.5, 0.2.4 2820 / 16.9, now 2541 / 16.3, with 512M 678 / 24.4, 64M 539 / 26.0, 1 byte 522 / 26.2, and 529 MB of
  file (C's LZ4 makes 518 of it). With `-t`: 4524 / 25.0, 4490 / 29.0, 4224 / 29.7, with 64M 1480 / 42.3. What makes
  the run without a limit lighter is the node: one key of 40 bytes and 4-byte links instead of two and 16-byte ones.
- merge's random ID suffixes use a port of POSIX `srand48`/`lrand48` seeded like samtools (`-s`, else the time).
- cat and reheader copy BGZF blocks raw like samtools; the new header and the rest of the current block are
  recompressed as bam_hdr_write and bgzf_write + bgzf_flush do on a file opened "w" (out.rs `bgzf_blocks`):
  blocks of at most BGZF_BLOCK_SIZE (0xff00) at htslib's default level (libdeflate 7). Until 0.2.3 this went through
  noodles-bgzf's writer, which fills blocks to 65,495 bytes and passes level 6 to libdeflate as it is: a header over
  0xff00 bytes, or one with long repeats, gave other bytes than samtools (24 of the 812 corpus BAMs; records equal).
- cat of CRAM (since 0.2.0; cram/cat.rs): each input's containers are copied as samtools' cram_cat copies them through
  htslib, container headers and blocks written again from their fields: the block CRC32s computed again (not
  checked: a block whose CRC was wrong comes out with a right one, as in samtools), a multi-reference container's start
  and span 0, the record counters as each input has them (they start again at 0 with each piece). EOF containers are
  dropped, one is written at the end, and an input that ends without one is copied to its end with htslib's warning
  at the close. The output has the inputs' version, which must agree: CRAM 2.x inputs give CRAM 2.x (the header block
  padded, no CRCs, the 30-byte EOF container: CramWriter writes 2.x for cat only, other CRAM output is 3.x), and of
  the output options only those that touch the header container count (`level`; a `version=` is replaced by the
  inputs' version, a malformed one fails the open; `reference=`, `embed_ref`, `no_ref` as for any CRAM header). An
  input whose only @RG is not the first of the output header's has RG renumbered in every container
  (cram_transcode_rg): htslib decodes the compression header and encodes it again, so the port does the same, and
  what htslib rebuilds rather than copies comes out rebuilt: the preservation map of a reading fd (RN 1 and no RR,
  whatever the input had: a `no_ref` input's RR=0 is dropped; an empty map in a container without records), the data
  series in the encoder's order with the HUFFMAN codes in the decoder's, keys htslib does not keep (TM, TV, unknown
  ones) dropped; the tag encoding map is copied. RG must be a one-code HUFFMAN or a zero-bit BETA (a constant), and
  every codec one htslib turns into an encoder (not SUBEXP, GAMMA or an empty HUFFMAN), else "Cannot change RG number",
  exit 1, after the containers before it. Where htslib crashes or aborts (a compression header without a tag
  dictionary to renumber, a compressed slice header, a block cut short while renumbering) the port exits 1 without a
  message.
- cat -r, -p, -q and -f of CRAM (since 0.2.2; cram/cat.rs, cram/index.rs): the input's .crai (`x.cram.crai`; none on
  stdin: "failed to load index"), the region's first and last container from it (cram_index_extents), and the
  containers between copied as above; one only partly inside a `chr:beg-end` region is decoded and its records in the
  region go through the output's encoder (cram_put_bam_seq, then cram_flush: a container of their own, at level 1
  unless `--output-fmt-option level=`), unless `-f` copies it whole; a multi-reference container holding only the
  region's reference, with the whole reference asked for, is copied whole. Decoding and encoding need the reference
  as for view (the @SQ M5 and UR, REF_PATH). `#:A-B` takes container numbers (from zero, "*" last), `-p N/M` part N
  of the region's containers, `-q` prints each input's name, number of containers, first and last. samtools' own
  ways are kept: `-p` without `-r` takes the first container as the whole range, so `-p 1/M` copies the file from its
  first container and `-p 2/M` writes nothing and stops with exit 0, the inputs after it not read; `-r .` writes
  nothing; "*" with no unmapped reads, or a contig with no reads, fails with "Failed to query index"; a region with an
  input whose @RG must be renumbered fails with "Cannot specify a region while transcoding RG lines". Where samtools
  reads numbers sscanf left unset (`-r '#:'` with nothing after it) the port says "Malformed region"; where it reads
  past a slice (a container with no slices, a slice it could not decode) the port stops with exit 1.
- cat takes the options samtools takes and ignores (`--write-index`; `--output-fmt-option` with BAM input; `-r`, `-p`,
  `-q` and `-f` with BAM input; `-f` with CRAM input, where it only matters with `-r`) and gives the usage for the
  global options cat disables (`--threads`, `--reference`, `--input-fmt`, `--input-fmt-option`, `--output-fmt`), as
  samtools does. It opens each input as sam_open does, so a missing one is reported with htslib's line and the
  errno text.
- A plain FASTA (faidx, and the reference of mpileup and CRAM) is read region by region through a window of up to
  1 MiB, as htslib reads it through its buffer. One pread a line, as before, cost a whole-genome gVCF tens of seconds
  of system time a piece: mpileup fetches the whole chromosome, and 16 processes reading one FASTA so contend in the
  kernel (16 fetches of hs37d5's X: 516 s of system time, now 5.6 s). A BGZF FASTA is decompressed from the block its
  `.gzi` names, by every command (up to 0.2.4 the faidx command decompressed all of it for any region); `.gzi` entries
  come from the noodles-bgzf block positions.
- Building a `.fai` (faidx on a FASTA or FASTQ, and wherever a missing one is built: mpileup, a CRAM's reference, view -T)
  reads 128 KiB at a time, or a BGZF block, and a line at a time within that (`Text` in faidx.rs: memchr for the
  newline, then a count of the isgraph() bytes), where up to 0.2.4 it held the whole file, 3 GB for a human genome. The
  index keeps each name once. `faidx REF REGION` of a plain FASTA writes a region longer than 256 KiB in pieces, also
  with -i (read from its end): the C holds the whole sequence and writes none of it when the file ends too early, so
  whether the last base is in the file is looked at first. A region of a BGZF FASTA is held whole, as in the C, because
  a damaged block shows only when it is unpacked.
- With 16 regions or more of a BGZF FASTA (`faidx -r`), those of up to 256 KiB are read ahead, up to 64 MiB at a time,
  in the order of the file, and written in the order asked for (`Ahead` in faidx.rs): in any other order the C unpacks a
  block for each, 35 times the work for 20,000 small regions of 20 Mb. Where the regions are so many and so scattered
  that the batches would unpack the file more than 1.25 times, it is unpacked once and held, as up to 0.2.4 it always
  was. What fails in the reading ahead is not reported: the region is read again in its turn, and reported as the C does.
- The BAI is built by the ported htslib algorithm with an emulated khash, written uncompressed like htslib's
  ("wu"). `-c` and `-m INT` (since 0.2.5) write a CSI with the code `--write-index` and `bcftools index` already used:
  levels from the longest reference in the header, each bin's loff, the metadata bin, BGZF blocks at the default level.
  The file is samtools' byte for byte. As in samtools the last of `-b`, `-c` and `-m` decides, a min_shift of 0 or less
  gives a BAI (named .bai), and a CRAM gets its .crai whatever these options say.
- `samtools index A B` takes B for the index to write only if B cannot be opened or is an index (textin.rs
  `is_index_file`, hts_detect_format2's index_file: BAI, CSI, TBI, a gzip CRAI, and .gzi, .fai and .fqi by extension);
  otherwise it asks for `-M`. Up to 0.2.4 the port took any BGZF or gzip file for an index, so `index a.bam b.bam`
  without `-M` wrote a.bam's index over b.bam.
- What `samtools index` prints after "failed to create index" is the errno it finds. A read past the index's range sets
  ERANGE, a missing second operand leaves ENOENT, `-m` and `-@` clear it (parse_int_value), and otherwise it is what the
  process started with: ENOENT on macOS, nothing on Linux.
- The index's final offset is the offset after the last record, not noodles' position after the EOF read.
- A BGZF stream cut inside a block fails as htslib's bgzf_read_block does, with its message: "Failed to read BGZF
  header at offset N" (noodles takes a cut header for a clean EOF) or "Failed to read BGZF block data at offset N
  expected X bytes; hread returned Y" (the header comes from the last 128 KiB read, kept for this, so a pipe gets it
  too), then bgzf_read's "Read block operation failed with error E after N of M bytes" (the bytes of the read the
  caller asked for: bam_read1's 4, 32, ...; bcf_read1's 32, shared, indiv) or bgzf_peek's; getline (SAM, VCF text) adds
  nothing. fp->errcode then fails later reads and the close: view's "error closing ...: -1", bcftools view's
  "[E::bcf_sr_destroy1] Error on closing". With `-@` (`--threads` for bcftools view, index, concat and convert) htslib's reader thread
  meets the cut silently and the read fails with error 4: only bgzf_read's line. samtools merge reads its inputs on
  the calling thread: the port still decodes BAM inputs on `-@` threads but reports the cut as without them, and
  parses SAM inputs on one thread. BGZF SAM is read as without threads everywhere (Deliberate differences). How far
  the C got before the cut with threads depends on timing (fastq -@'s "processed N reads", BCF with threads), so
  that is not compared. bcftools' synced reader (view, query,
  filter, call) hands records on a position at a time, once the next position's first record is read; a read or
  parse error drops what it holds. filter's error() leaves the output as htslib had flushed it (Writer::abandon).
  fastq's "Error writing to FASTx files." gives errno ENOENT, as htslib leaves it on macOS (SAM with `-@` too: the
  port reads it as without threads). cat reads stdin (`-`).
- `-@ N` switches noodles-bgzf to its multithreaded reader, compresses the BGZF blocks written on N threads, and, for
  SAM output, formats in batches on N threads with htslib's batch rule: identical output, and on a corrupt record the
  same truncation as samtools (the whole batch holding it is dropped, unlike without `-@`).
- BGZF blocks are written by the port (out.rs): libdeflate at htslib's level, framed as noodles-bgzf frames them, so
  the bytes are the ones noodles' writer gave (and htslib gives). With threads they are deflated on a pool of the
  port's (tpool.rs) and written in order by the calling thread, at most 4 per thread in flight; several files can share
  one pool, as collate's temporary files share htslib's. noodles-bgzf's multithreaded writer was dropped: its idle
  rayon workers spin on a channel, and at `view -@ 8` on a CRAM they burned as much CPU as the decoding.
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
- Commands set required fields as samtools does (view -c, flagstat, idxstats, index, fastq/fasta), so they decode only
  the data series (and blocks) they need and do not load a reference for them. fastq and fasta also turn off
  CRAM_OPT_DECODE_MD as bam_fastq.c does: `-T NM,MD`, `-T '*'` and `-d NM:0` see the tags stored in the file, not an NM
  and MD computed from the reference (0.2.3 and earlier wrote and matched the computed ones). They do not decode the
  position or the CIGAR, so a file whose alignments run past the reference's end still gives its reads.
- idxstats on a CRAM is samtools' slow_idxstats (the C never uses the .crai: every record is read, with required
  fields RNAME|FLAG, so BF, RI and what shares blocks with them, and RL, which brings in cram_decode_seq for mapped
  reads; `hts_set_threads` with -@). The port reads each record's tid and flag from the decoded slice
  (`read_tid_flag`) rather than building a BAM record. cram_to_bam's and bam_set1's checks still run on every record
  (on the decoding threads as `check_bam` with -@); with no name, bases or qualities required only the read group's
  index can fail them. With neither SEQ nor QUAL required the records' bases and qualities are decoded into one
  scratch area, since nothing reads them back; the writes are bounded by each read's length as before. The slice
  decoder also pushes its records instead of zeroing an array of them first, reads one-byte ITF8 values inline, and
  builds the rANS order-1 tables straight into their rows. On 10M reads with qualities of real size (83 bytes a read,
  CRAM 2.1-3.1 and the 3.1 archive profile) CPU fell from 0.53-0.62 s to 0.29-0.34 s (samtools: 0.49-0.54) without
  threads, and from 0.61-0.98 s to 0.32-0.54 s (samtools: 0.62-0.88) at `-@ 8`.
- A CRAM's references: -T/--reference/`reference=` (its .fai, built when missing as htslib does), then by @SQ M5 in
  REF_CACHE and the REF_PATH directories, then the @SQ UR file. Unlike htslib, REF_PATH URLs are skipped (never
  any network access) and REF_CACHE is never written. Whole sequences are loaded (htslib's shared-ref mode) and
  upper-cased with toupper (htslib clears bit 5 when a region spans FASTA lines: the same for letters).
- bzip2 goes through the platform libbz2 (as the oracle links it), like zlib for gzip text: no new crates.
- The .crai is gzip from the platform zlib's deflate (level 6, BGZF_BLOCK_SIZE pieces with Z_PARTIAL_FLUSH, then
  Z_FINISH), as bgzf "wg" writes it, so it is byte-identical to `samtools index`.
- CRAM written with threads is the CRAM written without them, whatever the timing. htslib's is not when a container holds
  several references (unsorted input, many short contigs): whether the next one may (cram_put_bam_seq) goes by
  fd->last_RI_count, which the encoding threads set, so by the count of a container that depends on timing, and four
  runs of `view -@ 4 -C` give four files. The port counts the references itself before it hands the container over.
- CRAM written with threads: the records are encoded on `-@` threads, and the blocks compressed on as many others, for up
  to `-@` + 2 containers at once. Which method a block gets depends on the blocks before it (cram_metrics: every so
  often a trial of all the methods on three blocks in a row), so one thread decides, in file order. It does not wait
  to learn the outcome: a settled method's compression is assumed to make the block smaller, and is checked before the
  container is written; the trials of a container are started when it arrives, guessed from the sizes of the blocks
  still ahead of it. A wrong guess is dropped and the block compressed in its turn. (Until 0.2.4 the deciding thread
  ran the trials itself, block by block, and the others were idle for most of a short file.)
- Memory of the large buffers on macOS (bigalloc.rs, the global allocator of samtools and bcftools there): blocks of
  128 KB to 16 MB, which CRAM and BGZF pass between threads, come from lists that every thread shares, and up to 32 MB
  of freed blocks wait there for the next request. macOS's malloc keeps such sizes in 4 MB regions of the thread that
  asked and does not give emptied regions back: `view -C -@4` had 93 MB allocated and 197 MB resident. The encoder also
  sizes its buffers once (Slice::reserve, the rANS output) rather than letting them grow by doubling, and the rANS
  buffer is not zeroed. Peak footprint in MB (a 127 MB BAM of 1.28M reads, no_ref, Apple M4 Pro, medians of 5; cycles
  and time within 1% of before, every file the same):

  | command | before | after | samtools 1.25 |
  |---|---|---|---|
  | `view -C` | 55 | 34 | 55 |
  | `view -C -@4`, name-sorted input | 158 | 102 | 154 |
  | `view -C -@8`, name-sorted input | 211 | 147 | 243 |
  | `sort -O cram -@4` | 597 | 514 | 604 |
  | `view -b` of a CRAM | 31 | 21 | |
  | `mpileup -B`, `coverage` | 5 | 6 | |

  The last row is the whole cost elsewhere: a megabyte where a command has little else. Linux keeps its own malloc.
- The pileup engine (vcf/plp.rs; samtools coverage and mpileup, bcftools mpileup) keeps what it asks of every read at
  every position, its place and its CIGAR state, side by side in a Vec, where htslib walks a linked list of its records.
  In an M/=/X operation before its last base an entry is filled in without resolve_cigar2. Gcycles on an M4 Pro,
  samtools / 0.2.4 / now: `coverage` 4.02 / 4.63 / 3.49 (1.28M reads), `mpileup -B -f` 1.88 / 1.66 / 1.42.
- CRAM decoding with threads is htslib's thread pool on the input. Each command gives its CRAM input threads where
  samtools does, with htslib's results-queue size: view, collate, fixmate, markdup (a pool of `-@ N`, qsize N*1.3+1),
  sort (only past `-@ 1`), fastq (qsize 2N), flagstat, idxstats and index (`hts_set_threads`, 2N); quickcheck and
  bcftools mpileup set none on their input. `cram_next_slice`'s threaded loop is ported with its rules: slices are
  read and dispatched until the input queue holds qsize jobs (the slice is then held as `job_pending`) or more than
  qsize results wait, so a few containers are in memory, as in htslib (view `-@ 8`: 366 MB peak against samtools'
  325). A worker decodes a slice and converts all its records (`bulk_cram_to_bam`) into one packed buffer, reused; the
  records come back in order. With a single worker (`-@ 1`) the worker was the bottleneck and the reading thread 11%
  busy, so there the worker only checks that every record converts (`cram_to_bam`'s and `bam_set1`'s checks, with
  their messages) and the reading thread converts each record as it reads it; a slice with a bad record still fails
  as a whole, as in htslib. The references are shared behind one mutex (htslib's `ref_lock`), and a slice lends its
  sequence to the records it decodes rather than cloning the `Arc` per record: eight threads bumping one reference
  count had made each slice cost twice as much.
- What htslib does differently with threads, the port does too: a failed slice reports "Slice decode failure"
  (without threads "Failure to decode slice"). A CRAM cut short inside the file is read as without threads, unlike
  htslib 1.25 (Deliberate differences: htslib#2238, htslib#2251, htslib#2252).
- "EOF marker is absent" comes where htslib 1.25 prints it, and only there. BAM: bam_hdr_read's bgzf_check_EOF, so a
  file that can seek (stdin redirected from one too) gets `[W::bam_hdr_read] ... probably truncated` once per header
  read, in every command (not quickcheck: hts_verbose 0); the check is a pread when the stream opens (it moves to
  noodles' thread with `-@`), printed once the BAM magic is read. A pipe cannot be checked, so bgzf_read_block reports
  `[W::bgzf_read_block] ... may be truncated` when the data ends after a block that was not empty (its ISIZE, the
  stream's last four bytes); the same for SAM/FASTQ text, faidx indexing a BGZF FASTA, and bcftools sort, index -f and
  concat. bcftools' synced reader (view, query, filter, call) checks first, as bcf_sr_add_reader does. CRAM: the
  reader's Drop is hts_close's `[W::hts_close] ... probably truncated` when the last cram_read_container met the end
  without the EOF container (eof 2), from a pipe too, and with `-@` as well: htslib 1.25 has set eof to 1 by then and
  warns only when not even the first container could be read (htslib#2251, Deliberate differences).
- Usage texts and option errors are the C's byte for byte: getopt's message as macOS libc prints it (the reference
  platform: "samtools: invalid option -- Y", "bcftools: unrecognized option `--bogus'", "option `--o' is ambiguous",
  "option `--no-PG' doesn't allow an argument", "option requires an argument -- o"; quickcheck's plain getopt
  "quickcheck: illegal option -- Y"; view's own "samtools view: invalid option -- 'o'"; on Linux glibc's, named by
  argv[0] as samtools and bcftools pass it, the command's name: "mpileup: invalid option -- 'z'", "view: option
  '--output' requires an argument", "option '--o' is ambiguous; possibilities: '--output' '--output-fmt'", and
  quickcheck's getopt permutes there), then the command's whole
  usage on the stream and with the status the C picks (stdout and 0 for flagstat, idxstats, index, merge, fixmate,
  faidx and import without arguments; quickcheck stdout and 1; view -?/--help the long help; bcftools 1, call 255,
  mpileup's "Invalid option: '?'" without a usage). With no file and stdin a terminal, view, sort, collate, fastq
  and bcftools view/query/index/sort/filter print the usage as the C does; the harness runs with stdin /dev/null.
  `samtools help CMD` and `bcftools help CMD` run CMD alone. `samtools version`/`bcftools --version` stay the port's
  own text. The usages of samtools coverage and mpileup and bcftools convert are not here.
- `--verbosity N` sets hts_verbose as sam_global_opt does, in every command whose option table has it (view, sort,
  merge, cat, faidx, flagstat, idxstats, collate, fixmate, fastq, import, markdup; not index, reheader or quickcheck,
  which refuse it like the C: index's and quickcheck's getopt never reach parse_sam_global_opt). htslib's messages go
  through `hts_err!` / `hts_warn!` / `hts_info!` (hts.rs `log_enabled`): `[E::]` at 1 and above, `[W::]` at 3 (the
  default), `[I::]` at 4, sort's "[bam_sort_core] merging" note at 2; a negative level lets everything through, as
  hts_log compares it as an (unsigned) enum. The `[I::]` lines the port's paths meet are hts_idx_check_local's "Using
  alignment file" (sam_index_load without a named index, BAM, BGZF SAM and CRAM, stdin too) and fai_load3's "Build FASTA
  index". Not a whole int: "Invalid verbosity value." and the usage (faidx: `[faidx] Invalid option "X"`).
  quickcheck sets hts_verbose 0 itself (3 from `-vvvv`). Messages samtools prints itself (perror, fprintf with a
  `[W::...]` prefix such as finish_rg_pg's) are not gated, as in the C. Left out: htslib's `[D::]`/`[T::]` debug lines
  (bgzf's inflate failures) and cram_populate_ref's `[I::]` lines, which print a pointer. bcftools takes `--verbosity`
  (view, query, filter, index, sort, call, mpileup) as apply_verbosity does: a negative or non-numeric value is an
  error, and only a level above 3 is applied, so it cannot quieten htslib; concat's `-v`/`--verbose`/`--verbosity` is
  its own verbose flag, 0 or 1 only (1, the default, prints "Checking the headers and starting positions of N files"
  and "Concatenating FILE" with the seconds each took, so its stderr is not comparable). At bcftools levels above 3, the `[I::hts_idx_check_local]` lines of the VCF/BCF
  index lookups (synced reader, index -n/-s, sort, call) are not printed yet; mpileup's BAM index lookup prints its own.
- view with a -q or -m that is no number stops with samtools' message and its exit status, 0 (`goto view_end` with ret
  still 0), and after a -c prints the count 0 as it does. Where -c and -o both come before it samtools writes the count
  to a file it has not opened and crashes; the port exits with 1 and makes no file
  ([samtools#2460](https://github.com/samtools/samtools/issues/2460)).
- An index older than its file: before htslib reads an index it was given (`idxstats -X`, `mpileup -X`) or found
  (sam_index_load, tbx_index_load2, bcf_index_load2), hts_idx_load3 warns "[W::hts_idx_load3] The index file is older
  than the data file: INDEX" when the index's st_mtime, in whole seconds, is before the file's. The port does it at the
  same loads: view, idxstats, coverage and mpileup on BAM and BGZF SAM, bcftools mpileup, view and query with `-r`,
  consensus, and index `-n`/`-s`. vcf_hdr_read's silent lookup and a CRAM's .crai have no such check, in the C or here.
  The index is the one hts_idx_check_local finds: FILE.csi, FILE with its last extension replaced by .csi, then
  FILE.bai (FILE.tbi for a VCF) and the replaced one; a BCF has only its CSI. For a VCF read with `-r`, bcftools view
  and query read the header before the index, and the C reads the index first. So if the header also gave a warning, the
  two would come out in the other order.
- The index of a BAM or a BGZF SAM is a BAI or a CSI (since 0.2.4; before, a file with only a CSI had no index for the
  port). The first four bytes tell which, not the name, and the file may be plain, gzip or BGZF, as in idx_read. A CSI
  brings its own bin size and depth, and with them positions past 2^29. An index that cannot be read gives
  "[E::hts_idx_load3] Could not load local index file 'INDEX' : REASON" and then the command's own message. REASON is
  errno: for an index cut short, where htslib leaves it as it was ("No such file or directory" on macOS), the port
  always says "Invalid argument", as for a damaged CRAM header (htslib#2240). A CSI of more than 9 levels is refused,
  since htslib's bin numbers overflow there.
- idxstats and quickcheck read stdin (`-`). idxstats finds no index for it (idx_find_and_load's error, then "reverting
  to slow method"), and reads on from where the header ended; a file is reopened (for the decoding threads), stdin
  cannot be. An unsorted BAM there ends with "failed to process" after "file is not position sorted", as
  slow_idxstats' failure does in the C. quickcheck opens each input once (textin::open_detect), so stdin's format, header and EOF block come from
  one stream: the EOF block is checked when a regular file is redirected to stdin (a pread on fd 0; for CRAM too,
  `Src::tail`), and a pipe "cannot be checked ... as it is not seekable". `-vv`/`-vvv` print quickcheck's steps
  ("verbosity set to", "checking", "opened", "is sequence data", "has N targets", the EOF verdict), as the C. An empty
  input (nothing at all, not even a BGZF EOF block) is htslib's empty format: the header read fails before any BGZF
  read, so view/flagstat/idxstats on an empty pipe no longer warn that the EOF marker is absent.
- Regions in bcftools (`-r`, `-R`, and consensus) read only the parts of the file the index names for them (since 0.2.5):
  `Loaded::chunks` takes hts_itr_query's chunks of each region on a sequence (idxload.rs, now for TBI and CSI of a VCF
  too) and joins them, as hts_itr_multi_bam does, and `Chunks::advance` walks them. Before, every sequence with a region
  was read from its first record to the last region's end. So a damaged block before the region no longer stops the
  query, as in the C. Within a chunk a VCF's lines are still parsed whole before their position is compared; the C
  looks at the position first.
- `--threads` in bcftools (since 0.2.5; before, only the reports of a damaged input followed it): view, filter, concat,
  convert, call and mpileup compress the output's BGZF blocks on that many threads (`BgzfOut`, as `-@` in samtools),
  and view, index, filter, concat, convert and call inflate the input's blocks on as many (`vcf/io.rs` `Inflater`:
  the command reads the blocks, a `Pool` inflates them, and they are taken in order). bcftools gives filter's and
  call's threads to the output only; here the input gets them too, and a cut block is still reported as bcftools
  reports it there, as without threads. Blocks, offsets and bytes are the same with any number. 1.5M records, one
  sample, Apple M4 Pro, `--threads 4`, seconds (bcftools / before / now): `view -Ob` of a BCF 0.43 / 1.83 / 0.34,
  `concat -Oz` of two .vcf.gz 1.46 / 6.06 / 0.97, `view -Oz` of a .vcf.gz 1.07 / 2.83 / 1.07. Records are still parsed
  and formatted on one thread. `sort --threads` compresses its output that way too, as the C does.
- `-W[=FMT]` (`--write-index`) in view, filter, concat, sort, call, mpileup and convert (since 0.2.5; before, sort
  ignored it and the others refused it) writes the index while the output is written, as `init_index2` and
  `bcf_idx_save` do (`vcf/csi.rs` `Writing`, `vcf/io.rs` `Writer::init_index` and `index_done`): a CSI, or a TBI of a
  VCF, beside the output or where `##idx##FILE` says. Records are pushed at their place in the uncompressed data and
  turned into file offsets when the blocks are written, so `--threads` changes nothing. The CSI of a VCF is not the
  one `bcftools index` makes: -W counts its levels from the contigs' lengths (6 when the header gives none), index
  always takes 8. Like the C's, a BCF, and any output with -W, can have only one record at POS 0 on a contig
  ("Unsorted positions .. 1 followed by 0", exit status 255), while `bcftools index` of a VCF takes them. With
  `view -H` and a compressed VCF, where bcftools 1.25 crashes or writes no index, the port writes one. `mpileup-call`
  takes -W in the call part.
- A record read from a BCF is checked as `bcf_record_check` does (`vcf/rec.rs` `Record::check`, since 0.2.5; before, only
  its contig was): tags that the header has, types a field may have, sizes inside the record. Without it a damaged BCF
  ended in a panic or went through with exit status 0. The same function repairs a negative rlen and, for files older
  than VCF 4.4, sets the phasing bit of a genotype's first allele (`update_phasing`), which a BCF written from a BCF
  shows (`view -Ob`, `convert -Ou`) and the text does not. `Known` keeps the header lookups between records. Checked with
  8,000 BCF files that had one to four bytes changed, seven commands: bcftools' exit status and messages in all, its
  output in all but 8 (query's %POS past 2^31, a fault of bcftools). It costs about 500 instructions a record: 1.5M records of one sample, Gcycles (bcftools / before / now): `view -Ou` 1.12 / 0.88 / 0.98, `query` 1.02 /
  0.99 / 1.12, `index` 0.73 / 0.52 / 0.62.
- Reading VCF text: a record is read into the buffers of the one before it (`Record::reset`), as `bcf_clear` keeps them
  and as the port did for BCF; the FORMAT columns' buffers are kept from line to line (`FmtScratch`), and lists of up to
  16 numbers need no allocation. rlen comes from the packed record, as the C's get_rlen takes it, so a record that is
  only copied is never unpacked. The header's dictionaries hash eight bytes at a time. Before, every line built a new
  record: on a single-sample VCF (1.5M records, 43 MB .vcf.gz, Apple M4 Pro, Gcycles) `view -Ou` took 6.3 against
  bcftools' 3.0, now 3.2; `index -t` 2.0 against 1.2, now 1.1. `view -s` also kept two spare INFO fields for every
  record it wrote (71 MB after 500,000 records, now 4).
- `--regions-overlap` and `--targets-overlap` (since 0.2.5 in bcftools view, query and filter, `--regions-overlap` in
  call): which records a region takes, by POS (0), by the record's length (1) or by the variant's (2). Until 0.2.4 view
  and call took the options and ignored them (regions as 1, targets as 0, the defaults), and query and filter refused
  them. `convert --gvcf2vcf` and `consensus` had them right.
- SIMD: htscodecs' NEON rANS decoders for 32 states (order 0, and order 1's vector loop at shifts 10 and 12) are
  ported through `std::arch` with the C's shuffles and its table layout (a row per context, kept per thread), and
  picked on arm64 as `rans_dec_func` picks them; like the C, the order-0 one reads zeros past a cut input. Elsewhere
  the scalar decoders run, and a test checks them against NEON on random streams (a test encoder: order 0, order 1 at
  both shifts, 0 to 1 MiB) and on every rANS Nx16 and name-tokeniser block of the corpus CRAMs. SSE4.1/AVX2 versions
  are not ported: the release is arm64 only (on x86-64 the scalar code gives the same bytes). The quality blocks of the
  10M-read CRAM decode at 1.33 GB/s against 0.81 with the scalar code.
- SAM text (seqtext.rs, used by everything that reads or writes it, minibwa's `--rs-fixmate` included): bases are
  unpacked 32 at a time through a table lookup, as htslib's nibble2base_neon does, and packed 32 at a time (a lookup in
  two 64-byte tables, seq_nt16_table for codes below 128), for which htslib has no vector code. The bases left after the
  whole blocks are done by taking a block that ends with the last one. Elsewhere than on arm64 a table of pairs gives two
  bases at a time; tests check both against the C's loops. The qualities are plain loops, which the compiler makes
  vectors of; line ends and the tabs after the longer fields are found with memchr, as in the C; numbers are written two
  digits at a time, as kputuw does. A record read from text keeps its buffer for the next line, as a bam1_t does (each
  line allocated one). Billions of cycles, medians of 5 (Apple M4 Pro; 1.28M reads of 100 to 150 bases, a 126 MB BAM or
  410 MB of SAM; the long reads are 600 of up to 500,000 bases; the same memory on one thread):

  | command | before | after | samtools 1.25 |
  |---|---|---|---|
  | view -h, BAM to SAM | 2.07 | 1.64 | 1.85 |
  | view -h, SAM to SAM | 2.55 | 1.07 | 2.07 |
  | view -u, SAM to BAM | 2.43 | 1.32 | 2.01 |
  | view -b -1, SAM to BAM | 6.63 | 5.62 | 6.42 |
  | view -c, SAM | 1.87 | 0.80 | 1.35 |
  | view -h, SAM to SAM, long reads | 1.61 | 0.43 | 0.85 |
- RNAME and RNEXT of SAM text are looked up as sam_parse1 does, in the header's hash of names, so that an @SQ line's
  alternative names (AN:) lead to it too, an SN: of the same name first. They were searched for one after another, SN:
  only: with `AN:1` on chr1 a read on `1` became unmapped. The table has a short hash function of its own (with Rust's
  default one the commands below took 2 to 6% more), and the reference of the read before is tried first. A name that
  is not there makes the read unmapped; the header never grows by it. The warning quotes it as hts_strprint does, cut
  to fit 40 bytes. The digits 0 to 3 in SEQ are A, C, G and T (seq_nt16_table; they became N). Billions of cycles,
  `view -h` of 300,000 reads of SAM, medians of 5 (Apple M4 Pro; the same memory):

  | contigs in the header | before | after | samtools 1.25 |
  |---|---|---|---|
  | 1 | 0.282 | 0.280 | 0.524 |
  | 25, reads in any order | 0.326 | 0.307 | 0.554 |
  | 3,366, reads in order of position | 4.145 | 0.300 | 0.580 |
  | 3,366, reads in any order | 4.154 | 0.312 | 0.617 |
- Single-thread work besides: the name tokeniser no longer allocates per name, MD5 has its 64 steps written out,
  `cram_to_bam` writes in place.
- The rANS Nx16 encoder's 32-state loops have NEON too (rans_enc_neon.rs), one loop for orders 0 and 1, which differ
  only in where a symbol's table entry is. The states' product with the reciprocal is taken from the upper halves of the
  64-bit products, since its shift is never below 32; the C shifts all 64 bits. Tests check it against the scalar steps,
  for streams of 0 to 200,000 bytes and for every frequency at both table sizes. 32 states are for blocks of 50,000
  bytes or more in CRAM 3.1: of a 1.28M-read BAM written with default options, 77% of the bytes this coder gets and 62%
  of its time (order 0: 53%, order 1: 9%); the rest goes to its 4-state coders, and CRAM 3.0's rANS 4x8 has 4 states as
  well (htscodecs has no NEON for those). With the counting and the tables order 0 takes 0.67 to 0.74 ns a byte against
  1.02 to 1.11 with the scalar steps, order 1 1.05 to 1.26 against 1.35 to 1.52 (made-up qualities, 40 and 4 values, in
  blocks of 500,000). In billions of cycles (Apple M4 Pro, medians of 5; the same files and memory) `view -C` of those
  reads takes 8.73 against 9.21, samtools 9.28, and `sort -O cram -@4` 10.02 against 10.47, samtools 11.41. CRAM 3.0
  gains nothing.
- CRAM 3.0's rANS 4x8 (rANS_static.c) is decoded with the C's layout and steps: per context a byte per slot and a
  (start, freq) per symbol (the port had a 6-byte slot per entry, 24 KB a context against 4 KB, behind a
  map-then-Vec lookup and a byte loop for the renormalisation), the tables kept per thread with the rows the last
  block wrote cleared, the renormalisation at most two bytes per state, unchecked while 8 input bytes remain, as
  RansDecRenorm2/RansDecRenormSafe, and the C's quirks kept (the 4095-total fill goes to the unmapped context's
  row, the first step reads start and frequency from row 0, the order-0 tail is each state's next symbol with no
  step). The decoder's searches for a stop byte, a NUL or an N in the reference go through libc's memchr
  (`seqtext::find_byte`), as htslib's do; an iterator's `position` went byte by byte.
  `view -u -T ref.fa x.cram chr2 | flagstat -` on the 10M-read corpus as CRAM 3.1 and 3.0 (chr2: 2.65M reads; Apple
  M-series, shared machine at load 16-20, C, the port before and after interleaved, medians of 5; pipe wall s / view
  CPU s / view peak RSS MB). The time is view's: flagstat runs on another core (on a 6M-read uncompressed BAM from a
  pipe 0.46 s CPU against 0.35, its reads and copies through noodles' reader). Before, a 3.0 CRAM's view spent half
  as much again as the C in the rANS 4x8 order-1 decoder (1487 samples against 1024).

  | input | samtools 1.25 | port before | port |
  |---|---|---|---|
  | 3.1, no -@ | 1.75 / 1.58 / 33 | 1.75 / 1.58 / 66 | 1.70 / 1.47 / 67 |
  | 3.1, -@ 4 | 0.43 / 1.75 / 182 | 0.38 / 1.80 / 167 | 0.35 / 1.69 / 171 |
  | 3.0, no -@ | 1.72 / 1.65 / 25 | 2.04 / 1.87 / 67 | 1.82 / 1.64 / 66 |
  | 3.0, -@ 4 | 0.48 / 1.96 / 177 | 0.45 / 2.09 / 154 | 0.39 / 1.85 / 163 |

  The RSS left over without -@ is the whole chr2 (40 MB) the port loads where htslib loads each slice's span.
- CRAM 1.x and 4.0 and LZMA blocks are refused (the oracle is built without lzma too).
- Speed on a 10M-read CRAM 3.1 (155 MB, 151 bp pairs, 50 Mb chr1; Apple M4 Pro, macOS, the C and the port run
  alternately, medians of 3; wall s / CPU s / peak RSS MB):

  | run | samtools 1.25 | port | port before (0.1.2) |
  |---|---|---|---|
  | `view -u` | 4.87 / 4.85 / 28 | 5.48 / 5.46 / 168 | 7.03 / 7.01 / 185 |
  | `view -u -@ 1` | 4.96 / 5.70 / 152 | 4.42 / 5.80 / 153 | 7.00 / 7.31 / 183 |
  | `view -u -@ 8` | 1.03 / 6.49 / 325 | 0.82 / 6.51 / 366 | 6.89 / 8.01 / 191 |
  | `collate -@ 8 -u -O --reference` \| `fastq -n -F 0x900 -c 6 -1 -2 -0 -s` | 68.7 / 87.5 / 567 | 58.4 / 79.4 / 407 | 74.1 / 79.7 / 256 |

  Without `-@` htslib loads only the slice's part of a reference (hence its 28 MB), the port the whole sequence; with
  threads both load whole sequences. The pipeline's time is fastq's gzip at level 6 (one thread in both) once collate's
  first pass is done. On mp_synth_M.v31.cram (207k reads, medians of 5) `bcftools mpileup -f` takes 1.31 s against
  1.39.
- CRAM input: view, index, idxstats, flagstat, quickcheck, sort, collate, fastq/fasta, fixmate, markdup, cat (since
  0.2.0), merge and bcftools mpileup/mpileup-call; reheader still takes BAM only.
- merge on CRAM (any mix of CRAM, BAM and SAM inputs, `--reference` for all of them and for a CRAM output): each CRAM is
  decoded on the merging thread, as in samtools, which gives merge's inputs no threads; `-@` is the output's. As
  bam_merge_core2 does with CRAM_OPT_SHARED_REF, the CRAM inputs whose @SQ lines give the same targets as the first
  input's share one set of reference sequences (`Refs::sharing`: the sequences are shared, the M5 and UR they are looked
  up by are each file's own), so a contig is in memory once and not once per input; and a CRAM output is encoded against
  that set if every input has those targets, even where `--output-fmt-option reference=` names another file (an @SQ M5
  that does not match it then fails the output). The CRAM written without `-@` has samtools' bytes. With `-@` samtools'
  own bytes vary from run to run and it sometimes fails with "Reference id N is outside the header range"; the port
  writes what it writes without threads. When a CRAM output cannot be written, samtools' message ends in whatever errno
  was left (`: No such file or directory` for an M5 mismatch), the port's has no such ending.
- SAM input (plain, gzip, BGZF) everywhere samtools reads it: view (regions too, from a .bai on BGZF SAM), index
  (BAI on BGZF SAM; offsets into the compressed text), idxstats, flagstat, quickcheck (FASTQ/FASTA count as sequence
  data with no targets, as in htslib), sort, merge, bcftools mpileup, and collate/fixmate/fastq/markdup as before. One
  reader (samin::SamIn) for all, detected from the content as hts_open does (textin::open_detect). Its htslib details:
  the header is read by peeking at the next line's first byte (sam_hdr_build_from_sam_file), so the first record is
  read normally, except in a file without a header, where it is parsed without the "Parse error at line" warning;
  BGZF SAM is read through hts::Bgzf (getline, peek, tell, seek), plain and gzip through textin::Lines. `-@` on a
  SAM input only decompresses BGZF on threads: the text is parsed line by line as without threads, not by htslib's
  multithreaded SAM reader (Deliberate differences from samtools 1.25). htslib's index of BGZF SAM with `-@` has
  random offsets (the threaded reader runs ahead of bgzf_tell); the port's is the single-threaded one.
- sort writes SAM (`-O sam`, `-o x.sam`) and BGZF SAM (`-O sam.gz`, `-o x.sam.gz`): the header and a flush, then each
  record a unit (sam_write1's bgzf_flush_try); other `-O` formats htslib knows exit 1 "not supported", unknown ones
  give the usage. It prints `[bam_sort_core] merging from N files and M in-memory blocks...` when the output is
  merged (temporary files, or more than one in-memory block: `-@`).
- Not supported: CRAM output, plain gzip or uncompressed BAM input, `--write-index`, sort by tag,
  minhash or template-coordinate, merge `-R/-L/-b/-h/-r`, reheader `-c`, faidx `-o` with regions
  and FASTQ mode, bcftools concat `-a` (the synced reader's merge; the checks before it are made), and the view filters outside the contract (`-r/-R`, `-d/-D`, `-s`, `-P`, `-p`, `-U`,
  `-X`); they exit 1 with a message.
- `view -M` (since 0.2.0) does not port the multi-region iterator's chunk bookkeeping: it reads the index chunks of
  every interval sorted by offset, only forwards, and keeps a read that overlaps an interval of its reference (the
  lists sorted and merged, so the first interval ending after the read's start is the only candidate). In a sorted,
  indexed file that is the C's set of reads in the C's order: every read overlapping an interval lies in that
  interval's chunks, and the C's skipping of chunks for intervals already passed only saves reading. On CRAM each
  reference's intervals are read as one range, from the first start to the last end, with the same test.

### bcftools sort

- Equal positions are ordered two ways in vcfsort.c: by strcmp of the alleles within a block of `-m` bytes, by
  strcasecmp between blocks (`a` against `G`). So the order depends on which records share a block, and the port ends
  its blocks at the same records: it counts the bytes the C's packed records take, 90% of `-m` and the record that did
  not fit included, and merges its temporary files when the C does (32 of a layer into one of the next). Its own
  records are smaller, so a block takes less memory than the C's.
- The C writes every block to a temporary file, the last one too. The port merges the last block from memory; input
  that fits in `-m` makes no temporary file. The messages are still the C's (`Merging 1 temporary files`).
- Temporary files are BGZF at level 1, as the C's. Uncompressed they made a sort that spills cost 12% to 27% fewer
  cycles, but took the disk the C's compression saves.
- Each temporary file loses its name as soon as it is open, and the directory (`-T`, else `$TMPDIR` or `/tmp`, as the
  C makes it) is on the disk only while a file is made in it. So a sort stopped by a signal or a closed pipe leaves
  nothing; the C leaves the directory with its files. `ls` does not show the files while the sort runs, either.
- 1.5M records of one sample, Apple M4 Pro, medians of 5, the output the same every time (before: every record was kept
  unpacked, and `-m` and `-T` were ignored):

  | input, `-m` | before | after | bcftools 1.25 |
  |---|---|---|---|
  | VCF.gz in order, 768M | 11.5 Gcycles, 2012 MB | 7.9, 121 MB | 8.0, 142 MB |
  | VCF.gz in order, 50M | 10.6, 2012 MB | 9.2, 44 MB | 8.0, 52 MB |
  | VCF.gz in order, 2M | 11.2, 2012 MB | 11.8, 12 MB | 10.6, 11 MB |
  | BCF shuffled, 768M | 13.3, 2017 MB | 3.2, 120 MB | 6.6, 142 MB |
  | BCF shuffled, 50M | 12.9, 2017 MB | 4.1, 43 MB | 6.8, 52 MB |

  A small `-m` on a VCF in order is where the C stays cheaper: the port spends more on writing and reading the
  temporary files.

### bcftools query

- `-f` is parsed and printed as convert.c does it, messages included. A newline is added at the end when the format
  has none anywhere, unless `-N` is given; before, the port never added one and did not know `-N`. `-u` prints "." for
  undefined tags. `-s` and `-S` keep only those samples in the header and while reading (bcf_hdr_set_samples) and
  print them in the order of the list, a name given twice twice.
- Refused as "not supported by this port": in the format the functions of `-i`/`-e` (`%MAX(AD)`, `%SMPL_MAX(AD)`,
  `%N_PASS(...)` and so on), `%VKX`, `%_GT_TO_PROB3`, `%_PL_TO_PROB3`, `%_GP_TO_PROB3`, `%_GT_TO_HAP`, `%_GT_TO_HAP2`;
  and several files at once, which the C pairs by position and allele (the port used to read the first and ignore the
  others). `-v LIST`, one file after the other, works.
- Three odd inputs have a plain answer in the port: `%RSX` of an ID shorter than two characters is 00000000 (the C
  prints what an earlier, longer ID has left behind), `%TBCSQ` skips a consequence the
  record does not have, and a backslash at the very end of the format is dropped.
- `-s` or `-S` with `--force-samples` when none of the names is in the header but one is up to its first space: the C
  prints "." for that sample, the port no sample.
- A failing write gives the C's message and status 255: "[query_vcf] Error: cannot write to ..." when it fails on the
  way, "[main_vcfquery] Error: close failed .. ..." when all of it fits stdio's buffer and only the last flush fails.
- `-i`/`-e` in all commands: GT="mis" takes a genotype with one missing allele too, the classes rr, ra, aa, aA, r and
  a are known, && and || keep the samples the C keeps, numbers are compared as floats, a string that is not there
  differs from every value, and a name that is both INFO and FORMAT is an error. TAG[n] of a FORMAT tag (sample n in
  the C) is refused; it was read as the tag of all samples.

### bcftools consensus

- Every option of consensus.c is ported (`-c`, `-a`, `-e`/`-i`, `-f`, `-H` in all its forms, `-I`, `--mark-del`,
  `--mark-ins`, `--mark-snv`, `-m` and `--mask-with`, `-M`, `-o`, `-p`, `--regions-overlap`, `-s`, `-S`, `-v`); none
  is refused. `-i`/`-e` take filter.rs's expressions, the subset view and filter take, with its messages.
- The FASTA is read a line at a time as bgzf_getline reads it (plain, gzip or BGZF, a file or `-`; with no `-f` and
  stdin not a terminal, stdin), and every line goes through consensus.c's own buffer, its flushes (60 bases a line, only
  up to the last frozen position until the sequence ends) and its frozen position, so the output, where it stops on an
  error and what it has written by then are the C's. Every sequence of the reference is written, the ones without
  records too, under its whole header line (and `-p`); a header `>chr:from-to` (samtools faidx) makes the region the
  one VCF query.
- The buffer is kept as the C's kstring keeps it: a deletion, a flush or an insertion moves bases and leaves the old
  ones past the end, and "The fasta sequence does not match the REF allele" prints the buffer as a C string, up to the
  first NUL, so those old bases show (`REF .fa : [A]...TCG`). Bytes the C never wrote (memory realloc gave it) read here
  as NUL; there the C prints whatever the allocator left, so after an insertion in the same line the C's message can
  end in other bytes.
- The VCF is opened as bcf_sr_add_reader opens it with require_index: the open error, then the missing EOF block's
  warning, then for VCF "not compressed with bgzip" and the tabix/CSI index (looked up before the header is read), for
  BCF the header and then the CSI; `-v 4` prints hts_idx_check_local's lines at each lookup, as htslib does (twice for
  VCF: tbx_index_load2 and vcf_hdr_read). Each FASTA sequence sets its region (bcf_sr_set_regions after the reader);
  the records come from the sequence's first chunk of the index read on to the sequence's end or the region's, which
  on a sorted file are the records htslib's iterator gives, filtered by `--regions-overlap` as the synced reader
  filters them, and handed on a position at a time, so a VCF that cannot be read or parsed stops where the C stops
  (`Error: VCF parse error`, `Error: no BGZF EOF marker; file may be truncated` once the records end).
- htslib keeps a record's variant types in its bcf1_t (d.var, var_type) and works them out once per record read
  into the object; consensus.c reads them after it may have rewritten the alleles (IUPAC codes), and a TYPE expression
  in `-i`/`-e` works them out before that, so the C then uses the types of the alleles as read. For a symbolic ALT or a
  breakend bcf_set_variant_type sets no length and the object keeps the one an earlier record left there, which decides
  whether an `<INS...>` on the last base of the variant before it is skipped as an overlap or refused. The port keeps
  the same state in objects (`Obj`) that move as the C's pointers move: the synced reader's buffer (8 more at a time,
  bcf_sr_sort_next's rotation for one reader, a record read into the slot after the buffered ones) and consensus.c's
  ring of 100 (`unread_vcf_line` swaps the record's object with the ring's next one, made on first use).
- Where the C reads memory it never set the port picks: a length in an object the C has just allocated (malloc's
  bytes) is 0 here; a sample named twice in `-s` makes smpl_ilist_init count it twice and read past its list (the port
  counts it twice for the Note line and uses the samples found); a BED line with two columns makes regidx_parse_bed
  read past the string (a parse error here). A FASTA line with a NUL is cut there (kputs) but counts whole, as in the
  C.

### minibwa (slice 7)

- A third binary, `minibwa` (src/minibwa/main.rs), with its own module tree. It shares with samtools only what its BAM
  output needs (bam.rs, hrecs.rs, htslog.rs, samparse.rs, fixmate_core.rs, out.rs, tpool.rs, index.rs, khash.rs,
  getopt.rs, numfmt.rs, conc.rs, through `#[path]`); its own index module is `mbindex`, as `index` is samtools' BAI.
  It is minibwa r429 (lh3/minibwa 18bd00a), the build GenACGT ships (`make omp=0`, mimalloc, so no kalloc). `minibwa
  version` and `map --version` print `0.7-r429-dirty (samtools-rs <version>)` and a line `Extensions: rs-fixmate
  rs-output-fmt`; @PG VN stays `0.7-r429-dirty`.
- `--rs-output-fmt bam` / `--rs-fixmate` (bamout.rs, bamrec.rs; GenACGT's three-program aligning step in one): the
  C's `mb_fmt_sam` is `fmt_rec` over a field writer, `SamLine` printing r429's line as before (the SAM is unchanged and
  as fast, measured) and `BamRecs` making the BAM record sam_parse1 would make of that line, on the mapping threads,
  without the text. The writer thread runs fixmate_core's sanitizer and `Mating` on them in order (a template can
  span two chunks: a name equal to the one before joins its template, as in fixmate's loop) and out.rs compresses on
  two threads. With -t 1 or 2 or `--fmt-chunk=0` the SAM text is made as before and parsed by samparse.rs on the
  writer. Writing BAM here, rather than reading SAM in samtools, was chosen because the chain's cost sat in the SAM
  text and in `view -b -1`'s single thread; measured, the CPU gain is about 1% and the wall gain 1.5-5% (docs/GENACGT.md).
- Floating point is the C's bit for bit: Apple clang fused some multiply-adds into FMAs on arm64 (in mb_log2, the
  chaining gap cost, `mb_opt_adap`, the mapping qualities, the pair score, the insert-size statistics, the long-read
  DP rescoring; found in the oracle's disassembly), and the aarch64 build of the port fuses exactly those (`fmadd`,
  `fmsub` in util.rs). The C built for x86-64 (`-msse4.2`) fuses none, and neither does the port there. log, exp, pow,
  erfc are libm's, as in the C.
- ksw2's kernels are written once against a 128-bit vector trait (simd.rs) with the SSE intrinsics' semantics: NEON on
  aarch64 (as s2n-lite.h maps them), SSE4.1 on x86-64 after runtime detection, and a scalar version of the same lanes
  as the fallback. They compute every 16-byte block the C computes, those outside the band included (their values feed
  the band's edges), on the C's buffer layout. A test checks the scalar lanes against NEON on random alignments; the
  x86-64 code type-checks (no x86-64 Mac at hand to run it).
- `map` carries six changes of gecube/minibwa `apple-speed` (on r429 18bd00a), each of which leaves the SAM byte for
  byte as r429's: the SA rows of a whole sub-batch looked up in one `sa_batch` call (03ac5f6); rank by popcount over
  a half block, NEON `cnt` on aarch64, instead of the byte table (d3809d0; a test checks it against counting); a
  size-1 interval extended forward by reading the reference text after an SA walk instead of a rank per base
  (09857f7, the idea of the rejected lh3/minibwa#79); that SA value reused for its anchors (5f9eaa5, `SA_KNOWN`);
  11-mers instead of 10-mers in the interval cache (7a68968, 96 MB more); and the M runs of `update_extra` scored in
  integers, eight matching bases at once (9a9d154). Each was checked against r429's SAM (minus @PG) on 1M pairs of
  the 150 Mb perf genome at `-t` 1, 4 and 12, 2M pairs without `-K`, the corpus mb inputs at `-t` 1, 4 and 12, and
  hts-conformance slice 7.
- Four changes of the port's own after a profile on GRCh38 (busy CPU: `extd2` 32%, mate rescue's `ll_u8_core` 17%, the
  FM-index search and SA lookups 24%, the radix sorts 6%), each leaving the SAM byte for byte: the exact maximum of each
  anti-diagonal in `extz2`/`extd2` (a third of `extd2`'s time on reads' small DPs) taken 16 cells a load on NEON, in
  four accumulators per lane merged to the position the C's one stops at (`V::exact_max`; the scalar lanes keep the
  C's loop, which `scalar_matches_neon` checks NEON against, and 300,000 real `extd2` calls from GRCh38 give the same
  results: the ignored test `extd2_corpus_bench`); the radix sort skipping the levels whose digit every key shares,
  which move nothing (a test checks the C's order, equal keys included); the reference unpacked a 2-bit word at a time
  with NEON table lookups; and `ungap`'s k-mer table (32 kB at k = 7) kept per thread and cleared entry by entry
  instead of allocated and zeroed per rescue window (a test checks it against fresh tables). Checked on 9.5M HG002
  pairs on the GRCh38 and T2T-CHM13 indexes and hts-conformance slice 7.
- The SMEM search (`mb_bwt_smem_batch`), the batched suffix-array lookup and the FM-index rank keep the C's prefetches
  (`prfm` on aarch64, `_mm_prefetch` on x86-64). The radix sorts are ksort.h's (they are not stable, and equal keys
  end in their order), but for the skipped levels above.
- Threads: with `-t` 2 or more each read file is decompressed on a thread of its own, which makes the gzread calls
  the C's kstream makes, in the same sizes (16 kB) and order, so zlib returns the same bytes and stops at the same
  place on a damaged stream, and parsed (kseq_read, kseq2bseq) on another, ahead of the batches; kseq2bseq's warning
  is printed when the batch takes the record, where the C prints it. A batch thread cuts the batches from those
  records exactly as the C (`-K`; insert sizes are estimated per batch), the mapping runs on `-t` threads over the
  C's sub-batches, then over the pairs, then formats the SAM in chunks of 1024 fragments (freeing each chunk's reads
  and hits), and a writer thread writes the chunks in order; up to three batches are in flight, as in kt_pipeline.
  `-t 1` reads, maps, formats and writes in turn on one thread, as the C does. Within a batch the threads only change
  who maps which read, not any read's result, so the output is the same for every `-t` (the @PG CL aside). Scratch
  buffers (DP matrices, anchors, chains, the sub-batch's SA rows) are kept per thread across reads. The system
  allocator is used: in a `sample` profile of `map -t 8` on a 200 Mb genome, malloc and free took about 1% of the
  samples, too little to pay for a new crate (mimalloc).
- Memory settings (opt.rs `MemOpt`; port-only `map` options, matched only when spelled out so that the C's
  abbreviations such as `--k` for `--kalloc` keep their meaning, and listed after the C's usage text): `--kcache`
  (k-mer interval cache length, 0 to 12; 4^k intervals of 32 bytes: 10 is r429's 32 MB, 11 apple-speed's 128 MB, 12
  512 MB; independent of the genome's size), `--inflight` (batches in memory, 1 to 3; the C has 3 from `-t 3` on),
  `--fmt-chunk` (fragments per SAM chunk formatted on the mapping threads and streamed to the writer, which puts
  them back in order; before formatting a batch the mapping waits until the writer is done with the one before, so
  about a batch of SAM at most waits for a slow output; 0 formats on the writer as the C), `--read-ahead` (bytes per
  read file decompressed and parsed ahead on two threads of its own; 0 reads on the batch thread as the C) and
  `--out-buf` (bytes the formatting writer gathers per write). `--mem=0..3` sets them all (default 2), `--profile
  small|medium|large|max|auto` picks them for a class of Mac from one table (opt.rs `PROFILES`; auto reads
  hw.memsize and hw.perflevel0.physicalcpu, and names its pick on stderr only above the default verbosity); an
  option given overrides `--mem`, which overrides `--profile`. Every setting gives r429's SAM: checked at each level
  and at extreme values (`--kcache=0/9/12`, `--fmt-chunk=1/7`, `--read-ahead=1/100k/64m`, `--inflight=1/2`,
  `--out-buf=1`) on the perf and corpus inputs. `scripts/minibwa-tune.zsh` runs a grid of them, checks that the SAM
  never changes and suggests `PROFILES` lines.
- Buffers that pass between threads (SAM chunks, decompressed chunks, record batches, a batch's read and hit
  arrays) are handed back and reused rather than freed: macOS's malloc kept freed large blocks resident ("Malloc
  Large (empty)" in vmmap, 0.3 to 0.7 GB in a run on the perf genome).
- `--mmap[=lite]` maps the index as r429 does (words.rs; `mb_bwt_load_mmap`, `l2b_load_mmap`): the BWT, the sampled
  suffix array and the packed reference stay in the files, in pages that the page cache shares between processes and
  that the system can drop and read again. Off by default, since mapping from it takes more CPU, in the C too. On the
  chr20 index (400,000 pairs, `-t 4`, Apple M4 Pro, medians of 5, the SAM the same): 69.1 Gcycles and a footprint of
  880 MB without it, 74.7 and 780 with it (the C: 93.1 and 1036, 109.6 and 897). The suffix array is the file's 8
  bytes per value there, not the packed 5, so with every page touched the resident size is larger than without
  `--mmap`; what goes down is the memory that belongs to the process. Linux reads the files in at the start
  (MAP_POPULATE) unless `=lite`; macOS has no such flag and reads pages as they are used, with either. A file shorter
  than its header says, or an .l2b longer than that, is refused as a missing one, as in the C.
- Not the C's at `-t` 2 and more, before and after the changes above (found while checking them): kt_pipeline's
  workers (two at `-t 2`, three beyond) each call the read step again after one of them got no batch, so the C reads
  past the end once per worker. On well-formed input that reads nothing; on a FASTQ record that fails to parse, or
  paired files of different lengths, the C prints the warning again and, after a bad record, maps the records that
  follow it as one more batch. The port stops at the first empty read step, as the C does at `-t 1`.
- `index`, default: libsais ported (Apache-2.0, bundled with minibwa; its notice is in THIRD_PARTY_NOTICES.md), one
  thread, the 32-bit index while the doubled genome fits as in the C and 64-bit past it. An SA-IS written for the port
  first was correct but 2.3 times slower than libsais.
- `index -l`: bwtgen.c is GPL-2 and is not ported. bwtlow.rs builds the same BWT in blocks from the text's end: each
  block's suffixes are ranked among the indexed part's by backward search, sorted among themselves by suffix-sorting
  one string (W[m] = 3*X[m] + 2*[X[m..]U > U] + 1, then 3*U[0] + 2: the flag decides ties past the block end, and the
  terminator falls between the flags), and merged into the BWT. Blocks are `-b` long but at least 1/64 of the text, so
  the merges stay few; two BWT buffers are reused. The sampled suffix array then comes from LF walks started at the
  rows of the block starts (tracked through the merges), interleaved and on `-t` threads (default 4); the C walks once
  over the whole text. Peak memory is the C's -l's order (the BWT twice at the last merge, or the BWT and the samples).
- The C's bwtgen fails on tiny texts, after writing its input .pac as the .l2b: on an empty genome it divides by zero
  (SIGFPE on x86-64, which traps the division; on arm64, which does not, a SIGSEGV further on), on one of 9 bases a
  SIGSEGV, exit 1 when the first block (`-b` as an unsigned int, capped by the text length; 0 for no cap)
  is under 16 bases. The port does the same. It does not mirror bwtgen's other crashes on tiny inputs with tiny `-b`
  (for example `-b 16` on 17 or 25 bases): there it writes the right index.
- Refused (`minibwa map: option not supported by this port`, exit 1): `--meth`, `-f` (PAF), `--chain-only`; `index
  --meth`; the subcommands `mem`, `fa2bit`, `genraw`, `raw2bwt`, `genbwt`, `gensa`, `getref`, `bench`, `fastmap`.
  Ported though GenACGT does not use them: `-x` presets, `--hic`, `-5`, `-P`, `-u`, `-y`, `-b cs|ds|MD`, `--eqx`,
  `--outn`, `--outs`, `--xa`, `-I`, `-O`, `-E`, `-k`, `-c`, `-g`, `-w`, `-W`, `-l`, `-m`, `-p`, `-N`, `-A`, `-B`, `-U`,
  `-s`, `--rescue`, `--pe`, `--long`, `--adap`, `-o`, `--mmap[=lite]`;
  `--kalloc` without `=yes|no` crashes as in the C; the `--dbg-*` options are accepted and print nothing.
- Error paths as the C's: a missing index aborts (SIGABRT) after "[E::main_map] failed to load the index. ABORT!"; a
  bad `-R` exits 1 before any output; an unreadable read file leaves the header and exits 0; three consecutive reads
  of one name abort.
- Where the C is undefined the port picks: a gzip stream that gzread reports corrupt ends the input there (the C goes on
  with a negative buffer end); a read byte >= 128 is copied as is when reverse-complemented (the C reads before
  kom_comp_table).
- Speed (Apple M4 Pro, macOS, the C oracle and the port run alternately, medians; wall s / CPU s / peak RSS MB):

  | run | C minibwa | port |
  |---|---|---|
  | `index`, 200 Mb synthetic genome (3 runs) | 11.85 / 11.49 / 2290 | 11.20 / 10.97 / 2292 |
  | `index -l`, same genome (2 runs) | 116.3 / 115.6 / 560 | 99.8 / 103.1 / 518 |
  | `map -t 1 -Y -R`, corpus pe150 (100k pairs, 2.4 Mb genome; 5 runs) | 1.47 / 1.46 / 175 | 1.42 / 1.41 / 188 |
  | `map -t 8 -Y -R`, corpus pe150 (5 runs) | 0.35 / 1.49 / 182 | 0.34 / 1.50 / 191 |
  | `map -t 8 -Y -R`, 1M pairs of 150 bp on the 200 Mb genome (5 runs) | 4.39 / 30.64 / 1666 | 4.22 / 29.72 / 1516 |
  | `map -t 1 -Y -R`, same reads (3 runs) | 29.86 / 29.76 / 1086 | 29.39 / 29.29 / 1073 |

  Those were r429 against the port of r429. After the six apple-speed changes, the input threads and the formatting
  on the mapping threads (`map -t N -Y -K 50m -R`, the hts-conformance perf genome of 150 Mb indexed by C r429; 1M
  and all 5M pairs of 150 bp; the four programs run in turn, rotating, medians of 5; the Mac was shared, load 5 to
  40; wall s / CPU s / peak RSS MB). "port before" is 3579061, "port after" the default settings before the memory
  work below:

  | run | C r429 | C apple-speed | port before | port after |
  |---|---|---|---|---|
  | 1M, `-t 1` | 14.23 / 14.20 / 583 | 6.43 / 6.08 / 672 | 13.74 / 13.67 / 677 | 5.69 / 5.61 / 774 |
  | 1M, `-t 8` | 2.11 / 15.27 / 882 | 1.68 / 7.11 / 791 | 2.31 / 15.65 / 872 | 1.22 / 8.22 / 1147 |
  | 1M, `-t 12` | 2.14 / 16.25 / 761 | 1.74 / 7.38 / 789 | 2.26 / 15.89 / 840 | 1.20 / 8.45 / 1157 |
  | 5M, `-t 1` | 72.43 / 71.57 / 575 | 29.64 / 29.10 / 671 | 69.30 / 68.10 / 835 | 28.17 / 26.68 / 1297 |
  | 5M, `-t 8` | 9.71 / 78.24 / 920 | 5.77 / 33.94 / 830 | 9.03 / 74.14 / 1511 | 5.08 / 38.67 / 1858 |
  | 5M, `-t 12` | 9.78 / 81.75 / 824 | 6.46 / 35.12 / 825 | 11.97 / 79.88 / 1161 | 4.88 / 41.23 / 1635 |

  The C apple-speed build is bound at `-t 8` and 12 by its one reader (gzip and parsing of both files) and its one
  writer; the port's CPU at `-t 8`/12 is a little above its `-t 1` CPU only because more cores run at once (E cores,
  clocks): the work is the same. Then the memory: the .l2b read without a copy of the file and the packed SA
  (163e433, cherry-picked), the buffers handed back instead of freed, and the `--mem` levels (same runs, load 14 to
  52; C r429 alongside):

  | run | C r429 | `--mem=0` | `--mem=1` | `--mem=2` (default) | `--mem=3` |
  |---|---|---|---|---|---|
  | 1M, `-t 1` | 15.74 / 15.29 / 572 | 6.55 / 6.17 / 515 | 6.50 / 6.21 / 516 | 6.30 / 6.04 / 611 | 6.17 / 5.98 / 611 |
  | 1M, `-t 8` | 2.86 / 16.59 / 862 | 2.03 / 7.27 / 660 | 1.36 / 7.41 / 847 | 1.33 / 7.38 / 899 | 1.52 / 7.54 / 945 |
  | 1M, `-t 12` | 2.57 / 16.22 / 785 | 1.80 / 7.52 / 601 | 1.28 / 7.69 / 765 | 1.27 / 7.62 / 928 | 1.34 / 7.78 / 989 |
  | 5M, `-t 1` | 86.60 / 80.77 / 570 | 32.16 / 29.63 / 515 | 30.14 / 29.14 / 517 | 28.61 / 27.84 / 613 | 34.21 / 29.46 / 613 |
  | 5M, `-t 8` | 10.78 / 80.80 / 906 | 7.84 / 34.72 / 703 | 7.36 / 36.11 / 920 | 5.59 / 35.06 / 956 | 5.29 / 34.89 / 1018 |
  | 5M, `-t 12` | 10.25 / 81.86 / 853 | 8.24 / 36.11 / 669 | 5.77 / 37.59 / 900 | 4.92 / 36.13 / 1032 | 4.52 / 35.88 / 1128 |

  `--mem=0` maps in less memory than C r429 at every `-t` and still at about half its CPU. With `--read-ahead` the
  batch thread keeps up, so all of the in-flight batches are whole at once: most of what `--mem=1` and up hold over
  `--mem=0` is that, not the read-ahead buffers themselves. One setting at a time around the default (5M pairs,
  3 runs, load 31 to 42; wall / CPU / RSS) is in docs/GENACGT.md. On a real index what scales with the genome is the
  BWT, the packed SA and the .l2b (the C's sizes, the SA at 5 bytes per value instead of 8 for GRCh38: about 1.2 GB
  under the C there); the k-mer cache does not (32/128/512 MB for `--kcache` 10/11/12); the batches, the read-ahead
  and the SAM chunks scale with `-K` and the read length, and the per-thread scratch with `-t` (a few MB each).
- hts_hopen's refusals are printed where the input is opened (`view::open_bam_or_cram`, `AlnIn::open_ref`, index,
  quickcheck): an uncompressed input that is neither a known format nor text (hts_detect_format2's unknown_format,
  e.g. "CRAM" with a version byte of 0) fails with EFTYPE, "Exec format error" (ENOEXEC: htslib's fallback, as it is
  built on Linux and macOS); uncompressed text of no known format is text_format, whose header read fails without a
  BGZF error. `samtools index -` reads a CRAM from stdin as samtools does (the `-.crai` it writes is identical), and
  since 0.2.5 a BAM or BGZF SAM (`-.bai`, `-.csi`).
  collate, fastq, markdup and fixmate report the errno the open returned; samtools mpileup prints hts_open_format's
  line itself only for an I/O error (the open printed it otherwise). fastq's "Error writing to FASTx files." after a
  CRAM read error gives ERANGE, as samtools does with a CRAM input, or the error of syncing stdout when it was
  open and cannot be synced (a pipe; /dev/null on Linux): EINVAL left by print_error's hts_flush.
