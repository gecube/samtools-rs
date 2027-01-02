"""Writes THIRD_PARTY_NOTICES.md (the notices of the C files the port derives from) and THIRD_PARTY_LICENSES.txt (the
licences of the Rust crates compiled into the binary, and of libdeflate inside libdeflate-sys).

Usage: python3 -I scripts/notices.py ORACLE_SRC   (the folder holding htslib-1.25 with its htscodecs, samtools-1.25,
       bcftools-1.25, minibwa's tree,
       e.g. ../hts-conformance/oracle/src); run from the repository root after `cargo build`.
"""
import json
import os
import re
import subprocess
import sys

PORTED = {
    "htslib 1.25": ("htslib-1.25", [
        "sam.c", "hts.c", "bgzf.c", "hfile.c", "faidx.c", "header.c", "hts_expr.c", "textutils.c", "kstring.c",
        "htslib/kstring.h", "sam_internal.h", "simd.c",
        "htslib/khash.h", "htslib/ksort.h", "vcf.c", "vcfutils.c", "tbx.c", "synced_bcf_reader.c", "bcf_sr_sort.c", "regidx.c",
        "realn.c", "probaln.c", "errmod.c", "kfunc.c", "cram/cram_io.c", "cram/cram_decode.c", "cram/cram_codecs.c",
        "cram/cram_index.c", "cram/open_trace_file.c"]),
    "htscodecs (bundled with htslib 1.25)": ("htslib-1.25/htscodecs/htscodecs", [
        "rANS_static.c", "rANS_static4x16pr.c", "rANS_static32x16pr.c", "rANS_static32x16pr_neon.c",
        "rANS_static16_int.h", "rANS_word.h", "rANS_byte.h", "arith_dynamic.c", "c_simple_model.h", "c_range_coder.h",
        "fqzcomp_qual.c", "tokenise_name3.c", "pack.c", "rle.c", "varint.h", "utils.h"]),
    "samtools 1.25": ("samtools-1.25", [
        "sam_view.c", "bam_sort.c", "bam_cat.c", "bam_reheader.c", "bam_stat.c", "bam_index.c", "bam_quickcheck.c",
        "faidx.c", "sam_utils.c", "sam_opts.c", "bamshuf.c", "bam_mate.c", "bam_markdup.c", "tmp_file.c",
        "lz4/lz4.c", "bam_fastq.c", "bam_import.c"]),
    "bcftools 1.25": ("bcftools-1.25", [
        "vcfview.c", "vcfquery.c", "convert.c", "vcfindex.c", "vcfsort.c", "vcfconcat.c", "vcffilter.c", "filter.c",
        "version.c", "mpileup.c", "bam2bcf.c", "bam2bcf.h", "bam2bcf_indel.c", "bam_sample.c", "str_finder.c",
        "vcfcall.c", "mcall.c", "call.h", "gvcf.c", "ploidy.c", "vcmp.c", "regidx.c", "consensus.c", "smpl_ilist.c",
        "rbuf.h", "bcftools.h"]),
}


# Files whose notice is not a /* */ block with a copyright (htscodecs' public-domain rANS and range coder headers): their
# first lines, as many as the notice takes.
HEAD_LINES = {"rANS_word.h": 14, "rANS_byte.h": 14, "c_range_coder.h": 4}


def notice(path):
    """The first comment block that carries a copyright: the file's licence notice as it stands."""
    text = open(path, encoding="utf-8", errors="replace").read()
    if os.path.basename(path) in HEAD_LINES:
        return "\n".join(text.split("\n")[:HEAD_LINES[os.path.basename(path)]])
    for m in re.finditer(r"/\*.*?\*/", text, re.S):
        if re.search(r"copyright", m.group(0), re.I):
            return m.group(0)
    raise SystemExit(f"no notice in {path}")


def notices(src):
    out = ["# Third-party notices", "",
           "Most of this port's logic is ported from the C sources of htslib 1.25, samtools 1.25 and bcftools 1.25, "
           "and (the `minibwa` binary) of minibwa r429 with the libsais it bundles, function by function. The files "
           "it derives from are listed below with the notice at the top of each, as it stands; the ported parts stay "
           "under them. They are under the MIT/Expat licence, except htslib's `header.c` and its CRAM code (`cram/`, "
           "3-clause BSD), the htscodecs library bundled with htslib (3-clause BSD; its rANS state code and range "
           "coder are public domain), the LZ4 bundled with samtools (`lz4/lz4.c`, 2-clause BSD), and libsais "
           "(Apache-2.0).", "",
           "The Rust crates compiled into the binary, and libdeflate inside libdeflate-sys, are listed with their "
           "licences in THIRD_PARTY_LICENSES.txt.", ""]
    for project, (folder, files) in PORTED.items():
        out += [f"## {project}", ""]
        if project.startswith("htscodecs"):
            out += ["The CRAM block codecs (in `src/cram`: `rans.rs`, `rans_enc.rs`, `rans_neon.rs`, `rans_enc_neon.rs`, `arith.rs`, "
                    "`fqzcomp.rs`, `tok3.rs` and `tok3_enc.rs`) are ported from these files.", ""]
        for f in files:
            out += [f"### {f}", "", "```", notice(os.path.join(src, folder, f)), "```", ""]
    out += minibwa_notices(os.path.join(src, MINIBWA))
    return "\n".join(out)


MINIBWA = "minibwa-18bd00aaa868529c9dc5357a59d767d17d5da44a"


def minibwa_notices(d):
    """The `minibwa` binary: minibwa r429's licence and the notices of its files that carry one, and libsais'."""
    lic = open(os.path.join(d, "LICENSE.txt")).read().rstrip("\n")
    libsais = open(os.path.join(d, "libsais.c")).read()
    libsais = libsais[:libsais.index("--*/") + 4]
    out = [f"## minibwa r429 (lh3/minibwa {MINIBWA.split('-')[1]})", "",
           "src/minibwa ports minibwa's C sources (main.c, index.c, map-main.c, map-algo.c, options.c, bwt.c, l2bit.c, "
           "seed.c,\nlchain.c, align.c, pe.c, cs.c, format.c, bseq.c, kommon.c, kthread.c, ksw2*.c/ksw2.h, s2n-lite.h, "
           "mbpriv.h,\nminibwa.h, ketopt.h, kseq.h, ksort.h). bwtgen.c and QSufSort.c (GPL-2 and HPND) are not ported: "
           "`index -l` uses a\nbuilder written for this port; mimalloc and kalloc are not used.", "",
           "### LICENSE.txt", "", "```", lic, "```", ""]
    for f in ("kseq.h", "ksort.h"):
        out += [f"### {f}", "", "```", notice(os.path.join(d, f)), "```", ""]
    out += ["## libsais (as bundled with minibwa r429)", "",
            "src/minibwa/libsais.rs ports parts of libsais.c and libsais64.c (the suffix array of an 8-bit text, one "
            "thread). They\nare under the Apache License, Version 2.0, whose text is in THIRD_PARTY_LICENSES.txt (and "
            "at\nhttp://www.apache.org/licenses/LICENSE-2.0). The port changes them: it is in Rust, generic over the "
            "32- and 64-bit\nindex, without the OpenMP, BWT, GSA, LCP and unBWT code, and with only the 6k and 1k "
            "variants of the 32-bit-symbol\nrecursion (the 1k one standing in for the 4k and 2k ones).", "",
            "### libsais.c, libsais64.c", "", "```", libsais, "```", ""]
    return out


LICENSE_FILES = re.compile(r"^(LICEN[CS]E|COPYING|UNLICENSE|NOTICE)", re.I)


def licences():
    meta = json.loads(subprocess.run(["cargo", "metadata", "--format-version", "1", "--locked"],
                                     capture_output=True, check=True, text=True).stdout)
    pkgs = {p["id"]: p for p in meta["packages"]}
    nodes = {n["id"]: n for n in meta["resolve"]["nodes"]}
    root = meta["resolve"]["root"]
    # the crates a release build links: normal dependencies, transitively (not build or dev ones)
    seen, todo = set(), [root]
    while todo:
        i = todo.pop()
        for d in nodes[i]["deps"]:
            if any(k["kind"] is None for k in d["dep_kinds"]) and d["pkg"] not in seen:
                seen.add(d["pkg"])
                todo.append(d["pkg"])
    crates = sorted((pkgs[i] for i in seen), key=lambda p: (p["name"], p["version"]))
    out = ["Licences of the third-party code compiled into samtools-rs: the Rust crates it links (cargo metadata, "
           "normal dependencies), with the licence files each ships, and libdeflate (C, built by libdeflate-sys).",
           "Where a crate is offered under a choice of licences, the files of every choice are given.", ""]
    out += [f"  {p['name']} {p['version']}  {p.get('license') or '(see its files)'}" for p in crates]
    out.append("")
    for p in crates:
        d = os.path.dirname(p["manifest_path"])
        files = sorted(f for f in os.listdir(d) if LICENSE_FILES.match(f) and os.path.isfile(os.path.join(d, f)))
        out += ["=" * 100, f"{p['name']} {p['version']} ({p.get('license')})", "=" * 100]
        if not files:
            # Crates published without a licence file (noodles' crates carry `license = "MIT"` only): the licence
            # file of their repository, kept in scripts/licenses/ (noodles: zaeleus/noodles LICENSE.txt; objc2, the
            # Metal bindings of SAMTOOLS_RS_ACCEL=gpu, with block2 and dispatch2: madsmtm/objc2's four files).
            stem = p["name"].split("-")[0]
            kept = os.path.join(os.path.dirname(os.path.abspath(__file__)), "licenses",
                                {"block2": "objc2", "dispatch2": "objc2"}.get(stem, stem) + ".txt")
            if not os.path.isfile(kept):
                raise SystemExit(f"{p['name']} {p['version']}: no licence file in {d}, none in scripts/licenses")
            out += [f"--- {p.get('repository')} LICENSE (the crate ships none)", open(kept).read().rstrip(), ""]
        for f in files:
            out += [f"--- {f}", open(os.path.join(d, f), encoding="utf-8", errors="replace").read().rstrip(), ""]
        if p["name"] == "libdeflate-sys":  # the C library it builds and links
            for sub in sorted(os.listdir(d)):
                c = os.path.join(d, sub, "COPYING")
                if os.path.isfile(c):
                    out += ["=" * 100, f"libdeflate (C, in libdeflate-sys {p['version']}/{sub}) (MIT)", "=" * 100,
                            "--- COPYING", open(c, encoding="utf-8").read().rstrip(), ""]
    return "\n".join(out) + "\n"


def main():
    src = sys.argv[1]
    open("THIRD_PARTY_NOTICES.md", "w").write(notices(src))
    open("THIRD_PARTY_LICENSES.txt", "w").write(licences())


if __name__ == "__main__":
    main()
