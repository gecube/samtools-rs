"""Writes THIRD_PARTY_NOTICES.md (the notices of the C files the port derives from) and THIRD_PARTY_LICENSES.txt (the
licences of the Rust crates compiled into the binary, and of libdeflate inside libdeflate-sys).

Usage: python3 -I scripts/notices.py ORACLE_SRC   (the folder holding htslib-1.25, samtools-1.25, bcftools-1.25,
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
        "htslib/khash.h", "htslib/ksort.h", "vcf.c", "vcfutils.c", "tbx.c", "synced_bcf_reader.c", "regidx.c",
        "realn.c", "probaln.c", "errmod.c", "kfunc.c"]),
    "samtools 1.25": ("samtools-1.25", [
        "sam_view.c", "bam_sort.c", "bam_cat.c", "bam_reheader.c", "bam_stat.c", "bam_index.c", "bam_quickcheck.c",
        "faidx.c", "sam_utils.c", "sam_opts.c", "bamshuf.c", "bam_mate.c", "bam_markdup.c", "bam_fastq.c",
        "bam_import.c"]),
    "bcftools 1.25": ("bcftools-1.25", [
        "vcfview.c", "vcfquery.c", "convert.c", "vcfindex.c", "vcfsort.c", "vcfconcat.c", "vcffilter.c", "filter.c",
        "version.c", "mpileup.c", "bam2bcf.c", "bam2bcf.h", "bam2bcf_indel.c", "bam_sample.c", "str_finder.c",
        "vcfcall.c", "mcall.c", "call.h", "gvcf.c", "ploidy.c", "vcmp.c", "regidx.c"]),
}


def notice(path):
    """The first comment block that carries a copyright: the file's licence notice as it stands."""
    text = open(path, encoding="utf-8", errors="replace").read()
    for m in re.finditer(r"/\*.*?\*/", text, re.S):
        if re.search(r"copyright", m.group(0), re.I):
            return m.group(0)
    raise SystemExit(f"no notice in {path}")


def notices(src):
    out = ["# Third-party notices", "",
           "Most of this port's logic is ported from the C sources of htslib 1.25, samtools 1.25 and bcftools 1.25, "
           "function by function. The files it derives from are listed below with the notice at the top of each, as "
           "it stands; the ported parts stay under them. They are under the MIT/Expat licence, except htslib's "
           "`header.c` (3-clause BSD).", "",
           "The Rust crates compiled into the binary, and libdeflate inside libdeflate-sys, are listed with their "
           "licences in THIRD_PARTY_LICENSES.txt.", ""]
    for project, (folder, files) in PORTED.items():
        out += [f"## {project}", ""]
        for f in files:
            out += [f"### {f}", "", "```", notice(os.path.join(src, folder, f)), "```", ""]
    return "\n".join(out)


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
            # file of their repository, kept in scripts/licenses/ (noodles: zaeleus/noodles LICENSE.txt).
            kept = os.path.join(os.path.dirname(os.path.abspath(__file__)), "licenses",
                                p["name"].split("-")[0] + ".txt")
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
