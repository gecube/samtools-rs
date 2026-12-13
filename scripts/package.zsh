#!/bin/zsh
# Packs a release of samtools-rs for macOS arm64 from target/release:
#   dist/samtools-rs-VERSION-macos-arm64.tar.gz         bin/samtools, bin/bcftools (one program, two names), LICENSE,
#                                                        THIRD_PARTY_NOTICES.md, THIRD_PARTY_LICENSES.txt, CONFORMANCE,
#                                                        README.md, docs/GENACGT.md
#   dist/samtools-rs-VERSION-macos-arm64.tar.gz.sha256  its SHA-256, as `shasum -a 256` prints it
# and checks what it packs: the version each name reports is Cargo.toml's, the program links only macOS's own libraries
# (/usr/lib, /System/Library), and its minimum macOS is at most 26.0 (GenACGT's). Build first with
# MACOSX_DEPLOYMENT_TARGET=26.0 cargo build --release --locked.
set -euo pipefail
root=${0:A:h:h}
cd $root
version=$(awk -F'"' '/^version = / {print $2; exit}' Cargo.toml)
name=samtools-rs-$version-macos-arm64
bin=target/release
for t in samtools bcftools; do
  [[ -x $bin/$t ]] || { print -u2 "$bin/$t missing: build first"; exit 1; }
  first=$($bin/$t --version | head -1)
  [[ $first == "$t 1.25 (samtools-rs $version)" ]] || { print -u2 "$t --version says: $first"; exit 1; }
done
[[ $(file -b $bin/samtools) == *arm64* ]] || { print -u2 "not an arm64 binary: $(file -b $bin/samtools)"; exit 1; }
libs=(${(f)"$(otool -L $bin/samtools | tail -n +2 | awk '{print $1}')"})
for l in $libs; do
  [[ $l == /usr/lib/* || $l == /System/Library/* ]] || { print -u2 "links a library outside macOS: $l"; exit 1; }
done
minos=$(otool -l $bin/samtools | awk '/LC_BUILD_VERSION/ {f=1} f && $1 == "minos" {print $2; exit}')
[[ -n $minos ]] && (( ${minos%%.*} <= 26 )) || { print -u2 "minimum macOS $minos (want 26.0 or lower)"; exit 1; }

rm -rf dist/$name dist/$name.tar.gz dist/$name.tar.gz.sha256
mkdir -p dist/$name/bin dist/$name/docs
cp $bin/samtools dist/$name/bin/samtools
cp $bin/samtools dist/$name/bin/bcftools
cp LICENSE THIRD_PARTY_NOTICES.md THIRD_PARTY_LICENSES.txt CONFORMANCE README.md dist/$name/
cp docs/GENACGT.md dist/$name/docs/
# Stable file metadata in the archive: no owner names, one modification time (the commit's).
mtime=$(git log -1 --format=%ct)
find dist/$name -exec touch -h -t $(date -u -r $mtime +%Y%m%d%H%M.%S) {} +
(cd dist && COPYFILE_DISABLE=1 tar --uid 0 --gid 0 --uname '' --gname '' --no-xattrs -czf $name.tar.gz $name)
(cd dist && shasum -a 256 $name.tar.gz > $name.tar.gz.sha256)
print "dist/$name.tar.gz: $(wc -c < dist/$name.tar.gz | tr -d ' ') bytes, minimum macOS $minos, libraries: ${(j:, :)libs}"
cat dist/$name.tar.gz.sha256
