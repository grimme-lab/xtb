#!/usr/bin/env bash
# Stage the archives of a versioned xtb release together with their checksums.
#
# Usage: prepare-release-assets.sh <version> <artifact-dir> <output-dir>
#
# The CI build jobs name the static archives xtb-bleed-<platform>, and meson
# dist names the source tarball xtb-<version>.tar.xz.  Exactly the six expected
# archives are copied into <output-dir> under their versioned names, and the
# checksums are generated only afterwards, so every .sha256 names the asset it
# is published next to (see #1529).  Any other file in <artifact-dir> is ignored.
set -euo pipefail
shopt -s nullglob

if [ "$#" -ne 3 ]; then
   echo "Usage: $0 <version> <artifact-dir> <output-dir>" >&2
   exit 2
fi
version="$1"
artifacts="$2"
output="$3"

platforms=(
   linux-x86_64-ifx-mkl.tar.xz
   linux-aarch64-openblas.tar.xz
   macos-arm64-openblas.tar.xz
   macos-x86_64-openblas.tar.xz
   windows-x86_64-openblas.zip
)

if [ -e "$output" ] && [ -n "$(ls -A "$output")" ]; then
   echo "Output directory '$output' is not empty" >&2
   exit 1
fi
mkdir -p "$output"

# The source tarball carries the version of meson.build, which must match the tag
source="$artifacts/xtb-${version}.tar.xz"
if [ ! -s "$source" ]; then
   echo "Missing source tarball '$source' (does meson.build match the tag?)" >&2
   exit 1
fi
cp "$source" "$output/xtb-${version}-source.tar.xz"

for platform in "${platforms[@]}"; do
   archive="$artifacts/xtb-bleed-${platform}"
   if [ ! -s "$archive" ]; then
      echo "Missing release archive '$archive'" >&2
      exit 1
   fi
   cp "$archive" "$output/xtb-${version}-${platform}"
done

cd "$output"
archives=("xtb-${version}-"*)
test "${#archives[@]}" -eq $(( ${#platforms[@]} + 1 ))
for archive in "${archives[@]}"; do
   sha256sum "$archive" > "$archive.sha256"
   # Each checksum file must name exactly its sibling archive
   if [ "$(cut -d' ' -f3- "$archive.sha256")" != "$archive" ]; then
      echo "Checksum file '$archive.sha256' does not name '$archive'" >&2
      exit 1
   fi
done
checksums=(./*.sha256)
test "${#checksums[@]}" -eq "${#archives[@]}"
sha256sum -c "${checksums[@]}"
