#!/usr/bin/env bash
# Regression test for prepare-release-assets.sh with mock archives.
# Runs on every push and pull request, without building or publishing anything.
set -euo pipefail

script="$(cd "$(dirname "$0")" && pwd)/prepare-release-assets.sh"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

mock_artifacts() {
   rm -rf "$work/artifacts" "$work/dist"
   mkdir "$work/artifacts"
   for name in \
      xtb-6.8.0.tar.xz \
      xtb-bleed-linux-x86_64-ifx-mkl.tar.xz \
      xtb-bleed-linux-aarch64-openblas.tar.xz \
      xtb-bleed-macos-arm64-openblas.tar.xz \
      xtb-bleed-macos-x86_64-openblas.tar.xz \
      xtb-bleed-windows-x86_64-openblas.zip; do
      echo "$name" > "$work/artifacts/$name"
   done
}

expect_failure() {
   local label="$1"
   shift
   if "$@" > "$work/log" 2>&1; then
      echo "FAIL: $label succeeded unexpectedly" >&2
      cat "$work/log" >&2
      exit 1
   fi
   echo "ok: $label is rejected"
}

# Expected inputs give exactly six versioned archives and six checksum files
mock_artifacts
echo stray > "$work/artifacts/unexpected.zip"
"$script" 6.8.0 "$work/artifacts" "$work/dist" > /dev/null
expected=(
   xtb-6.8.0-linux-aarch64-openblas.tar.xz
   xtb-6.8.0-linux-aarch64-openblas.tar.xz.sha256
   xtb-6.8.0-linux-x86_64-ifx-mkl.tar.xz
   xtb-6.8.0-linux-x86_64-ifx-mkl.tar.xz.sha256
   xtb-6.8.0-macos-arm64-openblas.tar.xz
   xtb-6.8.0-macos-arm64-openblas.tar.xz.sha256
   xtb-6.8.0-macos-x86_64-openblas.tar.xz
   xtb-6.8.0-macos-x86_64-openblas.tar.xz.sha256
   xtb-6.8.0-source.tar.xz
   xtb-6.8.0-source.tar.xz.sha256
   xtb-6.8.0-windows-x86_64-openblas.zip
   xtb-6.8.0-windows-x86_64-openblas.zip.sha256
)
actual="$(cd "$work/dist" && LC_ALL=C ls)"
if [ "$actual" != "$(printf '%s\n' "${expected[@]}" | LC_ALL=C sort)" ]; then
   echo "FAIL: unexpected release assets:" >&2
   echo "$actual" >&2
   exit 1
fi
if grep -l bleed "$work/dist/"*.sha256; then
   echo "FAIL: checksum files still name bleed archives" >&2
   exit 1
fi
# Same check a user runs after downloading the release (#1529)
(cd "$work/dist" && sha256sum -c ./*.sha256 > /dev/null)
echo "ok: six versioned archives with matching checksums, stray file ignored"

mock_artifacts
expect_failure "tag not matching meson version" "$script" 6.9.0 "$work/artifacts" "$work/dist"

mock_artifacts
rm "$work/artifacts/xtb-bleed-windows-x86_64-openblas.zip"
expect_failure "missing platform archive" "$script" 6.8.0 "$work/artifacts" "$work/dist"

mock_artifacts
: > "$work/artifacts/xtb-bleed-macos-arm64-openblas.tar.xz"
expect_failure "empty platform archive" "$script" 6.8.0 "$work/artifacts" "$work/dist"

mock_artifacts
mkdir "$work/dist"
touch "$work/dist/leftover"
expect_failure "non-empty output directory" "$script" 6.8.0 "$work/artifacts" "$work/dist"
