#!/bin/bash
# Reconstruct both references in this run before comparing either executable.
set -eu
r=$(realpath "${1:?run directory containing base and final builds}")
inputs=$(realpath "${2:?extracted official data directory}"); rootfs=$(realpath "${3:?UBI9 root directory}")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 R_LIBS_USER="$r/Rlib" MAKEFLAGS=-j2
mkdir -p "$R_LIBS_USER" "$r/downloads"
for item in Matrix_1.7-0 rrBLUP_4.6.3; do
  pkg=${item%_*}; f="$r/downloads/$item.tar.gz"
  if ! curl -fLsS --retry 2 "https://cloud.r-project.org/src/contrib/Archive/$pkg/$item.tar.gz" -o "$f"; then
    curl -fLsS --retry 2 "https://cloud.r-project.org/src/contrib/$item.tar.gz" -o "$f"
  fi
  R CMD INSTALL -l "$R_LIBS_USER" "$f" >"$r/downloads/$item.install.log" 2>&1
done
Rscript --vanilla tools/nearpd_official.R "$inputs" "$r/R-reference" >"$r/R-reference.log" 2>&1
for label in base final; do
  root="$r/$label"; bash "$root/cpp/tools/package.sh" "$root/build" "$root/dist" >"$root/package.log" 2>&1
  archives=("$root"/dist/fsblup-*-linux-x86_64-glibc2.34.tar.gz)
  test "${#archives[@]}" -eq 1
  bash tools/clean-smoke.sh "$rootfs" "${archives[0]}" "$root/clean" "$inputs" "$r/R-reference/masked.tsv" >"$root/smoke.log" 2>&1
  python3 tools/nearpd_compare.py "$r/R-reference" "$root/clean/official" >"$root/fresh-R.json"
done
