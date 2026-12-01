#!/bin/bash
set -eu
r=$PWD/runs/v046; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MAKEFLAGS=-j2 R_LIBS_USER="$r/Rlib"
for name in Matrix_1.7-0 rrBLUP_4.6.3; do
 pkg=${name%_*}
 if ! curl -fLsS --retry 2 "https://cloud.r-project.org/src/contrib/Archive/$pkg/$name.tar.gz" -o "$r/downloads/$name.tar.gz"; then
  curl -fLsS --retry 2 "https://cloud.r-project.org/src/contrib/$name.tar.gz" -o "$r/downloads/$name.tar.gz"
 fi
 R CMD INSTALL -l "$r/Rlib" "$r/downloads/$name.tar.gz" >"$r/downloads/$name.install.log" 2>&1
done
sha256sum "$r"/downloads/*.tar.gz >"$r/reference-inputs.sha256"
Rscript --vanilla tools/nearpd_official.R runs/v045/official-input "$r/R-reference" >"$r/R-reference.log" 2>&1
for tag in base final; do python3 tools/nearpd_compare.py "$r/R-reference" "$r/$tag/clean/official" >"$r/$tag/fresh-R.json"; done
