#!/bin/bash
# R_LIBS_USER must contain Matrix 1.7-0 and rrBLUP 4.6.3.
set -eu
exe=$(realpath "$1"); inputs=$(realpath "$2"); out=$(realpath -m "$3")
mkdir "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum "$exe" "$inputs"/test_{matA,matG,matO,pheno}.csv >"$out/inputs.sha256"
Rscript --vanilla -e 'stopifnot(packageVersion("Matrix")=="1.7.0",packageVersion("rrBLUP")=="4.6.3")'
Rscript --vanilla tools/nearpd_official.R "$inputs" "$out/R" >"$out/reference.log" 2>&1
"$exe" fit --A "$inputs/test_matA.csv" --G "$inputs/test_matG.csv" --O "$inputs/test_matO.csv" --pheno "$out/R/masked.tsv" --id id --trait age --alpha .2 --beta .5 --pd-policy nearPD --threads 1 --write-k --out "$out/fit" >"$out/fit.log" 2>&1
python3 tools/nearpd_compare.py "$out/R" "$out/fit" >"$out/comparison.json"
