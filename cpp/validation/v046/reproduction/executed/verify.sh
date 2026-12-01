#!/bin/bash
set -eu
r=$PWD/runs/v046; b="$r/final/build"; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash tools/package.sh "$b" "$r/final/dist"
bash tools/clean-smoke.sh "$PWD/runs/v045/ubi9-restored/root" "$r/final/dist/fsblup-0.4.6-linux-x86_64-glibc2.34.tar.gz" "$r/final/clean" "$PWD/runs/v045/official-input" "$PWD/runs/v041/R/masked.tsv" >"$r/final/smoke.log" 2>&1
python3 tools/nearpd_compare.py runs/v041/R "$r/final/clean/official" >"$r/final/official.json"
for f in predictions.tsv K.tsv K_raw.tsv model.tsv; do cmp "$r/base/clean/official/$f" "$r/final/clean/official/$f"; done
g++ -std=c++17 -O1 -g -gdwarf-4 -DARMA_DONT_USE_WRAPPER -DARMA_DONT_USE_OPENMP -DARMA_DONT_USE_SUPERLU -Isrc -I.deps/include tools/v045_setup_check.cpp "$b/libfsblup_core.a" -lcrypto -lopenblasp -pthread -o "$r/final/prepare_resource"
"$r/final/prepare_resource" repeat tests/data "$r/final/prepare-cycles" 1000 >"$r/final/prepare-lifetime.tsv"
valgrind --leak-check=full --errors-for-leak-kinds=definite,indirect --error-exitcode=99 "$r/final/prepare_resource" repeat tests/data "$r/final/prepare-mem" 8 >"$r/final/prepare-vg.tsv" 2>"$r/final/prepare-vg.log"
python3 validation/v043/replay/connected_c.py "$b/fsblup" "$r/final/connected-c"
