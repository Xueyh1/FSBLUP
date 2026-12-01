#!/bin/bash
set -eu
d=$PWD/runs/v046; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake -S "$d/base/cpp" -B "$d/base/build" -DCMAKE_BUILD_TYPE=Release -DARMADILLO_INCLUDE_DIR="$PWD/.deps/include"
cmake --build "$d/base/build" -j4
ctest --test-dir "$d/base/build" -j2 --output-on-failure >"$d/base/ctest.log"
for test in hidden_peak prospective parent_pairs; do
 python3 "$d/base/cpp/tests/$test.py" "$d/base/build/fsblup" >"$d/base/$test.stdout" 2>"$d/base/$test.stderr"
 echo "$test 0" >>"$d/base/exits"
done
bash "$d/base/cpp/tools/package.sh" "$d/base/build" "$d/base/dist"
bash tools/clean-smoke.sh "$PWD/runs/v045/ubi9-restored/root" "$d/base/dist/fsblup-0.4.5-linux-x86_64-glibc2.34.tar.gz" "$d/base/clean" "$PWD/runs/v045/official-input" "$PWD/runs/v041/R/masked.tsv" >"$d/base/smoke.log" 2>&1
python3 tools/nearpd_compare.py runs/v041/R "$d/base/clean/official" >"$d/base/official.json"
