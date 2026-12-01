#!/bin/bash
set -eu
r=$PWD/runs/v046/$1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake -S "$r/cpp" -B "$r/build" -DCMAKE_BUILD_TYPE=Release -DARMADILLO_INCLUDE_DIR="$PWD/.deps/include"
cmake --build "$r/build" -j4
ctest --test-dir "$r/build" --output-on-failure -j2 >"$r/ctest.log"
