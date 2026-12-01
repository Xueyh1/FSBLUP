#!/bin/bash
set -eu
revision=19425fed5b7e069e181cfd3b49436c3ba983adb5
root=$(git rev-parse --show-toplevel)
out=$(realpath -m "${1:?new output path}")
mkdir "$out"
git -C "$root" archive "$revision" cpp | tar xf - -C "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake -S "$out/cpp" -B "$out/build" -DCMAKE_BUILD_TYPE=Release -DARMADILLO_INCLUDE_DIR="${ARMADILLO_INCLUDE_DIR:?}"
cmake --build "$out/build" -j"${SLURM_CPUS_PER_TASK:-2}"
sha256sum "$out/build/fsblup" >"$out/elf.sha256"
ctest --test-dir "$out/build" -j2 --output-on-failure | tee "$out/ctest.log"
test "${PIPESTATUS[0]}" = 0
