#!/bin/bash
# Run from cpp in the source checkout. Example: build-at.sh 8a66d1c /tmp/f046/base
set -eu
rev=${1:?commit or tag}; r=$(realpath -m "${2:?new run directory}"); mkdir -p "$(dirname "$r")"; mkdir "$r"
git -C .. rev-parse --verify "$rev^{commit}" >"$r/source.sha"
git -C .. archive "$rev" | tar -xf - -C "$r"
cmake_args=()
if [[ -n ${ARMADILLO_INCLUDE_DIR:-} ]]; then
    cmake_args+=("-DARMADILLO_INCLUDE_DIR=$ARMADILLO_INCLUDE_DIR")
elif [[ -f $PWD/.deps/include/armadillo ]]; then
    cmake_args+=("-DARMADILLO_INCLUDE_DIR=$PWD/.deps/include")
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cmake -S "$r/cpp" -B "$r/build" -DCMAKE_BUILD_TYPE=Release "${cmake_args[@]}" >"$r/configure.log" 2>&1
cmake --build "$r/build" -j"${SLURM_CPUS_PER_TASK:-2}" >"$r/build.log" 2>&1
ctest --test-dir "$r/build" -j2 --output-on-failure >"$r/ctest.log" 2>&1
for test in hidden_peak prospective parent_pairs; do
  rc=0; python3 "$r/cpp/tests/$test.py" "$r/build/fsblup" >"$r/$test.stdout" 2>"$r/$test.stderr" || rc=$?
  echo "$test $rc" >>"$r/exits"
  test "$rc" -eq 0
done
sha256sum "$r/build/fsblup" >"$r/build.sha256"
