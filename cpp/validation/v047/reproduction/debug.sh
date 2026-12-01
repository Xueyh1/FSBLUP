#!/bin/bash
# Submit one immutable build per instrument, e.g. sbatch -c4 --mem=8G debug.sh <sha> asan <unused path>.
set -eu
rev=${1:?revision}; mode=${2:?release, asan, tsan, lsan or memcheck}
root=$(realpath -m "${3:?new directory}")
mkdir "$root"
top=$(git rev-parse --show-toplevel)
git -C "$top" rev-parse "$rev^{commit}" >"$root/source.sha"
git -C "$top" archive "$rev" cpp R/FSBLUP.R LICENSE.md | tar xf - -C "$root"
src="$root/cpp"; b="$root/build"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
{ date -Is; hostname; taskset -pc $$; scontrol show job "$SLURM_JOB_ID"; } >"$root/slurm.log"
cfg=Debug; cc=clang++
case "$mode" in
 release) cfg=Release; cc=g++; flags='-O3 -DNDEBUG';;
 asan) flags='-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer'
       export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1;;
 tsan) flags='-O1 -g -fsanitize=thread -fno-omit-frame-pointer'; export TSAN_OPTIONS=halt_on_error=1;;
 lsan) flags='-O1 -g -fsanitize=leak -fno-omit-frame-pointer'; export LSAN_OPTIONS=detect_leaks=1:exitcode=23;;
 memcheck) cc=g++; flags='-O1 -g -gdwarf-4';;
 *) exit 2;;
esac
cmake -S "$src" -B "$b" -DCMAKE_CXX_COMPILER="$cc" -DARMADILLO_INCLUDE_DIR="${ARMADILLO_INCLUDE_DIR:?}" -DCMAKE_BUILD_TYPE="$cfg" "-DCMAKE_CXX_FLAGS_${cfg^^}=$flags" >"$root/configure.log" 2>&1
cmake --build "$b" -j"${SLURM_CPUS_PER_TASK:-2}" >"$root/build.log" 2>&1
sha256sum "$b/fsblup" >"$root/elf.sha256"
mkdir "$root/cli-exits"
export FSBLUP_CTEST_LEDGER="$root/cli-exits" PYTHONPATH="$src/tools/debug/cli_audit${PYTHONPATH:+:$PYTHONPATH}"
export CTEST_PARALLEL_LEVEL=${SLURM_CPUS_PER_TASK:-2}
rc=0
if [[ $mode == memcheck ]]; then
 python3 "$src/tools/debug/memcheck_ctest.py" "$b" "$root/memcheck" >"$root/ctest.log" 2>&1 || rc=$?
else
 ctest --test-dir "$b" --output-on-failure >"$root/ctest.log" 2>&1 || rc=$?
fi
echo "$rc" >"$root/ctest.exit"
if [[ $mode == release ]]; then
 mkdir "$root/lifecycle-tmp"
 PYTHONPATH="$src/tools" python3 - "$b/fsblup" "$root/lifecycle-input" <<'PYGEN'
from pathlib import Path
import sys
from v046_benchmark import cohort
cohort(Path(sys.argv[1]), Path(sys.argv[2]), 192, 128, 96)
PYGEN
 TMPDIR="$root/lifecycle-tmp" "$b/repeat_test" 1000 "$root/lifecycle-input" >"$root/lifetime.tsv" 2>"$root/lifetime.log"
 test -z "$(ls -A "$root/lifecycle-tmp")"
fi
exit "$rc"
