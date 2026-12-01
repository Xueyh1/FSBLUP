#!/bin/bash
set -eu
r=$PWD/runs/v046; spec=$1; d=$r/standalone-$spec
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$d"
flags="-O1 -g -fno-omit-frame-pointer -fsanitize=$spec -fno-sanitize-recover=all"
cmake -S "$r/final/cpp" -B "$d/build" -DCMAKE_CXX_COMPILER=clang++ -DARMADILLO_INCLUDE_DIR="$PWD/.deps/include" -DCMAKE_BUILD_TYPE=Debug "-DCMAKE_CXX_FLAGS_DEBUG=$flags" >"$d/configure.log"
cmake --build "$d/build" -j2 >"$d/build.log" 2>&1
export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 LSAN_OPTIONS=exitcode=23
if [[ $spec == leak ]]; then unset ASAN_OPTIONS; export LSAN_OPTIONS=detect_leaks=1:exitcode=23; fi
ctest --test-dir "$d/build" -j2 --output-on-failure >"$d/ctest.log" 2>&1
if [[ $spec == leak ]]; then
  clang++ $flags tools/debug/control.cpp -pthread -o "$d/control"
else
  clang++ $flags tools/debug/v046_control.cpp -o "$d/control"
fi
: >"$d/exits.txt"
for mode in clean "$spec"; do
  rc=0; "$d/control" "$mode" >"$d/$mode.log" 2>&1 || rc=$?
  echo "$mode $rc" >>"$d/exits.txt"
  if [[ $mode == clean ]]; then test "$rc" = 0; else test "$rc" != 0; fi
done
case "$spec" in address) rg -q 'heap-buffer-overflow' "$d/address.log";; undefined) rg -q 'signed integer overflow' "$d/undefined.log";; leak) rg -q '79 byte\(s\) leaked' "$d/leak.log";; esac
