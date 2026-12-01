#!/bin/bash
set -eu
spec=leak; d=$PWD/runs/v046/standalone-leak; flags="-O1 -g -fno-omit-frame-pointer -fsanitize=leak -fno-sanitize-recover=all"; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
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
