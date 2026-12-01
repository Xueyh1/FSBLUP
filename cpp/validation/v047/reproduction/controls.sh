#!/bin/bash
set -eu
d=$(realpath -m "${1:?new output directory}")
mkdir "$d"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash tools/debug/controls.sh "$d/controls"
for kind in address undefined leak; do
  source_file=tools/debug/v046_control.cpp
  if [[ $kind == leak ]]; then source_file=tools/debug/control.cpp; fi
  clang++ -pthread -O1 -g -fsanitize="$kind" -fno-sanitize-recover=all -fno-omit-frame-pointer "$source_file" -o "$d/$kind-control"
  export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 LSAN_OPTIONS=exitcode=23
  for sample in clean "$kind"; do
    code=0
    "$d/$kind-control" "$sample" >"$d/$kind-$sample.log" 2>&1 || code=$?
    echo -e "$kind\t$sample\t$code" >>"$d/standalone.tsv"
    if [[ $sample == clean ]]; then test "$code" = 0; else test "$code" != 0; fi
  done
done
grep -q 'heap-buffer-overflow' "$d/address-address.log"
grep -q 'signed integer overflow' "$d/undefined-undefined.log"
grep -q '79 byte(s) leaked' "$d/leak-leak.log"
