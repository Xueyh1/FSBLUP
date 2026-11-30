#!/bin/bash
set -eu
root=$(realpath "${1:?v045 run root}"); d="$root/final/setup-check"
mkdir "$d"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for tag in base final; do
  src="$root/$tag/cpp/src"
  g++ -std=c++17 -O1 -g -gdwarf-4 -DARMA_DONT_USE_WRAPPER -DARMA_DONT_USE_OPENMP -DARMA_DONT_USE_SUPERLU -I"$src" -I.deps/include tools/v045_setup_check.cpp "$root/$tag/build/libfsblup_core.a" -lcrypto -lopenblasp -pthread -o "$d/$tag"
done
"$d/final" repeat tests/data "$d/cycles" 1000 >"$d/lifetime.tsv"
valgrind --leak-check=full --show-leak-kinds=all --errors-for-leak-kinds=definite,indirect --error-exitcode=99 "$d/final" repeat tests/data "$d/memcycles" 8 >"$d/mem.tsv" 2>"$d/mem.log"
for c in full-litters founder-control one-per-pair shuffled small medium; do
  for tag in old new; do
    if [[ $tag == old ]]; then exe=base; else exe=final; fi
    "$d/$exe" product "$root/final/pairs/$c-1-0-$tag" >"$d/$c-$tag.tsv"
  done
  cmp "$d/$c-old.tsv" "$d/$c-new.tsv"
done
