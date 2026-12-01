#!/bin/bash
set -eu
r=$PWD/runs/v046
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for vers in base final; do
  boot="$r/$vers/c-component";res="$r/$vers/signed-fallback";mkdir "$res"
  for cap in 16 96; do
    out="$res/unrelated-$cap";rc=0
    "$r/$vers/build/fsblup" fit --cache "$boot/unrelated-cache" --cache-backend operator --cache-storage stream --pd-policy nearPD --pheno "$boot/Y" --trait y --alpha 2 --beta -1 --lambda 1 --varcomp fixed --memory-mb "$cap" --out "$out" >"$res/$cap.log" 2>&1 || rc=$?
    echo "$rc" >"$res/$cap.exit"
  done
done
