#!/bin/bash
set -eu
r=$PWD/runs/v046; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
exe=$r/final/build/fsblup
case "$1" in
small) python3 tools/v046_benchmark.py "$r/base/build/fsblup" "$exe" "$r/final/bench-small" --size 420 --snps 96 --reference 220 --oracle;;
medium) python3 tools/v046_benchmark.py "$r/base/build/fsblup" "$exe" "$r/final/bench-medium" --size 3600 --snps 1024 --reference 520;;
large) python3 tools/v046_benchmark.py "$r/base/build/fsblup" "$exe" "$r/final/bench-large" --size 12000 --snps 3072 --reference 800;;
compat)
 for tag in base final; do
  e=$r/$tag/build/fsblup
  python3 validation/v045/replay/hidden_reml.py "$e" "$r/$tag/hidden"
  python3 tools/v045_rival.py "$r/base/build/fsblup" "$e" "$r/$tag/rival"
 done
 for case in ai-reml-exact ai-reml-hutchinson em-reml-exact em-reml-hutchinson; do
  for file in model.tsv predictions.tsv; do cmp "$r/base/hidden/$case/$file" "$r/final/hidden/$case/$file"; done
 done
 "$exe" fit --cache "$r/bench-small/cache" --cache-backend operator --cache-storage resident --pheno "$r/bench-small/y" --trait trait --folds-file "$r/bench-small/fold-73" --strict-simplex --search-policy grid --metric rmse --score-prediction yhat --memory-mb 768 --threads 1 --trace hutchinson --probe-solver lanczos --probe-seed 19 --probes 16 --max-probes 16 --trace-rank 12 --slq-depth 24 --slq-tol .005 --mc-tol .45 --reml-tol 1e-6 --pcg-rtol 1e-9 --out "$r/compat/final" >"$r/compat/final.log" 2>&1
 for file in model.tsv predictions.tsv folds.tsv; do cmp "$r/compat/base/$file" "$r/compat/final/$file"; done
 sha256sum "$r"/compat/{base,p1,p2,final}/{model,predictions,folds}.tsv >"$r/compat/final-checksums"
 ;;
esac
