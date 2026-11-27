#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=1
exe=$(realpath "${1:?0.4.4 release binary}"); inputs=$(realpath "${2:?wide input directory}")
policy=${4:-legacy}
/usr/bin/time -v "$exe" fit --cache "$inputs/cache" --pheno "$inputs/large.tsv" --trait trait --folds-file "$inputs/large-folds.tsv" --metric rmse --score-prediction u --strict-simplex --search-policy "$policy" --cache-backend operator --cache-storage resident --threads 8 --memory-mb 65536 --varcomp ai-reml --trace hutchinson --slq-reorth local --probe-solver lanczos --slq-depth 18 --slq-batch 4 --probes 4 --max-probes 8 --retry-probes 32 --retry-policy rounds --preconditioner nystrom --log-level debug --log-every 25 --out "${3:?new output directory}"
