#!/bin/bash
set -eu
tag=${1:?medium or oracle}
r=${RUN_ROOT:-$PWD/runs/v047}
exe=${FSBLUP:-$r/p1/build/fsblup}
old=${OLD_FSBLUP:-$r/base/build/fsblup}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case "$tag" in
medium) opts=(--threads 2 --repeats 5);;
oracle) opts=(--threads 1 --prefix 4 --depth 48 --rank 10 --mc-tol .8 --slq-tol 1e-5 --oracle);;
*) exit 2;;
esac
python3 tools/v047_review_trials.py "$old" "$exe" "$r/review-$tag-$SLURM_JOB_ID" "${opts[@]}"
