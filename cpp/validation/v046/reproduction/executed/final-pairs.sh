#!/bin/bash
set -eu
r=$PWD/runs/v046; tag=$1; raw=$r/paired-$tag
mkdir -p "$raw"
options=(--resume)
case "$tag" in
medium) src=$r/bench-large; ph=$src/y; fold=$src/fold-73; nt=2; cap=768; tol=.45; reps=3; probes=16; options+=(--score-prediction yhat --trace-rank 12 --slq-depth 24 --slq-tol .005);;
wide) src=$PWD/runs/pcg/wide150/A-150000-50000-9; ph=$src/large.tsv; fold=$src/large-folds.tsv; nt=8; cap=65536; tol=.025; reps=3; probes=8;;
esac
d="$raw/attempt-${SLURM_JOB_ID}-${SLURM_RESTART_COUNT:-0}"; mkdir "$d"
export OPENBLAS_NUM_THREADS=$nt OMP_NUM_THREADS=1
{ date -Is; hostname; taskset -pc $$; scontrol show node "$(hostname -s)"|rg 'CPUAlloc|RealMemory'; squeue -h -t RUNNING -o '%i %C %m'; } >"$d/environment.txt"
echo "$d" >"$raw/latest"
python3 tools/v046_pair_search.py "$r/base/build/fsblup" "$r/final/build/fsblup" "$src/cache" "$ph" "$fold" "$d/work" --threads "$nt" --memory-mb "$cap" --probes "$probes" --mc-tol "$tol" --repeats "$reps" "${options[@]}"
