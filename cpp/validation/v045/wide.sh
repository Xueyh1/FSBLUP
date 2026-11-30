#!/bin/bash
set -eu
policy=${1:?legacy or neighborhood}; exe=$(realpath "${2:?release executable}"); inputs=$(realpath "${3:?dataset}"); out=${4:?new results directory}
mkdir -p "$out"
{
    date -Is
    hostname
    echo "job=${SLURM_JOB_ID:-local} policy=$policy"
    taskset -pc $$
    scontrol show node "$(hostname -s)" | grep -E 'CPUAlloc|RealMemory'
    sha256sum "$exe" "$inputs/cache/manifest" "$inputs/large.tsv" "$inputs/large-folds.tsv"
} >"$out/environment.txt"
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=1
status=0
/usr/bin/time -v -o "$out/resources.log" "$exe" fit --cache "$inputs/cache" --pheno "$inputs/large.tsv" --trait trait --folds-file "$inputs/large-folds.tsv" --metric rmse --score-prediction u --strict-simplex --search-policy "$policy" --cache-backend operator --cache-storage resident --threads 8 --memory-mb 65536 --varcomp ai-reml --trace hutchinson --slq-reorth local --probe-solver lanczos --slq-depth 18 --slq-batch 4 --probes 4 --max-probes 8 --retry-probes 32 --retry-policy rounds --preconditioner nystrom --log-level debug --log-every 25 --out "$out/fit" >"$out/command.log" 2>&1 || status=$?
echo "$status" >"$out/exit"
exit "$status"
