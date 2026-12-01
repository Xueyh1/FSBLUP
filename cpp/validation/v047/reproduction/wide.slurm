#!/bin/bash
#SBATCH --partition=Cnode
#SBATCH --exclude=cnode1001
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=68G
#SBATCH --time=1-00:00:00
set -euo pipefail
area=${1:?experiment directory}
index=${2:?replicate 0/1/2}
cd "$area"
[[ ${SLURM_JOB_ID:-} && $(hostname -s) != cnode1001 ]]
if [[ ${3:-} != bound ]]; then
  exec srun --nodes=1 --ntasks=1 --cpus-per-task=8 --cpu-bind=cores bash "$area/wide.slurm" "$area" "$index" bound
fi
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=1
result="$area/attempt-$SLURM_JOB_ID-${SLURM_RESTART_COUNT:-0}"
mkdir "$result"
{ hostname; date -Is; taskset -pc $$; lscpu; scontrol show job "$SLURM_JOB_ID"; } >"$result/environment.txt"
(cd inputs && sha256sum -c wide-inputs.sha256) >"$result/input-check.log"
sha256sum -c lib.sha256 >"$result/library-check.log"
common=(fit --cache "$area/inputs/cache" --cache-storage resident --cache-backend operator --pheno "$area/inputs/large.tsv" --trait trait --folds-file "$area/inputs/large-folds.tsv" --score-prediction u --metric rmse --search-policy grid --strict-simplex --threads 8 --memory-mb 65536 --varcomp ai-reml --trace hutchinson --slq-reorth local --probe-solver lanczos --slq-depth 18 --slq-batch 4 --probe-seed 42 --mc-tol .025 --preconditioner nystrom --log-level debug --log-every 25)
case "$index" in
  0) order=(uniform legacy optimized);;
  1) order=(legacy optimized uniform);;
  2) order=(uniform optimized legacy);;
  *) exit 2;;
esac
for arm in "${order[@]}"; do
  exe=base
  extra=(--probes 8 --max-probes 8)
  if [[ $arm != uniform ]]; then
    extra=(--probes 4 --max-probes 4 --refine-probes 8 --refine-top 3 --refine-gap .01 --refine-budget 120 --likelihood-compare screened)
  fi
  if [[ $arm == optimized ]]; then
    exe=final
    extra+=(--review-policy competitive --final-fit-policy strict)
  fi
  # The release executable and digest are installed atomically from a tested build.
  # Waiting is outside all measured intervals.
  for ((i=0;i<720;i++)); do
    [[ -s bin/$exe.sha256 ]] && break
    sleep 60
  done
  sha256sum -c "bin/$exe.sha256" >>"$result/binary-check.log"
  dest="$result/$arm"
  mkdir "$dest"
  cmd=("$area/lib/ld-linux-x86-64.so.2" --library-path "$area/lib" "$area/bin/$exe" "${common[@]}" "${extra[@]}" --out "$dest/fit")
  printf '%q ' "${cmd[@]}" >"$dest/command.sh"
  printf '\n' >>"$dest/command.sh"
  rc=0
  /usr/bin/time -o "$dest/resources.tsv" -f '%e\t%U\t%S\t%M\t%I\t%O\t%x' "${cmd[@]}" >"$dest/stdout" 2>"$dest/stderr" || rc=$?
  echo "$rc" >"$dest/exit"
  if [[ $rc == 0 ]]; then
    test "$(wc -l < "$dest/fit/predictions.tsv")" -eq 150001
    sha256sum "$dest"/fit/{predictions,model,tuning,search}.tsv >"$dest/outputs.sha256"
  fi
done
for arm in "${order[@]}"; do test "$(cat "$result/$arm/exit")" = 0; done
