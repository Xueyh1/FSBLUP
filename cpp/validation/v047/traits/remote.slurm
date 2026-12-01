#!/bin/bash
#SBATCH --partition=Cnode
#SBATCH --exclude=cnode1001,cnode1010
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=04:00:00
set -eu
area=$1
root=$area/trait-panels
cd "$root"
if [[ ${2:-} != bound ]]; then
    exec srun --ntasks=1 --cpus-per-task=8 --cpu-bind=cores bash "$root/remote.slurm" "$area" bound
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export FSBLUP_LIBDIR="$area/lib" FSBLUP_LOADER="$area/lib/ld-linux-x86-64.so.2"
out="run-$SLURM_JOB_ID"
mkdir "$out"
{ date -Is; hostname; lscpu; taskset -pc $$; scontrol show job "$SLURM_JOB_ID"; } >"$out/environment.log"
sha256sum -c sha256 >"$out/input-check.log"
(cd "$area" && sha256sum -c lib.sha256 && sha256sum -c bin/final.sha256) >>"$out/input-check.log"
"$HOME/miniconda3/envs/boltlmm/bin/python" v047_trait_grid.py "$PWD/prior" "$PWD/current" "$area/bin/final" "$PWD/$out/grid"
