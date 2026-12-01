#!/bin/bash
#SBATCH --partition=Cnode
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1
#SBATCH --mem=2G --time=00:20:00
set -eu
area=$1
grid=$2
root="$area/trait-panels"
cd "$root"
out="file-$SLURM_JOB_ID"
mkdir "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
loader=("$area/lib/ld-linux-x86-64.so.2" --library-path "$area/lib")
{ hostname; date -Is; taskset -pc $$; strace -V; } >"$out/environment.log"
for arm in prior current; do
    command=("${loader[@]}" "$root/$arm" "$root/$grid/grid/cache" "$root/$out/$arm" stream 1 1 independent)
    printf '%q ' "${command[@]}" >"$out/$arm.command"
    srun --ntasks=1 --cpus-per-task=1 --cpu-bind=cores strace -f -T -o "$out/$arm.trace" -e trace=file,read,lseek,close "${command[@]}"
    gzip "$out/$arm.trace"
done
