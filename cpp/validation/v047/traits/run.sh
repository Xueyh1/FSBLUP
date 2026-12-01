#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=8G
#SBATCH --time=04:00:00
set -eu
cd "${SLURM_SUBMIT_DIR:-$PWD}"
prior=$(realpath "$1")
current=$(realpath "$2")
out=$(realpath -m "$3")
mkdir "$out"
{
    date -Is
    hostname
    lscpu
    taskset -pc $$
    if [ -n "${SLURM_JOB_ID:-}" ]; then scontrol show job "$SLURM_JOB_ID"; fi
    c++ --version
    sha256sum tools/v047_trait_bench.cpp tools/v047_trait_grid.py tools/v043_panel.py \
        "$prior/build/libfsblup_core.a" "$current/build/libfsblup_core.a" "$current/build/fsblup"
} >"$out/environment.log"
inc=$(sed -n 's/^ARMADILLO_INCLUDE_DIR:PATH=//p' "$current/build/CMakeCache.txt")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for version in prior current; do
    srcdir=${!version}
    flags=()
    if [ "$version" = prior ]; then flags=(-DFSBLUP_PRIOR_API); fi
    c++ -O3 -DNDEBUG -std=c++17 -DARMA_DONT_USE_OPENMP -DARMA_DONT_USE_WRAPPER -DARMA_DONT_USE_SUPERLU \
        "${flags[@]}" -I"$inc" -I"$srcdir/cpp/src" tools/v047_trait_bench.cpp \
        "$srcdir/build/libfsblup_core.a" -lopenblasp -lcrypto -lpthread -o "$out/$version"
done
python3 tools/v047_trait_grid.py "$out/prior" "$out/current" "$current/build/fsblup" "$out/grid"
