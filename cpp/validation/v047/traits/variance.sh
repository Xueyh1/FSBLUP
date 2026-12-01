#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
set -eu
release=$(realpath "$1")
out=$(realpath -m "$2")
mkdir "$out"
inc=$(sed -n 's/^ARMADILLO_INCLUDE_DIR:PATH=//p' "$release/build/CMakeCache.txt")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
c++ -O3 -DNDEBUG -std=c++17 -DARMA_DONT_USE_OPENMP -DARMA_DONT_USE_WRAPPER -DARMA_DONT_USE_SUPERLU \
    -I"$inc" -I"$release/cpp/src" tools/v047_trait_variance.cpp "$release/build/libfsblup_core.a" \
    -lopenblasp -lcrypto -lpthread -o "$out/variance"
data="$release/cpp/tests/data"
"$release/build/fsblup" prepare --ped "$data/ped.tsv" --snp "$data/snp.tsv" --omics "$data/omics.tsv" --snp-format 2bit --memory-mb 128 --out "$out/cache"
sha256sum "$release/build/fsblup" "$out/variance" "$release/build/libfsblup_core.a" "$data"/{ped,snp,omics}.tsv >"$out/inputs.sha256"
"$out/variance" "$out/cache" "$out/results" >"$out/paired.tsv"
"$out/variance" "$out/cache" "$out/paired-responses" paired >"$out/paired-responses.tsv"
"$out/variance" "$out/cache" "$out/interior" interior >"$out/interior.tsv"
"$out/variance" "$out/cache" "$out/positive-face" positive-face >"$out/positive-face.tsv"
"$out/variance" "$out/cache" "$out/bounded" bounded >"$out/bounded.tsv"
