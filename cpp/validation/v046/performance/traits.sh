#!/bin/bash
set -eu
r=$PWD/runs/v046; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -std=c++17 -O2 -DARMA_DONT_USE_WRAPPER -DARMA_DONT_USE_OPENMP -DARMA_DONT_USE_SUPERLU -I"$r/final/cpp/src" -I.deps/include tools/v046_trait_plan.cpp "$r/final/build/libfsblup_core.a" -lcrypto -lopenblasp -pthread -o "$r/final/trait_plan"
python3 tools/v046_performance.py "$r/final/build/fsblup" "$r/final/trait_plan" "$PWD/runs/v045/before/setup" "$r/bench-medium/cache" "$r/final/performance"
