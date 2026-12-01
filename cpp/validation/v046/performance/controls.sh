#!/bin/bash
set -eu
r=$PWD/runs/v046; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -std=c++17 -O1 -DARMA_DONT_USE_WRAPPER -DARMA_DONT_USE_OPENMP -DARMA_DONT_USE_SUPERLU -I"$r/final/cpp/src" -I.deps/include tools/v045_setup_check.cpp "$r/final/build/libfsblup_core.a" -lcrypto -lopenblasp -pthread -o "$r/final/setup-proof"
python3 tools/v046_parent_math.py "$r/base/build/fsblup" "$r/final/build/fsblup" "$r/final/setup-proof" "$r/final/parent-oracle"
for name in base final; do python3 validation/v043/replay/connected_c.py "$r/$name/build/fsblup" "$r/$name/c-component"; done
