#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=$PWD/runs/v046
exe="$d/final/build/fsblup"
python3 tools/v046_selection_stress.py "$exe" "$d/final/selection-stress" --require-flags
python3 tools/v046_selection.py "$exe" "$d/final/selection"
