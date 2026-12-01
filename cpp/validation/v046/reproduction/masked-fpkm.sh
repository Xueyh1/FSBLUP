#!/bin/bash
set -eu
old=$(realpath "$1");new=$(realpath "$2");run=$(realpath -m "$3"); mkdir "$run"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 validation/v045/replay/replay_b_calibration.py "$old" "$run/calibration" >"$run/generator.log" 2>&1
PYTHONPATH="$PWD/tools" python3 - "$run" <<'PY'
import sys
from pathlib import Path
from v044_selection import generate
p=Path(sys.argv[1])/"availability-19-environment";p.mkdir()
generate(p,19,"environment")
PY
python3 tools/v045_assays.py "$old" "$run" "$run/old"
python3 tools/v045_assays.py "$new" "$run" "$run/new"
cmp "$run/old/summary.tsv" "$run/new/summary.tsv"
