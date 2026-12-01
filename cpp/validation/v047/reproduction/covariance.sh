#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
old=$(realpath "$1"); new=$(realpath "$2"); d=$(realpath -m "$3")
mkdir "$d"
for v in old new; do
  e=$old; flags=()
  if [[ $v == new ]]; then e=$new; flags=(--require-impact); fi
  python3 validation/v043/replay/connected_c.py "$e" "$d/$v-components" >"$d/$v-components.log"
  python3 tools/v047_covariance_oracle.py "$e" "$d/$v-components" "$d/$v-C" "${flags[@]}"
  python3 tools/v046_selection_stress.py "$e" "$d/$v-B" --require-flags
  python3 tests/prospective.py "$e" "$d/$v-forward.tsv"
done
bash validation/v046/reproduction/masked-fpkm.sh "$old" "$new" "$d/fpkm"
