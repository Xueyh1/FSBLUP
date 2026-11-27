#!/bin/bash
set -eu
exe=$(realpath "$1"); out=$(realpath -m "$2"); mkdir "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
failed=0
for name in allele_orientation allele_strict replay_opposite_faces replay_fold_renaming score_targets pedigree_panel audit_panel_targets; do
  script=$name; args=("$exe" "$out/$name")
  if [[ $name == allele_strict ]]; then script=allele_orientation; args+=(--snps 48 --alpha .02 --pd-policy strict); fi
  if [[ $name == audit_panel_targets ]]; then args=("$exe" "$PWD" "$out/$name"); fi
  rc=0; python3 "validation/v044/replay/$script.py" "${args[@]}" >"$out/$name.log" 2>&1 || rc=$?
  echo "$name $rc" >>"$out/exits.txt"
  if [[ $rc != 0 ]]; then failed=1; fi
done
exit "$failed"
