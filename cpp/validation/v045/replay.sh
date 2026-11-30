#!/bin/bash
set -eu
exe=$(realpath "$1"); out=$(realpath -m "$2"); src="$PWD/validation/v045/replay"
mkdir "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run() {
    local name=$1; shift
    local status=0
    "$@" >"$out/$name.log" 2>&1 || status=$?
    echo "$name $status" >>"$out/exits.txt"
    return "$status"
}
run hidden python3 "$src/hidden_reml.py" "$exe" "$out/hidden"
run certificate python3 "$src/certify_fast.py"
run calibration python3 "$src/replay_b_calibration.py" "$exe" "$out/calibration"
run second python3 "$src/mode_b_calibration.py" "$exe" "$out/second"
run founders python3 "$src/identifiability_size.py" "$exe" "$out/founders"
run reassign python3 "$src/candidate_environment.py" "$exe" "$PWD" "$out/environment"
for seed in 19 42 71; do
    for setting in genetic environment; do
        cohort="$out/availability-$seed-$setting"
        run "cohort-$seed-$setting" python3 "$src/availability.py" "$exe" "$PWD" "$cohort" --seed "$seed" --setting "$setting"
        run "menu-$seed-$setting" python3 "$src/replay_nested_menu.py" "$exe" "$cohort" "$out/menu-$seed-$setting"
    done
done
run embargo python3 "$src/embargo_check.py" "$exe" "$out/availability-19-environment" "$out/embargo"
run setup python3 "$src/replay_pedigree_setup.py" "$exe" "$out/setup" --width 256 --generations 16 --families 96 --litter 16 --repeats 5
if [[ -n "${3:-}" ]]; then
    run paired python3 "$src/compare_pedigree_setup.py" "$exe" "$(realpath "$3")" "$out/setup" "$out/paired" --repeats 5
fi
