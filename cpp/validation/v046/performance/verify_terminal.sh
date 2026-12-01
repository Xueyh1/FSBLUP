#!/bin/bash
# Audit all recorded arms after recovery/requeue protection has finished.
set -eu
r=$PWD/runs/v046
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
if ! test -f "$r/p4-terminal"; then
    follow=$(cat "$r/p4-supervisor-job")
    if [[ $follow != "${1:?expected supervisor ID}" ]]; then
        child=$(sbatch --parsable -n1 -c1 --mem=1500M --dependency="afterany:$follow" -J fs046-prfaudit -o "$r/ind-audit-%j.log" validation/v046/performance/verify_terminal.sh "$follow")
        echo "$child" >"$r/independent-wide-job"
        exit 0
    fi
    echo "Supervisor returned without a program terminal state. See $r/p4-recover-$follow.log"; exit 1
fi
python3 tools/v046_perf_report.py "$r" "$r/p4-live" --receipts
current=$(cat "$r/paired-wide/latest")/work
for w in "$r"/paired-wide/attempt-*/work; do
    test -s "$w/runs.tsv" || continue
    name=$(basename "$(dirname "$w")")
    options=()
    if [[ $w == "$current" ]]; then options+=(--expected-pairs 3); fi
    python3 tools/v046_verify_pairs.py "$w" "$r/independent-wide/$name" "${options[@]}"
done
test -s "$current/runs.tsv"
cat "$r/p4-terminal" >"$r/independent-wide-terminal"
