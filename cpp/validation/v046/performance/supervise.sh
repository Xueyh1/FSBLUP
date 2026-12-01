#!/bin/bash
# Submit afterany:<wide-job>. Numerical rejection is an experimental outcome.
set -eu
r=$PWD/runs/v046
expected=${1:?terminal wide job}
exec 9>"$r/p4-recovery.lock"
flock 9
[[ "$(cat "$r/wide-pair-job")" == "$expected" ]] || exit 0
state=$(sacct -nX -P -j "$expected" --format=State | head -n1)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 tools/v046_perf_report.py "$r" "$r/p4-live" --receipts
case "$state" in
    NODE_FAIL*|BOOT_FAIL*|PREEMPTED*)
        sacct -P -j "$expected" --format=JobID,State,Start,End,Elapsed,ExitCode,MaxRSS >"$r/p4-node-$expected.tsv"
        next=$(sbatch --parsable --requeue -n1 -c16 --mem=68G -J fs046-pair-wide -o "$r/pair-wide-%j.log" validation/v046/performance/pairs.sh wide)
        echo "$next" >"$r/wide-pair-job"
        supervisor=$(sbatch --parsable -n1 -c1 --mem=1000M --dependency="afterany:$next" -J fs046-recover -o "$r/p4-recover-%j.log" validation/v046/performance/supervise.sh "$next")
        echo "$supervisor" >"$r/p4-supervisor-job"
        ;;
    *)
        echo "$expected $state" >"$r/p4-terminal"
        ;;
esac
