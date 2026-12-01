#!/bin/bash
set -eu
out=${1:?output TSV}
start=${2:-2026-12-01T00:00:00}
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
sacct -nXP -u "$USER" -S "$start" --format=JobID,JobName%45,State,Start,End,Elapsed,ExitCode,AllocCPUS,ReqMem >"$tmp"
awk -F'|' 'BEGIN { OFS="\t";print "job","name","state","start","end","elapsed","slurm_exit","cpus","memory" } $2 ~ /^fs046/ {print $1,$2,$3,$4,$5,$6,$7,$8,$9}' "$tmp" >"$out"
