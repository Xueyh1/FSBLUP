#!/bin/bash
# Archive the row-level benchmark objects, raw timings and model diagnostics.
set -eu
runs=$(realpath "$1")
dest=$(realpath -m "$2")
test ! -e "$dest"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
p="$runs/p2remote"
v="$runs/p2variance-remote"
mkdir -p "$tmp/panels" "$tmp/variance"
cp -R "$p/records/." "$tmp/panels/"
cp "$p"/{build.sha256,sha256,remote.slurm} "$tmp/panels/"
cp -R "$p/file-5702719" "$tmp/panels/syscalls"
for d in bounded paired-response interior positive-face original failed-5702573; do
    if [ -d "$v/$d" ]; then cp -R "$v/$d" "$tmp/variance/$d"; fi
done
cp "$v"/*.slurm "$v"/*.sha256 "$v"/{sha256,job-status.tsv} "$tmp/variance/"
cp "$runs"/p2life-36105.{err,tsv} "$tmp/"
(cd "$tmp" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum >SHA256SUMS)
tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cJf "$dest" -C "$tmp" .
