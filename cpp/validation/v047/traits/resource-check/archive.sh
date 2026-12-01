#!/bin/bash
set -eu
runs=$(realpath "$1")
dest=$(realpath -m "$2")
test ! -e "$dest"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/original" "$tmp/replays" "$tmp/checked"
cp "$runs/audit-final/memcheck/ctest.log" "$tmp/original/"
cp "$runs/audit-final/memcheck/memcheck/trait_group_test" "$tmp/original/wrapper.sh"
cp "$runs/audit-final/memcheck/source.sha" "$tmp/original/"
for file in "$runs/trait-leak-before"/*; do
    if file -b "$file" | grep -q '^ELF '; then continue; fi
    cp "$file" "$tmp/replays/"
done
r="$runs/trait-resource"
for mode in release asan tsan lsan memcheck; do
    mkdir "$tmp/checked/$mode"
    for file in "$r/$mode"/*; do
        if [ "$(basename "$file")" != trait_groups ]; then cp "$file" "$tmp/checked/$mode/"; fi
    done
    cp "$r/$mode.job" "$tmp/checked/$mode/"
done
cp -R "$r/asan-quarantine-off" "$tmp/checked/"
cp "$r/quarantine.sh" "$r/asan-quarantine-off.job" "$tmp/checked/asan-quarantine-off/"
cp "$r/accounting.tsv" "$tmp/"
(cd "$tmp" && find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum >SHA256SUMS)
tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cJf "$dest" -C "$tmp" .
