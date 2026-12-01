#!/bin/bash
# Package a reviewed commit, compare the installed ELF, then replay the public example.
set -eu
runs=$(realpath "${1:?runs directory}")
out=$(realpath -m "${2:?output directory}")
revision=${3:?reviewed revision}
ubi=$(realpath "${4:?UBI 9 root}")
official=$(realpath "${5:?official example directory}")
mkdir -p "$out"
mkdir -p "$out/checks"
scratch=$(mktemp -d "$out/checks/package.XXXXXX")
git -C "$(git rev-parse --show-toplevel)" archive "$revision" cpp R LICENSE.md | tar -xf - -C "$scratch"
bash "$scratch/cpp/tools/package.sh" "$runs/final/build" "$out" >"$scratch/package.log"
name=fsblup-0.4.6-linux-x86_64-glibc2.34
tar -xOzf "$out/$name.tar.gz" "$name/bin/fsblup" | sha256sum >"$scratch/bin.sha256"
test "$(cut -d' ' -f1 "$scratch/bin.sha256")" = "$(cut -d' ' -f1 validation/v046/installed-ELF.sha256)"
bash "$scratch/cpp/tools/clean-smoke.sh" "$ubi" "$out/$name.tar.gz" "$scratch/smoke" "$official" "$runs/R-reference/masked.tsv" >"$scratch/smoke.log" 2>&1
for f in model.tsv predictions.tsv K.tsv; do cmp "$runs/final/clean/official/$f" "$scratch/smoke/official/$f"; done
# Materialise an independent baseline for patch applicability.
repo=$(git rev-parse --show-toplevel)
git -C "$repo" diff --binary 8a66d1c "$revision" >"$out/fsblup-0.4.6-from-8a66d1c.patch"
git -C "$repo" format-patch --binary --stdout --no-signature "8a66d1c..$revision" >"$out/fsblup-0.4.6-series.mbox"
git clone -q --shared --no-checkout "$repo" "$scratch/replay"
git -C "$scratch/replay" checkout -q --detach 8a66d1c
git -C "$scratch/replay" apply --check "$out/fsblup-0.4.6-from-8a66d1c.patch"
git -C "$scratch/replay" -c user.name=Codex -c user.email=codex@localhost am -q "$out/fsblup-0.4.6-series.mbox" >"$scratch/series.log" 2>&1
git -C "$scratch/replay" diff --exit-code "$revision" HEAD
(cd "$out" && sha256sum -c "$name.tar.gz.sha256")
echo "$revision" >"$scratch/verified-revision"
