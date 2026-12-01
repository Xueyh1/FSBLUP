#!/bin/bash
set -eu
release=$(realpath "${1:?release audit directory}")
rootfs=$(realpath "${2:?UBI 9 minimal rootfs}")
official=$(realpath "${3:?official A/G/O directory}")
ref=$(realpath "${4:?fresh independent R results including masked.tsv}")
out=$(realpath -m "${5:?new package verification directory}")
mkdir "$out"
cd "$release/cpp"
bash tools/package.sh "$release/build" "$out"
archives=("$out"/fsblup-*-linux-x86_64-glibc2.34.tar.gz)
test "${#archives[@]}" = 1
archive=${archives[0]}
(cd "$out" && sha256sum -c "$(basename "$archive").sha256")
cmake --install "$release/build" --prefix "$out/install"
tar --to-stdout -xzf "$archive" "$(basename "$archive" .tar.gz)/bin/fsblup" | cmp - "$out/install/bin/fsblup"
sha256sum "$out/install/bin/fsblup" >"$out/installed.sha256"
bash tools/clean-smoke.sh "$rootfs" "$archive" "$out/clean" "$official" "$ref/masked.tsv"
OPENBLAS_NUM_THREADS=1 python3 tools/nearpd_compare.py "$ref" "$out/clean/official" >"$out/official.json"
