#!/bin/bash
# Configure the SSH destination (including any key) in the user's SSH config.
# Use a new experiment directory; this launcher refuses to overwrite an existing run.
set -euo pipefail
host=${1:?SSH host alias}
area=${2:?absolute remote experiment directory}
input=$(realpath "${3:?A-150000-50000-9 input directory}")
base=$(realpath "${4:?fresh baseline ELF}")
final=$(realpath "${5:?verified installed release ELF}")
[[ $area =~ ^/[A-Za-z0-9_./-]+$ && $host != -* ]]
launcher=$(realpath "$(dirname "$0")/wide.slurm")
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp"/{bin,lib}
cp "$base" "$tmp/bin/base"
cp "$final" "$tmp/bin/final"
for exe in "$base" "$final"; do
  while read -r library; do
    dest="$tmp/lib/${library##*/}"
    if test -f "$dest"; then cmp "$library" "$dest"; else cp -L "$library" "$dest"; fi
  done < <(ldd "$exe" | awk '/=> \//{print $3} /ld-linux/{print $1}')
done
(cd "$tmp"; sha256sum bin/base >bin/base.sha256; sha256sum bin/final >bin/final.sha256; sha256sum lib/* >lib.sha256)
(cd "$input"; sha256sum large.tsv large-folds.tsv cache/*) >"$tmp/wide-inputs.sha256"
ssh "$host" "set -eu; mkdir '$area'; mkdir '$area/inputs' '$area/logs'"
rsync -a "$tmp/bin" "$tmp/lib" "$tmp/lib.sha256" "$launcher" "$host:$area/"
rsync -a "$input/cache" "$input/large.tsv" "$input/large-folds.tsv" "$tmp/wide-inputs.sha256" "$host:$area/inputs/"
ssh "$host" "set -eu; cd '$area'; for i in 0 1 2; do sbatch --parsable --job-name=fs047-w\$i --output='$area/logs/wide-%j.log' wide.slurm '$area' \$i; done"
