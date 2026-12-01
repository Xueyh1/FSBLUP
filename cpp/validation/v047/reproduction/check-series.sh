#!/bin/bash
# Exercise both handoff formats on the advertised public baseline in separate worktrees.
set -eu
root=$(git rev-parse --show-toplevel)
ref=$(git rev-parse "${1:?report commit}^{commit}")
prefix=$(realpath -m "${2:?path prefix for .patch and .mbox}")
dir=$(mktemp -d)
cleanup() {
 for path in "$dir"/diff "$dir"/series; do
   if [[ -e $path/.git ]]; then git -C "$root" worktree remove --force "$path"; fi
 done
 rmdir "$dir"
}
trap cleanup EXIT
base=19425fed5b7e069e181cfd3b49436c3ba983adb5
tree=$(git -C "$root" rev-parse "$ref^{tree}")
for form in diff series; do
 git -C "$root" worktree add -q --detach "$dir/$form" "$base"
done
git -C "$dir/diff" apply --check --binary "$prefix.patch"
git -C "$dir/diff" apply --index --whitespace=nowarn --binary "$prefix.patch"
test "$(git -C "$dir/diff" write-tree)" = "$tree"
git -C "$dir/series" -c user.name=Codex -c user.email=codex@localhost am --quiet --whitespace=nowarn "$prefix.mbox"
test "$(git -C "$dir/series" rev-parse 'HEAD^{tree}')" = "$tree"
printf '%s\t%s\n' "$ref" "$tree"
