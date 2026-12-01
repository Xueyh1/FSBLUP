#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=01:00:00
set -eu
mode=$1
root=$(realpath "$2")
out=$(realpath -m "$3")
revision=$4
mkdir "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 DEBUGINFOD_URLS=
git show "$revision:cpp/tests/trait_groups.cpp" >"$out/trait_groups.cpp"
src="$root/$mode"
inc=$(sed -n 's/^ARMADILLO_INCLUDE_DIR:PATH=//p' "$src/build/CMakeCache.txt")
cxx=clang++
flags=(-O1 -g -fno-omit-frame-pointer)
case "$mode" in
    release) cxx=g++; flags=(-O3 -DNDEBUG);;
    asan) flags+=(-fsanitize=address,undefined -fno-sanitize-recover=all)
        export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1;;
    tsan) flags+=(-fsanitize=thread); export TSAN_OPTIONS=halt_on_error=1;;
    lsan) flags+=(-fsanitize=leak); export LSAN_OPTIONS=detect_leaks=1:exitcode=23;;
    memcheck) cxx=g++; flags=(-O1 -g -gdwarf-4);;
    *) exit 2;;
esac
sha256sum "$src/build/libfsblup_core.a" "$src/build/fsblup" "$out/trait_groups.cpp" >"$out/source.sha256"
{ date -Is; hostname; taskset -pc $$; "$cxx" --version; } >"$out/platform.log"
"$cxx" "${flags[@]}" -std=c++17 -DARMA_DONT_USE_OPENMP -DARMA_DONT_USE_SUPERLU -DARMA_DONT_USE_WRAPPER \
    -I"$inc" -I"$src/cpp/src" "$out/trait_groups.cpp" "$src/build/libfsblup_core.a" -lopenblasp -lcrypto -pthread -o "$out/trait_groups"
sha256sum "$out/trait_groups" >"$out/test.sha256"
for cycles in 2 1000; do
    tool=()
    if [ "$mode" = memcheck ]; then
        tool=(valgrind --vgdb=no --tool=memcheck --leak-check=full --show-leak-kinds=definite,indirect \
            --errors-for-leak-kinds=definite,indirect --track-origins=yes --error-exitcode=99 --log-file="$out/vg-$cycles.log")
    fi
    /usr/bin/time -o "$out/time-$cycles.tsv" -f '%e\t%U\t%S\t%M\t%x' "${tool[@]}" "$out/trait_groups" "$src/cpp/tests/data" "$cycles" >"$out/sample-$cycles.tsv" 2>"$out/stderr-$cycles.log"
done
