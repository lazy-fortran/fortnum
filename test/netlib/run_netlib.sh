#!/usr/bin/env bash
# Run the Reference-LAPACK BLAS and LAPACK test suites against fortnum_lapack77
# and report the failures that the reference library alone does not have.
#
# Usage: test/netlib/run_netlib.sh BUILD_DIR [WORK_DIR]
#
# BUILD_DIR is a configured fortnum CMake build. WORK_DIR (default
# BUILD_DIR/netlib) receives the pinned Reference-LAPACK release, which stays
# out of the repository. Routines fortnum does not provide come from the
# reference library, linked after fortnum, so every routine that
# fortnum_lapack77 exports is the one under test. Double and double-complex
# only, the precisions fortnum implements. Exit status 1 means at least one
# failure line that the reference run does not show.
set -euo pipefail

LAPACK_VERSION=3.12.1
LAPACK_SHA256=2ca6407a001a474d4d4d35f3a61550156050c48016d949f0da0529c0aa052422
LAPACK_URL=https://github.com/Reference-LAPACK/lapack/archive/refs/tags/v${LAPACK_VERSION}.tar.gz

sha256='shasum -a 256'
command -v shasum > /dev/null || sha256=sha256sum
build=$(cd "${1:?usage: run_netlib.sh BUILD_DIR [WORK_DIR]}" && pwd)
work=${2:-$build/netlib}
mkdir -p "$work"
work=$(cd "$work" && pwd)
jobs=${NETLIB_JOBS:-$(getconf _NPROCESSORS_ONLN)}

cmake --build "$build" --target fortnum_lapack77 > /dev/null
fc=$(sed -n 's/^CMAKE_Fortran_COMPILER:[A-Z]*=//p' "$build/CMakeCache.txt")
fortnum_libs="$build/lib/libfortnum_lapack77.a;$build/lib/libfortnum.a"
if [ -f "$build/lib/libfortgen_runtime.a" ]; then
    fortnum_libs="$fortnum_libs;$build/lib/libfortgen_runtime.a"
fi
fortnum_libs="$fortnum_libs;-fopenmp"

src=$work/lapack-$LAPACK_VERSION
if [ ! -d "$src" ]; then
    archive=$work/lapack-$LAPACK_VERSION.tar.gz
    curl -sSfL -o "$archive" "$LAPACK_URL"
    echo "$LAPACK_SHA256  $archive" | $sha256 -c - > /dev/null
    tar -xzf "$archive" -C "$work"
fi

common=(-G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_Fortran_COMPILER="$fc"
    -DBUILD_SINGLE=OFF -DBUILD_COMPLEX=OFF -DBUILD_DOUBLE=ON -DBUILD_COMPLEX16=ON
    -DBUILD_TESTING=ON -DLAPACK_TESTING_USE_PYTHON=OFF)

# Reference library and its test results, the baseline.
cmake -S "$src" -B "$work/reference" "${common[@]}" > /dev/null
cmake --build "$work/reference" -j "$jobs" > /dev/null
ctest --test-dir "$work/reference" -j "$jobs" > "$work/reference-ctest.log" 2>&1 || true
ref_lapack=$work/reference/lib/liblapack.a
ref_blas=$work/reference/lib/libblas.a

# The same LAPACK tests with fortnum linked ahead of the reference library.
cmake -S "$src" -B "$work/fortnum" "${common[@]}" \
    -DBLAS_LIBRARIES="$fortnum_libs;$ref_blas" \
    -DLAPACK_LIBRARIES="$fortnum_libs;$ref_lapack;$fortnum_libs;$ref_blas" > /dev/null
cmake --build "$work/fortnum" -j "$jobs" > /dev/null
ctest --test-dir "$work/fortnum" -j "$jobs" > "$work/fortnum-ctest.log" 2>&1 || true

# BLAS tests, which the reference build skips for an external BLAS.
IFS=';' read -r -a link <<< "$fortnum_libs"
for run in reference fortnum; do
    out=$work/$run/blas
    mkdir -p "$out"
    for p in d z; do
        for level in 1 2 3; do
            name=${p}blat$level
            if [ "$run" = fortnum ]; then
                "$fc" -O2 -frecursive -o "$out/x$name" "$src/BLAS/TESTING/$name.f" "${link[@]}" "$ref_blas"
            else
                "$fc" -O2 -frecursive -o "$out/x$name" "$src/BLAS/TESTING/$name.f" "$ref_blas"
            fi
            input=$src/BLAS/TESTING/$name.in
            if [ -f "$input" ]; then
                # The summary goes to its file on unit 7; gfortran refuses to
                # reopen the preconnected unit 6 that the input names.
                sed '2s/^6 /7 /' "$input" > "$out/$name.in"
                (cd "$out" && "./x$name" < "$name.in" > "$name.log" 2>&1) || true
            else
                (cd "$out" && "./x$name" > "$name.out" 2>&1) || true
            fi
        done
    done
done

# Failure lines: thresholds, error exits, wrong XERBLA calls and crashes.
failures() {
    local dir=$1
    (cd "$dir" && grep -aHE 'failed to pass|not detected|instead of|failed the tests|FAIL|FATAL|NOT CALLED|SUSPECT|runtime error|ERROR STOP|Error code' \
        TESTING/*.out blas/*.out blas/*.log 2>/dev/null) | sed -E 's/[-+]?[0-9]*\.[0-9]+([EeDd][-+]?[0-9]+)?//g' | sort -u
}
failures "$work/reference" > "$work/reference-failures.txt" || true
failures "$work/fortnum" > "$work/fortnum-failures.txt" || true
comm -13 "$work/reference-failures.txt" "$work/fortnum-failures.txt" > "$work/fortnum-only.txt"

for run in reference fortnum; do
    echo "== $run"
    python3 "$src/lapack_testing.py" -d "$work/$run/TESTING" -s 2>/dev/null | grep -E 'PRECISION|COMPLEX16|ALL' || true
done
echo "Failure lines only with fortnum ($work/fortnum-only.txt): $(wc -l < "$work/fortnum-only.txt")"
head -40 "$work/fortnum-only.txt"
[ ! -s "$work/fortnum-only.txt" ]
