#!/usr/bin/env bash
# ODR check (PLAN.md P-03): headers must not define non-inline functions or variables.
#
#   tools/ci/check_odr.sh [extra compiler flags]
#       links two translation units that both include every umbrella header.
#   GEDLIB_ROOT=/path/to/gedlib tools/ci/check_odr.sh --gedlib [extra compiler flags]
#       compiles one translation unit with -DGEDLIB and fails if it defines a strong (non-inline) symbol
#       outside GEDLIB itself. A plain two-TU link cannot be used with GEDLIB because GEDLIB's own
#       headers (namespaces ged::, liblsap::) are single-TU only.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
CXX="${CXX:-g++}"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
A="$ROOT/Google_tests/link/link_tu_a.cpp"
B="$ROOT/Google_tests/link/link_tu_b.cpp"

if [ "${1:-}" = "--gedlib" ]; then
    shift
    : "${GEDLIB_ROOT:?set GEDLIB_ROOT to the gedlib checkout}"
    G="$GEDLIB_ROOT"
    BOOST_INC=()
    # prefer an extracted boost next to gedlib (ext/boost); otherwise use the system boost
    if [ -d "$G/ext/boost/boost" ]; then BOOST_INC=(-I"$G/ext/boost"); fi
    GEDLIB_FLAGS=(-DGEDLIB -I"$G" "${BOOST_INC[@]}" -I"$G/ext/eigen.3.3.4/Eigen" -I"$G/ext/nomad.3.8.1/src"
                  -I"$G/ext/nomad.3.8.1/ext/sgtelib/src" -I"$G/ext/lsape.5/cpp/include" -I"$G/ext/libsvm.3.22"
                  -I"$G/ext/fann.2.2.0/include")
    # old Eigen/Boost headers trip newer compilers' template-body checks; silence warnings from them
    EXTRA=(-w)
    if "$CXX" -Wno-template-body -x c++ -fsyntax-only /dev/null 2>/dev/null; then EXTRA+=(-Wno-template-body); fi
    "$CXX" -std=c++20 -O0 "${EXTRA[@]}" -I"$ROOT/include" "${GEDLIB_FLAGS[@]}" "$@" -c "$A" -o "$WORK/a.o"
    # strong symbols, by mangled name; drop GEDLIB's own (namespaces ged:: and liblsap::) and the test's
    strong=$(nm --defined-only "$WORK/a.o" | awk '$2 ~ /^[TDBR]$/ { print $3 }' \
             | grep -v -E '^_Z[A-Z]{0,4}(3ged|7liblsap)' | grep -v -E '^(main|_Z9link_tu_bv)$' | c++filt || true)
    if [ -n "$strong" ]; then
        echo "non-inline libGraph definitions with -DGEDLIB (would break a multi-TU link):"
        echo "$strong"
        exit 1
    fi
    echo "OK: no strong libGraph symbols with -DGEDLIB"
    exit 0
fi

"$CXX" -std=c++20 -O0 -I"$ROOT/include" "$@" -c "$A" -o "$WORK/a.o"
"$CXX" -std=c++20 -O0 -I"$ROOT/include" "$@" -c "$B" -o "$WORK/b.o"
if ! "$CXX" "$WORK/a.o" "$WORK/b.o" "$@" -o "$WORK/ab" 2> "$WORK/link.log"; then
    grep -o 'multiple definition of `[^'"'"']*' "$WORK/link.log" | sort -u | c++filt || cat "$WORK/link.log"
    exit 1
fi
"$WORK/ab"
echo "OK: two translation units link"
