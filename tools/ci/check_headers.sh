#!/usr/bin/env bash
# Per-header self-containment check (PLAN.md P-07): every header in include/ must compile as the first
# and only include of a translation unit. Extra arguments are passed to the compiler, e.g.
#   tools/ci/check_headers.sh            # without OpenMP
#   tools/ci/check_headers.sh -fopenmp   # with OpenMP
# The GEDLIB wrapper is checked without GEDLIB here (it must then be empty); see check_odr.sh for GEDLIB.
set -u
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
CXX="${CXX:-g++}"
cd "$ROOT/include"
fail=0
count=0
while IFS= read -r header; do
    count=$((count + 1))
    if ! out=$(printf '#include "%s"\n' "$header" | "$CXX" -std=c++20 -fsyntax-only -I"$ROOT/include" "$@" -x c++ - 2>&1); then
        echo "FAIL: $header"
        echo "$out" | grep -m 5 'error' || true
        fail=$((fail + 1))
    fi
done < <(find . -name '*.h' | sed 's|^\./||' | sort)
echo "checked $count headers, $fail failed"
[ "$fail" -eq 0 ]
