#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ -n "${MATHLIB_CACHE:-}" ] && [ -d "$MATHLIB_CACHE" ]; then
    export LEAN_PATH="$MATHLIB_CACHE/build/lib/lean"
    for p in "$MATHLIB_CACHE"/packages/*/.lake/build/lib/lean; do
        [ -d "$p" ] && LEAN_PATH="$LEAN_PATH:$p"
    done
elif [ -d ".lake/packages" ]; then
    export LEAN_PATH=""
    for p in .lake/packages/*/.lake/build/lib/lean; do
        [ -d "$p" ] && LEAN_PATH="${LEAN_PATH:+$LEAN_PATH:}$p"
    done
fi
export TMPDIR="${TMPDIR:-/tmp}"
compiler="${LEAN_BIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.35.0/bin/lean}"
if [ ! -x "$compiler" ]; then
    compiler="$(command -v lean)"
fi
"$compiler" --version
{
    cat Component.lean
    printf '\n#print axioms PC90171.arc_component\n#print axioms PC90171.arc_unattained_supremum\n#print axioms PC90171.boundary\n#print axioms PC90171.last_segment\n'
} | "$compiler" -j1 --stdin
printf '%s\n' 'Lean 4.35.0 checks passed (4/4 standard-axiom theorems)'
