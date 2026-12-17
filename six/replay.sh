#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
ulimit -c 0
jobs=${1:-1}
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || exit 2
work=$(mktemp -d "${TMPDIR:-/tmp}/pc90171.six.XXXXXXXX")
trap 'rm -f "$work"/cert "$work"/*.out "$work"/*.err "$work"/panels.dat; rmdir "$work"' EXIT
g++ --version | head -1
g++ -std=c++17 -march=native -O3 -fno-fast-math -ffp-contract=off cert.cpp -o "$work/cert"
"$work/cert"
pids=()
for ((j=0;j<jobs;j++)); do
 "$work/cert" $((20972+j)) 43020 "$jobs" >"$work/$j.out" 2>"$work/$j.err" &
 pids+=("$!")
done
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=1; done
cat "$work"/*.err >&2
test "$status" = 0
LC_ALL=C sort -n "$work"/*.out > "$work/panels.dat"
python3 summary.py "$work/panels.dat"
if [[ -n "${SAVE_PANELS:-}" ]]; then cp "$work/panels.dat" "$SAVE_PANELS"; fi
