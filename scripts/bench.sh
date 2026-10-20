#!/bin/sh
# Single-thread benchmarks. Writes results_bench.txt (set RESULTS_DIR to redirect).
set -e
cd "$(dirname "$0")/.."
if [ -z "$PYTHON" ]; then
  [ -d .venv ] || { python3 -m venv .venv && .venv/bin/pip install -q -r requirements.txt; }
  PYTHON=.venv/bin/python
fi
OUT=${RESULTS_DIR:-.}
mkdir -p "$OUT"
gcc -O3 -mpclmul -msse4.1 -fPIC -shared -o libgf64.so gf64.c
"$PYTHON" bench.py | tee "$OUT/results_bench.txt"
