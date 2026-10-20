#!/bin/sh
# Correctness suite: build C helper, verify table, test vectors, core tests, reconciliation demo.
# Uses $PYTHON if set (CI); otherwise creates/uses ./.venv.
# Writes results_core.txt / results_recon.txt (set RESULTS_DIR to redirect).
set -e
cd "$(dirname "$0")/.."
if [ -z "$PYTHON" ]; then
  [ -d .venv ] || { python3 -m venv .venv && .venv/bin/pip install -q -r requirements.txt; }
  PYTHON=.venv/bin/python
fi
OUT=${RESULTS_DIR:-.}
mkdir -p "$OUT" build

echo "== build libgf64.so"
gcc -O3 -mpclmul -msse4.1 -fPIC -shared -o libgf64.so gf64.c

echo "== regenerate table v1 and compare with committed seqhash_table_v1.bin"
"$PYTHON" seqhash.py --gen-table build/seqhash_table_v1.regen.bin
a=$(sha256sum seqhash_table_v1.bin | cut -d' ' -f1)
b=$(sha256sum build/seqhash_table_v1.regen.bin | cut -d' ' -f1)
echo "committed $a"
echo "regen     $b"
[ "$a" = "$b" ] || { echo "table mismatch" >&2; exit 1; }

echo "== test vectors (docs/SPEC.md section 6)"
"$PYTHON" check_vectors.py

echo "== table hygiene (commuting pairs, girth > 4)"
"$PYTHON" check_table_props.py

echo "== test_core.py"
"$PYTHON" test_core.py | tee "$OUT/results_core.txt"

echo "== recon.py"
"$PYTHON" recon.py | tee "$OUT/results_recon.txt"

echo "== all tests passed"
