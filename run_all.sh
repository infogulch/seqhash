#!/bin/sh
# Local all-in-one: correctness suite, then benchmarks.
set -e
cd "$(dirname "$0")"
scripts/test.sh
scripts/bench.sh
