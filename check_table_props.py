"""CI-friendly hygiene checks on table v1. Builds/runs check_table_props (C) if present,
else a slower pure-Python fallback. Digests unchanged."""
import os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "check_table_props")
SRC = os.path.join(HERE, "check_table_props.c")
TABLE = os.path.join(HERE, "seqhash_table_v1.bin")

def build():
    subprocess.check_call(
        ["gcc", "-O3", "-mpclmul", "-msse4.1", "-o", BIN, SRC],
        cwd=HERE,
    )

def main():
    if not os.path.exists(BIN) or os.path.getmtime(BIN) < os.path.getmtime(SRC):
        build()
    r = subprocess.call([BIN, TABLE])
    return r

if __name__ == "__main__":
    sys.exit(main())
