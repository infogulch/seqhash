"""Verify research/v2/test_vectors_v2.txt against seqhash127."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import seqhash127 as S

def main():
    path = os.path.join(HERE, "test_vectors_v2.txt")
    ok = 0
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        name, inp, dig = line.split()
        data = b"" if inp == "EMPTY" else bytes.fromhex(inp)
        got = S.h(data)
        exp = bytes.fromhex(dig)
        assert got == exp, (name, got.hex(), dig)
        assert S.ser(S.hash_py(data)) == got
        print("ok", name)
        ok += 1
    print("test_vectors_v2: %d vectors ok" % ok)
    return 0

if __name__ == "__main__":
    sys.exit(main())
