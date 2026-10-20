"""Check the test vectors published in docs/SPEC.md section 6 against both backends."""
import os, re, sys
import seqhash as m

INPUTS = {"empty": b"", "`0x00`": b"\x00", "`0x61` (`a`)": b"a", "`abc`": b"abc", "`hello world`": b"hello world"}
spec = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "docs", "SPEC.md")).read()
section = spec.split("## 6. Test vectors", 1)[1].split("\n## ", 1)[0]
rows = re.findall(r"^\| (.+?) \| `([0-9a-f]{64})` \|$", section, re.M)
found = {label: hexd for label, hexd in rows}
fail = 0
for label, data in INPUTS.items():
    want = found.get(label)
    got_c, got_py = m.h(data).hex(), m.ser(m.hash_py(data)).hex()
    ok = want is not None and got_c == want == got_py
    fail += not ok
    print("%-4s %-16s spec=%s c=%s py=%s" % ("ok" if ok else "FAIL", label, want, got_c, got_py))
if len(rows) != len(INPUTS):
    print("FAIL: expected %d vector rows in SPEC.md, found %d" % (len(INPUTS), len(rows))); fail += 1
sys.exit(1 if fail else 0)
