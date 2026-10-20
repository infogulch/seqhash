"""Part 1: exact orders of all 256 generators."""
import json, time, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from attacks.orders import *

out = []
t0 = time.time()
for b in range(256):
    M = sh.ser(sh.table()[b])
    typ = charpoly_type(M)
    assert typ == "irreducible", (b, typ)
    ord_ = mat_order(M)
    po = projective_order(M)
    dord = gf_order(det_bytes(M))
    # verify identities
    assert is_I(mat_pow(M, ord_))
    assert is_scalar(mat_pow(M, QP1))
    assert mat_pow(M, QP1) == sh.ser((det_bytes(M), 0, 0, det_bytes(M)))
    out.append(dict(b=b, order=ord_, order_bits=bitlen(ord_), proj=po, proj_bits=bitlen(po),
                    det_order=dord, det_bits=bitlen(dord)))
print(f"computed 256 generators in {time.time()-t0:.2f}s")

orders = [r["order"] for r in out]
projs = [r["proj"] for r in out]
dords = [r["det_order"] for r in out]
print("\n=== Multiplicative order ===")
s1 = summarize_orders(orders, "generators.order")
print("\n=== Projective order (divides q+1 = 274177 * 67280421310721) ===")
s2 = summarize_orders(projs, "generators.proj")
print("\n=== det order (in F_q^*) ===")
s3 = summarize_orders(dords, "generators.det")

# Any with order < 2^40?
tiny = [r for r in out if r["order"] < (1<<40)]
print(f"\ngenerators with order < 2^40: {len(tiny)}")
tiny_proj = [r for r in out if r["proj"] < (1<<30)]
print(f"generators with proj order < 2^30: {len(tiny_proj)}")
# Factor each order's cofactor relative to max
from collections import Counter
print("unique orders:", len(set(orders)), "unique proj:", len(set(projs)))
# How many have full order q^2-1?
full = sum(1 for o in orders if o == Q2M1)
print(f"full order q^2-1: {full}/256")
# Projective: full q+1?
fullp = sum(1 for o in projs if o == QP1)
print(f"full proj order q+1: {fullp}/256")
# Smallest few
print("\n10 smallest orders:")
for r in sorted(out, key=lambda r: r["order"])[:10]:
    print(f"  b={r['b']:3d} order~2^{r['order_bits']:.2f} ({r['order']}) proj~2^{r['proj_bits']:.2f} det~2^{r['det_bits']:.2f}")
print("\n10 smallest projective orders:")
for r in sorted(out, key=lambda r: r["proj"])[:10]:
    print(f"  b={r['b']:3d} proj={r['proj']} (~2^{r['proj_bits']:.2f}) order~2^{r['order_bits']:.2f}")

json.dump(dict(generators=out, summary=dict(order=s1, proj=s2, det=s3)),
          open("attacks/results_generators.json","w"))
print("\nwrote attacks/results_generators.json")
