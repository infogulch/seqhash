"""Parts 2-3: orders of length-2 words and a sample of longer words;
smoothness / small-order search; identity checks."""
import json, time, os, sys, random, struct
from collections import Counter, defaultdict
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from attacks.orders import *

rng = random.Random(2026)
results = {}

# ---------- length 2 exhaustive ----------
print("=== All 65536 length-2 words ===")
t0 = time.time()
types = Counter(); orders = []; projs = []; split_ords = []; irr_ords = []; rep_ords = []
smallest = []  # (order, word_hex, type, proj)
smooth_hits = []  # order dividing 2^32-1 or other small
DIV_2_32_M1 = (1 << 32) - 1          # 3*5*17*257*65537
DIV_2_16_M1 = (1 << 16) - 1
DIV_SMOOTH41 = 3*5*17*257*641*65537  # ~2^41.3 (user's mislabeled "2^32-1")
DIV_SMALL_PROJ = 274177               # small factor of q+1

for a in range(256):
    for b in range(256):
        w = bytes([a, b])
        M = h(w)
        typ = charpoly_type(M)
        types[typ] += 1
        if typ == "scalar":
            # only possible if product is scalar - rare
            ord_ = mat_order(M); po = 1
        elif typ == "irreducible":
            ord_ = mat_order(M); po = projective_order(M)
            irr_ords.append(ord_)
        elif typ == "split":
            ord_ = mat_order(M); po = projective_order(M)
            split_ords.append(ord_)
        else:
            ord_ = mat_order(M); po = projective_order(M)
            rep_ords.append(ord_)
        orders.append(ord_); projs.append(po)
        if ord_ < (1 << 48) or (typ == "split" and ord_ <= DIV_SMOOTH41) or po <= DIV_SMALL_PROJ:
            smooth_hits.append(dict(w=w.hex(), type=typ, order=ord_, proj=po))
        if len(smallest) < 20 or ord_ < smallest[-1][0]:
            smallest.append((ord_, w.hex(), typ, po))
            smallest.sort(); smallest = smallest[:20]
print(f"done in {time.time()-t0:.1f}s")
print("charpoly types:", dict(types))
print("split fraction: %.4f" % (types["split"]/65536))
print("irreducible fraction: %.4f" % (types["irreducible"]/65536))
print("repeated fraction: %.4f" % (types["repeated"]/65536))
print("scalar fraction: %.4f" % (types["scalar"]/65536))
summarize_orders(orders, "len2.order")
if split_ords:
    print("split only:"); summarize_orders(split_ords, "len2.split.order")
if irr_ords:
    print("irr only:"); summarize_orders(irr_ords, "len2.irr.order")
print("\n20 smallest orders among len-2:")
for o,w,t,p in smallest:
    print(f"  order~2^{bitlen(o):.2f} ({o}) type={t} proj={p} word={w}")
print(f"\nsmooth/small hits (order|2^41.3-smooth or proj<=274177 or order<2^48): {len(smooth_hits)}")
for r in sorted(smooth_hits, key=lambda r: r["order"])[:30]:
    print(" ", r)

# How many split words have order | (2^32-1)?
n_div_32 = sum(1 for o in split_ords if (DIV_2_32_M1 % o == 0) or (o and DIV_2_32_M1 % o == 0))
# better: order divides 2^32-1
n_ord_div_32 = sum(1 for o in split_ords if DIV_2_32_M1 % o == 0) if False else sum(1 for o in split_ords if o and DIV_2_32_M1 % o == 0)
# Wait: "order divides N" means N % order == 0
n_ord_div_32 = sum(1 for o in split_ords if o and DIV_2_32_M1 % o == 0)
n_ord_div_16 = sum(1 for o in split_ords if o and DIV_2_16_M1 % o == 0)
n_ord_div_sm = sum(1 for o in split_ords if o and DIV_SMOOTH41 % o == 0)
print(f"\nsplit words whose order divides 2^16-1: {n_ord_div_16}/{len(split_ords)}")
print(f"split words whose order divides 2^32-1: {n_ord_div_32}/{len(split_ords)}")
print(f"split words whose order divides 3*5*17*257*641*65537 (~2^41.3): {n_ord_div_sm}/{len(split_ords)}")
# Also: eigenvalues in F_{2^32} means order | (2^32-1) for BOTH eigenvalues, so matrix order | (2^32-1)
# For projective small:
n_proj_small = sum(1 for p in projs if p <= DIV_SMALL_PROJ)
n_proj_274177 = sum(1 for p in projs if p == DIV_SMALL_PROJ or (p and DIV_SMALL_PROJ % p == 0))
print(f"words with proj order | 274177 (or =): {n_proj_274177}")

results["len2"] = dict(types=dict(types), n=65536,
    min_order=min(orders), min_order_bits=bitlen(min(orders)),
    min_split_order=min(split_ords) if split_ords else None,
    n_ord_div_2_16_m1=n_ord_div_16, n_ord_div_2_32_m1=n_ord_div_32,
    n_ord_div_smooth41=n_ord_div_sm, smooth_hits=smooth_hits[:50],
    smallest=[{"order":o,"bits":bitlen(o),"word":w,"type":t,"proj":p} for o,w,t,p in smallest])

# ---------- identity checks on a few concrete words ----------
print("\n=== Identity checks (fast exp) ===")
# pick a few split and irr words
split_ex = irr_ex = None
for a in range(256):
    for b in range(256):
        M = h(bytes([a,b])); typ = charpoly_type(M)
        if typ == "split" and split_ex is None: split_ex = (bytes([a,b]), M)
        if typ == "irreducible" and irr_ex is None: irr_ex = (bytes([a,b]), M)
        if split_ex and irr_ex: break
    if split_ex and irr_ex: break

w, M = split_ex
t0 = time.time()
Mp = mat_pow(M, QM1)
print(f"split word {w.hex()}: H(w)^(q-1) == I ? {is_I(Mp)}  ({time.time()-t0:.3f}s)")
assert is_I(Mp)
w, M = irr_ex
t0 = time.time()
Mp = mat_pow(M, Q2M1)
print(f"irr word {w.hex()}: H(w)^(q^2-1) == I ? {is_I(Mp)}  ({time.time()-t0:.3f}s)")
assert is_I(Mp)
t0 = time.time()
Mp = mat_pow(M, QP1)
d = det_bytes(M)
print(f"irr word: H(w)^(q+1) == det*I ? {Mp == sh.ser((d,0,0,d))}  ({time.time()-t0:.3f}s)")
assert Mp == sh.ser((d,0,0,d))
# also verify for a generator
M = sh.ser(sh.table()[0]); d = det_bytes(M)
assert mat_pow(M, QP1) == sh.ser((d,0,0,d))
assert is_I(mat_pow(M, Q2M1))
print("generator M_0: same identities OK")
results["identities_ok"] = True

# ---------- sample longer words ----------
print("\n=== Random sample of words length 3..8 (1e6 total) ===")
SAMPLE = 1_000_000
types2 = Counter(); min_by_len = {}; smooth2 = []
t0 = time.time()
# For speed: only compute full order when type is split/repeated (candidate for smaller orders),
# or when we want stats. For irr, order is huge; just record type + check if proj is small.
n_ord_div_32 = n_ord_div_16 = n_ord_div_sm = 0
n_split = 0
smallest_long = []
for i in range(SAMPLE):
    L = 3 + (i % 6)  # balanced across 3..8
    w = bytes(rng.getrandbits(8) for _ in range(L))
    M = h(w)
    typ = charpoly_type(M)
    types2[typ] += 1
    if typ == "split":
        n_split += 1
        ord_ = mat_order(M)
        if DIV_2_16_M1 % ord_ == 0: n_ord_div_16 += 1
        if DIV_2_32_M1 % ord_ == 0: n_ord_div_32 += 1
        if DIV_SMOOTH41 % ord_ == 0: n_ord_div_sm += 1
        if ord_ < (1 << 40):
            smooth2.append(dict(w=w.hex(), L=L, type=typ, order=ord_, bits=bitlen(ord_)))
        if len(smallest_long) < 15 or ord_ < smallest_long[-1][0]:
            smallest_long.append((ord_, w.hex(), L, typ))
            smallest_long.sort(); smallest_long = smallest_long[:15]
    elif typ == "repeated":
        ord_ = mat_order(M)
        if ord_ < (1 << 40):
            smooth2.append(dict(w=w.hex(), L=L, type=typ, order=ord_, bits=bitlen(ord_)))
        if len(smallest_long) < 15 or ord_ < smallest_long[-1][0]:
            smallest_long.append((ord_, w.hex(), L, typ))
            smallest_long.sort(); smallest_long = smallest_long[:15]
    elif typ == "scalar":
        ord_ = mat_order(M)
        smooth2.append(dict(w=w.hex(), L=L, type=typ, order=ord_, bits=bitlen(ord_)))
    # irr: skip full order (always ~2^128); check proj divides small factor?
    else:
        # cheap: M^274177 scalar?
        if is_scalar(mat_pow64(M, DIV_SMALL_PROJ)):
            po = projective_order(M)
            smooth2.append(dict(w=w.hex(), L=L, type=typ, proj=po, bits=bitlen(po)))
    if (i+1) % 200000 == 0:
        print(f"  ... {i+1}/{SAMPLE}  elapsed {time.time()-t0:.1f}s  types so far {dict(types2)}")

print(f"done in {time.time()-t0:.1f}s")
print("types:", dict(types2))
print(f"split: {n_split}/{SAMPLE} = {n_split/SAMPLE:.4f}")
print(f"among split: order|2^16-1: {n_ord_div_16}, order|2^32-1: {n_ord_div_32}, order|~2^41.3-smooth: {n_ord_div_sm}")
print("smallest orders among split/repeated in sample:")
for o,w,L,t in smallest_long:
    print(f"  order~2^{bitlen(o):.2f} ({o}) L={L} type={t} word={w}")
print(f"smooth/small hits: {len(smooth2)}")
for r in smooth2[:20]:
    print(" ", r)

results["sample"] = dict(n=SAMPLE, types=dict(types2), n_split=n_split,
    n_ord_div_2_16_m1=n_ord_div_16, n_ord_div_2_32_m1=n_ord_div_32,
    n_ord_div_smooth41=n_ord_div_sm, smooth_hits=smooth2[:50],
    smallest=[{"order":o,"bits":bitlen(o),"word":w,"L":L,"type":t} for o,w,L,t in smallest_long])

json.dump(results, open("attacks/results_words.json","w"), indent=1)
print("\nwrote attacks/results_words.json")
