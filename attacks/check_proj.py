"""Investigate the surprising proj|274177 hits; also cost model numbers."""
import os, sys, random, math, json
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from attacks.orders import *

DIV = 274177
QP1_BIG = 67280421310721
assert DIV * QP1_BIG == QP1

rng = random.Random(0)
hits = []
N = 200_000
for i in range(N):
    L = 3 + (i % 6)
    w = bytes(rng.getrandbits(8) for _ in range(L))
    M = h(w)
    if charpoly_type(M) != "irreducible":
        continue
    # M^(q+1)/274177 = M^QP1_BIG should be scalar iff proj | 274177
    Mp = mat_pow64(M, QP1_BIG)
    if is_scalar(Mp):
        po = projective_order(M)  # uses 64-bit path for irr - careful
        # recompute properly
        # check M^274177 scalar?
        M274 = mat_pow64(M, DIV)
        hits.append(dict(w=w.hex(), L=L, M_big_scalar=True,
                         M_274_scalar=is_scalar(M274),
                         M_274_is_I=is_I(M274),
                         scalar_val=struct.unpack("<4Q", Mp)[0] if is_scalar(Mp) else None))
        print("HIT", hits[-1])

print(f"checked {N} words, irr hits with M^((q+1)/274177) scalar: {len(hits)}")
print(f"expected ~ {N/2 * DIV / QP1:.6f}")

# Also verify: for a random generator, M^QP1_BIG is NOT scalar
import struct
false_pos = 0
for b in range(256):
    M = sh.ser(sh.table()[b])
    if is_scalar(mat_pow64(M, QP1_BIG)):
        false_pos += 1
        print("gen", b, "false?")
print("generators with M^((q+1)/274177) scalar:", false_pos, "(expect 0)")

# Cost model
print("\n=== Cost model (estimates) ===")
for s in [16, 20, 24, 28, 32, 36, 40, 48]:
    # subgroup size ~2^s (using actual divisor closest)
    # work ≈ 2^{2*(64-s)}  (both eigenvalues)
    work_bits = 2 * (64 - s)
    msg_bits = s
    print(f"  target order|~2^{s}: work ~2^{work_bits}, collision msg length ~2^{msg_bits} bytes")

# Actual divisors of q-1 and exact probabilities
from sympy import divisors
divs = [d for d in divisors(QM1) if d <= (1<<48)]
print(f"\n# divisors of q-1 that are <= 2^48: {len(divs)}")
# For each divisor D, P(order | D) for split ≈ (D/(q-1))^2 roughly for both eigs in mu_D
# More precisely: # of pairs (λ,μ) with λ≠μ, lcm(ord λ, ord μ)|D  / # split
# Simpler bound: both in subgroup of order D: D(D-1)/( (q-1)(q-2) )
print("Exact-ish costs for order dividing D (split matrices):")
interesting = [d for d in divs if d in [3,5,15,255,65535,(1<<32)-1] or (d.bit_length() in range(20,42))]
# pick representative D by bit length
by_bl = {}
for d in divs:
    bl = d.bit_length()
    if bl not in by_bl or d > by_bl[bl]:
        by_bl[bl] = d
for bl in sorted(by_bl):
    if bl < 10 or bl > 48: continue
    D = by_bl[bl]
    # P both eigs in subgroup of size D, among split (approx)
    # Among all matrices that are split diagable: roughly
    p = (D / QM1) ** 2   # rough
    work = 1 / (0.5 * p)  # account for 50% split rate
    print(f"  D~2^{math.log2(D):.2f} ({D}): P(hit per word)~{0.5*p:.3e}  work~2^{math.log2(work):.2f}  msg_len=D*|w|")
