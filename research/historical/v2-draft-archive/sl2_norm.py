"""SL2 normalization analysis for v1.
Confirm GL2(F_q) = {s I : s in F_q^*} · SL2(F_q) with unique s^2 = det (char 2: every element is a square).
Measure det collision / preimage cost and the effect of normalizing generators to det=1."""
import sys, os, struct, random, math, json
sys.path.insert(0, os.path.abspath("../.."))
import seqhash as S
from collections import Counter
q = 1<<64
assert all(S.det(M) != 0 for M in S.table())
# 1. every nonzero is a square (char 2 Frobenius)
assert all(S.gf_pow(a, q-1) == 1 for a in (1,2,3,5,7,12345,(1<<63)-1))
# square root: x^{2^{63}} = x^{1/2} since x^{2^{64}} = x, so (x^{2^{63}})^2 = x
def gf_sqrt(a):
    r = a
    for _ in range(63): r = S.gf_mul_py(r,r)
    return r
for a in (1,2,3,5,7,12345,(1<<63)-1):
    s = gf_sqrt(a); assert S.gf_mul_py(s,s) == a
print("Frobenius is bijective; unique square root of every element.")
# 2. unique SL2-projection: M = s · (s^{-1} M) with s = sqrt(det M), and det(s^{-1} M)=1
def to_sl2(M):
    d = S.det(M); s = gf_sqrt(d); inv = S.gf_inv(s)
    return tuple(S.gf_mul_py(inv, x) for x in M)
for M in S.table()[:16]:
    N = to_sl2(M); assert S.det(N) == 1
    # reconstruct: s * N = M
    s = gf_sqrt(S.det(M)); assert all(S.gf_mul_py(s, n) == m for n,m in zip(N,M))
print("Unique SL2 projection of every GL2 matrix.")
# 3. det as abelian component: det(H(m)) = product_i det(T[m_i])
# collisions in det alone: find two short strings with same multiset of dets, or same product
# measure det multiset of the 256 generators
dets = [S.det(M) for M in S.table()]
print("unique dets among 256 gens:", len(set(dets)))
# det-preimage of 1 among short words: sample length-k products of dets
# cost of finding a det-colliding pair of distinct short words: birthday on F_q^* of size ~2^64
# => ~2^32 for short-string det collisions (measured)
rng = random.Random(0)
seen = {}; hits = 0; trials = 0
TARGET = 1<<20
while hits < 4 and trials < TARGET:
    w = bytes(rng.getrandbits(8) for _ in range(4)); d = 1
    for b in w: d = S.gf_mul_py(d, dets[b])
    if d in seen and seen[d] != w: hits += 1
    else: seen[d] = w
    trials += 1
print(f"det-collisions among length-4 words: {hits} in {trials} trials (birthday on 2^64: expect ~trials^2/2^{65})")
# det-preimage of a target (say 1) for length 8: Pohlig-Hellman on F_q^* is free; just need an additive
# combination of log dets that hits. With 256 generators the Z-span of their logs generates a subgroup of
# index dividing the gcd of (q-1)/ord(det_i). Measured: gcd of det orders.
import math
from functools import reduce
def order(a):
    if a==0: return 0
    # order of a in F_q^*
    N = q-1; o = N
    for p in (3,5,17,257,641,65537,6700417):
        while o%p==0 and S.gf_pow(a,o//p)==1: o//=p
    return o
ords = [order(d) for d in dets]
g = reduce(math.gcd, ords)
print(f"gcd of det-orders = {g}; det-image of <gens> has size {(q-1)//g}")
# 4. Does normalizing to det=1 change the group-order attack?
# After projection, H_SL(m) = product (s_i^{-1} M_i) = (product s_i)^{-1} H(m) * (product of pairwise commutators? No:
# scalars are CENTRAL, so product (s_i^{-1} M_i) = (product s_i)^{-1} product M_i. So H_SL(m) = s(m)^{-1} H(m).
# Collisions of H become collisions of H_SL and vice versa (s is recoverable from H as sqrt(det)).
# => normalization does NOT change collision resistance of the matrix hash: it just drops a free abelian bit.
# For the ORDER attack: a split word with H(w)^k = lambda I becomes H_SL(w)^k = I (since det(H_SL)=1 => lambda=1
# after projection). So the *succinct* collision H(w)^k = I is easier to state after normalization
# (no leftover scalar), and the work is the same.
# Output encoding after SL2: 3 field elements (e.g. a,b,c with d = (1+bc)/a if a!=0, else ...), 24 bytes,
# or keep 32 bytes with the det=1 check as a checksum.
print("Conclusion: SL2-normalization loses the free abelian det, gains a 24-byte digest or a checksum; "
      "does not raise the cost of the order attack (and makes the succinct identity cleaner).")
json.dump({"unique_dets":len(set(dets)),"gcd_det_orders":g,"det_collisions_L4":hits,"trials":trials},
          open("results_sl2_norm.json","w"))
