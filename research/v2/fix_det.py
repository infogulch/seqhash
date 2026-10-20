import sys,os,math,json; sys.path.insert(0,"../.."); import seqhash as S
from functools import reduce
q=1<<64; dets=[S.det(M) for M in S.table()]
def order(a):
    o=q-1
    for p in (3,5,17,257,641,65537,6700417):
        while o%p==0 and S.gf_pow(a,o//p)==1: o//=p
    return o
ords=[order(d) for d in dets]
L=1
for o in ords: L=L*o//math.gcd(L,o)
g=reduce(math.gcd,ords)
print("min/max/gcd/lcm of det-orders:", min(ords), max(ords), g, L)
print("|<dets>| = lcm =", L, "= 2^%.2f"%(math.log2(L)))
# verify: every det^{lcm}=1, and some element reaches that order
assert all(S.gf_pow(d,L)==1 for d in dets)
assert any(order(d)==L for d in dets) or any(S.gf_pow(d,L//p)!=1 for p in (3,5,17,257,641,65537,6700417) if L%p==0)
# image of length-1 already has size equal to number of distinct dets = 256; of long products:
# since F_q^* is cyclic, <dets> = unique subgroup of order L
print("verified |<dets>| =", L)
# det-collision cost: birthday on a group of size L ~ 2^?
print("birthday on det-image: ~2^%.1f"%(0.5*math.log2(L)))
json.dump({"lcm":L,"gcd":g,"min":min(ords),"max":max(ords)},open("results_sl2_norm.json","w"))
