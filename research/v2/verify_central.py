"""Verify a central-search hit: compute projective order of H(w) and the resulting collision H(w^k u) == H(u w^k)."""
import sys, os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")))
import seqhash as S
import cypari2; pari = cypari2.Pari()
def mpow(Mb, e):
    acc, base = S.ID_BYTES, Mb
    while e:
        if e & 1: acc = S.mul(acc, base)
        base = S.mul(base, base); e >>= 1
    return acc
def is_scalar(Mb):
    a,b,c,d = S.deser(Mb); return b == 0 and c == 0 and a == d
w = bytes.fromhex(sys.argv[1]); M = S.h(w)
t, n = S.charpoly(S.deser(M))
print("word", w.hex(), "trace", hex(t), "det", hex(n), "charpoly irreducible:", S.charpoly_irreducible(S.deser(M)))
for D in (2**32-1, 2**32+1):
    if is_scalar(mpow(M, D)):
        k = D
        for p, e in zip(*pari.factor(D)):
            p = int(p)
            while k % p == 0 and is_scalar(mpow(M, k // p)): k //= p
        lam = S.deser(mpow(M, k))[0]
        print(f"H(w)^{D} is scalar; projective order k = {k} = {pari.factor(k)}; H(w)^k = {hex(lam)} * I; H(w)^k == I? {lam==1}")
        u = b"\x00"
        # check commutation algebraically
        X = S.mul(mpow(M, k), S.h(u)); Y = S.mul(S.h(u), mpow(M, k))
        print("H(w^k||u) == H(u||w^k) via exponentiation:", X == Y, " length =", k*len(w)+len(u), "bytes = 2^%.2f" % ((k*len(w)+1).bit_length()-1))
        print("COLLISION_K", k)
        break
else:
    print("no central power at 2^32+-1")
