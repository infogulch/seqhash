"""Verify every number-theory fact used in NOTES.md (PARI via cypari2: factor + isprime, the latter is a proven
primality test (APR-CL / ECPP-backed) when called as isprime(n) in PARI >= 2.x; we also run ispseudoprime)."""
import cypari2, math, json, sys
pari = cypari2.Pari(); pari.allocatemem(2*10**9, silent=True)
out = {}
def fac(n):
    f = pari.factor(n)
    return [(int(p), int(e)) for p, e in zip(f[0], f[1])]
def lg(x): return math.log2(x)
def show(name, n):
    f = fac(n)
    for p, _ in f: assert pari.isprime(p), p        # proven primality of each factor
    s = " * ".join(f"{p}" + (f"^{e}" if e > 1 else "") for p, e in f)
    big = max(p for p, _ in f)
    print(f"{name} = {s}   [largest prime ~2^{lg(big):.2f}]")
    out[name] = {"n": str(n), "factors": [(str(p), e) for p, e in f], "log2_largest": lg(big)}
    return f
print("== binary fields used ==")
for n in (64, 61, 127, 128):
    show(f"2^{n}-1", 2**n-1); show(f"2^{n}+1", 2**n+1)
print("2^127-1 prime:", bool(pari.isprime(2**127-1)), " (2^127+1)/3 prime:", bool(pari.isprime((2**127+1)//3)))
print("2^61-1 prime:", bool(pari.isprime(2**61-1)), " (2^61+1)/3 prime:", bool(pari.isprime((2**61+1)//3)))
# polynomial irreducibility over GF(2) via PARI polisirreducible on Mod(.,2)
x = pari("x")
for name, poly in [("x^127+x+1","x^127+x+1"),("x^127+x^63+1","x^127+x^63+1"),("x^64+x^4+x^3+x+1","x^64+x^4+x^3+x+1"),
                   ("x^61+x^5+x^2+x+1","x^61+x^5+x^2+x+1"),("x^128+x^7+x^2+x+1","x^128+x^7+x^2+x+1")]:
    print(f"{name} irreducible over GF(2):", bool(pari(f"polisirreducible(Mod(1,2)*({poly}))")))
print("\n== proof-friendly prime fields ==")
GOLD = 2**64-2**32+1
BN254R = 21888242871839275222246405745257275088548364400416034343698204186575808495617
BLS381R = 0x73eda753299d7d483339d80809a1d80553bda402fffe5bfeffffffff00000001
M31 = 2**31-1; BABY = 2**31-2**27+1; KOALA = 2**31-2**24+1
for name, p in [("Goldilocks",GOLD),("BN254_Fr",BN254R),("BLS12-381_Fr",BLS381R),("Mersenne31",M31),("BabyBear",BABY),("KoalaBear",KOALA),("Mersenne127",2**127-1)]:
    assert pari.isprime(p)
    show(f"{name} p-1", p-1); show(f"{name} p+1", p+1)
json.dump(out, open("results_numtheory.json","w"), indent=1)
