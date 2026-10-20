"""Find 'safe-prime-like' p = 2^k - c (small c) for SL2(F_p): (p-1)/2 prime and (p+1)/12 prime (p = 11 mod 12),
so element orders in PSL2(F_p) are in {1,2,3,p, divisors of (p-1)/2 = 1 or prime, divisors of (p+1)/2 = {1,2,3,6,..}*prime}.
All primality verified with PARI isprime (proven)."""
import cypari2, math, json
pari = cypari2.Pari()
res = {}
for k in (64, 127, 128):
    c = 1; found = []
    while len(found) < 3:
        p = 2**k - c
        if p % 12 == 11 and pari.ispseudoprime(p) and pari.ispseudoprime((p-1)//2) and pari.ispseudoprime((p+1)//12):
            assert pari.isprime(p) and pari.isprime((p-1)//2) and pari.isprime((p+1)//12)
            found.append(c)
            print(f"k={k}: p = 2^{k} - {c}; (p-1)/2 prime; (p+1)/12 prime; p-1 = 2*P1, p+1 = 4*3*P2 "
                  f"(log2 P1={math.log2((p-1)//2):.2f}, P2={math.log2((p+1)//12):.2f})", flush=True)
        c += 2
    res[k] = found
json.dump(res, open("results_primes.json", "w"))
