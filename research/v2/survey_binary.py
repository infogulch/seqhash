"""Survey GF(2^n), 61<=n<=192: order structure of SL2(F_{2^n}).
Element orders in SL2(F_q), q=2^n: 1, 2 (unipotent), divisors of q-1 (split), divisors of q+1 (nonsplit).
Order attack (central/projective form): pick random words until H(w)^D is central (=I in SL2) for a divisor D of q-1 or q+1.
P(success) ~ D/(2(q+-1)); explicit message length ~ D*|w|.  For a length budget L the best attack costs
min over divisors D<=L of 2(q+-1)/D  (and >= 2^(n-1) via the trace-0 / trace-1 elements of order 2/3).
Also reports whether n is prime (composite n => proper subfields F_{2^d}, the Steinwandt et al. 2000 weakness)."""
import cypari2, math, json, itertools, time
pari = cypari2.Pari(); pari.allocatemem(4*10**9, silent=True)
def divisors_le(f, L):
    ds=[1]
    for p,e in f:
        ds=[d*p**k for d in ds for k in range(e+1) if d*p**k<=L]
    return ds
rows=[]
for n in range(61,193):
    t0=time.time()
    fm=[(int(p),int(e)) for p,e in zip(*pari.factor(2**n-1))]
    fp=[(int(p),int(e)) for p,e in zip(*pari.factor(2**n+1))]
    for p,_ in fm+fp: assert pari.isprime(p)
    q=2**n
    def cost(L):
        best=2.0**(n-1)  # order-2/3 elements: P~2/q
        for N,f in ((q-1,fm),(q+1,fp)):
            D=max(d for d in divisors_le(f,L) if d>1) if any(d>1 for d in divisors_le(f,L)) else None
            if D: best=min(best, 2*N/D)
        return math.log2(best)
    lm=math.log2(max(p for p,_ in fm)); lp=math.log2(max(p for p,_ in fp))
    r=dict(n=n, n_prime=bool(pari.isprime(n)), log2_maxp_qm1=round(lm,2), log2_maxp_qp1=round(lp,2),
           smooth_qm1=round(n-lm,2), smooth_qp1=round(n+1e-9-lp,2),
           cost_L32=round(cost(2**32),1), cost_L48=round(cost(2**48),1), cost_L64=round(cost(2**64),1),
           birthday=round(1.5*n,1), secs=round(time.time()-t0,1))
    rows.append(r); print(r, flush=True)
json.dump(rows, open("results_survey_binary.json","w"), indent=1)
