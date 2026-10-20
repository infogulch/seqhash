"""End-to-end Mullan-Tsaban short collision on a toy seqhash over GF(2^20).
Confirms: (1) phase-1 lands in the Borel, (2) phase-2 finds commuting elements,
(3) the palindrome / commute construction yields an explicit short collision.
Cost ~2^{10} as predicted for n=20."""
import random, math, time
MOD=(1<<20)|0b100000001001  # x^20+x^3+1? check irr via PARI in comments; use known irr x^20+x^3+1 = 0x100009
# Actually 0x100009 = x^20+x^3+1. Verify with our earlier toy.
MOD=0x100009
def mul(a,b,m=MOD):
    r=0
    while b:
        if b&1: r^=a
        b>>=1; a<<=1
        if a.bit_length()>20: a^=m
    return r
def inv(a):
    r,e=1,(1<<20)-2
    while e:
        if e&1: r=mul(r,a)
        a=mul(a,a); e>>=1
    return r
def mmul(X,Y):
    a,b,c,d=X; e,f,g,h=Y
    return (mul(a,e)^mul(b,g), mul(a,f)^mul(b,h), mul(c,e)^mul(d,g), mul(c,f)^mul(d,h))
def det(M): return mul(M[0],M[3])^mul(M[1],M[2])
# 16 random generators in SL2
rng=random.Random(0)
def rand_sl2():
    while True:
        a,b,c=rng.randrange(1<<20),rng.randrange(1<<20),rng.randrange(1<<20)
        if c==0: continue
        # choose d so det=1: ad+bc=1 => d = (1+bc)*a^{-1}
        if a==0: continue
        d=mul(inv(a),(1^mul(b,c)))
        M=(a,b,c,d)
        if det(M)==1: return M
G=[rand_sl2() for _ in range(16)]
def h(word):
    acc=(1,0,0,1)
    for x in word: acc=mmul(acc,G[x&15])
    return acc
# Phase 1: MITM into Borel T = upper triangular
# code(CT)=a*c^{-1}, code(C^{-1}T)=d*c^{-1}
N=1<<11
tab={}  # code -> (word, kind)
hits=[]
t0=time.time()
for i in range(N):
    w=tuple((i>>(4*k))&15 for k in range(4))  # length-4 words over 16-ary
    M=h(w)
    if M[2]==0: continue
    ci=inv(M[2]); c0=mul(M[0],ci); c1=mul(M[3],ci)
    for code,kind in ((c0,0),(c1,1)):
        if code in tab and tab[code][1]!=kind:
            w_other, k_other = tab[code]
            # kind0(C1) matched kind1(C2) => C2*C1 in T
            C1 = w if kind==0 else w_other
            C2 = w_other if kind==0 else w
            hits.append((C2,C1)); break
        tab[code]=(w,kind)
    if hits: break
print(f"phase1: {len(hits)} hits in {i+1} trials ({time.time()-t0:.2f}s)")
C2,C1=hits[0]; P=mmul(h(C2),h(C1)); print("Borel (c==0):", P[2]==0, "P=",P)
u0=C2+C1  # hashes into T
assert h(u0)[2]==0
# Phase 2: find two words over {u0-as-symbol, short diagonalizable} that commute
# Simpler for toy: sample many words, look for two whose hashes in T commute
# Use single-generator products of length L mixed with a fixed diagonalizable generator
# Find a short diagonalizable matrix among generators
diag=None
for i,M in enumerate(G):
    # diagonalizable over F iff charpoly splits iff trace^2 / det is a square... in char2: Tr(n/t^2)=0
    t=M[0]^M[3]; n=det(M)
    if t and True:
        # check split: x^2 + t x + n splits iff Tr(n/t^2)=0
        z=mul(n,mul(inv(t),inv(t)))
        tr=0; s=z
        for _ in range(20): tr^=s; s=mul(s,s)
        if tr==0: diag=([i],M); break
# just use u0 itself and search for another word into T that commutes with h(u0)
# Sample length-6 words; collect those in T; look for commuting pair / pair sharing commute-code
from collections import defaultdict
code_map=defaultdict(list)
H0=h(u0); assert H0[2]==0
# commute code for upper-triangular: (a+a^{-1})/b   (char 2: a+a^{-1})
def ccode(M):
    a,b=M[0],M[1]
    if b==0: return None  # diagonal — commutes with all of D
    return mul(a^inv(a), inv(b))
code_map[ccode(H0)].append(u0)
found=None
for i in range(1<<14):
    w=tuple((i>>(4*k))&15 for k in range(6))
    M=h(w)
    if M[2]!=0: continue
    cc=ccode(M)
    if cc is None:
        # diagonal: commutes with H0 if H0 also... always with diagonals? diagonal commutes with all upper-triangular? No only with diagonals and same-torus.
        # If M is diagonal it commutes with H0 iff H0 is diagonal or M in <H0>.
        if M[1]==0 and (H0[1]==0 or M[0]==H0[0] or M[0]==inv(H0[0])):
            found=(w,u0); break
        continue
    if cc in code_map and code_map[cc][0]!=w:
        found=(w, code_map[cc][0]); break
    code_map[cc].append(w)
print("phase2 found:", found is not None, "codes stored", len(code_map))
if found:
    w1,w2=found
    A,B=h(w1),h(w2)
    print("commute:", mmul(A,B)==mmul(B,A))
    # Collision: w1||w2 vs w2||w1
    print("COLLISION length", len(w1)+len(w2), ":", w1+w2, "vs", w2+w1)
    print("hashes equal:", h(w1+w2)==h(w2+w1), "and words differ:", w1+w2!=w2+w1)
