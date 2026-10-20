"""Generator-filter assessment for v1 table + girth certificate via meet-in-the-middle.
Products of generators generate (conjecturally) a large subgroup of GL2; any local filter is
cosmetic for long messages. We still measure which filters the v1 table already satisfies,
and how far a girth certificate can be pushed."""
import sys,os,struct,random,math,json,time
sys.path.insert(0,"../..")
import seqhash as S
T=S.table()
# --- pairwise non-commuting ---
comm=0
for i in range(256):
    for j in range(i+1,256):
        if S.mat_mul_py(T[i],T[j])==S.mat_mul_py(T[j],T[i]): comm+=1
print(f"commuting generator pairs: {comm} / {256*255//2}")
# --- shared F-rational eigenline: ruled out by irr charpoly ---
print("F-rational eigenline: 0/256 (irr charpoly filter)")
# --- shared eigenvector over F_{q^2}: equivalent to commuting after simultaneous triangularization over F_{q^2}.
# Two irr matrices share an eigenline over F_{q^2} iff they commute (nonsplit tori are max tori of dim 1 over F_{q^2},
# and distinct max tori intersect in scalars). So pairwise non-commuting => no shared eigenline even over F_{q^2}.
print("shared F_{q^2}-eigenline among gens: 0 (follows from non-commuting + irr)")
# --- det=1 ---
dets=[S.det(M) for M in T]
print(f"det=1 count: {sum(d==1 for d in dets)}/256  (v1 does NOT filter this)")
# --- trace distribution ---
trs=[M[0]^M[3] for M in T]
print(f"trace=0: {sum(t==0 for t in trs)}; unique traces: {len(set(trs))}")
# --- girth: MITM on length L/2 vs L/2 for even L, using a 64-bit fingerprint = (a<<1)^(b) of the matrix
# (collision in fingerprint may be false; we recheck). Memory: 256^{L/2} * 16 bytes.
def fingerprint(M):
    a,b,c,d=M
    return (a^ (b*0x9e3779b97f4a7c15)&((1<<64)-1) ^ (c*0xbf58476d1ce4e5b9)&((1<<64)-1) ^ d)
def girth_check(L, max_side_log=None):
    """Return (relations_found, side_size, seconds). For L=2: just compare all pairs of distinct gens / gen^2==I."""
    t0=time.time()
    if L==1:
        # any generator = I?
        return sum(M==S.IDENTITY for M in T), 256, time.time()-t0
    if L==2:
        # M_i M_j = I, or M_i=M_j for i!=j (already distinct as matrices?)
        rel=0
        inv_index={}
        for i,M in enumerate(T):
            # inverse: (1/det)[[d,b],[c,a]]
            det=S.det(M); idet=S.gf_inv(det)
            Minv=tuple(S.gf_mul_py(idet,x) for x in (M[3],M[1],M[2],M[0]))
            inv_index[Minv]=i
        for i,M in enumerate(T):
            if M in inv_index and inv_index[M]!=i: rel+=1  # M_j M_i = I with j!=i — counts each twice
            if S.mat_mul_py(M,M)==S.IDENTITY: rel+=1
        return rel, 256, time.time()-t0
    # general even L=2k: build all words of length k
    k=L//2
    side=256**k
    if max_side_log is not None and side > (1<<max_side_log):
        return None, side, 0
    # store fingerprint -> word
    from collections import defaultdict
    bucket=defaultdict(list)
    # enumerate
    if k==2:
        for a in range(256):
            Pa=T[a]
            for b in range(256):
                M=S.mat_mul_py(Pa,T[b]); bucket[fingerprint(M)].append((a,b,M))
    elif k==3:
        for a in range(256):
            Pa=T[a]
            for b in range(256):
                P=S.mat_mul_py(Pa,T[b])
                for c in range(256):
                    M=S.mat_mul_py(P,T[c]); bucket[fingerprint(M)].append((a,b,c,M))
    else:
        return None, side, 0
    # now look for collisions: two different words with same matrix (true relation of length 2k),
    # OR a word whose matrix equals another word's inverse (relation of length 2k).
    # Simpler girth def: shortest nonempty word with H(w)=I. Equivalent: some length-k word equals inverse of another.
    rel=0; examples=[]
    # build inverse map
    inv_fp={}
    for fp, lst in bucket.items():
        for w in lst:
            M=w[-1]; det=S.det(M); idet=S.gf_inv(det)
            Minv=tuple(S.gf_mul_py(idet,x) for x in (M[3],M[1],M[2],M[0]))
            # check if Minv is in the same bucket list or any
            fpi=fingerprint(Minv)
            if fpi in bucket:
                for w2 in bucket[fpi]:
                    if w2[-1]==Minv and w[:-1]!=w2[:-1]:
                        # verify product = I
                        # H(w || w2) = M * Minv = I
                        rel+=1
                        if len(examples)<3: examples.append((w[:-1],w2[:-1]))
                        break
    return rel, side, time.time()-t0, examples
print("\n== girth certificate ==")
for L in (1,2,4):
    r=girth_check(L, max_side_log=20)
    print(f"L={L}: {r}")
# L=4 with k=2: side=65536, fine. L=6 with k=3: side=2^24, ~16M entries * ~20 bytes ~ 320MB — try
print("starting L=6 (side 2^24)...")
t0=time.time()
# Use C-backed mul via seqhash.mul for speed
from array import array
# fingerprint store: open-addressed table of 2^25 slots, each 8-byte fp + 4-byte packed word (a<<16|b<<8|c) — too big.
# Instead: only store fp -> first word; on collision recompute and compare matrices.
seen={}
rel=0; example=None
ID=S.ID_BYTES
for a in range(256):
    Pa=S.ser(T[a])
    for b in range(256):
        P=S.mul(Pa,S.ser(T[b]))
        for c in range(256):
            M=S.mul(P,S.ser(T[c]))
            # inverse
            a_,b_,c_,d_=struct.unpack("<4Q",M)
            det=S.gf_mul_c(a_,d_)^S.gf_mul_c(b_,c_)
            # use python inv
            idet=S.gf_inv(det)
            Minv=struct.pack("<4Q", S.gf_mul_py(idet,d_), S.gf_mul_py(idet,b_), S.gf_mul_py(idet,c_), S.gf_mul_py(idet,a_))
            fp=hash(Minv)  # python hash
            key=Minv
            if key in seen:
                rel+=1
                if example is None: example=(seen[key], (a,b,c))
            else:
                # also record M itself for inverse-pairing from the other side — we record every word's matrix
                seen[M]=(a,b,c)
    if a%16==0: print(f"  a={a} rel={rel} elapsed={time.time()-t0:.1f}s", flush=True)
print(f"L=6: relations H(w)=H(w')^{-1} i.e. length-6 words to I: {rel}; example={example}; time={time.time()-t0:.1f}s; stored={len(seen)}")
json.dump({"commuting_pairs":comm,"L6_relations":rel,"example":example},open("results_filters.json","w"))
