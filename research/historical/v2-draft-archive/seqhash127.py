"""seqhash over SL(2, GF(2^127)), draft v2.
Field: GF(2)[x]/(x^127+x+1). Context: "Associative sequence hash 2x2 GF2^127 v2-draft".
Generators filtered for irreducible charpoly AND det=1 (already in SL2 after scaling).
Pure-Python reference + C backend (libgf127.so)."""
import ctypes, os, struct, blake3
MOD = (1<<127)|0b11
CONTEXT = "Associative sequence hash 2x2 GF2^127 v2-draft"
IDENTITY = (1,0,0,1)  # each entry a Python int < 2^127

def gf_mul(a,b):
    r=0
    while b:
        if b&1: r^=a
        b>>=1; a<<=1
        if a>>127: a^=MOD
    return r
def gf_pow(a,e):
    r=1
    while e:
        if e&1: r=gf_mul(r,a)
        a=gf_mul(a,a); e>>=1
    return r
def gf_inv(a): return gf_pow(a,(1<<127)-2)
def gf_trace(z):
    t=s=z
    for _ in range(126):
        s=gf_mul(s,s); t^=s
    return t&1
def mat_mul(X,Y):
    a,b,c,d=X; e,f,g,h=Y; m=gf_mul
    return (m(a,e)^m(b,g), m(a,f)^m(b,h), m(c,e)^m(d,g), m(c,f)^m(d,h))
def det(M): a,b,c,d=M; return gf_mul(a,d)^gf_mul(b,c)
def to_sl2(M):
    d=det(M); assert d
    # sqrt = Frobenius^{126}: x^{2^{126}}
    s=d
    for _ in range(126): s=gf_mul(s,s)
    inv=gf_inv(s)
    return tuple(gf_mul(inv,x) for x in M)
def charpoly_irreducible(M):
    t=M[0]^M[3]; n=det(M)
    if t==0: return False
    z=gf_mul(n, gf_mul(gf_inv(t),gf_inv(t)))
    return gf_trace(z)==1
def ser(M):
    out=bytearray()
    for x in M: out+=x.to_bytes(16,"little")
    return bytes(out)
def deser(b):
    return tuple(int.from_bytes(b[16*i:16*i+16],"little") for i in range(4))
def gen_entry(b, max_blocks=256):
    xof=blake3.blake3(bytes([b]), derive_key_context=CONTEXT).digest(length=64*max_blocks)
    for i in range(max_blocks):
        M=deser(xof[64*i:64*i+64])
        if charpoly_irreducible(M):
            return to_sl2(M), i
    raise RuntimeError("no block for %d"%b)
_TABLE=None
def table():
    global _TABLE
    if _TABLE is None:
        cache=os.path.join(os.path.dirname(__file__),"seqhash127_table.bin")
        if os.path.exists(cache):
            raw=open(cache,"rb").read(); _TABLE=[deser(raw[64*i:64*i+64]) for i in range(256)]
        else:
            ents=[gen_entry(b) for b in range(256)]
            _TABLE=[e[0] for e in ents]
            open(cache,"wb").write(b"".join(ser(M) for M in _TABLE)+bytes(e[1] for e in ents))
            print("wrote table; max block idx", max(e[1] for e in ents))
        assert all(det(M)==1 and charpoly_irreducible(M) for M in _TABLE)
    return _TABLE
def hash_py(data):
    T=table(); acc=IDENTITY
    for b in data: acc=mat_mul(acc,T[b])
    return acc
# C backend
_lib=None
def _load():
    global _lib
    if _lib: return _lib
    path=os.path.join(os.path.dirname(__file__),"libgf127.so")
    _lib=ctypes.CDLL(path)
    _lib.hash_bytes.argtypes=[ctypes.c_char_p,ctypes.c_char_p,ctypes.c_size_t,ctypes.c_char_p]
    return _lib
_TB=None
def h(data):
    global _TB
    L=_load()
    if _TB is None: _TB=b"".join(ser(M) for M in table())
    out=ctypes.create_string_buffer(64)
    L.hash_bytes(_TB, data, len(data), out)
    return out.raw
if __name__=="__main__":
    T=table()
    print("table ok; empty hash =", ser(hash_py(b"")).hex())
    assert hash_py(b"")==IDENTITY
    assert ser(hash_py(b"abc"))==h(b"abc")
    print("py/C agree on 'abc':", h(b"abc").hex())
