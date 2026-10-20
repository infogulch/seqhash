"""Exact multiplicative orders of seqhash matrices over GF(2^64).

Uses factorization of 2^128-1 / 2^64-1 and square-and-multiply via libgf64.so.
"""
from __future__ import annotations
import ctypes, os, struct, sys, math
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import seqhash as sh

LIB = ctypes.CDLL(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "libgf64.so"))
LIB.mat_pow64.restype = None
LIB.mat_pow64.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_uint64]
LIB.mat_pow128.restype = None
LIB.mat_pow128.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_uint64, ctypes.c_uint64]
LIB.mat_mul.restype = None
LIB.mat_mul.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p]
LIB.mat_is_I.restype = ctypes.c_int
LIB.mat_is_I.argtypes = [ctypes.c_char_p]
LIB.mat_is_scalar.restype = ctypes.c_int
LIB.mat_is_scalar.argtypes = [ctypes.c_char_p]
LIB.mat_eq.restype = ctypes.c_int
LIB.mat_eq.argtypes = [ctypes.c_char_p, ctypes.c_char_p]
LIB.hash_bytes.restype = None
LIB.hash_bytes.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_size_t, ctypes.c_char_p]

_out = ctypes.create_string_buffer(32)
TB = b"".join(sh.ser(M) for M in sh.table())

# Factorizations (verified)
FACTORS_QM1 = [3, 5, 17, 257, 641, 65537, 6700417]          # 2^64 - 1
FACTORS_QP1 = [274177, 67280421310721]                       # 2^64 + 1
FACTORS_Q2M1 = FACTORS_QM1 + FACTORS_QP1                    # 2^128 - 1
Q = 1 << 64
QM1 = Q - 1
QP1 = Q + 1
Q2M1 = (1 << 128) - 1

def mat_pow64(M: bytes, e: int) -> bytes:
    LIB.mat_pow64(_out, M, e & ((1<<64)-1))
    return _out.raw

def mat_pow(M: bytes, e: int) -> bytes:
    if e < 0: raise ValueError
    if e.bit_length() <= 64:
        return mat_pow64(M, e)
    lo = e & ((1<<64)-1); hi = e >> 64
    LIB.mat_pow128(_out, M, lo, hi)
    return _out.raw

def is_I(M: bytes) -> bool: return bool(LIB.mat_is_I(M))
def is_scalar(M: bytes) -> bool: return bool(LIB.mat_is_scalar(M))
def mat_eq(A: bytes, B: bytes) -> bool: return bool(LIB.mat_eq(A, B))
def mul(A: bytes, B: bytes) -> bytes:
    LIB.mat_mul(_out, A, B); return _out.raw

def h(data: bytes) -> bytes:
    LIB.hash_bytes(TB, data, len(data), _out); return _out.raw

def det_bytes(M: bytes) -> int:
    a,b,c,d = struct.unpack("<4Q", M)
    return sh.gf_mul_py(a,d) ^ sh.gf_mul_py(b,c)

def charpoly_type(M: bytes) -> str:
    """'irreducible' | 'split' | 'repeated' | 'scalar'."""
    a,b,c,d = struct.unpack("<4Q", M)
    t = a ^ d
    n = sh.gf_mul_py(a,d) ^ sh.gf_mul_py(b,c)
    if b == 0 and c == 0 and a == d:
        return "scalar"
    if t == 0:
        # x^2 + n = (x+s)^2 with s^2 = n (every elem is a square in char 2)
        return "repeated"
    z = sh.gf_mul_py(n, sh.gf_mul_py(sh.gf_inv(t), sh.gf_inv(t)))
    if sh.gf_trace(z) == 1:
        return "irreducible"
    return "split"

def gf_order(a: int, N: int = QM1, factors=FACTORS_QM1) -> int:
    """Multiplicative order of a in F_q^* (a != 0)."""
    assert a
    ord_ = N
    for p in factors:
        while ord_ % p == 0 and sh.gf_pow(a, ord_ // p) == 1:
            ord_ //= p
    return ord_

def mat_order(M: bytes, N: int | None = None, factors=None) -> int:
    """Exact multiplicative order of M in GL(2,F). Caller should pass a known multiple of the order."""
    typ = charpoly_type(M)
    if typ == "irreducible":
        N = N or Q2M1; factors = factors or FACTORS_Q2M1
    elif typ == "scalar":
        N = N or QM1; factors = factors or FACTORS_QM1
        a = struct.unpack("<4Q", M)[0]
        return gf_order(a, N, factors)
    elif typ == "split":
        N = N or QM1; factors = factors or FACTORS_QM1
    else:  # repeated non-scalar: order divides 2*(q-1)
        N = N or (2 * QM1); factors = factors or ([2] + FACTORS_QM1)
    # Verify M^N = I
    if not is_I(mat_pow(M, N)):
        raise RuntimeError(f"M^N != I for type={typ}, N={N}")
    ord_ = N
    for p in factors:
        while ord_ % p == 0 and is_I(mat_pow(M, ord_ // p)):
            ord_ //= p
    return ord_

def projective_order(M: bytes) -> int:
    """Smallest k>0 with M^k scalar. For torus elements divides q+1; for split divides q-1."""
    typ = charpoly_type(M)
    if typ == "scalar":
        return 1
    if typ == "irreducible":
        N, factors = QP1, FACTORS_QP1
    elif typ == "split":
        N, factors = QM1, FACTORS_QM1
    else:  # repeated non-scalar: M^2 is scalar (a^2 I) for Jordan block [[a,1],[0,a]]
        # but our matrices may not be in Jordan form; in char 2, (M+aI)^2=0 so M^2 = a^2 I
        N, factors = 2, [2]
    if not is_scalar(mat_pow(M, N)):
        # fallback: full order
        N = mat_order(M); factors = FACTORS_Q2M1 if typ == "irreducible" else FACTORS_QM1 + [2]
    ord_ = N
    for p in factors:
        while ord_ % p == 0 and is_scalar(mat_pow(M, ord_ // p)):
            ord_ //= p
    return ord_

def bitlen(n: int) -> float:
    return 0.0 if n <= 0 else math.log2(n)

def summarize_orders(orders, label=""):
    orders = list(orders)
    c = Counter(orders)
    print(f"[{label}] n={len(orders)} min={min(orders)} (~2^{bitlen(min(orders)):.2f}) "
          f"max={max(orders)} (~2^{bitlen(max(orders)):.2f}) "
          f"median~{sorted(orders)[len(orders)//2]} (~2^{bitlen(sorted(orders)[len(orders)//2]):.2f})")
    # distribution by bit-length buckets
    buckets = Counter()
    for o in orders:
        buckets[int(bitlen(o))] += 1
    print("  order bit-length histogram:", dict(sorted(buckets.items())))
    small = [(o, c[o]) for o in sorted(c) if o < (1<<40)]
    if small:
        print(f"  orders < 2^40: {small[:30]}{'...' if len(small)>30 else ''}")
    else:
        print("  orders < 2^40: NONE")
    return dict(min=min(orders), max=max(orders), hist=dict(sorted(buckets.items())),
                small={str(o):c[o] for o,_ in small})
