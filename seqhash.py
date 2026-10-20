"""seqhash: associative sequence hash for byte strings, into GL(2, GF(2^64)).

Field: GF(2^64) = GF(2)[x] / (x^64 + x^4 + x^3 + x + 1)
(this modulus is fixed by the v1 specification).
Elements are Python ints / uint64, bit i = coefficient of x^i.
Matrix [[a,b],[c,d]] is serialized as a||b||c||d, each 8 bytes little-endian.

Two backends: a pure-Python reference (gf_mul_py, mat_mul_py, hash_py) and a
C helper (libgf64.so, PCLMULQDQ) used via ctypes. Both are cross-checked.
"""
import ctypes, os, struct
import blake3

MOD = (1 << 64) | 0b11011          # x^64 + x^4 + x^3 + x + 1
MASK = (1 << 64) - 1
CONTEXT = "Associative sequence hash 2x2 v1"
IDENTITY = (1, 0, 0, 1)

# ---------------------------------------------------------------- field (pure Python)
def gf_mul_py(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> 64:
            a ^= MOD
    return r

def gf_pow(a, e):
    r = 1
    while e:
        if e & 1:
            r = gf_mul_py(r, a)
        a = gf_mul_py(a, a)
        e >>= 1
    return r

def gf_inv(a):
    assert a
    return gf_pow(a, (1 << 64) - 2)

def gf_trace(z):
    """Absolute trace GF(2^64) -> GF(2): z + z^2 + z^4 + ... + z^(2^63)."""
    t, s = 0, z
    for _ in range(64):
        t ^= s
        s = gf_mul_py(s, s)
    assert t in (0, 1)
    return t

# polynomial arithmetic over GF(2) for checking the modulus
def _pmod(a, m):
    dm = m.bit_length()
    while a.bit_length() >= dm:
        a ^= m << (a.bit_length() - dm)
    return a

def _pmulmod(a, b, m):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a = _pmod(a << 1, m)
    return r

def _pgcd(a, b):
    while b:
        a, b = b, _pmod(a, b)
    return a

def modulus_is_irreducible():
    """Rabin test for degree 64 (only prime divisor of 64 is 2)."""
    x = 2
    def x_pow_2k(k):
        s = x
        for _ in range(k):
            s = _pmulmod(s, s, MOD)
        return s
    return x_pow_2k(64) == x and _pgcd(x_pow_2k(32) ^ x, MOD) == 1

# ---------------------------------------------------------------- matrices (pure Python)
def mat_mul_py(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    m = gf_mul_py
    return (m(a, e) ^ m(b, g), m(a, f) ^ m(b, h), m(c, e) ^ m(d, g), m(c, f) ^ m(d, h))

def det(M):
    a, b, c, d = M
    return gf_mul_py(a, d) ^ gf_mul_py(b, c)

def charpoly(M):
    """x^2 + t x + n with t = a+d, n = ad+bc (char 2)."""
    return (M[0] ^ M[3], det(M))

def charpoly_irreducible(M):
    t, n = charpoly(M)
    if t == 0:
        return False             # x^2 + n is a square (every element is a square)
    z = gf_mul_py(n, gf_mul_py(gf_inv(t), gf_inv(t)))   # x^2 + x + n/t^2
    return gf_trace(z) == 1

def ser(M):
    return struct.pack("<4Q", *M)

def deser(b):
    return struct.unpack("<4Q", b)

# ---------------------------------------------------------------- table
def gen_entry(b, max_blocks=256):
    xof = blake3.blake3(bytes([b]), derive_key_context=CONTEXT).digest(length=32 * max_blocks)
    for i in range(max_blocks):
        M = struct.unpack_from("<4Q", xof, 32 * i)
        if charpoly_irreducible(M):
            assert det(M) != 0
            return M, i
    raise RuntimeError("no block accepted for byte %d" % b)

_TABLE = None
_BLOCK_IDX = None
def table():
    global _TABLE, _BLOCK_IDX
    if _TABLE is None:
        cache = os.path.join(os.path.dirname(os.path.abspath(__file__)), "seqhash_table_v1.bin")
        if os.path.exists(cache):
            raw = open(cache, "rb").read()
            _TABLE = [deser(raw[32 * i:32 * i + 32]) for i in range(256)]
            _BLOCK_IDX = list(raw[8192:8448]) if len(raw) >= 8448 else None
        else:
            raw = generate_table_bytes()
            _TABLE = [deser(raw[32 * i:32 * i + 32]) for i in range(256)]
            _BLOCK_IDX = list(raw[8192:8448])
            open(cache, "wb").write(raw)
    return _TABLE

def generate_table_bytes():
    """Derive table v1 from scratch (ignores any cache): 256 serialized matrices
    (8192 bytes) followed by the 256 accepted block indexes (one byte each)."""
    ents = [gen_entry(b) for b in range(256)]
    idx = [e[1] for e in ents]
    assert max(idx) < 256
    return b"".join(ser(e[0]) for e in ents) + bytes(idx)

def block_indexes():
    table()
    return _BLOCK_IDX

def hash_py(data):
    T = table()
    acc = IDENTITY
    for byte in data:
        acc = mat_mul_py(acc, T[byte])
    return acc

# ---------------------------------------------------------------- C backend
_lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), "libgf64.so"))
_lib.gf_mul.restype = ctypes.c_uint64
_lib.gf_mul.argtypes = [ctypes.c_uint64, ctypes.c_uint64]
_lib.gf_mul_chain.restype = ctypes.c_uint64
_lib.gf_mul_chain.argtypes = [ctypes.c_uint64, ctypes.c_uint64, ctypes.c_size_t]
_lib.mat_mul.restype = None
_lib.mat_mul.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p]
_lib.hash_bytes.restype = None
_lib.hash_bytes.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_size_t, ctypes.c_char_p]

gf_mul_c = _lib.gf_mul
ID_BYTES = ser(IDENTITY)
_TABLE_BYTES = None
def _tb():
    global _TABLE_BYTES
    if _TABLE_BYTES is None:
        _TABLE_BYTES = b"".join(ser(M) for M in table())
    return _TABLE_BYTES

_out = ctypes.create_string_buffer(32)
def mul(x, y):
    """Product of two serialized (32-byte) matrices, C backend."""
    _lib.mat_mul(_out, x, y)
    return _out.raw

def h(data):
    """seqhash of a byte string -> 32-byte serialized matrix (C backend)."""
    _lib.hash_bytes(_tb(), data, len(data), _out)
    return _out.raw

def mul_all(ms):
    acc = ID_BYTES
    for m in ms:
        acc = mul(acc, m)
    return acc

# ---------------------------------------------------------------- framing
def varint(n):
    out = bytearray()
    while True:
        b = n & 0x7F
        n >>= 7
        if n:
            out.append(b | 0x80)
        else:
            out.append(b)
            return bytes(out)

def frame(e):
    return varint(len(e)) + e

def leaf(e):
    """Hash of one list element: h(varint(len) || e)."""
    return h(frame(e))

def list_hash(elems, framed=True):
    return mul_all(leaf(e) if framed else h(e) for e in elems)


# ---------------------------------------------------------------- CLI
if __name__ == "__main__":
    import sys
    if len(sys.argv) == 3 and sys.argv[1] == "--gen-table":
        raw = generate_table_bytes()
        open(sys.argv[2], "wb").write(raw)
        print("wrote %d bytes to %s" % (len(raw), sys.argv[2]))
    else:
        sys.exit("usage: python seqhash.py --gen-table OUT.bin   (regenerate table v1 from scratch)")
