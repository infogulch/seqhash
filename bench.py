"""Part 5: rough single-thread benchmarks on this box."""
import time, random, os
import seqhash as m
from rope import Rope, KeyedTreap

rng = random.Random(1)
def tm(f, n):
    t = time.perf_counter(); f(); return (time.perf_counter() - t) / n

print("== field multiplication ==")
n = 50_000_000
t = tm(lambda: m._lib.gf_mul_chain(0x1234567, 0xdeadbeefcafef00d, n), n)
print("C (PCLMULQDQ), dependent chain inside C : %6.2f ns/mul  (%.0f M mul/s)" % (t * 1e9, 1 / t / 1e6))
a, b = rng.getrandbits(64), rng.getrandbits(64)
n = 200_000
t = tm(lambda: [m.gf_mul_c(a, b) for _ in range(n)], n)
print("C via ctypes, one call per mul           : %6.0f ns/mul" % (t * 1e9))
n = 20_000
t = tm(lambda: [m.gf_mul_py(a, b) for _ in range(n)], n)
print("pure Python shift-and-xor                : %6.0f ns/mul" % (t * 1e9))
X, Y = os.urandom(32), os.urandom(32)
n = 200_000
t = tm(lambda: [m.mul(X, Y) for _ in range(n)], n)
print("2x2 matrix mul via ctypes (8 field muls) : %6.0f ns/matmul (this is what the trees pay per node)" % (t * 1e9))

print("\n== hashing long byte strings ==")
data = os.urandom(64 << 20)
t = time.perf_counter(); m.h(data); dt = time.perf_counter() - t
print("C backend, 64 MiB      : %.1f MB/s (%.2f s, %.1f ns/byte)" % (len(data) / dt / 1e6, dt, dt / len(data) * 1e9))
small = data[:20000]
t = time.perf_counter(); r = m.hash_py(small); dt = time.perf_counter() - t
assert m.ser(r) == m.h(small)
print("pure Python, 20 kB     : %.4f MB/s (%.2f s)" % (len(small) / dt / 1e6, dt))
import blake3, hashlib
t = time.perf_counter(); blake3.blake3(data).digest(); dt = time.perf_counter() - t
print("(reference) BLAKE3 64 MiB : %.0f MB/s ; " % (len(data) / dt / 1e6), end="")
t = time.perf_counter(); hashlib.sha256(data).digest(); dt = time.perf_counter() - t
print("SHA-256 : %.0f MB/s" % (len(data) / dt / 1e6))

print("\n== rope edits at N = 100,000 ==")
N = 100_000
leaves = [m.leaf(rng.randbytes(16)) for _ in range(N)]
t = time.perf_counter(); R = Rope(seed=5)
for i, lf in enumerate(leaves): R.insert(i, lf)
print("build by %d appends: %.1f s (%.1f us/insert), height %d" % (N, time.perf_counter() - t, (time.perf_counter() - t) / N * 1e6, R.height()))
K = 5000
newl = [m.leaf(rng.randbytes(16)) for _ in range(K)]
pos = [rng.randint(0, N) for _ in range(K)]
t = tm(lambda: [R.insert(p, l) for p, l in zip(pos, newl)], K); print("insert at random index : %6.1f us/op" % (t * 1e6))
pos = [rng.randrange(N) for _ in range(K)]
t = tm(lambda: [R.delete(p) for p in pos], K); print("delete at random index : %6.1f us/op" % (t * 1e6))
rs = [sorted((rng.randint(0, N), rng.randint(0, N))) for _ in range(K)]
t = tm(lambda: [R.range_hash(i, j) for i, j in rs], K); print("range_hash(i,j)        : %6.1f us/op" % (t * 1e6))
def sc():
    global R
    for _ in range(K):
        a, b = R.split(rng.randint(0, N)); R = a.concat(b)
t = tm(sc, K); print("split + concat         : %6.1f us/op" % (t * 1e6))
t = time.perf_counter(); full = m.mul_all(R.leaves()); dt = time.perf_counter() - t
assert full == R.root_hash()
print("(for comparison) from-scratch recompute of root over %d leaves: %.0f ms" % (len(R), dt * 1e3))
