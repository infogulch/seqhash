"""Parts 1-3: field/table sanity checks, test vectors, framing, rope tests."""
import random, struct, time, json, itertools
import blake3
import seqhash as m
from seqhash import gf_mul_py, mat_mul_py, charpoly_irreducible, ser, deser, h, mul, ID_BYTES, leaf
from rope import Rope

R = {}
rng = random.Random(12345)
def rnd(): return rng.getrandbits(64)

print("== Field ==")
R["modulus_irreducible"] = m.modulus_is_irreducible()
print("x^64+x^4+x^3+x+1 irreducible (Rabin):", R["modulus_irreducible"])
bad = 0
for _ in range(20000):
    a, b = rnd(), rnd()
    if m.gf_mul_c(a, b) != gf_mul_py(a, b): bad += 1
print("C vs Python gf_mul mismatches / 20000:", bad); assert bad == 0
for _ in range(50):
    a = rnd() or 1
    assert gf_mul_py(a, m.gf_inv(a)) == 1
    b, c = rnd(), rnd()
    assert gf_mul_py(a, b ^ c) == gf_mul_py(a, b) ^ gf_mul_py(a, c)
assert m.gf_trace(1) == 0
tr1 = sum(m.gf_trace(rnd()) for _ in range(4000))
for _ in range(50):
    a, b = rnd(), rnd(); assert m.gf_trace(a ^ b) == m.gf_trace(a) ^ m.gf_trace(b)
print("inverse/distributivity/trace-linearity spot checks OK; Tr(1)=0; frac Tr=1 over 4000 randoms: %.3f" % (tr1 / 4000))
R["trace1_fraction_4000"] = tr1 / 4000

print("\n== Table ==")
T = m.table(); idx = m.block_indexes()
examined = sum(i + 1 for i in idx); rejected = sum(idx)
R["block_indexes"] = idx
R["table_examined_blocks"] = examined; R["table_rejected_blocks"] = rejected
print("accepted block index per byte (0..255):", idx)
print("blocks examined %d, rejected %d -> rejection rate %.3f; max index %d; histogram %s" % (
    examined, rejected, rejected / examined, max(idx),
    {k: idx.count(k) for k in sorted(set(idx))}))
# re-derive from scratch (not from cache) and compare
for b in range(256):
    M2, i2 = m.gen_entry(b); assert M2 == T[b] and i2 == idx[b]
# unbiased acceptance estimate over a fixed sample of blocks
acc = tot = 0
for b in range(256):
    xof = blake3.blake3(bytes([b]), derive_key_context=m.CONTEXT).digest(length=32 * 40)
    for i in range(40):
        tot += 1; acc += charpoly_irreducible(struct.unpack_from("<4Q", xof, 32 * i))
R["acceptance_rate_sample"] = (acc, tot)
print("acceptance over first 40 XOF blocks of every byte stream: %d/%d = %.4f (theory ~ (1-1/q)^2/2 ~ 0.5)" % (acc, tot, acc / tot))

print("\n== Generator sanity (section 4 style checks) ==")
assert len(set(T)) == 256
dets = {m.det(M) for M in T}; trs = {M[0] ^ M[3] for M in T}
print("256 distinct matrices; distinct dets %d; distinct traces %d; all det!=0: %s" % (
    len(dets), len(trs), all(m.det(M) for M in T)))
# invariant line check, done directly: line <(0,1)> invariant iff b==0; line <(1,s)> invariant iff
# b s^2 + (a+d) s + c == 0 has a root s in F.
def has_invariant_line(M):
    a, b, c, d = M
    if b == 0: return True
    t = a ^ d
    if t == 0: return True                     # b s^2 + c = 0 always has a root (squares)
    # b s^2 + t s + c: substitute s = (t/b) u -> u^2 + u + cb/t^2 ; root iff Tr(cb/t^2) == 0
    z = gf_mul_py(gf_mul_py(c, b), gf_mul_py(m.gf_inv(t), m.gf_inv(t)))
    return m.gf_trace(z) == 0
inv_lines = sum(has_invariant_line(M) for M in T)
print("generators with ANY F-rational invariant line: %d / 256" % inv_lines)
R["generators_with_invariant_line"] = inv_lines
# commuting pairs (C backend)
TB = [ser(M) for M in T]
comm = sum(1 for i, j in itertools.combinations(range(256), 2) if mul(TB[i], TB[j]) == mul(TB[j], TB[i]))
print("commuting pairs among all 32640 generator pairs: %d" % comm)
R["commuting_pairs"] = comm
# random short products
prods = []
for _ in range(3000):
    L = rng.randint(2, 16)
    prods.append(h(bytes(rng.getrandbits(8) for _ in range(L))))
irr = sum(charpoly_irreducible(deser(p)) for p in prods)
scal = sum(1 for p in prods if deser(p)[1] == 0 and deser(p)[2] == 0 and deser(p)[0] == deser(p)[3])
print("3000 random products of length 2..16: irreducible charpoly %d (%.3f), distinct %d, scalar/identity %d" % (
    irr, irr / 3000, len(set(prods)), scal))
R["random_products"] = dict(n=3000, irreducible=irr, distinct=len(set(prods)), scalar=scal)
# exhaustive short strings
hs = {h(b"")} | {h(bytes([a])) for a in range(256)} | {h(bytes([a, b])) for a in range(256) for b in range(256)}
print("distinct hashes over all strings of length <= 2 (1+256+65536=%d): %d" % (1 + 256 + 65536, len(hs)))
R["distinct_len_le2"] = len(hs)

print("\n== Test vectors (32-byte serialization, hex) ==")
tv = {}
for label, data in [("empty", b""), ("0x00", b"\x00"), ("0x61 ('a')", b"a"), ("abc", b"abc"), ("hello world", b"hello world")]:
    c = h(data); p = ser(m.hash_py(data)); assert c == p, label
    tv[label] = c.hex(); print("%-12s %s" % (label, c.hex()))
assert h(b"") == ID_BYTES
R["test_vectors"] = tv
# associativity / split property
s = bytes(rng.getrandbits(8) for _ in range(1000))
assert all(mul(h(s[:k]), h(s[k:])) == h(s) for k in range(0, 1001, 37))
print("(C and pure-Python backends agree on all vectors; H(x||y) == H(x)H(y) at 28 split points)")

print("\n== Framing ==")
uf1, uf2 = m.list_hash([b"ab", b"c"], framed=False), m.list_hash([b"a", b"bc"], framed=False)
f1, f2 = m.list_hash([b"ab", b"c"]), m.list_hash([b"a", b"bc"])
print("unframed ['ab','c'] == ['a','bc'] :", uf1 == uf2, uf1.hex()[:16] + "...")
print("framed   ['ab','c'] == ['a','bc'] :", f1 == f2, f1.hex()[:16] + "...", f2.hex()[:16] + "...")
print("framed   []  vs ['']               :", m.list_hash([]) == m.list_hash([b""]))
assert uf1 == uf2 and f1 != f2
assert f1 == h(m.frame(b"ab") + m.frame(b"c"))
R["framing"] = dict(unframed_equal=uf1 == uf2, framed_equal=f1 == f2)

print("\n== Rope (implicit treap) ==")
elems = [bytes(rng.getrandbits(8) for _ in range(rng.randint(0, 12))) for _ in range(3000)]
leaves = [leaf(e) for e in elems]
flat = m.mul_all(leaves)
A = Rope(seed=1)
for i, lf in enumerate(leaves): A.insert(i, lf)                       # append in order
B = Rope(seed=2); order = list(range(len(leaves))); rng.shuffle(order)
present = []                                                           # insert in random order at correct rank
import bisect
for k in order:
    pos = bisect.bisect_left(present, k); present.insert(pos, k); B.insert(pos, leaves[k])
# C: built as concatenation of independently-built chunks
C = Rope(seed=3)
for start in range(0, len(leaves), 250):
    piece = Rope(seed=100 + start)
    for i, lf in enumerate(leaves[start:start + 250]): piece.insert(i, lf)
    C.concat(piece)
shapes = [(t.height(), t.root.key, len(t), id(t.root.val)) for t in (A, B, C)]
print("heights A/B/C:", A.height(), B.height(), C.height(),
      "| root left-subtree sizes:", [len(t.root.left and Rope(0, t.root.left)) for t in (A, B, C)])
print("roots equal A==B==C:", A.root_hash() == B.root_hash() == C.root_hash(), "| equal flat product:", A.root_hash() == flat)
assert A.root_hash() == B.root_hash() == C.root_hash() == flat
assert A.leaves() == B.leaves() == leaves
R["rope_shapes"] = dict(heights=[A.height(), B.height(), C.height()],
                        root_left_sizes=[len(Rope(0, t.root.left)) for t in (A, B, C)], equal=True)

# randomized edit test
seq = list(leaves); rope = A; ops = {"insert": 0, "delete": 0, "split+concat": 0, "range": 0}; checks = 0
t0 = time.time()
for step in range(6000):
    r = rng.random()
    if r < 0.4 or not seq:
        i = rng.randint(0, len(seq)); lf = leaf(rng.randbytes(rng.randint(0, 10)))
        seq.insert(i, lf); rope.insert(i, lf); ops["insert"] += 1
    elif r < 0.75:
        i = rng.randrange(len(seq)); del seq[i]; rope.delete(i); ops["delete"] += 1
    elif r < 0.85:
        i = rng.randint(0, len(seq)); a, b = rope.split(i)
        assert a.root_hash() == m.mul_all(seq[:i]) and b.root_hash() == m.mul_all(seq[i:])
        rope = a.concat(b); ops["split+concat"] += 1
    else:
        i = rng.randint(0, len(seq)); j = rng.randint(i, len(seq))
        assert rope.range_hash(i, j) == m.mul_all(seq[i:j]); ops["range"] += 1
    if step % 100 == 0:
        assert rope.root_hash() == m.mul_all(seq); assert rope.leaves() == seq; checks += 1
assert rope.root_hash() == m.mul_all(seq)
print("randomized: 6000 ops %s, %d full from-scratch root recomputes + every split/range checked -> all OK (%.1fs), final N=%d" % (
    ops, checks + 1, time.time() - t0, len(seq)))
R["rope_random_test"] = dict(ops=ops, full_checks=checks + 1, final_n=len(seq), ok=True)
json.dump(R, open("results_core.json", "w"), indent=1)
