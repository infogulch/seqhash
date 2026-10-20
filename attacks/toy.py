"""Toy-scale seqhash over GF(2^n): find verified collisions via order and birthday."""
from __future__ import annotations
import blake3, math, random, time, json, itertools, sys
print = lambda *a, **k: (__builtins__.print(*a, **k), sys.stdout.flush())

def bit_mod_mul(a, b, mod, deg):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a & (1 << deg): a ^= mod
    return r

def bit_mod_pow(a, e, mod, deg):
    r = 1
    while e:
        if e & 1: r = bit_mod_mul(r, a, mod, deg)
        a = bit_mod_mul(a, a, mod, deg); e >>= 1
    return r

def is_irreducible_poly(p, deg):
    if p.bit_length() - 1 != deg: return False
    def x_pow2k(k):
        s = 2
        for _ in range(k): s = bit_mod_mul(s, s, p, deg)
        return s
    if x_pow2k(deg) != 2: return False
    d = deg; primes = set()
    for q in range(2, deg + 1):
        if d % q == 0:
            while d % q == 0: d //= q
            primes.add(q)
    if d > 1: primes.add(d)
    def pmod(x, m):
        dm = m.bit_length()
        while x.bit_length() >= dm: x ^= m << (x.bit_length() - dm)
        return x
    for q in primes:
        g = x_pow2k(deg // q) ^ 2
        a, b = p, g
        while b: a, b = b, pmod(a, b)
        if a != 1: return False
    return True

def find_irreducible(deg):
    for low in range(1, 1 << min(deg, 20)):
        p = (1 << deg) | low
        if is_irreducible_poly(p, deg): return p
    raise RuntimeError("no irr")

class F:
    __slots__ = ("n", "mod", "mask")
    def __init__(self, n):
        self.n = n; self.mod = find_irreducible(n); self.mask = (1 << n) - 1
    def mul(self, a, b): return bit_mod_mul(a, b, self.mod, self.n)
    def pow(self, a, e): return bit_mod_pow(a, e, self.mod, self.n)
    def inv(self, a): return self.pow(a, (1 << self.n) - 2)
    def trace(self, z):
        t = 0; s = z
        for _ in range(self.n): t ^= s; s = self.mul(s, s)
        return t & 1

def mmul(f, X, Y):
    a,b,c,d = X; e,f_,g,h = Y; m = f.mul
    return (m(a,e)^m(b,g), m(a,f_)^m(b,h), m(c,e)^m(d,g), m(c,f_)^m(d,h))

def mpow(f, M, e):
    acc = (1,0,0,1); base = M
    while e:
        if e & 1: acc = mmul(f, acc, base)
        base = mmul(f, base, base); e >>= 1
    return acc

def det(f, M):
    a,b,c,d = M; return f.mul(a,d) ^ f.mul(b,c)

def ctype(f, M):
    a,b,c,d = M; t = a ^ d
    if b == 0 and c == 0 and a == d: return "scalar"
    if t == 0: return "repeated"
    n = det(f, M)
    z = f.mul(n, f.mul(f.inv(t), f.inv(t)))
    return "irreducible" if f.trace(z) == 1 else "split"

def cirr(f, M):
    return ctype(f, M) == "irreducible" and det(f, M) != 0

def gen_table(f, ctx):
    table = []; idxs = []
    for b in range(256):
        xof = blake3.blake3(bytes([b]), derive_key_context=ctx).digest(length=32 * 64)
        for i in range(64):
            block = xof[32*i:32*i+32]
            M = tuple(int.from_bytes(block[k*8:(k+1)*8], "little") & f.mask for k in range(4))
            if cirr(f, M):
                table.append(M); idxs.append(i); break
        else:
            raise RuntimeError(f"no matrix b={b}")
    return table, idxs

def h(f, table, w):
    acc = (1,0,0,1)
    for byte in w: acc = mmul(f, acc, table[byte])
    return acc

def factor(N):
    fac = {}; d = 2
    while d * d <= N:
        while N % d == 0: fac[d] = fac.get(d,0)+1; N //= d
        d += 1 if d == 2 else 2
    if N > 1: fac[N] = fac.get(N,0)+1
    return fac

def morder(f, M, typ=None):
    typ = typ or ctype(f, M)
    q = 1 << f.n
    if typ == "irreducible": N = q*q - 1
    elif typ == "scalar": N = q - 1; a = M[0]
    elif typ == "split": N = q - 1
    else: N = 2*(q - 1)
    if typ == "scalar":
        ord_ = N
        for p in factor(N):
            while ord_ % p == 0 and f.pow(a, ord_//p) == 1: ord_ //= p
        return ord_
    assert mpow(f, M, N) == (1,0,0,1)
    ord_ = N
    for p in factor(N):
        while ord_ % p == 0 and mpow(f, M, ord_//p) == (1,0,0,1): ord_ //= p
    return ord_

def run(n):
    print(f"\n{'='*60}\nGF(2^{n})")
    f = F(n); q = 1 << n
    print(f"modulus 0x{f.mod:x}")
    ctx = f"Associative sequence hash 2x2 toy n={n} v1"
    t0 = time.time(); table, idxs = gen_table(f, ctx)
    print(f"table in {time.time()-t0:.2f}s; max idx {max(idxs)}; "
          f"rej {sum(idxs)/sum(i+1 for i in idxs):.3f}")

    # generator orders
    t0 = time.time()
    g_ords = []
    for b, M in enumerate(table):
        g_ords.append(morder(f, M))
    print(f"gen orders in {time.time()-t0:.2f}s: min={min(g_ords)} (~2^{math.log2(min(g_ords)):.2f}) "
          f"max={max(g_ords)} (~2^{math.log2(max(g_ords)):.2f})")
    # Practical gen collision?
    order_collisions = []
    for b, o in enumerate(g_ords):
        if o <= 2_000_000:
            assert h(f, table, bytes([b])*o) == (1,0,0,1)
            order_collisions.append(dict(kind="gen", byte=b, order=o, msg_len=o, verified=True))
            print(f"  VERIFIED gen collision: byte {b}^{o} == empty (len {o})")
            break

    # Search split words for small order (faster: only order-compute splits)
    rng = random.Random(n * 999)
    best = None; checked = 0; split_checked = 0
    t0 = time.time()
    budgets = {8: (3, 30000), 12: (3, 50000), 16: (4, 80000), 20: (4, 40000)}
    maxL, budget = budgets[n]
    for i in range(budget):
        L = 1 + (i % maxL)
        w = bytes(rng.getrandbits(8) for _ in range(L))
        M = h(f, table, w)
        typ = ctype(f, M)
        checked += 1
        if typ not in ("split", "repeated", "scalar"):
            continue
        split_checked += 1
        o = morder(f, M, typ)
        if best is None or o < best[0]:
            best = (o, w, typ)
        if o * L <= 2_000_000 and o <= 500_000:
            long = w * o
            ok = h(f, table, long) == (1,0,0,1)
            order_collisions.append(dict(kind="word", word=w.hex(), L=L, order=o,
                                         type=typ, msg_len=o*L, verified=ok))
            print(f"  VERIFIED word collision: ({w.hex()})^{o} == empty (len {o*L}) ok={ok}")
            break
    print(f"order-search: checked {checked} ({split_checked} split) in {time.time()-t0:.2f}s; "
          f"best order {best[0]} (~2^{math.log2(best[0]):.2f}) type={best[2]}" if best else "no split found")

    # Certificational: pick one split, show M^(q-1)=I; if small, verify by hashing
    split_demo = None
    for _ in range(10000):
        w = bytes([rng.getrandbits(8), rng.getrandbits(8)])
        M = h(f, table, w)
        if ctype(f, M) == "split":
            ok_pow = mpow(f, M, q-1) == (1,0,0,1)
            if 2*(q-1) <= 3_000_000:
                ok_h = h(f, table, w*(q-1)) == (1,0,0,1)
                split_demo = dict(word=w.hex(), q_m1=q-1, msg_len=2*(q-1),
                                  mat_pow_ok=ok_pow, direct_hash_ok=ok_h)
            else:
                split_demo = dict(word=w.hex(), q_m1=q-1, msg_len=2*(q-1),
                                  mat_pow_ok=ok_pow, direct_hash_ok="skipped")
            print("split cert demo:", split_demo)
            break

    # Birthday
    t0 = time.time()
    seen = {}; hit = None
    # expected ~2^{2n}; cap work
    caps = {8: 300_000, 12: 2_000_000, 16: 400_000, 20: 100_000}
    limit = caps[n]
    for i in range(limit):
        L = 2 + (i & 3)
        w = bytes(rng.getrandbits(8) for _ in range(L))
        hv = h(f, table, w)
        if hv in seen and seen[hv] != w:
            ok = h(f, table, seen[hv]) == h(f, table, w) == hv
            hit = dict(w1=seen[hv].hex(), w2=w.hex(), work=i+1, verified=ok)
            break
        seen[hv] = w
    print(f"birthday: {'HIT' if hit else 'miss'} work={hit['work'] if hit else limit} "
          f"in {time.time()-t0:.2f}s (expected ~2^{2*n}={1<<(2*n)})")
    if hit: print(" ", hit)

    practical = None
    if order_collisions:
        practical = min(order_collisions, key=lambda c: c["msg_len"])
    elif best:
        practical = dict(kind="best", order=best[0], word=best[1].hex(), type=best[2],
                         msg_len=best[0]*len(best[1]), verified="not_built_too_long")

    return dict(n=n, mod=hex(f.mod), gen_min_order=min(g_ords), gen_max_order=max(g_ords),
                gen_min_bits=math.log2(min(g_ords)),
                order_collisions=order_collisions[:8],
                best_order=dict(order=best[0], bits=math.log2(best[0]),
                                word=best[1].hex(), type=best[2]) if best else None,
                split_demo=split_demo, birthday=hit, birthday_expected=1<<(2*n),
                practical=practical)

def main():
    all_r = {}
    for n in (8, 12, 16, 20):
        all_r[n] = run(n)
    json.dump(all_r, open("results_toy.json","w"), indent=1, default=str)
    print("\n\n=== SCALING SUMMARY ===")
    print(f"{'n':>4} {'gen_min':>14} {'best_ord':>14} {'ord_msglen':>12} {'bday_work':>12} {'bday_exp':>12}")
    for n,r in all_r.items():
        bo = r["best_order"]["order"] if r["best_order"] else None
        ml = r["practical"]["msg_len"] if r["practical"] else None
        bw = r["birthday"]["work"] if r["birthday"] else f">{r['birthday_expected']}"
        print(f"{n:>4} {r['gen_min_order']:>14} {str(bo):>14} {str(ml):>12} {str(bw):>12} {r['birthday_expected']:>12}")
    print("wrote results_toy.json")

if __name__ == "__main__":
    main()
