# Discrete-log / group-order analysis of seqhash (table v1)

**Table:** BLAKE3 derive_key context `Associative sequence hash 2x2 v1`
**Field:** GF(2^64) = GF(2)[x]/(x^64 + x^4 + x^3 + x + 1)
**Question:** can discrete-log / group-order structure of the curated table break the hash (find collisions)?

## Bottom line

**No practical break with short explicit messages. Certificational collisions are immediate for any split word. Succinct expandable-message collisions (describe `w` repeated `k` times) are easy and were found.**

| Attack | Work | Collision | Practical? |
|---|---|---|---|
| Generator `b^k` vs empty | n/a — smallest k ≈ 2^118.41 | ≥ 2^118 bytes | no |
| Any split word `w^(q−1)` vs empty | 1 (pick any split w) | ≈ 2^64 · \|w\| bytes | certificational only |
| Smooth-order search, D ≈ 2^54.41 | **measured ~2^18** (first hit at 270 746 trials) | succinct `(w,k)`; expanded ≈ 2^56.4 bytes | succinct **yes**; explicit no |
| Smooth-order, D ≈ 2^48 | **estimate 2^33**; 8 min run reached only 2^28.25, 0 hits | expanded ≈ 2^50 bytes | succinct possible; not completed here |
| Smooth-order, explicit msg ≤ 2^32 B | **estimate 2^65** | ≤ 4 GiB | below birthday, not run |
| Smooth-order, explicit msg ≤ 1 MiB | **estimate 2^89** | ≤ 2^20 B | expensive |
| Projective order \| 274177 | **estimate ~2^47** to find word; then ×ord(λ)≈2^64 | ~2^82 bytes typical | no |
| Commuting-word + torus DLP | DLP ~2^23, same-torus search ~2^128 | varies | no better than birthday |
| Determinant DLP | easy in F_{2^64}^* | 64-bit projection only | not a full-hash collision |
| Generic birthday | ~2^128 | two short strings | baseline |

Toy fields GF(2^8)…GF(2^20) confirm the order attack works (verified by direct hashing) and scales as ~2^n message length; birthday scales as 2^{2n}.

---

## 1. Number theory (verified with sympy)

```
2^64 − 1 = 3 · 5 · 17 · 257 · 641 · 65537 · 6700417
2^64 + 1 = 274177 · 67280421310721
2^128 − 1 = product of those 9 primes (all prime; largest ≈ 2^45.94)
```

Correction to a common slip: `3·5·17·257·641·65537 = 2753074036095 ≈ 2^41.32`, **not** 2^32−1.
`2^32−1 = 3·5·17·257·65537` (641 divides `2^32+1`).

Matrix consequences in GL(2, F_{2^64}):
- **Irreducible charpoly** → nonsplit torus, order \| q²−1; identity `M^{q+1} = det(M)·I`.
- **Split distinct eigenvalues** → order \| q−1.
- **Repeated eigenvalue, non-scalar** → order \| 2(q−1).
- **Scalar** → order \| q−1.

Pohlig–Hellman DLP in F_{2^128}^* is easy (~2^23 BSGS on the 2^46 factor). That alone does not break the hash.

---

## 2. Generator orders (all 256, exact)

From `analyze_generators.py` / `analyze.c` (factorisation + `M^{N/p}` tests).

| Quantity | Measured |
|---|---|
| Charpoly type | all 256 irreducible (by table filter) |
| Multiplicative order | **min 441351967472034323558203122479595605 ≈ 2^118.41** (byte 177); max = q²−1; **132/256 full** |
| Orders < 2^40 | **0** |
| Projective order | **all 256 = q+1 = 2^64+1** |
| Proj = 274177 | **0** |
| det-order in F_q^* | min = 23925738098196565 ≈ 2^54.41; max = q−1 |

Order bit-length histogram (floor(log2)): `{118:1, 120:1, 122:3, 123:5, 124:20, 125:31, 126:63, 128:132}`
(C `clz`-based histogram labels the same min as 119 because it reports bit_length = floor(log2)+1.)

**Identities checked for every generator:** `M^{q+1} = det(M)·I` and `M^{q²−1} = I`.

**Implication:** no `b^k` vs empty collision with practical k.

---

## 3. Short words

### Length 2 — all 65 536 (`analyze.c`)

| Type | Count | Fraction |
|---|---|---|
| irreducible | 32 930 | 0.5026 |
| split | 32 606 | 0.4975 |
| repeated / scalar | 0 | 0 |

- Min split order: **23 925 738 098 196 565 ≈ 2^55** (words `2e9d`, `9d2e`) — equal to `(q−1)/(3·5·17)`.
- Split orders dividing `2^16−1`, `2^32−1`, or `≈2^41.3`-smooth: **0 / 32 606**.
- Orders < 2^40 or < 2^48: **0**.
- Split order bit histogram: `{55:2, 58:6, 59:14, 60:76, 61:150, 62:1158, 63:3588, 64:27612}`.

### Sample 1e6 words, lengths 3–8

Types: 0 / 0 / 500 382 split (0.5004) / 499 618 irr.
Among split: orders \| 2^16−1, 2^32−1, ~2^41.3-smooth: **0**; orders < 2^40: **0**.
Min order observed: again ≈ 2^55.

### Identity checks (fast exp)

- Split word `0006`: `H(w)^{q−1} = I` ✓
- Irr word `0000`: `H(w)^{q²−1} = I` and `H(w)^{q+1} = det·I` ✓

Every split word therefore yields a certificational collision of length ≈ 2^64 · \|w\| bytes.

### Projective order \| 274177

`check_proj.c`, 2e6 random words: **0 / 999 156** irr hits with `M^{(q+1)/274177}` scalar (expected ≈ 0.004). Generators: 0/256.
An earlier `analyze.c` sample counter of 4 was **not reproduced** and is discarded. Rate ≈ 2^{−46} per irr word.
Even with a hit, finishing `M^{274177·ord(λ)} = I` typically needs another ~2^64 factor → message ~2^82 bytes.

---

## 4. Smooth-order attack

### Cost model (estimate)

```
P(random word has order | D) ≈ ½ · [D/(q−1)]²     # half split, both eigs in subgroup of size D
work ≈ 2 / [D/(q−1)]²
collision: w^ord vs empty, ord|D, expanded length = ord·|w|
```

| D | ≈2^ | work ≈2^ | expanded msg ≈2^ |
|---|---|---|---|
| 2^32−1 | 32 | 65 | 32 |
| 3·5·17·257·641·65537 | 41.3 | 46.4 | 41.3 |
| (q−1)/65537 = 281470681808895 | 48 | **33** | 48 |
| (q−1)/(3·5·17) = 23925738098196565 | 54.41 | **20.2** | 54.41 |
| q−1 (any split) | 64 | 1 | 64 |

Full table: `results_cost.txt`.

Under an **expanded-message budget** (estimate, cheapest D ≤ budget):

| msg ≤ | best D ≈ | work ≈ |
|---|---|---|
| 2^20 B (1 MiB) | 2^19.9 | 2^89 |
| 2^32 B (4 GiB) | 2^32 | 2^65 |
| 2^40 B | 2^40 | 2^49 |
| 2^48 B | 2^48 | 2^33 |
| 2^54 B | 2^54.4 | 2^20 |

### Measured search

**D = 23925738098196565 ≈ 2^54.41** (`find_smooth.c`):

- 3 hits in 5e6 trials (1.32 s); first at trial **270 746**.
- Re-checked via Python ctypes: `H(7a6214bc)^D = I`, type split, and `H(w·100) = H(w)^100`.
- Example succinct collision:

```
word  = 7a6214bc
order = 23925738098196565
H( (7a6214bc)^order ) = I = H(empty)
expanded length = 95702952392786260 bytes ≈ 2^56.41
```

Also found: `36149215`, `c86925a5` (same order).

**D = 281470681808895 ≈ 2^48** (`find_smooth48.c`, 8 min wall cap):

- Probe/search rate ≈ **0.66–0.74 M tests/s** (D has Hamming weight 32 vs 16 for D≈2^54, so pow is heavier).
- Ran **318 557 191 ≈ 2^28.25** trials, **0 hits**.
- Consistent with expected work 2^33 (covered ~3.7% of expectation).
- ETA to expected hit at measured rate: ~2^33 / 0.66e6 ≈ **3.6 hours** (estimate) — not run to completion.

### Practicality

- **Succinct / expandable-message model** (adversary outputs `(w, k)`): collision resistance is **broken at ~2^18–2^20 work** (measured). One message is empty; the other is an enormous repetition.
- **Standard explicit-message model**: a 2^56-byte string cannot be emitted. With expanded length ≤ 2^32 bytes, estimate work ~2^65 (below birthday 2^128, not run). With ≤ 1 MiB, estimate ~2^89.

For seqhash as a fingerprint over mutually trusted data, an adversary who can append ~2^54 silent repetitions is already outside the threat model. The attack matters if collision resistance against malicious inputs is claimed.

---

## 5. Other attacks

### Commuting-word / torus DLP

If `H(u), H(v)` share a cyclic subgroup of a nonsplit torus, PH gives `x,y` with `H(u)^x = H(v)^y`.
DLP cost ~2^23. Matching torus: #nonsplit maximal tori ~ q² ⇒ P(share) ~ 2^{−128}. **Not cheaper than birthday.**

### Determinant homomorphism

`det ∘ H : bytes* → F_q^*` is a monoid hom into a group of order 2^64−1 (smooth ⇒ easy DLP).
- Collisions on the **64-bit projection** are free (e.g. byte permutations preserving the multiset of `det(M_b)`).
- Does **not** collide the matrix-valued hash.

### Generic birthday

Digest 256 bits / \|GL(2,q)\| ≈ 2^256 ⇒ ~2^128 short-string hashes.

---

## 6. Toy-scale validation (`toy.py`)

Same construction over GF(2^n). Order-attack collisions verified by **direct hashing** of the expanded message.

| n | modulus | gen min order | best split order | order-collision msg len | birthday work (exp 2^{2n}) |
|---|---|---|---|---|---|
| 8 | 0x11b | 3855 ≈ 2^11.9 | 255 | **510** verified `(0341)^255` | **77 226** (exp 65 536) |
| 12 | 0x1009 | 28 197 ≈ 2^14.8 | 4095 | **8190** verified | miss @ 2e6 (exp 2^24) |
| 16 | 0x1002b | ≈ 2^24.0 | 65 535 | **131 070** verified | miss @ 4e5 (exp 2^32) |
| 20 | 0x100009 | ≈ 2^31.1 | 349 525 | **699 050** verified | miss @ 1e5 (exp 2^40) |

Also verified: generator powers equal empty when order ≤ 2e6 (n=8,12); `H(w)^{q−1}=I` for a split w with direct hash when length permits.

**Scaling:** order-attack message length tracks ~q = 2^n (or a large divisor); birthday tracks 2^{2n}. Extrapolating the order attack to n=64 recovers §4.

---

## 7. Surprises

1. **All 256 generators have full projective order q+1.** None sit in the index-274177 subgroup.
2. **Smallest observed split orders equal exactly `(q−1)/(3·5·17)`**, not smaller — and that same value is the minimum det-order among generators. The subgroup lattice is coarse.
3. **Succinct collisions at D≈2^54 are trivial to find** (~3·10^5 trials). This is the real dent in any collision-resistance claim that allows expandable messages.
4. **No scalar or repeated-eigenvalue products** appeared among 65 536 length-2 words or 1e6 longer samples — consistent with ~1/q probabilities.
5. Hamming weight of D dominates search throughput (D≈2^48, wt=32: ~0.7 M/s; D≈2^54, wt=16: several M/s).

---

## 8. What this does not say

- Does not prove collision resistance against other attacks (short generator relations, representation-theoretic attacks, etc.).
- Does not produce a short explicit colliding pair of natural-looking messages.
- Attack code is research tooling, not constant-time, not production.

---

## 9. Files / how to re-run

| file | role |
|---|---|
| `orders.py` | Python order helpers over `libgf64.so` |
| `analyze.c` | generator + len-2 + 1e6-sample sweep |
| `check_proj.c` | 2e6-word projective-order rate check |
| `find_smooth.c` | succinct collision search, D≈2^54 |
| `find_smooth48.c` | same for D≈2^48 (8 min wall cap) |
| `toy.py` | GF(2^{8,12,16,20}) collisions |
| `results_*.txt/json` | raw outputs |

```
gcc -O3 -mpclmul -msse4.1 -o analyze analyze.c && ./analyze ../seqhash_table_v1.bin
gcc -O3 -mpclmul -msse4.1 -o find_smooth find_smooth.c -lm && ./find_smooth ../seqhash_table_v1.bin
gcc -O3 -mpclmul -msse4.1 -o find_smooth48 find_smooth48.c -lm && ./find_smooth48 ../seqhash_table_v1.bin
../.venv/bin/python -u toy.py
```
