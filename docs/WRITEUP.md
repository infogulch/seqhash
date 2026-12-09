# Seqhash: What Survives When You Try to Build a Left-and-Right-Extensible Cryptographic Hash

*A design report, cryptanalysis, and working prototype of associative matrix hashes and elastic sharded verifiable ropes.*

---

## 1. Motivation

Standard cryptographic hashes (SHA-256, BLAKE3) are one-way and tree- or stream-structured: extending a digest on the left, splicing in the middle, or rebalancing a tree changes the output unless everyone commits to the same chunking rules.

What if a hash is deliberately a **non-commutative monoid homomorphism**:

```math
H(x \Vert y) = H(x) \cdot H(y), \qquad H(\varepsilon) = I,
```

so that *any* parenthesization, tree rotation, split, or concat produces the **exact same digest** with $O(1)$ per-node state and $O(\log N)$ updates?

This note summarizes what broke when we tried to build that using $2\times 2$ matrix groups (Cayley hashes), where the hard theoretical walls are, what actually survives known attacks, and how it benchmarks against the boring baseline—a plain BLAKE3 `(hash, count)` Merkle rope. All Rust code and reproducible benchmarks live in this repository (`src/`, `examples/bench_merkle_rope.rs`, `pcd/`; earlier C/Python cryptanalysis harnesses are archived in git history at commit `966ef10`).

---

## 2. What Broke Along the Way

### 2.1 Non-invertible rings degenerate to zero
An early 2021 prototype hashed elements into $8\times 8$ matrices over $\mathbb{Z}/256\mathbb{Z}$. Within twenty minutes of publication, poncho pointed out that singular matrices collapse rank irreversibly: multiplying ~3,000 *unmalicious* random matrices already yielded the all-zero matrix. Moving into a group ($`\mathrm{GL}_n`$ / $`\mathrm{SL}_n`$ over a field) eliminates degeneration.

### 2.2 Binary fields (`gf2e64` and `gf2e127`) fail faster than birthday
Our first frozen construction, **`gf2e64`**, maps each byte to a BLAKE3-derived matrix in $`\mathrm{GL}(2, \mathbb{F}_{2^{64}})`$ filtered for irreducible characteristic polynomials (32-byte digests, ~129 MB/s with PCLMULQDQ). Despite passing table hygiene (0/32,640 commuting pairs, girth $> 6$), three attack families dismantle adversarial claims:

1. **Smooth-order & central collisions:** $2^{64}-1 = 3\cdot 5\cdot 17\cdot 257\cdot 641\cdot 65537\cdot 6700417$ is smooth. Any split word $w$ satisfies $H(w)^{2^{64}-1} = I$, breaking **unrestricted succinct repeats `(w, k)` in $O(1)$**. For explicit messages, projective-order central hits ($H(w)^D = \lambda I \implies H(w^D \Vert u) = H(u \Vert w^D)$) cost $\sim 2q/D$ ($\approx 2^{35.3}$ at 4 GiB; concrete length-5 hit `f78d324552` measured).
2. **Mullan–Tsaban short collisions:** Generic birthday on $`\mathbb{P}^1(\mathbb{F}_q)`$ finds Borel words fixing $\infty$ in $O(\sqrt{q})$, predicting explicit $\sim 1$ KiB collisions in **about $2^{32}$ work** on `gf2e64` (theoretical estimate; full $2^{32}$ run not executed here) and **about $2^{63.5}$ work** on `gf2e127` ($`\mathrm{SL}(2, \mathbb{F}_{2^{127}})`$).
3. **Elementary Bruhat + Borel + DLP preimages (no FPPR needed; *theoretical estimate, not implemented*):** Even without characteristic-2 polynomial-system factoring (FPPR/Petit), combining Mullan–Tsaban's Borel step with easy finite-field DLP and the Bruhat decomposition $`T = B_1 M_0 B_2`$ breaks preimages, universal relations $H(z)=I$, and chosen-prefix collisions:
   - *One-time precomputation:* find $m \approx 100\text{–}250$ Borel words $w_i$ fixing $\infty$ ($\sim \sqrt{m\cdot q}$ work: $\sim 2^{35}\text{–}2^{37}$ on `gf2e64`, $\sim 2^{66}\text{–}2^{68}$ on `gf2e127`).
   - *Trivial diagonal DLP:* compute discrete logs of diagonal entries in $`\mathbb{F}_q^{\times}`$—milliseconds via Pohlig–Hellman for $`\mathbb{F}_{2^{64}}^{\times}`$, and fast via Coppersmith (1984) / Function Field Sieve (quasi-polynomial in characteristic 2) for $`\mathbb{F}_{2^{127}}^{\times}`$.
   - *Bruhat factorization:* fix any generator $M_0$ with bottom-left entry $c \neq 0$. In $`B_1 M_0 B_2 = T`$, both $`(2,1) = \beta_1 c \alpha_2`$ and $\det$ depend *only* on the diagonals of $B_1$ and $B_2$. A small modular subset-sum over the $w_i$ matches them in milliseconds.
   - *Linear adjustment over* $`\mathbb{F}_2`$: using $`u_1 = w_1 w_2`$ and $`u_2 = w_2 w_1`$ (identical diagonal $(\alpha,\beta)$, distinct top-right entries), appending $`\prod_{i=0}^{n-1} u_{s_i}`$ spans all of $`\mathbb{F}_{2^n}`$ linearly over $`\mathbb{F}_2`$. Two $n\times n$ linear solves match $(1,1)$ and $(2,2)$ exactly; $(1,2)$ follows from $\det$ and $`t_{21}\neq 0`$.
   - *Result (theoretical estimate, not implemented or run):* after one-time precomputation, **arbitrary $\sim 3\text{–}4$ KiB preimages on `gf2e64` take milliseconds**, and **`gf2e127` preimage resistance is capped at $\sim 2^{66}\text{–}2^{68}$**.

| Construction | Group | Best known explicit collision | Best known preimage / $H(z)=I$ | Succinct `(w,k)` |
|---|---|---|---|---|
| `gf2e64` | $`\mathrm{GL}(2, \mathbb{F}_{2^{64}})`$ | $\sim 2^{32}$ (est., broken) | $\sim 2^{35}\text{–}2^{37}$ precomp + ms (est., broken) | $O(1)$ |
| `gf2e127` | $`\mathrm{SL}(2, \mathbb{F}_{2^{127}})`$ | $\sim 2^{63.5}$ (est.) | $\sim 2^{66}\text{–}2^{68}$ precomp + ms (est.) | $O(1)$ |
| `fp256` *(draft, unproven)* | $`\mathrm{PSL}(2, \mathbb{F}_p)`$ | $\sim 2^{128}$ (design target, not a proof) | $\sim 2^{128}$ one-time precomp (design target, not a proof) | $O(1)$ (forbid) |

---

## 3. Prime-Field `fp256` and the 3-Mul Shear-Triple Map

To push both Mullan–Tsaban and the one-time Bruhat+Borel precomputation to $\sim 2^{128}$ while escaping characteristic-2 FPPR/Petit factoring and smooth subgroup orders, we move to the simple group $`\mathrm{PSL}(2, \mathbb{F}_p) = \mathrm{SL}(2, \mathbb{F}_p)/\lbrace\pm I\rbrace`$ over:

```math
p = 2^{256} - 607613 = \mathtt{0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffff6ba83}.
```

$c = 607613 = \mathtt{0x9457d}$ (20 bits) is the smallest $c > 0$ such that $p$, $q_1 = (p-1)/2$ (255-bit), and $q_2 = (p+1)/12$ (253-bit) are prime—deterministically verified in `tests/primality.rs` via Pocklington and Goldwasser–Kilian/Atkin–Morain ECPP certificates. Full field multiplication takes 16 `u64×u64` limb products (`mul_wide`), followed by pseudo-Mersenne reduction (`2^256 ≡ c mod p`) in 4 `u64×u64` products plus one small fold in pure safe Rust.

### Element mode: 3 multiplications, zero inversions
For ordered sequences of records (DB rows, logs, ropes of chunks), per-byte matrix multiplication is slow (~6.5 MB/s in safe Rust). Instead, **`fp256::hash_element`** derives three uniform field elements $`(x, y, z) \in \mathbb{F}_p^3`$ with $y \neq 0$ (explicitly rejected if $y=0$) from BLAKE3 and multiplies three elementary shears:

```math
E(e) = \begin{pmatrix}1 & x \\ 0 & 1\end{pmatrix}
       \begin{pmatrix}1 & 0 \\ y & 1\end{pmatrix}
       \begin{pmatrix}1 & z \\ 0 & 1\end{pmatrix}
     = \begin{pmatrix}1 + xy & x + z + xyz \\ y & 1 + yz\end{pmatrix} \pmod p.
```

- **Identically $\det = 1$** using only **3 field multiplications** (`xy`, `yz`, `xyz`) and **zero inversions or square roots**.
- **Exact bijection** from $`\lbrace(x,y,z) \in \mathbb{F}_p^3 : y \neq 0\rbrace`$ onto $`\lbrace M \in \mathrm{SL}(2, \mathbb{F}_p) : c \neq 0\rbrace`$ ($p/(p+1) = 1 - 1/(p+1)$ of the group), with unique inverse $y = c$, $x = (a-1)c^{-1}$, $z = (d-1)c^{-1}$. Note that $E$ itself is trivially invertible as a map; security rests on BLAKE3 preimage resistance for single elements and the word/factoring problem in $`\mathrm{PSL}(2, \mathbb{F}_p)`$ for products.
- **Speed:** **~602 MB/s** streaming (`update_element`) / **~687 MB/s** (`hash_element`) on 1 KiB elements (**~330 ns/item** on 32 B items) in pure safe Rust, and **7.13 µs/op** per AVL rope insert at $N = 10^6$ among trusting peers.

*Honest caveats:* Cayley hashing in $`\mathrm{PSL}(2, \mathbb{F}_p)`$ has **no security reduction** to a standard assumption like DLP or SIS; $\sim 2^{128}$ is a design target against known generic attacks, not a theorem. Furthermore, the $\sim 2^{128}$ Bruhat+Borel preimage bound is a **one-time precomputation** amortized across all targets (and 256-bit $`\mathbb{F}_p^{\times}`$ DLP is practical via NFS, so the twin-safe prime stops smooth-order attacks rather than post-Borel DLP). Against quantum adversaries, BHT collision search on $`\mathbb{P}^1(\mathbb{F}_p)`$ costs $\sim p^{1/3} \approx 2^{85}$.

---

## 4. The Verifiability Wall (and Why Sorted Maps Don't Need Seqhash)

### 4.1 Bare opaque products cannot authenticate edits or sortedness
Suppose a light client trusts that $\mathrm{root} = H(10)H(20)H(30)H(40)$ commits to a sorted index `[10, 20, 30, 40]`, asks an untrusted server to insert $x = 25$, and verifies:
1. $p < x < s$,
2. $P \cdot H(p) \cdot H(s) \cdot S = \mathrm{root}$, and
3. $\mathrm{root}' = P \cdot H(p) \cdot H(x) \cdot H(s) \cdot S$.

Even in `fp256`, the server can insert $25$ at an **unsorted** slot—producing the exact hash of `[10, 25, 20, 30, 40]`—in nanoseconds. Let $A = H(10)$, $B = H(20)H(30)H(40)$, pick *any* $p < 25 < s$ (even the real neighbors $20, 30$), and set:

```math
P' = A \cdot H(p)^{-1}, \qquad S' = H(s)^{-1} \cdot B, \qquad \mathrm{root}' = A \cdot H(25) \cdot B.
```

All three checks pass identically because $H(p)^{-1}$ and $H(s)^{-1}$ cancel out. Computing the **algebraic matrix inverse** takes **zero multiplications**:

```math
\begin{pmatrix}a & b \\ c & d\end{pmatrix}^{-1} = \begin{pmatrix}d & -b \\ -c & a\end{pmatrix},
```

even though finding an explicit *preimage* of $H(p)^{-1}$ is targeted at $\sim 2^{128}$.

### 4.2 Why you cannot just pick a "hard-to-invert" finite associative monoid
Any fixed-size associative hash ($k$ bits) defines a finite monoid $M$ of size $\le 2^k$:
- **Concrete groups:** Every explicit group used in cryptography ($`\mathrm{GL}_n/\mathrm{SL}_n`$, $`\mathbb{Z}_N^{\times}`$, class groups $\mathrm{Cl}(\Delta)$, elliptic curves) computes $A^{-1}$ in $O(1)$ or polynomial time *without* knowing the group order. That alone is enough for the §4.1 forgery.
- **Non-group finite monoids:** By Green's relations and the **Rees–Suschkewitsch theorem**, products of non-units descend in Green's $\mathcal{J}$-order until stabilizing in a regular $\mathcal{J}$-class (e.g., collapsing to zero as in poncho's $\mathbb{Z}/256\mathbb{Z}$ break, or hitting an idempotent $e^n = e$), whose Rees-matrix structure over a maximal subgroup $H_e$ again permits easy division whenever $H_e$ has easy inversion.
- **Commutative division vs. non-commutative groups:** RSA accumulators *do* achieve hard division ($e$-th roots $A^{1/e} \bmod N$ under Strong RSA, even though $A^{-1} \bmod N$ is easy), enabling $O(1)$ proofs—but only for **unordered sets** because exponentiation commutes. No compact, associative, *non-commutative* analog of Strong RSA is known.

### 4.3 For key-sorted sets/maps, ECMH + PCD beats seqhash
If you attach a recursive Proof-Carrying Data (PCD) proof of strict sortedness (`L.max < R.min`) to every tree node, the set uniquely determines the sorted order. Replacing `SL(2)` with a **commutative set hash** like **ECMH** (elliptic-curve point sum) inside a curve-native PCD (e.g. Halo2/Pasta) gives the exact same canonical shape-independent root and $O(1)$-in-$N$ insert/delete/absence/rank/range-count proofs, with **32-byte digests** (vs. 128 B) and **provable security under DLP in the random-oracle model** (or post-quantum SIS for KB-sized LtHash). *(Note: the ~3–6 EC-add constraint count covers only the combine step in a curve-native SNARK, excluding per-leaf hash-to-curve; in a Goldilocks PLONK+FRI system like Plonky2, non-native EC arithmetic is much heavier.)*

---

## 5. What Actually Survives: Two Regimes

Seqhash earns its keep specifically on **unsorted positional sequences** (text ropes, arrays `A[0..N)`, ordered logs where `"ab" != "ba"`):

### Regime 1: Trusting-peer positional ropes, logs, and streams (no proofs)
Drop `Mat64` (32 B, non-adversarial only) or `Mat256` (128 B) into any balanced tree (e.g. Zed's `SumTree`) as a monoid summary alongside `len`. Edits update $O(\log N)$ ancestors in microseconds; range hashes over `[i..j]` take $O(\log N)$ combines; peers with different edit histories get bit-identical roots without Prolly/CDC dictating tree splits and without polynomial-hash linearity. *(Distinction: byte mode—`gf2e64` or `fp256` byte mode—is independent of arbitrary chunk boundaries, whereas `fp256` element mode gives tree-shape independence over fixed element/chunk boundaries.)*

### Regime 2: Elastic sharded verifiable ropes via `(digest, count)` PCD
For an untrusted server serving positional reads/slices/inserts/deletes against a plain linear content hash `(H(doc), len)` over a fixed sequence of leaf elements/chunks:
- Each tree node proves only **`(digest, count)`** (a **136-byte statement** = 128-byte matrix + 8-byte count)—no `min`/`max` comparison gadgets.
- In our Plonky2 prototype (`pcd/`), we work in $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$ over Goldilocks $p = 2^{64}-2^{32}+1$ using the irreducible quartic extension $`\mathbb{F}_{p^4} = \mathbb{F}_{p^2}[W]/(W^2-u) \cong \mathbb{F}_p[W]/(W^4-7)`$ ($q \approx 2^{256}$, $\sqrt{q} \approx 2^{128}$). Each 2×2 matrix multiply is **24 `ExtensionTarget<2>` muls** inside a single 16,384-gate 2-to-1 cyclic Plonky2 circuit (zero trusted setup).
- **Important soundness & ZK caveat on the Plonky2 prototype:** `Plonky2Backend` uses `CircuitConfig::standard_recursion_config()` (`D = 2`, `security_bits = 100`, `rate_bits = 3`, `num_query_rounds = 28`, `proof_of_work_bits = 16`, `zero_knowledge = false`). Thus end-to-end prototype security is **~100-bit conjectured PLONK+FRI soundness** (~58 bits under the Johnson bound), **below** the $\sim 2^{128}$ algebraic target of $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$, and proofs are **non-ZK** (witnesses can leak).
- **Important nuance on Goldilocks smoothness:** $`\mathbb{F}_{p^4}^{\times}`$ is **53-bit smooth**: $p - 1 = 2^{32}(2^{32}-1)$, $p + 1 = 2\cdot 7\cdot 179\cdot 7361031152998637$ (largest prime factor, 53 bits), and $p^2 + 1 = 2\cdot 13\cdot 37\cdot 113\cdot 1429\cdot 274177\cdot 118750098349\cdot 67280421310721$ (the 83-bit cofactor splits into 37-bit and 46-bit primes). Thus Pohlig–Hellman DLP in $`\mathbb{F}_{p^4}^{\times}`$ costs only **$\sim 2^{26.4}$** (milliseconds). For nonsplit elements, $`q + 1 = p^4 + 1 = 2\cdot 241\cdot 118457\cdot 81781306457\cdot q_{194}`$. Why does the underlying group still target $\sim 2^{128}$?
  1. Borel search on $`\mathbb{P}^1(\mathbb{F}_{p^4})`$ still costs $\sim \sqrt{q} = p^2 \approx 2^{128}$ (a one-time precomputation amortized across targets) before any diagonal DLP helps.
  2. The circuit range-checks `1 <= count < 2^48` (allowing up to $2.8 \times 10^{14}$ leaves while preventing mod-$p$ wraparound). For any fixed $D < 2^{48}$, hitting projective order $\mid D$ has probability $\le 2D/q \approx 2^{-207}$; summed across all divisors $d < 2^{48}$ of $p^4 - 1$, the smooth-order probability is $\sim 2^{-197}$ (still negligible). Note also that `prove_merge` allows `left_proof == right_proof`, permitting $O(\log k)$ DAG-squaring proofs of genuine repeated sequences $(H(w^k), k)$ up to `count < 2^48` (so `count` does not prove $O(\text{count})$ work or uncompressed storage), while binding `(digest, count)` with `count < 2^48` prevents empty-word order wraps.
  3. Still, a prime-field curve-native PCD (e.g. Halo2/Pasta over a 255-bit prime $`\mathbb{F}_r`$) avoids extension-field structure entirely and is the cleaner production target if smoothness/Weil-descent risk is a concern.
- **Why not plain BLAKE3 or polynomial/KZG commitments inside PCD?** A non-associative hash like BLAKE3 inside PCD still changes roots whenever a tree rotates or a shard migrates, because `BLAKE3(BLAKE3(A, B), C) != BLAKE3(A, BLAKE3(B, C))`. Public-point polynomial rolling hashes $(\sum c_i r^i, r^{\mathrm{len}})$ are linearly malleable over known $r$, while hidden-point KZG commitments sacrifice flat public `linear_hash` computation and require pairings plus a trusted-setup SRS scaling up to $N$. Non-abelian matrix groups (or lattice/SIS monoids) are therefore the natural algebraic fit for rotation-invariant positional PCD.
- **Elastic zero-root-change sharding:** $K$ servers can hold disjoint contiguous segments $`S_1,\ldots,S_K`$. When Shard 1 offloads a suffix subtree $M$ to Shard 2:
  ```math
  (S_1' \cdot M) \cdot S_2 = S_1' \cdot (M \cdot S_2).
  ```
  Shard 1 transfers `(M_data, M_proof)` directly to Shard 2: the interior of $M$ needs **zero re-proving**, Shard 2 only proves the $O(|\Delta \text{height}|)$ seam nodes where $M$ joins, and **`root_statement()` stays bit-identical** with zero notification to light clients. Light clients hold the 136-byte `(root.digest, root.count)` plus the fixed circuit verifier key (`CommonCircuitData` + `VerifierOnlyCircuitData`) and verify `insert_with_proof` / `delete_with_proof` / `prove_read` with at most 2 proofs (or `prove_slice` with at most 3, where verifying the slice's actual elements also runs $O(\text{hi} - \text{lo})$ `linear_hash`)—**$O(1)$ proof count in $N$ and $K$** (up to the $2^{48}$ element cap; server-side `prove_range` folds $O(K + \log N)$ parts across $K$ shards).

---

## 6. Honest Benchmarks vs. BLAKE3 & Positional Prolly Ropes

Measured on an AMD Ryzen 7 7840U (single-threaded Rust with `RUSTFLAGS='-C target-cpu=native'` for BLAKE3, `gf2e64`, and `fp256` on 32-byte elements in `examples/bench_merkle_rope.rs`, using one-shot `blake3::hash`, identical payload storage in both ropes, and verified AVL rotation proofs; **Rayon multithreaded** Plonky2 proving in `pcd/examples/demo.rs`):

| System | Threat model | $N = 10^6$ build | Server insert | Client verify | Proof size | Canonical root? | Zero-root-change sharding? |
|---|---|---|---|---|---|---|---|
| **BLAKE3 Merkle rope** `(hash, count)` | **Untrusted server** | **429.5 ms** | 7.62 µs | **3.63 µs** (read) / **9.30 µs** (insert) | **850 B** (read) / **870 B** (insert, depth 20) | **No** (shape-dependent) | **No** (rotations change root) |
| **Positional Prolly / FastCDC BLAKE3 rope** *(literature baseline, est.)* | **Untrusted server** | ~0.5–1 s (est.) | ~µs ($O(\log N)$, est.) | **~10 µs** (est.) | **~1–2 KiB** (est.) | **Yes** (history-independent 32 B root) | **Partial** (at Prolly node boundaries) |
| **`seqhash gf2e64`** AVL rope | **Trusting only** (broken CR at $\sim 2^{32}$) | 502.5 ms | 4.52 µs | n/a | 32 B root | **Yes** | Yes (no proofs) |
| **`seqhash fp256`** elem AVL rope | **Trusting peers** ($\sim 2^{128}$ CR target) | 1.20 s | 7.13 µs | n/a | 128 B root | **Yes** | Yes (no proofs) |
| **`seqhash-pcd`** Plonky2 $`\mathrm{SL}(2,\mathbb{F}_{p^4})`$ | **Untrusted server** (~100-bit conjectured, non-ZK, no trusted setup) | **~56 wall-days** (~2.4–2.6 s/node × $2\cdot 10^6$ nodes; parallelizable) | $O(\log N)\times \sim 2.4\text{ s}$ ($\sim\log_2 N$ to $\le 2\log_2 N + K - 1$ merges) | **10.4 ms** / proof (~29.6 ms 3-proof slice) | **143.6 KiB** / proof (+ 136 B stmt & fixed VK) | **Yes** (`== linear_hash`) | **Yes** (arbitrary splits) |

### Takeaways from the table
1. **Among trusting peers**, `fp256` element-mode AVL inserts (**7.13 µs**) are in the same ballpark as a BLAKE3 Merkle rope (**7.62 µs**) at $N = 10^6$ because pointer-chasing and allocator/LLC misses dominate `Box`-per-32B-item functional trees; the raw compute ratio shows up in `build` (**429.5 ms** for BLAKE3 vs. **1.20 s** for `fp256`, ~2.8×). (`gf2e64` is faster at 4.52 µs / 502.5 ms, but only appropriate where adversarial collisions are out of scope.) Real production ropes (e.g. Zed's `SumTree`) use chunked B+ trees over 512 B–4 KiB leaves, where `fp256` element mode runs at ~602–687 MB/s.
2. **Against an untrusted server, first check Positional Prolly / FastCDC BLAKE3 `(hash, count)` ropes:** Content-defined positional ropes (e.g., Noms/Dolt `Blob` Prolly trees, Gear/FastCDC/Rabin `(hash, count)` B-tree ropes) already give canonical, history-independent 32-byte BLAKE3 roots, µs edits, and ~1–2 KiB / ~10 µs proofs (est.) with **zero SNARKs** and zero-root-change subtree handoff at Prolly node boundaries. A plain shape-dependent BLAKE3 Merkle rope is even simpler (**850–870 B and 3.6–9.3 µs** at $N = 10^6$).
3. **When `seqhash-pcd` still earns its niche:** You should **not** pay Plonky2's ~56-day $10^6$-node build cost, ~1–1.5 min/insert proving time, or 143.6 KiB / 10.4 ms verification cost just for canonical roots or proof size. `seqhash-pcd` wins specifically on chunked corpora/logs when you need **all** of: (a) **content-independent split boundaries** (arbitrary editor or shard chunking that cannot let data dictate tree splits), (b) **immunity to adversarial periodic-byte CDC chunk cascades**, and (c) **exact equality with an unchunked flat `linear_hash`**. *(Folding `(P, M, S)` into one query proof cuts client work 2–3×; wrapping that final proof in Groth16 shrinks wire size to ~200 B / ~2 ms at the cost of reintroducing a trusted setup—neither is measured above.)*

---

## 7. Open Questions & Call for Cryptanalysis

1. **Concrete hardness of random-generator $`\mathrm{PSL}(2, \mathbb{F}_p)`$ at 256 bits:** Is there any attack beating $\sim \sqrt{p} = 2^{128}$ for collisions or preimages when generators come from a random oracle?
2. **Extension-field & Poseidon-shear structure in $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$:** Does composing Poseidon with the shear map over a degree-4 extension of a 64-bit prime (whose multiplicative group is 53-bit smooth) admit any algebraic, Weil-descent, or subfield attack below $2^{128}$?
3. **Curve-native prime-field PCD (`Halo2`/Pasta or `HyperNova`):** Benchmarking an 8-constraint $`\mathrm{SL}(2, \mathbb{F}_r)`$ combine over a 255-bit prime field against the Plonky2 $`\mathbb{F}_{p^4}`$ prototype.
