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
Our first frozen construction, **`gf2e64`**, maps each byte to a BLAKE3-derived matrix in $`\mathrm{GL}(2, \mathbb{F}_{2^{64}})`$ filtered for irreducible characteristic polynomials (32-byte digests, ~141 MB/s with PCLMULQDQ). Despite passing table hygiene (0/32,640 commuting pairs, girth $> 6$), four attacks dismantle adversarial claims:

1. **Smooth-order & central collisions:** $2^{64}-1 = 3\cdot 5\cdot 17\cdot 257\cdot 641\cdot 65537\cdot 6700417$ is smooth. Any split word $w$ satisfies $H(w)^{2^{64}-1} = I$, breaking **unrestricted succinct repeats `(w, k)` in $O(1)$**. For explicit messages, projective-order central hits ($H(w)^D = \lambda I \implies H(w^D \Vert u) = H(u \Vert w^D)$) cost $\sim 2q/D$ ($\approx 2^{35.3}$ at 4 GiB; concrete length-5 hit `f78d324552` measured).
2. **Mullan–Tsaban short collisions:** Generic birthday on $`\mathbb{P}^1(\mathbb{F}_q)`$ finds Borel words fixing $\infty$ in $O(\sqrt{q})$, yielding explicit $\sim 1$ KiB collisions in **about $2^{32}$ work** on `gf2e64` and **about $2^{63.5}$ work** on `gf2e127` ($`\mathrm{SL}(2, \mathbb{F}_{2^{127}})`$).
3. **Elementary Bruhat + Borel + DLP preimages (no FPPR needed):** Even without characteristic-2 polynomial-system factoring (FPPR/Petit), combining Mullan–Tsaban's Borel step with easy finite-field DLP and the Bruhat decomposition $`T = B_1 M_0 B_2`$ breaks preimages, universal relations $H(z)=I$, and chosen-prefix collisions:
   - *One-time precomputation:* find $m \approx 100\text{–}250$ Borel words $w_i$ fixing $\infty$ ($\sim \sqrt{m\cdot q}$ work: $\sim 2^{35}\text{–}2^{37}$ on `gf2e64`, $\sim 2^{66}\text{–}2^{68}$ on `gf2e127`).
   - *Trivial diagonal DLP:* compute discrete logs of diagonal entries in $`\mathbb{F}_q^{\times}`$—milliseconds via Pohlig–Hellman for $`\mathbb{F}_{2^{64}}^{\times}`$, and **sub-second** via Coppersmith (1984) / Function Field Sieve for $`\mathbb{F}_{2^{127}}^{\times}`$.
   - *Bruhat factorization:* fix any generator $M_0$ with bottom-left entry $c \neq 0$. In $`B_1 M_0 B_2 = T`$, both $`(2,1) = \beta_1 c \alpha_2`$ and $\det$ depend *only* on the diagonals of $B_1$ and $B_2$. A small modular subset-sum over the $w_i$ matches them in milliseconds.
   - *Linear adjustment over* $`\mathbb{F}_2`$: using $`u_1 = w_1 w_2`$ and $`u_2 = w_2 w_1`$ (identical diagonal $(\alpha,\beta)$, distinct top-right entries), appending $`\prod_{i=0}^{n-1} u_{s_i}`$ spans all of $`\mathbb{F}_{2^n}`$ linearly over $`\mathbb{F}_2`$. Two $n\times n$ linear solves match $(1,1)$ and $(2,2)$ exactly; $(1,2)$ follows from $\det$ and $`t_{21}\neq 0`$.
   - *Result:* after one-time precomputation, **arbitrary $\sim 3\text{–}4$ KiB preimages on `gf2e64` take milliseconds**, and **`gf2e127` preimage resistance is capped at $\sim 2^{66}\text{–}2^{68}$**.

| Construction | Group | Best known explicit collision | Best known preimage / $H(z)=I$ | Succinct `(w,k)` |
|---|---|---|---|---|
| `gf2e64` | $`\mathrm{GL}(2, \mathbb{F}_{2^{64}})`$ | $\sim 2^{32}$ (broken) | $\sim 2^{35}\text{–}2^{37}$ precomp + ms (broken) | $O(1)$ |
| `gf2e127` | $`\mathrm{SL}(2, \mathbb{F}_{2^{127}})`$ | $\sim 2^{63.5}$ | $\sim 2^{66}\text{–}2^{68}$ precomp + ms | $O(1)$ |
| `fp256` *(draft, unproven)* | $`\mathrm{PSL}(2, \mathbb{F}_p)`$ | $\sim 2^{128}$ (design target, not a proof) | $\sim 2^{128}$ (design target, not a proof) | $O(1)$ (forbid) |

---

## 3. Prime-Field `fp256` and the 3-Mul Shear-Triple Map

To push both Mullan–Tsaban and Bruhat+Borel precomputation to $\sim 2^{128}$ while escaping characteristic-2 DLP and FPPR factoring, we move to the simple group $`\mathrm{PSL}(2, \mathbb{F}_p) = \mathrm{SL}(2, \mathbb{F}_p)/\lbrace\pm I\rbrace`$ over:

```math
p = 2^{256} - 607613 = \mathtt{0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffff6ba83}.
```

$c = 607613 = \mathtt{0x9457d}$ (20 bits) is the smallest $c > 0$ such that $p$, $q_1 = (p-1)/2$ (255-bit), and $q_2 = (p+1)/12$ (253-bit) pass 31-base Miller–Rabin and Baillie–PSW strong Lucas probable-primality tests (formal primality certificate deferred until leaving draft). Pseudo-Mersenne reduction (`2^256 ≡ c mod p`) takes 4 `u64×u64` multiplies plus one small fold in pure safe Rust.

### Element mode: 3 multiplications, zero inversions
For ordered sequences of records (DB rows, logs, ropes of chunks), per-byte matrix multiplication is slow (~6.7 MB/s in safe Rust). Instead, **`fp256::hash_element`** derives three uniform field elements $`(x, y, z) \in \mathbb{F}_p^3`$ with $y \neq 0$ (explicitly rejected if $y=0$) from BLAKE3 and multiplies three elementary shears:

```math
E(e) = \begin{pmatrix}1 & x \\ 0 & 1\end{pmatrix}
       \begin{pmatrix}1 & 0 \\ y & 1\end{pmatrix}
       \begin{pmatrix}1 & z \\ 0 & 1\end{pmatrix}
     = \begin{pmatrix}1 + xy & x + z + xyz \\ y & 1 + yz\end{pmatrix} \pmod p.
```

- **Identically $\det = 1$** using only **3 field multiplications** (`xy`, `yz`, `xyz`) and **zero inversions or square roots**.
- **Exact bijection** from $`\lbrace(x,y,z) \in \mathbb{F}_p^3 : y \neq 0\rbrace`$ onto $`\lbrace M \in \mathrm{SL}(2, \mathbb{F}_p) : c \neq 0\rbrace`$ ($1 - 1/p$ of the group), with unique inverse $y = c$, $x = (a-1)c^{-1}$, $z = (d-1)c^{-1}$. Note that $E$ itself is trivially invertible as a map; security rests on BLAKE3 preimage resistance for single elements and the word/factoring problem in $`\mathrm{PSL}(2, \mathbb{F}_p)`$ for products.
- **Speed:** **~666 MB/s** on 1 KiB elements in pure safe Rust, and **7.17 µs/op** per AVL rope insert at $N = 10^6$ among trusting peers.

*Honest caveat:* Cayley hashing in $`\mathrm{PSL}(2, \mathbb{F}_p)`$ has **no security reduction** to a standard assumption like DLP or SIS; $\sim 2^{128}$ is a design target against known attacks, not a theorem.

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
- **Non-group finite monoids:** By Green's relations and the **Rees–Suschkewitsch theorem**, non-invertible generators irreversibly lose rank (as in poncho's $\mathbb{Z}/256\mathbb{Z}$ break) until collapsing into a minimal ideal built around a group.
- **Commutative division vs. non-commutative groups:** RSA accumulators *do* achieve hard division ($e$-th roots $A^{1/e} \bmod N$ under Strong RSA, even though $A^{-1} \bmod N$ is easy), enabling $O(1)$ proofs—but only for **unordered sets** because exponentiation commutes. No compact, associative, *non-commutative* analog of Strong RSA is known.

### 4.3 For key-sorted sets/maps, ECMH + PCD beats seqhash
If you attach a recursive Proof-Carrying Data (PCD) proof of strict sortedness (`L.max < R.min`) to every tree node, the set uniquely determines the sorted order. Replacing `SL(2)` with a **commutative set hash** like **ECMH** (elliptic-curve point sum) inside a curve-native PCD (e.g. Halo2/Pasta) gives the exact same canonical shape-independent root and $O(1)$-in-$N$ insert/delete/absence/rank/range-count proofs, with **32-byte digests** (vs. 128 B) and **provable security under DLP** (or post-quantum SIS for LtHash). *(Note: in a Goldilocks STARK like Plonky2, non-native EC addition is much heavier than 3–6 constraints, so the constraint advantage applies specifically to curve-native SNARKs.)*

---

## 5. What Actually Survives: Two Regimes

Seqhash earns its keep specifically on **unsorted positional sequences** (text ropes, arrays `A[0..N)`, ordered logs where `"ab" != "ba"`):

### Regime 1: Trusting-peer positional ropes, logs, and streams (no proofs)
Drop `Mat64` (32 B, non-adversarial only) or `Mat256` (128 B) into any balanced tree (e.g. Zed's `SumTree`) as a monoid summary alongside `len`. Edits update $O(\log N)$ ancestors in microseconds; range hashes over `[i..j]` take $O(\log N)$ combines; peers with different edit histories and chunking get bit-identical roots without Prolly/CDC dictating tree splits and without polynomial-hash linearity.

### Regime 2: Elastic sharded verifiable ropes via `(digest, count)` PCD
For an untrusted server serving positional reads/slices/inserts/deletes against a plain linear content hash `(H(doc), len)`:
- Each tree node proves only **`(digest, count)`**—no `min`/`max` comparison gadgets.
- In our Plonky2 prototype (`pcd/`), we work in $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$ over Goldilocks $p = 2^{64}-2^{32}+1$ using the irreducible quartic extension $`\mathbb{F}_{p^4} = \mathbb{F}_{p^2}[W]/(W^2-u) \cong \mathbb{F}_p[W]/(W^4-7)`$ ($q \approx 2^{256}$, $\sqrt{q} \approx 2^{128}$). Each 2×2 matrix multiply is **24 `ExtensionTarget<2>` muls** inside a single 16,384-gate 2-to-1 cyclic Plonky2 circuit (zero trusted setup).
- **Important nuance on Goldilocks smoothness:** $`\mathbb{F}_{p^4}^{\times}`$ is **83-bit smooth** ($p-1 = 2^{32}(2^{32}-1)$, $p+1 = 2\cdot 7\cdot 179\cdot(\text{53-bit})$, $p^2+1$ has an 83-bit largest factor), so Pohlig–Hellman DLP in $`\mathbb{F}_{p^4}^{\times}`$ is only $\sim 2^{42}$. Why does the prototype still target $\sim 2^{128}$?
  1. Borel search on $`\mathbb{P}^1(\mathbb{F}_{p^4})`$ still costs $\sim \sqrt{q} = p^2 \approx 2^{128}$ before any diagonal DLP helps.
  2. The circuit range-checks `count < 2^48` (allowing up to $2.8 \times 10^{14}$ leaves while preventing mod-$p$ wraparound). Any smooth-order collision with length $D < 2^{48}$ requires hitting projective order $\mid D$, which has probability $\sim D/(2q) < 2^{-209}$.
  3. Still, a prime-field curve-native PCD (e.g. Halo2/Pasta over a 255-bit prime $`\mathbb{F}_r`$) avoids extension-field structure entirely and is the cleaner production target if smoothness/Weil-descent risk is a concern.
- **Elastic zero-root-change sharding:** $K$ servers can hold disjoint contiguous segments $`S_1,\ldots,S_K`$. When Shard 1 offloads a suffix subtree $M$ to Shard 2:
  ```math
  (S_1' \cdot M) \cdot S_2 = S_1' \cdot (M \cdot S_2).
  ```
  Shard 1 transfers `(M_data, M_proof)` directly to Shard 2: the interior of $M$ needs **zero re-proving**, Shard 2 only proves the $O(|\Delta \text{height}|)$ seam nodes where $M$ joins, and **`root_statement()` stays bit-identical** with zero notification to light clients. Light clients hold `(root.digest, root.count)` plus the fixed circuit verifier key (`CommonCircuitData` + `VerifierOnlyCircuitData`) and verify `insert(i, x)` / `delete(i)` / `read(i)` with at most 2 proofs (or `slice(i..j)` with 3)—**$O(1)$ in $N$ and $K$** (up to the $2^{48}$ element cap).

---

## 6. Honest Benchmarks vs. a Boring BLAKE3 Merkle Rope

Measured on an AMD Ryzen 7 7840U (single-threaded Rust, `-C target-cpu=native`, 32-byte elements; `examples/bench_merkle_rope.rs` and `pcd/examples/demo.rs`):

| System | Threat model | $N = 10^6$ build | Server insert | Client verify | Proof size | Canonical root? | Zero-root-change sharding? |
|---|---|---|---|---|---|---|---|
| **BLAKE3 Merkle rope** `(hash, count)` | **Untrusted server** | 438 ms | 7.07 µs | **5.1 µs** (read) / **8.4 µs** (insert) | **850 B** (depth 20) | **No** (shape-dependent) | **No** (rotations change root) |
| **`seqhash gf2e64`** AVL rope | **Trusting only** (broken CR at $\sim 2^{32}$) | 466 ms | 4.15 µs | n/a | 32 B root | **Yes** | Yes (no proofs) |
| **`seqhash fp256`** elem AVL rope | **Trusting peers** ($\sim 2^{128}$ CR target) | 970 ms | 7.17 µs | n/a | 128 B root | **Yes** | Yes (no proofs) |
| **`seqhash-pcd`** Plonky2 $`\mathrm{SL}(2,\mathbb{F}_{p^4})`$ | **Untrusted server** (no trusted setup) | ~2 s/node (parallelizable) | ~2 s × $\log N$ | **8.3 ms** / proof (24 ms 3-proof slice) | **143.6 KiB** / proof (+ fixed VK) | **Yes** (`== linear_hash`) | **Yes** |

### Takeaways from the table
1. **Among trusting peers**, `fp256` element-mode inserts (**7.17 µs**) match a BLAKE3 Merkle rope (**7.07 µs**) while delivering canonical roots. (`gf2e64` is faster at 4.15 µs, but only appropriate where adversarial collisions are out of scope.)
2. **Against an untrusted server**, a plain BLAKE3 Merkle rope is **850 B and 5–8 µs** at $N = 10^6$ (with only a 32-byte root and no verifier key). You should **not** pay Plonky2's 143.6 KiB / 8.3 ms cost just for proof size—you pay it on large corpora/logs (with chunked leaves) only when you specifically need **canonical rotation-invariant roots equal to a plain linear hash** and **zero-root-change elastic sharding**. *(Folding `(P, M, S)` into one query proof cuts client work 2–3×; wrapping that final proof in Groth16 shrinks wire size to ~200 B / ~2 ms at the cost of reintroducing a trusted setup—neither is measured above.)*

---

## 7. Open Questions & Call for Cryptanalysis

1. **Concrete hardness of random-generator $`\mathrm{PSL}(2, \mathbb{F}_p)`$ at 256 bits:** Is there any attack beating $\sim \sqrt{p} = 2^{128}$ for collisions or preimages when generators come from a random oracle?
2. **Extension-field & Poseidon-shear structure in $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$:** Does composing Poseidon with the shear map over a degree-4 extension of a 64-bit prime (whose multiplicative group is 83-bit smooth) admit any algebraic, Weil-descent, or subfield attack below $2^{128}$?
3. **Curve-native prime-field PCD (`Halo2`/Pasta or `HyperNova`):** Benchmarking an 8-constraint $`\mathrm{SL}(2, \mathbb{F}_r)`$ combine over a 255-bit prime field against the Plonky2 $`\mathbb{F}_{p^4}`$ prototype.
