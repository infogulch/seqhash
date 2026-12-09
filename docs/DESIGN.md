# Associative Hash for Ordered Sequences: Design and Applications

How to use **seqhash** as a shape-independent fingerprint of ordered data, where it fits, and where it does not.

Read [gf2e64/SPEC.md](gf2e64/SPEC.md) for the bit-level definition and [gf2e64/SECURITY.md](gf2e64/SECURITY.md) before any adversarial use. The short form “seqhash” and the prose name “associative sequence hash” refer to the same construction.

---

## 1. The shape-independence property

Matrix multiplication is associative, so for any parenthesization of a product of generators the result is the same. In a balanced tree (treap, AVL, B-tree, SumTree, …) where each node stores the seqhash product of its subtree:

```mermaid
flowchart TB
  R["root = L · leaf · R"]
  R --> L["left subtree product"]
  R --> leaf["H(frame(e_i))"]
  R --> Rt["right subtree product"]
```

- **Canonical root.** Two trees that hold the same sequence in the same order, whatever their shapes or insertion histories, have the same root digest. Measured: three treaps of 3000 framed elements (sequential appends / random-order inserts / concat of 12 pieces) had heights 24/24/27 and root-left sizes 2290/165/996, yet identical roots equal to the flat left-to-right product.
- **Edits in $O(\log N)$.** Insert, delete, split, concat, and rotations recompute $O(\log N)$ node products.
- **Range hash.** The product of any contiguous segment is available in $O(\log N)$ by combining $O(\log N)$ stored node products (or one split + read + merge).
- **Split / join.** Associativity makes split-at-index and concat natural.

A Merkle tree over fixed-size chunks also updates in $O(\log N)$, but its root depends on chunking and tree shape unless positions are canonicalized (tries, Prolly trees, …). Seqhash gives a canonical root for **raw sequence order** without fixing a chunking.

**Framing** ([SPEC §5](gf2e64/SPEC.md#5-element-framing-lists-and-sequences-of-blobs)) is required for lists of blobs so that `["ab","c"]` and `["a","bc"]` differ.

---

## 2. Use cases

### 2.1 Ropes and editors (including Zed’s SumTree)

A rope stores a string as a balanced tree of chunks. Putting a seqhash product in each node yields a running digest after mid-string edits in $O(\log N)$, without agreeing on chunk boundaries with a peer.

**Zed** (the editor by [Zed Industries](https://zed.dev)) uses a structure called **SumTree**: a copy-on-write B+ tree whose leaves hold items and whose every node stores a **Summary**—anything that forms a monoid under `add_summary` (`zed-sum-tree` / in-tree `sum_tree` crate). Zed’s rope is a SumTree of text chunks; summaries currently track things like length and newline counts so the editor can seek in $O(\log N)$. Seqhash fits as **one more summary component**: each chunk contributes $H(\mathrm{frame}(\mathrm{chunk}))$ (or $H(\mathrm{chunk})$ if chunking is itself the framing), and internal nodes multiply child digests. This document does not claim Zed has adopted seqhash; it only notes the API match.

**Hazard — repeat / RLE nodes.** Some ropes store “byte $b$ repeated $k$ times” without expanding. Because $H(b^k) = M_b^k$, a succinct repeat is exactly the object order attacks exploit ([SECURITY §5.3](gf2e64/SECURITY.md#53-smooth-order--succinct-collisions-the-real-dent)). If a rope representation includes repeat nodes, either expand before hashing or refuse to accept unexpanded repeats when verifying a digest against SPEC.

### 2.2 Replica sync (range-based set reconciliation)

Two replicas hold sorted key sets in differently shaped trees. They compare range fingerprints $H_{\mathrm{list}}$ over key ranges, subdivide mismatches, and send raw keys when a range is small—Meyer-style range-based set reconciliation (also used in Willow and in Nostr’s Negentropy).

Measured on this prototype (100k random 16-byte keys; branching 16; leaf threshold 8; differently seeded treaps):

| Difference | Rounds | Fingerprints | Keys sent | Exact? |
|---|---|---|---|---|
| 5 del + 5 ins | 6 | 273 | 251 | yes |
| none | 1 | 1 | 0 | yes |
| 1 del | 6 | 49 | 25 | yes |
| 50 del + 50 ins | 6 | 1681 | 2465 | yes |

After applying the difference sets, roots matched while shapes still differed. Protocol untuned.

For **sets** whose order is irrelevant, a commutative set hash (LtHash, ECMH, …) is usually a better fit and has a clearer security story. Seqhash earns its keep when **order matters** (documents, logs, ordered lists) or when the same digest must double as a sequence checksum.

### 2.3 Index-independent table checksums

Two databases with different secondary indexes can agree on a seqhash of rows in primary-key order. Tree shape never enters the digest.

### 2.4 Parallel and incremental hashing

Any split point works: hash parts independently, multiply. That was a classical motivation for Tillich–Zémor-style designs. Useful for large files and for logs that grow by append (append is the special case of concat).

### 2.5 Hybrid with a conventional hash

A practical deployment pattern among trusting peers:

1. Maintain seqhash in the tree for cheap associative updates and range queries.
2. Occasionally (or at commit boundaries) also store BLAKE3/SHA-256 of the expanded sequence.
3. Treat disagreement on the conventional hash as authoritative; use seqhash for navigation and sync.

---

## 3. When a commutative set hash is enough

| Need | Prefer |
|---|---|
| Unordered set equality / sync | LtHash, ECMH, or XOR/sum fingerprints |
| Ordered sequence, shape-independent digest, $O(\log N)$ edits | seqhash (with the security caveats) |
| Adversarial collision resistance on short messages | BLAKE3, SHA-2/3, etc. |
| MAC | HMAC/KMAC/BLAKE3-keyed—not seqhash |

---

## 4. Verifiability and proofs

### 4.1 Opaque partial products do not bind

Suppose a verifier is shown $(P, L, R, S)$ and checks

$$
P\cdot H(L)\cdot H(R)\cdot S \;=\; \mathrm{root}
$$

as an “absence proof” that nothing lies between neighbours $L$ and $R$. Because every factor lives in a group, a cheater picks any $L',R',S'$ that pass local checks and solves

$$
P' \;=\; \mathrm{root}\cdot S'^{-1}\cdot H(R')^{-1}\cdot H(L')^{-1}.
$$

The check passes. The same inversion forges membership proofs—and **also forges sorted-insertion and edit-transition proofs**, even in `fp256`.

**Concrete sorted-insertion forgery.** Suppose the true sorted index is `[10, 20, 30, 40]` with $\mathrm{root} = H(10)\,H(20)\,H(30)\,H(40)$, and a light client asks an untrusted server to insert $x = 25$. The client verifies three checks on the server’s reply $(\mathrm{root}', p, s, P, S)$:
1. $p < x < s$,
2. $P\cdot H(p)\cdot H(s)\cdot S = \mathrm{root}$, and
3. $\mathrm{root}' = P\cdot H(p)\cdot H(x)\cdot H(s)\cdot S$.

To insert $25$ at an **unsorted** position—producing the exact valid hash of `[10, 25, 20, 30, 40]`—the server splits $\mathrm{root} = A\cdot B$ with $A = H(10)$ and $B = H(20)\,H(30)\,H(40)$, picks any $p < 25 < s$ (even the real neighbors $p = 20, s = 30$), and computes in $O(1)$ time:

$$
P' \;=\; A\cdot H(p)^{-1}, \qquad S' \;=\; H(s)^{-1}\cdot B, \qquad \mathrm{root}' \;=\; A\cdot H(25)\cdot B.
$$

All three checks pass identically because $H(p)^{-1}$ and $H(s)^{-1}$ cancel out: $P' H(p) H(s) S' = A B = \mathrm{root}$ and $P' H(p) H(25) H(s) S' = A H(25) B$. Because $P'$ and $S'$ are statistically indistinguishable from genuine prefix/suffix matrices in $\mathrm{PSL}(2,\mathbb{F}_p)$, no check on opaque group elements can detect the forgery. Note the distinction between the two kinds of inverse: computing the *algebraic matrix inverse* $M^{-1}$ is $O(1)$ (zero multiplications in $\mathrm{SL}_2$), whereas finding an *explicit preimage* $y$ with $H(y) = H(x)^{-1}$ is $\ge 2^{128}$ in `fp256` (and broken at $\sim 2^{35}$–$2^{37}$ precomp in `gf2e64`). Bare opaque-product checks only need the algebraic inverse.

In a Merkle tree, $H(\mathrm{left}\|\mathrm{right})$ is not invertible, so siblings bind. Here the “root” is only a product. This draws a sharp boundary:
- **$O(\log N)$ edit work and $O(1)$ tree-agnostic boundary state** (maintaining a canonical digest across insertions/deletions in *any* balanced tree without fixing chunk boundaries): **yes**, this is where seqhash outperforms fixed-chunk Merkle trees and avoids Prolly-tree $O(\log N)$ boundary spines.
- **Adversarial $O(\log N)$ light-client trust** (verifying edits/membership/absence from an untrusted server holding only `root`): **no** with bare products; that requires either per-node binding proofs (§4.2) or a content-defined Merkle tree (Prolly / Merkle search tree).

### 4.1.1 Why a “hard-to-invert” associative monoid hits a structural wall

A natural follow-up question is: *if we instead used a compact associative monoid $(M,\cdot)$ where computing $A^{-1}$ (and solving $X\cdot A = B$) were computationally hard, plus $-\infty / +\infty$ sentinels, would the sorted-insertion check above become sound?*

Under full division/factorization unforgeability, yes—**but no practical fixed-size construction is known**, and finite semigroup theory explains why:

- **Finite groups:** Every element of a finite group has an inverse $A^{-1} = A^{\mathrm{ord}(A)-1}$. Making $A^{-1}$ hard would require a compact, non-abelian, hidden-order group with no efficient inversion algorithm. Every concrete group used in cryptography (matrix groups $\mathrm{GL}_n/\mathrm{SL}_n$, RSA groups $\mathbb{Z}_N^*$, class groups $\mathrm{Cl}(\Delta)$, elliptic curves) inverts in $O(1)$ or polynomial time *without* knowing the group order. Only theoretical models (generic groups without an inversion oracle, or indistinguishability obfuscation) avoid this.
- **Non-group finite monoids:** By Green’s relations and the **Rees–Suschkewitsch theorem**, any fixed-size monoid of size $\le 2^k$ splits into its group of units (invertible, back to the case above) and strictly non-invertible elements whose products descend irreversibly in rank—just like poncho’s 2021 zero-matrix break over $\mathbb{Z}/256\mathbb{Z}$ ([HISTORY.md](HISTORY.md))—until they collapse into the minimal ideal, which is itself built around a group.
- **Commutative contrast (RSA accumulators):** RSA accumulators achieve hard division ($e$-th roots $A^{1/e} \bmod N$ under Strong RSA, even though $A^{-1} \bmod N$ is easy), enabling $O(1)$ light-client proofs—but only for **unordered sets** because exponentiation commutes. No compact, associative, *non-commutative* analog of Strong RSA is known.

### 4.2 Per-node proofs (proof-carrying data)

Attach to every node a recursive proof binding its digest to an actual sequence of leaves. What the
proof needs to carry depends on whether the sequence is **sorted by key** or **positionally ordered**:

- **Sorted sets / KV maps (`min < max`, `count`):** Once the PCD proves strict sortedness
  (`left.max < right.min`), the set of elements uniquely determines the order. A **commutative**
  set hash (ECMH or LtHash) then strictly dominates seqhash inside the PCD: same canonical
  shape-independent root, same $O(1)$ split/merge/insert/delete/rank/range-count proofs, smaller
  digests (32 B for ECMH), fewer constraints (~3–6 EC-add constraints), and provable security under
  DLP or SIS.
- **Unsorted positional sequences (ropes, arrays, logs — `(digest, count)` only):** Where order is
  positional rather than key-sorted, commutativity breaks immediately. Here non-commutative
  seqhash is genuinely needed: each internal node proves only `digest = left.digest · right.digest`
  and `count = left.count + right.count` (no comparison gadgets). Over a SNARK’s native ~255-bit
  prime field $\mathbb{F}_r$, $\mathrm{SL}(2,\mathbb{F}_r)$ multiplication takes just **8 R1CS
  constraints** per combine—and `count` neutralizes smooth-order / succinct-repeat attacks even when
  $r - 1$ is 2-adic smooth for FFTs. A light client holding a plain linear content hash `(H(doc), len)`
  can then verify $O(1)$-size positional reads, slices, inserts, and deletes served from *any*
  server tree shape.

A single root-level proof is **not** enough: it does not stop the forged $P'$ in §4.1. Proofs must
sit on the nodes the verifier actually multiplies. Cost: every mutation rebuilds $O(\log N)$
recursive proofs—far heavier than bare hashing.

#### 4.2.1 Plain Merkle rope vs. seqhash + `(digest, count)` PCD

A plain BLAKE3 Merkle rope storing `hash = BLAKE3(0x01 || L.count || L.hash || R.count || R.hash)`
at every internal node *already* supports verifiable `read(i)`, `insert(i, x)`, `delete(i)`, and
`slice(i..j)` in $O(\log N)$ time with **zero SNARKs** (including rebalancing, by sending the 3
unchanged subtree hashes `(A, B, C)` at each rotated node along the path).

The exact capabilities that **seqhash + `(digest, count)` PCD** adds over a plain Merkle rope are:
1. **Invariance under tree rotations (canonical root):** Rotating, rebalancing, splitting, or
   merging leaves `root.digest` bit-identical—servers never prove rotations, differently shaped
   ropes converge to the same root, and the tree root equals the plain linear left-to-right hash
   `H(doc)`.
2. **$O(1)$ light-client verification:** The client verifies 2 folded proofs `(P, S)` for
   `insert`/`delete` or 3 proofs `(P, M, S)` for `read`/`slice` (constant size and time,
   independent of $N$), while the server does $O(\log N)$ update/folding work.

#### 4.2.2 Elastic sharded proving (zero-root-change rebalancing)

Rotation invariance also unlocks **horizontal scaling of proof generation** across $K$ servers
holding contiguous segments $S_1, \ldots, S_K$ of a large sequence:

- **Zero-root-change shard migration:** If Shard 1 gets hot and offloads a suffix subtree $M$ to
  Shard 2, associativity guarantees
  $$
  (S_1' \cdot M) \cdot S_2 \;=\; S_1' \cdot (M \cdot S_2).
  $$
  Shard 1 already holds the valid PCD proof for $M$ in its local rope; it hands `(M_data, M_proof)`
  to Shard 2, which prepends $M$ locally—with **zero re-proving of $M$**, **zero light-client
  notification**, and **zero change to `root.digest`**.
- **Independent parallel writes and query folding:** Concurrent edits across $K$ shards update
  local ropes and proofs in parallel, folding only the $K$ top-level shard proofs at commit time
  ($O(\log K)$ steps). On queries, every non-target shard already holds a single pre-folded proof
  `(S_k.digest, S_k.count, S_k.proof)`. Light clients never need to know how many shards exist or
  where shard boundaries lie.

### 4.3 Comparison with production authenticated structures

Sorted order is **structural** when a key’s path is a function of the key (tries). Elsewhere the verifier must check order explicitly.

| Scheme | Absence | Canonical root? | How order is guaranteed | Does not commit to |
|---|---|---|---|---|
| Ethereum MPT | Empty branch slot or diverging leaf/extension | Yes (for hashed keys) | Structural: nibble path of `keccak(key)` | Raw key order; count; key preimages; zero vs absent storage |
| Verkle (EIP-6800) | Empty slot / different stem / empty suffix | Yes by spec | Structural over key bytes | Count; EIP-6800 is **Stagnant**—Ethereum is moving toward a binary tree ([EIP-7864](https://eips.ethereum.org/EIPS/eip-7864); Geth has been replacing Verkle paths with that direction) |
| Sparse Merkle / Jellyfish | Empty subtree or different leaf under prefix | Yes | Structural: path = key bits | Count; raw key order if keys are hashed |
| Cosmos ICS-23 (IAVL / Jellyfish) | Neighbour existence + adjacency + `left < k < right` | Jellyfish yes; IAVL history-dependent (**uncertain** here) | Verifier checks; store assumed sorted | Soundness needs a sorted store and strict validation ([Dragonberry](https://forum.cosmos.network/t/cosmos-sdk-ibc-vulnerability-retrospective-security-advisories-dragonberry-and-elderflower-october-2022/8735) showed loose checks were forgeable) |
| Celestia NMT | Neighbour inclusion + min/max namespace checks | Leaves sorted by namespace | Each node hash carries subtree min/max namespace | Order inside one namespace; duplicates allowed |
| Certificate Transparency | N/A for keys | Append-only | None (time order) | Key order |
| Prolly / Merkle search trees | Neighbours in a node show the gap | Yes if boundaries are hash-defined | Keys in nodes; verifier checks | Prolly trees lack one standard proof format |
| **seqhash tree (bare)** | Not sound with opaque products | Yes for sequences | Not by itself—needs PCD or trust | Binding without proofs; adversarial CR |

Seqhash’s niche versus these is not “better absence proofs.” It is **canonical sequence digests with $O(\log N)$ edits and cheap range products** among parties who already trust the data path—or who add a proof layer on top.

---

## 5. Framing in practice

- Lists of variable-length blobs: varint length prefix ([SPEC §5](gf2e64/SPEC.md#5-element-framing-lists-and-sequences-of-blobs)).
- Rows in a table: encode each row with a deterministic schema codec, then frame.
- Text ropes: either hash chunk bytes directly (chunk boundaries become part of the *sequence of chunks*, not of the character string—peers must share chunking) or hash the character sequence with a leaf per character/rune (expensive) or per fixed-size block of the logical string (block boundaries defined in string index space, not rope shape).
- Always document whether the digest is over logical content or over a particular chunking.

---

## 6. Performance (measured on this prototype)

Single-thread numbers from `results_bench.txt` on the development box (x86_64, PCLMUL present). Python drives the trees through ctypes; treat tree timings as prototype costs, not native limits.

| Operation | Measured |
|---|---|
| GF($2^{64}$) mul in C (dependent chain) | 4.81 ns (≈208 M/s) |
| Same via one ctypes call | 414 ns |
| Pure-Python shift-xor mul | 6.6 µs |
| 2×2 matmul via ctypes (per tree-node update) | 432 ns (mostly FFI) |
| Hashing, C backend, 64 MiB | **~95–100 MB/s** (Rust gf2e64, `target-cpu=native`, serial) |
| Hashing, pure Python, 20 kB | 0.018 MB/s |
| BLAKE3 / SHA-256 on same box | 5946 / 1844 MB/s |
| Rope $N=10^5$: insert / delete / split+concat | ≈58 / 59 / 62 µs |
| Rope $N=10^5$: `range_hash` | 23 µs |
| Rope $N=10^5$: from-scratch root recompute | 49 ms |

**Expectation (not measured):** a native tree that keeps products in registers/L1 and avoids per-node FFI would likely be on the order of **~100×** faster for edits than this Python prototype, based on the gap between in-C field muls (4.8 ns) and ctypes matmuls (432 ns). Hashing can be parallelized by splitting the input; the ~95 MB/s figure is a single serial chain.

Reconciliation of 100k keys with a handful of differences completed in tens of milliseconds of fingerprint work after trees were built (build itself was a few seconds in Python).

---

## 7. Design checklist

Table v1.0 hygiene (measured; see [gf2e64/SECURITY.md](gf2e64/SECURITY.md) §4): no commuting generator
pairs, girth $>6$. These are necessary sanity checks, not a collision-resistance argument.
Adversarial collision cost is about $2^{32}$ for short messages ([gf2e64/SECURITY.md](gf2e64/SECURITY.md) §2).

1. Use seqhash among trusting peers, or behind a conventional hash.
2. Frame variable-length elements.
3. Do not expose a verification API that accepts succinct repeats.
4. Do not advertise opaque product paths as membership/absence proofs without per-node binding proofs.
5. For secret inputs, implement constant-time table access ([SPEC §7.2](gf2e64/SPEC.md#72-constant-time-secret-inputs)).
6. Version the table domain string when parameters change.

---

## 8. References

- Aljoscha Meyer, range-based set reconciliation; Willow; Negentropy (Nostr).
- Zed Industries, “Rope & SumTree” and `sum_tree` / `zed-sum-tree`.
- Ethereum MPT docs; EIP-6800 (Verkle, Stagnant); EIP-7864 (binary tree draft).
- Diem/Aptos Jellyfish Merkle tree; Cosmos ICS-23; Celestia NMT; RFC 6962 Certificate Transparency.
- Dolt / Prolly trees; Merkle search trees.
