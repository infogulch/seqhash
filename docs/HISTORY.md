# Associative Hash for Ordered Sequences: Design History

This document traces how the associative sequence hash (seqhash) got from a 2021 notebook to the present publication. It credits the people whose criticism shaped it. For the current design, see [WRITEUP.md](WRITEUP.md), [DESIGN.md](DESIGN.md), [gf2e64/SPEC.md](gf2e64/SPEC.md), [gf2e64/SECURITY.md](gf2e64/SECURITY.md), [fp256/SPEC.md](fp256/SPEC.md), and [../pcd/README.md](../pcd/README.md).

The original blog (blog.infogulch.com) no longer resolves, so the links below point to source files at specific commits. Copies of the author's own historical documents are in [history/](history/).

---

## 0. Prior art: Jason Hise's binary-matrix hash (2016)

**Design.** In 2016 Jason Hise asked on Math SE about [using 8×8 binary matrices as a hash](https://math.stackexchange.com/questions/1902462/using-8x8-binary-matrices-as-a-hash). Each character maps to a fixed invertible 8×8 matrix over GF(2), and a string hashes to the product of its characters' matrices, "so that the hash of two concatenated strings would be the product of their hashes." This is a per-byte table of 256 matrices, the same shape seqhash eventually adopted.

**What broke.** In a [follow-up](https://math.stackexchange.com/questions/1914853/finding-prime-binary-matrices) he reported that random invertible seeds tended to satisfy A⁶ = I. An answer there showed the maximum element order in GL₈(F₂) is only 255.

**Learned.** Small or smooth group orders are the natural weakness of this family. Hise later reported using the scheme in production as a fast non-cryptographic hash for string keys.

## 1. First drafts: "Merklist Tree" (May 2021)

**Design.** Hash each list element with SHA-512 and read the 64-byte digest as an 8×8 matrix of `uint8` with wrapping arithmetic. A list hashes to the ordered product of its element matrices, and the empty list hashes to the identity. The name nodded to Merkle trees and Merklix trees. A companion draft asked whether multiplying by an inverse could define deletion. ([drafts at commit 2dcbc90](https://github.com/infogulch/notebooks/tree/2dcbc909195169a87376d4afbb8183217b53c6b6); copy in [history/2021-05-22-merklist-early-drafts.md](history/2021-05-22-merklist-early-drafts.md))

**Learned.** The goal was clear from the start: O(log N) verifiable edits and a hash that tracks "a btree-like structure over time with no additional cost". Whether it was secure was left as "not clear to me".

## 2. "Merklist" published (July 7, 2021)

**Design.** The same construction, published as "An associative definition for the hash of an ordered sequence of elements" ([notebook at 77dbe92](https://github.com/infogulch/notebooks/blob/77dbe9232765aaba6cb85d4ac0c95f5219fd694f/2021-07-07-Merklist.ipynb); copy in [history/2021-07-07-merklist.md](history/2021-07-07-merklist.md)). It demonstrated associativity and non-commutativity, plus `repeat_m`, which computes the hash of k repetitions by repeated squaring.

**Ideas that came back later.** The "What's next?" section proposed:
- proofs of edits in which "the proof generator and verifier can have totally different tree structures";
- a consistent hash of an ordered key-value store or LSM tree, used to sync replicas;
- inverses for deletion and an O(1) rolling hash.

**Security argument.** Because element matrices must come from real preimages, the post argued, the "blast radius" of any single element is limited.

## 3. Broken over Z/256 (Crypto SE 91970, July 9–16, 2021)

**What broke it.** The author asked on Cryptography SE: [Does matrix multiplication of hash digests admit manipulation of the result?](https://crypto.stackexchange.com/questions/91970). **poncho** answered within twenty minutes. Find an element whose matrix has all entries even, repeat it 8 times, and the product is the zero matrix. That takes about 2⁶⁴ work, and probably much less by combining pairs of singular matrices. He then reported that hashing "circa 3000 different (not maliciously chosen) preimages" together *also* gave the all-zero matrix.

**What changed.** poncho suggested working over a field such as GF(2⁸) and using rejection sampling to skip non-invertible matrices. Then the products live in a group and can never degenerate.

**Learned.** The matrices have to be invertible. poncho also left a warning that would matter later: "There might be subtle tricks you could use from group theory to find a collision; however that's not at all obvious."

## 4. Merklist-GF: 8×8 over GF(256) (July 13–19, 2021)

**Design.** The matrices are now 8×8 over GF(2⁸), written in Julia/Pluto ([Merklist-GF.jl](https://github.com/infogulch/notebooks/blob/b953d87b871e4bdeb1a96905c2bce80810af2d7b/Merklist-GF.jl); the run with outputs was published at [index gh-pages 3a09bc9](https://github.com/infogulch/index/blob/3a09bc998e915187f73e7c6b52f7bdd994b65a73/2021/07/15/Merklist-GF.html); copy in [history/2021-07-15-merklist-gf.md](history/2021-07-15-merklist-gf.md)). Each element's matrix is the first invertible result of SHA-512(i ‖ data) for attempt counter i = 1, 2, …, an early form of the later fixed-block rejection rule. One million elements reduced serially and in parallel gave the same digest.

**A correction.** The post says a matrix mod 256 is invertible only if every entry is odd, putting the odds at 2⁻⁶⁴. The actual condition is that the *determinant* is odd, i.e. invertible mod 2. For 8×8 matrices that happens about 29% of the time, as the answer to Hise's 2016 question computes. Invertibility was not the real problem. poncho's attack uses the converse: an all-even matrix is certainly singular, and its powers vanish mod 256.

**What drove the next change.** The author asked on [Math SE 4200988](https://math.stackexchange.com/questions/4200988) whether anything beats brute force. (A Cryptography SE cross-post, 92139, has since been deleted.) **Jason Hise** replied: "This question boils down to how many generators your finite field has and the length of their cycles… After that you've got a discrete logarithm problem… I would be very surprised if this scheme didn't turn out to be very easy to hack."

**Learned.** Invertibility prevents degeneration but says nothing about collisions. The author agreed at the time. On [Hacker News](https://news.ycombinator.com/item?id=27964988) he wrote: "I expect that factoring the matrix is possible which makes it utterly useless as a cryptographic primitive."

## 5. Outside interest, then dormancy (late July 2021)

The same HN comment pitched the idea as useful for verifying data "while avoiding baking in incidental details about the data structure itself." **kragen** (Kragen Javier Sitaker) independently described [monoidal hash functions for hash-consed ropes](https://github.com/kragen/dernocua/blob/24aecae8cd2e196cbf9a68b546e40640aea8b20b/text/hash-consing-ropes.md), built by composing affine maps mx + b. He cited Merklist-GF and noted that "the linearity of this simple family of monoids might pose a problem" against adversaries. Development then stopped. The addendum promised for the original post, explaining the zero-matrix break, was never written.

## 6. Redesign: 2x2 over GF(2^64) with a curated table (2026)

**Design.** In a [Grok session](https://grok.com/share/bGVnYWN5_b48a7c01-e435-4cce-b082-b8cb4f84fa7d) the author made four decisions:

- **Use 2×2 matrices with large entries**, on the view that security would rest on the field rather than matrix size.
- **Pre-select one matrix per byte value**, so hashing is a homomorphism from byte strings rather than hashing arbitrary elements to matrices.
- **Generate the table reproducibly** with BLAKE3 `derive_key`, fixed 32-byte blocks, whole-block rejection, and a filter requiring an irreducible characteristic polynomial (hence det ≠ 0).
- **Choose GF(2⁶⁴)** to suit commodity carry-less multiply.

An early candidate table in that session used a placeholder acceptance check rather than real field arithmetic, so its reported statistics were not trustworthy. The form itself—2×2, fixed per-byte table, BLAKE3 derive_key, whole-block rejection, irreducible filter—is what the present specification adopts (with a new domain string and a correctly computed table).

**Learned.** The fixed-table form is much easier to specify and analyze than hashing digests into matrices on the fly. Whether it resists collisions still depends on the group order, as Hise had warned.

## 7. This publication (October 2026)

**Specification and prototype.** The field polynomial is fixed as $x^{64}+x^{4}+x^{3}+x+1$. The table is generated under the domain string `"Associative sequence hash 2x2 v1"`. Element framing (varint length prefixes) is required so that `["ab","c"]` and `["a","bc"]` differ. Trees of different shapes give identical roots; range-based reconciliation works across differently shaped replicas. A per-generator irreducible-charpoly filter already rules out a common invariant line, so no separate global triangularizability check is needed.

**Constant-time.** Table lookup indexed by a secret byte is not constant-time; SPEC requires oblivious selection for secret inputs.

**Malleability.** $H(x \Vert y) = H(x)\cdot H(y)$ by design, so the construction is not a MAC. Opaque partial-product “proofs” of membership or absence are forgeable because matrices are invertible; binding needs per-node proofs (e.g. proof-carrying data).

**Where it fits.** Shape-independent summaries pay off between parties who trust each other: range-based set reconciliation, ropes and editors (including Zed's SumTree), index-independent checksums, parallel and incremental hashing. For plain sets, a commutative set hash is enough.

**Attack.** A discrete-log and group-order analysis (`attacks/DLOG_ANALYSIS.md`, archived in git history at commit `966ef10`) answered Hise's warning in concrete terms: $2^{64}-1$ is smooth, making unrestricted succinct repeats $O(1)$ and small-divisor smooth-order succinct collisions $\sim 2^{18}$–$2^{20}$ (concrete hit `7a6214bc` repeated $23{,}925{,}738{,}098{,}196{,}565 = (2^{64}-1)/(3\cdot 257)$ times). Subsequent analysis ([gf2e64/SECURITY.md](gf2e64/SECURITY.md)) tightened the explicit-message bounds dramatically: central/projective-order collisions hit $\sim 2^{35.3}$ at 4 GiB, generic Mullan–Tsaban short collisions are estimated at $\sim 2^{32}$ ($\sim 1$ KiB messages), and an elementary Bruhat + Borel + $`\mathbb{F}_{2^{64}}^{\times}`$ DLP attack (theoretical estimate) yields arbitrary $\sim 3$–$4$ KiB preimages, $H(z)=I$ relations, and chosen-prefix collisions in milliseconds after a one-time $\sim 2^{35}$–$2^{37}$ precomputation (against a $\sim 2^{96}$ $`\mathrm{PSL}_2`$ birthday baseline, not $2^{128}$).

**Learned.** `gf2e64` is a fast, clean associative fingerprint for trusting peers, not an adversarially collision- or preimage-resistant hash. Even moving to $`\mathbb{F}_{2^{127}}`$ (`gf2e127`) only reaches $\sim 2^{63.5}$ collision / $\sim 2^{66}$–$2^{68}$ preimage resistance because char-2 DLP is easy and Borel birthday scales as $\sqrt{q}$. Reaching ~128-bit security in a strict monoid homomorphism pushes the design toward a ~256-bit prime field (`fp256`). Verifiers must always reject succinct repeat representations.

## 8. Prime-field fp256, the verifiability wall, and seqhash-pcd (December 2026)

**Prime-field draft (`fp256`).** To avoid characteristic-2 factoring and smooth subgroup orders while targeting $\sim 2^{128}$ against known generic Cayley-hash attacks, [fp256/SPEC.md](fp256/SPEC.md) moves to $`\mathrm{PSL}(2, \mathbb{F}_p)`$ with $p = 2^{256} - 607613$ (the smallest pseudo-Mersenne prime with both $(p-1)/2$ and $(p+1)/12$ prime). For record/chunk sequences, element mode maps each item directly via BLAKE3 and a 3-multiplication shear-triple bijection, avoiding per-byte matrix multiplication.

**The verifiability wall.** Analysis of edit-transition and sorted-insertion proofs ([DESIGN.md](DESIGN.md) §4) clarified a hard structural boundary: $O(1)$ algebraic inversion breaks bare opaque partial-product proofs in *every* concrete cryptographic group (including `fp256`), and non-group finite monoids collapse via Green's relations and Rees–Suschkewitsch. For key-sorted sets, commutative ECMH + sortedness PCD (or Prolly trees without SNARKs) strictly beats seqhash; for unsorted positional sequences, Positional Prolly / FastCDC BLAKE3 ropes already give canonical roots with zero SNARKs when content-defined splits are acceptable.

**Elastic sharded verifiable ropes (`seqhash-pcd`).** Where content-independent splits and exact equality with an unchunked flat `linear_hash` are required against an untrusted server, the standalone prototype in [../pcd/README.md](../pcd/README.md) layers 2-to-1 cyclic Plonky2 PCD (currently configured at ~100-bit conjectured non-ZK PLONK+FRI soundness) over $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$ on Goldilocks, supporting $O(1)$-in-$N$ light-client verification and zero-root-change shard migration.

---

## Through-lines

- **The use cases came first and held up.** Edit proofs across different tree structures, hashes for key-value stores, replica sync, and inverses all appear in the 2021 post. They are sound between trusting parties; proofs to an untrusted verifier need binding at every node.
- **`repeat_m` cuts both ways.** Computing $k$ repetitions by squaring was a showcase feature in 2021. It is exactly what turns a smooth-order word into a succinctly described collision.
- **Hise's warning waited.** The small-order problem seen in 2016, and the discrete-log warning stated in 2021, were confirmed by the 2026 analysis.
- **Invertibility cuts both ways.** It stops degeneration to zero, enables deletion and range hashes, and is why opaque partial products can be forged.
- **poncho's fix was necessary but not sufficient.** Working in a group kills the zero-matrix attack; group order still governs collisions.

## Acknowledgements

Thanks to **poncho** for the break and the path to fixing degeneration, to **Jason Hise** for prior art and the warning that proved right, and to **kragen** for an independent take on monoidal rope hashing. Their words are quoted briefly above; follow the links for the full discussions.
