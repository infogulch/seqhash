# seqhash — Associative Hash for Ordered Sequences

A non-commutative monoid homomorphism into $2\times 2$ matrix groups: $H(x \Vert y) = H(x)\cdot H(y)$
with $H(\varepsilon) = I$. Deliberately extensible on both the **left** and the **right**, giving
**canonical, tree-shape-independent digests** with $O(1)$ per-node state, $O(\log N)$ edits on
any balanced tree, and **constant-size ($O(1)$-in-$N$) light-client verification** when paired with recursive PCD.

**Start here:** [docs/WRITEUP.md](docs/WRITEUP.md) — full technical report, attacks, theoretical
limits, and apples-to-apples benchmarks against a plain BLAKE3 Merkle rope.

## Where seqhash fits (and where it doesn't)

Seqhash earns its keep over Merkle trees, Prolly trees, and commutative set hashes (ECMH/LtHash)
specifically for **unsorted positional sequences** (text ropes, arrays indexed by offset `0..N`,
ordered logs where `"ab" != "ba"`):

1. **Positional sequences among trusting peers (no proofs):**
   Drop a matrix digest into any existing balanced tree (e.g. a text rope or Zed's `SumTree`) as a
   monoid summary alongside `len`. Edits update $O(\log N)$ ancestors; range hashes over `[i..j]`
   take $O(\log N)$ combines; peers with completely different tree shapes or edit histories converge
   to the exact same root—without Prolly/CDC dictating split boundaries, without ECMH collapsing
   order, and without the linearity of polynomial/affine rolling hashes. Also supports arbitrary
   out-of-order streaming and parallel chunk-free hashing.

2. **Positional sequences with `(digest, count)` PCD (untrusted server / light client):**
   Bare matrix products cannot authenticate edits or membership because $O(1)$ matrix inversion
   forges opaque prefixes/suffixes (see [docs/DESIGN.md](docs/DESIGN.md#4-verifiability-and-proofs)).
   Layering recursive Proof-Carrying Data over `(digest, count)` lets a light client holding a plain
   linear content hash `(H(doc), len)` verify $O(1)$-in-$N$ positional reads, slices, inserts, and
   deletes—while allowing shards to rebalance and migrate subtrees with **zero change to the global
   root**.

### Choosing the right primitive

| Data model | Trust model | Prefer |
|---|---|---|
| **Sorted set / KV map** | Trusting peers | **ECMH / LtHash** (commutative; key order is implied by the set) |
| **Sorted set / KV map** | Untrusted server | **Prolly tree / Merkle Search Tree** (no SNARKs) or **ECMH + sortedness PCD** (32 B digest, provably CR under DLP/SIS) |
| **Positional sequence** (rope, array, log) | Trusting peers | **seqhash** (`gf2e64` for raw byte speed; `fp256` element mode for ~128-bit target) |
| **Positional sequence** (rope, array, log) | Untrusted server, canonical root | **seqhash + `(digest, count)` PCD** (`pcd/` prototype) |
| **General cryptographic hash / MAC** | Any | **BLAKE3 / SHA-2 / HMAC** — not seqhash |

## Constructions

| Construction | Group / field | Digest / proof | Measured speed | Best for |
|---|---|---|---|---|
| **[gf2e64](docs/gf2e64/SPEC.md)** | $`\mathrm{GL}(2, \mathbb{F}_{2^{64}})`$ | 32 B | ~141 MB/s (bytes) | Fast byte-level rope / SumTree fingerprints (trusting peers only) |
| **[fp256](docs/fp256/SPEC.md)** | $`\mathrm{PSL}(2, \mathbb{F}_p)`$, $p=2^{256}-607613$ | 128 B | ~666 MB/s (1 KiB elem) / ~7 MB/s (bytes) | ~128-bit prime-field target (avoids char-2 factoring & smooth orders) |
| **[seqhash-pcd](pcd/README.md)** | $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$ over Goldilocks + Plonky2 2-to-1 PCD | 143.6 KiB proof (+ VK) | ~2 s/merge, **8.3 ms** verify | Elastic sharded verifiable ropes (zero-root-change migration, no trusted setup) |

*(An intermediate binary-field `gf2e127` prototype is summarized in [docs/WRITEUP.md](docs/WRITEUP.md) and preserved in git history.)*

## Quick start (Rust)

```bash
cargo test
cargo run --release --bin seqhash-hygiene -- gf2e64 -L 4
cargo run --release --bin seqhash-hygiene -- fp256 -L 4
cargo run --release --bin seqhash-hygiene -- gf2e64 --plant-test
RUSTFLAGS='-C target-cpu=native' cargo run --release --bin seqhash-bench
RUSTFLAGS='-C target-cpu=native' cargo run --release --example bench_merkle_rope

# Standalone Plonky2 PCD sharded rope prototype (requires nightly or RUSTC_BOOTSTRAP=1)
RUSTC_BOOTSTRAP=1 cargo test --release --manifest-path pcd/Cargo.toml
RUSTC_BOOTSTRAP=1 cargo run --release --manifest-path pcd/Cargo.toml --example demo
```

Byte-level left/right extension (`gf2e64`):

```rust
use seqhash::gf2e64::{combine, hash, Hasher};

let a = hash(b"hello");
let b = hash(b" world");
assert_eq!(combine(&a, &b), hash(b"hello world"));

let mut h = Hasher::new();
h.update(b" world");
h.prepend(b"hello");
assert_eq!(h.finalize(), hash(b"hello world"));
```

Element-level associative hashing (`fp256`, BLAKE3 → 3-mul shear-triple bijection):

```rust
use seqhash::fp256::{combine, hash_element, hash_list};

let left = hash_list(&[b"first", b"second"]);
let right = hash_element(b"third");
assert_eq!(combine(&left, &right), hash_list(&[b"first", b"second", b"third"]));
assert_ne!(hash_list(&[b"ab", b"c"]), hash_list(&[b"a", b"bc"]));
```

## Security Warning

- **No formal security proof and no MAC claims.**
- **Finite-order repeat collisions:** in any finite group, $H(w^r) = H(\varepsilon)$ for
  $r = \mathrm{ord}(H(w))$. Security relies on $r$ exceeding feasible message length, so verifiers
  must reject compressed/DAG repeats `(w, k)` (which reach $w^r$ in $O(\log r)$ work).
- **Opaque partial products do not bind:** $O(1)$ algebraic matrix inversion forges bare
  membership, absence, and sorted-insertion proofs in *every* matrix group, including `fp256`.
- **`gf2e64` is not adversarially collision- or preimage-resistant:** short explicit collisions
  cost $\sim 2^{32}$ (Mullan–Tsaban), and Bruhat + Borel + $`\mathbb{F}_{2^{64}}^{\times}`$ DLP gives
  explicit $\sim 3$–$4$ KiB preimages, $H(z)=I$ relations, and chosen-prefix collisions in ms after
  $\sim 2^{35}$–$2^{37}$ precomputation; see [docs/gf2e64/SECURITY.md](docs/gf2e64/SECURITY.md).
- **`fp256`** targets $\sim 2^{128}$ resistance against all known Cayley-hash attacks
  ([docs/fp256/SPEC.md](docs/fp256/SPEC.md)).

## Documentation

| Doc | |
|---|---|
| [docs/WRITEUP.md](docs/WRITEUP.md) | Self-contained technical report, attacks, and benchmarks vs. BLAKE3 Merkle rope |
| [docs/DESIGN.md](docs/DESIGN.md) | Applications, trees, sync, proofs, and why non-invertible monoids hit a wall |
| [docs/gf2e64/SPEC.md](docs/gf2e64/SPEC.md) | `gf2e64` specification |
| [docs/gf2e64/SECURITY.md](docs/gf2e64/SECURITY.md) | `gf2e64` security analysis |
| [docs/fp256/SPEC.md](docs/fp256/SPEC.md) | `fp256` prime-field specification |
| [pcd/README.md](pcd/README.md) | `seqhash-pcd` Plonky2 2-to-1 cyclic PCD sharded rope prototype |
| [docs/HISTORY.md](docs/HISTORY.md) | Design history |

## Layout

| Path | |
|---|---|
| `src/` | Rust library (`gf2e64`, `fp256`, `framing`, `pclmul`) and CLI tools |
| `tables/` | Embedded generator tables (`gf2e64`, `fp256`) |
| `examples/` | BLAKE3 Merkle rope vs. seqhash AVL rope benchmark |
| `pcd/` | Standalone Plonky2 2-to-1 cyclic PCD sharded verifiable rope prototype |
| `docs/` | Technical writeup, design docs, and specifications |

*(Historical C/Python cryptanalysis harnesses and the intermediate `gf2e127` prototype are preserved in git history.)*

## License

Copyright 2026 infogulch.

- **Code:** [MIT](LICENSE-MIT) OR [Apache-2.0](LICENSE-APACHE).
- **Documentation** (`docs/`): [CC BY 4.0](docs/LICENSE).
