# seqhash — Associative Hash for Ordered Sequences

A non-commutative monoid homomorphism into $2\times 2$ matrix groups: $H(x \| y) = H(x)\cdot H(y)$
with $H(\varepsilon) = I$. Deliberately extensible on both the **left** and the **right**, giving
**canonical, tree-shape-independent digests** with $O(1)$ per-node state and $O(\log N)$ edits on
any balanced tree.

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
   Layering recursive Proof-Carrying Data over `(digest, count)`—using $\mathrm{SL}(2, \mathbb{F}_r)$
   over a SNARK's native ~255-bit prime field (just **8 R1CS constraints** per internal combine, no
   comparison gadgets)—lets a light client holding `(H(doc), len)` verify $O(1)$-size positional
   reads, slices, inserts, and deletes directly against a plain linear content hash `H(doc)`,
   independent of how the server balances its rope.

### Choosing the right primitive

| Data model | Trust model | Prefer |
|---|---|---|
| **Sorted set / KV map** | Trusting peers | **ECMH / LtHash** (commutative; key order is implied by the set) |
| **Sorted set / KV map** | Untrusted server | **Prolly tree / Merkle Search Tree** (no SNARKs) or **ECMH + sortedness PCD** (32 B digest, 3–6 EC-add constraints, provably CR under DLP/SIS) |
| **Positional sequence** (rope, array, log) | Trusting peers | **seqhash** (`gf2e64` for raw byte speed; `fp256` element mode for ~128-bit target) |
| **Positional sequence** (rope, array, log) | Untrusted server, canonical root | **Native-field $\mathrm{SL}(2, \mathbb{F}_r)$ seqhash + `(digest, count)` PCD** |
| **General cryptographic hash / MAC** | Any | **BLAKE3 / SHA-2 / HMAC** — not seqhash |

## Constructions

Constructions are versioned independently as `<construction>-v<N>.<M>` (see
[docs/VERSIONING.md](docs/VERSIONING.md)).

| Construction | Group / field | Status | Digest | Native speed | Best for |
|---|---|---|---|---|---|
| **[gf2e64](docs/gf2e64/SPEC.md)** | $\mathrm{GL}(2, \mathbb{F}_{2^{64}})$ | **gf2e64-v1.1** (frozen `v1.0` digests) | 32 B | ~141 MB/s | Fast byte-level rope / SumTree fingerprints (trusting peers) |
| **[gf2e127](docs/gf2e127/SPEC.md)** | $\mathrm{SL}(2, \mathbb{F}_{2^{127}})$ | **gf2e127-v0.1-draft** | 64 B | ~48 MB/s | Mid-tier binary field (~$2^{63.5}$ collision / ~$2^{66}$ preimage ceiling) |
| **[fp256](docs/fp256/SPEC.md)** | $\mathrm{PSL}(2, \mathbb{F}_p)$, $p=2^{256}-607613$ | **fp256-v0.1-draft** | 128 B | ~666 MB/s (1 KiB elem) / ~7 MB/s (bytes) | ~128-bit prime-field target (avoids char-2 factoring & smooth orders) |

Not $\mathbb{F}_{2^{128}}$: that degree is a trap field for this design family.

## Quick start (Rust)

```bash
cargo test
cargo run --release --bin seqhash-hygiene -- gf2e64 -L 4
cargo run --release --bin seqhash-hygiene -- fp256 -L 4
cargo run --release --bin seqhash-hygiene -- gf2e64 --plant-test
RUSTFLAGS='-C target-cpu=native' cargo run --release --bin seqhash-bench
cargo run --release --bin seqhash-gen-table -- fp256 -o /tmp/t.bin --indices /tmp/t.idx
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
- **Succinct repeats are $O(1)$ in any finite group:** verifiers must never accept compressed repeat
  representations `(w, k)` without expanding them.
- **Opaque partial products do not bind:** $O(1)$ algebraic matrix inversion forges bare
  membership, absence, and sorted-insertion proofs in *every* matrix group, including `fp256`.
- **`gf2e64` is not adversarially collision- or preimage-resistant:** short explicit collisions
  cost $\sim 2^{32}$ (Mullan–Tsaban), and Bruhat + Borel + $\mathbb{F}_{2^{64}}^*$ DLP gives
  explicit $\sim 3$–$4$ KiB preimages, $H(z)=I$ relations, and chosen-prefix collisions in ms after
  $\sim 2^{35}$–$2^{37}$ precomputation; see [docs/gf2e64/SECURITY.md](docs/gf2e64/SECURITY.md).
- **`fp256`** targets $\sim 2^{128}$ resistance against all known Cayley-hash attacks
  ([docs/fp256/SPEC.md](docs/fp256/SPEC.md)).

## Documentation

| Doc | |
|---|---|
| [docs/WRITEUP.md](docs/WRITEUP.md) | Self-contained technical report, attacks, and benchmarks vs. BLAKE3 Merkle rope |
| [docs/DESIGN.md](docs/DESIGN.md) | Applications, trees, sync, proofs, and why non-invertible monoids hit a wall |
| [docs/VERSIONING.md](docs/VERSIONING.md) | Construction-qualified version scheme |
| [docs/gf2e64/SPEC.md](docs/gf2e64/SPEC.md) | `gf2e64` specification |
| [docs/gf2e64/SECURITY.md](docs/gf2e64/SECURITY.md) | `gf2e64` security analysis |
| [docs/gf2e127/SPEC.md](docs/gf2e127/SPEC.md) | `gf2e127` draft specification |
| [docs/fp256/SPEC.md](docs/fp256/SPEC.md) | `fp256` prime-field draft specification |
| [docs/HISTORY.md](docs/HISTORY.md) | Design history |

PDF build: `scripts/build_pdf.sh` (pandoc + typst). Tags `gf2e64-v*` build gf2e64 PDFs.

## Layout

| Path | |
|---|---|
| `src/` | Rust library (`gf2e64`, `gf2e127`, `fp256`, `pclmul`) and tools |
| `tables/` | Embedded published tables |
| `examples/` | BLAKE3 Merkle rope vs. seqhash AVL rope benchmark |
| `pcd/` | Standalone Plonky2 2-to-1 cyclic PCD sharded verifiable rope prototype |
| `docs/` | Technical writeup, design docs, and specifications |

*(Historical C/Python cryptanalysis harnesses and raw measurement logs are preserved in git history at tag `gf2e64-v1.1`.)*

## License

Copyright 2026 infogulch.

- **Code:** [MIT](LICENSE-MIT) OR [Apache-2.0](LICENSE-APACHE).
- **Documentation** (`docs/`): [CC BY 4.0](docs/LICENSE).
