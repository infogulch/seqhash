# seqhash — Associative Hash for Ordered Sequences

Associative sequence hashes into matrix groups over binary fields. Constructions are versioned
independently as `<construction>-v<N>.<M>` (see [docs/VERSIONING.md](docs/VERSIONING.md)).

| Construction | Group / field | Status | Digests |
|---|---|---|---|
| **[gf2e64](docs/gf2e64/SPEC.md)** | GL(2, $\mathbb{F}_{2^{64}}$) | **gf2e64-v1.1** (digests = gf2e64-v1.0 / git tag `v1.0`) | 32 bytes |
| **[gf2e127](docs/gf2e127/SPEC.md)** | SL(2, $\mathbb{F}_{2^{127}}$) | **gf2e127-v0.1-draft** | 64 bytes |
| **[fp256](docs/fp256/SPEC.md)** | PSL(2, $\mathbb{F}_p$), $p = 2^{256}-607613$ | **fp256-v0.1-draft** | 128 bytes |

Not GF(2^128): that degree is a trap field for this design family.

## Quick start (Rust)

```bash
cargo test
cargo run --release --bin seqhash-hygiene -- gf2e64 -L 4
cargo run --release --bin seqhash-hygiene -- gf2e64 --plant-test
RUSTFLAGS='-C target-cpu=native' cargo run --release --bin seqhash-bench
cargo run --release --bin seqhash-gen-table -- gf2e64 -o /tmp/t.bin --indices /tmp/t.idx
```

```rust
use seqhash::gf2e64::{hash, combine};

let a = hash(b"hello");
let b = hash(b" world");
assert_eq!(combine(&a, &b), hash(b"hello world"));
```

## Documentation

| Doc | |
|---|---|
| [docs/VERSIONING.md](docs/VERSIONING.md) | Construction-qualified version scheme |
| [docs/gf2e64/SPEC.md](docs/gf2e64/SPEC.md) | gf2e64 specification |
| [docs/gf2e64/SECURITY.md](docs/gf2e64/SECURITY.md) | gf2e64 security analysis |
| [docs/gf2e127/SPEC.md](docs/gf2e127/SPEC.md) | gf2e127 draft specification |
| [docs/fp256/SPEC.md](docs/fp256/SPEC.md) | fp256 prime-field draft specification |
| [docs/DESIGN.md](docs/DESIGN.md) | Applications, trees, sync |
| [docs/HISTORY.md](docs/HISTORY.md) | Design history |

PDF build: `scripts/build_pdf.sh` (pandoc + typst). Tags `gf2e64-v*` build gf2e64 PDFs.

## Warning

No collision-resistance or MAC claims. For **gf2e64**, unrestricted succinct repeats are **O(1)**;
short explicit collisions are about $2^{32}$ work, and elementary Bruhat + Borel + DLP gives
explicit preimages / $H(z)=I$ / chosen-prefix collisions in ms after $\sim 2^{35}$–$2^{37}$
precomputation; see [docs/gf2e64/SECURITY.md](docs/gf2e64/SECURITY.md). For ~128-bit adversarial
targets, see the prime-field **[fp256](docs/fp256/SPEC.md)** draft.
Verifiers must not accept succinct repeat representations.

## Layout

| Path | |
|---|---|
| `src/` | Rust library (`gf2e64`, `gf2e127`, `pclmul`) and tools |
| `tables/` | Embedded published tables |
| `docs/` | Specifications and design docs |
| `research/historical/` | Non-normative attack / measurement scripts |
| `attacks/` | Earlier cryptanalysis harness (historical) |

## License

Copyright 2026 infogulch.

- **Code:** [MIT](LICENSE-MIT) OR [Apache-2.0](LICENSE-APACHE).
- **Documentation** (`docs/`): [CC BY 4.0](docs/LICENSE).
