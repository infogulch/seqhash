# Versioning

Seqhash versions **constructions** independently as `<construction>-v<N>.<M>`.

| Construction | Meaning | Stable release | Draft |
|---|---|---|---|
| **gf2e64** | GL(2) over $\mathbb{F}_{2^{64}}$, modulus $x^{64}+x^4+x^3+x+1$, 32-byte digests, context `Associative sequence hash 2x2 v1` | **gf2e64-v1.0** | — |
| **gf2e127** | SL(2) over $\mathbb{F}_{2^{127}}$, modulus $x^{127}+x+1$, 64-byte digests | — | **gf2e127-v0.1-draft** |
| **fp256** | PSL(2) over $\mathbb{F}_p$, $p=2^{256}-607613$, 128-byte digests (byte + element modes) | — | **fp256-v0.1-draft** |

**Not** `gf2e128`: $\mathbb{F}_{2^{128}}$ is a known trap field for this design family.

## Policy

- Within a construction, **vN.x** (same major) keeps digests, context string, field, table, and encoding **bit-identical**.
- Documentation, tooling, performance, and CI fixes that do not change outputs bump the minor (e.g. gf2e64-v1.0 → **gf2e64-v1.1**).
- Output-changing revisions bump the major (gf2e64-v2.0) or, while unstable, the draft label (gf2e127-v0.2-draft) and **must** change the BLAKE3 context string.
- A completely different field/group is a **new construction name**, not a major bump of an old one.

## Git tags

- Historical tag `v1.0` (commit `4128c1b`) **is** gf2e64-v1.0. Prefer the construction-qualified name going forward.
- Tag aliases (`gf2e64-v1.0` → same commit as `v1.0`) may be added later; existing tags are not renamed or deleted.
- PDF / release workflows trigger on tags matching `gf2e64-v*`, `gf2e127-v*`, or `fp256-v*` (and still accept legacy `v*` for gf2e64 docs).

## Crate version

The Rust package `seqhash` has its own Cargo semver (not published to crates.io). It may ship multiple constructions; Cargo version ≠ construction version.
