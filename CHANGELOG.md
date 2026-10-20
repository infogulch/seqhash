# Changelog

Versioning policy: **v1.x keeps digests and test vectors bit-identical** (same context string,
field, table, and 32-byte encoding). Output-changing work is **v2+**.

## v1.0

- **C fast path:** deferred (lazy) reduction in `gf64.c` matrix multiply — xor the two unreduced
  `clmul` products per entry, then reduce once. Digests are bit-identical to eager reduction
  (reduction is $\mathbb{F}_2$-linear). Measured ~25–40% hashing speedup depending on ISA flags.
- **Security analysis** (`docs/SECURITY.md`):
  - New measured dent: length-5 word with $H(w)^{2^{32}-1}$ scalar (central / projective order),
    rate $\sim 2^{-32}$, example `f01a96bc`, $\sim 2^{32}$ work, $\sim 8$ GiB messages.
  - Determinant / SL(2) decomposition noted; det-only collisions $\sim 2^{32}$; v1 keeps 32-byte output.
  - Generic Mullan–Tsaban / Petit short-collision bound $\sim 2^{32}$ for $\mathrm{GF}(2^{64})$, with citations.
  - Honest overall adversarial bound table; table hygiene (0 commuting pairs, girth $>6$).
- **CI:** `check_table_props.py` verifies no commuting generator pairs and girth $>4$.
- Spec / README marked **v1.0**; versioning policy documented.
- Docs: DESIGN checklist points at the new bounds. SL(2)-normalized encoding deferred to v2.
- HISTORY: ASCII-ize the §6 heading (`GF(2^64)`) so Typst PDF anchors stay well-formed.
- SECURITY: replace `\Bigl` with `\left`/`\right` for Typst math.

## v0.1

- Initial publication: SPEC, SECURITY, DESIGN, HISTORY; Python/C prototype with table v1;
  attack harness; MIT OR Apache-2.0 code, CC BY 4.0 docs; CI for tests, benches, and tagged PDF releases.
