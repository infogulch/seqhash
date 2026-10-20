# Changelog — construction gf2e64

Policy: **gf2e64-v1.x keeps digests bit-identical** (context `Associative sequence hash 2x2 v1`,
field, table, 32-byte encoding).

## gf2e64-v1.1

- **Implementation:** Rust rewrite (`seqhash` crate). Public API is safe; carry-less multiply
  intrinsics live in one audited `pclmul` module with a software fallback. Digests match v1.0
  test vectors and `tables/gf2e64_v1.bin` (SHA-256 `70526275…fcd2`).
- **Security doc corrections** (outputs unchanged):
  - Central / projective-order attack documented as a **cost curve** (P ≈ D/(2q)); budget table updated.
  - Succinct repeats with unrestricted exponents are **O(1)** (e.g. H(w)^{q−1}=I for split w); ~2^18–2^20 is only the small-D / shorter-expanded search. Verifiers must still reject succinct repeats.
  - `f01a96bc` expanded length **≈ 16 GiB** (not 8); length-5 example `f78d324552` ≈ **4 GiB**.
  - Determinant component: anagrams collide for free; collision birthday scale ~2^96 (PSL), not ~2^128 GL.
  - Preimage / second-preimage: heuristically subexponential via char-2 factoring (FPPR/Petit); concrete cost unknown.
  - Divisor typo fixed: 23925738098196565 = (q−1)/(3·257).
  - Framing: specify **minimal unsigned LEB128**; remove ambiguous “git” comparison.
  - Hygiene claims: CI checks lengths 1–4 correctly (odd lengths, no self-inverse skip, duplicates reported); planted-relation regressions.
- Removed production Python/C implementations (historical attack scripts retained under `research/`).

## gf2e64-v1.0

- Lazy reduction in C `gf64.c`; security analysis with central dent and MT/Petit ~2^32 bound.
- Tagged in git as `v1.0` (alias of gf2e64-v1.0).

## gf2e64-v0.1

- Initial publication of the construction (then called “table v1” / seqhash v0.1).
