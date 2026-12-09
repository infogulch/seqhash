# gf2e127 — research notes

Historical measurements and literature survey originally lived under `research/v2/` while the
construction was called “v2 draft”. That name is retired; see [VERSIONING.md](../VERSIONING.md).

Scripts and result files that still document experiments (central counts, field survey, MT toy)
are kept under `research/historical/` as **historical evidence**. They are not the normative
implementation.

## Corrections relative to early draft notes

- **Table derivation:** the early `gen127.c` stream-offset bug is fixed in the Rust generator;
  draft-1 uses context `Associative sequence hash gf2e127 draft-1` and table SHA-256 in SPEC §3.
- **Succinct repeats** are not “vacuous”; they are $O(1)$ for unrestricted exponents.
- **Direct-product hedge** is not a $\sqrt{C_A C_B}$ security claim (composition / Joux).
- **Generator orders** on draft-1: 0 / 85 / 171 for orders $3$, $r$, $q+1$ (not “all full order”).
- **SL2 normalization** is a quotient by scalars.
- **Divisors of $q+1$:** 3 and $r=(q+1)/3$, not “only 3”.
- **Preimage ceiling via Bruhat + Borel + DLP:** because DLP in $\mathbb{F}_{2^{127}}^*$ is
  sub-second (Coppersmith 1984 / Function Field Sieve), preimage / second-preimage / $H(z)=I$
  resistance is capped at $\sim 2^{66}$–$2^{68}$ one-time precomputation + ms online even without
  FPPR. For ~128-bit adversarial targets, see **[fp256](../fp256/SPEC.md)**.

For the normative statement of the draft, use [SPEC.md](SPEC.md).
