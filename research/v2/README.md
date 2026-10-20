# seqhash v2 research

Exploratory design toward a v2 associative sequence hash.

- **[SPEC-v2-draft.md](SPEC-v2-draft.md)** — draft specification (GF(2^127), SL2, draft context string).
- **[NOTES.md](NOTES.md)** — field survey, attack mapping, benchmarks, recommendations.
- Reference implementation: `seqhash127.py`, `fields.h`, `gf127.c`, `seqhash127_table.bin`.
- Test vectors: `test_vectors_v2.txt` (check with `test_vectors_v2.py`).

v1 files under the repository root are **not** modified by this work. Digests of table v1 stay frozen on the v1.x series.
