# seqhash — Associative Hash for Ordered Sequences

**Version:** v1.0 (digests frozen for the v1.x series).

Associative sequence hash into $\mathrm{GL}(2,\mathbb{F}_{2^{64}})$.
Table v1 context: `Associative sequence hash 2x2 v1`.

**Documentation:** start at [docs/README.md](docs/README.md). Changes: [CHANGELOG.md](CHANGELOG.md).

| Doc | |
|---|---|
| [docs/SPEC.md](docs/SPEC.md) | Specification v1.0 |
| [docs/SECURITY.md](docs/SECURITY.md) | Security analysis and measured attacks |
| [docs/DESIGN.md](docs/DESIGN.md) | Applications, trees, sync, proofs |
| [docs/HISTORY.md](docs/HISTORY.md) | Design history |

## Quick start

```bash
scripts/test.sh       # build libgf64.so, regenerate + verify table, test vectors, tests, sync demo
scripts/bench.sh      # single-thread benchmarks
./run_all.sh          # both
scripts/build_pdf.sh  # PDFs of the docs into build/pdf/ (needs pandoc >= 3.1 and typst)
```

Requires Python 3, `gcc` with PCLMUL, and network once for `pip install -r requirements.txt` into `.venv`.

CI (`.github/workflows/`): `test.yml` runs the test script on every push and pull request; `bench.yml` runs benchmarks on manual dispatch and uploads the output as an artifact; `pdf.yml` builds the PDFs on `v*` tags and attaches them to the GitHub release.

## Warning

No collision-resistance or MAC claims. Against a malicious party the best known short-message
collision cost is about $2^{32}$ work; succinct repeats break at $\sim 2^{18}$. Malleable by design.
Verifiers must not accept succinct repeat representations. See [docs/SECURITY.md](docs/SECURITY.md)
and [docs/SPEC.md](docs/SPEC.md) §8.

## Layout

| Path | |
|---|---|
| `seqhash.py`, `gf64.c`, `rope.py` | Core implementation |
| `seqhash_table_v1.bin` | Table cache |
| `test_core.py`, `recon.py`, `bench.py`, `check_vectors.py` | Tests and demos |
| `scripts/` | Test, bench and PDF build scripts |
| `attacks/` | Cryptanalysis harness |
| `research/v2/` | Draft v2 design and research notes |
| `docs/` | Specification and design docs |
| `results_*.txt` | Last local run outputs |

## License

Copyright 2026 infogulch.

- **Code** (everything outside `docs/`): dual-licensed under either the [MIT License](LICENSE-MIT) or the [Apache License, Version 2.0](LICENSE-APACHE), at your option.
- **Documentation** (`docs/`, including `docs/history/`): [Creative Commons Attribution 4.0 International](docs/LICENSE) (CC BY 4.0).

Unless you explicitly state otherwise, any contribution intentionally submitted for inclusion in this work, as defined in the Apache-2.0 license, shall be dual licensed as above, without any additional terms or conditions.
