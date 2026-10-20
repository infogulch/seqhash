# Associative Hash for Ordered Sequences (seqhash)

**seqhash** is an *associative sequence hash*: the digest of a byte string is a product of public $2\times 2$ matrices over $\mathbb{F}_{2^{64}}$, one matrix per input byte. Concatenation of strings becomes multiplication of digests. The empty string digests to the identity matrix.

Table v1 uses BLAKE3 derive_key context `Associative sequence hash 2x2 v1`.

This is a functional construction and a research prototype. **It is not a general-purpose cryptographic hash.** Read the security document before any adversarial use.

## Documents

| Doc | Contents |
|---|---|
| [SPEC.md](SPEC.md) | Bit-level specification of table **v1.0**: field, table generation, framing, test vectors, constant-time requirements, claims and non-claims |
| [SECURITY.md](SECURITY.md) | Threat model, Cayley-hash context, measured order attacks (including a concrete succinct collision), toy-field scaling, v2 ideas |
| [DESIGN.md](DESIGN.md) | Shape-independent trees, ropes / Zed SumTree, replica sync, proof caveats, comparison with MPT/Verkle/SMT/ICS-23/NMT, performance |
| [HISTORY.md](HISTORY.md) | Design history |

## What it is good for

Among **mutually trusting** parties who need a fingerprint of **ordered** data:

- Balanced trees (ropes, B-trees, SumTrees) with a canonical root despite differing shapes
- $O(\log N)$ inserts/deletes with an up-to-date digest
- Range digests and Meyer-style range-based set reconciliation
- Parallel / incremental hashing of large streams

For unordered sets, prefer a commutative set hash. For adversarial collision resistance or MACs, prefer BLAKE3 / SHA-2 / keyed constructions.

## What it is not

- Not a MAC or PRF (malleable; length-extendable; inverses exist)
- Not collision-resistant against succinct “repeat $w$, $k$ times” inputs (measured break; see SECURITY)
- Not a binder for opaque Merkle-style partial products without extra proofs

## Prototype

Repository root (Python + small C helper using PCLMULQDQ):

```bash
scripts/test.sh       # venv, build libgf64.so, table + vector checks, tests, reconciliation demo
./run_all.sh          # tests, then benches
```

| Path | Role |
|---|---|
| `seqhash.py` | Field, table, hash, framing |
| `seqhash_table_v1.bin` | Cached table + accepted block indexes |
| `rope.py` | Treap rope + keyed treap with cached products |
| `test_core.py` / `recon.py` / `bench.py` / `check_vectors.py` | Correctness, sync demo, timings, SPEC vector check |
| `attacks/` | Order analysis; see `attacks/DLOG_ANALYSIS.md` |

Test vectors and the full accepted-block-index list are in [SPEC.md](SPEC.md).

## Reproduce the security numbers

```bash
cd attacks
gcc -O3 -mpclmul -msse4.1 -o analyze analyze.c && ./analyze ../seqhash_table_v1.bin
gcc -O3 -mpclmul -msse4.1 -o find_smooth find_smooth.c -lm && ./find_smooth ../seqhash_table_v1.bin
../.venv/bin/python -u toy.py
```

## Naming

- **Title case:** Associative Hash for Ordered Sequences
- **Prose:** associative sequence hash
- **Short form:** seqhash

## License

The documents in `docs/` (including `docs/history/`) are licensed under [CC BY 4.0](LICENSE); the code is MIT OR Apache-2.0 (see the repository root).
