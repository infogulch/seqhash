# `seqhash-pcd` — Elastic Sharded Verifiable Rope Prototype

Standalone prototype implementing **seqhash + `(digest, count)` 2-to-1 PCD** over Plonky2's native
Goldilocks quartic extension $`\mathbb{F}_{p^4} = \mathbb{F}_p[W]/(W^4 - 7)`$ ($p = 2^{64}-2^{32}+1$,
$q \approx 2^{256}$, $\sqrt{q} \approx 2^{128}$).

## Highlights

- **Single cyclic 2-to-1 Plonky2 circuit** (16384 gates, zero trusted setup):
  - Base case (`is_merge = false`): `digest = leaf_matrix(elem)` via 3 Poseidon hashes + the
    3-multiplication shear-triple bijection into $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$, `count = 1`.
  - Merge case (`is_merge = true`): verifies two child proofs `L` and `R`, enforces
    `digest = L.digest · R.digest` (24 `ExtensionTarget<2>` muls) and `count = L.count + R.count`
    with a 48-bit range check preventing mod-$p$ count wraparound.
- **Elastic `ShardedRope<B>`**: $K$ independent shards supporting `insert`, `delete`, `read`,
  `slice`, `split_shard`, and **zero-root-change `migrate_right`** (`(S_1' · M) · S_2 = S_1' · (M · S_2)`).
- **$O(1)$ `LightClient`**: holds only `(root.digest, root.count)` (identical to plain linear
  `linear_hash(doc)`), verifies positional reads/inserts/deletes with 2 proofs and slices with 3.

## Measured timings (AMD Ryzen 7 7840U, release mode)

- Circuit build (one-time, 16384 gates): **~15.8 s**
- 1 leaf proof (`prove_leaf`): **~2.09 s**
- 1 recursive 2-to-1 merge (`prove_merge`): **~1.97 s**
- 1 $O(1)$ light-client verify (`verify`): **~8.3 ms**
- Proof size: **143.6 KiB** (147,036 bytes, uncompressed Plonky2 STARK)
- Cross-shard slice `[1..4)` light-client verify (3 proofs): **~24.0 ms**

## Run

`plonky2_field` requires `#![feature(specialization)]` (use Rust nightly, or `RUSTC_BOOTSTRAP=1`
on stable):

```bash
RUSTC_BOOTSTRAP=1 cargo test --release --manifest-path pcd/Cargo.toml
RUSTC_BOOTSTRAP=1 cargo run --release --manifest-path pcd/Cargo.toml --example demo
```
