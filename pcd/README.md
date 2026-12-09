# `seqhash-pcd` — Elastic Sharded Verifiable Rope Prototype

Standalone prototype implementing **seqhash + `(digest, count)` 2-to-1 PCD** over Plonky2's native
Goldilocks quartic extension $`\mathbb{F}_{p^4} = \mathbb{F}_p[W]/(W^4 - 7)`$ ($p = 2^{64}-2^{32}+1$,
$q \approx 2^{256}$, $\sqrt{q} \approx 2^{128}$). Each statement is **136 bytes** (128-byte matrix +
8-byte count, i.e. 17 Goldilocks field elements), proven with Plonky2's
`CircuitConfig::standard_recursion_config()` (**~100-bit conjectured PLONK+FRI soundness,
non-ZK**; see Security Warning below).

## Highlights

- **Single cyclic 2-to-1 Plonky2 circuit** (16384 gates, zero trusted setup):
  - Base case (`is_merge = false`): `digest = leaf_matrix(elem)` via 3 Poseidon hashes + the
    3-multiplication shear-triple bijection into $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$, `count = 1`.
  - Merge case (`is_merge = true`): verifies two child proofs `L` and `R`, enforces
    `digest = L.digest · R.digest` (24 `ExtensionTarget<2>` muls) and `count = L.count + R.count`
    with a 48-bit range check preventing mod-$p$ count wraparound.
- **Elastic `ShardedRope<B>`**: $K$ independent shards supporting `insert_with_proof`,
  `delete_with_proof`, `prove_read`, `prove_slice`, `split_shard`, and **zero-root-change
  `migrate_right`** (`(S_1' · M) · S_2 = S_1' · (M · S_2)`).
- **$O(1)$ `LightClient`**: holds the 136-byte `(root.digest, root.count)` statement (identical to
  plain `linear_hash(doc)` over the fixed sequence of `LeafElem` chunks) **plus the fixed circuit
  verifier key** (`CommonCircuitData` + `VerifierOnlyCircuitData`), verifying positional reads,
  inserts, and deletes with **at most 2** proofs and slices with **at most 3** proofs.

## Measured timings (release mode, Rayon multithreaded)

From `cargo +nightly run --release --manifest-path pcd/Cargo.toml --example demo` (AMD Ryzen 7 7840U):

- Circuit build (one-time, 16384 gates): **~21.6 s**
- 1 leaf proof (`prove_leaf`): **~2.58 s**
- 1 recursive 2-to-1 merge (`prove_merge`): **~2.42 s**
- 1 $O(1)$ light-client verify (`verify`): **~10.4 ms**
- Proof size: **143.6 KiB** (147,036 bytes, uncompressed Plonky2 PLONK+FRI proof)
- Cross-shard slice `[1..4)` light-client verify (3 proofs): **~29.6 ms** (server fold ~5.30 s)
- Insert/delete server proving cost: direct single-path AVL `Rope::insert` takes $\sim\log_2 N$ merges (plus 1 leaf proof); `ShardedRope::insert_with_proof` / `delete_with_proof` takes $\sim\log_2 N$ merges at endpoints/midpoint and $\le 2\log_2 N + O(1)$ merges for arbitrary interior positions (plus up to $K - 1$ merges across $K$ shards).

## Security Warning & Limitations

- **Experimental, unaudited prototype.** Cayley hashing in $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$ has
  no security reduction to a standard assumption.
- **~100-bit conjectured soundness, non-ZK:** `Plonky2Backend` uses
  `CircuitConfig::standard_recursion_config()` (`D = 2`, `security_bits = 100`, `rate_bits = 3`,
  `num_query_rounds = 28`, `proof_of_work_bits = 16`, `zero_knowledge = false`). End-to-end
  soundness is capped at **~100 bits conjectured** PLONK+FRI soundness (~58 bits under the Johnson
  bound)—below the $\sim 2^{128}$ algebraic target of $`\mathrm{SL}(2, \mathbb{F}_{p^4})`$—and
  proofs are **not zero-knowledge** (witnesses can leak).
- **Goldilocks smoothness & open algebraic questions:** $`\mathbb{F}_{p^4}^{\times}`$ is **53-bit
  smooth** (largest prime factor $7361031152998637$ from $p+1$; Pohlig–Hellman DLP costs
  $\sim 2^{26.4}$). Borel search on $`\mathbb{P}^1(\mathbb{F}_{p^4})`$ still targets
  $\sim \sqrt{q} \approx 2^{128}$ (a one-time precomputation amortized across targets), and the
  circuit enforces `1 <= count < 2^48` (summed smooth-order collision probability $\sim 2^{-197}$).
  Open questions remain around Weil descent and Poseidon-shear algebraic structure; see
  [../docs/WRITEUP.md](../docs/WRITEUP.md) §5 & §7.
- **DAG repeated-squaring proofs `(w, k)`:** `prove_merge` allows `left_proof == right_proof`, so a
  prover can prove a genuine repeated sequence $(H(w^k), k)$ up to `count < 2^48` in $O(\log k)$
  merges without materializing $k$ elements. Thus `count` does **not** prove $O(\text{count})$ work
  or uncompressed storage, while binding `(digest, count)` with `count < 2^48` prevents empty-word
  order-wrap collisions.
- **Fixed leaf boundaries & capacity cap:** `linear_hash(doc)` commits to fixed `LeafElem` chunk
  indices (not arbitrary re-chunked byte offsets), and total sequence length is capped at
  $< 2^{48}$ elements.

## Run

`plonky2_field` requires `#![feature(specialization)]` (use Rust nightly; `RUSTC_BOOTSTRAP=1` works
as a fallback on stable toolchains):

```bash
cargo +nightly test --release --manifest-path pcd/Cargo.toml
cargo +nightly run --release --manifest-path pcd/Cargo.toml --example demo

# Fallback on stable toolchains:
RUSTC_BOOTSTRAP=1 cargo test --release --manifest-path pcd/Cargo.toml
RUSTC_BOOTSTRAP=1 cargo run --release --manifest-path pcd/Cargo.toml --example demo
```
