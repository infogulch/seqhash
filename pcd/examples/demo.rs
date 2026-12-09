//! End-to-end timing demo of real 2-to-1 Plonky2 PCD over SL(2, F_{p^4}) + elastic sharded rope.

use seqhash_pcd::{
    bytes_to_leaf, linear_hash, LightClient, PcdBackend, Plonky2Backend, ShardedRope,
};
use std::time::Instant;

fn main() -> anyhow::Result<()> {
    let t0 = Instant::now();
    let backend = Plonky2Backend::build()?;
    println!(
        "Built 2-to-1 cyclic Plonky2 circuit ({} gates) in {:.2?}",
        backend.gate_count(),
        t0.elapsed()
    );

    let e0 = bytes_to_leaf(b"hello");
    let e1 = bytes_to_leaf(b" world");

    let t_leaf = Instant::now();
    let (s0, p0) = backend.prove_leaf(e0)?;
    let dt_leaf = t_leaf.elapsed();
    let (s1, p1) = backend.prove_leaf(e1)?;

    let t_merge = Instant::now();
    let (sm, pm) = backend.prove_merge(&s0, &p0, &s1, &p1)?;
    let dt_merge = t_merge.elapsed();

    let t_ver = Instant::now();
    backend.verify(&sm, &pm)?;
    let dt_ver = t_ver.elapsed();

    let proof_bytes = pm.to_bytes().len();
    println!("1 leaf proof:       {dt_leaf:.2?}");
    println!("1 2-to-1 merge:     {dt_merge:.2?}");
    println!("1 O(1) verify:      {dt_ver:.2?}");
    println!(
        "proof size:         {} bytes ({:.1} KiB)",
        proof_bytes,
        proof_bytes as f64 / 1024.0
    );
    assert_eq!(sm, linear_hash(&[e0, e1]));

    // Elastic sharded rope demo
    let mut rope = ShardedRope::new(backend, 2);
    let mut client = LightClient::empty();
    let mut expected = Vec::new();
    for (i, word) in ["the", "quick", "brown", "fox", "jumps"]
        .into_iter()
        .enumerate()
    {
        let elem = bytes_to_leaf(word.as_bytes());
        let (p, s) = rope.insert_with_proof(i as u64, elem)?;
        client.verify_and_apply_insert(rope.backend(), i as u64, elem, &p, &s)?;
        expected.push(elem);
    }
    println!(
        "Sharded rope built (shards={:?}), root matches linear_hash: {}",
        rope.shard_lens(),
        client.root == linear_hash(&expected)
    );

    let root_before = client.root;
    rope.migrate_right(0, 2)?;
    assert_eq!(rope.root_statement(), root_before);
    println!(
        "After zero-root-change shard migration (shards={:?}): root unchanged = {}",
        rope.shard_lens(),
        rope.root_statement() == root_before
    );

    let t_q = Instant::now();
    let (sp, sm_slice, ss) = rope.prove_slice(1, 4)?;
    let dt_q = t_q.elapsed();
    let t_cv = Instant::now();
    client.verify_slice(rope.backend(), 1, 4, &sp, &sm_slice, &ss)?;
    let dt_cv = t_cv.elapsed();
    println!(
        "Cross-shard slice [1..4): server fold {dt_q:.2?}, light-client O(1) verify {dt_cv:.2?}"
    );
    Ok(())
}
