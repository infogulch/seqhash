use anyhow::{bail, Result};
use seqhash_pcd::backend::MockProof;
use seqhash_pcd::{
    bytes_to_leaf, leaf_matrix, linear_hash, LeafElem, LightClient, MatSL2, MockBackend,
    PcdBackend, ProvenRange, Rope, ShardedRope, Statement, MAX_COUNT,
};
use std::sync::atomic::{AtomicUsize, Ordering};

/// Deterministic SplitMix64 PRNG so randomized model tests are reproducible and `--offline`.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn gen_range(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}

/// MockBackend wrapper that fails on the Nth `prove_merge` call (0-indexed) to test atomicity.
struct FailingMergeBackend {
    merges_left: AtomicUsize,
}

impl FailingMergeBackend {
    fn fail_after(successful_merges: usize) -> Self {
        Self {
            merges_left: AtomicUsize::new(successful_merges),
        }
    }

    fn allow_all() -> Self {
        Self::fail_after(usize::MAX)
    }

    fn set_budget(&self, successful_merges: usize) {
        self.merges_left.store(successful_merges, Ordering::SeqCst);
    }
}

impl PcdBackend for FailingMergeBackend {
    type Proof = MockProof;

    fn prove_leaf(&self, elem: LeafElem) -> Result<(Statement, Self::Proof)> {
        MockBackend.prove_leaf(elem)
    }

    fn prove_merge(
        &self,
        left_stmt: &Statement,
        left_proof: &Self::Proof,
        right_stmt: &Statement,
        right_proof: &Self::Proof,
    ) -> Result<(Statement, Self::Proof)> {
        let prev = self.merges_left.load(Ordering::SeqCst);
        if prev == 0 {
            bail!("injected prove_merge failure");
        }
        self.merges_left.store(prev - 1, Ordering::SeqCst);
        MockBackend.prove_merge(left_stmt, left_proof, right_stmt, right_proof)
    }

    fn verify(&self, stmt: &Statement, proof: &Self::Proof) -> Result<()> {
        MockBackend.verify(stmt, proof)
    }
}

/// MockBackend wrapper that counts `prove_leaf` and `prove_merge` calls.
struct CountingBackend {
    leaves: AtomicUsize,
    merges: AtomicUsize,
}

impl CountingBackend {
    fn new() -> Self {
        Self {
            leaves: AtomicUsize::new(0),
            merges: AtomicUsize::new(0),
        }
    }

    fn reset(&self) {
        self.leaves.store(0, Ordering::SeqCst);
        self.merges.store(0, Ordering::SeqCst);
    }

    fn merges(&self) -> usize {
        self.merges.load(Ordering::SeqCst)
    }
}

impl PcdBackend for CountingBackend {
    type Proof = MockProof;

    fn prove_leaf(&self, elem: LeafElem) -> Result<(Statement, Self::Proof)> {
        self.leaves.fetch_add(1, Ordering::SeqCst);
        MockBackend.prove_leaf(elem)
    }

    fn prove_merge(
        &self,
        left_stmt: &Statement,
        left_proof: &Self::Proof,
        right_stmt: &Statement,
        right_proof: &Self::Proof,
    ) -> Result<(Statement, Self::Proof)> {
        self.merges.fetch_add(1, Ordering::SeqCst);
        MockBackend.prove_merge(left_stmt, left_proof, right_stmt, right_proof)
    }

    fn verify(&self, stmt: &Statement, proof: &Self::Proof) -> Result<()> {
        MockBackend.verify(stmt, proof)
    }
}

#[test]
fn light_client_verify_slice_rejects_inverted_and_empty_bounds() {
    let mut rope = ShardedRope::new(MockBackend, 2);
    let mut client = LightClient::empty();
    for i in 0..5u64 {
        let elem = bytes_to_leaf(&i.to_le_bytes());
        let (p, s) = rope.insert_with_proof(i, elem).unwrap();
        client
            .verify_and_apply_insert(&MockBackend, i, elem, &p, &s)
            .unwrap();
    }

    let (p, m, s) = rope.prove_slice(1, 3).unwrap();
    // Valid slice works.
    assert!(client.verify_slice(&MockBackend, 1, 3, &p, &m, &s).is_ok());
    // Empty (lo == hi) and inverted (lo > hi) bounds must return Err, never panic!
    assert!(client.verify_slice(&MockBackend, 2, 2, &p, &m, &s).is_err());
    assert!(client.verify_slice(&MockBackend, 4, 1, &p, &m, &s).is_err());
    assert!(client
        .verify_slice(&MockBackend, u64::MAX, 0, &p, &m, &s)
        .is_err());
}

#[test]
fn light_client_checked_arithmetic_and_max_count_cap() {
    let elem = bytes_to_leaf(b"x");

    // Empty delete returns Err (no underflow).
    let mut empty = LightClient::empty();
    assert!(empty
        .verify_and_apply_delete(&MockBackend, 0, elem, &None, &None)
        .is_err());

    // Crafted u64::MAX proofs must return Err (no u64 wraparound panic).
    let huge_stmt = Statement {
        digest: MatSL2::IDENTITY,
        count: u64::MAX,
    };
    let huge_pr = ProvenRange {
        stmt: huge_stmt,
        proof: MockProof { stmt: huge_stmt },
    };
    let lc_huge = LightClient::new(huge_stmt);
    assert!(lc_huge
        .verify_read(&MockBackend, u64::MAX, elem, &Some(huge_pr.clone()), &None)
        .is_err());
    assert!(lc_huge
        .verify_slice(&MockBackend, 0, 1, &None, &huge_pr, &Some(huge_pr.clone()))
        .is_err());

    // Enforcing count < 2^48 in LightClient::verify_and_apply_insert:
    let max_minus_1 = Statement {
        digest: leaf_matrix(elem),
        count: MAX_COUNT - 1,
    };
    let pr_max_minus_1 = ProvenRange {
        stmt: max_minus_1,
        proof: MockProof { stmt: max_minus_1 },
    };
    let mut lc_at_cap = LightClient::new(max_minus_1);
    assert!(lc_at_cap
        .verify_and_apply_insert(
            &MockBackend,
            MAX_COUNT - 1,
            elem,
            &Some(pr_max_minus_1),
            &None
        )
        .is_err());
    // Root must remain untouched after rejected insert.
    assert_eq!(lc_at_cap.root, max_minus_1);
}

#[test]
fn failure_atomicity_preserves_rope_and_sharded_rope_on_merge_errors() {
    let items: Vec<LeafElem> = (0..16u64)
        .map(|i| bytes_to_leaf(&i.to_le_bytes()))
        .collect();

    // 1. Single-shard Rope operations: insert, delete, split_off_suffix, prepend_rope, append_rope.
    for fail_step in 0..12 {
        let backend = FailingMergeBackend::allow_all();
        let mut rope = Rope::new();
        for (i, &e) in items.iter().enumerate() {
            rope.insert(&backend, i as u64, e).unwrap();
        }
        let snapshot_elems = rope.elements();
        let snapshot_stmt = rope.root_proven().unwrap().stmt;

        // insert failure leaves rope unchanged
        backend.set_budget(fail_step);
        let new_elem = bytes_to_leaf(b"new");
        if rope.insert(&backend, 7, new_elem).is_err() {
            assert_eq!(rope.elements(), snapshot_elems);
            assert_eq!(rope.root_proven().unwrap().stmt, snapshot_stmt);
        }

        // Rebuild clean rope and test delete failure atomicity
        backend.set_budget(usize::MAX);
        let mut rope = Rope::new();
        for (i, &e) in items.iter().enumerate() {
            rope.insert(&backend, i as u64, e).unwrap();
        }
        backend.set_budget(fail_step);
        if rope.delete(&backend, 5).is_err() {
            assert_eq!(rope.elements(), snapshot_elems);
            assert_eq!(rope.root_proven().unwrap().stmt, snapshot_stmt);
        }

        // Test split_off_suffix failure atomicity
        backend.set_budget(usize::MAX);
        let mut rope = Rope::new();
        for (i, &e) in items.iter().enumerate() {
            rope.insert(&backend, i as u64, e).unwrap();
        }
        backend.set_budget(fail_step);
        if rope.split_off_suffix(&backend, 6).is_err() {
            assert_eq!(rope.elements(), snapshot_elems);
            assert_eq!(rope.root_proven().unwrap().stmt, snapshot_stmt);
        }

        // Test prepend_rope & append_rope failure atomicity
        backend.set_budget(usize::MAX);
        let mut rope = Rope::new();
        let mut other = Rope::new();
        for (i, &e) in items.iter().enumerate() {
            rope.insert(&backend, i as u64, e).unwrap();
            other.insert(&backend, i as u64, e).unwrap();
        }
        backend.set_budget(fail_step);
        if rope.prepend_rope(&backend, other.clone()).is_err() {
            assert_eq!(rope.elements(), snapshot_elems);
            assert_eq!(rope.root_proven().unwrap().stmt, snapshot_stmt);
        }
        backend.set_budget(fail_step);
        if rope.append_rope(&backend, other).is_err() {
            assert_eq!(rope.elements(), snapshot_elems);
            assert_eq!(rope.root_proven().unwrap().stmt, snapshot_stmt);
        }
    }

    // 2. ShardedRope::migrate_right, split_shard, insert_with_proof, delete_with_proof atomicity.
    for fail_step in 0..16 {
        let mut sharded = ShardedRope::new(FailingMergeBackend::allow_all(), 2);
        for (i, &e) in items.iter().enumerate() {
            sharded.insert_with_proof(i as u64, e).unwrap();
        }
        // Populate shard 1 so migrate_right exercises BOTH split_suffix_parts AND with_prepended!
        sharded.migrate_right(0, 6).unwrap();
        assert_eq!(sharded.shard_lens(), vec![10, 6]);

        let snap_elems = sharded.elements();
        let snap_lens = sharded.shard_lens();
        let snap_root = sharded.root_statement();

        // Fail during migrate_right (both in split phase and in prepend phase!)
        sharded.backend().set_budget(fail_step);
        if sharded.migrate_right(0, 5).is_err() {
            assert_eq!(sharded.elements(), snap_elems);
            assert_eq!(sharded.shard_lens(), snap_lens);
            assert_eq!(sharded.root_statement(), snap_root);
        }

        // Rebuild and fail during split_shard
        sharded.backend().set_budget(usize::MAX);
        let mut sharded = ShardedRope::new(FailingMergeBackend::allow_all(), 2);
        for (i, &e) in items.iter().enumerate() {
            sharded.insert_with_proof(i as u64, e).unwrap();
        }
        sharded.migrate_right(0, 6).unwrap();
        sharded.backend().set_budget(fail_step);
        if sharded.split_shard(0, 3).is_err() {
            assert_eq!(sharded.elements(), snap_elems);
            assert_eq!(sharded.shard_lens(), snap_lens);
            assert_eq!(sharded.root_statement(), snap_root);
        }

        // Rebuild and fail during insert_with_proof
        let mut sharded = ShardedRope::new(FailingMergeBackend::allow_all(), 2);
        for (i, &e) in items.iter().enumerate() {
            sharded.insert_with_proof(i as u64, e).unwrap();
        }
        sharded.migrate_right(0, 6).unwrap();
        sharded.backend().set_budget(fail_step);
        if sharded
            .insert_with_proof(7, bytes_to_leaf(b"extra"))
            .is_err()
        {
            assert_eq!(sharded.elements(), snap_elems);
            assert_eq!(sharded.shard_lens(), snap_lens);
            assert_eq!(sharded.root_statement(), snap_root);
        }

        // Rebuild and fail during delete_with_proof
        let mut sharded = ShardedRope::new(FailingMergeBackend::allow_all(), 2);
        for (i, &e) in items.iter().enumerate() {
            sharded.insert_with_proof(i as u64, e).unwrap();
        }
        sharded.migrate_right(0, 6).unwrap();
        sharded.backend().set_budget(fail_step);
        if sharded.delete_with_proof(7).is_err() {
            assert_eq!(sharded.elements(), snap_elems);
            assert_eq!(sharded.shard_lens(), snap_lens);
            assert_eq!(sharded.root_statement(), snap_root);
        }
    }
}

#[test]
fn randomized_sharded_rope_vs_vec_model_test() {
    let mut rng = Rng::new(0x5e0a_54cd_2026_1209);
    let mut next_elem_id = 0u64;

    for trial in 0..30 {
        let initial_shards = (rng.gen_range(4) + 1) as usize;
        let mut rope = ShardedRope::new(MockBackend, initial_shards);
        let mut client = LightClient::empty();
        let mut model: Vec<LeafElem> = Vec::new();

        for _step in 0..120 {
            let op = rng.gen_range(100);
            let len = model.len() as u64;
            match op {
                // Insert (40%): boundary + interior positions
                0..=39 => {
                    let pos = match rng.gen_range(4) {
                        0 => 0,
                        1 => len,
                        _ => rng.gen_range(len + 1),
                    };
                    next_elem_id += 1;
                    let elem = bytes_to_leaf(&next_elem_id.to_le_bytes());
                    let (p, s) = rope.insert_with_proof(pos, elem).unwrap();
                    client
                        .verify_and_apply_insert(rope.backend(), pos, elem, &p, &s)
                        .unwrap();
                    model.insert(pos as usize, elem);
                }
                // Delete (20%)
                40..=59 if len > 0 => {
                    let pos = match rng.gen_range(4) {
                        0 => 0,
                        1 => len - 1,
                        _ => rng.gen_range(len),
                    };
                    let (del_elem, p, s) = rope.delete_with_proof(pos).unwrap();
                    assert_eq!(del_elem, model.remove(pos as usize));
                    client
                        .verify_and_apply_delete(rope.backend(), pos, del_elem, &p, &s)
                        .unwrap();
                }
                // Read (15%)
                60..=74 if len > 0 => {
                    let pos = rng.gen_range(len);
                    let (elem, p, s) = rope.prove_read(pos).unwrap();
                    assert_eq!(elem, model[pos as usize]);
                    client
                        .verify_read(rope.backend(), pos, elem, &p, &s)
                        .unwrap();
                }
                // Slice (10%)
                75..=84 if len > 0 => {
                    let a = rng.gen_range(len);
                    let b = rng.gen_range(len);
                    let (lo, hi) = if a <= b { (a, b + 1) } else { (b, a + 1) };
                    let (p, m, s) = rope.prove_slice(lo, hi).unwrap();
                    assert_eq!(m.stmt, linear_hash(&model[lo as usize..hi as usize]));
                    client
                        .verify_slice(rope.backend(), lo, hi, &p, &m, &s)
                        .unwrap();
                }
                // Split shard (7%)
                85..=91 if rope.num_shards() < 6 => {
                    let si = rng.gen_range(rope.num_shards() as u64) as usize;
                    let slen = rope.shard_lens()[si];
                    let at = rng.gen_range(slen + 1);
                    let root_before = rope.root_statement();
                    rope.split_shard(si, at).unwrap();
                    assert_eq!(rope.root_statement(), root_before);
                }
                // Migrate right (8%)
                _ if rope.num_shards() >= 2 => {
                    let si = rng.gen_range((rope.num_shards() - 1) as u64) as usize;
                    let slen = rope.shard_lens()[si];
                    let k = rng.gen_range(slen + 1);
                    let root_before = rope.root_statement();
                    rope.migrate_right(si, k).unwrap();
                    assert_eq!(rope.root_statement(), root_before);
                }
                _ => {}
            }

            // Full invariant checks after every operation!
            assert_eq!(rope.len(), model.len() as u64, "trial {trial} len mismatch");
            assert_eq!(rope.elements(), model, "trial {trial} elements mismatch");
            let expected_stmt = linear_hash(&model);
            assert_eq!(rope.root_statement(), expected_stmt);
            assert_eq!(client.root, expected_stmt);
            if let Some(root_pr) = rope.root_proven().unwrap() {
                assert_eq!(root_pr.stmt, expected_stmt);
                rope.backend()
                    .verify(&root_pr.stmt, &root_pr.proof)
                    .unwrap();
            } else {
                assert!(model.is_empty());
            }
        }

        // Verify out-of-bounds operations return Err cleanly.
        let len = model.len() as u64;
        assert!(rope
            .insert_with_proof(len + 1, bytes_to_leaf(b"oob"))
            .is_err());
        assert!(rope.delete_with_proof(len).is_err());
        assert!(rope.prove_read(len).is_err());
        assert!(rope.prove_slice(len, len).is_err());
        assert!(rope.prove_slice(0, len + 1).is_err());
    }
}

#[test]
fn insert_and_delete_merge_count_is_tight_o_log_n() {
    let mut rope = ShardedRope::new(CountingBackend::new(), 1);
    for i in 0..1024u64 {
        rope.insert_with_proof(i, bytes_to_leaf(&i.to_le_bytes()))
            .unwrap();
    }
    // Single-shard 1024-element AVL tree has height 11 (log2(1024) + 1).
    // Append at end: 0 prove_range merges + ~10-12 insert_at merges.
    rope.backend().reset();
    rope.insert_with_proof(1024, bytes_to_leaf(b"append"))
        .unwrap();
    let append_merges = rope.backend().merges();
    assert!(
        append_merges <= 14,
        "append at N=1024 took {append_merges} merges (expected <= 14)"
    );

    // Random interior inserts: <= 2 * log2(N) + O(1) merges (typically ~16-22, vs ~35+ with split+join).
    let mut rng = Rng::new(0x1234_5678);
    let mut max_insert_merges = 0;
    let mut max_delete_merges = 0;
    for k in 0..32u64 {
        let len = rope.len();
        let pos = rng.gen_range(len + 1);
        rope.backend().reset();
        rope.insert_with_proof(pos, bytes_to_leaf(&k.to_le_bytes()))
            .unwrap();
        max_insert_merges = max_insert_merges.max(rope.backend().merges());

        let del_pos = rng.gen_range(rope.len());
        rope.backend().reset();
        rope.delete_with_proof(del_pos).unwrap();
        max_delete_merges = max_delete_merges.max(rope.backend().merges());
    }
    assert!(
        max_insert_merges <= 26,
        "interior insert at N=1024 took {max_insert_merges} merges (expected <= 26)"
    );
    assert!(
        max_delete_merges <= 26,
        "interior delete at N=1024 took {max_delete_merges} merges (expected <= 26)"
    );
}
