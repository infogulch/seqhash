//! Prototype: elastic sharded verifiable rope using native-Plonky2 SL(2, F_{p^4}) + 2-to-1 PCD.
//!
//! - [`sl2`]: Goldilocks quartic extension F_{p^4} = F_p[W]/(W^4 - 7) (q ≈ 2^256),
//!   SL(2, F_{p^4}) arithmetic, and the 3-multiplication shear-triple leaf bijection.
//! - [`backend`]: Pluggable `PcdBackend` trait + instant `MockBackend`.
//! - [`plonky2_backend`]: Real 2-to-1 cyclic recursive Plonky2 PLONK+FRI PCD (~100-bit
//!   conjectured soundness, non-ZK, no trusted setup).
//! - [`rope`]: Balanced verifiable `Rope`, elastic `ShardedRope` with zero-root-change
//!   shard migration, and O(1) `LightClient`.

#![allow(clippy::should_implement_trait)]

pub mod backend;
pub mod plonky2_backend;
pub mod rope;
pub mod sl2;

pub use backend::{MockBackend, PcdBackend};
pub use plonky2_backend::Plonky2Backend;
pub use rope::{LightClient, ProvenRange, Rope, ShardedRope};
pub use sl2::{
    bytes_to_leaf, element_matrix, leaf_matrix, linear_hash, LeafElem, MatSL2, Statement, MAX_COUNT,
};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mock_sharded_rope_end_to_end_and_zero_root_migration() {
        let mut rope = ShardedRope::new(MockBackend, 3);
        let mut client = LightClient::empty();

        // Insert 30 items at mixed positions (append, prepend, middle).
        let mut expected: Vec<LeafElem> = Vec::new();
        for k in 0..30u32 {
            let elem = bytes_to_leaf(format!("item-{k}").as_bytes());
            let pos = match k % 3 {
                0 => expected.len() as u64,
                1 => 0,
                _ => (expected.len() / 2) as u64,
            };
            let (p, s) = rope.insert_with_proof(pos, elem).unwrap();
            client
                .verify_and_apply_insert(rope.backend(), pos, elem, &p, &s)
                .unwrap();
            expected.insert(pos as usize, elem);
            assert_eq!(client.root, rope.root_statement());
            assert_eq!(client.root, linear_hash(&expected));
        }

        // Elastic shard migrations & splits: global root MUST remain bit-identical!
        let root_before = client.root;
        rope.split_shard(0, rope.shard_lens()[0] / 2).unwrap();
        assert_eq!(rope.root_statement(), root_before);
        let len0 = rope.shard_lens()[0];
        if len0 > 2 {
            rope.migrate_right(0, 2).unwrap();
        }
        assert_eq!(rope.root_statement(), root_before);

        // Light client verifies reads, slices, and deletes across migrated shards
        // with zero knowledge of the shard layout!
        let (elem, p, s) = rope.prove_read(11).unwrap();
        assert_eq!(elem, expected[11]);
        client
            .verify_read(rope.backend(), 11, elem, &p, &s)
            .unwrap();

        let (sp, sm, ss) = rope.prove_slice(5, 22).unwrap();
        assert_eq!(sm.stmt, linear_hash(&expected[5..22]));
        client
            .verify_slice(rope.backend(), 5, 22, &sp, &sm, &ss)
            .unwrap();

        let (del_elem, dp, ds) = rope.delete_with_proof(7).unwrap();
        assert_eq!(del_elem, expected.remove(7));
        client
            .verify_and_apply_delete(rope.backend(), 7, del_elem, &dp, &ds)
            .unwrap();
        assert_eq!(client.root, linear_hash(&expected));
    }

    #[test]
    fn plonky2_real_2to1_pcd_sharded_rope_and_migration() {
        let backend = Plonky2Backend::build().expect("build 2-to-1 cyclic Plonky2 circuit");
        let mut rope = ShardedRope::new(backend, 2);
        let mut client = LightClient::empty();

        // Build a 4-element sequence using REAL recursive 2-to-1 Plonky2 proofs!
        let items: Vec<LeafElem> = ["alpha", "beta", "gamma", "delta"]
            .into_iter()
            .map(|s| bytes_to_leaf(s.as_bytes()))
            .collect();
        let mut expected = Vec::new();
        let positions = [0u64, 1, 1, 0]; // append, append, middle, prepend
        for (elem, pos) in items.into_iter().zip(positions) {
            let (p, s) = rope.insert_with_proof(pos, elem).unwrap();
            client
                .verify_and_apply_insert(rope.backend(), pos, elem, &p, &s)
                .unwrap();
            expected.insert(pos as usize, elem);
            assert_eq!(client.root, linear_hash(&expected));
        }

        // Migrate 2 elements from shard 0 → shard 1: root MUST stay bit-identical!
        let root_before = client.root;
        assert_eq!(rope.shard_lens(), vec![4, 0]);
        rope.migrate_right(0, 2).unwrap();
        assert_eq!(rope.shard_lens(), vec![2, 2]);
        assert_eq!(rope.root_statement(), root_before);

        // Verify a cross-shard slice [1..3) and a deletion with REAL Plonky2 O(1) proofs!
        let (sp, sm, ss) = rope.prove_slice(1, 3).unwrap();
        assert_eq!(sm.stmt, linear_hash(&expected[1..3]));
        client
            .verify_slice(rope.backend(), 1, 3, &sp, &sm, &ss)
            .unwrap();

        let (del_elem, dp, ds) = rope.delete_with_proof(2).unwrap();
        assert_eq!(del_elem, expected.remove(2));
        client
            .verify_and_apply_delete(rope.backend(), 2, del_elem, &dp, &ds)
            .unwrap();
        assert_eq!(client.root, linear_hash(&expected));

        // Tamper check: light client MUST reject a forged prefix (even with algebraic inverse!)
        let forged_elem = bytes_to_leaf(b"FORGED");
        let (elem0, p0, s0) = rope.prove_read(0).unwrap();
        assert!(client
            .verify_read(rope.backend(), 0, forged_elem, &p0, &s0)
            .is_err());
        assert!(client
            .verify_read(rope.backend(), 0, elem0, &p0, &s0)
            .is_ok());

        // Untrusted / malformed proofs with truncated public_inputs must return Err, never panic.
        let valid_pr = s0.expect("non-empty suffix after elem0");
        for trunc_len in [0usize, 1, 16, 17, valid_pr.proof.public_inputs.len() - 1] {
            let mut bad_proof = valid_pr.proof.clone();
            bad_proof.public_inputs.truncate(trunc_len);
            assert!(
                rope.backend().verify(&valid_pr.stmt, &bad_proof).is_err(),
                "expected Err for verify with {trunc_len} public inputs"
            );
            assert!(
                rope.backend()
                    .prove_merge(&valid_pr.stmt, &bad_proof, &valid_pr.stmt, &valid_pr.proof)
                    .is_err(),
                "expected Err for prove_merge with truncated left proof ({trunc_len} PIs)"
            );
            assert!(
                rope.backend()
                    .prove_merge(&valid_pr.stmt, &valid_pr.proof, &valid_pr.stmt, &bad_proof)
                    .is_err(),
                "expected Err for prove_merge with truncated right proof ({trunc_len} PIs)"
            );
        }
    }
}
