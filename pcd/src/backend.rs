//! Pluggable PCD proving backend trait and an instant `MockBackend` for protocol testing.

use crate::sl2::{leaf_matrix, LeafElem, Statement};
use anyhow::{ensure, Result};
use std::fmt::Debug;

/// Proving/verifying backend for 2-to-1 binary-tree PCD over `(SL(2, F_{p^4}), count)`.
pub trait PcdBackend: Send + Sync {
    type Proof: Clone + Debug;

    /// Prove a base leaf statement `(leaf_matrix(elem), count = 1)`.
    fn prove_leaf(&self, elem: LeafElem) -> Result<(Statement, Self::Proof)>;

    /// Recursively merge two proven child statements into
    /// `(left.digest · right.digest, left.count + right.count)`.
    fn prove_merge(
        &self,
        left_stmt: &Statement,
        left_proof: &Self::Proof,
        right_stmt: &Statement,
        right_proof: &Self::Proof,
    ) -> Result<(Statement, Self::Proof)>;

    /// Verify a proof against its public statement `(digest, count)` in O(1).
    fn verify(&self, stmt: &Statement, proof: &Self::Proof) -> Result<()>;
}

/// Instant non-ZK backend for fast unit testing of large sharded ropes and migrations.
#[derive(Clone, Copy, Debug, Default)]
pub struct MockBackend;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MockProof {
    pub stmt: Statement,
}

impl PcdBackend for MockBackend {
    type Proof = MockProof;

    fn prove_leaf(&self, elem: LeafElem) -> Result<(Statement, Self::Proof)> {
        let stmt = Statement {
            digest: leaf_matrix(elem),
            count: 1,
        };
        Ok((stmt, MockProof { stmt }))
    }

    fn prove_merge(
        &self,
        left_stmt: &Statement,
        left_proof: &Self::Proof,
        right_stmt: &Statement,
        right_proof: &Self::Proof,
    ) -> Result<(Statement, Self::Proof)> {
        self.verify(left_stmt, left_proof)?;
        self.verify(right_stmt, right_proof)?;
        let stmt = left_stmt
            .checked_combine(*right_stmt)
            .ok_or_else(|| anyhow::anyhow!("statement count overflow"))?;
        Ok((stmt, MockProof { stmt }))
    }

    fn verify(&self, stmt: &Statement, proof: &Self::Proof) -> Result<()> {
        ensure!(proof.stmt == *stmt, "mock proof statement mismatch");
        ensure!(stmt.count >= 1, "mock proof must represent non-empty range");
        Ok(())
    }
}
