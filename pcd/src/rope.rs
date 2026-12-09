//! Elastic sharded verifiable rope and O(1) light client over `(SL(2, F_{p^4}), count)` PCD.

use crate::backend::PcdBackend;
use crate::sl2::{leaf_matrix, LeafElem, MatSL2, Statement};
use anyhow::{bail, ensure, Result};

/// A proven range `(stmt, proof)` — represents `stmt.count >= 1` contiguous elements.
#[derive(Clone, Debug)]
pub struct ProvenRange<P> {
    pub stmt: Statement,
    pub proof: P,
}

/// Optional proven prefix/suffix pair `(P, S)` for O(1) insert verification.
pub type SplitProof<P> = (Option<ProvenRange<P>>, Option<ProvenRange<P>>);
/// Element plus optional proven `(P, S)` for O(1) read or delete verification.
pub type ElemProof<P> = (LeafElem, Option<ProvenRange<P>>, Option<ProvenRange<P>>);
/// Proven `(P, M, S)` triple for O(1) slice verification.
pub type SliceProof<P> = (
    Option<ProvenRange<P>>,
    ProvenRange<P>,
    Option<ProvenRange<P>>,
);
type NodeSplit<P> = (Option<Box<Node<P>>>, Option<Box<Node<P>>>);

impl<P> ProvenRange<P> {
    fn fold_list<B: PcdBackend<Proof = P>>(
        backend: &B,
        mut items: Vec<Self>,
    ) -> Result<Option<Self>> {
        if items.is_empty() {
            return Ok(None);
        }
        // Balanced pairwise tree fold minimizes recursion depth (ceil(log2(k))).
        while items.len() > 1 {
            let mut next = Vec::with_capacity(items.len().div_ceil(2));
            let mut it = items.into_iter();
            while let Some(left) = it.next() {
                if let Some(right) = it.next() {
                    let (stmt, proof) =
                        backend.prove_merge(&left.stmt, &left.proof, &right.stmt, &right.proof)?;
                    next.push(Self { stmt, proof });
                } else {
                    next.push(left);
                }
            }
            items = next;
        }
        Ok(items.into_iter().next())
    }
}

/// Binary leaf-rope node storing a verified `(Statement, Proof)` at every node.
/// Balanced by height (AVL-style) so all edits/splits/joins touch O(log N) nodes.
#[derive(Clone, Debug)]
enum Node<P> {
    Leaf {
        elem: LeafElem,
        stmt: Statement,
        proof: P,
    },
    Branch {
        left: Box<Node<P>>,
        right: Box<Node<P>>,
        height: u32,
        stmt: Statement,
        proof: P,
    },
}

impl<P: Clone> Node<P> {
    fn stmt(&self) -> Statement {
        match self {
            Self::Leaf { stmt, .. } | Self::Branch { stmt, .. } => *stmt,
        }
    }

    fn proof(&self) -> &P {
        match self {
            Self::Leaf { proof, .. } | Self::Branch { proof, .. } => proof,
        }
    }

    fn count(&self) -> u64 {
        self.stmt().count
    }

    fn height(&self) -> u32 {
        match self {
            Self::Leaf { .. } => 1,
            Self::Branch { height, .. } => *height,
        }
    }

    fn proven_range(&self) -> ProvenRange<P> {
        ProvenRange {
            stmt: self.stmt(),
            proof: self.proof().clone(),
        }
    }

    fn make_branch<B: PcdBackend<Proof = P>>(
        backend: &B,
        left: Box<Self>,
        right: Box<Self>,
    ) -> Result<Box<Self>> {
        let (stmt, proof) =
            backend.prove_merge(&left.stmt(), left.proof(), &right.stmt(), right.proof())?;
        let height = 1 + left.height().max(right.height());
        Ok(Box::new(Self::Branch {
            left,
            right,
            height,
            stmt,
            proof,
        }))
    }

    /// Rebalance a branch whose children differ in height by at most 2.
    fn balance<B: PcdBackend<Proof = P>>(
        backend: &B,
        left: Box<Self>,
        right: Box<Self>,
    ) -> Result<Box<Self>> {
        let lh = left.height();
        let rh = right.height();
        if lh > rh + 1 {
            let Self::Branch {
                left: ll,
                right: lr,
                ..
            } = *left
            else {
                unreachable!();
            };
            if ll.height() >= lr.height() {
                let new_r = Self::make_branch(backend, lr, right)?;
                Self::make_branch(backend, ll, new_r)
            } else {
                let Self::Branch {
                    left: lrl,
                    right: lrr,
                    ..
                } = *lr
                else {
                    unreachable!();
                };
                let new_l = Self::make_branch(backend, ll, lrl)?;
                let new_r = Self::make_branch(backend, lrr, right)?;
                Self::make_branch(backend, new_l, new_r)
            }
        } else if rh > lh + 1 {
            let Self::Branch {
                left: rl,
                right: rr,
                ..
            } = *right
            else {
                unreachable!();
            };
            if rr.height() >= rl.height() {
                let new_l = Self::make_branch(backend, left, rl)?;
                Self::make_branch(backend, new_l, rr)
            } else {
                let Self::Branch {
                    left: rll,
                    right: rlr,
                    ..
                } = *rl
                else {
                    unreachable!();
                };
                let new_l = Self::make_branch(backend, left, rll)?;
                let new_r = Self::make_branch(backend, rlr, rr)?;
                Self::make_branch(backend, new_l, new_r)
            }
        } else {
            Self::make_branch(backend, left, right)
        }
    }

    /// Join two arbitrarily-heighted balanced trees in O(|lh - rh|).
    fn join<B: PcdBackend<Proof = P>>(
        backend: &B,
        left: Box<Self>,
        right: Box<Self>,
    ) -> Result<Box<Self>> {
        let lh = left.height();
        let rh = right.height();
        if lh > rh + 1 {
            let Self::Branch {
                left: ll,
                right: lr,
                ..
            } = *left
            else {
                unreachable!();
            };
            let joined = Self::join(backend, lr, right)?;
            Self::balance(backend, ll, joined)
        } else if rh > lh + 1 {
            let Self::Branch {
                left: rl,
                right: rr,
                ..
            } = *right
            else {
                unreachable!();
            };
            let joined = Self::join(backend, left, rl)?;
            Self::balance(backend, joined, rr)
        } else {
            Self::make_branch(backend, left, right)
        }
    }

    /// Split into `(elements[0..idx], elements[idx..N])`, reusing all untouched subtrees + proofs.
    fn split<B: PcdBackend<Proof = P>>(
        backend: &B,
        node: Box<Self>,
        idx: u64,
    ) -> Result<NodeSplit<P>> {
        if idx == 0 {
            return Ok((None, Some(node)));
        }
        if idx >= node.count() {
            return Ok((Some(node), None));
        }
        match *node {
            Self::Leaf { .. } => unreachable!("0 < idx < 1 impossible"),
            Self::Branch { left, right, .. } => {
                let lc = left.count();
                if idx == lc {
                    Ok((Some(left), Some(right)))
                } else if idx < lc {
                    let (ll, lr) = Self::split(backend, left, idx)?;
                    let merged_r = match lr {
                        Some(r_part) => Self::join(backend, r_part, right)?,
                        None => right,
                    };
                    Ok((ll, Some(merged_r)))
                } else {
                    let (rl, rr) = Self::split(backend, right, idx - lc)?;
                    let merged_l = match rl {
                        Some(l_part) => Self::join(backend, left, l_part)?,
                        None => left,
                    };
                    Ok((Some(merged_l), rr))
                }
            }
        }
    }

    fn get(&self, idx: u64) -> Option<LeafElem> {
        match self {
            Self::Leaf { elem, .. } => (idx == 0).then_some(*elem),
            Self::Branch { left, right, .. } => {
                let lc = left.count();
                if idx < lc {
                    left.get(idx)
                } else {
                    right.get(idx - lc)
                }
            }
        }
    }

    /// Collect maximal pre-proven subtrees covering `[lo, hi)` in left-to-right order (O(log N)).
    fn collect_range(&self, base: u64, lo: u64, hi: u64, out: &mut Vec<ProvenRange<P>>) {
        let end = base + self.count();
        if hi <= base || lo >= end {
            return;
        }
        if lo <= base && end <= hi {
            out.push(self.proven_range());
            return;
        }
        match self {
            Self::Leaf { .. } => unreachable!(),
            Self::Branch { left, right, .. } => {
                let mid = base + left.count();
                left.collect_range(base, lo, hi, out);
                right.collect_range(mid, lo, hi, out);
            }
        }
    }

    fn collect_elements(&self, out: &mut Vec<LeafElem>) {
        match self {
            Self::Leaf { elem, .. } => out.push(*elem),
            Self::Branch { left, right, .. } => {
                left.collect_elements(out);
                right.collect_elements(out);
            }
        }
    }
}

/// Single-shard verifiable rope holding a balanced tree of `(Statement, Proof)` nodes.
#[derive(Clone, Debug)]
pub struct Rope<P> {
    root: Option<Box<Node<P>>>,
}

impl<P: Clone> Default for Rope<P> {
    fn default() -> Self {
        Self::new()
    }
}

impl<P: Clone> Rope<P> {
    pub fn new() -> Self {
        Self { root: None }
    }

    pub fn len(&self) -> u64 {
        self.root.as_ref().map_or(0, |n| n.count())
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn root_proven(&self) -> Option<ProvenRange<P>> {
        self.root.as_ref().map(|n| n.proven_range())
    }

    pub fn get(&self, idx: u64) -> Option<LeafElem> {
        self.root.as_ref().and_then(|n| n.get(idx))
    }

    pub fn elements(&self) -> Vec<LeafElem> {
        let mut out = Vec::with_capacity(self.len() as usize);
        if let Some(r) = &self.root {
            r.collect_elements(&mut out);
        }
        out
    }

    pub fn insert<B: PcdBackend<Proof = P>>(
        &mut self,
        backend: &B,
        idx: u64,
        elem: LeafElem,
    ) -> Result<()> {
        ensure!(idx <= self.len(), "insert index out of bounds");
        let (stmt, proof) = backend.prove_leaf(elem)?;
        let leaf = Box::new(Node::Leaf { elem, stmt, proof });
        let Some(root) = self.root.take() else {
            self.root = Some(leaf);
            return Ok(());
        };
        let (left, right) = Node::split(backend, root, idx)?;
        let merged = match (left, right) {
            (None, Some(r)) => Node::join(backend, leaf, r)?,
            (Some(l), None) => Node::join(backend, l, leaf)?,
            (Some(l), Some(r)) => {
                let lr = Node::join(backend, l, leaf)?;
                Node::join(backend, lr, r)?
            }
            (None, None) => leaf,
        };
        self.root = Some(merged);
        Ok(())
    }

    pub fn delete<B: PcdBackend<Proof = P>>(&mut self, backend: &B, idx: u64) -> Result<LeafElem> {
        ensure!(idx < self.len(), "delete index out of bounds");
        let root = self.root.take().unwrap();
        let (left, mid_and_right) = Node::split(backend, root, idx)?;
        let (mid, right) = Node::split(backend, mid_and_right.unwrap(), 1)?;
        let elem = mid.unwrap().get(0).unwrap();
        self.root = match (left, right) {
            (Some(l), Some(r)) => Some(Node::join(backend, l, r)?),
            (Some(l), None) => Some(l),
            (None, Some(r)) => Some(r),
            (None, None) => None,
        };
        Ok(elem)
    }

    /// Split off the rightmost `k` elements as a pre-proven `Rope` (for zero-root-change migration).
    pub fn split_off_suffix<B: PcdBackend<Proof = P>>(
        &mut self,
        backend: &B,
        k: u64,
    ) -> Result<Self> {
        ensure!(k <= self.len(), "split_off_suffix k > len");
        if k == 0 {
            return Ok(Self::new());
        }
        let split_at = self.len() - k;
        let root = self.root.take().unwrap();
        let (left, right) = Node::split(backend, root, split_at)?;
        self.root = left;
        Ok(Self { root: right })
    }

    /// Prepend another pre-proven `Rope` without re-proving its interior subtrees.
    pub fn prepend_rope<B: PcdBackend<Proof = P>>(
        &mut self,
        backend: &B,
        other: Self,
    ) -> Result<()> {
        let Some(other_root) = other.root else {
            return Ok(());
        };
        self.root = match self.root.take() {
            None => Some(other_root),
            Some(cur) => Some(Node::join(backend, other_root, cur)?),
        };
        Ok(())
    }

    /// Append another pre-proven `Rope` without re-proving its interior subtrees.
    pub fn append_rope<B: PcdBackend<Proof = P>>(
        &mut self,
        backend: &B,
        other: Self,
    ) -> Result<()> {
        let Some(other_root) = other.root else {
            return Ok(());
        };
        self.root = match self.root.take() {
            None => Some(other_root),
            Some(cur) => Some(Node::join(backend, cur, other_root)?),
        };
        Ok(())
    }

    fn collect_range(&self, lo: u64, hi: u64, out: &mut Vec<ProvenRange<P>>) {
        if let Some(r) = &self.root {
            r.collect_range(0, lo, hi, out);
        }
    }
}

/// Elastic sharded verifiable rope: `K` independent shards whose proofs fold into one canonical root.
///
/// Shards can rebalance, split, merge, or migrate subtrees between neighbors with
/// **zero change to the global root** and **zero notification to light clients**.
pub struct ShardedRope<B: PcdBackend> {
    backend: B,
    shards: Vec<Rope<B::Proof>>,
}

impl<B: PcdBackend> ShardedRope<B> {
    pub fn new(backend: B, num_shards: usize) -> Self {
        assert!(num_shards >= 1);
        let shards = (0..num_shards).map(|_| Rope::new()).collect();
        Self { backend, shards }
    }

    pub fn backend(&self) -> &B {
        &self.backend
    }

    pub fn num_shards(&self) -> usize {
        self.shards.len()
    }

    pub fn shard_lens(&self) -> Vec<u64> {
        self.shards.iter().map(|s| s.len()).collect()
    }

    pub fn len(&self) -> u64 {
        self.shards.iter().map(|s| s.len()).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn elements(&self) -> Vec<LeafElem> {
        let mut out = Vec::with_capacity(self.len() as usize);
        for s in &self.shards {
            out.extend(s.elements());
        }
        out
    }

    /// Global canonical root `(digest, count)`, folding only the `K` shard roots.
    pub fn root_statement(&self) -> Statement {
        let mut acc = Statement::EMPTY;
        for s in &self.shards {
            if let Some(pr) = s.root_proven() {
                acc = acc.combine(pr.stmt);
            }
        }
        acc
    }

    /// Global proven root (folds the `K` non-empty shard proofs in O(log K) depth).
    pub fn root_proven(&self) -> Result<Option<ProvenRange<B::Proof>>> {
        let shard_proofs: Vec<_> = self.shards.iter().filter_map(|s| s.root_proven()).collect();
        ProvenRange::fold_list(&self.backend, shard_proofs)
    }

    fn locate(&self, idx: u64, allow_end: bool) -> Result<(usize, u64)> {
        let total = self.len();
        if allow_end {
            ensure!(idx <= total, "index {idx} > len {total}");
        } else {
            ensure!(idx < total, "index {idx} >= len {total}");
        }
        let mut offset = 0u64;
        for (si, s) in self.shards.iter().enumerate() {
            let slen = s.len();
            if idx < offset + slen || (allow_end && idx <= offset + slen) {
                return Ok((si, idx - offset));
            }
            offset += slen;
        }
        bail!("shard location failed")
    }

    /// Collect pre-proven ranges across all shards covering `[lo, hi)` and fold into 1 O(1) proof.
    fn prove_range(&self, lo: u64, hi: u64) -> Result<Option<ProvenRange<B::Proof>>> {
        ensure!(lo <= hi && hi <= self.len(), "invalid range [{lo}, {hi})");
        if lo == hi {
            return Ok(None);
        }
        let mut parts = Vec::new();
        let mut base = 0u64;
        for s in &self.shards {
            let end = base + s.len();
            if hi > base && lo < end {
                let local_lo = lo.saturating_sub(base);
                let local_hi = (hi - base).min(s.len());
                s.collect_range(local_lo, local_hi, &mut parts);
            }
            base = end;
        }
        ProvenRange::fold_list(&self.backend, parts)
    }

    /// Produce O(1) light-client prefix/suffix proofs `(P, S)` for inserting at index `i`,
    /// then apply the insertion locally to the owning shard.
    pub fn insert_with_proof(&mut self, idx: u64, elem: LeafElem) -> Result<SplitProof<B::Proof>> {
        let total = self.len();
        ensure!(idx <= total, "insert index out of bounds");
        let prefix = self.prove_range(0, idx)?;
        let suffix = self.prove_range(idx, total)?;
        let (si, local) = self.locate(idx, true)?;
        self.shards[si].insert(&self.backend, local, elem)?;
        Ok((prefix, suffix))
    }

    /// Produce O(1) light-client proofs `(elem, P, S)` for deleting index `i`,
    /// then apply the deletion locally to the owning shard.
    pub fn delete_with_proof(&mut self, idx: u64) -> Result<ElemProof<B::Proof>> {
        let total = self.len();
        ensure!(idx < total, "delete index out of bounds");
        let prefix = self.prove_range(0, idx)?;
        let suffix = self.prove_range(idx + 1, total)?;
        let (si, local) = self.locate(idx, false)?;
        let elem = self.shards[si].delete(&self.backend, local)?;
        Ok((elem, prefix, suffix))
    }

    /// Produce an O(1) light-client proof `(elem, P, S)` for `A[idx]`.
    pub fn prove_read(&self, idx: u64) -> Result<ElemProof<B::Proof>> {
        let total = self.len();
        ensure!(idx < total, "read index out of bounds");
        let (si, local) = self.locate(idx, false)?;
        let elem = self.shards[si].get(local).unwrap();
        let prefix = self.prove_range(0, idx)?;
        let suffix = self.prove_range(idx + 1, total)?;
        Ok((elem, prefix, suffix))
    }

    /// Produce an O(1) light-client 3-proof split `(P, M, S)` for slice `A[lo..hi)`.
    pub fn prove_slice(&self, lo: u64, hi: u64) -> Result<SliceProof<B::Proof>> {
        let total = self.len();
        ensure!(
            lo < hi && hi <= total,
            "invalid non-empty slice [{lo}, {hi})"
        );
        let prefix = self.prove_range(0, lo)?;
        let middle = self.prove_range(lo, hi)?.unwrap();
        let suffix = self.prove_range(hi, total)?;
        Ok((prefix, middle, suffix))
    }

    /// Elastic shard migration: move `k` elements from the right end of `shard_idx`
    /// to the left end of `shard_idx + 1` with zero re-proving of the migrated subtree
    /// and zero change to `root_statement()`.
    pub fn migrate_right(&mut self, shard_idx: usize, k: u64) -> Result<()> {
        ensure!(shard_idx + 1 < self.shards.len(), "no right neighbor shard");
        let suffix = self.shards[shard_idx].split_off_suffix(&self.backend, k)?;
        self.shards[shard_idx + 1].prepend_rope(&self.backend, suffix)?;
        Ok(())
    }

    /// Split `shard_idx` into two shards at local offset `at` (zero global root change).
    pub fn split_shard(&mut self, shard_idx: usize, at: u64) -> Result<()> {
        ensure!(shard_idx < self.shards.len(), "invalid shard index");
        let slen = self.shards[shard_idx].len();
        ensure!(at <= slen, "split offset > shard len");
        let right = self.shards[shard_idx].split_off_suffix(&self.backend, slen - at)?;
        self.shards.insert(shard_idx + 1, right);
        Ok(())
    }
}

/// O(1)-state light client: holds ONLY `(root.digest, root.count)`.
/// Knows nothing about tree shape, shard count, or shard migrations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LightClient {
    pub root: Statement,
}

impl LightClient {
    pub fn new(root: Statement) -> Self {
        Self { root }
    }

    pub fn empty() -> Self {
        Self {
            root: Statement::EMPTY,
        }
    }

    fn verify_opt<B: PcdBackend>(
        backend: &B,
        pr: &Option<ProvenRange<B::Proof>>,
    ) -> Result<Statement> {
        match pr {
            None => Ok(Statement::EMPTY),
            Some(p) => {
                backend.verify(&p.stmt, &p.proof)?;
                Ok(p.stmt)
            }
        }
    }

    /// Verify `A[idx] == elem` in O(1) (at most 2 proof verifications).
    pub fn verify_read<B: PcdBackend>(
        &self,
        backend: &B,
        idx: u64,
        elem: LeafElem,
        prefix: &Option<ProvenRange<B::Proof>>,
        suffix: &Option<ProvenRange<B::Proof>>,
    ) -> Result<()> {
        let p = Self::verify_opt(backend, prefix)?;
        let s = Self::verify_opt(backend, suffix)?;
        ensure!(p.count == idx, "prefix count {} != index {idx}", p.count);
        ensure!(
            p.count + 1 + s.count == self.root.count,
            "total count mismatch"
        );
        let recomputed = p.digest.mul(leaf_matrix(elem)).mul(s.digest);
        ensure!(recomputed == self.root.digest, "root digest mismatch");
        Ok(())
    }

    /// Verify slice `A[lo..hi)` has statement `middle.stmt` in O(1) (at most 3 proof verifications).
    pub fn verify_slice<B: PcdBackend>(
        &self,
        backend: &B,
        lo: u64,
        hi: u64,
        prefix: &Option<ProvenRange<B::Proof>>,
        middle: &ProvenRange<B::Proof>,
        suffix: &Option<ProvenRange<B::Proof>>,
    ) -> Result<()> {
        let p = Self::verify_opt(backend, prefix)?;
        backend.verify(&middle.stmt, &middle.proof)?;
        let s = Self::verify_opt(backend, suffix)?;
        ensure!(p.count == lo, "prefix count mismatch");
        ensure!(middle.stmt.count == hi - lo, "slice count mismatch");
        ensure!(
            p.count + middle.stmt.count + s.count == self.root.count,
            "total count mismatch"
        );
        let recomputed = p.digest.mul(middle.stmt.digest).mul(s.digest);
        ensure!(recomputed == self.root.digest, "root digest mismatch");
        Ok(())
    }

    /// Verify and apply `insert(idx, elem)` in O(1) (at most 2 proof verifications).
    pub fn verify_and_apply_insert<B: PcdBackend>(
        &mut self,
        backend: &B,
        idx: u64,
        elem: LeafElem,
        prefix: &Option<ProvenRange<B::Proof>>,
        suffix: &Option<ProvenRange<B::Proof>>,
    ) -> Result<()> {
        let p = Self::verify_opt(backend, prefix)?;
        let s = Self::verify_opt(backend, suffix)?;
        ensure!(
            p.count == idx,
            "prefix count {} != insert idx {idx}",
            p.count
        );
        ensure!(p.count + s.count == self.root.count, "old count mismatch");
        ensure!(
            p.digest.mul(s.digest) == self.root.digest,
            "old root digest mismatch"
        );
        self.root = Statement {
            digest: p.digest.mul(leaf_matrix(elem)).mul(s.digest),
            count: self.root.count + 1,
        };
        Ok(())
    }

    /// Verify and apply `delete(idx)` (returning `elem`) in O(1) (at most 2 proof verifications).
    pub fn verify_and_apply_delete<B: PcdBackend>(
        &mut self,
        backend: &B,
        idx: u64,
        elem: LeafElem,
        prefix: &Option<ProvenRange<B::Proof>>,
        suffix: &Option<ProvenRange<B::Proof>>,
    ) -> Result<()> {
        self.verify_read(backend, idx, elem, prefix, suffix)?;
        let p_dig = prefix.as_ref().map_or(MatSL2::IDENTITY, |x| x.stmt.digest);
        let s_dig = suffix.as_ref().map_or(MatSL2::IDENTITY, |x| x.stmt.digest);
        self.root = Statement {
            digest: p_dig.mul(s_dig),
            count: self.root.count - 1,
        };
        Ok(())
    }
}
