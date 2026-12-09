//! Elastic sharded verifiable rope and O(1) light client over `(SL(2, F_{p^4}), count)` PCD.

use crate::backend::PcdBackend;
use crate::sl2::{leaf_matrix, LeafElem, MatSL2, Statement, MAX_COUNT};
use anyhow::{anyhow, bail, ensure, Result};
use std::sync::Arc;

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
type NodeSplit<P> = (Option<Arc<Node<P>>>, Option<Arc<Node<P>>>);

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
/// Children are `Arc`-shared so all mutating operations are persistent and failure-atomic.
#[derive(Clone, Debug)]
enum Node<P> {
    Leaf {
        elem: LeafElem,
        stmt: Statement,
        proof: P,
    },
    Branch {
        left: Arc<Node<P>>,
        right: Arc<Node<P>>,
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
        left: Arc<Self>,
        right: Arc<Self>,
    ) -> Result<Arc<Self>> {
        let (stmt, proof) =
            backend.prove_merge(&left.stmt(), left.proof(), &right.stmt(), right.proof())?;
        let height = 1 + left.height().max(right.height());
        Ok(Arc::new(Self::Branch {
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
        left: Arc<Self>,
        right: Arc<Self>,
    ) -> Result<Arc<Self>> {
        let lh = left.height();
        let rh = right.height();
        if lh > rh + 1 {
            let Self::Branch {
                left: ll,
                right: lr,
                ..
            } = left.as_ref()
            else {
                unreachable!();
            };
            if ll.height() >= lr.height() {
                let new_r = Self::make_branch(backend, Arc::clone(lr), right)?;
                Self::make_branch(backend, Arc::clone(ll), new_r)
            } else {
                let Self::Branch {
                    left: lrl,
                    right: lrr,
                    ..
                } = lr.as_ref()
                else {
                    unreachable!();
                };
                let new_l = Self::make_branch(backend, Arc::clone(ll), Arc::clone(lrl))?;
                let new_r = Self::make_branch(backend, Arc::clone(lrr), right)?;
                Self::make_branch(backend, new_l, new_r)
            }
        } else if rh > lh + 1 {
            let Self::Branch {
                left: rl,
                right: rr,
                ..
            } = right.as_ref()
            else {
                unreachable!();
            };
            if rr.height() >= rl.height() {
                let new_l = Self::make_branch(backend, left, Arc::clone(rl))?;
                Self::make_branch(backend, new_l, Arc::clone(rr))
            } else {
                let Self::Branch {
                    left: rll,
                    right: rlr,
                    ..
                } = rl.as_ref()
                else {
                    unreachable!();
                };
                let new_l = Self::make_branch(backend, left, Arc::clone(rll))?;
                let new_r = Self::make_branch(backend, Arc::clone(rlr), Arc::clone(rr))?;
                Self::make_branch(backend, new_l, new_r)
            }
        } else {
            Self::make_branch(backend, left, right)
        }
    }

    /// Join two arbitrarily-heighted balanced trees in O(|lh - rh|).
    fn join<B: PcdBackend<Proof = P>>(
        backend: &B,
        left: Arc<Self>,
        right: Arc<Self>,
    ) -> Result<Arc<Self>> {
        let lh = left.height();
        let rh = right.height();
        if lh > rh + 1 {
            let Self::Branch {
                left: ll,
                right: lr,
                ..
            } = left.as_ref()
            else {
                unreachable!();
            };
            let joined = Self::join(backend, Arc::clone(lr), right)?;
            Self::balance(backend, Arc::clone(ll), joined)
        } else if rh > lh + 1 {
            let Self::Branch {
                left: rl,
                right: rr,
                ..
            } = right.as_ref()
            else {
                unreachable!();
            };
            let joined = Self::join(backend, left, Arc::clone(rl))?;
            Self::balance(backend, joined, Arc::clone(rr))
        } else {
            Self::make_branch(backend, left, right)
        }
    }

    /// Direct persistent AVL insertion at `idx` (`0 <= idx <= node.count()`).
    /// Walks one root-to-leaf path (`<= height + 2` merges) without mutating `node`.
    fn insert_at<B: PcdBackend<Proof = P>>(
        backend: &B,
        node: &Arc<Self>,
        idx: u64,
        leaf: Arc<Self>,
    ) -> Result<Arc<Self>> {
        match node.as_ref() {
            Self::Leaf { .. } => {
                if idx == 0 {
                    Self::make_branch(backend, leaf, Arc::clone(node))
                } else {
                    Self::make_branch(backend, Arc::clone(node), leaf)
                }
            }
            Self::Branch { left, right, .. } => {
                let lc = left.count();
                if idx < lc {
                    let new_left = Self::insert_at(backend, left, idx, leaf)?;
                    Self::balance(backend, new_left, Arc::clone(right))
                } else {
                    let new_right = Self::insert_at(backend, right, idx - lc, leaf)?;
                    Self::balance(backend, Arc::clone(left), new_right)
                }
            }
        }
    }

    /// Direct persistent AVL deletion at `idx` (`0 <= idx < node.count()`).
    /// Walks one root-to-leaf path (`O(log N)` merges) without mutating `node`.
    fn delete_at<B: PcdBackend<Proof = P>>(
        backend: &B,
        node: &Arc<Self>,
        idx: u64,
    ) -> Result<(LeafElem, Option<Arc<Self>>)> {
        match node.as_ref() {
            Self::Leaf { elem, .. } => {
                debug_assert_eq!(idx, 0);
                Ok((*elem, None))
            }
            Self::Branch { left, right, .. } => {
                let lc = left.count();
                if idx < lc {
                    let (elem, new_left) = Self::delete_at(backend, left, idx)?;
                    let merged = match new_left {
                        Some(l) => Self::balance(backend, l, Arc::clone(right))?,
                        None => Arc::clone(right),
                    };
                    Ok((elem, Some(merged)))
                } else {
                    let (elem, new_right) = Self::delete_at(backend, right, idx - lc)?;
                    let merged = match new_right {
                        Some(r) => Self::balance(backend, Arc::clone(left), r)?,
                        None => Arc::clone(left),
                    };
                    Ok((elem, Some(merged)))
                }
            }
        }
    }

    /// Split into `(elements[0..idx], elements[idx..N])`, reusing all untouched subtrees + proofs.
    fn split<B: PcdBackend<Proof = P>>(
        backend: &B,
        node: &Arc<Self>,
        idx: u64,
    ) -> Result<NodeSplit<P>> {
        if idx == 0 {
            return Ok((None, Some(Arc::clone(node))));
        }
        if idx >= node.count() {
            return Ok((Some(Arc::clone(node)), None));
        }
        match node.as_ref() {
            Self::Leaf { .. } => unreachable!("0 < idx < 1 impossible"),
            Self::Branch { left, right, .. } => {
                let lc = left.count();
                if idx == lc {
                    Ok((Some(Arc::clone(left)), Some(Arc::clone(right))))
                } else if idx < lc {
                    let (ll, lr) = Self::split(backend, left, idx)?;
                    let merged_r = match lr {
                        Some(r_part) => Self::join(backend, r_part, Arc::clone(right))?,
                        None => Arc::clone(right),
                    };
                    Ok((ll, Some(merged_r)))
                } else {
                    let (rl, rr) = Self::split(backend, right, idx - lc)?;
                    let merged_l = match rl {
                        Some(l_part) => Self::join(backend, Arc::clone(left), l_part)?,
                        None => Arc::clone(left),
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
    root: Option<Arc<Node<P>>>,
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
        let len = self.len();
        ensure!(idx <= len, "insert index out of bounds");
        ensure!(
            len.checked_add(1).is_some_and(|n| n < MAX_COUNT),
            "rope length would reach or exceed maximum count 2^48"
        );
        let (stmt, proof) = backend.prove_leaf(elem)?;
        let leaf = Arc::new(Node::Leaf { elem, stmt, proof });
        let new_root = match &self.root {
            None => leaf,
            Some(root) => Node::insert_at(backend, root, idx, leaf)?,
        };
        self.root = Some(new_root);
        Ok(())
    }

    pub fn delete<B: PcdBackend<Proof = P>>(&mut self, backend: &B, idx: u64) -> Result<LeafElem> {
        ensure!(idx < self.len(), "delete index out of bounds");
        let root = self.root.as_ref().unwrap();
        let (elem, new_root) = Node::delete_at(backend, root, idx)?;
        self.root = new_root;
        Ok(elem)
    }

    fn split_suffix_parts<B: PcdBackend<Proof = P>>(
        &self,
        backend: &B,
        k: u64,
    ) -> Result<NodeSplit<P>> {
        ensure!(k <= self.len(), "split_off_suffix k > len");
        if k == 0 {
            return Ok((self.root.clone(), None));
        }
        let split_at = self.len() - k;
        let root = self.root.as_ref().unwrap();
        Node::split(backend, root, split_at)
    }

    /// Split off the rightmost `k` elements as a pre-proven `Rope` (for zero-root-change migration).
    pub fn split_off_suffix<B: PcdBackend<Proof = P>>(
        &mut self,
        backend: &B,
        k: u64,
    ) -> Result<Self> {
        let (left, right) = self.split_suffix_parts(backend, k)?;
        self.root = left;
        Ok(Self { root: right })
    }

    fn with_prepended<B: PcdBackend<Proof = P>>(
        &self,
        backend: &B,
        other_root: Option<Arc<Node<P>>>,
    ) -> Result<Option<Arc<Node<P>>>> {
        let Some(other_root) = other_root else {
            return Ok(self.root.clone());
        };
        ensure!(
            self.len()
                .checked_add(other_root.count())
                .is_some_and(|n| n < MAX_COUNT),
            "combined rope length would reach or exceed maximum count 2^48"
        );
        match &self.root {
            None => Ok(Some(other_root)),
            Some(cur) => Ok(Some(Node::join(backend, other_root, Arc::clone(cur))?)),
        }
    }

    /// Prepend another pre-proven `Rope` without re-proving its interior subtrees.
    pub fn prepend_rope<B: PcdBackend<Proof = P>>(
        &mut self,
        backend: &B,
        other: Self,
    ) -> Result<()> {
        let new_root = self.with_prepended(backend, other.root)?;
        self.root = new_root;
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
        ensure!(
            self.len()
                .checked_add(other_root.count())
                .is_some_and(|n| n < MAX_COUNT),
            "combined rope length would reach or exceed maximum count 2^48"
        );
        let new_root = match &self.root {
            None => other_root,
            Some(cur) => Node::join(backend, Arc::clone(cur), other_root)?,
        };
        self.root = Some(new_root);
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
    /// then apply the insertion locally to the owning shard (failure-atomic).
    pub fn insert_with_proof(&mut self, idx: u64, elem: LeafElem) -> Result<SplitProof<B::Proof>> {
        let total = self.len();
        ensure!(idx <= total, "insert index out of bounds");
        ensure!(
            total.checked_add(1).is_some_and(|n| n < MAX_COUNT),
            "sharded rope length would reach or exceed maximum count 2^48"
        );
        let prefix = self.prove_range(0, idx)?;
        let suffix = self.prove_range(idx, total)?;
        let (si, local) = self.locate(idx, true)?;
        self.shards[si].insert(&self.backend, local, elem)?;
        Ok((prefix, suffix))
    }

    /// Produce O(1) light-client proofs `(elem, P, S)` for deleting index `i`,
    /// then apply the deletion locally to the owning shard (failure-atomic).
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
    /// and zero change to `root_statement()` (failure-atomic).
    pub fn migrate_right(&mut self, shard_idx: usize, k: u64) -> Result<()> {
        ensure!(shard_idx + 1 < self.shards.len(), "no right neighbor shard");
        let (new_left, suffix) = self.shards[shard_idx].split_suffix_parts(&self.backend, k)?;
        let new_right = self.shards[shard_idx + 1].with_prepended(&self.backend, suffix)?;
        self.shards[shard_idx].root = new_left;
        self.shards[shard_idx + 1].root = new_right;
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
        let total = p
            .count
            .checked_add(1)
            .and_then(|c| c.checked_add(s.count))
            .ok_or_else(|| anyhow!("total count overflow"))?;
        ensure!(total == self.root.count, "total count mismatch");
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
        ensure!(lo < hi, "invalid empty or inverted slice [{lo}, {hi})");
        let p = Self::verify_opt(backend, prefix)?;
        backend.verify(&middle.stmt, &middle.proof)?;
        let s = Self::verify_opt(backend, suffix)?;
        ensure!(p.count == lo, "prefix count mismatch");
        let expected_len = hi
            .checked_sub(lo)
            .ok_or_else(|| anyhow!("slice bounds underflow"))?;
        ensure!(middle.stmt.count == expected_len, "slice count mismatch");
        let total = p
            .count
            .checked_add(middle.stmt.count)
            .and_then(|c| c.checked_add(s.count))
            .ok_or_else(|| anyhow!("total count overflow"))?;
        ensure!(total == self.root.count, "total count mismatch");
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
        let new_count = self
            .root
            .count
            .checked_add(1)
            .ok_or_else(|| anyhow!("root count overflow"))?;
        ensure!(
            new_count < MAX_COUNT,
            "insert would reach or exceed maximum count 2^48"
        );
        let p = Self::verify_opt(backend, prefix)?;
        let s = Self::verify_opt(backend, suffix)?;
        ensure!(
            p.count == idx,
            "prefix count {} != insert idx {idx}",
            p.count
        );
        let old_total = p
            .count
            .checked_add(s.count)
            .ok_or_else(|| anyhow!("old count overflow"))?;
        ensure!(old_total == self.root.count, "old count mismatch");
        ensure!(
            p.digest.mul(s.digest) == self.root.digest,
            "old root digest mismatch"
        );
        self.root = Statement {
            digest: p.digest.mul(leaf_matrix(elem)).mul(s.digest),
            count: new_count,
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
        let new_count = self
            .root
            .count
            .checked_sub(1)
            .ok_or_else(|| anyhow!("cannot delete from empty sequence"))?;
        self.verify_read(backend, idx, elem, prefix, suffix)?;
        let p_dig = prefix.as_ref().map_or(MatSL2::IDENTITY, |x| x.stmt.digest);
        let s_dig = suffix.as_ref().map_or(MatSL2::IDENTITY, |x| x.stmt.digest);
        self.root = Statement {
            digest: p_dig.mul(s_dig),
            count: new_count,
        };
        Ok(())
    }
}
