//! Apples-to-apples benchmark: boring BLAKE3 (hash, count) Merkle rope vs. seqhash ropes
//! (gf2e64 and fp256 element-mode) at N = 1,000, 100,000, and 1,000,000.
//!
//! Run:
//!   RUSTFLAGS='-C target-cpu=native' cargo run --release --example bench_merkle_rope

use seqhash::fp256::{element_matrix, Mat256};
use seqhash::gf2e64::{hash as gf64_hash, Mat64};
use std::time::Instant;

// ---------------------------------------------------------------------------
// 1. Boring BLAKE3 (hash, count) Merkle rope with real O(log N) proofs
// ---------------------------------------------------------------------------

type Hash32 = [u8; 32];

#[inline]
fn blake3_leaf(data: &[u8]) -> Hash32 {
    let mut h = blake3::Hasher::new();
    h.update(&[0x00]);
    h.update(data);
    *h.finalize().as_bytes()
}

#[inline]
fn blake3_branch(lc: u64, lh: &Hash32, rc: u64, rh: &Hash32) -> Hash32 {
    let mut h = blake3::Hasher::new();
    h.update(&[0x01]);
    h.update(&lc.to_le_bytes());
    h.update(lh);
    h.update(&rc.to_le_bytes());
    h.update(rh);
    *h.finalize().as_bytes()
}

#[derive(Clone)]
enum MNode {
    Leaf {
        data: [u8; 32],
        hash: Hash32,
    },
    Branch {
        left: Box<MNode>,
        right: Box<MNode>,
        height: u32,
        count: u64,
        hash: Hash32,
    },
}

/// One step in a Merkle rope inclusion/index proof.
#[derive(Clone, Copy)]
struct Step {
    sibling_hash: Hash32,
    sibling_count: u64,
    /// true = sibling is on the LEFT (our node is on the right).
    sibling_is_left: bool,
}

impl Step {
    /// Serialized wire size: 32-byte hash + 8-byte count + 1-byte direction = 41 bytes.
    const WIRE_BYTES: usize = 41;
}

impl MNode {
    fn count(&self) -> u64 {
        match self {
            Self::Leaf { .. } => 1,
            Self::Branch { count, .. } => *count,
        }
    }

    fn height(&self) -> u32 {
        match self {
            Self::Leaf { .. } => 1,
            Self::Branch { height, .. } => *height,
        }
    }

    fn hash(&self) -> Hash32 {
        match self {
            Self::Leaf { hash, .. } | Self::Branch { hash, .. } => *hash,
        }
    }

    fn leaf(data: [u8; 32]) -> Box<Self> {
        let hash = blake3_leaf(&data);
        Box::new(Self::Leaf { data, hash })
    }

    fn branch(left: Box<Self>, right: Box<Self>) -> Box<Self> {
        let lc = left.count();
        let rc = right.count();
        let hash = blake3_branch(lc, &left.hash(), rc, &right.hash());
        let height = 1 + left.height().max(right.height());
        Box::new(Self::Branch {
            left,
            right,
            height,
            count: lc + rc,
            hash,
        })
    }

    fn balance(left: Box<Self>, right: Box<Self>) -> Box<Self> {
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
                Self::branch(ll, Self::branch(lr, right))
            } else {
                let Self::Branch {
                    left: lrl,
                    right: lrr,
                    ..
                } = *lr
                else {
                    unreachable!();
                };
                Self::branch(Self::branch(ll, lrl), Self::branch(lrr, right))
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
                Self::branch(Self::branch(left, rl), rr)
            } else {
                let Self::Branch {
                    left: rll,
                    right: rlr,
                    ..
                } = *rl
                else {
                    unreachable!();
                };
                Self::branch(Self::branch(left, rll), Self::branch(rlr, rr))
            }
        } else {
            Self::branch(left, right)
        }
    }

    fn insert(node: Box<Self>, idx: u64, data: [u8; 32]) -> Box<Self> {
        match *node {
            Self::Leaf { .. } => {
                let new_leaf = Self::leaf(data);
                if idx == 0 {
                    Self::branch(new_leaf, node)
                } else {
                    Self::branch(node, new_leaf)
                }
            }
            Self::Branch { left, right, .. } => {
                let lc = left.count();
                if idx <= lc {
                    let new_l = Self::insert(left, idx, data);
                    Self::balance(new_l, right)
                } else {
                    let new_r = Self::insert(right, idx - lc, data);
                    Self::balance(left, new_r)
                }
            }
        }
    }

    /// Build a balanced tree from a slice in O(N).
    fn from_slice(items: &[[u8; 32]]) -> Box<Self> {
        assert!(!items.is_empty());
        if items.len() == 1 {
            return Self::leaf(items[0]);
        }
        let mid = items.len() / 2;
        Self::branch(
            Self::from_slice(&items[..mid]),
            Self::from_slice(&items[mid..]),
        )
    }

    /// Produce O(log N) Merkle proof for element at `idx` (bottom-up steps).
    fn prove_read(&self, idx: u64, steps: &mut Vec<Step>) -> [u8; 32] {
        match self {
            Self::Leaf { data, .. } => *data,
            Self::Branch { left, right, .. } => {
                let lc = left.count();
                if idx < lc {
                    let val = left.prove_read(idx, steps);
                    steps.push(Step {
                        sibling_hash: right.hash(),
                        sibling_count: right.count(),
                        sibling_is_left: false,
                    });
                    val
                } else {
                    let val = right.prove_read(idx - lc, steps);
                    steps.push(Step {
                        sibling_hash: left.hash(),
                        sibling_count: left.count(),
                        sibling_is_left: true,
                    });
                    val
                }
            }
        }
    }
}

/// O(log N) light-client verification of `A[idx] == elem` against `(root_hash, root_count)`.
fn verify_merkle_read(
    root_hash: &Hash32,
    root_count: u64,
    want_idx: u64,
    elem: &[u8; 32],
    steps: &[Step],
) -> bool {
    let mut cur_hash = blake3_leaf(elem);
    let mut cur_count = 1u64;
    let mut idx = 0u64;
    for s in steps {
        if s.sibling_is_left {
            idx += s.sibling_count;
            cur_hash = blake3_branch(s.sibling_count, &s.sibling_hash, cur_count, &cur_hash);
        } else {
            cur_hash = blake3_branch(cur_count, &cur_hash, s.sibling_count, &s.sibling_hash);
        }
        cur_count += s.sibling_count;
    }
    cur_hash == *root_hash && cur_count == root_count && idx == want_idx
}

/// O(log N) light-client verification of an unbalanced splice `insert(idx, new_elem)`
/// before rebalancing (splicing `new_elem` to the left of `existing_elem` at `idx`).
fn verify_merkle_insert_splice(
    old_root: &Hash32,
    old_count: u64,
    want_idx: u64,
    existing_elem: &[u8; 32],
    new_elem: &[u8; 32],
    steps: &[Step],
) -> Option<(Hash32, u64)> {
    if !verify_merkle_read(old_root, old_count, want_idx, existing_elem, steps) {
        return None;
    }
    let mut cur_hash = blake3_branch(1, &blake3_leaf(new_elem), 1, &blake3_leaf(existing_elem));
    let mut cur_count = 2u64;
    for s in steps {
        if s.sibling_is_left {
            cur_hash = blake3_branch(s.sibling_count, &s.sibling_hash, cur_count, &cur_hash);
        } else {
            cur_hash = blake3_branch(cur_count, &cur_hash, s.sibling_count, &s.sibling_hash);
        }
        cur_count += s.sibling_count;
    }
    Some((cur_hash, cur_count))
}

// ---------------------------------------------------------------------------
// 2. Generic associative seqhash AVL rope (same shape, parameterized by monoid)
// ---------------------------------------------------------------------------

trait SeqMonoid: Copy + Eq {
    fn from_item(item: &[u8; 32]) -> Self;
    fn combine(self, right: Self) -> Self;
}

impl SeqMonoid for Mat64 {
    fn from_item(item: &[u8; 32]) -> Self {
        Mat64::from_bytes(&gf64_hash(item))
    }
    fn combine(self, right: Self) -> Self {
        self.mul(right)
    }
}

impl SeqMonoid for Mat256 {
    fn from_item(item: &[u8; 32]) -> Self {
        element_matrix(item)
    }
    fn combine(self, right: Self) -> Self {
        self.mul(right)
    }
}

enum SNode<M> {
    Leaf {
        val: M,
    },
    Branch {
        left: Box<SNode<M>>,
        right: Box<SNode<M>>,
        height: u32,
        count: u64,
        val: M,
    },
}

impl<M: SeqMonoid> SNode<M> {
    fn count(&self) -> u64 {
        match self {
            Self::Leaf { .. } => 1,
            Self::Branch { count, .. } => *count,
        }
    }
    fn height(&self) -> u32 {
        match self {
            Self::Leaf { .. } => 1,
            Self::Branch { height, .. } => *height,
        }
    }
    fn val(&self) -> M {
        match self {
            Self::Leaf { val } | Self::Branch { val, .. } => *val,
        }
    }
    fn leaf(item: &[u8; 32]) -> Box<Self> {
        Box::new(Self::Leaf {
            val: M::from_item(item),
        })
    }
    fn branch(left: Box<Self>, right: Box<Self>) -> Box<Self> {
        let val = left.val().combine(right.val());
        let height = 1 + left.height().max(right.height());
        let count = left.count() + right.count();
        Box::new(Self::Branch {
            left,
            right,
            height,
            count,
            val,
        })
    }
    fn balance(left: Box<Self>, right: Box<Self>) -> Box<Self> {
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
                Self::branch(ll, Self::branch(lr, right))
            } else {
                let Self::Branch {
                    left: lrl,
                    right: lrr,
                    ..
                } = *lr
                else {
                    unreachable!();
                };
                Self::branch(Self::branch(ll, lrl), Self::branch(lrr, right))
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
                Self::branch(Self::branch(left, rl), rr)
            } else {
                let Self::Branch {
                    left: rll,
                    right: rlr,
                    ..
                } = *rl
                else {
                    unreachable!();
                };
                Self::branch(Self::branch(left, rll), Self::branch(rlr, rr))
            }
        } else {
            Self::branch(left, right)
        }
    }
    fn insert(node: Box<Self>, idx: u64, item: &[u8; 32]) -> Box<Self> {
        match *node {
            Self::Leaf { .. } => {
                let nl = Self::leaf(item);
                if idx == 0 {
                    Self::branch(nl, node)
                } else {
                    Self::branch(node, nl)
                }
            }
            Self::Branch { left, right, .. } => {
                let lc = left.count();
                if idx <= lc {
                    Self::balance(Self::insert(left, idx, item), right)
                } else {
                    Self::balance(left, Self::insert(right, idx - lc, item))
                }
            }
        }
    }
    fn from_slice(items: &[[u8; 32]]) -> Box<Self> {
        if items.len() == 1 {
            return Self::leaf(&items[0]);
        }
        let mid = items.len() / 2;
        Self::branch(
            Self::from_slice(&items[..mid]),
            Self::from_slice(&items[mid..]),
        )
    }
}

fn make_item(i: u64) -> [u8; 32] {
    *blake3::hash(&i.to_le_bytes()).as_bytes()
}

fn bench_size(n: usize) {
    let items: Vec<[u8; 32]> = (0..n as u64).map(make_item).collect();
    let queries = 2_000usize;

    // 1. BLAKE3 Merkle rope
    let t0 = Instant::now();
    let mut mroot = MNode::from_slice(&items);
    let dt_m_build = t0.elapsed();

    let mut steps = Vec::with_capacity(32);
    let mut total_steps = 0usize;
    let rhash = mroot.hash();
    let rcnt = mroot.count();

    let t_mp = Instant::now();
    for q in 0..queries {
        let idx = (q as u64 * 2654435761) % rcnt;
        steps.clear();
        let elem = mroot.prove_read(idx, &mut steps);
        total_steps += steps.len();
        std::hint::black_box(elem);
    }
    let dt_m_prove = t_mp.elapsed();

    // Verify timing
    let mut proofs: Vec<(u64, [u8; 32], Vec<Step>)> = Vec::with_capacity(queries);
    for q in 0..queries {
        let idx = (q as u64 * 2654435761) % rcnt;
        let mut st = Vec::with_capacity(32);
        let elem = mroot.prove_read(idx, &mut st);
        proofs.push((idx, elem, st));
    }
    let t_mv = Instant::now();
    for (idx, elem, st) in &proofs {
        assert!(verify_merkle_read(&rhash, rcnt, *idx, elem, st));
    }
    let dt_m_ver = t_mv.elapsed();

    // Verify insert splice timing
    let new_item = make_item(0xdead_beef);
    let t_mi_ver = Instant::now();
    for (idx, elem, st) in &proofs {
        let res = verify_merkle_insert_splice(&rhash, rcnt, *idx, elem, &new_item, st);
        assert!(res.is_some());
    }
    let dt_m_ins_ver = t_mi_ver.elapsed();

    // Server insert timing (with rebalancing)
    let inserts = 1_000usize;
    let t_mi = Instant::now();
    for k in 0..inserts {
        let pos = (k as u64 * 999983) % mroot.count();
        mroot = MNode::insert(mroot, pos, make_item(n as u64 + k as u64));
    }
    let dt_m_ins = t_mi.elapsed();

    // 2. gf2e64 AVL rope (no proofs)
    let t0 = Instant::now();
    let mut g64 = SNode::<Mat64>::from_slice(&items);
    let dt_g64_build = t0.elapsed();
    let t0 = Instant::now();
    for k in 0..inserts {
        let pos = (k as u64 * 999983) % g64.count();
        g64 = SNode::insert(g64, pos, &make_item(n as u64 + k as u64));
    }
    let dt_g64_ins = t0.elapsed();

    // 3. fp256 element-mode AVL rope (no proofs)
    let t0 = Instant::now();
    let mut f256 = SNode::<Mat256>::from_slice(&items);
    let dt_f256_build = t0.elapsed();
    let t0 = Instant::now();
    for k in 0..inserts {
        let pos = (k as u64 * 999983) % f256.count();
        f256 = SNode::insert(f256, pos, &make_item(n as u64 + k as u64));
    }
    let dt_f256_ins = t0.elapsed();

    let avg_depth = total_steps as f64 / queries as f64;
    let avg_proof_bytes = avg_depth * Step::WIRE_BYTES as f64 + 32.0; // steps + 32B elem
    println!("=== N = {n} (32-byte elements) ===");
    println!(
        "  BLAKE3 Merkle rope: build={:>8.2?}, insert={:>7.2} µs/op, prove_read={:>5.2} µs, verify_read={:>5.2} µs, verify_insert={:>5.2} µs, proof={:.0} B (depth {:.1})",
        dt_m_build,
        dt_m_ins.as_secs_f64() * 1e6 / inserts as f64,
        dt_m_prove.as_secs_f64() * 1e6 / queries as f64,
        dt_m_ver.as_secs_f64() * 1e6 / queries as f64,
        dt_m_ins_ver.as_secs_f64() * 1e6 / queries as f64,
        avg_proof_bytes,
        avg_depth,
    );
    println!(
        "  seqhash gf2e64:     build={:>8.2?}, insert={:>7.2} µs/op (trusting; 32 B canonical root)",
        dt_g64_build,
        dt_g64_ins.as_secs_f64() * 1e6 / inserts as f64,
    );
    println!(
        "  seqhash fp256 elem: build={:>8.2?}, insert={:>7.2} µs/op (trusting; 128 B canonical root)",
        dt_f256_build,
        dt_f256_ins.as_secs_f64() * 1e6 / inserts as f64,
    );
}

fn check_shape_invariance() {
    let items: Vec<[u8; 32]> = (0..100u64).map(make_item).collect();
    // Build via sequential appends vs. sequential prepends (different AVL topologies, same sequence).
    let mut m_app = MNode::leaf(items[0]);
    for item in &items[1..] {
        let len = m_app.count();
        m_app = MNode::insert(m_app, len, *item);
    }
    let mut m_pre = MNode::leaf(items[items.len() - 1]);
    for item in items[..items.len() - 1].iter().rev() {
        m_pre = MNode::insert(m_pre, 0, *item);
    }

    let mut f_app = SNode::<Mat256>::leaf(&items[0]);
    for item in &items[1..] {
        let len = f_app.count();
        f_app = SNode::insert(f_app, len, item);
    }
    let mut f_pre = SNode::<Mat256>::leaf(&items[items.len() - 1]);
    for item in items[..items.len() - 1].iter().rev() {
        f_pre = SNode::insert(f_pre, 0, item);
    }

    println!("=== Shape-invariance check (100 items: sequential appends vs prepends) ===");
    println!(
        "  BLAKE3 Merkle rope roots equal? {} (different tree topology!)",
        m_app.hash() == m_pre.hash()
    );
    println!(
        "  seqhash fp256 roots equal?      {} (canonical PSL(2) root!)",
        f_app.val().canonical() == f_pre.val().canonical()
    );
    assert_ne!(m_app.hash(), m_pre.hash());
    assert_eq!(f_app.val().canonical(), f_pre.val().canonical());
}

fn main() {
    check_shape_invariance();
    for n in [1_000usize, 100_000, 1_000_000] {
        bench_size(n);
    }
}
