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
fn blake3_leaf(data: &[u8; 32]) -> Hash32 {
    let mut buf = [0u8; 33];
    buf[0] = 0x00;
    buf[1..33].copy_from_slice(data);
    *blake3::hash(&buf).as_bytes()
}

#[inline]
fn blake3_branch(lc: u64, lh: &Hash32, rc: u64, rh: &Hash32) -> Hash32 {
    let mut buf = [0u8; 81];
    buf[0] = 0x01;
    buf[1..9].copy_from_slice(&lc.to_le_bytes());
    buf[9..41].copy_from_slice(lh);
    buf[41..49].copy_from_slice(&rc.to_le_bytes());
    buf[49..81].copy_from_slice(rh);
    *blake3::hash(&buf).as_bytes()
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

/// One step in a Merkle rope inclusion / insert proof.
#[derive(Clone, Copy)]
struct Step {
    sibling_hash: Hash32,
    sibling_count: u64,
    /// AVL height of the sibling subtree (needed to replay exact AVL rotations on insert).
    sibling_height: u8,
    /// true = sibling is on the LEFT (our node is on the right).
    sibling_is_left: bool,
}

impl Step {
    /// Read-proof wire size: 32-byte hash + 8-byte count + 1-byte direction = 41 bytes.
    const READ_WIRE_BYTES: usize = 41;
    /// Insert-proof wire size: read step + 1-byte sibling AVL height = 42 bytes.
    const INSERT_WIRE_BYTES: usize = 42;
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
                if idx < lc {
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
                        sibling_height: right.height() as u8,
                        sibling_is_left: false,
                    });
                    val
                } else {
                    let val = right.prove_read(idx - lc, steps);
                    steps.push(Step {
                        sibling_hash: left.hash(),
                        sibling_count: left.count(),
                        sibling_height: left.height() as u8,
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

/// Partial Merkle-AVL tree node used during light-client insert verification to replay
/// exact AVL rotations along the authenticated path (all rotated subtrees are already on
/// or adjacent to the insertion path, so zero extra sibling hashes are needed).
enum VNode {
    Opaque {
        hash: Hash32,
        count: u64,
        height: u32,
    },
    Branch {
        left: Box<VNode>,
        right: Box<VNode>,
        hash: Hash32,
        count: u64,
        height: u32,
    },
}

impl VNode {
    fn hash(&self) -> Hash32 {
        match self {
            Self::Opaque { hash, .. } | Self::Branch { hash, .. } => *hash,
        }
    }

    fn count(&self) -> u64 {
        match self {
            Self::Opaque { count, .. } | Self::Branch { count, .. } => *count,
        }
    }

    fn height(&self) -> u32 {
        match self {
            Self::Opaque { height, .. } | Self::Branch { height, .. } => *height,
        }
    }

    fn opaque(hash: Hash32, count: u64, height: u32) -> Box<Self> {
        Box::new(Self::Opaque {
            hash,
            count,
            height,
        })
    }

    fn branch(left: Box<Self>, right: Box<Self>) -> Box<Self> {
        let lc = left.count();
        let rc = right.count();
        let hash = blake3_branch(lc, &left.hash(), rc, &right.hash());
        let height = 1 + left.height().max(right.height());
        Box::new(Self::Branch {
            left,
            right,
            hash,
            count: lc + rc,
            height,
        })
    }

    fn balance(left: Box<Self>, right: Box<Self>) -> Option<Box<Self>> {
        let lh = left.height();
        let rh = right.height();
        if lh > rh + 1 {
            let Self::Branch {
                left: ll,
                right: lr,
                ..
            } = *left
            else {
                return None;
            };
            if ll.height() >= lr.height() {
                Some(Self::branch(ll, Self::branch(lr, right)))
            } else {
                let Self::Branch {
                    left: lrl,
                    right: lrr,
                    ..
                } = *lr
                else {
                    return None;
                };
                Some(Self::branch(
                    Self::branch(ll, lrl),
                    Self::branch(lrr, right),
                ))
            }
        } else if rh > lh + 1 {
            let Self::Branch {
                left: rl,
                right: rr,
                ..
            } = *right
            else {
                return None;
            };
            if rr.height() >= rl.height() {
                Some(Self::branch(Self::branch(left, rl), rr))
            } else {
                let Self::Branch {
                    left: rll,
                    right: rlr,
                    ..
                } = *rl
                else {
                    return None;
                };
                Some(Self::branch(Self::branch(left, rll), Self::branch(rlr, rr)))
            }
        } else {
            Some(Self::branch(left, right))
        }
    }
}

/// O(log N) light-client verification of `MNode::insert(want_idx, new_elem)` including exact
/// AVL rebalancing rotations.
///
/// For `want_idx < old_count`, `steps` is the read proof of `existing_elem = A[want_idx]`,
/// and `new_elem` is inserted to the left of `existing_elem`.
/// For `want_idx == old_count` (append), `steps` is the read proof of the last element
/// `existing_elem = A[old_count - 1]`, and `new_elem` is inserted to its right.
/// Returns the exact post-insert `(new_root_hash, old_count + 1)` matching `MNode::insert`.
fn verify_merkle_insert(
    old_root: &Hash32,
    old_count: u64,
    want_idx: u64,
    existing_elem: &[u8; 32],
    new_elem: &[u8; 32],
    steps: &[Step],
) -> Option<(Hash32, u64)> {
    if want_idx > old_count {
        return None;
    }
    let is_append = want_idx == old_count;
    let anchor_idx = if is_append {
        old_count.checked_sub(1)?
    } else {
        want_idx
    };
    if !verify_merkle_read(old_root, old_count, anchor_idx, existing_elem, steps) {
        return None;
    }

    let old_leaf = VNode::opaque(blake3_leaf(existing_elem), 1, 1);
    let new_leaf = VNode::opaque(blake3_leaf(new_elem), 1, 1);
    let mut cur = if is_append {
        VNode::branch(old_leaf, new_leaf)
    } else {
        VNode::branch(new_leaf, old_leaf)
    };
    for s in steps {
        let sib = VNode::opaque(s.sibling_hash, s.sibling_count, s.sibling_height as u32);
        cur = if s.sibling_is_left {
            VNode::balance(sib, cur)?
        } else {
            VNode::balance(cur, sib)?
        };
    }
    Some((cur.hash(), cur.count()))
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
        data: [u8; 32],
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
            Self::Leaf { val, .. } | Self::Branch { val, .. } => *val,
        }
    }
    fn read(&self, idx: u64) -> [u8; 32] {
        match self {
            Self::Leaf { data, .. } => *data,
            Self::Branch { left, right, .. } => {
                let lc = left.count();
                if idx < lc {
                    left.read(idx)
                } else {
                    right.read(idx - lc)
                }
            }
        }
    }
    fn leaf(item: &[u8; 32]) -> Box<Self> {
        Box::new(Self::Leaf {
            data: *item,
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
                if idx < lc {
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

fn check_merkle_insert_verification() {
    let items: Vec<[u8; 32]> = (0..64u64).map(make_item).collect();
    let base = MNode::from_slice(&items);
    let old_root = base.hash();
    let old_count = base.count();
    let new_item = make_item(0xdead_beef);

    // 1. Exhaustively check every insert position 0..=64 against MNode::insert.
    for idx in 0..=old_count {
        let mut steps = Vec::new();
        let anchor_idx = if idx == old_count { old_count - 1 } else { idx };
        let existing = base.prove_read(anchor_idx, &mut steps);
        let (ver_root, ver_count) =
            verify_merkle_insert(&old_root, old_count, idx, &existing, &new_item, &steps)
                .expect("valid insert proof must verify");
        let actual = MNode::insert(base.clone(), idx, new_item);
        assert_eq!(ver_root, actual.hash(), "root mismatch at idx={idx}");
        assert_eq!(ver_count, actual.count(), "count mismatch at idx={idx}");
    }

    // 2. Chain 200 inserts at front, back, middle, and pseudo-random indices to exercise
    //    LL, RR, LR, and RL AVL rotations, asserting exact root equality after every step.
    let mut tree = base;
    let mut s_tree = SNode::<Mat256>::from_slice(&items);
    let mut steps = Vec::new();
    for k in 0..200u64 {
        let cnt = tree.count();
        let idx = match k % 4 {
            0 => 0,
            1 => cnt,
            2 => cnt / 2,
            _ => (k * 999983 + 17) % (cnt + 1),
        };
        let item = make_item(10_000 + k);
        let old_r = tree.hash();
        steps.clear();
        let anchor_idx = if idx == cnt { cnt - 1 } else { idx };
        let existing = tree.prove_read(anchor_idx, &mut steps);
        let (ver_root, ver_count) =
            verify_merkle_insert(&old_r, cnt, idx, &existing, &item, &steps)
                .expect("chained insert proof must verify");
        tree = MNode::insert(tree, idx, item);
        s_tree = SNode::insert(s_tree, idx, &item);
        assert_eq!(ver_root, tree.hash(), "chained root mismatch at step {k}");
        assert_eq!(
            ver_count,
            tree.count(),
            "chained count mismatch at step {k}"
        );
    }
    // Check SNode payload read-back matches MNode across the final tree.
    for i in 0..tree.count() {
        steps.clear();
        assert_eq!(s_tree.read(i), tree.prove_read(i, &mut steps));
    }
    println!(
        "=== Merkle insert verifier check: 265/265 exact post-insert AVL roots verified (0 mismatches) ==="
    );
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

    // Verify insert (with exact AVL rotation replay) timing
    let new_item = make_item(0xdead_beef);
    let t_mi_ver = Instant::now();
    for (idx, elem, st) in &proofs {
        let res = verify_merkle_insert(&rhash, rcnt, *idx, elem, &new_item, st);
        std::hint::black_box(res.expect("valid insert proof"));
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

    // Cross-check exact post-insert root verification on live inserts at full size N
    for k in 0..20u64 {
        let cnt = mroot.count();
        let pos = (k * 999983 + 7) % (cnt + 1);
        let old_r = mroot.hash();
        let item = make_item((n + inserts) as u64 + k);
        steps.clear();
        let anchor = if pos == cnt { cnt - 1 } else { pos };
        let existing = mroot.prove_read(anchor, &mut steps);
        let (ver_root, ver_count) =
            verify_merkle_insert(&old_r, cnt, pos, &existing, &item, &steps)
                .expect("live insert proof must verify");
        mroot = MNode::insert(mroot, pos, item);
        assert_eq!(ver_root, mroot.hash());
        assert_eq!(ver_count, mroot.count());
    }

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
    std::hint::black_box(g64.read(0));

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
    std::hint::black_box(f256.read(0));

    let avg_depth = total_steps as f64 / queries as f64;
    let avg_read_proof_bytes = avg_depth * Step::READ_WIRE_BYTES as f64 + 32.0;
    let avg_ins_proof_bytes = avg_depth * Step::INSERT_WIRE_BYTES as f64 + 32.0;
    println!("=== N = {n} (32-byte elements) ===");
    println!(
        "  BLAKE3 Merkle rope: build={:>8.2?}, insert={:>7.2} µs/op, prove_read={:>5.2} µs, verify_read={:>5.2} µs, verify_insert={:>5.2} µs, read_proof={:.0} B / ins_proof={:.0} B (depth {:.1})",
        dt_m_build,
        dt_m_ins.as_secs_f64() * 1e6 / inserts as f64,
        dt_m_prove.as_secs_f64() * 1e6 / queries as f64,
        dt_m_ver.as_secs_f64() * 1e6 / queries as f64,
        dt_m_ins_ver.as_secs_f64() * 1e6 / queries as f64,
        avg_read_proof_bytes,
        avg_ins_proof_bytes,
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
        f_app.val() == f_pre.val()
    );
    assert_ne!(m_app.hash(), m_pre.hash());
    assert_eq!(f_app.val(), f_pre.val());
}

fn main() {
    check_shape_invariance();
    check_merkle_insert_verification();
    for n in [1_000usize, 100_000, 1_000_000] {
        bench_size(n);
    }
}
