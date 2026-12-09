//! One-shot and incremental hashing for gf2e127.

use super::mat::Mat127;
use super::table::{matrices_from_bytes, EMBEDDED_TABLE};
use crate::pclmul;
use std::sync::OnceLock;

pub type Digest = [u8; 64];

fn limb_table() -> &'static [[[u64; 2]; 4]; 256] {
    static T: OnceLock<[[[u64; 2]; 4]; 256]> = OnceLock::new();
    T.get_or_init(|| {
        let mats = matrices_from_bytes(EMBEDDED_TABLE);
        let mut out = [[[0u64; 2]; 4]; 256];
        for i in 0..256 {
            out[i] = mats[i].limbs();
        }
        out
    })
}

#[derive(Clone, Debug)]
pub struct Hasher {
    acc: [[u64; 2]; 4],
}

impl Default for Hasher {
    fn default() -> Self {
        Self::new()
    }
}

impl Hasher {
    pub fn new() -> Self {
        Self {
            acc: [[1, 0], [0, 0], [0, 0], [1, 0]],
        }
    }

    /// Initialize a hasher from a validated SL(2) matrix state.
    pub fn from_matrix(m: Mat127) -> Self {
        Self { acc: m.limbs() }
    }

    /// Extend on the right: `H(old || data) = H(old) · H(data)`.
    #[inline]
    pub fn update(&mut self, data: &[u8]) {
        pclmul::gf127_absorb(&mut self.acc, limb_table(), data);
    }

    /// Extend on the left: `H(data || old) = H(data) · H(old)`.
    #[inline]
    pub fn prepend(&mut self, data: &[u8]) {
        if data.is_empty() {
            return;
        }
        let prefix = pclmul::gf127_hash_bytes(limb_table(), data);
        self.acc = pclmul::gf127_mat_mul(&prefix, &self.acc);
    }

    /// Multiply another hasher's state on the right: `self = self · other`.
    #[inline]
    pub fn combine_right(&mut self, other: &Self) {
        self.acc = pclmul::gf127_mat_mul(&self.acc, &other.acc);
    }

    /// Multiply another hasher's state on the left: `self = other · self`.
    #[inline]
    pub fn combine_left(&mut self, other: &Self) {
        self.acc = pclmul::gf127_mat_mul(&other.acc, &self.acc);
    }

    /// Inspect current state as a matrix without consuming the hasher.
    pub fn as_matrix(&self) -> Mat127 {
        Mat127::from_limbs(self.acc)
    }

    pub fn finalize(self) -> Digest {
        Mat127::from_limbs(self.acc).to_bytes()
    }

    pub fn finalize_matrix(self) -> Mat127 {
        Mat127::from_limbs(self.acc)
    }
}

#[inline]
pub fn hash(data: &[u8]) -> Digest {
    Mat127::from_limbs(pclmul::gf127_hash_bytes(limb_table(), data)).to_bytes()
}

/// Validated associative combine: rejects bit-127-set or `det != 1` digests without panicking.
///
/// For hot internal tree nodes that already hold validated states, prefer `Mat127::mul`
/// (avoids two redundant determinant checks per node combine).
pub fn try_combine(left: &Digest, right: &Digest) -> Result<Digest, &'static str> {
    let l = Mat127::from_bytes(left)?;
    let r = Mat127::from_bytes(right)?;
    Ok(l.mul(r).to_bytes())
}

/// Associative combine. Panics if either digest is malformed; use [`try_combine`] on untrusted inputs.
pub fn combine(left: &Digest, right: &Digest) -> Digest {
    try_combine(left, right).expect("invalid gf2e127 digest")
}

pub fn empty_digest() -> Digest {
    Mat127::IDENTITY.to_bytes()
}

pub fn table_bytes() -> &'static [u8; 16384] {
    EMBEDDED_TABLE
}
