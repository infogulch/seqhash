//! One-shot and incremental hashing for gf2e64.

use super::mat::Mat64;
use super::table::{matrices_from_bytes, EMBEDDED_TABLE};
use crate::pclmul;
use std::sync::OnceLock;

/// Digest = 32-byte serialized GL(2) matrix.
pub type Digest = [u8; 32];

fn limb_table() -> &'static [[u64; 4]; 256] {
    static T: OnceLock<[[u64; 4]; 256]> = OnceLock::new();
    T.get_or_init(|| {
        let mats = matrices_from_bytes(EMBEDDED_TABLE);
        let mut out = [[0u64; 4]; 256];
        for i in 0..256 {
            out[i] = mats[i].limbs();
        }
        out
    })
}

/// Streaming hasher. Associative: `hash(x||y) = combine(hash(x), hash(y))`.
#[derive(Clone, Debug)]
pub struct Hasher {
    acc: [u64; 4],
}

impl Default for Hasher {
    fn default() -> Self {
        Self::new()
    }
}

impl Hasher {
    /// New hasher starting at the identity, using the embedded gf2e64-v1 table.
    pub fn new() -> Self {
        Self { acc: [1, 0, 0, 1] }
    }

    /// Initialize a hasher from an existing matrix state.
    pub fn from_matrix(m: Mat64) -> Self {
        Self { acc: m.limbs() }
    }

    /// Extend on the right: `H(old || data) = H(old) · H(data)`.
    #[inline]
    pub fn update(&mut self, data: &[u8]) {
        pclmul::gf64_absorb(&mut self.acc, limb_table(), data);
    }

    /// Extend on the left: `H(data || old) = H(data) · H(old)`.
    #[inline]
    pub fn prepend(&mut self, data: &[u8]) {
        if data.is_empty() {
            return;
        }
        let prefix = pclmul::gf64_hash_bytes(limb_table(), data);
        self.acc = pclmul::gf64_mat_mul(&prefix, &self.acc);
    }

    /// Multiply another hasher's state on the right: `self = self · other`.
    #[inline]
    pub fn combine_right(&mut self, other: &Self) {
        self.acc = pclmul::gf64_mat_mul(&self.acc, &other.acc);
    }

    /// Multiply another hasher's state on the left: `self = other · self`.
    #[inline]
    pub fn combine_left(&mut self, other: &Self) {
        self.acc = pclmul::gf64_mat_mul(&other.acc, &self.acc);
    }

    /// Inspect current state as a matrix without consuming the hasher.
    pub fn as_matrix(&self) -> Mat64 {
        Mat64::from_limbs(self.acc)
    }

    /// Finish and return the 32-byte digest.
    pub fn finalize(self) -> Digest {
        Mat64::from_limbs(self.acc).to_bytes()
    }

    /// Finish as a matrix.
    pub fn finalize_matrix(self) -> Mat64 {
        Mat64::from_limbs(self.acc)
    }
}

/// One-shot hash of `data`.
#[inline]
pub fn hash(data: &[u8]) -> Digest {
    Mat64::from_limbs(pclmul::gf64_hash_bytes(limb_table(), data)).to_bytes()
}

/// Multiply two digests (matrix product). This is the associative combine.
///
/// For untrusted wire digests, prefer [`try_combine`] to reject singular (`det == 0`) matrices.
#[inline]
pub fn combine(left: &Digest, right: &Digest) -> Digest {
    Mat64::from_bytes(left)
        .mul(Mat64::from_bytes(right))
        .to_bytes()
}

/// Validated associative combine: rejects singular (`det == 0`) inputs without panicking.
#[inline]
pub fn try_combine(left: &Digest, right: &Digest) -> Result<Digest, &'static str> {
    let l = Mat64::try_from_bytes(left)?;
    let r = Mat64::try_from_bytes(right)?;
    Ok(l.mul(r).to_bytes())
}

/// Empty-input digest (= identity).
pub fn empty_digest() -> Digest {
    Mat64::IDENTITY.to_bytes()
}

/// Raw embedded table bytes (8192).
pub fn table_bytes() -> &'static [u8; 8192] {
    EMBEDDED_TABLE
}
