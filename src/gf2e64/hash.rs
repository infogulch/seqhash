//! One-shot and incremental hashing for gf2e64.

use super::mat::Mat64;
use super::table::{matrices_from_bytes, EMBEDDED_TABLE};
use std::sync::OnceLock;

/// Digest = 32-byte serialized GL(2) matrix.
pub type Digest = [u8; 32];

fn table() -> &'static [Mat64; 256] {
    static T: OnceLock<[Mat64; 256]> = OnceLock::new();
    T.get_or_init(|| matrices_from_bytes(EMBEDDED_TABLE))
}

/// Streaming hasher. Associative: `hash(x||y) = combine(hash(x), hash(y))`.
#[derive(Clone, Debug)]
pub struct Hasher {
    acc: Mat64,
}

impl Default for Hasher {
    fn default() -> Self {
        Self::new()
    }
}

impl Hasher {
    /// New hasher starting at the identity, using the embedded gf2e64-v1 table.
    pub fn new() -> Self {
        Self {
            acc: Mat64::IDENTITY,
        }
    }

    /// Absorb `data` into the running product.
    #[inline]
    pub fn update(&mut self, data: &[u8]) {
        let t = table();
        for &b in data {
            self.acc = self.acc.mul(t[b as usize]);
        }
    }

    /// Finish and return the 32-byte digest.
    pub fn finalize(self) -> Digest {
        self.acc.to_bytes()
    }

    /// Finish as a matrix.
    pub fn finalize_matrix(self) -> Mat64 {
        self.acc
    }
}

/// One-shot hash of `data`.
#[inline]
pub fn hash(data: &[u8]) -> Digest {
    let mut h = Hasher::new();
    h.update(data);
    h.finalize()
}

/// Multiply two digests (matrix product). This is the associative combine.
#[inline]
pub fn combine(left: &Digest, right: &Digest) -> Digest {
    Mat64::from_bytes(left)
        .mul(Mat64::from_bytes(right))
        .to_bytes()
}

/// Empty-input digest (= identity).
pub fn empty_digest() -> Digest {
    Mat64::IDENTITY.to_bytes()
}

/// Raw embedded table bytes (8192).
pub fn table_bytes() -> &'static [u8; 8192] {
    EMBEDDED_TABLE
}
