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

    #[inline]
    pub fn update(&mut self, data: &[u8]) {
        pclmul::gf127_absorb(&mut self.acc, limb_table(), data);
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

pub fn combine(left: &Digest, right: &Digest) -> Digest {
    let l = Mat127::from_bytes(left).expect("left digest");
    let r = Mat127::from_bytes(right).expect("right digest");
    l.mul(r).to_bytes()
}

pub fn empty_digest() -> Digest {
    Mat127::IDENTITY.to_bytes()
}

pub fn table_bytes() -> &'static [u8; 16384] {
    EMBEDDED_TABLE
}
