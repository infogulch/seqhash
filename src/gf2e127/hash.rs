//! One-shot and incremental hashing for gf2e127.

use super::mat::Mat127;
use super::table::{matrices_from_bytes, EMBEDDED_TABLE};
use std::sync::OnceLock;

pub type Digest = [u8; 64];

fn table() -> &'static [Mat127; 256] {
    static T: OnceLock<[Mat127; 256]> = OnceLock::new();
    T.get_or_init(|| matrices_from_bytes(EMBEDDED_TABLE))
}

#[derive(Clone, Debug)]
pub struct Hasher {
    acc: Mat127,
}

impl Default for Hasher {
    fn default() -> Self {
        Self::new()
    }
}

impl Hasher {
    pub fn new() -> Self {
        Self {
            acc: Mat127::IDENTITY,
        }
    }

    #[inline]
    pub fn update(&mut self, data: &[u8]) {
        let t = table();
        for &b in data {
            self.acc = self.acc.mul(t[b as usize]);
        }
    }

    pub fn finalize(self) -> Digest {
        self.acc.to_bytes()
    }

    pub fn finalize_matrix(self) -> Mat127 {
        self.acc
    }
}

#[inline]
pub fn hash(data: &[u8]) -> Digest {
    let mut h = Hasher::new();
    h.update(data);
    h.finalize()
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
