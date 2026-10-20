//! Table derivation for gf2e64-v1.0 (frozen).

use super::mat::Mat64;
use blake3::Hasher;
use sha2::{Digest, Sha256};

/// Exact context string from the gf2e64-v1.0 specification. Do not change.
pub const CONTEXT: &str = "Associative sequence hash 2x2 v1";

/// SHA-256 of the 8192-byte matrix table (no index trailer).
pub const TABLE_SHA256: &str = "7052627543a57d27594220ff20b031db8d4a550831dd688fd4356453c8d6fcd2";

/// Embedded published table (256 × 32 bytes).
pub static EMBEDDED_TABLE: &[u8; 8192] = include_bytes!("../../tables/gf2e64_v1.bin");

/// Accepted XOF block indexes (256 bytes), published in the spec.
pub static EMBEDDED_INDICES: &[u8; 256] = include_bytes!("../../tables/gf2e64_v1.idx");

/// Derive one generator for byte `b` (spec §3). Returns (matrix, accept_index).
pub fn derive_entry(b: u8) -> (Mat64, u8) {
    let mut hasher = Hasher::new_derive_key(CONTEXT);
    hasher.update(&[b]);
    let mut reader = hasher.finalize_xof();
    let mut block = [0u8; 32];
    for i in 0..=255u8 {
        reader.fill(&mut block);
        let m = Mat64::from_bytes(&block);
        if m.charpoly_irreducible() {
            debug_assert_ne!(m.det().0, 0);
            return (m, i);
        }
    }
    panic!("no acceptable block for byte {b}");
}

/// Regenerate the full 8192-byte table from the specification.
pub fn generate_table() -> ([u8; 8192], [u8; 256]) {
    let mut bytes = [0u8; 8192];
    let mut idx = [0u8; 256];
    for b in 0..=255u8 {
        let (m, i) = derive_entry(b);
        bytes[b as usize * 32..(b as usize + 1) * 32].copy_from_slice(&m.to_bytes());
        idx[b as usize] = i;
    }
    (bytes, idx)
}

/// Load matrices from a 8192-byte buffer.
pub fn matrices_from_bytes(bytes: &[u8; 8192]) -> [Mat64; 256] {
    let mut t = [Mat64::IDENTITY; 256];
    for i in 0..256 {
        let mut b = [0u8; 32];
        b.copy_from_slice(&bytes[i * 32..(i + 1) * 32]);
        t[i] = Mat64::from_bytes(&b);
    }
    t
}

pub fn embedded_matrices() -> [Mat64; 256] {
    matrices_from_bytes(EMBEDDED_TABLE)
}

pub fn table_sha256(bytes: &[u8]) -> String {
    let mut h = Sha256::new();
    h.update(bytes);
    hex::encode(h.finalize())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regeneration_matches_embedded() {
        let (gen, idx) = generate_table();
        assert_eq!(&gen, EMBEDDED_TABLE.as_ref());
        assert_eq!(&idx, EMBEDDED_INDICES.as_ref());
        assert_eq!(table_sha256(&gen), TABLE_SHA256);
    }
}
