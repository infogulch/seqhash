//! Table derivation for gf2e127-v0.1-draft (not frozen).

use super::mat::Mat127;
use blake3::Hasher;
use sha2::{Digest, Sha256};

/// Draft context string. Changes until the construction is stabilized.
pub const CONTEXT: &str = "Associative sequence hash gf2e127 draft-1";

/// SHA-256 of the 16384-byte matrix table for draft-1.
pub const TABLE_SHA256: &str = "e47a5c9791288e276247c7422f21dae1960f91b64e4e502c899ad419b0ac6597";

pub static EMBEDDED_TABLE: &[u8; 16384] = include_bytes!("../../tables/gf2e127_draft1.bin");
pub static EMBEDDED_INDICES: &[u8; 256] = include_bytes!("../../tables/gf2e127_draft1.idx");

/// Derive one SL(2) generator for byte `b`. Rejects reducible charpoly and order-3.
pub fn derive_entry(b: u8) -> (Mat127, u8) {
    let mut hasher = Hasher::new_derive_key(CONTEXT);
    hasher.update(&[b]);
    let mut reader = hasher.finalize_xof();
    let mut block = [0u8; 64];
    for i in 0..=255u8 {
        reader.fill(&mut block);
        let m = Mat127::from_xof_block(&block);
        if !m.charpoly_irreducible() {
            continue;
        }
        let sl = m.to_sl2();
        // Reject order-3 generators (trace-normalized root of x^2+x+1).
        if sl.pow_u128(3).is_identity() {
            continue;
        }
        debug_assert_eq!(sl.det(), super::field::F127::ONE);
        return (sl, i);
    }
    panic!("no acceptable block for byte {b}");
}

pub fn generate_table() -> ([u8; 16384], [u8; 256]) {
    let mut bytes = [0u8; 16384];
    let mut idx = [0u8; 256];
    for b in 0..=255u8 {
        let (m, i) = derive_entry(b);
        bytes[b as usize * 64..(b as usize + 1) * 64].copy_from_slice(&m.to_bytes());
        idx[b as usize] = i;
    }
    (bytes, idx)
}

pub fn matrices_from_bytes(bytes: &[u8; 16384]) -> [Mat127; 256] {
    let mut t = [Mat127::IDENTITY; 256];
    for i in 0..256 {
        let mut b = [0u8; 64];
        b.copy_from_slice(&bytes[i * 64..(i + 1) * 64]);
        t[i] = Mat127::from_xof_block(&b); // already SL2, bit127 clear
        debug_assert_eq!(t[i].det(), super::field::F127::ONE);
    }
    t
}

pub fn embedded_matrices() -> [Mat127; 256] {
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
        assert_eq!(&gen[..], &EMBEDDED_TABLE[..]);
        assert_eq!(&idx[..], &EMBEDDED_INDICES[..]);
        assert_eq!(table_sha256(&gen), TABLE_SHA256);
    }
}
