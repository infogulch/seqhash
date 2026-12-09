//! Table derivation for fp256-v0.1-draft (not frozen).

use super::mat::Mat256;
use blake3::Hasher;
use sha2::{Digest, Sha256};

/// Draft context string for the 256-byte generator table.
pub const CONTEXT: &str = "Associative sequence hash fp256 draft-1";

/// Draft context string for direct element-to-SL(2) hashing (`hash_element`).
pub const ELEMENT_CONTEXT: &str = "Associative sequence hash fp256 element draft-1";

/// SHA-256 of the 32768-byte matrix table for draft-1.
pub const TABLE_SHA256: &str = "4fc72e0a138421c29aa40fa4399f4766f085f6ea7beb1b9c62d5b0bbf56777e1";

/// Embedded published table (256 × 128 bytes).
pub static EMBEDDED_TABLE: &[u8; 32768] = include_bytes!("../../tables/fp256_draft1.bin");

/// Accepted XOF block indexes (256 bytes).
pub static EMBEDDED_INDICES: &[u8; 256] = include_bytes!("../../tables/fp256_draft1.idx");

/// Derive one PSL(2, F_p) generator for byte `b`.
///
/// Rejects blocks with any limb >= p, non-QR determinant, reducible charpoly over F_p,
/// or small projective order dividing 6 (guaranteeing `ord_{PSL2}(M) >= (p+1)/12 ≈ 2^252.4`).
pub fn derive_entry(b: u8) -> (Mat256, u8) {
    let mut hasher = Hasher::new_derive_key(CONTEXT);
    hasher.update(&[b]);
    let mut reader = hasher.finalize_xof();
    let mut block = [0u8; 128];
    for i in 0..=255u8 {
        reader.fill(&mut block);
        let Ok(raw) = Mat256::from_raw_block(&block) else {
            continue;
        };
        let Some(sl) = raw.try_to_sl2() else {
            continue;
        };
        if !sl.sl2_charpoly_irreducible() {
            continue;
        }
        // In PSL(2, F_p), nonsplit orders divide (p+1)/2 = 6 * q2 (q2 = (p+1)/12 prime).
        // Rejecting M^6 == ±I guarantees projective order >= q2 ≈ 2^252.4.
        if sl.pow_u64(6).is_psl_identity() {
            continue;
        }
        let canon = sl.canonical();
        debug_assert_eq!(canon.det(), super::field::Fp256::ONE);
        return (canon, i);
    }
    panic!("no acceptable block for byte {b}");
}

pub fn generate_table() -> ([u8; 32768], [u8; 256]) {
    let mut bytes = [0u8; 32768];
    let mut idx = [0u8; 256];
    for b in 0..=255u8 {
        let (m, i) = derive_entry(b);
        bytes[b as usize * 128..(b as usize + 1) * 128].copy_from_slice(&m.to_bytes());
        idx[b as usize] = i;
    }
    (bytes, idx)
}

pub fn matrices_from_bytes(bytes: &[u8; 32768]) -> [Mat256; 256] {
    let mut t = [Mat256::IDENTITY; 256];
    for i in 0..256 {
        let mut b = [0u8; 128];
        b.copy_from_slice(&bytes[i * 128..(i + 1) * 128]);
        t[i] = Mat256::from_raw_block(&b).expect("embedded fp256 table entry");
        debug_assert_eq!(t[i].det(), super::field::Fp256::ONE);
    }
    t
}

pub fn embedded_matrices() -> [Mat256; 256] {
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
