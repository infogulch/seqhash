//! One-shot, streaming, and element-level associative hashing for fp256 (PSL(2, F_p)).

use super::field::Fp256;
use super::mat::Mat256;
use super::table::{matrices_from_bytes, ELEMENT_CONTEXT, EMBEDDED_TABLE};
use std::sync::OnceLock;

/// Digest = 128-byte canonical PSL(2, F_p) matrix (`a || b || c || d`, LE).
pub type Digest = [u8; 128];

fn table() -> &'static [Mat256; 256] {
    static T: OnceLock<[Mat256; 256]> = OnceLock::new();
    T.get_or_init(|| matrices_from_bytes(EMBEDDED_TABLE))
}

/// Map an arbitrary element byte slice directly to a uniform SL(2, F_p) matrix
/// via BLAKE3 `derive_key` and the 3-multiplication shear-triple bijection.
///
/// Takes 1 BLAKE3 hash + 3 field multiplications (zero inversions). Ideal for
/// ordered lists, indexed trees, DB rows, and replica sync where element-level
/// associativity is desired instead of per-byte matrix multiplication.
pub fn element_matrix(element: &[u8]) -> Mat256 {
    let mut hasher = blake3::Hasher::new_derive_key(ELEMENT_CONTEXT);
    hasher.update(element);
    let mut reader = hasher.finalize_xof();
    let mut buf = [0u8; 96];
    loop {
        reader.fill(&mut buf);
        let Ok(x) = Fp256::from_le_bytes(buf[0..32].try_into().unwrap()) else {
            continue;
        };
        let Ok(y) = Fp256::from_le_bytes(buf[32..64].try_into().unwrap()) else {
            continue;
        };
        if y.is_zero() {
            continue;
        }
        let Ok(z) = Fp256::from_le_bytes(buf[64..96].try_into().unwrap()) else {
            continue;
        };
        return Mat256::from_shear_triple(x, y, z).canonical();
    }
}

/// One-shot element digest: `element_matrix(element).to_bytes()`.
pub fn hash_element(element: &[u8]) -> Digest {
    element_matrix(element).to_bytes()
}

/// Associative hash of an ordered list of elements using direct element-to-SL(2) mapping.
///
/// `hash_list(&[a, b, c]) == combine(&hash_list(&[a]), &hash_list(&[b, c]))`.
pub fn hash_list(elements: &[&[u8]]) -> Digest {
    let mut acc = Mat256::IDENTITY;
    for e in elements {
        acc = acc.mul(element_matrix(e));
    }
    acc.to_bytes()
}

/// Streaming hasher into PSL(2, F_p). Supports both right- and left-extension,
/// at byte granularity (`update`/`prepend`) or element granularity (`update_element`/`prepend_element`).
///
/// Do not mix byte-level and element-level calls in the same protocol domain.
#[derive(Clone, Debug)]
pub struct Hasher {
    acc: Mat256,
}

impl Default for Hasher {
    fn default() -> Self {
        Self::new()
    }
}

impl Hasher {
    pub fn new() -> Self {
        Self {
            acc: Mat256::IDENTITY,
        }
    }

    pub fn from_matrix(m: Mat256) -> Self {
        debug_assert_eq!(m.det(), Fp256::ONE, "Mat256 must lie in SL(2, F_p)");
        Self { acc: m }
    }

    /// Extend on the right at byte granularity: `H(old || data) = H(old) · H(data)`.
    pub fn update(&mut self, data: &[u8]) {
        let t = table();
        let mut a = self.acc;
        for &b in data {
            a = a.mul(t[b as usize]);
        }
        self.acc = a;
    }

    /// Extend on the left at byte granularity: `H(data || old) = H(data) · H(old)`.
    pub fn prepend(&mut self, data: &[u8]) {
        if data.is_empty() {
            return;
        }
        let mut prefix = Self::new();
        prefix.update(data);
        self.acc = prefix.acc.mul(self.acc);
    }

    /// Extend on the right with one whole element (BLAKE3 → SL(2) shear triple).
    pub fn update_element(&mut self, element: &[u8]) {
        self.acc = self.acc.mul(element_matrix(element));
    }

    /// Extend on the left with one whole element (BLAKE3 → SL(2) shear triple).
    pub fn prepend_element(&mut self, element: &[u8]) {
        self.acc = element_matrix(element).mul(self.acc);
    }

    /// Multiply another hasher's state on the right: `self = self · other`.
    pub fn combine_right(&mut self, other: &Self) {
        self.acc = self.acc.mul(other.acc);
    }

    /// Multiply another hasher's state on the left: `self = other · self`.
    pub fn combine_left(&mut self, other: &Self) {
        self.acc = other.acc.mul(self.acc);
    }

    pub fn as_matrix(&self) -> Mat256 {
        self.acc.canonical()
    }

    pub fn finalize(self) -> Digest {
        self.acc.to_bytes()
    }

    pub fn finalize_matrix(self) -> Mat256 {
        self.acc.canonical()
    }
}

/// One-shot byte-level hash of `data`.
pub fn hash(data: &[u8]) -> Digest {
    let mut h = Hasher::new();
    h.update(data);
    h.finalize()
}

/// Validated associative combine: rejects non-canonical, `>= p`, or `det != 1` digests.
///
/// For hot internal tree nodes, prefer `Mat256::mul` directly to skip redundant validation.
pub fn try_combine(left: &Digest, right: &Digest) -> Result<Digest, &'static str> {
    let l = Mat256::from_bytes(left)?;
    let r = Mat256::from_bytes(right)?;
    Ok(l.mul(r).to_bytes())
}

/// Associative combine. Panics if either digest is malformed; use [`try_combine`] on untrusted inputs.
pub fn combine(left: &Digest, right: &Digest) -> Digest {
    try_combine(left, right).expect("invalid fp256 digest")
}

/// Empty-input digest (= canonical identity).
pub fn empty_digest() -> Digest {
    Mat256::IDENTITY.to_bytes()
}

/// Raw embedded table bytes (32768).
pub fn table_bytes() -> &'static [u8; 32768] {
    EMBEDDED_TABLE
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn element_matrix_and_as_matrix_are_canonical() {
        for i in 0u32..64 {
            let input = i.to_le_bytes();
            let m = element_matrix(&input);
            assert!(m.is_canonical_sign());
            assert_eq!(m.det(), Fp256::ONE);
            let parsed = Mat256::from_bytes(&hash_element(&input)).unwrap();
            assert_eq!(m, parsed);
            assert_eq!(
                (m.a, m.b, m.c, m.d),
                (parsed.a, parsed.b, parsed.c, parsed.d)
            );

            let mut h = Hasher::new();
            h.update_element(&input);
            h.update(&input);
            let a = h.as_matrix();
            let f = h.finalize_matrix();
            assert!(a.is_canonical_sign());
            assert_eq!(a, f);
            assert_eq!((a.a, a.b, a.c, a.d), (f.a, f.b, f.c, f.d));
        }
    }
}
