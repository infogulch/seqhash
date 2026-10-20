//! 2×2 matrices over GF(2^64).

use super::field::F64;
use crate::pclmul;

/// Row-major [[a,b],[c,d]].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mat64 {
    pub a: F64,
    pub b: F64,
    pub c: F64,
    pub d: F64,
}

impl Mat64 {
    pub const IDENTITY: Self = Self {
        a: F64::ONE,
        b: F64::ZERO,
        c: F64::ZERO,
        d: F64::ONE,
    };

    #[inline(always)]
    pub fn from_limbs(w: [u64; 4]) -> Self {
        Self {
            a: F64(w[0]),
            b: F64(w[1]),
            c: F64(w[2]),
            d: F64(w[3]),
        }
    }

    #[inline(always)]
    pub fn limbs(self) -> [u64; 4] {
        [self.a.0, self.b.0, self.c.0, self.d.0]
    }

    /// Matrix product via the pclmul lazy-reduction kernel.
    #[inline(always)]
    pub fn mul(self, other: Self) -> Self {
        Self::from_limbs(pclmul::gf64_mat_mul(&self.limbs(), &other.limbs()))
    }

    pub fn det(self) -> F64 {
        self.a.mul(self.d).add(self.b.mul(self.c))
    }

    pub fn is_identity(self) -> bool {
        self == Self::IDENTITY
    }

    pub fn is_scalar(self) -> bool {
        self.b.0 == 0 && self.c.0 == 0 && self.a.0 == self.d.0
    }

    /// Characteristic polynomial irreducible over F_{2^{64}}?
    pub fn charpoly_irreducible(self) -> bool {
        let t = self.a.add(self.d);
        if t.0 == 0 {
            return false;
        }
        let n = self.det();
        let ti = t.inv();
        let z = n.mul(ti.mul(ti));
        z.trace() == 1
    }

    pub fn to_bytes(self) -> [u8; 32] {
        let mut out = [0u8; 32];
        out[0..8].copy_from_slice(&self.a.to_le_bytes());
        out[8..16].copy_from_slice(&self.b.to_le_bytes());
        out[16..24].copy_from_slice(&self.c.to_le_bytes());
        out[24..32].copy_from_slice(&self.d.to_le_bytes());
        out
    }

    pub fn from_bytes(b: &[u8; 32]) -> Self {
        Self {
            a: F64::from_le_bytes(b[0..8].try_into().unwrap()),
            b: F64::from_le_bytes(b[8..16].try_into().unwrap()),
            c: F64::from_le_bytes(b[16..24].try_into().unwrap()),
            d: F64::from_le_bytes(b[24..32].try_into().unwrap()),
        }
    }

    pub fn from_block32(block: &[u8]) -> Self {
        assert!(block.len() >= 32);
        let mut arr = [0u8; 32];
        arr.copy_from_slice(&block[..32]);
        Self::from_bytes(&arr)
    }
}
