//! 2×2 matrices over GF(2^127), typically in SL(2).

use super::field::F127;
use crate::pclmul;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mat127 {
    pub a: F127,
    pub b: F127,
    pub c: F127,
    pub d: F127,
}

impl Mat127 {
    pub const IDENTITY: Self = Self {
        a: F127::ONE,
        b: F127::ZERO,
        c: F127::ZERO,
        d: F127::ONE,
    };

    #[inline(always)]
    pub fn from_limbs(w: [[u64; 2]; 4]) -> Self {
        Self {
            a: F127::from_limbs(w[0]),
            b: F127::from_limbs(w[1]),
            c: F127::from_limbs(w[2]),
            d: F127::from_limbs(w[3]),
        }
    }

    #[inline(always)]
    pub fn limbs(self) -> [[u64; 2]; 4] {
        [
            self.a.limbs(),
            self.b.limbs(),
            self.c.limbs(),
            self.d.limbs(),
        ]
    }

    #[inline(always)]
    pub fn mul(self, other: Self) -> Self {
        Self::from_limbs(pclmul::gf127_mat_mul(&self.limbs(), &other.limbs()))
    }

    pub fn det(self) -> F127 {
        self.a.mul(self.d).add(self.b.mul(self.c))
    }

    /// Matrix inverse in SL(2, GF(2^127)): `[[d, b], [c, a]]` (char 2, det = 1).
    ///
    /// Caller must ensure `self.det() == 1` (true for all hash outputs and validated `Mat127`).
    #[inline(always)]
    pub fn inv_sl2(self) -> Self {
        debug_assert_eq!(self.det(), F127::ONE);
        Self {
            a: self.d,
            b: self.b,
            c: self.c,
            d: self.a,
        }
    }

    pub fn is_identity(self) -> bool {
        self == Self::IDENTITY
    }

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

    /// Scale into SL(2): M ↦ s^{-1} M with s = √(det M).
    pub fn to_sl2(self) -> Self {
        let s = self.det().sqrt();
        let inv = s.inv();
        Self {
            a: inv.mul(self.a),
            b: inv.mul(self.b),
            c: inv.mul(self.c),
            d: inv.mul(self.d),
        }
    }

    pub fn pow_u128(self, mut e: u128) -> Self {
        let mut acc = Self::IDENTITY;
        let mut base = self;
        while e != 0 {
            if e & 1 != 0 {
                acc = acc.mul(base);
            }
            base = base.mul(base);
            e >>= 1;
        }
        acc
    }

    pub fn to_bytes(self) -> [u8; 64] {
        let mut out = [0u8; 64];
        out[0..16].copy_from_slice(&self.a.to_le_bytes());
        out[16..32].copy_from_slice(&self.b.to_le_bytes());
        out[32..48].copy_from_slice(&self.c.to_le_bytes());
        out[48..64].copy_from_slice(&self.d.to_le_bytes());
        out
    }

    pub fn from_bytes(b: &[u8; 64]) -> Result<Self, &'static str> {
        for chunk in b.chunks(16) {
            if chunk[15] & 0x80 != 0 {
                return Err("field element >= 2^127");
            }
        }
        let m = Self::from_xof_block(b);
        if m.det() != F127::ONE {
            return Err("det != 1");
        }
        Ok(m)
    }

    /// Parse a 64-byte digest without checking `det == 1` (for trusted internal tree nodes).
    /// Still masks bit 127. For untrusted inputs use [`Self::from_bytes`].
    #[inline(always)]
    pub fn from_bytes_unchecked(b: &[u8; 64]) -> Self {
        Self::from_xof_block(b)
    }

    /// Parse a raw XOF block with bit-127 cleared (table generation).
    pub fn from_xof_block(block: &[u8; 64]) -> Self {
        Self {
            a: F127::from_le_bytes(block[0..16].try_into().unwrap()),
            b: F127::from_le_bytes(block[16..32].try_into().unwrap()),
            c: F127::from_le_bytes(block[32..48].try_into().unwrap()),
            d: F127::from_le_bytes(block[48..64].try_into().unwrap()),
        }
    }
}
