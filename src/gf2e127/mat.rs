//! 2×2 matrices over GF(2^127), typically in SL(2).

use super::field::{mul_xor_reduce, F127};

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
    pub fn mul(self, other: Self) -> Self {
        Self {
            a: F127(mul_xor_reduce(self.a.0, other.a.0, self.b.0, other.c.0)),
            b: F127(mul_xor_reduce(self.a.0, other.b.0, self.b.0, other.d.0)),
            c: F127(mul_xor_reduce(self.c.0, other.a.0, self.d.0, other.c.0)),
            d: F127(mul_xor_reduce(self.c.0, other.b.0, self.d.0, other.d.0)),
        }
    }

    pub fn det(self) -> F127 {
        self.a.mul(self.d).add(self.b.mul(self.c))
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
        let a = F127::from_le_bytes(b[0..16].try_into().unwrap());
        let bb = F127::from_le_bytes(b[16..32].try_into().unwrap());
        let c = F127::from_le_bytes(b[32..48].try_into().unwrap());
        let d = F127::from_le_bytes(b[48..64].try_into().unwrap());
        // Reject if any stored limb had bit 127 set before masking.
        for chunk in b.chunks(16) {
            if chunk[15] & 0x80 != 0 {
                return Err("field element >= 2^127");
            }
        }
        let m = Self { a, b: bb, c, d };
        if m.det() != F127::ONE {
            return Err("det != 1");
        }
        Ok(m)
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
