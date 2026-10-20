//! GF(2^64) = GF(2)[x] / (x^64 + x^4 + x^3 + x + 1).

use crate::pclmul::clmul64;

/// Irreducible modulus x^64+x^4+x^3+x+1 as low 64 bits of the poly (x^64 implied).
pub const MOD_LO: u64 = 0b1_1011; // bits 0,1,3,4 → x^4+x^3+x+1

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct F64(pub u64);

impl F64 {
    pub const ZERO: Self = Self(0);
    pub const ONE: Self = Self(1);

    #[inline(always)]
    pub fn new(v: u64) -> Self {
        Self(v)
    }

    #[inline(always)]
    pub fn add(self, other: Self) -> Self {
        Self(self.0 ^ other.0)
    }

    #[inline(always)]
    pub fn mul(self, other: Self) -> Self {
        Self(reduce128(clmul64(self.0, other.0)))
    }

    /// Square (self-product).
    #[inline(always)]
    pub fn square(self) -> Self {
        self.mul(self)
    }

    pub fn pow(mut self, mut e: u64) -> Self {
        let mut r = Self::ONE;
        while e != 0 {
            if e & 1 != 0 {
                r = r.mul(self);
            }
            self = self.square();
            e >>= 1;
        }
        r
    }

    pub fn inv(self) -> Self {
        // a^{2^{64}-2}
        self.pow(u64::MAX - 1)
    }

    /// Absolute trace F_{2^{64}} → F_2.
    pub fn trace(self) -> u8 {
        let mut t = 0u64;
        let mut s = self.0;
        for _ in 0..64 {
            t ^= s;
            s = Self(s).square().0;
        }
        (t & 1) as u8
    }

    pub fn to_le_bytes(self) -> [u8; 8] {
        self.0.to_le_bytes()
    }

    pub fn from_le_bytes(b: [u8; 8]) -> Self {
        Self(u64::from_le_bytes(b))
    }
}

/// Reduce a degree-<128 polynomial modulo x^64+x^4+x^3+x+1.
#[inline(always)]
pub fn reduce128(p: u128) -> u64 {
    let lo = p as u64;
    let hi = (p >> 64) as u64;
    // Same folding as gf64.c
    let t = (hi >> 63) ^ (hi >> 61) ^ (hi >> 60);
    let mut out = lo ^ hi ^ (hi << 1) ^ (hi << 3) ^ (hi << 4);
    out ^= t ^ (t << 1) ^ (t << 3) ^ (t << 4);
    out
}

/// Lazy: xor two unreduced products then reduce once.
#[inline(always)]
pub fn mul_xor_reduce(a0: u64, b0: u64, a1: u64, b1: u64) -> u64 {
    reduce128(clmul64(a0, b0) ^ clmul64(a1, b1))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pclmul::clmul64_soft;

    #[test]
    fn mul_agrees_soft_clmul() {
        let a = 0x1234_5678_9abc_def0u64;
        let b = 0x0fed_cba9_8765_4321u64;
        let fast = reduce128(clmul64(a, b));
        let soft = reduce128(clmul64_soft(a, b));
        assert_eq!(fast, soft);
    }

    #[test]
    fn mul_identity_zero() {
        assert_eq!(F64::ONE.mul(F64::new(42)).0, 42);
        assert_eq!(F64::ZERO.mul(F64::new(42)).0, 0);
    }

    #[test]
    fn inv_roundtrip() {
        let a = F64::new(0xdead_beef_cafe_babe);
        assert_eq!(a.mul(a.inv()), F64::ONE);
    }
}
