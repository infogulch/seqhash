//! GF(2^127) = GF(2)[x] / (x^127 + x + 1).
//! Elements are u128 with bit 127 always clear (value < 2^127).

use crate::pclmul::clmul64;

pub const MASK127: u128 = (1u128 << 127) - 1;
/// Modulus as low bits: x^127 + x + 1 → the x^127 term is the reduction pivot.
pub const MOD_LO: u128 = 0b11; // x + 1

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct F127(pub u128);

impl F127 {
    pub const ZERO: Self = Self(0);
    pub const ONE: Self = Self(1);

    #[inline(always)]
    pub fn new(v: u128) -> Self {
        debug_assert!(v < (1u128 << 127));
        Self(v & MASK127)
    }

    #[inline(always)]
    pub fn add(self, other: Self) -> Self {
        Self(self.0 ^ other.0)
    }

    #[inline(always)]
    pub fn mul(self, other: Self) -> Self {
        Self(reduce254(mulu(self.0, other.0)))
    }

    #[inline(always)]
    pub fn square(self) -> Self {
        self.mul(self)
    }

    pub fn pow(mut self, mut e: u128) -> Self {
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
        // a^{2^{127}-2}
        self.pow((1u128 << 127) - 2)
    }

    /// Square root via Frobenius^{126}: a^{2^{126}}.
    pub fn sqrt(mut self) -> Self {
        for _ in 0..126 {
            self = self.square();
        }
        self
    }

    pub fn trace(self) -> u8 {
        let mut t = 0u128;
        let mut s = self.0;
        for _ in 0..127 {
            t ^= s;
            s = Self(s).square().0;
        }
        (t & 1) as u8
    }

    pub fn to_le_bytes(self) -> [u8; 16] {
        (self.0 & MASK127).to_le_bytes()
    }

    pub fn from_le_bytes(b: [u8; 16]) -> Self {
        Self(u128::from_le_bytes(b) & MASK127)
    }

    #[inline(always)]
    pub fn limbs(self) -> [u64; 2] {
        [self.0 as u64, (self.0 >> 64) as u64]
    }

    #[inline(always)]
    pub fn from_limbs(w: [u64; 2]) -> Self {
        Self((w[0] as u128) | ((w[1] as u128) << 64))
    }
}

/// Unreduced product as (lo128, hi126-ish) — we pack into [u64; 4] limbs 0..3.
#[derive(Clone, Copy)]
struct P254 {
    /// bits 0..127
    lo: u128,
    /// bits 128..252 stored in low bits of hi
    hi: u128,
}

#[inline(always)]
fn mulu(a: u128, b: u128) -> P254 {
    // Karatsuba with three 64×64 clmuls (same as fields.h f127_mulu).
    let a0 = a as u64;
    let a1 = (a >> 64) as u64;
    let b0 = b as u64;
    let b1 = (b >> 64) as u64;
    let l = clmul64(a0, b0); // 128-bit
    let h = clmul64(a1, b1);
    let m = clmul64(a0 ^ a1, b0 ^ b1) ^ l ^ h;
    // r.lo = l + (m << 64)  (xor)
    // r.hi = h + (m >> 64)
    let m_lo = m as u64;
    let m_hi = (m >> 64) as u64;
    let lo = l ^ ((m_lo as u128) << 64);
    let hi = h ^ (m_hi as u128);
    P254 { lo, hi }
}

#[inline(always)]
fn p254_xor(a: P254, b: P254) -> P254 {
    P254 {
        lo: a.lo ^ b.lo,
        hi: a.hi ^ b.hi,
    }
}

/// Reduce P (deg ≤ 252) mod x^127+x+1. Matches fields.h f127_red.
#[inline(always)]
fn reduce254(p: P254) -> u128 {
    let p0 = p.lo as u64;
    let p1 = (p.lo >> 64) as u64;
    let p2 = p.hi as u64;
    let p3 = (p.hi >> 64) as u64;
    // H = P >> 127
    let h0 = (p1 >> 63) | (p2 << 1);
    let h1 = (p2 >> 63) | (p3 << 1);
    let r0 = p0 ^ h0 ^ (h0 << 1);
    let r1 = (p1 & 0x7fff_ffff_ffff_ffff) ^ h1 ^ (h1 << 1) ^ (h0 >> 63);
    (r0 as u128) | ((r1 as u128) << 64)
}

/// Lazy matmul helper: reduce(mulu(a,b) xor mulu(c,d)).
#[inline(always)]
pub fn mul_xor_reduce(a: u128, b: u128, c: u128, d: u128) -> u128 {
    reduce254(p254_xor(mulu(a, b), mulu(c, d)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    fn mul_soft(mut a: u128, mut b: u128) -> u128 {
        a &= MASK127;
        b &= MASK127;
        let mut r = 0u128;
        while b != 0 {
            if b & 1 != 0 {
                r ^= a;
            }
            b >>= 1;
            a <<= 1;
            if a >> 127 != 0 {
                a ^= (1u128 << 127) | MOD_LO;
            }
        }
        r & MASK127
    }

    #[test]
    fn mul_matches_soft() {
        let mut rng = StdRng::seed_from_u64(127);
        for _ in 0..2000 {
            let a = rng.gen::<u128>() & MASK127;
            let b = rng.gen::<u128>() & MASK127;
            assert_eq!(F127(a).mul(F127(b)).0, mul_soft(a, b));
        }
    }

    #[test]
    fn inv_roundtrip() {
        let a = F127::new(0x1234_5678_9abc_def0_0fed_cba9_8765_4321 & MASK127);
        assert_eq!(a.mul(a.inv()), F127::ONE);
    }
}
