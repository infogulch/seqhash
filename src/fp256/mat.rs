//! 2×2 matrices in SL(2, F_p) with canonical PSL(2, F_p) = SL(2, F_p)/{±I} serialization.

use super::field::Fp256;

/// Row-major `[[a, b], [c, d]]` over F_p (`p = 2^256 - 607613`).
///
/// Internal arithmetic operates in SL(2, F_p); [`Self::canonical`] and [`Self::to_bytes`]
/// project onto the simple group PSL(2, F_p) = SL(2, F_p)/{±I}.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mat256 {
    pub a: Fp256,
    pub b: Fp256,
    pub c: Fp256,
    pub d: Fp256,
}

impl Mat256 {
    pub const IDENTITY: Self = Self {
        a: Fp256::ONE,
        b: Fp256::ZERO,
        c: Fp256::ZERO,
        d: Fp256::ONE,
    };

    /// Construct a strictly uniform SL(2, F_p) matrix from `(x, y, z)` with `y != 0`:
    /// `[[1, x], [0, 1]] · [[1, 0], [y, 1]] · [[1, z], [0, 1]]`
    /// `= [[1 + xy, x + z + xyz], [y, 1 + yz]]`.
    ///
    /// Determinant is identically 1; takes 3 field multiplications and zero inversions.
    #[inline]
    pub fn from_shear_triple(x: Fp256, y: Fp256, z: Fp256) -> Self {
        let xy = x.mul(y);
        let yz = y.mul(z);
        let xyz = xy.mul(z);
        Self {
            a: Fp256::ONE.add(xy),
            b: x.add(z).add(xyz),
            c: y,
            d: Fp256::ONE.add(yz),
        }
    }

    /// Matrix multiplication in SL(2, F_p) using lazy 512-bit accumulation (4 reductions total).
    #[inline]
    pub fn mul(self, other: Self) -> Self {
        Self {
            a: Fp256::mul_add_mul(self.a, other.a, self.b, other.c),
            b: Fp256::mul_add_mul(self.a, other.b, self.b, other.d),
            c: Fp256::mul_add_mul(self.c, other.a, self.d, other.c),
            d: Fp256::mul_add_mul(self.c, other.b, self.d, other.d),
        }
    }

    pub fn det(self) -> Fp256 {
        self.a.mul(self.d).sub(self.b.mul(self.c))
    }

    pub fn trace(self) -> Fp256 {
        self.a.add(self.d)
    }

    /// Inverse in SL(2, F_p): `[[d, -b], [-c, a]]` (zero multiplications).
    #[inline]
    pub fn inv_sl2(self) -> Self {
        debug_assert_eq!(self.det(), Fp256::ONE);
        Self {
            a: self.d,
            b: self.b.neg(),
            c: self.c.neg(),
            d: self.a,
        }
    }

    #[inline]
    pub fn neg(self) -> Self {
        Self {
            a: self.a.neg(),
            b: self.b.neg(),
            c: self.c.neg(),
            d: self.d.neg(),
        }
    }

    /// True if the first nonzero entry in row-major order `(a, b, c, d)` lies in `1..=(p-1)/2`.
    #[inline]
    pub fn is_canonical_sign(self) -> bool {
        for e in [self.a, self.b, self.c, self.d] {
            if !e.is_zero() {
                return !e.is_high();
            }
        }
        false
    }

    /// Canonical representative in PSL(2, F_p) = SL(2, F_p) / {±I}.
    #[inline]
    pub fn canonical(self) -> Self {
        if self.is_canonical_sign() {
            self
        } else {
            self.neg()
        }
    }

    /// True if `self == ±I` (identity in PSL(2, F_p)).
    #[inline]
    pub fn is_psl_identity(self) -> bool {
        self.canonical() == Self::IDENTITY
    }

    /// Scale a GL(2, F_p) matrix with quadratic-residue determinant into SL(2, F_p).
    pub fn try_to_sl2(self) -> Option<Self> {
        let d = self.det();
        if d.is_zero() {
            return None;
        }
        let s = d.sqrt()?;
        let inv = s.inv();
        Some(Self {
            a: inv.mul(self.a),
            b: inv.mul(self.b),
            c: inv.mul(self.c),
            d: inv.mul(self.d),
        })
    }

    /// For `self` in SL(2, F_p), true iff `x^2 - tr(M) x + 1` is irreducible over F_p
    /// (discriminant `tr(M)^2 - 4` is a quadratic non-residue mod p).
    pub fn sl2_charpoly_irreducible(self) -> bool {
        let t = self.trace();
        let disc = t.square().sub(Fp256::FOUR);
        disc.legendre() == -1
    }

    pub fn pow_u64(self, mut e: u64) -> Self {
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

    /// Serialize canonical PSL(2, F_p) representative as 128 bytes (`a || b || c || d`, LE).
    pub fn to_bytes(self) -> [u8; 128] {
        let m = self.canonical();
        let mut out = [0u8; 128];
        out[0..32].copy_from_slice(&m.a.to_le_bytes());
        out[32..64].copy_from_slice(&m.b.to_le_bytes());
        out[64..96].copy_from_slice(&m.c.to_le_bytes());
        out[96..128].copy_from_slice(&m.d.to_le_bytes());
        out
    }

    /// Parse and strictly validate a 128-byte PSL(2, F_p) digest (`< p`, `det == 1`, canonical sign).
    pub fn from_bytes(b: &[u8; 128]) -> Result<Self, &'static str> {
        let m = Self::from_raw_block(b)?;
        if m.det() != Fp256::ONE {
            return Err("det != 1");
        }
        if !m.is_canonical_sign() {
            return Err("non-canonical PSL(2) sign");
        }
        Ok(m)
    }

    /// Parse four field elements `< p` without checking `det == 1` or canonical sign.
    pub fn from_raw_block(b: &[u8; 128]) -> Result<Self, &'static str> {
        Ok(Self {
            a: Fp256::from_le_bytes(b[0..32].try_into().unwrap())?,
            b: Fp256::from_le_bytes(b[32..64].try_into().unwrap())?,
            c: Fp256::from_le_bytes(b[64..96].try_into().unwrap())?,
            d: Fp256::from_le_bytes(b[96..128].try_into().unwrap())?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    fn rand_fp(rng: &mut StdRng) -> Fp256 {
        loop {
            let b: [u8; 32] = rng.gen();
            if let Ok(f) = Fp256::from_le_bytes(&b) {
                return f;
            }
        }
    }

    #[test]
    fn shear_triple_det_one_and_inverse() {
        let mut rng = StdRng::seed_from_u64(99);
        for _ in 0..50 {
            let m =
                Mat256::from_shear_triple(rand_fp(&mut rng), rand_fp(&mut rng), rand_fp(&mut rng));
            assert_eq!(m.det(), Fp256::ONE);
            assert_eq!(m.mul(m.inv_sl2()), Mat256::IDENTITY);
            let bytes = m.to_bytes();
            let parsed = Mat256::from_bytes(&bytes).unwrap();
            assert_eq!(parsed, m.canonical());
            assert_eq!(m.neg().to_bytes(), bytes);
        }
    }
}
