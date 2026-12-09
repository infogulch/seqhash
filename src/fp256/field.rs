//! Prime field F_p with p = 2^256 - 607613.
//!
//! `c = 607613 = 0x9457d` is the smallest positive integer such that
//! `p = 2^256 - c`, `(p - 1) / 2` (255-bit), and `(p + 1) / 12` (253-bit)
//! are all prime (p ≡ 11 mod 12).
//!
//! Full field multiplication takes 16 u64×u64 limb products (`mul_wide`), followed by
//! pseudo-Mersenne reduction (`2^256 ≡ c mod p`) in 4 u64×u64 products plus one small fold,
//! in pure safe Rust.

/// Reduction constant `c` in `p = 2^256 - c`.
pub const C: u64 = 607_613;

/// Prime modulus `p = 2^256 - 607613` in little-endian 64-bit limbs.
pub const P: [u64; 4] = [
    0xffff_ffff_fff6_ba83,
    0xffff_ffff_ffff_ffff,
    0xffff_ffff_ffff_ffff,
    0xffff_ffff_ffff_ffff,
];

/// `(p - 1) / 2` in little-endian limbs (canonical sign threshold and Legendre exponent).
pub const HALF_P_MINUS_1: [u64; 4] = [
    0xffff_ffff_fffb_5d41,
    0xffff_ffff_ffff_ffff,
    0xffff_ffff_ffff_ffff,
    0x7fff_ffff_ffff_ffff,
];

/// `(p + 1) / 4` in little-endian limbs (square-root exponent since `p ≡ 3 mod 4`).
pub const P_PLUS_1_DIV_4: [u64; 4] = [
    0xffff_ffff_fffd_aea1,
    0xffff_ffff_ffff_ffff,
    0xffff_ffff_ffff_ffff,
    0x3fff_ffff_ffff_ffff,
];

/// `p - 2` in little-endian limbs (Fermat inversion exponent).
pub const P_MINUS_2: [u64; 4] = [
    0xffff_ffff_fff6_ba81,
    0xffff_ffff_ffff_ffff,
    0xffff_ffff_ffff_ffff,
    0xffff_ffff_ffff_ffff,
];

/// Element of F_p, stored canonically in `[0, p - 1]` as 4 little-endian u64 limbs.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Fp256(pub [u64; 4]);

#[inline(always)]
fn ge_p(a: [u64; 4]) -> bool {
    // Since P[1..4] are all u64::MAX, a >= P iff a[1]==a[2]==a[3]==u64::MAX && a[0] >= P[0].
    (a[1] & a[2] & a[3]) == u64::MAX && a[0] >= P[0]
}

#[inline(always)]
fn add_u64_wrapping(mut a: [u64; 4], rhs: u64) -> [u64; 4] {
    let (r0, c0) = a[0].overflowing_add(rhs);
    a[0] = r0;
    if c0 {
        let (r1, c1) = a[1].overflowing_add(1);
        a[1] = r1;
        if c1 {
            let (r2, c2) = a[2].overflowing_add(1);
            a[2] = r2;
            if c2 {
                a[3] = a[3].wrapping_add(1);
            }
        }
    }
    a
}

#[inline(always)]
fn sub_u64_wrapping(mut a: [u64; 4], rhs: u64) -> [u64; 4] {
    let (r0, b0) = a[0].overflowing_sub(rhs);
    a[0] = r0;
    if b0 {
        let (r1, b1) = a[1].overflowing_sub(1);
        a[1] = r1;
        if b1 {
            let (r2, b2) = a[2].overflowing_sub(1);
            a[2] = r2;
            if b2 {
                a[3] = a[3].wrapping_sub(1);
            }
        }
    }
    a
}

/// 256×256 → 512-bit unsigned product (little-endian 8 limbs).
#[inline(always)]
fn mul_wide(a: [u64; 4], b: [u64; 4]) -> [u64; 8] {
    let mut r = [0u64; 8];
    let mut i = 0;
    while i < 4 {
        let ai = a[i] as u128;
        let mut carry = 0u128;
        let mut j = 0;
        while j < 4 {
            let v = (r[i + j] as u128) + ai * (b[j] as u128) + carry;
            r[i + j] = v as u64;
            carry = v >> 64;
            j += 1;
        }
        r[i + 4] = carry as u64;
        i += 1;
    }
    r
}

/// Reduce a 512-bit integer `p` (plus an optional `top_carry` bit at 2^512, ≤ 1) mod `2^256 - C`.
#[inline(always)]
fn reduce_wide(p: [u64; 8], top_carry: u64) -> [u64; 4] {
    let c = C as u128;
    // First fold: lo + hi * C
    let v0 = (p[0] as u128) + (p[4] as u128) * c;
    let t0 = v0 as u64;
    let v1 = (p[1] as u128) + (p[5] as u128) * c + (v0 >> 64);
    let t1 = v1 as u64;
    let v2 = (p[2] as u128) + (p[6] as u128) * c + (v1 >> 64);
    let t2 = v2 as u64;
    let v3 = (p[3] as u128) + (p[7] as u128) * c + (v2 >> 64);
    let t3 = v3 as u64;
    // Overflow at 2^256: <= C + 1 (or 2*C + 1 when top_carry == 1), fits in u64.
    let ov = ((v3 >> 64) as u64) + top_carry * C;

    // Second fold: add ov * C (< 2^41 << 2^64) into [t0..t3].
    let fold = ov * C;
    let w0 = (t0 as u128) + (fold as u128);
    let r0 = w0 as u64;
    let w1 = (t1 as u128) + (w0 >> 64);
    let r1 = w1 as u64;
    let w2 = (t2 as u128) + (w1 >> 64);
    let r2 = w2 as u64;
    let w3 = (t3 as u128) + (w2 >> 64);
    let r3 = w3 as u64;
    let carry = (w3 >> 64) as u64;

    let r = [r0, r1, r2, r3];
    if carry != 0 || ge_p(r) {
        // Subtract p (≡ add C mod 2^256).
        add_u64_wrapping(r, C)
    } else {
        r
    }
}

impl Fp256 {
    pub const ZERO: Self = Self([0, 0, 0, 0]);
    pub const ONE: Self = Self([1, 0, 0, 0]);
    pub const FOUR: Self = Self([4, 0, 0, 0]);

    #[inline(always)]
    pub fn from_u64(v: u64) -> Self {
        Self([v, 0, 0, 0])
    }

    #[inline(always)]
    pub fn is_zero(self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }

    /// True if `self > (p - 1) / 2` (the "negative" half of F_p).
    #[inline(always)]
    pub fn is_high(self) -> bool {
        for i in (0..4).rev() {
            if self.0[i] != HALF_P_MINUS_1[i] {
                return self.0[i] > HALF_P_MINUS_1[i];
            }
        }
        false
    }

    #[inline(always)]
    pub fn add(self, rhs: Self) -> Self {
        let a = self.0;
        let b = rhs.0;
        let w0 = (a[0] as u128) + (b[0] as u128);
        let w1 = (a[1] as u128) + (b[1] as u128) + (w0 >> 64);
        let w2 = (a[2] as u128) + (b[2] as u128) + (w1 >> 64);
        let w3 = (a[3] as u128) + (b[3] as u128) + (w2 >> 64);
        let s = [w0 as u64, w1 as u64, w2 as u64, w3 as u64];
        if (w3 >> 64) != 0 || ge_p(s) {
            Self(add_u64_wrapping(s, C))
        } else {
            Self(s)
        }
    }

    #[inline(always)]
    pub fn sub(self, rhs: Self) -> Self {
        let a = self.0;
        let b = rhs.0;
        let (d0, b0) = a[0].overflowing_sub(b[0]);
        let (d1a, b1a) = a[1].overflowing_sub(b[1]);
        let (d1, b1b) = d1a.overflowing_sub(b0 as u64);
        let b1 = b1a | b1b;
        let (d2a, b2a) = a[2].overflowing_sub(b[2]);
        let (d2, b2b) = d2a.overflowing_sub(b1 as u64);
        let b2 = b2a | b2b;
        let (d3a, b3a) = a[3].overflowing_sub(b[3]);
        let (d3, b3b) = d3a.overflowing_sub(b2 as u64);
        let borrow = b3a | b3b;
        let d = [d0, d1, d2, d3];
        if borrow {
            Self(sub_u64_wrapping(d, C))
        } else {
            Self(d)
        }
    }

    #[inline(always)]
    pub fn neg(self) -> Self {
        if self.is_zero() {
            self
        } else {
            Self(P).sub(self)
        }
    }

    #[inline(always)]
    pub fn mul(self, rhs: Self) -> Self {
        Self(reduce_wide(mul_wide(self.0, rhs.0), 0))
    }

    #[inline(always)]
    pub fn square(self) -> Self {
        self.mul(self)
    }

    /// Lazy-reduced `a * b + c * d mod p`: accumulates the two 512-bit products and reduces once.
    #[inline(always)]
    pub fn mul_add_mul(a: Self, b: Self, c: Self, d: Self) -> Self {
        let p = mul_wide(a.0, b.0);
        let q = mul_wide(c.0, d.0);
        let mut s = [0u64; 8];
        let mut carry = 0u128;
        let mut i = 0;
        while i < 8 {
            let v = (p[i] as u128) + (q[i] as u128) + carry;
            s[i] = v as u64;
            carry = v >> 64;
            i += 1;
        }
        Self(reduce_wide(s, carry as u64))
    }

    /// Exponentiation by a 256-bit little-endian exponent.
    pub fn pow_limbs(self, exp: [u64; 4]) -> Self {
        let mut res = Self::ONE;
        let mut base = self;
        for limb in exp {
            for bit in 0..64 {
                if (limb >> bit) & 1 != 0 {
                    res = res.mul(base);
                }
                base = base.square();
            }
        }
        res
    }

    /// Multiplicative inverse (`self^{p-2} mod p`; returns 0 on 0).
    pub fn inv(self) -> Self {
        self.pow_limbs(P_MINUS_2)
    }

    /// Legendre symbol: `1` if nonzero QR, `-1` if QNR, `0` if zero.
    pub fn legendre(self) -> i8 {
        if self.is_zero() {
            return 0;
        }
        let r = self.pow_limbs(HALF_P_MINUS_1);
        if r == Self::ONE {
            1
        } else {
            -1
        }
    }

    /// Square root if `self` is a quadratic residue (`p ≡ 3 mod 4` ⇒ `self^{(p+1)/4}`).
    pub fn sqrt(self) -> Option<Self> {
        let s = self.pow_limbs(P_PLUS_1_DIV_4);
        if s.square() == self {
            Some(s)
        } else {
            None
        }
    }

    pub fn to_le_bytes(self) -> [u8; 32] {
        let mut out = [0u8; 32];
        out[0..8].copy_from_slice(&self.0[0].to_le_bytes());
        out[8..16].copy_from_slice(&self.0[1].to_le_bytes());
        out[16..24].copy_from_slice(&self.0[2].to_le_bytes());
        out[24..32].copy_from_slice(&self.0[3].to_le_bytes());
        out
    }

    /// Strict canonical decoding: rejects values `>= p`.
    pub fn from_le_bytes(b: &[u8; 32]) -> Result<Self, &'static str> {
        let limbs = [
            u64::from_le_bytes(b[0..8].try_into().unwrap()),
            u64::from_le_bytes(b[8..16].try_into().unwrap()),
            u64::from_le_bytes(b[16..24].try_into().unwrap()),
            u64::from_le_bytes(b[24..32].try_into().unwrap()),
        ];
        if ge_p(limbs) {
            return Err("field element >= p");
        }
        Ok(Self(limbs))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    fn rand_fp(rng: &mut StdRng) -> Fp256 {
        loop {
            let limbs = [rng.gen(), rng.gen(), rng.gen(), rng.gen()];
            if !ge_p(limbs) {
                return Fp256(limbs);
            }
        }
    }

    #[test]
    fn edge_add_sub_neg() {
        let pm1 = Fp256(P).sub(Fp256::ONE);
        assert_eq!(pm1.add(Fp256::ONE), Fp256::ZERO);
        assert_eq!(Fp256::ZERO.sub(Fp256::ONE), pm1);
        assert_eq!(pm1.add(pm1), Fp256(P).sub(Fp256::from_u64(2)));
        assert_eq!(pm1.neg(), Fp256::ONE);
        assert_eq!(Fp256::ZERO.neg(), Fp256::ZERO);
        assert_eq!(pm1.mul(pm1), Fp256::ONE);
    }

    #[test]
    fn field_axioms_randomized() {
        let mut rng = StdRng::seed_from_u64(256);
        for _ in 0..200 {
            let a = rand_fp(&mut rng);
            let b = rand_fp(&mut rng);
            let c = rand_fp(&mut rng);
            let d = rand_fp(&mut rng);
            assert_eq!(a.add(b).sub(b), a);
            assert_eq!(a.mul(b), b.mul(a));
            assert_eq!(a.mul(b.add(c)), a.mul(b).add(a.mul(c)));
            assert_eq!(Fp256::mul_add_mul(a, b, c, d), a.mul(b).add(c.mul(d)));
        }
    }

    #[test]
    fn inv_and_sqrt_roundtrip() {
        let mut rng = StdRng::seed_from_u64(2560);
        for _ in 0..16 {
            let a = rand_fp(&mut rng);
            if !a.is_zero() {
                assert_eq!(a.mul(a.inv()), Fp256::ONE);
                let sq = a.square();
                let root = sq.sqrt().expect("square must have sqrt");
                assert!(root == a || root == a.neg());
            }
        }
    }

    #[test]
    fn canonical_sign_threshold() {
        let half = Fp256(HALF_P_MINUS_1);
        assert!(!half.is_high());
        let half_plus_1 = half.add(Fp256::ONE);
        assert!(half_plus_1.is_high());
        assert_eq!(half.add(half_plus_1), Fp256::ZERO);
    }
}
