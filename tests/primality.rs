//! Deterministic Pocklington + Goldwasser–Kilian/Atkin–Morain ECPP primality proof
//! for the `fp256` twin-safe prime parameters:
//! - `p  = 2^256 - 607613` (256-bit)
//! - `q1 = (p - 1) / 2`    (255-bit)
//! - `q2 = (p + 1) / 12`   (253-bit)
//!
//! Zero external big-integer dependencies: implements exact unsigned 256-bit arithmetic
//! (`U256`), CIOS Montgomery modular multiplication, binary GCD, modular exponentiation,
//! and strict Jacobian elliptic-curve scalar multiplication over Z/nZ (verifying coprimality
//! on every denominator so every step holds simultaneously modulo every prime factor of `n`).

use seqhash::fp256::field::{C, P};
use std::cmp::Ordering;

/// Unsigned 256-bit integer in little-endian 64-bit limbs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct U256([u64; 4]);

impl Ord for U256 {
    fn cmp(&self, other: &Self) -> Ordering {
        for i in (0..4).rev() {
            match self.0[i].cmp(&other.0[i]) {
                Ordering::Equal => continue,
                ord => return ord,
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for U256 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl U256 {
    const ZERO: Self = Self([0, 0, 0, 0]);
    const ONE: Self = Self([1, 0, 0, 0]);

    fn from_u64(v: u64) -> Self {
        Self([v, 0, 0, 0])
    }

    fn from_hex(s: &str) -> Self {
        assert!(!s.is_empty() && s.len() <= 64);
        let mut out = [0u64; 4];
        for (i, ch) in s.bytes().rev().enumerate() {
            let nibble = match ch {
                b'0'..=b'9' => (ch - b'0') as u64,
                b'a'..=b'f' => (ch - b'a' + 10) as u64,
                b'A'..=b'F' => (ch - b'A' + 10) as u64,
                _ => panic!("invalid hex char"),
            };
            out[i / 16] |= nibble << ((i % 16) * 4);
        }
        Self(out)
    }

    fn is_zero(self) -> bool {
        self == Self::ZERO
    }

    fn is_even(self) -> bool {
        self.0[0] & 1 == 0
    }

    fn bit_len(self) -> usize {
        for i in (0..4).rev() {
            if self.0[i] != 0 {
                return i * 64 + (64 - self.0[i].leading_zeros() as usize);
            }
        }
        0
    }

    fn get_bit(self, bit: usize) -> bool {
        if bit >= 256 {
            return false;
        }
        (self.0[bit / 64] >> (bit % 64)) & 1 != 0
    }

    fn set_bit(&mut self, bit: usize) {
        self.0[bit / 64] |= 1u64 << (bit % 64);
    }

    fn shr1(self) -> Self {
        Self([
            (self.0[0] >> 1) | (self.0[1] << 63),
            (self.0[1] >> 1) | (self.0[2] << 63),
            (self.0[2] >> 1) | (self.0[3] << 63),
            self.0[3] >> 1,
        ])
    }

    fn shl1_with_carry(self) -> (Self, bool) {
        let carry = (self.0[3] >> 63) != 0;
        let out = Self([
            self.0[0] << 1,
            (self.0[1] << 1) | (self.0[0] >> 63),
            (self.0[2] << 1) | (self.0[1] >> 63),
            (self.0[3] << 1) | (self.0[2] >> 63),
        ]);
        (out, carry)
    }

    fn overflowing_add(self, rhs: Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let s = self.0[i] as u128 + rhs.0[i] as u128 + carry;
            *slot = s as u64;
            carry = s >> 64;
        }
        (Self(out), carry != 0)
    }

    fn overflowing_sub(self, rhs: Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut borrow = 0u64;
        for (i, slot) in out.iter_mut().enumerate() {
            let (d1, b1) = self.0[i].overflowing_sub(rhs.0[i]);
            let (d2, b2) = d1.overflowing_sub(borrow);
            *slot = d2;
            borrow = (b1 || b2) as u64;
        }
        (Self(out), borrow != 0)
    }

    fn checked_add(self, rhs: Self) -> Option<Self> {
        let (r, c) = self.overflowing_add(rhs);
        if c {
            None
        } else {
            Some(r)
        }
    }

    fn checked_sub(self, rhs: Self) -> Option<Self> {
        let (r, b) = self.overflowing_sub(rhs);
        if b {
            None
        } else {
            Some(r)
        }
    }

    fn mul_wide(self, rhs: Self) -> [u64; 8] {
        let mut r = [0u64; 8];
        for i in 0..4 {
            let ai = self.0[i] as u128;
            let mut carry = 0u128;
            for j in 0..4 {
                let v = r[i + j] as u128 + ai * rhs.0[j] as u128 + carry;
                r[i + j] = v as u64;
                carry = v >> 64;
            }
            r[i + 4] = carry as u64;
        }
        r
    }

    /// Exact division `(self / rhs, self % rhs)` for `rhs > 0`.
    fn div_rem(self, rhs: Self) -> (Self, Self) {
        assert!(!rhs.is_zero());
        if self < rhs {
            return (Self::ZERO, self);
        }
        let mut q = Self::ZERO;
        let mut r = Self::ZERO;
        for bit in (0..self.bit_len()).rev() {
            let (mut r2, carry) = r.shl1_with_carry();
            if self.get_bit(bit) {
                r2.0[0] |= 1;
            }
            if carry || r2 >= rhs {
                r = r2.overflowing_sub(rhs).0;
                q.set_bit(bit);
            } else {
                r = r2;
            }
        }
        (q, r)
    }

    /// Floor square root: largest `s` with `s^2 <= self`.
    fn isqrt(self) -> Self {
        if self <= Self::ONE {
            return self;
        }
        let mut x = Self::ZERO;
        let top_bit = (self.bit_len() - 1) / 2;
        for bit in (0..=top_bit).rev() {
            let mut cand = x;
            cand.set_bit(bit);
            let sq = cand.mul_wide(cand);
            if (sq[4] | sq[5] | sq[6] | sq[7]) == 0 && Self([sq[0], sq[1], sq[2], sq[3]]) <= self {
                x = cand;
            }
        }
        x
    }

    fn gcd(mut a: Self, mut b: Self) -> Self {
        if a.is_zero() {
            return b;
        }
        if b.is_zero() {
            return a;
        }
        let mut shift = 0u32;
        while a.is_even() && b.is_even() {
            a = a.shr1();
            b = b.shr1();
            shift += 1;
        }
        while a.is_even() {
            a = a.shr1();
        }
        while !b.is_zero() {
            while b.is_even() {
                b = b.shr1();
            }
            if a > b {
                std::mem::swap(&mut a, &mut b);
            }
            b = b.overflowing_sub(a).0;
        }
        for _ in 0..shift {
            a = a.shl1_with_carry().0;
        }
        a
    }
}

/// Montgomery arithmetic context for an odd modulus `m < 2^256` (`R = 2^256`).
#[derive(Clone, Copy)]
struct MontCtx {
    m: U256,
    /// `-m^{-1} mod 2^64`
    inv: u64,
    /// `R^2 mod m = 2^512 mod m`
    r2: U256,
    /// `R mod m = 2^256 mod m` (Montgomery representation of 1)
    one: U256,
}

impl MontCtx {
    fn new(m: U256) -> Self {
        assert!(!m.is_even() && m > U256::ONE);
        // Newton iteration for m^{-1} mod 2^64
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(m.0[0].wrapping_mul(inv)));
        }
        let neg_inv = inv.wrapping_neg();
        // Compute 2^256 mod m and 2^512 mod m by doubling
        let mut one = U256::ONE;
        for _ in 0..256 {
            one = Self::add_raw(one, one, m);
        }
        let mut r2 = one;
        for _ in 0..256 {
            r2 = Self::add_raw(r2, r2, m);
        }
        Self {
            m,
            inv: neg_inv,
            r2,
            one,
        }
    }

    #[inline]
    fn add_raw(a: U256, b: U256, m: U256) -> U256 {
        let (s, carry) = a.overflowing_add(b);
        if carry || s >= m {
            s.overflowing_sub(m).0
        } else {
            s
        }
    }

    #[inline]
    fn add(&self, a: U256, b: U256) -> U256 {
        Self::add_raw(a, b, self.m)
    }

    #[inline]
    fn sub(&self, a: U256, b: U256) -> U256 {
        if a >= b {
            a.overflowing_sub(b).0
        } else {
            a.overflowing_sub(b).0.overflowing_add(self.m).0
        }
    }

    /// Montgomery reduction of a 512-bit product `t` -> `t * R^{-1} mod m`.
    #[inline]
    fn reduce(&self, mut t: [u64; 8]) -> U256 {
        let mut top = 0u64;
        for i in 0..4 {
            let k = t[i].wrapping_mul(self.inv);
            let mut carry = 0u128;
            for j in 0..4 {
                let v = t[i + j] as u128 + (k as u128) * (self.m.0[j] as u128) + carry;
                t[i + j] = v as u64;
                carry = v >> 64;
            }
            let mut idx = i + 4;
            while carry != 0 && idx < 8 {
                let v = t[idx] as u128 + carry;
                t[idx] = v as u64;
                carry = v >> 64;
                idx += 1;
            }
            top += carry as u64;
        }
        let res = U256([t[4], t[5], t[6], t[7]]);
        if top != 0 || res >= self.m {
            res.overflowing_sub(self.m).0
        } else {
            res
        }
    }

    #[inline]
    fn mul(&self, a: U256, b: U256) -> U256 {
        self.reduce(a.mul_wide(b))
    }

    #[inline]
    fn sq(&self, a: U256) -> U256 {
        self.mul(a, a)
    }

    #[inline]
    fn encode(&self, a: U256) -> U256 {
        let reduced = if a >= self.m { a.div_rem(self.m).1 } else { a };
        self.mul(reduced, self.r2)
    }

    #[inline]
    fn decode(&self, a: U256) -> U256 {
        self.reduce([a.0[0], a.0[1], a.0[2], a.0[3], 0, 0, 0, 0])
    }

    fn pow(&self, base_plain: U256, exp: U256) -> U256 {
        let mut acc = self.one;
        let mut base = self.encode(base_plain);
        for bit in 0..exp.bit_len() {
            if exp.get_bit(bit) {
                acc = self.mul(acc, base);
            }
            base = self.sq(base);
        }
        self.decode(acc)
    }
}

/// Exact comparison `x^2 > n` for 256-bit integers without overflow.
fn sq_gt(x: U256, n: U256) -> bool {
    let sq = x.mul_wide(x);
    if (sq[4] | sq[5] | sq[6] | sq[7]) != 0 {
        return true;
    }
    U256([sq[0], sq[1], sq[2], sq[3]]) > n
}

/// Exact comparison `q > (n^(1/4) + 1)^2` (Goldwasser–Kilian bound).
///
/// Let `s = floor(sqrt(q))`, so `sqrt(q) >= s`. If `s >= 2` and `(s - 1)^4 > n`,
/// then `s - 1 > n^(1/4)`, hence `sqrt(q) >= s > n^(1/4) + 1`, hence `q > (n^(1/4) + 1)^2`.
fn satisfies_gk_bound(q: U256, n: U256) -> bool {
    let s = q.isqrt();
    if s < U256::from_u64(2) {
        return false;
    }
    let sm1 = s.checked_sub(U256::ONE).unwrap();
    let sm1_sq_w = sm1.mul_wide(sm1);
    if (sm1_sq_w[4] | sm1_sq_w[5] | sm1_sq_w[6] | sm1_sq_w[7]) != 0 {
        return true;
    }
    let sm1_sq = U256([sm1_sq_w[0], sm1_sq_w[1], sm1_sq_w[2], sm1_sq_w[3]]);
    sq_gt(sm1_sq, n)
}

/// Jacobian projective point `(X : Y : Z)` in Montgomery form (`Z == 0` is Infinity).
#[derive(Clone, Copy)]
struct JacPoint {
    x: U256,
    y: U256,
    z: U256,
}

impl JacPoint {
    const INFINITY: Self = Self {
        x: U256::ZERO,
        y: U256::ZERO,
        z: U256::ZERO,
    };

    fn is_inf(&self) -> bool {
        self.z.is_zero()
    }
}

/// Jacobian doubling on `y^2 = x^3 + a*x + b (mod n)`.
/// Enforces the invariant that every nonzero `z` has `gcd(z, n) == 1`, so a point is
/// Infinity mod `n` iff it is Infinity simultaneously mod every prime factor `p0 | n`.
fn ec_double_strict(p: JacPoint, a_mont: U256, ctx: &MontCtx) -> Result<JacPoint, &'static str> {
    if p.is_inf() {
        return Ok(JacPoint::INFINITY);
    }
    let y2 = ctx.sq(p.y);
    let y4 = ctx.sq(y2);
    let xy2 = ctx.mul(p.x, y2);
    let s2 = ctx.add(xy2, xy2);
    let s = ctx.add(s2, s2); // 4 * X * Y^2

    let x2 = ctx.sq(p.x);
    let x2_3 = ctx.add(ctx.add(x2, x2), x2);
    let z2 = ctx.sq(p.z);
    let z4 = ctx.sq(z2);
    let m = ctx.add(x2_3, ctx.mul(a_mont, z4)); // 3 * X^2 + a * Z^4

    let x3 = ctx.sub(ctx.sq(m), ctx.add(s, s));
    let y4_2 = ctx.add(y4, y4);
    let y4_4 = ctx.add(y4_2, y4_2);
    let y4_8 = ctx.add(y4_4, y4_4);
    let y3 = ctx.sub(ctx.mul(m, ctx.sub(s, x3)), y4_8);
    let yz = ctx.mul(p.y, p.z);
    let z3 = ctx.add(yz, yz);
    if !z3.is_zero() && U256::gcd(ctx.decode(z3), ctx.m) != U256::ONE {
        return Err("gcd(z3, n) != 1 during EC doubling");
    }
    Ok(JacPoint {
        x: x3,
        y: y3,
        z: z3,
    })
}

/// Strict Jacobian addition over Z/nZ: returns `Err` if `H = U2 - U1` shares a nontrivial
/// factor with `n` (preventing any hidden `P1 == P2 mod p0` degeneration on composite `n`).
fn ec_add_strict(
    p: JacPoint,
    q: JacPoint,
    a_mont: U256,
    ctx: &MontCtx,
) -> Result<JacPoint, &'static str> {
    if p.is_inf() {
        return Ok(q);
    }
    if q.is_inf() {
        return Ok(p);
    }
    let z1z1 = ctx.sq(p.z);
    let z2z2 = ctx.sq(q.z);
    let u1 = ctx.mul(p.x, z2z2);
    let u2 = ctx.mul(q.x, z1z1);
    let s1 = ctx.mul(p.y, ctx.mul(q.z, z2z2));
    let s2 = ctx.mul(q.y, ctx.mul(p.z, z1z1));

    let h = ctx.sub(u2, u1);
    let r = ctx.sub(s2, s1);
    if h.is_zero() {
        if r.is_zero() {
            return ec_double_strict(p, a_mont, ctx);
        }
        // Only valid as Infinity mod every prime factor of n when s1 + s2 == 0 mod n.
        if ctx.add(s1, s2).is_zero() {
            return Ok(JacPoint::INFINITY);
        }
        return Err("non-inverse same-x addition over Z/nZ");
    }
    // Ensure H is invertible mod n so H != 0 mod every prime factor p0 | n.
    let h_plain = ctx.decode(h);
    if U256::gcd(h_plain, ctx.m) != U256::ONE {
        return Err("gcd(H, n) != 1 during EC addition");
    }
    let hh = ctx.sq(h);
    let hhh = ctx.mul(h, hh);
    let v = ctx.mul(u1, hh);
    let x3 = ctx.sub(ctx.sub(ctx.sq(r), hhh), ctx.add(v, v));
    let y3 = ctx.sub(ctx.mul(r, ctx.sub(v, x3)), ctx.mul(s1, hhh));
    let z3 = ctx.mul(ctx.mul(p.z, q.z), h);
    if !z3.is_zero() && U256::gcd(ctx.decode(z3), ctx.m) != U256::ONE {
        return Err("gcd(z3, n) != 1 during EC addition");
    }
    Ok(JacPoint {
        x: x3,
        y: y3,
        z: z3,
    })
}

fn ec_mul_strict(
    k: U256,
    p: JacPoint,
    a_mont: U256,
    ctx: &MontCtx,
) -> Result<JacPoint, &'static str> {
    let mut acc = JacPoint::INFINITY;
    let mut base = p;
    for bit in 0..k.bit_len() {
        if k.get_bit(bit) {
            acc = ec_add_strict(acc, base, a_mont, ctx)?;
        }
        if bit + 1 < k.bit_len() {
            base = ec_double_strict(base, a_mont, ctx)?;
        }
    }
    Ok(acc)
}

enum CertStep {
    /// Pocklington theorem: `q | (n - 1)`, `q > sqrt(n)`, `a^(n-1) ≡ 1 (mod n)`,
    /// and `gcd(a^((n-1)/q) - 1, n) == 1`. If `q` is prime, then `n` is prime.
    Pocklington {
        n: &'static str,
        q: &'static str,
        a: u64,
    },
    /// Goldwasser–Kilian / Atkin–Morain ECPP theorem: on `y^2 = x^3 + a*x + b (mod n)`
    /// with `gcd(6, n) = 1`, `gcd(4a^3 + 27b^2, n) = 1`, `q | m`, `q > (n^(1/4) + 1)^2`,
    /// `Q = (m/q)*P` having `gcd(Z_Q, n) == 1` (finite mod every prime `p0 | n`),
    /// and `q*Q` having `Z == 0 mod n` (Infinity mod every prime `p0 | n`).
    /// If `q` is prime, then `n` is prime.
    Ecpp {
        n: &'static str,
        m: &'static str,
        q: &'static str,
        a: &'static str,
        b: &'static str,
        x: &'static str,
        y: &'static str,
    },
}

fn verify_small_prime_trial_division(n: U256) -> Result<(), &'static str> {
    if (n.0[1] | n.0[2] | n.0[3]) != 0 || n.0[0] > u32::MAX as u64 {
        return Err("base prime must fit in u32 for trial division");
    }
    let v = n.0[0];
    if v < 2 {
        return Err("base < 2");
    }
    if v == 2 {
        return Ok(());
    }
    if v % 2 == 0 {
        return Err("base is even");
    }
    let mut d = 3u64;
    while d * d <= v {
        if v % d == 0 {
            return Err("base is composite");
        }
        d += 2;
    }
    Ok(())
}

fn verify_chain(target: U256, steps: &[CertStep]) -> Result<(), &'static str> {
    let mut expected = target;
    for step in steps {
        match *step {
            CertStep::Pocklington { n, q, a } => {
                let n = U256::from_hex(n);
                let q = U256::from_hex(q);
                if n != expected {
                    return Err("chain discontinuity (Pocklington)");
                }
                if n <= U256::from_u64(2) || n.is_even() {
                    return Err("n must be odd > 2");
                }
                if !sq_gt(q, n) {
                    return Err("Pocklington bound q^2 > n failed");
                }
                let nm1 = n.checked_sub(U256::ONE).ok_or("underflow")?;
                let (cof, rem) = nm1.div_rem(q);
                if !rem.is_zero() {
                    return Err("q does not divide n - 1");
                }
                let ctx = MontCtx::new(n);
                let base = U256::from_u64(a);
                if ctx.pow(base, nm1) != U256::ONE {
                    return Err("Fermat check a^(n-1) != 1 mod n");
                }
                let partial = ctx.pow(base, cof);
                let diff = ctx.sub(partial, U256::ONE);
                if U256::gcd(diff, n) != U256::ONE {
                    return Err("gcd(a^((n-1)/q) - 1, n) != 1");
                }
                expected = q;
            }
            CertStep::Ecpp {
                n,
                m,
                q,
                a,
                b,
                x,
                y,
            } => {
                let n = U256::from_hex(n);
                let m = U256::from_hex(m);
                let q = U256::from_hex(q);
                let a = U256::from_hex(a);
                let b = U256::from_hex(b);
                let x = U256::from_hex(x);
                let y = U256::from_hex(y);
                if n != expected {
                    return Err("chain discontinuity (ECPP)");
                }
                if U256::gcd(n, U256::from_u64(6)) != U256::ONE {
                    return Err("gcd(n, 6) != 1");
                }
                if !satisfies_gk_bound(q, n) {
                    return Err("Goldwasser-Kilian bound q > (n^(1/4) + 1)^2 failed");
                }
                let (cof, rem) = m.div_rem(q);
                if !rem.is_zero() || cof.is_zero() {
                    return Err("q does not divide m");
                }
                let ctx = MontCtx::new(n);
                let a_m = ctx.encode(a);
                let b_m = ctx.encode(b);
                let x_m = ctx.encode(x);
                let y_m = ctx.encode(y);

                // Check discriminant gcd(4*a^3 + 27*b^2, n) == 1
                let a3 = ctx.mul(ctx.sq(a_m), a_m);
                let b2 = ctx.sq(b_m);
                let disc_m = ctx.add(
                    ctx.mul(a3, ctx.encode(U256::from_u64(4))),
                    ctx.mul(b2, ctx.encode(U256::from_u64(27))),
                );
                if U256::gcd(ctx.decode(disc_m), n) != U256::ONE {
                    return Err("singular elliptic curve mod n");
                }
                // Check point P = (x, y) lies on y^2 = x^3 + a*x + b (mod n)
                let lhs = ctx.sq(y_m);
                let rhs = ctx.add(ctx.add(ctx.mul(ctx.sq(x_m), x_m), ctx.mul(a_m, x_m)), b_m);
                if lhs != rhs {
                    return Err("point P not on curve");
                }

                let p_pt = JacPoint {
                    x: x_m,
                    y: y_m,
                    z: ctx.one,
                };
                let q_pt = ec_mul_strict(cof, p_pt, a_m, &ctx)?;
                let q_z_plain = ctx.decode(q_pt.z);
                if q_z_plain.is_zero() || U256::gcd(q_z_plain, n) != U256::ONE {
                    return Err("Q = (m/q)*P is Infinity mod some factor of n");
                }
                let zero_pt = ec_mul_strict(q, q_pt, a_m, &ctx)?;
                if !zero_pt.is_inf() {
                    return Err("q*Q != Infinity mod n");
                }
                expected = q;
            }
        }
    }
    verify_small_prime_trial_division(expected)
}

/// Deterministic certificate proving `p = 2^256 - 607613` and `q1 = (p - 1) / 2` are prime.
/// Step 0 reduces `p` -> `q1` via Pocklington (`p - 1 = 2 * q1`, witness `a = 2`),
/// and Steps 1..8 reduce `q1` down to the 27-bit prime `80302529`.
const CERT_P_AND_Q1: &[CertStep] = &[
    CertStep::Pocklington {
        n: "fffffffffffffffffffffffffffffffffffffffffffffffffffffffffff6ba83",
        q: "7ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffb5d41",
        a: 2,
    },
    CertStep::Ecpp {
        n: "7ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffb5d41",
        m: "7fffffffffffffffffffffffffffffff75e9ba45d507a785aab397f7374c2484",
        q: "1fc93dfd51977b02929ae6d23be8570f6ea3cb0c37b49d643",
        a: "69cbc14e5e0a72f05397829cbc14e5e0a72f05397829cbc14e5e0a72f04fc29d",
        b: "4687d6343eb1a1f58d0fac687d6343eb1a1f58d0fac687d6343eb1a1f58a81be",
        x: "1",
        y: "2e9b63c2ab15c6f3b3909c5610ea66e396ebece77e035abc4c9d6bd9a75f4a4d",
    },
    CertStep::Ecpp {
        n: "1fc93dfd51977b02929ae6d23be8570f6ea3cb0c37b49d643",
        m: "1fc93dfd51977b02929ae6d257fa98d9df7ed01d9502979bb",
        q: "983282680ed4ed30586e00c68f202673df4c2f1305eb",
        a: "45bc2cb9f727de7f9af3c80aa04ef723edc9c6dd7b892089",
        b: "2e7d7326a4c53effbca2855c6adf4f6d49312f3e525b6b06",
        x: "6",
        y: "bd5d5ee44a037d0025681b47acd7a6dee9af90ab1cfa7d30",
    },
    CertStep::Ecpp {
        n: "983282680ed4ed30586e00c68f202673df4c2f1305eb",
        m: "983282680ed4ed30586e01b4a9ce85e5a6aeff41621b",
        q: "41935e6c8f3cbc00b9cbf7ada7de2e3fb637",
        a: "2d5896ce58755aca060eca69a34c424e53dc6e02a0a5",
        b: "3c761e6875f1ce62b2be63378465adbdc525e80380dc",
        x: "7",
        y: "8587cb7cb01618d5eb4140e145a20579a3c497145899",
    },
    CertStep::Ecpp {
        n: "41935e6c8f3cbc00b9cbf7ada7de2e3fb637",
        m: "41935e6c8f3cbc00bac8135f1858f00c5c8f",
        q: "58b60e23b165386dd29be38dbda6fb",
        a: "294b3e4c3e637f90dafe327cd182e7fe65d7",
        b: "67ebd7a5c27868c110cb8ef6aa2a8d091b4",
        x: "3",
        y: "40ea408f62d55fd37db7b3d3103b65f914e0",
    },
    CertStep::Ecpp {
        n: "58b60e23b165386dd29be38dbda6fb",
        m: "58b60e23b165386102762b6c5807f4",
        q: "5e0d6d5e2bcfd5a29",
        a: "3adf1464d073b9b0963d828fed3b28",
        b: "273f62ede04d2675b97e570a9e2770",
        x: "1",
        y: "12f73453dbf175f5753bb203b170b1",
    },
    CertStep::Ecpp {
        n: "5e0d6d5e2bcfd5a29",
        m: "5e0d6d5e794b0aa9f",
        q: "398c8cf687",
        a: "4433a7a29a87bd594",
        b: "4cd19436759fc571b",
        x: "1",
        y: "200bd0a781dfd3c83",
    },
    CertStep::Pocklington {
        n: "398c8cf687",
        q: "4c951c1",
        a: 2,
    },
];

/// Deterministic certificate proving `q2 = (p + 1) / 12` is prime,
/// reducing down to the 16-bit prime `53201`.
const CERT_Q2: &[CertStep] = &[
    CertStep::Ecpp {
        n: "1555555555555555555555555555555555555555555555555555555555548f8b",
        m: "15555555555555555555555555555555e7c3739a898e93cddec0b34eaa9280bb",
        q: "5b03508f494d124efee37ab605248938abad12c49ee856c28637ee511",
        a: "b419828c183ffce560a73f6785323cc65e9eedbe99e381ce662b3681a2fb502",
        b: "c93ca81e771c2f8f2a61ba678b4c2cf9a9b041a944bc984fa00ba73f5c91a6",
        x: "3",
        y: "30045595a7f00801cc93f8eda01f67f5d99fbda6186b14dce0c30b29494d86d",
    },
    CertStep::Ecpp {
        n: "5b03508f494d124efee37ab605248938abad12c49ee856c28637ee511",
        m: "5b03508f494d124efee37ab60524d534c43f4a8e7b62aaa67b330f940",
        q: "3401e4e429e2e5e3ff5d6ab12782c2f994b673bf21ef3cf16af89b3",
        a: "59917bfab9ea5308a992a9866eb63de68050ede61239fbfc639480e1f",
        b: "5a0cc2d6e9b5e8201b5844964b85ac57396fa4daebc96f93c475a55c5",
        x: "2",
        y: "3ec1de1d9799150fa0cb28f6021b64ac0e52f14321800faeac1deab0d",
    },
    CertStep::Ecpp {
        n: "3401e4e429e2e5e3ff5d6ab12782c2f994b673bf21ef3cf16af89b3",
        m: "3401e4e429e2e5e3ff5d6ab127865b5dcc46597b102206397c1408f",
        q: "14f7a7f9b029a82cd4f9b55d1008e91a01a6286d05f9a5b",
        a: "1f8b3c4629de08f193b94b3aeff13e5e5047a6f07d7546958237f8d",
        b: "265d747ad48a5297b79aab0d0277153cbc6c95e0099dee097a782ef",
        x: "2",
        y: "3226a0cad565f14725b8e5d2f0342a8c3abb729e5b228e183f8e500",
    },
    CertStep::Ecpp {
        n: "14f7a7f9b029a82cd4f9b55d1008e91a01a6286d05f9a5b",
        m: "14f7a7f9b029a82cd4f9b55f3a89954f2e31aa6e3a01d07",
        q: "47defb6d50c714dfbca557e75b4cf452bef3d7",
        a: "d819a3dd74f34b7280ab82005d745daad6289769b7a470",
        b: "203d980aa26eb15d3b3e8f653e1e0de730a4e2abafe4d7",
        x: "1",
        y: "5a60fe4a41caed61384ce7fab033036174c72889eaa362",
    },
    CertStep::Ecpp {
        n: "47defb6d50c714dfbca557e75b4cf452bef3d7",
        m: "47defb6d50c714dfbc951335c3f76c857ae97f",
        q: "a6e02d6115953dc2efdcd43f7208a3ed9",
        a: "33be0e2e643cacfe7bd06aaa93b8c555a7b149",
        b: "34b08c39c77e7330b7a32661a9924fe8f0b88d",
        x: "1",
        y: "46d23db38fcced422d81df3d0ed5bae27afa6",
    },
    CertStep::Pocklington {
        n: "a6e02d6115953dc2efdcd43f7208a3ed9",
        q: "1190dc5b0fbede148509c57ff10e6219",
        a: 2,
    },
    CertStep::Pocklington {
        n: "1190dc5b0fbede148509c57ff10e6219",
        q: "20a2e43c91e22de0fef4f613291",
        a: 2,
    },
    CertStep::Ecpp {
        n: "20a2e43c91e22de0fef4f613291",
        m: "20a2e43c91e22d66b9e84307297",
        q: "188decde08042903",
        a: "0",
        b: "2",
        x: "1",
        y: "16eccf919f39d0d1ad974acf59c",
    },
    CertStep::Pocklington {
        n: "188decde08042903",
        q: "15d37d372391eb9",
        a: 2,
    },
    CertStep::Pocklington {
        n: "15d37d372391eb9",
        q: "72b7fa55",
        a: 2,
    },
    CertStep::Ecpp {
        n: "72b7fa55",
        m: "72b70e50",
        q: "cfd1",
        a: "3d0c92a5",
        b: "516618dc",
        x: "1",
        y: "f2e0c0e",
    },
];

#[test]
fn fp256_twin_safe_primes_deterministic_certificates() {
    let p = U256(P);
    // Verify p == 2^256 - C
    let (sum, carry) = p.overflowing_add(U256::from_u64(C));
    assert!(carry && sum.is_zero(), "P + C must equal 2^256");

    // Derive q1 = (p - 1) / 2 and q2 = (p + 1) / 12 directly from P
    let (q1, r1) = p.checked_sub(U256::ONE).unwrap().div_rem(U256::from_u64(2));
    assert!(r1.is_zero());
    let (q2, r2) = p
        .checked_add(U256::ONE)
        .unwrap()
        .div_rem(U256::from_u64(12));
    assert!(r2.is_zero());

    // Prove p is prime (and simultaneously prove q1 is prime via the suffix chain).
    verify_chain(p, CERT_P_AND_Q1).expect("deterministic certificate for p must verify");
    verify_chain(q1, &CERT_P_AND_Q1[1..]).expect("deterministic certificate for q1 must verify");
    // Prove q2 is prime.
    verify_chain(q2, CERT_Q2).expect("deterministic certificate for q2 must verify");
}

#[test]
fn primality_verifier_rejects_composites_and_tampering() {
    // 561 = 3 * 11 * 17 (smallest Carmichael number) must fail trial division, divisibility, and gcd.
    assert!(verify_small_prime_trial_division(U256::from_u64(561)).is_err());
    let bad_div = [CertStep::Pocklington {
        n: "231", // 561
        q: "25",  // 37 (does not divide 560)
        a: 2,
    }];
    let err = verify_chain(U256::from_u64(561), &bad_div).unwrap_err();
    assert!(err.contains("divide"), "unexpected error: {err}");

    // Carmichael number 561 with q = 35 | 560: passes Fermat (2^560 ≡ 1 mod 561)
    // but fails Pocklington's gcd check (gcd(2^16 - 1, 561) = 51 != 1).
    let bad_carmichael_gcd = [CertStep::Pocklington {
        n: "231", // 561
        q: "23",  // 35 | 560
        a: 2,
    }];
    let err = verify_chain(U256::from_u64(561), &bad_carmichael_gcd).unwrap_err();
    assert!(err.contains("gcd"), "unexpected error: {err}");

    // Fermat check failure: composite n = 21 (0x15), n - 1 = 20 = 4 * 5, q = 5 > sqrt(21),
    // but 2^20 mod 21 = 4 != 1.
    let bad_fermat = [CertStep::Pocklington {
        n: "15",
        q: "5",
        a: 2,
    }];
    let err = verify_chain(U256::from_u64(21), &bad_fermat).unwrap_err();
    assert!(err.contains("Fermat"), "unexpected error: {err}");

    // Pocklington GCD check failure: n = 11 (0xb), q = 5 > sqrt(11), a = 10 ≡ -1 (mod 11):
    // 10^10 ≡ 1 (mod 11) passes Fermat, but 10^((11-1)/5) = 10^2 ≡ 1 (mod 11) gives gcd(0, 11) = 11.
    let bad_gcd = [CertStep::Pocklington {
        n: "b",
        q: "5",
        a: 10,
    }];
    let err = verify_chain(U256::from_u64(11), &bad_gcd).unwrap_err();
    assert!(err.contains("gcd"), "unexpected error: {err}");

    // Perturbed ECPP point (y + 1): must fail the curve equation check.
    let bad_ecpp_point = [CertStep::Ecpp {
        n: "72b7fa55",
        m: "72b70e50",
        q: "cfd1",
        a: "3d0c92a5",
        b: "516618dc",
        x: "1",
        y: "f2e0c0f",
    }];
    let err = verify_chain(U256::from_hex("72b7fa55"), &bad_ecpp_point).unwrap_err();
    assert!(err.contains("not on curve"), "unexpected error: {err}");

    // Perturbed ECPP order m = 2 * q (valid curve & point, valid GK bound, q | m, but q*Q != O).
    let bad_ecpp_order = [CertStep::Ecpp {
        n: "72b7fa55",
        m: "19fa2",
        q: "cfd1",
        a: "3d0c92a5",
        b: "516618dc",
        x: "1",
        y: "f2e0c0e",
    }];
    let err = verify_chain(U256::from_hex("72b7fa55"), &bad_ecpp_order).unwrap_err();
    assert!(err.contains("q*Q != Infinity"), "unexpected error: {err}");
}
