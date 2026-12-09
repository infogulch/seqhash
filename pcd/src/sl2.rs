//! Native-Plonky2 SL(2, F_{p^4}) over the Goldilocks prime p = 2^64 - 2^32 + 1.
//!
//! Field tower:
//! - F_p  = Goldilocks (p = 2^64 - 2^32 + 1)
//! - F_{p^2} = F_p[u] / (u^2 - 7)  (Plonky2's native QuadraticExtension)
//! - F_{p^4} = F_{p^2}[W] / (W^2 - u) ≅ F_p[W] / (W^4 - 7)  (size q ≈ 2^256, sqrt(q) ≈ 2^128)
//!
//! Each F_{p^4} multiplication takes 3 `ExtensionTarget<2>` multiplications via Karatsuba.
//! Each 2×2 matrix multiply in SL(2, F_{p^4}) takes 24 `ExtensionTarget<2>` multiplications.

use plonky2::field::extension::quadratic::QuadraticExtension;
use plonky2::field::extension::FieldExtension;
use plonky2::field::goldilocks_field::GoldilocksField;
use plonky2::field::types::{Field, PrimeField64};
use plonky2::hash::hashing::hash_n_to_hash_no_pad;
use plonky2::hash::poseidon::{PoseidonHash, PoseidonPermutation};
use plonky2::iop::ext_target::ExtensionTarget;
use plonky2::iop::target::{BoolTarget, Target};
use plonky2::plonk::circuit_builder::CircuitBuilder;

pub type F = GoldilocksField;
pub type F2 = QuadraticExtension<F>;

/// Non-residue `w = 7` for Goldilocks F_{p^2} = F_p[u]/(u^2 - 7) and F_{p^4} = F_p[W]/(W^4 - 7).
const W_CONST: u64 = 7;

/// Exclusive upper bound on valid sequence/statement counts (`2^48`).
/// Matches the 48-bit range check in `Plonky2Backend` so `L.count + R.count < 2^49 < p`.
pub const MAX_COUNT: u64 = 1u64 << 48;

/// Explicit Poseidon domain-separation tags (all `< 2^63 < Goldilocks p`).
/// Ensures `bytes_to_leaf` and the three `leaf_matrix` shear hashes never share a
/// permutation input, even on empty/zero payloads under unpadded Poseidon.
const DOMAIN_BYTES_TO_LEAF: u64 = u64::from_le_bytes(*b"sqh_leaf");
const DOMAIN_LEAF_MAT_X: u64 = u64::from_le_bytes(*b"sqh_matX");
const DOMAIN_LEAF_MAT_Y: u64 = u64::from_le_bytes(*b"sqh_matY");
const DOMAIN_LEAF_MAT_Z: u64 = u64::from_le_bytes(*b"sqh_matZ");

/// Fixed-width leaf payload committed inside a leaf proof (4 Goldilocks elements ≈ 256 bits).
pub type LeafElem = [F; 4];

/// Element of F_{p^4} = F_{p^2}[W]/(W^2 - u), stored as `even + W * odd` with `even, odd ∈ F_{p^2}`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp4 {
    pub even: F2,
    pub odd: F2,
}

impl Fp4 {
    pub const ZERO: Self = Self {
        even: F2::ZERO,
        odd: F2::ZERO,
    };
    pub const ONE: Self = Self {
        even: F2::ONE,
        odd: F2::ZERO,
    };

    #[inline]
    pub fn from_limbs(c: [F; 4]) -> Self {
        Self {
            even: F2::from_basefield_array([c[0], c[1]]),
            odd: F2::from_basefield_array([c[2], c[3]]),
        }
    }

    #[inline]
    pub fn to_limbs(self) -> [F; 4] {
        [self.even.0[0], self.even.0[1], self.odd.0[0], self.odd.0[1]]
    }

    #[inline]
    pub fn add(self, rhs: Self) -> Self {
        Self {
            even: self.even + rhs.even,
            odd: self.odd + rhs.odd,
        }
    }

    #[inline]
    pub fn sub(self, rhs: Self) -> Self {
        Self {
            even: self.even - rhs.even,
            odd: self.odd - rhs.odd,
        }
    }

    #[inline]
    pub fn neg(self) -> Self {
        Self {
            even: -self.even,
            odd: -self.odd,
        }
    }

    /// Multiply `x ∈ F_{p^2}` by `u` where `u^2 = 7`: `(c0 + c1*u)*u = 7*c1 + c0*u`.
    #[inline]
    fn mul_by_u(x: F2) -> F2 {
        F2::from_basefield_array([x.0[1] * F::from_canonical_u64(W_CONST), x.0[0]])
    }

    /// Karatsuba multiplication in F_{p^2}[W]/(W^2 - u) (3 F_{p^2} muls).
    #[inline]
    pub fn mul(self, rhs: Self) -> Self {
        let t0 = self.even * rhs.even;
        let t1 = self.odd * rhs.odd;
        let t2 = (self.even + self.odd) * (rhs.even + rhs.odd);
        Self {
            even: t0 + Self::mul_by_u(t1),
            odd: t2 - t0 - t1,
        }
    }
}

/// 2×2 matrix in SL(2, F_{p^4}), row-major `[[a, b], [c, d]]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct MatSL2 {
    pub a: Fp4,
    pub b: Fp4,
    pub c: Fp4,
    pub d: Fp4,
}

impl MatSL2 {
    pub const IDENTITY: Self = Self {
        a: Fp4::ONE,
        b: Fp4::ZERO,
        c: Fp4::ZERO,
        d: Fp4::ONE,
    };

    /// 3-multiplication, zero-inversion shear-triple map into SL(2, F_{p^4}):
    /// `[[1, x], [0, 1]] · [[1, 0], [y, 1]] · [[1, z], [0, 1]]`.
    /// Bijective on `{y != 0} <-> {c != 0}`; `det == 1` identically even for `y == 0`
    /// (which occurs with probability `2^{-256}` under Poseidon).
    #[inline]
    pub fn from_shear_triple(x: Fp4, y: Fp4, z: Fp4) -> Self {
        let xy = x.mul(y);
        let yz = y.mul(z);
        let xyz = xy.mul(z);
        Self {
            a: Fp4::ONE.add(xy),
            b: x.add(z).add(xyz),
            c: y,
            d: Fp4::ONE.add(yz),
        }
    }

    #[inline]
    pub fn mul(self, rhs: Self) -> Self {
        Self {
            a: self.a.mul(rhs.a).add(self.b.mul(rhs.c)),
            b: self.a.mul(rhs.b).add(self.b.mul(rhs.d)),
            c: self.c.mul(rhs.a).add(self.d.mul(rhs.c)),
            d: self.c.mul(rhs.b).add(self.d.mul(rhs.d)),
        }
    }

    pub fn det(self) -> Fp4 {
        self.a.mul(self.d).sub(self.b.mul(self.c))
    }

    pub fn inv_sl2(self) -> Self {
        debug_assert_eq!(self.det(), Fp4::ONE);
        Self {
            a: self.d,
            b: self.b.neg(),
            c: self.c.neg(),
            d: self.a,
        }
    }

    pub fn to_limbs(self) -> [F; 16] {
        let a = self.a.to_limbs();
        let b = self.b.to_limbs();
        let c = self.c.to_limbs();
        let d = self.d.to_limbs();
        [
            a[0], a[1], a[2], a[3], b[0], b[1], b[2], b[3], c[0], c[1], c[2], c[3], d[0], d[1],
            d[2], d[3],
        ]
    }

    pub fn from_limbs(l: &[F]) -> Self {
        assert!(l.len() >= 16);
        Self {
            a: Fp4::from_limbs([l[0], l[1], l[2], l[3]]),
            b: Fp4::from_limbs([l[4], l[5], l[6], l[7]]),
            c: Fp4::from_limbs([l[8], l[9], l[10], l[11]]),
            d: Fp4::from_limbs([l[12], l[13], l[14], l[15]]),
        }
    }
}

/// Public statement proven for every PCD rope node: `(digest, count)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Statement {
    pub digest: MatSL2,
    pub count: u64,
}

impl Statement {
    /// Number of Goldilocks field elements in a serialized statement (16 matrix limbs + 1 count).
    pub const NUM_FIELDS: usize = 17;

    pub const EMPTY: Self = Self {
        digest: MatSL2::IDENTITY,
        count: 0,
    };

    pub fn checked_combine(self, right: Self) -> Option<Self> {
        Some(Self {
            digest: self.digest.mul(right.digest),
            count: self.count.checked_add(right.count)?,
        })
    }

    pub fn combine(self, right: Self) -> Self {
        self.checked_combine(right)
            .expect("statement count overflow")
    }

    pub fn to_fields(self) -> [F; Self::NUM_FIELDS] {
        let m = self.digest.to_limbs();
        let mut out = [F::ZERO; Self::NUM_FIELDS];
        out[..16].copy_from_slice(&m);
        out[16] = F::from_canonical_u64(self.count);
        out
    }

    /// Fallibly parse a `Statement` from the first 17 Goldilocks field elements of `slice`.
    pub fn try_from_fields(slice: &[F]) -> anyhow::Result<Self> {
        anyhow::ensure!(
            slice.len() >= Self::NUM_FIELDS,
            "statement requires at least {} field elements, got {}",
            Self::NUM_FIELDS,
            slice.len()
        );
        Ok(Self {
            digest: MatSL2::from_limbs(&slice[..16]),
            count: slice[16].to_canonical_u64(),
        })
    }

    pub fn from_fields(slice: &[F]) -> Self {
        Self::try_from_fields(slice).expect("statement requires at least 17 field elements")
    }
}

/// Hash arbitrary bytes into a 4-limb Goldilocks `LeafElem` via domain-separated Poseidon
/// (`[DOMAIN_BYTES_TO_LEAF, len, w0, ...]`, 4 bytes per limb).
pub fn bytes_to_leaf(data: &[u8]) -> LeafElem {
    let mut fields = Vec::with_capacity(data.len().div_ceil(4) + 2);
    fields.push(F::from_canonical_u64(DOMAIN_BYTES_TO_LEAF));
    fields.push(F::from_canonical_u64(data.len() as u64));
    for chunk in data.chunks(4) {
        let mut buf = [0u8; 4];
        buf[..chunk.len()].copy_from_slice(chunk);
        fields.push(F::from_canonical_u32(u32::from_le_bytes(buf)));
    }
    hash_n_to_hash_no_pad::<F, PoseidonPermutation<F>>(&fields).elements
}

/// Map a `LeafElem` to a uniform matrix in SL(2, F_{p^4}) via 3 domain-separated Poseidon calls
/// + the 3-multiplication shear-triple bijection.
pub fn leaf_matrix(elem: LeafElem) -> MatSL2 {
    let h = |domain_tag: u64| {
        let inp = [
            F::from_canonical_u64(domain_tag),
            elem[0],
            elem[1],
            elem[2],
            elem[3],
        ];
        Fp4::from_limbs(hash_n_to_hash_no_pad::<F, PoseidonPermutation<F>>(&inp).elements)
    };
    MatSL2::from_shear_triple(
        h(DOMAIN_LEAF_MAT_X),
        h(DOMAIN_LEAF_MAT_Y),
        h(DOMAIN_LEAF_MAT_Z),
    )
}

/// Convenience: map raw bytes directly to its SL(2, F_{p^4}) matrix.
pub fn element_matrix(data: &[u8]) -> MatSL2 {
    leaf_matrix(bytes_to_leaf(data))
}

/// Plain linear left-to-right hash of a sequence of elements (zero tree awareness).
/// Matches the root digest of any sharded PCD rope holding the same elements.
pub fn linear_hash(elements: &[LeafElem]) -> Statement {
    let mut acc = MatSL2::IDENTITY;
    for &e in elements {
        acc = acc.mul(leaf_matrix(e));
    }
    Statement {
        digest: acc,
        count: elements.len() as u64,
    }
}

// ---------------------------------------------------------------------------
// In-circuit Plonky2 gadgets for F_{p^4}, SL(2, F_{p^4}), and leaf_matrix
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
pub struct Fp4Target {
    pub even: ExtensionTarget<2>,
    pub odd: ExtensionTarget<2>,
}

impl Fp4Target {
    pub fn from_targets(t: [Target; 4]) -> Self {
        Self {
            even: ExtensionTarget([t[0], t[1]]),
            odd: ExtensionTarget([t[2], t[3]]),
        }
    }

    pub fn to_targets(self) -> [Target; 4] {
        [self.even.0[0], self.even.0[1], self.odd.0[0], self.odd.0[1]]
    }

    pub fn one(builder: &mut CircuitBuilder<F, 2>) -> Self {
        Self {
            even: builder.one_extension(),
            odd: builder.zero_extension(),
        }
    }

    pub fn add(builder: &mut CircuitBuilder<F, 2>, a: Self, b: Self) -> Self {
        Self {
            even: builder.add_extension(a.even, b.even),
            odd: builder.add_extension(a.odd, b.odd),
        }
    }

    pub fn sub(builder: &mut CircuitBuilder<F, 2>, a: Self, b: Self) -> Self {
        Self {
            even: builder.sub_extension(a.even, b.even),
            odd: builder.sub_extension(a.odd, b.odd),
        }
    }

    fn mul_by_u(builder: &mut CircuitBuilder<F, 2>, x: ExtensionTarget<2>) -> ExtensionTarget<2> {
        let scaled = builder.mul_const(F::from_canonical_u64(W_CONST), x.0[1]);
        ExtensionTarget([scaled, x.0[0]])
    }

    /// Karatsuba multiplication in F_{p^2}[W]/(W^2 - u): 3 `mul_extension` gates.
    pub fn mul(builder: &mut CircuitBuilder<F, 2>, a: Self, b: Self) -> Self {
        let t0 = builder.mul_extension(a.even, b.even);
        let t1 = builder.mul_extension(a.odd, b.odd);
        let a_sum = builder.add_extension(a.even, a.odd);
        let b_sum = builder.add_extension(b.even, b.odd);
        let t2 = builder.mul_extension(a_sum, b_sum);

        let u_t1 = Self::mul_by_u(builder, t1);
        let even = builder.add_extension(t0, u_t1);
        let t0_plus_t1 = builder.add_extension(t0, t1);
        let odd = builder.sub_extension(t2, t0_plus_t1);
        Self { even, odd }
    }

    pub fn select(
        builder: &mut CircuitBuilder<F, 2>,
        cond: BoolTarget,
        if_true: Self,
        if_false: Self,
    ) -> Self {
        Self {
            even: builder.select_ext(cond, if_true.even, if_false.even),
            odd: builder.select_ext(cond, if_true.odd, if_false.odd),
        }
    }
}

#[derive(Clone, Copy)]
pub struct MatSL2Target {
    pub a: Fp4Target,
    pub b: Fp4Target,
    pub c: Fp4Target,
    pub d: Fp4Target,
}

impl MatSL2Target {
    pub fn from_targets(t: &[Target]) -> Self {
        assert!(t.len() >= 16);
        Self {
            a: Fp4Target::from_targets([t[0], t[1], t[2], t[3]]),
            b: Fp4Target::from_targets([t[4], t[5], t[6], t[7]]),
            c: Fp4Target::from_targets([t[8], t[9], t[10], t[11]]),
            d: Fp4Target::from_targets([t[12], t[13], t[14], t[15]]),
        }
    }

    pub fn to_targets(self) -> [Target; 16] {
        let a = self.a.to_targets();
        let b = self.b.to_targets();
        let c = self.c.to_targets();
        let d = self.d.to_targets();
        [
            a[0], a[1], a[2], a[3], b[0], b[1], b[2], b[3], c[0], c[1], c[2], c[3], d[0], d[1],
            d[2], d[3],
        ]
    }

    /// 3-multiplication shear-triple bijection in-circuit.
    pub fn from_shear_triple(
        builder: &mut CircuitBuilder<F, 2>,
        x: Fp4Target,
        y: Fp4Target,
        z: Fp4Target,
    ) -> Self {
        let one = Fp4Target::one(builder);
        let xy = Fp4Target::mul(builder, x, y);
        let yz = Fp4Target::mul(builder, y, z);
        let xyz = Fp4Target::mul(builder, xy, z);
        let xz = Fp4Target::add(builder, x, z);
        Self {
            a: Fp4Target::add(builder, one, xy),
            b: Fp4Target::add(builder, xz, xyz),
            c: y,
            d: Fp4Target::add(builder, one, yz),
        }
    }

    /// In-circuit leaf_matrix(elem): 3 domain-separated Poseidon hashes + shear-triple bijection.
    pub fn from_leaf_elem(builder: &mut CircuitBuilder<F, 2>, elem: [Target; 4]) -> Self {
        let mut h = |domain_tag: u64| {
            let tag_t = builder.constant(F::from_canonical_u64(domain_tag));
            let out = builder.hash_n_to_hash_no_pad::<PoseidonHash>(vec![
                tag_t, elem[0], elem[1], elem[2], elem[3],
            ]);
            Fp4Target::from_targets(out.elements)
        };
        let x = h(DOMAIN_LEAF_MAT_X);
        let y = h(DOMAIN_LEAF_MAT_Y);
        let z = h(DOMAIN_LEAF_MAT_Z);
        Self::from_shear_triple(builder, x, y, z)
    }

    /// 2×2 matrix multiply in SL(2, F_{p^4}): 24 `mul_extension` gates.
    pub fn mul(builder: &mut CircuitBuilder<F, 2>, l: Self, r: Self) -> Self {
        let aa = Fp4Target::mul(builder, l.a, r.a);
        let bc = Fp4Target::mul(builder, l.b, r.c);
        let ab = Fp4Target::mul(builder, l.a, r.b);
        let bd = Fp4Target::mul(builder, l.b, r.d);
        let ca = Fp4Target::mul(builder, l.c, r.a);
        let dc = Fp4Target::mul(builder, l.d, r.c);
        let cb = Fp4Target::mul(builder, l.c, r.b);
        let dd = Fp4Target::mul(builder, l.d, r.d);
        Self {
            a: Fp4Target::add(builder, aa, bc),
            b: Fp4Target::add(builder, ab, bd),
            c: Fp4Target::add(builder, ca, dc),
            d: Fp4Target::add(builder, cb, dd),
        }
    }

    pub fn select(
        builder: &mut CircuitBuilder<F, 2>,
        cond: BoolTarget,
        if_true: Self,
        if_false: Self,
    ) -> Self {
        Self {
            a: Fp4Target::select(builder, cond, if_true.a, if_false.a),
            b: Fp4Target::select(builder, cond, if_true.b, if_false.b),
            c: Fp4Target::select(builder, cond, if_true.c, if_false.c),
            d: Fp4Target::select(builder, cond, if_true.d, if_false.d),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fp4_field_and_sl2_identities() {
        let a = Fp4::from_limbs([
            F::from_canonical_u64(11),
            F::from_canonical_u64(23),
            F::from_canonical_u64(37),
            F::from_canonical_u64(53),
        ]);
        let b = Fp4::from_limbs([
            F::from_canonical_u64(71),
            F::from_canonical_u64(89),
            F::from_canonical_u64(101),
            F::from_canonical_u64(127),
        ]);
        let c = Fp4::from_limbs([
            F::from_canonical_u64(131),
            F::from_canonical_u64(149),
            F::from_canonical_u64(163),
            F::from_canonical_u64(179),
        ]);
        assert_eq!(a.mul(b), b.mul(a));
        assert_eq!(a.mul(b.add(c)), a.mul(b).add(a.mul(c)));
        assert_eq!(a.mul(Fp4::ONE), a);

        let m1 = element_matrix(b"hello");
        let m2 = element_matrix(b"world");
        assert_eq!(m1.det(), Fp4::ONE);
        assert_eq!(m2.det(), Fp4::ONE);
        assert_eq!(m1.mul(m1.inv_sl2()), MatSL2::IDENTITY);
        assert_ne!(m1.mul(m2), m2.mul(m1));
    }

    #[test]
    fn statement_try_from_fields_rejects_short_slices() {
        let stmt = Statement {
            digest: element_matrix(b"sample"),
            count: 42,
        };
        let fields = stmt.to_fields();
        for len in [0usize, 1, 8, 16] {
            assert!(Statement::try_from_fields(&fields[..len]).is_err());
        }
        assert_eq!(Statement::try_from_fields(&fields).unwrap(), stmt);
        let mut extended = fields.to_vec();
        extended.push(F::from_canonical_u64(999));
        assert_eq!(Statement::try_from_fields(&extended).unwrap(), stmt);
    }

    #[test]
    fn poseidon_domain_separation_no_overlap_on_zero_inputs() {
        let zero_elem = [F::ZERO; 4];
        let zero_mat = leaf_matrix(zero_elem);
        // Previously bytes_to_leaf(b"") == h(0)(zero_elem) and bytes_to_leaf(&[0]) == h(1)(zero_elem).
        let empty_leaf = bytes_to_leaf(b"");
        let one_zero_leaf = bytes_to_leaf(&[0]);
        let two_zero_leaf = bytes_to_leaf(&[0, 0]);
        assert_ne!(Fp4::from_limbs(empty_leaf), zero_mat.c);
        assert_ne!(Fp4::from_limbs(one_zero_leaf), zero_mat.c);
        assert_ne!(Fp4::from_limbs(two_zero_leaf), zero_mat.c);

        // Also check direct hash outputs of all four domain tags differ on all-zero payloads.
        let h_tag = |tag: u64| {
            hash_n_to_hash_no_pad::<F, PoseidonPermutation<F>>(&[
                F::from_canonical_u64(tag),
                F::ZERO,
                F::ZERO,
                F::ZERO,
                F::ZERO,
            ])
            .elements
        };
        let hx = h_tag(DOMAIN_LEAF_MAT_X);
        let hy = h_tag(DOMAIN_LEAF_MAT_Y);
        let hz = h_tag(DOMAIN_LEAF_MAT_Z);
        assert_ne!(empty_leaf, hx);
        assert_ne!(empty_leaf, hy);
        assert_ne!(empty_leaf, hz);
        assert_ne!(one_zero_leaf, hx);
        assert_ne!(one_zero_leaf, hy);
        assert_ne!(one_zero_leaf, hz);
        assert_ne!(hx, hy);
        assert_ne!(hy, hz);
        assert_ne!(hx, hz);
    }
}
