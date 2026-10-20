//! Carry-less multiply wrappers.
//!
//! # Safety
//!
//! This is the **only** module in the crate that may contain `unsafe`. All `unsafe`
//! blocks call architecture intrinsics (`_mm_clmulepi64_si128` / `vmull_p64`) after
//! runtime feature detection. Callers use the safe [`clmul64`] API. Intrinsic and
//! software paths are cross-checked in unit tests.

#![allow(unsafe_code)]

/// Carry-less product of two 64-bit polynomials → 128-bit polynomial (no reduction).
#[inline(always)]
pub fn clmul64(a: u64, b: u64) -> u128 {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::is_x86_feature_detected!("pclmulqdq") {
            // SAFETY: pclmulqdq feature bit checked above.
            return unsafe { clmul64_pclmul(a, b) };
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        // `pmull` is available when the `aes` crypto extensions are present.
        if std::arch::is_aarch64_feature_detected!("aes") {
            // SAFETY: aes/pmull feature bit checked above.
            return unsafe { clmul64_pmull(a, b) };
        }
    }
    clmul64_soft(a, b)
}

/// Portable software carry-less multiply (bit-serial reference).
#[inline(always)]
pub fn clmul64_soft(a: u64, b: u64) -> u128 {
    let mut r: u128 = 0;
    let mut aa: u128 = a as u128;
    let mut bb = b;
    while bb != 0 {
        if bb & 1 != 0 {
            r ^= aa;
        }
        aa <<= 1;
        bb >>= 1;
    }
    r
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "pclmulqdq")]
unsafe fn clmul64_pclmul(a: u64, b: u64) -> u128 {
    #[cfg(target_arch = "x86")]
    use core::arch::x86::{
        _mm_clmulepi64_si128, _mm_cvtsi128_si64, _mm_cvtsi64_si128, _mm_extract_epi64,
    };
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64::{
        _mm_clmulepi64_si128, _mm_cvtsi128_si64, _mm_cvtsi64_si128, _mm_extract_epi64,
    };
    let p = _mm_clmulepi64_si128(_mm_cvtsi64_si128(a as i64), _mm_cvtsi64_si128(b as i64), 0);
    let lo = _mm_cvtsi128_si64(p) as u64;
    let hi = _mm_extract_epi64(p, 1) as u64;
    ((hi as u128) << 64) | lo as u128
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "aes")]
unsafe fn clmul64_pmull(a: u64, b: u64) -> u128 {
    use core::arch::aarch64::{vgetq_lane_u64, vmull_p64, vreinterpretq_u64_p128};
    // vmull_p64: polynomial multiply of two u64 → u128 polynomial
    let p = vmull_p64(a, b);
    let v = vreinterpretq_u64_p128(p);
    let lo = vgetq_lane_u64(v, 0);
    let hi = vgetq_lane_u64(v, 1);
    ((hi as u128) << 64) | lo as u128
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    #[test]
    fn soft_matches_intrinsic_randomized() {
        let mut rng = StdRng::seed_from_u64(0xc1_u64);
        for _ in 0..10_000 {
            let a = rng.gen::<u64>();
            let b = rng.gen::<u64>();
            let soft = clmul64_soft(a, b);
            let fast = clmul64(a, b);
            assert_eq!(soft, fast, "mismatch a={a:#x} b={b:#x}");
        }
    }

    #[test]
    fn soft_edge_cases() {
        assert_eq!(clmul64_soft(0, 0), 0);
        assert_eq!(clmul64_soft(1, 1), 1);
        assert_eq!(clmul64_soft(u64::MAX, 1), u64::MAX as u128);
        assert_eq!(clmul64(0x1, 0x2), clmul64_soft(0x1, 0x2));
    }
}
