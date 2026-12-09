//! Carry-less multiply and GF(2^64) matrix kernels using SIMD intrinsics.
//!
//! # Safety
//!
//! This is the **only** module in the crate that may contain `unsafe`. Intrinsics run only
//! after runtime feature detection. Portable software fallbacks implement the same math.
//! Callers elsewhere stay `deny(unsafe_code)`.

#![allow(unsafe_code)]
#![allow(clippy::needless_return, clippy::unnecessary_cast)]

use std::sync::OnceLock;

/// Minimum slice length to use 4-lane associative chunking.
const PARALLEL_THRESHOLD: usize = 256;

/// Which CLMUL backend is live on this process.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Backend {
    /// x86_64 PCLMULQDQ+SSE4.1 (or aarch64 PMULL).
    Hardware,
    /// Bit-serial software.
    Software,
}

fn backend() -> Backend {
    static B: OnceLock<Backend> = OnceLock::new();
    *B.get_or_init(|| {
        // 64-bit GPR <-> XMM intrinsics (_mm_cvtsi64_si128, _mm_extract_epi64) are x86_64-only.
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("pclmulqdq") && std::is_x86_feature_detected!("sse4.1")
            {
                return Backend::Hardware;
            }
        }
        #[cfg(target_arch = "aarch64")]
        {
            if std::arch::is_aarch64_feature_detected!("aes") {
                return Backend::Hardware;
            }
        }
        Backend::Software
    })
}

/// Report which CLMUL path is in use (for benches / diagnostics).
pub fn active_backend() -> Backend {
    backend()
}

/// Carry-less product of two 64-bit polynomials → 128-bit polynomial (no reduction).
#[inline(always)]
pub fn clmul64(a: u64, b: u64) -> u128 {
    match backend() {
        Backend::Hardware => {
            #[cfg(target_arch = "x86_64")]
            // SAFETY: backend() verified pclmulqdq + sse4.1.
            unsafe {
                return clmul64_pclmul(a, b);
            }
            #[cfg(target_arch = "aarch64")]
            // SAFETY: backend() verified aes/pmull.
            unsafe {
                return clmul64_pmull(a, b);
            }
            #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
            {
                clmul64_soft(a, b)
            }
        }
        Backend::Software => clmul64_soft(a, b),
    }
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

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1")]
unsafe fn clmul64_pclmul(a: u64, b: u64) -> u128 {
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
    use core::arch::aarch64::vmull_p64;
    vmull_p64(a, b) as u128
}

// ---------------------------------------------------------------------------
// GF(2^64) lazy matmul — row-major [a, b, c, d] as four u64
// ---------------------------------------------------------------------------

/// Reduce degree-<128 poly mod x^64+x^4+x^3+x+1.
#[inline(always)]
pub fn gf64_reduce(hi: u64, lo: u64) -> u64 {
    let t = (hi >> 63) ^ (hi >> 61) ^ (hi >> 60);
    let mut out = lo ^ hi ^ (hi << 1) ^ (hi << 3) ^ (hi << 4);
    out ^= t ^ (t << 1) ^ (t << 3) ^ (t << 4);
    out
}

#[inline(always)]
fn gf64_reduce_u128(p: u128) -> u64 {
    gf64_reduce((p >> 64) as u64, p as u64)
}

/// Lazy 2×2 matmul over GF(2^64): 8 clmul + 4 xor + 4 reduce.
#[inline(always)]
pub fn gf64_mat_mul(x: &[u64; 4], y: &[u64; 4]) -> [u64; 4] {
    match backend() {
        Backend::Hardware => {
            #[cfg(target_arch = "x86_64")]
            // SAFETY: backend() verified pclmulqdq + sse4.1.
            unsafe {
                return gf64_mat_mul_pclmul(x, y);
            }
            #[cfg(target_arch = "aarch64")]
            // SAFETY: backend() verified aes/pmull.
            unsafe {
                return gf64_mat_mul_pmull(x, y);
            }
            #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
            {
                gf64_mat_mul_via_clmul(x, y, clmul64)
            }
        }
        Backend::Software => gf64_mat_mul_soft(x, y),
    }
}

#[inline(always)]
fn gf64_mat_mul_via_clmul(x: &[u64; 4], y: &[u64; 4], clm: fn(u64, u64) -> u128) -> [u64; 4] {
    [
        gf64_reduce_u128(clm(x[0], y[0]) ^ clm(x[1], y[2])),
        gf64_reduce_u128(clm(x[0], y[1]) ^ clm(x[1], y[3])),
        gf64_reduce_u128(clm(x[2], y[0]) ^ clm(x[3], y[2])),
        gf64_reduce_u128(clm(x[2], y[1]) ^ clm(x[3], y[3])),
    ]
}

#[inline(always)]
fn gf64_mat_mul_soft(x: &[u64; 4], y: &[u64; 4]) -> [u64; 4] {
    gf64_mat_mul_via_clmul(x, y, clmul64_soft)
}

/// Multiply two GF(2^64) 2×2 matrices held as pairs of XMM row vectors:
/// `x0 = [a, b]`, `x1 = [c, d]`, `y0 = [e, f]`, `y1 = [g, h]`.
/// Reduces two entries per row simultaneously in XMM using factored shift-XOR mod
/// x^64+x^4+x^3+x+1 (zero XMM<->GPR transfers, zero extra clmuls).
/// Expanded inline inside `#[target_feature(enable = "pclmulqdq", enable = "sse4.1")]` callers.
#[cfg(target_arch = "x86_64")]
macro_rules! gf64_mul_rows_xmm {
    ($x0:expr, $x1:expr, $y0:expr, $y1:expr) => {{
        let x0 = $x0;
        let x1 = $x1;
        let y0 = $y0;
        let y1 = $y1;

        macro_rules! red64_pair_xmm {
            ($pa:expr, $pb:expr) => {{
                let lo = _mm_unpacklo_epi64($pa, $pb);
                let hi = _mm_unpackhi_epi64($pa, $pb);
                let t = _mm_xor_si128(
                    _mm_srli_epi64(hi, 63),
                    _mm_xor_si128(_mm_srli_epi64(hi, 61), _mm_srli_epi64(hi, 60)),
                );
                let u = _mm_xor_si128(hi, t);
                let u1 = _mm_slli_epi64(u, 1);
                let u3 = _mm_slli_epi64(u, 3);
                let u4 = _mm_slli_epi64(u, 4);
                _mm_xor_si128(
                    _mm_xor_si128(lo, u),
                    _mm_xor_si128(u1, _mm_xor_si128(u3, u4)),
                )
            }};
        }

        let pa = _mm_xor_si128(
            _mm_clmulepi64_si128(x0, y0, 0x00),
            _mm_clmulepi64_si128(x0, y1, 0x01),
        );
        let pb = _mm_xor_si128(
            _mm_clmulepi64_si128(x0, y0, 0x10),
            _mm_clmulepi64_si128(x0, y1, 0x11),
        );
        let pc = _mm_xor_si128(
            _mm_clmulepi64_si128(x1, y0, 0x00),
            _mm_clmulepi64_si128(x1, y1, 0x01),
        );
        let pd = _mm_xor_si128(
            _mm_clmulepi64_si128(x1, y0, 0x10),
            _mm_clmulepi64_si128(x1, y1, 0x11),
        );
        (red64_pair_xmm!(pa, pb), red64_pair_xmm!(pc, pd))
    }};
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1")]
unsafe fn gf64_mat_mul_pclmul(x: &[u64; 4], y: &[u64; 4]) -> [u64; 4] {
    use core::arch::x86_64::*;

    let x0 = _mm_loadu_si128(x.as_ptr() as *const __m128i);
    let x1 = _mm_loadu_si128(x.as_ptr().add(2) as *const __m128i);
    let y0 = _mm_loadu_si128(y.as_ptr() as *const __m128i);
    let y1 = _mm_loadu_si128(y.as_ptr().add(2) as *const __m128i);
    let (r0, r1) = gf64_mul_rows_xmm!(x0, x1, y0, y1);
    [
        _mm_cvtsi128_si64(r0) as u64,
        _mm_extract_epi64(r0, 1) as u64,
        _mm_cvtsi128_si64(r1) as u64,
        _mm_extract_epi64(r1, 1) as u64,
    ]
}

/// One-shot hash loop for gf2e64. Dispatches once; the byte loop runs inside a
/// `target_feature` function so matmuls inline.
#[inline(never)]
pub fn gf64_hash_bytes(table: &[[u64; 4]; 256], data: &[u8]) -> [u64; 4] {
    let mut acc = [1u64, 0, 0, 1];
    gf64_absorb(&mut acc, table, data);
    acc
}

/// Absorb `data` into a running gf2e64 accumulator (dispatches once per call).
#[inline(never)]
pub fn gf64_absorb(acc: &mut [u64; 4], table: &[[u64; 4]; 256], data: &[u8]) {
    if data.is_empty() {
        return;
    }
    match backend() {
        Backend::Hardware => {
            #[cfg(target_arch = "x86_64")]
            // SAFETY: backend() verified pclmulqdq + sse4.1.
            unsafe {
                gf64_absorb_pclmul(acc, table, data);
                return;
            }
            #[cfg(target_arch = "aarch64")]
            // SAFETY: backend() verified aes/pmull.
            unsafe {
                gf64_absorb_pmull(acc, table, data);
                return;
            }
            #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
            gf64_absorb_portable(acc, table, data, clmul64);
        }
        Backend::Software => gf64_absorb_portable(acc, table, data, clmul64_soft),
    }
}

#[inline(never)]
fn gf64_absorb_portable(
    acc: &mut [u64; 4],
    table: &[[u64; 4]; 256],
    data: &[u8],
    clm: fn(u64, u64) -> u128,
) {
    let mut a = *acc;
    for &b in data {
        a = gf64_mat_mul_via_clmul(&a, &table[b as usize], clm);
    }
    *acc = a;
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1")]
unsafe fn gf64_absorb_pclmul(acc: &mut [u64; 4], table: &[[u64; 4]; 256], data: &[u8]) {
    use core::arch::x86_64::*;

    let base = table.as_ptr() as *const __m128i;
    let mut a0 = _mm_loadu_si128(acc.as_ptr() as *const __m128i);
    let mut a1 = _mm_loadu_si128(acc.as_ptr().add(2) as *const __m128i);

    if data.len() >= PARALLEL_THRESHOLD {
        // 4 independent lanes break the PCLMULQDQ loop-carried latency chain
        // while remaining bit-identical by associativity.
        let q = data.len() / 4;
        let p0 = data.as_ptr();
        let p1 = p0.add(q);
        let p2 = p1.add(q);
        let p3 = p2.add(q);

        let id0 = _mm_set_epi64x(0, 1);
        let id1 = _mm_set_epi64x(1, 0);
        let (mut b0, mut b1) = (id0, id1);
        let (mut c0, mut c1) = (id0, id1);
        let (mut d0, mut d1) = (id0, id1);

        let mut i = 0usize;
        while i < q {
            let y0p = base.add((*p0.add(i) as usize) << 1);
            let y1p = base.add((*p1.add(i) as usize) << 1);
            let y2p = base.add((*p2.add(i) as usize) << 1);
            let y3p = base.add((*p3.add(i) as usize) << 1);

            (a0, a1) =
                gf64_mul_rows_xmm!(a0, a1, _mm_loadu_si128(y0p), _mm_loadu_si128(y0p.add(1)));
            (b0, b1) =
                gf64_mul_rows_xmm!(b0, b1, _mm_loadu_si128(y1p), _mm_loadu_si128(y1p.add(1)));
            (c0, c1) =
                gf64_mul_rows_xmm!(c0, c1, _mm_loadu_si128(y2p), _mm_loadu_si128(y2p.add(1)));
            (d0, d1) =
                gf64_mul_rows_xmm!(d0, d1, _mm_loadu_si128(y3p), _mm_loadu_si128(y3p.add(1)));
            i += 1;
        }
        // Remaining 0..3 bytes at the tail of lane 3.
        for &byte in &data[q * 4..] {
            let yp = base.add((byte as usize) << 1);
            (d0, d1) = gf64_mul_rows_xmm!(d0, d1, _mm_loadu_si128(yp), _mm_loadu_si128(yp.add(1)));
        }
        let (ab0, ab1) = gf64_mul_rows_xmm!(a0, a1, b0, b1);
        let (cd0, cd1) = gf64_mul_rows_xmm!(c0, c1, d0, d1);
        (a0, a1) = gf64_mul_rows_xmm!(ab0, ab1, cd0, cd1);
    } else {
        for &byte in data {
            let yp = base.add((byte as usize) << 1);
            (a0, a1) = gf64_mul_rows_xmm!(a0, a1, _mm_loadu_si128(yp), _mm_loadu_si128(yp.add(1)));
        }
    }

    *acc = [
        _mm_cvtsi128_si64(a0) as u64,
        _mm_extract_epi64(a0, 1) as u64,
        _mm_cvtsi128_si64(a1) as u64,
        _mm_extract_epi64(a1, 1) as u64,
    ];
}

#[cfg(target_arch = "aarch64")]
macro_rules! gf64_mul_pmull_inline {
    ($x:expr, $y:expr) => {{
        let x = $x;
        let y = $y;
        [
            gf64_reduce_u128((vmull_p64(x[0], y[0]) ^ vmull_p64(x[1], y[2])) as u128),
            gf64_reduce_u128((vmull_p64(x[0], y[1]) ^ vmull_p64(x[1], y[3])) as u128),
            gf64_reduce_u128((vmull_p64(x[2], y[0]) ^ vmull_p64(x[3], y[2])) as u128),
            gf64_reduce_u128((vmull_p64(x[2], y[1]) ^ vmull_p64(x[3], y[3])) as u128),
        ]
    }};
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "aes")]
unsafe fn gf64_mat_mul_pmull(x: &[u64; 4], y: &[u64; 4]) -> [u64; 4] {
    use core::arch::aarch64::vmull_p64;
    gf64_mul_pmull_inline!(*x, *y)
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "aes")]
unsafe fn gf64_absorb_pmull(acc: &mut [u64; 4], table: &[[u64; 4]; 256], data: &[u8]) {
    use core::arch::aarch64::vmull_p64;

    let mut a = *acc;
    if data.len() >= PARALLEL_THRESHOLD {
        // 4 independent lanes break the PMULL loop-carried latency chain
        // while remaining bit-identical by associativity.
        let q = data.len() / 4;
        let p0 = data.as_ptr();
        let p1 = p0.add(q);
        let p2 = p1.add(q);
        let p3 = p2.add(q);

        let id = [1u64, 0, 0, 1];
        let mut b = id;
        let mut c = id;
        let mut d = id;

        let mut i = 0usize;
        while i < q {
            let y0 = table[*p0.add(i) as usize];
            let y1 = table[*p1.add(i) as usize];
            let y2 = table[*p2.add(i) as usize];
            let y3 = table[*p3.add(i) as usize];

            a = gf64_mul_pmull_inline!(a, y0);
            b = gf64_mul_pmull_inline!(b, y1);
            c = gf64_mul_pmull_inline!(c, y2);
            d = gf64_mul_pmull_inline!(d, y3);
            i += 1;
        }
        // Remaining 0..3 bytes at the tail of lane 3.
        for &byte in &data[q * 4..] {
            d = gf64_mul_pmull_inline!(d, table[byte as usize]);
        }
        let ab = gf64_mul_pmull_inline!(a, b);
        let cd = gf64_mul_pmull_inline!(c, d);
        a = gf64_mul_pmull_inline!(ab, cd);
    } else {
        for &byte in data {
            a = gf64_mul_pmull_inline!(a, table[byte as usize]);
        }
    }
    *acc = a;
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
            assert_eq!(clmul64_soft(a, b), clmul64(a, b));
        }
    }

    #[test]
    fn soft_edge_cases() {
        assert_eq!(clmul64_soft(0, 0), 0);
        assert_eq!(clmul64_soft(1, 1), 1);
        assert_eq!(clmul64(0x1, 0x2), clmul64_soft(0x1, 0x2));
    }

    #[test]
    fn gf64_mat_mul_matches_soft() {
        let mut rng = StdRng::seed_from_u64(64);
        for _ in 0..500 {
            let mut x = [0u64; 4];
            let mut y = [0u64; 4];
            for e in x.iter_mut().chain(y.iter_mut()) {
                *e = rng.gen();
            }
            let hw = gf64_mat_mul(&x, &y);
            let sw = gf64_mat_mul_soft(&x, &y);
            assert_eq!(hw, sw);
        }
    }

    #[test]
    fn chunked_absorb_matches_portable_all_tail_lengths() {
        let mut rng = StdRng::seed_from_u64(2026);
        let mut t64 = [[0u64; 4]; 256];
        for m in &mut t64 {
            for e in m.iter_mut() {
                *e = rng.gen();
            }
        }
        for len in [0usize, 1, 7, 255, 256, 257, 258, 259, 260, 1023, 1025] {
            let data: Vec<u8> = (0..len).map(|i| (i * 37 + 11) as u8).collect();
            let mut acc64_sw = [1u64, 0, 0, 1];
            gf64_absorb_portable(&mut acc64_sw, &t64, &data, clmul64_soft);
            assert_eq!(gf64_hash_bytes(&t64, &data), acc64_sw, "gf64 len={len}");
        }
    }

    #[test]
    fn backend_is_hardware_on_this_ci_box() {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("pclmulqdq") && std::is_x86_feature_detected!("sse4.1")
            {
                assert_eq!(active_backend(), Backend::Hardware);
            }
        }
    }
}
