//! Carry-less multiply and field/matrix kernels that need SIMD intrinsics.
//!
//! # Safety
//!
//! This is the **only** module in the crate that may contain `unsafe`. Intrinsics run only
//! after runtime feature detection. Portable software fallbacks implement the same math.
//! Callers elsewhere stay `forbid`/`deny(unsafe_code)`.

#![allow(unsafe_code)]
#![allow(clippy::needless_return, clippy::unnecessary_cast)]

use std::sync::OnceLock;

/// Which CLMUL backend is live on this process.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Backend {
    /// x86_64 PCLMULQDQ (or aarch64 PMULL).
    Hardware,
    /// Bit-serial software.
    Software,
}

fn backend() -> Backend {
    static B: OnceLock<Backend> = OnceLock::new();
    *B.get_or_init(|| {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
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
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            // SAFETY: backend() verified pclmulqdq.
            unsafe {
                return clmul64_pclmul(a, b);
            }
            #[cfg(target_arch = "aarch64")]
            // SAFETY: backend() verified aes/pmull.
            unsafe {
                return clmul64_pmull(a, b);
            }
            #[cfg(not(any(target_arch = "x86", target_arch = "x86_64", target_arch = "aarch64")))]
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

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1")]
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
    use core::arch::aarch64::vmull_p64;
    // Returns poly128_t (= u128 on this target).
    vmull_p64(a, b) as u128
}

// ---------------------------------------------------------------------------
// GF(2^64) lazy matmul — mirrors gf64.c
// Matrix is row-major [a,b,c,d] as four u64.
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
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            // SAFETY: backend() verified pclmulqdq.
            unsafe {
                return gf64_mat_mul_pclmul(x, y);
            }
            #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
            {
                // aarch64 (PMULL) or other: use clmul64() which dispatches to hardware.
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

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1")]
unsafe fn gf64_mat_mul_pclmul(x: &[u64; 4], y: &[u64; 4]) -> [u64; 4] {
    #[cfg(target_arch = "x86")]
    use core::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64::*;

    #[inline(always)]
    unsafe fn clm(a: u64, b: u64) -> __m128i {
        _mm_clmulepi64_si128(_mm_cvtsi64_si128(a as i64), _mm_cvtsi64_si128(b as i64), 0)
    }
    #[inline(always)]
    unsafe fn red(p: __m128i) -> u64 {
        gf64_reduce(_mm_extract_epi64(p, 1) as u64, _mm_cvtsi128_si64(p) as u64)
    }

    let a = red(_mm_xor_si128(clm(x[0], y[0]), clm(x[1], y[2])));
    let b = red(_mm_xor_si128(clm(x[0], y[1]), clm(x[1], y[3])));
    let c = red(_mm_xor_si128(clm(x[2], y[0]), clm(x[3], y[2])));
    let d = red(_mm_xor_si128(clm(x[2], y[1]), clm(x[3], y[3])));
    [a, b, c, d]
}

// ---------------------------------------------------------------------------
// GF(2^127) — element = [lo, hi] with bit 127 of hi clear. Matches fields.h.
// ---------------------------------------------------------------------------

/// Lazy 2×2 matmul over GF(2^127): Karatsuba-3 clmul per entry, reduce once per entry.
#[inline(always)]
pub fn gf127_mat_mul(x: &[[u64; 2]; 4], y: &[[u64; 2]; 4]) -> [[u64; 2]; 4] {
    match backend() {
        Backend::Hardware => {
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            {
                if std::is_x86_feature_detected!("avx2") {
                    // SAFETY: avx2 + pclmul (backend).
                    return unsafe { gf127_mat_mul_pclmul(x, y) };
                }
            }
            gf127_mat_mul_via_clmul(x, y, clmul64)
        }
        Backend::Software => gf127_mat_mul_soft(x, y),
    }
}

#[inline(always)]
fn gf127_mulu_with(a: [u64; 2], b: [u64; 2], clm: fn(u64, u64) -> u128) -> (u128, u128) {
    let l = clm(a[0], b[0]);
    let h = clm(a[1], b[1]);
    let m = clm(a[0] ^ a[1], b[0] ^ b[1]) ^ l ^ h;
    let lo = l ^ ((m as u64 as u128) << 64);
    let hi = h ^ (m >> 64);
    (lo, hi)
}

#[inline(always)]
fn gf127_red_soft(lo: u128, hi: u128) -> [u64; 2] {
    let p0 = lo as u64;
    let p1 = (lo >> 64) as u64;
    let p2 = hi as u64;
    let p3 = (hi >> 64) as u64;
    let h0 = (p1 >> 63) | (p2 << 1);
    let h1 = (p2 >> 63) | (p3 << 1);
    let r0 = p0 ^ h0 ^ (h0 << 1);
    let r1 = (p1 & 0x7fff_ffff_ffff_ffff) ^ h1 ^ (h1 << 1) ^ (h0 >> 63);
    [r0, r1]
}

fn gf127_mat_mul_via_clmul(
    x: &[[u64; 2]; 4],
    y: &[[u64; 2]; 4],
    clm: fn(u64, u64) -> u128,
) -> [[u64; 2]; 4] {
    let entry = |i0: usize, i1: usize, j0: usize, j1: usize| {
        let (l0, h0) = gf127_mulu_with(x[i0], y[j0], clm);
        let (l1, h1) = gf127_mulu_with(x[i1], y[j1], clm);
        gf127_red_soft(l0 ^ l1, h0 ^ h1)
    };
    [
        entry(0, 1, 0, 2),
        entry(0, 1, 1, 3),
        entry(2, 3, 0, 2),
        entry(2, 3, 1, 3),
    ]
}

fn gf127_mat_mul_soft(x: &[[u64; 2]; 4], y: &[[u64; 2]; 4]) -> [[u64; 2]; 4] {
    gf127_mat_mul_via_clmul(x, y, clmul64_soft)
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1", enable = "avx2")]
unsafe fn gf127_mat_mul_pclmul(x: &[[u64; 2]; 4], y: &[[u64; 2]; 4]) -> [[u64; 2]; 4] {
    #[cfg(target_arch = "x86")]
    use core::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64::*;

    #[inline(always)]
    unsafe fn load(e: [u64; 2]) -> __m128i {
        _mm_set_epi64x(e[1] as i64, e[0] as i64)
    }
    #[inline(always)]
    unsafe fn store(v: __m128i) -> [u64; 2] {
        [_mm_cvtsi128_si64(v) as u64, _mm_extract_epi64(v, 1) as u64]
    }
    #[inline(always)]
    unsafe fn mulu(a: __m128i, b: __m128i) -> (__m128i, __m128i) {
        let l = _mm_clmulepi64_si128(a, b, 0x00);
        let h = _mm_clmulepi64_si128(a, b, 0x11);
        let as_ = _mm_xor_si128(a, _mm_srli_si128(a, 8));
        let bs = _mm_xor_si128(b, _mm_srli_si128(b, 8));
        let m = _mm_xor_si128(_mm_xor_si128(_mm_clmulepi64_si128(as_, bs, 0x00), l), h);
        (
            _mm_xor_si128(l, _mm_slli_si128(m, 8)),
            _mm_xor_si128(h, _mm_srli_si128(m, 8)),
        )
    }
    /// Lazy reduction mod x^127+x+1 entirely in XMM.
    #[inline(always)]
    unsafe fn red(lo: __m128i, hi: __m128i) -> __m128i {
        // H = P >> 127: mid=[p1,p2] → h=[(p1>>63)|(p2<<1), (p2>>63)|(p3<<1)]
        let mid = _mm_alignr_epi8(hi, lo, 8);
        let h = _mm_or_si128(_mm_srli_epi64(mid, 63), _mm_slli_epi64(hi, 1));
        let h_shl1 = _mm_slli_epi64(h, 1);
        let mask = _mm_set_epi64x(0x7fff_ffff_ffff_ffffu64 as i64, -1);
        let r = _mm_xor_si128(_mm_and_si128(lo, mask), _mm_xor_si128(h, h_shl1));
        // r1 ^= h0 >> 63
        _mm_xor_si128(r, _mm_slli_si128(_mm_srli_epi64(h, 63), 8))
    }
    #[inline(always)]
    unsafe fn entry(xa: __m128i, xb: __m128i, ye: __m128i, yg: __m128i) -> [u64; 2] {
        let (l0, h0) = mulu(xa, ye);
        let (l1, h1) = mulu(xb, yg);
        store(red(_mm_xor_si128(l0, l1), _mm_xor_si128(h0, h1)))
    }

    let x0 = load(x[0]);
    let x1 = load(x[1]);
    let x2 = load(x[2]);
    let x3 = load(x[3]);
    let y0 = load(y[0]);
    let y1 = load(y[1]);
    let y2 = load(y[2]);
    let y3 = load(y[3]);
    [
        entry(x0, x1, y0, y2),
        entry(x0, x1, y1, y3),
        entry(x2, x3, y0, y2),
        entry(x2, x3, y1, y3),
    ]
}

/// One-shot hash loop for gf2e64. Dispatches once; the byte loop runs inside a
/// `target_feature` function so matmuls inline (they cannot inline across the feature boundary).
#[inline(never)]
pub fn gf64_hash_bytes(table: &[[u64; 4]; 256], data: &[u8]) -> [u64; 4] {
    match backend() {
        Backend::Hardware => {
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            // SAFETY: backend() verified pclmulqdq (+ sse4.1 assumed with it on all such CPUs we care about;
            // we also require sse4.1 in the target_feature set and check it below).
            {
                if std::is_x86_feature_detected!("sse4.1") {
                    return unsafe { gf64_hash_bytes_pclmul(table, data) };
                }
            }
            gf64_hash_bytes_portable(table, data, clmul64)
        }
        Backend::Software => gf64_hash_bytes_portable(table, data, clmul64_soft),
    }
}

#[inline(never)]
fn gf64_hash_bytes_portable(
    table: &[[u64; 4]; 256],
    data: &[u8],
    clm: fn(u64, u64) -> u128,
) -> [u64; 4] {
    let mut acc = [1u64, 0, 0, 1];
    for &b in data {
        acc = gf64_mat_mul_via_clmul(&acc, &table[b as usize], clm);
    }
    acc
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1")]
unsafe fn gf64_hash_bytes_pclmul(table: &[[u64; 4]; 256], data: &[u8]) -> [u64; 4] {
    let mut acc = [1u64, 0, 0, 1];
    for &b in data {
        // SAFETY: b: u8 indexes 0..255 into a 256-entry table.
        acc = gf64_mat_mul_pclmul(&acc, table.get_unchecked(b as usize));
    }
    acc
}

/// One-shot hash loop for gf2e127 (same dispatch / inlining strategy as gf64).
#[inline(never)]
pub fn gf127_hash_bytes(table: &[[[u64; 2]; 4]; 256], data: &[u8]) -> [[u64; 2]; 4] {
    match backend() {
        Backend::Hardware => {
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            {
                // Fast path needs AVX2 for the feature-gated kernel (SSE ops, better codegen).
                if std::is_x86_feature_detected!("avx2") {
                    return unsafe { gf127_hash_bytes_pclmul(table, data) };
                }
            }
            gf127_hash_bytes_portable(table, data, clmul64)
        }
        Backend::Software => gf127_hash_bytes_portable(table, data, clmul64_soft),
    }
}

#[inline(never)]
fn gf127_hash_bytes_portable(
    table: &[[[u64; 2]; 4]; 256],
    data: &[u8],
    clm: fn(u64, u64) -> u128,
) -> [[u64; 2]; 4] {
    let mut acc = [[1u64, 0], [0, 0], [0, 0], [1u64, 0]];
    for &b in data {
        acc = gf127_mat_mul_via_clmul(&acc, &table[b as usize], clm);
    }
    acc
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1", enable = "avx2")]
unsafe fn gf127_hash_bytes_pclmul(table: &[[[u64; 2]; 4]; 256], data: &[u8]) -> [[u64; 2]; 4] {
    #[cfg(target_arch = "x86")]
    use core::arch::x86::*;
    #[cfg(target_arch = "x86_64")]
    use core::arch::x86_64::*;

    #[inline(always)]
    unsafe fn mulu_pre(a: __m128i, as_: __m128i, b: __m128i, bs: __m128i) -> (__m128i, __m128i) {
        let l = _mm_clmulepi64_si128(a, b, 0x00);
        let h = _mm_clmulepi64_si128(a, b, 0x11);
        let m = _mm_xor_si128(_mm_xor_si128(_mm_clmulepi64_si128(as_, bs, 0x00), l), h);
        (
            _mm_xor_si128(l, _mm_slli_si128(m, 8)),
            _mm_xor_si128(h, _mm_srli_si128(m, 8)),
        )
    }
    #[inline(always)]
    unsafe fn red(lo: __m128i, hi: __m128i) -> __m128i {
        // H = P >> 127: mid=[p1,p2] → h=[(p1>>63)|(p2<<1), (p2>>63)|(p3<<1)]
        let mid = _mm_alignr_epi8(hi, lo, 8);
        let h = _mm_or_si128(_mm_srli_epi64(mid, 63), _mm_slli_epi64(hi, 1));
        let h_shl1 = _mm_slli_epi64(h, 1);
        let mask = _mm_set_epi64x(0x7fff_ffff_ffff_ffffu64 as i64, -1);
        let r = _mm_xor_si128(_mm_and_si128(lo, mask), _mm_xor_si128(h, h_shl1));
        // r1 ^= h0 >> 63
        _mm_xor_si128(r, _mm_slli_si128(_mm_srli_epi64(h, 63), 8))
    }
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    unsafe fn ent(
        xa: __m128i,
        xas: __m128i,
        xb: __m128i,
        xbs: __m128i,
        ye: __m128i,
        yes: __m128i,
        yg: __m128i,
        ygs: __m128i,
    ) -> __m128i {
        let (l0, h0) = mulu_pre(xa, xas, ye, yes);
        let (l1, h1) = mulu_pre(xb, xbs, yg, ygs);
        red(_mm_xor_si128(l0, l1), _mm_xor_si128(h0, h1))
    }

    let mut a0 = _mm_set_epi64x(0, 1);
    let mut a1 = _mm_setzero_si128();
    let mut a2 = _mm_setzero_si128();
    let mut a3 = _mm_set_epi64x(0, 1);

    let base = table.as_ptr() as *const __m128i;
    let mut p = data.as_ptr();
    let endp = p.add(data.len());
    while p != endp {
        let b = *p as usize;
        p = p.add(1);
        let yp = base.add(b << 2);
        let y0 = _mm_loadu_si128(yp);
        let y1 = _mm_loadu_si128(yp.add(1));
        let y2 = _mm_loadu_si128(yp.add(2));
        let y3 = _mm_loadu_si128(yp.add(3));

        let a0s = _mm_xor_si128(a0, _mm_srli_si128(a0, 8));
        let a1s = _mm_xor_si128(a1, _mm_srli_si128(a1, 8));
        let a2s = _mm_xor_si128(a2, _mm_srli_si128(a2, 8));
        let a3s = _mm_xor_si128(a3, _mm_srli_si128(a3, 8));
        let y0s = _mm_xor_si128(y0, _mm_srli_si128(y0, 8));
        let y1s = _mm_xor_si128(y1, _mm_srli_si128(y1, 8));
        let y2s = _mm_xor_si128(y2, _mm_srli_si128(y2, 8));
        let y3s = _mm_xor_si128(y3, _mm_srli_si128(y3, 8));

        let t0 = ent(a0, a0s, a1, a1s, y0, y0s, y2, y2s);
        let t1 = ent(a0, a0s, a1, a1s, y1, y1s, y3, y3s);
        let t2 = ent(a2, a2s, a3, a3s, y0, y0s, y2, y2s);
        let t3 = ent(a2, a2s, a3, a3s, y1, y1s, y3, y3s);
        a0 = t0;
        a1 = t1;
        a2 = t2;
        a3 = t3;
    }

    [
        [
            _mm_cvtsi128_si64(a0) as u64,
            _mm_extract_epi64(a0, 1) as u64,
        ],
        [
            _mm_cvtsi128_si64(a1) as u64,
            _mm_extract_epi64(a1, 1) as u64,
        ],
        [
            _mm_cvtsi128_si64(a2) as u64,
            _mm_extract_epi64(a2, 1) as u64,
        ],
        [
            _mm_cvtsi128_si64(a3) as u64,
            _mm_extract_epi64(a3, 1) as u64,
        ],
    ]
}

/// Absorb `data` into a running gf2e64 accumulator (dispatches once per call).
#[inline(never)]
pub fn gf64_absorb(acc: &mut [u64; 4], table: &[[u64; 4]; 256], data: &[u8]) {
    match backend() {
        Backend::Hardware => {
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            if std::is_x86_feature_detected!("sse4.1") {
                unsafe { gf64_absorb_pclmul(acc, table, data) }
                return;
            }
            for &b in data {
                *acc = gf64_mat_mul_via_clmul(acc, &table[b as usize], clmul64);
            }
        }
        Backend::Software => {
            for &b in data {
                *acc = gf64_mat_mul_via_clmul(acc, &table[b as usize], clmul64_soft);
            }
        }
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1")]
unsafe fn gf64_absorb_pclmul(acc: &mut [u64; 4], table: &[[u64; 4]; 256], data: &[u8]) {
    let mut a = *acc;
    for &b in data {
        a = gf64_mat_mul_pclmul(&a, table.get_unchecked(b as usize));
    }
    *acc = a;
}

/// Absorb `data` into a running gf2e127 accumulator.
#[inline(never)]
pub fn gf127_absorb(acc: &mut [[u64; 2]; 4], table: &[[[u64; 2]; 4]; 256], data: &[u8]) {
    match backend() {
        Backend::Hardware => {
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            {
                if std::is_x86_feature_detected!("avx2") {
                    unsafe {
                        gf127_absorb_pclmul(acc, table, data);
                        return;
                    }
                }
            }
            for &b in data {
                *acc = gf127_mat_mul_via_clmul(acc, &table[b as usize], clmul64);
            }
        }
        Backend::Software => {
            for &b in data {
                *acc = gf127_mat_mul_via_clmul(acc, &table[b as usize], clmul64_soft);
            }
        }
    }
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1", enable = "avx2")]
unsafe fn gf127_absorb_pclmul(acc: &mut [[u64; 2]; 4], table: &[[[u64; 2]; 4]; 256], data: &[u8]) {
    let mut a = *acc;
    for &b in data {
        a = gf127_mat_mul_pclmul(&a, &table[b as usize]);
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
    fn gf127_mat_mul_matches_soft() {
        let mut rng = StdRng::seed_from_u64(127);
        for _ in 0..200 {
            let mut x = [[0u64; 2]; 4];
            let mut y = [[0u64; 2]; 4];
            for e in x.iter_mut().chain(y.iter_mut()) {
                e[0] = rng.gen();
                e[1] = rng.gen::<u64>() & 0x7fff_ffff_ffff_ffff;
            }
            let hw = gf127_mat_mul(&x, &y);
            let sw = gf127_mat_mul_soft(&x, &y);
            assert_eq!(hw, sw);
        }
    }

    #[test]
    fn backend_is_hardware_on_this_ci_box() {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        {
            if std::is_x86_feature_detected!("pclmulqdq") {
                assert_eq!(active_backend(), Backend::Hardware);
            }
        }
    }
}
