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

/// Minimum slice length to use 4-lane associative chunking.
const PARALLEL_THRESHOLD: usize = 256;

/// Which CLMUL backend is live on this process.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Backend {
    /// x86_64 PCLMULQDQ+SSE4.1+SSSE3 (or aarch64 PMULL).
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
            if std::is_x86_feature_detected!("pclmulqdq")
                && std::is_x86_feature_detected!("sse4.1")
                && std::is_x86_feature_detected!("ssse3")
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
            // SAFETY: backend() verified pclmulqdq + sse4.1 + ssse3.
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
            #[cfg(target_arch = "x86_64")]
            // SAFETY: backend() verified pclmulqdq + sse4.1.
            unsafe {
                return gf64_mat_mul_pclmul(x, y);
            }
            #[cfg(not(target_arch = "x86_64"))]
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

// ---------------------------------------------------------------------------
// GF(2^127) — element = [lo, hi] with bit 127 of hi clear. Matches fields.h.
// ---------------------------------------------------------------------------

/// Lazy 2×2 matmul over GF(2^127): Karatsuba-3 clmul per entry, reduce once per entry.
#[inline(always)]
pub fn gf127_mat_mul(x: &[[u64; 2]; 4], y: &[[u64; 2]; 4]) -> [[u64; 2]; 4] {
    match backend() {
        Backend::Hardware => {
            #[cfg(target_arch = "x86_64")]
            // SAFETY: backend() verified pclmulqdq + sse4.1 + ssse3.
            unsafe {
                return gf127_mat_mul_pclmul(x, y);
            }
            #[cfg(not(target_arch = "x86_64"))]
            {
                gf127_mat_mul_via_clmul(x, y, clmul64)
            }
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

#[cfg(target_arch = "x86_64")]
macro_rules! gf127_mul_xmm {
    ($a0:expr, $a1:expr, $a2:expr, $a3:expr, $y0:expr, $y1:expr, $y2:expr, $y3:expr) => {{
        let (a0, a1, a2, a3) = ($a0, $a1, $a2, $a3);
        let (y0, y1, y2, y3) = ($y0, $y1, $y2, $y3);
        let mask = _mm_set_epi64x(0x7fff_ffff_ffff_ffffu64 as i64, -1);

        macro_rules! ent127 {
            ($xa:expr, $xas:expr, $xb:expr, $xbs:expr, $ye:expr, $yes:expr, $yg:expr, $ygs:expr) => {{
                let l0 = _mm_clmulepi64_si128($xa, $ye, 0x00);
                let h0 = _mm_clmulepi64_si128($xa, $ye, 0x11);
                let m0 = _mm_xor_si128(_mm_xor_si128(_mm_clmulepi64_si128($xas, $yes, 0x00), l0), h0);
                let lo0 = _mm_xor_si128(l0, _mm_slli_si128(m0, 8));
                let hi0 = _mm_xor_si128(h0, _mm_srli_si128(m0, 8));

                let l1 = _mm_clmulepi64_si128($xb, $yg, 0x00);
                let h1 = _mm_clmulepi64_si128($xb, $yg, 0x11);
                let m1 = _mm_xor_si128(_mm_xor_si128(_mm_clmulepi64_si128($xbs, $ygs, 0x00), l1), h1);
                let lo1 = _mm_xor_si128(l1, _mm_slli_si128(m1, 8));
                let hi1 = _mm_xor_si128(h1, _mm_srli_si128(m1, 8));

                let lo = _mm_xor_si128(lo0, lo1);
                let hi = _mm_xor_si128(hi0, hi1);
                let mid = _mm_alignr_epi8(hi, lo, 8);
                let h = _mm_or_si128(_mm_srli_epi64(mid, 63), _mm_slli_epi64(hi, 1));
                let h_shl1 = _mm_slli_epi64(h, 1);
                let r = _mm_xor_si128(_mm_and_si128(lo, mask), _mm_xor_si128(h, h_shl1));
                _mm_xor_si128(r, _mm_slli_si128(_mm_srli_epi64(h, 63), 8))
            }};
        }

        let a0s = _mm_xor_si128(a0, _mm_srli_si128(a0, 8));
        let a1s = _mm_xor_si128(a1, _mm_srli_si128(a1, 8));
        let a2s = _mm_xor_si128(a2, _mm_srli_si128(a2, 8));
        let a3s = _mm_xor_si128(a3, _mm_srli_si128(a3, 8));
        let y0s = _mm_xor_si128(y0, _mm_srli_si128(y0, 8));
        let y1s = _mm_xor_si128(y1, _mm_srli_si128(y1, 8));
        let y2s = _mm_xor_si128(y2, _mm_srli_si128(y2, 8));
        let y3s = _mm_xor_si128(y3, _mm_srli_si128(y3, 8));

        let t0 = ent127!(a0, a0s, a1, a1s, y0, y0s, y2, y2s);
        let t1 = ent127!(a0, a0s, a1, a1s, y1, y1s, y3, y3s);
        let t2 = ent127!(a2, a2s, a3, a3s, y0, y0s, y2, y2s);
        let t3 = ent127!(a2, a2s, a3, a3s, y1, y1s, y3, y3s);
        (t0, t1, t2, t3)
    }};
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1", enable = "ssse3")]
unsafe fn gf127_mat_mul_pclmul(x: &[[u64; 2]; 4], y: &[[u64; 2]; 4]) -> [[u64; 2]; 4] {
    use core::arch::x86_64::*;

    #[inline(always)]
    unsafe fn load(e: [u64; 2]) -> __m128i {
        _mm_set_epi64x(e[1] as i64, e[0] as i64)
    }
    #[inline(always)]
    unsafe fn store(v: __m128i) -> [u64; 2] {
        [_mm_cvtsi128_si64(v) as u64, _mm_extract_epi64(v, 1) as u64]
    }

    let (t0, t1, t2, t3) = gf127_mul_xmm!(
        load(x[0]),
        load(x[1]),
        load(x[2]),
        load(x[3]),
        load(y[0]),
        load(y[1]),
        load(y[2]),
        load(y[3])
    );
    [store(t0), store(t1), store(t2), store(t3)]
}

// ---------------------------------------------------------------------------
// One-shot and streaming absorb loops (4-lane associative ILP on large slices)
// ---------------------------------------------------------------------------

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
            #[cfg(not(target_arch = "x86_64"))]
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

/// One-shot hash loop for gf2e127 (same dispatch / inlining strategy as gf64).
#[inline(never)]
pub fn gf127_hash_bytes(table: &[[[u64; 2]; 4]; 256], data: &[u8]) -> [[u64; 2]; 4] {
    let mut acc = [[1u64, 0], [0, 0], [0, 0], [1u64, 0]];
    gf127_absorb(&mut acc, table, data);
    acc
}

/// Absorb `data` into a running gf2e127 accumulator (dispatches once per call).
#[inline(never)]
pub fn gf127_absorb(acc: &mut [[u64; 2]; 4], table: &[[[u64; 2]; 4]; 256], data: &[u8]) {
    if data.is_empty() {
        return;
    }
    match backend() {
        Backend::Hardware => {
            #[cfg(target_arch = "x86_64")]
            // SAFETY: backend() verified pclmulqdq + sse4.1 + ssse3.
            unsafe {
                gf127_absorb_pclmul(acc, table, data);
                return;
            }
            #[cfg(not(target_arch = "x86_64"))]
            gf127_absorb_portable(acc, table, data, clmul64);
        }
        Backend::Software => gf127_absorb_portable(acc, table, data, clmul64_soft),
    }
}

#[inline(never)]
fn gf127_absorb_portable(
    acc: &mut [[u64; 2]; 4],
    table: &[[[u64; 2]; 4]; 256],
    data: &[u8],
    clm: fn(u64, u64) -> u128,
) {
    let mut a = *acc;
    for &b in data {
        a = gf127_mat_mul_via_clmul(&a, &table[b as usize], clm);
    }
    *acc = a;
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "pclmulqdq", enable = "sse4.1", enable = "ssse3")]
unsafe fn gf127_absorb_pclmul(acc: &mut [[u64; 2]; 4], table: &[[[u64; 2]; 4]; 256], data: &[u8]) {
    use core::arch::x86_64::*;

    let base = table.as_ptr() as *const __m128i;
    let mut a0 = _mm_set_epi64x(acc[0][1] as i64, acc[0][0] as i64);
    let mut a1 = _mm_set_epi64x(acc[1][1] as i64, acc[1][0] as i64);
    let mut a2 = _mm_set_epi64x(acc[2][1] as i64, acc[2][0] as i64);
    let mut a3 = _mm_set_epi64x(acc[3][1] as i64, acc[3][0] as i64);

    if data.len() >= PARALLEL_THRESHOLD {
        // 2-lane associative ILP keeps all accumulators in XMM registers without spilling
        // (each gf127 matrix is 4 XMM regs, so 2 lanes = 8 live acc regs + scratch in 16 XMMs).
        let mid = data.len() / 2;
        let p0 = data.as_ptr();
        let p1 = p0.add(mid);

        let mut b0 = _mm_set_epi64x(0, 1);
        let mut b1 = _mm_setzero_si128();
        let mut b2 = _mm_setzero_si128();
        let mut b3 = _mm_set_epi64x(0, 1);

        let mut i = 0usize;
        while i < mid {
            let y0p = base.add((*p0.add(i) as usize) << 2);
            (a0, a1, a2, a3) = gf127_mul_xmm!(
                a0,
                a1,
                a2,
                a3,
                _mm_loadu_si128(y0p),
                _mm_loadu_si128(y0p.add(1)),
                _mm_loadu_si128(y0p.add(2)),
                _mm_loadu_si128(y0p.add(3))
            );
            let y1p = base.add((*p1.add(i) as usize) << 2);
            (b0, b1, b2, b3) = gf127_mul_xmm!(
                b0,
                b1,
                b2,
                b3,
                _mm_loadu_si128(y1p),
                _mm_loadu_si128(y1p.add(1)),
                _mm_loadu_si128(y1p.add(2)),
                _mm_loadu_si128(y1p.add(3))
            );
            i += 1;
        }
        if data.len() & 1 != 0 {
            let yp = base.add((data[data.len() - 1] as usize) << 2);
            (b0, b1, b2, b3) = gf127_mul_xmm!(
                b0,
                b1,
                b2,
                b3,
                _mm_loadu_si128(yp),
                _mm_loadu_si128(yp.add(1)),
                _mm_loadu_si128(yp.add(2)),
                _mm_loadu_si128(yp.add(3))
            );
        }
        (a0, a1, a2, a3) = gf127_mul_xmm!(a0, a1, a2, a3, b0, b1, b2, b3);
    } else {
        for &byte in data {
            let yp = base.add((byte as usize) << 2);
            (a0, a1, a2, a3) = gf127_mul_xmm!(
                a0,
                a1,
                a2,
                a3,
                _mm_loadu_si128(yp),
                _mm_loadu_si128(yp.add(1)),
                _mm_loadu_si128(yp.add(2)),
                _mm_loadu_si128(yp.add(3))
            );
        }
    }

    *acc = [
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
    ];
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
    fn chunked_absorb_matches_portable_all_tail_lengths() {
        let mut rng = StdRng::seed_from_u64(2026);
        let mut t64 = [[0u64; 4]; 256];
        for m in &mut t64 {
            for e in m.iter_mut() {
                *e = rng.gen();
            }
        }
        let mut t127 = [[[0u64; 2]; 4]; 256];
        for m in &mut t127 {
            for e in m.iter_mut() {
                e[0] = rng.gen();
                e[1] = rng.gen::<u64>() & 0x7fff_ffff_ffff_ffff;
            }
        }
        for len in [0usize, 1, 7, 255, 256, 257, 258, 259, 260, 1023, 1025] {
            let data: Vec<u8> = (0..len).map(|i| (i * 37 + 11) as u8).collect();
            let mut acc64_sw = [1u64, 0, 0, 1];
            gf64_absorb_portable(&mut acc64_sw, &t64, &data, clmul64_soft);
            assert_eq!(gf64_hash_bytes(&t64, &data), acc64_sw, "gf64 len={len}");

            let mut acc127_sw = [[1u64, 0], [0, 0], [0, 0], [1u64, 0]];
            gf127_absorb_portable(&mut acc127_sw, &t127, &data, clmul64_soft);
            assert_eq!(gf127_hash_bytes(&t127, &data), acc127_sw, "gf127 len={len}");
        }
    }

    #[test]
    fn backend_is_hardware_on_this_ci_box() {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("pclmulqdq")
                && std::is_x86_feature_detected!("sse4.1")
                && std::is_x86_feature_detected!("ssse3")
            {
                assert_eq!(active_backend(), Backend::Hardware);
            }
        }
    }
}
