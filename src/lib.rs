//! Associative sequence hashes into 2×2 matrix groups.
//!
//! Constructions:
//! - [`gf2e64`]: GL(2, GF(2^64)) — fast non-adversarial byte-level hash (32-byte digests).
//! - [`fp256`]: PSL(2, F_p) with `p = 2^256 - 607613` — prime-field byte + element hash (128-byte digests).
//!
//! For the Plonky2 2-to-1 cyclic PCD sharded verifiable rope over SL(2, F_{p^4}), see `pcd/`.
//!
//! # Safety
//!
//! The crate denies `unsafe` everywhere except [`pclmul`], a tiny audited wrapper
//! around carry-less multiply intrinsics with a portable software fallback.

#![deny(unsafe_code)]
#![allow(clippy::should_implement_trait, clippy::suspicious_arithmetic_impl)]

pub mod fp256;
pub mod framing;
pub mod gf2e64;

#[doc(hidden)]
pub mod pclmul;

pub use framing::{frame, frame_list, varint};
