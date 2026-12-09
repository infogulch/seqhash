//! Associative sequence hashes into matrix groups over binary fields.
//!
//! Constructions:
//! - [`gf2e64`]: GL(2, GF(2^64)) — stable **gf2e64-v1.1 (digests = v1.0)** (32-byte digests).
//! - [`gf2e127`]: SL(2, GF(2^127)) — **gf2e127-v0.1-draft** (64-byte digests).
//! - [`fp256`]: PSL(2, F_p) with `p = 2^256 - 607613` — **fp256-v0.1-draft** (128-byte digests).
//!
//! # Safety
//!
//! The crate denies `unsafe` everywhere except [`pclmul`], a tiny audited wrapper
//! around carry-less multiply intrinsics with a portable software fallback.

#![deny(unsafe_code)]
#![allow(clippy::should_implement_trait, clippy::suspicious_arithmetic_impl)]

pub mod fp256;
pub mod framing;
pub mod gf2e127;
pub mod gf2e64;

#[doc(hidden)]
pub mod pclmul;

pub use framing::{frame, frame_list, varint};
