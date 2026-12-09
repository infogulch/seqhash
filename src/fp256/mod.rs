//! Construction **fp256**: associative hash into PSL(2, F_p) with `p = 2^256 - 607613`.
//!
//! Status: **fp256-v0.1-draft** — digests, encoding, and context strings may change before
//! a stable `fp256-v1.0`.
//!
//! Prime-field SL(2)/PSL(2) at 256 bits avoids characteristic-2 factoring (FPPR/Petit)
//! and pushes Mullan–Tsaban Borel collisions and Bruhat+Borel preimage precomputation
//! to `>= 2^128`, with `(p-1)/2` (255-bit) and `(p+1)/12` (253-bit) both prime.

pub mod field;
pub mod hash;
pub mod mat;
pub mod table;

pub use hash::{
    combine, element_matrix, empty_digest, hash, hash_element, hash_list, try_combine, Digest,
    Hasher,
};
pub use mat::Mat256;
pub use table::{
    derive_entry, embedded_matrices, generate_table, table_sha256, CONTEXT, ELEMENT_CONTEXT,
    EMBEDDED_INDICES, EMBEDDED_TABLE, TABLE_SHA256,
};
