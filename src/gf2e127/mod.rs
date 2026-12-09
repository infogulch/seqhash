//! Construction **gf2e127**: associative hash into SL(2, GF(2^127)).
//!
//! Status: **gf2e127-v0.1-draft** — digests and context string may change before a
//! stable gf2e127-v1.0. Context: [`table::CONTEXT`].
//!
//! Not GF(2^128): that extension degree is a known trap field for this design family.

pub mod field;
pub mod hash;
pub mod mat;
pub mod table;

pub use hash::{combine, empty_digest, hash, try_combine, Digest, Hasher};
pub use mat::Mat127;
pub use table::{
    derive_entry, embedded_matrices, generate_table, table_sha256, CONTEXT, EMBEDDED_INDICES,
    EMBEDDED_TABLE, TABLE_SHA256,
};
