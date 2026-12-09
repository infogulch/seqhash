//! Construction **gf2e64**: associative hash into GL(2, GF(2^64)).
//!
//! Published release: **gf2e64-v1.0** (git tag `v1.0` is an alias). Digests are frozen for
//! the gf2e64-v1.x series. Context string: [`table::CONTEXT`].

pub mod field;
pub mod hash;
pub mod mat;
pub mod table;

pub use hash::{combine, empty_digest, hash, try_combine, Digest, Hasher};
pub use mat::Mat64;
pub use table::{
    derive_entry, embedded_matrices, generate_table, table_sha256, CONTEXT, EMBEDDED_INDICES,
    EMBEDDED_TABLE, TABLE_SHA256,
};
