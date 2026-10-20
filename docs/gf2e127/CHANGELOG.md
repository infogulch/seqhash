# Changelog — construction gf2e127

## gf2e127-v0.1-draft

- First published draft under the construction-qualified name.
- Context string: `Associative sequence hash gf2e127 draft-1` (breaks from the obsolete
  `… GF2^127 v2-draft` research string).
- Spec-correct per-byte XOF derivation; table SHA-256 `e47a5c97…6597`; max accept index 8.
- Reject order-3 generators; document order histogram; drop product-hedge security claims;
  honest succinct / preimage rows; 64-byte digests (48-byte encoding in open questions).
- Rust reference implementation in `seqhash::gf2e127`.
