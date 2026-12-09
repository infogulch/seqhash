# gf2e64 — Specification (gf2e64-v1.1)

**Construction:** `gf2e64`. **Release:** gf2e64-v1.1 (docs/tooling; digests identical to **gf2e64-v1.0** / git tag `v1.0`).

**Status:** Digests are frozen for the gf2e64-v1.x series: the context string, field, table, and
32-byte encoding do not change. Output-changing work is a new major (`gf2e64-v2.x`) or a different construction (see [VERSIONING.md](../VERSIONING.md)).

This document specifies an associative sequence hash: a monoid homomorphism from byte strings into $\mathrm{GL}(2,\mathbb{F}_{2^{64}})$.

**No security proof is offered.** See [SECURITY.md](SECURITY.md) for analysis and [DESIGN.md](DESIGN.md) for intended uses. Implementations that need a general-purpose cryptographic hash should use one (e.g. BLAKE3, SHA-256) alongside or instead of seqhash.

---

## 1. Parameters

| Parameter | Value |
|---|---|
| Field | $\mathbb{F} = \mathbb{F}_{2^{64}} = \mathbb{F}_2[x]/(p(x))$ |
| Modulus | $p(x) = x^{64} + x^4 + x^3 + x + 1$ (irreducible; checked by Rabin's test in the reference implementation) |
| Representation | Bit $i$ of a 64-bit word is the coefficient of $x^i$ |
| Alphabet | Bytes $\{0,\ldots,255\}$ |
| Target monoid | $\mathrm{GL}(2,\mathbb{F})$ under matrix multiplication |
| Output size | 256 bits (four field elements) |
| Table domain string | `"Associative sequence hash 2x2 v1"` (UTF-8, exact) |

---

## 2. Hash definition

Fix a public table $M_0,\ldots,M_{255} \in \mathrm{GL}(2,\mathbb{F})$ generated as in §3.

For a byte string $b_1 b_2 \ldots b_n$,

$$
H(b_1\ldots b_n) \;=\; M_{b_1}\, M_{b_2}\, \cdots\, M_{b_n}.
$$

The empty string hashes to the identity:

$$
H(\varepsilon) \;=\; I \;=\; \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}.
$$

**Associativity.** For any split of the input, $H(xy) = H(x)\,H(y)$. Order is preserved because matrix multiplication does not commute in general.

---

## 3. Table generation

The table is derived with BLAKE3 in `derive_key` mode. For each byte $b \in \{0,\ldots,255\}$:

1. Set key material to the single byte $b$.
2. Set the context string to exactly `Associative sequence hash 2x2 v1`.
3. Read the BLAKE3 XOF in successive **32-byte blocks**.
4. Interpret a block as four little-endian `u64` field elements in row-major order:
   $$
   \begin{pmatrix} a & b \\ c & d \end{pmatrix}.
   $$
5. **Accept** the first block whose characteristic polynomial
   $$
   \chi(\lambda) \;=\; \lambda^2 + (a+d)\lambda + (ad+bc)
   $$
   is **irreducible** over $\mathbb{F}$. Reject the whole block otherwise and try the next.

In Python's `blake3` package this is:

```python
blake3.blake3(bytes([b]), derive_key_context="Associative sequence hash 2x2 v1").digest(length=...)
```

### 3.1 Irreducibility test in characteristic 2

Write $\chi(\lambda) = \lambda^2 + t\lambda + n$ with $t = a+d$ and $n = ad+bc$ (addition in $\mathbb{F}$ is XOR).

- If $t = 0$, then $\chi$ is a square in $\mathbb{F}[\lambda]$ and is **reducible**.
- If $t \neq 0$, substitute $\lambda = t\cdot u$ to obtain the Artin–Schreier form $u^2 + u + n/t^2$. This is irreducible over $\mathbb{F}_{2^{64}}$ if and only if the absolute trace
  $$
  \mathrm{Tr}\!\left(\frac{n}{t^2}\right) \;=\; 1,
  $$
  where $\mathrm{Tr}(z) = z + z^2 + z^{2^2} + \cdots + z^{2^{63}} \in \mathbb{F}_2$.

An irreducible characteristic polynomial already forces $\det \neq 0$, so a separate determinant check is redundant; the reference implementation asserts it anyway.

Expected acceptance rate is about $1/2$. Measured on table v1: 5153 / 10240 = 0.5032 over the first 40 XOF blocks of every byte stream; generation examined 496 blocks and rejected 240 (**rejection rate 0.484**). Maximum accepted block index is 6.

### 3.2 Accepted block indexes (table v1)

Index of the accepted 32-byte XOF block for each byte $b = 0,\ldots,255$, in order:

```
1 0 0 0 1 4 1 0 4 0 0 1 1 1 0 1 0 2 3 1 0 0 2 0 1 1 0 0 2 2 0 1
0 0 4 0 0 2 0 1 0 0 3 1 2 0 1 0 6 4 2 0 0 2 0 0 0 6 0 3 0 0 0 0
0 0 1 1 1 0 0 2 0 0 1 0 4 1 0 0 2 0 0 0 0 0 0 0 0 1 3 2 1 1 0 3
3 1 3 3 0 1 1 0 2 1 1 2 0 0 0 1 1 1 1 1 1 1 0 2 0 0 2 0 0 1 2 3
0 1 2 0 1 2 0 1 2 3 4 2 0 1 0 2 2 1 1 0 0 0 2 2 1 1 0 0 0 3 0 0
1 0 2 0 2 0 0 0 0 0 1 1 2 2 2 2 2 0 0 0 0 0 0 1 2 1 1 0 0 0 1 0
1 2 6 3 0 0 0 1 0 0 2 1 0 1 0 1 0 0 5 0 2 1 0 0 4 1 2 0 5 0 0 0
0 0 1 0 0 0 3 0 0 0 2 0 0 0 0 2 0 1 0 2 0 0 2 2 1 2 0 0 0 0 1 0
```

Histogram: `{0:128, 1:61, 2:42, 3:13, 4:7, 5:2, 6:3}`. Any party can re-derive the table from the algorithm and these indexes (or from the algorithm alone) and must obtain the same 256 matrices.

---

## 4. Serialization

A matrix $\begin{pmatrix} a & b \\ c & d \end{pmatrix}$ serializes as 32 bytes: $a\|b\|c\|d$, each element an 8-byte **little-endian** unsigned integer. The identity serializes as

```
0100000000000000000000000000000000000000000000000100000000000000
```

---

## 5. Element framing (lists and sequences of blobs)

The byte-string hash alone does not distinguish concatenations of parts. Unframed,

$$
H(\mathtt{ab})\,H(\mathtt{c}) \;=\; H(\mathtt{a})\,H(\mathtt{bc}) \;=\; H(\mathtt{abc}).
$$

For hashing an ordered list of byte strings $(e_1,\ldots,e_m)$, define a uniquely decodable framing and hash the concatenation of frames:

$$
\mathrm{frame}(e) \;=\; \mathrm{varint}(|e|) \,\|\, e,
$$

$$
H_{\mathrm{list}}(e_1,\ldots,e_m) \;=\; H\bigl(\mathrm{frame}(e_1)\,\|\,\cdots\,\|\,\mathrm{frame}(e_m)\bigr)
\;=\; \prod_{i=1}^{m} H\bigl(\mathrm{frame}(e_i)\bigr).
$$

**Varint:** **minimal** unsigned LEB128 (Protocol Buffers / DWARF style): each byte contributes seven data bits in the low bits, with the high bit set on all bytes except the last. Overlong encodings MUST be rejected by strict parsers. Examples: $0\mapsto\mathtt{0x00}$, $127\mapsto\mathtt{0x7f}$, $128\mapsto\mathtt{0x80\ 0x01}$, $300\mapsto\mathtt{0xac\ 0x02}$.

This is **not** Git’s ofs-delta varint (big-endian with a +1 quirk).

Measured (table v1): unframed `["ab","c"]` and `["a","bc"]` both equal $H(\mathtt{abc})$; framed they differ (`71b676bb…` vs `88d248d1…`). Also $H_{\mathrm{list}}([]) \neq H_{\mathrm{list}}([\varepsilon])$.

---

## 6. Test vectors (table v1)

32-byte digests, hex:

| Input | Digest |
|---|---|
| empty | `0100000000000000000000000000000000000000000000000100000000000000` |
| `0x00` | `2f6183ef28a7d74d9cac1edd6d5411f1fc3ada1a72c578d8b055abd658b5100e` |
| `0x61` (`a`) | `8246561b95a5e5206705c1ca258b9faf53070fcea4cca47e8399d52655bbdad9` |
| `abc` | `34b7d9ec67f8e8922074b5ba397860d3a7e5a141d532c64c8e09783b04588661` |
| `hello world` | `14dc24efe9a0c5d5f4a7f21d0165151780b4025e71a1a0db1bef7e8d41ad556d` |

($M_{0x00}$ and $M_{0x61}$ each come from block index 1 of their XOF.)

---

## 7. Implementation requirements

### 7.1 Field and matrix arithmetic

Field multiplication in $\mathbb{F}_{2^{64}}$ is carry-less 64×64 → 128 followed by reduction by $p(x)$. On x86-64 use `PCLMULQDQ`; on AArch64 use `PMULL`. Matrix multiplication is eight field muls and a few XORs.

### 7.2 Constant-time (secret inputs)

Once the table is fixed, the algorithm has no data-dependent branches. **Table lookup by a secret byte is still a data-dependent memory access** and can leak through caches. A constant-time implementation must not index the table with a secret byte. Acceptable approaches include scanning all 256 entries with a secret-independent mask, or other equivalent oblivious selection. The reference Rust implementation indexes the table by input byte and does **not** meet this requirement for secret inputs.

### 7.3 Domain separation / versioning

- Table v1 is defined by the context string in §1. A future table must use a **new** context string; digests under different tables are not comparable.
- **Versioning policy.** `gf2e64-v1.x` releases keep digests and test vectors bit-identical. Performance
  and documentation improvements that do not change outputs are allowed in v1.x. Any change to
  the field, table, encoding, or context string is `gf2e64-v2.x` or a new construction name.
  See [VERSIONING.md](../VERSIONING.md).
- Applications that hash multiple kinds of structured data should apply their own outer domain separation (e.g. a type prefix inside the framed payload) in addition to the table context.

---

## 8. Security claims and non-claims

### Claims (narrow)

- $H$ is a monoid homomorphism $(\{0,\ldots,255\}^*,\,\|\,) \to (\mathrm{GL}(2,\mathbb{F}),\,\cdot)$.
- The table is reproducible from the public algorithm and domain string.
- With correct framing, distinct framed lists produce distinct byte strings as input to $H$.

### Non-claims

Seqhash table v1 **must not** be treated as providing:

| Property | Status |
|---|---|
| Collision resistance | **No claim.** Best known: $\sim 2^{32}$ short explicit (MT/Petit / central curve); unrestricted succinct repeats **O(1)**; see [SECURITY.md](SECURITY.md). |
| Preimage / second-preimage | **No claim (broken).** Elementary Bruhat + Borel + $\mathbb{F}_{2^{64}}^*$ DLP gives $\sim 2^{35}$–$2^{37}$ one-time precomp + ms online for explicit $\sim 3$–$4$ KiB preimages, universal relations $H(z)=I$, and chosen-prefix collisions ([SECURITY.md](SECURITY.md) §5.8). |
| MAC / PRF security | **No.** The map is a public monoid hom, not a keyed PRF. |
| Resistance to length extension | **No.** $H(x\|y) = H(x)\,H(y)$ by design. |
| Binding of opaque partial products | **No.** Given root $R$ and any suffix factor $S$, a prover can solve $P' = R\,S^{-1}\,H(R_{\mathrm{leaf}})^{-1}\cdots$ for a forged prefix product. Membership / absence proofs over opaque node products are forgeable without per-node binding proofs. |
| Invertibility safety | Matrices are invertible. From $H(x)$ and $H(xy)$ one recovers $H(y) = H(x)^{-1}\,H(xy)$. |

### Mandatory application rules

1. **Do not use seqhash as a MAC**, password hash, or commitment in an adversarial setting without additional binding (e.g. a conventional keyed hash over the seqhash digest plus the message).
2. **Never accept a succinct / exponentiated repeat** such as “byte string $w$ repeated $k$ times” as a first-class input to a verifier that only checks the matrix product. The verification API must expand to an explicit byte sequence, or refuse compressed repeat representations. (Order attacks produce collisions of the form $H(w^k)=I=H(\varepsilon)$ for large $k$; see [SECURITY.md](SECURITY.md).)
3. **Do not treat a matching root of opaque partial products as a proof** of membership, absence, or sortedness.

---

## 9. Reference

- BLAKE3 specification: https://github.com/BLAKE3-team/BLAKE3
- Reference: Rust crate `seqhash` (`gf2e64` module); table `tables/gf2e64_v1.bin` (SHA-256 `7052627543a57d27594220ff20b031db8d4a550831dd688fd4356453c8d6fcd2`).
