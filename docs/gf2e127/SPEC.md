# gf2e127 — Specification (gf2e127-v0.1-draft)

**Status: DRAFT — not frozen.** Digests, encoding, filters, and the context string may change
before **gf2e127-v1.0**. This is a separate construction from gf2e64, not a “v2” of that table
(see [VERSIONING.md](../VERSIONING.md)).

**Why not GF(2^128):** extension degree 128 is a known trap field for this design family.

Companion notes: [NOTES.md](NOTES.md). Stable gf2e64 remains [../gf2e64/SPEC.md](../gf2e64/SPEC.md).

---

## 1. Parameters

| Parameter | Value |
|---|---|
| Field | $\mathbb{F}=\mathbb{F}_{2^{127}}=\mathbb{F}_2[x]/(p(x))$ |
| Modulus | $p(x)=x^{127}+x+1$ (irreducible; PARI-verified) |
| Representation | Bit $i$ of a 128-bit little-endian limb is the coefficient of $x^i$; **bit 127 is always 0** |
| Alphabet | Bytes $\{0,\ldots,255\}$ |
| Target monoid | $\mathrm{SL}(2,\mathbb{F})$ under matrix multiplication |
| Output size | **64 bytes** in this draft (48-byte bijective encoding deferred; §4) |
| Table domain string | `"Associative sequence hash gf2e127 draft-1"` (UTF-8, exact) |

This context string **replaces** the obsolete research string
`Associative sequence hash 2x2 GF2^127 v2-draft`. Digests under the old string must not be mixed
with draft-1.

Number-theoretic facts (PARI `isprime`, proven):

- $2^{127}-1$ is prime.
- $(2^{127}+1)/3$ is prime. Nontrivial proper divisors of $q+1$ are **3** and $r=(q+1)/3$ ($\log_2 r\approx 125.4$), not “only 3”.

---

## 2. Hash definition

$$
H(x_0\cdots x_{n-1})=M_{x_0}\cdots M_{x_{n-1}},\qquad H(\varepsilon)=I.
$$

$H$ is a monoid homomorphism into $\mathrm{SL}(2,\mathbb{F})$.

---

## 3. Table generation

For each byte $b\in\{0,\ldots,255\}$:

1. Let $\mathrm{XOF}_b$ be BLAKE3 in derive-key mode with key material = the single byte $b$ and
   context string exactly `Associative sequence hash gf2e127 draft-1`.
2. Read successive **64-byte** blocks as candidate matrices $[[a,b],[c,d]]$ (row-major), each
   entry a 16-byte little-endian integer with **bit 127 cleared** (value $<2^{127}$).
   Each byte’s XOF is independent: consume or skip the remainder of that byte’s stream before
   starting byte $b+1$ (do **not** leave unread blocks for the next byte).
3. Accept the first block whose characteristic polynomial is irreducible ($t=a+d\neq 0$ and
   $\mathrm{Tr}(n/t^2)=1$) **and** such that after SL2 scaling the matrix is not of order 3
   ($M^3\neq I$).
4. Scale to determinant 1: $M\mapsto s^{-1}M$ with $s=\sqrt{\det M}=(\det M)^{2^{126}}$.

**Published artifact (draft-1):**

- File: `tables/gf2e127_draft1.bin` (16384 bytes).
- SHA-256: `e47a5c9791288e276247c7422f21dae1960f91b64e4e502c899ad419b0ac6597`
- Maximum accepted block index: **8**.
- Generator orders under this table: **0** of order 3, **85** of order $r=(q+1)/3$, **171** of order $q+1$.

### 3.1 Accepted block indexes

```
2 2 0 0 0 0 0 1 2 0 1 0 0 0 0 0 1 1 0 7 0 2 3 0 2 0 2 0 0 1 0 0
1 0 2 0 1 1 0 4 1 1 1 0 0 1 0 2 0 2 1 2 0 0 0 0 0 1 1 4 0 0 0 0
1 3 2 1 1 1 0 1 1 0 3 0 7 1 1 0 0 1 1 0 0 0 1 1 1 0 0 0 0 2 0 1
0 2 0 2 1 1 0 0 1 0 0 0 0 0 2 0 0 1 1 0 1 0 0 5 3 1 0 0 0 5 0 0
0 5 2 1 0 1 0 0 0 0 0 0 2 0 1 3 2 1 1 0 1 1 0 2 0 0 1 1 0 4 0 0
2 0 1 0 1 0 1 0 0 0 0 3 3 0 2 0 1 0 0 3 2 0 0 5 1 1 4 2 0 1 0 3
4 0 2 2 4 0 1 0 0 2 3 4 2 3 1 3 0 0 2 1 0 0 0 2 3 0 0 0 1 2 0 0
1 1 1 3 8 1 2 0 0 0 3 3 0 0 1 0 3 0 1 0 2 0 1 2 0 0 1 2 6 1 0 1
```

Hygiene (checked after generation): no generator is $I$; no commuting distinct pair; $M^3\neq I$.

---

## 4. Serialization

Canonical digest: **64 bytes** $a\|b\|c\|d$, each entry 16-byte little-endian with bit 127 clear.
Parsers MUST reject any limb with bit 127 set or $\det\neq 1$.

**48-byte encoding (open question).** A bijective tagless map exists:

- if $a\neq 0$: store $(a,b,c)$, recover $d=(1+bc)a^{-1}$;
- if $a=0$: then $b\neq 0$ and $c=b^{-1}$; store $(0,b,d)$.

This draft keeps 64 bytes so tree nodes multiply without inversions and retain a 127-bit det check.
A future draft may switch to 48-byte wire form (output-changing; new context string).

Empty digest: identity as 64 bytes (hex prefix `0100…` / `…0100…`).

---

## 5. Element framing

Same as gf2e64: minimal unsigned LEB128 length prefix per blob, then hash the concatenation.
See [../gf2e64/SPEC.md](../gf2e64/SPEC.md) §5.

---

## 6. Test vectors (draft-1)

Context: `Associative sequence hash gf2e127 draft-1`. Digests are 128 hex chars (64 bytes).

| Input | Digest (hex) |
|---|---|
| *(empty)* | `01000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001000000000000000000000000000000` |
| `0x00` | `5c5c8fa9e37d6db6266fab04ca19e008caef2c6bc5c2120cff185b07be76d967773be576e3a5809ec2a211abff082f1a764b5c83a83acd3a66fdab7f3eb4c10e` |
| `0x61` (`a`) | `5d16c3b3bba2dbf182f09be8a35c1a22f82db8872842ef32fa44266fd8567f70cfd2998e6cc5b6b782ee9c86c9579f5e116fcbdd9a25d0842e134d38f0473c7c` |
| `abc` | `e57b46bebf1911b2d556f7cdaacfa121d8c4b6fab04c5639d8d8f8bb4641813286756958dcfa1b09a3bd937859afe7471d879b638711da724d12535ace9c5a6c` |
| `hello world` | `33367e5dfe56b07f0f1eb277033d9242ba639abedde894c8becf9f1ac67c35521594d81dec1217fa93d00f976aac4249d0278475b3e9141aa33f7b42559ae92a` |

Machine-readable: `tests/data/gf2e127_vectors.json`. Regenerated by `seqhash-gen-table gf2e127`.

---

## 7. Implementation

Reference: Rust crate `seqhash::gf2e127`. Field mul uses Karatsuba + three carry-less 64×64 products
(intrinsic or software) and reduction mod $x^{127}+x+1$. Table lookup by secret byte is not
constant-time.

---

## 8. Security claims and non-claims

### Claims (narrow)

- $H$ is a monoid homomorphism into $\mathrm{SL}(2,\mathbb{F}_{2^{127}})$.
- The table is reproducible from this document (SHA-256 above).
- Short *expanded* smooth-order collisions of the gf2e64 style are impractical ($k\gtrsim 2^{125}$).

### Non-claims

| Property | Status |
|---|---|
| Collision resistance at $\sim 2^{128}$ | **No.** Mullan–Tsaban / Petit $\sim 2^{63.5}$. |
| Collision resistance at $\sim 2^{64}$ | Design target against known generic SL₂ attacks, **not a proof**. |
| Unrestricted succinct repeats | **Broken in $O(1)$** in any finite group; API must reject $(w,k)$ verification. |
| Preimage / second-preimage | **Capped at $\sim 2^{66}$–$2^{68}$ precomp + ms online.** Because DLP in $\mathbb{F}_{2^{127}}^*$ is sub-second (Coppersmith 1984 / FFS), the Bruhat + Borel + DLP attack ([gf2e64 SECURITY §5.8](../gf2e64/SECURITY.md)) inverts arbitrary targets (including $H(z)=I$) in ms after one-time Borel precomputation—even without FPPR. Char-2 FPPR may also compete. |
| Direct-product hedges | **Not** a $\sqrt{C_A C_B}$ security multiplier; composition costs $\sim C_A+C_B$. |
| MAC / PRF / opaque product binding | **No** (homomorphism). |

### Mandatory application rules

Same as gf2e64: no MAC use; no succinct-repeat verification API; no opaque product proofs; hybrid
with a conventional hash when adversarial binding is required.

---

## 9. Open questions / may change before gf2e127-v1.0

1. Freeze 48-byte wire encoding vs keep 64-byte.
2. ~128-bit class: **prime-field** $\mathrm{SL}(2,\mathbb{F}_p)$ with $p\approx 2^{256}$ — see new draft construction **[fp256](../fp256/SPEC.md)** (avoids char-2 DLP/FPPR and pushes Borel/Mullan–Tsaban to $\ge 2^{128}$).
3. Concrete FPPR cost estimate at $n=127$ before advertising $2^{64}$.
4. Girth certificate depth in CI vs offline.
5. Final context string name when leaving draft status.

---

## 10. Reference

- BLAKE3: https://github.com/BLAKE3-team/BLAKE3
- Research history: [NOTES.md](NOTES.md) (archived scripts at git tag `gf2e64-v1.1`)
