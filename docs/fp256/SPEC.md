# fp256 — Specification

**Status: Experimental.** Prime-field associative sequence hash into $`\mathrm{PSL}(2, \mathbb{F}_p)`$
targeting $\sim 2^{128}$ resistance against known generic Cayley-hash attacks.

**Why a 256-bit prime field:** binary-field $`\mathrm{SL}_2(\mathbb{F}_{2^n})`$ constructions suffer
both from generic $O(\sqrt{q})$ Mullan–Tsaban Borel collisions *and* from trivial/quasi-polynomial
characteristic-2 discrete logs (giving an elementary Bruhat + Borel + DLP preimage break at
$\sim 2^{n/2+\text{small}}$) plus subexponential FPPR/Petit factoring. Moving to $`\mathrm{PSL}(2,\mathbb{F}_p)`$
with a 256-bit twin-safe prime eliminates characteristic-2 factoring and smooth subgroup orders, and
pushes Borel collisions and the one-time Bruhat+Borel preimage precomputation to $\ge 2^{128}$.
*(Note: discrete logs in 256-bit $`\mathbb{F}_p^{\times}`$ are still practical via NFS, so the twin-safe
prime prevents smooth-order attacks rather than post-Borel DLP.)*

---

## 1. Parameters

| Parameter | Value |
|---|---|
| Field | $`\mathbb{F}_p`$ with $p = 2^{256} - 607613$ (`0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffffff6ba83`) |
| Reduction constant | $c = 607613 = \mathtt{0x9457d}$ (20 bits; smallest $c>0$ with $p$, $(p-1)/2$, $(p+1)/12$ all prime) |
| Representation | 32-byte little-endian unsigned integer in $[0, p-1]$ |
| Target monoid | $`\mathrm{PSL}(2,\mathbb{F}_p) = \mathrm{SL}(2,\mathbb{F}_p)/\lbrace\pm I\rbrace`$ under matrix multiplication |
| Output size | **128 bytes** in this draft (4 canonical field elements; 96-byte compressed encoding deferred) |
| Byte-table domain string | `"Associative sequence hash fp256 draft-1"` (UTF-8, exact) |
| Element-mode domain string | `"Associative sequence hash fp256 element draft-1"` (UTF-8, exact) |

Number-theoretic properties (deterministically verified in `tests/primality.rs` via Pocklington +
Goldwasser–Kilian/Atkin–Morain ECPP certificates, zero external dependencies):

- $p = 2^{256} - 607613 \equiv 11 \pmod{12}$ is prime (256 bits).
- $q_1 = (p - 1)/2$ is prime (255 bits).
- $q_2 = (p + 1)/12$ is prime (253 bits, $\log_2 q_2 \approx 252.4$).
- Because $p \equiv 3 \pmod 4$, square roots of quadratic residues are $a^{(p+1)/4} \bmod p$.
- Every non-identity element of the simple group $`\mathrm{PSL}(2,\mathbb{F}_p)`$ has order in
  $\lbrace 2, 3, 6 \rbrace \cup \lbrace q_2, 2q_2, 3q_2, 6q_2 \rbrace \cup \lbrace q_1, p \rbrace$.

---

## 2. Modes and hash definitions

`fp256` defines two domain-separated associative modes sharing the same target group
$`\mathrm{PSL}(2,\mathbb{F}_p)`$ and canonical serialization. Applications must not mix digests from
the two modes in the same protocol domain.

### 2.1 Byte-level associative hash

Fix the public table $`M_0,\ldots,M_{255} \in \mathrm{PSL}(2,\mathbb{F}_p)`$ (§3). For a byte
string $`b_0\cdots b_{n-1}`$:

```math
H(b_0\cdots b_{n-1}) = \pi\left(M_{b_0}\cdots M_{b_{n-1}}\right), \qquad H(\varepsilon) = I,
```

where $`\pi : \mathrm{SL}(2,\mathbb{F}_p) \to \mathrm{PSL}(2,\mathbb{F}_p)`$ is the canonical sign
projection (§4). Since $\pi(\pi(A)\cdot\pi(B)) = \pi(\pm AB) = \pi(AB)$, $H$ is an exact monoid
homomorphism supporting both right- and left-extension: $H(x \Vert y) = H(x)\cdot H(y)$.

### 2.2 Element-level associative hash (ordered lists / indexed trees)

For ordered sequences of multi-byte elements $`(e_0,\ldots,e_{m-1})`$ where mid-byte splitting is not
needed (databases, ordered key-value stores, replica sync, framed lists), each element is mapped
directly to a uniform matrix in $`\mathrm{SL}(2,\mathbb{F}_p)`$ via BLAKE3 and the 3-multiplication
shear-triple bijection:

1. Compute the BLAKE3 XOF in `derive_key` mode with context
   `Associative sequence hash fp256 element draft-1` and input $e$.
2. Read successive **96-byte** blocks as three 32-byte little-endian integers $(x, y, z)$. Reject
   the block if any of $x, y, z \ge p$ or if $y = 0$ (rejection probability $< 2^{-234}$).
3. Form the shear product:
   ```math
   E(e) = \begin{pmatrix}1 & x \\ 0 & 1\end{pmatrix}
          \begin{pmatrix}1 & 0 \\ y & 1\end{pmatrix}
          \begin{pmatrix}1 & z \\ 0 & 1\end{pmatrix}
        = \begin{pmatrix}1 + xy & x + z + xyz \\ y & 1 + yz\end{pmatrix} \pmod p.
   ```

Check: $\det E(e) \equiv 1 \pmod p$ identically, and $(x, y, z) \mapsto E(e)$ is a **bijection**
onto $`\lbrace M \in \mathrm{SL}(2,\mathbb{F}_p) : c \neq 0 \rbrace`$ (covering $p/(p+1) = 1 - 1/(p+1)$ of the group uniformly;
unique inverse $y = c$, $x = (a - 1)c^{-1}$, $z = (d - 1)c^{-1}$, which automatically satisfies
$x + z + xyz = (ad - 1)c^{-1} = b$) using only 3 field multiplications and **zero inversions**.

Then for an ordered list $`(e_0,\ldots,e_{m-1})`$:

```math
H_{\mathrm{elem}}(e_0,\ldots,e_{m-1}) = \pi\left(E(e_0)\cdots E(e_{m-1})\right).
```

This eliminates explicit length-prefix framing errors and achieves **~602 MB/s** streaming
(`update_element`) / **~687 MB/s** (`hash_element`) on 1 KiB records in pure safe Rust (approaching
BLAKE3 speed on larger multi-KiB records: 1 BLAKE3 + 3 field muls + 1 matmul per element, rather
than 1 matmul per byte). Applications that already maintain a 32-byte BLAKE3 digest per item may
pass those digests directly to `hash_element` (**~330 ns/item** measured on 32-byte inputs, avoiding
per-byte matrix multiplies).

---

## 3. Byte-table generation

For each byte $k \in \lbrace 0,\ldots,255 \rbrace$:

1. Let $`\mathrm{XOF}_k`$ be BLAKE3 in `derive_key` mode with key material = the single byte $k$ and
   context string `Associative sequence hash fp256 draft-1`.
2. Read successive **128-byte** blocks as row-major $[[a,b],[c,d]]$, each entry a 32-byte
   little-endian integer. Reject if any entry $\ge p$.
3. Compute $\Delta = ad - bc \bmod p$. Reject if $\Delta = 0$ or $\Delta$ is not a quadratic residue mod $p$
   ($\Delta^{(p-1)/2} \not\equiv 1 \pmod p$). Otherwise scale into $`\mathrm{SL}(2,\mathbb{F}_p)`$:
   $s = \Delta^{(p+1)/4} \bmod p$, $M \leftarrow s^{-1} M \pmod p$.
4. Accept only if $M$'s characteristic polynomial $\lambda^2 - \mathrm{tr}(M)\lambda + 1$ is
   irreducible over $`\mathbb{F}_p`$ (Legendre symbol $\left(\frac{\mathrm{tr}(M)^2 - 4}{p}\right) = -1$)
   **and** $M^6 \neq \pm I$ (since nonsplit projective orders divide $(p+1)/2 = 6 q_2$, this
   guarantees $`\mathrm{ord}_{\mathrm{PSL}_2}(M) \ge q_2 \approx 2^{252.4}`$).
5. Store the canonical $`\mathrm{PSL}(2,\mathbb{F}_p)`$ representative $\pi(M)$.

**Published artifact (draft-1):**

- File: `tables/fp256_draft1.bin` (32768 bytes).
- SHA-256: `4fc72e0a138421c29aa40fa4399f4766f085f6ea7beb1b9c62d5b0bbf56777e1`
- Maximum accepted block index: **21**.
- Verified $`\mathrm{PSL}(2,\mathbb{F}_p)`$ generator order histogram:
  **51** of order $q_2$, **51** of order $2 q_2$, **57** of order $3 q_2$, **97** of order $6 q_2$
  (all $\ge 2^{252.4}$).

### 3.1 Accepted block indexes

```
1 1 4 0 0 0 4 2 1 4 4 0 0 3 5 0 20 0 4 4 0 2 2 15 3 0 0 0 4 0 3 1
4 3 1 4 1 8 1 0 0 5 4 2 2 2 1 2 2 2 1 0 0 5 1 4 1 2 2 0 2 1 1 1
7 2 8 0 5 6 1 5 2 2 0 5 7 0 0 0 6 5 1 8 3 4 0 4 0 1 6 5 2 1 3 2
7 1 1 13 1 1 2 2 1 1 4 3 10 6 8 3 1 1 4 1 0 0 0 13 5 0 2 3 0 5 2 3
5 0 2 0 0 1 0 2 0 0 11 0 2 0 3 12 6 0 15 2 0 0 1 0 1 1 10 7 0 2 3 1
7 0 1 1 2 15 0 21 2 9 2 5 2 1 1 1 2 0 0 8 7 5 4 0 1 0 0 0 1 0 1 2
2 4 0 0 5 1 0 3 1 3 4 5 1 7 2 1 0 8 5 1 7 0 4 4 1 1 0 0 2 2 16 0
0 0 12 4 0 6 1 3 2 0 2 7 0 19 3 1 2 0 4 0 1 0 0 0 2 2 1 13 5 11 6 0
```

---

## 4. Canonical serialization (PSL(2) sign rule)

For $`M = \begin{pmatrix}a & b \\ c & d\end{pmatrix} \in \mathrm{SL}(2,\mathbb{F}_p)`$:

- Find the first nonzero entry in row-major order $(a, b, c, d)$.
- If that entry is $> (p - 1)/2$, negate all four entries modulo $p$: $(a,b,c,d) \mapsto (-a,-b,-c,-d) \bmod p$.
- Serialize as **128 bytes**: $a \Vert b \Vert c \Vert d$, each a 32-byte little-endian unsigned integer.

Strict parsers MUST reject any digest where:
1. Any 32-byte entry is $\ge p$, OR
2. $ad - bc \not\equiv 1 \pmod p$, OR
3. The first nonzero entry is $> (p - 1)/2$ (non-canonical sign).

---

## 5. Test vectors (draft-1)

Digests are 256 hex chars (128 bytes), verified in `tests/vectors.rs`:

### 5.1 Byte mode

Context: `Associative sequence hash fp256 draft-1` (independently verified in Python big-int and Rust):

| Input | Digest (hex) |
|---|---|
| *(empty)* | `0100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000100000000000000000000000000000000000000000000000000000000000000` |
| `0x00` | `7bb570c1f56635882821d3db89e6f60ec83b0a524be726ba5acf5fd70c955d4cfc089028cddcefb49aa7ee9074e16138a3963b1dd6a5390d655fa3faa76a91f407e0889755416574aaafe0858890d27297ebd759e9a1576e81e8445fcd830d30f43ad50bd8b9c0736369b3312047c9e5acc33779c8b74134eb814cd6513611d5` |
| `0x61` (`a`) | `3dedb414846a6ab2a27c66be9ec8cdea63a42460f3e069e8fb847e80d1cd0d1936328136933dc9b5cb68c54f9c417c255d10697590bf5e156e3781b869ea4bbb9a5b08532ca5836bca729b1c08786b9066244f4ad39c9747d393b97df6f6e448bec5b9f167c3921e28eff01f18ede8f1a103f357c75c3e5f043c6893c5cad431` |
| `abc` | `6e18bf9da252882c08e191b6d362885dec353b595aaf9bf8563ecdf6ca6e1c558a4876bc46c84589d9b0fa5df4091e4eabe48ac51b57d3752494c3525904c91c895fb1bbcd47b0855de0992d9bfb7a04c27221b8662c2649d967a1a6468216e60a81e9c297cc7f6349e938692a5a2d16ad648a2dc64ec23a0c387f3d73c2966c` |
| `hello world` | `17c2906db768b1d80b80c803fd4004b87e5b379bbc9f6741707a7727c8935970204b09ec4c9439a56e88122ab54f8126911938abf601fbde53a34e4159a1ba0fa73126765bf7b3592d4b40dd03cfa80e51d2b33ffd87b5379aac7d4d09879cf67d4cef32a65bd01f0682eb9de48b0ec45c9f02becb7131950a3538a31b5bcc92` |

### 5.2 Element mode

Context: `Associative sequence hash fp256 element draft-1`:

| Call | Digest (hex) |
|---|---|
| `hash_element(b"")` | `0858b80688f09d65ad4c7e411bbbbafa4a2737be1ada79b8f5bd715707c5de28a800e15a6a2eccdb4ffe00b59683f4e9f845dfef2f2fc20ab7eb649ce1e7da4508d6ca1201029c74fc7eabd53f3c11b78be00d1d24ea2fb2b987dfa096ae3cce6ab3c4fb2c0e517af5c587e6dfff55addf5d9a5d59060093ea7be6d74b381e27` |
| `hash_element(b"abc")` | `93ebac5d447d49e949b1f491256b210fd0c0355ccda31893bda9f0b9712cd54228675ffda55060f4f9da369cb365266b742c1f90480aeb719e96d1ebaa94c138176773a850b0999d2182e1c3600ac730b5327be5a43a74ab32fa2b46ca294e137afedf79f7e918092b67c1e2235e3a36936dfa5ec5ba516f8f58dde652970c51` |
| `hash_element(b"hello world")` | `eba5bc7ce5c0369a417c9704d15d80a961ff8e168da5db76e98774be7777c11559796d66a93bf366b1c3085328fa8138678718a7b137db431d664fc2ae421b944d2af2f132445888e0cc925e17e221a0279af6157a586a0ab9f5e116abb6f6a52d48abd9b8182a82f44b958bd9eeb18cac7bdeff215cc6d8bad69d759288f7b2` |
| `hash_list(&[])` | `0100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000100000000000000000000000000000000000000000000000000000000000000` |
| `hash_list(&[b"alpha", b"beta", b"gamma"])` | `f25e2184b0c879684022434bf8f57b0173840b0335e0a85e91460e8ef171623b40ab293ebf8bca8cb5188f9f10dd9fb4cad28b76031e31abfe0af225764abcad12ffbe15e9e71b593377320f978cbcc0a5eb5a22c64c5db3142504d025f0800d3e414dbb7563bbfc25b5df9b42713f4a4a4640e7bde24f14164b0e0a3b5326de` |

---

## 6. Security targets and non-claims

### Design targets (not formal proofs)

| Property | Target / best known attack |
|---|---|
| Generic short collisions (Mullan–Tsaban) | $\sim \sqrt{p} = 2^{128}$ (classical); $\sim p^{1/3} \approx 2^{85}$ (quantum BHT on $`\mathbb{P}^1(\mathbb{F}_p)`$) |
| Bruhat + Borel + DLP preimages / $H(z)=I$ / chosen-prefix | $\ge 2^{128}$ **one-time precomputation** amortized across all targets (Borel step costs $\sim \sqrt{m\cdot p} > 2^{128}$; 256-bit $`\mathbb{F}_p^{\times}`$ DLP is practical via NFS, so the twin-safe prime stops smooth orders rather than post-Borel DLP) |
| Explicit smooth-order / central collisions | Impractical ($\mathrm{ord} \in \lbrace q_1, q_2, \ldots, p \rbrace$, all $\ge 2^{252.4}$, plus trivial orders $\lbrace 2,3,6 \rbrace$ which occur with prob $5/(p+1) \approx 2^{-253.7}$) |
| Characteristic-2 factoring (FPPR / Petit) | **Does not apply** (prime field $`\mathbb{F}_p`$) |
| Birthday baseline on $`\mathrm{PSL}(2,\mathbb{F}_p)`$ | $\sim p^{3/2} = 2^{384}$ (in **element mode**, single-element collisions on $>64$-byte inputs are capped at $2^{128}$ by BLAKE3's 256-bit internal chaining value before `finalize_xof()` expands to 96 bytes) |

### Non-claims (inherent to any group homomorphism)

| Property | Status |
|---|---|
| Unrestricted succinct repeats $(w,k)$ | **Broken in $O(1)$** in any finite group; verifiers MUST reject succinct repeat inputs. |
| MAC / PRF / length-extension resistance | **No.** Left- and right-extensible by design. |
| Opaque partial-product proofs (membership, absence, edit transitions) | **No.** $`\mathrm{PSL}_2`$ is invertible; verifying edits from an untrusted server requires per-node binding proofs (PCD, e.g. PLONK+FRI — note `seqhash-pcd` uses `zero_knowledge = false`) or a content-defined Merkle/Prolly tree ([DESIGN.md](../DESIGN.md) §4). |
| Constant-time secret inputs (byte mode) | **No.** Reference Rust byte loop indexes the 256-entry table by input byte; use oblivious selection if hashing secret data. |

---

## 7. Open questions

1. Wire format: keep 128-byte uncompressed form (no inversions on `combine`, 256-bit `det == 1` checksum) vs. 96-byte compressed encoding.
2. Independent cryptanalysis of random-generator $`\mathrm{PSL}(2,\mathbb{F}_p)`$ factoring / relations at 256 bits.
3. Optional SIMD / assembly (`mulx`/`adcx`/`adox`) 4-limb field kernel for faster byte-mode throughput.
