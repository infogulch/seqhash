# seqhash v2 research notes

Exploratory mitigations and alternative designs for the associative sequence hash.
**Does not change v1.** Code and measurements live in this directory.
Draft specification: [SPEC-v2-draft.md](SPEC-v2-draft.md).

Context: v1 is the ordered product of 256 curated matrices in \(\mathrm{GL}(2,\mathbb{F}_{2^{64}})\).
Known dents (see `docs/SECURITY.md`, `attacks/DLOG_ANALYSIS.md`): smooth \(q\pm 1\),
succinct order-collisions at \(\sim 2^{18}\) work, explicit collisions estimated \(\sim 2^{65}\)
for messages \(\le 4\,\mathrm{GiB}\).

Every factorization and primality claim below was checked with PARI/GP via `cypari2`
(`isprime` = proven; see `results_numtheory.txt`).

---

## 1. SL(2) normalization

In characteristic 2 the Frobenius \(x\mapsto x^2\) is bijective on \(\mathbb{F}_q\), so every
nonzero element has a unique square root. Hence

\[
\mathrm{GL}(2,\mathbb{F}_q)\;=\;\{\,sI:s\in\mathbb{F}_q^*\,\}\,\cdot\,\mathrm{SL}(2,\mathbb{F}_q)
\]

with unique \(s=\sqrt{\det M}\) and unique SL(2)-projection \(s^{-1}M\). Verified on the
v1 table (`sl2_norm.py`).

| Fact | Measurement |
|---|---|
| Unique square root / unique SL2 projection | 256/256 generators |
| \(\lvert\langle\det M_b\rangle\rvert\) in \(\mathbb{F}_q^*\) | \(q-1\) (full; \(\mathrm{lcm}\) of det-orders) |
| Det-only collisions among length-4 words | birthday on \(2^{64}\): 4 hits in \(3.5\cdot 10^4\) trials |
| Det-preimage via Pohlig–Hellman | free (smooth \(q-1\)); gives only the 64-bit projection |

**Collision resistance is unchanged by normalization.** Scalars are central, so
\(H_{\mathrm{SL}}(m)=s(m)^{-1}H(m)\); \(H\)-collisions and \(H_{\mathrm{SL}}\)-collisions
coincide. The order attack becomes slightly cleaner (\(H_{\mathrm{SL}}(w)^k=I\) with no
leftover scalar) at the same cost.

**Output encoding after SL2:** 3 field elements (e.g. \((a,b,c)\) with
\(d=(1+bc)a^{-1}\) when \(a\neq 0\)), so **24 bytes** for \(q=2^{64}\) or **48 bytes**
for \(q=2^{127}\), with the det\(=1\) relation as a checksum if the 4-tuple form is kept.

**Recommendation:** normalize generators (and digests) to SL(2) in any v2. It costs
nothing in security, drops a free abelian invariant an attacker already controls, and
shrinks the digest.

---

## 2. Larger field: \(\mathbb{F}_{2^{127}}\)

### Number theory (proven)

| Claim | Status |
|---|---|
| \(2^{127}-1\) prime (Mersenne) | PARI `isprime` ✓ |
| \((2^{127}+1)/3\) prime | PARI `isprime` ✓ |
| \(x^{127}+x+1\) irreducible over \(\mathbb{F}_2\) | PARI `polisirreducible` ✓ |
| \(x^{127}+x^{63}+1\) also irreducible | ✓ (alternative) |

So for \(q=2^{127}\), element orders in \(\mathrm{SL}(2,\mathbb{F}_q)\) are in
\(\{1,2,3\}\,\cup\,\{q-1\}\,\cup\,\{d:d\mid q+1\}=\{1,3,(q+1)/3,q+1\}\).
In particular there is **no smooth divisor** of \(q-1\) and the only proper divisor of
\(q+1\) is 3. The v1-style smooth-order / succinct-repeat attack is vacuous:
the cheapest non-trivial order-collision needs a message of length \(\sim 2^{125}\) bytes.

### Prototype

- Context string: `Associative sequence hash 2x2 GF2^127 v2-draft`
- Field kernel: Karatsuba PCLMUL (3 `clmul`) + reduction mod \(x^{127}+x+1\) (`fields.h`)
- Table: BLAKE3 XOF → reject until irreducible charpoly → scale to \(\det=1\)
  (`gen127.c`, max accepted block index 7; `seqhash127_table.bin`)
- Cross-checked: 20 000 random field muls vs Python big-int reference

### Speed (best of 3, 64 MiB, this box, PCLMUL + AVX-512 VPCLMUL available)

| Kernel | MB/s | ns/byte |
|---|---|---|
| v1 eager GF(\(2^{64}\)) (real table) | 90.4 | 10.6 |
| v1 lazy-xor GF(\(2^{64}\)) (real table) | **113.9** | 8.4 |
| **GF(\(2^{127}\)) Karatsuba (real table)** | **103.3** | 9.2 |
| \(\mathbb{F}_p\), \(p=2^{64}-13493\) | 69.8 | 13.7 |
| Goldilocks \(\mathbb{F}_p\) (naive red.) | 31.6 | 30.2 |
| \(\mathbb{F}_p\), \(p=2^{127}-754845\) | 14.1 | 67.5 |

**Surprise:** GF(\(2^{127}\)) is within ~10% of the best v1 kernel. Doubling the field
degree does *not* double the cost when reduction stays a handful of shifts/xors and
Karatsuba keeps the `clmul` count at 3.

### What GF(\(2^{127}\)) does *not* fix

See §6: Mullan–Tsaban / Petit generic short-collision algorithms still run in
\(\sim 2^{n/2}=2^{63.5}\) and produce collisions of length \(O(\log^2 q)\) symbols.
So GF(\(2^{127}\)) alone is a large upgrade over v1 for *order* attacks, but is **not**
128-bit collision-resistant against the known generic \(\mathrm{SL}_2\) toolkit.

---

## 3. Field survey

### 3.1 \(\mathbb{F}_{2^n}\), \(61\le n\le 192\)

Cost model for an order-collision with expanded length \(\le L\): over the divisors of
\(q\pm 1\), take the largest \(D\le L\) and pay \(\approx 2(q\pm 1)/D\) (half the elements
are split / nonsplit). Birthday baseline \(\approx 2^{1.5 n}\) on \(\mathrm{SL}_2\).
Composite \(n\) also admits the Steinwandt–Grassl–Geiselmann–Beth subfield attack
(CRYPTO 2000), so prefer prime \(n\).

**Only two prime \(n\) in range have both \(q-1\) and \(q+1\) essentially prime:**

| \(n\) | \(q-1\) | \(q+1\) | order-attack cost (\(L=2^{32}\)) | birthday |
|---|---|---|---|---|
| **61** | prime | \(3\cdot\)prime (\(\sim 2^{59.4}\)) | \(2^{60}\) | \(2^{91.5}\) |
| **127** | prime | \(3\cdot\)prime (\(\sim 2^{125.4}\)) | \(2^{126}\) | \(2^{190.5}\) |

Other notable primes: \(n=107\) (\(q-1\) prime, \(q+1\) has a \(2^{96}\) factor — still
fine); \(n=89\) (\(q-1\) prime but \(q+1\) has a \(2^{54}\) factor, so a \(2^{55}\)-byte
order-collision costs only \(2^{55}\)). Composite \(n=64\) (v1) and \(n=128\) are
smooth on the \(q-1\) side. Full table: `results_survey_binary.json`.

### 3.2 Prime-field \(\mathrm{SL}_2(\mathbb{F}_p)\)

Searched for \(p=2^k-c\) with \(p\equiv 11\pmod{12}\), \((p-1)/2\) prime and
\((p+1)/12\) prime (PARI proven). First hits:

| \(k\) | smallest \(c\) | \(\log_2\frac{p-1}{2}\) | \(\log_2\frac{p+1}{12}\) |
|---|---|---|---|
| 64 | 13 493 | 63.00 | 60.42 |
| 127 | 754 845 | 126.00 | 123.42 |
| 128 | 6 445 853 | 127.00 | 124.42 |

Order structure matches the GF(\(2^{127}\)) story (orders in
\(\{1,2,3,p,\frac{p\pm 1}{2^{\ast}},\ldots\}\)). Arithmetic: ~70 MB/s at 64-bit
(comparable to v1), ~14 MB/s at 127-bit with a naive `__int128` reduction (several×
slower than binary; a CIOS/Montgomery kernel would close much of the gap).

### 3.3 Proof-friendly fields (order structure)

| Field | largest prime factor of \(p-1\) | of \(p+1\) | usable as sole seqhash platform? |
|---|---|---|---|
| Goldilocks \(2^{64}-2^{32}+1\) | \(2^{16}\) | \(2^{52.7}\) | **no** — \(p-1\) is \(2^{32}\)-smooth |
| BN254 scalar field | \(2^{93.5}\) | \(2^{66.1}\) | marginal; \(p+1\) only 66-bit |
| BLS12-381 scalar field | \(2^{27.9}\) | \(2^{163.9}\) | **no** — \(p-1\) is tiny-smooth (2-adicity 32) |
| BabyBear / KoalaBear / Mersenne31 | \(\le 2^{9}\) | \(\le 2^{25}\) | **no** |
| Mersenne \(2^{127}-1\) as prime field | \(2^{36.2}\) (\(p-1\)) | \(2^{1}\) (\(p+1=2^{127}\)) | **no** as \(\mathbb{F}_p\) (but fine as \(\mathbb{F}_{2^{127}}\) above) |
| Binius \(\mathbb{F}_{2^{128}}\) tower | \(q-1\) has same factors as \(2^{64}\pm 1\) (max \(\sim 2^{46}\)) | max \(\sim 2^{72}\) | **no** — smoother than v1 on \(q-1\) |

**For proof systems:** if the goal is “seqhash inside a Binius / Plonkish / STARK
circuit,” the platform field’s \(p\pm 1\) smoothness is in direct conflict with
order-attack resistance. Practical options:

1. Keep seqhash in GF(\(2^{127}\)) or a safeprime field and **only verify** the digest
   inside the proof system (hash the digest with a native hash, or re-compute with a
   non-native field gadget). Costly but honest.
2. Accept that a proof-native seqhash is at best a fingerprint against accidental
   collision, not against malicious order attacks — same threat model as v1.
3. Move the platform to \(\mathrm{SL}_n\) for \(n\ge 3\) over a proof-friendly field
   (Le Coz–Battarbee–Flores–Koberda–Kahrobaei, [arXiv:2207.03987](https://arxiv.org/abs/2207.03987));
   the 2×2-specific factoring toolkit does not transfer, and high girth / expansion
   give a different story. Not investigated here.

---

## 4. Direct-product hedge

Example: \(H(m)=(H_{64}(m),\,H_{61}(m))\in\mathrm{GL}_2(\mathbb{F}_{2^{64}})\times\mathrm{GL}_2(\mathbb{F}_{2^{61}})\),
independent tables / context strings.

| Attack | v1 alone | hedge |
|---|---|---|
| Smooth-order succinct (\(D\sim 2^{54}\)) | \(\sim 2^{20}\) work (measured) | **dies** — 61-side has no divisor of \(q-1\) below \(2^{61}-1\); work \(\sim 2^{60}\) |
| Explicit order, msg \(\le 2^{32}\) B | \(\sim 2^{65}\) (est.) | \(\sim 2^{60}\) (61-side dominates) |
| Mullan–Tsaban short collision | \(\sim 2^{32}\) (lit. + structure) | MITM on Borel\(_{64}\times\)Borel\(_{61}\), code space \(\sim 2^{125}\), work \(\sim 2^{62.5}\) |
| Birthday | \(2^{128}\) (GL) / \(2^{96}\) (SL/PSL) | \(2^{192}\) (product of SLs) |

State: 64 bytes (or 48 with SL2). Speed: near-v1 if the two PCLMUL kernels are
interleaved; half if sequential. The 61-bit component can itself be SL2-normalized
to 24-byte form, for a 48-byte digest with \(\sim 2^{60}\) security against known
attacks — a clean “v1 + small premium” upgrade.

A heavier hedge \(\mathrm{GF}(2^{127})\times\mathrm{GF}(2^{61})\) pushes MT to
\(\sim 2^{(127+61)/2}=2^{94}\) and order attacks past \(2^{125}\), at 48+24 = 72 bytes
(SL2) and roughly v1 speed.

---

## 5. Generator filters beyond irreducibility

Measured on the v1 table (`filters.py`, `girth.c`):

| Filter | v1 status | Raises attack cost? |
|---|---|---|
| Irreducible charpoly | 256/256 (by construction) | Yes for *triangularizability over \(\mathbb{F}\)*; already in v1. Does **not** stop order / MT attacks on products. |
| \(\det=1\) | 0/256 | Cosmetic for collisions (see §1); do it for encoding. |
| Pairwise non-commuting | **0 / 32 640** pairs commute | Already true; follows in probability from random irr matrices. Cosmetic once products mix. |
| No shared \(\mathbb{F}_{q^2}\)-eigenline | follows from non-commuting + irr | Same. |
| Trace distribution | 256 distinct traces, 0 zero | Cosmetic. |
| Girth certificate (no word \(w\) with \(H(w)=I\)) | **girth \(> 6\)** (exhaustive: 0 relations of length \(\le 6\); \(k=3\) side \(2^{24}\) in 17 s) | A certificate up to length \(L\) rules out *only* relations of length \(\le L\). MT / order attacks produce much longer words. Cosmetic against those. Feasible exhaustive \(L\): 6 (done); \(L=8\) needs \(\sim 2^{32}\) slots \(\approx 128\,\mathrm{GB}\). |

**Honest summary:** once the 256 generators’ products reach a positive-density subset of
the group (as they do: ~50% of length-2 products are already split, matching the random
matrix rate), **no per-generator filter can block attacks that search among products**.
Filters are hygiene and encoding, not security.

---

## 6. Literature on Cayley-hash attacks (with links)

| Family | Depends on | Applies to v1? | Applies to GF(\(2^{127}\)) / safeprime SL2? |
|---|---|---|---|
| Tillich–Zémor structured generators; Grassl–Ilić–Magliveras–Steinwandt collisions ([ePrint 2009/376](https://eprint.iacr.org/2009/376), J. Cryptology 2011) | Algebraic generators built from the indeterminate \(X\); palindromic bitstrings of length \(2n+2\) | **No** — v1 uses a random curated table, not TZ generators | No |
| Steinwandt–Grassl–Geiselmann–Beth subfield / trapdoor ([CRYPTO 2000](https://doi.org/10.1007/3-540-44598-6_18)) | Composite \(n\), or a malicious defining polynomial | Softly: \(n=64\) is composite, but the concrete subfield attack needs short words hashing into a subfield copy; not demonstrated on v1. **Avoid composite \(n\) in v2.** | Avoided by prime \(n\) / prime fields |
| Geiselmann torus-DLP → long collisions | Easy DLP in \(\mathbb{F}_{q^2}^*\) | Yes in principle; messages \(\sim q\) bytes (certificational). Instantiated by our order attack. | Vacuous when \(q\pm 1\) have no small factors |
| LPS / Morgenstern expander hashes broken ([Tillich–Zémor collisions](http://www-roc.inria.fr/secret/Jean-Pierre.Tillich/publications/LPShash.pdf); full cryptanalysis [Petit–Lauter–Quisquater, ePrint 2008/173](https://eprint.iacr.org/2008/173.pdf)) | Quaternion / LPS arithmetic structure | **No** — different platform | No |
| Petit “Towards factoring in \(\mathrm{SL}(2,\mathbb{F}_{2^n})\)” ([DCC 2014](https://doi.org/10.1007/s10623-012-9743-x)); Faugère–Perret–Petit–Renault subexponential factoring ([ePrint 2011/598](https://eprint.iacr.org/2011/598)) | Char-2, 2×2; heuristic subexp. time, subexp. / poly length | Heuristic; for \(n=64\) the \(2^{n/2}=2^{32}\) “trapdoor-matrix” precomputation already matches MT. For \(n=127\) the subexp. regime is the relevant asymptotic competitor to birthday. | Yes (char 2); prime-field SL2 is outside the published char-2 algorithms |
| **Mullan–Tsaban generic short-collision search** ([ePrint 2013/415](https://eprint.iacr.org/2013/415), DCC 2016) | **Group structure of \(\mathrm{SL}_2(q)\) only** — random generators, any field | **Yes.** Heuristic + experiments: collisions of length \(O(\log q)\) (even \(q\)) or \(O(\log^2 q/\log\log q)\) in time \(O(\sqrt{q})\). Worst-case→average-case reduction under an expander hypothesis. | **Yes, at cost \(2^{n/2}\).** This is the binding constraint for any SL2 design. |

### Mapping onto v1, quantified further in this directory

1. **Central / projective-order lift of the Geiselmann idea** (`central_search.c`):
   a word whose projective order divides \(2^{32}-1\) satisfies \(H(w)^{2^{32}-1}=\lambda I\),
   so it *commutes past every suffix/prefix* after that many repeats. Hit rate for
   length-5 words: **7 hits in \(2^{35}\) trials (expected 8.0)** — rate \(2^{-32}\) as
   predicted. Concrete example `f01a96bc` has projective order \(2^{32}-1\)
   (`verify_central.py`). This is a *stronger* practical dent than the
   \(H(w)^k=I\) collision for short explicit messages: work \(2^{32}\), expanded length
   \(2^{32}\lvert w\rvert\).
2. **Mullan–Tsaban phase-1** (hash into the Borel): verified end-to-end on a
   GF(\(2^{20}\)) toy (`mt_toy.py`) — matched codes produce a matrix with bottom-left
   entry 0. Truncated-code MITM on v1 scales as \(2^{C/2}\) (`mt_demo.c`). Full
   \(2^{32}\) DP-rho was started (`rho.c`) but is a multi-hour job on this box; the
   literature + toy + central-hit-rate already pin the cost at \(\sim 2^{32}\).

**Hard conclusion:** for any \(\mathrm{SL}_2(\mathbb{F}_q)\) design the generic MT / Petit
toolkit gives short collisions in \(\sim 2^{n/2}\) (binary) or \(\sim 2^{(\log_2 p)/2}\)
(prime). Choosing a field with prime \(q\pm 1\) kills *only* the order-attack family.
It does not buy birthday-bound security.

---

## 7. Comparison table

Attack costs are against **collision resistance** under an explicit-message model,
taking the cheaper of {order-attack with msg \(\le 2^{32}\) B, Mullan–Tsaban, birthday}.
Succinct-repeat model is noted separately where it differs. Speeds from this box
(§2). “Proof-friendly” = native arithmetic in a common proof system.

| Design | Order structure | Best known attack | State | Speed (MB/s) | Proof-friendly? |
|---|---|---|---|---|---|
| **v1** GF(\(2^{64}\)) GL2 | \(q-1\) 23-bit-smooth; \(q+1=274177\cdot(\sim 2^{46})\) | **MT \(\sim 2^{32}\)**; succinct-order \(\sim 2^{20}\); explicit-order \(\sim 2^{65}\) | 32 B | 90–114 | Binius tower is GF(\(2^{128}\)), not a match |
| v1, SL2-normalized | same | same | **24 B** | same | same |
| **GF(\(2^{127}\))** SL2 (this dir) | \(q-1\) prime; \(q+1=3\cdot\)prime | **MT \(\sim 2^{63.5}\)**; order \(\sim 2^{125}\) | 64 B (48 SL2) | **103** | non-native in Binius/BN/BLS |
| GF(\(2^{61}\)) SL2 | \(q-1\) prime; \(q+1=3\cdot\)prime | MT \(\sim 2^{30.5}\) | 32 B (24 SL2) | ~v1 (PCLMUL) | non-native |
| Hedge \(2^{64}\times 2^{61}\) | see §4 | **MT \(\sim 2^{62.5}\)**; order \(\sim 2^{60}\) | 64 B (48 SL2) | ~v1 interleaved | non-native |
| Hedge \(2^{127}\times 2^{61}\) | — | MT \(\sim 2^{94}\); order \(\sim 2^{125}\) | 96 B (72 SL2) | ~v1 | non-native |
| \(\mathbb{F}_p\), \(p=2^{64}-13493\) SL2 | \((p-1)/2\), \((p+1)/12\) prime | MT \(\sim 2^{32}\) | 32 B (24 SL2) | 70 | no |
| \(\mathbb{F}_p\), \(p=2^{127}-754845\) SL2 | same shape | MT \(\sim 2^{63.5}\) | 64 B (48 SL2) | 14 (naive) | no |
| \(\mathbb{F}_p\), \(p=2^{256}-c\) SL2 (not built) | choose as in §3.2 | MT \(\sim 2^{128}\) | 128 B (96 SL2) | TBD (montgomery) | no |
| Goldilocks / BabyBear / BLS Fr alone | very smooth \(p-1\) | order attack ≪ birthday | 32–48 B | fast in-circuit | **yes, but insecure alone** |
| Binius \(\mathbb{F}_{2^{128}}\) alone | smoother than v1 | worse than v1 | 64 B | fast in-circuit | **yes, but insecure alone** |
| \(\mathrm{SL}_n(\mathbb{F}_p)\), \(n\ge 3\) (lit.) | different | no published \(2^{n/2}\) SL2-style attack | \(n^2\log p\) | slower | choose \(p\) proof-native |

---

## 8. Recommendations

1. **Any v2 should SL2-normalize** (§1). Free.
2. **Do not expect field-order hygiene alone to give birthday security in \(\mathrm{SL}_2\).**
   The binding generic attack is Mullan–Tsaban / Petit at \(2^{n/2}\). To claim ~128-bit
   collision resistance inside \(\mathrm{SL}_2\) you need \(n\ge 256\) (binary) or
   \(p\sim 2^{256}\) (prime), or a product of two fields whose Borel-code space is
   \(\ge 2^{256}\).
3. **Near-term practical upgrade, small digest:**
   hedge \(\mathrm{GF}(2^{64})\times\mathrm{GF}(2^{61})\), SL2-normalized → **48-byte**
   digest, \(\sim 2^{60}\) against known attacks, ~v1 speed. Kills the measured
   \(2^{20}\) succinct break.
4. **Near-term practical upgrade, larger digest:**
   \(\mathrm{GF}(2^{127})\) SL2 alone → **48-byte** digest, \(\sim 2^{63.5}\) (MT),
   order attacks gone, **faster than v1 eager** on this box. Or the
   \(2^{127}\times 2^{61}\) hedge for \(\sim 2^{94}\).
5. **If proof-system native arithmetic is mandatory:** do not put seqhash in
   Goldilocks / BabyBear / BLS Fr / Binius-\(\mathbb{F}_{2^{128}}\) alone. Either
   verify a non-native seqhash digest inside the circuit, or investigate
   \(\mathrm{SL}_{n\ge 3}\) over the native field ([arXiv:2207.03987](https://arxiv.org/abs/2207.03987)).
6. **Per-generator filters past irreducible charpoly + det=1 are cosmetic** against
   the attacks that matter. A girth certificate up to length 6 is already in hand
   for v1 and is cheap to recompute for a new table; it is a nice hygiene check,
   not a security argument.
7. **Lazy reduction** for GF(\(2^{64}\)) is a free ~25% speedup for v1
   (90 → 114 MB/s) and should be backported regardless of v2 plans.

---

## 9. Surprises / corrections to the brief’s expectations

1. **GF(\(2^{127}\)) does *not* make succinct-collision attacks vacuous in general** —
   only the *order-attack* family. Mullan–Tsaban still gives short collisions at
   \(2^{63.5}\). The brief’s order-structure hope is right for one attack family and
   incomplete for the generic toolkit.
2. **A projective-order (central) attack on v1 lands at \(2^{32}\) work** with
   message length \(2^{32}\lvert w\rvert\), measured hit rate matching theory. This is
   cheaper than the \(2^{65}\) explicit-\(I\) estimate for 4 GiB messages, and does not
   seem to have been called out as such in the earlier writeups (which focused on
   \(H(w)^k=I\) rather than \(H(w)^k\in Z(\mathrm{GL}_2)\)).
3. **GF(\(2^{127}\)) is as fast as v1**, not 2× slower. Karatsuba-3 + a 2-bit reduction
   polynomial is a sweet spot on modern PCLMUL/VPCLMUL hardware.
4. **Proof-friendly fields are anti-correlated with order-attack resistance.** A
   seqhash meant to live inside Binius / STARKs needs a different shape (higher-rank
   special linear, or non-native verification).
5. **Only \(n\in\{61,127\}\) among primes in \([61,192]\) have both \(q\pm 1\)
   essentially prime.** The design space of “just pick a bigger binary field” is
   thinner than it appears; \(n=128\) is a trap (smooth \(q-1\), composite degree).

---

## 10. Files

| Path | Role |
|---|---|
| `NOTES.md` | this memo |
| `fields.h` / `fields_test.py` | GF(\(2^{64}\)), GF(\(2^{127}\)), \(\mathbb{F}_{2^{64}-13493}\), Goldilocks, \(\mathbb{F}_{2^{127}-754845}\) kernels + 20k cross-checks |
| `numtheory.py` / `results_numtheory.*` | PARI factorizations + irreducibility |
| `survey_binary.py` / `results_survey_binary.*` | \(n=61..192\) order-attack cost table |
| `find_primes.py` / `results_primes.*` | safeprime-like \(p=2^k-c\) |
| `sl2_norm.py` / `results_sl2_norm.*` | SL2 decomposition + det measurements |
| `central_search.c` / `central_count*.c` / `verify_central.py` | projective-order hit-rate on v1 |
| `mt_toy.py` / `mt_demo.c` / `rho.c` | Mullan–Tsaban structure checks |
| `gen127.c` / `seqhash127.py` / `seqhash127_table.bin` / `libgf127.so` | GF(\(2^{127}\)) prototype |
| `bench.c` / `rebench127.c` / `results_bench.txt` | throughput |
| `girth.c` / `filters.py` / `results_girth.txt` | filter & girth certificate |
| `results_hedge.txt` | product-hedge cost model |

Reproduce:

```bash
../../.venv/bin/python numtheory.py
../../.venv/bin/python survey_binary.py
../../.venv/bin/python find_primes.py
../../.venv/bin/python fields_test.py
../../.venv/bin/python sl2_norm.py
gcc -O3 -march=native -pthread -o central_count5 central_count5.c -lm
./central_count5 ../../seqhash_table_v1.bin 11 8 32
gcc -O3 -march=native -o girth girth.c && ./girth ../../seqhash_table_v1.bin 3
gcc -O3 -march=native -o rebench127 rebench127.c && ./rebench127
```
