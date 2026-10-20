# Associative Hash for Ordered Sequences: Security Analysis

**Status:** analysis of **seqhash table v1.0** (context string `Associative sequence hash 2x2 v1`).
Digests and test vectors are unchanged from the initial publication; this revision adds measured
attacks and clarifies bounds. It is not a security proof.

Companion documents: [SPEC.md](SPEC.md), [DESIGN.md](DESIGN.md). Attack code and raw numbers live under `attacks/` (see especially `attacks/DLOG_ANALYSIS.md`). Further exploratory notes: `research/v2/NOTES.md`.

---

## 1. Relation to Cayley hashes

Seqhash is a **Cayley hash** (also called a hash from a expander / group walk): the digest is the product of generators along the input word in a non-abelian group—in this case $\mathrm{GL}(2,\mathbb{F}_{2^{64}})$.

Related constructions and breaks (cited carefully; this is not an exhaustive survey):

| Work | Notes |
|---|---|
| Zémor (early 1990s) | Hashing via walks on $\mathrm{SL}_2$; early instances broken. |
| Tillich–Zémor (CRYPTO '94) | Product in $\mathrm{SL}_2(\mathbb{F}_{2^n})$ with structured generators built from the indeterminate $X$. |
| Grassl, Ilić, Magliveras, Steinwandt (J. Cryptology 2011; ePrint 2009/376) | Practical collisions for Tillich–Zémor: palindromic bit strings of length $2n+2$, found in seconds for parameters of interest. Also hits related Petit et al. proposals (ICECS '08, CT-RSA '09). |
| Petit et al. | Parameter tweaks and analyses around Tillich–Zémor; later subject to the Grassl et al. attack and to preimage algorithms (Petit, SAC 2010 slides / papers). |
| LPS / Ramanujan graphs | Lubotzky–Phillips–Sarnak Cayley graphs have been proposed as hash substrates; **unclear to this author** how much of that literature transfers to a random curated $\mathrm{GL}(2,2^{64})$ table—flagged as uncertain. |

Seqhash differs from Tillich–Zémor in using a **fixed random-looking table** filtered for irreducible characteristic polynomials, rather than algebraic generators in $X$. That removes the specific Grassl et al. trapdoor that used the polynomial structure—but it does **not** imply collision resistance. Open problems for this design are listed in §8.

---

## 2. Threat model

Seqhash is aimed at **mutually trusting parties** who want a shape-independent fingerprint of an ordered sequence (replicas, editors, checksums). The interesting questions under that model are accidental collisions and implementation bugs.

Under an **adversarial** model (malicious inputs, forged proofs, MAC forgery), treat table v1 as
**not collision-resistant** in any model that matters for short or succinct messages, and as
malleable by design. Do not use it as a MAC or as the sole binder in a proof of inclusion / absence.

**Honest overall bound (v1.0).** Against a malicious party who may choose inputs, the cheapest
published/measured collision paths against table v1 are:

| Model | Best known cost | Notes |
|---|---|---|
| Succinct repeats $(w,k)$ | $\sim 2^{18}$–$2^{20}$ (measured) | §5.3; forbid in verifiers |
| Explicit message, length $\sim 2^{33}$ B | $\sim 2^{32}$ (measured rate) | §5.4 central / projective order |
| Explicit message $\le 4$ GiB, $H(w)^k=I$ | $\sim 2^{65}$ (estimate) | §5.3 |
| Generic short collisions (Mullan–Tsaban / Petit) | $\sim 2^{32}$ (literature) | §5.6; length $O(\log^2 q)$ symbols |
| Birthday on short strings | $\sim 2^{128}$ (GL) / $\sim 2^{96}$ (PSL) | baseline only |

Among trusting peers who never accept succinct repeats and who feed ordinary-length data,
accidental collision risk remains the practical concern; the adversarial figures above still
apply if any party becomes malicious.

---

## 3. Algebraic facts

Let $q = 2^{64}$. Verified factorizations:

$$
\begin{align*}
q-1 &= 3\cdot 5\cdot 17\cdot 257\cdot 641\cdot 65537\cdot 6700417,\\
q+1 &= 274177\cdot 67280421310721,\\
q^2-1 &= (q-1)(q+1)\quad\text{(nine prime factors; largest }\approx 2^{45.94}\text{)}.
\end{align*}
$$

Note: $3\cdot 5\cdot 17\cdot 257\cdot 641\cdot 65537 \approx 2^{41.32}$, **not** $2^{32}-1$. ($641$ divides $2^{32}+1$.)

For $M\in\mathrm{GL}(2,\mathbb{F}_q)$:

| Charpoly type | Order divides | Useful identity |
|---|---|---|
| Irreducible (nonsplit torus) | $q^2-1$ | $M^{q+1} = \det(M)\cdot I$ |
| Split, distinct eigenvalues | $q-1$ | — |
| Repeated eigenvalue, non-scalar | $2(q-1)$ | — |
| Scalar | $q-1$ | — |

Discrete logs in $\mathbb{F}_{q^2}^*$ are easy by Pohlig–Hellman (largest factor $\approx 2^{46}$; BSGS cost around $2^{23}$). That alone does not break the hash; it is the tool behind several of the attacks below.

**Determinant homomorphism and SL(2).** In characteristic 2 every nonzero field element has a
unique square root (Frobenius is bijective), so
$\mathrm{GL}(2,\mathbb{F}_q)=\{\,sI:s\in\mathbb{F}_q^*\,\}\cdot\mathrm{SL}(2,\mathbb{F}_q)$
with unique $s=\sqrt{\det M}$. Thus $\det\circ H$ is a free abelian component of the digest.
It is preserved by any reordering that preserves the multiset of per-byte determinants.
Collisions on this 64-bit projection cost about a birthday on $\mathbb{F}_q^*$ ($\sim 2^{32}$);
they are **not** full-hash collisions. Table v1.0 keeps the 32-byte $\mathrm{GL}_2$ encoding
(four field elements). An SL(2)-normalized 24-byte encoding is a **v2** concern (see §7); it
would not by itself raise the cost of the attacks in §5.

---

## 4. Expected strengths and weaknesses

**Plausible strengths (not theorems):**

- Generators are non-triangularizable over $\mathbb{F}_q$ (irreducible charpoly filter).
- Measured: 0/256 generators share an $\mathbb{F}$-rational invariant line; 0 of 32 640 generator pairs commute—so the set is not simultaneously triangularizable over $\mathbb{F}$ (and a single non-commuting pair already obstructs a common eigenline even over $\mathbb{F}_{q^2}$).
- Digests of all 65 793 strings of length $\le 2$ are distinct (measured).
- **Table hygiene (measured, v1.0):** 0 of 32 640 generator pairs commute; no nonempty word of
  length $\le 6$ hashes to $I$ (girth $>6$; exhaustive meet-in-the-middle on length-$\le 3$
  products). Checked in CI up to length 4 by `check_table_props.py`; length 6 verified offline
  (`research/v2/girth.c`). These properties rule out trivial short relations; they do **not**
  stop the product-level attacks of §5.

**Hard weaknesses (design or measured):**

- Full malleability / length extension: $H(x\|y)=H(x)H(y)$.
- Invertibility: $H(y)=H(x)^{-1}H(xy)$.
- Smooth order of $\mathrm{GL}(2,\mathbb{F}_q)$ subgroups → order attacks (§5).
- Opaque partial products do not bind (§DESIGN.md).

**Filter consequences (measured).** An irreducible characteristic polynomial already rules out an $\mathbb{F}$-rational eigenline, so a separate global triangularizability / common-invariant-subspace check is unnecessary once every generator passes the per-matrix filter. Among 3000 random products of length 2–16, **1498 (49.9%)** had irreducible charpoly—about the same rate as a random matrix in $\mathrm{GL}(2,q)$. Irreducibility of short products is therefore not a distinguishing property of the table.

---

## 5. Attack results (table v1, measured unless marked estimate)

Full writeup: `attacks/DLOG_ANALYSIS.md`.

### 5.1 Generator orders

All 256 generators are irreducible (by construction).

| Quantity | Value |
|---|---|
| Min multiplicative order | $\approx 2^{118.41}$ (byte 177) |
| Max | $q^2-1$ (132/256 generators) |
| Orders $< 2^{40}$ | **0** |
| Projective order | **all 256 equal to $q+1$** |
| Min det-order | $\approx 2^{54.41}$ |

So there is no practical collision of the form $b^k$ vs empty from a tiny generator order.

### 5.2 Short words

Among all 65 536 length-2 words: 50.3% irreducible, 49.8% split, 0 scalar/repeated. Min split order $\approx 2^{55}$. **Zero** length-2 or sampled longer words had order dividing $2^{32}-1$ or the $\approx 2^{41.3}$-smooth divisor, or order $< 2^{40}$.

Every split word $w$ satisfies $H(w)^{q-1}=I$ (verified by fast exp on concrete examples)—a **certificational** collision $w^{q-1}$ vs empty of length $\approx 2^{64}|w|$ bytes.

### 5.3 Smooth-order / succinct collisions (the real dent)

Model (**estimate**): a random word is split with probability $\approx 1/2$; then

$$
\mathrm{P}(\mathrm{order}\mid D) \;\approx\; \tfrac12\left(\frac{D}{q-1}\right)^2,
\qquad
\mathrm{work} \;\approx\; 2\Big/\left(\frac{D}{q-1}\right)^2.
$$

| Target $D$ | $\approx 2^{\cdot}$ | Work (est.) | Expanded message (est.) |
|---|---|---|---|
| $2^{32}-1$ | 32 | $2^{65}$ | $2^{32}$ bytes |
| $(q-1)/65537$ | 48 | $2^{33}$ | $2^{48}$ bytes |
| $(q-1)/(3\cdot5\cdot17)$ | 54.41 | $2^{20.2}$ | $2^{54.4}$ bytes |

Under an expanded-message budget (**estimates** from `attacks/results_cost.txt`):

| Expanded msg $\le$ | Work $\approx$ |
|---|---|
| 1 MiB ($2^{20}$ B) | $2^{89}$ |
| 4 GiB ($2^{32}$ B) | $2^{65}$ |
| $2^{48}$ B | $2^{33}$ |

**Measured** for $D = 23925738098196565 \approx 2^{54.41}$:

- First hit at trial **270 746**; three hits in 5 000 000 trials (1.32 s).
- Concrete verified example:

```
word  = 7a6214bc
order = 23925738098196565
H( (7a6214bc) repeated `order` times ) = I = H(empty)
```

Verified: $M^{\mathrm{order}}=I$, type split, and $H(w\cdot 100)=M^{100}$. Expanded length $\approx 2^{56.4}$ bytes.

A search for $D\approx 2^{48}$ ran for 8 minutes ($\approx 2^{28.25}$ trials at $\approx 0.66$ M/s) with **0 hits**—consistent with expected work $2^{33}$ (ETA ~3.6 h at that rate; not completed).

**Interpretation.** In a model that allows the adversary to output a succinct description $(w,k)$ meaning “$w$ repeated $k$ times,” collision resistance is broken at roughly $2^{18}$–$2^{20}$ work. In a model that requires explicit expanded messages, a $2^{56}$-byte string is not producible; the cheapest estimated explicit attacks still sit well below generic birthday ($2^{128}$) but were not run to completion for the $2^{65}$ / $2^{89}$ budgets.

**Application rule (normative in SPEC):** verifiers must not accept succinct/exponentiated repeats as inputs.

### 5.4 Central / projective-order collisions (new measured dent)

A weaker condition than $H(w)^k=I$ still yields a useful collision: if $H(w)^k=\lambda I$ is
**central** (a scalar matrix), then $H(w)^k$ commutes with every matrix, so for any string $u$,

$$
H(w^k\|u)\;=\;H(u\|w^k).
$$

For a split word the projective order is $\mathrm{ord}(a/b)$ where $a,b$ are the eigenvalues.
That ratio lies in a subfield isomorphic to $\mathbb{F}_{2^{32}}$ precisely when a cheap
Frobenius test on $(\mathrm{trace},\det)$ holds. Expected hit rate $\approx 2^{-32}$ per random word.

**Measured** (length-5 words, `research/v2/central_count5.c`):

- **7 hits in $2^{35}$ trials** (expected $8.0$) at $\approx 255$ Mwords/s.
- Example: $w=\mathtt{f01a96bc}$ has projective order $2^{32}-1=3\cdot 5\cdot 17\cdot 257\cdot 65537$.
  Verified: $H(w)^{2^{32}-1}=\mathtt{0x2eccc73605b0e12f}\cdot I$ (scalar, not $I$), and
  $H(w^k\|u)=H(u\|w^k)$ for $k=2^{32}-1$ (`research/v2/verify_central.py`).
- Expanded length for that commuting collision: $k\cdot\lvert w\rvert+\lvert u\rvert\approx 2^{33}$ bytes
  ($\approx 8$ GiB for $\lvert w\rvert=4$).

**Cost.** Work $\sim 2^{32}$ to find such a $w$; the colliding pair is two explicit messages of
length $\sim 8$ GiB that differ by moving a long central block past a short $u$. This is cheaper
than the §5.3 estimate for an explicit $H(w)^k=I$ collision at a 4 GiB budget ($\sim 2^{65}$),
and is the **binding explicit-message dent** presently measured against table v1.

### 5.5 Other attacks checked

| Attack | Result |
|---|---|
| Projective order $\|\,274177$ | 0/999 156 irr words in a 2e6 sample; generators 0/256. Even with a hit, finishing the collision typically needs another $\sim 2^{64}$ factor. |
| Commuting-word + torus DLP | DLP cheap; probability two random irr words share a torus $\sim 2^{-128}$ (**estimate**). Not cheaper than birthday. |
| Determinant-only | Birthday $\sim 2^{32}$ on the 64-bit projection (§3); not full-hash collisions. |
| Birthday | $\sim 2^{128}$ on short strings in $\mathrm{GL}_2$ (**estimate**); $\sim 2^{96}$ in $\mathrm{PSL}_2$. |

### 5.6 Generic short-collision algorithms (Mullan–Tsaban / Petit)

Independent of the smooth order of $q\pm 1$, there is a **generic** toolkit for finding short
collisions in $\mathrm{SL}_2(q)$ (and hence in $\mathrm{GL}_2(q)$ after projecting out scalars)
that depends only on the group structure:

| Work | Bound | Link |
|---|---|---|
| Mullan & Tsaban, “SL₂ homomorphic hash functions…,” DCC 2016 | Heuristic collisions of length $O(\log q)$ (even $q$) or $O(\log^2 q/\log\log q)$ in time $O(\sqrt{q})$; worst-case→average-case under an expander hypothesis | [ePrint 2013/415](https://eprint.iacr.org/2013/415) |
| Petit, “Towards factoring in SL(2,𝔽_{2ⁿ}),” DCC 2014; Faugère–Perret–Petit–Renault | Subexponential factoring / preimage algorithms for $\mathrm{SL}_2(\mathbb{F}_{2^n})$, including arbitrary generators | [ePrint 2011/598](https://eprint.iacr.org/2011/598) |

For $q=2^{64}$ this predicts **$\sim 2^{32}$ work** for short collisions—the same order as §5.4,
with much shorter messages ($O(\log^2 q)$ symbols rather than gigabytes). Phase-1 of the
Mullan–Tsaban meet-in-the-middle (landing in a Borel subgroup) was checked structurally on a
toy field in `research/v2/`; a full $2^{32}$ run against table v1 was not completed here.
**Treat $\sim 2^{32}$ as the adversarial collision bound for short explicit messages.**

Tillich–Zémor / Grassl et al. attacks that exploit *algebraic* generators in $X$ do **not**
apply to this random curated table (§1). The generic SL₂ algorithms do.

### 5.7 Toy-field scaling (verified by direct hashing)

Same generation recipe over $\mathbb{F}_{2^n}$:

| $n$ | Gen min order | Best split order | Order-collision length | Birthday work (exp. $2^{2n}$) |
|---|---|---|---|---|
| 8 | 3855 | 255 | **510** verified | **77 226** (exp. 65 536) |
| 12 | 28 197 | 4095 | **8190** verified | miss @ 2e6 (exp. $2^{24}$) |
| 16 | $\approx 2^{24}$ | 65 535 | **131 070** verified | miss @ 4e5 (exp. $2^{32}$) |
| 20 | $\approx 2^{31}$ | 349 525 | **699 050** verified | miss @ 1e5 (exp. $2^{40}$) |

Order-attack lengths track $\sim 2^n$; birthday tracks $2^{2n}$. Extrapolating recovers §5.3. The central-order dent of §5.4 is the even-$q$ twin of the same lattice.

---

## 6. Constant-time

The reference C helper indexes the generator table by input byte. That is **not** constant-time against cache attacks when the input is secret. SPEC requires oblivious selection (full-table scan or equivalent) for secret inputs. Public fingerprinting of non-secret data is unaffected.

---

## 7. Mitigations for a hypothetical v2

A draft design lives in `research/v2/` (see `SPEC-v2-draft.md` once published in-tree). Summary of
what helps, with honest limits:

1. **Larger field with prime $q\pm 1$.** $\mathbb{F}_{2^{127}}$ with $x^{127}+x+1$: both $2^{127}-1$
   and $(2^{127}+1)/3$ are prime (PARI proven). Order / succinct-repeat attacks become vacuous.
   **Does not** remove the Mullan–Tsaban $2^{n/2}\approx 2^{63.5}$ generic bound.
2. **SL(2) normalization** of generators and digests (unique $\sqrt{\det}$ scaling). Shrinks the
   digest to 24 bytes over $\mathbb{F}_{2^{64}}$ or 48 bytes over $\mathbb{F}_{2^{127}}$; removes the
   free abelian det component. **Does not** raise collision cost (§3). Out of scope for v1.0
   (output-preserving); planned for v2.
3. **Direct-product hedge** (e.g. $\mathrm{GF}(2^{64})\times\mathrm{GF}(2^{61})$) lifts simultaneous
   MT cost toward $2^{62.5}$ and kills the $2^{20}$ succinct break; see `research/v2/NOTES.md`.
4. **Forbid succinct repeats** in the verification API (already required for v1).
5. **Hybrid** with BLAKE3/SHA-2 of the expanded sequence for adversarial settings.
6. **Do not** rely on “random short products stay irreducible” or on girth certificates alone (§4).

### 7.1 On $\mathbb{F}_{2^{127}}$

$2^{127}-1$ and $(2^{127}+1)/3$ are both **prime** (PARI `isprime`, proven). For $q=2^{127}$:

- Split elements have order $1$ or $q-1$; nonsplit orders divide $q+1=3\cdot$(126-bit prime).
  The smooth-order shortcut **goes away**.
- Mullan–Tsaban / Petit still give short collisions in $\sim 2^{63.5}$ work.
- Measured prototype throughput on this platform is comparable to v1 (PCLMUL Karatsuba);
  see `research/v2/results_bench.txt`.

Moving to $2^{127}$ is a clear upgrade for order attacks; claiming ~128-bit collision resistance
inside $\mathrm{SL}_2$ additionally needs $n\ge 256$, a prime field $p\sim 2^{256}$, a two-field
product whose Borel-code space is $\ge 2^{256}$, or a move to $\mathrm{SL}_{n\ge 3}$.

---

## 8. Open problems and call for cryptanalysis

1. Collision / second-preimage resistance of the concrete monoid hom, under both explicit-message and succinct-repeat models.
2. Short unexpected relations among the 256 generators (beyond order attacks on products).
3. Structure of the subgroup $\langle M_0,\ldots,M_{255}\rangle \le \mathrm{GL}(2,\mathbb{F}_q)$.
4. Whether representation-theoretic or lifting-the-exponent style attacks against Cayley hashes adapt to a random curated table.
5. Tight concrete cost of a full Mullan–Tsaban run against table v1 (bound $\sim 2^{32}$ is from the literature + structural checks; §5.4 gives a measured $2^{32}$ central-order path with long messages).
6. Parameter recommendations for a v2 (field, matrix size, alphabet, keyed variants)—draft in `research/v2/`.

Reports of new attacks, tighter bounds, or unbroken parameter choices are welcome. Please include regenerable test vectors and, for claimed collisions, both a succinct description and a machine-checkable verification script.

---

## 9. References

- BLAKE3 team, BLAKE3 specification.
- Tillich & Zémor, “Hashing with $\mathrm{SL}_2$,” CRYPTO '94.
- Grassl, Ilić, Magliveras, Steinwandt, “Cryptanalysis of the Tillich–Zémor Hash Function,” J. Cryptology 24:148–156 (2011); ePrint 2009/376.
- Petit et al., Tillich–Zémor parameter papers (ICECS '08, CT-RSA '09) and follow-on preimage work.
- Mullan & Tsaban, “SL₂ homomorphic hash functions: worst case to average case reduction and short collision search,” Designs, Codes and Cryptography (2016); [ePrint 2013/415](https://eprint.iacr.org/2013/415).
- Faugère, Perret, Petit, Renault, “New Subexponential Algorithms for Factoring in SL(2,𝔽₂ⁿ),” [ePrint 2011/598](https://eprint.iacr.org/2011/598).
- Repository: `attacks/DLOG_ANALYSIS.md`, `attacks/results_*.txt`, `research/v2/NOTES.md`.
