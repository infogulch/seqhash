# Associative Hash for Ordered Sequences: Security Analysis

This document records what is known, measured, and still open about **seqhash** table v1
(context string `Associative sequence hash 2x2 v1`). It is not a security proof.

Companion documents: [SPEC.md](SPEC.md), [DESIGN.md](DESIGN.md). Attack code and raw numbers live under `attacks/` (see especially `attacks/DLOG_ANALYSIS.md`).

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

Under an **adversarial** model (malicious inputs, forged proofs, MAC forgery), treat table v1 as broken for collision resistance in the succinct-message sense, and as malleable by design. Do not use it as a MAC or as the sole binder in a proof of inclusion / absence.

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

**Determinant homomorphism.** $\det\circ H$ lands in $\mathbb{F}_q^*$. It is preserved by any reordering that preserves the multiset of per-byte determinants—a free 64-bit abelian invariant, not a full-hash collision.

---

## 4. Expected strengths and weaknesses

**Plausible strengths (not theorems):**

- Generators are non-triangularizable over $\mathbb{F}_q$ (irreducible charpoly filter).
- Measured: 0/256 generators share an $\mathbb{F}$-rational invariant line; 0 of 32 640 generator pairs commute—so the set is not simultaneously triangularizable over $\mathbb{F}$ (and a single non-commuting pair already obstructs a common eigenline even over $\mathbb{F}_{q^2}$).
- Digests of all 65 793 strings of length $\le 2$ are distinct (measured).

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
\mathrm{P}(\mathrm{order}\mid D) \;\approx\; \tfrac12\Bigl(\frac{D}{q-1}\Bigr)^2,
\qquad
\mathrm{work} \;\approx\; 2\Big/\Bigl(\frac{D}{q-1}\Bigr)^2.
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

### 5.4 Other attacks checked

| Attack | Result |
|---|---|
| Projective order $\|\,274177$ | 0/999 156 irr words in a 2e6 sample; generators 0/256. Even with a hit, finishing the collision typically needs another $\sim 2^{64}$ factor. |
| Commuting-word + torus DLP | DLP cheap; probability two random irr words share a torus $\sim 2^{-128}$ (**estimate**). Not cheaper than birthday. |
| Determinant-only | Easy collisions on the 64-bit projection; not full-hash collisions. |
| Birthday | $\sim 2^{128}$ on short strings (**estimate** from digest / group size). |

### 5.5 Toy-field scaling (verified by direct hashing)

Same generation recipe over $\mathbb{F}_{2^n}$:

| $n$ | Gen min order | Best split order | Order-collision length | Birthday work (exp. $2^{2n}$) |
|---|---|---|---|---|
| 8 | 3855 | 255 | **510** verified | **77 226** (exp. 65 536) |
| 12 | 28 197 | 4095 | **8190** verified | miss @ 2e6 (exp. $2^{24}$) |
| 16 | $\approx 2^{24}$ | 65 535 | **131 070** verified | miss @ 4e5 (exp. $2^{32}$) |
| 20 | $\approx 2^{31}$ | 349 525 | **699 050** verified | miss @ 1e5 (exp. $2^{40}$) |

Order-attack lengths track $\sim 2^n$; birthday tracks $2^{2n}$. Extrapolating recovers §5.3.

---

## 6. Constant-time

The reference C helper indexes the generator table by input byte. That is **not** constant-time against cache attacks when the input is secret. SPEC requires oblivious selection (full-table scan or equivalent) for secret inputs. Public fingerprinting of non-secret data is unaffected.

---

## 7. Mitigations for a hypothetical v2

Ideas only—none of these is specified or implemented here.

1. **Larger field whose group order has a large prime factor.** Example candidate discussed below: $\mathbb{F}_{2^{127}}$.
2. **Prime fields** $\mathbb{F}_p$ with $p-1$ having a large prime factor, accepting slower arithmetic without PCLMUL.
3. **Forbid succinct repeats in the verification API** (already required for v1).
4. **Hybrid:** store a conventional collision-resistant hash of the expanded sequence alongside the seqhash digest; use seqhash only for associative / incremental combination among trusted parties.
5. **Do not** rely on “random short products stay irreducible” as a security argument (§4).

### 7.1 On $\mathbb{F}_{2^{127}}$

$2^{127}-1$ is a Mersenne **prime** (verified with sympy `isprime`). For $q=2^{127}$:

- Split elements have order dividing $q-1 = 2^{127}-1$ (prime) → order is $1$ or $q-1$. The smooth-order shortcut through tiny divisors of $q-1$ **goes away**.
- Torus order $q^2-1 = (q-1)(q+1)$. Factorization of $q+1 = 2^{127}+1$ begins $3 \cdot c$ with a cofactor $c$ of bit length 126 ($\approx 2^{125.4}$) (sympy `factorint` with trial limit $10^7$ left $c$ unsplit). Whether $c$ is prime was **not verified here**. Even if $c$ is prime, Pohlig–Hellman on the torus reduces to a ~126-bit DLP—far harder than today's ~46-bit factor, but not automatically “128-bit secure” without a full assessment.
- Arithmetic is ~2× wider; PCLMUL still applies with more limbs.

Moving to $2^{127}$ would raise the cost of the specific smooth-order attack we measured; it would not by itself prove collision resistance.

---

## 8. Open problems and call for cryptanalysis

1. Collision / second-preimage resistance of the concrete monoid hom, under both explicit-message and succinct-repeat models.
2. Short unexpected relations among the 256 generators (beyond order attacks on products).
3. Structure of the subgroup $\langle M_0,\ldots,M_{255}\rangle \le \mathrm{GL}(2,\mathbb{F}_q)$.
4. Whether representation-theoretic or lifting-the-exponent style attacks against Cayley hashes adapt to a random curated table.
5. Tight concrete cost of the cheapest *explicit* collision (the $2^{65}$ / $2^{89}$ estimates above are model-based, not measured runs).
6. Parameter recommendations for a v2 (field, matrix size, alphabet, keyed variants).

Reports of new attacks, tighter bounds, or unbroken parameter choices are welcome. Please include regenerable test vectors and, for claimed collisions, both a succinct description and a machine-checkable verification script.

---

## 9. References

- BLAKE3 team, BLAKE3 specification.
- Tillich & Zémor, “Hashing with $\mathrm{SL}_2$,” CRYPTO '94.
- Grassl, Ilić, Magliveras, Steinwandt, “Cryptanalysis of the Tillich–Zémor Hash Function,” J. Cryptology 24:148–156 (2011); ePrint 2009/376.
- Petit et al., Tillich–Zémor parameter papers (ICECS '08, CT-RSA '09) and follow-on preimage work.
- Repository: `attacks/DLOG_ANALYSIS.md`, `attacks/results_*.txt`.
