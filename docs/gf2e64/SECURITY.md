# gf2e64 — Security Analysis (gf2e64-v1.1)

Companion to [SPEC.md](SPEC.md). Construction **gf2e64** (formerly “seqhash v1” / table v1).

**Status:** analysis of **seqhash table v1.0** (context string `Associative sequence hash 2x2 v1`).
Digests and test vectors are unchanged from the initial publication; this revision adds measured
attacks and clarifies bounds. It is not a security proof.

Companion documents: [SPEC.md](SPEC.md), [DESIGN.md](DESIGN.md). Historical C/Python attack code and raw measurement logs are archived in git history at tag `gf2e64-v1.1` (under `attacks/` and `research/historical/v2-draft-archive/`).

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

**Honest overall bound (gf2e64-v1.1).** Against a malicious party who may choose inputs, the cheapest
published/measured collision paths against the gf2e64-v1 table are:

| Model | Best known cost | Notes |
|---|---|---|
| Unrestricted succinct repeats $(w,k)$ | **$O(1)$** | Every split word has $H(w)^{q-1}=I$; §5.3. Forbid in verifiers. |
| Succinct with small expanded length (small $D$) | $\sim 2^{18}$–$2^{20}$ (measured) | Search for smooth identity order; not the unrestricted model |
| Explicit central / projective, message budget $B$ | $\sim 2q/D$ for $D\approx B/\lvert w\rvert$ | Cost *curve*; §5.4. E.g. $\sim 2^{35}$ at $\le 4$ GiB; $\sim 2^{19}$ at $\sim 2^{48}$ B |
| Generic short collisions (Mullan–Tsaban) | $\sim 2^{32}$ (literature) | Heuristic; explicit length $\sim 1$ KiB ($O(\log^2 q)$ bytes) |
| Preimage / second-preimage / $H(z)=I$ / chosen-prefix | $\sim 2^{35}$–$2^{37}$ precomp + ms online | Elementary Bruhat + Borel + $\mathbb{F}_{2^{64}}^*$ DLP (§5.9); explicit length $\sim 3$–$4$ KiB; does not need FPPR |
| Birthday baseline | $\sim 2^{96}$ (PSL/SL scale) | Not $\sim 2^{128}$: det anagrams are free; SL2 collisions lift |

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
  products). Checked in CI up to length 4 by `seqhash-hygiene`; length 6 verified offline
  (`research/historical/v2-draft-archive/girth.c`). These properties rule out trivial short relations; they do **not**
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
| $(q-1)/(3\cdot 257)$ | 54.41 | $2^{20.2}$ | $2^{54.4}$ bytes |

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

**Interpretation — three models.**

1. **Unrestricted succinct** $(w,k)$ with $k$ up to $q^2-1$ (fits in two `u64`s): collision resistance is **broken in $O(1)$ work** because every split word satisfies $H(w)^{q-1}=I$ (and nonsplit words use $k=q^2-1$). Example: $H(\mathtt{0006})^{2^{64}-1}=I$.
2. **Length-capped succinct** (bound the *expanded* byte length): use the smooth-divisor identity-order model above; the $\sim 2^{18}$–$2^{20}$ figure is for small $D\approx 2^{54}$.
3. **Explicit messages:** materialize the bytes. Identity-order at 4 GiB remains expensive ($\sim 2^{65}$ est.); **central/projective** collisions are cheaper for the same budget (§5.4).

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

**Model (projective / central).** If $H(w)^D=\lambda I$, then $H(w^D\|u)=H(u\|w^D)$ for any $u$.
For $D$ dividing $q-1$ (split) or $q+1$ (nonsplit), the hit probability per random word is about
$D/(2q)$, so work $\approx 2q/D$ and expanded size $\approx D\cdot|w|$ bytes. (Identity order
$H(w)^D=I$ needs both eigenvalues in a subgroup and is roughly the square of that probability.)

The Frobenius test $t^2/n\in\mathbb{F}_{2^{32}}$ catches projective order dividing $2^{32}-1$ *or*
$2^{32}+1$ (combined rate $\approx 2^{-32}$ among random words).

**Measured**

- Length-5 search (`research/historical/central_count5.c`): **7 hits in $2^{35}$ trials** (expected $8.0$).
- Length-4 example: $w=\mathtt{f01a96bc}$ has projective order $2^{32}-1$.
  Verified: $H(w)^{2^{32}-1}=\mathtt{0x2eccc73605b0e12f}\cdot I$. Expanded length
  $4\cdot(2^{32}-1)+|u|=2^{34}-4+|u|$ bytes $\approx$ **16 GiB** (not 8 GiB).
- Length-5 example: $w=\mathtt{f78d324552}$ has projective order $(2^{32}-1)/5$; expanded length
  $\approx$ **4.0 GiB**.
- Large-$D$ example: $w=\mathtt{e0375b}$, $D=(q+1)/274177=67280421310721$,
  $H(w)^D=\mathtt{0x9c8e77afc151b919}\cdot I$ at about $2^{19}$ work with a $\sim 2^{47.5}$-byte message.

| Message budget | Identity-order est. (old §5.3 table) | Central / projective |
|---|---|---|
| 1 MiB | $2^{89}$ | $\approx 2^{49}$ |
| 4 GiB | $2^{65}$ | $\approx 2^{35.3}$ |
| $2^{40}$ B | $2^{49}$ | $\approx 2^{27.3}$ |
| $2^{48}$ B | $2^{33}$ | $\approx 2^{19}$ (measured class) |

**`check_proj` note.** Sampling $M^{((q+1)/274177)}$ for scalar-ness hits at rate $\approx 1/274177$ per
nonsplit word (expected $\approx 3.64$ per $10^6$ nonsplit samples), *not* “projective order divides 274177”
at rate $274177/(q+1)$. A scalar power already yields a commuting collision; no extra $2^{64}$ factor is required.

### 5.5 Other attacks checked

| Attack | Result |
|---|---|
| $M^{((q+1)/274177)}$ scalar | Expected $\approx 3.64$ per $\sim 10^6$ nonsplit samples (rate $1/274177$). A hit is already a central collision; see §5.4. |
| Commuting-word + torus DLP | DLP cheap; probability two random irr words share a torus $\sim 2^{-128}$ (**estimate**). Not cheaper than birthday. |
| Determinant-only | Anagrams collide for free (det is a homomorphism into $\mathbb{F}_q^*$). Distinct multisets need $\sim 2^{32}$ birthday on the projection; an SL2 collision lifts to GL via $(uv,vu)$. |
| Birthday | $\sim 2^{96}$ on short strings in $\mathrm{PSL}_2\cong\mathrm{SL}_2$ (**estimate**). Raw $\lvert\mathrm{GL}_2\rvert$ suggests $2^{128}$ but det anagrams and scalar quotient remove that margin. |

### 5.6 Generic short-collision algorithms (Mullan–Tsaban / Petit)

Independent of the smooth order of $q\pm 1$, there is a **generic** toolkit for finding short
collisions in $\mathrm{SL}_2(q)$ (and hence in $\mathrm{GL}_2(q)$ after projecting out scalars)
that depends only on the group structure:

| Work | Bound | Link |
|---|---|---|
| Mullan & Tsaban, “SL₂ homomorphic hash functions…,” DCC 2016 | Heuristic collisions of length $O(\log q)$ (even $q$) or $O(\log^2 q/\log\log q)$ (odd $q$) in time $O(\sqrt{q})$; reduction under a number-theoretic hypothesis | [ePrint 2013/415](https://eprint.iacr.org/2013/415) |
| Petit, “Towards factoring in SL(2,𝔽_{2ⁿ}),” DCC 2014; Faugère–Perret–Petit–Renault | Subexponential factoring / preimage algorithms for $\mathrm{SL}_2(\mathbb{F}_{2^n})$, including arbitrary generators | [ePrint 2011/598](https://eprint.iacr.org/2011/598) |

For $q=2^{64}$ this predicts **$\sim 2^{32}$ work** for short collisions—the same order as §5.4,
with much shorter messages ($\sim 1$ KiB rather than gigabytes). Phase-1 of the
Mullan–Tsaban meet-in-the-middle (landing in a Borel subgroup) was checked structurally on a
toy field in `research/historical/v2-draft-archive/`; a full $2^{32}$ run against table v1 was not completed here.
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

### 5.8 Preimages (Bruhat + Borel + DLP, and FPPR / Petit)

**Elementary Bruhat + Borel + DLP preimage break ($\sim 2^{35}$–$2^{37}$ precomp, ms online).**
Without needing FPPR or Gröbner bases at all, $\mathrm{GL}(2,\mathbb{F}_{2^{64}})$ admits a
direct preimage, second-preimage, universal-relation ($H(z)=I$), and chosen-prefix collision
attack combining Mullan–Tsaban’s Borel step, smooth $\mathbb{F}_{2^{64}}^*$ DLP, and the Bruhat
decomposition:

1. **One-time table precomputation:** Find $m \approx 100$–$250$ short positive words
   $w_1,\ldots,w_m$ fixing $\infty\in\mathbb{P}^1(\mathbb{F}_{2^{64}})$ (upper-triangular matrices
   $H(w_i)=\bigl(\begin{smallmatrix}\alpha_i & * \\ 0 & \beta_i\end{smallmatrix}\bigr)$) by
   matching $H(u)\cdot\infty = H(v)^{-1}\cdot\infty$. Cost: $\sim \sqrt{m\cdot q}\approx 2^{35}$–$2^{37}$
   with MITM (or $m\sqrt{q}$ memoryless).
2. **Trivial diagonal DLP:** Compute discrete logs of $(\alpha_i,\beta_i)$ in $\mathbb{F}_{2^{64}}^*$
   via Pohlig–Hellman (largest factor $6700417\approx 2^{22.7}$; milliseconds).
3. **Bruhat factorization $B_1 M_0 B_2 = T$:** Fix any generator $M_0=\bigl(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\bigr)$
   (every generator has $c\neq 0$). For any target $T$ with $t_{21}\neq 0$ (if $t_{21}=0$, e.g.
   $T=I$, pick a byte $b_1$, target $T' = T M_{b_1}^{-1}$, and append $b_1$), upper-triangular
   $B_1=\bigl(\begin{smallmatrix}\alpha_1&x_1\\0&\beta_1\end{smallmatrix}\bigr)$ and
   $B_2=\bigl(\begin{smallmatrix}\alpha_2&x_2\\0&\beta_2\end{smallmatrix}\bigr)$ satisfy
   $(B_1 M_0 B_2)_{21}=\beta_1 c \alpha_2$ and $\det(B_1 M_0 B_2)=\alpha_1\beta_1\alpha_2\beta_2\det(M_0)$
   independently of $x_1,x_2$. Solve a 2D modular subset-sum over the precomputed Borel words
   (CRT / Wagner $k$-tree / LLL; milliseconds) to match those two diagonal equations (accounting
   for the fixed diagonal shift of step 4).
4. **Match $x_1, x_2$ by $\mathbb{F}_2$-linear algebra:** Pick two non-commuting Borel words
   $w_1,w_2$ and set $u_1=w_1 w_2$, $u_2=w_2 w_1$ (identical diagonal $(\alpha,\beta)$, distinct
   top-right entries $r_1\neq r_2$). Appending $\prod_{i=0}^{63} u_{s_i}$ multiplies the diagonal
   by fixed $(\alpha^{64},\beta^{64})$ and adds
   $(r_1+r_2)\beta^{63}\sum_{i:s_i=2}(\alpha/\beta)^i$ to the top-right entry. When $\alpha/\beta$
   generates $\mathbb{F}_{2^{64}}$, $\{(\alpha/\beta)^i\}_{i=0}^{63}$ is an $\mathbb{F}_2$-basis,
   so two $64\times 64$ linear solves over $\mathbb{F}_2$ (microseconds) hit the exact required
   $x_1, x_2$ matching $(1,1)$ and $(2,2)$ of $T$; $(1,2)$ then matches automatically from
   $\det$ and $t_{21}\neq 0$.

Result: after a single $\sim 2^{35}$–$2^{37}$ precomputation per table, **any** digest $T$
(including $T=I$ or any $T=H(m)$) can be inverted to an explicit **$\sim 3$–$4$ KiB** byte string
in milliseconds.

**Asymptotic char-2 factoring (FPPR / Petit).** Independently, published algorithms compute
polynomial-length factorizations in $\mathrm{SL}(2,\mathbb{F}_{2^n})$ in heuristically
subexponential time ([ePrint 2011/598](https://eprint.iacr.org/2011/598)). Treat preimage
resistance as **broken / no claim**.

**Multicollisions and wrapping:** in a monoid homomorphism, *any* single collision $(x,y)$
(equal-length or not) immediately yields $2^t$-way multicollisions over $\{x,y\}^t$ for arbitrary
$t$ at zero extra search cost, and wraps arbitrarily as $H(P\|x\|S)=H(P\|y\|S)$. A relation
$H(z)=I$ inserts into any message as a universal second preimage.

---

## 6. Constant-time

The reference Rust implementation indexes the generator table by input byte. That is **not** constant-time against cache attacks when the input is secret. SPEC requires oblivious selection (full-table scan or equivalent) for secret inputs. Public fingerprinting of non-secret data is unaffected.

---

## 7. Related construction: gf2e127 (draft)

See [../gf2e127/SPEC.md](../gf2e127/SPEC.md) (**gf2e127-v0.1-draft**). Summary:

1. **Field $\mathbb{F}_{2^{127}}$** with prime $2^{127}-1$ and prime $(2^{127}+1)/3$: short *expanded*
   smooth-order collisions go away. **Unrestricted succinct** $(w,k)$ is still $O(1)$ in any finite
   group (orders divide $2(q^2-1)$); verifiers must reject succinct repeats.
2. **SL(2) normalization** removes the det homomorphism. Normalization is a *quotient by scalars*:
   $\pi(H(x))=\pi(H(y))$ means $H(x)=\lambda H(y)$, not necessarily equality in GL.
3. **Direct-product “hedges” are not a security lever** for collision resistance: composing
   per-component collisions (Joux-style) costs about $C_A+C_B$, not $\sqrt{C_A C_B}$.
4. Mullan–Tsaban still gives $\sim 2^{63.5}$, and because DLP in $\mathbb{F}_{2^{127}}^*$ is
   sub-second (Coppersmith 1984 / FFS), the Bruhat + Borel + DLP attack of §5.8 caps preimage
   resistance of `gf2e127` at $\sim 2^{66}$–$2^{68}$ precomp + ms online (even without FPPR).
   Prime-field $\mathrm{SL}(2,\mathbb{F}_p)$ with $p\approx 2^{256}$ (`fp256`) avoids both
   char-2 factoring and sub-$2^{128}$ Borel attacks.
5. **Forbid succinct repeats**; **hybrid** with BLAKE3/SHA-2 for adversarial binding.

Girth hygiene for gf2e64: exhaustive evidence supports girth $>6$; CI proves no $H(w)=I$ for $1\le|w|\le 4$ with correct checks (odd lengths, involutions, duplicate digests).

---

## 8. Open problems and call for cryptanalysis

1. Collision / second-preimage resistance of the concrete monoid hom, under both explicit-message and succinct-repeat models.
2. Short unexpected relations among the 256 generators (beyond order attacks on products).
3. Structure of the subgroup $\langle M_0,\ldots,M_{255}\rangle \le \mathrm{GL}(2,\mathbb{F}_q)$.
4. Whether representation-theoretic or lifting-the-exponent style attacks against Cayley hashes adapt to a random curated table.
5. Tight concrete cost of a full Mullan–Tsaban run against table v1 (bound $\sim 2^{32}$ is from the literature + structural checks; §5.4 gives a measured $2^{32}$ central-order path with long messages).
6. Parameter recommendations for other constructions (gf2e127 draft, prime-field SL2, SL₃)—see `docs/gf2e127/`.

Reports of new attacks, tighter bounds, or unbroken parameter choices are welcome. Please include regenerable test vectors and, for claimed collisions, both a succinct description and a machine-checkable verification script.

---

## 9. References

- BLAKE3 team, BLAKE3 specification.
- Tillich & Zémor, “Hashing with $\mathrm{SL}_2$,” CRYPTO '94.
- Grassl, Ilić, Magliveras, Steinwandt, “Cryptanalysis of the Tillich–Zémor Hash Function,” J. Cryptology 24:148–156 (2011); ePrint 2009/376.
- Petit et al., Tillich–Zémor parameter papers (ICECS '08, CT-RSA '09) and follow-on preimage work.
- Mullan & Tsaban, “SL₂ homomorphic hash functions: worst case to average case reduction and short collision search,” Designs, Codes and Cryptography (2016); [ePrint 2013/415](https://eprint.iacr.org/2013/415).
- Faugère, Perret, Petit, Renault, “New Subexponential Algorithms for Factoring in SL(2,𝔽₂ⁿ),” [ePrint 2011/598](https://eprint.iacr.org/2011/598).
- Repository archive (git tag `gf2e64-v1.1`): `attacks/DLOG_ANALYSIS.md`, `research/historical/`, and current [../gf2e127/NOTES.md](../gf2e127/NOTES.md).
- Steinwandt, Grassl, Geiselmann, Beth, “Weaknesses in the SL₂(𝔽₂ⁿ) hashing scheme,” CRYPTO 2000 (composite extension degree).
