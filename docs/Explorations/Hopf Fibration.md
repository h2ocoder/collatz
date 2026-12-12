# Hopf Fibration Lens

**Status:** Exploratory. One exact identity, one exact-plus-asymptotic indexing result, three negative results that bound what the picture can do.
**Companion:** [[Gaussian Embedding]], [[Affine Orbit Structure]], [[Orbital Triple Mapping]], [[Dropping Genus]], [[Stopping Point]]
**Notebook:** `notebooks/20-hopf-fibration.ipynb`
**Module:** `collatz/embeddings/hopf.py`; Paper 2 circle helpers in `collatz/geometry.py`

## The Hopf fibration

$S^3 = \{(z_1, z_2) \in \mathbb{C}^2 : |z_1|^2 + |z_2|^2 = 1\}$, and

$$h(z_1, z_2) = \bigl(2 z_1 \bar z_2,\; |z_1|^2 - |z_2|^2\bigr) \in \mathbb{C} \times \mathbb{R} \cong \mathbb{R}^3 .$$

Fibres $h^{-1}(p) = \{e^{i\theta}(z_1, z_2)\}$ are great circles, fixed by the ratio $z_1/z_2 \in \mathbb{CP}^1$. They are pairwise disjoint, fill $S^3$, and any two are linked exactly once. The family of fibres is a two-parameter continuum (indexed by $S^2$).

## Identity: the orbital triple is a Hopf image

Put the [[Gaussian Embedding]] $z(n) = n + d\,i$ on the real slice of $S^3$: $(z_1, z_2) = (n, d)/\sqrt{n^2 + d^2}$. Then

$$h(z_1, z_2) = \frac{(2nd,\; 0,\; n^2 - d^2)}{n^2 + d^2} = \frac{(b,\, 0,\, a)}{c}, \qquad (a, b, c) = \text{orbital\_triple}(n).$$

So the [[Orbital Triple Mapping]] of Paper 1 **is** the Hopf map evaluated at $z(n)$, unnormalised. Verified exactly (`Fraction`) for all odd $n < 20001$ and at random fibre phases in floating point.

This is classical -- the Hopf map on real points is the Pythagorean / spinor double-angle parametrisation, and Paper 1's "square the Gaussian integer" is the same map. What is new is only the wiring to dropping data. Cite; don't claim.

## Fibres are indexed by dropping genus

The fibre of $n$ is fixed by $n/d$. Within an affine subgroup with parameters $(k, s)$, [[Affine Orbit Structure]] gives $d = mn + C$, $m = 3^s/2^{k-s}$, so

$$\frac{n}{d} \;\longrightarrow\; \frac{2^{k-s}}{3^s}, \qquad n\,\Bigl|\frac{d}{n} - m\Bigr| = |C| .$$

Every $(k, s)$ subgroup converges onto **one** fibre (`genus_fiber_base(k, s)`), at rate $1/n$, with the [[Dropping Modulus]] appearing as the piecewise-constant level $|C|$. Distinct $(k, s)$ give distinct slopes, hence disjoint circles, each pair linked once. If the [[Orbital Oddity Conjecture]] holds ($s$ a function of $k$) then there is exactly one fibre per [[Dropping Set]]; the notebook finds no counterexample for $n < 6000$.

After the unitary $(z_1, z_2) \mapsto (z_1 - iz_2, z_1 + iz_2)/\sqrt2$ the real meridian becomes the equator and all dropping fibres lie on the Clifford torus; stereographically they are its Villarceau circles. The notebook draws them and confirms Gauss linking number $\pm1$ for every pair, $0$ for an unlinked control.

## Three limits (negative results)

1. **Linking carries no information.** The linking number is $1$ for every pair of Hopf fibres. It cannot distinguish any two integers or genera. All arithmetic content lives in *which* fibre (the slope) and *where along* it (the phase), never in the linking.
2. **The bundle is trivial where the arithmetic lives.** The $y$-coordinate of `hopf_image` is identically $0$ and $d < n$, so every base point lies on the arc $0 < d/n < 1$ of the real meridian. An arc is contractible; the bundle restricted to it has a global section (the real slice itself). The Hopf invariant, $\pi_3(S^2) = \mathbb{Z}$, is invisible from dropping data.
3. **Fibre phase needs a choice.** With the real slice every $n$ has phase $0$. The notebook uses the multiplicative phase $\{\log_2 n\}$; then one dropping step rotates the phase by
   $$\{\log_2(d/n)\} \to \{s \log_2 3\}, \qquad \text{correction } \approx \frac{C}{m\,n \ln 2},$$
   i.e. $s$ steps of the irrational rotation by $\log_2 3$. This is the affine law re-expressed on the circle -- the bridge to the Sturmian / three-distance work, but not new information.

## Paper 2's Stopping Circles are pencils, not fibres

$\text{StoppingCircle}_n$ passes through $(0,0)$, $S(n) = (d-n, d)$, $(0,d)$, $(d-n, 0)$: it is the circle with **diameter** $[0, S(n)]$ -- centre $S/2$, radius $|S|/2$ (`stopping_circle_paper2`). All of them contain the origin, so they are the opposite of a fibration.

Their overlap has exact structure. Within a [[Stopping Modulus]], $S(n) = ((m-1)n + C, mn + C)$ is affine in $n$, so the [[Stopping Point]]s are collinear on a line $L$ (the [[Stopping Point Line Conjecture]] lines). By Thales, $P$ is on the circle with diameter $[0,S]$ iff $P\cdot(P - S) = 0$; the foot $F$ of the perpendicular from the origin to $L$ satisfies this for every $S \in L$. Hence:

> **Every Stopping Circle of a Stopping Modulus passes through the origin *and* a second fixed point $F$** (`stopping_pencil_point`). The family is a coaxal (elliptic) pencil.

For Stopping Class 3 ($m = 3/4$, $C = 1/4$): $L$ is $3x + y = 1$ and $F = (3/10, 1/10)$. This is the "strong relationship" of Figure 7 in the paper. Verified exactly for odd $n < 3000$: $F$ is on its own circle and is constant across each $(k, s, C)$ subgroup.

In **circle space** (a circle $\leftrightarrow$ the point $(c_x, c_y, r)$; Möbius-invariantly, a point of de Sitter space in $\mathbb{R}^{3,1}$), circles through the origin are exactly the light cone $r = |c|$, and each Stopping Modulus is one branch of a hyperbola on it. That is the honest "location in hyperspace" of the Stopping Circles.

Side fact: $S(n) = (d-n, d)$ and $z(n) = (n, d)$ are the same lattice point in two bases (shear $\begin{pmatrix}-1&1\\0&1\end{pmatrix}$, unimodular). Paper 2's Stopping Point is Paper 1's Gaussian vector sheared. Inversion $z \mapsto 1/\bar z$ carries the pencil through $0$ and $F$ to a pencil of lines through $1/\bar F$ -- the Stopping Circles and the Stopping Point Lines are the same object under inversion.

## The pencil points form rays (exact)

Write the stopping-point line of a subgroup as $S(n) = (C, C) + n\,(m-1, m)$. The foot of the perpendicular from the origin is

$$F = C \cdot G(m), \qquad G(m) = (1, 1) - \frac{2m - 1}{2m^2 - 2m + 1}\,(m - 1,\ m), \qquad |F| = \frac{|C|}{\sqrt{2m^2 - 2m + 1}} .$$

So the pencil points of **all** Stopping Moduli of one $(k, s)$ class are collinear on the ray through the origin in direction $G(m)$, spaced by the intercept $C$ (`pencil_ray_direction(k, s)`; 0 failures over 1040 subgroups below 20000; 53 classes, one ray each). The integers $C \cdot 2^{k-s}$ read $1;\ 5;\ 19, 23;\ 65, 73, 85;\ 211, 227, \dots$ — these are the cycle-equation numerators $r(v)$, i.e. the minimal elements of the $3x{+}k$ cycles of OEIS A226607 with $k = 2^{k-s} - 3^s$ (see `research/investigate-ternary-llms/Primes and the Circuit.md` §9; correspondence is Lagarias 1990). The ray lattice is therefore a geometric arrangement of A226607, nothing more.

Two restatements of the cycle equation in Paper 2's own language, for the record (exact, not results):
- The $y$-intercept of a Stopping Point Line is its fixed point $n^* = C/(1-m)$, because $S_x = d - n = 0$ there. A nontrivial $3x+1$ cycle exists iff some line crosses the $y$-axis at an integer of its own residue class. Below 20000 the only integer $n^*$ is $1$ (the Set$_3$ word, i.e. the trivial cycle), and every subgroup's first member exceeds its $n^*$ — which is just what "dropping" means.
- The crude bound $n_0 \le 2^{E-S}(3^S - 2^S)/(2^E - 3^S)$ from maximising the numerator gives $n_0 \le 1.46\cdot10^9$ for the $(41, 65)$ convergent, inside Barina's verified $2^{71}$; with $2^{71}$ it excludes every $S \le 115$. The vault's slack inequality (`Why 3x+1 is Special.md` §2) is far sharper ($S \ge 7.2\cdot10^{10}$, matching Hercher–Puchert). The path-to-proof "last gap" at $(41, 65)$ was never open.

## The complex-lift door is closed (topology)

The earlier hope was a lift whose base points leave the real meridian, so that the Hopf invariant could obstruct something. It cannot, for any arithmetic lift whatsoever:

> **Lemma.** Let $B \subset S^2$ be countable. Then the Hopf bundle restricted to $B$ admits a global section.
>
> *Proof.* $S^2$ is uncountable, so some $p \notin B$. $S^2 \setminus \{p\} \cong \mathbb{R}^2$ is contractible, hence every bundle over it is trivial and has a section; restrict it to $B$. $\square$

Any embedding of $\mathbb{N}$ (or of the dropping data, or of parity words) into the base is countable, so the phase along fibres can always be chosen consistently and $\pi_3(S^2) = \mathbb{Z}$ never enters. This is not a limitation of the Gaussian lift; it is a limitation of *discreteness*. Only a construction with a genuinely two-dimensional continuum of base points (a family indexed by $\mathbb{Z}_2 \times$ something continuous, say) could ever see the invariant, and nothing in the problem supplies one.

For the record, the two-step lift $(z_1, z_2) = (z(n), z(d))$ was computed anyway (odd $n < 30000$): base points do leave the meridian ($\arg(z_1/z_2) \in [-0.29, 0.32]$), and they sit in 448 cells at $\bigl(\text{genus}(n), \text{genus}(d)\bigr)$ with centre $\arctan m_n - \arctan m_d$ (predicted to $10^{-4}$) and spread shrinking like $1/n$. The fibre phase in that lift is $\arg z(d) = \arctan(d_2/d)$ — the *next* ray angle. So the two-step lift is the dropping-set transition graph drawn on $S^3$, and nothing else.

## Pythagorean lifts: when is the real-slice lift a rational point of $S^3$?

$(n, d)/\sqrt{c}$ is a rational point iff $c = n^2 + d^2$ is a perfect square, i.e. $(n, d(n))$ is a Pythagorean leg pair. [[Gaussian Embedding]] had found none below 20000. The structure:

- **Even $n$:** $d = n/2$, $c = 5n^2/4$, never a square.
- **Odd $n$:** necessary $4 \mid d$ (mod 8) and $3 \mid n$ (3-adic lock on $d$).
- **Per subgroup** $(k, s, C)$ with $p = 3^s$, $q = 2^{k-s}$, $c = Cq$: $n^2 + d^2 = \square \iff X^2 - DY^2 = -(cq)^2$, $D = p^2 + q^2$, $X = Dn + pc$. The point $(X, Y) = (cp, c)$ is always a solution (it is $n = 0$).
- **$D$ is a square only for $\text{Set}_3$** ($3^2 + 4^2 = 5^2$; proof via primitive-triple parametrisation and $4^i - 1 = 3^b \Rightarrow i = 1$ mod 8). There the equation degenerates: $25n^2 + 6n + 1 = y^2$ has no solution with $n \ge 1$. **$\text{Set}_3$ has no Pythagorean lift.**
- **Every other class:** solutions are finitely many unit-orbits; "$n$ integer in the residue class" is periodic along each orbit (periods = orders of the unit mod $D$ and mod $q$, coprime). So the set of lifts in a class is **empty or infinite, decidably**.

### The rescaling that makes it computable

The naive equation carries a spurious $q^2$. Put $W = (2An + B)/q$ (an integer, since $q \mid p\rho + c$) — then

$$W^2 - 4A M^2 = c^2(\lambda^2 - 4), \qquad W \equiv W_0 \pmod{2A}, \quad W_0 = \frac{2A\rho + B}{q}.$$

The Pell norm drops by $q^2 = 4^{k-s}$ (for $k=16$: from $\approx 5\cdot10^{11}$ to $\approx 4\cdot10^6$) and the class modulus is $2A$, not $2Aq$. This is what made $k = 16$ reachable.

### The congruence never obstructs (proved, and formalised)

$$W_0^2 - c^2(\lambda^2-4) = 4A \cdot Q_\lambda\bigl(\rho,\ \tilde d(\rho)\bigr) \equiv 0 \pmod{2A} \quad\text{identically.}$$

So $W_0$ is always "almost" a solution — the pair $(W_0, \sqrt{Q_\lambda(\rho, \tilde d(\rho))})$ satisfies the equation except that the second coordinate need not be an integer. **Every emptiness is global**, never a congruence. This explains why the earlier local-obstruction sweep (moduli 4…64, 3, 9, 27, all primes < 113) returned nothing for any subgroup — it could not have.

**Computation** (`scripts/pythagorean_lifts/lift_criterion.py`). $\lambda = 0$, all **26** subgroups with $k \le 16$: **19 infinite, 6 empty, 1 degenerate, 0 undecided**. $\text{Set}_3$ degenerate; $\text{Set}_6$ smallest 241145955; $\text{Set}_8$ 45/64 digits; $\text{Set}_{11}$ all three, 57 digits; $\text{Set}_{13}$ only $c=227$ (59 digits), other six empty; $\text{Set}_{16}$ **all twelve lift**, 47 digits. All three $\lambda$ for $k \le 13$: $\lambda=0$ gives 7/6/1deg, $\lambda=-1$ gives 11/3, $\lambda=+1$ gives 10/4 — and they disagree both ways: $\text{Set}_{11}$ lifts for $\mathbb{Z}[i]$ but for neither Eisenstein form, while $\text{Set}_3$ (degenerate for $\mathbb{Z}[i]$) has the smallest lift of all at $\lambda=-1$: $21^2 - 21\cdot16 + 16^2 = 19^2$, $d(21)=16$. Smallest $\lambda=+1$ lift: $n = 5475$, $d = 3080$, $Q = 7505^2$.

Emptiness verdicts rely on the completeness of SymPy's `diop_DN`; existence verdicts are verified integers. Every lift found comes from a non-trivial fundamental Pell orbit, never the trivial one through $(cp, c)$. $k \ge 19$ open (subgroup count grows as A100982). **Smallest lift overall: $n = 241{,}145{,}955 \in \text{Set}_6$** ($n \equiv 3 \bmod 16$), $d = (9n+5)/16 = 135{,}644{,}600$, $n^2 + d^2 = 276{,}678{,}205^2$; orbital triple $(39751914103702025, 65420293215186000, 76550829122022025)$ with square hypotenuse. Minimal by exhaustive search to $3 \cdot 10^8$ (one hit). Formalised in Lean (`lean/CollatzHopf/CollatzHopf/Pythagorean.lean`).

This is a complete little piece of Diophantine geometry attached to the dropping data. It says nothing about the conjecture.

### The family of lift questions is finite and complete

Ask the same question for a general integral binary form $n^2 + \lambda n d + d^2$. With $d = (pn + c)/q$,

$$q^2\bigl(n^2 + \lambda n d + d^2\bigr) = A n^2 + B n + c^2, \quad A = p^2 + \lambda pq + q^2,\ B = c(\lambda q + 2p),$$
$$\Longrightarrow\quad X^2 - 4A\,Y^2 = c^2 q^2 (\lambda^2 - 4), \qquad X = 2An + B.$$

The right-hand side is negative — i.e. the equation is a genuine Pell problem rather than a degenerate one — **exactly when $\lambda^2 < 4$**, so $\lambda \in \{-1, 0, +1\}$. Those three are precisely the norm forms of $\mathbb{Z}[i]$ ($\lambda = 0$) and $\mathbb{Z}[\omega]$ ($\lambda = \pm 1$). $\lambda = \pm 2$ gives $A = (p \pm q)^2$, a perfect square, and the question collapses.

> **There are exactly three lift questions, and they are the Gaussian and the two Eisenstein ones.** The [[Gaussian Embedding]]/[[Eisenstein Factorization]] duality is not a choice of lens here — it is the complete list.

All three decided for $k \le 11$ (`scripts/pythagorean_lifts/norm_form_lifts.py`), and they disagree:

| $(k,s,c)$ | $n^2+d^2$ | $n^2-nd+d^2$ | $n^2+nd+d^2$ |
|---|---|---|---|
| $(3,1,1)$ | degenerate ($D=5^2$) | lifts | none |
| $(6,2,5)$ | lifts | lifts | lifts |
| $(8,3,19)$, $(8,3,23)$ | lifts | lifts | lifts |
| $(11,4,65/73/85)$ | lifts | none | none |

So $\text{Set}_{11}$ has Gaussian lifts but no Eisenstein ones, and $\text{Set}_3$ — degenerate and empty for $\mathbb{Z}[i]$ — *does* have $\mathbb{Z}[\omega]$ lifts. The lens genuinely changes the answer.

### Why the $\text{Set}_{13}$ split happens (mechanism)

Seven subgroups, one $D = 124585 = 5 \cdot 24917$, one winner. It is a **two-stage filter**, not a single class-group fact (`scripts/pythagorean_lifts/set13_split.py`):

1. **Ideal stage.** $-(cq)^2$ has primitive representations only for $c \in \{211, 227, 251\}$; for $259, 283, 287, 319$ there are none (15 or 45 fundamental classes, 0 primitive).
2. **2-adic stage.** The residue condition $n \equiv \rho \pmod{256}$ then kills $211$ ($\rho = 95$) and $251$ ($\rho = 39$), leaving $227$ ($\rho = 175$).

That is the repo's **dual constraint (2-adic × 3-adic)** motif again: an archimedean/ideal condition intersected with a 2-adic congruence. Note $x^2 - Dy^2 = -1$ *is* solvable here, so the norm $-1$ is available and the obstruction is not the trivial one.

## Status

Exact and standing: the identity, the genus-fibre indexing, the pencil theorem, the ray lattice. Negative and standing: linking is constant, the bundle is trivial over any countable base (so over all of these), holonomy is the affine law restated. Nothing here is sign-aware in a way that survives the mirror $3x-1$ test except through the intercepts $C$, whose sign is the classical $+1$. **The Hopf lens is a good picture of known structure and a closed door for proof.**
