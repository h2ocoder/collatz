# Gaussian Embedding of Dropping Orbits

**Status:** Exploratory (two structural identities verified, equidistribution open).
**Companion:** [[Eisenstein Factorization]], [[Affine Orbit Structure]], [[Lattice Path Formula]], [[Hopf Fibration]]
**Notebook:** `notebooks/19-gaussian-embedding.ipynb`
**Module:** `collatz/embeddings/gaussian.py`

## Setup

For each integer $n > 1$, embed $n$ as a Gaussian integer using the dropping destination $d(n)$ as the imaginary component:

$$z(n) = n + d(n) \cdot i \in \mathbb{Z}[i]$$

This is a natural companion to the [[Eisenstein Factorization]]: $\mathbb{Z}[i]$ and $\mathbb{Z}[\omega]$ split the primes $(2, 3)$ the **opposite way**.

| Ring | $2$ | $3$ |
|------|-----|-----|
| $\mathbb{Z}[\omega]$ | inert | ramifies: $3 = -\omega^2(1-\omega)^2 = \pi\bar\pi$ |
| $\mathbb{Z}[i]$ | ramifies: $2 = -i(1+i)^2$ | inert ($3 \equiv 3 \pmod 4$) |

The Eisenstein lens makes the **3-side** of $3n+1$ the structural piece (deterministic $-30°$ per Syracuse step). The Gaussian lens is the mirror: the **2-side** (halving) is structural, and the 3-side carries the angular signature.

## Identity 1: Squaring gives the orbital triple

$$z(n)^2 = (n^2 - d^2) + (2nd)\,i, \qquad |z(n)|^2 = n^2 + d^2$$

So the **orbital triple** of [[Pythagorean Triples|Paper 1]] is exactly the squared Gaussian vector:

$$\text{orbital\_triple}(n) = (a, b, c) = (\Re z^2,\; \Im z^2,\; |z|^2)$$

The Gaussian embedding is the algebraic **square root** of Paper 1's Pythagorean object. Verified for sampled $n \in \{3, 5, 7, 11, 13, 19, 27, 41, 65, 99\}$ -- all match `collatz.geometry.orbital_triple(n)` exactly.

This identifies a "missing" geometric object behind the orbital triple: it's a Gaussian integer, and its square is the Pythagorean triple. Paper 1 was implicitly working in $\mathbb{Z}[i]$.

Divided by $c$, the triple is the **Hopf map** $S^3 \to S^2$ evaluated at $(n, d)/\sqrt{c}$; the fibre through that point is fixed by $n/d$, so each $(k, s)$ subgroup converges onto one Hopf fibre. See [[Hopf Fibration]] for what that does and does not buy.

## Identity 2: Subgroup-ray quantization

The [[Affine Orbit Structure]] theorem proves that within each affine subgroup of $\text{Set}_k$, the dropping destination is exactly affine in $n$:

$$d(n) = m \cdot n + C, \qquad m = \frac{3^s}{2^{k-s}}$$

with $s = \text{orbital\_oddity}(n)$ and $C$ the subgroup intercept. Substituting into the Gaussian embedding:

$$\boxed{\,z(n) = n \cdot (1 + m i) + C i\,}$$

Each subgroup of $\text{Set}_k$ is therefore a **discrete arithmetic ray** in $\mathbb{Z}[i]$:

- **direction:** $(1, m)$ with rational slope $m = 3^s/2^{k-s}$
- **intercept:** $C \cdot i$ on the imaginary axis (rational)
- **asymptotic angle:** $\arctan(m)$, indexed by $(k, s)$

The dropping-set classification IS a discrete quantization of allowed Gaussian-ray angles. Verified for 26 subgroups, 2186 odd $n < 5000$, **zero linearity violations**. Predicted slope equals fitted slope in every case.

### Sample of allowed ray angles

| $(k, s)$ | $m = 3^s / 2^{k-s}$ | $\arctan(m)$ |
|----------|----------------------|--------------|
| $(3, 1)$  | $3/4$        | $36.87°$ -- the **3-4-5 angle** |
| $(6, 2)$  | $9/16$       | $29.36°$ |
| $(8, 3)$  | $27/32$      | $40.16°$ |
| $(11, 4)$ | $81/128$     | $32.33°$ |
| $(13, 5)$ | $243/256$    | $43.51°$ |
| $(16, 6)$ | $729/1024$   | $35.45°$ |

Higher $s$ gives slope closer to 1 (angle closer to $45°$) when $k - s$ is small.

## Connection to the complex multiplier $z_0$

Paper 1 already had a complex object: $z_0(n) = \tfrac{1}{2} + \tfrac{2d - n}{2n} \cdot i$ on the **Riemann critical line** $\Re = 1/2$. It is the **normalized projection** of $z(n)$:

$$z_0 = \frac{n + (2d - n)\,i}{2n} = \frac{1}{2} + \frac{d - n/2}{n}\,i$$

So $z_0$ rescales $z(n)$ to fix its real part at $1/2$. The two views are dual:

| Lens | Lives on | Captures |
|------|----------|----------|
| $z_0(n)$ complex multiplier | line $\Re = 1/2$ | Riemann symmetry, contraction ratio |
| $z(n) = n + d i$ Gaussian vector | discrete subgroup rays in $\mathbb{Z}[i]$ | $(k, s)$ angle quantization, Pythagorean norm |
| $n + d\omega$ Eisenstein | sectors in $\mathbb{Z}[\omega]$ | Syracuse phase rotation (period 12) |

## Equidistribution

The set of allowed Gaussian ray angles $\{\arctan(3^s / 2^{k-s})\}$ is dense on $(0, \pi/2)$ but *not* uniformly distributed -- the lattice $(k, s)$ with $k > 2s$ over-samples small angles.

The natural lattice coordinate is $\theta_s = \{s \cdot \log_2 3\}$ (fractional part). This **is** Weyl-equidistributed on $[0, 1)$ (since $\log_2 3$ is irrational); empirical KS distance from uniform shrinks like $O(1/S)$ as $S \to \infty$.

This is the **same engine** that drives:
- the [[Eisenstein Factorization|Eisenstein period-12]] (convergent $19/12$ of $\log_2 3$, denominator 12)
- the [[Lattice Path Formula]] (bandwidth $B(s) \sim 0.585 s$)
- the Pythagorean comma (related: $3^{12} / 2^{19} \approx 1.014$)

So the Gaussian embedding inherits the same equidistribution machinery from a different unit circle. Whether this gives *new* leverage (vs the Eisenstein lens) is the open question.

## Pythagorean leg-pairs are sparse

When is $|z(n)|^2 = n^2 + d^2$ itself a perfect square -- i.e., when is $(n, d)$ a Pythagorean leg pair?

Empirically: zero hits for $n < 20{,}000$. **Corrected 2026-09-29:** this was a small-numbers artifact. Within a subgroup the condition is the Pell-type equation $X^2 - DY^2 = -(cq)^2$, $D = 4^{k-s} + 9^s$, whose solutions are unit-orbits; the class condition is periodic along each orbit, so each class has **either no or infinitely many** Pythagorean leg pairs. $D$ is a square only for $\text{Set}_3$ (the 3-4-5 fibre), which is provably empty. The smallest hit overall is $n = 241{,}145{,}955 \in \text{Set}_6$ with $d = 135{,}644{,}600$ and $n^2 + d^2 = 276{,}678{,}205^2$, verified minimal by exhaustive search to $3\cdot 10^8$. See [[Hopf Fibration]] § Pythagorean lifts and `scripts/pythagorean_lifts/`.

This is in contrast to the orbital triple $(a, b, c) = (n^2 - d^2, 2nd, n^2 + d^2)$, which is *always* Pythagorean for any $n, d$ -- a tautology of the squaring identity.

## Open questions

1. **Halving as a Z[i]-action.** $n \mapsto n/2$ in $\mathbb{Z}[i]$ is multiplication by the Gaussian integer $1+i$ followed by division by $(1+i)\bar{(1+i)} = 2$. Does the Collatz step $n \mapsto (3n+1)/2^\alpha$ have a clean Gaussian-affine description analogous to $\pi \cdot \bar\pi \cdot n + 1$ in $\mathbb{Z}[\omega]$?
2. **Sector revisits.** The [[Sector Monotonicity]] conjecture says orbit values strictly decrease on Eisenstein-sector revisits. Is there a Gaussian analog (e.g., on revisits to a quadrant or octant of $\mathbb{Z}[i]$)?
3. **Critical-line projection commute.** Does the projection $z \mapsto z_0$ commute with any natural lift of the Collatz step to $\mathbb{Z}[i]$? If so, this would let Paper 1's $\Re = 1/2$ structure act on the discrete subgroup ray family.
4. **Joint $(k, s)$ density.** What fraction of $\mathbb{Z}[i]$ rays carrying odd $n$ correspond to slopes $3^s/2^{k-s}$ with $k - 2s \le \text{bandwidth}(s)$? The [[Lattice Path Formula]] counts admissible $(k, s)$; this should constrain the asymptotic density of Gaussian ray angles in $(0, \pi/2)$.

## Files

- Module: `collatz/embeddings/gaussian.py`
- Notebook: `notebooks/19-gaussian-embedding.ipynb`
- Plots: `gaussian_embedding_scatter.png`, `gaussian_ray_angle_spectrum.png`
