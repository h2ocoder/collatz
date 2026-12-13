# Collatz-like rules on the Eisenstein integers

Exploration of "choose an operation by residue class" maps on Z[ω], ω = e^{2πi/3},
with the six units as the six lattice directions.  Started 2026-09-30.

## Setup

z = a + bω, N(z) = a² − ab + b².  π = 1 − ω is the ramified prime over 3 (N(π) = 3);
2 is inert (N(2) = 4).

**Key fact that makes "mod 6" exact:** Z[ω]/3 has nine residues: 0, ±π, and the six
units.  So every z not divisible by π is congruent to exactly one unit u mod 3 —
its *direction*.

### Family A (π-contraction, 6 directions)
```
π | z :  z → z/π
else  :  z → μ z + ρ u        (z ≡ u mod 3, ρ a unit = "rotate your own direction by ρ")
```
### Family B (2-contraction, 3 directions)
```
2 | z :  z → z/2
else  :  z → μ z + ρ u        (z ≡ u mod 2, u ∈ {1, ω, ω²})
```

## Results

### 1. Three tiers, decided by v_π(μ + ρ)   (`explore.py`, `analyse.py` § A)
Since z ≡ u (mod 3), the expansion step gives μz + ρu ≡ (μ+ρ)u (mod 3).

| v_π(μ+ρ) | what follows the expansion | drift / step | fate |
|---|---|---|---|
| 2 (3 ∣ μ+ρ) | ≥ 2 forced π-divisions, then "random" extras (prob 1/3 each) | log N(μ) − 2.5 log 3 per 3.5 steps | Collatz-like |
| 1 | **exactly one** π-division, provably never more | (log N(μ) − log 3)/2 | diverges for N(μ) ≥ 4 |
| 0 | none | log N(μ) | diverges |

Observed drifts match the predictions (table in `analyse.py` output).  For each μ with
π ∤ μ there is exactly **one** unit ρ in the Collatz-like tier (ρ ≡ −μ mod 3).

### 2. Critical multiplier norm   (`critical_scan.png`)
Heuristic threshold for Family A: N(μ) < 3^2.5 ≈ 15.6.

| N(μ) | 4 | 7 | 13 | 16 | 19 | 25 | 28+ |
|---|---|---|---|---|---|---|---|
| converging | 100% | 100% | 100% | 69% | 20% | 13% | ≤ 5% |
| cycles found | 1 | 1 | 5 | 44 | 3 | 13 | 1–2 |

N = 16 (μ = 4·unit) is the edge of chaos: 44 cycles of length 28, excursions to
5·10¹¹, orbits that wander 200k steps at 10¹³ before deciding; most eventually
diverge (log₁₀N ≈ 600 after 200k steps) — slightly supercritical.

Family B threshold: N(μ) < 4^{4/3} ≈ 6.35.  μ = π (N = 3) converges to a single
6-cycle; μ of norm 7 is marginal (52%, with a 180-cycle); μ = 3·unit (N = 9) has
82 cycles and 90% divergence.

### 3. The universal 18-cycle   (`cycle18.png`)
For μ = 2, ρ = 1 (and μ = 2−ω, ρ = −ω², which agrees with it on the cycle) **every**
start with |a|,|b| ≤ 150 lands in one 18-cycle.  It is the orbit of the units:

    u  →  3u  →  π·(unit)  →  next unit (rotated by 300°)  →  ...

visiting all six units in the order ω² → −ω → 1 → −ω² → ω → −1.  The expansion
step on a unit is 2u + u = 3u = π²u exactly — the analogue of 1 → 4 → 2 → 1.

μ = 2ω, ρ = ω (spiral rule, +59° mean turn/step) splits this into three rotated
6-cycles with basins 35/29/36%; the basin map is an interleaved three-colour spiral.

### 4. Real Collatz lifted to the lattice
Family B with μ = 3, ρ = 1 restricts to 3n+1 on the integer line, which is invariant
(all 399 integer starts converge).  Off the line **79% diverge**, because Z[ω]/2 has
four classes, so an extra halving happens with probability 1/4, not 1/2.  The real
line is the only convergent slice.

*Recount, 2026-12-12 (`scripts/pleccative/`, `docs/Explorations/Pleccative Numbers.md`):* the 79% could not be
reproduced with any window tried. In a 121 × 121 box (the window `family_b.py` uses) 88.9% of the starts off
the three lines pass norm 10^40, and the share rises with the window (99.3% of the off-line starts of size
≤ 1400 pass 3·10^18 in a coordinate). "The real line" means the three lines Z·u through the units 1, ω, ω²;
on their negative halves the rule is 3n − 1. Off those lines there are loops, all those found at convergents
of log₂3: 6 with 3 steps, 12 with 8, 78 with 19 (complete up to 83 steps) and at least 6 with 84. A step
here is z/2 or (3z + u)/2, the halving folded into the odd step.

## Files
- `explore.py` — arithmetic, the rule, 36-variant sweep
- `analyse.py` — tier theory check, critical scan, deep cycle search, plots
- `followup.py` — full cycle listings; N=13 / N=16 probes
- `family_b.py` — the 2-contraction family
- `basins.png`, `orbits.png`, `stopping_time.png`, `critical_scan.png`, `cycle18.png`, `family_b.png`

## Caveats
Everything here is computational, small-window (|a|,|b| ≤ 150), and heuristic
thresholds are first-moment estimates.  "Diverge" means norm exceeded 10¹⁴–10¹⁵
or 20k steps.  The v_π = 1 "exactly one division" claim is a two-line proof
(w/π ≡ νu mod π with π ∤ ν); the tier-2 extras being "random with prob 1/3"
is the usual Collatz heuristic, not a theorem.

---

# Mod-2π rules   (`mod2pi.py`, 2026-10-01)

N(2π) = 12 and Z[ω]/2π ≅ F₄ × F₃.  The twelve classes are 0 | ±2 | π·{1,ω,ω²} | six units
(1+2+3+6).  Two contractions are available (÷2 when 2 | z, ÷π when π | z) and the
coprime classes are again exactly the six units, so the expansion is z → μz + ρu with
u = the unit ≡ z (mod 2π).  Policy for z divisible by both: ÷2π ("both"), ÷2, or ÷π —
the policy changes nothing but the step count (same total division happens).

## Four tiers
Expansion lands at (μ+ρ)u mod 2π, so the forced contraction is (v₂, v_π)(μ+ρ) ∈ {0,1}².
Mod 2π only fixes one level per prime, so at most one ÷2 and one ÷π are forced.

| tier (v₂,v_π) | forced | measured contractions / expansion | critical N(μ) | fully convergent up to |
|---|---|---|---|---|
| (1,1) | ÷12 | 1.75 (budget 3.49 nats) | **32.8** | N = 25 (97.7% at 31) |
| (1,0) | ÷4 | 1.33 | ≈ 4·… | N = 3 only; 62% at N = 7 |
| (0,1) | ÷3 | 1.48 | small | N = 4 only; 11% at N = 7 |
| (0,0) | none | 0.06 | — | nothing |

The (1,1) threshold measured directly from the contraction budget on long orbits
(e^{3.49} = 32.8) matches the observed collapse between N = 31 and N = 37
(`mod2pi_scan.png`).  It is exactly what independence predicts once the extras are
counted correctly (see the scaling law below): log 12 + log4/3 + log3/2 = 3.496.
(An earlier note here claimed the post-contraction residue was "less random than
expected"; that was an arithmetic slip in the naive estimate, not a real effect.)

## Cycles
For N(μ) = 7, 13, 19 in tier (1,1), μ + ρ = 2π·(unit), so on a unit the expansion is one
÷2π step away from another unit.  **Every** start lands in one of two 6-cycles:

    {1, ω, ω²}  and  {−1, −ω, −ω²}   (the two cosets of the cube roots of unity),

each unit → 2π·(next unit) → next unit, rotating by 240°.  Basins are two interleaved
spiral arms (`mod2pi_basins.png`, left).  When N(rest) > 1 (N = 25, 31, …) the unit
orbits lengthen (18-, 9-, 36-, 66-cycles) and many more cycles appear: N = 25 has 43
cycles with a striking **radial-spoke basin map** (`mod2pi_basins.png`, right) — basins
organised by *direction* rather than position, since the rule reads direction mod 2π.

## Comparison with the single-prime families
| family | contractions | critical N(μ) | why |
|---|---|---|---|
| A: ÷π, read mod 3 | 2 forced + extras (2.5 log 3) | 15.6 | mod 3 fixes z to level π² |
| B: ÷2, read mod 2 | 1 forced + extras | 6.35 | F₄ has 4 classes: extras rare |
| 2π: ÷2 and ÷π, read mod 2π | 1+1 forced + extras | 32.8 | two primes, one level each |
| real Collatz | 1 forced + extras (2 log 2) | 4 (3 < 4 ✓) | — |


---

# Scaling law across moduli   (`modulus_scan.py`, 2026-10-01)

General rule for a modulus m built from 2 and π: contract by the primes of m when they
divide z; otherwise z → μz + c(z) with c(z) the smallest-norm representative of −μz mod m,
so the expansion always lands in (m) and a full ÷m is forced.  (For m = 3 and 2π the
offsets are units and this is the earlier rule.)

Measured contraction budget per expansion (long random orbits) → predicted critical N(μ):

| m | N(m) | predicted crit | crit / N(m) | primes |
|---|---|---|---|---|
| 2, 4, 8 | 4, 16, 64 | 6.4, 25.6, 101.4 | **1.58–1.60** | 2 only |
| 3, 9 | 9, 81 | 15.7, 140.0 | **1.73–1.74** | π only |
| 2π, 6, 4π, 12, 8π | 12, 36, 48, 144, 192 | 32.5, 98.3, 132.6, 396.4, 520.6 | **2.71–2.76** | both |

The ratio depends only on *which* primes divide m, not on their exponents:

    critical N(μ)  =  N(m) · ∏_{p | m} N(p)^{1/(N(p)−1)}

because after the forced ÷m the orbit is random mod p, so extra divisions by p arrive
geometrically with probability 1/N(p), contributing log N(p)·(1/N(p))/(1−1/N(p)) =
log N(p)/(N(p)−1) nats each.  Factors: 4^{1/3} = 1.587 (prime 2), 3^{1/2} = 1.732 (π),
product 2.749.  All ten moduli agree with the formula to within 1.5%.  Real Collatz is
the case m = 2 in Z: 2 · 2^{1/1} = 4 > 3.  ✓

Empirical "first norm with < 50% convergence" sits 1.0–1.6× above the prediction
(small windows, soft transition), see `modulus_scan.png`.

So: the forced part is the modulus norm, the free part is a universal per-prime
constant, and nothing about the lattice beyond the residue-field sizes N(p) enters.

## Third-prime test   (`modulus_scan2.py`, 2026-10-01)

Same rule with contraction by arbitrary Eisenstein primes (p | z ⇔ z·p̄ ≡ 0 mod N(p)).
Primes: p7 = 3+ω (N=7, split), p13 = 4+ω (N=13, split), 5 (N=25, inert).
Predicted bonus factors N(p)^{1/(N(p)−1)}: p7 1.383, p13 1.238, 5 1.143.

| m | N(m) | measured crit | formula | ratio |
|---|---|---|---|---|
| p7 | 7 | 9.6 | 9.7 | 0.994 |
| p7² | 49 | 67.5 | 67.8 | 0.996 |
| p13 | 13 | 16.1 | 16.1 | 1.000 |
| 5 | 25 | 28.7 | 28.6 | 1.004 |
| 2·p7 | 28 | 61.2 | 61.5 | 0.996 |
| π·p7 | 21 | 50.7 | 50.3 | 1.008 |
| 2π·p7 | 84 | 313.9 | 319.4 | 0.983 |
| π·p13 | 39 | 84.3 | 83.6 | 1.008 |
| 2·5 | 100 | 179.9 | 181.5 | 0.991 |

Nine new moduli, three new primes, three-prime mixtures: all within 1.7%.  The formula

    critical N(μ) = N(m) · ∏_{p | m} N(p)^{1/(N(p)−1)}

is genuinely per-prime; it depends on the prime only through its residue-field size.
The convergence-fraction transition sits at or just above the formula value in every
case (`modulus_scan2.png`).

---

# Prior art   (searched 2026-10-01)

**Verdict: the heuristic is classical; the specific per-prime formula for ideal moduli in
Z[ω] does not appear in the literature I could find, but it is a routine instance of the
Möller / Matthews–Watts first-moment method.  Cite; do not claim the method.**

| who | what | relation to this work |
|---|---|---|
| Möller 1978, Acta Arith. 34 | d-branched map: x/d if d∣x, else (mx−r)/d; conjecture: all cycle ⇔ **m < d^{d/(d−1)}** | For prime d this is *exactly* our formula with one prime: N(m)·N(p)^{1/(N(p)−1)} = d·d^{1/(d−1)}. Ours is the multi-prime / ideal version. |
| Matthews–Watts 1984, 1985 | T(x) = (m_i x − r_i)/d on x ≡ i mod d; **∏ m_i < d^d** ⇒ cycling conjectured; proved: unbounded uniformly-distributed trajectory ⇒ ∏ m_i > d^d and growth (∏m_i)^{1/d}/d; Markov matrix Q_T(m), growth A = ∏(m_i/d)^{α_i} | The general heuristic framework.  Our "contraction budget" is their log growth rate. |
| Leigh 1986; Buttsworth–Matthews 1990; Venturini 1982/1992; Matthews 1992 | Markov chains for the non-relatively-prime case; ergodic sets; polyadic measures | Same method, more general maps. |
| Heppner 1979; Terras 1976; Everett 1977 | Density-1 finite stopping time when ∏m_i < d^d | The provable half of the heuristic (in Z). |
| Joseph 1998, Fib. Quart. 36 | 3x+1 on Z₂[i]: α/2, (3α+1)/2, (3α+i)/2, (3α+1+i)/2 by class mod 2; chaotic (Devaney) | **Our family B with μ = 3 is the Eisenstein analogue of Joseph's map.** |
| Kucinski 2000 (preprint) | cycles of Joseph's map on Z[i]; notes quadrants with no cycles | — |
| Matthews 2010 survey §10 | 3x+1 analogues on Z[√2]: U(α) = (1−√2)α/√2 or (3α+1)/√2 by class mod (√2); conjecture x_k/y_k → −√2 on divergent orbits | First "contract by a non-rational prime" map I found. |
| Carnielli 2015, Appl. Math. E-Notes 15 | T_d(x) = x/d or ((d+1)x + d − i)/d — offset chosen so result ≡ 0 mod d ("parity equilibrium"); Matthews' generalised Lu Pei map | **Our "smallest representative of −μz mod m" offset is the ring version of this.** |
| Kionke 2017, Monatsh. Math. (arXiv 1511.05893) | Generalised Collatz maps on lattices Λ, cosets Λ/dΛ with rational d; Z[√2] example; **the d^d conjecture fails in O_K ≠ Z**: acute shift sets give semipermeable hyperplanes and cones of provably divergent points, density → 1 while finite-stopping-time density is 1 | Divergence mechanism needs an *acute* shift set.  Our offsets are antisymmetric (c(−z) = −c(z)), so his cones do not arise — consistent with our clean agreement with the first-moment prediction.  His examples are on Z² and Z[√2], not Z[i]/Z[ω] (a web summary claiming otherwise was wrong). |
| Siegel 2021–2026; Siegel–O'Dwyer 2026 (arXiv 2609.33018) | p-Hydra maps on O_K: ideal Λ of index p (any p ≥ 2), affine branch per coset; Tao-type almost-boundedness under (p−1)²ρ^d < 1 | Most general framework containing our maps; gives a *sufficient* contraction condition, not the sharp heuristic threshold; no Z[i]/Z[ω] examples, does not cite Möller/Matthews–Watts/Kionke. |

What is not in the above, as far as I found: (i) rules on Z[ω] read mod 3 or mod 2π with
the six units as directions; (ii) the universal 18-cycle / coset 6-cycles; (iii) the
closed form  N(μ)_crit = N(m)·∏_{p|m} N(p)^{1/(N(p)−1)}  for ideal moduli with
contraction by individual prime factors, and its numerical confirmation across 19
moduli and 5 primes.  (iii) is a corollary of the Möller/Matthews–Watts heuristic, not
a new idea.  Lagarias' annotated bibliographies I–II were grepped for Gaussian / number
field / lattice entries; the Eisenstein integers do not appear.

Sources: numbertheory.org/keith/markov_matrix.html, george.html; arXiv 1511.05893,
2609.33018, 2601.17030, 2111.07882 (withdrawn), math/0309224, math/0608208;
emis.de/ft/8276.

## Many-prime confirmation   (`modulus_scan3.py`, `modulus_scan4.py`, 2026-10-01)

28 primes (N(p) = 3 … 841, split and inert), 96 moduli (single, squared, 2·p, π·p, five
3- and 4-prime products).

**Artifact found and removed.** `modulus_scan3.py` showed a systematic deficit growing
with N(p) (−0.8% at N=4 → −6.3% at N=289), with the measured bonus dropping *below 1*
for large primes — impossible, since the forced ÷m alone gives bonus ≥ 1. Cause: the
budget routine restarted orbits above 10⁶⁰, which always happens right after an
expansion, so that expansion's forced contraction was never collected; the lost amount
∝ log N(m). `modulus_scan4.py` measures complete expansion→contraction blocks only.

Result (paired blocks, 6000 per modulus):

| | n | mean ratio measured/formula | sd |
|---|---|---|---|
| all moduli | 96 | **0.9998** | 0.012 |
| single primes | 28 | 0.998 | 0.009 |
| squares | 10 | 0.997 | 0.009 |
| 2·p | 27 | 0.999 | 0.013 |
| π·p | 26 | 1.005 | 0.013 |
| 3+ primes | 5 | 0.994 | 0.016 |

No trend with N(m) (slope +0.0007 per nat), no split/inert difference (−0.27% vs
−0.20%). Contraction steps per expansion match  k + Σ_{p} 1/(N(p)−1)  to three decimals
(e.g. 2·p: 2.34 measured vs 2.333; 2π·p7·p13: 5.088 vs 5.083). The per-prime bonus
traces N(p)^{1/(N(p)−1)} from 1.70 (π) down to 1.008 (N=841) within ~1%.

So the only "pattern" in the residuals was the measurement bias; once removed the formula
is exact to the noise floor. Plot: `modulus_scan4.png`.

---

# Cycle structure   (`cycles.py`, `cycles2.py`, 2026-10-01)

Eight moduli (3, 2π, p7, p13, p19, p31, 2·p7, 2·p19), every multiplier norm from tiny to
1.7× threshold, R = 40–50. Per cycle: length, e = #expansions, k_p = #divisions by p,
min norm, basin, class modulo the six units. Plot: `cycles_vs_norm.png`.

## Resonance I: N(μ) = N(m)  (|μ/m| = 1)
Sharp spike in cycle count at N(μ) = N(m) for every single-prime modulus (p7: 37,
p13: 77, p19: 102, p31: 118, p37: 223, p43: 587, p61: 244, p67: 209 cycles in a 101×101
window) and for 2·p7, 2·p19 (at N(μ) = 28, 76). **Every** cycle there has e = k: one
division per expansion, no extras. Reason: μ coprime to p with N(μ) = N(p) is an
associate of p̄, so expansion + forced division is z → (μ/p)·z + c/p — multiplication by
a unit-modulus complex number α = arg(μ/p) plus a bounded kick: a **perturbed
irrational rotation**. Checks:
- the winding number of each cycle, h/e, is a convergent / best approximation of
  1 − α/2π  (p7: 4/9 vs 0.4395; p13: 2/5 vs 0.4105; p31: 3/8 vs 0.383);
- the large periods are exactly continued-fraction denominators of α/2π:
  p7 {9, 16, 66}, p13 {5, 39, 56}, p31 {3, 8, 47}, p37 {2, 19, 420}, p61 {2, 25, 98},
  p67 {5, 162}; the remaining periods are intermediate fractions / multiples.
This is the Eisenstein analogue of "3x+1 cycle lengths come from convergents of log₂3",
but with the *angle* of the prime playing the role of the log ratio.

## Resonance II: rational angle
Multipliers with μ/m at an angle that is a multiple of 30° (μ = unit × rational integer,
optionally × π — e.g. μ = 4·unit for m = 3, μ = 5·unit for m = 2π) also spike: mean 22
cycles vs 6 for the others (n = 4 vs 54). The linear part is then a rational rotation
composed with scaling, so low-period orbits are abundant. (`cycles2`-adjacent test, run
inline; see transcript note in this README's history.)

## Diophantine structure of (e, k)
Closing a cycle needs  e·log N(μ) ≈ Σ_p k_p·log N(p)  up to the kicks. For single-prime
moduli, nontrivial cycles (e ≥ 4, k ≠ e): **56 of 72 have k/e an exact convergent** of
x = log N(μ)/log N(p); median Dirichlet quality e²|k/e − x| = 2.5 against a random
baseline ~e/4 ≈ 10. (The naive count "490/512" in `cycles.py` is inflated by trivial
(e, e) and (0, 1) cycles.)

## Multi-prime cycles are integer relations among logs
For m = 2·p19 the near-threshold mega-cycles satisfy the relation to extraordinary
precision: period 2148 has (e, k₂, k₁₉) = (636, 843, 669) with
636·log 139 − 843·log 4 − 669·log 19 = −0.15; period 1212: (366, 450, 396), r = +0.037;
period 546: (162, 222, 162), r = +0.002. The residual is always far inside the kick bound
~ e·2√N(m)/√(N(μ)·minN); long cycles live at large minimum norm (1801, 4753) where the
kicks are small. Cycle counts for multi-prime moduli show a second rich zone just above
threshold (2·p7: 24 and 28 cycles at 1.09× and 1.22×).

## Symmetry
c(−z) = −c(z), so the rule commutes with negation; cycles come in orbits of size 3 or 6
under the units (3 when the cycle is itself centrally symmetric), hence "#classes mod
units" ≈ #cycles / 3–6 throughout.

---

# Resonance as quotient dynamics   (`resonance.py`, `resonance2.py`, 2026-10-01)

Setting: m = p a split prime, μ = u·p̄ for a unit u (so N(μ) = N(p)); coprime step is
z → (μ/p)·z + c(z)/p with |μ/p| = 1. 14 primes (N = 7 … 127), all six associates for the
first eight, window R = 60.

## Theorem (checked exactly on 1506 cycle classes): the six associates are conjugate
c(uz) = u·c(z), so step_{uμ} = u ∘ step_μ and step_μ commutes with the units. Hence all
six associates induce the **same map on Z[ω]/units**. Consequences, all verified:
- #cycle classes mod units is identical for the six associates (p7: 30 ×6, p13: 45 ×6,
  p19: 56, p31: 86, p37: 87, p43: 263, p61: 128, p67: 58 — each ×6);
- the multiset of **quotient periods** e_q (expansions until step^j(z) = h·z for a unit h)
  is identical across associates;
- every full period satisfies  **e = e_q · ord(h)**, h the holonomy unit (1506/1506);
  holonomy orders observed (1, 2, 3, 6): 102, 163, 230, 1068.
So the intrinsic rotation number is **θ₆ = {6θ}** (the angle mod 60°), not θ. The
"periods = CF denominators of θ" observation of `cycles2.py` was the lifted shadow of this.

## Quotient periods vs Diophantine type of θ₆
Of 234 distinct quotient periods, 25% are best-approximation denominators of θ₆ (baseline
density 3–9%), and 53 more are multiples of one. Near-rational θ₆ produces the cleanest
structure: p97 has θ₆ = 0.4902 ≈ 1/2 (cf [0, 2, 24, …]) and quotient periods
{1, 2, 47, 49, 51, 53, 55} — the beat period 1/(2|θ₆ − ½|) ≈ 51 and its neighbours;
p103 has θ₆ ≈ 2/3 (cf [0, 1, 2, 18, …]) and periods clustered at 52–61 around the
convergent denominators 55, 58. Classic resonance-tongue behaviour.

## Cycle count
#classes ≈ N(p)^0.48 (corr 0.64 in log–log over 14 primes). The residual correlates
with the largest early partial quotient of θ₆ (0.57): p43 (a₄ = 20), p97 (a₂ = 24),
p103 (a₃ = 18) are the three largest positive residuals. Against the raw θ the same
statistics are null (−0.2, 0.06) — the dependence is on θ₆ only, as the conjugacy
requires. n = 14, so this is suggestive, not established.

## Radius law (negative-ish result)
Exact identity on a quotient cycle: z₀(h − ρ^{e_q}) = (1/p) Σ ρ^{e_q−1−j} c_j. If the
kicks were independent the right side would be ~√e_q·κ and the radius would be
predictable from the angle alone. Measured: kick sums grow like e^0.38–0.54 but are
3–4× larger than independent kicks give (coherent, not random), and the predicted log
radius correlates with the observed one only at 0.60–0.69. Periods are predictable
from θ₆; radii are not, beyond "far-out cycles have small |h − ρ^{e_q}|".

Plots: `resonance.png` (per-associate), `resonance2.png` (quotient).

## Cycle count at resonance: 59 primes   (`resonance3.py`, `resonance3_analyse.py`, 2026-10-01)

All split primes 7 ≤ p ≤ 691 (59 of them), μ = p̄, window R = 60, cycle classes mod units.
e = e_q·ord(h) held for every one of ~10,000 classes.

**The N(p)^0.48 law from 14 primes was a small-sample artifact.** Over 59 primes:
- #classes ~ N(p)^0.28, corr 0.38 (badly-approximable half: N^0.16) — essentially flat;
- residual vs **Diophantine proximity of θ₆**, P = max_{q≤30} 1/(q²‖qθ₆‖): corr **0.78**;
- two-variable fit  log #classes = 2.95 + 0.115·log N + **0.700·log P**,  R² = 0.70
  (N alone: R² = 0.14).

So the cycle count at resonance is a property of the angle mod 60°, not of the prime's
size: #classes ∝ P^0.7. The six largest counts are exactly the six primes whose θ₆ sits
within 0.01 of 1/2, 1/3 or 2/3:

| p | θ₆ | ≈ | classes | quotient periods |
|---|---|---|---|---|
| 181 | 0.4974 | 1/2 | **1406** | {1, 2} |
| 619 | 0.3341 | 1/3 | 979 | {1, 2, 3, 5, 9, 18} |
| 409 | 0.6678 | 2/3 | 916 | {1, 2, 3, 5, 9, 18} |
| 523 | 0.6642 | 2/3 | 639 | {1, 2, 3, 5, 9, 18, 23, 110} |
| 283 | 0.5997 | 3/5 | 523 | {1, 2, 3, 5, 7, 10, 15, 25} |
| 367 | 0.8002 | 4/5 | 443 | {1, 3, 4, 5, 6, 9, 10, 11, 15, 25} |

Resonance tongues: p181 (θ₆ = ½ to 0.005) has *only* quotient periods 1 and 2 — every
one of its 1406 cycle classes is a period-2 orbit of the quotient. p409 and p619 are
mirror images (θ₆ ↔ 1 − θ₆) and have identical period sets. The badly-approximable
primes (p457, p577, p643, p691: cf all small) sit at 65–85 classes regardless of N.
Plot: `resonance3.png`.

## Tongue model for the count   (`tongue_model.py`, `tongue_model2.py`, 2026-10-01)

Derivation. A lattice point z at radius r is on a quotient cycle of period e iff
z_e − h z_0 = (ρ^e − h) z_0 + Σ/p = 0 exactly, for some unit h. Treat the kick sum Σ/p as a
random walk of e kicks with rms κ (κ measured as the rms of |c|/|p| over the residue
classes: 0.35–0.38 for all primes). Then z_e − h z_0 is a lattice-valued variable with
offset δ_e·r, δ_e = 2 sin(π‖eθ₆‖/6) (minimised over the six h), and variance eκ², and
P(= 0) ≈ (√3/2)/(π e κ²)·exp(−r²δ_e²/(eκ²)). Integrating over the window of radius R and
dividing by the 6e lattice points per class:

    #classes(e) ≈ (1 − exp(−R²δ_e²/(eκ²))) / (6 e δ_e²),        #classes = Σ_e #classes(e).

No fitted parameters. Predictions and tests on the 59 primes:
- **Global:** corr(log model, log observed) = 0.884, R² = 0.78, slope 1.02 (ideal 1),
  median observed/model 1.27 (quartiles 0.97–1.50). `tongue_model.png`.
- **Dominant period** (per-period comparison, `tongue_model_periods.png`):
  p97 e=2: model 195, observed 192; p43 e=4: 170 vs 227; p181 e=2: 892 vs 1405;
  p7 e=11: 39 vs 20.
- **Saturation.** In a tongue at h/q the small-δ terms sum to π²R²/(36κ²q²), independent
  of how close θ₆ is to h/q: ≈ 1777 for q = 2 (p181: 1406), ≈ 790 for q = 3 (p619: 979,
  p409: 916, p523: 639). The count cannot grow without bound as θ₆ → h/q; the window fills.
- **Exclusion** (filling periods in increasing order and removing used points): kills the
  model's spurious multiples (p181 e=4: 187 → 50, observed 0) but leaves the global fit
  unchanged — the residual error is in the dominant term, where the Gaussian kick-sum
  approximation under-predicts closure near saturation by ~1.5×.
- **The 0.7 exponent.** The model's count scales as proximity^0.52 against the observed
  0.74: it reproduces the dependence on the Diophantine type of θ₆ qualitatively and the
  magnitudes to ~1.5×, but not the exponent exactly. The systematic misses are the
  θ₆ ≈ 0.07–0.13 primes (q = 1 tongue at moderate ε; observed ≈ 2× model) and p7
  (model 96 vs 30; the smallest prime, where the Gaussian picture is weakest).

Verdict: the resonance cycle count is explained — a circle-map resonance-tongue count with
lattice closure, saturating at π²R²/(36κ²q²) — to within a factor ~1.5 with no free
parameters; the exact exponent 0.7 is not derived.

---

# Quantum rotor from the resonance map   (`quantum_rotor.py`, `quantum_rotor2.py`, 2026-10-02)

Direct quantisation of the resonance step z → ρz + c(z)/p on the circle of lattice radius 40:
Hilbert space = angular-momentum modes ℓ ∈ [−192, 192); Floquet operator
U = exp(iK V(φ))·diag(e^{2πiℓθ}), with θ = arg(μ/p)/2π the exact rotation and V(φ) the **real
lattice kick** (radial component of c(z)/p at the lattice point nearest 40e^{iφ}; V = 0 where
p | z). No invented potential. Localisation length ξ = 1/IPR of Floquet eigenstates, median over
all states; 59 primes; controls: scrambled V (symmetry destroyed) and coarse-grained V (|k| ≤ 60).

## Results
1. **Symmetry prediction confirmed.** c(uz) = u·c(z) ⇒ V(φ + 60°) = V(φ) ⇒ Fourier weight only
   at k ≡ 0 (mod 6): measured **100.0%** (on a 6-divisible grid; an odd grid gave 50% — artifact).
   So the quantum model depends on θ only through θ₆ = {6θ}, automatically, by symmetry — the
   same gauge structure as the classical conjugacy theorem.
2. **The raw lattice kick is spectrally white** (|V̂_k| rms ≈ 1.4 / 2.2 / 1.8 over k ∈ [1,12],
   [13,60], [61,192]). Its small-divisor sum is dominated by high modes with equidistributed
   denominators, so ξ_raw barely tracks θ₆ (corr 0.37 at K = 0.5, 0.21 at K = 2).
3. **Coarse-grained kick (|k| ≤ 60):** ξ tracks the small-divisor sum
   S₆ = Σ_m |V̂₆ₘ|²(6m)²/|1 − e^{2πimθ₆}|² at corr **0.85** (K = 0.5) / 0.81 (K = 2) — the mechanism
   is the cohomological small-divisor problem, as expected for a linear rotor — and tracks the
   **classical cycle count at 0.65 / 0.74**. The six most extended Floquet states at K = 2 are
   p181, p367, p283, p619, p409, p523: **exactly the six largest classical cycle counts.**
4. **Wavepacket spreading** (400 kicks, K = 0.5, coarse-grained): ⟨ℓ²⟩ = 862 / 563 / 991 for the
   tongue primes 181 / 619 / 409 against 13.5 / 13.4 for the Diophantine primes 457 / 691 — a
   factor 50–70 — though not monotone (p577: 298).
5. **Controls behave:** scrambled kick shows no dependence on θ (0.04) and only noise-level
   dependence on θ₆ (0.28 / −0.07).

## What this is and is not
- It **is** a precise meaning for "superposition of orbits": a wavefunction over directions,
  evolved by the quantised step; the holonomy/unit structure becomes a superselection rule
  (U commutes with the unit action), and extended vs localised Floquet states reproduce the
  classical tongue/Diophantine dichotomy with the same ranking.
- It **is not** quantum chaos. The rotation angle is fixed (not momentum-dependent), so this is
  the *linear* kicked rotor — integrable; its eigenproblem is the cohomological equation and the
  localisation question is the KAM small-divisor problem. Quantum ξ and classical cycle count
  share their denominators by construction; the agreement is a consistency check of the
  mechanism, not an independent quantum phenomenon. Dynamical (Anderson-type) localisation of
  the Fishman–Grempel–Prange kind needs quadratic kinetic phases; that would be a different
  model (a hex-lattice QKR) whose link to the primes is not established.
- The raw lattice kick being white is itself informative: the classical cycles are exact
  arithmetic coincidences at small period, while the quantum model averages over all modes,
  so coarse-graining is needed before the two see the same structure.
Plot: `quantum_rotor2.png`.

---

# Physical models on the hex lattice   (`hex_hofstadter.py`, `hex_qkr.py`, 2026-10-02)

Question asked: can the hexagonal lattice carry a model that fits observations in physical reality
(the "energy levels" intuition about Collatz)?

## Hofstadter butterfly on the triangular lattice (real, measured physics)
Tight-binding electron on the Eisenstein lattice (hops along the three axes = six units) with flux α
per plaquette, Landau gauge, q×q Bloch Hamiltonian at α = p/q; band at α = 0 is [−3, 6] ✓.
This is the Claro–Wannier triangular-lattice butterfly, observed in cold-atom triangular lattices
with synthetic flux and in moiré materials. Its mathematics is ours: flux = rotation number;
rational α = h/q ⇒ q Landau subbands (quantised levels from closed cyclotron orbits — the real
content of "closed orbits ↔ energy levels"); irrational α ⇒ Cantor spectrum with localisation set by
the Diophantine type. Placing the 59 primes at α = θ₆: the tongue primes (θ₆ ≈ ½, ⅓, ⅔) land where
the spectrum is a few wide subbands (gap fraction 0.87–0.94); gap fraction at the nearest rational
(q ≤ 30) correlates with the classical cycle count at 0.44. **Structural correspondence, not a
prediction:** the primes are points on the flux axis of a known spectrum. The quantised Hall
conductance of these subbands obeys the TKNN Diophantine equation — a literal, measured
Diophantine structure — but that is standard physics the Collatz rules add nothing to.

## Hexagonal quantum kicked rotor (new model, standard behaviour)
U = e^{−iτN(z)}·e^{−iKT}, N(z) the norm (kinetic phase), T the six-direction hopping; torus L = 128,
K = 1, 60 kicks, ⟨N⟩ from the origin scanned over τ/2π ∈ (0,1). Result: quantum resonances
(ballistic spreading, ⟨N⟩ up to 2880 vs median 390) at every small-denominator rational —
1/10, 1/8, 1/5, 1/4, 3/8, 2/5, 1/2, 3/5, 5/8, 7/10, 3/4, 4/5, 7/8, 9/10 — textbook QKR physics with
the norm form replacing n². The primes' θ₆ and θ show no special behaviour on this axis
(corr with classical count −0.22 / −0.09): the arithmetic of the prime enters only as "close to a
rational", and being slightly off a rational is anti-resonant on short times. Plot `hex_qkr.png`.

## Verdict
The hex lattice carries real physics (Hofstadter, Landau levels, Hall quantisation) and the Collatz-
type rules share its mathematical skeleton — rotation number on a lattice, Diophantine control of
spectra, closed orbits as levels — but **not its mechanism**. Nothing here predicts an observation;
atomic orbitals in particular are not reproduced (no potential, no SO(4)). The honest statement
for the site: "the same number theory that organises cycles of Collatz-type maps on the hex lattice
organises the Hofstadter spectrum of an electron on that lattice", and stop there.

## Hall plateaus at the tongue fluxes   (`chern.py`, 2026-10-02) — and two corrections
**Corrections to the Hofstadter section above.** (1) The first butterfly used a wrong sign on the
(1,−1) Peierls phase, which gives an x-dependent flux — unphysical, though it looked plausible. The
correct gauge (A_y·Δy with Δy = −1 ⇒ e^{−i(k_y + 2πα(x+½))}) carries flux πα through every triangle.
(2) The fundamental plaquette is the triangle, so the Aharonov–Bohm period is in φ = α/2, and the
butterfly must be plotted against flux per triangle φ ∈ [0,1) (it then repeats and is mirror-symmetric
about ½). The "gap fraction vs cycle count" statistic was an artifact of coarse k-sampling at large q
and is withdrawn. Primes are now placed at φ = θ₆.

**Chern numbers** (Fukui–Hatsugai–Suzuki over the supercell BZ) of the lowest r bands at φ = h/q, for
13 fluxes and every gap: all satisfy the TKNN Diophantine equation r = sQ + tP (α = P/Q), and the
triangular lattice frequently takes the branch with |t| > Q/2 (e.g. φ = 1/3: σ = −1, −2; φ = 3/5:
σ = 1, 2, 3, 4; φ = 1/7, r = 2: σ = −6), the known Hatsugai–Kohmoto feature that distinguishes it
from the square lattice. Gaps close at φ = ½ (π-flux Dirac points), ¼, ¾ and the even-q points.

Hall plateaus σ_xy (e²/h) in the gaps at the tongue primes' fluxes:
| prime | θ₆ ≈ | plateaus (r = 1 … q−1) |
|---|---|---|
| p181 | ½ | gap closed (Dirac points) |
| p619 | ⅓ | −1, −2 |
| p409, p523 | ⅔ | +1, +2 |
| p283 | ⅗ | +1, +2, +3, +4 |
| p367 | ⅘ | +2, +4, +1, −2 |

These are measurable integers attached to each tongue prime through θ₆, and they come from a literal
Diophantine equation — but it is TKNN's equation, not ours. Standard physics with our angles as input.

---

# Where zeta-type objects actually enter   (2026-10-02)

Asked: can the zeta function supply a "natural branch" for the residue-class rule? Three threads.
1. **Characters linearise the branch.** 1_{n≡i (q)} = φ(q)⁻¹ Σ_χ χ̄(i)χ(n); our unit-charge sectors are the
   Hecke characters χ_k(z) = (z/|z|)^{6k}, which is why θ₆ is the rotation number. Peierls phases are
   characters too, so the Hofstadter electron has a residue-dependent *phase* — never a residue-dependent
   *operation*. Hopping is additive; the Collatz step is multiplicative. No branch from here.
2. **Dilations.** The Collatz step is a rational dilation; dilations on adeles mod Q* (product formula,
   here ρ∞ρ₂ρ₃ = 1) is the Connes/Berry–Keating setting where zeta zeros are a spectrum. The repo already
   tested the inheritance: Collatz transfer operator is Poisson, not GUE. Thread closed on current evidence.
3. **Hecke equidistribution governs the resonance statistics.** θ₆ is Hecke's angle variable for Eisenstein
   primes; its equidistribution (Hecke 1920) is proved via L(s, χ_k). Checked on 3014 split primes ≤ 60000:
   Weyl sums |N⁻¹Σe^{2πimθ₆}| = 0.003–0.011 for m = 1..6 (1/√N = 0.018); KS distance 0.007. Consequence: the
   tongue model integrated against the uniform measure gives a parameter-free prediction for the resonance
   count statistics over primes: E[count] = 180, P(count > 400) = 6.9%. Observed over 59 primes: mean 198,
   6/59 = 10.2% above 400 (expected 4.1; Poisson-compatible). Median under-predicted (69 vs 114) as the
   tongue model's known ~1.5× bulk deficit. Error terms in the equidistribution are set by zero-free regions
   of the Hecke L-functions (GRH ⇒ N^{−1/2}). This is the honest sense in which "zeta helps": it fixes the
   measure over which the resonance phenomenon is averaged, not the branch.

## Finite-N Hecke discrepancy in the resonance statistics   (`hecke_bias.py`, `hecke_bias2.py`, 2026-10-02)
Identity: mean over the first N primes of the tongue-model count c(θ₆) = c₀ + 2Re Σ_m ĉ_m W̄_m(N), with Weyl
sums W_m(N) = N⁻¹Σ_p e^{2πimθ₆(p)}; so any finite-N bias in the resonance statistics is a weighted sum of
Hecke character sums, which the explicit formula ties to zeros of L(s, χ_m). Checked on 6906 (≤150k) and
16892 (≤400k) split primes.
- **Prime angles are more uniform than random.** |S_m|/√N at N = 16892: m=1 0.14, m=2 0.25, m=3 0.43,
  m=6 0.61 vs iid 0.886; KS discrepancy 0.52/√N vs 0.87/√N. Suppression is strongest at small m and weakens
  with m, as expected if the sums are governed by zeros (GRH: prime sums fluctuate at √x/log x, i.e. a
  factor ~1/√log x ≈ 0.3 below iid over N = π(x) primes). The data cannot distinguish the √N vs √x
  normalisations (log x varies too little over the range), but the magnitude suppression is unambiguous.
- **The resonance-count mean converges from below.** Running mean lies under the iid 90% band at 99% of
  N; bias −55 (N=59) → −15 (6906) → −7.6 (16892), sign-persistent and decaying. Decomposed by character
  the bias is spread over many m, led by m = 12, 18, 6, 21, 8, 4, 3 (multiples of 3 prominent), all with
  Re W_m < 0: the prime angles sit slightly less often near small-denominator rationals than uniform, so
  fewer tongue hits. Whether this is one slow half-oscillation of a low zero or a finite-x arithmetic
  deficit near rational directions is not decidable from this range.
- **Zero heights not resolvable.** Periodograms of S_m(x)/√x against log x peak at γ ≈ 1.2–2.1, but the
  window (log x from 7.6 to 12.9) spans about one period — this is a trend, not a detection. Resolving
  the first zeros of L(s, χ_m) would need x ≫ 10⁸ or a direct computation of the L-functions.
Verdict: a GRH-consistent fingerprint (sub-random character sums), honestly a curiosity; no claim about
specific zeros. Plots `hecke_bias.png`, `hecke_bias2.png`.

### Correction (2026-10-03, `scripts/bounce/hex_prime_regularity2.py`, `.log`, `.png`)
The "resonance-count mean converges from below" fingerprint above is **lattice geometry, not a Hecke-zero
effect**.  No lattice point lies within distance 1/2 of a π-ray or √3/2 of a unit ray, so every prime obeys
|θ₆| ≥ 0.955/√p (checked: min φ₆√p = 0.955 in every norm decade), an exclusion zone around θ₆ = 0 — where the
tongue-model count is largest (c → 4336) — that shrinks with the norm.  A Cramér model on the lattice (each point
with norm coprime to 6, not on a ray, included independently with the primes' local density) reproduces the running
mean of c(θ₆) at every N from 59 to 141448 (−55 vs −78 [−100, −57]; −47 vs −43 [−54, −31] at N = 1000;
−7.6 vs −8.6 [−13, −4.5] at 16892; −2.0 vs −2.7 at 141448; p = 0.43–0.93), the angle density near 0 (z = −0.2),
and the Bateman–Horn counts on the innermost line families (293/330 vs 290/343 primes).  The iid-uniform null used
in `hecke_bias.py` is the wrong null for this statistic.  What does survive against the lattice null: the Weyl sum
at m = 1 (√N|W₁| = 0.14 and 0.09 vs null 5% quantiles 0.22 and 0.15), the sub-Poisson number variance of the
prime angles (0.29× the lattice null in windows of 10⁴ primes) and a 0.68× block-mean variance of c over blocks of
500–1000 consecutive primes (p = 0.00 at N = 141448).  Prior art for the angle statistics: Rudnick–Waxman,
*Angles of Gaussian primes*, Israel J. Math. 2019 (variance of Gaussian-prime angles in sectors), refined in
arXiv:1901.07386.

---

# Fan-out of 3 Oct 2026: bouncy ball, primes, prior art   (`scripts/bounce/`, 31 agents, adversarially verified)

Six probes (Syracuse as rotation; qx+1 cycle census vs tongues; prime-locality test; RH literature audit;
Baker on the hex lattice; billiards / discretised rotations), each top finding attacked by a correctness
skeptic (re-ran the code) and a novelty skeptic (searched the literature). Where skeptics overruled a probe,
the skeptics' version is recorded here. Scripts and figures in `scripts/bounce/`; workflow scripts in
`scripts/bounce/wf/`.

## Corrections to this README's own claims
1. **The resonance map is a discretised rotation, and its period phenomenology is prior art.** The step
   z -> (pbar z + c(z))/p on coprime z is *exactly* the nearest-point (Voronoi) rounding of the rotation
   rho = pbar/p on Z[w] (identity |pbar z/p - w|^2 = N(pbar z - p w)/N(p); no ties in 6937 residue classes of
   the 37 primes < 400). rho has primitive minimal polynomial N(p) x^2 - t x + N(p), t = tr(pbar^2), so
   Vivaldi's parameter lambda = 2cos(2 pi theta) = t/N(p) is a reduced rational with prime denominator:
   precisely the Bosio-Vivaldi regime (Nonlinearity 13 (2000); Vivaldi, AIP Conf. Proc. 826 (2006)).
   Vivaldi 2006, summarising Bosio's thesis, already states that the periods of such maps are denominators
   of good rational approximants of the rotation number, with the convergents at the local maxima of the
   orbit-count function, and that mean period grows ~ linearly with radius with huge fluctuations. So
   "Resonance I: periods = CF denominators of theta6" is a documented phenomenon of discretised rotations;
   ours is an Eisenstein instance. Still ours: the conjugacy of the six associates and the quotient rotation
   number theta6; the zero-parameter tongue model and its saturation; and one structural difference: **the
   map is not injective** for about half the split primes (adjacent points z, z+u collide: absent for
   7..61, 73, 127, ...; present for 67, 79, 97, 103, 109, 139, 151, 163, 181, ...; p379: 18192 colliding
   class pairs), and images divisible by p occur at rate 1/N(p), so the full rule is dissipative with genuine
   basins and the ABPS "all orbits periodic" framework (proved for 11 quadratic lambda only) does not apply
   directly. Bosio-Vivaldi's coding theorem (k-symbol code <=> congruence mod a lattice of index p^k) holds
   verbatim here with L_k = p^k Z[w]: the Eisenstein analogue of Terras's parity-vector theorem; neither
   literature cites the other.
2. **"GRH => N^{-1/2}" wording.** GRH as an inequality gives sum_{N(p)<=x} chi(p) << sqrt(x) log x, which is
   *larger* than the iid scale; the sub-random behaviour we measured follows from the explicit formula with
   bounded zero sums (Rudnick-Waxman-style rigidity; their variance statement is a conjecture, not a GRH
   consequence). Read every earlier "GRH-scale" remark in this file with that correction.
3. **Slow dropping sets (repo-wide).** s = 53 is not a slow set: 53 log2 3 = 84.003, beta = 0.997 (fastest
   drop). Slow sets are approximations of log2 3 *from above*: 8/5, 27/17, 46/29, 65/41, 149/94 (Set_243),
   ..., 485/306. `docs/Conjectures/Bit Destruction Bound.md` and `site/proofs/bit-destruction.md` corrected in
   the working tree (uncommitted); `site/journey/binary-engine.md` still says "convergents" (should be
   "approximations from above, incl. semiconvergents").

## The bouncy ball (integer Collatz)
- On x = log2 n mod 1, Syracuse is exactly x -> x + log2 3 + log2(1 + 1/(3n)): rigid rotation plus a
  one-sided kick ~ 1/(3n ln 2); halvings live in the integer part. Verified to 4e-15 on odd n < 10^6.
  **Classical**: the error term is eq. (3.3)-(3.4) of Kontorovich-Lagarias 2009; the mod-1 log-scale object
  is the Benford literature (Kontorovich-Miller 2005, Lagarias-Soundararajan 2006); the explicit
  circle-rotation framing is Shakibaei Asli, arXiv 2601.04289 (already cited in this repo as PPR(x,6)).
- Bounce-back condition sum_i log2(1 + 1/(3 n_i)) = k - s log2 3 (Steiner 1977 / Eliahou 1993). Exact
  lattice enumeration reproduces Eliahou's 17,087,915 at 2^40 and gives, for cycles avoiding [1, 2^68],
  s >= 72,057,431,991 odd steps (T-period 114,208,327,604), consistent with Hercher 2023 (K > 7.2e10).
- **The angle does not explain cycle-poverty.** log2 3 is Diophantine-ordinary (proximity 2.41, 7th
  percentile of the 59 primes' theta6, which carry 30-122 cycle classes each). What does the heuristic work
  is **drift**: Crandall's first-moment count C(k-1,s-1)/(s|2^k - 3^s|) = (entropy penalty 2^{-0.050 k}) x
  (1-D small divisor); with the penalty the positive sum converges to O(1) (6.9, of which 1.0 is the trivial
  cycle; exact enumeration to k = 22 shows ~3-4x over-prediction in small cells); without it the sum reaches
  68 at s <= 3000 and grows. The 1-D kick is a smooth function of n with no 2-D analogue; "same structure as
  the Eisenstein resonance" was downgraded to analogy (rotation in arg z vs log-radius; the matching kick
  sizes 0.378 vs 0.373 are unrelated constants).
- **qx+1 census** (odd q = 3..61, both signs; three methods agree; exact for s <= 6): 14 cycles;
  nontrivial ones only at q = 3 (two) and q = 5 (three); 1-cycles exactly at q = 2^k +- 1 (Crandall 1978
  Cor. 7.1). Cycle count does **not** track the tongue proxy P(q) of {log2 q} (r = +0.06; n = 30,
  underpowered, confounded with q); it tracks q / drift / entropy deficit (-0.77) and Crandall's lambda(q)
  (+0.86). The one genuine tongue is 5x+1's s = 3 cell (||3 theta|| = 0.034, D = 2^7 - 5^3 = 3): the 13-
  and 17-cycles. Out of sample to q <= 2001 the heuristic flags exactly q in {3, 5, 7, 11, 181}; 181x+1
  (181^2 = 2^15 - 7) has exactly the two predicted period-2 cycles (27, 611), (35, 99): Crandall 1978 sec. 8.
  The p181 / 181x+1 coincidence is numerology. Prior art: Crandall 1978; Steiner 1981; Franco-Pomerance
  1995 (period-2 cycles for |q| < 1e11 only at q = +-1, +-3, 5, -11, -91, 181); Metzger 1999;
  Belaga-Mignotte 3x+d tables.
- Side result: each Terras parity bit adds 38 +- 1 steps^2 of between-class variance in total stopping time
  on every decade 1e5-1e8 (mechanism: Terras equidistribution + linear drift; regression form in
  Bonacorsi-Bordoni, arXiv 2603.04479); the slope "per bit" is range-dependent and not a constant.

## Primes and RH: the integer case (control)
- **Clean null.** Window Collatz statistics vs local prime-density deviations (pi - li, pi - W/ln x,
  psi - W): |r| < 0.012 at W = 1e4 over 19,999 windows pooled to 2e8; per integer |r| < 0.003 on 3e7
  integers. Positive control (2-adic composition) r = +0.45..0.53; shuffled primes null. Primes vs odd
  3-coprime composites in [1e6, 1e7]: stopping-time KS D = 0.00043 (null scale 0.002), mean difference
  +0.017 steps [-0.022, +0.057]. Primes after large gaps, fine-scale density +-50..+-5000, prime-poor
  stretches: null; the one post-hoc marginal (z = 2.2) failed pre-registered replication (z = 0.67).
  1 mod 3 vs 2 mod 3: identical (3 never divides 3n+1).
- **Mechanistic closure.** min(st, 16) is exactly constant on classes mod 2^16 (0 violations in 65,536), so
  KS(min(st,K)) <= TV(residue distributions mod 2^K); primes are *more* evenly spread mod 2^K than a random
  subset (TV 0.0033 vs floor 0.0063 at K = 8). The only channel from prime distribution to stopping time is
  equidistribution mod 2^k, and it is saturated. (Total stopping time: heuristic only.)
- **Literature.** No theorem anywhere in Lagarias's annotated bibliographies I-II, his 2010/2021 overview,
  Tao 2019, or targeted searches in which RH/GRH is a hypothesis or conclusion about 3x+1 on Z; every "joint
  proof" is crank-grade. Berg-Meinardus 1994/95 (rigorous reformulation; Opfer 2011 withdrawn; Meinardus
  2001 gives a Dirichlet-series version), Bell-Lagarias 2015, Siegel 2021 Dirichlet series: none invokes
  zeta. Kontorovich-Miller 2005 is a shared-technique coincidence. Logical form: RH is Pi^0_1, Collatz
  Pi^0_2, generalised Collatz Pi^0_2-complete (Conway; Kurtz-Simon). The repo's Poisson-not-GUE result has
  no prior art and no contradiction. Measurement traps caught: size-trend leakage (raw r = 0.54 at W = 1e5),
  KS on log(gmax/n) inside 3^a/2^b atoms (p = 1e-15 artifact), iid CIs on autocorrelated predictors.

## Baker on the hex lattice (Steiner's theorem does not transfer)
- Exact closure identity for every cycle of a single-prime rule: x0 (p^k - mu^e) = sum_j mu^{e-1-j}
  p^{K_{j-1}} c_j (verified in exact Z[w] arithmetic on 161 non-resonant and 1187 resonance cycles). Taking
  norms, Lambda = |e log N(mu) - k log N(p)| = |sum log|1 + c_j/(mu x_j)|^2| <= -2e log(1 - delta),
  delta = |p|/(sqrt3 |mu| sqrt(minN)); never violated (max first-order ratio 0.914). With
  Laurent-Mignotte-Nesterenko 1995 Cor. 2 this gives a per-e ball sqrt(minN) <= (2e|p|/(sqrt3|mu|)) *
  N(p)^{10734 log N(mu)} for e < 1e9: finite, numerically useless (log10 radius 2e4-6e4). The elementary
  per-e envelope B(e) = 2e|p|/(sqrt3 |mu| log N(p) ||e x||), x = log N(mu)/log N(p), is far sharper and has
  minima at convergent denominators; Legendre criterion holds (12/12 convergent).
- **Why Steiner's mechanism fails here:** his leg (iii) needs a rising run to force a large cycle minimum
  (n = -1 mod 2^k => n >= 2^k - 1). In the hex rules the rising (extra-free) block is the *generic* event
  (probability 1 - 1/N(p)): runs of 25 and 18 extra-free blocks start at norms 63 and 36 (the Collatz
  analogue would force >= 1e37, 1e23); 52 of 55 cycles with run >= 5 start below N(p)^{L/4}. So Baker gives
  per-e finiteness (elementary anyway) and nothing uniform in e; no Simons-de Weger-type "no m-circuit
  cycles" theorem is available. At resonance all 1187 cycles have e = k (Lambda = 0, Baker on logs
  vacuous); the angle form ||e_q theta6|| <= sqrt3 e_q/(2|x0|) holds for all, and a Baker bound exists for
  it (LMN Thm 3 / Yamada arXiv 1906.00419): |6 e theta - h| > 10^{-10512..-11297} for e < 1e6.
- README's 56/72 convergent count reproduced exactly (median Dirichlet quality 2.49).

## Billiards (the literal bouncy ball)
Circle: the ball returns iff the chord angle over pi is rational. Right-angle corner: every ray returns
(corner reflector), the literal answer to the childhood question. Regular hexagon: side reflections generate
D3 x (hexagonal lattice), the table unfolds to a flat torus (area exactly one hexagon), so a direction is
periodic iff parallel to a nonzero Eisenstein integer, otherwise equidistributed (Veech / Gutkin-Judge:
regular n-gon arithmetic iff n in {3, 4, 6}). Tongue primes are the kick-widened return angles: Arnold-tongue
/ mode-locking on a lattice. Outer billiards on lattice polygons (hexagon included) have all orbits periodic
(Vivaldi-Shaidenko; Kolodziej; Gutkin-Simanyi); the link to our map is indirect (Reeve-Black-Vivaldi strip
maps). The repo's earlier pinball/mirror work (SCRUM-30) is a different object: rotation by log2 3 on the
additive circle (dilation factor), not a planar rotation (compact U(1) factor); same Diophantine mechanism.

## Primes and RH: the hex case (the form the lead meant)   (`hex_factorisation_fate*.py`, `hex_prime_regularity*.py`, 10 agents)
- **Within a rule: null, with a mechanism.** Family A (R = 400, 80,600 symmetry classes): factorisation
  variables (isprime, omega, Omega, largest-prime-factor share, local Eisenstein-prime excess) add 3.4e-5 to
  the explained variance of T beyond poly3(log N) + z mod 27 + v_pi (permutation p 0.46); every partial
  |r| <= 0.007. Eisenstein primes vs composites coprime to 3, matched on norm: T difference -0.016 steps
  [-0.10, +0.07] (T ~ 26, residual sd 3.6), KS D 0.007. Same for fate and landing time under the resonance
  rule p31 and the near-critical rule p13 (R = 100). **Hex Terras theorem** (exhaustive, R = 300, k <= 5):
  z mod 3^k fixes the first 2k-1 (min) to 3k (max) orbit decisions. New structural fact: at fixed norm T
  is a smooth function of the ANGLE of z (R^2 0.05-0.25 on 1-degree bins vs 0.006 chance in every shell)
  because the orbit conserves its direction mod 30 degrees; a twelve-ray star is 2-4 steps faster. Three
  measurement traps recorded: a local-prime-density covariate is contaminated by the rule's own residues
  (neighbours = 0 mod p are never prime; the disc is unbalanced mod 2 and mod p); shuffling within coarse
  norm bins destroys the 1/log N trend (anti-conservative); CIs for spatially smooth fields are 2-3x too
  narrow (use displacement-calibrated nulls). The rule mu = 2w, rho = w is unit-conjugate to mu = 2, rho = 1
  (identical T point by point); not an independent test.
- **Across the family: most of the apparent prime structure is lattice geometry.** Exclusion zone: every
  split prime obeys theta6 >= (6/pi) asin(1/(2 sqrt p)) > 3/(pi sqrt p), with equality on the cuban primes
  3t^2+3t+1 (OEIS A002407); the distance from a prime's representative to the nearest 30-degree ray is
  always k/2 or k sqrt3/2 (0 exceptions in 141,448 primes <= 4e6), so near theta6 = 0 the angles form a
  discrete ladder. This is the Farey structure of lattice directions (stated for Z[i] in Rudnick-Waxman
  2019 sec. 1.1). The correct null is a Cramer model on the {2,3}-sieved hex lattice with ray points
  removed; it reproduces Bateman-Horn counts on the lattice lines (structurally: CR/BH = 0.987-0.993).
  Against it, the 'converges from below' bias of the earlier Hecke section is reproduced at every N
  (-55 vs -78 [-100,-57] at N=59; -7.6 vs -8.6 at 16892; -2.0 vs -2.7 at 141448) -> **withdrawn as a
  Hecke/zero effect** (the probe's correction note sits after that section). Also lattice artifacts: the
  nearest-neighbour 'repulsion' of prime angles (floor |Delta theta6| >= 1.65/x), the count correlation
  between primes of nearly equal norm (carried 100% by lattice-aligned pairs), and the N-trend of the
  iid-relative statistics (shrinking exclusion zone). 'Out-of-place' primes (scale-free local deficiency)
  are exactly the primes at the just-unlocked rungs next to the rays; elsewhere 1 in 15,621.
- **Survives as primality-specific:** sub-Poisson number variance of the prime angles vs the lattice null
  (0.85x at L=100, 0.62x at 1000, 0.29x at 10^4 primes per window; N = 141,448) = Eisenstein analogue of
  Rudnick-Waxman (Israel J. Math. 2019; RMT conjecture; refinement arXiv 1901.07386); block-mean variance of
  the model count over consecutive primes 0.84-0.68x the null at B = 100-1000 (p < 0.03), no marginal
  difference; m = 1 Weyl sum sub-random (sqrt(N)|W_1| = 0.09 vs null 5% quantile 0.15). About 18% more
  lattice-close consecutive prime pairs than the Cramer model (Hardy-Littlewood-type pair enrichment along
  lattice lines; suggestive).
- **Verdict on the hypothesis in its hex form:** true kernel, false shell. The prime-indexed family is more
  regular than a random placement of the same lattice points, and the excess regularity is the known
  rigidity of primes in sectors; the dynamics enters only as the test function c(theta6). Nothing bears on
  convergence of any single rule.

---

# Langlands-adjacent structure, part 1: the Hecke L-function and the explicit formula   (`scripts/bounce/hecke_L_zeros.py`, `hecke_explicit_formula.py`, `hex_prime_waves.py`; 2026-10-03, skeptic-verified conf 0.97)

Question asked: can the prime angles be treated as waves and summed to a staircase like the prime counting
function? Two directions, both now done.

**Direction 1 (angle as the variable).** For the 282,896 prime ideals of norm <= 4e6 (both conjugates; the
angle cache stores one representative per rational prime, in the wedge arg in (-30, 0) degrees -- using it
alone gives a half-circle-supported staircase, caught by screaming odd harmonics), the staircase
N(phi) - (M/2pi) phi equals sum_{m != 0} W_m e^{i m phi}/(2 pi i m) with W_m the Hecke character sums
(Erdos-Turan form; verified: quadrature vs W_m/(2 pi i m) to 7e-5, Parseval to 3 decimals). Reconstruction
rms 32.1 / 18.5 / 10.6 / 3.4 at M = 5 / 20 / 100 / 1000 (iid 51.0 / 26.4 / 11.9 / 3.8); the sup error is the
lattice exclusion zone, not the steps; Gibbs overshoot 0.0895 = Wilbraham-Gibbs constant once steps are
resolved. The only arithmetic content is ensemble shrinkage of the low Hecke sums: mean |W_m|/E_iid = 0.50
(m <= 10), 0.61 (11-50), 0.85 (51-200), ~0.93 beyond; chi^2 over m <= 200: 122 vs 200 (z = -3.9), both
parities alike; sup|D|/sqrt N = 0.39 vs iid 0.91 and lattice null 0.78 (p = 0.02). The Rudnick-Waxman sector
variance V_K is a weighted sum of W_m^2 over m <~ K, so the sub-Poisson variance and the sub-random low
amplitudes are one fact. Lattice-null caveat: the Cramer pool must include the ray (inert) ideals to be
Hecke's actual staircase. Classification: instantiates (Weyl 1916 / Hecke 1920 / Erdos-Turan 1948).

**Direction 2 (size as the variable: the explicit formula).** L(s, chi_1) for chi_1((alpha)) = (alpha/|alpha|)^6
equals L_mod(s + 3) for the CM newform of weight 7, **level 3** (not 27 as first guessed), nebentypus chi_{-3},
root number +1: LMFDB 3.7.b.a (q-expansion 1, 0, -27, 64, 0, 0, -286, 0, 729, ... reproduced term by term from
Z[w]; traces at 7, 13, 19, 31, 37 = pi^6 + pibar^6 exactly). Likewise chi_2 <-> 3.13.b.a (weight 13). Smoothed
Mellin sum in mpmath (30 digits), level/sign fixed by A-independence (2e-31) and by the convergent series
at s = 6 (7e-13); machinery checked on zeta(s) L(s, chi_{-3}) (zeros 8.0397, 11.2492, ... to 1e-13). First 19
zeros of L(s, chi_1) with 0 < gamma < 40, each to 1e-12 and matching LMFDB to 3.5e-13:
6.5102065870, 10.6440251698, 12.4712982199, 15.6495561197, 16.9831580284, 19.1680898471, 21.1455396321,
22.8104058499, 24.3162559682, 25.9171915401, 27.9816488775, 29.1427855015, 30.1337512117, 32.3999489980,
33.7120497966, 34.7046765693, 35.9366778207, 38.0838278770, 38.9170627376; zero count vs theta(T)/pi has
|S(T)| <= 0.43, none missed. chi_2 zeros: 2.7726734289, 7.1520514838, 9.8228888768, 12.6040710777, ...
**The prime staircase is the sum of these waves.** With psi_1(x) = sum_{N(a) <= x} chi_1(a) Lambda(a) over
all prime-ideal powers (split, inert at norm q^2 with chi = +1, ramified (-1)^j log 3; 318k terms), Gaussian
smoothing in log x with sigma = 0.2 gives
psi_1^sigma(x)/sqrt x = -2 e^{sigma^2/8} sum_gamma e^{-sigma^2 gamma^2/2} cos(gamma log x + sigma^2 gamma/2)
over the 19 zeros to rms 1.6e-12 (max 3.3e-12) for x in [50, 8e5]; with sigma = 0.1 the rms error 5.8e-4 equals
the damping of the 19th zero (pure truncation). Sharp staircase on a log grid 1e3..4e6: fraction of variance
explained by the first k zeros = 0.267 / 0.371 / 0.519 / 0.622 / 0.707 for k = 1 / 2 / 5 / 10 / 19, against
the GRH-plus-independence budget sum_{j <= k} 2/|rho_j|^2 normalised = 0.255 / 0.351 / 0.503 / 0.612 / 0.703;
the unexplained 29% is the zeros above T = 40. Periodogram peaks of psi_1/sqrt x in log x: 6.51, 10.64, 12.48,
15.58, 17.06, 19.21, 21.14 -- 7 of the top 8 within half a Rayleigh width (0.38) of a computed zero (chance
0.32; on the window 10..4e6, 8/8 within 0.24, chance 0.21). For chi_2 the dominant periodogram peak is at
2.77 = its first zero. **This closes the earlier remark 'zero heights not resolvable': the gamma ~ 1.2-2.1
trend seen in hecke_bias2.py was the chi_2 zero at 2.77 through a too-short window.** Side fact: inert primes
enter every chi_m staircase with weight +1 at norm q^2 (+1.011 sqrt x measured at 4e6); since L(s, chi_m)
has no pole, the split part carries a compensating Chebyshev-type drift.
Classification: instantiates the explicit formula for Hecke L-functions (classical; Hecke 1920, Weil 1952).
Nothing about RH (the zeros are on the line because we found them there, not because anything was proved),
nothing about Collatz convergence; the Collatz rules enter only as the reason these particular angles were
being studied.

---

# Langlands-adjacent structure, part 2: synthesis   (overnight loop 2026-10-03, items 3–7; `scripts/bounce/langlands_loop/`; every finding skeptic-verified)

Every statement below is classified **instantiates** (a known theorem of which our objects are an instance), **analogous** (same shape, different content), or **unrelated**. None bears on the Riemann Hypothesis or on the convergence of any Collatz-type map.

## The dictionary (all INSTANTIATES; classical)

| our object | its name | reference |
|---|---|---|
| χ_m((α)) = (α/\|α\|)^{6m} on ideals of Z[ω] | Hecke Grössencharakter of Q(√−3), conductor (1) | Hecke 1918/1920 |
| L(s, χ₁) = L(s+3, f), f = (1/6) Σ z⁶ q^{N(z)} | weight-7, **level-3**, nebentypus χ₋₃ CM newform, LMFDB 3.7.b.a (root number +1, rank 0); χ₂ ↔ 3.13.b.a | automorphic induction GL(1)/K → GL(2)/Q: Hecke; Jacquet–Langlands 1970 ch. 12; the first nontrivial case of functoriality in Langlands, *Problems* (1970) p. 17 |
| θ6(p) = {6·arg(p̄/p)/2π} | e^{2πiθ6} = conj χ₂(p): θ6 is (minus) the Satake angle of 3.13.b.a and twice that of 3.7.b.a; c(θ6) is a function of the normalised Hecke eigenvalue \|a(p)\|/(2p³) = cos(πφ6) | Satake parameters: *Problems* p. 9 |
| θ6 equidistributed | CM Sato–Tate at split primes (uniform on the circle; inert primes a point mass, 50.04 % of p ≤ 4·10⁶) | Hecke 1920; Serre 1968 Ch. I App., Ex. 2; Langlands declined to guess this distribution in 1970 (*Problems* p. 22) and said so later (*Funktorialität* 2007 p. 23) |
| Weyl sum of θ6 at frequency m | Hecke sum of χ_{2m}: only EVEN characters occur, because ρ = p̄/p doubles the angle | bookkeeping (corrects earlier "m = 1" labels: the "m = 1" Weyl sum is χ₂) |
| explicit formula for ψ₁(x) | sum over zeros of L(s, χ₁); verified to 1e-12 on the cached primes (part 1) | Weil 1952 |
| exclusion zone θ6 ≥ 3/(π√p) | in Hecke language 2p³ − \|a(p)\| ≥ 9p² − 6.75p, equality exactly on cuban primes; algebraically 2p³ − a(p) = 3y², 2p³ + a(p) = (2x−y)² with π³ = x + yω | Farey structure of lattice directions (Rudnick–Waxman 2019 §1.1) |

## The cycle-count Dirichlet series (item 3) — INSTANTIATES Serre's equidistribution-via-L-functions

D(s) = Σ_{prime ideals} c(θ6) N^{−s} = c₀P₀(s) + 2 Σ_{m≥1} c_m P_m(s), with P_m(s) = Σ χ_{2m}(p) N(p)^{−s} = log L(s, χ_{2m}) minus prime-power and inert/ramified terms (checked at s = 2: L(2, χ₂) = 1.15793535, L(2, χ₄) = 1.19702547 both ways). The identity is exact on the 282,896 cached ideals (6e-13); truncation at M = 200 gives 1e-3 relative, M ≈ 1000 gives 1e-5, with 70–300× cancellation beyond the trivial bound (the P_m sit at the iid-angle scale, not the P₀ scale).

Fourier coefficients of the tongue model: plateau |c_m| = 44–94 for m ≤ 12, then (skeptic-corrected) asymptotically **exactly** m^{−2}: m²c_m → −A cos(2πmθ*), A = 4190, θ* = 0.00671 (where the e = 1 term meets the saturation ceiling), corr 0.9999 for m ≥ 512; Σ|c_m| = 2147 converges, so D converges absolutely for Re s > 1 and the Fourier series of c converges uniformly. 7-smooth m carry 2–4× the band mean, but only for m ≲ 255. D has a logarithmic branch point at s = 1 (c₀ ≠ 0) and is not meromorphic; continuation to 1/2 < Re s ≤ 1 would need log L(s, χ_{2m}) bounds uniform in m (GRH for every χ_{2m}), and Re s = 0 is expected to be a natural boundary (Landau–Walfisz mechanism; not proved here).

**Meaning.** "The hex-Collatz cycle statistics over primes are a superposition of GL(2) automorphic L-functions" is true exactly as the convergent half-plane identity above, for the CM (induced-GL(1)) forms, and would hold for any Lipschitz function of θ6. It implies nothing about zeros of D, nothing about any single rule's dynamics, nothing beyond the ~1.3× model fit, nothing about RH or Collatz.

## Effective equidistribution (item 4) — ANALOGOUS at best

The measured deviations of the resonance mean (−7.56 at N = 16,892, −1.99 at 141,448) decompose exactly as Σ_m c_m S_{2m}(x)/N (to 1e-3) and are coherent across m. Every GRH-effective bound is vacuous here: explicit-formula bound |S₂(x)| ≤ 3,710 / 13,094 vs measured 23 / 55 (iid sd 184 / 532); Fourier–Koksma–Hlawka 632 / 257 (3.5× / 1.4× c₀ itself); Erdős–Turán D ≤ 0.68 / 0.35; Koksma V(c)·D ≤ 12,883 / 6,640 (V(c) = 19,083). For blocks of 500–1000 primes GRH gives only the trivial bound. So nothing in the measured regularity is implied by GRH-effective equidistribution (10²–10⁴ too weak at these N), nothing contradicts GRH, the mean bias is lattice geometry (Cramér null, established earlier), and the sub-null block/sector variance is Rudnick–Waxman-type rigidity, which rests on an RMT conjecture, not on GRH. The Hecke sums sit at the "typical" bounded-zero-sum scale: |S_m(x)| log x / √x has rms 2.7 (x = 4·10⁵) and 1.9 (x = 4·10⁶).

## The non-injective primes (item 5) — INSTANTIATES a theorem of discrete geometry; corrects two of our claims

Collisions exist iff Z[ω] meets the parallelogram pH ∩ (pH + p̄) (H = Voronoi cell); 6·#(lattice points) equals the kick-table collision count for all 80 split primes ≤ 1000. The strip widths are W_k = 2q − |tr(P_k²)| = 4·dist(p, k-th 30° line)², and D² = min_k W_k = 4q sin²(ψ/2) (ψ the folded rotation angle).

**Theorem (verified 8988/8988 split primes ≤ 2·10⁵; "if" proved symbolically).** The resonance map is injective iff D² ∈ {1, 3} iff q is a cuban prime 3t² + 3t + 1 (D² = 1) or q = a² − a + 1 (D² = 3), i.e. iff p is a nearest lattice point to a 30° ray — the two innermost rungs of the exclusion ladder.

This is exactly Theorem 1 of Pluta, Roussillon, Cœurjolly, Romon, Kenmochi, Ostromoukhov, "Characterization of bijective digitized rotations on the hexagonal grid", JMIV 60 (2018) 707–716 (hex analogue of Nouvel–Rémila 2005 / Roussillon–Cœurjolly 2016 on Z²); our thin-strip argument is their Lemmas 7–8. Every congruence hypothesis (q mod 12/24/36/72, representative parity and mod-3 data, cubic residuacity of 2 and 3) is at baseline: the criterion is a Diophantine angle condition with no class-field or Chebotarev content and does not use primality.

Corrections to this README: (i) "non-injectivity is new" (3 Oct) → prior art, Pluta et al. 2018; (ii) "not injective for about half the split primes" is a small-q artefact: the injective primes are the primes on the two quadratic families, O(√x / log x) of them (29 % below 1000, 2.0 % below 2·10⁵; infinitude is Bunyakovsky, open). Side results (suggestive): the collision count K is constant on the next rungs (K = 2 on all 1831 primes 3s² + 1 and all 1300 with D² = 12, symbolic per residue class) and K ≈ E = Area/covolume (corr 0.9945).

## What Langlands wrote (item 6) — catalogue in `scripts/bounce/langlands_loop/`

*Problems* (1970): p. 9 Satake parameters; p. 17 automorphic induction from a quadratic extension as the first nontrivial functoriality, existence via Hecke theory and Shalika–Tanaka; p. 22 "one can ask about the asymptotic distribution of the conjugacy classes {t_p}. I can make no guesses about the answer." *Euler Products* (1971) intro: the GL(1) prototype {L(s, χⁿ)} — exactly our family. *Beyond Endoscopy* (2004) §1.3: pole multiplicities for the dihedral cases; our CM forms are case E (poles of Symᵐ at 4 | m; of the χ₋₃-twist at m ≡ 2 mod 4); pp. 6–7: dihedral forms are what the trace-formula sums detect first (also Sarnak 2001 letter p. 2). Guard: the "dihedral group with centre of order 6" on p. 6 concerns the image of a Galois representation and has nothing to do with the six units of Z[ω]. Nothing in Langlands' writings, or anywhere found, links the Langlands programme to Collatz or to discretised rotations: UNRELATED.

## Why none of this bears on RH or on 3x+1

The Collatz-type rules enter only as the reason these particular Hecke angles were being studied, and as a test function c(θ6) averaged over primes. Every arithmetic statement above is about the primes of Q(√−3) — their angles, their L-functions, their lattice geometry — not about the dynamics; the one dynamical property that looked arithmetic (injectivity) is a theorem of digital geometry with no primality in it. The zeros we computed lie on the critical line because we found them there, not because anything was proved; the explicit formula we verified presupposes those zeros. For 3x+1 the literature audit stands: no rigorous result in which RH or GRH is hypothesis or conclusion. The honest sentence is: the same number theory that organises the primes of Q(√−3) (Hecke's characters and their automorphic induction) organises the statistics of the hex-lattice resonance rules over primes, and stops at the dynamics.
