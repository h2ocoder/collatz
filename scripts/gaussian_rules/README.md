# Collatz-like rules on the Gaussian integers — the square-lattice twin of `scripts/eisenstein_rules/`

The hex programme (Z[w], six units, ramified prime pi = 1 - w over 3) repeated verbatim on Z[i] (four units,
ramified prime lam = 1 + i over 2), 2026-10-03, six build items + a Dirichlet-series stage, every top finding
re-run by an independent skeptic (`verify_*.py`). Where a skeptic corrected or refuted a build claim the
skeptic's version is what this file records; the build summaries are in the workflow log, not here.

Every number below comes from a script in this directory (named in brackets) or from the hex README
(`scripts/eisenstein_rules/README.md`, quoted as "hex"). Nothing is new unless the novelty section says so,
and it says so nowhere. Nothing here bears on the Riemann Hypothesis or on the convergence of 3x+1 (section 5).

---

## 1. Setup   (`gauss.py`, `gauss_prime_angles.py`)

z = a + bi, N(z) = a^2 + b^2. Units {1, i, -1, -i}, the four lattice directions. lam = 1 + i is the ramified
prime over 2 (N = 2, lam^2 = 2i); rational primes q = 3 mod 4 stay inert (N = q^2); q = 1 mod 4 split as
p pbar with N(p) = q.

**Direction.** Z[i]/lam = F_2, so every unit is 1 mod lam and the units coincide in pairs mod lam^2 = 2
(1 = -1, i = -i). They are pairwise distinct mod lam^3 = 2 + 2i, and (Z[i]/lam^3)^* has exactly 4 elements, so
every z coprime to lam (a + b odd) is congruent to exactly one unit u mod 2 + 2i: its *direction*. The hex
analogue is "the six units are the coprime residues mod pi^2 = 3". The direction must be read mod lam^3, not
mod 2 [`verify_rules-critical_0.log` F].

**Rule family** (same construction as `eisenstein_rules/modulus_scan2.py`): for a modulus m = product of
Gaussian primes (list with multiplicity),
```
p | z for some p | m :  z -> z / p                 (first prime in the list that divides z)
else                 :  z -> mu z + c(z),  c(z) = smallest-norm representative of -mu z (mod m)
```
so mu z + c(z) is the nearest point of m Z[i] to mu z (Voronoi cell = square, componentwise rounding; four
floor corners suffice). First-moment threshold (Moller 1978 / Matthews-Watts 1984, ideal form, as in hex):

    N(mu)_crit = N(m) * prod_{p | m, distinct} N(p)^{1/(N(p)-1)}.

**Family A (direction rule):** lam | z -> z/lam, else z -> mu z + rho * direction(z), rho a unit. Since
mu z + rho u = (mu + rho) u + mu lam^3 q, the forced lam-divisions after an expansion are min(v_lam(mu + rho), 3).
For rho = -direction(mu) this rule IS the Voronoi modulus rule for m = lam^3 (the unit is the unique
smallest-norm representative of its class; 0 mismatches in 312,480 (mu, z) pairs) [`rules_critical.log`].

**Resonance.** m = (p) a split prime, mu = u pbar (N(mu) = q): the coprime step is z -> (pbar z + c(z))/p =
round(rho z), rho = pbar/p = pbar^2/q, the nearest-point discretisation of the rotation by the Pythagorean
angle -2 arg p (cos = (A^2 - B^2)/q, sin = -2AB/q). theta = arg(rho)/2pi; the intrinsic rotation number mod
the four units is **theta4 = {4 theta}** (hex: theta6 = {6 theta}). Convention-free: phi4 = min(theta4, 1 - theta4).

**Prime-angle cache** `gauss_prime_angles_4000000.npz` (fields P, T, A, B): the 141,502 rational primes
q = 1 mod 4 up to 4e6, ONE representative p = A + Bi with A > B > 0 (Hermite-Serret), T = theta4 =
1 - 4 arg(p)/pi (exact; wedge arg p in (0, 45 deg)); theta4(pbar) = 1 - theta4(p). Both conjugates give the
283,004 prime ideals used in every ideal sum. Hecke: e^{2 pi i m theta4} = e^{-8 i m arg p} = conj chi_{2m}(p)
for chi_m((alpha)) = (alpha/|alpha|)^{4m}; theta4 sees only the EVEN characters, and the theta4 "m = 1" Weyl
sum is the chi_2 sum (4.9.b.a, weight 9), not chi_1 (4.5.b.a).

Pre-checked on the cache [`gauss_prime_angles.py`]: KS sqrt(N) D_N = 0.387 (iid 0.87); Weyl sqrt(N)|S_m| =
0.2-0.4 for m = 1..6; min theta4 sqrt(q) = 0.9003 = 2 sqrt2/pi on A = B+1, min (1 - theta4) sqrt(q) = 1.2732 =
4/pi on B = 1; |A - B| always odd.

---

## 2. Results, hex vs square

### 2.1 Family A: tiers, thresholds, fates   (`rules_critical.py` part a; skeptics `verify_rules-critical_0/1`)

**Established (theorem, checked exhaustively).** For mu coprime to lam, v_lam(mu + rho) in {1, 2, >= 3} and
never 0 (every unit is 1 mod lam); per mu the four units give tiers {1, 1, 2, 3}: top tier at rho =
-direction(mu), tier 2 at +direction(mu), tier 1 at +-i direction(mu). 56 multipliers (1 < N(mu) <= 40) x 4
units = 224 rules, tier counts {1: 112, 2: 56, 3: 56}; extended algebraically to all 620 coprime mu with
N <= 400 (0 tier-0 cases). Tiers 1 and 2 force EXACTLY 1 and 2 lam-divisions (0 violations in 734,720
(rule, z) pairs, |a|,|b| <= 40; measured 1.000 / 2.000 on 2000 paired blocks per rule); tier 3 forces >= 3.
Non-coprime mu (even norm) always have v_lam(mu + rho) = 0: pure growth.

**Established for equidistributed inputs, heuristic along orbits.** Over the complete residue system
Z[i]/lam^12 (2048 coprime residues) the tier-3 tail is P(extra >= k) = 2^-k EXACTLY for k = 1..8 on all 56
rules; along long orbits (Matthews-Watts equidistribution) the supercritical rules give 4.011/3.995/4.007/4.017
divisions per expansion at N = 17/25/29/37 (build, 2000 blocks) and 4.003-4.015 at N = 17..53 (skeptic, 3000
expansions per rule, 4.0043 +- 0.0032 over 192,000 expansions, tail .501/.251/.126/.063/.032/.016 vs 2^-k).

**Heuristic thresholds** N(mu)_crit = 2, 4, 16 for tiers 1, 2, 3 (hex: 1, 3, 3^2.5 = 15.59). Coprime norms are
odd >= 5 (unit multipliers excluded), so only tier 3 can be Collatz-like (hex: only tier 2).

| tier (sq) | forced + tail | crit N | hex tier | forced + tail | hex crit |
|---|---|---|---|---|---|
| 1 | exactly 1 | 2 | 0 | none | 1 |
| 2 | exactly 2 | 4 | 1 | exactly 1 | 3 |
| 3 | 3 forced + geometric tail p = 1/(2-1) = 1 -> 4 | 2^4 = 16 | 2 | 2 forced + tail 1/(3-1) -> 2.5 | 3^2.5 = 15.59 |

**Fates (window statistics; convergent fraction of a supercritical rule falls with the window).** All 56 tier-3
rules, reproduced to the last digit by the skeptic's own code:

| N(mu) | N/16 | conv R = 40 (min-max) | R = 80 | cycles / unit classes (R = 40) |
|---|---|---|---|---|
| 5 | 0.31 | 100% | 100% | 1-4 / 1 |
| 9 | 0.56 | 100% | 100% | 5-12 / 5 |
| 13 | 0.81 | 100% | 100% | 4-10 / 4 |
| 17 | 1.06 | 58.4% [57.7, 59.3] | 50.1% [49.8, 50.6] | 2-6 / 2 |
| 25 | 1.56 | 12.5% [6.4, 24.0] | 6.6% [3.0, 13.6] | 1-59 / 1-20 |
| 29 | 1.81 | 0% | 0% | 0 / 0 |
| 37 | 2.31 | 1.4% [1.3, 1.5] | 0.5% [0.5, 0.6] | 1-2 / 1 |

Window dependence [`verify_rules-critical_1.log` 3]: N = 17 (mu = 4+i) 69.9 / 57.7 / 50.0 / 43.5% at R = 20 /
40 / 80 / 120, 32% for 300 random starts <= 1000, 14.0-15.5% for 200 random starts <= 1e4; N = 25: 5+0i
42.4 / 23.9 / 13.6 / 9.7%, 4+3i 12.5 / 7.0 / 3.3 / 1.9%, 0% of random starts <= 1e4; N = 37: 2.8 / 1.3 / 0.5 /
0.2%. "Marginal" at N = 17 means slowly supercritical with basin density -> 0 (drift +0.061 nats/expansion).

**Matched hex comparison** (skeptic re-ran the hex family A with the same memoised sweep, cap 1e15; one hex
mu per norm). The hex README's 69 / 20 / 13% at N = 16 / 19 / 25 are R = 30, 2000-step, one-mu numbers and
are not window-matched:

| square N (N/16) | R40 | R80 | hex N (N/15.59) | R30 | R40 | R80 |
|---|---|---|---|---|---|---|
| 5 (0.31) | 100% | 100% | 4 (0.26) | 100% | 100% | 100% |
| 9 (0.56) | 100% | 100% | 7 (0.45) | 100% | 100% | 100% |
| 13 (0.81) | 100% | 100% | 13 (0.83) | 100% | 100% | 100% |
| 17 (1.06) | 58.4% | 50.1% | 16 (1.03) | 63.1% | 60.1% | 51.3% |
| 25 (1.56) | 12.5% | 6.6% | 19 (1.22) | 13.4% | 11.0% | 6.6% |
| 29 (1.81) | 0% | 0% | 25 (1.60) | 7.3% | 6.7% | 3.7% |
| 37 (2.31) | 1.4% | 0.5% | 28 (1.80) | 1.2% | 0.7% | 0.2% |
| | | | 31 (1.99) | 1.8% | 1.5% | 0.6% |
| | | | 37 (2.37) | 1.3% | 0.7% | 0.2% |

Same shape on both lattices: full convergence to 0.8x the formula, a transition between 1.0x and 1.6x.

**N = 29 has no cycle (established as far as stated, open beyond).** No cycle reached from |a|,|b| <= 120 nor
from random starts <= 1e4 for any of the eight N = 29 rules; by exact closed-form enumeration
z0 (lam^K - mu^e) = rho sum_j u_j mu^{e-1-j} lam^{K_j} (2.27e8 candidates per rule, validated on 8 rules of
N = 13/17/25 where it recovers every unit class of the swept small cycles) plus the a-priori bound
|z0| <= 38.5 for e = 6: **no cycle with <= 6 expansions exists, and none with 7 expansions and <= 12 extra
divisions**; >= 7 expansions open. Non-monotone: N = 37 (2.31x) has cycles (the unit orbit), N = 29 none, so
"0 cycles" is a per-multiplier arithmetic fact, not a threshold effect.

**Rational-angle spike (suggestive mechanism, established data).** At N = 25 the multipliers mu = 5u (angle
0 mod 90 deg) reach 29-59 cycles = 20 unit classes vs 1-4 cycles = 1 class for the 3+4i-type at the same norm
(same at R = 40 and 80); N = 9 (mu = 3u) shows a milder excess (5 classes vs 1 at N = 5, 4 at N = 13). The
hex "Resonance II" tally (mu = 4u for m = 3, mean 22 vs 6 cycles, n = 4 vs 54) is confounded by near-criticality
(that rule is the 1.03x rule); the square version at fixed norm is the cleaner statement.

**Unit cycles and the universal 16-cycle (established).** The expansion on a unit u is (mu + rho) u = s u, so
unit cycles depend only on s = mu + rho and are shared by exactly the rules with the same s (each shared cycle
appears in exactly 4 rules; intersection over a whole tier: 0 cycles). For s = +-(2 + 2i) = -+i lam^3 (the
four N(mu) = 5 rules (2+i, i), (1+2i, 1), (-2-i, -i), (-1-2i, -1)) every start with |a|,|b| <= 80 lands in ONE
16-cycle through all four units: u -> (2+2i)u -> three halvings -> -iu (rotation by -90 deg);
16 = 4 x (1 + 3) against the hex 18 = 6 x (1 + 2), s = 3 = pi^2 x unit, basin 100% at R = 150. s = 2 - 2i
splits it into two 8-cycles {+-1}, {+-i} (hex spiral rule: three 6-cycles); s = -2 + 2i gives four 4-cycles;
s = +-4, +-4i (v_lam = 4) give 5-, 10-, 20-cycles. For mu = 3, rho = 1 (s = 4 = -lam^4) the analogue of
1 -> 4 -> 2 -> 1 is 1 -> 4 -> 2-2i -> -2i -> -1-i -> -1 -> -4 -> ... -> 1 (10-cycle, basin 2.3%); the dominant
cycle is a 32-cycle (e = 8, basin 88%).

### 2.2 Critical-norm law on Gaussian ideal moduli   (`rules_critical.py` part b, `rules_critical_b.log`)

76 moduli from 22 primes (lam; inert 3, 7, 11; 18 split N = 5..173): 22 singles, lam^2, lam^3, 10 squares,
21 lam p, 10 lam^2 p, 5 lam^3 p, 6 products of 3-4 primes. Paired-block budget (the hex `modulus_scan4`
method: 6000 complete expansion->contraction blocks, restart only at expansion inputs — the restart-bias trap
of `modulus_scan3` avoided).

| | n | mean measured/formula | sd |
|---|---|---|---|
| all moduli (square) | 76 | **1.0020** | 0.0135 (min 0.964, max 1.044) |
| singles | 22 | 1.0011 | 0.0079 |
| squares | 10 | 1.0032 | 0.0096 |
| lam p | 21 | 1.0029 | 0.0151 |
| lam^2 p | 10 | 1.0034 | 0.0159 |
| lam^3 p | 5 | 0.9958 | 0.0177 |
| 3+ primes | 6 | 1.0019 | 0.0196 |
| hex, all | 96 | 0.9998 | 0.012 |

No trend with N(m) (-0.0009 per nat; hex +0.0007), no inert/split difference (+0.0001 vs +0.0004); contraction
steps per expansion match k + sum 1/(N(p)-1) (mean diff +0.0015, max 0.051). Per-prime bonus traces
N(p)^{1/(N(p)-1)} from 2.033 (lam, predicted 2.000 — the largest possible bonus, the same 2^{1/1} as the prime 2
in real Collatz, 2 x 2 = 4 > 3) through 1.325 (3, pred 1.316), 1.482 (p5, pred 1.495) to 1.032 (p173, pred
1.030); hex 1.70 (pi) to 1.008 (N = 841). Open: small systematic residuals on the lam-based rules (lam +2.4%
in extra divisions; Joseph-type maps -2 to -3 sd, see 2.3), absent on hex at this level.

### 2.3 Real Collatz lifted: Joseph 1998 / Kucinski 2000   (`rules_critical.py` part c, `rules_critical_c.log`; skeptic `verify_prior-art-square_0`)

Joseph's map T(z) = z/2 on [0], (3z+1)/2 on [1], (3z+i)/2 on [i], (3z+1+i)/2 on [1+i] (classes of Z[i]/2Z[i])
implemented verbatim. In our family it is the rule with modulus the ELEMENT 2 (four classes; contraction by 2
only, class [1+i] is an expansion class), mu = 3, offset = the residue of z itself (3z + z = 0 mod 2,
Carnielli-type parity equilibrium) — NOT the ideal (lam^2) with lam-contraction. Threshold: Moller's d^{d/(d-1)}
with d = 4 classes = **6.35** (measured 6.28; halvings per expansion 1.325 vs 4/3; drift +0.36 nats/expansion),
identical to hex family B with mu = 3 (where 2 is inert with 4 classes). Three Gaussian "3z+1" maps exist:

| map | contraction | threshold | measured | fate at R = 60 |
|---|---|---|---|---|
| Joseph (element 2) | /2 | 6.35 | 6.28 | 5.59% converge, 94.41% diverge, 46 cycles |
| lam-refined (ideal lam^2) | /lam | 8 | 7.87 | 18.7% converge, 25 cycles (lengths 21, 11, 221, 242 ...) |
| direction rule mu = 3, rho = 1 (lam^3) | /lam, read mod lam^3 | 16 | — | 100% converge, 12 cycles |

The last one restricts on Z to 3n+1 if n = 1 mod 4, 3n-1 if n = 3 mod 4 with >= 4 halvings forced: a different,
strongly contracting map — not 3n+1. Kucinski's 77 cycles of period <= 400 verified 77/77 (periods 1, 2, 3, 5,
8, 11, 19, 46, 84, 103 with counts 4, 3, 9, 2, 10, 5, 30, 2, 10, 2); the skeptic's sweep of all 10,246,401
points |a|,|b| <= 1600 (3000 steps) meets exactly these 77 cycles, 0 extra, 0 undecided, none in the open
2nd/4th quadrants (her Thm 4), largest cycle coordinate 5,049,568. Fates by slice (R = 60): real axis, imaginary
axis, diagonal y = x 100% (conjugate invariant lines under z -> iz, z -> (1+i)z), anti-diagonal 0%, Q2/Q4 0%,
Q1 8.4%, Q3 12.0%, off-line 4.35%; the 84- and 103-cycles and 18 of the 30 19-cycles have basins outside R = 60.
Hex family B noted only "the real line is the only convergent slice" (79% divergent off it).

### 2.4 N(mu) = 16 is a numerical accident; the square lattice has no rule at the threshold   (`rules_critical_d.log`)

3^2.5 = 15.59 vs 2^4 = 16: log ratio 0.026. But 16 = N(lam^4) forces mu = 4u in (lam^3): the direction rule is
tier 0 (pure x16 growth, 0% convergence, 0 cycles for all 16 (mu, rho)) and the lam^3 modulus rule is the
involution z -> 4z -> three divisions -> -z (every coprime point on a 10-cycle; 420 cycles among 840 coprime
points at R = 20). Hex N = 16 (mu = 4u, 2 inert, coprime to pi) is a genuine marginal rule (44 cycles of length
28, excursions to 5e11, 200k-step wanderers at 1e13). Nearest square candidates: N = 13 (0.81x, 100% converge,
max excursion 1e10.8, median 233-258 steps to a cycle) and N = 17 (1.06x: deep probe 300 starts |a|,|b| <= 1000,
100k steps, cap 1e30: 32.7% cycle, 67.3% diverge, 0% undecided, median 512 / max 9731 steps to a cycle, no
wanderers). N = 17 cycles have lengths 51 / 102 / 204 = 1, 2, 4 copies of an (e, k) = (10, 41) block,
41/10 = 4.1 vs log2 17 = 4.087 — the square version of the hex "(e, k) convergent" statements.

### 2.5 Resonance as a discretised rotation   (`resonance.py`, `resonance_analyse.py`, `resonance_followup.py`, `saturation_probe.py`; skeptics `verify_resonance-cycles_0/1`)

All 74 split primes 5 <= q <= 881, mu = pbar, R = 60 (maxlen 60000), plus a 12-prime saturation probe up to
q = 19801 and the skeptics' extensions to 1,125 primes <= 20000.

**Rounding identity (established; a definitional consequence of the Voronoi construction).** For ANY modulus
m and multiplier mu, step(z) = m round(mu z/m); with mu = pbar, m = p: step(z)/p = round(rho z). Ties never
occur when N(m) is odd nor for any resonance multiplier (rho has odd denominator); they do occur for
non-resonance even moduli (m = 1 + i, mu = 1: 840/840 points tie). Verified 11712/11712, 13516/13516,
13780/13780 (q = 5, 13, 17, R = 60), 190,720 points on all 74 primes (unique nearest point by brute force,
0 ties), 12,000 points with |a|,|b| <= 1e6 over 300 cached primes. Hex: same identity, 6937 classes of 37
primes.

**Conjugacy and quotient structure (theorem + exact check).** step(uz) = u step(z) and step_{u mu} = u o step_mu
on 1,083,360 window points x 4 units, 74 primes, 0 failures; the four associates induce the same map on
Z[i]/units (identical reduced quotient-cycle SETS 74/74 — stronger than the hex count/multiset check);
e = e_q ord(h_u) with h_u = u^{e_q} h, so full periods and cycle counts differ across associates (74/74) while
classes and e_q do not; 6994/6994 classes (+15,956 probe); cycles per class = 4/ord(h) (sum 11065 = #cycles).
Hex: 1506/1506 on 8 primes x 6 associates. Divergent fraction 0 everywhere (finite-window observation: the
Z[i] analogue of Vivaldi's open all-orbits-periodic Conjecture 1, and this map is non-invertible).

**Holonomy formula (established empirically, heuristic derivation).** h = unit nearest to rho^{e_q} =
i^{round(e_q theta4) + 3 e_q} (wedge arg p in (0, 45 deg)): 6994/6994, plus 33,114 classes over 1,125 further
primes with 0 violations, margin >= 0.417. The trivial kick bound e_q/sqrt2 < |rho^e - h_2nd| sqrt(minN)
forces it for only 98.1% of classes (98.0 / 96.2 / 95.6% in the extensions); the rest is observed. Not tested
on hex. Holonomy orders 1/2/4: 962/1185/4847 = 13.8/16.9/69.3% (hex 1/2/3/6: 6.5/10.4/14.7/68.3%); against
the respective baselines the order-4 enrichment is 1.39x vs hex order-6 2.05x, so "generators dominate equally"
is only true as raw percentages, and the pooled figure is tongue-dominated (q = 241 alone gives 928 of 4847;
per-prime median 0.69, IQR [0.48, 0.84], range [0.03, 1.00]). The -1 holonomy (centrally symmetric cycles,
16.9%) is the 1/3 tongue (period 3 -> full period 6, two cycles per class; q = 16417: 1136/1137); 2/3 and 1/2
give -i (full periods 12, 8), 1/4 gives i (16). Nothing specific to -1 beyond this bookkeeping (open).

**Quotient periods = Diophantine data of theta4 (established; instantiates Vivaldi-type CF phenomenology).**
303 of 866 distinct quotient periods are best-approximation denominators of theta4 (35%; baseline 9.0%; hex
25% of 234, baseline 3-9%), 151 more are multiples. q = 797 (theta4 = 0.4904) has periods {2, 49, 51, 53, 57,
100, 108}, beat 1/(2|theta4 - 1/2|) = 52 (hex p97: {1, 2, 47, 49, 51, 53, 55}, beat 51).

**Class count (suggestive).** log #classes = 3.51 + 0.131 log q (corr 0.20, R^2 0.04; q >= 29: q^0.036);
vs P = max_{n<=30} 1/(n^2 ||n theta4||): slope 0.655, corr 0.667, R^2 0.445; two-variable 2.54 + 0.105 log q +
0.645 log P, R^2 0.47 (q >= 29: 0.578, R^2 0.46); badly-approximable half q^0.27. Hex: N^0.28 (corr 0.38),
proximity corr 0.78, two-variable R^2 0.70, exponent 0.700. Top counts: q = 241 (theta4 0.6682 ~ 2/3) 929,
q = 13 (0.2513 ~ 1/4) 291, q = 449 (~4/7) 207, q = 193 (~1/3) 197, the n = 1 tongue primes 761/613/421/313/181
at 193/183/160/155/145, q = 269 (~1/6) 180, q = 641 (~4/5) 174, q = 509 (~5/7) 163; no sample prime within
0.009 of 1/2 (q = 797 at 0.0096: 149).

**Tongue model, derived for the square lattice, no free parameters (established as a fit).**
delta_e = 2 sin(pi ||e theta4||/4) (folded by four units; hex /6), 4e lattice points per class (hex 6e),
kappa^2 = E|c/p|^2 = 1/6 for the unit-square Voronoi cell (kappa_rms 0.400-0.408 per prime; hex hexagon 5/36,
kappa = 0.372 is sqrt(5/36) = 0.37268 rounded):
n_e = (1 - exp(-R^2 delta_e^2/(e kappa^2)))/(4 e delta_e^2) for a disc window,
n_e = erf(R delta_e/(kappa sqrt e))^2/(4 e delta_e^2) for the actual square window (small-delta ratio 4/pi).

| variant | corr | R^2 | slope obs vs model | median obs/model [quartiles] | model proximity slope |
|---|---|---|---|---|---|
| disc + exclusion (sq, 74 primes) | 0.847 | 0.72 | 1.23 | 1.04 [0.82-1.27] | 0.35 (obs 0.66) |
| square window + exclusion | 0.846 | 0.715 | 1.19 | 0.95 [0.79-1.16] | 0.35 |
| disc + exclusion, q >= 29 (n = 71) | 0.907 | 0.82 | 1.23 | 1.07 [0.83-1.28] | 0.32 (obs 0.58) |
| hex disc + exclusion (59 primes) | 0.884 | 0.78 | 1.02 | 1.27 [0.97-1.50] | 0.52 (obs 0.74) |

Saturation ceilings in a tongue at h/n: pi^2 R^2/(24 kappa^2 n^2) = 2221 (n = 2), 987 (n = 3), 555 (n = 4)
[square window pi R^2/(6 kappa^2 n^2) = 2827 / 1257 / 707; pool cap (2R+1)^2/(4n) = 1830 / 1220 / 915;
exclusion model exactly at h/n: 1492 / 741 / 445 disc, 1757 / 886 / 538 square]. Probe: theta4 = 0.49992
(q = 5741) gives 1774 classes, all period 2, 97% of the window (0.80x the disc formula; hex p181 was 0.79x its
1777; 1.03x the square-window exclusion model); q = 14437: 1771; 1/3 and 2/3 at eps <= 0.001: 1137, 1062,
1238, 1110 (1.08-1.25x the formula; hex 979/916 = 1.24/1.16x 790); 1/4: 448, 390 (half-saturated, vs 363/330
disc, 422/376 square). Saturated square/hex ratio 1774/1406 = 1.26 = (6/4)(kappa_hex/kappa_sq)^2 = 1.25.

Failure modes (same as hex, now localised): q = 5: 5 observed vs 48 (hex p7: 30 vs 96); the 15 n = 1 tongue
primes at eps = 0.03-0.13 have the e = 1 term exact (455/466 pooled) but the beat-band periods e ~ 1/eps
under-predicted 2.36x (749 vs 317) and the rest 1.56x (521 vs 333) — the hex "theta6 = 0.07-0.13 primes
observed ~2x model"; spurious multiples 2n, 3n predicted but absent (p241 e = 6: 62 vs 0; p13 e = 8: 41 vs 5;
p797 e = 4: 16 vs 0; hex p181 e = 4: 187 -> 50 after exclusion, observed 0); saturated n = 3 tongues
under-predicted 1.4-2.0x while saturated n = 1 (q = 17957: 1122 vs 1113/1118; q = 19801: 2450 vs 2196/2297)
and n = 2 (1774 vs 1349/1718) are within 0-12% (square window).

### 2.6 Fourier structure of the tongue-MODEL count and its Dirichlet series   (`fourier_tail.py`, `dirichlet_square.py`, `dirichlet_square_followup.py`; skeptics `verify_resonance-cycles_2/3`)

These are properties of the model function c(theta4) (R = 60, kappa^2 = 1/6, disc window, exclusion, period
cutoff E = 3000), inheriting the fit status above; they say nothing about observed cycle counts beyond it.

**Coefficients (established; alias-corrected by the skeptic).** c_0 = 172.23826 (262144 and 2^20 grids;
172.23863 on 4096; an E = 3000 number: E = 1500/6000/12000 give 172.07/172.29/172.31); c(0) = R^2/(4 kappa^2)
= 5400 reproduced by c_0 + 2 sum c_m = 5400.000; c is even so c_m is real (|Im| 3e-14); c_1..c_12 = 61.9 83.3
71.4 87.4 60.8 91.7 54.8 81.3 62.3 73.9 46.3 87.4 (hex plateau 44.3-93.6), continuing at 15-69 through m = 40;
dyadic means 61.9, 77.3, 73.7, 64.2, 44.1, 20.0, 3.79, 0.557 for [1]..[128, 255], then 0.0748, 0.0110, 0.00257
on the 262144 grid (the 4096-grid values 0.0747, 0.0108, 0.00231 are aliased, 10% low in the top bin; 43% of
m <= 2000 have > 10% alias error there; the half-offset alias formula sum_j (-1)^j a_{m+4096j} accounts for the
1.65e-3 discrepancy to 1.4e-5). Log-log slopes (262144 grid): -2.460 [16, 2000], -2.417 [64, 2000], -2.206
[256, 2000], -2.047 [512, 2000], **-2.012 on [2000, 32767] and [8000, 32767]** (the build's -2.49 / -2.46 /
-2.26 / -2.09 are the aliased 4096 values; hex -2.19 / -2.41 pointwise on [20, 2000], exactly m^-2 asymptotically).
Kink law m^2 c_m -> -A cos(2 pi m theta*), theta* = 0.0039596 (4 n_1(theta*) = (2R+1)^2; hex 0.006713),
asymptotic **A = 8448** (one-sided slope jump J = 166755, A = J/(2 pi^2); first-order formula with the
exclusion-chain factors 8448.1; band [2048, 4095] fit 8448.4, corr 0.9995; the build's fit 8364 on
[4000, 32767] (corr 0.9999) is 1% low from 262144-grid aliasing, its 5-cell estimate 8417 0.4% low). Only one
kink pair exists (exclusion saturates only on [0, 0.00395] and its mirror; free-frequency scan recovers theta*
to < 1e-6; dyadic increments of sum|c_m| have ratios 2.02/1.99/1.99/2.02). sum|c_m| = 2712.65 (m <= 2000),
2715.18 (<= 32767), limit ~2715.35 (hex 2146.65 on its 262144 grid, README 2147); signed sum_{m>=1} c_m =
2613.88 = (c(0) - c_0)/2 exactly; negative Fourier mass 50.7 = 1.87% (hex 34.8 = 1.62%), abs/signed 1.039
(hex 1.034). Hence sum|c_m|_sq/sum|c_m|_hex = 1.265 is, to 1.6%, the c(0) ratio 1.2455 = (6/4)(0.372/sqrt(1/6))^2
(exactly 5/4 with the exact Voronoi second moments 1/6 and 5/36; the 0.019 residual is c_0 172 vs 182 plus 2N
101 vs 70); m <= 200 carries 98.3% / 99.2% of sum|c_m|, so the ratio is not a difference in decay. Caveat:
c(0) is the model's UNCAPPED e = 1 term, not a realised count — it exceeds the pool cap (2R+1)^2/4 = 3660 by
1.48x (hex 4335.8 vs 2440, 1.78x) and the largest observed e = 1 count is 2450 (saturation probe). theta*
ratio square/hex 0.590: leading order (delta = 1/sqrt(NWIN)) is exactly 2/3, the 12% departure the
kappa-dependent factor 1 - exp(-R^2 d^2/kappa^2) (0.566 vs 0.723), so "~4/6" is loose. A_sq/A_hex = 2.02.
Enriched m: 120, 108, 100, 105, 112, 126, 144, 102, 104, 140 (same list as hex) — a divisor-richness tendency
with a clean mechanism (exclusion-free per-term coefficients vanish unless e | m, so c_m = sum_{e|m} fhat_e(m/e);
7-smooth enrichment 1.61/1.82/3.19/2.62/1.51/1.27/1.13 by dyad from [16, 31]; corr(log|c_m|, log d(m)) = 0.65
on [13, 36]) and not a rule (13 and 22 are in the top 12, 25, 27, 32, 35 are out).

**Hecke bookkeeping (established, classical).** e^{2 pi i m theta4} = conj chi_{2m}(p) to 3e-15 on all
141,502 primes; contrast chi_1: 2.00. a_p(4.9.b.a) = 2 p^4 cos(2 pi theta4) (rel 4e-14; a_5 = -1054, a_13 =
-478), a_p(4.5.b.a)^2 = 2 p^4 (1 + cos 2 pi theta4): c is a function of the normalised Hecke eigenvalue of the
weight-9 level-4 CM form, or of |a_p(4.5.b.a)|/(2p^2) = cos(pi phi4) (hex: cos(pi phi6) of 3.7.b.a).

**Dirichlet series D(s) = sum_{prime ideals} c(theta4) N^-s = c_0 P_0 + 2 sum c_m P_m (established as a
finite identity; instantiates Serre 1968).** On the 283,004 ideals the identity holds to 2.8e-14 relative
(abs <= 2.3e-12) at s = 1.2, 1.5, 2 and M = 50, 1000, 32767. D_exact = 85.348054 / 31.521060 / 9.080669
(hex 67.348805 / 19.883070 / 4.790645); P_0 = 0.823648 / 0.327345 / 0.107628 (hex 0.711431 / 0.249022 /
0.066431). Truncation (relative): M = 50: -0.27 / -0.36 / -0.42 (hex -0.07 / -0.12 / -0.17); M = 200:
7.4e-3 / 7.2e-3 / 3.9e-3 (hex 1.2e-3 / 1.3e-3 / 2.7e-4); M = 1000: 3.5e-5 / 3.8e-5 / 3.4e-5 (hex 8.1e-6 /
1.4e-5 / 2.2e-5); M = 32767: ~1e-9; below 1e-3 from M = 432 / 560 / 653 (hex 318 / 330 / 335), below 1e-5 from
2281 / 2526 / 3039 (hex 1637 / 2006 / 2236); cancellation beyond the trivial bound 29-36x (M = 50), 122-285x
(200), 2900-3800x (1000) (hex "70-300x"). The 3-10x worse low-M truncation is ONE prime: q = 13 (theta4 =
0.2513, 0.0013 from the 1/4 tongue, c = 358.7 = 2.1 c_0) carries 38.7 / 48.6 / 46.7% of D(s) and 53 / 50 / 42%
of the M = 50 error; q = 5 and 13 together 55-89%; hex's first primes 7, 13, 19 sit in the flat region
(c = 71, 60, 61). Share of P_0 from q <= 100: 0.721 / 0.906 / 0.984 (hex 0.678 / 0.877 / 0.974); q^-s-weighted
mean of c 103.6 / 96.3 / 84.4 vs c_0 172.2 (hex 94.7 / 79.8 / 72.1 vs 181.8): the series at fixed s > 1 is a
small-prime statistic, and at s = 2 it is 47% a prime where the model is known to be off (p13 e = 8: 41 vs 5).
|P_m| for m >= 1 sits at the iid-angle scale (rms 0.224 / 0.132 / 0.057 = iid sd); the maximiser m = 24675 =
3 x 5^2 x 7 x 47 (all s) is a simultaneous alignment {m theta4(q)} ~ 0.5 at q = 5, 17, 29, 37, 41 (q <= 100
give -0.1019 of -0.1021). Tail beyond 4e6 ~ c_0 E_1((s-1) log x) = 2.5% / 3.2e-4 / 2.9e-7 of D (hex 3.35e-2 /
5.4e-4 / 5.9e-7); PNT check 0.00726 vs 0.00732.

L(2, chi_{2m}) three ways: lattice Dirichlet series (1/4) sum z^8 N^-6 over 12,566,344 points = Euler product
over all prime ideals <= 4e6 = completed-function sum (level/sign (4, +1) by A-independence 2.3e-32):
L(2, chi_2) = 1.257666554 (dev -1.5e-12 / +8.4e-13; log L = 0.229258062 = P_1(2) -0.071981824 + prime powers
0.000637328 + inert 0.012920486 + ramified log(4/3) 0.287682072, residual 2.4e-14); L(2, chi_4) = 1.373676561
(weight 17, level 4); zeta_K(2) = zeta(2) G = 1.506703010 (lattice 1.506702814, Euler 1.506702987).
chi_{2m}((1+i)) = +1 for every m (chi_m((1+i)) = (-1)^m). Hex at s = 2: L(2, chi_2) = 1.15793535, L(2, chi_4)
= 1.19702547, zeta_K(2) = 1.28519096, both ways to 1e-8 only; the ramified term dominates log L on Z[i]
(log 4/3 = 0.288 vs log 3/2 = 0.118), the inert sum is smaller (0.0129 vs 0.0662).

Convergence (classical, not re-derived): D converges absolutely for Re s > 1 (|c| <= 5400, sum|c_m| < inf,
|P_m| <= P_0(sigma)); logarithmic branch point at s = 1 (c_0 != 0, P_0 = log(1/(s-1)) + O(1), L(1, chi_{2m})
!= 0; boundedness of D - c_0 log(1/(s-1)) would need log L(s, chi_{2m}) bounds uniform in m, not proved); not
meromorphic (infinite superposition, c_m ~ -A cos(2 pi m theta*)/m^2); Re s = 0 the expected natural boundary
(Landau-Walfisz mechanism, not proved). Identical statements to hex part 2 with chi_{2m} = (p/|p|)^{8m}.

### 2.7 Injectivity of the resonance map   (`injectivity_square.py`, `injectivity_square_proof.py`, side check `injectivity.py`; skeptics `verify_injectivity-square_0/1`)

Collisions occur only between z and z + u (|rho(z - z')| < sqrt2), #ordered collision pairs = 4K with
K = #(Z[i] cap pH cap (pH + pbar)) = (q - #image)/2 (H the Voronoi square). **Documentation hazard:** the
sibling `injectivity.log` reports K = q - #image, exactly 2x the K of `injectivity_square.log` (B = 1 rung:
4 vs 2; A - B = 3: 12 vs 6). In coordinates (X, Y) = y pbar the region is an axis-parallel RECTANGLE (hex:
three strips at 60 deg) with exactly W_X = 2B^2 and W_Y = (A - B)^2 integers per side (half-integer endpoints,
q odd, no boundary ties), D^2 = min(2B^2, (A - B)^2) = q(1 - cos psi), K even, K <= D^2 (hex K <= D^2 - 1,
integer endpoints). Identities checked: K == direct lattice count for all 80 primes <= 1000 (211 <= 3000 by the
skeptic), K == thin-strip count and D^2 == q(1 - cos psi) for all 8977 primes, vectorised kick == small_rep.

**Theorem (prior art; verified 8977/8977 split primes 5 <= q <= 2e5; "if" proved).** The map is injective
iff A = B + 1, i.e. q = 2k^2 + 2k + 1 (D^2 = 1): **87 injective primes <= 2e5 (0.97%), ONE family** (hex: iff
D^2 in {1, 3}, cuban 3t^2+3t+1 or a^2-a+1, TWO families, 183/8988 = 2.04%). "If" for every k (prime or not): K
even (fixed-point-free involution y -> -(y + pbar)) and K <= D^2 = 1; explicitly the only candidate y = Bi has
Bi + pbar = A with X = A^2 > q/2 (q/2 - B^2 = A^2 - q/2 = k + 1/2). Brute force K = 0 for k <= 3000; the
skeptic's exact residue-image method (independent of the kick table) gives deficit 0 for k <= 400 incl.
composite q, and reproduces the 87-list. This is Theorem 1 of Roussillon-Coeurjolly 2016 (LIRIS research report
hal-01259826; alpha = gamma^2, gamma = (k+1) + ki; our rho = pbar/p is the conjugate rotation and bijectivity is
reflection-invariant), equivalent to Nouvel-Remila, IWCIA 2004, LNCS 3322, 248-259 (printed 2005; bijective iff
{cos, sin} = {(2k+1)/(2k^2+2k+1), (2k^2+2k)/(2k^2+2k+1)}); sufficiency goes back to Jacob-Andres 1995 (per
Pluta et al. 2018); hex counterpart Pluta et al. JMIV 60 (2018) Thm 1. The "twin Pythagorean triple" of that
literature is (2k+1, 2k(k+1), 2k^2+2k+1): HYPOTENUSE = longer leg + 1 (e.g. (7, 24, 25), composite 25), i.e.
family F1 = (k+1) + ki — not the Pell family F2 ((A-B)^2 - 2B^2 = +-1, legs differing by 1, rotation -> 45 deg).
F2 is the opposite extreme: E/q = 2 sin^2 phi (cos phi - sin phi)^2 is maximal, 3/2 - sqrt2 = 0.085786, exactly
at rotation 45 deg, and K/q on F2 = 0.0690 (29), 0.08570 (5741), 0.08577 (33461), 0.085784 (195025),
0.085786 (1136689) -> 3/2 - sqrt2 from below. "Maximally non-injective" only asymptotically: limsup K/q =
3/2 - sqrt2, but 31 primes <= 2e5 exceed it pointwise (q = 17: 0.1176; 137: 0.0876; 1069: 0.0861) and others
near 45 deg also reach 0.0858 (q = 196181). Hex: the overlap constant is (2/sqrt3 - 1)^2 = 7/3 - 4/sqrt3 =
0.02393 at 30 deg (hex sup K/q for q > 5000: 0.02406 at theta6 = 0.488); K/q grows monotonically with the folded
rotation number on both lattices (square bins 0.001 -> 0.085, hex 0.0002 -> 0.0235 on 1124 primes <= 2e4) and
vanishes in the edge-normal directions, where the injective families sit.

**Rungs (established for the listed cases, suggestive in general).** B = 1 (q = k^2 + 1): K = 2 for every
q >= 17 (proved; 62/62 primes; hex analogue K = 2 on 3s^2 + 1, D^2 = 4). B = b: K = 2b^2 = D^2 (saturated);
A - B = s: K = s(s - 1) = D^2 - s; machine-proved per residue class (sympy, 46/46 classes) for s <= 11,
b <= 6 with thresholds t* ~ (2s+1)(s-1)/2 and 4b^2 + b - 2; prime data: K = 6 on all 60 primes A - B = 3,
K = 8 on 61/64 primes B = 2, formula for all q >= 229 (B = 2), 89 (A - B = 3), 1453 (B = 3), 853 (A - B = 5), ...
Hex: K = 2 on D^2 = 4 and 12 only, no closed rung formula yet (open). K vs the area estimate
E = 2B^2 (A - B)^2/q: corr 1.0000, slope 1.0000, median |K - E| 1.1, rms 2.8, max 24.5 (hex corr 0.9945).
Fractions: K = 0: 0.97%; K <= 4: 1.68%; K <= 100: 9.0%; K = D^2 for 371 primes. Injective fraction by range:
12.5% below 1000, 4.27% below 1e4, 1.42% below 1e5, 0.97% below 2e5 — O(sqrt x/log x); infinitude of the primes
2k^2 + 2k + 1 is Bunyakovsky-type (open), as for the cuban primes. No primality, no class-field content.

### 2.8 Gaussian prime angles vs a lattice Cramer null   (`prime_angles_null.py`, `prime_angles_null_rw2.py`, `prime_angles_null_modelcheck.py`; skeptics `verify_prime-angles-null_0/1`)

The hex `hex_prime_regularity2` programme repeated, plus the Rudnick-Waxman sector-variance statistic in their
normalisation. Nulls: Cramer models on the sieved lattice pool (a > b > 0, a + b odd, a^2 + b^2 <= 4e6: 800,612
points), each point included with the primes' local density q(n) = min(1, 1.01 #primes/#pool in [n-h, n+h]),
h = max(200, 0.05n), truncated to N4 = 141,502 points; CR = lam-only sieve, CR3 = {lam, 3} sieve, CRp =
primitive points; 60 replicas ((a)-(d)), 30 for RW; the skeptic's own null (h = max(300, 0.1n), no 1.01, no
truncation, 300 replicas) agrees.

**(a) Equidistribution with sub-random large-scale fluctuations (established; instantiates Hecke 1920 /
Kubilius).** KS sqrt(N) D_N = 0.387 (N = 141,502; 0.452 at 16,900; 0.37-0.45 at every N from 1000 up), asymptotic
Kolmogorov p = 0.0017, vs CR 0.80 [0.51, 1.31] (1 of 300 own replicas as low; CRp 0/100, CR3 1/100), iid 0.835.
Weyl sums sqrt(N)|S_m|, m = 1..12: 0.32 0.40 0.42 0.24 0.41 0.20 0.57 0.44 0.64 0.73 0.71 0.83 (null means
0.72-0.94; Rayleigh 0.886). No single m is significant (min MC p 0.03-0.10; the build's "p = 0.00" at m = 12,
N = 16,900 is one of 24 tests), and "all twelve below the null mean" is fragile (m = 12 exceeded the build's
own CR mean 0.76), but jointly: mean 0.49 vs 0.84, sum of squares 3.35 vs 10.6 (iid Gamma(12,1) p = 2e-4;
0/300 CR, 0/100 CRp, 1-2/100 CR3; null |S_m| across m near-independent, max corr 0.15, so 0.544^12 = 7e-4 is
fair). **The build's "full prime-ideal" odd-character sums omitted the 155 inert primes (chi_m((q)) = +1 for
every m) and (1+i) (chi_m = (-1)^m), which are the size of the signal (155/sqrt(2N) = 0.29).** Full Hecke sums
/ sqrt(2N), m = 1..12: +0.11 -0.13 +0.01 -0.13 -0.63 +0.05 +0.21 +0.02 +0.50 +0.56 -0.17 +0.09 (mean |.| 0.22 vs
null with the same inert offset 0.71; sum sq 1.09 vs 9.6; 0/300). Split-only sums are centred at -0.29 sqrt(2N)
for primes (explicit-formula expectation) and -0.36 for the lattice null (ray exclusion), so the build's
split-only values 0.18, 0.28, 0.92, ... are not clean statistics; a sign test (10/12 negative, P = 0.15) does not
establish a Chebyshev-type bias. **Hex comparison corrected (the build's "sub-randomness spread over m rather
than concentrated at m = 1" is refuted):** the hex theta6 sums m = 1..12 are 0.09 0.56 0.31 0.47 0.56 0.68 0.32
0.44 0.43 0.19 0.22 0.16 (mean 0.37, sum sq 2.00, iid p = 1.4e-6, KS 0.390), all below 0.886 too; the hex is
MORE sub-random overall (0.40 vs 0.51 excluding m = 1), and the only lattice-specific difference is the single
m = 1 value (hex 0.09, Z[i] 0.32). Interpretation (corrected): |S_m(x)| ~ sqrt(x)/log x (rms 0.4-1.9 in those
units at 4e6 vs random sqrt(log x) = 3.9) is what the explicit formula gives when the zeros lie on the line AND
the zero sums are O(1) (Rudnick-Waxman-type rigidity, an RMT-based conjecture); GRH alone yields only
O(sqrt x log x), so this is neither implied by GRH nor a test of it (the hex README's "GRH-scale" correction
applies verbatim).

**(b) Exclusion ladder (established; elementary; instantiates RW Lemma 2.1(i) and (ii)).** theta4 =
(4/pi) asin(|A - B|/sqrt(2q)) and 1 - theta4 = (4/pi) asin(B/sqrt q) exactly (sine addition formula; 4.4e-16 /
3.3e-16 in float64, 2e-41 at 40 digits); A - B odd, so theta4 >= (4/pi) asin(1/sqrt(2q)) > 2 sqrt2/(pi sqrt q)
with equality in the asin bound iff A = B + 1 (q = 2k^2+2k+1, OEIS A027862; 309 primes <= 4e6), and 1 - theta4
>= (4/pi) asin(1/sqrt q) > 4/(pi sqrt q) iff B = 1 (q = k^2 + 1, A002496 minus the ramified 2; 208 primes).
The linear bounds are strict: cache minima theta4 sqrt q = 0.900316335 (2 sqrt2/pi + 1.9e-8) at q = 3979021 =
(1411, 1410) and (1 - theta4) sqrt q = 1.273239598 (4/pi + 5.4e-8) at q = 3960101 = (1990, 1), both the largest
rung-1 members <= 4e6; rungs at 0.900 k (k odd) and 1.273 j. The unit-ray bound is RW Lemma 2.1(i)
(tan theta >= 1/a); the 45-degree bound is their Lemma 2.1(ii) applied to q = <1+i>, whose lattice-triangle
proof already gives sin|theta_p - pi/4| >= 1/sqrt(2 Np). **The "two-sided asymmetric zone (0.900 one side,
1.273 the other)" is an artefact of the A > B > 0 representative:** with both conjugates the zone around
theta4 = 0 is SYMMETRIC with half-width 0.900/sqrt q and 1.273 j is the second rung on both sides; phi4 is the
convention-free quantity. Hex: 3/pi = 0.955 on cuban primes (pi-ray, rungs k/2), 3 sqrt3/pi = 1.654 on
a^2 - a + 1 (unit ray, rungs k sqrt3/2), representative wedge (-30, 0) deg.

**(b') Primes on the ladder follow Bateman-Horn; the lam-only null does not (established).** Rungs k = |A - B|
= 1, 3, ..., 39: primes 5505, BH 5498 (ratio 1.0013), chi^2 over 20 rungs 2.1 (Poisson expectation 20); rungs
j = B = 1..20: 3986 vs 4011 (0.994), chi^2 4.0 — strongly sub-Poisson, as in hex (293/330 vs 290/343). Innermost:
k = 1: 309 primes, BH 305.3, CR 280.7 [255, 304]; j = 1: 208 / 216.2 / 199.9. BH constants from
prod_{l odd}(1 - chi_-4(l)/l) = 4/pi times R = prod (1 - chi/(l-1))/(1 - chi/l) = 1.0782 (hex R = 1.0164);
derived CR/BH = 0.937 on generic rungs, times (1 - chi(l)/(l-1)) per odd l dividing the index: 1.405 (3 | k),
0.703 (5 | k), 1.093 (7), 1.030 (11), 0.859 (13), confirmed rung by rung by simulation (k = 3: CR 280 vs primes
209, BH 202; k = 5: 281 vs 412 / 403); CR3 repairs the 3 | k rungs. The sieve level is a modelling choice that
matters at the 10-40% level per rung and by 3 units in the running mean at N = 16000.

**(c) The "converges from below" mean bias is lattice geometry, not a prime effect (established; the hex
verdict transferred).** Running mean of c(theta4) - c_0 over primes in norm order, primes vs CR mean [5, 95], p:
N = 60: -85.4 vs -76.1 [-96.7, -55.8] 0.43; 200: -71.5 vs -67.0 0.53; 1000: -45.3 vs -47.8 [-57.9, -38.4] 0.70;
16000: -11.8 vs -12.5 [-16.1, -8.9] 0.80 (CR3 -9.4, CRp -5.3); 141502: -3.2 vs -3.7 [-5.7, -1.9] 0.80; iid at
16000: -0.6 [-5.7, +5.9] (p 0.02). Hex: -7.6 vs -8.6 [-13.1, -4.5] at 16892, -2.0 vs -2.7 at 141448. Fraction of
N >= 30 outside the 90% band: iid 0.999, CR 0.002, CR3 0.000 (hex 0.001). The three innermost rungs contribute
+38.7 at N = 16000, +20.5 at N4; the deficit is the absence of points below them; the bias is larger on Z[i]
because the model is more peaked (c(0)/c_0 = 32 vs 24). The task-specified model variant (kappa 0.405, square
window, 16384 points, c_0 = 173.45) changes every number by < 1% [`prime_angles_null_modelcheck.log`].

**(d) Survives as primality-specific (established; instantiates RW rigidity).** Number variance of the folded
angles, windows holding L points (N = 141,502): L = 100: 76.6 vs CR 92.3 [88.0, 96.3], ratio **0.830**; L = 1000:
438.7 vs 767.7 [672, 850], **0.571**; L = 10^4: 1551.9 vs 6995 [3966, 10823], **0.222** (all p = 0.00; CR3
0.819 / 0.553 / 0.236; iid 0.769 / 0.437 / 0.164); hex 0.851 / 0.617 / 0.287. Block-mean variance of c vs CR
(4e6): B = 100: 0.891 [0.931, 1.065] p 0.03; 200: 0.803; 300: 0.816; 500: 0.688; 1000: 0.664 [0.832, 1.167];
2000: 0.656 (p 0.00); 5000: 0.649 (p 0.17); marginal variance ratio 1.017 [0.993, 1.049] (no marginal
difference); hex 0.842 (100), 0.804 (200), 0.685 (1000), marginal 1.004. The small-B excess vs iid (1.373 at
B = 25) is a lattice artefact (vs CR 0.981, p 0.57), as in hex. Spacings: lattice floor 4/(pi x) 2N = 0.090 of
the mean spacing, observed minimum 0.091 (RW Lemma 2.1(ii)); frac(s < 0.1) primes 0.0194 vs CR [0.0215,
0.0229] vs iid [0.094, 0.096]: the "repulsion" vs iid is the floor, with a small residual deficit of close pairs
vs the null.

**(e) Rudnick-Waxman statistic (suggestive: consistent in shape and in the 1/log x form of the shortfall, not
a confirmation).** theta_p in [0, pi/2) for all 283,004 split ideals, sectors of length pi/(2K) with uniformly
random centre, exact sliding variance. In beta = log K/log N (their Fig. 1), x = 4e6: beta = 0.25: primes 0.221
vs conjecture 0.50, CR 0.826, iid 0.901; 0.5: 0.576 vs 1.0, CR 0.891, iid 0.987; 0.75: 0.825 vs 1, CR 0.975;
1.0: 0.843 vs 1, iid 1.000. Eisenstein primes on the same statistic: 0.300 / 0.686 / 0.812 / 0.839; Z[i]/hex
1.00-1.02 for beta >= 0.7, noisier (0.74-1.5) at beta <= 0.3. In lambda = log K/log x (Chen et al.): lambda = 0.3:
0.465 (4e6), 0.348 (4e5), 0.298 (1e5) vs main term 2 lambda = 0.6; 0.5: 0.725 vs 1; plateau lambda in
[0.55, 0.8]: 0.795-0.840; lambda = 1: 0.933 = 1 - N/K for every lattice point set (trivial regime). Deficits
scale as a constant over log x: (1 - r) log x = 2.05 / 2.10 / 2.07 on [0.7, 1] at x = 4e6 / 4e5 / 1e5, and
(0.6 - r) log x = 2.05 at lambda = 0.3, 4e6 (hex 2.14 and 3.10) — the form of the Chen et al. 2021 lower-order
terms (their constants are for a smoothed Lambda-weighted count and were not recomputed). **Null caveat (new in
this form, limited search):** the lam-sieved CR null is super-Poisson below the lattice resolution 1/sqrt x
(1.06 at lambda = 0.7, 1.41 at 1) because 8.2% of its points are non-primitive multiples at exactly a primitive
angle; deduplicated (129,910 of 141,502) or primitive (CRp) it sits at 0.85-0.94 / 0.92-0.97 on the plateau and
0.933 at lambda = 1 like the primes. Primes/CRp: 0.465/0.757 = 0.61 at lambda = 0.3 (CRp band [0.60, 0.91]),
0.79 at 0.5, 0.87 on the plateau (hex primes/CR-dedup 0.50 and 0.90). The Bernoulli level 1 - qbar_2 (0.817 CR,
0.794 CR3, 0.774 CRp; hex 0.762) is NOT where the nulls sit, so its closeness to the primes' plateau 0.83 is a
coincidence (refuted explanation). RW's bifurcation K ~ sqrt N (lambda ~ 1/2) coincides with the lattice
angular resolution.

### 2.9 Hecke L-functions and the explicit formula on Q(i)   (`hecke_L_square.py`, `explicit_formula_square.py`, `lmfdb_zeros_square.json`; skeptics `verify_hecke-L-explicit_0/1`)

**Identification (established; Hecke 1918/1920 Groessencharaktere, theta series Hecke 1926 / Schoeneberg
1939, automorphic induction Jacquet-Langlands 1970).** L(s, chi_m) = L(s + 2m, f_m), f_m = (1/4) sum z^{4m}
q^{N(z)}, a CM newform of weight 4m + 1, **level 4 = |D_K|**, nebentypus chi_-4, root number +1. Coefficients
a(1..24) = 1, -4, 0, 16, -14, 0, 0, -64, 81, 56, 0, 0, -238, 0, 0, 256, 322, -324, 0, -224, ... (m = 1) and
1, 16, 0, 256, -1054, 0, 0, 4096, 6561, -16864, 0, 0, -478, ... (m = 2) match LMFDB 4.5.b.a and 4.9.b.a term by
term (30 terms; skeptic: n <= 3000 via the Euler product, eta quotient to n = 400, LMFDB Euler factors to
p = 113); a(2) = (-4)^m, inert a(q^2) = q^{4m}, split a(p) = pi^{4m} + pibar^{4m}. Level test: A-independence
1.6e-31 for (4, +1) vs 1.9 (4, -1), 7.0e-2 (8), 5.4e-2 (16), 1.8e-2 (32) (hex 2e-31 vs 1.4e-2 for level 27);
the skeptic's theta transformation f(i/(4y)) = (2y)^k f(iy) holds to 1e-30 and fails for 8, 16, so the level is
a theorem (Gram matrix 2I, level 4). 4.5.b.a = eta(z)^4 eta(2z)^2 eta(4z)^4 as an identity because
S_5(Gamma_1(4)) is one-dimensional; S_9(Gamma_0(4), chi_-4) is 3-dimensional (4.9.b.a CM + the non-CM 4.9.b.b).
Central values L_mod(5/2) = 0.5200744676949 (LMFDB 0.5200744676), L_mod(9/2) = 1.684124588647 (LMFDB
1.684124588). Sanity: L(s, chi_-4) vs mpmath to 1e-29, L(1) = pi/4 exactly, zeros 6.0209489047, 10.2437703042,
12.9880980123, 16.3426071046, ... confirmed by mpmath findroot to 4e-13 (hex: L(s, chi_-3) zeros 8.0397,
11.2492, ...); the LMFDB page for L(s, chi_-4) was behind reCAPTCHA.

**Zeros (established; the first 10 are LMFDB's, 11-21/22 ours, completeness by Backlund).** L(s, chi_1), 21
zeros with 0 < gamma < 40: 7.5351560760, 9.9484195813, 12.1028359084, 15.1945574261, 16.7627308402,
18.5547993723, 19.8059941998, 21.5231999036, 23.7953090111, 25.1057649207, 26.8054221728, 27.5776660782,
29.2029493743, 30.3653171747, 32.1959786141, 33.7943051022, 34.9183723162, 36.0246350938, 37.1217817375,
38.6399780626, 39.2277949189 (bisection to 1e-12 at dps 30; A = 1.3 recomputation 3.7e-13 for zeros 1-16,
up to 3.7e-10 for 20-21; the skeptic's 40-digit refinement agrees to <= 5.7e-13 for 1-19 and 8.2e-12 /
3.0e-11 for 20-21, all printed decimals correct); first 10 vs LMFDB 2-2e2-4.3-c4-0-0: max 3.0e-13 (4.2e-31
after refinement); Backlund argument-principle count N(20) = 7, N(30) = 13, **N(40) = 21 exactly**, so no zero
is missed and none lies off the line below 40; |S(T)| <= 0.65. L(s, chi_2), 22 zeros: 4.1175087867,
7.3991187729, 11.2484588720, 12.7843415414, 15.0745038470, 16.1280051607, 19.0910800281, 20.4380544570,
22.2181905124, 23.5499181012, 24.4846686250, 26.5973521848, 28.0295320842, 29.8751726375, 30.9826635613,
31.9157511819, 33.3127542631, 34.7727906700, 35.6884950469, 37.9314852237, 38.9447409143, 39.6581103049
(LMFDB 2-2e2-4.3-c8-0-1 first 10 to 3.5e-13; |S(T)| <= 0.55). Hex: 19 zeros of 3.7.b.a below 40 (first
6.5102065870, LMFDB 3.5e-13, |S| <= 0.43, Backlund N(40) = 19) and 21 of 3.13.b.a (first 2.7726734289); the
1.33 extra expected zeros for Q(i) at T = 40 equal (40/pi) ln(2/sqrt3) - 1/2 (conductor 4 vs 3 outweighing
(k-1)/4 = 1 vs 1.5).

**Explicit formula (established; Weil 1952; presupposes the zeros, proves nothing about them).** psi_m(x) over
the 141,868 prime-ideal powers of norm <= 4e6 (141,502 split pairs, 177 higher split powers, 155 inert q = 3
mod 4 at norm q^2 with chi = +1 (168 powers), 21 ramified powers with (-1)^{mj} log 2); Gaussian smoothing in
log x with sigma = 0.2: psi_m^sigma(x)/sqrt x = -2 e^{sigma^2/8} sum_gamma e^{-sigma^2 gamma^2/2} cos(gamma
log x + sigma^2 gamma/2) (+ trivial zeros) to rms **6.8e-13** (m = 1, max 1.7e-12) and **2.5e-12** (m = 2) on
[50, 8e5]; sigma = 0.1: rms 3.5e-4 = damping of the last zero 4.6e-4 (pure truncation). Hex: 1.6e-12 / 3.6e-12;
5.8e-4. Parts of psi_1(X)/sqrt X = 0.4554: split -0.5336, split powers -0.0295, inert +1.0188, ramified -0.0003
(hex inert +1.011 with 154 inert primes). Sharp staircase on [1e3, 4e6]: variance explained by the first
k = 1 / 2 / 5 / 10 / 21 zeros = 18.4 / 29.4 / 46.4 / 58.9 / 69.7% vs the GRH-plus-independence budget
19.0 / 30.0 / 46.0 / 57.9 / 69.2% (var 0.180 = found 0.127 + tail 0.057; hex 26.7 / 37.1 / 51.9 / 62.2 / 70.7
vs 25.5 / 35.1 / 50.3 / 61.2 / 70.3 for k to 19); chi_2: 39.8 / 52.6 / 64.2 / 73.5 / 81.7% vs 39.4 / 51.7 /
64.1 / 72.8 / 80.9 (hex 58.8 / 67.6 / 76.6 / 82.8 / 87.4). The first zero explains less on Q(i) only because
gamma_1 is larger (7.54 vs 6.51; 4.12 vs 2.77) and the weight is 2/|rho|^2. Periodogram (suggestive): top peaks
7.53, 9.94, 12.10, 15.21, 16.75, 18.73, ...: 7/8 within half a Rayleigh width 0.38 of a zero (chance 0.35), 7/8
within 0.24 on [10, 4e6] (chance 0.23); chi_2: 6/8 and 8/8, dominant peak 4.12 = its first zero (hex 7/8, 8/8;
2.77). Explicit-formula prediction of the running theta4 Weyl sum Re W_1 = sum cos(8 arg p) (22 zeros):
observed -5.4 / -12.8 / -54.7 / -113.5 vs predicted -6.5 / -8.3 / -57.0 / -92.9 at x = 1e4 / 1e5 / 1e6 / 4e6
(partial summation on the data reproduces the observed values, so the gap is the zeros above T = 40; hex
-10.3 / -23.9 / -17.7 / -27.4 vs -10.8 / -30.4 / -34.0 / -13.5).

### 2.10 The hex-vs-square table

Every quantity side by side. "not measured" = absent from both the hex record and this directory.

| quantity | hex Z[w] (hex README / scripts/bounce) | square Z[i] (this directory) |
|---|---|---|
| units; ramified prime; inert prime | 6; pi = 1 - w, N 3; 2 (N 4) | 4; lam = 1 + i, N 2; 3 (N 9) |
| direction read mod | pi^2 = 3 (9 residues, 6 units) | lam^3 = 2 + 2i (8 residues, 4 units); units coincide in pairs mod 2 |
| Family A tiers v(mu + rho) | {0, 1, 2}; top = 2 forced + tail 1/2 | {1, 2, >= 3}; top = 3 forced + tail 1 (exact over Z[i]/lam^12) |
| critical N(mu), family A | 1, 3, 3^2.5 = 15.59 | 2, 4, 2^4 = 16 (log ratio 0.026, accident) |
| divisions/expansion, supercritical top tier | not quoted numerically in the hex README ("observed drifts match the predictions") | 4.011/3.995/4.007/4.017 (N 17-37); 4.0043 +- 0.0032 over 192k expansions (N 17-53) |
| fates, matched sweep R40 / R80 | 1.03x: 60.1 / 51.3%; 1.22x: 11.0 / 6.6; 1.60x: 6.7 / 3.7; 1.80x: 0.7 / 0.2; 2.37x: 0.7 / 0.2 | 1.06x: 58.4 / 50.1%; 1.56x: 12.5 / 6.6; 1.81x: 0 / 0; 2.31x: 1.4 / 0.5 |
| rule at the threshold | N = 16 (mu = 4u, coprime to pi): marginal, 44 cycles len 28, excursions 5e11, wanderers 1e13 | none (16 = N(lam^4): mu = 4u degenerate); nearest N = 13 (100%) and 17 (deep probe 32.7% cycle, decided within 10^4 steps) |
| universal unit cycle | 18-cycle = 6 x (1 + 2), s = 3 = pi^2 unit, basin 100% R = 150; spiral rule -> three 6-cycles | 16-cycle = 4 x (1 + 3), s = +-(2+2i) = lam^3 unit, basin 100% R = 80; s = 2 - 2i -> two 8-cycles |
| real Collatz lifted | family B mu = 3: crit 6.35; 79% diverge off the real line; one convergent slice | Joseph's map: crit 6.35 (meas. 6.28), 94.41% diverge at R = 60; three convergent lines (real, imag, y = x), anti-diagonal 0%, Q2/Q4 0%; 77/77 Kucinski cycles |
| critical-norm law | 96 moduli, 0.9998, sd 0.012; bonus 1.70 (pi) .. 1.008 (N 841); slope +0.0007/nat | 76 moduli, 1.0020, sd 0.0135, min 0.964, max 1.044; bonus 2.033 (lam) .. 1.032 (N 173); slope -0.0009/nat |
| rounding identity (resonance = Voronoi rounding) | 6937 classes, 37 primes < 400, no ties | 39,008/39,008 (q 5, 13, 17) + 190,720 pts / 74 primes + 12,000 pts / 300 primes <= 4e6; no ties for odd N(m) |
| conjugacy of associates | 1506/1506 classes, 8 primes x 6 associates, counts + multisets | 6994/6994 (+15,956); 4 associates; identical reduced cycle SETS 74/74; h_u = u^{e_q} h |
| divergence at resonance | 0 | 0 (74 primes R = 60; 1,125 primes R <= 30) — finite-window |
| holonomy orders | 1/2/3/6: 6.5/10.4/14.7/68.3% | 1/2/4: 13.8/16.9/69.3% (1.39x baseline vs hex 2.05x; q = 241 gives 928/4847) |
| holonomy = nearest unit to rho^{e_q} | not measured | 6994/6994 + 33,114 classes, 0 violations; forced by the kick bound for 98.1% |
| quotient periods = best-approx denominators | 25% of 234 (baseline 3-9%), 53 multiples | 35% of 866 (baseline 9%), 151 multiples |
| #classes vs N | N^0.28, corr 0.38 (59 primes) | q^0.13, corr 0.20 (74 primes); q^0.04 for q >= 29 |
| #classes vs proximity P | corr 0.78; exponent 0.700; two-var R^2 0.70 | corr 0.667; exponent 0.655; R^2 0.45-0.47 (q >= 29: 0.578, 0.46) |
| tongue model ingredients | delta = 2 sin(pi||e theta6||/6); 6e pts/class; kappa 0.372 (= sqrt(5/36)); ceiling pi^2 R^2/(36 kappa^2 n^2) = 1777 (n 2), 790 (n 3) | delta = 2 sin(pi||e theta4||/4); 4e pts/class; kappa^2 = 1/6 (0.400-0.408 measured); ceiling pi^2 R^2/(24 kappa^2 n^2) = 2221, 987, 555 |
| tongue fit (disc + exclusion) | corr 0.884, R^2 0.78, slope 1.02, median 1.27 [0.97-1.50] | corr 0.847, R^2 0.72, slope 1.23, median 1.04 [0.82-1.27]; square window 0.846 / 1.19 / 0.95 [0.79-1.16]; q >= 29: 0.907 / 0.82 / 1.07 |
| model vs observed proximity exponent | 0.52 vs 0.74 | 0.35 vs 0.66 (0.32 vs 0.58, q >= 29) |
| saturation, 1/2 tongue | p181: 1406 = 0.79x 1777 | q 5741: 1774 = 0.80x 2221 (1.03x square-window exclusion model); ratio 1.26 = (6/4)(kappa_hex/kappa_sq)^2 = 1.25 |
| saturation, 1/3 and 2/3 | 979 / 916 = 1.24 / 1.16x 790 | 1137, 1062, 1238, 1110 = 1.08-1.25x 987 |
| worst small prime | p7: 30 vs 96 | q 5: 5 vs 48 |
| n = 1 tongue primes | ~2x model (theta6 0.07-0.13) | e = 1 term exact (455/466); beat band 2.36x (749 vs 317); rest 1.56x |
| c_0 (model mean) | 181.756 | 172.238 (E = 3000; 172.32 as E -> inf) |
| c(0) = uncapped e = 1 term | R^2/(6 kappa^2) = 4335.8 (exact Voronoi 4320); 1.78x pool cap 2440 | R^2/(4 kappa^2) = 5400; 1.48x pool cap 3660 |
| plateau |c_m|, m <= 12 | 44.3-93.6 | 46.3-91.7 |
| sum|c_m| | 2147 (2146.65 on 262144 grid); negative mass 1.62% | 2715.3 (limit ~2715.35); negative mass 1.87%; ratio 1.265 = c(0) ratio 1.2455 to 1.6% |
| asymptotic decay | exactly m^-2; theta* 0.006713; A 4190 | exactly m^-2 (slope -2.012 on [2000, 32767]); theta* 0.0039596 (ratio 0.590, leading order 2/3); A 8448 (fit 8364 aliased); A ratio 2.02 |
| enriched m | 120, 108, 100, 105, 112, 126, 144 (7-smooth 2-4x for m <= 255) | same list; 7-smooth 1.6-3.2x for m <= 255; c_m = sum_{e|m} fhat_e(m/e) without exclusion |
| Hecke character | chi_m = (alpha/|alpha|)^{6m}; theta6 <-> conj chi_2 | chi_m = (alpha/|alpha|)^{4m}; theta4 <-> conj chi_2; only even characters in theta statistics (both) |
| CM newform | weight 6m+1, level 3, chi_-3: 3.7.b.a (m 1), 3.13.b.a (m 2); root number +1 | weight 4m+1, level 4, chi_-4: 4.5.b.a = eta(z)^4 eta(2z)^2 eta(4z)^4 (m 1), 4.9.b.a (m 2); root number +1; level test 1.6e-31 vs 1.8e-2 |
| central values | not recorded | L_mod(5/2) = 0.5200744676949; L_mod(9/2) = 1.684124588647 |
| zeros of L(s, chi_1) below 40 | 19; 6.5102065870, 10.6440251698, 12.4712982199, 15.6495561197, ...; LMFDB 3.5e-13; |S| <= 0.43; Backlund 19 | 21; 7.5351560760, 9.9484195813, 12.1028359084, 15.1945574261, 16.7627308402, ...; LMFDB 3.0e-13; |S| <= 0.65; Backlund N(40) = 21 |
| zeros of L(s, chi_2) below 40 | 21; 2.7726734289, 7.1520514838, 9.8228888768, 12.6040710777, ... | 22; 4.1175087867, 7.3991187729, 11.2484588720, 12.7843415414, ...; LMFDB 3.5e-13 |
| sanity Dirichlet L | L(s, chi_-3): 8.0397, 11.2492, ... (1e-13 vs mpmath) | L(s, chi_-4): 6.0209489047, 10.2437703042, ... (4e-13 vs mpmath) |
| explicit formula rms, sigma 0.2 (m 1 / m 2) | 1.6e-12 / 3.6e-12; sigma 0.1: 5.8e-4 | 6.8e-13 / 2.5e-12; sigma 0.1: 3.5e-4 |
| inert contribution to psi_1/sqrt x | +1.011 (154 inert) | +1.019 (155 inert) |
| variance explained, chi_1, k = 1/2/5/10/all | 26.7/37.1/51.9/62.2/70.7% (budget 25.5/35.1/50.3/61.2/70.3) | 18.4/29.4/46.4/58.9/69.7% (budget 19.0/30.0/46.0/57.9/69.2) |
| variance explained, chi_2 | 58.8/67.6/76.6/82.8/87.4% | 39.8/52.6/64.2/73.5/81.7% (budget 39.4/51.7/64.1/72.8/80.9) |
| periodogram hits (chi_1; chi_2) | 7/8 (chance 0.32), 8/8 (0.21); 7/8, 8/8, peak 2.77 | 7/8 (0.35), 7/8 (0.23); 6/8, 8/8, peak 4.12 |
| prime ideals <= 4e6 | 282,896 | 283,004 (141,868 prime-ideal powers) |
| D(s) at s = 1.2 / 1.5 / 2 | 67.348805 / 19.883070 / 4.790645; P_0 0.711431 / 0.249022 / 0.066431 | 85.348054 / 31.521060 / 9.080669; P_0 0.823648 / 0.327345 / 0.107628 |
| D truncation, rel, M = 50 / 200 / 1000 | -0.07/-0.12/-0.17; 1.2e-3/1.3e-3/2.7e-4; 0.8-2.2e-5; < 1e-3 from 318/330/335 | -0.27/-0.36/-0.42; 7.4e-3/7.2e-3/3.9e-3; 3.5e-5/3.8e-5/3.4e-5; < 1e-3 from 432/560/653 |
| cancellation beyond trivial bound | 70-300x | 29-36x (M 50), 122-285x (200), 2900-3800x (1000) |
| small-prime dominance | first primes 7, 13, 19 in the flat region (c 71, 60, 61); share of P_0 from q <= 100: 0.678/0.877/0.974 | q = 13 (1/4 tongue, c 358.7) carries 39/49/47% of D; q 5 + 13: 55-89%; share 0.721/0.906/0.984 |
| L(2, chi_2), L(2, chi_4), zeta_K(2) | 1.15793535, 1.19702547, 1.28519096 (1e-8) | 1.257666554, 1.373676561, 1.506703010 = zeta(2) G (1e-12 for m >= 1); ramified log(4/3) = 0.288 vs hex log(3/2) = 0.118 |
| D analytic status | abs. conv. Re s > 1; log branch point s = 1; not meromorphic; Re s = 0 expected natural boundary | identical |
| injectivity criterion | D^2 in {1, 3}: cuban 3t^2+3t+1 or a^2-a+1 (two families); Pluta et al. 2018 | D^2 = 1: A = B+1, q = 2k^2+2k+1 (one family); Nouvel-Remila 2004/5, Roussillon-Coeurjolly 2016, Jacob-Andres 1995 |
| injective density | 183/8988 = 2.04% <= 2e5 (29% below 1000) | 87/8977 = 0.97% <= 2e5 (12.5% below 1000); O(sqrt x/log x) both |
| collision bound; K vs area E | K <= D^2 - 1; corr 0.9945 | K <= D^2; corr 1.0000, slope 1.0000, rms 2.8 |
| next rungs | K = 2 on 3s^2+1 (D^2 4) and D^2 12 | K = 2 on k^2+1 (D^2 2); K = 2b^2 on B = b; K = s(s-1) on A-B = s (proved s <= 11, b <= 6) |
| max overlap (asymptotic sup K/q) | (2/sqrt3 - 1)^2 = 0.02393 at 30 deg; sup 0.02406 (q > 5000) | 3/2 - sqrt2 = 0.08579 at 45 deg (Pell family F2 from below; 31 primes exceed pointwise, max 0.1176 at q = 17) |
| exclusion-ladder constants | 3/pi = 0.955 (cuban, pi-ray), 3 sqrt3/pi = 1.654 (a^2-a+1, unit ray) | 2 sqrt2/pi = 0.900 (A = B+1, 45-deg ray), 4/pi = 1.273 (B = 1, unit ray); symmetric half-width 0.900 with both conjugates |
| injective primes = innermost rung | yes (cuban = equality case) | yes (A = B+1 = equality case) |
| Bateman-Horn on rungs | 293/330 vs 290/343; CR/BH 0.987-0.993 ({2,3} sieve, R = 1.0164) | 5505 vs 5498 (chi^2 2.1/20), 3986 vs 4011 (4.0/20); lam-only CR/BH 0.937 generic, 1.405 (3|k), 0.703 (5|k) (R = 1.078); CR3 repairs |
| Cramer-null reproduction of the mean bias | -55 vs -78 [-100, -57] (N 59); -7.6 vs -8.6 [-13.1, -4.5] (16892); -2.0 vs -2.7 (141448); outside band 0.001 | -85.4 vs -76.1 [-96.7, -55.8] (60); -11.8 vs -12.5 [-16.1, -8.9] p 0.80 (16000); -3.2 vs -3.7 (141502); outside band 0.002; c(0)/c_0 32 vs 24 |
| number variance ratio, L = 100 / 1000 / 1e4 | 0.851 / 0.617 / 0.287 | 0.830 / 0.571 / 0.222 (CR3 0.819 / 0.553 / 0.236; iid 0.769 / 0.437 / 0.164) |
| block variance ratio | 0.842 (B 100), 0.804 (200), 0.685 (1000); marginal 1.004 | 0.891 (100), 0.803 (200), 0.816 (300), 0.664 (1000), 0.656 (2000); marginal 1.017 [0.993, 1.049] |
| KS sqrt(N) D_N | 0.390 (p_iid 0.002); vs iid 0.91, lattice null 0.78 | 0.387 (p_iid 0.0017); CR 0.80 [0.51, 1.31], 1/300 as low; iid 0.835 |
| Weyl sums sqrt(N)|S_m|, m = 1..12 | 0.09 0.56 0.31 0.47 0.56 0.68 0.32 0.44 0.43 0.19 0.22 0.16; mean 0.37, sum sq 2.00 (p 1.4e-6); m = 1 0.09 vs null 5% 0.15 | 0.32 0.40 0.42 0.24 0.41 0.20 0.57 0.44 0.64 0.73 0.71 0.83; mean 0.49, sum sq 3.35 (p 2e-4); 0/300 CR replicas; m = 1 0.32 (p 0.17) |
| full Hecke ideal sums with inert/ramified, m = 1..12 | not measured in this form (hex_prime_waves includes ray ideals in the staircase) | mean |.| 0.22 vs null 0.71; sum sq 1.09 vs 9.6 |
| RW statistic, beta = 0.25 / 0.5 / 0.75 / 1 | 0.300 / 0.686 / 0.812 / 0.839 | 0.221 / 0.576 / 0.825 / 0.843 (CR 0.826 / 0.891 / 0.975 / 1.223; iid 0.901 / 0.987 / 0.998 / 1.000; conjecture 0.5 / 1 / 1 / 1) |
| RW in lambda: lambda = 0.3; plateau; (1 - r) log x | 0.396; 0.805-0.834; 2.14 | 0.465; 0.795-0.840; 2.05 / 2.10 / 2.07 (x = 4e6 / 4e5 / 1e5); (0.6 - r) log x = 2.05 |
| primes / dedup lattice null | 0.50 (lambda 0.3), 0.90 plateau | 0.61 (0.3), 0.79 (0.5), 0.87 plateau |
| Bernoulli level 1 - qbar_2 | 0.762 | 0.817 CR, 0.794 CR3, 0.774 CRp (not where the nulls sit) |
| lattice-null super-Poisson below 1/sqrt x | not noted | 1.41 at lambda = 1 (8.2% coincident multiples); fixed by dedup/primitive pool |
| dedicated Collatz-on-the-ring literature | none published; Alvarado et al. Eisenstein map (talks/slides) | Joseph 1998 (FQ 36, 309-316), Kucinski 2000 (preprint, 77 cycles), Alvarado et al. C_{2+i,u} = make_rule(lam, 2+i) (talks/slides, submitted) |

---

## 3. What came up

**Lattice-independent (universal), as far as two lattices can show it.**
- The Moller/Matthews-Watts first-moment law with the ideal per-prime bonus N(p)^{1/(N(p)-1)}: 1.0020 +- 0.0135
  on 76 Gaussian moduli vs 0.9998 +- 0.012 on 96 Eisenstein ones; only the residue-field sizes enter.
- The direction-rule architecture: exactly one Collatz-like unit rho per multiplier, exact lower tiers, a
  geometric tail with p = 1/N(ramified prime) at the top tier, and a transition between 1.0x and 1.6x the formula.
- A universal cycle through the units with length (#units) x (1 + forced divisions), 18 = 6 x 3 vs 16 = 4 x 4,
  with the same mechanism (s = mu + rho = ramified-prime-power x unit) and the same splittings under other s.
- Resonance = Voronoi rounding of a rotation by the prime's angle; conjugacy of the associates; intrinsic
  rotation number theta_{#units}; e = e_q ord(h); quotient periods as best-approximation denominators
  (35% vs 25%); class count a function of the Diophantine proximity of the folded angle, not of N(p).
- The zero-parameter tongue model with its saturation ceilings pi^2 R^2/(6 #units kappa^2 n^2), the same
  failure modes (smallest prime, n = 1 tongue at moderate eps, spurious multiples), the same Fourier structure
  (plateau to m ~ 12, exact m^-2 tail with one cosine from the e = 1 kink, the same enriched m list), and the
  same Dirichlet-series behaviour (absolute convergence for Re s > 1, log branch point, small-prime dominance).
- The Hecke dictionary: theta_{#units} = conj chi_2 Satake angle, only even characters, CM newforms of level
  |D_K| and weight (#units) m + 1 (6m+1 vs 4m+1), root number +1, explicit formula to 1e-12, variance budget
  matched to 1%.
- Prime-angle statistics: KS 0.39 on both; all twelve low Weyl sums below the Rayleigh mean on both; the mean
  bias reproduced by a lattice Cramer null on both (withdrawn as a prime effect twice); number variance 0.83-0.85
  / 0.57-0.62 / 0.22-0.29 at L = 100 / 1000 / 1e4 on both; RW curves equal to 1-2% for beta >= 0.7.
- The injectivity criterion is "p nearest to a half-symmetry ray" on both lattices, coinciding with the innermost
  rung of the exclusion ladder on both; injective density O(sqrt x/log x) on both.

**Lattice-specific.**
- Tier bookkeeping: {1, 2, >= 3} vs {0, 1, 2}; the direction must be read mod lam^3 because the units coincide in
  pairs mod 2; the ramified prime has the largest possible bonus 2 (= real Collatz's) vs 1.70.
- Threshold rule: hex has a genuine marginal rule at N = 16; the square lattice has NONE (16 = N(lam^4) is
  degenerate) and its nearest candidate N = 17 decides within 10^4 steps. N = 29 has no cycle at all (<= 6
  expansions provably), N = 37 does.
- Three Gaussian "3z+1" maps (Joseph / lam-refined / lam^3 direction rule) with thresholds 6.35 / 8 / 16 because
  2 = -i lam^2 is not prime; Joseph's map has three convergent invariant lines, hex family B one.
- Injectivity: one family (A = B+1) vs two; K <= D^2 vs D^2 - 1; closed rung formulas K = 2b^2, s(s-1) found on
  the square, none yet on the hex; the Pell family is the maximally non-injective one (3/2 - sqrt2 = 0.0858 vs
  hex's 0.0239).
- Fourier mass: everything scales by (6/4)(kappa_hex/kappa_sq)^2 = 5/4 (c(0), saturated counts, sum|c_m|), theta*
  by 2/3 at leading order, A by 2.0.
- Exclusion zone: symmetric half-width 0.900/sqrt q with second rung 1.273 on Z[i]; 0.955 and 1.654 on Z[w].
- Dirichlet series: the second split prime of Z[i] (13) lies in a tongue, so the low-M truncation is 3-10x worse;
  the ramified factor log(4/3) dominates log L(2, chi) on Z[i] (log(3/2) on Z[w]).
- Weyl sums: the single m = 1 value is 0.32 on Z[i] vs 0.09 on Z[w]; overall the hex is the more sub-random (the
  build's opposite claim was refuted).
- The RW statistic exists in the literature for Z[i] exactly (Rudnick-Waxman 2019; Chen et al. 2021; Huang-Liu-
  Rudnick; Devin 2026): on Z[i] the prime-angle results are instances, not analogues.

**Genuinely different on the square lattice (the honest list).** (i) No rule sits at the threshold. (ii) One
injective family, and the Pell family is the worst case. (iii) A dedicated literature exists for the dynamical
layer (Joseph/Kucinski/Alvarado et al.) and for the prime-angle layer (RW and successors), so every claim here
has a benchmark; on Z[w] both were analogies. (iv) N = 29: cycle-free to 6 expansions. Everything else is the
hex story with 4 in place of 6, 2 in place of 3, and 4 in place of 3 for the conductor.

---

## 4. Honest novelty   (skeptic-corrected; prior-art catalogue in `prior_art_audit.json`)

| claim | label | notes / corrections applied |
|---|---|---|
| critical-norm law on Gaussian ideal moduli | known-method-new-instance | Moller 1978 / Matthews-Watts 1984; Kionke 2017 Thm 3 (prod m_w < d^{\|L/dL\|}) is literally the repo formula on the scalar-modulus sub-family with rational mu (11.84467 / 53.13840 / 125.93369 for d = 3 / 7 / 11), but every measured point here uses Gaussian mu, so none is literally covered; division by a split Gaussian prime is outside Kionke's scalar-d class (no power of a split prime is a unit times a rational integer; lam^2 = 2i needs his unit-twisted outlook); his divergent cones (Thm 1-2) need an acute shift set and the Voronoi offsets are exactly antisymmetric (0 violations on 3, 7, 2+i, 3+2i) |
| direction rule mod lam^3 and its 16-cycle | not found in the literature, elementary — do not call it new | searched Joseph 1998, Kucinski 2000, Kionke 2017, Lesieutre 2007, Bruschi 2008, Lagarias' bibliographies; the 'universal cycle' mechanism is the hex one |
| "only dedicated Collatz-on-Z[i] papers are Joseph and Kucinski" | **refuted** | Alvarado, Torchinsky, Knutsen, Ceja Ayala (2017 REU; AMS Spring Central 2022; YMC 2022; Colima 2025 slides; submitted MJUM, not found published): C_{2+i,u}(z) = (2+i)z + u on (1+i)-odd z, z/(1+i) otherwise — identical to `make_rule(lam, 2+i)` (0 mismatches on \|a\|,\|b\| <= 80, conjugate to u = 1 by z -> -z); their "T-K-C proposition" is the four-associates conjugacy; their Eisenstein map divides by 1 - w with three affine classes, so "no dedicated hex work at all" is false at the level of talks. Their slide numbers reproduce (6.00% of \|a\|,\|b\| <= 100 reach a unit within 10^4 steps, slide ~5.6%; slowest -91-98i / -91-99i at 250-251 steps). Joseph's pages are 309-316 (Lagarias' 309-317 is off by one), title '... the 3x+1 Function to Z_2[i]' |
| Joseph's threshold placement (9 > 6.35; density-1 divergence off the invariant lines) | corollary of Moller, not stated in Joseph / Kucinski / Lagarias | say 'corollary' |
| Kucinski's 77 cycles | reproduction | verified 77/77; exhaustive sweep to \|a\|,\|b\| <= 1600 finds exactly 77 |
| rounding identity step = m round(mu z/m) | known (definitional) | nearest-point digitized rotation: Andres 1992/96, Jacob-Andres 1995; bijectivity Nouvel-Remila IWCIA 2004 (LNCS 3322, printed 2005 — a date slip in the build); Roussillon-Coeurjolly 2016 is a LIRIS research report (hal-01259826), not a journal paper; Vivaldi's floor-shear map (Bosio-Vivaldi 2000; Vivaldi 2006) is a DIFFERENT rounding in the same rational-cosine parameter regime: analogous, not instance — the hex README's 'resonance rule = Bosio-Vivaldi discretised rotation; periods = CF denominators is Vivaldi 2006' should be relabelled 'analogous' when next edited |
| conjugacy of associates, theta4 | known bookkeeping | RW: 'theta_p only defined modulo pi/2', u(p) = e^{4 i theta}; point-group equivariance of a Voronoi-rounded rotation |
| holonomy formula h = nearest unit to rho^{e_q} | not stated before; established empirically, heuristic derivation | NOT an 'immediate corollary' (kick bound forces 98.1% only); 0 violations in ~40k classes |
| tongue model (square version) | not found as a cycle-count model for digitized Pythagorean rotations | analogues: Vivaldi's multiplicity function, Lowenstein-Vivaldi 2010 islands; routine adaptation of the hex derivation; the erf^2 window form is new to this record only |
| Fourier structure, m^-2 kink law, Dirichlet series | known (textbook Fourier asymptotics; Serre 1968; RW eq. (3.1); Devin's infinitely-many-L-functions frame) | corrected numbers: A = 8448 asymptotic (not 8364 / 8417), slopes on the 262144 grid, c(0) is uncapped not 'saturated', ratio 5/4 exact with Voronoi second moments |
| injectivity criterion | known | Jacob-Andres 1995 (sufficiency), Nouvel-Remila 2004, Roussillon-Coeurjolly 2016 Thm 1; hex Pluta et al. 2018; our thin-strip 'if' is a different two-line proof; 'only if' numerical here, proved there; twin-triple convention checked from Pluta et al. DGCI 2016 / JMIV 2017 (the verbatim R-C p.5 wording could not be checked, HAL blocks automated download) |
| rung constants K = 2 (B = 1), 2b^2, s(s-1) | not found; low-stakes; proved for the listed cases only | Hannusch-Petho 2022 give density bounds for ROUND o rotation, not these constants |
| exclusion ladder with sharp constants | known-method-new-instance | RW Lemma 2.1(i) and (ii); Huang-Liu-Rudnick 'forbidden region' (0, 1/sqrt X); only the exact constants and equality families are added |
| Cramer lattice null and the mean-bias withdrawal | known-method-new-instance | Devin 2026 (Math. Z. 312; arXiv 2105.02492) offers the competing L-function-zero explanation for Gaussian-prime biases (D1: \|a\| vs \|2b\|; D2: a mod 4); the lattice-null explanation must be tested against her statistics before being asserted beyond this test function (open) |
| sub-Poisson number / block / sector variance | known: instance of Rudnick-Waxman Conj. 1.2 and Chen et al. 2021 | report as a check, not a finding; the 'GRH-scale' wording is wrong (GRH gives only O(sqrt x log x)) |
| lattice null super-Poisson below 1/sqrt x; primes vs density-matched lattice null in the RW statistic | new-in-this-form with a limited search (RW 2019, Chen et al., arXiv 1903.04005) | RW compare only with iid angles; the Bernoulli-level explanation of the saturation deficit is refuted by the null itself |
| Hecke identification, level 4, eta quotient, zeros, explicit formula | known | Hecke 1918/1920 (L-functions), Hecke 1926 / Schoeneberg 1939 (theta series), Jacquet-Langlands 1970; LMFDB tabulates the first 10 zeros; S_5(Gamma_1(4)) one-dimensional makes the eta identity a theorem; zeros 11-21 / 11-22 are ours, verified by Backlund counting |
| the hex-vs-square dictionary D = -3 -> -4 | known (Hecke / Shimura: Hecke characters of any imaginary quadratic field induce CM newforms of level \|D_K\| N(conductor)) | nothing qualitatively new appears |
| link between Collatz-type maps or digitized rotations and Hecke characters / L-functions | not found in the literature | only neighbours: Nouvel-Remila 2006 (hinge vs Pythagorean angles, no primes), Vivaldi 2006 (GRH for a number-field zeta in the p-adic shift statistics), arXiv 2601.04289 (integer Collatz near-conjugate to a circle rotation; no lattices, no L-functions; cited as Shakibaei Asli in the hex README and as Honarvar in `prior_art_audit.json` — author not re-checked here); Siegel 2021 (2111.07882) is WITHDRAWN and must not be cited; Siegel-O'Dwyer 2609.33018 is an unrefereed math.GM v1 ('Dimension Constraint' (p-1)^2 rho_H^d < 1, a sufficient contraction condition, not the sharp threshold) |

Literature access caveats: Nouvel-Remila IWCIA 2004, Harman-Lewis 2001 and Hecke 1920 itself were not read
in the original (statements taken from Pluta et al. 2018, Breuils-Coeurjolly-Lachaud 2025, RW, HLR); searches
were WebSearch/WebFetch only (no MathSciNet/zbMATH).

---

## 5. Classification of every arithmetic statement

**Instantiates** (a known theorem or construction of which our objects are an instance):
Moller / Matthews-Watts first-moment criterion (critical-norm law; Kionke Thm 3 on the scalar sub-family);
Joseph's map and Kucinski's cycle table (reproduction); Alvarado et al.'s C_{2+i,u} and associate proposition
(instantiated by make_rule(lam, 2+i)); nearest-point digitized rotation by a Pythagorean angle and its
bijectivity theorem (Jacob-Andres / Nouvel-Remila / Roussillon-Coeurjolly; hex Pluta et al.); point-group
equivariance of that rotation (conjugacy of associates); Vivaldi-type 'periods = CF denominators' phenomenology
(for the nearest-point rounding, as data); Hecke 1920 / Kubilius equidistribution of Gaussian prime angles;
Hecke Groessencharaktere and their CM newforms (4.5.b.a, 4.9.b.a; automorphic induction); Weil's explicit
formula and its variance budget; RW Lemma 2.1 (exclusion ladder) and RW / Chen et al. rigidity (number,
block and sector variance); Bateman-Horn on the rungs; Serre's equidistribution via L-functions (Dirichlet
series identity); classical Fourier asymptotics and aliasing (kink law); Fourier inversion (c(0) identity).

**Analogous** (same shape, different content): hex <-> square transfer of every item above (tiers, cycles,
tongue model, Fourier mass, dictionary D = -3 -> -4); Vivaldi's floor-shear discretised rotation (same angles,
different rounding); Joseph/Kucinski's map vs our rule family (same Matthews-Watts type, different modulus);
Kionke's framework for moduli containing a split prime (template, no theorem); Siegel-O'Dwyer's p-Hydra
contraction condition (sufficient, not sharp); the 'rational rotation composed with scaling gives abundant
low-period orbits' mechanism (suggestive); the RW conjecture itself (RMT heuristic) relative to our finite-x
curve; Collatz dynamics on Z relative to the drift heuristic on Z[i] (first-moment analogy; the rules do not
instantiate 3n+1: the convergent lam^3 rule restricts to 3n+-1 by n mod 4).

**Unrelated**: Kionke's divergent cones (shift sets here are centrally symmetric, never acute); the Riemann
Hypothesis (every zero was computed, not proved on the line; the explicit formula presupposes them; the sub-random
character sums are neither implied by GRH nor a test of it); the convergence of 3x+1 on Z (the real line is an
invariant slice of Joseph's map on which the map IS 3x+1, so its Z[i] fates say nothing new about Z; no other
rule here contains 3n+1); any link between Collatz-type maps or digitized rotations and Hecke characters or
L-functions (none found in the literature; none created here).

**Why none of it bears on RH or on 3x+1.** The Collatz-type rules enter the arithmetic only as the reason the
angle theta4 was studied and as a bounded test function c(theta4) averaged over primes; every arithmetic
statement is about the primes of Q(i) — their angles, their L-functions, their lattice geometry — and the one
dynamical property that looked arithmetic (injectivity) is a theorem of digital geometry with no primality in
it. The zeros of 4.5.b.a and 4.9.b.a lie on the critical line because we found them there (and LMFDB lists
them), not because anything was proved; the explicit formula we verified to 1e-12 presupposes those zeros; the
sub-random Hecke sums are the explicit formula with bounded zero sums (an RMT-type conjecture), which GRH neither
implies nor is tested by. On the dynamical side, the critical-norm law is a first-moment heuristic confirmed
numerically, Joseph's map restricted to Z is 3x+1 itself, and the convergent Gaussian rule is a different,
strongly contracting map. The honest sentence is the hex one with the field changed: the same number theory that
organises the primes of Q(i) (Hecke's characters and their automorphic induction, Rudnick-Waxman's lattice
geometry) organises the statistics of the square-lattice resonance rules over primes, and stops at the dynamics.

---

## 6. Files

| file(s) | item | what it does / produces |
|---|---|---|
| `gauss.py` | core | Gaussian arithmetic, units, lam, direction mod lam^3, small_rep (square Voronoi), Prime / Modulus / make_rule, make_direction_rule, sweep_cycles, quotient_data, rotation_theta, CF helpers, gauss_rep, split_primes, kappa_rms |
| `gauss_prime_angles.py`, `gauss_prime_angles_4000000.npz` | cache | 141,502 split primes <= 4e6, one representative A > B > 0, theta4; KS / Weyl / ladder pre-check |
| `quicklook.py`, `.log` | 0 | first look: family A at R = 16, resonance at R = 30 |
| `rules_critical.py`, `.log`, `.json`, `.png`, `rules_critical_{a,b,c,d}.log` | 1 | tiers and fates (a), critical-norm law on 76 moduli (b), Joseph / Kucinski (c), N = 16 and edge-of-chaos probes (d) |
| `resonance.py`, `.jsonl`, `.log` | 2 | 74-prime resonance sweep at R = 60: rounding identity, cycles, classes, holonomies |
| `resonance_analyse.py`, `.log`, `resonance_analysis.json`, `gauss_tongue_model.png`, `gauss_periods_cf.png`, `gauss_fourier.png`, `gauss_model_grid.npz` | 2 | conjugacy / holonomy checks, CF statistics, regressions, square tongue model, 4096-point model grid and Fourier coefficients |
| `resonance_followup.py`, `.log`, `.json` | 2 | n = 1 tongue decomposition, q >= 29 regressions, mirror pairs, spurious multiples |
| `saturation_probe.py`, `.log`, `.json` | 2 | 12 primes up to 19801 at 1/2, 1/3, 2/3, 1/4, 0, 1 |
| `fourier_tail.py`, `.log`, `.json`, `gauss_model_grid_262144.npz` | 2 | 262144-point grid, m^-2 law, kink amplitude, sum\|c_m\| |
| `injectivity.py`, `.log`, `.json` | 2 (side) | injective iff A = B+1 on 1125 primes <= 2e4 (NOTE: its K = q - #image = 2x the K below) |
| `dirichlet_square.py`, `.log`, `.json`, `.png`, `dirichlet_square_Pm.npz`, `dirichlet_square_prime_counts.npz`; `dirichlet_square_followup.py`, `.log`, `.json` | 2b | Fourier coefficients, character bookkeeping, D(s) identity and truncation, L(2, chi_{2m}) three ways, small-prime shares |
| `injectivity_square.py`, `.log`, `.json`, `.png`; `injectivity_square_proof.py`, `.log`, `.json` | 3 | collision counts K for 8977 primes <= 2e5, rectangle geometry, rung formulas, sympy proofs per residue class |
| `prime_angles_null.py`, `.log`, `.json`, `.png`, `prime_angles_null_ladder.png`, `.stdout`; `prime_angles_null_rw2.py`, `.log`, `.json`, `.png`; `prime_angles_null_modelcheck.py`, `.log`, `.json` | 4 | Cramer nulls CR / CR3 / CRp, KS and Weyl sums, exclusion ladder and Bateman-Horn, running mean, block / number variance, RW sector variance in beta and lambda, model-variant check |
| `hecke_L_square.py`, `hecke_L_square_m{1,2}.{json,log,png}`, `lmfdb_zeros_square.json` | 5 | coefficients, level / sign test, zeros of L(s, chi_1) and L(s, chi_2) below 40, LMFDB comparison, L(s, chi_-4) sanity |
| `explicit_formula_square.py`, `explicit_formula_square_m{1,2}.{json,log,png}`, `_periodogram.png`, `explicit_formula_square_m2_weyl.png` | 5 | explicit formula over 141,868 prime-ideal powers, variance budget, periodograms, W_1(theta4) prediction |
| `prior_art_audit.json` | 6 | literature catalogue with citations and the novelty table |
| `verify_rules-critical_{0,1}.*`, `verify_resonance-cycles_{0,1,2,3}.*`, `verify_injectivity-square_{0,1}.*`, `verify_prime-angles-null_{0,1}.*`, `verify_hecke-L-explicit_{0,1}.*`, `verify_prior-art-square_{0,1}.*` | skeptics | independent re-implementations whose corrections are applied above |

Hex counterparts: `scripts/eisenstein_rules/` (rules, resonance, tongue model, README) and `scripts/bounce/`
(`hex_prime_angles_4000000.npz`, `hex_prime_regularity2.*`, `hecke_L_zeros*`, `hecke_explicit_formula*`,
`langlands_loop/`).

---

## 7. Open threads

1. **Cycles at N = 29**: none with <= 6 expansions (proved by enumeration + a-priori bound); extend the closed-form
   enumeration to e = 7-10 with a sharper bound, and explain why N = 29 is cycle-free while N = 37 is not
   (unit-cycle law: a cycle through the units with e = ord(h) expansions exists iff h = s/lam^{v(s)} is a unit).
2. **Edge-of-chaos Diophantine structure at N = 17**: all cycles are 1, 2, 4 copies of an (e, k) = (10, 41)
   block; extend to N = 25, 37 and to the lam^3-modulus rule with other mu.
3. **Joseph's map residuals**: the -2 sd deficit in extra halvings (0.3248 vs 1/3) — test equidistribution of
   orbits mod 4 and 8 along the map; whether 'every orbit in Q2/Q4 diverges' follows from Kucinski's lemma; the
   lam-refined 3z+1 (crit 8 vs N = 9, drift +0.13) deserves the hex multi-prime cycle / Diophantine analysis.
4. **Tongue model**: (a) why saturated n >= 3 tongues are under-predicted 1.4-2.0x while n = 1, 2 are accurate
   (histogram K_3 against (rho^3 - h) z_0 on q = 3361); (b) a two-scale refinement for the beat band of the
   n = 1 tongue (circle-map renormalisation) to recover the proximity exponent 0.58-0.66 (model 0.32-0.35);
   (c) re-run the hex model with its rhombic window so the medians 1.27 (hex) and 0.95-1.07 (square) compare.
5. **Holonomy formula**: a counterexample needs |z_0| <~ 0.92 e with a non-nearest unit; test the hex analogue
   zeta6^{round(e theta6) + j e} and search small-norm cycles at larger R to decide theorem vs large-radius effect.
6. **Rungs**: prove K = 2b^2 (B = b) and K = s(s-1) (A - B = s) for all b, s with sharp thresholds; find the hex
   closed form (data so far: K = 2 on D^2 = 4 and 12); Bateman-Horn constant for 2k^2 + 2k + 1 to predict the
   87 at 2e5 (and the hex 183); composite primitive moduli N(p) = 2k^2 + 2k + 1 in the cycle sweeps to test
   whether injectivity, not primality, organises the cycle structure.
7. **RW lower-order terms**: implement Chen et al.'s smoothed psi_{K,X} with their test functions and constants
   (or extend their Ratios-Conjecture computation to the sharp count) to turn the 2.05-2.1/log x deficits into a
   quantitative test; decompose the lattice null's sector variance into the pool's own count variance plus the
   Bernoulli term to isolate primality from the Farey structure below 1/sqrt x; build hex CRp / CR-dedup nulls
   with 60 replicas to see whether the primes/null ratios (0.61 vs 0.50 at lambda = 0.3; 0.87 vs 0.90 plateau)
   are field-independent.
8. **Null hygiene on Z[i]**: use the {lam, 3} or {lam, 3, 5} sieve as the primary null (R 1.078 -> ~1.0); redo
   the hex G3 aligned-pair analysis on Z[i]; test the Cramer null against Devin 2026's D1 / D2 statistics;
   include inert and ramified ideals in the RW statistic at small lambda.
9. **Hecke side**: extend the zero computation to T ~ 100 to close the ~30% unexplained sharp-staircase variance
   and sharpen the W_1(theta4) prediction (-92.9 vs -113.5 at 4e6); feed the chi_{2m} zeros into the explicit
   formula for all twelve Weyl sums; check whether any Family A statistic over primes depends on arg p rather
   than 2 arg p (the first place an ODD Hecke character could enter); the non-CM sibling 2-2e2-4.3-c8-0-0 as a
   Sato-Tate control; the LMFDB label of the weight-17 form was not looked up; the printed count formula for
   L(s, chi_-4) omits the +1/2 shift of an odd character.
10. **Literature**: primary-source check of Hecke 1920 Part II for whether Q(i) is his headline example (not
    needed for any claim); obtain Nouvel-Remila 2004 and Harman-Lewis 2001 in the original; track the Alvarado et
    al. manuscript (submitted MJUM); relabel the hex README's Bosio-Vivaldi sentence to 'analogous'.
