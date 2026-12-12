# Path to Proof: Collatz Conjecture

**Started:** 2026-04-02
**Status:** Active research

> **Correction (2026-12-08, SCRUM-103). Read this before anything below.** This roadmap overstates what is proved. The machine-checked status is in [[Lean Attack on Collatz]].
>
> - **"Front 1: No Cycles (COMPLETE)" is wrong. No-cycles is open.** What is proved (Lean, `no_small_cycle`): a nontrivial cycle has at least 2966 odd steps, at least 4701 Terras steps, and no element below $2^{20}$ (306, 485 and $2^{16}$ in the first version). That settles every cell with $S < 2966$, including $(5, 8)$ and $(41, 65)$; the meet-in-the-middle run reported for $(41, 65)$ agrees with it but is not itself machine-checked. The cell $(306, 485)$ is settled by the same theorem. The table's own argument for $(306, 485)$ and beyond compares the number of parity words with the size of the gap. That is an expected count, and an expected count below 1 does not prove the count is 0; the second-moment inequality quoted in the last row is not proved anywhere in this repository. A cycle's cell also need not be a convergent of $\log_2 3$, so "all other cells are easier" is a heuristic. The divisibility obstruction is *equivalent* to no-cycles (`noCycle_iff_divisibilityObstruction`), so it restates the problem.
> - **"Front 2 reduces to the One-Bit Mixing Lemma" is wrong, and "~60% complete" has no meaning.** The lemma is true and elementary: an odd $m_0 = 2^j t - 1$ with $t$ odd leaves the class $3 \bmod 4$ after exactly $j - 1$ Syracuse steps (Lean: `iterate_two_pow_mul_sub_one`). It does not give the conjecture. When $m_n \equiv 1 \pmod 4$ the next Syracuse value is below $m_n$, not below $m_0$, so nothing forces the orbit under its starting point. "The cascade of drops reaches 1" assumes every integer has a finite dropping time, which is the conjecture. No-divergence is open. It is equivalent to a statement about counts of odd steps (`bounded_iff_energyBounded`); nothing excludes a divergent orbit.
> - **The Logarithmic Escape Theorem is false as stated** ($294583$ makes five consecutive Set$_8$ self-transitions, six drops in a row; the bound allows 2.63).
> - **Roth's theorem does not apply to $\log_2 3$**, which is transcendental. $\beta(s) > c/s$ is not known and not expected; Baker–Rhin gives $c/s^{13.3}$, and the expected truth is $c_\varepsilon/s^{1+\varepsilon}$. Pillai's conjecture would not give $\beta(s) > c$ either: $\beta(s)$ comes arbitrarily close to 0.
> - **"Bit destruction $\beta(s) > 0$" does not show progress toward 1.** It says $2^k \ne 3^s$. A drop is $T^k(n) = (3^s n + \text{carry})/2^k$, and the carry is the whole difficulty.
> - **The spectral-gap and Cheeger figures** ($\lambda_2 \to 1/6$, $h_M \ge 0.44$) are statistics of residue classes. They are the same for $3x - 1$, which has cycles, so they cannot decide the conjecture.
> - Still true and now machine-checked: the affine orbit structure, the ascending-cell elimination (for every cell, not only convergents), and the gap-13 enumeration.

The Collatz conjecture reduces to two independent claims:
1. **No non-trivial cycles** — the only cycle is 4→2→1
2. **No divergent trajectories** — every orbit eventually drops below its start

---

## Proved Results (This Session, 2026-04-02)

> **Correction (2026-12-08).** Not everything under this heading is proved. The Logarithmic Escape Theorem below is false as stated, and the statuses in the convergent table further down are corrected in the note under that table. See the correction block at the top of this file.

### Affine Orbit Structure
- **Statement:** Within each residue subgroup of $\text{Dset}_k$, dest$(n) = (3^s/2^{k-s}) \cdot n + C$.
- **Method:** Induction on number of Collatz steps. Each even step consumes one bit; each odd step consumes none.
- **Consequence:** The contraction ratio $3^s/2^{k-s}$ is universal per Set$_k$. Orbits are piecewise-affine.
- **Doc:** [[Affine Orbit Structure]]

### Logarithmic Escape Theorem
- **Statement:** Consecutive self-transitions within any Set$_k$ are bounded by $\log_P(n)$ where $P = 2^{k-s}$.
- **Method:** Each self-step tightens the modular constraint by factor $P$; after $m$ steps need $n \equiv r \pmod{P^{m+1}}$.
- **Consequence:** Orbits are forced to change dropping sets frequently.
- **Doc:** [[Logarithmic Escape Theorem]]

### Bit Destruction Identity
- **Statement:** Each drop through Set$_k$ (oddity $s$) destroys $\beta(s) = 1 - \{s \cdot \log_2 3\}$ bits, always $> 0$.
- **Method:** Direct computation from the contraction ratio.
- **Consequence:** Every single drop makes progress toward 1 (no zero-progress drops exist).
- **Doc:** [[Bit Destruction Bound]]

### 3-Adic Mixing
- **Statement:** $\text{ord}(3 \bmod 2^B) = 2^{B-2}$. Post-drop destinations are equidistributed mod $2^B$.
- **Method:** Known number theory result; verified empirically (mutual information $I \approx 0.03$ bits, ~1.3% of $H$).
- **Consequence:** Set transitions are 98.7% independent. Orbits cannot systematically target slow sets.
- **Doc:** [[Bit Destruction Bound]]

### Ascending Convergent Elimination
- **Statement:** All convergents of $\log_2 3$ with $3^S > 2^E$ cannot produce positive cycles.
- **Method:** The affine constant $C > 0$ always, and $1 - 3^S/2^E < 0$ when ascending, so $n = C/(1-\text{ratio}) < 0$.
- **Consequence:** Half of all candidate cycle lengths eliminated for free.

### First Convergent Eliminated (Computational)
- **Statement:** No 13-step cycle exists (convergent $S=5, E=8$, gap $= 13$).
- **Method:** Enumerated all 91 valid parity words; computed $C \cdot 2^8 \bmod 13$ for each; none are $\equiv 0$.
- **Consequence:** The first non-trivial cycle candidate is ruled out.

### Trivial Cycle Identification (Computational, 2026-04-02)
- **Statement:** All $(S, E)$ pairs with $K \leq 30$ and gap $< 10{,}000$ were tested. Every parity word with $g \mid 2^E \cdot C$ produces $n \in \{1, 2, 4\}$ — the trivial cycle.
- **Method:** Exhaustive enumeration. The trivial cycle has period 3 with pattern $(1,0,0)$; it tiles $K$ only when $3 \mid K$ (i.e., $S = m, E = 2m$). For all other $(S, E)$, zero words produce valid cycles.
- **Consequence:** The divisibility obstruction conjecture is refined: the ordering constraint $q_0 < q_1 < \cdots < q_{S-1}$ blocks all non-trivial cancellations. Without ordering, the sum is zero with probability $1/g$ (random); with ordering, only the trivial pattern survives.

---

## The Two Fronts

### Front 1: No Cycles (NOT complete: see the correction at the top)

**The proof reduces to a single convergent.** Here is the complete elimination:

| Convergent $(S, E)$ | Gap $g$ | Method | Status |
|---------------------|---------|--------|--------|
| All ascending ($3^S > 2^E$) | negative | $C > 0 \Rightarrow n < 0$ | **Proved** |
| $(1, 2)$, $K = 3$ | $1$ | Produces trivial cycle only | **Proved** |
| $(5, 8)$, $K = 13$ | $13$ | 0/91 words, complete enumeration | **Proved** |
| $(41, 65)$, $K = 106$ | $\sim 4.2 \times 10^{17}$ | 0 in all $C(64,40) = 2.5 \times 10^{17}$ subsets (MITM, 87 min Rust) | **ELIMINATED** |
| $(306, 485)$, $K = 791$ | $2^{475}$ | $\text{words}/g \approx 2^{-20}$ | **Counting** (margin $> 10^6$) |
| All descending $(S \geq 306)$ | $> C(E{-}1, S{-}1)$ | $\log_2(\text{words}/g) \leq -20$ | **PROVED** (second moment / Parseval: $|N - W/g| \leq \sqrt{W/g} < 1 - W/g$) |

> **Correction (2026-12-08).** The last two rows are an expected count, not a proof: the second-moment inequality quoted there is not established. The rows for $(41, 65)$ and $(306, 485)$ are now theorems for a different reason (`no_small_cycle` in `lean/CollatzHopf/Collatz/`: no nontrivial cycle has fewer than 2966 odd steps). Cycles with 2966 or more odd steps are not excluded. See the correction block at the top of this file.

**Verified (2026-04-03):** The full convergent table shows ascending convergents at even indices (auto-eliminated: $C > 0$), descending at odd indices. Beyond $(41, 65)$, the next descending convergent is $(306, 485)$ with words/gap $\approx 2^{-20}$, and subsequent ones have ratios $2^{-1222}$, $2^{-6275}$, etc. The margin grows exponentially.

**Key asymptotic:** $\log_2 C(E{-}1, S{-}1) \approx 0.950 \cdot E$ while $\log_2 g \approx E$. Since $0.950 < 1$, the ratio words/gap $\to 0$ **exponentially** for all convergents beyond $(41, 65)$.

**Non-convergent $(S, E)$ pairs:** These have LARGER gaps than the convergent with the same $K$ (by definition of convergent = best rational approximation). Larger gap = fewer expected zeros. So convergents are the hardest case; all others are easier.

**The entire no-cycle proof reduces to one convergent: $(S = 41, E = 65)$.**

> **Status note (2026-09-29).** $(41, 65)$ was never open: maximising the cycle-equation numerator gives $n_0 \le 2^{E-S}(3^S - 2^S)/(2^E - 3^S) = 1.46 \cdot 10^9$ for this convergent, inside Barina's verified $2^{71}$ (J. Supercomputing 2025), so the MITM computation was unnecessary. The same crude bound with $2^{71}$ excludes every $S \le 115$; the slack inequality in `research/investigate-ternary-llms/Why 3x+1 is Special.md` §2 pushes any cycle to $S \ge 7.2\cdot10^{10}$ (Hercher–Puchert). The rows below marked "Counting" and "PROVED (second moment)" remain expected-count arguments, per the 2026-09 audit — the no-cycles front is **not** closed. See `docs/Explorations/Hopf Fibration.md` for the cycle equation in Paper 2's line/pencil language.

**What the DP revealed (2026-04-02):**
- $g = 19 \times 29 \times 17021 \times 44835377399$ (four prime factors)
- Exact DP mod $19 \times 29 \times 17021 = 9378571$: the distribution of $T$ is **perfectly uniform**. Zeros occur at exactly rate $1/m$ for every modulus tested.
- This is NOT like gap=13 (structural avoidance). It's a **counting** argument: $C(64, 40) / g = 0.596 < 1$.
- The expected zeros mod $g$ = 0.596. Likely 0 actual zeros, but uniformity means no structural proof exists — the obstruction is probabilistic.

**Approaches to close this last gap:**
1. **Rigorous equidistribution bound**: If we can show $|\#\{T \equiv 0\} - \text{words}/g| < 0.404$, then $\#\{T \equiv 0\} < 1$, hence exactly 0. Weil-type bounds on structured exponential sums could give $O(\sqrt{\text{words}})$ error, which is $\sim 5 \times 10^8$ — too large relative to the expected value of $0.596 \times g \approx 2.5 \times 10^{17}$. Need tighter bounds.
2. **Exhaustive computation mod $g$**: DP mod $g$ directly requires $4.2 \times 10^{17}$ states — infeasible in RAM. A meet-in-the-middle approach splitting the 40 gaps into two halves of 20 might work: each half has $C(32, 20) \approx 2.3 \times 10^8$ subsets, storable in memory. Compute partial sums mod $g$ for each half, then check for complementary pairs summing to 0. This is the most promising computational approach.
3. **Asymptotic argument**: Prove that for ALL convergents $(S, E)$ with $S \geq S_0$, $C(E-1, S-1) < g$. Combined with verified uniformity, this gives expected zeros $< 1$ for all large convergents. A Chernoff-type bound on the actual count (using the DP-verified uniformity as evidence) could close the gap.
4. **Skip (41, 65) entirely**: If we can prove $C(E-1, S-1) < g$ holds for all convergents with $S \geq 42$ (where the counting argument is even stronger), then only $(41, 65)$ remains — and it could be settled by the meet-in-the-middle computation.

### Front 2: No Divergence (open; the earlier "~60% complete" is withdrawn, see the correction at the top)

**What we have:**
- $\beta(s) > 0$ always (every drop destroys bits)
- Roth: $\beta(s) > c/s$ (bits destroyed bounded away from 0 for reachable sets)
- Mixing: set transitions are nearly independent ($I \approx 0.03$ bits)
- Log Escape: can't camp in slow sets
- "Almost all" $n$ converge (Terras-type, follows from density + mixing)
- **NEW (2026-04-03): 3-adic lock** — within each subgroup of Set$_k$, dest$(n) \equiv r_3 \pmod{3^s}$ (single residue). Proved: the $3^s j$ term vanishes. 141/141 subgroups verified, 0 exceptions.
- **NEW: Conservation law** — $s \cdot \log_2 6 = T - \log_2 n + \varepsilon$ where $\varepsilon \in [-0.33, 0]$. The base-6 lattice from Paper 3 is the exact balance between 3-growth and 2-destruction.
- **NEW: Destinations never $\equiv 0 \pmod{3}$** — since $3x+1 \equiv 1 \pmod{3}$ always. The effective 3-adic state space is $\{1, 2\} \bmod 3$.
- **NEW: 50% coset crossing** — each drop switches between the two cosets of $\langle 3 \rangle$ in $(Z/2^B Z)^*$ with probability $\approx 50\%$. Full 2-adic mixing.
- **NEW: Lattice has no absorbing subsets** — verified on $(2^{12}, 3^6)$ lattice (1.5M points). Every lattice point reaches trivial.
- **NEW: Spectral gap → 5/6** — the transition Markov chain on $Z/MZ$ has $\lambda_2 \to 1/6$, giving spectral gap $\to 5/6$. Mixing time $= O(\log M)$ at all scales. $E[\beta] \approx 0.45$ bits/drop.

**The gap reduces to a single theorem:**
- **Theorem needed**: The Cheeger constant $h_M \geq c > 0$ for some universal constant $c$, uniformly in $M$.
- **Empirical**: $h_M \geq 0.44$ for all $M$ tested (up to $2^8$), and $h_M$ is INCREASING with $M$.
- **Proof sketch**: (a) $\pi(\{r \equiv 1 \bmod 4\}) \approx 1/2$ (50% of mass flows through Set$_3$). (b) Set$_3$ destinations spread across 4-32 residues per starting class. (c) Coset crossing at 50% prevents any partition from trapping flow. Formalizing (c) requires showing the algebraic structure of $\text{ord}(3 \bmod 2^B) = 2^{B-2}$ forces destination spread across any cut.
- If proved: combined with $\beta(s) > 0$ and $E[\beta] = 0.45$, gives every $n$ converges in $O(\log^2 n)$ drops.

**Possible approaches:**
1. **Prove spectral gap $\geq 5/6$ for all $M$**: The empirical convergence $\lambda_2 \to 1/6$ follows from: $\text{ord}(3 \bmod 2^B) = 2^{B-2}$ (proved), 50% coset crossing (verified), 3-adic 2-state chain on $\{1,2\} \bmod 3$ (proved). A formal proof that $\lambda_2 \leq 1/6 + \varepsilon(M)$ with $\varepsilon \to 0$ would close the gap.
2. **Lyapunov function**: find a function $L(n)$ that provably decreases at each drop. The bit-length weighted by the spectral structure is a candidate. With $E[\beta] = 0.45$ and mixing time $O(\log M)$, the expected decrease is $\sim 0.45$ bits per drop.
3. **Base-6 lattice covering**: the combined modulus $2^{k-2s} \cdot 6^s$ with the 3-adic lock gives explicit lattice dynamics. The spectral gap proves no absorbing subset can exist at any finite scale. Need: promote to $M \to \infty$.
4. **Pillai conjecture** (if proved): $|2^m - 3^n| \to \infty$ would give $\beta(s) > c$ (constant), upgrading convergence to $O(\log n)$ drops and potentially closing the gap via a direct counting argument.

---

## Connections to Known Mathematics

| Our result | Classical connection |
|-----------|---------------------|
| Bit destruction $\beta(s) = 1 - \{s \log_2 3\}$ | Equidistribution of $s \log_2 3 \bmod 1$ (Weyl) |
| Roth bound $\beta > c/s$ | Irrationality measure of $\log_2 3$ (Roth's theorem) |
| Cycle gap $= 2^E - 3^S$ | S-unit equation, Pillai's conjecture |
| Divisibility obstruction on $C$ | New (from Collatz affine structure) |
| Mixing via $\text{ord}(3 \bmod 2^B) = 2^{B-2}$ | Lifting-the-exponent / 2-adic analysis |
| rad$(2^a \cdot 3^b) = 6$ is minimal | abc conjecture (maximally constraining case) |
| "Almost all" converge | Terras (1976), follows from our density argument |
| 3-adic lock: dest $\equiv r_3 \pmod{3^s}$ | Consequence of affine orbit structure + coprimality |
| Spectral gap $\to 5/6$, $\lambda_2 \to 1/6$ | Markov chain mixing theory; $1/6$ from $\text{rad} = 6$ |
| 50% coset crossing in $(Z/2^B Z)^*$ | $-1 \notin \langle 3 \rangle$ for $B \geq 3$ (quadratic residue structure) |
| Dest $\not\equiv 0 \pmod{3}$ always | $3x+1 \equiv 1 \pmod{3}$; orbits escape $3\mathbb{Z}$ permanently |

---

## The Single Remaining Question (updated 2026-04-04)

**Front 1 is not complete** (see the correction at the top). Whether non-trivial Collatz cycles exist is open.

> **Correction (2026-12-08).** The rest of this section is kept for the record and is wrong. The One-Bit Mixing Lemma below is true and elementary, and it does not imply the conjecture: see the second bullet of the correction at the top.

**Front 2 reduces to the One-Bit Mixing Lemma:**

> For the Syracuse orbit $m_0, m_1, m_2, \ldots$ of any odd $m_0 > 1$, prove that $m_n \equiv 3 \pmod{4}$ cannot hold for all $n$.

Equivalently: a single bit of a quasi-periodic orbit on the base-6 circle cannot be permanently 1.

**Why this suffices:** If the orbit ever has $m_n \equiv 1 \pmod{4}$, it enters Set$_3$ and drops. The cascade of drops is strictly decreasing (proved) with $\beta > 0$ at each step (proved). No cycle can trap it (Front 1). So the cascade reaches 1.

**Update (2026-07-28): the countdown hierarchy is one algebraic family.** For $d = v_2(3m+1)$, the form $F_d(m) = (2^d-3)m - 1$ satisfies exactly $F_d(m_2) = 3F_d(m)/2^d$ — each depth-$d$ Syracuse step trades $d$ bits of $v_2(F_d)$ for one trit of $v_3(F_d)$. One-Bit and Two-Bit are the $d=1,2$ rows; the depth-3 invariant is $v_2(5m-1)$. The backward avoider tree is generated by three affine maps gated by mod 3 (dying at $0 \bmod 3$), with chain lengths equal to $v_3(m \mp 1)$. The forcing statement is reduced to the minimal-avoider bound $A(n) \ge c(4/3)^n$ (computed exactly to $n=43$; growth $\approx (4/3)^{3n/2}$), and the hard kernel is isolated: weak drops refill $v_2(5m-1)$ via a recursive $3x+1$ valuation. See [[Three-Bit Countdown]].

**Approaches to the One-Bit Lemma:**

1. **Denjoy-Koksma for perturbed rotation.** The Collatz orbit is a rotation by $\log_6 3$ + bounded error (Shakibaei Asli, 2026). The Denjoy-Koksma inequality bounds Birkhoff sums at convergent-denominator times. If the cumulative error can be bounded below 0.5 (current bound: $\leq 0.497$ empirically), the DK inequality forces visits to Set$_3$.

2. **Coboundary argument.** If the cumulative error is bounded, the error function $\varepsilon$ is a coboundary by the Gottschalk-Hedlund theorem. This means the Birkhoff sums of $\varepsilon$ are controlled, giving equidistribution-like bounds on orbit visits.

3. **Uniform Cheeger bound.** Prove $h_M \geq c > 0$ for all $M$, using: $\text{ord}(3 \bmod 2^B) = 2^{B-2}$ (proved), 50% coset crossing (verified), Set$_3$ equidistribution on the circle (proved). Empirically $h_M \geq 0.44$ and increasing.

4. **Direct algebraic argument.** The $+1$ in $3n+1$ forces carry propagation in binary, which flips the bit determining Set$_3$ membership. Prove this bit-flip occurs within bounded time using the structure of multiplication by 3 modulo powers of 2.

**Full proof document:** [[Proof Attempt - Denjoy Bridge]]

## Prior Open Questions (earlier answers, not proofs)

> **Correction (2026-12-08).** "Resolved" was too strong. Item 1 is now covered by a machine-checked theorem (`no_small_cycle`). Items 2 to 4 are reframings, not proofs: neither front is closed, and the base-6 rotation picture has not been shown to imply either one.

1. ~~Close the (41, 65) convergent~~ → **DONE** (MITM, 2026-04-02)
2. ~~Prove spectral gap for all M~~ → **Subsumed** by One-Bit Mixing Lemma
3. ~~Can the two fronts be unified?~~ → **YES**: both reduce to the base-6 rotation structure. Front 1 = no rational rotation numbers. Front 2 = irrational rotation is mixing.
4. ~~Does the spectral gap have a closed-form proof?~~ → **Reframed**: $\lambda_2 \to 1/6$ from $\text{rad} = 6$; the spectral gap is the finite-level manifestation of the irrational rotation's unique ergodicity.

---

## Audit (2026-09-10)

See [[2026-09-10-proof-direction-assessment]] (`docs/plans/2026-09-10-proof-direction-assessment.md`). Headlines:

- **Front 1 is not complete.** The "second moment / Parseval" step for $S \ge 306$ is the random-model standard deviation, not a theorem; non-convergent $(S,E)$ are unhandled. Rigorous frontier: Hercher 2023 ($m \le 91$) + Barina $2^{71}$.
- **The One-Bit Lemma does not suffice** (a drop is relative to the current value, not the start). The honest reduction is the Summary doc's: bounce termination $\equiv$ Collatz.
- **Sector Monotonicity is a tautology or false** ($n = 27$ violates at $s = 12$ under the cumulative reading). The Adelic Bridge's dimension-0 step is invalid.
- **Recommended direction:** Krasikov–Lagarias difference inequalities in the dropping-set $(k, s, C)$ basis, targeting a density exponent $> 0.84$. See the assessment for milestones.
- **Prime factorization question closed:** [[Prime Factorization and Dropping Rate]].
