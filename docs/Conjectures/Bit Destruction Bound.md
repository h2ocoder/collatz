# Bit Destruction Bound

**Status:** The positivity of $\beta$ is machine-checked in integer form: $2^{k-1} < 3^s < 2^k$ at the least $k$ with $3^s < 2^k$ (Lean: `lean/CollatzHopf/Collatz/Comma.lean`, `two_pow_ne_three_pow`, `two_pow_pred_kOf_lt`, `drop_ratio_window`). Lean does not state $\beta(s)$ as a real number. The "conditional convergence bound" below is **not proved**: its proof has two false steps (see the correction in that section). The "mixing theorem" is a measurement, not a theorem. What bit destruction does and does not give for the Collatz problem is worked out in [[Lean Attack on Collatz]].

> **Correction (2026-12-08, SCRUM-103).** Formalising this note in Lean found these errors: Roth's theorem was applied to a transcendental number; the bound $\beta(s) > c/s$ is not known and not expected; the convergence proof assumes a $B$-bit number only visits classes with $s \le B/\log_2 3$, which is false ($27$ has five bits and its dropping class has $s = 37$); and the table of slow sets had a wrong row ($s = 53$), which carried into the numerical table. They are fixed in place below.

## Core Identity

For any $\text{Dset}_k$ with [[Orbital Oddity]] $s$, define

$$\beta(s) = \lceil s \cdot \log_2 3 \rceil - s \cdot \log_2 3 = 1 - \{s \cdot \log_2 3\}$$

where $\{x\}$ is the fractional part of $x$. This is always strictly positive because $\log_2 3$ is irrational.

$\beta(s)$ is the number of bits lost by the *word*: $s$ odd steps and $k = \lceil s \log_2 3\rceil$ steps in all multiply by $3^s/2^k = 2^{-\beta(s)}$. An actual drop loses a little less, because of the $+1$s. The exact formula is $T^k(n) = (3^s n + \text{carry})/2^k$, so

$$\log_2 \frac{n}{T^k(n)} = \beta(s) - \log_2\!\left(1 + \frac{\text{carry}}{3^s n}\right).$$

For large $n$ the correction is small. For small $n$ it is not: $27 \to 23$ loses $0.23$ bits, where $\beta(37) = 0.36$.

## Slow Sets and Number Theory

The "slow" sets (small $\beta$) occur when $s \cdot \log_2 3$ is just below an integer. These are the record lows of $\beta$ (recomputed with exact integers):

| $s$ | $s \cdot \log_2 3$ | $\beta(s)$ | Set$_k$ |
|-----|---------------------|-------------|---------|
| 5   | 7.9248              | 0.0752      | 13      |
| 17  | 26.9444             | 0.0556      | 44      |
| 29  | 45.9639             | 0.0361      | 75      |
| 41  | 64.9835             | 0.0165      | 106     |
| 94  | 148.9865            | 0.0135      | 243     |
| 147 | 232.9895            | 0.0105      | 380     |
| 200 | 316.9925            | 0.0075      | 517     |
| 253 | 400.9955            | 0.0045      | 654     |
| 306 | 484.9985            | 0.0015      | 791     |

The record-slow sets sit at the continued-fraction convergents of $\log_2 3$ that lie **above** it ($8/5$, $65/41$, $485/306$, …) and at the intermediate fractions between them ($27/17$, $46/29$, $149/94$, $233/147$, $317/200$, $401/253$, …). A convergent from below does the opposite: $84/53$ gives $53 \log_2 3 = 84.0030$, so $\beta(53) = 0.997$, one of the fastest drops (corrected 2026-10-03, `scripts/bounce/log2_3_convergents.py`).

How small can $\beta(s)$ be? Roth's theorem does **not** apply here: it is about algebraic numbers, and $\log_2 3$ is transcendental (Gelfond–Schneider). The right tool is Baker's theory of linear forms in logarithms. Rhin (1987) proved $|k \log 2 - s \log 3| > k^{-13.3}$ for large $k$, which gives

$$\beta(s) > \frac{c}{s^{13.3}} \quad \text{for some constant } c > 0.$$

What is expected, and **not proved**, is $\beta(s) > c_\varepsilon / s^{1+\varepsilon}$ for every $\varepsilon > 0$: that is how almost every real number behaves. The bound $\beta(s) > c/s$ is stronger: it would bound the continued-fraction terms of $\log_2 3$ that govern approximation from above. For almost every number those terms are unbounded, and nothing suggests $\log_2 3$ is an exception (the term $55$ is already one of them; the earlier $23$ is on the side that approximates from below). So $c/s$ is not expected.

Under the abc inequality one gets the weaker $2^k - 3^s \ge (2^k/K_\varepsilon)^{1/(1+\varepsilon)}/6$ whenever $3^s < 2^k$; this implication is machine-checked in `lean/CollatzHopf/Collatz/Abc.lean` (`comma_gap_sharp_root`), with abc as a hypothesis.

## Conditional Convergence Bound

**Claim (not proved).** *If* every integer $> 1$ has a finite dropping time, then every orbit reaches 1 in at most $O(\log^2 n)$ drops.

**Why the argument given here does not work.** It ran: a number with $B$ bits only visits sets with $s \le B/\log_2 3$; each drop destroys $\beta(s) > c'/B$ bits; so $O(B^2)$ drops suffice. Three steps fail.

1. A $B$-bit number is not confined to small $s$. $27$ has five bits; it drops after 59 Terras steps, 37 of them odd.
2. A drop does not multiply by exactly $3^s/2^k$. The exact formula is $T^k(n) = (3^s n + \text{carry})/2^k$ (Lean: `orbit_formula`), and for small $n$ the carry matters: $27 \to 23$ is a ratio of $0.85$, not $2^{-\beta(37)} = 0.78$.
3. $\beta(s) > c'/B$ needs $\beta(s) > c/s$, which is not known (see above).

What is true, and machine-checked: every drop is a word drop, so $3^s < 2^k$ (`coef_lt_of_drop`); at a first word drop that comes at step $k \ge 2$ (which is every odd $n$), $k = \lceil s \log_2 3\rceil$ and the ratio $3^s/2^k$ lies strictly between $1/2$ and $1$ (`word_drop_time_eq_kOf`, `drop_ratio_window`); and above $3^k$ a word drop is an integer drop (`drop_of_coef_of_large`). If every integer has a finite dropping time then every orbit reaches 1 (`conjecture_iff_drops`), with no bound on the number of drops claimed.

## Mixing (a measurement, not a theorem)

**Observation.** After a drop through $\text{Dset}_k$ with oddity $s$, the destination's residue mod $2^B$ is determined by multiplication by $3^s \pmod{2^B}$, and $\text{ord}(3 \bmod 2^B) = 2^{B-2}$ for $B \geq 3$.

**Measured:** the mutual information between consecutive dropping set assignments is

$$I(\text{Set}_{\text{next}}; \text{Set}_{\text{current}}) \approx 0.03 \text{ bits} \quad (\sim 1.3\% \text{ of } H(\text{Set}))$$

Set transitions are 98.7% independent in the samples measured.

**What this cannot do.** Residue statistics of this kind are the same for the mirror map $3x - 1$, which is the Terras map on the negative integers (Lean: `Tm_eq_neg_T_neg`) and which has cycles. So no statement about residue mixing can decide the conjecture.

## Combined Picture

| Component | What it says | Gap remaining |
|-----------|---------------|---------------|
| $\beta(s) > 0$ always | $2^k \ne 3^s$: the word's multiplier is never 1 | Says nothing about the carry, which is the whole difficulty |
| Baker–Rhin: $\beta(s) > c/s^{13.3}$ | Slow sets cannot be too slow | Expected: $c_\varepsilon/s^{1+\varepsilon}$. Not proved |
| [[Logarithmic Escape Theorem]] | False as stated: $294583$ makes five consecutive Set$_8$ self-transitions (six drops in a row) where the bound allows $2.63$ | - |
| Mixing: $I \approx 0.03$ bits | Consecutive sets nearly independent, as measured | Holds equally for $3x - 1$ |
| Cumulative density $\to 1$ | "Almost all" $n$ have finite dropping time (Terras 1976, Everett 1977) | Density $\neq$ all |
| **Gap** | Every $n$ has finite dropping time | **Equivalent to the Collatz conjecture** (Lean: `conjecture_iff_drops`) |

## Numerical Verification

Minimum of $\beta(s)$ over the sets a $B$-step word can reach ($\lceil s \log_2 3\rceil \le B$), and the measured number of drops from a random $B$-bit integer down to 1 (recomputed 2026-12-08; 100 to 2000 samples per row):

| $B$ (bits) | Min $\beta$ | at $s$ | Avg drops (observed) |
|-----------|-------------|--------|---------------------|
| 64        | 0.0361      | 29     | 88                  |
| 128       | 0.0165      | 41     | 176                 |
| 256       | 0.0105      | 147    | 352                 |
| 1024      | 0.0015      | 306    | 1409                |

The observed average is about $1.375\,B$ drops. No worst-case bound on the number of drops is proved.

## Related

- [[Affine Orbit Structure]] — the affine formula underlying bit destruction
- [[Logarithmic Escape Theorem]] — false as stated; see its status line
- [[Odd Stopping Time Spectrum]] — $k = \lceil s \log_2 6 \rceil$, the formula behind $\beta(s)$
- [[Lean Attack on Collatz]] — what is machine-checked, and why bit destruction does not rule out cycles
