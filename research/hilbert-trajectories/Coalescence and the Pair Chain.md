---
tags: [locality, coalescence, markov-chain, affine]
status: verified-with-conjecture
created: 2026-11-30
---

# Coalescence and the Pair Chain (H5)

**Question.** What could locality mean for Collatz? Is there a sense in which nearby integers behave alike?

**Answer.** There are two localities and they are different in kind.

- **2-adic closeness gives a shared past.** If n and m agree in their low v bits, their orbits run in parallel for exactly v steps, at a fixed ratio, and then part. This is the causal cone (see [[Light Cones and the Null-Cone Paper]]).
- **Ordinary closeness gives a shared future.** The orbits of n and n+δ merge, at a step that does not depend on the size of n, for a definite share of all n: 48% within 60 steps for δ = 1. The share falls slowly with δ.

Between the two sits one exact object. **The relative position of two orbits is an affine map, y = 3^d x + c**, and it moves as a Markov chain driven by fair coins. Merging is the return of that chain to (0, 0).

Scripts: `scripts/h05_coalescence.py` (16 minutes), `scripts/h05b_pair_chain_tail.py`, `scripts/h05c_integer_check.py`. Numbers: `results/h05_coalescence.json`, `results/h05b_pair_chain_tail.json`, `results/h05b_pair_chain_tail_long.json`.

![[results/h05_coalescence.png]]

## 1. Structural coalescence — Proved here

Let n range over a residue class mod 2^i. Then T^i(n) = (3^s n + C)/2^i and T^i(n+δ) = (3^(s′)(n+δ) + C′)/2^i with constants depending only on the class. The two agree for the whole class iff s = s′ and they agree for one representative. Call this *structural* coalescence at step i. Merging at different step counts cannot be structural, because 3^a 2^b = 1 forces a = b = 0.

The classic example is 8k+4 and 8k+5, which both reach 3k+2 after three steps.

## 2. The pair chain — Proved here, Verified

Write x and y for the two iterates. At every step y = 3^d x + c for integers d ≥ 0 and c that are constant on the class (swap the names when d would go negative). The parity of x is a fresh fair bit (Terras), and the parity of y is that bit plus the parity of c. So:

| c | x | new state |
|---|---|---|
| even | even | (d, c/2) |
| even | odd | (d, (3c + 1 − 3^d)/2) |
| odd | even | (d + 1, (3c + 1)/2) |
| odd | odd | (d − 1, (c − 3^(d−1))/2), or (1, (1 − 3c)/2) with roles swapped when d = 0 |

The start is (0, δ). The state (0, 0) is absorbing: the orbits have merged.

**Check.** Absorption probabilities from the chain equal the brute-force densities over all residues mod 2²² exactly, digit for digit, for δ = 1, 2, 3, 5, 7, 12.

Read the state as magnitude and direction. **d is the difference in the number of triplings**, so the two orbits differ in size by the factor 3^d. It is a direction mismatch: while c is odd, d takes a fair ±1 step. **c is the offset.** While d = 0 and c is even the two orbits move in parallel and c is halved or multiplied by 3/2 along with them.

## 3. Exact densities for δ = 1 — Verified

Exhaustive over all 2³² residues. The number of residues mod 2^i whose pair first merges at exactly step i, for i = 1 … 32:

    0, 0, 1, 1, 2, 2, 3, 4, 6, 11, 19, 34, 60, 106, 190, 341, 623, 1148, 2124, 3963, 7451, 14072,
    26699, 50913, 97379, 186769, 359164, 692079, 1336125, 2583668, 5002992, 9701007

| steps j | 3 | 4 | 5 | 8 | 12 | 16 | 20 | 24 | 28 | 32 |
|---|---|---|---|---|---|---|---|---|---|---|
| share of n merged with n+1 | 1/8 | 3/16 | 1/4 | 0.3203 | 0.3604 | 0.3851 | 0.4021 | 0.4152 | 0.4262 | 0.4357 |

## 4. The tail — Verified by simulation; the limit is a Conjecture

The chain was run with exact integer states: 64,000 walks for 12,000 steps, and a second run of 32,000 walks for 100,000 steps. Both reproduce the exact values at steps 3 to 32 within sampling error.

| steps j | 32 | 120 | 500 | 1000 | 4000 | 12,000 | 20,000 | 40,000 | 70,000 | 100,000 |
|---|---|---|---|---|---|---|---|---|---|---|
| not yet merged | 0.561 | 0.465 | 0.336 | 0.271 | 0.160 | 0.098 | 0.079 | 0.057 | 0.043 | 0.036 |
| × √j | 3.2 | 5.1 | 7.5 | 8.6 | 10.1 | 10.7 | 11.1 | 11.4 | 11.4 | 11.3 |

(Columns to 12,000 are from the first run, the rest from the second, which gives 0.100 at 12,000.)

![[results/h05_survival.png]]

The local exponent steepens and then stops: 0.23 on 60–1000, 0.33 on 250–4000, 0.40 on 1000–12,000, **0.485 on 12,000–100,000**, and 0.51 between 40,000 and 100,000. From 20,000 steps on, the unmerged share times √j is flat at about 11.3. Among walks still unmerged at step 100,000 the median d is 260, so the two orbits differ in size by 3²⁶⁰.

**Reading.** d is a fair random walk reflected at 0, and merging needs it back at 0 with c = 0. The first-return law of such a walk has a j^(−1/2) tail, and that is what the simulation shows.

**Conjecture.** In the pair chain, n and n+1 merge with probability 1, and the unmerged share is asymptotic to C·j^(−1/2) with C ≈ 11.3. The simulation supports it over more than a decade of steps. It is not proved.

**What it would mean for integers.** An integer of B bits lasts about 4.82 B Terras steps, so the share of B-bit n with total stopping time different from that of n+1 should fall like B^(−1/2), about 5.1/√B once B is in the thousands: slowly to zero. That is an extrapolation from the chain to integers and is a conjecture too. Measured, 2,000,000 samples each:

| size of n | merged within 60 steps | equal total stopping time | chain at j = 4.82 B |
|---|---|---|---|
| 24 bits | 0.4805 | 0.5051 | 0.53 |
| 32 bits | 0.4817 | 0.5376 | 0.55 |
| 40 bits | 0.4809 | 0.5605 | 0.57 |

The first column does not move with size, as it should not. The second grows with size and follows the chain.

**The prediction tested on big integers — Verified.** Random integers of 64 to 2048 bits, Python big integers, each orbit run to 1 (`scripts/h05c_integer_check.py`):

| size of n (bits) | 64 | 128 | 256 | 512 | 1024 | 2048 |
|---|---|---|---|---|---|---|
| samples | 20,000 | 20,000 | 12,000 | 8,000 | 6,000 | 4,000 |
| total stopping time differs from that of n+1 | 0.393 | 0.329 | 0.256 | 0.192 | 0.156 | 0.103 |
| chain's unmerged share at 4.82 × bits steps | 0.379 | 0.315 | 0.252 | 0.196 | 0.148 | 0.109 |

Standard errors are 0.003 to 0.005. So 61% of 64-bit integers and 90% of 2048-bit integers have the same total stopping time as their successor, and the chain predicts each figure to within about 0.015.

![[results/h05c_integer_check.png]]

Pairs that do not merge early still meet near the end of their orbits, when the values are small: for 40-bit n the pairs not merged by step 60 first meet at a median step of 208, against a median total stopping time of 184 for all n.

## 5. Why a square-root law is what one should expect — algebra Proved here, conclusion Heuristic

Put ρ = c/3^d, so that y/3^d = x + ρ: the second orbit is the first one shifted by ρ and scaled by 3^d. The four rules become

    x even:  ρ → ρ/2 + [c odd] / (2·3^(d+1))
    x odd:   ρ → (3ρ − 1)/2 + [c even] / (2·3^d)

(with a change of sign, and a division by 3, when the two orbits swap names at d = 0). Checked exactly on 40,000 random states.

So, up to corrections of size 3^(−d), **the scaled offset ρ follows ρ → ρ/2 or (3ρ − 1)/2 according to a fair coin that does not depend on ρ.** That is the random affine recursion of the 3x−1 map, the mirror of the one in `Information Radius.md` §6 (SCRUM-65), where the same recursion with +1 carries the law of word horizons. It contracts on average, so ρ settles into a stationary law with the same 1/t Kesten–Goldie tail. Meanwhile d takes a fair ±1 step whenever c is odd.

The picture is then a recurrent random walk in d that carries an offset bounded in law. Each return of d to 0 presents an integer c = ρ with some fixed chance of being 0, and first returns of a fair walk have a j^(−1/2) tail. That is the measured law. Making this a proof needs two things I have not done: control of how often c is odd, and independence, in the limit, of ρ from the excursions of d.

**In the Schwarzschild dictionary's terms.** Write each orbit as T^j(n) = (3^s n + C)/2^j and let ζ = C/3^s, the word mass of `Word Horizons.md`. The two orbits coincide for a whole class at step j iff they have tripled equally often and

    ζ(word of n) − ζ(word of n + δ) = δ.

Two neighbours merge when the difference of their word masses equals their distance. Checked on 20,950 merges of (n, n+1) for n < 20,000 with no exception.

## 6. Locality profile — Verified

Share of n with n and n+δ merged within 26 steps (exact, all residues mod 2²⁶):

| δ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 15 | 16 | 17 | 31 | 32 | 33 | 64 | 256 | 1024 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| share | 0.421 | 0.306 | 0.198 | 0.230 | 0.211 | 0.162 | 0.141 | 0.174 | 0.105 | 0.132 | 0.108 | 0.073 | 0.097 | 0.081 | 0.069 | 0.031 | 0.011 |

Powers of two are local peaks: a difference of 2^v is carried in parallel for v steps and arrives as the odd number 3^o, so the pair then behaves like a pair at an odd distance.

Share of 40-bit n whose total stopping time equals that of n+δ:

| δ | 1 | 2 | 8 | 32 | 128 | 1024 | 2¹⁶ | 2²⁰ | 2³⁰ | unrelated pair |
|---|---|---|---|---|---|---|---|---|---|---|
| share | 0.560 | 0.481 | 0.390 | 0.340 | 0.301 | 0.255 | 0.185 | 0.145 | 0.062 | 0.0084 |

**A shared future reaches a long way.** Two 40-bit integers a million apart still have the same total stopping time 14.5% of the time, 17 times the rate for unrelated integers. The pruned chain gives the same slow decay: within 70 steps, 0.306, 0.250, 0.209, 0.172, 0.140, 0.112, 0.089, 0.067 for δ = 3, 9, 27, …, 6561, a factor of about 0.8 per factor of 3 in distance.

## The −1 test

The chain is a statement about residue classes, so it holds for negative n as well, and for 3x−1 with the sign of the +1 terms reversed. It says nothing about whether orbits reach 1. It says that *whatever* two neighbouring integers do, they tend to do it together.

## Prior art

Garner (1985) gave sufficient conditions, by parity vectors, for consecutive integers to have equal heights. Lagarias's survey notes that nearby numbers whose orbits coalesce share a total stopping time and that long runs become common. LaDue (2018, *Clusters of integers with equal total stopping times in the 3x+1 problem*) studies such runs, and a result attributed to Wiltrout and Landquist gives a family of residue classes with equal stopping times for n and n+1 (I saw it only in a search summary). I did not find the affine pair chain, the exact densities, or the j^(−1/2) tail in what I could search tonight. That search was brief, so treat novelty as unverified.

## Reproduce

```bash
.venv/bin/python research/hilbert-trajectories/scripts/h05_coalescence.py
.venv/bin/python research/hilbert-trajectories/scripts/h05b_pair_chain_tail.py
.venv/bin/python research/hilbert-trajectories/scripts/h05b_pair_chain_tail.py 100000 8000 long
.venv/bin/python research/hilbert-trajectories/scripts/h05c_integer_check.py
```

## Related

[[Magnitude and Direction]] · [[Light Cones and the Null-Cone Paper]] · [[The Hilbert Layouts]] · [[00 Index]]
