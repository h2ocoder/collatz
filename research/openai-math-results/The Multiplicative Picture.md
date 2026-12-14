---
tags: [research, openai-math, multiplicative, characters, roots-of-unity, jacobi-sums]
status: verified
created: 2026-12-12
---

# The multiplicative picture

Part of [[00 Index|OpenAI's maths results against this repo]].

**The prompt, and a correction.** The owner asked to reframe the work "in terms of the pleccative numbers", adding that it "becomes really interesting when we think about the roots of unity work we did". The word was dictated and this note misread it as *multiplicative*. The owner has since said what was meant: a third sign of number beside + and −. That question is answered in [[Pleccative Numbers]]. This note is kept for what it does contain, the description of a Collatz step in the basis of characters, which the pleccative note uses in its §5.

**The one-line answer.** Describe a number by what it is under multiplication: its primes, and its characters, which are roots of unity. Then three of the four things a Collatz step does are trivial. Halving, tripling and halving again only turn fixed dials. The fourth, adding 1, spreads every character over all the others with equal weight: modulo a prime p, each of its off-diagonal entries in the character description has the same size, 1/√p (inside a Collatz step, 1/(2√p)). That even spread is where the difficulty sits, stated exactly.

## Two ways to describe a number

**By position.** Where n sits on the number line, or on a clock with m hours (n mod m). Adding is easy: move along. Multiplying jumps around.

**By multiplication.** Which primes make it up. Modulo a prime p every non-zero residue is a power of one generator g, n ≡ g^a, and the exponent a is an angle on a dial with p − 1 positions. Multiplying two numbers adds their angles. A **character** χ reads that angle as a root of unity: χ(n) = e^(2πi·j·a/(p−1)). So χ(m·n) = χ(m)·χ(n), and multiplying by a fixed number turns every character by a fixed amount.

On a guitar: you can describe a note by where the finger is (position), or by which harmonics sound (the overtone content). Going up an octave or a fifth relabels the harmonics in a simple way. Sliding the hand one fret changes every harmonic at once. A pluck at one exact point excites all harmonics equally; a pure harmonic is spread along the whole string. Position and harmonics are two complete descriptions, and something sharp in one is flat in the other.

The Spec Z vault already uses the multiplicative description at the prime 2: in "Two Circles and a Gear" (S12, §6) an odd number is n = ±5^λ, the 2-adic angle λ adds under multiplication, and the Dirichlet characters modulo 2^j are that angle wound c times round the unit circle. "Roads and Houses" (S10) and "Two Factorisations" (S13) use the same angle as a dial. This note does the same at the odd primes and asks what a Collatz step does there.

## What each part of a step does

| Operation | To the primes of n | To a character χ mod p | To λ (parity of the number of prime factors) |
|---|---|---|---|
| ÷ 2 | removes one 2 | multiplies by the fixed root of unity χ(2)⁻¹ | flips |
| × 3 | adds one 3 | multiplies by the fixed root of unity χ(3) | flips |
| + 1 | no rule is known; abc says n and n + 1 cannot both be built from few repeated primes | an even spread: every character is spread over all the others with equal weight | uncorrelated on average, by Chowla's conjecture (two points: claimed proved by OpenAI) |

The first two rows are exact and elementary. The third row is the whole problem, and each of its three cells is a theorem or a claimed theorem:

- **Primes.** [[The abc Paper]]: `odd_step_abc`, conditional on abc.
- **Characters.** The next section. Classical: it is a Jacobi sum (a sum of products of two characters, Σ_x χ(x)·ψ(1 − x), studied by Jacobi in the 1830s).
- **λ.** [[Liouville Across a Step]]: conditional on OpenAI's two-point Chowla statement.

## The exact matrix

Take a prime p ≥ 5. Averaged over the parity of n, one Terras step acts on functions of n mod p by

> (K f)(x) = ½·f(x/2) + ½·f((3x + 1)/2).

For n running over a full period (a multiple of 2p consecutive integers) this is exact: the average of χ(T n)·conj χ(n) over those n equals the matrix entry ⟨Kχ, χ⟩, where ⟨f, g⟩ = (1/p)·Σ_x f(x)·conj g(x).

Extend each character χ of (Z/p)^× to all of Z/p by χ(0) = 0. What follows is the table of inner products ⟨Kχ, ψ⟩ between **non-trivial** characters. Two cautions. The p − 2 non-trivial characters do not span all functions on Z/p (the trivial character and the point 0 are missing), and K does not keep their span, since (Kχ)(0) = ½·χ(2)⁻¹ is not zero. So this table is K seen through the non-trivial characters, not all of K. And in this normalization ⟨χ, χ⟩ = (p − 1)/p, not 1. The entries that pair a character with the trivial one have size 1/(2p) and are left out.

**Without the + 1.** For the map x → x/2 or 3x/2 every character is an eigenvector:

> K₀ χ = ½·χ(2)⁻¹·(1 + χ(3))·χ.

The matrix is diagonal. Each character keeps to itself. Multiplicatively, "3x" is trivial.

**With the + 1.**

> diagonal entries: ⟨Kχ, χ⟩ = ½·χ(2)⁻¹·( 1 − (1 + χ(3))/p ),
>
> off-diagonal entries (ψ ≠ χ, both non-trivial): \|⟨Kχ, ψ⟩\| = 1 / (2√p), all of them.

The halving survives on the diagonal as the fixed turn ½·χ(2)⁻¹. The odd branch contributes almost nothing to the diagonal (a term of size 1/p) and is spread over every other character with exactly equal weight.

**Why.** K χ(x) = ½·χ(2)⁻¹·[χ(x) + χ(3x + 1)]. The inner product of χ(3x + 1) with ψ(x) is a sum Σ_x χ(3x + 1)·conj ψ(x). For ψ = χ, substitute u = 3 + 1/x: the sum runs over all values of χ except χ(3), and the values of a non-trivial character sum to zero, so it equals −χ(3). For ψ ≠ χ it is a Jacobi sum up to a root of unity, and a Jacobi sum of two non-trivial characters with non-trivial product has absolute value exactly √p (Gauss, Jacobi; in Mathlib as `jacobiSum`).

**Labels.** The ingredients are **Known** (Jacobi sums; the affine group acting on functions on Z/p). The assembly for the Collatz step is **Proved here** by the argument above and **Verified** numerically to 10⁻⁹: `scripts/multiplicative_basis.py`, `tests/test_openai_math_multiplicative.py` (primes 5, 7, 11, 13, 17, 101 in the tests; all 166 primes from 5 to 1000, and 1999 and 2999, in `results/multiplicative_basis.json`; the same formulas with 5 in place of 3 are tested for the cousin 5x + 1). It is not formalized in Lean.

**What it means.** Adding 1 is simple by position (everything moves one place) and evenly scrambled by multiplication (every character becomes a near-equal mixture of all characters). Multiplying by 2 or 3 is the reverse. A Collatz step alternates between operations that are each trivial in one description and evenly spread in the other. Neither description makes the whole step simple. This is the precise form of the sentence "addition and multiplication do not talk to each other" for this map.

## Place by place

How much multiplicative information about n survives one odd step, prime by prime:

| Place | What survives an odd step | Source |
|---|---|---|
| 2 | Everything, moved one level down: T(n) mod 2^j is a function of n mod 2^(j+1). The 2-adic angle is the address of the orbit. | Terras 1976; S10, S12 of the Spec Z vault |
| 3 | Nothing modulo 3: (3n + 1)/2 ≡ 2 mod 3 for every odd n. The information is moved one level up, not destroyed: n mod 3^j can be read off T(n) mod 3^(j+1). | S1, S2 of the Spec Z vault; the second sentence is elementary |
| a prime p ≥ 5 | A character keeps a share of size 1/p of itself; the rest is spread evenly over the other characters. | This note |
| all primes at once, as λ sees them | No correlation, in the limit. | Conditional on OpenAI family 007 (Claimed), or on Tao 2016 (Known) for the logarithmic average; [[Liouville Across a Step]] |
| any bounded multiplicative function that stays uniformly far from every twisted character | No correlation, in the limit. | `elliott_class_of_affineCorrectedElliott`, conditional on Claimed (OpenAI). Our Lean proves the "far from every character" hypothesis for no function, λ and μ included. |

The last row is why characters are the natural objects here. Elliott's conjecture, in the form OpenAI's family 007 states it (**Claimed (OpenAI)**), says that a bounded multiplicative function either imitates a Dirichlet character twisted by n^(it), or loses its correlation across two independent linear forms. A twist n^(it) is a slow rotation, not a root of unity, so "root-of-unity type" is a simplification. Read on a Collatz class (`elliott_class_of_affineCorrectedElliott`, **Proved here, conditional** on that claim): a bounded multiplicative function that keeps a correlation across an odd step has to imitate a twisted character. The table says what a character itself keeps: everything at 2 (one level down), nothing modulo 3 (one level up), a share 1/p at each larger prime.

This is consistent with what the tree vault measured (`research/collatz-tree-and-orbit-properties/`: the factorisation of n carries no information about its orbit). It does not prove that finding: a two-point correlation of λ is one statistic among many.

## The spectrum: does a step act like two random shuffles?

One step, averaged over parity, is K = (P₁ + P₂)/2. Here P₁ is the halving x → x/2 and P₂ is the odd branch x → (3x + 1)/2. Each is a rearrangement of the p residues. The even spread of the last section suggests a guess: the two rearrangements behave like two shuffles drawn at random.

For that guess there is an exact prediction, the Haagerup–Larsen law of free probability. Leave out the eigenvalue 1 of the constant function. The remaining eigenvalues of K fill a disc of radius 1/√2 ≈ 0.7071, and the fraction of them within distance t of the centre is t²/(1 − t²). For two independent random rotations this is a theorem (Basak and Dembo 2013; found by a search, not read here). For two random shuffles it is, as far as we found, a conjecture, and the control below measures it instead.

This was a hypothesis to test, not a claim. There was a reason to doubt it before measuring: P₁ and P₂ are not random. Both are maps of the form x → a·x + b, and those form a small, rigid family (p·(p − 1) maps out of p! rearrangements).

**Measured** (`scripts/multiplicative_basis.py`, numbers in `results/multiplicative_basis.json`). All eigenvalues, by a dense solver, for every prime from 5 to 2999 and ten primes between 3511 and 8009 (438 primes), for four operators: the Collatz step, the mirror 3x − 1, the cousin 5x + 1, and a control built from two random shuffles of the same size (one seeded draw per prime).

The largest eigenvalue below 1, in absolute value (median over the primes in each range):

| Primes | How many | Collatz 3x + 1 | Cousin 5x + 1 | Control |
|---|---|---|---|---|
| 5 to 99 | 23 | 0.688 | 0.706 | 0.739 |
| 100 to 299 | 37 | 0.699 | 0.696 | 0.728 |
| 300 to 999 | 106 | 0.696 | 0.700 | 0.723 |
| 1000 to 1999 | 135 | 0.694 | 0.702 | 0.718 |
| 2000 to 2999 | 127 | 0.695 | 0.701 | 0.716 |
| 3511 to 8009 | 10 | 0.694 | 0.698 | 0.712 |

The cousin has no entry at p = 5, so its first row has 22 primes and its total is 437.

The shape of the whole spectrum, for the 137 primes from 2000 to 8009 (means over those primes):

| | Collatz | Cousin | Control | The law |
|---|---|---|---|---|
| Distance from the law (largest gap between the measured fraction within radius t and t²/(1 − t²); 0 is a perfect match) | 0.079 | 0.077 | 0.012 | 0 |
| The same, for t ≤ 0.6 only | 0.044 | 0.043 | 0.008 | 0 |
| Share of eigenvalues within radius 0.70 | 99.0% | 97.0% | 96.0% | 96.1% |
| Average of \|λ\|² | 0.3060 | 0.3096 | 0.3067 | 1 − ln 2 = 0.3069 |

The distances in this table and in the points below are means over the primes. The medians are close: 0.077, 0.075 and 0.011 for the first row.

The mirror is left out of the tables because it is not separate evidence: its matrix is the Collatz matrix with x renamed −x, and the computed eigenvalue sizes agree to 3 × 10⁻¹².

What the numbers say:

1. **The control does what the prediction says.** It matches the law to about 0.01, and the match improves with size (0.029 for primes 300 to 999, 0.008 for the ten largest). Its largest eigenvalue is above 0.7071 at every prime from 300 on and falls as p grows. That it falls all the way to 0.7071 is an inference from the trend, not something measured.
2. **The Collatz step does not.** Its distance from the law is about seven times the control's and improves slowly (0.094, 0.085, 0.079, 0.077 over the last four ranges of the first table).
3. **The typical Collatz spectrum stops short of 1/√2.** The median of the largest eigenvalue is between 0.694 and 0.696 in every range from 300 to 8009, with no drift the data can detect: the four medians from 300 on are 0.696, 0.694, 0.695 and 0.694. It is smaller than the control's (one draw per prime) at 359 of the 378 primes from 300 on. This is the "0.70" of the earlier generations work, which estimated the same quantity by an iteration that approaches it from below; on the 438 primes in common the two agree to within 0.0013.
4. **There are exceptional primes.** At 43 of those 378 primes the largest eigenvalue is above 1/√2 (the largest are 0.778 at p = 2777 and 0.767 at p = 431). None of the ten primes above 3500 is exceptional, but ten is a small sample.
5. **The total is close to the random one; the edge is not.** The average of \|λ\|² is within 0.001 of the law's, slightly but consistently below it: below at 131 of the 137 primes. (The cousin is above at all 137. The control's average is within 0.0002.) The larger difference is where the eigenvalues sit: the Collatz spectrum is cut off near 0.695, where the law runs on to 0.707. Inside radius 0.6 the mismatch is smaller and shrinking (0.064 for primes 300 to 999, 0.038 for the ten largest), so the data cannot rule out that the inner part converges to the law.
6. **Exact eigenvalues the random model does not have.**
   - **Zero.** K f = 0 says f(3y + ½) = −f(y) for every y: f flips sign along each orbit of y → 3y + ½. At the one fixed point, y = −¼, that forces f = 0. Every other orbit has length ord_p(3), the order of 3 modulo p, and a sign flip all the way round an orbit is possible exactly when that length is even. So when the order is even the solutions form a space of dimension (p − 1)/ord_p(3), the number of those orbits, and when it is odd there are none. (**Proved here**, by that argument. That the number of zero eigenvalues equals this dimension is **Verified**, not proved: the computed count agrees at all 438 primes, at tolerance 10⁻⁶.)
   - **The half-circle ladder.** For every character with χ(3) = −1, the number −½·χ(2) is an eigenvalue. This is the theorem of the earlier generations work. In the present picture it belongs to a row vector made of two shifted copies of one character, w(x) = χ(x + ½) − χ(x + 1) (checked for 321 characters at 111 primes, to 10⁻¹⁴). These eigenvalues are roots of unity scaled by ½, so they sit on the circle of radius ½. The characters with χ(3) = −1 are the ones the map without the + 1 kills outright: its eigenvalue ½·χ(2)⁻¹·(1 + χ(3)) is zero for them.

**Reading (ours, not a theorem).** The even spread made the random-shuffle model plausible. The measurement says the model gets the total nearly right and the edge wrong: at a typical prime the largest eigenvalue of the Collatz step is smaller than that of a random pair of the same size, and it shows no sign of moving to the random value. A finite computation cannot say what happens as p goes to infinity, and we have no proof of either behaviour.

**Barrier tests.** Mirror: fails; the mirror has the same spectrum, as it must. Cousin: fails; 5x + 1 gives 0.70 and the same distance from the law. No finite stage: fails; the measurement stops at p = 8009 and nothing is proved for all p. So 0.695 is not a fingerprint of what makes 3x + 1 special, and nothing in this section bears on the conjecture.

## What this reframing does not do

- **It is blind to the sign.** Modulo p the maps 3x + 1 and 3x − 1 are the same up to renaming x as −x, so K has the same spectrum for both. The difference between them lives in the sizes of the numbers (what number theorists call the place at infinity), not in the residues modulo any prime. So nothing in the multiplicative picture can settle the conjecture. It says where the difficulty is; it does not remove it.
- **The random-shuffle guess failed.** See the section above: the spectrum of a step is not that of two random shuffles.
- **It is one step at a time.** The matrix K is for one step. Powers of K describe many steps of a random walk, not one orbit.
- **It does not separate the cousin either.** With 5 in place of 3 the same formulas hold (tested), and 5x + 1 has other cycles.
- **It is not new mathematics.** Jacobi sums are from the 1830s. We did not search the literature for this description of the Collatz step, so we do not claim the table is new. What it adds to this repo is that every cell is pinned to a statement.

## Sources

- C. F. Gauss, C. G. J. Jacobi: Gauss and Jacobi sums; see Ireland and Rosen, *A Classical Introduction to Modern Number Theory*, ch. 8.
- P. D. T. A. Elliott, *On the correlation of multiplicative functions*, 1992 (the conjecture); OpenAI family 007 for the form used.
- R. Terras, *A stopping time problem on the positive integers*, 1976.
- U. Haagerup, F. Larsen, *Brown's spectral distribution measure for R-diagonal elements in finite von Neumann algebras*, J. Funct. Anal. 176 (2000) (the law t²/(1 − t²); cited from memory, not consulted in this session).
- A. Basak, A. Dembo, *Limiting spectral distribution of sum of unitary and orthogonal matrices*, Electron. Commun. Probab. 18 (2013) (the law for sums of random rotations; found by a search, not read here).
- Spec Z vault: `research/orbits-on-spec-z/Two Circles and a Gear.md` §6, `Roads and Houses.md`, `Two Factorisations.md`.
