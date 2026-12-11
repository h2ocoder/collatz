---
tags: [spec-z, spinors, pythagorean-triples, light-cone, torus-knots, loops, koide, numerology, decoy-test, visual]
status: verified
created: 2026-12-11
---

# Light Rays, a Trefoil and a Decoy Test (S15)

**Question (from the author, with a tweet).** The tweet says particle masses are "resonant notes of light trapped on a 4D donut". Its recipe: set the speed of light c = π, wind a wave (2, 3) times round a torus, obtain "a clean 2/9 rad phase", and three perpendicular modes then force Koide's ratio Q = 2/3 for the electron, muon and tau. The author has seen the (2, 3) shape while plotting orbits and asks: can spinors be used to set up tests of whether the orbits describe some physics, or of "universal consistencies" if the orbits were seeds of laws? And: perhaps the two resonances are our two factorisations.

**Answer.**

1. **The tweet.** Koide's relation is real, more than forty years old and unexplained: the measured masses give Q = 0.6666605 ± 0.0000068. The tweet's reasons for it do not hold up. A choice of units cannot change a ratio of masses. "Three modes 90° apart" is true of any three masses and forces nothing: Q = 2/3 says that one vector stands at 45° to a diagonal, and that is the whole relation. An exact 2/9 phase misses the measured muon mass by 442 of its measurement errors.
2. **The (2, 3) winding is in the orbits.** Write a loop in the two original letters, T for "triple and add one" and H for "halve". The loop of −5 is T H T H H: two triplings and three halvings. It closes because 3² and 2³ differ by 1. On a doughnut it is the trefoil of the tweet's picture (panels (a) and (b)). The four whole-number loops that are forced are the four straight windings (0, 1), (1, 1), (1, 2) and (2, 3). The loop of −17 is a bent (7, 11). Among first drops, a class has a straight road exactly when s/e is a best approximation of log₃2 from below: classes 3, 8, 13, 44, 75, 106 and on.
3. **The two resonances are the primes 2 and 3.** A winding is a resonance between two frequencies, log 2 and log 3, and the loop x = c/(2^e − 3^s) has the resonance in its denominator. The two factorisations of S13 have a different exact description: multiplying by primes is sliding along one axis, and the Collatz words slide along other axes that share one end with it.
4. **The spinor is in the 2023 and 2024 papers already.** Euclid's pair (p, q) is a spinor and the Pythagorean triple is the light ray it squares to (Kocik 2007). For a drop n → d the spinor is (n, d), the class has the spinor (2^e, 3^s), and the drop equation 2^e·d − 3^s·n = c is the area between the two. Each word moves light rays as a boost: its two fixed rays are infinity and its loop, and its speed is a Pythagorean ratio, 7/25 for class 3. No combination of steps is a rotation, so the map itself has no spin and no three perpendicular modes.
5. **The tests find nothing in the orbits.** Koide's Q on 204,401 triples taken from the orbits shows nothing at 2/3. In a decoy test of expressions in 2, 3, π, log₂3 and the loop numbers against six measured constants, the only matches that are inside the measurements are Koide's own 2/3 and the phase near 2/9. Those belong to physics and use nothing of the orbits beyond the numbers 2 and 3. The same test flags 6π⁵ for the proton, which is wrong by a million measurement errors: beating the decoys is necessary and not enough.

None of this bears on the conjecture, and sections 2 to 6 hold for 3x − 1 as they stand.

Script: `scripts/s15_light_rays_and_a_trefoil.py`. Numbers: `results/s15_light_rays_and_a_trefoil.json`. The interactive map (`web/addresses.html`) has a panel, "The winding and the light ray", that shows the staircase, the spinor, the triple and the speed for any number.

![[results/s15_light_rays_and_a_trefoil.png]]

## 1. The tweet, checked — Known; the numbers Verified

**Koide's relation.** For three masses, Q = (m₁ + m₂ + m₃)/(√m₁ + √m₂ + √m₃)². Every triple of positive numbers has 1/3 ≤ Q ≤ 1. Koide noticed in the early 1980s that the electron, muon and tau give 2/3.

| | value |
|---|---|
| Q from the CODATA 2022 masses (tau 1776.86 ± 0.12 MeV) | 0.6666605 ± 0.0000068 |
| Q − 2/3 | −6.2 × 10⁻⁶, which is 0.91 of the error |
| Q with the tau mass 1776.93 ± 0.09 MeV (Particle Data Group 2024, from memory) | 0.6666645 ± 0.0000051, 0.43 of the error |
| tau mass that Q = 2/3 predicts from the other two | 1776.969 MeV |

The error is all from the tau mass. Nobody has an accepted explanation.

**What Q means (Foot 1994).** Put the three square roots in a vector. Then Q = 1/(3·cos²θ), where θ is the angle between that vector and the diagonal (1, 1, 1). Three equal masses are at θ = 0 with Q = 1/3. One mass alone is at θ = 54.7° with Q = 1. The leptons are at θ = 44.9997° (panel (c)). So Koide's relation is "45° from the diagonal", and nothing else.

**"Three perpendicular modes, 90° apart, force Q = 2/3."** Any three numbers are amplitudes along three perpendicular axes, so being 90° apart forces nothing. Two million random sets of three perpendicular amplitudes gave Q between 0.342 and 0.682 for the middle 90%, with median 0.435. Five in a million came as close to 2/3 as the leptons do. What needs explaining is the 45°, and the slide does not mention it.

**"Set c = π."** Q is a ratio of masses. Multiplying every mass by the same factor leaves it unchanged (checked for π, 1/π, the speed of light in metres per second and 10⁻³⁰). Half a turn of a unit circle has length π in every system of units. Setting c = π redefines the second and changes no ratio.

**The 2/9.** This is Brannen's phase (2006, from memory). Any three positive numbers can be written √m_k = A·(1 + B·cos(δ + 2πk/3)) for k = 0, 1, 2: three numbers in, three numbers out. Then Q = 1/3 + B²/6, so Koide's relation is B = √2. The leptons give B = 1.414201 (√2 = 1.414214) and δ = 0.222230 ± 0.000008, and 2/9 = 0.222222 is 0.89 of an error away. That error is again the tau mass. The muon-to-electron ratio is measured three thousand times better. If Q is exactly 2/3, that ratio fixes δ = 0.2222220471 ± 4 × 10⁻¹⁰, which is 2/9 − 1.75 × 10⁻⁷. "B = √2 and δ = 2/9 with no dials" therefore predicts m_μ/m_e = 206.7703 against the measured 206.7683: right to one part in a hundred thousand and wrong by 442 measurement errors. The tweet gives no derivation of 2/9 from a (2, 3) winding.

**Verdict.** Koide's relation: Known and unexplained. The phase near 2/9: Known, and a near miss if taken exactly. The tweet's mechanism: **Numerology**. The slides and the pasted text are all that was read; no paper behind them was consulted.

## 2. The (2, 3) winding — Proved here (elementary); the knot is an Analogy

Terras's letter 1 is the pair TH and his 0 is H. A loop with s odd steps among e Terras steps has s letters T and e letters H. Count triplings upward and halvings to the right, and the loop is a staircase (panel (a)). After one lap the value has been multiplied by 3^s/2^e and the + 1s have made up the rest. So a loop is a closed path on a torus that winds s times one way and e times the other.

| loop | word | winds (T, H) | 2^e − 3^s | straight | knot |
|---|---|---|---|---|---|
| 0 | H | (0, 1) | 1 | yes | |
| −1 | TH | (1, 1) | −1 | yes | |
| 1 → 2 | THH | (1, 2) | 1 | yes | unknot |
| −5 → −7 → −10 | THTHH | (2, 3) | −1 | yes | trefoil |
| −17 … | THTHTHTHHTHTHTHHHH | (7, 11) | −139 | no | genus 24 |

**Straight** means the word is the one a straight line of that slope writes as it crosses the grid: T at each horizontal line, H at each vertical one. These are the balanced or Christoffel words. For the first four loops there is nothing to choose, because their cells hold one necklace each. The cell of −17 holds 30 necklaces, one of them straight, and −17 is not that one.

**The knot.** Roll the square into a doughnut and a straight (p, q) winding becomes the torus knot of that type. For (2, 3) it is the trefoil. Panel (b) is that curve seen from above, with the two T's where it crosses the grey line and the three H's where it touches the outer rim. Read round it: T H T H H.

To give a knot to a bent word a rule is needed. The rule used here is the Lorenz braid (Birman and Williams 1983): put the n rotations of the word in dictionary order and join each to its shift. The closed braid is a knot of genus (crossings − n + 1)/2. For a straight word the rule returns the torus knot: checked for all 139 coprime pairs p < q ≤ 21, where the braid is a rotation with p·q crossings and genus (p − 1)(q − 1)/2. For THTHH it gives 6 crossings on 5 strands and genus 1. For the loop of −17 it gives 65 crossings and genus 24, where the straight (7, 11) would have genus 30. Among the 30 necklaces of that cell the genus runs from 21 to 30, and six have a smaller genus than −17.

This is labelled **Analogy** for two reasons. The knot depends on the letters: in Terras's letters the same loop is 110 and its Lorenz knot is an unknot. And the Lorenz rule is borrowed. Ghys (2006) showed that the closed orbits of the modular flow, on a space that is the complement of a trefoil, are exactly the Lorenz knots, coded by two-letter words. The Collatz words are not elements of that modular group (section 5), so no theorem carries over.

**First drops: the tight road and the straight roads — Proved here (short), Verified.** A word is a dropping word when the orbit stays above its start until the last step: among its first j steps there must be more than j·log₃2 odd ones, for every j below e. So the i-th odd step can come no later than place ⌊(i − 1)·log₂3⌋, counting places from 0. Those places are 0, 1, 3, 4, 6, 7, 9, 11, …

*Theorem 1.* Put every odd step at its latest place. This "tight road" is a dropping word, and it has the largest loop of its class. With {·} for the fractional part and L = log₂3,

    largest loop = ( Σ over i from 0 to s − 1 of 2^(−{i·L}) ) / ( 3·(2^(1 − {s·L}) − 1) ).

*Proof.* c = Σ 3^(s−i)·2^(place of the i-th odd step), which grows with every place, and 2^e − 3^s is the same for the whole class. Dividing the latest places through by 3^s gives the formula. □

Each term of the sum is between ½ and 1, so the largest loop of a class exceeds s/6, and it is large when 2^e is only just above 3^s. That is the resonance of section 3 with a number on it. Checked against all 4,403 dropping words with at most 12 odd steps: the largest loops of the twelve classes are 1, 0.71, 4.6, 1.81, 24.54, 3.68, 1.97, 8.18, 3.37, 22.94, 5.64 and 3.03, each on the tight road. Up to 1,000 odd steps the largest is 238,670, in the class with s = 971 and e = 1539.

*Theorem 2.* A class has a straight road exactly when no fraction with a denominator below e lies from s/e up to log₃2. Those s/e are the lower convergents and lower intermediate fractions of log₃2 = [0; 1, 1, 1, 2, 2, 3, 1, 5, 2, 23, …]. The straight road is then the tight road, and it is the only one.

*Proof.* Count in Terras's letters; a word is straight in the letters T and H exactly when it is straight in his (a standard fact about this substitution, checked here on the tight roads up to 40 odd steps). Of the e rotations of the straight necklace, one has ⌈j·s/e⌉ odd steps among its first j for every j, and that is the most any rotation has. Every other rotation has one fewer at some j, which is less than j·s/e and so less than j·log₃2: not a dropping word. The top rotation is a dropping word exactly when ⌈j·s/e⌉ > j·log₃2 for all j below e, that is, when no fraction m/j with j below e lies in [s/e, log₃2). In that case ⌈j·s/e⌉ = ⌈j·log₃2⌉, which is the tight road. □ The list then follows from the classical theorem on best approximations from one side.

Up to 1,000 odd steps there are twelve such classes: (s, e) = (1, 2), (3, 5), (5, 8), (17, 27), (29, 46), (41, 65), (94, 149), (147, 233), (200, 317), (253, 401), (306, 485) and (971, 1539). The direct test with exact integers and the list from the continued fraction agree. The first three are in reach of the enumeration:

| class | road | word | loop | 2^e − 3^s |
|---|---|---|---|---|
| 3 | 1 mod 4 | THH | 1 | 1 |
| 8 | 11 mod 32 | THTHHTHH | 23/5 | 5 |
| 13 | 123 mod 256 | THTHHTHTHHTHH | 319/13 | 13 |

Words of this extreme kind are standard in the study of cycles (Eliahou 1993; Halbeisen and Hungerbühler 1997; from memory). The statement for first drops is short and I have not seen it written down. It does not settle the open question of S14, whether every loop is below the first number on its road: it bounds the loops of a class from above and says nothing about the first numbers.

**Where the repo has this shape already.** [[Sector Monotonicity]] §4 gives each orbit a torus-knot type (p, q), with p the windings round twelve sectors and q the number of drops, and counts 77 trefoils below 5,000. That is a different count from this one: there p and q belong to a whole orbit, here they are the triplings and halvings of one loop. (The conjecture of that note was retired in the assessment of 10 September as true by definition. Only its table of knot types is referred to here.) In [[Cycles as Temperaments]] (M2) the straight word of a cell is its most equal temperament, and the (2, 3) loop is the whole tone 9/8.

## 3. Two frequencies and their resonances — Known, reworded

The author's guess was that the tweet's two resonances are the two factorisations. There is a closer match.

A wave that winds (2, 3) times and closes is a resonance between two frequencies: two turns of one take as long as three of the other. In the orbits the two frequencies are log 2 and log 3. A resonance is a pair of whole numbers with e·log 2 − s·log 3 small, and the loop of a word,

    x = c / (2^e − 3^s),

has that small number in its denominator. Physicists call this a small divisor. The resonances in order are the convergents of log₂3: (1, 1), (2, 1), (3, 2), (8, 5), (19, 12), (65, 41) and so on ([[Drops Built From Loops]], S14). The tweet's (2, 3) is the cell (3, 2): 2³ against 3².

A guitar string has clean notes because its ends are pinned. The analogue here is the condition that 2^e − 3^s divides c. It holds for every word in the four cells where 2^e − 3^s = ±1, and for one word elsewhere, the loop of −17. Whether it ever holds again for a positive number is the cycle half of the conjecture.

This is **Known**. The link between cycles and the convergents of log₂3 goes back to Steiner (1977) and is the engine of Simons and de Weger (2005). It is also the starting point of the scales thread.

## 4. The spinor of a drop — Known (Kocik), with a small step Proved here

Euclid's formula sends a pair (p, q) to the triple (p² − q², 2pq, p² + q²). Kocik (2007) observed that the pair is a spinor for the Lorentz group of a world with two directions of space and one of time, that the triple is a ray of light in that world (a point on the cone a² + b² = c²), and that this makes Euclid's parameters the earliest appearance of spinors. Two properties make it a spinor:

- (p, q) and (−p, −q) give the same triple;
- turning (p, q) through an angle φ turns the triple through 2φ.

So one full turn of the triple is half a turn of the spinor. That is the true statement near the tweet's "half-turn".

The identity that does the work is this. For two spinors u and v,

    ⟨ray(u), ray(v)⟩ = −2 · area(u, v)²,

where ⟨·,·⟩ is aa′ + bb′ − cc′ and area(u, v) = u₁v₂ − u₂v₁. Checked on 20,000 random pairs of integer spinors. It is Kocik's "natural symplectic structure".

Now apply it to a drop. The triple that the 2024 paper attaches to n is the square of the pair (n, d), where d is the landing ([[The Two Papers Seen From Three Points]], S6). The stopping point d + (n − d)·i of the 2023 paper is the same spinor in another basis: for n = 5 it is 4 + i, and its square is the triple (15, 8, 17). The class has a spinor of its own, (2^e, 3^s), whose ray is the "limit triple" of S6. Then, for all 9,999 odd numbers from 3 to 19,999:

- **The drop equation is an area.** area((n, d), (2^e, 3^s)) = 3^s·n − 2^e·d = −c. Every + 1 that the road collects is in that one area.
- **Every house on a road has the same Lorentz product with its class:** ⟨triple of n, triple of the class⟩ = −2c².
- **A road is a parabola of triples.** Written out, (4^e + 9^s)·c′ − (4^e − 9^s)·a − 2·2^e·3^s·b = 2c² for the triple (a, b, c′) of n. In the plane of the two legs this is a parabola with its focus at the origin, and the hypotenuse is the distance to the focus.

In S14's terms the spinor of n is (n, d) = x·(1, 1) + τ·(2^e, 3^s). The loop sits on the diagonal, where n = d, and the road leaves it in the direction of the class.

## 5. A word is a boost — classical mathematics, Proved and Verified here

Give each number x the spinor (x, 1) and the ray (x² − 1, 2x, x² + 1). The word T_w(x) = (3^s·x + c)/2^e acts on spinors by the matrix with rows (3^s, c) and (0, 2^e), and on rays by a 3 × 3 matrix. For all 4,403 dropping words with at most 12 odd steps:

- the matrix keeps the cone;
- it sends the ray of n to the ray of T_w(n);
- it has two fixed rays: the ray of infinity, stretched by 9^s, and the ray of the loop c/(2^e − 3^s), stretched by 4^e.

A Lorentz transformation with two fixed rays is a boost. Its Doppler factor is 3^s/2^e, so **a drop is a red shift by exactly the ratio of its class**. Its speed, as a share of the speed of light, is

    β = (4^e − 9^s) / (4^e + 9^s),   with   1/√(1 − β²) = (4^e + 9^s) / (2·2^e·3^s).

These are the three sides of the class triple, and "γ²(1 − β²) = 1" is Pythagoras for that triple. In the half-plane of [[Three Points]] (S2) the same boost is a slide along the vertical line that stands on the loop, through the distance |log(3^s/2^e)|.

| class | (e, s) | class triple | speed |
|---|---|---|---|
| 1 (the even numbers) | (1, 0) | (3, 4, 5) | 3/5 |
| 3 | (2, 1) | (7, 24, 25) | 7/25 |
| 6 | (4, 2) | (175, 288, 337) | 175/337 = 0.519 |
| 8 | (5, 3) | (295, 1728, 1753) | 295/1753 = 0.168 |
| 11 | (7, 4) | (9823, 20736, 22945) | 0.428 |
| 13 | (8, 5) | (6487, 124416, 124585) | 0.052 |

The even numbers are the fastest, at 3/5 (panel (d)). The whole-number loops that push have negative speeds: −5/13 for the loop −1, −17/145 for the loop of −5, and −0.0656 for the loop of −17.

- **Chaining words adds speeds by Einstein's rule,** (β₁ + β₂)/(1 + β₁β₂). Checked exactly on 3,000 pairs. This is the statement that the ratios multiply.
- **The commutator of the two steps is a null rotation,** the matrix with rows (1, ¼) and (0, 1). It has one fixed ray. This is the translation by ¼ of S14.
- **No rotation.** Every product of steps and their inverses is x → ρ·x + t with ρ = 2^a·3^b > 0, and every such map fixes the ray of infinity. A rotation fixes no ray. So the group of the map holds boosts and null rotations and nothing else.

The last point limits what can be asked of the orbits. Spin is the change of sign of a spinor under one full turn, and three perpendicular modes need rotations to be perpendicular under. The map has no turns to offer. The only place a spinor's sign is lost is the squaring of section 4, which is Euclid's and not the map's.

Three cautions. This world has two directions of space, not three. It describes how rays move and gives no masses. And the identification is exact because T_w is a fractional linear map, which has been known since Terras; what is added is the reading.

## 6. The two factorisations as two axes — a reading of S13 and S14

Multiplying by m is x → m·x. It is a boost whose fixed rays are 0 and infinity, with Doppler factor m. All multiplications share that axis, so they commute and their rapidities add: log n = Σ a_p·log p. Unique factorisation says the rapidities log p are independent. **Known.**

The odd step (3x + 1)/2 is a boost whose fixed rays are −1 and infinity. It has a different axis with the same far end. Two boosts whose axes share one end do not commute; their commutator is a null rotation, of size (1 − α)(1 − β)(p − q) for ratios α, β and near ends p, q (S14).

So in this language the two factorisations of [[Two Factorisations]] (S13) are two families of boosts. Prime factorisation is along one axis and commutes. The factorisation of an orbit into dropping words is along many axes, one for each loop, all ending at infinity, and it is ordered. The + 1 is the move from the axis through 0 to the axis through −1. There is no new theorem here.

## 7. Two tests — Verified, both null for the orbits

### 7.1 Koide's Q on triples from the orbits

Three families, fixed before the first run.

| family | triples | Q from … to | median | within 0.002 of 2/3 | as close as the leptons |
|---|---|---|---|---|---|
| start, highest point, landing (odd n below 200,001) | 99,999 | 0.340 … 0.985 | 0.350 | 30 | 0 |
| three drop starts in a row | 99,999 | 0.333 … 0.359 | 0.344 | 0 | 0 |
| 2^e, 3^s, c for each dropping word | 4,403 | 0.333 … 0.357 | 0.340 | 0 | 0 |

In the first family a window of the same width slid across the whole range holds 30 or fewer triples about half the time (0.49), so 2/3 is an ordinary place (panel (f)). The other two families never leave the neighbourhood of 1/3, because the three numbers of a drop are of similar size.

A cycle of three steps is three numbers on a circle of three, the same shape as Brannen's formula. There are two of them: (−5, −7, −10) with Q = 0.340, at 8.0° from the diagonal, and (1/5, 4/5, 2/5) with Q = 0.359, at 15.6° (the aqua dots in panel (c)).

The one law on three numbers that every drop does obey is the product formula of [[Three Points]] (S2): the logarithms of the size of 3^s/2^e at infinity, at 2 and at 3 add to zero. That vector is at 90° to the diagonal. Koide's is at 45°.

### 7.2 A decoy test for "physics from the orbits"

The question "do the orbits' numbers give the constants of physics?" has a trap: a large enough family of expressions comes close to anything. The test:

1. Fix a family of expressions before looking. Family A: 2^a·3^b·π^c·L^d with L = log₂3 and |a| + |b| + |c| + |d| ≤ 8, which is 3,649 numbers. Family B: 2^a·3^b with |a| + |b| ≤ 6, times each of 5, 7, 17 and 139 to the power −1, 0 or 1, which is 6,885 numbers. The numbers 5, 7 and 17 are loop points and 139 is the comma of the loop of −17.
2. Fix the targets: the muon, tau and proton masses over the electron's, 1/α, Koide's Q and Brannen's phase.
3. For each target, draw 20,000 random decoys of the same size and ask what share of them the family matches at least as well.
4. Ask separately whether the match is inside the measurement error.

A planted target that is in the family was found at a share of 1 in 20,001, so the test can see a real law.

| target | nearest in family A | off by (relative) | measurement errors away | share of decoys matched as well |
|---|---|---|---|---|
| muon : electron = 206.7683 | 2³·3⁴/π = 206.26 | 2.4 × 10⁻³ | 110,000 | 0.78 |
| tau : electron = 3477.23 | 3⁷·L = 3466.3 | 3.1 × 10⁻³ | 47.5 | 0.25 |
| proton : electron = 1836.1527 | 6π⁵ = 1836.118 | 1.9 × 10⁻⁵ | 1,080,000 | 0.0036 |
| 1/α = 137.036 | 2⁴·3³/π = 137.51 | 3.5 × 10⁻³ | 22,500,000 | 0.88 |
| Koide's Q = 0.6666605 | 2/3 | 9.2 × 10⁻⁶ | 0.9 | 0.0052 |
| Brannen's phase = 0.222230 | 2/9 | 3.3 × 10⁻⁵ | 0.9 | 0.020 |

| target | nearest in family B | off by (relative) | measurement errors away | share of decoys matched as well |
|---|---|---|---|---|
| muon : electron | 7·17·139/80 = 206.7625 | 2.8 × 10⁻⁵ | 1,260 | 0.017 |
| tau : electron | 2³·5·17·139/3³ = 3500.7 | 6.7 × 10⁻³ | 102 | 1.00 |
| proton : electron | 2²·3³·17 = 1836 | 8.3 × 10⁻⁵ | 4,770,000 | 0.036 |
| 1/α | 2⁵·5·7·17/139 = 136.98 | 4.2 × 10⁻⁴ | 2,740,000 | 0.25 |
| Koide's Q | 2/3 | 9.2 × 10⁻⁶ | 0.9 | 0.0071 |
| Brannen's phase | 2/9 | 3.3 × 10⁻⁵ | 0.9 | 0.027 |

How to read it (panel (e) shows family A).

- **Nothing from the orbits.** Every match that uses π, log₂3 or a loop number is outside the measurement by more than 47 errors, and most by thousands or millions.
- **6π⁵.** This is Lenz's coincidence of 1951 (from memory). It beats all but 0.36% of the decoys and is wrong by 1,080,147 measurement errors. I knew of it before fixing the family, and the family holds π because the tweet does, so its appearance is not a discovery. It is here as the warning.
- **1836 = 2²·3³·17.** The whole-number part of the proton ratio is 108 times the loop number 17. It beats 96% of the decoys and is wrong by 4.8 million measurement errors. A tweet could be written about it.
- **2/3 and 2/9.** These are inside their measurements and beat about 99% and 97 to 98% of the decoys. They are the two coincidences of section 1, chosen by physicists because they are near simple fractions, so their small shares measure that choice. They would appear in any family that holds 2 and 3. The 2/9 fails against the muon once Q is taken as exact.
- **Counting the looks.** Twelve looks were taken (two families, six targets). The smallest share is 0.0036, and twelve times that is 0.04.
- **Other sizes of family A.** With the bound 10 (8,361 numbers) the picture is the same. With the bound 6 (1,289 numbers) 6π⁵ is outside the family, and 2/3 and 2/9 are the only small shares. In neither case is anything else inside its measurement.

## What would count as evidence

For anyone who wants to pursue "the orbits as seeds of laws", these are the bars, in order.

1. The formula, the family it comes from and the targets are fixed before looking.
2. The match beats the decoys after counting the looks.
3. The match is inside the measurement error. This is the bar that 6π⁵ and 1836 fail.
4. The same formula predicts a second number that was not used to choose it.
5. It fails for 3x − 1. Otherwise it owes nothing to the conjecture being true.

Nothing in this note passes bar 3 except Koide's own relation, and that one fails bar 5 because it is not about the map at all.

## What is new here

All of it is small and elementary.

- The reading of the loop of −5 as the (2, 3) winding and the trefoil, and the table of straight and bent loops.
- Two short theorems on first drops: the tight road has the largest loop of its class, with a closed formula; and a class has a straight road exactly when s/e is a best approximation of log₃2 from below.
- The drop equation as the area between two spinors, the constant Lorentz product −2c² along a road, and the road as a parabola of triples.
- The word as a boost whose fixed rays are infinity and its loop, with the class triple as its speed.
- The decoy test and its results.

## What this does not do

- It proves nothing about the conjecture and derives no physics. No mass comes out of any orbit.
- It does not explain Koide's relation. It only says what the relation is and what the tweet gets wrong.
- The knot of a bent loop depends on a borrowed drawing rule and on the choice of letters.
- The Lorentz group here is the one with two directions of space. A world with three needs pairs of Gaussian integers and Pythagorean quadruples (Kocik treats them). The stopping point of the 2023 paper is one Gaussian integer, so there may be a natural second one to pair it with. Not tried.
- Only pole masses were used. Whether Koide's relation should be tested on them or on running masses is argued in the literature and is outside this note.

## The −1 test

Sections 2 to 6 hold for 3x − 1 with every loop mirrored. There the trefoil loop is the positive cycle 5 → 14 → 7 → 20 → 10, with the same word THTHH, and the loop of 17 is the same bent (7, 11). The area identity holds with −c in place of c: checked for the 9,997 odd numbers from 3 to 19,999 that drop (the other two, 5 and 17, sit on loops). So nothing in this note can tell a map with one positive cycle from a map with three. Sections 1 and 7 are about measured constants and not about the map.

## Prior art

- **Koide's relation.** Koide, early 1980s (from memory: Lett. Nuovo Cimento 34 (1982) and Phys. Lett. B 120 (1983)). The 45° reading: R. Foot, *A note on Koide's lepton mass relation*, arXiv hep-ph/9402242 (1994). Review: A. Rivero and A. Gsponer, *The strange formula of Dr. Koide*, arXiv hep-ph/0505220 (2005). The phase near 2/9: C. Brannen, 2006 (from memory). 6π⁵: F. Lenz, Phys. Rev. 82 (1951) 554 (from memory).
- **Spinors and Euclid's formula.** J. Kocik, *Clifford algebras and Euclid's parametrization of Pythagorean triples*, Adv. Appl. Clifford Algebras 17 (2007) 71–93, arXiv 1201.4418. The light cone and the hyperbolic plane were already remarked in S6.
- **Lorenz knots.** J. Birman and R. Williams, *Knotted periodic orbits in dynamical systems I*, Topology 22 (1983). É. Ghys, *Knots and dynamics*, Proc. ICM Madrid 2006. Surveys: P. Dehornoy, arXiv 0904.2437; J. Birman, arXiv 1201.0214.
- **Straight words.** Christoffel (1875); Berstel, Lauve, Reutenauer and Saliola, *Combinatorics on Words: Christoffel Words and Repetitions in Words* (2008), from memory.
- **Loops and resonances.** Böhm and Sontacchi (1978); Steiner (1977); Lagarias (1990); Simons and de Weger (2005). Extreme words for cycles: Eliahou (1993); Halbeisen and Hungerbühler (1997); both from memory. Best approximations from one side: classical (Khinchin, *Continued Fractions*).
- **In this repo.** [[The Two Papers Seen From Three Points]] (Euclid's formula as squaring, the limit triple), [[Drops Built From Loops]] (loops, commas, the translation by ¼), [[Two Factorisations]], [[Cycles as Temperaments]] (straight words as temperaments), [[Sector Monotonicity]] (torus-knot types of orbits), [[Periodic Point Proximity]].
- **Masses and constants.** CODATA 2022, as shipped in `scipy.constants` 1.18.1 and typed into the script. The 2024 tau mass is from memory and is used once, as a second opinion.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s15_light_rays_and_a_trefoil.py     # two seconds
```

Every assertion in the script must pass for it to finish. The random draws are seeded.

## Related

[[Drops Built From Loops]] · [[Two Factorisations]] · [[The Two Papers Seen From Three Points]] · [[Three Points]] · [[Cycles as Temperaments]] · [[Sector Monotonicity]] · [[00 Index]]
