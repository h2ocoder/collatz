# Pleccative Numbers

**Status:** Exploratory (2026-12-12). One script with tests; every number below is computed by it. An independent reviewer re-implemented the computations from scratch and confirmed the numbers and the proofs; its wording corrections are applied. **Not read:** the spoken content of the video that prompted this. Only its title, date and chapter headings could be read, so "what the video says" is inferred from those and from the public explainers of the same idea.

**Trigger:** the owner asked to reframe the work "in terms of the pleccative numbers", with the roots-of-unity work in mind, and pointed to Michael Penn's video *what if there was a third sign?* (10 December 2026). An earlier pass misheard the word as "multiplicative" and wrote [[The Multiplicative Picture]]. That note stands as what it is, a note about characters. This one answers the question that was asked.

- **What a pleccative number is.** A number with a third sign beside + and −, written with a bar: |1, |2, |3. Three rays from zero, 120° apart, instead of two rays 180° apart. It began as an internet post at the turn of November to December 2026 (§1).
- **There are two arithmetics, and they must not be mixed up** (§2). The one most explainers use ("the bigger number wins") is not associative: (1 + −1) + |1 = |1 but 1 + (−1 + |1) = 1. The one that is associative puts the three signs at the three cube roots of unity, and then the whole numbers are the Eisenstein integers, which this repository already studied in `scripts/eisenstein_rules/`.
- **The link to the roots-of-unity work is exact:** the three signs multiply like the cube roots of unity 1, ω, ω². That part of the intuition is right.
- **Collatz with the first arithmetic gives nothing new** (§3). The three rays never interact. The + ray is 3x + 1. The other two are each a copy of 3x − 1, the mirror problem.
- **Collatz with the second arithmetic is one game that contains the conjecture and its mirror** (§4). Cancel a three-signed number down and it uses at most two signs, m of one and b of the other. A Collatz step never changes which two. On the pair (m, b) the rule is four lines long. With b = 0 it is the Collatz map. With m = b it is 3x − 1.
- **Between the rays almost everything appears to grow.** There are three kinds of odd and one kind of even, so a number is halved one step in four, not one in two. Of the 7,101,708 starting points off the rays up to size 1400, 99.3% pass 3 · 10¹⁸. (It is not proved that even one of them grows forever.)
- **The loops between the rays sit at musical commas** (§4.5). Up to 83 steps the list is complete: 6 loops at the whole tone, 12 at the limma, 78 at the Pythagorean comma, and no others between the rays. One more family turned up at 84 steps (Mercator's comma, 53 fifths). The limma is the one the Lean development proves the ordinary integers cannot close.
- **Roots of unity, re-read** (§5). A character is a way of giving numbers one of n signs so that signs multiply. The repo's exact eigenvalue −½·χ(2) needs χ(3) = −1, which a three-signed character can never have: it needs an even number of signs. A three-signed Liouville function, measured up to 2²², follows the same law across a Collatz step as the two-signed one, and is just as blind to the mirror.
- **Verdict.** No step toward a proof (§6, §7). The frame is a good picture of what a proof must be sensitive to: being exactly on a sign ray.

**Labels.** **[source]** stated on a page I read. **[known]** standard mathematics, cited. **[proved here]** a short argument given in the text and checked by the script. **[checked]** an exact computation over a stated finite range. **[measured]** a statistic, with its range. **[open]** not settled.

**Script:** `scripts/pleccative/pleccative.py`, results in `scripts/pleccative/results.json`. Tests: `tests/test_pleccative.py`.
**Companion:** [[Lean Attack on Collatz]] (the stretched fifth), [[The Multiplicative Picture]], `scripts/eisenstein_rules/README.md` (Family B), [[Thirty-Six]].

## 1. Where the idea comes from

**[source]** "Pleccative numbers" started as a post on X by the user Snowval, captioned "i made a third type of number", at the turn of November to December 2026 (the pages that report it give 30 November, 1 December or 2 December). I did not read the post itself. Within days there were fan sites, calculators and arguments about the rules. One of those sites says plainly that there is no agreed specification.

**[source]** Michael Penn's video *what if there was a third sign?* was uploaded on 10 December 2026. Its chapter headings are: defining addition; multiplication and structure; complex numbers connection; expanding to four signs; non-associative addition; summary. A viewer comment under it reads "Can't avoid seeing these as Eisenstein integers". That is all of the video I could read. The headings match the two-arithmetic picture of §2, but I cannot confirm what he actually defines.

**[source]** Two papers are near the idea.

- Aliaga-Rojas, Landero-Sepúlveda and Inostroza-Ponta, *The Multisign Algebra: A Generalization of the Sign Concept* (arXiv 2512.05421, first version December 2025). Numbers with s signs. Equal sizes with different signs cancel in pairs, so each non-zero number has s − 1 opposites. Signs multiply like the cyclic group of order s. The authors say the result is not a group under addition for s ≥ 3. Their three-sign case is the arithmetic the explainers use.
- The same paper cites T. Golden's **polysign numbers**, where the rule is different: nothing cancels until you have one of *each* sign. With three signs those are the complex numbers.

A third paper (arXiv 2602.21207) uses "three-sign" for an unrelated construction and is not used here.

## 2. Two arithmetics

Write the signs +, − and | (bar). **The minus here is not the school minus.** School minus times school minus is plus. Here signs go round in a cycle of three:

| × | + | − | \| |
|---|---|---|---|
| **+** | + | − | \| |
| **−** | − | \| | + |
| **\|** | \| | + | − |

**[checked]** This is the multiplication table of the three cube roots of unity, 1, ω and ω², with + ↦ 1, − ↦ ω, | ↦ ω². Here ω is a turn of 120°: three turns bring you back. Both arithmetics below use this table. They differ in how they add.

### M. The meme's addition: the bigger number wins

Same sign: sizes add. Different signs: the larger wins, keeps its sign, and shrinks by the smaller. Equal sizes with different signs cancel to 0. So +5 + |2 = +3, and |3 + 4 = +1.

**[checked]** With sizes up to 6 (19 numbers, 6,859 triples):

- addition is commutative;
- every non-zero number has exactly two opposites (−4 is cancelled by +4 and by |4);
- grouping matters in 1,086 triples, and every one of them uses all three signs. With only two signs in play it is ordinary signed arithmetic. The standard example: (−3 + 5) + |4 = |2, but −3 + (5 + |4) = −2;
- multiplication is commutative and associative and distributes over addition.

So M is a consistent set of rules, but a sum of three numbers has no meaning until you say in which order to add. That is the "non-associative addition" of the video's chapter list.

### E. Addition that associates: three equal pulls cancel

Tie three strings to a ring and pull at 120° to each other. One pull against one pull does not hold the ring still. Three equal pulls do. That is the rule: **nothing cancels until you have one of each sign**, 1 + ω + ω² = 0. Otherwise a number is just "so many of each sign".

**[known]** These are the complex numbers, and with whole-number sizes they are the Eisenstein integers ℤ[ω] (Eisenstein, 1844; as a three-sign system, Golden's polysign numbers). Addition is associative and each number has one opposite.

**[checked, for sizes up to 12]** In E:

- every number has exactly one form with **at most two signs** (cancel one-of-each until a sign runs out). Call it the **two-sign form**;
- |3 + 4 is not +1. It is "4 plus and 3 bar", and stays that way;
- the school negative of 5 is "5 minus and 5 bar". The school negatives are not one of the three rays: they lie halfway between the − ray and the | ray. The plane has six special directions at 60°, three sign rays and three opposite rays;
- a sum of sizes on two different rays is never on a ray.

**Two meanings of "size".** On a ray the size of a number is its count, as in "|3 has size 3". For a number with two signs, m of one and b of another, **size** from here on means its distance from zero in the picture, √(m² − m·b + b²). On a ray the two agree.

**[checked]** **Odd comes in three kinds.** Modulo 2 a three-signed whole number is either even or it is "odd like exactly one sign". In two-sign form with counts (m, b): both even is even; m odd alone is odd like the first sign; b odd alone is odd like the second; both odd is odd like the *absent* third sign. (Algebra: 2 stays prime in ℤ[ω], and ℤ[ω]/2 is the field with four elements 0, 1, ω, ω².)

M and E agree on multiplication and on sums of numbers with the same sign. They disagree as soon as two different signs meet: |3 + 4 is +1 in M and "4 plus and 3 bar" in E. E is what you get if you insist that sums do not depend on grouping. From here on the two are kept apart.

## 3. Collatz with the meme's arithmetic

Halve if the size is even; otherwise triple, add +1, halve.

**[checked, sizes up to 5,000]** The sign of a number never changes. On the + ray the rule is 3x + 1. On the − ray and on the | ray, tripling keeps the sign and adding +1 is "different signs, so subtract": the size goes to (3x − 1)/2. So the meme's number line carries **the Collatz problem once and its mirror twice**, on three rays that never talk to each other. The bar ray has the mirror's known loops: the fixed point |1, the loop |5 → |7 → |10 → |5 and the 11-step loop through |17. Every size up to 9,000 ends in one of the three.

If instead each number adds a unit of its own sign, all three rays are 3x + 1 and nothing differs from the ordinary problem.

Either way the third sign adds a copy and no information. This is forced by M itself: with "bigger wins", a number on one ray plus a small number is still on that ray.

## 4. Collatz with three signs that add properly

### 4.1 The rule

**Halve if even. Otherwise triple, add one unit of the sign you are odd like, and halve.**

In symbols, T(z) = z/2 if 2 divides z, and (3z + u)/2 if z ≡ u (mod 2) with u one of the three signs. "Add 1" will not do for every odd number, because 3z + 1 is only even when z is odd like +.

**[known in the repo]** This is Family B with multiplier 3 in `scripts/eisenstein_rules/` (README §4, "Real Collatz lifted to the lattice"), which is the Eisenstein-integer version of Joseph's 1998 map on the Gaussian integers. The pleccative reading adds the two-sign form of §4.3 and the census of §4.5.

### 4.2 The rule keeps the three signs and loses negation

**[proved here; checked on the 6,561 points of an 81 × 81 window]**

- Multiplying by a sign commutes with the rule: T(uz) = u·T(z). So does swapping − and |. (If z is odd like u′ then uz is odd like u·u′, and 3uz + uu′ = u(3z + u′). The swap is the same argument with complex conjugation.)
- School negation (z to its opposite, written −z in this bullet only) does not, at any odd point (4,880 of 4,880 in the window). The opposite of z is odd like the same sign as z, because the two differ by 2z. So T(−z) = (−3z + u)/2 = −(3z − u)/2. What negation does is turn the rule into "triple, *subtract* the unit, halve": the mirror rule.
- On each sign ray the rule is the Collatz map on the size. On each opposite ray it is 3x − 1 on the size. (On a ray z = n·u, and z is odd like u exactly when n is odd.)

So going round the six special directions you meet: conjecture, mirror, conjecture, mirror, conjecture, mirror. The pattern of points has twelve symmetries: six turns, and a mirror image of each. The rule keeps six of them, the three turns by a sign and the three swaps of two signs. That is why loops between the rays come in families of six (every one found does; a loop that a turn or a swap carries onto itself would make a smaller family, and none turned up). What it loses is every symmetry that involves negation. On the ordinary number line "the + 1 breaks the symmetry between positive and negative". Here the same break leaves the three signs standing.

### 4.3 The game on a pair

**[proved here]** Take a number in two-sign form, m of one sign and b of another. A step never brings in the third sign. Proof: the only case that adds the third sign is "both odd". Adding one of the third sign is the same as taking one away from each of the other two (because one of each cancels). Both counts are odd, so at least 1, and 3m − 1 and 3b − 1 stay positive.

So the whole rule is a game on a pair of whole numbers (m, b):

| m | b | m becomes | b becomes |
|---|---|---|---|
| even | even | m/2 | b/2 |
| odd | even | (3m + 1)/2 | 3b/2 |
| even | odd | 3m/2 | (3b + 1)/2 |
| odd | odd | (3m − 1)/2 | (3b − 1)/2 |

**[checked for m, b < 160 and all three pairs of signs]**

- **b = 0** is the Collatz map on m. That edge is the conjecture.
- **m = b** is 3x − 1. The diagonal is the mirror problem.
- Everything else is in between, and the plane is three copies of this quarter-plane, one for each pair of signs.

This is the clearest thing the pleccative frame gives. That the two problems are one is old: on the ordinary number line, 3x + 1 applied to the negative numbers is 3x − 1. What the pair game adds is the ground in between. The conjecture is the edge and its mirror is the diagonal of one game, and the "+ 1" and the "− 1" are the same move seen from different places.

### 4.4 Why almost everything off the rays appears to grow

In the pair game your size is multiplied by 3/2 whenever *either* number is odd. That is three cases in four. You are halved only when both are even.

**[measured, 200 random starts near 10¹⁰, 3,000 steps each]** The four parity cases occur 25.0%, 25.0%, 24.8% and 25.1% of the time. The size grows by a factor e^0.1307 per step on average. The count ¾·ln(3/2) − ¼·ln 2 gives 0.1308. For the ordinary map the same count is ½·ln(3/2) − ½·ln 2 = −0.1438: there, shrinking wins.

**[checked]** All 7,110,108 non-zero starting points of size at most 1400:

| Where the start is | Starts | Fall into a loop | Pass 3 · 10¹⁸ |
|---|---|---|---|
| on one of the six rays | 8,400 | 8,400 | 0 |
| between the rays | 7,101,708 | 48,420 (0.68%) | 7,053,288 (99.32%) |

The share that escapes depends on the window: 88.1% between the rays for sizes up to 60, 99.3% up to 1400. (The README of `scripts/eisenstein_rules/` quotes 79% "off the line". Neither I nor the reviewer could reproduce that figure with any window tried. In a 121 × 121 box, the window `family_b.py` uses, 88.9% of the starts off the three lines escape.)

**[open]** "Passes 3 · 10¹⁸" is not "grows forever". No single orbit here is proved to diverge. The same is true of 5x + 1.

On a ray only two of the four parity cases can happen (the partner is 0, which is even), so the count is the ordinary one and shrinking wins. **The Collatz conjecture, in this frame, is a statement about the rays only**: the thin edges where a number has one sign and so only one kind of odd.

### 4.5 The loops, and why they sit at commas

[[Lean Attack on Collatz]] §1 describes a Collatz loop as a circle of fifths that closes. An odd step multiplies by about 3/2, a fifth up. An even step halves, an octave down. After k steps with s odd ones you are back where you started only if the small nudges, the "+ 1"s, make up exactly the comma 2^k / 3^s. The **carry** of a pattern of odd and even steps is the total of its nudges, each one multiplied by 3 for every odd step that comes after it and by 2 for every step that came before it. Going once round the pattern sends z to (3^s·z + carry) / 2^k, so the pattern closes into a loop of whole numbers exactly when the gap 2^k − 3^s divides its carry.

**[proved here, the standard argument]** The same holds with three signs. Going once round a loop,

2^k / 3^s = product over the odd steps of (1 + u/(3z)).

Each factor is within 1/(3·|z|) of 1, so the smallest odd member of the loop has size at most (s / |k·ln 2 − s·ln 3| + 1)/3. **A loop with a given number of steps cannot hide among large numbers.** The script uses that bound to certify the list below: for every pair (k, s) with k ≤ 83 the bound is under 1400, so the loop has a member inside the window that was searched, and in 83 steps a number of size 1400 cannot grow past the point where the search calls it an escape (a step multiplies the size by at most 3/2, plus a half).

In the pair game the nudge on each number, at each fifth, is one of three things: **+1 (the fifth is stretched), 0 (pure), or −1 (narrowed)**, depending on which of the two numbers is odd. In the ordinary integers every fifth is stretched. In the mirror every fifth is narrowed. The three-sign game is the one where a circle may mix them.

**[checked; complete for loops of at most 83 steps]** Every loop is counted separately. A loop between the rays, its two turns and the swaps of those make a family of six, and all six are counted:

| Steps, fifths | Comma | Loops on the six rays | Loops between the rays | On the ordinary number line (positive and negative) |
|---|---|---|---|---|
| 1, 1 | the fifth, 3/2 | 3 (school −1) | 0 | −1 |
| 2, 1 | the fourth, 4/3 | 3 (1 → 2 → 1) | 0 | 1 → 2 → 1 |
| 3, 2 | the whole tone, 9/8 | 3 (through school −5) | **6** | through −5 |
| 8, 5 | the limma, 256/243 | 0 | **12** | none (`no_cycle_in_cell_8_5`) |
| 11, 7 | the apotome, 2187/2048 | 3 (through school −17) | 0 | through −17 |
| 19, 12 | the Pythagorean comma | 0 | **78** | none |
| 65, 41 | the comma of 41 fifths | 0 | 0 | none |
| every other pair up to 83 steps | | 0 | 0 | none |
| 84, 53 | Mercator's comma | 0 | **at least 6** (list not complete) | none (mirror checked to 9,000) |

The smallest loop between the rays, in two-sign form: (1, 3) → (1, 4) → (2, 6) → (1, 3). Two fifths and one octave. The first number's fifths are narrowed then stretched; the second number's are narrowed then pure.

A limma loop: (2, 5) → (3, 8) → (5, 12) → (8, 18) → (4, 9) → (6, 14) → (3, 7) → (4, 10) → (2, 5).

What the table says:

1. **Every loop found between the rays sits at a best approximation of the fifth by octaves**: 2 fifths, 5, 12, 53. These are the continued-fraction convergents 3/2, 8/5, 19/12, 84/53 of log₂ 3, the same list that gives the pentatonic scale, the twelve-note scale and the 53-note scale. The one convergent in range with no loop is 65/41.
2. **The limma closes.** The Lean development proves the ordinary integers cannot close the five-fifth circle: with every fifth stretched, no whole numbers make the product come out. With every fifth narrowed the product is on the wrong side of 1. With a mix of stretched, pure and narrowed fifths it closes in 12 ways.
3. **The Pythagorean comma closes in 78 ways**, and in none on the ordinary number line, positive or negative (no pattern of 12 odd steps among 19 has a carry divisible by 7153 = 3¹² − 2¹⁹; checked over all 50,388 patterns).

**Why three signs make room, as a count. [measured against a heuristic]** A loop is a pattern (which steps are odd, and of which kind) whose carry is divisible by the gap 2^k − 3^s. With three signs there are C(k, s)·3^s patterns, and divisibility is two conditions (the carry has a part for each sign, and the three parts must agree modulo the gap). So a coin-flip estimate of the number of loops is C(k, s)·3^s / (gap²·k). In the ordinary integers it is C(k, s) / (gap·k).

| Steps, fifths | Coin-flip estimate, three signs | Found | Coin-flip estimate, integers | Found |
|---|---|---|---|---|
| 3, 2 | 9 | 9 (exact: the gap is 1, every pattern closes) | 1 | 1 |
| 5, 3 | 2.2 | 0 | 0.40 | 0 |
| 8, 5 | 10.1 | 12 | 0.54 | 0 |
| 11, 7 | 3.4 | 3 | 0.22 | 1 |
| 19, 12 | 27.5 | 78 | 0.37 | 0 |
| 27, 17 | 1.6 | 0 | 0.06 | 0 |
| 46, 29 | 0.9 | 0 | 0.02 | 0 |
| 65, 41 | 1.3 | 0 | 0.01 | 0 |
| 84, 53 | 13.3 | at least 6 | 0.03 | 0 |

The estimate is only meaningful near a comma, where the gap is small. It gets the size right and the detail wrong.

**[checked]** The count of closing patterns can be made exactly, without searching for loops at all: 96 = 8 × 12 at the limma and 1,482 = 19 × 78 at the Pythagorean comma, the same as the census.

**[open]** The 78 at the Pythagorean comma is about three times the estimate (13 families of 6 against an expected 4.6; if families turned up independently at the coin-flip rate, that many would happen about once in a thousand tries). I did not find out why. The gap there is 7153 = 23 × 311. Of the 26,778,249,108 patterns, the carries agree modulo 23 for 50,638,971 (1.0004 times a coin-flip count) and modulo 311 for 271,890 (0.98 times). Each condition alone is as common as chance. Both hold together for 1,482, against 523 by the coin-flip count. The excess is entirely in how the two conditions combine.

For later commas the estimate falls quickly: about 4 · 10⁻⁶ at 485 steps (306 fifths). So the heuristic says the list of loops between the rays is probably finite and nearly all found. That is a guess, not a result.

## 5. The roots-of-unity work, re-read

### 5.1 A character is a sign pattern

**[known]** Modulo a prime p, a character gives each number one of n "signs" (the n-th roots of unity) in such a way that the sign of a product is the product of the signs. With n = 2 that is the Legendre symbol: every number is a square or a non-square. With n = 3 it is a cubic character, and it exists exactly for the primes p ≡ 1 (mod 3). Those are the same primes modulo which a third sign exists at all, meaning a number ω with ω³ = 1, ω ≠ 1.

So the character work in [[The Multiplicative Picture]] and in the generations note was already about numbers with n signs. What the characters do not have is addition. The pleccative idea is the attempt to make the signs add as well, and §2 is what that costs.

### 5.2 The exact eigenvalue needs an even number of signs

Two words first. The **one-step operator** modulo p is the table that says where one Collatz step sends each of the p residues (half of each residue goes down the "halve" branch and half down the "triple, add 1, halve" branch). Its **eigenvalues** are the rates at which patterns fade when the step is repeated: size 1 means never, size ½ means halved every step.

**[known in the repo]** The theorem of the generations note: for every character χ with χ(3) = −1, the number −½·χ(2) is an eigenvalue of the one-step operator of 3x + 1 modulo p. It comes from a cancellation 1 + χ(3) = 0 at the point where the two branches of the rule meet.

**[proved here, one line]** A character with three signs can never have χ(3) = −1, because −1 is not a cube root of unity. More generally χ(3) = −1 needs a character with an even number of signs: 2, 4, 6 and so on. (At p = 37 the characters that do it have four signs.) So the hypothesis of the theorem already rules out three. The three-sign cancellation would be 1 + ω + ω² = 0 and needs three branches to meet.

The three-sign rule does have three odd branches, so I looked. **[checked, the 37 primes p ≡ 1 mod 3 below 400]**

- The one-step operator of the three-sign rule commutes with multiplying by ω, so it splits into three sign sectors. Negation swaps it with the operator of the mirror rule.
- The ordinary operator has an eigenvalue of size exactly ½ at each of the 31 primes where some character has χ(3) = −1, and at none of the other 6. The mirror 3x − 1 has it at the same 31. The cousin 5x + 1 has one at only 2 of the 25 primes where some character has χ(5) = −1: the theorem is special to the multiplier 3.
- The three-sign operator has no eigenvalue of size exactly ½ at any of the 37. (Two primes, 37 and 43, have one of size exactly ¼. I did not pursue them.)
- **[measured]** One step mixes faster with three signs: the second-largest eigenvalue has median size 0.481, against 0.699 for the ordinary rule. Four branches instead of two.

No three-sign counterpart of the theorem was found. One reason to expect none: the three odd branches differ by fixed amounts and never land on the same point, so a three-term cancellation has nowhere to happen. That is a reason, not a proof.

### 5.3 A three-signed Liouville function

The Liouville function gives a number + or − by the parity of its number of prime factors. The three-signed version turns the sign one notch for each prime factor: L₃(n) = ω^Ω(n).

[[Liouville Across a Step]] measured that the two-signed function across k Collatz steps averages to (−1)^k / 2^k, and proved it conditionally. The three-signed law should be ω^k / 2^k, by the same argument: on multiples of 2^k the map just removes k factors of 2, which turns the sign k notches exactly, and on everything else the signs before and after should be unrelated.

**[measured, all n below 2²² = 4,194,304]** Average of L₃(n) times the conjugate of L₃(T^k n). The conjugate of a sign is the sign turned the other way (ω and ω² change places), so the product is "how many notches the sign moved". The entries are points in the plane, written a + bi: a is the part along the + ray and b the part at right angles to it. In that notation ω = −0.5 + 0.866i.

| k | Target ω^k / 2^k | 3x + 1 | 3x − 1 | 5x + 1 |
|---|---|---|---|---|
| 1 | −0.2500 + 0.4330i | −0.2486 + 0.4324i | −0.2492 + 0.4330i | −0.2498 + 0.4324i |
| 2 | −0.1250 − 0.2165i | −0.1228 − 0.2157i | −0.1231 − 0.2164i | −0.1241 − 0.2163i |
| 3 | 0.1250 | 0.1259 + 0.0006i | 0.1262 + 0.0005i | |
| 4 | −0.0313 + 0.0541i | −0.0298 + 0.0542i | −0.0296 + 0.0540i | |

**[checked]** On the multiples of 2^k the product is exactly ω^k, for every map and every k in the table.

Two honest remarks.

- **It converges slowly.** The distance from the target at k = 1 is 0.0015 at 2²², and it shrinks more slowly than 1/√N. That is expected: the average of L₃ itself only decays like (ln N)^−1·⁵ (**[known]**, Selberg–Delange; measured 0.029 at 2²², and the product with (ln N)^1.5 creeps from 1.51 at 2¹² to 1.71 at 2²²). Three signs cancel worse than two.
- **[not derived]** For each fixed k the law in logarithmic average should follow from Tao's 2016 theorem on two-point correlations of multiplicative functions. I did not write the reduction out, so treat that as expected, not established. In plain average it is measured only.

**The law is the same for 3x + 1, 3x − 1 and 5x + 1.** It carries no information about the conjecture, for the same reason as the two-signed law.

## 6. The three tests

Every statement in this note was put to the tests the repository uses for any claimed progress.

| Test | Result |
|---|---|
| **The mirror, 3x − 1.** Does the statement tell 3x + 1 from 3x − 1? | No. The frame *contains* the mirror: it is the diagonal of the pair game and the opposite ray of each sign. The symmetry, the growth between the rays, the Liouville law and the exact eigenvalue of §5.2 are identical for the mirror rule. |
| **The cousin, 5x + 1.** | No, with one exception. "Multiply by 5, add the unit, halve" has the same three-sign symmetry and is 5x + 1 on the rays (checked). The Liouville law is the same. The exception is the exact eigenvalue of §5.2, which does tell 3 from 5. It fails the mirror test instead. |
| **No finite stage.** Is anything here more than a finite computation? | The census and the loop list are finite. The two short proofs (§4.2, §4.3) are about the rule's shape, not about where orbits go. |

## 7. What this gives, and what it does not

**It does not** prove anything about the Collatz conjecture, and it does not make the problem easier. A proof would have to use that a number is exactly on a sign ray, and nothing in the three-sign frame singles the ray out beyond "the partner is zero".

**It does not** show that the meme's own arithmetic is useful here. With "bigger wins" the third sign is a spare copy of the mirror problem.

**It does** give these:

1. The link the owner suspected is real and exact at the level of multiplication: the three signs are the cube roots of unity, and the well-behaved three-signed whole numbers are the Eisenstein integers the repo already works with.
2. One picture for the conjecture and its mirror: the game on a pair, with Collatz on the edge and 3x − 1 on the diagonal (§4.3).
3. A reason, in one line, why the lattice version grows off the rays in nearly every case tried: three kinds of odd (§4.4).
4. A complete list of the loops of the three-sign game up to 83 steps, all at musical commas, including the limma that the integers provably cannot close (§4.5). This is a fact about a neighbouring system. It does not explain why the integers have no loop there. By the coin-flip count the integers were only expected to have about half a loop at the limma and a third of one at the Pythagorean comma, so having none needs no special reason.
5. A remark on the generations theorem: its hypothesis already forces an even number of signs, and it is special to the multiplier 3 (§5.2).

**Open.**

- Why 78 loops at the Pythagorean comma, three times the coin-flip count.
- Whether the 84-step family is alone. Certifying that case needs a window of radius 8,461, about 36 times the area searched here, and numbers too large for the fast 64-bit search used here.
- Whether any orbit between the rays is unbounded. Nobody can prove it for a single one.
- What Penn's video actually defines. If it differs from §2, the sections that depend on it are §2 and §3 only.

## 8. Prior art

- **Eisenstein integers**: G. Eisenstein, 1844. **Polysign numbers**: T. Golden, as cited in the multisign paper; not read directly.
- **Multisign algebra**: Aliaga-Rojas, Landero-Sepúlveda, Inostroza-Ponta, arXiv 2512.05421. Abstract and main definitions read.
- **3x + 1 on the Gaussian integers**: Joseph 1998; cycles of it, Kucinski 2000. Both as cited in `scripts/eisenstein_rules/README.md`; not re-read here. The loop census of §4.5 is the Eisenstein counterpart of Kucinski's and should be assumed to be of the same kind, not new in idea.
- **Family B, multiplier 3**: this repository, `scripts/eisenstein_rules/`.
- **Loops and approximations of log₂ 3**: the product formula is the classical one (in Lean here as `tempered_fifths_close`).
- **Selberg–Delange** for the average of ω^Ω(n); **Tao 2016**, *The logarithmically averaged Chowla and Elliott conjectures for two-point correlations*.

## 9. Reproduce

```
.venv/Scripts/python.exe -X utf8 scripts/pleccative/pleccative.py        # a few minutes, about 1.5 GB of memory
.venv/Scripts/python.exe -m pytest tests/test_pleccative.py -q
```

`--radius 400` runs the census in about 15 seconds and certifies the loops of at most 64 steps.
