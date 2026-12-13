---
tags: [spec-z, arithmetic-topology, deninger, foliations, witt-vectors, carries, cycles]
status: verified
created: 2026-12-13
---

# Primes as Closed Orbits (S17)

**Prompt (from the author, 13 December).** "This seems highly relevant as well", with a link to C. Deninger, *Primes, knots and periodic orbits* (arXiv:2301.11643, January 2023). It came a day after the author wrote that recent research keeps pointing at an intuition of years ago, that we may already have all the tools.

**Answer.** The paper is the mainstream form of the picture this thread has been drawing, written by one of the people who built it: the whole numbers pictured as a three-dimensional space, each prime as a closed loop in it, and a flow that runs round the loop of p in time log p. That picture is an analogy by the paper's own account. The space Deninger has actually built is infinite-dimensional, and he writes that it is not yet well understood even for the whole numbers.

It does not support "all the tools". Its author writes that the space he has built "does not know enough about the addition", and that the repair he knows at one prime has no known counterpart for the whole numbers. The paper does not mention Collatz.

Our own remark (**Analogy**): a Collatz step is two multiplications and one addition. In the paper's ring the atom of 3n + 1 is not the sum of the atoms of 3n and 1, and for single binary digits that same mismatch is the carry bit (**Known**). The mismatch is equally there for polynomials over F₂, where the twin problem of S3 is easy. So by itself it does not locate the difficulty.

Script: `scripts/s17_primes_as_closed_orbits.py`. Numbers: `results/s17_primes_as_closed_orbits.json`.

What was read: all sixteen pages of the paper. It is a survey. Its proofs are in other papers (mainly Deninger, *Dynamical systems for arithmetic schemes*, arXiv:1807.06400), which were not read.

## 1. What the paper says — Known (the paper); its sections 2 and 3 are analogies by its own account, its section 4 has theorems

**Primes as knots (its section 2).** In a precise technical sense the whole numbers behave like a space of dimension 3 and a prime like a circle inside it. Two primes then "link" as two loops of string do. For two different odd primes p and l, at least one of which leaves remainder 1 on division by 4, "p is a square modulo l" plays the part of "the loops wind round each other an even number of times", and the old law that p is a square modulo l exactly when l is a square modulo p becomes the fact that linking is mutual. Three primes can be linked like the Borromean rings, no two of them linked and the three inseparable: 5, 41 and 61. The paper credits this to Mazur, Mumford, Morishita and others.

**Primes as loops of a flow (its section 3).** This section describes what a space with a current would look like if the primes were its loops. No such three-dimensional space is known, and the paper calls the question whether a natural one exists "quite old". In the picture, each prime is a loop the current runs round, the lap of p takes time log p, and ordinary size, the "point at infinity" of S2, is a place where the current stands still. The evidence is a formula. For any fraction f, the exponents of the primes in f, each multiplied by log p, add up to the logarithm of the size of f. A formula of the same form holds for flows on three-dimensional spaces cut into sheets, with lap times in place of the log p.

With this dictionary the classical formula that ties the primes to the zeros of the zeta function has a twin for flows. One side lists frequencies and the other side lists lap times. A guitar does the same thing: the lengths of the strings on one side, the notes they sound on the other. The paper is frank that the twin is not exact. On an ordinary smooth space the frequencies come out on the wrong line, which a more broken-up kind of space can repair. And in a second respect the analogies "are not perfect": "We are missing a fundamental 'twist'".

**The space he actually builds (its section 4).** Deninger constructs a first space with a flow for the whole numbers. In it a number becomes a function, and the construction respects multiplication: the function of m·n is the product of the two functions. The space is infinite-dimensional, not three-dimensional, and he writes that even for the whole numbers "we do not have a satisfactory understanding of that space". After a provisional condition on its points, which he calls "admissible", the loops that belong to the prime p have length log p (his Theorem 4.2), and they come in whole families, not one loop for each prime. He writes that these systems "have some but by no means all of the properties that we expect" and calls them "a first but important step".

He says twice that the space falls short on addition, and a third time that the repair is a condition about addition which he cannot yet state for the whole numbers.

- In general the system "has too many periodic orbits", because the space "does not know enough about the addition".
- For a related space built by Kucharczyk and Scholze, a missing family of relations is, he writes, "an indication" that it and his own space "do not encode enough information about the additive structure".
- Over the p-adic integers, one prime at a time, he knows the repair: the points of the space are given by multiplicative maps, and these must become additive after reduction modulo p. The repaired system is tied to a central object of modern number theory, the Fargues–Fontaine curve. For the whole numbers "it is still unclear what the right analogue is".

These statements are about addition as such. The first is made "in general", not specially for the whole numbers, and the bases he allows include ones where addition has no carries.

## 2. What this thread already had

- **Primes as knots.** S4 used the same dictionary, citing Mazur and Morishita: the dropping class of a prime is a function of that prime's Frobenius in the tower branched at 2, which in the knot picture is how the prime winds round 2 (S4 labels the knot reading an Analogy).
- **Carries.** S3: for the polynomial twin of the 3x + 1 map over F₂, where addition has no carries, every orbit reaches 1 by a two-line argument (**Known**: Hicks, Mullen, Yucas and Zavislak 2008; from memory, as in S3). S3 puts the difficulty of the whole-number problem at the point at infinity: addition carries, and the lengths log 2 and log 3 do not fit. S6 noted that the constructions that stand in for a Frobenius on the whole numbers, Witt vectors among them, start from this defect (from memory, as in S6).
- **Three points.** S2: the map touches the points 2, 3 and infinity, and nothing else. S1 already had the formula of section 1 above: the exponents of the primes in n, times log p, add up to log n.
- **Closed orbits of a flow as knots.** S15 met them in another flow (the Lorenz knots).

What Deninger adds is reading log p as a lap time, a space in which a number is a function, and a plain statement by its builder of what that space does not yet do.

## 3. A number has two faces in his ring — Known; Verified

The ring is the *rational Witt vectors*. Its elements are series in a letter t that begin with 1, and **the sum of two elements is the product of the two series**. A whole number a appears in it in two ways.

| | the atom | the count |
|---|---|---|
| what it is | 1 − a·t | (1 − t)^a: the element "one", added a times |
| products | the atom of a·b is the product of the atoms | the count of a·b is the product of the counts |
| sums | the atom of a + b is **not** the sum of the atoms | the count of a + b is the sum of the counts |
| its shadows | a, a², a³, a⁴, … | a, a, a, a, … |
| the number 2 | 1 − 2t | 1 − 2t + t² |

Every element has a list of *shadows* (the textbook name is ghost components). Sums of elements add the shadows and products multiply them, place by place. The first shadow is the number itself, and there the two faces agree. They are the same element only when a is 0 or 1. For every other a they already differ in the second shadow, a² against a. (**Known**: Witt vectors; Almkvist 1974 for this ring. **Verified** for a from −6 to 6 and eight shadows.)

The counts are the ordinary whole numbers sitting inside the ring. Deninger's space is built from the atoms, and that is the sense in which it knows multiplication better than addition.

**Our reading, not checked against arXiv:1807.06400.** Take a point of the space of his Theorem 4.1 (he calls it almost the typical leaf of his system) that lies over a prime p. There the number n takes the value χ(n), where χ is a character modulo p: a dial that multiplication turns by a fixed angle. (It is the part, on the numbers modulo p, of a character of a larger field.) A number divisible by p takes the value 0. Points that lie over no prime carry other multiplicative functions. The ordinary point is one of them, and there the value of n is n. This comes from his Theorem 4.1 and the lines before his equation (11); the paper does not write the formula out.

Those dials are the coordinates of [[The Multiplicative Picture]] in the openai-math-results thread. There, for p ≥ 5 and one Collatz step averaged over the two parities, halving and tripling turn each dial and leave it alone. Every entry of the step's matrix between two different non-trivial dials has size exactly 1/(2√p), and without the + 1 those entries are zero (**Proved here** and **Verified** in that note).

## 4. Where the atoms fail to add — Verified; the link to the carry is Known for single digits and an Analogy for a step

Add two atoms in the ring, that is, multiply the two series. As series,

> (1 − a·t)(1 − b·t) = (1 − (a + b)·t) + a·b·t²

The first bracket on the right is the atom of a + b. The leftover is a·b·t². For a Collatz step the pieces are 3n and 1:

| map | the pieces, added in the ring | the atom of the result | leftover, as series |
|---|---|---|---|
| 3x + 1 | (1 − 3n·t)(1 − t) = 1 − (3n + 1)·t + 3n·t² | 1 − (3n + 1)·t | 3n·t² |
| 3x − 1 | (1 − 3n·t)(1 + t) = 1 − (3n − 1)·t − 3n·t² | 1 − (3n − 1)·t | −3n·t² |
| 5x + 1 | (1 − 5n·t)(1 − t) = 1 − (5n + 1)·t + 5n·t² | 1 − (5n + 1)·t | 5n·t² |

For n = 7: the pieces give 1 − 22t + 21t², and the atom of 22 is 1 − 22t. (**Verified** for odd n below 200.)

So multiplying by 3 and halving are operations on atoms, and adding 1 is not. That much is exact. Four cautions about reading more into it.

- **For single digits the leftover is the carry.** For a and b equal to 0 or 1, a·b is 1 exactly when both are 1, which is the carry of binary addition. Up to a convention of sign it is the first correction term of Witt-vector addition (**Known**; S3 quoted the classical statement behind it, that the 2-adic integers are the Witt vectors of the field with two elements).
- **For a step it is not the binary carry.** Adding 1 to 21 makes one carry and adding 1 to 3 makes two, while the leftovers are 21 and 3. Calling the leftover of a step "the carry" is an **Analogy** taken from the case of single digits.
- **"One term" is a way of writing, not a fact about the ring.** Subtracting coefficients is not an operation of the ring. Inside the ring, the gap between the pieces 21 and 1 and the number 22 is the series 1 + 21t² + 462t³ + 10164t⁴ + …, with shadows 0, −42, −1386, …, none of them zero after the first (**Verified** for eight shadows and odd n below 200; for every later shadow it is the binomial theorem).
- **The same leftover is there where the problem is easy.** For polynomials over F₂ the same line of algebra gives the leftover (x + 1)·f·t² for the twin of S3, and there addition has no carries and every orbit reaches 1 (**Verified** for the identity; the twin is **Known**). So the leftover does not track the carry and does not locate the difficulty.

[[Tensor Geometry]] in the openai-math-results thread reached a related point on 13 December: with one slot for each binary digit, the tables of 3x + 1 and 3x − 1 differ by at most one carried bit. There the carry is that of negating a number in binary.

## 5. Through the atoms, a number is the list of its powers — Known; Verified

The shadows of the atom of n are n, n², n³, …. A step of the map acts on that list.

- **Halving** multiplies the k-th power by 1/2^k. Each power keeps to itself.
- **The odd step** makes each new power from the old power of the same degree and all the lower ones, with the binomial coefficients: ((3n + 1)/2)² = 1/4 + (3/2)·n + (9/4)·n².
- **The mirror.** The matrix of 3x − 1 is the matrix of 3x + 1 after the change of sign n^k → (−1)^k·n^k. Entry for entry the two have the same size.

The first two rows are the 2 × 2 block of the chain in [[Tensor Geometry]] (with 1 and n in the other order), and the larger matrix is what that block does to the powers 1, n, n², …. (**Known**: the binomial theorem. **Verified** on 9,576 steps of real orbits, powers up to the sixth, with the rows computed a second way by repeated multiplication.) So this is the second encoding of the tensor note again, and it is blind to the sign of the 1 for the same reason.

## 6. The loops of 2 and 3 — Known

In the paper the loop of 2 has length log 2 = 0.693 and the loop of 3 has length log 3 = 1.099. Take a cycle of the short map (n/2 for even n, (3n + 1)/2 for odd n) with e halvings and s odd steps, other than the cycle 0. The fraction 2^e / 3^s is exactly the product of (1 + 1/(3n)) over the odd members n of the cycle (for 3x − 1: of (1 − 1/(3n))). In the arithmetic of lap times: e·log 2 and s·log 3 differ by exactly what the + 1s add.

| cycle | map | halvings e | odd steps s | 2^e / 3^s | e·log 2 − s·log 3 |
|---|---|---:|---:|---:|---:|
| 1, 2 | 3x + 1 | 2 | 1 | 4/3 | +0.288 |
| −1 | 3x + 1 | 1 | 1 | 2/3 | −0.405 |
| −5, −7, −10 | 3x + 1 | 3 | 2 | 8/9 | −0.118 |
| −17, … (11 members) | 3x + 1 | 11 | 7 | 2048/2187 | −0.066 |
| −1, −2 | 3x − 1 | 2 | 1 | 4/3 | +0.288 |
| 1 | 3x − 1 | 1 | 1 | 2/3 | −0.405 |
| 5, 7, 10 | 3x − 1 | 3 | 2 | 8/9 | −0.118 |
| 17, … (11 members) | 3x − 1 | 11 | 7 | 2048/2187 | −0.066 |

(**Verified** exactly, as fractions.) This is the product form of the cycle equation, which is **Known**. S14 and the Lean library (`cycle_equation`: n·(2^k − 3^s) = c, the constant of the word; the library calls it `carry`, and it is not a binary carry) have the sum form; the product form comes from multiplying T(m)/m round the cycle. S2 wrote its left-hand side as the product formula for the number 3^s / 2^e and called it "bookkeeping, not a constraint". That caveat applies here. A cycle among large numbers needs the two total lap times to agree very closely, and how closely they can is what the results of Baker and Rhin bound.

**A caution (Analogy).** A Collatz orbit is not a path of Deninger's flow. His loop of p closes because raising to the p-th power is a symmetry at p. The scale of his flow is multiplied by p along the loop, but that scale is a coordinate of its own and not the size of a number in an orbit. What carries over is the arithmetic of the lap times. We did not find a way to draw an orbit in his space.

## 7. The three tests

- **The −1 test.** S17 passes in full. Sections 1, 3, 5 and 6 are the same for 3x − 1: the same loops, lengths and dials, the same matrices up to a sign, and the cycle table mirrors line for line under n → −n. The leftover of section 4 mirrors too: the leftover of 3x − 1 at n is the leftover of 3x + 1 at −n (**Verified**). Both leads of section 9 come out the same for the two maps. On the p-adic numbers 3x − 1 is 3x + 1 with every number renamed n → −n, and the renaming keeps all p-adic distances (**Known**). What separates the two problems is which p-adic numbers are positive whole numbers, a matter of ordinary size. Whether Deninger's repaired system at a prime could tell the two maps apart was not examined.
- **The cousin test.** For 5x + 1 the leftover is 5n·t² and the loop of 5 takes the place of the loop of 3. Nothing here separates 5x + 1 from 3x + 1.
- **No finite stage.** Nothing here speaks about all orbits or all cycles.

## 8. What this does and does not give

- **It gives the intuition good company (Analogy).** "Numbers are shadows of a shape, and the primes are loops in it" is a research programme with theorems, built over many years by Deninger and others. For the whole numbers his construction "interprets numbers" as "highly non-trivial" continuous functions on an infinite-dimensional space.
- **What it says it falls short on is addition.** The space exists for multiplication. Its builder says it does not know enough about addition over the whole numbers. Collatz mixes the two, and S3 recalls that for the twin without carries the problem is easy. So the paper does not say the tools are all here. It also does not say that the missing piece, once found, would reach Collatz: that link is our **Analogy**.
- **It gives no statement about Collatz.** The paper does not mention the problem, and we derived nothing about orbits or cycles from it.
- **A question worth keeping (Analogy).** How would a shape built from multiplication prove something about adding 1, when its builder says the shape does not know enough about addition, and the twin without carries is easy?

## 9. Two leads, followed — Dead end; Known

Both were listed as open when this note was first written, and both were worked the same day.

**The relation that stands for a + b = 1 (Dead end; Known: the tame symbol is trivial on every pair of fractions that adds up to 1; Verified here as a check of the code).** Deninger takes the absence of the Steinberg relations as "an indication" that the additive structure is not encoded enough. A Steinberg relation is the rule that a pair (a, b) with a + b = 1 counts for nothing. An odd Collatz step is such a pair: −3n and 3n + 1. For fractions the rule is tested at each odd prime by a number called the tame symbol of the pair (**Known**: Tate's description of K₂ of the rationals; from memory). The prime 2 has a symbol of its own, which was not computed here.

For any pair of fractions that adds up to 1 every one of these symbols is trivial. That is the textbook lemma that lets the symbols be used at all, and it has nothing to do with Collatz. For a Collatz step the reason at each prime is the fact behind S1's remark that n and 3n + 1 share no prime: 3n + 1 leaves remainder 1 at every prime of 3n, and −3n leaves remainder 1 at every prime of 3n + 1. So the relation holds for every n and puts no condition on an orbit. It holds equally for 3x − 1 (the pair 3n and 1 − 3n) and for 5x + 1 (the pair −5n and 5n + 1).

| pair | adds up to | symbols at odd primes, odd n below 2000 | not trivial |
|---|---:|---:|---:|
| −3n and 3n + 1 (3x + 1) | 1 | 4,023 | 0 |
| 3n and 1 − 3n (3x − 1) | 1 | 4,020 | 0 |
| −5n and 5n + 1 (5x + 1) | 1 | 4,332 | 0 |
| −3n and 3n + 2 (a control) | 2 | 4,188 | 3,930 |

So the relations whose absence the paper takes as "an indication" are ones that a Collatz step satisfies automatically, for all three maps, as does every pair of fractions that adds up to 1. They cannot tell + 1 from − 1. The paper's remark is about a coarser version of the rule, with fractions as coefficients. Imposed with those coefficients, the rule makes every pair of fractions count for nothing, the control pair included (**Known**: K₂ of the rationals is a torsion group, Tate; from memory). So in that version there is nothing left to test for fractions; the symbols in the table test the finer version.

**A flow with a 2-adic direction (Known; nothing new).** The paper notes that the frequencies wanted "can be achieved if" the space is allowed the local structure "(totally disconnected) × (3-dimensional ball)" (Leichtnam). The 2-adic integers are totally disconnected, and on them the Collatz map is conjugate to a shift (**Known**: Lagarias 1985, Bernstein 1994; from memory). The plainest thing of this sort that Collatz gives is the shift run at a fixed pace, each step of the short map taking, say, time log 2 (nothing forces that choice). It has the totally disconnected factor of Leichtnam's structure and none of the rest: one direction of flow where he has a three-dimensional ball, no sheets, and it runs forward only, because the map is two-to-one.

Its closed orbits are known exactly. For every repeating pattern of even and odd steps there is exactly one 2-adic number that follows it, 2^e numbers for patterns of length e. They are the fixed points x = c/(2^e − 3^s) of S2, which S14 calls loops (**Known**: Böhm and Sontacchi 1978, Lagarias 1990, as credited in the Lean library). For 5x + 1 the bottom is 2^e − 5^s, by the same line of algebra. Rotating a pattern moves along the same loop. The count is the same for 3x − 1, for 5x + 1 and for any shift on two symbols (**Verified** for e up to 12, all three maps):

| pattern length e | numbers that repeat | whole numbers among them, 3x + 1 | 3x − 1 | 5x + 1 |
|---:|---:|---:|---:|---:|
| 1 | 2 | 2 | 2 | 1 |
| 2 | 4 | 4 | 4 | 3 |
| 3 | 8 | 5 | 5 | 1 |
| 5 | 32 | 2 | 2 | 6 |
| 7 | 128 | 2 | 2 | 15 |
| 11 | 2,048 | 13 | 13 | 1 |
| 12 | 4,096 | 7 | 7 | 3 |

(The whole numbers counted include 0 and the negative ones, and a pattern length also counts the loops of every length that divides it. The full table is in the results file.) Up to e = 12 the only positive whole numbers for 3x + 1 are 1 and 2; for 3x − 1 they are 1, the loop of 5 and the loop of 17; for 5x + 1 the loop of 1 at e = 5 and the loops of 13 and 17 at e = 7. At e = 3 for 3x + 1 the eight numbers are 0, −1, 1/5, 2/5, 4/5, −5, −7 and −10. Which of them are whole is a question about the other primes (does 2^e − 3^s divide c). Which of the whole ones are positive is the question about ordinary size again. The shift answers neither.

## Sources

C. Deninger, *Primes, knots and periodic orbits*, arXiv:2301.11643 (2023), read in full. Named in it and not read here: Deninger, *Dynamical systems for arithmetic schemes*, arXiv:1807.06400; Kucharczyk and Scholze, *Topological realisations of absolute Galois groups* (2018); Almkvist, *The Grothendieck ring of the category of endomorphisms* (1974); Morishita, *Knots and Primes* (2012); Leichtnam, *Scaling group flow and Lefschetz trace formula for laminated spaces with p-adic transversal* (2007); Kopei, *A remark on a relation between foliations and number theory* (2006).
