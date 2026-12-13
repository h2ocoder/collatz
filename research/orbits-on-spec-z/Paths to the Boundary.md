---
tags: [spec-z, 2-adic, trees, parity-map, boundary, cycles, divergence]
status: verified
created: 2026-12-13
---

# Paths to the Boundary (S18)

**Prompt (from the author, 13 December).** A link to a page titled "Paths to the boundary", with: "The image on that page reminds me of the primes and their periodicity. Could we model the path they're talking about as a Collatz path or something like it? Does the Collatz orbit have properties that could make it similar to the path they mention?"

**Answer.** Yes, as a picture. The page draws nested arches over nested intervals of a line, and a path that crosses one arch after another on its way down to a point of the line. Take an arch to be the set of numbers that share their first k steps of odd and even. Then every Collatz orbit is such a path, one arch for each step, and no two numbers have the same path. This is **Known** (Terras 1976), and it is the tree at the prime 2 that [[Three Points]] already uses. The match is with the picture, not with the page's construction: the page cuts its line at points chosen from its set, one new cut at each level, and says that halving again and again would fail. The path of a number ends at a point of the line that records its whole orbit, and the conjecture becomes a statement about where paths end: every positive whole number ends at a third.

That is as far as the similarity goes. The page's claimed theorem says which sets of end points are possible for some function, and it sets out to build a function for any set of the right type. Even if its proof holds, it puts no constraint on a function that is already given. Nothing here is a step toward the conjecture.

![[results/s18_paths_to_the_boundary.png]]

## 1. What the page says — Claimed (the page); read, not checked

The page presents a proposed solution to both parts of Problem 1 of T. J. Kaczynski's 1967 dissertation *Boundary Functions*. It is dated 13 December 2026 and hosted on a ChatGPT site. By its own account it was developed with ChatGPT, checked by AI agents, and has not been peer reviewed or formally verified. Its footer reads "Proof draft for independent review", and its LaTeX source says: "It makes no claim that the result has not appeared elsewhere." According to the page, Kaczynski's 1969 paper already has the version in which the function may take the value infinity; the claim here is for ordinary real values. We read the page and its source and checked no step of the proof.

- **The question.** A function f is continuous on the upper half-plane. At which points x of the boundary line does f have a limit along at least one path that ends at x?
- **The claim.** Any set of a certain type can be exactly that set of points. The type is: a countable intersection of countable unions of closed sets. The limits can be prescribed too, within a stated class of functions.
- **The construction.** Cut the line by one new point at each level, so that one interval splits into two. Over each interval draw two curves, one at half the height of the other, with heights shrinking by a factor of four from level to level. A path that reaches a boundary point x that is not a cut point must cross both curves over the interval that holds x, at every level from some level on. The page calls this the crossing lemma. Its argument is the intermediate value theorem: a continuous curve cannot get from above a curve to below it without meeting it. The function takes a value a on the upper curve and a + b on the lower one. The gap b tends to 0 along x exactly when x is in the chosen set. So at a chosen point a path can be built along which f settles, and at every other point every path keeps meeting values that stay apart.

The page does not mention trees, primes, 2-adic numbers or Collatz. It rules out cutting the line into halves again and again: "A fixed dyadic grid would allow a bad point to be a persistent endpoint."

## 2. The same picture from the Collatz map — Known; Verified

Nested intervals with an arch over each form a tree. On the page one interval splits in two at each level and the others carry on unchanged; in ours every arch splits in two at every level. On the page the hard part is making free paths in the plane behave like paths in that tree. Ours is a tree to begin with.

- **Arches.** Level k has 2^k arches. An arch is the set of numbers whose first k steps follow one pattern of odd and even. Under it sit two arches that add one more step: even on the left, odd on the right.
- **Paths.** A number is in exactly one arch at each level, and the arches are nested. So the number traces a path downward, one arch for each step of its orbit.
- **A symmetry of the tree.** The numbers in one arch at level k are all the numbers with the same last k binary digits, and each of the 2^k patterns occurs for exactly one such class (Terras 1976). So passing from "the digits of n" to "the pattern of its orbit" moves arches to arches and keeps every nest. **Verified** for 3x + 1, 3x − 1 and 5x + 1 at every level up to 12, and on every pair of the 1,024 classes at level 10 (1,048,576 ordered pairs for each map: two numbers share exactly j digits if and only if their orbits share exactly j steps of pattern).
- **A step is a zoom.** The path of T(n) is the path of n with its first arch removed. This holds by the definition of the pattern. In the literature it is put this way: after the relabelling of the last bullet, the map becomes "delete the first digit" (**Known**: Lagarias 1985; Bernstein and Lagarias 1996). The script checks it for |n| ≤ 2000 as a test of the code.

[[Three Points]] has this tree, with the half-plane and a second tree for the prime 3 beside it. What is added here is the single orbit followed all the way down, and where it ends.

## 3. Where the paths end — Known; Verified

The path of n ends at the point whose binary digits are the parities of the whole orbit: the first step in the units place, the second in the twos place, and so on without end. Call it the **end** of n. A binary number with endless digits to the left is a 2-adic number. When the digits repeat it is a fraction, in the same way that 0.333… is one: a pattern of length e gives the denominator 2^e − 1 before any cancelling. (No cancelling occurs for the loops in the table.)

| Orbit | Pattern of odd (1) and even (0) | End |
|---|---|---:|
| 1 under 3x + 1 | 1, 0 repeating | −1/3 |
| 2 under 3x + 1 | 0, 1 repeating | −2/3 |
| 3 under 3x + 1 | 1, 1, 0, 0, then 0, 1 repeating | −23/3 |
| 27 under 3x + 1 | 69 steps, then 0, 1 repeating | a third (numerator of 21 digits) |
| 1 under 3x − 1 | 1 for ever | −1 |
| 5 under 3x − 1 | 1, 1, 0 repeating | −3/7 |
| 10 under 3x − 1 | 0, 1, 1 repeating | −6/7 |
| 17 under 3x − 1 | a pattern of length 11, repeating | −239/2047 |
| 1 under 5x + 1 | a pattern of length 5, repeating | −3/31 |
| 13 under 5x + 1 | a pattern of length 7, repeating | −7/127 |
| 7 under 5x + 1 | no repeat found: the orbit passes 10^30 | not decided |

The minus signs are those of sums with endless digits: 1 + 4 + 16 + … = −1/3 there, as 1 + 2 + 4 + … = −1. The figure places the same end on the line from 0 to 1 by reading the digits after a binary point instead. So in the figure 1 lands at 0.1010… = 2/3, 10 under 3x − 1 lands at 0.011011… = 3/7, and 27 lands at about 0.8725. Those positions are for drawing only; the fractions in the table are the ends.

**Verified** for every starting number from 1 to 20,000, each fraction checked against the first 64 parities of the orbit:

| Map | Ends |
|---|---|
| 3x + 1 | all 20,000 are thirds |
| 3x − 1 | 6,502 whole numbers (the orbit reaches the fixed point 1), 6,451 sevenths (the loop through 5), 7,047 with denominator 2047 (the loop through 17) |
| 5x + 1 | 385 with denominator 31, 736 with denominator 127, and 18,879 not decided |

**The dictionary**, for a whole number n under 3x + 1:

- **It ends at a third exactly when it reaches 1.** If the orbit reaches 1 → 2 → 1, the digits end in 1, 0 repeating, which is a third. Conversely a third has digits that end in 1, 0 repeating. From that point the orbit has the same pattern as the orbit of 1 or of 2, and no two numbers have the same pattern. **Proved here** in those lines; **Verified** for |n| ≤ 3000. The statement itself is **Known** (Lagarias 1985, from memory).
- **It ends at another fraction exactly when it falls into another loop or a fixed point.** **Known**: a whole number whose pattern repeats is following one fixed map over and over, and a whole number can do that only by sitting on that map's loop.
- **It ends at a point that is not a fraction exactly when the orbit never repeats.** For a whole number that means it runs away.

The Lean files split the conjecture into two halves: `NoCycle` (no loop other than 1 → 2 → 1) and `Bounded` (no orbit grows without limit). In this picture `NoCycle` says that no positive whole number ends at a fraction that is not a third, and `Bounded` says that no positive whole number ends off the fractions. (A positive whole number cannot end at a whole number under 3x + 1: that would need a pattern that ends all even or all odd, which means reaching 0 or −1.) The second statement is a case of an open conjecture of Lagarias (1985), the Periodicity Conjecture: every fraction with an odd denominator ends at a fraction. The other direction is **Known**: a path that ends at a fraction started at one.

[[Primes as Closed Orbits]], section 9, listed the numbers c/(2^e − 3^s) whose pattern repeats from the first step, 2^e of them for each length e. In this picture they are the paths that zoom onto themselves.

## 4. Where the similarity stops

1. **The page's claimed theorem is about what is possible.** For any set of the right type it claims to construct a function. It is silent about a function that is already given, and ours is given.
2. **On a tree its question is an old theorem.** This is our reading. A function on the tree is a sequence of functions on the boundary: the k-th one reads the value at the arch of level k. Every path to a boundary point passes through every arch above that point from some level on, so "a limit along some path" is "the sequence converges". The points where a sequence of continuous functions converges always form a set of the page's type, and every set of that type arises this way (**Known**: Hahn 1919, Sierpiński 1921; from memory). A function read off the tree at level k sees only the first k steps, which is no restriction: every continuous function on the boundary is as close as you like to one of those. What the page adds is the crossing lemma, which is meant to make the half-plane behave like a tree.
3. **The type of a set cannot see the whole numbers in it.** The whole numbers can be listed one after another, so their ends are a countable set of points. Every countable set has the page's type, and adding or removing countably many points never changes whether a set has it (**Known**; a short argument). So the type cannot tell "all thirds" from anything else.
4. **The page's line is not our boundary.** On the ordinary line a cut point stays the end point of an interval at every later level. That is why the page chooses its cuts inside its set and treats them separately, and why it says a fixed halving grid would fail. The boundary of our tree is the 2-adic numbers, where no point is an end point of an arch. Drawn on the line from 0 to 1, as in the figure, our arches are the halving grid the page rules out, and two different ends such as 0111… and 1000… land on one point of the line. No two whole numbers do. Two different patterns land on one point only as a pair …0111… and …1000…. The second has a one in it and ends in all zeros. A whole number whose pattern ends in all zeros must reach 0; for all three maps only 0 steps to 0; and the pattern of 0 has no one in it. So the second pattern of such a pair never belongs to a whole number (**Proved here** in those lines; **Verified** for every start from −3000 to 3000 whose end was decided).
5. **The mirror.** The end of n under 3x − 1 is the end of −n under 3x + 1 (**Known**; **Verified** for n up to 20,000). The tree and its paths are the same for the two maps. The positive whole numbers of one are the negative whole numbers of the other, and the boundary keeps no record of which of its points are positive whole numbers. That is information about ordinary size.
6. **The cousin.** 5x + 1 is a symmetry of the same tree. Its paths end at 31sts and 127ths, and for most starting numbers we could not decide where.
7. **No finite level decides anything.** At every level the numbers 0 to 2^k − 1 land one in each arch, for all three maps (**Verified** at levels 4, 8 and 12). The page has the same feature: whether a point is in the chosen set is decided by whether the gap b tends to 0, which no single level shows.

## 5. The primes — Known; the link to the page is an Analogy

An arch at level k, seen on the ordinary number line, is a periodic set: every 2^k-th number. So the picture is made of periodic combs, as the author saw. They are all combs of one prime. Their periods 2, 4, 8, … divide one another, which is why the arches nest. The periods of different primes do not nest. Every second number and every third number cross at every sixth, and that crossing pattern is the sieve.

One prime gives a tree. Combs of different primes cross, so together they do not form one tree; for two primes the object [[Three Points]] uses is a pair of trees, one for each prime, with every number having a place in both. A Collatz orbit walks down the tree of the prime 2 as it halves, and what the multiplications by 3 write down lives in the tree of the prime 3 ([[Three Points]]). The page's picture is the first of these alone.

## What this gives

- **A picture.** An orbit is a path down the tree of the prime 2, one arch for each step. A loop is a path that zooms onto itself. The conjecture says where the paths of the positive whole numbers end.
- **No step toward the conjecture.** Every statement above holds for 3x − 1 with n replaced by −n.
- **Nothing new.** The tree, the symmetry, the zoom and the dictionary are in the literature. The reading of the page against them is ours.

## The −1 test

It passes in full, by item 5 of section 4.

## Prior art

Terras 1976 (the pattern of the first k steps depends on the last k digits, one to one). Lagarias 1985 (the parity map on the 2-adic integers, the conjecture as a statement about its values, the Periodicity Conjecture; the last two **from memory**; the statement of the Periodicity Conjecture and that it rules out runaway whole numbers were confirmed in search summaries of the arXiv papers listed under Sources). Bernstein 1994 and Bernstein–Lagarias 1996 (the inverse map and its formula). Kaczynski 1967 and 1969 for the boundary problem, as the page cites them; we did not read them.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s18_paths_to_the_boundary.py     # seven seconds
```

It writes `results/s18_paths_to_the_boundary.json` and the figure. The script checks its own results as it runs; like the other scripts of this vault it has no separate test file.

## Sources

- "Paths to the boundary · Kaczynski's Problem 1", https://paths-to-the-boundary.gravity42.chatgpt.site/ and its LaTeX source `Problem-1.tex` on the same site (13 December 2026). Read through a fetch that returned the text; the hero figure was read from the source's drawing code.
- R. Terras, *A stopping time problem on the positive integers*, Acta Arith. 30 (1976). J. C. Lagarias, *The 3x + 1 problem and its generalizations*, Amer. Math. Monthly 92 (1985). D. J. Bernstein, *A non-iterative 2-adic statement of the 3N + 1 conjecture*, Proc. Amer. Math. Soc. 121 (1994). References **from memory**, not looked up.
- H. Hahn, *Über die Menge der Konvergenzpunkte einer Funktionenfolge*, Arch. Math. Phys. 28 (1919); W. Sierpiński, *Sur l'ensemble des points de convergence d'une suite de fonctions continues*, Fund. Math. 2 (1921). **From memory**, not looked up.
- D. J. Bernstein and J. C. Lagarias, *The 3x + 1 conjugacy map*, Canad. J. Math. 48 (1996), https://dept.math.lsa.umich.edu/~lagarias/doc/bernstein.pdf. Search summary only.
- *Parity sequences of the 3x+1 map on the 2-adic integers and Euclidean embedding*, arXiv:1805.00133; *The 3x+1 Periodicity Conjecture in R*, arXiv:2101.12747; *Pseudoperiodicity and the 3x+1 Conjugacy Function*, arXiv:1102.5547. Found by a web search for the statements of the conjugacy and of the Periodicity Conjecture. Search summaries only; the papers were not read.
- T. J. Kaczynski, *Boundary Functions*, PhD dissertation, University of Michigan (1967); *Boundary functions and sets of curvilinear convergence for continuous functions*, Trans. Amer. Math. Soc. 141 (1969). As cited by the page.
