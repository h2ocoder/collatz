---
tags: [research, tensors, asymptotic-spectrum, directed-graphs, tree, mirror]
status: verified
created: 2026-12-13
---

# The connected spectrum

Part of [[00 Index|OpenAI's maths results against this repo]]. The paper read here is not OpenAI's. It belongs to the same theory as [[Tensor Geometry]] and refers to OpenAI's bound of 9/4 for matrix multiplication.

**The question.** The repo owner sent the abstract of Vrana and Zuiddam, "The asymptotic spectrum of tensors is connected" (arXiv:2611.34664, version 1, 25 November 2026), with the remark: "This seems like it could be a shadow of our Collatz directed tree." The paper states, with a proof we did not check, that a certain space is in one piece, with every point joined by a path to a few base points. The Collatz conjecture says the graph of the map is in one piece, with every number joined by a path to 1.

**The short answer.**

1. The two statements share a picture. They do not share a mechanism. In the paper the points are measuring rules, and a path is a gradual blend of one rule into another. Nothing follows arrows and no map is repeated.
2. The hunch that trees and directed graphs are in the paper is right. Its section 6.1 turns families of cuts into trees, and its section 7.2 applies the method to directed graphs. A finite piece of the Collatz graph is a directed graph, so the paper's rules can be applied to it as it stands.
3. Applied to it, the rules of that section erase the tree (**Proved here**, on paper). Every one of them gives a piece the number of its points that are not on a loop, plus what it gives to each bare loop. Whether the points form one tree, a thousand trees or no tree at all changes nothing. This is a statement about the paper's rules for directed graphs. Other ways of setting up such rules exist and were not examined.
4. On the numbers 1 to 1000, with the map written the short way (halving straight after an odd step), every rule gives 3x + 1 exactly 999. No rule gives 3x − 1 less than 998 or more than 1000, or 5x + 1 less than 997 or more than 1000, and the top of each range is reached (**Proved here**). By the paper's Corollary 7.9 (**Claimed**) the bottom and every value in between are reached too. So the ranges differ, and the whole difference is the loops already inside the piece. The rules cannot exclude a loop that has not been found, and an orbit that runs away looks to them like loose points.
5. On the digit tensor of [[Tensor Geometry]], the base points of the paper give 2 for every slot and for all three maps. The differences found there sit in groups of slots, which is what the paper's trees organise. For three steps, with each parity grouped with its digit into a table of three points, 3x + 1 has the single value 2 and 3x − 1 has every value from 2 to 4.
6. The multiplication tables in this theory are tables of operations with no carrying inside them, such as multiplying polynomials. Whole numbers multiplied digit by digit, before any carrying, give the same table. That is our remark (**Analogy**), not the paper's.

Nothing here is a step toward the conjecture.

**Status of the paper.** A preprint, not refereed. Its statements are labelled **Claimed (Vrana–Zuiddam)** below. We read pages 1 to 12, 27, 41 to 44, 53 to 59 and the reference list, and checked no proof. The paper states that language models helped with details of the proofs and that the authors verified the content. It does not mention Collatz, and no map is iterated in it.

## What the paper says

A **measuring rule** (the paper's term is spectral point) gives every object of a family a number that is not negative, so that:

- two objects side by side get the sum of their numbers;
- the product of two objects gets the product of their numbers;
- an object that can be turned into another by the allowed changes never gets the larger number;
- m loose, unrelated units get m.

For tensors the simplest rules are the **flattening ranks**: set one slot against all the others and count the independent rows of the matrix this gives. The set of all rules is the **asymptotic spectrum**. Strassen showed in the 1980s that it decides which tensors can be turned into which, in the long run, and so it holds the answer to how fast matrices can be multiplied. Nobody has a list of all the rules. The paper's introduction: "it is not known how to construct all. Indeed, if the current constructions gave all spectral points of 3-tensors, then ω = 2 and the asymptotic rank conjecture would hold." (ω is the exponent in the cost of multiplying matrices.)

The main theorem (their Theorem 1.1, **Claimed (Vrana–Zuiddam)**):

> "For every i ∈ [k] and every f ∈ Δ, there is a path in Δ from f to R_i. For every complex k-tensor s, the set {f(s) : f ∈ Δ} is a closed interval. Moreover, Δ is contractible."

Here Δ is the set of rules, f is any rule and R_i is the flattening rank of slot i. The path is written out. On a class of well-behaved tensors it is f^(1−t) · R_i^t with t going from 0 to 1: a weighted geometric mean of the two rules (multiply the two values together, each raised to its weight). The work of the paper is to show that this blend extends to a rule on every tensor.

In guitar terms (**Analogy**): two pickups and a blend knob. The paper's claim is that every position of the knob is a legitimate pickup, so any sound can be faded into the bridge pickup without a gap.

What the authors want it for: when the values of the rules at a tensor fill an interval with no gaps, weak-looking relations between tensors turn into bounds on the cost of matrix multiplication. Their second figure shows a relation that would push the exponent below 9/4 this way. No such relation is given. For the matrix multiplication tensor itself the interval was already known (Strassen 1988, as the paper says on its page 5). What the paper adds is the interval for every tensor.

## Why the resemblance stops at the picture

The paper's first figure shows a blob with arrows all flowing into one point. A drawing of the Collatz tree looks the same.

| | The paper | Collatz |
|---|---|---|
| The points | measuring rules | whole numbers |
| A path | a continuous blend, with a knob t from 0 to 1 | a chain of steps of one fixed map |
| Direction | none: a path can be walked both ways | one way |
| Why the points are joined | the blend of any rule with a flattening rank is again a rule | not known; this is the conjecture |
| The same statement for 3x − 1 | there is no map in it to change | false (**Known**): its graph on the positive numbers is in at least three pieces, around 1, around 5 and around 17 |

Two remarks, both **Analogy**.

- **Sliding is not stepping.** On a fretless string you can slide from any pitch to any other. That says nothing about whether you can get from every fret to the open string when the only moves allowed are "down an octave" and "up a fifth and a bit". The comma between twelve fifths and seven octaves is a fact about the second kind of question. The paper answers a question of the first kind.
- **One shadow, two hands.** If an object is in one piece, so is its shadow. The reverse fails: two hands held apart can cast a single shadow. So even with a dictionary from Collatz to the paper's space, "the shadow is connected" would not give "the object is connected".

The next section shows what the paper's rules do see of the Collatz graph.

## The Collatz graph inside the paper's section 7.2

Section 7.2 of the paper takes the measuring rules for finite directed graphs, a family set up by Wigderson and Zuiddam, and states that they too form one piece (their Corollary 7.9). Its conventions:

- A graph has arrows (u, v) between different points. A point that a map sends to itself gets no arrow.
- Side by side means two graphs drawn next to each other with no arrows between them.
- In the product of two graphs, a pair points to another pair when each coordinate either stays put or follows an arrow.
- A graph s can be turned into t when the points of s can be sent to points of t so that any two points not joined by an arrow from the first to the second go to two different points that are also not so joined.
- m points with no arrows are worth m.

Take any map and any finite set of numbers, and draw an arrow from n to its image when the image is another number of the set. Every point then has at most one arrow out. Call this a **piece**. Write N for its number of points, c for the number of loops of length two or more that lie inside it, and c₂ for the number of those of length exactly two.

> **Theorem.** For every measuring rule f of section 7.2 and every piece s:
>
> 1. f(s) is the number of points of s not on a loop, plus f of each loop taken alone. Deleting every arrow that is not on a loop changes no value.
> 2. A loop of length 2 is worth exactly 1. A loop of length L ≥ 3 is worth at least L − 1 and at most L.
> 3. So N − c ≤ f(s) ≤ N − c₂, and some rule reaches each end.

**Proved here**, on paper and not formalized, with one exception: that some rule reaches the bottom end N − c rests on the paper's Corollary 7.9, which we did not check. The proof has four steps.

- *Removing arrows never lowers a value.* With fewer arrows, more pairs are unjoined, so leaving every point where it is turns the graph with more arrows into the graph with fewer. Hence f(s) is at most f of the bare graph, the one with only the loop arrows kept.
- *The tree arrows cost nothing in the long run.* Give each point a height: the number of arrows from it to the first point that is on a loop or has no arrow out. A tree arrow lowers the height by one and a loop arrow keeps it at zero. In the n-th power, sort the points by the total of their n heights. Between two points with the same total, an arrow cannot have used a tree arrow in any coordinate. So inside one level the power of s and the power of the bare graph have the same arrows. There are at most n·h + 1 levels, with h the largest height, and the power of the bare graph can be turned into its levels laid side by side. Each level is a part of the power of s, so it is worth at most f(s)^n. That gives f(bare)^n ≤ (n·h + 1) · f(s)^n. Taking n-th roots and letting n grow gives f(bare) ≤ f(s).
- *Loops.* In a loop of two, the two points are joined both ways, and such a pair is worth one point. For a longer loop, remove one point: what is left is a path of L − 1 points, worth L − 1 by the step before, and a part is never worth more than the whole. L points are never worth more than L.
- *The ends.* No rule gives more than N − c₂: merge each loop of two into one point, and the piece can be turned into N − c₂ loose points. The paper gives rules that reach it: forget every one-way arrow and apply any rule for ordinary graphs (its page 58; that this gives a rule is a short check from the definitions, redone in review, and rules for ordinary graphs exist, Lovász's number being one, **Known**). On a piece that leaves c₂ separate edges and loose points, worth N − c₂. No rule gives less than N − c, by the two steps before. That some rule gives exactly N − c needs two more things. First, the largest arrow-free set in the n-th power has at most (N − c)^n points. Take the table with a 1 at (u, u) and a −1 at (u, image of u). It is zero wherever there is no arrow. Its rank, the number of its rows that are independent of each other, is N − c: the rows of each loop add up to zero, and that is the only relation. Now multiply n copies of the table together, one for each coordinate. On an arrow-free set the result is zero everywhere off the diagonal and not zero on it, so the set has at most as many points as the rank of the product, which is (N − c)^n. This is the argument of Haemers' bound. The count cannot be much smaller either. Remove one point from each loop. What is left has N − c points and no loop, and every arrow of the piece between two remaining points is still there and lowers the new height by one. So points of the n-th power whose coordinates are all remaining points, with the same total of new heights, have no arrow between them in either direction. There are (N − c)^n such points. There are at most n·h′ + 1 totals, with h′ the largest new height, so one of these sets has at least (N − c)^n / (n·h′ + 1) points. The largest arrow-free set therefore grows like (N − c)^n. Second, a duality theorem says the smallest value among all rules is the growth rate of that largest set (Strassen for tensors; Wigderson and Zuiddam in general, as the paper cites them). We take it for these graphs from the paper's Corollary 7.9 and did not check its conditions ourselves.

Known ingredients: the level argument is the middle-level construction of large antichains; the matrix argument is Haemers' bound (1979), used for the directed triangle by Calderbank, Frankl, Graham, Li and Shepp and by Blokhuis (1993) and for general directed graphs by Alon (1998) (the last three **from memory**, not looked up); covering a power by its levels is the paper's Lemma 7.1 with heights in place of letter counts. We did not search for the theorem itself. Each step is standard and it would be surprising if the statement were new.

**Verified** (`scripts/spectrum_connected.py`):

- The rank of that matrix is N − c on 30 pieces (three maps, two ways of writing the map, sizes 10 to 300), modulo 2 and modulo 1,000,003.
- The level statement holds on 112,145 ordered pairs of points in 20 cases: second or third powers of small graphs and of pieces of the three maps.
- By exhaustive search, the largest arrow-free set in small powers is at most (N − c)^n and at least the largest level after the loops are cut, which is itself at least the lower bound of the Labels table. For a bare loop of three it is 1, 3 and 4 in the first three powers, between the largest levels 1, 2 and 3 and the upper bounds 2, 4 and 8. For a path of three points it is 2, 4 and 8, between 1, 3 and 7 and 3, 9 and 27.

### The three maps

| Map, written the short way (halve straight after an odd step) | Loops inside 1..1000 | Every rule gives |
|---|---|---|
| 3x + 1 | 1 → 2 → 1 | exactly 999 |
| 3x − 1 | the loop through 5 (length 3) and the loop through 17 (length 11) | from 998 to 1000 |
| 5x + 1 | the loops through 1, 13 and 17 (lengths 5, 7 and 7) | from 997 to 1000 |

**Proved here**: no rule leaves these ranges, and the top of each range is reached. That the bottom is reached, and every value in between, is the paper's Corollary 7.9 (**Claimed (Vrana–Zuiddam)**).

Written the plain way (an odd step is 3n + 1 with no halving attached), the loop of 3x + 1 is 1 → 4 → 2 → 1 and has length three, so its range is 999 to 1000. For 3x − 1 the point 1, which the short form sends to itself, becomes the loop 1 → 2 → 1. The rules do not see a point that is sent to itself (it has no arrow, so it is a loose point), and they do see a loop of two. So the range of 3x − 1 moves from 998–1000 to 997–999. The number of cycles of each map, fixed points included, is the same in both forms. What the rules report depends on how the map is written down.

### What this means

- **The tree is what the rules cannot see.** Both sums in the theorem ignore how the points off the loops are joined. A million numbers that all flow to one point and a million numbers with no arrows between them get the same value from every rule. (With the loop 1 → 2 → 1 at the bottom, the first is worth one less.) The paper's theorem says its rules form one piece. It says nothing about our graph forming one piece, and by the theorem above those rules could not tell.
- **The mirror test.** The sets of values for 3x + 1 and 3x − 1 differ, and the whole difference is the list of loops inside the piece. (If the paper's Corollary 7.9 holds, some single rule gives both maps the same number, 999.) That list is the thing to be proved. The rules report it and do not constrain it.
- **The cousin test.** The same: 5x + 1 shows its three loops and nothing else.
- **The third test.** A finite piece holds no information about loops outside it. An orbit that ran away to infinity would never close a loop in any finite piece, so its numbers would count as loose points.

In guitar terms (**Analogy**): these rules hear a riff only when it comes back to its first note. A run that only ever moves toward the nut, however long and however it branches, is heard as so many separate notes.

## The digit tensor

[[Tensor Geometry]] writes k steps of a map as a table with one slot for each binary digit of the starting number and one for the parity of each step.

**Single slots.** The paper's base points are the flattening ranks of single slots. On our table every one of them is 2, for all three maps and k from 2 to 7 (**Verified**): each digit and each parity is 0 for exactly half the residues. Every weighted geometric mean of them is therefore 2. The quantum functionals, the rules that Christandl, Vrana and Zuiddam built from single slots (**Known**) and that the paper says it derives again, are at most that mean (the paper's Theorem 1.9, **Claimed**; for single slots this was known before, **from memory**). So they are at most 2 for all three maps. The points the paper connects everything to cannot tell the maps apart on this table.

**Three steps, each parity on its digit.** [[Tensor Geometry]] showed that three steps of 3x + 1 are exactly one bit shared by three points, and three steps of 3x − 1 are exactly two wires, one from the first point to the second and one from the second to the third. In the paper's terms:

| | Smallest value of any rule | Largest | In between |
|---|---:|---:|---|
| 3x + 1 | 2 | 2 | one value |
| 3x − 1 | 2 | 4 | every value: the paper's rule with weight w on the middle point gives 2^(1+w), which is 2.83 at w = ½ |
| 5x + 1 | 2 | 3 | every value, by the paper's Theorem 1.1 |

The ends are **Proved here** from the equivalences already verified. A shared bit is worth 2 under every rule. Two wires contain a shared bit, have rank 4 at the middle point and are a sum of four simple terms. The table of 5x + 1 contains a shared bit, has rank 3 at the middle point and is a sum of three simple terms (**Verified**; the three terms are the reviewer's). The formula 2^(1+w) is the paper's Corollary 6.15 applied to two wires, and "every value" for 5x + 1 is its Theorem 1.1 (both **Claimed (Vrana–Zuiddam)**). This is the same fact as "half the perimeter against two sides" in the price section of [[Tensor Geometry]], seen through a different family of rules: for 3x − 1 the middle digit has to hold two bits, and for 3x + 1 one.

**Where the paper's trees are.** Section 6.1: a family of cuts in which no two cross corresponds to a tree whose nodes are nested groups of slots. The paper states (**Claimed (Vrana–Zuiddam)**, their Theorem 1.9) that each such family gives a rule, and that this rule is the largest one that is at most the weighted geometric mean of the ranks across the cuts of the family. Our "past against future" cuts (the first j digits and parities against the rest) are nested, so they form such a family, and its tree is a single path. For five steps the ranks across them are:

| j | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| 3x + 1 | 2 | 3 | 4 | 2 |
| 3x − 1 | 2 | 4 | 5 | 2 |
| 5x + 1 | 2 | 3 | 3 | 2 |

**Verified.** The mirror pair differs by at most 1 at each cut, as [[Tensor Geometry]] proved for this family. The bound that the paper gives for its tree rule is a weighted geometric mean of these ranks. Between 3x + 1 and 3x − 1 it therefore changes by a factor of at most 4/3 here, the largest ratio of the two ranks at a cut. The rule itself was not computed.

The tree here is a tree of groups of slots, and the reader chooses it. It is not a tree of numbers. The nested groups "lowest digit, lowest two digits, lowest three" are the same for all three maps.

## Carries

The paper's Theorem 1.7 is about the tensors of polynomial multiplication, and the paper says of them: "The proof of ω ≤ 9/4 relies heavily on polynomial multiplication tensors".

Multiplying two polynomials is multiplying two numbers digit by digit and stopping before the carrying. **Verified** for four binary digits: feed the digits of x and y into the paper's tensor P and each output column counts the digit products that land there. Carry those counts up the columns and the result is x·y. Keep only whether each count is odd, and carry nothing, and the result is the carry-less product of [[Deleting the Carries]] in the Spec Z vault. The two agree for 161 of the 256 pairs.

A multiplication that is linear in each factor has a tensor of this kind. Multiplication of whole numbers, as a map from the digits of the two numbers to the digits of the product, is not linear in each factor, because of the carries. So it has no such tensor. Our digit tensor is a different thing: the graph of one map written out as a table.

The Spec Z vault records that the twin of 3x + 1 without carries is the easy one: there every orbit reaches 1 by a two-line argument (S3, [[Deleting the Carries]]; **Known**, Hicks, Mullen, Yucas and Zavislak 2008). That is not so for every multiplier: the carry-free twin of 5x + 1 has orbits that climb for ever (S11, [[Climbing Without Carries]]; **Known**, Matthews and Leigh 1987). The tensors of this theory sit on the side without carries. **Analogy**, ours. The paper says nothing about carries.

## What this does and does not give

- **It gives a precise answer to the question.** The paper's rules, applied to the Collatz graph by the paper's own section on directed graphs, see the number of points and the loops. They do not see the tree.
- **It gives no step toward `NoCycle` or `Bounded`.** The loop count is read off a finite piece, and runaway orbits are invisible.
- **Not examined.** The paper's rules for directed graphs come from one choice of product and of "can be turned into". Other choices exist (the paper's own section on hypergraphs uses one-to-one maps). Whether some choice keeps the tree is **open**; we have no evidence either way.
- **Not computed.** The paper's tree rule on the digit tensor beyond three steps.

## Labels

| Statement | Label |
|---|---|
| The set of measuring rules of complex tensors is in one piece, every rule joined by a path to each flattening rank; the values at a tensor fill a closed interval | Claimed (Vrana–Zuiddam), Theorem 1.1; statement read, proof not checked |
| The same for directed graphs | Claimed (Vrana–Zuiddam), Corollary 7.9 |
| Non-crossing families of cuts correspond to trees | Known (the paper cites Buneman 1971 and Semple–Steel 2003) |
| Every rule gives a piece its points off the loops plus the values of its bare loops | Proved here on paper, not formalized; the level statement Verified on 112,145 pairs |
| A loop of 2 is worth 1; a loop of L ≥ 3 is worth between L − 1 and L | Proved here on paper |
| N − c ≤ f(piece) ≤ N − c₂ for every rule f, and the top end is reached | Proved here on paper from Known ingredients (the level argument; the paper's rules that forget one-way arrows) |
| The largest arrow-free set in the n-th power of a piece has at most (N − c)^n points and at least (N − c)^n / (n·h′ + 1), where h′ is the largest height once one point has been removed from each loop | Proved here on paper (Haemers' bound; levels); the rank Verified on 30 pieces, both bounds on small powers. The first draft had h in place of h′, which is false for a bare loop of three; found in review |
| Some rule gives exactly N − c | From the line above and the duality theorem as the paper applies it to directed graphs (Corollary 7.9, Claimed (Vrana–Zuiddam); the paper's page 20 credits the duality itself to Wigderson and Zuiddam); its conditions not checked here |
| Every value between the ends is reached | Claimed (Vrana–Zuiddam), Corollary 7.9 |
| The loops of the three maps inside 1..10000, in both ways of writing the map | Verified; the loops are Known |
| Every single-slot flattening rank of the digit tensor is 2 | Verified, k = 2 to 7, three maps |
| Three steps, each parity grouped with its digit: 3x + 1 has the single value 2, 3x − 1 has smallest value 2 and largest 4, 5x + 1 has smallest 2 and largest 3 | Proved here from the equivalences Verified in [[Tensor Geometry]] and a three-term sum for 5x + 1 (Verified) |
| On two wires the paper's rule with weight w on the middle point gives 2^(1+w) | Claimed (Vrana–Zuiddam), Corollary 6.15 |
| Ranks across the nested cuts at five steps | Verified |
| The paper's polynomial tensor, read without carrying, is the carry-less product | Verified for four digits; Known |
| The tensors of this theory sit on the side without carries | Analogy, ours |
| 3x − 1 has at least three loops on the positive numbers, so its graph is in at least three pieces | Known |
| Some other family of rules for directed graphs keeps the tree | Open; not examined |

## How to rerun

```bash
.venv/Scripts/python.exe research/openai-math-results/scripts/spectrum_connected.py   # about two seconds
.venv/Scripts/python.exe -m pytest tests/test_openai_math_spectrum.py
```

## Sources

- P. Vrana and J. Zuiddam, *The asymptotic spectrum of tensors is connected*, arXiv:2611.34664v1 (25 November 2026). Read: pages 1–12, 27, 41–44, 53–59, references.
- A. Wigderson and J. Zuiddam, *Asymptotic spectra: Theory, applications, and extensions*, Bull. Amer. Math. Soc. 63 (2026): the rules for directed graphs and the duality theorem in general. As cited by the paper.
- V. Strassen, *The asymptotic spectrum of tensors*, J. Reine Angew. Math. 384 (1988): the duality theorem for tensors. As cited by the paper.
- W. Haemers, *On some problems of Lovász concerning the Shannon capacity of a graph*, IEEE Trans. Inform. Theory 25 (1979). From memory.
- L. Gargano, J. Körner and U. Vaccaro, *Qualitative independence and Sperner problems for directed graphs*, J. Combin. Theory Ser. A 61 (1992). As cited by the paper.
- A. Blokhuis, *On the Sperner capacity of the cyclic triangle* (1993); A. R. Calderbank, P. Frankl, R. L. Graham, W.-C. W. Li and L. A. Shepp, *The Sperner capacity of linear and nonlinear codes for the cyclic triangle* (1993); N. Alon, *On the capacity of digraphs* (1998). From memory.
