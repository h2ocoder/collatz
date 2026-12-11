---
tags: [spec-z, cycles, loops, periodic-points, stopping-circles, gaussian-integers, units, visual]
status: verified
created: 2026-12-11
---

# Drops Built From Loops (S14)

**Suggestion (from the author, after S13).** Perhaps we do not have the correct definition, or are not attaching the correct meaning to the loops. Maybe they are the unit shapes, with special properties. Start trying to build the drops from the loops.

**Answer.** It can be done, and exactly. A *loop* here is a number that a string of steps brings back to itself. The five known cycles are loops that are whole numbers. Every other string of steps has a loop too, and it is a fraction.

1. **The map is two loops.** Halving moves x halfway to 0. The odd step moves x away from −1, to 3/2 of the distance. 0 and −1 are the two simplest loops, and the "+ 1" is the distance between them.
2. **A drop is one loop and one ratio.** Every dropping word w has a loop x. Measured from x, the drop is n = x + 2^e·τ → d = x + 3^s·τ. The road is the neighbourhood of x at the prime 2, the landing road is its neighbourhood at the prime 3, and n drops because it is to the right of x.
3. **All the + 1s are in the loop.** The orbit of n along its dropping word is the loop's own lap plus (n − x) times a power of 3 over a power of 2. Panel (b): black = blue + orange, exactly.
4. **The loop is the unit of the circle picture.** The stopping circle of n is the circle of the loop 1 multiplied by one Gaussian integer, and that integer is (loop) + τ × (class). Every road is a line that starts at its loop (panel (c)).
5. **Four loops are whole numbers because their comma is a unit.** 2^e − 3^s = ±1 has four solutions, and they give 0, −1, the cycle 1 → 2 and the cycle of −5. The cycle of −17 is the only whole-number loop that is not forced.
6. **The loops 0, 1, −1 are zero and the units of Z.** The district of S7 and S10 is the number of steps n copies the loop −1. The angle on the dial of S10 measures the distance to the loop 1 or −1. Odd powers of a prime stay at one distance from −1; even powers wind round 1.

None of this is a proof, and all of it holds for 3x − 1. The loop of a word is not new: it is the rational periodic point of [[Periodic Point Proximity]] (September) and the rational cycle of [[Cycles as Temperaments]] (M2), and it is in [[Three Points]] (S2) and [[The Two Papers Seen From Three Points]] (S6). What this note adds is the reading: start from the loops and build the rest.

Script: `scripts/s14_drops_from_loops.py`. Numbers: `results/s14_drops_from_loops.json`.

![[results/s14_drops_from_loops.png]]

A word on the word. In [[Primes as Loops Around 2]] (S4) "loop" meant a prime, seen as a closed path in the analogy with knots. Here a loop is a cycle of the map. They are different things.

## 1. Two loops make the map — Known, elementary

T is the Terras map: x/2 for even x, (3x + 1)/2 for odd x.

- x/2 fixes 0 and halves the distance to it: x/2 = 0 + ½·(x − 0).
- (3x + 1)/2 fixes −1 and multiplies the distance to it by 3/2: (3x + 1)/2 = −1 + (3/2)·(x + 1).

So each half of the map is "stay on the line through your loop, change your distance to it by a fixed ratio". 0 is the loop of the word 0. −1 is the loop of the word 1: −1 → −1.

**The + 1 is the distance between the two loops — Proved here (one line).** Two such maps, about points p and q with ratios α and β, commute exactly when p = q. In general, doing them in one order and undoing them in the other leaves a shift by (1 − α)(1 − β)(p − q). For the two halves of T the shift is ¼ (checked in exact fractions). If both loops sat at one point there would be no shift, every word would be a multiplication, and there would be no carries. For 3x + q the second loop is at −q. Nothing else in the map knows about q.

This also says what S12's fraction was. The gear of [[Two Circles and a Gear]] turned by n/(n + 1). That is the distance from n to the loop 0, over its distance to the loop −1.

## 2. Every word is a pull or a push about its own loop — Known; in the repo since September

Take any string of steps w, with e steps of which s are odd. It acts as T_w(x) = (3^s·x + c_w)/2^e. Write D = 2^e − 3^s and call it the comma of the word. The loop of w is

    x_w = c_w / D,

the one number that w sends to itself (Böhm and Sontacchi 1978; Lagarias 1990). Then T_w(x) = x_w + (3^s/2^e)·(x − x_w). If 2^e > 3^s the word pulls everything towards its loop. If 3^s > 2^e it pushes everything away. Panel (a) shows four words as lines; the loop is where the line crosses the diagonal.

**A drop, measured from its loop.** For a dropping word, and a whole number n that follows it, put τ = (n − x_w)/2^e. Then

| | |
|---|---|
| the number | n = x_w + 2^e·τ |
| where it lands | d = x_w + 3^s·τ |
| the size of the drop | n − d = D·τ |
| the road | the whole numbers n with n ≡ x_w mod 2^e |
| the landing road | the whole numbers d with d ≡ x_w mod 3^s |
| whether it drops | d < n exactly when n > x_w |
| the constant of the word | c_w = D·x_w: the comma times the loop |

(Congruences with a fraction are meant in the usual way: the denominator D is odd and prime to 3.) So one fraction carries everything S2 attached to a word at the three places 2, 3 and ∞. S2 said this as "one motion, three axes"; the table is the same statement in the language of roads.

Checked on all 4,403 dropping words of odd numbers with at most 12 odd steps, four houses each (17,612 numbers).

| class | road | loop x_w | the drop |
|---|---|---|---|
| 1 (the even numbers) | 2t | 0 | n = 0 + 2τ → 0 + τ, τ = t |
| 3 | 1 + 4t | 1 | n = 1 + 4τ → 1 + 3τ, τ = t |
| 6 | 3 + 16t | 5/7 | n = 5/7 + 16τ → 5/7 + 9τ, τ = t + 1/7 |
| 8 | 11 + 32t | 23/5 | n = 23/5 + 32τ → 23/5 + 27τ, τ = t + 1/5 |
| 8 | 23 + 32t | 19/5 | τ = t + 3/5 |
| 96 | the road of 27 | 8.7253… | 27 → 23 |

The first row is the plainest case. The simplest drop is one lap of the trivial loop: a number 1 + 4t goes to 1 + 3t.

**Where the loops of the dropping words are.**

- *Above 0.7 — Proved here (two lines).* c_w is smallest when the odd steps come first, which gives c_w ≥ 3^s − 2^s. And D < 3^s, because a dropping word ends as soon as 2^e passes 3^s. So x_w > 1 − (2/3)^s, which is at least 19/27 from three odd steps on; the two shorter cases are x = 1 and x = 5/7.
- *Below the first house of the road — Verified, and a known open question.* For 4,402 of the 4,403 words, 0 < x_w < r, where r is the smallest positive number on the road. The one exception is the word 10, where x = r = 1. In terms of houses the loop sits at house number between −1 and 0: in the gap before the road begins. "Every dropping word has its loop below its first house" is Terras's coefficient stopping time conjecture in other words (see [[Orbits as Melodies, Classes as Scales]], where it is checked for every start up to 2²⁶).
- For these words the loops run from 5/7 to 24.54, with median 2.14. They are small numbers. [[Periodic Point Proximity]] measured the same thing as the shortfall x_w/n, and found 47, 63 and 27 at the top of the list.
- *The loop is the lowest point of its own lap — Verified on all 4,403 words; a case of M2's theorem.* Start at x_w and follow w with fractions. Every value on the way is above x_w. So a dropping word is a pulling loop read from its lowest point. [[Cycles as Temperaments]] proved the general form: every loop on the pulling side is, in one way, a chain of dropping words.

**The loop of a chain — Proved here (one line), checked on 3,000 pairs.** If u and v are words with ratios ρ_u, ρ_v, the loop of "u then v" is

    x_uv = [ ρ_v·(1 − ρ_u)·x_u + (1 − ρ_v)·x_v ] / (1 − ρ_u·ρ_v).

The two weights add to 1. For dropping words both are positive, so the loop of a chain lies between the loops of its links. The orbit of n cut into dropping words (S13) is such a chain.

## 3. A drop is a lap of a loop plus a multiplication — Proved here (one line)

Let n follow the word w, and let L_0 = x_w, L_1, L_2, … be the lap of the loop: the values x_w takes when it is pushed through the same steps. After j steps, s_j of them odd,

    T^j(n) = L_j + (3^(s_j) / 2^j)·(n − x_w).

*Proof.* Both n and x_w go through the same j steps, which are one map of the form (3^(s_j)·x + c)/2^j. Subtract: the c cancels. ∎

The first term depends on the word alone. The second has no + 1 in it. So the loop is the part of the orbit that carries every + 1, and what is left of n is multiplied and nothing else.

Checked for every odd n from 3 to 19,999 at every step of its dropping word (59,371 steps). Panel (b) is n = 27: its word has 59 steps, its loop is x = 8.7253…, and the black curve is the sum of the blue and the orange at every step.

This is the sense in which a drop is built from a loop. It is also where the building stops being useful, and it is better to say so at once. The formula does not say which word n has. For a large n the orange part is nearly all of the orbit, and it knows the word only through its running count of odd steps. The loop decides only the small blue part.

## 4. The loop is the unit of the circle picture — Proved here (algebra)

S12 wrote the stopping circle of n as z_n·C₀, where z_n = (d − n) + d·i and C₀ is the circle on the diameter from 0 to 1. C₀ is not the stopping circle of any number. Turn it a quarter turn and it is.

**The definition for a loop.** The 2023 definition leaves the loops out, because a number on a cycle never goes below itself. Give a loop point y the natural destination: itself, after one lap. Its stopping point is then y·i, and its circle is the upright circle on the diameter from 0 to y·i. For the trivial loop, y = 1, call this circle U. It has diameter 1.

**Every stopping circle is U times a Gaussian integer.** Put w_n = d + (n − d)·i: the landing place as real part, the size of the drop as imaginary part. Then z_n = i·w_n and

    the stopping circle of n  =  w_n · U.

A number on a loop has w = y, a real number: its circle is U enlarged and not turned. Every other number turns U by an angle φ with tan φ = (n − d)/d, the drop as a fraction of the landing place. So "no turn" means "loop".

**The Gaussian integer is the loop plus τ times the class.** From §2,

    w_n = x_w + τ·κ,      κ = 3^s + D·i.

κ depends on the class alone. So along a road the numbers w_n are equally spaced on a line, and the line starts at the loop, on the real axis, at τ = 0. Panel (c) draws this for classes 3, 6 and 8: landing place across, size of the drop up. The dots are the numbers on the road. Each line begins at an open circle on the axis, and that is the loop. Roads of the same class are parallel.

In the same terms the circle of n is (the loop's circle) + τ × (the class circle), adding centres. The class turns U by the angle with tangent D/3^s: 18.4° for class 3 (1/3), 37.9° for class 6 (7/9), 10.5° for class 8 (5/27), 30.1° for class 11 (47/81), 3.1° for class 13 (13/243).

**Where the circle of n sits — Known as an identity (September), new as a picture.** Divide by n, as in S12, so that all circles pass through 0 and (−½, ½). The class circle is the member with d/n = 3^s/2^e. The loop circle U is the member with d/n = 1. The circle of n is between them, a fraction x_w/n of the way from the class circle to U:

    d/n = ρ + (1 − ρ)·(x_w / n),      ρ = 3^s / 2^e.

This is the identity of [[Periodic Point Proximity]], whose shortfall σ is x_w/n. Checked for the 9,999 odd numbers from 3 to 19,999.

Two things from S12 read more simply now. The discriminant −c² of the quadratic along a road is −(comma × loop)². And the y-intercept of the stopping line in S6 is the loop.

## 5. Which loops are whole numbers — Known, counted here

| loop | one lap | steps, odd steps | comma 2^e − 3^s | ratio | side |
|---|---|---|---|---|---|
| 0 | 0 | 1, 0 | 1 | 1/2 | pulls |
| −1 | 1 | 1, 1 | −1 | 3/2 | pushes |
| 1 → 2 | 10 | 2, 1 | 1 | 3/4 | pulls |
| −5 → −7 → −10 | 110 | 3, 2 | −1 | 9/8 | pushes |
| −17 and ten more | 11110111000 | 11, 7 | −139 | 2187/2048 | pushes |

**Four of the five are forced.** The loop is c_w/D. If the comma D is 1 or −1, the loop is a whole number whatever c_w is. That happens for (e, s) = (1, 0), (1, 1), (2, 1), (3, 2) and for no other pair: 2 − 1, 3 − 2, 4 − 3 and 9 − 8 are the only cases of a power of 2 and a power of 3 that differ by 1 (Levi ben Gerson, 1343; checked here for e up to 400). In those four cells every word has a whole-number loop: 1, 1, 2 and 3 words, which are the first four rows of the table. So these loops are units in a literal sense: their comma is a unit of Z. In music the four are the octave, the fifth, the fourth and the whole tone, 2:1, 3:2, 4:3, 9:8. They are also the first four convergents of log₂3, counting 1/0.

The repo had the one case 2² − 3 = 1 and the trivial cycle, in [[Literature - 3x+k Cycles and Divergence]]. The other three are the same remark with the other sign and with s = 0.

**The fifth is not forced.** In the cell (11, 7) the comma is −139. A loop there is a whole number only if 139 divides c_w. The cell has 30 necklaces, and for exactly one of them it does: c = 2363 = 139 × 17. (11, 7) is not a convergent of log₂3. It lies between the convergents 3/2 and 8/5: (3 + 8)/(2 + 5). M2 gave the musical reading: seven fifths that share out the apotome.

**Exhaustive, up to 22 steps — Verified, and far short of what is known.** Of the 8,388,606 words of 1 to 22 steps, 109 have a whole-number loop. 18 of them are not repeats of a shorter word, and they give 18 numbers: 0; 1, 2; −1; −5, −7, −10; and the eleven numbers of the cycle of −17. Nothing else. For positive cycles the literature goes immensely further (more than 7 × 10¹⁰ odd steps, as cited in the Literature note).

**A rough count — a heuristic, not a result.** If c_w were random, a necklace would have a whole-number loop one time in |D|. Size alone rules most cells out: going once round a whole-number cycle, 2^e/3^s is the product of (1 + 1/(3x)) over its odd members, and those are distinct odd numbers of size at least 3 (Eliahou's criterion, in the Literature note). The cells that are left hug the line 2^e = 3^s (panel (d)). Summing (necklaces)/|D| over them gives

| | expected, up to 22 steps | expected, all lengths | found up to 22 steps |
|---|---|---|---|
| pulling side (a positive cycle) | 1.12 | 1.32 | 0 |
| pushing side (a negative cycle) | 0.80 | 0.93 | 1: the cycle of −17 |

The largest terms are (8, 5), comma 13, 7 necklaces, 0.54; (5, 3), comma 5, 2 necklaces, 0.40; (19, 12), comma −7153, 2652 necklaces, 0.37; and (11, 7), 0.22. So one accident on the pushing side and none on the pulling side is about what chance would give. The count is the standard one for cycles and proves nothing.

**Sign and side.** A loop is positive exactly when its word pulls (c_w is positive, so the sign is the sign of the comma). So a positive whole number on a cycle of 3x + 1 sits on a pulling loop. The trivial cycle is one. The cycle half of the conjecture says the unit cell (2, 1) holds the only one.

## 6. The loops 0, 1 and −1, and the coordinates of S7 to S13

**Copying — Known (it is Terras's correspondence), stated for loops.** Let y be a loop point and n any whole number. Then n makes the same sequence of odd and even steps as y for exactly v₂(n − y) steps, where v₂ is the power of 2 in a number. While it does,

    T^j(n) = T^j(y) + (3^(s_j) / 2^j)·(n − y).

Checked for the 18 loop points against every n up to 4,096 (73,726 pairs).

**The district is a distance to the loop −1.** The district of S7 and S10 is a = v₂(n + 1): the number of steps for which n copies −1. The number of halvings of an even number is v₂(n): how long it copies 0.

**The angle is a distance to the loop 1 or −1 — Proved here (it is the definition), checked on 8,191 odd numbers.** S10 wrote an odd n as ±5^λ in the 2-adic numbers and called λ its angle. For n ≡ 1 mod 4 the number of steps n copies the loop 1 is 2 + v₂(λ). For n ≡ 3 mod 4 the number of steps it copies −1 is 2 + v₂(λ). So the dial of S10, S12 and S13 is centred on the two unit loops. Angle 0 is the loop itself, and "many 2s in the angle" means "close to the loop".

So three of the loops are exactly the three numbers that multiplication singles out: 0, and the two units 1 and −1. That is why the multiplicative coordinates of this thread kept turning out to be about the start of the orbit.

**The powers of a prime — lifting the exponent (Known), read for loops.** For odd p and odd k, v₂(p^k + 1) = v₂(p + 1) and v₂(p^k − 1) = v₂(p − 1). For even k, v₂(p^k − 1) = v₂(p² − 1) + v₂(k) − 1. Checked for 19,701 pairs (p, k).

- The odd powers of p all stay at the same distance from the loop −1. That is the district of S7.
- The even powers approach the loop 1, the closer the more 2s there are in k. In the 2-adic numbers p^(2^j) tends to 1, and 1 is the trivial loop.

**Corollary — Proved here, checked on 24,999 numbers and 6,272 even powers.** A number n ≡ 1 mod 4 begins with exactly ⌊v₂(n − 1)/2⌋ drops of class 3 in a row, one for each lap round the loop 1, and after them it stands at 1 + 3^L·(n − 1)/4^L. For n = p^k with k even, L = ⌊(v₂(p² − 1) + v₂(k) − 1)/2⌋. S7 said "even powers are in class 3". This says how many times in a row. For 3^(2^j) the number of steps copied is j + 2 (panel (e)). The longest run in the test was 7 laps, for 63^256.

**A caution about small numbers.** 27 copies the loop point −37 for 6 steps, then 47, four steps later on the same orbit, copies −17 for 6 steps. It looks like an explanation of 27. It is not: 28% of all numbers below 4,096 copy one of the 18 loop points for 6 steps or more, as chance predicts (18/64).

## 7. A number as a limit of loops — Known, stated for loops

Take the first j steps of the orbit of n as a word and let x_j be its loop: the fraction that would repeat those j steps for ever.

- *At the prime 2,* x_j agrees with n to j binary digits. So n is the 2-adic limit of its prefix loops. This is the inverse of the parity map (Lagarias 1985; Bernstein 1994, from memory).
- *In ordinary size,* if the orbit of n ends in the cycle 1, 2, then x_j closes in on that cycle: x_j − T^j(n) = (3^(s_j)/2^j)·(x_j − n), and the ratio tends to 0.

Checked for every n from 2 to 2,000: 60 prefixes for the first, and after 400 steps the prefix loop is within 2.3 × 10⁻¹⁸ of the cycle.

Panel (f) is n = 27. Its first 58 prefix loops are pushing loops, all between −6.79 and −1. The 59th is the first pulling loop, 8.7253, and that is the step at which 27 first drops. After that the loops close in on 1 and 2.

In this language the conjecture reads: for every positive n the prefix loops, which tend to n at the prime 2, tend to the trivial loop in ordinary size. This is a restatement and no more.

## A dictionary

| earlier in this thread | in terms of loops |
|---|---|
| the + 1 | the distance between the loops 0 and −1 |
| the district a = v₂(n + 1) (S7, S10) | how long n copies the loop −1 |
| the road, r mod 2^e (S10) | the neighbourhood of the word's loop at the prime 2 |
| the landing road, d₀ mod 3^s (S2, S10) | its neighbourhood at the prime 3 |
| the constant c_w | the comma times the loop |
| the house t (S10) | τ, counted from the loop; the drop is the comma times τ |
| the y-intercept of the stopping line (S6) | the loop |
| the base circle C₀ (S12) | a quarter turn of U, the circle of the loop 1 |
| the discriminant −c² (S12) | −(comma × loop)² |
| the shortfall σ (September) | how far the circle of n is from its class circle, towards U |
| the angle λ (S10, S12, S13) | closeness to the loop 1 or −1: copied for 2 + v₂(λ) steps |
| the fraction n/(n + 1) of the gear (S12) | distance to the loop 0 over distance to the loop −1 |
| the ends of the chains of S13: 1, and 1, 5, 17 for 3x − 1 | the positive whole-number loops |

## What is new here

- The reading of the two halves of the map as the loops 0 and −1, with the + 1 as the shift left over when they are done in the two orders. (Elementary. I have not seen it put this way, and did not search.)
- "Orbit = lap of the loop + a multiplication" (§3) as a statement about where the + 1s are.
- The circle U of the trivial loop as the base of the stopping circles, w_n = x_w + τκ, and "every road starts at its loop".
- The remark that four of the five whole-number loops are exactly the four solutions of 2^e − 3^s = ±1.
- The district and the angle as distances to the loops −1 and 1, and the count of opening class-3 drops of an even power.
- The bound x_w > 0.7.

The loop itself, "n drops exactly when n > x_w", the identity for d/n, the lowest-point property, the size criterion and the copying rule are all older, in the repo or in print.

## What this does not do

It does not say which loop a number is near. Every number is near loops: it is the 2-adic limit of them (§7), so nearness is no condition at all. The loops of the successive dropping words of an orbit are as unrelated as the words are, and the words are independent (S13). The formula of §3 moves every + 1 into the loop, but only after the word is known. The count in §5 is a heuristic.

## The −1 test

For 3x − 1 every loop is the mirror image: x_w becomes −x_w. The search to 22 steps finds the whole-number loops 0; 1; −1, −2; 5, 7, 10; and the eleven numbers of the cycle of 17. The unit cells are the same four and the accident is the same accident. Every identity in §1 to §4, §6 and §7 holds with the sign changed.

The mirror moves the two kinds of loop to opposite sides, and that separates the two ways a number can fail to drop.

- In 3x − 1 the positive whole-number loops 1, 5, 17 are pushing loops. A number on one has no dropping word at all. Every dropping word there has a negative loop, so every number that has one drops by more than its class ratio.
- In 3x + 1 the pushing loops are negative. A positive number that failed to drop would either have no pulling prefix ever, or sit at or below the loop of its first pulling prefix, as 1 does.

Nothing in this note rules out either. One small difference shows in §7: for an orbit of 3x − 1 that ends on the cycle of 5 or of 17, the prefix loops tend to n itself in ordinary size as well (n = 9: within 5 × 10⁻⁶⁸ after 4,000 steps; n = 33: within 7 × 10⁻¹⁰).

## Prior art

- Böhm and Sontacchi 1978; Lagarias 1990 (rational cycles; Acta Arith. 56): the loop of a word. Lagarias 1985 and Bernstein 1994 for the 2-adic inverse (from memory). Terras 1976 for the coefficient stopping time.
- Levi ben Gerson 1343 for 2^e − 3^s = ±1, as cited in [[Thirty-Six]] and in [[Literature - 3x+k Cycles and Divergence]], which also has Eliahou's size criterion and the bound on positive cycles.
- In the repo: [[Periodic Point Proximity]] (the loop, the shortfall, the identity for d/n, 27 and 47); [[Cycles as Temperaments]] (rational cycles as tunings, the chain theorem, the −17 cycle and the apotome); [[Three Points]] (one motion, three axes); [[The Two Papers Seen From Three Points]] (the loop as y-intercept); [[The Powers of a Prime]] (even powers are in class 3); [[Affine Orbit Structure]].
- Lifting the exponent is a standard lemma.
- I made no new literature search for this note.

## Reproduce

```bash
cd research/orbits-on-spec-z
../../.venv/bin/python scripts/s14_drops_from_loops.py     # about 3 seconds
```

## Related

- [[Two Factorisations]] (S13): the chain of dropping words that the loops end.
- [[Two Circles and a Gear]] (S12): the stopping circle and the pencil.
- [[Roads and Houses]] (S10): roads, houses, districts, the dial.
- [[Periodic Point Proximity]] and [[Cycles as Temperaments]]: where the loop of a word was first used in this repo.
- [[00 Index]]
