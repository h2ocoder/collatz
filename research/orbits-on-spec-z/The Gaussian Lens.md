---
tags: [spec-z, gaussian-integers, primes, two-squares, quartic-residues, hecke, collatz-variants, visual]
status: verified
created: 2026-12-12
---

# The Gaussian Lens (S16)

**Question (the author, 12 December).** "Let's take a look at what we've talked about regarding the primes, but from a lens of Gaussian prime factorisation. Perhaps the questions we asked related to primes could bear fruit, or at least some other perspective."

In the Gaussian integers Z[i] a prime that is 1 mod 4 splits, p = (a + bi)(a − bi) with p = a² + b². A prime that is 3 mod 4 stays prime. And 2 = −i·(1 + i)², so halving has a square root: dividing by 1 + i.

**Answer.**

1. **For the 3x + 1 map on ordinary integers the lens shows one bit, and the thread had it.** "p splits" is "p is on the road 1 mod 4" (S4). What is new is what that does to the street grid: on that road a prime has a second address, a lattice point. The house number of a² + b² is k(k + 1) + m². The number of such addresses of a house counts the Gaussian factorisations of its number, a house is prime exactly when it has one, and two addresses give a factor (Euler's method).
2. **A Gaussian factor knows two things that no road of p knows:** a direction, and a second coordinate at the point 2. The first digit of the second coordinate is an old question of Gauss: is 2 a fourth power mod p? Neither shows on any road, and no statistic of the orbit of p sees them. That is forced, because the orbit of p is a function of p alone.
3. **S7 in two dimensions.** The powers of one Gaussian prime fill a thread, not a sheet. The products of powers of the two factors of p fill, evenly, one part in 2^(v₂(p−1) + v₂(b) − 3) of the sheet of odd Gaussian residues. So the exact shares now depend on p through two numbers.
4. **The triangles of the two papers factor into prime triangles,** but the 2023 convention and the 2024 convention give different primes for the same number. Only the constant c of the road is common to both.
5. **There is a Collatz map for which the whole Gaussian address counts.** Divide by 1 + i in place of 2, and turn the + 1 to the unit that points the way z does. This "turned map" has the same average shrinking as 3x + 1, is a trivial problem on the ordinary integers, and in every test all starts end in one of five cycles. Its steps turn z by multiples of 45° except for the + 1, so the direction of z modulo 45° is kept until z is small, and it decides which cycles are possible. Its two commonest cycles are the fixed points of one line beside the axis. The first step of a prime's Gaussian factor reads Gauss's digit.
6. **Nothing here bears on the conjecture.** Every statement passes to 3x − 1, and the turned map contains both.

Script: `scripts/s16_gaussian_lens.py`. Numbers: `results/s16_gaussian_lens.json`.

![[results/s16_gaussian_lens.png]]

## 1. One bit, and a second address on the street grid — Known (Fermat, Euler), read on the map; Verified

**The dictionary.**

| in Z[i] | the prime | on the map of [[Roads and Houses]] |
|---|---|---|
| ramified: 2 = −i·(1 + i)² | 2 | the halving step |
| splits: p = (a + bi)(a − bi) | p ≡ 1 mod 4 | the road 1 mod 4: one odd step, two halvings, landing (3p + 1)/4 |
| stays prime | p ≡ 3 mod 4 | every other road |

All 39,175 split primes below a million are in the one dropping class 3. The 39,322 primes that stay prime carry all the variety. This is S4's first row.

**What the lens cannot add.** For the orbit of an ordinary integer, the Gaussian factorisation of each term is its ordinary factorisation with every split prime written twice. It holds no further information about the orbit. Extra information exists only in Gaussian integers that are not ordinary integers. There are two sources of those: a factor a + bi of a split prime (sections 2, 3, 5, 6), and pairs made from an orbit, such as n + d·i (section 4).

**Fermat houses.** Write a split prime as p = a² + b² with a odd and b even, a = 2k + 1, b = 2m. Its house number on the road 1 mod 4 is

    t = (p − 1)/4 = k(k + 1) + m².

So the prime houses on that road, 1, 3, 4, 7, 9, 10, 13, 15, 18, 22, … (OEIS A005098, by definition, as A092022 is for the road of 3), are numbers of the form k(k + 1) + m², each in exactly one way: 1 = 0 + 1², 3 = 1·2 + 1², 4 = 0 + 2², 7 = 2·3 + 1², 9 = 0 + 3².

**Counting addresses counts Gaussian factorisations.** Call a pair (k, m) with k ≥ 0, m ≥ 0 and t = k(k + 1) + m² an address of house t. If 1 + 4t has the split primes p₁, p₂, … with exponents e₁, e₂, …, then

    number of addresses = ( (e₁ + 1)(e₂ + 1)… + [1 + 4t is a square] ) / 2

when every prime 3 mod 4 divides it an even number of times, and 0 otherwise. Checked for every house below 250,000.

| addresses | houses | of which prime |
|---|---|---|
| 0 | 145,038 | 0 |
| 1 | 48,332 | 39,175 |
| 2 | 40,572 | 0 |
| 3 | 3,800 | 0 |
| 4 | 9,786 | 0 |
| 5 or more | 2,471 | 0 |

- **A house is prime exactly when it has one address, with m > 0 and with a and b sharing no factor.** Checked on all of them. The 9,157 houses with one address that are not prime are a split prime times a square, or a square (45 = 3² + 6², 9 = 3² + 0²).
- **Two addresses give a factor.** The two Gaussian integers a + bi have a common Gaussian factor, and its size squared divides the number. House 16 is 65 = 1² + 8² = 7² + 4², and the common factor gives 5 · 13. House 276 is 1105 with four addresses. Checked on all 56,629 houses with two or more addresses. This is Euler's method of factoring.

So for this one road the author's picture of S10, "the primes live at addresses, and they are ordered", has a second layer that is classical: a prime is a house with a single lattice point.

## 2. What a Gaussian factor knows that no road knows — Known (Gauss, Hecke, class field theory); the tests Verified

Take the factor a + bi of a split prime, with a odd and b even. It holds p, and two more things.

**The direction.** The angle of the lattice point (a, b). Hecke proved that these angles are evenly spread (Known).

**A second coordinate at the point 2.** S4 said the road of p is how p winds round the point 2, and S10 measured it by the 2-adic logarithm. The logarithm of a + bi has two components:

- the real one is half the logarithm of p. That is the road.
- the imaginary one is new. The power of 2 in it is the power of 2 in b (checked on the first 3,000 split primes, to 80 binary digits).

Behind this is a known fact, stated from memory with its derivation: the largest abelian tower over Q(i) branched only at 1 + i has the group of Gaussian 2-adic units modulo ±1, ±i. That is the group of residues that are 1 mod (2 + 2i), and the logarithm turns it into Z₂ × Z₂. One copy of Z₂ is the tower of S4. The other has no counterpart over the ordinary integers.

**Its first digits are old questions.** For p ≡ 1 mod 8:

- 2 is a fourth power mod p exactly when 8 divides b, that is, when p = x² + 64y² (Gauss). Checked on all 165,976 primes that are 1 mod 8 below 10⁷: 82,894 with, 83,082 without, no exception.
- For those 82,894, 2 is an eighth power mod p exactly when (p ≡ 1 mod 16 and 16 divides b) or (p ≡ 9 mod 16 and it does not) (Western 1911, attribution from memory). No exception.
- Among primes 1 mod 8 the power of 2 in b is 2, 3, 4, 5, … for shares 0.5006, 0.2504, 0.1250, 0.0627, …: each further digit is a fair coin.

**Tests.** Fixed before looking: if the new digit were on a road, or if an orbit statistic saw it, a table of counts would show it.

| question | result |
|---|---|
| Is the fourth-power digit on any of the 128 roads mod 1024 inside 1 mod 8? | chi-square 66.9 on 127 degrees of freedom. Coin flips in its place give 88 to 177 (200 runs, mean 129). |
| The next digit (16 divides b)? | 60.7 on 127 |
| Control: the next digit of the road itself, not yet read | 39.6 on 127 |
| Control: a digit the road does fix | 165,976 |
| Are the directions of 332,180 split primes even over 16 sectors? | chi-square 3.0 on 15 |
| Direction against 16 roads mod 64 | 135.2 on 225 |
| Steps for p to reach 1, control: p ≡ 1 against 9 mod 16 | 103.12 against 111.04, 42 standard errors |
| Steps to reach 1, by the fourth-power digit | 107.12 against 107.05, 0.4 standard errors |
| Steps to reach 1 against direction | correlation −0.0015, 0.8 standard errors (against log p: 0.20) |

Two readings.

- **No dependence.** The new digit and the direction are on no road, and the number of steps to reach 1 does not see them, while it sees a real road digit at 42 standard errors.
- **The counts are more even than coin flips,** every time. A chi-square of 66.9 where 127 is expected has a chance of 2.5 in a million under coin flips. S4 found the same for the roads and gave the reason: under the Riemann hypothesis for the characters, prime counts in classes fluctuate less than chance. Here the functions would be Hecke's. I have not derived the size of the effect.

**Why it must be so.** The orbit of p is a function of p. The new coordinate and the direction are independent of every digit of p. So the 3x + 1 map on ordinary integers cannot see them, whatever is tried. To make them count, the map has to act on a + bi itself. That is section 5.

## 3. The powers again — Proved here (short), Verified

S7: the odd powers of p fill, evenly, the ball of numbers that begin with exactly a odd steps, so the class shares depend on p only through a. In Z[i]:

**One Gaussian prime makes a thread.** The natural sheet here is the set of residues that are 1 mod (2 + 2i): every odd Gaussian integer has exactly one of its four associates there. Modulo 2¹² there are 2,097,152 of them, and the powers of −1 + 2i, a factor of 5, reach 2,048. Modulo 2^m the share is 2^(−(m−2)): it goes to zero. Panel (d) shows the 32 powers among the 512 residues modulo 64.

**The two factors together fill the sheet, in part.**

> Let p = a² + b² be a split prime with factors π and π̄. The products π^j·π̄^k fill, evenly, a subgroup of the residues 1 mod (2 + 2i) of index 2^(v₂(p − 1) + v₂(b) − 3).

*Proof.* The logarithm carries those residues, with multiplication, onto the lattice of pairs (2u, 2v) with u + v even, with addition. It sends π to (x, y) and π̄ to (x, −y), where x is half the logarithm of p, so v₂(x) = v₂(p − 1) − 1, and y = arctan(b/a) taken 2-adically, so v₂(y) = v₂(b). The closure of the products is the lattice spanned by the two. Its area is 2xy against 8 for the whole. ∎

Checked modulo 2⁸ for the first 150 split primes: 5, 13, 29, 37 fill everything (index 1), 41 fills a quarter, 17 an eighth, 97 and 113 a sixteenth.

**What it means.** The numbers π^j·π̄^k are the ways of writing the powers of p as sums of two squares. Their sizes are the powers of p, and S7 governs those. The theorem says how the ways are spread: evenly, over a share that depends on p through two numbers, the power of 2 in p − 1 (on the road) and the power of 2 in b (on no road). For p ≡ 5 mod 8 the share is everything.

**The direction of the powers** turns by a fixed angle each time, and the angle is not a rational part of a turn (Known). The first 4,096 powers of the factor of 5 put between 255 and 257 in each of 16 sectors. This is the turning by the imaginary term of S12, now with an angle that belongs to the prime instead of a free parameter t: Hecke's characters are built from it (Known).

## 4. Triangles — Known (Eckert), the comparison Verified

Euclid's formula is squaring in Z[i] (S6). So primitive triples multiply like Gaussian integers, and by unique factorisation every primitive triple is a product of the triples of split primes: (3, 4, 5), (5, 12, 13), (15, 8, 17), (21, 20, 29), … (Eckert 1984, from memory: the group of primitive triples is free on these).

**The triple of a drop depends on the paper.** The 2024 paper squares n + d·i. The 2023 paper squares (d − n) + d·i. For the same number these are different Gaussian integers with different factors:

| n → d | 2024: n + d·i | 2023: (d − n) + d·i |
|---|---|---|
| 3 → 2 | 3 + 2i, prime, size² 13 | −1 + 2i, prime, 5 |
| 5 → 4 | 5 + 4i, prime, 41 | −1 + 4i, prime, 17 |
| 7 → 5 | (1 + i)·(a factor of 37) | a factor of 29 |
| 27 → 23 | (1 + i)·(factor of 17)·(factor of 37) | (factor of 5)·(factor of 109) |

Of the 9,999 odd numbers from 3 to 19,999, none has the same odd primes under both conventions. They always share the primes of gcd(n, d), and 808 share another by chance. So "the prime triangles that make up the triangle of n" is not a property of n: it depends on a choice of coordinates. What both conventions share is the constant c of the road (S12, S15), which is an area and needs no i.

**The Gaussian integers of the classes.** In the 2024 coordinates a road moves in steps of 2^e + 3^s·i (S15's class spinor).

| class | 2^e + 3^s·i | size² | factors |
|---|---|---|---|
| 1 | 2 + i | 5 | a factor of 5 |
| 3 | 4 + 3i | 25 | the square of the other factor of 5 |
| 6 | 16 + 9i | 337 | prime |
| 8 | 32 + 27i | 1,753 | prime |
| 11 | 128 + 81i | 22,945 | factors of 5, 13, 353 |
| 13 | 256 + 243i | 124,585 | factors of 5, 24,917 |

Two small identities. Class 3 is the square of class 1, up to a unit and a reflection, because (2 + i)² = 3 + 4i: that is 3 = 2² − 1 and 4 = 2·2, the comma 4 − 3 = 1 again. And when s is even and e is odd the class integer factors by algebra: with A = 3^(s/2) and B = 2^((e−1)/2), 2^e + 3^s·i = i·((A + B) + B·i)·((A − B) − B·i). Classes 11 and 21 are of this kind.

## 5. A Collatz map that respects Gaussian factorisation — an experiment; Verified in boxes; short statements Proved here

If the lens cannot add to the 3x + 1 map on integers, is there a map on Z[i] that uses it? Three candidates.

| map | what it is | what happens |
|---|---|---|
| the two coordinates | apply the map to the real part and to the imaginary part | the conjecture twice: 38 cycles, the pairs of the five whole-number cycles. Box of 150: all 90,601 starts end in them. |
| fixed + 1 | z/(1 + i) if that is whole, else (3z + 1)/(1 + i) | grows: 6,488 of 6,561 starts in a box of 40 pass size 10²⁰ |
| turned + 1 | z/(1 + i) if that is whole, else (3z + u)/(1 + i), with u the one of 1, i, −1, −i that z is congruent to mod 2 + 2i | shrinks like 3x + 1; five cycles |

The first is the map in Lagarias's entry for Joseph (1998), as the formula is printed there. It does not respect Gaussian factorisation: multiplying z by i does not multiply the result by i.

**The turned map.** Every odd Gaussian integer has exactly one associate that is 1 mod (2 + 2i); call it primary. On primary z the unit is 1 and the map is

    S(z) = the primary associate of (3z + 1)/(1 + i)^v,     v as large as possible.

Short facts, each proved in a line and checked.

- **v is at least 3.** 3z + 1 ≡ 4 ≡ 0 mod (1 + i)³. Then each further division has chance ½ (measured: 0.493, 0.253, 0.129, 0.062, …).
- **It commutes with multiplying by i and with conjugation,** so it is a map on Gaussian integers up to units: on what factorisation sees.
- **Its drift is that of 3x + 1.** Size is multiplied by 3 and divided by 2^(v/2), and the average v is 4. So the mean of log|S(z)/z| is log(3/4) = −0.2877. Measured on 40,000 twelve-digit starts: −0.2911.
- **On the ordinary integers it is trivial.** There it reads: 3n + 1 if n ≡ 1 mod 4, 3n − 1 if n ≡ 3 mod 4, then halve. The result is at most (3n + 1)/4, so every integer walks down to 1 (largest ratio seen: 7/9).

**Five cycles.** All 80,200 primary starts in the box of 400 end in one of five cycles, and so do 4,000 random 30-digit starts and 300 random 100-digit starts.

| cycle | share of the box |
|---|---|
| the two factors of 5: −1 − 2i ↔ −1 + 2i | 92.85% |
| the two factors of 29: −5 − 2i ↔ −5 + 2i | 5.08% |
| 19 − 6i → 19 + 10i → 7 + 22i → 11 − 22i → 25 − 8i | 0.91% |
| its mirror image | 0.91% |
| the number 1 | 0.25% (the ordinary integers and their multiples by powers of 1 + i) |

That every start ends in one of these is an observation, not a theorem.

**The direction is kept until z is small — Proved (one line), and it decides.** S(z) = (unit)·(3z + 1)/(1 + i)^v. The unit turns z by a multiple of 90° and each division by a multiple of 45°. So modulo 45° the direction of z changes only by the angle of 1 + 1/(3z), which is at most arcsin(1/(3|z|)). Checked on 4,000 steps. Coming down from 30 digits to |z| < 10⁴ the direction moved by at most 0.008° in 1,500 orbits.

So a large start slides down its ray, and only near the origin can the + 1 turn it. The cycles sit at fixed directions (fold the direction into 0° to 22.5° using the symmetries): the number 1 at 0°, the factors of 29 at 21.8°, the cycles of five near 17.5°, the factors of 5 at 18.4°. For 80,000 random twelve-digit starts spread evenly over all directions:

- the factors of 29 were reached only from directions between 19.6° and 22.5°, by up to 73% of the starts there (panel (f): the eight orange rays);
- the cycles of five only from directions between 16.5° and 19.1°, by up to 44%;
- the factors of 5 from every direction: 92.5% in all.

The direction says which cycles are possible, and the digits at 2 choose among them. Two checks of that reading. A square box holds fewer directions near 22.5° than a disc; from the rates by direction the box should give 5.17% to the factors of 29, and it gives 5.08%. And the Gaussian factors of all 332,180 split primes below 10⁷ end at the three kinds of cycle in the shares 92.46%, 5.59%, 1.94%, against 92.53%, 5.60%, 1.87% for the random starts of even direction (within 1.4 standard errors). Of the 18,578 primes whose factor ends at the factors of 29, none has a direction more than half a degree outside the range above.

This is the author's suggestion of S12, "perhaps the + 1 is a rotation", in a setting where it is literally true: in the turned map every step is a turn by a multiple of 45° and a change of size, and the + 1 is the only thing that turns the direction by anything else. In the ordinary map the direction is the sign, and it never changes.

**A line beside the axis — Proved here (short), Verified.** The two cycles of length two have a common reason. Take the numbers X + 2i with X odd.

- A step from this line always has exactly three divisions.
- If the next step has three as well, the number is back on the line, at X″ = (9X + c)/8, where c is the one of 1, −1, 5, −5 that makes this whole. That happens exactly when X″ is odd, so for half of all X.
- The fixed points X = −c of these four maps are −1 + 2i, 1 + 2i, −5 + 2i and 5 + 2i. Up to units these are the two factors of 5 and the two factors of 29.

Checked for all 200,002 odd X from −200,001 to 200,001. So on this line the size grows by 9/8 every two steps for as long as a fair coin allows. The run of steps with exactly three divisions has length 1, 3, 5, 7, … for shares 0.5000, 0.2500, 0.1250, 0.0625, … of the X from 1,001 to 400,001, and the longest is 35.

*Proof of the first point.* For X ≡ 3 mod 4 the number z = X + 2i is primary and 3z + 1 = 2m + 6i with m = (3X + 1)/2 odd. Dividing by (1 + i)² = 2i gives 3 − m·i, and once more by 1 + i gives (3 − m)/2 − ((3 + m)/2)·i. Its two parts add up to −m, which is odd, so there is no fourth division. For X ≡ 1 mod 4 take the mirror image. The other two points are identities between linear functions of X on each residue class of X modulo a small power of 2, and the check covers every class. ∎

This is the district of [[Roads and Houses]] in the turned map. There the line was "n close to −1 at the point 2", the growth was 3/2 per step, and the fixed point −1 is a cycle of 3x + 1 on the negative side. Here the fixed points of the line are the map's two commonest cycles. An orbit that passes through the line shows a slow climb before it ends. I found the line that way, while testing the interactive map: the Gaussian factor 5,261 + 316,184i of the prime 99,999,999,977 takes 79 steps to reach the factors of 5, and 21 of them in a row have exactly three divisions.

**Its roads are the whole Gaussian address.** The first valuations of an orbit depend on z modulo a power of 1 + i (checked: the first five are unchanged by adding a multiple of (1 + i)^(V+1), 3,000 cases). That residue holds both coordinates of section 2. Already the first step shows it:

> For a split prime p ≡ 1 mod 8 with primary factor π, the first step of π has exactly four divisions when "p ≡ 1 mod 16" and "2 is a fourth power mod p" are both true or both false, and more than four otherwise.

*Proof.* With a = 1 + 4k and b = 4m, 3π + 1 = 4·((1 + 3k) + 3m·i), which has a further factor 1 + i exactly when k + m is odd. And k is even exactly when p ≡ 1 mod 16, m is even exactly when 8 divides b. ∎ Checked on 165,976 primes.

So the question of Gauss that no road of p can answer is a road digit of the turned map.

**Other multipliers.** With the + 1 turned, any odd multiplier μ gives (1 + i)³ for free, and the drift is log(|μ|/4). The map shrinks when the size squared of μ is below 16.

| multiplier | drift, measured (predicted) | box of 100: cycles | starts not at a cycle by size 10³⁰ |
|---|---|---|---|
| 2 + i | −0.585 (−0.582) | 1 | 0 of 5,050 |
| 3 | −0.290 (−0.288) | 5 | 0 |
| 3 + 2i | −0.104 (−0.104) | 4 | 0 |
| 4 + i | +0.032 (+0.030) | 2 | 2,530 |
| 5 | +0.222 (+0.223) | 20 | 4,466 |

Over the ordinary integers 3 is the only multiplier of this kind that shrinks. In Z[i] there are three, and 4 + i grows about as slowly as a map can.

**3x + 1 and 3x − 1 as two coordinates.** For odd n, (3n + i)/(1 + i) = (3n + 1)/2 − i·(3n − 1)/2. One Gaussian number holds the step of the map and the step of its mirror. It is a change of basis and it does not iterate: after one step the two parts go their own ways.

## 6. What the second coordinate is about: 2 and 3 seen from p — Known (Gauss; quartic reciprocity), applied; Verified

A road is "p seen from 2": the residue of p modulo powers of 2. Reciprocity turns that round. The second coordinate is "2 seen from p": which power class 2 falls in modulo the Gaussian factor.

Modulo a factor π of p every number prime to p has a fourth-power index 0, 1, 2 or 3 (the power of i that its (p − 1)/4-th power equals). For primary π = a + bi:

- the index of 2 is ab/2 mod 4 (Gauss). Checked on 8,977 split primes below 200,000.
- the index of 3 is a function of a mod 3, b mod 3 and p mod 8 (quartic reciprocity). The script tabulates the 16 cases and finds no conflict.

Both are read from the address with no exponentiation. They are the residue characters of the two numbers the map is made of. One consequence, for the denominators 2^e − 3^s of the loops of S14:

> A split prime p divides 2^e − 3^s only if e·(index of 2) ≡ s·(index of 3) mod 4.

Examples: 5 needs e + s ≡ 0 mod 4. 13 needs 4 to divide e (2⁴ − 3 = 13, 2⁸ − 3⁵ = 13). 17 needs s even and e ≡ s/2 mod 2. Checked on 53,265 cases of divisibility with e, s < 240 and p < 3,000. On average the condition allows 34% of the 16 pairs (e, s) mod 4. It is a necessary condition only, and for a prime that is 3 mod 4, such as the 139 of the cycle of −17, the lens gives nothing.

## What is new here

- Fermat houses on the road 1 mod 4, the address count, and Euler's method read on the map (classical facts, new to the repo's picture).
- The second coordinate of a split prime as the imaginary part of the 2-adic logarithm of its factor, with Gauss's and Western's criteria as its digits; the tests that it is on no road and unseen by the orbit; the hyper-uniformity of those counts.
- The filling theorem of section 3.
- The dependence of the triangle's prime factors on the paper's convention.
- For the turned map: the measurements, the direction rule with its two checks, the line beside the axis whose fixed points are the two cycles of length two, the first-step statement, and the table of multipliers. I do not claim the map is new (see Prior art).

## What this does not do

It says nothing about whether every orbit of 3x + 1 reaches 1. Sections 1 to 4 and 6 describe numbers, not the map. The turned map of section 5 is a different system, and on the ordinary integers it is a trivial one. That its orbits all end in five cycles is an observation in boxes and samples. The direction rule gives which cycles are possible; I have no rule for which one is taken. The line beside the axis explains the two cycles of length two and not the two cycles of five. The class-field statement in section 2 and the attributions to Western and Eckert are from memory.

## The −1 test

Sections 1 to 4 and 6 are about the factorisation of numbers and never use the + 1. They hold for 3x − 1 with the two sheets exchanged: there the road that drops at once is 3 mod 4 (checked), so the primes that stay prime in Z[i] are the ones in a single class, and the split primes carry the variety. Ordinary factorisation cannot tell n from −n, and Gaussian factorisation cannot tell n from i·n either.

In section 5 there is no separate 3x − 1. The number −1 is a unit, and z → −z carries "3z + 1 on residues 1 mod 2 + 2i" to "3z − 1 on residues −1". On the ordinary integers the turned map is 3n + 1 on one sheet and 3n − 1 on the other. With the wrong unit, 3z − 1 on primary z, every step divides by exactly (1 + i)² and the size grows by 3/2 each time (checked on 5,000). So the turned map contains the conjecture's map and its false twin as one system, and cannot separate them.

## Prior art

- In this thread: class 3 is "p splits" and the tower at 2 ([[Primes as Loops Around 2]]); Euclid's formula as squaring ([[The Two Papers Seen From Three Points]]); the powers and the decomposition group ([[The Powers of a Prime]]); the stopping point as a Gaussian integer, roads as lines of Gaussian integers, norms as products of primes 1 mod 4 ([[Two Circles and a Gear]]); the Gaussian form of a drop ([[Drops Built From Loops]]); the class spinor ([[Light Rays, a Trefoil and a Decoy Test]]).
- Sums of two squares and the count of representations: Fermat, Euler, Jacobi. Euler's factoring method. OEIS A005098 (numbers k with 4k + 1 prime), confirmed by search.
- 2 as a fourth power: Gauss; see Cox, *Primes of the Form x² + ny²* (from memory). Eighth powers: Western (1911), and Whiteman (1954) for sixteenth powers (attributions from memory and one search result; the criteria themselves are checked here).
- Angles of Gaussian primes: Hecke (1918, 1920; dates from memory); recent work on narrow sectors by Rudnick and others (search result).
- The group of primitive triples: Eckert, *The group of primitive Pythagorean triangles*, Mathematics Magazine (1984, from memory; the theorem confirmed by search).
- Collatz maps on Gaussian numbers: J. A. Joseph, *A chaotic extension of the Collatz function to Z₂[i]*, Fibonacci Quarterly 36 (1998), read only through Lagarias's annotation. As printed there the map is the 3x + 1 map on each coordinate; the annotation also says it is not conjugate to that by a linear map, so the original must differ in a detail I could not check (the journal's site is not reachable from this session). Maps on other number rings such as Z[√2]: K. R. Matthews (2005 preprint), also through Lagarias.
- The turned map: not in Lagarias's two annotated bibliographies (searched in full text for "Gaussian" and "Z[i]"). A web search returned a recent preprint on families of Collatz-type maps on the Gaussian integers; I saw only a third-party summary and could not open it, so I cannot say whether the turned map is among them.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s16_gaussian_lens.py     # half a minute
```

## Related

- [[00 Index]]
- [[Primes as Loops Around 2]] (S4): the tower at 2, of which Z[i] is the first floor.
- [[The Powers of a Prime]] (S7) and [[Roads and Houses]] (S10): the statements that sections 1 and 3 extend.
- [[Two Circles and a Gear]] (S12): the + 1 as a turn; the Gaussian integer of a stopping point.
- [[Drops Built From Loops]] (S14): the loops whose denominators section 6 is about.
- [[Light Rays, a Trefoil and a Decoy Test]] (S15): the class spinor.
