---
tags: [spec-z, addresses, residue-classes, primes, 2-adic-logarithm, factorisation, visual]
status: verified
created: 2026-12-11
---

# Roads and Houses (S10)

**Question (from the author, after S7).** The odd powers of a prime fill a set of residue classes evenly. So the classes look like addresses: each road is a polynomial for a residue class, the primes live at addresses on the roads, and they are ordered. Is that picture right, what does it look like, and what does it imply? And since every n is a product of prime powers and p + 1 can be factored, can a constructive proof be built from arithmetic alone?

**Answer.** The picture is right and exact. It is the address space of Paper 2 (time, page, offset) with one more level on top, the district. Factoring a number gives its address by plain addition, so that part is constructive. It does not give a proof, and the reason can be stated precisely: the map shows only roads, every road drops by definition, and a number that never dropped would be on no road. The one step that factoring cannot follow is the + 1.

Most of the arithmetic below was already in the repo. [[Prime Factorization and Dropping Rate]] (10 September) has the addition law for the 2-adic logarithm and the result that a factor's class carries one bit. [[Primes and the Circuit]] has the class multiplication theorem. This note puts them in one picture, checks them again, and adds the items listed in "What is new here".

Script: `scripts/s10_addresses.py`. Numbers: `results/s10_addresses.json`. Interactive map: `web/addresses.html`, published at https://claude.ai/artifact/3kVnJ2zhB1WoZPhAwsqonp (private to the owner).

![[results/s10_addresses.png]]

## 1. The address of an odd number — Known (Terras 1976; Paper 2), verified

Take an odd n ≥ 3 and follow its orbit (odd step n → (3n + 1)/2, even step n → n/2) until it first falls below n.

- **District** a: the number of odd steps the orbit opens with. It is the power of 2 in n + 1: n + 1 = 2^a · m with m odd.
- **Road**: the pattern of odd and even steps up to the drop. All numbers with one pattern form one residue class, r mod 2^e, where e is the number of halvings. So a road is a linear polynomial, n = r + 2^e · t.
- **House** t: which number on the road. House 0 is r itself.

The drop keeps the house number. If the pattern has s odd steps, house t of the road r + 2^e · t lands on house t of a second road, d + 3^s · t. The first road is a residue class mod a power of 2, the second a residue class mod a power of 3.

| n | district | class | road | house | drops to |
|---|---|---|---|---|---|
| 3 | 2 | 6 | 3 + 2⁴t | 0 | 2 = 2 + 3²·0 |
| 7 | 3 | 11 | 7 + 2⁷t | 0 | 5 = 5 + 3⁴·0 |
| 11 | 2 | 8 | 11 + 2⁵t | 0 | 10 = 10 + 3³·0 |
| 23 | 3 | 8 | 23 + 2⁵t | 0 | 20 = 20 + 3³·0 |
| 27 | 2 | 96 | 27 + 2⁵⁹t | 0 | 23 = 23 + 3³⁷·0 |
| 31 | 5 | 91 | 31 + 2⁵⁶t | 0 | 23 = 23 + 3³⁵·0 |
| 104723 | 2 | 6 | 3 + 2⁴t | 6545 | 58907 = 2 + 3²·6545 |

The class is the dropping time counted in the repo's way, e + s. For all 9,999 odd numbers from 3 to 19,999 the class and the destination agree with `collatz.dropping`. For 640 numbers in classes up to 13, (class, house + 1, rank of the road within its class) equals `collatz.stopping.stopping_signature`, which is Paper 2's (time, page, offset). One exception in the numbering: on the road 1 + 4t the page equals the house, because house 0 there is the number 1, which is in no class.

So the address has three levels. The district is the coarsest part of the road, the road is the offset within the class, and the house is the page.

## 2. The primes on the roads — Known (Dirichlet), counted

Every road r + 2^e · t has infinitely many primes, because r is odd (Dirichlet 1837). Roads of the same width get equal shares in the long run (de la Vallée Poussin). On a road the primes are ordered by house number.

There are 314 roads with at most 9 odd steps (1, 1, 2, 3, 7, 12, 30, 85, 173 for 1 to 9 odd steps). Primes among the first 200 houses of each:

| width of the road | roads | fewest | mean | most | 2/ln n predicts |
|---|---|---|---|---|---|
| 2² | 1 | 67 | 67.0 | 67 | 75.5 |
| 2⁴ | 1 | 57 | 57.0 | 57 | 58.3 |
| 2⁵ | 2 | 50 | 51.0 | 52 | 52.8 |
| 2⁷ | 3 | 44 | 45.3 | 48 | 44.4 |
| 2⁸ | 7 | 37 | 42.1 | 46 | 41.2 |
| 2¹⁰ | 12 | 30 | 35.0 | 43 | 36.0 |
| 2¹² | 30 | 23 | 32.5 | 42 | 31.9 |
| 2¹³ | 85 | 22 | 30.0 | 38 | 30.2 |
| 2¹⁵ | 173 | 19 | 27.0 | 37 | 27.4 |

Narrow roads hold larger numbers, so their houses are prime a little less often. No road is empty and none is favoured. The first prime houses of the first roads:

| road | district | class | prime houses t |
|---|---|---|---|
| 1 + 2²t | 1 | 3 | 1, 3, 4, 7, 9, 10, 13, 15 |
| 3 + 2⁴t | 2 | 6 | 0, 1, 4, 5, 8, 10, 11, 13 |
| 11 + 2⁵t | 2 | 8 | 0, 1, 3, 4, 10, 15, 16, 18 |
| 59 + 2⁷t | 2 | 11 | 0, 3, 4, 6, 13, 15, 25, 28 |
| 123 + 2⁸t | 2 | 13 | 1, 10, 11, 16, 19, 23, 26, 29 |
| 219 + 2⁸t | 2 | 13 | 5, 7, 8, 13, 14, 22, 25, 29 |

Panel (a) of the figure is this grid for the 141 roads with at most 8 odd steps. The grey cells are the multiples of 3. On every road one house in three is a multiple of 3, one in five a multiple of 5, and so on; which houses depends on the road. That is the sieve of Eratosthenes drawn road by road. The finite-range biases between classes (Chebyshev's bias and its relatives) are in [[Primes as Loops Around 2]] and [[The Powers of a Prime]]; they are too small to see here.

## 3. The logarithm — Known (structure of the 2-adic units; in the repo since September), verified again

Every odd number is ±5^λ for one sign and one exponent λ, where λ is read in base 2 from its low digits up (a 2-adic integer). The sign is + when n is 1 mod 4 and − when n is 3 mod 4.

| n | 3 | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 | 127 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| sign | − | + | − | − | + | + | − | − | + | − | − |
| λ mod 2¹⁶ | 42659 | 1 | 52938 | 23765 | 26607 | 57756 | 48023 | 35982 | 22395 | 40328 | 48160 |
| times 2 divides λ | 0 | 0 | 1 | 0 | 0 | 2 | 0 | 1 | 0 | 3 | 5 |

Three facts, each checked by the script.

1. **Multiplying adds.** The signs multiply and the exponents add: 20,000 random pairs of 41-bit numbers, no failure.
2. **The district is how often 2 divides λ.** On the sheet of numbers that are 3 mod 4, district = 2 + (times 2 divides λ). Checked for all such n below 200,001. On the sheet 1 mod 4 the district is always 1 and the same count gives the power of 2 in n − 1.
3. **Powers are multiples.** The exponent of p^k is k·λ(p). Checked for 8 primes and odd k below 400.

Facts 2 and 3 give S7 in one line. If k is odd, k·λ is divisible by 2 exactly as often as λ, so every odd power stays in the district. Multiplying by the odd numbers k = 1, 3, 5, … carries λ to every exponent of that district equally often, so the powers fill the district evenly. Panel (b) shows the route of 3, 3³, 3⁵, … through the 32 blocks of district 2. Ordered by the logarithm, every step is the same length. Ordered by binary digits, the same route looks tangled. On the interactive map the route of 311 through district 3 is a regular 32-pointed star.

**The district of a product — Proved (elementary), verified.** Let p be 3 mod 4 and q be 1 mod 4, with 2 dividing p + 1 exactly a times and q − 1 exactly b times. Since pq + 1 = p(q − 1) + (p + 1), the district of pq is the smaller of a and b when they differ, and larger than both when they are equal. Checked for 249,500 pairs below 2000 (166,167 with a ≠ b, 83,333 ties), no exception. If p and q are both 3 mod 4, or both 1 mod 4, then pq is 1 mod 4: district 1, class 3.

## 4. A composite from its factors — in the repo already, measured here in bits

Take the 280 primes below 4000 that are 3 mod 4 and the 269 that are 1 mod 4, and form the 75,320 products of one from each. The class of the product has 3.446 bits of entropy.

| what is known about p and q | bits it gives about the class of pq |
|---|---|
| their classes | 0.00 (0.016 measured, 0.016 from small-sample bias alone) |
| their districts (the powers of 2 in p + 1 and q − 1) | 0.44 (0.466 measured, 0.023 bias) |
| their logarithms | 3.45, all of it |

So the classes of the factors tell which sheet the product is on (two factors on the same sheet give class 3) and nothing more. This is the one-bit result of [[Prime Factorization and Dropping Rate]] and the class multiplication theorem of [[Primes and the Circuit]], measured a different way. The class of the product is read from the sum of the two logarithms; the script recovers the road of pq from the logarithms alone in 3,600 of 3,600 cases. The number of digits of each factor needed is the number of halvings on the product's road: median 7, 90% below 21, at most 184 here.

Read as an answer to the question in `CLAUDE.md`: the classification of a composite is not a function of its factors' classifications. It is a function of its factors' addresses.

## 5. Can a constructive proof be built from this?

**What is constructive.** An odd number has two logarithms: the ordinary one, log n, and the 2-adic one, λ with its sign. Both are sums over the prime factors: log n = Σ k·log p and λ(n) = Σ k·λ(p). The road of n is read from the low digits of λ(n). So from a factorisation one can write down the road of n without ever running the orbit. Each prime has a fixed position λ(p), and every odd number's position is a whole-number combination of those. In that sense the primes do carry addresses, and the addresses generate everything.

**Why p + 1 helps for one phase.** Write N = n + 1. In terms of N the map reads: N even → 3N/2, N odd → (N + 1)/2 (checked for n up to 20,000; it is the same map). So in the chart n the halvings are pure multiplication, and in the chart n + 1 the odd steps are pure multiplication. If p + 1 = 2^a · m is factored, the first a steps are free: they turn 2^a · m into 3^a · m, so the orbit stands at 3^a · m − 1. Now the halvings start, and they need the power of 2 in 3^a · m − 1. That is a question about a neighbour of a number we have factored. After the halvings the odd steps need the neighbour on the other side. The orbit is this alternation, and each change of chart needs a new factorisation of n ± 1.

**What the change of chart costs — Verified.** In the logarithm, multiplying by 3 is a slide: the sign flips and λ moves by the constant λ(3), which is 42659 mod 2¹⁶ (panel (c), blue). Passing from n to the odd part of n + 1 is not (panel (c), orange). Measured on 4,000 random 52-bit numbers: to know 12 digits of the next logarithm one needs exactly 12 + a digits of the current one, where a is the district. Every run of a odd steps uses up a digits. The logarithm turns the multiplications into additions and leaves the + 1 as it was. In a finite field the function that does this job, from the logarithm of x to the logarithm of x + 1, is called Zech's logarithm, and it has no formula there either (Analogy).

**Corrected 11 December (S12, [[Two Circles and a Gear]]).** "Shuffle", the word used for the + 1 in the figure and on the map, was too crude. On a fine arc of the circle diagram the + 1 is orderly: block i goes to block u · i + constant, where u = n / m and n + 1 = 2^a · m. That is a turn and a change of gear, and the arc it lands on is 2^a times longer, which is where the a digits go. It is a pure turn only when u is 1. The statement above about digits stands.

**Why no proof follows.** Every statement on the map is about roads: Terras's theorem, Dirichlet's theorem, the Frobenius picture of S4, the even filling of S7. A road is a whole residue class, and every road drops by definition. A number that never dropped would be on no road at all. Such addresses exist: −1, −5 and −17 are on no road (their orbits are cycles; the script checks 3^s > 2^e along 3,000 steps of each). The addresses on no road form a set of measure zero. The conjecture, in its dropping form, says that no integer above 1 lies in that set. Factoring tells us exactly which address a number has, in coordinates where multiplication is easy. It gives no reason why a sum of prime addresses should avoid that set, because every odd number is such a sum.

The primes are not special on this point either. By S7 and S9 the powers of a single number already go everywhere in its district, in a known order. They visit every road. They say nothing about points on no road.

**The same wall as abc — Analogy.** The passage from the factorisation of n to that of n + 1 is the subject of the abc conjecture ([[The December Announcement]]). Collatz asks about that passage repeated without end.

## What is new here

- The district as a third level above Paper 2's time, page and offset, with the rule for the district of a product (§3).
- The factor result measured in bits: 0.00, 0.44, 3.45 (§4).
- S7 as "odd multiples of λ", and its picture as a regular star (§3, panel (b), the map).
- The two charts n and n + 1, and the measured cost of changing chart: a digits per run (§5).
- The statement of why factorisation gives no proof: roads against points (§5).
- The interactive map.

Not new: the address itself (Terras; Paper 2), primes in residue classes (Dirichlet), the logarithm and its addition law, and the one-bit theorem (already in the repo).

## What this does not do

It proves nothing about the conjecture. It does not show that the primes sit on the roads in any special way: to the accuracy of the grid they are spread as Dirichlet's theorem says. It does not measure the houses of the destinations (whether d + 3^s · t is prime more or less often when r + 2^e · t is).

## The −1 test

Not run as a script, and not needed: the map n → −n carries every statement here to the 3x − 1 problem, where the district is the power of 2 in n − 1 and the sheets swap. There the dropping conjecture is false: 5 and 17 lie on cycles and are on no road. So the address picture is the same for a problem where the conjecture fails. Nothing in it can prove the conjecture for 3x + 1. This is the sharpest form of "roads against points".

## Prior art

Terras (1976) for one residue class and one affine map per pattern. Dirichlet (1837) and de la Vallée Poussin (1896) for primes on a road. The 2-adic units as ±5^λ is in any text on p-adic numbers. The conjugate form N → 3N/2, (N + 1)/2 of the map is classical. Zech's logarithm is standard in finite-field computation. In the repo: Paper 2 for (time, page, offset); [[Prime Factorization and Dropping Rate]] and [[Primes and the Circuit]] for the logarithm law and the one-bit theorem. No literature search was run for this note.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s10_addresses.py    # about 10 seconds
```

The interactive map is one self-contained file, `web/addresses.html`. It computes everything in the browser with exact integers.

## Related

[[The Powers of a Prime]] · [[The Powers Determine the Prime]] · [[Three Points]] · [[Primes as Loops Around 2]] · [[The December Announcement]] · [[Prime Factorization and Dropping Rate]] · [[Primes and the Circuit]] · [[Collatz Address Space]] · [[Stopping Signature]] · [[00 Index]]
