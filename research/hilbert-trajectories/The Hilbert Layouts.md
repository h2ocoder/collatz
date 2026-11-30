---
tags: [hilbert, layout, locality, 2-adic]
status: verified
created: 2026-11-30
---

# The Hilbert Layouts (H1)

**Question.** Put the integers on a Hilbert curve and colour them by dropping class. What do you see, and does the picture depend on the order in which the integers are laid along the curve?

**Answer.** It depends completely on the order. There are three natural ones, and a fourth built from the map itself. In natural order the picture is a fine texture with no large-scale structure at all. In 2-adic order (bits reversed) or parity order (position = parity vector) the dropping classes become nested squares and the undecided integers collect in a fractal corner. The fractal structure of the dropping classes is real, and it lives in the low bits.

Scripts: `scripts/h01_layouts.py`, `scripts/h01b_tree_order_layout.py`. Numbers: `results/h01_layouts.json`, `results/h01b_tree_order_layout.json`.

![[results/h01_layouts.png]]

## The three orders

Each residue r mod 2²⁰ gets one cell of a 1024 × 1024 Hilbert curve.

| layout | Hilbert index of r | what is coarse |
|---|---|---|
| natural | r | the high bits |
| 2-adic | r with its 20 bits reversed | the low bits |
| parity | the parity vector Q(r), bits reversed | the first parity steps |

The colour is the same in all three: s, the number of odd steps before the coefficient 3^s/2^j first falls below 1, or orange if 20 bits do not decide it. Exactly 2.606% of residues are orange (27,328 of 1,048,576).

In the 2-adic and parity layouts a residue class mod 2^(2i) is a square of side 2^(−i), because the Hilbert curve sends an index interval of length 4^(−i) to such a square. So two integers that agree in their low 2i bits always sit in the same square of that size. That is a Hölder-½ bound with respect to the 2-adic metric, the same exponent as the Hilbert curve itself. **Proved here** (immediate from the construction).

## How local each layout is — Verified

Share of the variance of the class explained by knowing the leading b bits of the Hilbert index:

| bits known | 0 | 4 | 8 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|
| natural | 0 | 0.0000 | 0.0000 | 0.0002 | 0.0121 | 1 |
| 2-adic | 0 | 0.7529 | 0.9402 | 0.9823 | 0.9985 | 1 |
| parity | 0 | 0.7529 | 0.9402 | 0.9823 | 0.9985 | 1 |
| shuffled (null) | 0 | 0.0000 | 0.0002 | 0.0039 | 0.0620 | 1 |

Three things to read off.

1. **The 2-adic and parity rows are identical**, to every digit. The parity-vector map Q preserves prefixes, so it permutes the dyadic squares at every scale and cannot change this statistic. **Proved here.** The two pictures differ only in how sub-squares are arranged inside each square. See [[How Far From a Hilbert Curve]].
2. **Natural order is below the shuffled null** (0.0121 against 0.0620 at 16 bits). Every block of 2^k consecutive integers has exactly the same class composition up to its decided part, so blocks are more alike than chance. This is the hyperuniformity already recorded in `docs/Explorations/Gauss Circle Analogy.md`, seen from a different side.
3. Neighbouring cells differ by 1.6% of the random-pair value in the 2-adic layout, 1.8% in the parity layout, 99.9% when shuffled, and **134%** in natural order: n and n+1 have opposite parity, so natural neighbours are anti-correlated.

![[results/h01_locality.png]]

The right-hand panel counts residues still undecided after b low bits. 3870 of 4096 are decided by 12 bits, which is 911/1024 of the odd ones, the figure already in the repo.

## One Collatz step in each coordinate — Known, redrawn

![[results/h01_map_graphs.png]]

In natural order T is two lines of slope ½ and 3/2. In 2-adic order the even branch is the line of slope 2 and the odd branch is a scrambled dust. In parity order T is exactly the doubling map x → 2x mod 1, so on the Hilbert square T² is the zoom that blows a quadrant up to the whole square. That is the classical conjugacy of T with the shift (Lagarias 1985; Bernstein 1994; Bernstein and Lagarias 1996), drawn on a Hilbert curve.

**A single step is not local in any of these three layouts.** The mean distance between the cells of n and T(n) is 0.51, 0.49 and 0.50 of the square's side. Two random points are 0.52 apart.

**A fourth layout makes the step local instead — Verified.** My first draft said no layout could. The independent review showed that is false by building one: lay the residues mod 2¹⁶ along the curve in depth-first order of the map r → T(r) mod 2¹⁶, largest subtree last. Then a step of a 30- to 40-bit integer moves 0.26 of the side and lands on a neighbouring cell 34% of the time (0% in the other layouts). For the residue map itself the figures are 0.006 and 68%. The price is that the dropping classes are scattered again. Script: `scripts/h01b_tree_order_layout.py`, adapted from the review's counterexample.

![[results/h01b_tree_order_layout.png]]

So the 2-adic layouts make the *class* local and the tree order makes the *move* local. I have not found a layout that does both, and I have no argument that none exists.

## The −1 test

Everything here is a statement about residues mod 2^k. It holds word for word for negative integers and for 3x−1. It cannot bear on the conjecture.

## Reproduce

```bash
.venv/bin/python research/hilbert-trajectories/scripts/h01_layouts.py
.venv/bin/python research/hilbert-trajectories/scripts/h01b_tree_order_layout.py
```

## Related

[[The Escape-Time Fractal]] · [[How Far From a Hilbert Curve]] · [[Coalescence and the Pair Chain]] · [[00 Index]]
