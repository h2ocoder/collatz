"""H5d - Two exact checks behind section 5 of 'Coalescence and the Pair Chain'.

1. The scaled offset rho = c / 3^d of the pair chain obeys
       x even:  rho -> rho/2 + [c odd] / (2 * 3^(d+1))
       x odd:   rho -> (3 rho - 1)/2 + [c even] / (2 * 3^d)
   with a sign change when the canonical form flips at d = 0, and a division
   by 3 as well when the two orbits swap names.
2. The word-mass criterion: writing T^j(n) = (3^s n + C)/2^j and zeta = C/3^s,
   the orbits of n and n + delta agree at step j with equal odd counts iff
   zeta(n) - zeta(n + delta) = delta.

Output: results/h05d_scaled_offset.json
"""
from __future__ import annotations

import random
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
import hlib  # noqa: E402
from collatz.hilbert import pair_step  # noqa: E402

rnd = random.Random(3)
checked = mismatches = 0
for _ in range(20000):
    d = rnd.randrange(0, 9)
    c = rnd.randrange(-5000, 5000)
    if d == 0:
        c = abs(c)
    if (d, c) == (0, 0):
        continue
    for x_odd in (False, True):
        nd, nc = pair_step(d, c, x_odd)
        rho, rho2 = F(c, 3 ** d), F(nc, 3 ** nd)
        if not x_odd:
            pred = rho / 2 + (F(1, 2 * 3 ** (d + 1)) if c % 2 else 0)
        else:
            pred = (3 * rho - 1) / 2 + (F(1, 2 * 3 ** d) if c % 2 == 0 else 0)
        swapped = d == 0 and c % 2 == 1 and x_odd
        flipped = d >= 1 and nd == 0 and c % 2 == 1 and x_odd and (c - 3 ** (d - 1)) // 2 < 0
        want = -pred / 3 if swapped else -pred if flipped else pred
        checked += 1
        mismatches += rho2 != want


def word(n, j):
    x, s, C = n, 0, 0
    for i in range(j):
        if x & 1:
            C = 3 * C + 2 ** i
            s += 1
            x = (3 * x + 1) // 2
        else:
            x //= 2
    return x, s, C


cases = merged_cases = disagreements = 0
first_merges = 0
for n in range(1, 20000):
    seen = False
    for j in range(1, 13):
        x, s, C = word(n, j)
        y, s2, C2 = word(n + 1, j)
        merged = x == y and s == s2
        mass = s == s2 and F(C, 3 ** s) - F(C2, 3 ** s2) == 1
        cases += 1
        merged_cases += merged
        disagreements += merged != mass
        if merged and not seen:
            first_merges += 1
            seen = True
out = {
    "scaled_offset_recursion": {"transitions_checked": checked, "mismatches": mismatches},
    "word_mass_criterion": {"pairs": "n, n+1 for 1 <= n < 20000", "steps": "1..12",
                            "cases_checked": cases, "cases_merged": merged_cases,
                            "pairs_merging_within_12_steps": first_merges, "disagreements": disagreements},
}
assert mismatches == 0 and disagreements == 0
hlib.save_json("h05d_scaled_offset", out)
print(out)
