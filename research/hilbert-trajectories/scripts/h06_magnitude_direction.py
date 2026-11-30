"""H6 - Magnitude and direction.

"Dropping orbits are kind of like the same direction ... the bit length of n
is like the magnitude."  Made exact:

  * For n in one residue class mod 2^e (one parity word w), every orbit value
    is affine in n:  T^j(n) = a_j n + b_j.  So the orbit is
        (magnitude n) x (direction vector a_0..a_e)  +  (offset vector b),
    and in log scale the orbits of a class are parallel: translates of one
    profile, up to a correction b_j / (a_j n).
  * The word is the affine map  x -> (3^s x + C) / 2^e,  i.e. the matrix
        M_w = [[3^s, C], [0, 2^e]]
    acting on (x, 1).  Words compose by matrix product.  An affine map
    x -> a x + b is a point b + i a of the upper half-plane, so every parity
    word is a point there, and 'dropping' is crossing the line Im = 1.
  * On the three places of Q the linear part 3^s / 2^e stretches by
        real: 2^(-beta)   2-adic: 2^e   3-adic: 3^(-s)     (product 1)
    a squeeze map, not a rotation: it expands the 2-adic direction and
    contracts the other two.

Outputs: results/h06_*.png, results/h06_magnitude_direction.json
"""
from __future__ import annotations

import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402

hstyle.apply()
out = {}

# ------------------------------------------------ one class, many magnitudes
r, e = 187, 8              # tau(187) = 8?  find a class with s = 5 (e = 8)
need = hlib.need_table(64)
cands = [v for v in range(1, 256, 2) if hlib.tau_exact(v)[0] == 8]
r = cands[0]
t, s = hlib.tau_exact(r)
assert t == e
ms = [1, 30, 900, 27000, 810000]
orbits = {}
for m in ms:
    n = r + (m << e)
    orb = [n]
    for _ in range(e):
        orb.append(hlib.T(orb[-1]))
    orbits[m] = orb
# exact affine profile of the word
a, b = Fraction(1), Fraction(0)
prof = [(a, b)]
x = r
for _ in range(e):
    if x & 1:
        a, b = 3 * a / 2, (3 * b + 1) / 2
        x = (3 * x + 1) >> 1
    else:
        a, b = a / 2, b / 2
        x >>= 1
    prof.append((a, b))
for m, orb in orbits.items():
    for j, (aj, bj) in enumerate(prof):
        assert aj * orb[0] + bj == orb[j]
dev = {m: max(abs(float(Fraction(orb[j], orb[0]) / prof[j][0]) - 1) for j in range(e + 1))
       for m, orb in orbits.items()}
out["class"] = {"residue": r, "modulus": 2 ** e, "odd_steps": s,
                "direction_vector_a_j": [str(p[0]) for p in prof],
                "offset_vector_b_j": [str(p[1]) for p in prof],
                "max_relative_deviation_from_direction_by_m": {str(m): v for m, v in dev.items()}}

# ------------------------------------------------ words in the upper half-plane
LMAX = 13
pts = []                  # (re, im, length, state) state: 0 alive, 1 first drop
front = [(Fraction(0), Fraction(1), True)]
for L in range(1, LMAX + 1):
    nxt = []
    for bb, aa, alive in front:
        for odd in (0, 1):
            if odd:
                b2, a2 = (3 * bb + 1) / 2, 3 * aa / 2
            else:
                b2, a2 = bb / 2, aa / 2
            al2 = alive and a2 > 1
            first = alive and not al2
            pts.append((float(b2), float(a2), L, 1 if first else (0 if al2 else 2)))
            if al2:
                nxt.append((b2, a2, True))      # only continue surviving words
    front = nxt
pts = np.array(pts)
out["half_plane"] = {"max_length": LMAX,
                     "first_drop_words": int((pts[:, 3] == 1).sum()),
                     "alive_words_at_max_length": int(((pts[:, 3] == 0) & (pts[:, 2] == LMAX)).sum())}

# squeeze factors of the first dropping words
sq = []
for ss, ee in [(0, 1), (1, 2), (2, 4), (3, 5), (4, 7), (5, 8), (6, 10), (7, 12)]:
    beta = ee - ss * math.log2(3)
    sq.append({"s": ss, "e": ee, "real": 2 ** (-beta), "2-adic": 2 ** ee, "3-adic": 3.0 ** (-ss),
               "product": 2 ** (-beta) * 2 ** ee * 3.0 ** (-ss)})
out["squeeze_factors"] = sq

fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.3))
ax = axes[0]
shades = [hstyle.SEQ(v) for v in np.linspace(0.2, 1.0, len(ms))]
for (m, orb), col in zip(orbits.items(), shades):
    ax.plot(range(e + 1), [math.log2(v) for v in orb], color=col, marker="o", ms=3.5,
            label=f"n = {orb[0]:,}")
ax.set_xlabel("Terras step")
ax.set_ylabel("log2 of the orbit value")
ax.set_title(f"One class (n = {r} mod {2 ** e}): parallel orbits")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, title="magnitude", fontsize=8)
ax = axes[1]
for (m, orb), col in zip(orbits.items(), shades):
    ax.plot(range(e + 1), [math.log2(orb[j] / orb[0]) for j in range(e + 1)], color=col, marker="o", ms=3.5)
ax.plot(range(e + 1), [math.log2(float(p[0])) for p in prof], color=hstyle.ORANGE, lw=1.2)
ax.axhline(0, color=hstyle.AXIS, lw=0.8)
ax.set_xlabel("Terras step")
ax.set_ylabel("log2 (orbit value / n)")
ax.set_title("Divided by the magnitude: one direction")
ax.text(0.1, 1.78, "orange: the word's profile log2 a_j\n(first value below 0 is the drop)", color=hstyle.INK2, fontsize=8.5)
ax = axes[2]
alive = pts[:, 3] == 0
first = pts[:, 3] == 1
sc = ax.scatter(pts[alive, 0], pts[alive, 1], c=pts[alive, 2], cmap=hstyle.SEQ, s=5, vmin=0, vmax=LMAX,
                linewidths=0)
ax.scatter(pts[first, 0], pts[first, 1], color=hstyle.ORANGE, s=7, linewidths=0, label="first drop")
ax.axhline(1.0, color=hstyle.INK, lw=0.9)
ax.set_yscale("log")
ax.set_xscale("symlog", linthresh=1.0)
ax.set_xlabel("offset b = C / 2^j")
ax.set_ylabel("multiplier a = 3^s / 2^j")
ax.set_title("Parity words as points b + i·a")
ax.legend(loc="upper left")
cb = fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02)
cb.set_label("word length")
cb.outline.set_visible(False)
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h06_magnitude_direction.png")
hlib.save_json("h06_magnitude_direction", out)
print(out["class"])
print(out["half_plane"])
print([(d["s"], d["e"], round(d["real"], 4), d["2-adic"], round(d["3-adic"], 6), round(d["product"], 9)) for d in sq])
