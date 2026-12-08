"""H8 - De Bruijn-Collatz cycles: trajectories that are literally space-filling.

Take a binary De Bruijn sequence of order k (a cyclic word of length L = 2^k
in which every k-bit window occurs exactly once) and read it as a periodic
parity sequence.  By Lagarias (1990) there is exactly one rational x with odd
denominator whose Terras orbit has that parity sequence; it is periodic with

    x = C(w) / (2^L - 3^(L/2)),     C(w) = sum_j 3^(s-1-j) 2^(d_j),

(d_j the positions of the odd steps, s = L/2).  By Terras's bijection the
residue of an orbit point mod 2^k is determined by its next k parities.
Every k-window occurs once, so:

    the cycle visits every residue class mod 2^k exactly once per period.

Equivalently the numerators form an integer cycle of x -> x/2 | (3x + D)/2,
D = 2^L - 3^(L/2), which is a Hamiltonian cycle of the Collatz graph mod 2^k
(the De Bruijn graph: Laarhoven & de Weger 2013).

Computed here
  1. all De Bruijn sequences for k <= 5 and their rational cycles, verified
     in exact arithmetic
  2. smallest positive integers whose first 2^k iterates hit each class once
  3. how fast a real orbit covers residue space, against the coupon-collector
     rate and the Hamiltonian rate
  4. picture of an order-8 cycle on the 2-adic Hilbert layout

Outputs: results/h08_*.png, results/h08_debruijn_cycles.json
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


def debruijn_all(k):
    """All cyclic De Bruijn sequences of order k, each starting with k zeros."""
    L = 1 << k
    mask = L - 1
    res = []
    seq = [0] * k
    seen = [False] * L
    seen[0] = True

    def rec(win):
        if len(seq) == L:
            # close the cycle: the k-1 wrap-around windows must be new and distinct
            w = win
            extra = []
            okc = True
            for i in range(k - 1):
                w = ((w << 1) & mask) | seq[i]
                if seen[w] or w in extra:
                    okc = False
                    break
                extra.append(w)
            if okc:
                res.append(tuple(seq))
            return
        for b in (0, 1):
            nw = ((win << 1) & mask) | b
            if not seen[nw]:
                seen[nw] = True
                seq.append(b)
                rec(nw)
                seq.pop()
                seen[nw] = False

    rec(0)
    return res


def cycle_of(word):
    """Rational cycle with parity word `word`: list of Fractions x_0..x_{L-1}."""
    L = len(word)
    s = sum(word)
    D = 2 ** L - 3 ** s
    C = 0
    j = 0
    for i, b in enumerate(word):
        if b:
            C += 3 ** (s - 1 - j) * 2 ** i
            j += 1
    x = Fraction(C, D)
    orb = []
    for b in word:
        assert (x.numerator % 2) == b, "parity mismatch"
        orb.append(x)
        x = x / 2 if b == 0 else (3 * x + 1) / 2
    assert x == orb[0], "not periodic"
    return orb, D


def residue(x, k):
    m = 1 << k
    return (x.numerator * pow(x.denominator, -1, m)) % m


summary = {}
explicit = {}
for k in range(1, 6):
    seqs = debruijn_all(k)
    L = 1 << k
    assert len(seqs) == 2 ** (2 ** (k - 1) - k), (k, len(seqs))
    mins, maxs, reduced = [], [], 0
    for w in seqs:
        orb, D = cycle_of(w)
        res = sorted(residue(x, k) for x in orb)
        assert res == list(range(L)), "does not visit every class exactly once"
        mins.append(min(orb))
        maxs.append(max(orb))
        if any(x.denominator != D for x in orb):
            reduced += 1
    D = 2 ** L - 3 ** (L // 2)
    summary[k] = {
        "period": L, "number_of_cycles": len(seqs), "denominator_D": D,
        "all_visit_every_class_mod_2^k_once": True,
        "smallest_element_over_all_cycles": float(min(mins)),
        "largest_element_over_all_cycles": float(max(maxs)),
        "cycles_with_a_reduced_fraction": reduced,
    }
    if k <= 3:
        explicit[k] = []
        for w in seqs:
            orb, D = cycle_of(w)
            explicit[k].append({"parity_word": "".join(map(str, w)),
                                "numerators_over_D": [int(x * D) for x in orb], "D": D,
                                "residues_mod_2^k": [residue(x, k) for x in orb]})
out["cycles"] = summary
out["explicit_small"] = explicit

# ---------------------------------------- 2. smallest integers with a Hamiltonian start
small = {}
for k in range(1, 6):
    L = 1 << k
    best = None
    n = 1
    while best is None:
        x = n
        seen = set()
        okk = True
        for _ in range(L):
            r = x % L
            if r in seen:
                okk = False
                break
            seen.add(r)
            x = hlib.T(x)
        if okk:
            best = n
        n += 1
    orb = [best]
    for _ in range(L - 1):
        orb.append(hlib.T(orb[-1]))
    small[k] = {"n": best, "first_iterates": orb if k <= 4 else orb[:12] + ["..."]}
out["smallest_integer_whose_first_2^k_iterates_hit_every_class_once"] = small

# ---------------------------------------- 3. coverage by a real orbit
rng = np.random.default_rng(2)
n = int.from_bytes(rng.bytes(500), "big") | (1 << 3999) | 1
x = n
orbit_res = {8: [], 10: [], 12: []}
steps = 0
while x > 1:
    for k in orbit_res:
        orbit_res[k].append(x & ((1 << k) - 1))
    x = (3 * x + 1) >> 1 if x & 1 else x >> 1
    steps += 1
cov = {}
for k, rr in orbit_res.items():
    rr = np.array(rr)
    first = np.zeros(len(rr), dtype=bool)
    _, idx = np.unique(rr, return_index=True)
    first[idx] = True
    cov[k] = np.cumsum(first) / float(1 << k)
out["real_orbit"] = {"bits": 4000, "steps_to_1": steps,
                     "coverage_at_steps": {str(k): {str(j): float(cov[k][j - 1]) for j in (1 << k, 3 << k, 8 << k)
                                                    if j <= steps} for k in cov}}
exp_cov = {str(k): {str(j): 1 - math.exp(-j / (1 << k)) for j in (1 << k, 3 << k, 8 << k) if j <= steps} for k in cov}
out["coupon_collector_expectation"] = exp_cov

# ---------------------------------------- 4. figures
def prefer_one(k):
    L = 1 << k
    mask = L - 1
    seq = [0] * k
    seen = {0}
    win = 0
    while len(seq) < L:
        for b in (1, 0):
            nw = ((win << 1) & mask) | b
            if nw not in seen:
                seen.add(nw)
                seq.append(b)
                win = nw
                break
        else:
            raise RuntimeError("stuck")
    return seq


K = 8
seq = prefer_one(K)
L = 1 << K
Q = hlib.q_table(K)
Phi = np.empty(L, dtype=np.int64)
Phi[Q] = np.arange(L)
# window starting at i, as the integer whose bit j is p_(i+j)
win = np.array([sum(seq[(i + j) % L] << j for j in range(K)) for i in range(L)], dtype=np.int64)
res = Phi[win]                                   # residue mod 2^K of the i-th orbit point
assert sorted(res.tolist()) == list(range(L))
# consecutive points really are Terras steps mod 2^(K-1)
Tres = np.where(res % 2 == 0, res // 2, (3 * res + 1) // 2) % (L // 2)
assert (Tres == np.roll(res, -1) % (L // 2)).all()
xx, yy = hlib.hilbert_d2xy(K // 2, hlib.bitrev(res, K).astype(np.int64))

fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0), gridspec_kw={"width_ratios": [1, 1.15]})
ax = axes[0]
for i in range(L):
    j = (i + 1) % L
    ax.plot([xx[i], xx[j]], [yy[i], yy[j]], color=hstyle.SEQ(0.12 + 0.88 * i / L), lw=0.9,
            solid_capstyle="round")
ax.scatter(xx, yy, s=9, color=hstyle.INK, zorder=3, linewidths=0)
ax.set_aspect("equal")
hstyle.image_axes(ax, "A periodic orbit that visits all 256 classes mod 2^8 once")
ax.set_xlabel("2-adic Hilbert layout, 16 x 16 cells; light to dark = one period", color=hstyle.INK2)
ax = axes[1]
cols = {8: hstyle.BLUE, 10: hstyle.ORANGE, 12: hstyle.AQUA}
for k in (8, 10, 12):
    jmax = min(steps, 8 << k)
    t = np.arange(1, jmax + 1) / float(1 << k)
    ax.plot(t, cov[k][:jmax], color=cols[k], label=f"real orbit, classes mod 2^{k}")
t = np.linspace(0, 8, 300)
ax.plot(t, 1 - np.exp(-t), color=hstyle.INK2, lw=1.0)
ax.text(2.6, 1 - math.exp(-2.6) - 0.085, "random visits: 1 − e^(−t)", color=hstyle.INK2, fontsize=8.5)
ax.plot([0, 1], [0, 1], color=hstyle.INK, lw=1.0)
ax.text(0.34, 0.86, "De Bruijn cycle:\nevery class once", color=hstyle.INK, fontsize=8.5)
ax.set_xlabel("steps taken / number of classes")
ax.set_ylabel("share of residue classes visited")
ax.set_title("How fast an orbit fills residue space")
ax.legend(loc="lower right")
ax.set_xlim(0, 8)
ax.set_ylim(0, 1.03)
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h08_debruijn.png")

hlib.save_json("h08_debruijn_cycles", out)
print({k: (v["number_of_cycles"], v["denominator_D"], round(v["smallest_element_over_all_cycles"], 3),
           round(v["largest_element_over_all_cycles"], 3), v["cycles_with_a_reduced_fraction"]) for k, v in summary.items()})
for k in (1, 2, 3):
    for c in explicit[k]:
        print(k, c["parity_word"], c["numerators_over_D"], "/", c["D"], "res", c["residues_mod_2^k"])
print("smallest integers:", {k: v["n"] for k, v in small.items()}, small[2]["first_iterates"], small[3]["first_iterates"])
print("real orbit:", out["real_orbit"])
print("expected:", exp_cov)
