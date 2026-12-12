"""M5 - Orbits and closed timelike curves (Deutsch; Aaronson-Watrous, arXiv:0808.2669).

Deutsch's condition for a closed timelike curve: the state sent round the loop must be a
fixed point of the evolution.  For a deterministic map the fixed points are the uniform
distributions over its cycles.  What that says here, with exact arithmetic:

  A. Every parity word w, treated as a loop, has exactly one self-consistent state
         x(w) = C(w) / (2^k - 3^s)                      (Lagarias 1990: the rational cycles)
     and the word acts on everything else by
         T_w(n) - x(w) = (3^s / 2^k) (n - x(w)).
     So the class multiplier 3^s/2^k is the contraction ratio toward the class's own closed
     curve, the 2-adic distance to it grows by 2^k, and the 3-adic distance shrinks by 3^s:
     a saddle.  An integer n in the class drops exactly when it lies above x(w).
  B. Which closed curves are integral depends on the "+1": the rational cycles with
     denominator d are exactly the integer cycles of 3x + d (Lagarias 1990).  Check d = 5, 13, -139.
  C. Almost-closed curves inside real orbits: x_{j+k}/x_j is within a comma of 1 only when
     (k, s) is a comma cell.  The tightest loop shorter than 485 steps has k = 84, s = 53:
     137 steps of the original 3x+1 map.
"""
from __future__ import annotations

import itertools
import math
import random
import time
from fractions import Fraction

import numpy as np

import mlib
from mlib import THETA

hstyle = mlib.hstyle
import matplotlib.pyplot as plt  # noqa: E402

t0 = time.time()
J: dict = {}


def cconst(w):
    s = sum(w)
    c, seen = 0, 0
    for j, b in enumerate(w):
        if b:
            seen += 1
            c += 3 ** (s - seen) * 2 ** j
    return c


def apply_word(n, w):
    for b in w:
        if (n & 1) != b:
            return None
        n = (3 * n + 1) // 2 if b else n // 2
    return n


def residue(w):
    """The residue mod 2^k whose first k parities are w (2-adic truncation of x(w))."""
    k, s = len(w), sum(w)
    D = 2 ** k - 3 ** s
    return (cconst(w) * pow(D, -1, 2 ** k)) % 2 ** k


def v2(q: Fraction):
    n, v = q.numerator, 0
    if n == 0:
        return math.inf
    while n % 2 == 0:
        n //= 2
        v += 1
    d = q.denominator
    while d % 2 == 0:
        d //= 2
        v -= 1
    return v


def dropping_words(smax):
    """Stopping-time words with at most smax odd steps: every proper prefix has 3^o > 2^j, the whole word 3^s < 2^k."""
    out = []

    def rec(w, o):
        j = len(w)
        if j and 3 ** o < 2 ** j:
            out.append(tuple(w))
            return
        if o < smax:
            rec(w + [1], o + 1)
        rec(w + [0], o)
    rec([], 0)
    return out


# ---------------------------------------------------------------- A
SMAX = 12
words = dropping_words(SMAX)
by_s = {}
for w in words:
    by_s[sum(w)] = by_s.get(sum(w), 0) + 1
print("dropping words by s:", by_s)
checked, bad, closest = 0, 0, []
for w in words:
    k, s = len(w), sum(w)
    x = Fraction(cconst(w), 2 ** k - 3 ** s)
    r = residue(w)
    assert x >= 0
    for n in (r + 2 ** k, r + 5 * 2 ** k, r + 12345 * 2 ** k):
        t = apply_word(n, w)
        assert t is not None
        ok = (t - x == Fraction(3 ** s, 2 ** k) * (n - x)) and (v2(t - x) == v2(n - x) - k) and ((t < n) == (n > x))
        checked += 1
        bad += not ok
    if r > 1:
        closest.append((float(x / r), s, k, r, float(x)))
closest.sort(reverse=True)
J["saddle"] = {"words": len(words), "by_s": by_s, "checks": checked, "failures": bad,
               "closest_classes": [{"fixed_point_over_smallest_member": c[0], "s": c[1], "k": c[2], "smallest_member": c[3],
                                    "fixed_point": c[4]} for c in closest[:6]]}
print(f"contraction + 2-adic expansion + 'drops iff above the fixed point': {checked} checks, {bad} failures")
print("classes whose closed curve comes closest to an integer member (fixed point / smallest member):",
      [(round(c[0], 4), f"s={c[1]}", f"n={c[3]}", round(c[4], 2)) for c in closest[:5]])

# the trivial cycle as a class: word 10, fixed point 1
J["trivial"] = {"word": "10", "fixed_point": str(Fraction(cconst((1, 0)), 4 - 3)), "reading": "3/2 * 4/3 = 2: a fifth plus a fourth is an octave"}

# ---------------------------------------------------------------- B
def necklaces(k, s):
    seen = set()
    for ones in itertools.combinations(range(k), s):
        w = [0] * k
        for i in ones:
            w[i] = 1
        w = tuple(w)
        seen.add(max(w[i:] + w[:i] for i in range(k)))
    return sorted(seen, reverse=True)


def cycles_of_3x_plus_d(d, limit, sign=1):
    """Cycles of x -> (3x+d)/2 or x/2 met from starting values 1..limit (positive x, sign=1) or -1..-limit."""
    found = {}
    for a in range(1, limit + 1):
        x, seen = sign * a, {}
        for step in range(5000):
            if x in seen:
                break
            seen[x] = step
            x = (3 * x + d) // 2 if x & 1 else x // 2
            if abs(x) > 10 ** 12:
                x = None
                break
        if x is None:
            continue
        cyc, y = [x], (3 * x + d) // 2 if x & 1 else x // 2
        while y != x:
            cyc.append(y)
            y = (3 * y + d) // 2 if y & 1 else y // 2
        found[min(cyc, key=abs)] = (len(cyc), sum(1 for c in cyc if c & 1))
    return found


neigh = []
for (k, s) in [(5, 3), (8, 5), (11, 7)]:
    D = 2 ** k - 3 ** s
    nk = necklaces(k, s)
    want = set()
    for w in nk:
        els = [cconst(w[i:] + w[:i]) for i in range(k)]         # elements of the scaled cycle, up to sign
        want.add(min(els))
    got = cycles_of_3x_plus_d(abs(D), 60000, sign=1 if D > 0 else -1) if D > 0 else cycles_of_3x_plus_d(-abs(D), 60000, sign=1)
    cell_cycles = {m for m, (ln, od) in got.items() if ln == k and od == s}
    neigh.append({"cell": [k, s], "d": D, "map": f"3x {'+' if D > 0 else '-'} {abs(D)}", "necklaces": len(nk),
                  "cycles_found_in_cell": len(cell_cycles), "all_necklaces_are_integer_cycles": {abs(m) for m in cell_cycles} == want,
                  "smallest_elements": sorted(abs(m) for m in cell_cycles)[:8], "all_cycles_found": len(got)})
    print(f"cell ({k},{s}), D = {D}: map {neigh[-1]['map']} on positive integers has {len(got)} cycles below the search bound, "
          f"{len(cell_cycles)} of them in this cell; = the {len(nk)} necklaces: {neigh[-1]['all_necklaces_are_integer_cycles']}")
J["neighbour_maps"] = neigh

# ---------------------------------------------------------------- C almost-closed curves
random.seed(3)
BITS, NORB, KLAG = 1024, 300, 200
TOL = 0.025                                   # octaves = 30 cents
hits = np.zeros(KLAG + 1)
tot = np.zeros(KLAG + 1)
best = np.full(KLAG + 1, np.inf)
for _ in range(NORB):
    x = random.getrandbits(BITS - 1) | (1 << (BITS - 1)) | 1
    L = []
    while x.bit_length() > 80:
        bl = x.bit_length()
        L.append(bl - 64 + math.log2(x >> (bl - 64)))
        x = (3 * x + 1) >> 1 if x & 1 else x >> 1
    L = np.array(L)
    for k in range(1, KLAG + 1):
        r = np.abs(L[k:] - L[:-k])
        hits[k] += np.count_nonzero(r < TOL)
        tot[k] += r.size
        best[k] = min(best[k], r.min())
share = hits / np.maximum(tot, 1)
lag_rows = []
for k in range(1, KLAG + 1):
    pred, near = 0.0, None
    for s in range(k + 1):
        c = abs(k - s * THETA)
        if near is None or c < near[0]:
            near = (c, s)
        if c < TOL:
            pred += math.comb(k, s) / 2 ** k
    lag_rows.append({"k": k, "s_best": near[1], "closest_possible_cents": 1200 * near[0], "closest_seen_cents": 1200 * float(best[k]),
                     "share_within_30_cents": float(share[k]), "predicted_share": pred, "collatz_steps": k + near[1]})
J["lags"] = lag_rows
rec, cur = [], math.inf
for r in lag_rows:
    if r["closest_possible_cents"] < cur:
        cur = r["closest_possible_cents"]
        rec.append((r["k"], r["s_best"], r["collatz_steps"], round(cur, 2)))
J["record_loops"] = rec
print("record loops (k, s, Collatz steps, cents from closing):", rec)
print("lag  s  cents   share within 30 cents: measured / predicted")
for r in lag_rows:
    if r["predicted_share"] > 0:
        print(f"{r['k']:4d} {r['s_best']:3d} {r['closest_possible_cents']:6.2f}   {r['share_within_30_cents']:.5f} / {r['predicted_share']:.5f}"
              f"   closest seen {r['closest_seen_cents']:.2f} c   ({r['collatz_steps']} Collatz steps)")
# next record beyond the table
k_next, s_next = 485, 306
J["next_record"] = {"k": k_next, "s": s_next, "collatz_steps": k_next + s_next, "cents": 1200 * abs(k_next - s_next * THETA)}

# ---------------------------------------------------------------- figure
hstyle.apply()
fig, axes = plt.subplots(1, 3, figsize=(16.5, 4.9))

ax = axes[0]
w = (1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0)                 # the dropping word that shadows the -17 cycle
k, s = len(w), sum(w)
x = Fraction(cconst(w), 2 ** k - 3 ** s)
r = residue(w)
ns = [r + j * 2 ** k for j in range(0, 6)]
ax.plot(ns, [apply_word(n, w) for n in ns], "o", color=hstyle.CAT[0], ms=5, label="members n of the class and where the word sends them")
grid = np.linspace(0, ns[-1] * 1.02, 50)
ax.plot(grid, grid, "-", color=hstyle.INK2, lw=0.8, label="n itself")
ax.plot(grid, float(x) + (3 ** s / 2 ** k) * (grid - float(x)), "-", color=hstyle.CAT[0], lw=1)
ax.plot([float(x)], [float(x)], "*", color=hstyle.CAT[1], ms=13, label=f"the class's closed curve x(w) = {float(x):.2f}")
ax.set_xlabel("n")
ax.set_ylabel("value after the 12-step word")
ax.set_title("A dropping class contracts toward its own fixed point")
ax.legend(fontsize=8, loc="upper left")

ax = axes[1]
ks = np.array([r_["k"] for r_ in lag_rows])
cl = np.array([r_["closest_possible_cents"] for r_ in lag_rows])
ax.semilogy(ks, cl, ".", color=hstyle.INK2, ms=4)
for (k_, s_, st, c) in rec:
    if k_ >= 8:
        ax.plot([k_], [c], "o", color=hstyle.CAT[1], ms=7)
        ax.annotate(f"{k_} steps\n({st} Collatz)", (k_, c), textcoords="offset points", xytext=(6, -4), fontsize=8, color=hstyle.INK)
ax.set_xlabel("loop length k (Terras steps)")
ax.set_ylabel("how nearly the loop can close (cents)")
ax.set_title("The tightest loops are the commas; the best has 137 steps")

ax = axes[2]
sel = [r_ for r_ in lag_rows if r_["predicted_share"] > 0]
xs_ = np.arange(len(sel))
ax.bar(xs_ - 0.2, [r_["predicted_share"] for r_ in sel], width=0.4, color=hstyle.INK2, label="binomial prediction")
ax.bar(xs_ + 0.2, [r_["share_within_30_cents"] for r_ in sel], width=0.4, color=hstyle.CAT[0], label="measured in 300 orbits of 1024-bit numbers")
ax.set_xticks(xs_)
ax.set_xticklabels([str(r_["k"]) for r_ in sel], fontsize=8)
ax.set_yscale("log")
ax.set_xlabel("loop length k")
ax.set_ylabel("share of windows that return within 30 cents")
ax.set_title("How often an orbit almost closes")
ax.legend(fontsize=8)
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m05_closed_curves.png")
mlib.save_json("m05_closed_curves", J)
print(f"done in {time.time() - t0:.0f}s")
