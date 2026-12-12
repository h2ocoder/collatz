"""M2 - Cycles as closed temperaments; dropping classes as their shadows.

A cyclic parity word w with k Terras steps, s of them odd, has exactly one
rational cycle (Bohm-Sontacchi 1978, Lagarias 1990):
        x(w) = C(w) / (2^k - 3^s).
Going once around multiplies by 3/2 at every odd element x_i, sharpened by
(1 + 1/(3 x_i)), and by 1/2 at every even element, so
        prod_i (3/2)(1 + 1/(3 x_i)) = 2^(k-s)        (exact).
Musical reading (Analogy, but the arithmetic is exact): s fifths, each tempered
by eps_i = 1200*log2(1 + 1/(3 x_i)) cents, close exactly on k - s octaves.  A
cyclic word is a circulating temperament with s notes; the comma 2^k/3^s is
shared out among the fifths in the proportions the word dictates.

  A. All necklaces of cells (3,2), (5,3), (8,5), (11,7), (19,12): exact cycles,
     temperings, the identity, the most and least equal temperaments.
  B. Size law: harmonic mean of the odd elements ~ s / (3 ln(2^k/3^s)).
  C. The integer cycles 1, -1, -5, -17 as temperaments.
  D. Sphere-of-Fifths link: the ball's "depth" (magnitude of the s-th Fourier
     coefficient of the word) against the evenness of the temperament.
  E. Shadows: for a record cell every necklace has exactly one rotation that
     stays on one side of its start; that rotation (plus one halving on the
     flat side) is a dropping word.  So the dropping class is the set of
     temperaments, each in one mode.  Counts are Known (Winkler 2026, and
     scripts/thirty_six/harmonic_cycles); the reading is the new part.
  F. How large a nontrivial cycle must be, in these words (Eliahou's inequality).
"""
from __future__ import annotations

import cmath
import itertools
import math
import time
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np

import mlib
from mlib import THETA

hstyle = mlib.hstyle
import matplotlib.pyplot as plt  # noqa: E402

t0 = time.time()
J: dict = {}


def canon(w):
    """Lexicographically largest rotation (ones first)."""
    k = len(w)
    return max(w[i:] + w[:i] for i in range(k))


def necklaces(k, s):
    seen = set()
    for ones in itertools.combinations(range(k), s):
        w = [0] * k
        for i in ones:
            w[i] = 1
        seen.add(canon(tuple(w)))
    return sorted(seen, reverse=True)


def cconst(w):
    """C(w) with T_w(x) = (3^s x + C(w)) / 2^k."""
    s = sum(w)
    c, seen = 0, 0
    for j, b in enumerate(w):
        if b:
            seen += 1
            c += 3 ** (s - seen) * 2 ** j
    return c


def cycle(w):
    """Exact rational cycle of the word: list of (element, is_odd_step)."""
    k, s = len(w), sum(w)
    x = Fraction(cconst(w), 2 ** k - 3 ** s)
    x0, out = x, []
    for b in w:
        out.append((x, b))
        x = (3 * x + 1) / 2 if b else x / 2
    assert x == x0
    return out


def temperings(w):
    """Cents by which each fifth of the word is tempered (positive = sharp)."""
    cyc = cycle(w)
    prod = Fraction(1)
    eps = []
    for x, b in cyc:
        if b:
            prod *= 3 + 1 / x
            f = 1 + 1 / (3 * x)
            eps.append(1200 * (math.log2(f.numerator) - math.log2(f.denominator)))
    assert prod == 2 ** len(w), "cycle identity failed"
    return eps, [x for x, b in cyc if b]


def depth(w):
    """|s-th Fourier coefficient| of the word as a subset of Z_k, divided by s."""
    k, s = len(w), sum(w)
    return abs(sum(cmath.exp(2j * math.pi * s * j / k) for j, b in enumerate(w) if b)) / s


def discrepancy(w):
    """Range of (#ones among the first j letters) - j*s/k: how far the ones stray from even spacing.
    Rotation invariant.  The maximally even word has the smallest possible value (< 1)."""
    k, s = len(w), sum(w)
    d, c = [0.0], 0
    for j, b in enumerate(w, 1):
        c += b
        d.append(c - j * s / k)
    return max(d) - min(d)


def euclid(k, s):
    w = [0] * k
    for j in range(s):
        w[(j * k) // s] = 1
    return canon(tuple(w))


def name(w):
    out, i = [], 0
    while i < len(w):
        j = i
        while j < len(w) and w[j] == w[i]:
            j += 1
        out.append(("1" if w[i] else "0") + (f"^{j - i}" if j - i > 1 else ""))
        i = j
    return " ".join(out)


# ---------------------------------------------------------------- A + B + D
CELLS = [(3, 2), (5, 3), (8, 5), (11, 7), (19, 12)]
cells_out = []
store = {}
for k, s in CELLS:
    comma = 1200 * (k - s * THETA)             # cents the fifths must gain in total (negative = lose)
    nk = necklaces(k, s)
    rows = []
    for w in nk:
        eps, xs = temperings(w)
        assert abs(sum(eps) - comma) < 1e-6
        hm = s / sum(1 / float(x) for x in xs)
        rows.append({"w": w, "eps": eps, "sd": float(np.std(eps)), "worst": max(eps, key=abs), "hm": hm,
                     "depth": depth(w) / depth(euclid(k, s)), "disc": discrepancy(w), "min_abs": min(abs(float(x)) for x in xs),
                     "integer": all(x.denominator == 1 for x in xs)})
    store[(k, s)] = rows
    eq = comma / s
    best = min(rows, key=lambda r: r["sd"])
    worst = max(rows, key=lambda r: r["sd"])
    hm_law = s / (3 * math.log(2.0 ** k / 3.0 ** s))
    rho = float(np.corrcoef([r["depth"] for r in rows], np.log([r["sd"] for r in rows]))[0, 1]) if len(rows) > 2 else None
    rho_d = float(np.corrcoef([r["disc"] for r in rows], np.log([r["sd"] for r in rows]))[0, 1]) if len(rows) > 2 else None
    cells_out.append({
        "k": k, "s": s, "D": 2 ** k - 3 ** s, "comma_cents": comma, "necklaces": len(nk), "equal_share_cents": eq,
        "most_equal": {"word": name(best["w"]), "is_euclidean": best["w"] == euclid(k, s),
                       "temperings": [round(e, 3) for e in best["eps"]], "sd": best["sd"]},
        "least_equal": {"word": name(worst["w"]), "temperings": [round(e, 3) for e in worst["eps"]], "sd": worst["sd"]},
        "hm_law": hm_law, "hm_range": [min(r["hm"] for r in rows), max(r["hm"] for r in rows)],
        "integer_cycles": [name(r["w"]) for r in rows if r["integer"]],
        "corr_depth_vs_log_unevenness": rho, "corr_discrepancy_vs_log_unevenness": rho_d,
    })
    c = cells_out[-1]
    print(f"cell ({k},{s}): D = {c['D']}, comma {comma:+.2f} cents, {len(nk)} necklaces; equal share {eq:+.3f} c/fifth")
    print(f"   most equal: {c['most_equal']['word']} (Euclidean: {c['most_equal']['is_euclidean']}) sd {best['sd']:.3f} c, "
          f"range [{min(best['eps']):+.2f}, {max(best['eps']):+.2f}]")
    print(f"   least equal: {c['least_equal']['word']} sd {worst['sd']:.2f} c, worst fifth {worst['worst']:+.2f} c")
    print(f"   harmonic mean of odd elements: law {hm_law:.2f}, actual range [{c['hm_range'][0]:.2f}, {c['hm_range'][1]:.2f}]"
          f"   integer cycles: {c['integer_cycles']}")
    if rho is not None:
        print(f"   log unevenness against depth on the ball: r = {rho:+.3f};  against the discrepancy of the word: r = {rho_d:+.3f}")
J["cells"] = cells_out

# ---------------------------------------------------------------- C integer cycles
ints = []
for label, w in [("1 -> 2 -> 1", (1, 0)), ("-1", (1,)), ("-5 -> -7 -> -10", (1, 1, 0)),
                 ("-17 cycle", (1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0))]:
    eps, xs = temperings(w)
    k, s = len(w), sum(w)
    ints.append({"cycle": label, "k": k, "s": s, "odd_elements": [int(x) for x in xs],
                 "temperings_cents": [round(e, 2) for e in eps], "total_cents": round(sum(eps), 2),
                 "tempered_fifths_cents": [round(701.955 + e, 2) + 0.0 for e in eps],
                 "equal_temperament_fifth": round(1200 * (k - s) / s, 2)})
    print(f"{label}: odd elements {ints[-1]['odd_elements']}, fifths {ints[-1]['tempered_fifths_cents']} cents "
          f"(equal: {ints[-1]['equal_temperament_fifth']}), total tempering {ints[-1]['total_cents']}")
J["integer_cycles"] = ints

# ---------------------------------------------------------------- E shadows
W1, W0 = THETA - 1.0, -1.0


def prefix_sums(w):
    out, a = [], 0.0
    for b in w:
        a += W1 if b else W0
        out.append(a)
    return out


def dropping_words(s):
    """All stopping-time words with s odd steps: every proper prefix above the start, the whole word below."""
    k = math.ceil(s * THETA) if s else 1
    out = []

    def rec(w, a, ones):
        if len(w) == k:
            if ones == s and a < 0:
                out.append(tuple(w))
            return
        if w and a <= 0:
            return
        if ones < s:
            rec(w + [1], a + W1, ones + 1)
        if w:
            rec(w + [0], a + W0, ones)
    rec([], 0.0, 0)
    return k, out


shadows = []
for s in range(1, 14):
    k, dw = dropping_words(s)
    km = k - 1
    flat_side = 3 ** s > 2 ** km           # the cell (k-1, s) is on the flat (negative) side
    row = {"s": s, "k": k, "dropping_words": len(dw), "sharp_cell": [k, s], "flat_cell": [km, s]}
    # sharp cell (k, s): how many necklaces have a dropping rotation, and how many rotations
    nk_sharp = necklaces(k, s)
    per = []
    dws = set(dw)
    for w in nk_sharp:
        rots = {w[i:] + w[:i] for i in range(k)}
        per.append(sum(1 for r in rots if r in dws))
    row["sharp_necklaces"] = len(nk_sharp)
    row["sharp_necklaces_with_dropping_rotation"] = int(sum(1 for c in per if c))
    row["max_dropping_rotations_per_necklace"] = max(per)
    # flat cell (k-1, s): rotations whose prefix sums are all positive; append 0 -> dropping word
    if flat_side and km >= 1:
        nk_flat = necklaces(km, s)
        cnt, hit = [], 0
        for w in nk_flat:
            rots = {w[i:] + w[:i] for i in range(km)}
            good = [r for r in rots if min(prefix_sums(r)) > 0]
            cnt.append(len(good))
            hit += sum(1 for r in good if r + (0,) in dws)
        row["flat_necklaces"] = len(nk_flat)
        row["flat_good_rotations_min_max"] = [min(cnt), max(cnt)]
        row["flat_good_rotations_total"] = int(sum(cnt))
        row["flat_good_plus_zero_is_dropping"] = hit == sum(cnt)
    row["winkler_lower"] = math.comb(km, s) / km if km else None
    row["winkler_upper"] = math.comb(k, s) / k
    shadows.append(row)
    print(f"s={s:2d} k={k:2d}: {len(dw):5d} dropping words | sharp cell ({k},{s}): {row['sharp_necklaces']} necklaces, "
          f"{row['sharp_necklaces_with_dropping_rotation']} with a dropping rotation (max {row['max_dropping_rotations_per_necklace']} each)"
          + (f" | flat cell ({km},{s}): {row['flat_necklaces']} necklaces, good rotations each {row['flat_good_rotations_min_max']}, "
             f"total {row['flat_good_rotations_total']}" if "flat_necklaces" in row else ""))
J["shadows"] = shadows

# the shadow of the -17 cycle: the dropping word 1111 0 111 000 + 0, residue mod 2^12
w17 = (1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0)
n17 = (-17) % 2 ** 11
orb = [n17]
for _ in range(12):
    x = orb[-1]
    orb.append((3 * x + 1) // 2 if x & 1 else x // 2)
J["shadow_of_minus_17"] = {"n": n17, "orbit_12_steps": orb, "parity": [x & 1 for x in orb[:12]],
                           "same_word_as_cycle": tuple(x & 1 for x in orb[:11]) == w17, "drops_at_12": orb[12] < n17 <= min(orb[1:12])}
print("shadow of the -17 cycle:", J["shadow_of_minus_17"])

# every dropping class of s = 12 is the 2-adic shadow of one rational cycle of cell (19, 12)
k12, dw12 = dropping_words(12)
ok = 0
for w in dw12:
    wc = w[:19]
    x = Fraction(cconst(wc), 2 ** 19 - 3 ** 12)
    r = (x.numerator * pow(x.denominator, -1, 2 ** 19)) % 2 ** 19     # x mod 2^19 as a 2-adic integer
    n, good = r, True
    for b in wc:
        good &= (n & 1) == b
        n = (3 * n + 1) // 2 if n & 1 else n // 2
    ok += good
J["shadow_s12"] = {"dropping_words": len(dw12), "residue_equals_cycle_point_mod_2^19": ok}
print(f"s=12: {len(dw12)} dropping words; residue = rational cycle point mod 2^19 in {ok} cases")

# ---------------------------------------------------------------- F how large a nontrivial cycle must be
getcontext().prec = 70
TH = Decimal(3).ln() / Decimal(2).ln()
LN2 = Decimal(2).ln()


def smallest_cell(X):
    """Smallest s with 0 < k - s*theta < s / (3 X ln 2): a cycle with all elements > X needs such a cell."""
    c = 1 / (3 * Decimal(X) * LN2)
    lo, hi = (1, 1), (2, 1)                    # k/s below and above theta
    while True:
        k, s = lo[0] + hi[0], lo[1] + hi[1]
        d = Decimal(k) - Decimal(s) * TH
        if d > 0:
            hi = (k, s)
            if d < Decimal(s) * c:
                return k, s, float(d)
        else:
            lo = (k, s)


bounds = []
for label, X in [("2^40", 2 ** 40), ("2^68", 2 ** 68), ("2^71", 2 ** 71)]:
    k, s, d = smallest_cell(X)
    bounds.append({"verified_to": label, "k": k, "s": s, "collatz_steps": k + s, "comma_octaves": d})
    print(f"all n < {label} reach 1  =>  a nontrivial cycle has at least s = {s:,} fifths, k = {k:,} Terras steps")
J["cycle_size_bounds"] = bounds

# the ladder of commas: how large the notes of a temperament in that cell must be
ladder = []
for k, s in [(2, 1), (3, 2), (5, 3), (8, 5), (11, 7), (19, 12), (27, 17), (46, 29), (65, 41), (84, 53), (485, 306), (1054, 665)]:
    c = k - s * THETA
    ladder.append({"k": k, "s": s, "side": "sharp" if c > 0 else "flat", "comma_cents": 1200 * c,
                   "harmonic_mean": s / (3 * math.log(2) * c)})
J["ladder"] = ladder

# ---------------------------------------------------------------- figure
hstyle.apply()
fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.2))

ax = axes[0, 0]
rows = store[(19, 12)]
best = min(rows, key=lambda r: r["sd"])
worst = max(rows, key=lambda r: r["sd"])
mid = sorted(rows, key=lambda r: r["sd"])[len(rows) // 2]
xs = np.arange(1, 13)
for r, col, lab in [(worst, hstyle.CAT[1], "least equal: " + name(worst["w"])), (mid, hstyle.CAT[3], "a typical one"),
                    (best, hstyle.CAT[0], "most equal: the maximally even word")]:
    ax.plot(xs, r["eps"], "o-", color=col, ms=4, lw=1.2, label=lab)
ax.axhline(-23.46 / 12, color=hstyle.INK2, lw=0.9, ls="--")
ax.annotate("12-tone equal temperament: -1.955", (12, -23.46 / 12), textcoords="offset points", xytext=(0, 5), ha="right",
            fontsize=8, color=hstyle.INK2)
ax.set_xlabel("fifth number around the cycle")
ax.set_ylabel("tempering of that fifth (cents)")
ax.set_title("Cell (19, 12): 2652 ways to share out the Pythagorean comma")
ax.set_xticks(xs)
ax.legend(fontsize=8, loc="lower right")

ax = axes[0, 1]
r17 = next(i for i in ints if i["cycle"] == "-17 cycle")
ax.bar(np.arange(1, 8), r17["tempered_fifths_cents"], color=hstyle.CAT[0], width=0.62)
ax.axhline(701.955, color=hstyle.INK2, lw=0.9, ls="--")
ax.axhline(r17["equal_temperament_fifth"], color=hstyle.CAT[1], lw=1.1)
ax.annotate("pure fifth 701.96", (7.4, 701.955), textcoords="offset points", xytext=(0, 3), ha="right", fontsize=8, color=hstyle.INK2)
ax.annotate("7-tone equal temperament 685.71", (0.62, r17["equal_temperament_fifth"]), textcoords="offset points", xytext=(0, 3),
            ha="left", fontsize=8, color=hstyle.CAT[1])
for i, (x, v) in enumerate(zip(r17["odd_elements"], r17["tempered_fifths_cents"])):
    ax.annotate(str(x), (i + 1, 652), ha="center", fontsize=8, color=hstyle.INK)
ax.set_ylim(650, 706)
ax.set_xlabel("the seven odd elements of the cycle")
ax.set_ylabel("size of the fifth (cents)")
ax.set_title("The -17 cycle is a seven-note temperament")

ax = axes[1, 0]
ax.scatter([r["disc"] for r in rows], [r["sd"] for r in rows], s=5, color=hstyle.CAT[0], alpha=0.55, lw=0)
ax.set_yscale("log")
ax.set_xlabel("discrepancy of the word: how far its fifths stray from even spacing")
ax.set_ylabel("unevenness of the temperament (sd, cents)")
ax.set_title("An evenly spread word is an equal temperament")
c19 = next(c for c in cells_out if c["k"] == 19)
ax.annotate(f"r = {c19['corr_discrepancy_vs_log_unevenness']:+.2f} (log scale)\n"
            f"depth on the Sphere of Fifths: r = {c19['corr_depth_vs_log_unevenness']:+.2f}",
            (0.03, 0.95), xycoords="axes fraction", va="top", fontsize=8.5, color=hstyle.INK)

ax = axes[1, 1]
for side, col in (("sharp", hstyle.CAT[1]), ("flat", hstyle.CAT[0])):
    pts = [l for l in ladder if l["side"] == side]
    ax.semilogy([l["s"] for l in pts], [abs(l["harmonic_mean"]) for l in pts], "o", color=col, ms=6,
                label=f"{side} side: fifths must be {'sharpened (positive integers)' if side == 'sharp' else 'flattened (negative integers)'}")
for l in ladder:
    ax.annotate(f"({l['k']},{l['s']})", (l["s"], abs(l["harmonic_mean"])), textcoords="offset points", xytext=(5, -3), fontsize=7.5,
                color=hstyle.INK)
ax.set_xscale("log")
ax.set_xlabel("number of fifths s in the cell")
ax.set_ylabel("required size of the notes: s / (3 ln comma)")
ax.set_title("The smaller the comma, the larger a cycle's numbers must be")
ax.legend(fontsize=8, loc="upper left")
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m02_temperaments.png")

mlib.save_json("m02_temperaments", J)
print(f"done in {time.time() - t0:.0f}s")
