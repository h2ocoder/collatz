"""M2b - Which tunings are dropping words: the factorisation at record lows.

Weights: an odd step +(theta - 1), an even step -1.  A dropping word of class s has
length k(s) = ceil(s*theta), stays above its start until its last step and ends
below it.  Put f(s) = k(s) - s*theta, the amount by which it ends below.  Class 0 is
the lone halving "0" (an even number drops at once): k(0) = 1, f(0) = 1.

Theorem (first-passage factorisation).  Let w be a cyclic word with k steps, s of
them odd, on the sharp side (2^k > 3^s).  Continue its walk P periodically, so that
P(t + k) = P(t) - c with c = k - s*theta > 0.  Call t a record low if P(t) < P(u)
for every u < t.  Record lows repeat with period k.  The piece of w between two
consecutive record lows is a dropping word, and conversely a cyclic sequence of
dropping words has its record lows exactly at the joins.  Hence

    necklaces of the sharp cell (k, s)   <->   cyclic sequences of dropping words
                                               whose classes add to s and lengths to k.

Checked here
  A. (exhaustive, s <= 13)  Every factor is a dropping word; a necklace has a
     dropping rotation iff its walk sets exactly one record low per lap.
  B. The number of necklaces of each cell is recovered from the numbers d(j) of
     dropping words alone (cyclic sequences counted by Burnside).
  C. Marking the start of a word gives, with k = k(s),
         k d(s) = C(k, s) - sum_{0<j<s, f(j)<f(s)} k(j) d(j) V(s-j),
         V(s)   = d(s)    + sum_{0<j<s, f(j)<f(s)} d(j) V(s-j),        V(0) = 1,
     a recursion for d(s) (OEIS A100982) in binomial coefficients.  Checked against
     a direct lattice-path count for every s <= 1000.
  D. All necklaces of the tight cell are dropping words iff f(s) is smaller than
     every earlier f(j) (Winkler 2026): s = 1, 3, 5, 17, 29, 41, 306, ...
  E. Examples: the 36 seven-note tunings that are not dropping words, and the
     diatonic pattern (maximally even 7 in 12) = 10 . 11010 . 11010.
All comparisons of walk heights are exact (powers of 2 against powers of 3).
"""
from __future__ import annotations

import itertools
import math
import time
from collections import Counter
from math import comb, gcd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import mlib  # noqa: E402
from mlib import THETA, hstyle  # noqa: E402

t0 = time.time()
J: dict = {}
W1, W0 = THETA - 1.0, -1.0


SBIG = 1000
POW3 = [1]
for _ in range(SBIG + 1):
    POW3.append(POW3[-1] * 3)
KL = [1] + [POW3[i].bit_length() for i in range(1, SBIG + 1)]    # class 0 is the lone halving "0", one step
POW2 = [1 << i for i in range(KL[SBIG] + 2)]


def klen(s: int) -> int:
    """Length of a dropping word of class s: the smallest k >= 1 with 2^k > 3^s (ceil(s*theta) for s >= 1)."""
    return KL[s]


def below(do: int, dj: int) -> bool:
    """Is do*theta - dj < 0, exactly?  (do odd steps and dj steps in all, either sign.)"""
    if do == 0 and dj == 0:
        return False
    if do >= 0 and dj <= 0:
        return False
    if do <= 0 and dj >= 0:
        return True
    if do > 0:
        return POW3[do] < POW2[dj]
    return POW3[-do] > POW2[-dj]


def frac(s: int):
    """f(s) = k(s) - s*theta as a float, for display; comparisons use f_less."""
    return klen(s) - s * THETA


def f_less(a: int, b: int) -> bool:
    """Is f(a) < f(b), exactly?  f(a) - f(b) = (k(a) - k(b)) - (a - b)*theta."""
    return below(b - a, klen(b) - klen(a))


# ---------------------------------------------------------------- dropping words, two ways
def dropping_words(s):
    """Every word with s odd steps whose proper prefixes stay above the start and which ends below."""
    k = klen(s)
    out = []

    def rec(w, ones):
        j = len(w)
        if j == k:
            if ones == s:
                out.append(tuple(w))
            return
        if j and not below(-ones, -j):          # prefix height ones*theta - j must be > 0
            return
        if ones < s:
            rec(w + [1], ones + 1)
        if j:
            rec(w + [0], ones)
    rec([], 0)
    return out


def count_dropping(smax):
    """d(s) for s <= smax by counting lattice paths that stay above the start (no enumeration)."""
    kmax = klen(smax)
    row = [0] * (smax + 1)          # row[o] = number of valid prefixes with j steps, o of them odd
    row[0] = 1
    d = [0] * (smax + 1)
    need = {klen(s) - 1: s for s in range(1, smax + 1)}
    for j in range(1, kmax):
        new = [0] * (smax + 1)
        p2 = POW2[j]
        for o in range(1, min(j, smax) + 1):
            if POW3[o] > p2:                    # height o*theta - j > 0
                new[o] = row[o] + row[o - 1]
        row = new
        if j in need:
            d[need[j]] = row[need[j]]           # the last step is the halving that takes it below
    d[0] = 1                                    # the lone halving
    d[1] = 1 if smax >= 1 else 0
    return d


SMAX_ENUM = 13
DW = {s: set(dropping_words(s)) for s in range(1, SMAX_ENUM + 1)}
DW[0] = {(0,)}
d_path = count_dropping(SBIG)
assert all(len(DW[s]) == d_path[s] for s in DW), "enumeration and path count disagree"
J["dropping_word_counts"] = [d_path[s] for s in range(1, 21)]
print("d(s), s = 1..20:", J["dropping_word_counts"])


# ---------------------------------------------------------------- A. factorise every necklace
def canon(w):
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


def record_lows(w):
    """Positions r in [0, k) that are record lows of the periodic walk of w (exact)."""
    k = len(w)
    o = [0]
    for b in w + w:
        o.append(o[-1] + b)
    recs = []
    for r in range(k, 2 * k):
        if all(below(o[r] - o[u], r - u) for u in range(r - k, r)):
            recs.append(r - k)
    return recs


def factorise(w):
    k = len(w)
    recs = record_lows(w)
    ww = w + w
    out = []
    for i, r in enumerate(recs):
        nxt = recs[i + 1] if i + 1 < len(recs) else recs[0] + k
        out.append(ww[r:nxt])
    return recs, out


cells = []
for s in range(1, SMAX_ENUM + 1):
    for extra in (0, 1):
        k = klen(s) + extra
        if extra and s > 10:
            continue
        nk = necklaces(k, s)
        by_R = Counter()
        by_type = Counter()
        bad = 0
        mismatch = 0
        for w in nk:
            recs, fs = factorise(w)
            for f in fs:
                c = sum(f)
                if len(f) != klen(c) or f not in DW[c]:
                    bad += 1
            R = len(fs)
            by_R[R] += 1
            by_type[tuple(sorted(sum(f) for f in fs))] += 1
            has_drop = (extra == 0) and any((w[i:] + w[:i]) in DW[s] for i in range(k))
            if has_drop != (R == 1 and extra == 0):
                mismatch += 1
        cells.append({"k": k, "s": s, "tight": extra == 0, "necklaces": len(nk),
                      "factors_that_are_not_dropping_words": bad,
                      "necklaces_where_one_record_low_and_dropping_rotation_disagree": mismatch,
                      "by_number_of_factors": dict(sorted(by_R.items())),
                      "by_classes": {"+".join(map(str, t)): n for t, n in sorted(by_type.items(), key=lambda x: (len(x[0]), x[0]))}})
        if extra == 0:
            print(f"cell ({k},{s}): {len(nk)} necklaces; one factor: {by_R.get(1, 0)} (dropping words: {d_path[s]}); "
                  f"number of factors {dict(sorted(by_R.items()))}; bad factors {bad}; disagreements {mismatch}", flush=True)
J["cells"] = cells
assert all(c["factors_that_are_not_dropping_words"] == 0 for c in cells)
assert all(c["necklaces_where_one_record_low_and_dropping_rotation_disagree"] == 0 for c in cells)
assert all(c["by_number_of_factors"].get(1, 0) == (d_path[c["s"]] if c["tight"] else 0) for c in cells)

# ---------------------------------------------------------------- B. necklace counts from d alone
def phi(n):
    return sum(1 for i in range(1, n + 1) if gcd(i, n) == 1)


def sequences_exact(smax, kmax, rmax):
    """Wr[r][s][k] = number of sequences of exactly r dropping words with classes adding to s, lengths to k."""
    Wr = [[[0] * (kmax + 1) for _ in range(smax + 1)] for _ in range(rmax + 1)]
    Wr[0][0][0] = 1
    for r in range(1, rmax + 1):
        for s in range(0, smax + 1):
            for k in range(1, kmax + 1):
                tot = 0
                for j in range(0, s + 1):
                    kj = klen(j)
                    if kj <= k:
                        tot += d_path[j] * Wr[r - 1][s - j][k - kj]
                Wr[r][s][k] = tot
    return Wr


KMAX_B = klen(SMAX_ENUM) + 1
Wr = sequences_exact(SMAX_ENUM, KMAX_B, KMAX_B)
count_check = []
for c in cells:
    k, s = c["k"], c["s"]
    pred = 0
    pred_by_R = {}
    for r in range(1, k + 1):
        tot = 0
        for g in range(1, r + 1):
            if r % g == 0 and s % g == 0 and k % g == 0:
                tot += phi(g) * Wr[r // g][s // g][k // g]
        assert tot % r == 0
        if tot:
            pred_by_R[r] = tot // r
        pred += tot // r
    formula = sum(phi(g) * comb(k // g, s // g) for g in range(1, k + 1) if k % g == 0 and s % g == 0) // k
    ok = pred == c["necklaces"] == formula and pred_by_R == c["by_number_of_factors"]
    count_check.append({"k": k, "s": s, "enumerated": c["necklaces"], "from_dropping_counts": pred, "necklace_formula": formula, "agree": ok})
J["necklace_counts_from_dropping_counts"] = count_check
assert all(x["agree"] for x in count_check)
print(f"B. necklace counts of {len(count_check)} cells recovered from the dropping-word counts alone, factor count by factor count: all agree")

# ---------------------------------------------------------------- C. the recursion
d_rec = [0] * (SBIG + 1)
V = [0] * (SBIG + 1)
V[0] = 1
terms = [0] * (SBIG + 1)
for s in range(1, SBIG + 1):
    k = klen(s)
    js = [j for j in range(1, s) if f_less(j, s)]
    terms[s] = len(js)
    rest = sum(klen(j) * d_rec[j] * V[s - j] for j in js)
    num = comb(k, s) - rest
    assert num % k == 0 and num > 0, s
    d_rec[s] = num // k
    V[s] = d_rec[s] + sum(d_rec[j] * V[s - j] for j in js)
agree = all(d_rec[s] == d_path[s] for s in range(1, SBIG + 1))
# the usual recursion cuts a word at its first crossing (recorded in OEIS A100982); a third computation
SFIRST = 400
d_first = [1, 1] + [0] * (SFIRST - 1)
for s in range(2, SFIRST + 1):
    k = klen(s)
    d_first[s] = comb(k - 2, s - 1) - sum(d_first[i] * comb(k - 1 - klen(i), s - i) for i in range(1, s))
agree_first = d_first[1:] == d_path[1:SFIRST + 1]
assert agree_first
records = [s for s in range(1, SBIG + 1) if terms[s] == 0]
J["recursion"] = {"checked_up_to_s": SBIG, "agrees_with_lattice_path_count": agree,
                  "first_crossing_recursion_checked_up_to_s": SFIRST, "first_crossing_recursion_agrees": agree_first,
                  "number_of_correction_terms": {str(s): terms[s] for s in (7, 12, 53, 100, 306, 359, 665, 1000)},
                  "f": {str(s): frac(s) for s in range(1, 14)},
                  "V": [V[s] for s in range(0, 14)],
                  "orders_with_no_correction_term": records,
                  "closed_form_at_those_orders": {str(s): (d_path[s] == comb(klen(s), s) // klen(s)) for s in records},
                  "d_17": d_path[17], "d_29": str(d_path[29]), "digits_of_d_1000": len(str(d_path[1000]))}
assert agree
print(f"   first-crossing recursion agrees for every s <= {SFIRST}: {agree_first}; f(s), s = 1..13: {[round(frac(s), 3) for s in range(1, 14)]}")
print(f"   V(0..13) = {[V[s] for s in range(0, 14)]}; correction terms at s = 7, 12, 53, 100, 306, 1000: {[terms[s] for s in (7, 12, 53, 100, 306, 1000)]}")
print(f"C. recursion agrees with the lattice-path count for every s <= {SBIG}; no correction term at s = {records}; "
      f"there d(s) = C(k, s)/k: {all(J['recursion']['closed_form_at_those_orders'].values())}; d(17) = {d_path[17]}")
# worked example s = 7
k7 = klen(7)
ex = [(j, klen(j), d_path[j], V[7 - j]) for j in range(1, 7) if f_less(j, 7)]
J["worked_example_s7"] = {"k": k7, "binomial": comb(k7, 7), "terms_j_kj_dj_V": ex,
                          "sum_of_terms": sum(a * b * c for _, a, b, c in ex), "d7": d_path[7]}
print(f"   s = 7: C(12,7) = {comb(k7, 7)}; terms (j, k(j), d(j), V(7-j)) = {ex}; "
      f"12 d(7) = {comb(k7, 7)} - {sum(a * b * c for _, a, b, c in ex)} = {12 * d_path[7]}")

# ---------------------------------------------------------------- the share of words that drop, by band of f
bands = {"below f(5)": [], "f(5) to f(3)": [], "f(3) to f(1)": [], "above f(1)": []}
for s in range(6, 301):
    sh = d_path[s] * klen(s) / comb(klen(s), s)
    key = ("below f(5)" if f_less(s, 5) else "f(5) to f(3)" if f_less(s, 3) else "f(3) to f(1)" if f_less(s, 1) else "above f(1)")
    bands[key].append(sh)
J["share_of_words_that_are_rotations_of_a_dropping_word_s_6_to_300"] = {
    k_: {"orders": len(v), "min": min(v), "max": max(v)} for k_, v in bands.items()}
print("share of words that are rotations of a dropping word, s = 6..300, by band of f(s):",
      {k_: (len(v), round(min(v), 3), round(max(v), 3)) for k_, v in bands.items()})

# ---------------------------------------------------------------- E. examples
def euclid(k, s):
    return tuple(1 if (i * s) % k < s else 0 for i in range(k))


def show(f):
    return "".join(map(str, f))


ex_words = {}
for s in (7, 12):
    k = klen(s)
    me = canon(euclid(k, s))
    recs, fs = factorise(me)
    ex_words[f"maximally even {s} in {k}"] = {"word": show(me), "factors": [show(f) for f in fs], "classes": [sum(f) for f in fs]}
m17 = (1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 0)            # the -17 cycle's word plus one halving
recs17, fs17 = factorise(m17)
ex_words["-17 cycle plus a halving"] = {"word": show(m17), "factors": [show(f) for f in fs17], "classes": [sum(f) for f in fs17]}
J["examples"] = ex_words
c127 = next(c for c in cells if c["k"] == 12 and c["s"] == 7)
J["seven_note_tunings"] = c127["by_classes"]
print("E.", {k_: v["factors"] for k_, v in ex_words.items()})
print("   the 66 seven-note tunings by the classes of their factors:", c127["by_classes"])

# ---------------------------------------------------------------- figure
hstyle.apply()
fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))


def walk(w, laps=2):
    P = [0.0]
    for b in w * laps:
        P.append(P[-1] + (W1 if b else W0))
    return np.array(P)


ax = axes[0]
dia = canon(euclid(12, 7))
recs_d, fs_d = factorise(dia)
dia = dia[recs_d[0]:] + dia[:recs_d[0]]                 # start at a record low
recs_d, fs_d = factorise(dia)
for w, col, lab, ms in ((m17, hstyle.CAT[0], "the −17 tuning: one record low per lap, a dropping word", 10),
                        (dia, hstyle.CAT[1], "the diatonic pattern: three per lap, 10 · 11010 · 11010", 5.5)):
    P = walk(w)
    ax.plot(np.arange(P.size), P, color=col, lw=1.6, label=lab)
    rr, _ = factorise(w)
    pts = [r + 12 * lap for lap in range(3) for r in rr if r + 12 * lap <= 24]
    ax.plot(pts, P[pts], "o", color=col, ms=ms, mec="white", mew=0.8)
ax.axvline(12, color=hstyle.AXIS, lw=0.8)
ax.axhline(0, color=hstyle.AXIS, lw=0.8)
ax.set_xlabel("step (two laps of the cycle)")
ax.set_ylabel("height of the walk (octaves)")
ax.set_title("Cut a tuning at the record lows of its walk")
ax.set_ylim(-2.9, 3.4)
ax.legend(fontsize=8, loc="lower left")

ax = axes[1]
tight = [c for c in cells if c["tight"]]
xs = [c["s"] for c in tight]
bottom = np.zeros(len(tight))
for R, col in zip((1, 2, 3, 4), (hstyle.CAT[0], hstyle.CAT[1], hstyle.CAT[2], hstyle.CAT[3])):
    if R < 4:
        vals = np.array([c["by_number_of_factors"].get(R, 0) / c["necklaces"] for c in tight])
        lab = "one factor: a dropping word" if R == 1 else f"{R} factors"
    else:
        vals = np.array([sum(v for r, v in c["by_number_of_factors"].items() if r >= 4) / c["necklaces"] for c in tight])
        lab = "4 or more"
    ax.bar(xs, vals, bottom=bottom, color=col, width=0.72, label=lab, edgecolor="white", linewidth=0.6)
    bottom += vals
for c in tight:
    ax.annotate(f"{c['by_number_of_factors'].get(1, 0)}/{c['necklaces']}", (c["s"], 1.01), ha="center", va="bottom", fontsize=6.6,
                color=hstyle.INK2, rotation=90)
ax.set_ylim(0, 1.32)
ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_xticks(xs)
ax.set_xlabel("fifths s (cell with ⌈s·log₂3⌉ steps)")
ax.set_ylabel("share of the cell's tunings")
ax.set_title("How many dropping words a tuning splits into")
ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=4, frameon=False, columnspacing=1.2, handlelength=1.2)

ax = axes[2]
ss = np.arange(1, 61)
ff = np.array([frac(int(s)) for s in ss])
share = np.array([d_path[int(s)] * klen(int(s)) / comb(klen(int(s)), int(s)) for s in ss])
ax.scatter(ff, share, s=18, color=hstyle.CAT[0], zorder=3)
for s in (1, 3, 2, 4, 7, 12, 53):
    ax.annotate(f"s = {s}" if s == 1 else str(s), (frac(s), share[s - 1]), textcoords="offset points", xytext=(4, 3), fontsize=8, color=hstyle.INK)
ax.annotate("5, 17, 29, 41", (frac(5), 1.0), textcoords="offset points", xytext=(6, -12), fontsize=8, color=hstyle.INK)
for s in (5, 3, 1):
    ax.axvline(frac(s), color=hstyle.AXIS, lw=0.8, ls="--", zorder=1)
ax.set_xlabel("how far the cell is on the sharp side: ⌈s·log₂3⌉ − s·log₂3")
ax.set_ylabel("share of words that are rotations of a dropping word")
ax.set_title("The nearer the comma, the more tunings drop")
ax.set_ylim(0, 1.05)
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m02b_factorisation.png")

mlib.save_json("m02b_factorisation", J)
print(f"done in {time.time() - t0:.0f}s")
