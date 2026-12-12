"""M4f - The comb's heights depend on how strictly "same size" is taken.

The positions of the comb's teeth are exact.  Their heights are not fixed numbers:
the share of pairs with EQUAL total stopping time grows as the two sizes are
brought closer, without levelling off.  This script measures that and shows why.

A. Windows of consecutive integers below 2^28, relative widths from 1% down to
   0.001%: the height of the unison tooth and of nine others.
B. Unrelated large numbers: 100-bit n and n + d with d about eps*n, eps from 1e-2
   down to 1e-15.  Here d is astronomically large (2^50 at the smallest eps), so
   nothing depends on the two integers being near each other in absolute terms.
C. The mechanism.  For every pair of B, the first value the two orbits have in
   common.  Claim checked: a pair with equal stopping times met at the same step,
   and the closer the two sizes, the larger the values at which pairs can have
   met (up to about 1/eps).  Pairs with unequal stopping times meet only at small
   values.

Why: if two orbits reach a common value v after t and t' steps with o and o' odd
ones, then log2(n'/n) = (t' - t) - (o' - o)*log2(3) + (what the +1s added before
v), and the +1s add about 1/v.  For sizes closer than the smallest comma that
fits, that forces t' = t and o' = o.

Under a minute once the sieve exists.
"""
from __future__ import annotations

import math
import random
import time
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import mlib
from mlib import hstyle

t0 = time.time()
sig16, _ = mlib.load_tables(28)
N = sig16.size
KS = [0, 8, 11, 19, 27, 38, 46, 57, 65, 84]
J = {"teeth": KS}

# ---------------------------------------------------------------- A windows of consecutive integers
rng = np.random.default_rng(11)


def comb(lo, hi, w, nwin):
    """Mean over random windows [a, a(1+w)) in [lo, hi) of P(sigma(x) - sigma(y) = k), x != y from the window."""
    per = []
    for _ in range(nwin):
        a = int(rng.integers(lo, int(hi / (1 + w))))
        b = int(a * (1 + w))
        h = np.bincount(sig16[a:b].astype(np.int64)).astype(np.float64)
        n = b - a
        row = [(h * (h - 1)).sum() if k == 0 else (h[k:] * h[:-k]).sum() for k in KS]
        per.append(np.array(row) / (n * (n - 1)))
    per = np.array(per)
    return per.mean(axis=0), per.std(axis=0) / math.sqrt(nwin)


WIDTHS = [(1e-2, 200), (3e-3, 300), (1e-3, 400), (2e-4, 600), (5e-5, 800), (1e-5, 1500)]
J["windows"] = {}
for lo in (N // 2, N // 16):
    rows = []
    for w, nwin in WIDTHS:
        m, se = comb(lo, 2 * lo, w, nwin)
        rows.append({"relative_width": w, "windows": nwin, "integers_per_window": int(1.5 * lo * w),
                     "share": {str(k): float(x) for k, x in zip(KS, m)}, "se": {str(k): float(x) for k, x in zip(KS, se)}})
        print(f"[2^{int(math.log2(lo))}, 2^{int(math.log2(lo)) + 1}) width {w:.0e}: equal {100 * m[0]:.2f}% +- {100 * se[0]:.2f}; "
              + ", ".join(f"{k}: {100 * x:.2f}" for k, x in zip(KS[1:], m[1:])), flush=True)
    J["windows"][f"2^{int(math.log2(lo))}"] = rows

# ---------------------------------------------------------------- B, C unrelated 100-bit numbers
random.seed(9)
BITS, NPAIR = 100, 20000


def orbit(n):
    out = [n]
    while n != 1:
        n = (3 * n + 1) >> 1 if n & 1 else n >> 1
        out.append(n)
    return out


J["pairs_100_bit"] = []
keep = {}
for eps in (1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-15):
    eq = 0
    same_index = 0
    dec_eq, dec_un = Counter(), Counter()
    worst = -99.0
    c19 = 0
    for _ in range(NPAIR):
        n = random.getrandbits(BITS - 1) | (1 << (BITS - 1))
        d = max(int(n * eps * random.uniform(0.5, 1.0)), 1)
        a, b = orbit(n), orbit(n + d)
        where = {v: i for i, v in enumerate(b)}
        for i, v in enumerate(a):                    # the first value the two orbits share
            j = where.get(v)
            if j is not None:
                break
        c19 += abs(len(a) - len(b)) == 19
        if len(a) == len(b):
            eq += 1
            same_index += i == j
            dec_eq[int(math.log10(v))] += 1
            worst = max(worst, math.log10(v * d / n))
        else:
            dec_un[int(math.log10(v))] += 1
    p = eq / NPAIR
    rec = {"eps": eps, "pairs": NPAIR, "equal": p, "se": math.sqrt(p * (1 - p) / NPAIR),
           "differ_by_19_either_sign": c19 / NPAIR,
           "equal_pairs_that_met_at_the_same_step": same_index / max(eq, 1),
           "equal_pairs_first_common_value_by_decade": {str(k): c / NPAIR for k, c in sorted(dec_eq.items())},
           "unequal_pairs_first_common_value_by_decade": {str(k): c / NPAIR for k, c in sorted(dec_un.items())},
           "largest_log10_of_first_common_value_times_separation": worst,
           "unequal_pairs_largest_decade": max(dec_un)}
    J["pairs_100_bit"].append(rec)
    keep[eps] = rec
    print(f"100-bit pairs, separation {eps:.0e}: equal {100 * p:.2f}% +- {100 * rec['se']:.2f}; met at the same step {100 * rec['equal_pairs_that_met_at_the_same_step']:.1f}%; "
          f"equal pairs first meet at up to 10^{max(dec_eq)}; unequal pairs never above 10^{max(dec_un) + 1}   [{time.time() - t0:.0f}s]", flush=True)
mlib.save_json("m04f_unison_and_window", J)

# ---------------------------------------------------------------- figure
hstyle.apply()
fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))

ax = axes[0]
for key, col, lab in (("2^27", hstyle.CAT[0], "two integers of one window, near 2²⁷"), ("2^24", hstyle.CAT[2], "the same, near 2²⁴")):
    r = J["windows"][key]
    ax.errorbar([x["relative_width"] for x in r], [100 * x["share"]["0"] for x in r], yerr=[200 * x["se"]["0"] for x in r],
                color=col, marker="o", ms=5, mec="white", mew=0.7, lw=1.5, capsize=2, label=lab)
r = J["pairs_100_bit"]
ax.errorbar([x["eps"] for x in r], [100 * x["equal"] for x in r], yerr=[200 * x["se"] for x in r], color=hstyle.CAT[1],
            marker="s", ms=5, mec="white", mew=0.7, lw=1.5, capsize=2, label="two 100-bit numbers, n and n + d")
ax.set_xscale("log")
ax.invert_xaxis()
ax.set_xlabel("how far apart the two sizes are (relative)")
ax.set_ylabel("pairs with equal stopping time (%)")
ax.set_title("The closer the sizes, the more unisons")
ax.legend(loc="lower right")

ax = axes[1]
r = J["windows"]["2^27"]
ws = [x["relative_width"] for x in r]
for k, col in ((19, hstyle.CAT[0]), (38, hstyle.CAT[1]), (27, hstyle.CAT[2]), (8, hstyle.CAT[3]), (84, hstyle.CAT[6])):
    ax.plot(ws, [100 * x["share"][str(k)] / (1 - x["share"]["0"]) for x in r], marker="o", ms=4.5, mec="white", mew=0.7, color=col, lw=1.4)
    ax.annotate(f"{k} steps", (ws[-1], 100 * r[-1]["share"][str(k)] / (1 - r[-1]["share"]["0"])), xytext=(6, 0), textcoords="offset points",
                va="center", fontsize=8.5, color=hstyle.INK)
ax.set_xscale("log")
ax.invert_xaxis()
ax.set_xlim(ws[0] * 1.5, ws[-1] / 6)
ax.set_ylim(0, None)
ax.set_xlabel("width of the window (relative)")
ax.set_ylabel("share of the pairs that are not unisons (%)")
ax.set_title("The other teeth keep their proportions")

ax = axes[2]
rec = keep[1e-15]
ke = {int(k): 100 * v for k, v in rec["equal_pairs_first_common_value_by_decade"].items()}
ku = {int(k): 100 * v for k, v in rec["unequal_pairs_first_common_value_by_decade"].items()}
ax.bar([k - 0.2 for k in ku], list(ku.values()), color=hstyle.CAT[1], width=0.4, label="pairs with unequal stopping times")
ax.bar([k + 0.2 for k in ke], list(ke.values()), color=hstyle.CAT[0], width=0.4, label="pairs with equal stopping time")
ax.axvline(15, color=hstyle.INK2, lw=1.0, ls="--")
ax.annotate("1 / separation", (15, 30), xytext=(-5, 0), textcoords="offset points", ha="right", fontsize=8.5, color=hstyle.INK2)
ax.set_yscale("log")
ax.set_ylim(0.01, 300)
ax.set_xticks(range(0, 17, 2))
ax.set_xlabel("first value the two orbits share (power of ten)")
ax.set_ylabel("share of all pairs (%)")
ax.set_title("Unisons are pairs that have merged (100 bits, 10⁻¹⁵ apart)")
ax.legend(loc="upper right", fontsize=8.5)
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m04f_unison_and_window.png")
print(f"done in {time.time() - t0:.0f}s")
