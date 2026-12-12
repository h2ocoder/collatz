"""M4e - The comb of an interval.

For a < b that both reach 1 (sigma = Terras steps, O = odd steps, delta = detuning),

    sigma(a) - sigma(b) - (O(a) - O(b)) * log2(3) = delta(a) - delta(b) - log2(b/a),

and 0 <= delta <= DMAX = delta(993).  Take two numbers a fixed interval apart,
a = q*m and b = p*m.  With k = sigma(q*m) - sigma(p*m) and s = O(q*m) - O(p*m),

    lag := k - s*log2(3) + log2(p/q) = delta(q*m) - delta(p*m),   so  |lag| <= DMAX.

That is the comb of the equal-size case, slid along by the interval.  Read as music:
p/q is s fifths up and k octaves down, plus the lag.  The tooth (k, s) is a stack
of fifths and octaves that approximates the interval, and the lag is the comma by
which it misses.

A. Every m with p*m < 2^28, for fifteen intervals: the differences that occur,
   violations (none are possible, given the bound on delta), the small differences
   allowed and seen, and the tallest teeth with their fifths and lags.
B. What does the map hear?  Control: pair q*m with p*m', where m' is another
   integer of the same size as m (same window of relative width 0.02%, chosen at
   random).  If the comb of the true pair is the comb of the control, the two
   numbers behave as unrelated numbers of those two sizes.  A second control with
   another seed gives the noise floor.  The control is not perfect: its size ratio
   is off by up to the window width, and m' is close enough to m to have merged
   with it sometimes (see m04f).  B2 narrows the window to tell the two apart.
   B3 asks whether what is then left is the low binary digits that m and p*m
   share: the exact correlation of their early odd steps, and the control again
   with m' congruent to m mod 64.
C. Figure.

About seven minutes.
"""
from __future__ import annotations

import math
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import mlib
from mlib import hstyle

TH = mlib.THETA
NB = 28
t0 = time.time()
sig16, odd16 = mlib.load_tables(NB)
N = sig16.size
DMAX = float(sig16[993] - odd16[993] * TH - math.log2(993))
SEED = 20261205
WINDOW = 1.0002                 # the control partner is within 0.02% of m

# (name, p, q, kind): the pair is (q*m, p*m)
INTERVALS = [
    ("fifth 3/2", 3, 2, "fifths"),
    ("fourth 4/3", 4, 3, "fifths"),
    ("whole tone 9/8", 9, 8, "fifths"),
    ("Pythagorean sixth 27/16", 27, 16, "fifths"),
    ("Pythagorean third 81/64", 81, 64, "fifths"),
    ("Pythagorean seventh 243/128", 243, 128, "fifths"),
    ("major third 5/4", 5, 4, "5"),
    ("minor third 6/5", 6, 5, "5"),
    ("major sixth 5/3", 5, 3, "5"),
    ("semitone 16/15", 16, 15, "5"),
    ("syntonic comma 81/80", 81, 80, "5"),
    ("harmonic seventh 7/4", 7, 4, "7"),
    ("septimal third 7/6", 7, 6, "7"),
    ("eleventh harmonic 11/8", 11, 8, "11, 13"),
    ("thirteenth harmonic 13/8", 13, 8, "11, 13"),
]


def fifths_of(k, lam):
    """The one s with |k - s*theta + lam| <= DMAX, or None if there is none."""
    s = round((k + lam) / TH)
    return s if abs(k - s * TH + lam) <= DMAX + 1e-12 else None


def hist(k):
    lo = int(k.min())
    return lo, np.bincount(k - lo)


def as_dict(lo, h):
    return {lo + i: int(c) for i, c in enumerate(h) if c}


def control(m, lo, M, q, p, rng, window=WINDOW, partner=False):
    """sigma(q*m) - sigma(p*m') with m' another member of m's window, uniformly at random."""
    edges = np.unique(np.ceil(lo * window ** np.arange(0, math.ceil(math.log(M / lo) / math.log(window)) + 2)).astype(np.int64))
    edges = edges[edges <= M]
    edges = np.append(edges, M + 1)
    w = np.searchsorted(edges, m, side="right") - 1
    start, size = edges[w], edges[w + 1] - edges[w]
    assert size.min() >= 2
    shift = 1 + (rng.random(m.size) * (size - 1)).astype(np.int64)        # 1 .. size-1: never m itself
    m2 = start + (m - start + shift) % size
    assert (m2 != m).all() and (m2 >= start).all() and (m2 < start + size).all()
    out = sig16[q * m].astype(np.int64) - sig16[p * m2].astype(np.int64)
    if partner:                 # how often the stand-in takes exactly as long as the number it replaces
        return out, float((sig16[p * m2] == sig16[p * m]).mean())
    return out


J = {"NB": NB, "delta_max": DMAX, "window_of_the_control": WINDOW, "intervals": {}}
rows = []
for name, p, q, kind in INTERVALS:
    lam = math.log2(p / q)
    M = (N - 1) // p
    m = np.arange(1, M + 1, dtype=np.int64)
    k = sig16[q * m].astype(np.int64) - sig16[p * m].astype(np.int64)
    s = odd16[q * m].astype(np.int64) - odd16[p * m].astype(np.int64)
    lag = k - s * TH + lam
    assert lag.min() >= -DMAX - 1e-9 and lag.max() <= DMAX + 1e-9          # the algebra, on every pair
    lo, h = hist(k)
    H = as_dict(lo, h)
    violations = [kk for kk in H if fifths_of(kk, lam) is None]
    small_allowed = [kk for kk in range(-9, 10) if fifths_of(kk, lam) is not None]
    small_seen = [kk for kk in range(-9, 10) if kk in H]
    top = sorted(H.items(), key=lambda t: -t[1])[:6]
    teeth = [{"k": kk, "fifths": fifths_of(kk, lam), "lag_cents": 1200 * (kk - fifths_of(kk, lam) * TH + lam), "share": c / M} for kk, c in top]

    # B: the same range of m for the true pair and the control (the top two octaves)
    lo_m = max(M // 4, 2)
    mm = m[lo_m - 1:]
    kt = k[lo_m - 1:]
    kc1 = control(mm, lo_m, M, q, p, np.random.default_rng(SEED))
    kc2 = control(mm, lo_m, M, q, p, np.random.default_rng(SEED + 1))
    a = min(kt.min(), kc1.min(), kc2.min())
    b = max(kt.max(), kc1.max(), kc2.max())
    pt = np.bincount(kt - a, minlength=b - a + 1) / kt.size
    pc1 = np.bincount(kc1 - a, minlength=b - a + 1) / kt.size
    pc2 = np.bincount(kc2 - a, minlength=b - a + 1) / kt.size
    tv = 0.5 * np.abs(pt - pc1).sum()
    floor = 0.5 * np.abs(pc1 - pc2).sum()
    it, ic = int(np.argmax(pt)), int(np.argmax(pc1))
    rec = {
        "p": p, "q": q, "kind": kind, "log2_ratio": lam, "window_for_k_minus_s_log2_3": [-DMAX - lam, DMAX - lam],
        "m_up_to": M, "distinct_differences": len(H), "violations": violations,
        "small_differences_allowed": small_allowed, "small_differences_seen": small_seen,
        "tallest_teeth_all_m": teeth,
        "top_two_octaves": {
            "pairs": int(kt.size),
            "tallest_tooth": {"k": it + a, "fifths": fifths_of(it + a, lam), "share_true": float(pt[it]), "share_control": float(pc1[it]),
                              "share_second_control": float(pc2[it])},
            "tallest_tooth_of_the_control": {"k": ic + a, "share_control": float(pc1[ic]), "share_true": float(pt[ic])},
            "total_variation_true_vs_control": float(tv), "total_variation_control_vs_control": float(floor),
        },
    }
    J["intervals"][name] = rec
    rows.append((name, p, q, kind, lam, a, pt, pc1, rec))
    t = teeth[0]
    print(f"{name:28s} ({q}m, {p}m), m <= {M}: {len(H)} differences, violations {violations}; small allowed {small_allowed}"
          f"{'' if small_allowed == small_seen else ' seen ' + str(small_seen)}", flush=True)
    print(f"      tallest teeth (k, fifths, lag in cents, share): "
          + "; ".join(f"{x['k']}, {x['fifths']}, {x['lag_cents']:+.2f}, {100 * x['share']:.2f}%" for x in teeth[:4]))
    print(f"      top two octaves: tooth {it + a}: true {100 * pt[it]:.2f}%, control {100 * pc1[it]:.2f}%; "
          f"total variation true/control {tv:.4f}, control/control {floor:.4f}   [{time.time() - t0:.0f}s]", flush=True)

# B2: how much of the remaining difference is the control's own blur?  Narrow its window.
J["control_window_scan"] = {}
for name, p, q in (("major third 5/4", 5, 4), ("harmonic seventh 7/4", 7, 4)):
    M = (N - 1) // p
    lo_m = M // 4
    mm = np.arange(lo_m, M + 1, dtype=np.int64)
    kt = sig16[q * mm].astype(np.int64) - sig16[p * mm].astype(np.int64)
    scan = []
    for win in (1.002, 1.0002, 1.00002, 1.000003):
        k1, same = control(mm, lo_m, M, q, p, np.random.default_rng(SEED), win, partner=True)
        k2 = control(mm, lo_m, M, q, p, np.random.default_rng(SEED + 1), win)
        a = min(kt.min(), k1.min(), k2.min())
        b = max(kt.max(), k1.max(), k2.max())
        pt, p1, p2 = (np.bincount(x - a, minlength=b - a + 1) / kt.size for x in (kt, k1, k2))
        it = int(np.argmax(pt))
        scan.append({"window": win, "total_variation_true_vs_control": float(0.5 * np.abs(pt - p1).sum()),
                     "total_variation_control_vs_control": float(0.5 * np.abs(p1 - p2).sum()),
                     "stand_in_takes_as_long_as_the_number_it_replaces": same,
                     "tallest_tooth_true": float(pt[it]), "tallest_tooth_control": float(p1[it])})
    J["control_window_scan"][name] = scan
    print(f"{name}: control window, total variation true/control (control/control), tallest tooth true and control: "
          + "; ".join(f"{x['window']}: {x['total_variation_true_vs_control']:.4f} ({x['total_variation_control_vs_control']:.4f}), "
                      f"{100 * x['tallest_tooth_true']:.2f}% {100 * x['tallest_tooth_control']:.2f}%" for x in scan), flush=True)

# B3: is what is left the low binary digits that m and p*m share?
# (i) Exact: over all residues mod 2^j, the correlation between the number of odd steps among the first j
#     steps of m and of p*m.  The first j parities depend only on the residue mod 2^j.
def early_odd_counts(j):
    x = [r + (1 << (j + 40)) for r in range(1 << j)]          # a representative of each residue, with high bits
    out = np.zeros(1 << j, dtype=np.int64)
    for _ in range(j):
        for i, v in enumerate(x):
            if v & 1:
                out[i] += 1
                x[i] = (3 * v + 1) >> 1
            else:
                x[i] = v >> 1
    return out


J["early_steps_of_m_and_p_times_m"] = {}
for jj in (8, 14):
    O = early_odd_counts(jj)
    r = np.arange(1 << jj)
    J["early_steps_of_m_and_p_times_m"][f"first_{jj}_steps"] = {
        str(pp): float(np.corrcoef(O, O[(pp * r) % (1 << jj)])[0, 1]) for pp in (3, 5, 7, 9, 11, 13, 17)}
print("correlation of the odd-step counts of m and p*m over the first 8 and 14 steps (exact):",
      {k: {pp: round(c, 3) for pp, c in v.items()} for k, v in J["early_steps_of_m_and_p_times_m"].items()}, flush=True)


# (ii) The control again at a width of 0.002%, with m' also congruent to m mod 2^6.
def control_same_low_bits(m, lo, M, q, p, rng, window, mod):
    edges = np.unique(np.ceil(lo * window ** np.arange(0, math.ceil(math.log(M / lo) / math.log(window)) + 2)).astype(np.int64))
    edges = edges[edges <= M]
    edges = np.append(edges, M + 1)
    w = np.searchsorted(edges, m, side="right") - 1
    start, end = edges[w], edges[w + 1]
    first = start + ((m - start) % mod)                        # smallest member of m's class in the window
    cnt = (end - 1 - first) // mod + 1                         # members of the class in the window
    assert cnt.min() >= 2
    shift = 1 + (rng.random(m.size) * (cnt - 1)).astype(np.int64)
    m2 = first + (((m - first) // mod + shift) % cnt) * mod
    assert (m2 != m).all() and (m2 >= start).all() and (m2 < end).all() and ((m2 - m) % mod == 0).all()
    return sig16[q * m].astype(np.int64) - sig16[p * m2].astype(np.int64)


J["control_with_shared_low_bits"] = {}
for name, p, q in (("major third 5/4", 5, 4), ("harmonic seventh 7/4", 7, 4)):
    M = (N - 1) // p
    lo_m = M // 4
    mm = np.arange(lo_m, M + 1, dtype=np.int64)
    kt = sig16[q * mm].astype(np.int64) - sig16[p * mm].astype(np.int64)
    row = {"window": 1.00002}
    for mod in (1, 64):
        k1 = control_same_low_bits(mm, lo_m, M, q, p, np.random.default_rng(SEED + 2), 1.00002, mod)
        k2 = control_same_low_bits(mm, lo_m, M, q, p, np.random.default_rng(SEED + 3), 1.00002, mod)
        a = min(kt.min(), k1.min(), k2.min())
        b = max(kt.max(), k1.max(), k2.max())
        pt, p1, p2 = (np.bincount(x - a, minlength=b - a + 1) / kt.size for x in (kt, k1, k2))
        row[f"stand_in_agrees_mod_{mod}"] = {"total_variation_true_vs_control": float(0.5 * np.abs(pt - p1).sum()),
                                             "total_variation_control_vs_control": float(0.5 * np.abs(p1 - p2).sum())}
    J["control_with_shared_low_bits"][name] = row
    print(f"{name}, window 0.002%: total variation true/control (control/control): any stand-in "
          f"{row['stand_in_agrees_mod_1']['total_variation_true_vs_control']:.4f} ({row['stand_in_agrees_mod_1']['total_variation_control_vs_control']:.4f}); "
          f"stand-in agreeing with m mod 64: {row['stand_in_agrees_mod_64']['total_variation_true_vs_control']:.4f} "
          f"({row['stand_in_agrees_mod_64']['total_variation_control_vs_control']:.4f})", flush=True)

# the octave, for completeness: sigma(2m) = sigma(m) + 1 always
m = np.arange(1, (N - 1) // 2 + 1, dtype=np.int64)
J["octave"] = {"differences_seen": sorted(set(np.unique(sig16[m].astype(np.int64) - sig16[2 * m].astype(np.int64)).tolist()))}

# the three classical commas that the major third's comb is built from
J["commas_cents"] = {
    "schisma_32805_32768": 1200 * math.log2(32805 / 32768),
    "syntonic_81_80": 1200 * math.log2(81 / 80),
    "pythagorean_531441_524288": 1200 * (12 * TH - 19),
    "septimal_schisma_2^25_over_7_3^14": 1200 * (25 - 14 * TH - math.log2(7)),
    "septimal_comma_64_63": 1200 * math.log2(64 / 63),
}
mlib.save_json("m04e_interval_combs", J)

# ---------------------------------------------------------------- figure
hstyle.apply()
fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8), gridspec_kw={"width_ratios": [1.15, 1.0, 1.0]})


def stems(ax, a, pt, color, kmin, kmax, lw=1.6):
    ks = np.arange(a, a + pt.size)
    sel = (ks >= kmin) & (ks <= kmax) & (pt > 0)
    ax.vlines(ks[sel], 0, 100 * pt[sel], color=color, lw=lw)


# left: the major third (4m, 5m)
name, p, q, kind, lam, a, pt, pc, rec = next(r for r in rows if r[0] == "major third 5/4")
ax = axes[0]
stems(ax, a, pt, hstyle.CAT[0], -75, 75)
ks = np.arange(a, a + pt.size)
ax.plot(ks[(ks >= -75) & (ks <= 75) & (pc > 0)], 100 * pc[(ks >= -75) & (ks <= 75) & (pc > 0)], "o", ms=3.2, mfc="none",
        mec=hstyle.INK2, mew=0.8, label="control: 5m′ in place of 5m, m′ another number the size of m")
LAB = {-13: ("schisma\n+2.0 cents", (-13, 0.35), "center"), 6: ("syntonic comma\n−21.5 cents", (9, 0.35), "left"),
       -32: ("+25.4 cents", (-34, 0.2), "center"), 25: ("−45.0 cents", (29, 0.2), "center")}
for kk, (txt, (xx, dy), ha) in LAB.items():
    ax.annotate(txt, (xx, 100 * pt[kk - a] + dy), ha=ha, va="bottom", fontsize=8.5, color=hstyle.INK)
ax.set_xlim(-78, 78)
ax.set_ylim(0, 100 * pt.max() * 1.32)
ax.set_xlabel("steps of 4m minus steps of 5m")
ax.set_ylabel("share of all m (%)")
ax.set_title("A major third apart: the comb, slid onto the schisma")
ax.legend(loc="upper right")

# middle: the fifth (2m, 3m)
name, p, q, kind, lam, a, pt, pc, rec = next(r for r in rows if r[0] == "fifth 3/2")
ax = axes[1]
stems(ax, a, pt, hstyle.CAT[0], -75, 75)
ks = np.arange(a, a + pt.size)
ax.plot(ks[(ks >= -75) & (ks <= 75) & (pc > 0)], 100 * pc[(ks >= -75) & (ks <= 75) & (pc > 0)], "o", ms=3.2, mfc="none",
        mec=hstyle.INK2, mew=0.8, label="control: 3m′ in place of 3m")
ax.annotate(f"+1 step: {100 * pt[1 - a]:.1f}%\n(m and 3m take equally long)", (4, 100 * pt[1 - a]), ha="left", va="top", fontsize=8.5, color=hstyle.INK)
ax.set_xlim(-78, 78)
ax.set_ylim(0, 100 * pt.max() * 1.1)
ax.set_xlabel("steps of 2m minus steps of 3m")
ax.set_ylabel("share of all m (%)")
ax.set_title("A fifth apart: one tooth far above the control")
ax.legend(loc="upper left")

# right: tallest tooth, true against control, for every interval
ax = axes[2]
order = list(range(len(rows)))[::-1]
COL = {"fifths": hstyle.CAT[1], "5": hstyle.CAT[0], "7": hstyle.CAT[2], "11, 13": hstyle.CAT[6]}
seen = set()
for y, i in enumerate(order):
    name, p, q, kind, lam, a, pt, pc, rec = rows[i]
    tt = rec["top_two_octaves"]["tallest_tooth"]
    ax.plot([100 * tt["share_control"], 100 * tt["share_true"]], [y, y], color=hstyle.AXIS, lw=1.4, zorder=1)
    ax.plot(100 * tt["share_control"], y, "o", ms=5.5, mfc=hstyle.SURFACE, mec=hstyle.INK2, mew=1.1, zorder=3,
            label=None if "c" in seen else "control")
    ax.plot(100 * tt["share_true"], y, "o", ms=6.5, color=COL[kind], mec="white", mew=0.7, zorder=4,
            label=None if kind in seen else {"fifths": "stacks of fifths", "5": "intervals with a 5", "7": "with a 7", "11, 13": "with 11 or 13"}[kind])
    seen.update({"c", kind})
ax.set_yticks(range(len(order)))
ax.set_yticklabels([rows[i][0] for i in order], fontsize=8.5)
ax.set_xlabel("share of pairs on the tallest tooth (%)")
ax.set_title("What the map hears: stacks of fifths")
ax.set_xlim(0, 44)
ax.grid(axis="y", visible=False)
ax.legend(loc="center right", fontsize=8.5)
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m04e_interval_combs.png")
print(f"done in {time.time() - t0:.0f}s")
