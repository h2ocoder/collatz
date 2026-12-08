"""M3 - The consonance profile: which ratios does the total stopping time hear?

Field.  D(n) = (odd Terras steps) - (even Terras steps) on the way from n to 1.
sigma(n) - mu*log2(n) = (mu-1)*D(n) up to the accumulated +1 detuning, so D is
the residual of the total stopping time about its trend.  D(2n) = D(n) - 1
exactly, so the octave is a perfect consonance and everything below is stated
for odd parts.

Measured here
  A. C(p/q) = Pearson correlation of D(p*m) and D(q*m) over odd m in one octave,
     for every pair of coprime odd p, q <= PMAX.  Prediction: non-zero only when
     p/q is a power of 3 (the 3-limit / Pythagorean lattice).
  B. Decay along the axis of fifths, C(3^b), and P(sigma equal).
  C. The shape of the peak: corr(D(m), D(3m + delta)).  delta = 1 is the map's
     own twelfth, because 3m+1 -> T(m).
  D. Dependence on size: sieve (8..26 bits) and big-integer samples (to 512 bits).
  E. Chords: quartal m*{1,3,9} against the major triad m*{4,5,6} ~ {1,5,3}.
  F. Controls: random pairs; the map 3x-1 (sign).  The multiplier control is
     m04b_multiplier_control.py (the comb of 5x+1 is built on its own comma).
  G. What the pairs (m, 3m) do when they do not merge: the difference of their
     total stopping times is a comma number (see m04), and D is anti-correlated.
"""
from __future__ import annotations

import math
import random
import sys
import time

import numpy as np
from numba import njit  # noqa: F401

import mlib
from mlib import THETA, pearson

hstyle = mlib.hstyle
import matplotlib.pyplot as plt  # noqa: E402



def jack(a, b, nblock=64):
    """Pearson correlation with a block-jackknife standard error (contiguous blocks,
    because neighbouring integers are strongly dependent)."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    full = pearson(a, b)
    n = a.size
    edges = np.linspace(0, n, nblock + 1).astype(int)
    vals = []
    for i in range(nblock):
        keep = np.ones(n, dtype=bool)
        keep[edges[i]:edges[i + 1]] = False
        vals.append(pearson(a[keep], b[keep]))
    vals = np.array(vals)
    se = math.sqrt((nblock - 1) / nblock * ((vals - vals.mean()) ** 2).sum())
    return full, se


NB = 28
PMAX = 45
WIN = 18            # m in [2^WIN, 2^(WIN+1)), odd
t0 = time.time()
sig, odd = mlib.load_tables(NB)
D = 2 * odd.astype(np.int32) - sig
N = 1 << NB
print(f"tables to 2^{NB} ready ({time.time()-t0:.1f}s)", flush=True)
J = {"NB": NB, "window_bits": WIN, "PMAX": PMAX}
rng = np.random.default_rng(20261205)

# identity check: sigma - mu log2 n = (mu-1) D + mu*delta, 0 <= delta <= 0.3256 ; D(2n) = D(n) - 1
chk = np.arange(3, 200001, 2)
resid = sig[chk] - mlib.MU * np.log2(chk) - (mlib.MU - 1) * D[chk]
J["identity_resid_max_abs"] = float(np.abs(resid).max())
J["octave_exact"] = bool(np.all(D[2 * chk] == D[chk] - 1))
print("identity residual (detuning term), max |.| =", J["identity_resid_max_abs"],
      " octave exact:", J["octave_exact"])

m = np.arange((1 << WIN) + 1, 1 << (WIN + 1), 2, dtype=np.int64)
J["n_samples"] = int(m.size)
J["var_D_window"] = float(D[m].var())
J["mean_sigma_window"] = float(sig[m].mean())

# ---------------------------------------------------------------- A profile
prof = []
for p in range(1, PMAX + 1, 2):
    for q in range(1, p, 2):
        if math.gcd(p, q) != 1:
            continue
        if p * int(m[-1]) >= N:
            continue
        c, se = jack(D[p * m], D[q * m], 32)
        # 3-limit iff p/q is a power of three
        pp, b = p, 0
        while pp % 3 == 0:
            pp //= 3
            b += 1
        three = (pp == 1 and q == 1)
        cents = (1200 * math.log2(p / q)) % 1200
        prof.append({"p": p, "q": q, "corr": c, "se": se, "cents": cents, "three_limit": three, "fifths": b if three else None})
J["profile"] = prof
tl = sorted([r for r in prof if r["three_limit"]], key=lambda r: r["p"])
oth = [r["corr"] for r in prof if not r["three_limit"]]
J["others_mean"] = float(np.mean(oth))
J["others_sd"] = float(np.std(oth))
J["others_max"] = float(np.max(oth))
J["others_min"] = float(np.min(oth))
J["others_n"] = len(oth)
J["others_mean_se"] = float(np.mean([r["se"] for r in prof if not r["three_limit"]]))
J["others_beyond_3se"] = int(sum(1 for r in prof if not r["three_limit"] and abs(r["corr"]) > 3 * r["se"]))
m2 = rng.permutation(m)
J["random_pairs"] = pearson(D[m], D[m2])
print("3-limit:", [(r["p"], round(r["corr"], 4), "+-", round(r["se"], 4)) for r in tl])
print("others: mean jackknife se", round(J["others_mean_se"], 4), " beyond 3 se:", J["others_beyond_3se"], "of", len(oth))
print(f"other {len(oth)} ratios: mean {J['others_mean']:.4f} sd {J['others_sd']:.4f} "
      f"min {J['others_min']:.4f} max {J['others_max']:.4f};  random pairs {J['random_pairs']:.4f}")
worst = sorted([r for r in prof if not r["three_limit"]], key=lambda r: -abs(r["corr"]))[:6]
print("largest non-3-limit:", [(r["p"], r["q"], round(r["corr"], 4)) for r in worst])
J["others_top"] = worst

# ---------------------------------------------------------------- B fifths axis
axis = []
for b in range(0, 7):
    p = 3 ** b
    if p * int(m[-1]) >= N:
        break
    c, se_c = jack(D[p * m], D[m])
    eq = float(np.mean(sig[p * m] == sig[m]))
    share = float(np.mean((D[p * m] - D[p * m].mean()) * (D[m] - D[m].mean())) / J["mean_sigma_window"])
    axis.append({"b": b, "ratio": p, "corr": c, "se": se_c, "p_equal_sigma": eq, "cov_over_mean_sigma": share})
    print(f"3^{b}: corr {c:.4f} +- {se_c:.4f}  P(sigma equal) {eq:.4f}")
J["fifths_axis"] = axis

# ---------------------------------------------------------------- C peak shape
deltas = list(range(-48, 49))
shape = [{"delta": d, "corr": pearson(D[m], D[3 * m + d])} for d in deltas]
J["peak_shape"] = shape
wide = []
for e in range(0, 21):
    for d in (2 ** e, 2 ** e + 1, -(2 ** e)):
        wide.append({"delta": d, "corr": pearson(D[m], D[3 * m + d])})
J["peak_shape_wide"] = wide
print("peak: delta=0", round(shape[48]["corr"], 4), " delta=1", round(shape[49]["corr"], 4),
      " delta=2", round(shape[50]["corr"], 4), " delta=-1", round(shape[47]["corr"], 4))

# ---------------------------------------------------------------- D size dependence
size = []
for L in range(8, NB - 1):
    mm = np.arange((1 << L) + 1, 1 << (L + 1), 2, dtype=np.int64)
    if 3 * int(mm[-1]) >= N:
        break
    if mm.size > 400000:
        mm = mm[rng.choice(mm.size, 400000, replace=False)]
    r = {"bits": L, "corr3": pearson(D[3 * mm], D[mm]), "p_equal3": float(np.mean(sig[3 * mm] == sig[mm])),
         "corr9": pearson(D[9 * mm], D[mm]) if 9 * int(mm.max()) < N else None,
         "corr5": pearson(D[5 * mm], D[mm]) if 5 * int(mm.max()) < N else None,
         "random": pearson(D[mm], D[rng.permutation(mm)]), "mean_sigma": float(sig[mm].mean())}
    size.append(r)
J["size_sieve"] = size
print("size (sieve):", [(r["bits"], round(r["corr3"], 3), round(r["p_equal3"], 3)) for r in size[::3]])


def shared_tail(a: int, b: int):
    """(sigma_a, sigma_b, D_a, D_b, shared tail length) for Python integers."""
    pos = {}
    x, j, d = a, 0, 0
    da = []
    while x != 1:
        pos[x] = j
        d += 1 if x & 1 else -1
        da.append(d)
        x = (3 * x + 1) // 2 if x & 1 else x // 2
        j += 1
    sa, Da = j, d
    x, j, d = b, 0, 0
    hit = None
    while x != 1:
        if hit is None and x in pos:
            hit = pos[x]
        d += 1 if x & 1 else -1
        x = (3 * x + 1) // 2 if x & 1 else x // 2
        j += 1
    sb, Db = j, d
    return sa, sb, Da, Db, (sa - hit if hit is not None else 0)


random.seed(7)
big = []
for L, ns in ((24, 6000), (32, 6000), (48, 6000), (64, 6000), (96, 5000), (128, 4000), (192, 3000),
              (256, 2500), (384, 1500), (512, 1200)):
    rows3, rows5 = [], []
    for _ in range(ns):
        mm = random.getrandbits(L - 1) | (1 << (L - 1)) | 1
        rows3.append(shared_tail(mm, 3 * mm))
        rows5.append(shared_tail(mm, 5 * mm))
    a3 = np.array(rows3, dtype=np.float64)
    a5 = np.array(rows5, dtype=np.float64)
    r = {"bits": L, "n": ns,
         "corr3": pearson(a3[:, 2], a3[:, 3]), "p_equal3": float(np.mean(a3[:, 0] == a3[:, 1])),
         "shared3_over_sigma": float(a3[:, 4].mean() / a3[:, 0].mean()),
         "corr5": pearson(a5[:, 2], a5[:, 3]), "shared5_over_sigma": float(a5[:, 4].mean() / a5[:, 0].mean()),
         "mean_sigma": float(a3[:, 0].mean())}
    big.append(r)
    print(f"{L:4d} bits: corr3 {r['corr3']:.3f}  P(eq) {r['p_equal3']:.3f}  shared/sigma {r['shared3_over_sigma']:.3f}"
          f"   corr5 {r['corr5']:.3f} shared5/sigma {r['shared5_over_sigma']:.4f}", flush=True)
J["size_bigint"] = big

# ---------------------------------------------------------------- E chords
def chord(mults):
    """mean pairwise correlation and P(all sigma equal after removing octaves)."""
    cols = [D[k * m] for k in mults]
    pairs = [pearson(cols[i], cols[j]) for i in range(len(cols)) for j in range(i)]
    sg = [sig[k * m] for k in mults]
    alleq = float(np.mean(np.all(np.stack(sg) == sg[0], axis=0)))
    return {"odd_parts": list(mults), "mean_pair_corr": float(np.mean(pairs)), "p_all_equal": alleq}


J["chords"] = {
    "stacked fifths 4:6:9 (odd parts 1,3,9)": chord((1, 3, 9)),
    "sus4 6:8:9 (odd parts 3,1,9)": chord((3, 1, 9)),
    "major triad 4:5:6 (odd parts 1,5,3)": chord((1, 5, 3)),
    "minor triad 10:12:15 (odd parts 5,3,15)": chord((5, 3, 15)),
    "dominant seventh 4:5:6:7 (odd parts 1,5,3,7)": chord((1, 5, 3, 7)),
    "Pythagorean triad 64:81:96 (odd parts 1,81,3)": chord((1, 81, 3)),
}
for k, v in J["chords"].items():
    print(f"{k}: mean pair corr {v['mean_pair_corr']:.4f}, P(all equal) {v['p_all_equal']:.4f}")


# ---------------------------------------------------------------- F controls
t1 = time.time()
sgm, odm, _ = mlib.minus_tables(1 << 25)
Dm = 2 * odm.astype(np.int32) - sgm
mw = np.arange((1 << 17) + 1, 1 << 18, 2, dtype=np.int64)
J["minus"] = {"corr3": pearson(Dm[3 * mw], Dm[mw]), "corr9": pearson(Dm[9 * mw], Dm[mw]),
              "corr27": pearson(Dm[27 * mw], Dm[mw]), "corr5": pearson(Dm[5 * mw], Dm[mw]),
              "corr7": pearson(Dm[7 * mw], Dm[mw]), "window_bits": 17,
              "plus_same_window": {"corr3": pearson(D[3 * mw], D[mw]), "corr9": pearson(D[9 * mw], D[mw]),
                                   "corr27": pearson(D[27 * mw], D[mw]), "corr5": pearson(D[5 * mw], D[mw])}}
print("3x-1:", {k: round(v, 4) for k, v in J["minus"].items() if isinstance(v, float)},
      " 3x+1 same window:", {k: round(v, 4) for k, v in J["minus"]["plus_same_window"].items()},
      f"({time.time()-t1:.1f}s)")


# ---------------------------------------------------------------- B' the axis of fifths with independent samples
random.seed(11)
NS = 16000
LB = 64
cols = {c: [] for c in (1, 3, 9, 27, 81, 243, 729, 2187, 5, 7, 15, 25)}
sgs = {c: [] for c in cols}
for _ in range(NS):
    mm = random.getrandbits(LB - 1) | (1 << (LB - 1)) | 1
    for c in cols:
        x, d, j = c * mm, 0, 0
        while x != 1:
            d += 1 if x & 1 else -1
            x = (3 * x + 1) // 2 if x & 1 else x // 2
            j += 1
        cols[c].append(d)
        sgs[c].append(j)
iid = []
for c in cols:
    if c == 1:
        continue
    r = pearson(cols[c], cols[1])
    iid.append({"ratio": c, "corr": r, "se": (1 - r * r) / math.sqrt(NS),
                "p_equal_sigma": float(np.mean(np.array(sgs[c]) == np.array(sgs[1])))})
J["axis_64bit_iid"] = {"bits": LB, "n": NS, "rows": iid}
print(f"{LB}-bit independent samples (n={NS}):", [(r["ratio"], round(r["corr"], 3), round(r["p_equal_sigma"], 3)) for r in iid])

# ---------------------------------------------------------------- G pairs that do not merge
eq = sig[3 * m] == sig[m]
a_, b_ = D[m].astype(np.float64), D[3 * m].astype(np.float64)
dsg = sig[3 * m].astype(np.int64) - sig[m]
vals, cnt = np.unique(dsg, return_counts=True)
order = np.argsort(-cnt)[:14]
comma_k = set()
for s_ in range(0, 120):
    k_ = round(s_ * THETA)
    if abs(k_ - s_ * THETA) < 0.32556:
        comma_k.add(k_)
        comma_k.add(-k_)
J["unmerged"] = {"p_merged": float(eq.mean()), "D_shift_when_merged": sorted(set((b_ - a_)[eq].astype(int).tolist())),
                 "corr_unmerged": pearson(a_[~eq], b_[~eq]),
                 "top_sigma_differences": [(int(vals[i]), float(cnt[i] / dsg.size)) for i in order],
                 "mass_on_comma_numbers": float(np.isin(dsg, list(comma_k)).mean())}
print("pairs (m, 3m): merged", round(float(eq.mean()), 4), " D shift when merged:", J["unmerged"]["D_shift_when_merged"],
      " corr among unmerged:", round(J["unmerged"]["corr_unmerged"], 4))
print("   commonest sigma(3m) - sigma(m):", [(v, round(p_, 4)) for v, p_ in J["unmerged"]["top_sigma_differences"]],
      " mass on comma numbers:", round(J["unmerged"]["mass_on_comma_numbers"], 5))

mlib.save_json("m03_consonance", J)

# ---------------------------------------------------------------- figure
hstyle.apply()
fig, axs = plt.subplots(2, 2, figsize=(12.4, 8.6))
ax = axs[0, 0]
names = {1: "fifth / fourth", 2: "whole tone / minor 7th", 3: "major 6th / minor 3rd"}
ox = [r["cents"] for r in prof if not r["three_limit"]] + [1200 - r["cents"] for r in prof if not r["three_limit"]]
oy = [r["corr"] for r in prof if not r["three_limit"]] * 2
ax.scatter(ox, oy, s=7, color=hstyle.INK2, alpha=0.45, linewidths=0, label=f"{len(oth)} other odd ratios (5, 7, 5/3, 9/5, ...)")
for r in tl:
    for cx in (r["cents"], 1200 - r["cents"]):
        ax.vlines(cx, 0, r["corr"], color=hstyle.BLUE, lw=1.6)
        ax.plot([cx], [r["corr"]], "o", color=hstyle.BLUE, ms=5)
ax.vlines([0, 1200], 0, 1.0, color=hstyle.BLUE, lw=1.6)
ax.plot([0, 1200], [1, 1], "o", color=hstyle.BLUE, ms=5, label="3-limit ratios (octaves and fifths only)")
lab = {1: ("fifth", "fourth"), 2: ("tone", "minor 7th"), 3: ("major 6th", "minor 3rd")}
for r in tl:
    b = r["fifths"]
    if b in lab:
        up, dn = lab[b]
        c1 = r["cents"]
        ax.annotate(up, (c1, r["corr"]), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=8, color=hstyle.INK)
        ax.annotate(dn, (1200 - c1, r["corr"]), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=8, color=hstyle.INK)
ax.annotate("octave = 1 (exact)", (1200, 1.0), textcoords="offset points", xytext=(-6, -3), ha="right", va="top", fontsize=8)
ax.set_ylim(-0.03, 0.4)
ax.set_xlim(-20, 1220)
ax.set_xticks(range(0, 1201, 200))
ax.set_xlabel("interval between p·m and q·m, folded into one octave (cents)")
ax.set_ylabel("correlation of D")
ax.set_title("Consonance profile of the total stopping time")
ax.legend(loc="upper center", fontsize=8)

ax = axs[0, 1]
bs = [a["b"] for a in axis]
pw = [r for r in iid if r["ratio"] in (3, 9, 27, 81, 243, 729, 2187)]
bx = [round(math.log(r["ratio"], 3)) for r in pw]
ax.errorbar(bx, [r["corr"] for r in pw], yerr=[2 * r["se"] for r in pw], fmt="o-", color=hstyle.BLUE, capsize=2,
            label="correlation of D(m), D(3^b m), 64-bit m")
ax.plot(bx, [r["p_equal_sigma"] for r in pw], "s-", color=hstyle.ORANGE, label="P(same total stopping time)")
ax.set_yscale("log")
ctl = [r for r in iid if r["ratio"] in (5, 7, 15, 25)]
ax.axhline(0.0079, color=hstyle.INK2, lw=0.8, ls="--")
ax.annotate("2 standard errors", (bx[-1], 0.0079), textcoords="offset points", xytext=(0, 4), ha="right", fontsize=8, color=hstyle.INK2)
ax.set_xlabel("b = number of pure fifths (twelfths) between the two numbers")
ax.set_title("Consonance fades slowly along the chain of fifths")
ax.legend(fontsize=8)

ax = axs[1, 0]
dd = [s["delta"] for s in shape]
cc = [s["corr"] for s in shape]
ax.vlines(dd, 0, cc, color=hstyle.BLUE, lw=1.1)
ax.plot(dd, cc, "o", color=hstyle.BLUE, ms=2.6)
ax.annotate("3m + 1: the map's own twelfth", (1, cc[49]), textcoords="offset points", xytext=(10, -2), fontsize=8, va="top")
ax.annotate("3m: the pure twelfth", (0, cc[48]), textcoords="offset points", xytext=(-8, 8), fontsize=8, ha="right")
ax.set_xlabel("delta")
ax.set_ylabel("correlation of D(m) and D(3m + delta)")
ax.set_title("The peak is one integer wide")

ax = axs[1, 1]
ax.plot([r["bits"] for r in size], [r["corr3"] for r in size], "-", color=hstyle.BLUE, label="fifth: corr D(m), D(3m)  (every odd m)")
ax.plot([r["bits"] for r in big], [r["corr3"] for r in big], "o", color=hstyle.BLUE, ms=4, label="same, random samples")
ax.plot([r["bits"] for r in big], [r["p_equal3"] for r in big], "s", color=hstyle.ORANGE, ms=4, label="P(sigma(3m) = sigma(m)), samples")
ax.plot([r["bits"] for r in size], [r["p_equal3"] for r in size], "-", color=hstyle.ORANGE)
ax.plot([r["bits"] for r in big], [r["corr5"] for r in big], "^", color=hstyle.INK2, ms=4, label="major third: corr D(m), D(5m)")
ax.set_xscale("log", base=2)
ax.set_xlabel("size of m (bits)")
ax.set_title("The fifth becomes more consonant with size; the third does not")
ax.legend(fontsize=8, loc="upper left")
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m03_consonance.png")
print(f"done in {time.time()-t0:.0f}s")
