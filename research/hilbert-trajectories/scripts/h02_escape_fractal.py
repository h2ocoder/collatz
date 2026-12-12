"""H2 - The escape-time fractal of the dropping classes.

In parity coordinates the dropping time is an escape time: a parity word is
'alive' while its coefficient 3^o / 2^j stays above 1, i.e. while the lattice
path (j, o) stays above the line o = j * log_3(2).  The dropping classes are
the escape-time level sets; the never-dropping set K is what is left.  The
only arithmetic input is the slope: nothing here knows about the '+1'.

Computed here
  1. exact survivor counts S(j), j <= 3000 (big-int DP), first-drop counts
     (must reproduce OEIS A100982), Kraft sum
  2. box dimension of K against H(log_3 2), and the j^(-3/2) prefactor
  3. dependence of the prefactor on the rotation phase {j log_3 2}
  4. multiplier sweep q = 3, 5, 7, ...: thin fractal for q < 4, fat set for q > 4
  5. subtree complexity of the survivor tree: number of distinct depth-d
     subtrees, brute force against the lattice-count formula

Outputs: results/h02_*.png, results/h02_escape_fractal.json
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

hstyle.apply()
out = {}


def need_for(q: int, jmax: int) -> list[int]:
    """need[j] = least o with q^o > 2^j (exact)."""
    need = [0] * (jmax + 1)
    o = 0
    for j in range(jmax + 1):
        while q ** o <= 2 ** j:
            o += 1
        need[j] = o
    need[0] = 0
    return need


def survivor_dp(q: int, jmax: int):
    """S[j] = number of parity words of length j whose coefficient q^o/2^i
    stays > 1 for every prefix 1 <= i <= j; D[j] = number dropping exactly at j."""
    need = need_for(q, jmax)
    cur = {0: 1}                      # o -> count at step 0
    S = [1]
    D = [0]
    for j in range(1, jmax + 1):
        nxt = {}
        dropped = 0
        lo = need[j]
        for o, c in cur.items():
            # even step: o unchanged
            if o >= lo:
                nxt[o] = nxt.get(o, 0) + c
            else:
                dropped += c
            # odd step: o + 1 (always >= lo because o >= need[j-1] >= lo - 1)
            nxt[o + 1] = nxt.get(o + 1, 0) + c
        cur = nxt
        S.append(sum(cur.values()))
        D.append(dropped)
    return need, S, D


# ------------------------------------------------------------------ 1. exact DP
JBIG = 20000          # about 2 minutes; 3000 takes half a second
with hlib.Timer(f"survivor DP q=3 to {JBIG}"):
    need3, S3, D3 = survivor_dp(3, JBIG)
N_s = [d for d in D3 if d > 0]
# the even class (s = 0) followed by OEIS A100982 = 1, 1, 2, 3, 7, 12, ... for s >= 1
EVEN_THEN_A100982 = [1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045]
assert N_s[: len(EVEN_THEN_A100982)] == EVEN_THEN_A100982, N_s[:14]
kraft = sum(d / 2.0 ** j for j, d in enumerate(D3) if d and j < 1000)
out["first_drop_counts_match_A100982"] = True
out["kraft_sum_to_j1000"] = kraft
# dropping times j = e_s
drop_steps = [j for j, d in enumerate(D3) if d > 0]
out["drop_steps_first"] = drop_steps[:14]

theta = hlib.LOG3_2
h = -theta * math.log2(theta) - (1 - theta) * math.log2(1 - theta)
out["theta_log3_2"] = theta
out["entropy_H_theta"] = h
out["hilbert_square_dimension"] = 2 * h

log2S = np.array([math.log2(s) for s in S3])
js = np.arange(JBIG + 1)
# box-dimension estimates
d_naive = log2S[1:] / js[1:]
d_corr = (log2S[1:] + 1.5 * np.log2(js[1:])) / js[1:]
# two-point slope at octaves
slope = {}
for j in (125, 250, 500, 1000, 2500, 5000, 10000):
    slope[j] = float((log2S[2 * j] - log2S[j] + 1.5 * (math.log2(2 * j) - math.log2(j))) / j)
# the exponent p in S(j) ~ G 2^(H j) j^(-p): averaged two-point estimate over 5000 <= j <= 10000
pj = np.arange(5000, 10001)
p_est = h * pj - (log2S[2 * pj] - log2S[pj])
out["ballot_exponent_estimate"] = {"mean": float(p_est.mean()), "sd_over_j": float(p_est.std()),
                                   "expected": 1.5, "range_j": [5000, 10000]}
out["dimension_estimates"] = {
    "naive_log2S_over_j": {str(j): float(d_naive[j - 1]) for j in (20, 100, 1000, 5000, 20000)},
    "with_j^-1.5_correction": {str(j): float(d_corr[j - 1]) for j in (20, 100, 1000, 5000, 20000)},
    "two_point_slope_j_to_2j_corrected": {str(k): v for k, v in slope.items()},
    "theory": h,
}

# ---------------------------------------------------- 3. prefactor vs rotation phase
phi = np.array([need3[j] - j * theta for j in range(JBIG + 1)])
G = np.zeros(JBIG + 1)
G[1:] = 2.0 ** (log2S[1:] - h * js[1:] + 1.5 * np.log2(js[1:]))
rho = (1 - theta) / theta          # = log2(3) - 1
# First guess (a ballot factor linear in the margin) predicts
#   g(phi) = rho^phi (phi/(1-rho) + rho/(1-rho)^2);  it does NOT fit: recorded as a failed prediction.
g_pred = rho ** phi * (phi / (1 - rho) + rho / (1 - rho) ** 2)
sel = js >= 300
Cfit = float(np.sum(G[sel] * g_pred[sel]) / np.sum(g_pred[sel] ** 2))
resid = G[sel] / (Cfit * g_pred[sel]) - 1
ranges = [(300, 1000), (1000, 3000), (3000, 10000), (10000, 20001)]
spread = {}
for lo, hi in ranges:
    m = (js >= lo) & (js < hi)
    bins = np.floor(phi[m] * 50).astype(int)
    sp = [(G[m][bins == b].max() - G[m][bins == b].min()) / G[m][bins == b].mean()
          for b in range(50) if (bins == b).sum() > 3]
    spread[f"{lo}-{hi - 1}"] = {"G_min": float(G[m].min()), "G_max": float(G[m].max()),
                                "median_within_phase_bin_rel_spread": float(np.median(sp)),
                                "max_within_phase_bin_rel_spread": float(np.max(sp))}
out["prefactor"] = {
    "definition": "G(j) = S(j) 2^(-H j) j^(3/2)",
    "by_depth_range": spread,
    "linear_ballot_formula_rms_rel_error_j>=300": float(np.sqrt((resid ** 2).mean())),
    "linear_ballot_formula_max_rel_error_j>=300": float(np.abs(resid).max()),
}
Gtyp = float(np.median(G[js >= 10000]))

fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.1))
ax = axes[0]
U = log2S - js
ax.plot(js[1:400], U[1:400], color=hstyle.BLUE)
ax.plot(js[4:400], -(1 - h) * js[4:400] - 1.5 * np.log2(js[4:400]) + math.log2(Gtyp),
        color=hstyle.INK2, lw=1.0)
ax.set_xlabel("bits known, j")
ax.set_ylabel("log2 of the undecided share")
ax.set_title("Undecided share S(j)/2^j (exact)")
ax.text(120, -9, "gray: 10.8 · j^(-3/2) · 2^(-0.05004 j)", color=hstyle.INK2, fontsize=8.5)
ax = axes[1]
ax.plot(js[20:], d_naive[19:], color=hstyle.BLUE, label="log2 S(j) / j")
ax.plot(js[20:], d_corr[19:], color=hstyle.ORANGE, label="with the j^(-3/2) factor removed")
ax.axhline(h, color=hstyle.INK2, lw=1.0)
ax.text(22, h + 0.004, f"H(log_3 2) = {h:.5f}", color=hstyle.INK2, fontsize=8.5)
ax.set_xscale("log")
ax.set_ylim(0.80, 1.0)
ax.set_xlabel("depth j")
ax.set_ylabel("box-dimension estimate")
ax.set_title("Dimension of the never-dropping set")
ax.legend(loc="lower right")
ax = axes[2]
shade = [hstyle.SEQ(0.15), hstyle.SEQ(0.45), hstyle.SEQ(0.72), hstyle.SEQ(1.0)]
for (lo, hi), col in zip(ranges, shade):
    m = (js >= lo) & (js < hi)
    ax.plot(phi[m], G[m], ".", color=col, ms=2.2, label=f"{lo} ≤ j ≤ {hi - 1}")
ax.set_xlabel("rotation phase φ = ⌈j·log_3 2⌉ − j·log_3 2")
ax.set_ylabel("S(j) · 2^(-H j) · j^(3/2)")
ax.set_title("Prefactor against the rotation phase")
ax.legend(loc="lower left", markerscale=4)
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h02_survivors.png")

# ------------------------------------------------------------ 4. multiplier sweep
sweep = {}
JS = 600
for q in (3, 5, 7, 9, 11, 13):
    _, Sq, Dq = survivor_dp(q, JS)
    beta = math.log2(q)
    t = 1 / beta
    if q < 4:
        dim = -t * math.log2(t) - (1 - t) * math.log2(1 - t)
        surv = 0.0
    else:
        dim = 1.0
        surv = Sq[JS] / 2.0 ** JS
    sweep[q] = {"log2_q": beta, "barrier_slope": t, "dimension_of_K": dim,
                "measure_of_K": surv, "undecided_share_at_j=20": Sq[20] / 2.0 ** 20,
                "undecided_share_at_j=100": Sq[100] / 2.0 ** 100}
out["multiplier_sweep"] = sweep

K = 20
M = K // 2
P = np.arange(1 << K, dtype=np.int64)


def escape_image(q):
    need = need_for(q, K)
    alive = np.ones(1 << K, dtype=bool)
    esc = np.zeros(1 << K, dtype=np.int64)
    ones = np.zeros(1 << K, dtype=np.int64)
    for j in range(1, K + 1):
        ones += (P >> (j - 1)) & 1
        drop = alive & (ones < need[j])
        esc[drop] = j
        alive &= ~drop
    esc[alive] = K + 1
    a = hlib.bitrev(P, K).astype(np.int64)
    x, y = hlib.hilbert_d2xy(M, a)
    img = np.zeros((1 << M, 1 << M), dtype=np.int64)
    img[y, x] = esc
    return img, float(alive.mean())


colors = [hstyle.SEQ((i - 1) / (K - 1)) for i in range(1, K + 1)] + [hstyle.ORANGE]
cmap = ListedColormap(colors)
fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.9))
for ax, q in zip(axes, (3, 5, 7)):
    img, frac = escape_image(q)
    ax.imshow(img, cmap=cmap, vmin=0.5, vmax=K + 1.5, origin="lower")
    d = sweep[q]["dimension_of_K"]
    extra = (f"dimension {2 * d:.3f} of 2, area 0" if q < 4
             else f"positive area: {sweep[q]['measure_of_K']:.3f} of the square never drops")
    hstyle.image_axes(ax, f"{q}x+1: {100 * frac:.1f}% alive at 20 steps")
    ax.set_xlabel(extra, color=hstyle.INK2)
handles = [Patch(color=colors[i - 1], label=f"{i}") for i in (1, 5, 10, 15, 20)]
handles.append(Patch(color=hstyle.ORANGE, label="still alive at step 20"))
fig.legend(handles=handles, loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.12),
           title="escape (dropping) step")
fig.suptitle("Escape-time fractal in parity coordinates: only the slope log_q 2 matters",
             x=0.01, ha="left", fontweight="bold", fontsize=12)
fig.tight_layout(rect=(0, 0.02, 1, 0.95))
hstyle.save(fig, hlib.RESULTS / "h02_escape_q357.png")

fig, ax = plt.subplots(figsize=(6.4, 4.0))
bb = np.linspace(1.02, 3.0, 400)
tt = 1 / bb
dd = np.where(bb < 2, -tt * np.log2(tt) - (1 - tt) * np.log2(np.clip(1 - tt, 1e-12, 1)), 1.0)
ax.plot(bb, dd, color=hstyle.BLUE)
for q in (3, 5, 7):
    b = math.log2(q)
    dv = sweep[q]["dimension_of_K"]
    ax.plot([b], [dv], "o", color=hstyle.BLUE, ms=7, mec="white", mew=1.5)
    ax.annotate(f"{q}x+1", (b, dv), xytext=(b + 0.03, dv - 0.07), color=hstyle.INK)
ax.axvline(2.0, color=hstyle.AXIS, lw=0.8)
ax.text(2.02, 0.35, "multiplier 4:\nK gains positive measure", color=hstyle.INK2, fontsize=8.5)
ax.set_xlabel("log2 of the multiplier")
ax.set_ylabel("dimension of the never-dropping set K (of 1)")
ax.set_title("Thin below multiplier 4, fat above")
ax.set_ylim(0, 1.08)
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h02_dimension_vs_multiplier.png")

# ------------------------------------------------- 5. subtree complexity
beta = hlib.LOG2_3


def threshold_count(d, num, den=None):
    """#{(x, y): x >= 0, y >= 1, x + y <= d, y > x (beta - 1)}  with beta exact:
    irrational case: 2^(x+y) > 3^x ; rational beta = num/den handled separately."""
    c = 0
    vals = set()
    for x in range(0, d + 1):
        for y in range(1, d - x + 1):
            if den is None:
                if 2 ** (x + y) > 3 ** x:
                    c += 1
            else:
                v = y * den - x * (num - den)
                if v > 0:
                    vals.add(v)
    # rational slope: a word of length num has threshold exactly 0, which separates the root
    # (altitude 0) from every node of positive altitude  (found by the independent review)
    return c if den is None else len(vals) + (1 if d >= num else 0)


JTREE = 700
needT = need_for(3, JTREE + 16)
need_arr = np.array(needT)


def brute_subtree_types(d):
    """distinct depth-d subtrees over all realised nodes (j, o), j <= JTREE."""
    W = np.arange(1 << d, dtype=np.int64)
    pref = [np.zeros(1 << d, dtype=np.int64)]
    for i in range(1, d + 1):
        pref.append(pref[-1] + ((W >> (i - 1)) & 1))
    seen = set()
    for j in range(0, JTREE + 1):
        for o in range(needT[j], j + 1):
            alive = np.ones(1 << d, dtype=bool)
            for i in range(1, d + 1):
                alive &= (o + pref[i]) >= need_arr[j + i]
            seen.add(alive.tobytes())
    return len(seen)


sub = {}
with hlib.Timer("subtree types brute force"):
    for d in range(1, 11):
        sub[d] = {"brute_force_types": brute_subtree_types(d), "formula_T(d)+1": threshold_count(d, 0) + 1}
        assert sub[d]["brute_force_types"] == sub[d]["formula_T(d)+1"], (d, sub[d])


def brute_rational(d, num, den, J=260):
    """distinct depth-d subtrees of the survivor tree for barrier slope beta = num/den, root included."""
    W = np.arange(1 << d, dtype=np.int64)
    pref = [np.zeros(1 << d, dtype=np.int64)]
    for i in range(1, d + 1):
        pref.append(pref[-1] + ((W >> (i - 1)) & 1))
    seen = set()
    for j in range(0, J + 1):
        for o in range(0, j + 1):
            if j > 0 and o * num - j * den <= 0:
                continue                      # node not alive (altitude o*beta - j must be > 0)
            alive = np.ones(1 << d, dtype=bool)
            for i in range(1, d + 1):
                alive &= (o + pref[i]) * num - (j + i) * den > 0
            seen.add(alive.tobytes())
    return len(seen)


rat_check = {}
for name, (num, den) in {"3/2": (3, 2), "8/5": (8, 5), "19/12": (19, 12)}.items():
    rat_check[name] = {}
    for d in (4, 8, 10):
        bf = brute_rational(d, num, den)
        fm = threshold_count(d, num, den) + 1
        assert bf == fm, (name, d, bf, fm)
        rat_check[name][d] = bf
form = {d: threshold_count(d, 0) + 1 for d in (1, 2, 4, 8, 16, 32, 64, 128)}
rat = {
    "3/2": {d: threshold_count(d, 3, 2) + 1 for d in (8, 16, 32, 64, 128)},
    "8/5": {d: threshold_count(d, 8, 5) + 1 for d in (8, 16, 32, 64, 128)},
    "19/12": {d: threshold_count(d, 19, 12) + 1 for d in (8, 16, 32, 64, 128)},
}
out["subtree_complexity"] = {
    "brute_vs_formula_d<=10": sub,
    "irrational_log2_3": form,
    "ratio_to_d^2_at_128": form[128] / 128 ** 2,
    "predicted_limit_1/(2 log2 3)": 1 / (2 * beta),
    "rational_slopes": rat,
    "rational_brute_force_equals_formula": rat_check,
}

hlib.save_json("h02_escape_fractal", out)
print("N(s):", N_s[:14])
print("kraft:", kraft)
print("dimension:", out["dimension_estimates"])
print("prefactor:", out["prefactor"])
print("sweep:", {q: (round(v["dimension_of_K"], 5), round(v["measure_of_K"], 5)) for q, v in sweep.items()})
print("subtree:", {d: v["brute_force_types"] for d, v in sub.items()}, form, out["subtree_complexity"]["ratio_to_d^2_at_128"])
print("rational:", rat)
