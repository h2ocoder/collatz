"""H7 - The Halton square: space filling in the other prime.

The integers sit in Z_2 x Z_3 diagonally.  Drawn with the radical-inverse
(Monna) map on each axis, n -> (reverse bits of n, reverse trits of n), they
are exactly the Halton low-discrepancy points: the first 2^a 3^b integers put
one point in every 2^-a x 3^-b cell (Chinese remainder theorem).

On this square one Terras step acts as a baker-type map:
  even n : stretch x2 across (read one bit), permute rows rigidly (y -> y/2 in Z_3)
  odd  n : stretch x2 across, squeeze x1/3 into the row block y = 2 mod 3
so the horizontal (2-adic) direction expands, the vertical (3-adic) direction
contracts, and the vertical marginal converges to the stationary law pi of the
chain  y -> y/2  or  (3y+1)/2  (each with probability 1/2) on Z_3.
That law is the Syracuse law of Tao (2022).  Its entropy was computed to
level 13 in the repo's SCRUM-65 notes (Information Radius, section 8).

Computed here
  1. pi mod q^m for q = 3 (m <= 17), q = 5 (m <= 11), q = 7 (m <= 9), exactly
     (fixed point of a contraction; no sampling)
  2. Shannon / collision / Renyi-3 entropies per level, L2 norm growth,
     the heaviest point and its local dimension
  3. check against real orbits
  4. pictures: the Halton square under T; pi on a Peano curve

Outputs: results/h07_*.png, results/h07_halton_square.json
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from numba import njit, prange

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402

hstyle.apply()
out = {}


@njit(cache=True, parallel=True)
def lift_level(prev, q, m, iters):
    """Stationary law of  y -> y/2 | (q y + 1)/2  on Z/q^m from the law on Z/q^(m-1).

    pi = 1/2 pi o (x2)  +  1/2 rho,   rho(z) = prev[(2z - 1)/q]  if q | 2z - 1.
    (Mass arrives at z from y = 2z by the halving and from the q lifts of
    (2z-1)/q by the odd step.)  The map is a contraction with factor 1/2.
    """
    M = q ** m
    Mp = M // q
    rho = np.zeros(M)
    for z in prange(M):
        t = 2 * z - 1
        if t % q == 0:
            rho[z] = prev[(t // q) % Mp]
    cur = rho.copy()
    nxt = np.empty(M)
    for _ in range(iters):
        for z in prange(M):
            nxt[z] = 0.5 * cur[(2 * z) % M] + 0.5 * rho[z]
        cur, nxt = nxt, cur
    return cur


def stats(pi, q, m):
    M = q ** m
    p = pi[pi > 0]
    H1 = float(-(p * np.log2(p)).sum())
    H2 = float(-math.log2((p * p).sum()))
    H3 = float(-0.5 * math.log2((p ** 3).sum()))
    Hhalf = float(2 * math.log2(np.sqrt(p).sum()))
    imax = int(pi.argmax())
    return {
        "H1_bits": H1, "H2_bits": H2, "H3_bits": H3, "H_half_bits": Hhalf,
        "capacity_deficit_bits": m * math.log2(q) - H1,
        "L2_norm_sq_density": float(M * (p * p).sum()),
        "max_density": float(pi.max() * M),
        "argmax_minus_M": imax - M,
        "support_share": float((pi > 0).mean()),
        "min_positive_density": float(p.min() * M),
        "mass_at_heavy_point": float(pi[(-pow(q - 2, -1, M)) % M]),
    }


levels = {3: 17, 5: 11, 7: 9}
table = {}
keep = {}
for q, mmax in levels.items():
    prev = np.ones(1)
    table[q] = {}
    with hlib.Timer(f"stationary law mod {q}^m, m <= {mmax}"):
        for m in range(1, mmax + 1):
            pi = lift_level(prev, q, m, 70)
            pi /= pi.sum()
            table[q][m] = stats(pi, q, m)
            if (q == 3 and m in (4, 8, 12)) or m == 1:
                keep[(q, m)] = pi.copy()
            prev = pi
    del prev

# level-1 law for 3x+1 must be (0, 1/3, 2/3)
assert np.allclose(keep[(3, 1)], [0, 1 / 3, 2 / 3])

summary = {}
for q, mmax in levels.items():
    t = table[q]
    lq = math.log2(q)
    d1 = [(t[m]["H1_bits"] - t[m - 1]["H1_bits"]) / lq for m in range(2, mmax + 1)]
    d2 = [(t[m]["H2_bits"] - t[m - 1]["H2_bits"]) / lq for m in range(2, mmax + 1)]
    d3 = [(t[m]["H3_bits"] - t[m - 1]["H3_bits"]) / lq for m in range(2, mmax + 1)]
    loc = [-(math.log(t[m]["mass_at_heavy_point"]) - math.log(t[m - 1]["mass_at_heavy_point"])) / math.log(q)
           for m in range(2, mmax + 1)]
    summary[q] = {
        "local_slope_D1_last3": d1[-3:], "local_slope_D2_last3": d2[-3:], "local_slope_D3_last3": d3[-3:],
        "predicted_D1_min(1,2/log2q)": min(1.0, 2 / lq),
        "predicted_D2_min(1,log2(3)/log2q)": min(1.0, math.log2(3) / lq),
        "predicted_D3_min(1,log2(7)/(2 log2q))": min(1.0, math.log2(7) / (2 * lq)),
        "local_dimension_at_heavy_point_-1/(q-2)_last3": loc[-3:],
        "predicted_local_dimension_at_heavy_point": 1 / lq,
        "L2_norm_sq_by_level": [t[m]["L2_norm_sq_density"] for m in range(1, mmax + 1)],
        "capacity_deficit_by_level": [t[m]["capacity_deficit_bits"] for m in range(1, mmax + 1)],
        "max_density_by_level": [t[m]["max_density"] for m in range(1, mmax + 1)],
        "argmax_minus_M_by_level": [t[m]["argmax_minus_M"] for m in range(1, mmax + 1)],
    }
out["by_multiplier"] = summary
# linear growth of the L2 norm for q = 3
L2 = np.array(summary[3]["L2_norm_sq_by_level"])
mm = np.arange(1, levels[3] + 1)
b, a = np.polyfit(mm[7:], L2[7:], 1)
out["q3_L2_fit_levels_8_17"] = {"slope_per_level": float(b), "intercept": float(a),
                                "heuristic_slope_(3/2)*(4/9)": 1.5 * 4 / 9,
                                "increments": np.diff(L2).tolist()}

# ------------------------------------------------- 3. real orbits against pi
@njit(cache=True, parallel=True)
def iterate_mod(ns, steps, M):
    k = ns.shape[0]
    res = np.zeros(k, dtype=np.int64)
    for a_ in prange(k):
        x = ns[a_]
        for _ in range(steps):
            x = (3 * x + 1) >> 1 if x & 1 else x >> 1
        res[a_] = x % M
    return res


rng = np.random.default_rng(5)
ns = rng.integers(1 << 44, 1 << 45, size=4_000_000, dtype=np.int64)
M4 = 3 ** 4
obs = np.bincount(iterate_mod(ns, 40, M4), minlength=M4).astype(float)
exp = keep[(3, 4)] * ns.size
ok = exp > 0
chi2 = float(((obs[ok] - exp[ok]) ** 2 / exp[ok]).sum())
out["orbit_check_mod81"] = {"samples": int(ns.size), "steps": 40, "chi2": chi2, "dof": int(ok.sum() - 1),
                            "mass_on_multiples_of_3_observed": float(obs[~ok].sum() / ns.size)}

# ------------------------------------------------- 4. figures
# (a) Halton square under T
A, B = 6, 4                      # 2^6 x 3^4 = 5184 integers: one per cell
n = np.arange(2 ** A * 3 ** B, dtype=np.int64)


def halton(v):
    return hlib.monna(v % (1 << 16), 16, 2), hlib.monna(v % (3 ** 10), 10, 3)


fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.6))
x0, y0 = halton(n)
even = n % 2 == 0
ax = axes[0]
ax.plot(x0[even], y0[even], ".", color=hstyle.BLUE, ms=2.2)
ax.plot(x0[~even], y0[~even], ".", color=hstyle.ORANGE, ms=2.2)
ax.set_title("The first 5184 integers: one per cell")
big = rng.integers(1 << 40, 1 << 41, size=5184, dtype=np.int64)
xb, yb = halton(big)
evb = big % 2 == 0
Tb = np.where(evb, big // 2, (3 * big + 1) // 2)
x1, y1 = halton(Tb)
ax = axes[1]
ax.plot(x1[evb], y1[evb], ".", color=hstyle.BLUE, ms=2.2)
ax.plot(x1[~evb], y1[~evb], ".", color=hstyle.ORANGE, ms=2.2)
ax.set_title("After one step: odd half squeezed into a third")
cur = big.copy()
for _ in range(12):
    cur = np.where(cur % 2 == 0, cur // 2, (3 * cur + 1) // 2)
x12, y12 = halton(cur)
ax = axes[2]
ax.plot(x12, y12, ".", color=hstyle.INK2, ms=2.2)
ax.set_title("After 12 steps: rows follow the 3-adic law")
for ax in axes:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("2-adic coordinate (bits reversed)")
    ax.grid(False)
axes[0].set_ylabel("3-adic coordinate (trits reversed)")
from matplotlib.lines import Line2D  # noqa: E402

fig.legend(handles=[Line2D([], [], marker="o", ls="", color=hstyle.BLUE, label="started even"),
                    Line2D([], [], marker="o", ls="", color=hstyle.ORANGE, label="started odd")],
           loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.04))
fig.suptitle("Collatz on the Halton square: stretch along the 2-adic axis, squeeze along the 3-adic axis",
             x=0.01, ha="left", fontweight="bold", fontsize=12)
fig.tight_layout(rect=(0, 0.02, 1, 0.95))
hstyle.save(fig, hlib.RESULTS / "h07_halton_baker.png")

# (b) pi on a Peano curve, level 12 (729 x 729)
m = 12
pi = keep[(3, m)]
M = 3 ** m
idx = hlib.digitrev(np.arange(M), m, 3)          # trit-reversed address
px, py = hlib.peano_d2xy(m // 2, idx)
img = np.full((3 ** (m // 2), 3 ** (m // 2)), np.nan)
dens = pi * M
img[py, px] = np.where(dens > 0, np.log10(np.maximum(dens, 1e-12)), np.nan)
fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.2), gridspec_kw={"width_ratios": [1.05, 1]})
ax = axes[0]
im = ax.imshow(img, cmap=hstyle.SEQ, origin="lower", vmin=-0.6, vmax=1.6)
hstyle.image_axes(ax, "The 3-adic law on a Peano curve (531,441 residues mod 3^12)")
cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.02)
cb.set_label("log10 of the density (1 = uniform)")
cb.outline.set_visible(False)
ax = axes[1]
ax.plot(mm, L2, color=hstyle.BLUE, marker="o", ms=4, label="3x+1: Σ π² · 3^m")
ax.plot(mm, a + b * mm, color=hstyle.INK2, lw=1.0)
ax.text(8.5, a + b * 8.5 - 0.9, f"slope {b:.3f} per level", color=hstyle.INK2, fontsize=8.5)
ax.set_xlabel("level m (resolution 3^-m)")
ax.set_ylabel("squared L2 norm of the density")
ax.set_title("The density is not square-integrable")
ax.set_xticks(range(1, 18, 2))
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h07_peano_density.png")

# (c) dimensions by multiplier
fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.1))
ax = axes[0]
cols = {3: hstyle.BLUE, 5: hstyle.ORANGE, 7: hstyle.AQUA}
for q, mmax in levels.items():
    t = table[q]
    lq = math.log2(q)
    d1 = [(t[m_]["H1_bits"] - t[m_ - 1]["H1_bits"]) / lq for m_ in range(2, mmax + 1)]
    ax.plot(range(2, mmax + 1), d1, color=cols[q], marker="o", ms=3.5, label=f"{q}x+1")
    ax.axhline(min(1.0, 2 / lq), color=cols[q], lw=0.7)
ax.set_xlabel("level m")
ax.set_ylabel("entropy gained per level / log q")
ax.set_title("Information dimension of the q-adic law (lines: min(1, 2/log2 q))")
ax.legend(loc="lower left")
ax.set_ylim(0.5, 1.05)
ax = axes[1]
for q, mmax in levels.items():
    t = table[q]
    lq = math.log2(q)
    d2 = [(t[m_]["H2_bits"] - t[m_ - 1]["H2_bits"]) / lq for m_ in range(2, mmax + 1)]
    ax.plot(range(2, mmax + 1), d2, color=cols[q], marker="o", ms=3.5, label=f"{q}x+1")
    ax.axhline(min(1.0, math.log2(3) / lq), color=cols[q], lw=0.7)
ax.set_xlabel("level m")
ax.set_ylabel("collision entropy gained per level / log q")
ax.set_title("Correlation dimension (lines: min(1, log 3/log q))")
ax.legend(loc="lower left")
ax.set_ylim(0.4, 1.05)
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h07_dimensions.png")

hlib.save_json("h07_halton_square", out)
for q in levels:
    s = summary[q]
    print(q, "D1", [round(v, 4) for v in s["local_slope_D1_last3"]], "pred", round(s["predicted_D1_min(1,2/log2q)"], 4),
          "| D2", [round(v, 4) for v in s["local_slope_D2_last3"]], "pred", round(s["predicted_D2_min(1,log2(3)/log2q)"], 4),
          "| D3", [round(v, 4) for v in s["local_slope_D3_last3"]], "pred", round(s["predicted_D3_min(1,log2(7)/(2 log2q))"], 4),
          "| loc", [round(v, 4) for v in s["local_dimension_at_heavy_point_-1/(q-2)_last3"]], "pred", round(s["predicted_local_dimension_at_heavy_point"], 4))
print("q=3 L2:", [round(v, 3) for v in L2], "fit", out["q3_L2_fit_levels_8_17"]["slope_per_level"])
print("q=3 deficit:", [round(v, 3) for v in summary[3]["capacity_deficit_by_level"]])
print("q=3 argmax-M:", summary[3]["argmax_minus_M_by_level"])
print("q=3 max density:", [round(v, 2) for v in summary[3]["max_density_by_level"]])
print("orbit check:", out["orbit_check_mod81"])
