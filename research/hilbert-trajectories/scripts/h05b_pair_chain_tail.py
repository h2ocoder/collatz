"""H5b - The slow tail of the pair chain, and the H5 figures.

H5 showed that structural merging of (n, n+1) keeps accumulating slowly after
the first few dozen steps.  Here the pair chain (d, c) is simulated directly
with exact integer states for thousands of steps, to measure the survival
curve  S(j) = P(not merged by step j)  far beyond what exhaustive
enumeration of residues can reach.

Outputs: results/h05b_pair_chain_tail.json, results/h05_coalescence.png (redrawn),
         results/h05_survival.png
"""
from __future__ import annotations

import json
import random
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402

hstyle.apply()
# optional: h05b_pair_chain_tail.py JMAX WALKERS_PER_PROCESS SUFFIX
#   with a SUFFIX the run is written to results/h05b_pair_chain_tail_<SUFFIX>.json and no figure is redrawn
JMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12000
WALKERS = int(sys.argv[2]) if len(sys.argv) > 2 else 16000          # per process
SUFFIX = sys.argv[3] if len(sys.argv) > 3 else ""
POW3 = [3 ** i for i in range(max(4000, JMAX // 2 + 10))]


def run(seed):
    rnd = random.Random(seed)
    times = np.full(WALKERS, -1, dtype=np.int64)
    dmax = np.zeros(WALKERS, dtype=np.int64)
    final_d = np.zeros(WALKERS, dtype=np.int64)
    for w in range(WALKERS):
        d, c = 0, 1
        bits = 0
        nb = 0
        md = 0
        for j in range(1, JMAX + 1):
            if nb == 0:
                bits = rnd.getrandbits(60)
                nb = 60
            p = bits & 1
            bits >>= 1
            nb -= 1
            if c & 1 == 0:
                if p == 0:
                    c >>= 1
                else:
                    c = (3 * c + 1 - POW3[d]) >> 1
            else:
                if p == 0:
                    d += 1
                    c = (3 * c + 1) >> 1
                    if d > md:
                        md = d
                elif d == 0:
                    d = 1
                    c = (1 - 3 * c) >> 1
                    if d > md:
                        md = d
                else:
                    d -= 1
                    c = (c - POW3[d]) >> 1
            if d == 0:
                if c == 0:
                    times[w] = j
                    break
                if c < 0:
                    c = -c
        dmax[w] = md
        final_d[w] = d
    return times, dmax, final_d


if __name__ == "__main__":
    with hlib.Timer(f"pair chain Monte Carlo, {4 * WALKERS} walkers x {JMAX} steps"):
        with Pool(4) as pool:
            parts = pool.map(run, [101, 202, 303, 404])
    times = np.concatenate([p[0] for p in parts])
    dmax = np.concatenate([p[1] for p in parts])
    final_d = np.concatenate([p[2] for p in parts])
    n = times.size
    grid = [j for j in [3, 8, 16, 26, 32, 60, 120, 250, 500, 1000, 2000, 4000, 8000, 12000, 20000, 40000, 70000, 100000] if j <= JMAX]
    surv = {j: float(((times < 0) | (times > j)).mean()) for j in grid}
    se = {j: float(np.sqrt(surv[j] * (1 - surv[j]) / n)) for j in grid}
    # power-law fits of the survival curve
    fits = {}
    for lo, hi in ((60, 1000), (250, 4000), (1000, 12000), (12000, 100000)):
        if lo >= JMAX:
            continue
        js = np.array([j for j in grid if lo <= j <= hi], dtype=float)
        ss = np.array([surv[int(j)] for j in js])
        slope, icpt = np.polyfit(np.log(js), np.log(ss), 1)
        fits[f"{lo}-{min(hi, JMAX)}"] = {"exponent": float(-slope), "prefactor": float(np.exp(icpt))}
    h5 = json.loads((hlib.RESULTS / "h05_coalescence.json").read_text())
    exact = {int(k): 1 - v for k, v in h5["delta1"]["density_within_j_steps"].items()}
    out = {
        "walkers": int(n), "max_steps": JMAX,
        "survival_not_merged_by_step": {str(j): surv[j] for j in grid},
        "standard_error": {str(j): se[j] for j in grid},
        "exact_survival_at_matching_steps": {str(j): exact[j] for j in (3, 8, 16, 26, 32)},
        "power_law_fits": fits,
        "survivors_final_d_quantiles": [float(v) for v in np.quantile(final_d[times < 0], [0.1, 0.5, 0.9])],
        "survivors_max_d_median": float(np.median(dmax[times < 0])),
    }
    hlib.save_json("h05b_pair_chain_tail" + ("_" + SUFFIX if SUFFIX else ""), out)
    print("survival:", {j: round(surv[j], 4) for j in grid})
    print("exact   :", {j: round(exact[j], 4) for j in (3, 8, 16, 26, 32)})
    print("fits:", fits)
    print("final d quantiles of survivors:", out["survivors_final_d_quantiles"], "max d median", out["survivors_max_d_median"])

    if SUFFIX:
        sys.exit(0)
    # ------------------------------------------------ figures
    dens1 = np.array([h5["delta1"]["density_within_j_steps"][str(j)] for j in range(1, 33)])
    by_delta = {int(k): v for k, v in h5["density_by_delta_J26"].items()}
    same = {int(k): v for k, v in h5["total_stopping_time_agreement_40bit"].items()}
    base = h5["baseline_unrelated_pairs"]["equal_total_stopping_time"]

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.2))
    ax = axes[0]
    js = np.arange(1, JMAX + 1)
    tt = np.sort(times[times > 0])
    merged = np.searchsorted(tt, js, side="right") / n
    ax.plot(js, merged, color=hstyle.BLUE, lw=1.6, label="pair chain, 64,000 walks")
    ax.plot(np.arange(1, 33), dens1, "o", color=hstyle.ORANGE, ms=3.5, label="exact, all residues mod 2^32")
    ax.set_xscale("log")
    ax.set_xlabel("steps j")
    ax.set_ylabel("share of n with n, n+1 merged by step j")
    ax.set_title("n and n+1 merge without regard to size")
    ax.set_ylim(0, 1)
    ax.legend(loc="upper left")
    ax = axes[1]
    ds = list(range(1, 41))
    cols = [hstyle.BLUE if (d & (d - 1)) else hstyle.ORANGE for d in ds]
    ax.bar(ds, [by_delta[d] for d in ds], color=cols, width=0.62)
    ax.set_xlabel("distance δ")
    ax.set_ylabel("share merged within 26 steps (exact)")
    ax.set_title("Merging against distance")
    from matplotlib.patches import Patch  # noqa: E402

    ax.legend(handles=[Patch(color=hstyle.ORANGE, label="δ a power of 2"), Patch(color=hstyle.BLUE, label="other δ")],
              loc="upper right")
    ax = axes[2]
    dl = [1, 2, 4, 8, 16, 32, 64, 128, 256, 1024, 4096, 1 << 16, 1 << 20, 1 << 30]
    ax.plot([np.log2(d) for d in dl], [same[d]["equal_total_stopping_time"] for d in dl],
            color=hstyle.BLUE, marker="o", ms=4)
    ax.axhline(base, color=hstyle.INK2, lw=0.8)
    ax.text(11, base + 0.015, "two unrelated 40-bit integers: 0.8%", color=hstyle.INK2, fontsize=8.5)
    ax.set_xlabel("log2 of the distance δ (40-bit n)")
    ax.set_ylabel("share with equal total stopping time")
    ax.set_title("A shared future fades slowly with distance")
    ax.set_ylim(0, 0.62)
    fig.tight_layout()
    hstyle.save(fig, hlib.RESULTS / "h05_coalescence.png")

    fig, ax = plt.subplots(figsize=(6.6, 4.1))
    gs = np.array(grid, dtype=float)
    ax.errorbar(gs, [surv[j] for j in grid], yerr=[2 * se[j] for j in grid], fmt="o", color=hstyle.BLUE,
                ms=4.5, lw=1, label="pair chain: not yet merged")
    f = fits["1000-12000"]
    xs = np.array([60, JMAX], dtype=float)
    ax.plot(xs, f["prefactor"] * xs ** (-f["exponent"]), color=hstyle.INK2, lw=1.0)
    ax.text(300, f["prefactor"] * 300 ** (-f["exponent"]) * 1.06,
            f"fit on 1000..12000: j^(-{f['exponent']:.3f})", color=hstyle.INK2, fontsize=8.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("steps j")
    ax.set_ylabel("share of pairs (n, n+1) not yet merged")
    ax.set_title("The unmerged share decays as a slow power law")
    ax.legend(loc="lower left")
    fig.tight_layout()
    hstyle.save(fig, hlib.RESULTS / "h05_survival.png")
