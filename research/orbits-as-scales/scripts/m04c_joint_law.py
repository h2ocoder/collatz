"""M4c - What the pair law of M4 was missing.

M4 predicted the heights of the comb's peaks from the density f of the detuning
alone, assuming that the detuning delta(n) is independent of how many odd steps
the orbit takes.  That is right to about 15% only.  This script shows why, and
replaces the product by the joint density.

Coordinates.  For n reaching 1 in k Terras steps, o of them odd, put
    D = 2 o - k          (fifths minus octaves: an integer)
    delta = k - o*theta - log2 n      (the detuning, 0 <= delta <= 0.3256).
Then log2 n = o*(2 - theta) - D - delta.  So at a fixed size L an integer D can
occur with exactly one detuning,
    delta_D(L) = -(D + L)  mod (2 - theta),
and only if that is at most 0.3256.

The law.  Let rho(D, delta) be the joint density of (D, delta) over a range of
sizes, sampled uniformly in log n over whole periods of 2 - theta (so that every
lattice phase is counted equally).  Then at size L
    P(D) = (2 - theta) * rho(D, delta_D(L)),
and the pair statistics of a narrow window follow.  The product form
rho = g(D) f(delta) is M4's law.

Here rho is measured on n in [2^(27 - 4P), 2^27), P = 2 - theta, and used to
predict the 64 windows of M4, which lie in [2^27, 2^28): different integers.

Output: results/m04c_joint_law.json, results/m04c_joint_law.png
"""
from __future__ import annotations

import math
import time

import numpy as np

import mlib
from mlib import MU, THETA

hstyle = mlib.hstyle
import matplotlib.pyplot as plt  # noqa: E402

t0 = time.time()
sig, odd = mlib.load_tables(28)
DMAX = math.log2(2 ** 61 / (3 ** 32 * 993))
PER = 2 - THETA
BW = 0.00025
DTOP = 0.34
NBIN = int(round(DTOP / BW))
ND, DOFF = 400, 150
NW, WREL, KMAX, SMAX = 64, 2.0 ** -10, 700, 110
J = {"period_2_minus_theta": PER, "delta_bin": BW}


# ------------------------------------------------------------------ A the joint density
def joint(Llo, periods):
    """rho(D, delta) as masses on a grid, n in [2^Llo, 2^(Llo + periods*PER)), weight 1/n."""
    lo = int(math.ceil(2 ** Llo))
    hi = int(math.floor(2 ** (Llo + periods * PER)))
    H = np.zeros(ND * NBIN)
    acc = np.zeros(8)               # weighted sums for the correlation and for the endgame split
    for a in range(lo, hi, 1 << 23):
        idx = np.arange(a, min(hi, a + (1 << 23)), dtype=np.int64)
        L = np.log2(idx)
        o = odd[idx].astype(np.int64)
        k = sig[idx].astype(np.int64)
        d = k - o * THETA - L
        D = 2 * o - k
        wt = 1.0 / idx
        db = np.minimum((d / BW).astype(np.int64), NBIN - 1)
        H += np.bincount((D + DOFF) * NBIN + db, weights=wt, minlength=ND * NBIN)
        r = k - MU * L                                   # total stopping time about its trend
        low = d < 0.02                                   # orbits that do not pass through 5
        acc += [wt.sum(), (wt * D).sum(), (wt * d).sum(), (wt * D * D).sum(), (wt * d * d).sum(), (wt * D * d).sum(),
                (wt * r * low).sum(), (wt * r * ~low).sum()]
    H = H.reshape(ND, NBIN)
    W = acc[0]
    mD, md = acc[1] / W, acc[2] / W
    vD, vd = acc[3] / W - mD * mD, acc[4] / W - md * md
    stats = {"n_range": [lo, hi], "count": hi - lo, "mean_D": mD, "sd_D": math.sqrt(vD), "mean_delta": md,
             "corr_D_delta": (acc[5] / W - mD * md) / math.sqrt(vD * vd)}
    H /= H.sum()
    mass_low = float(H[:, : int(0.02 / BW)].sum())
    stats["share_not_through_5"] = mass_low
    stats["sigma_minus_trend_not_through_5"] = acc[6] / (W * mass_low)
    stats["sigma_minus_trend_through_5"] = acc[7] / (W * (1 - mass_low))
    return H, stats


def conditional_mean(H, width):
    """E[D | delta] in delta bins of the given width; returns centres, means, masses."""
    m = int(round(width / BW))
    nb = NBIN // m
    Dv = np.arange(ND) - DOFF
    cen, mean, mass = [], [], []
    for i in range(nb):
        blk = H[:, i * m:(i + 1) * m].sum(axis=1)
        tot = blk.sum()
        cen.append((i + 0.5) * width)
        mass.append(float(tot))
        mean.append(float((blk * Dv).sum() / tot) if tot > 1e-5 else float("nan"))
    return np.array(cen), np.array(mean), np.array(mass)


# ------------------------------------------------------------------ B a window, from rho
def model_window(H, L0, L1):
    """P(total stopping time = k) for integers with log2 n uniform in [L0, L1], from rho."""
    cum = np.concatenate([np.zeros((ND, 1)), np.cumsum(H, axis=1)], axis=1)
    edges = np.arange(NBIN + 1) * BW
    p = np.zeros(KMAX)
    for k in range(KMAX):
        tot = 0.0
        for o in range(max(0, math.ceil((k - L1 - DTOP) / THETA)), math.floor((k - L0) / THETA) + 1):
            Di = 2 * o - k + DOFF
            if not 0 <= Di < ND:
                continue
            lo_, hi_ = max(k - o * THETA - L1, 0.0), min(k - o * THETA - L0, DTOP)
            if hi_ > lo_:
                tot += np.interp(hi_, edges, cum[Di]) - np.interp(lo_, edges, cum[Di])
        p[k] = PER * tot / (L1 - L0)
    return p


def pair_stat(plist):
    out = np.zeros(2 * KMAX - 1)
    for p in plist:
        out += np.correlate(p, p, mode="full")
    return out / len(plist)


wins = []
for w in range(NW):
    a = int(round((1 << 27) * 2.0 ** (w / NW)))
    b = int(a * (1 + WREL))
    p = np.bincount(sig[a:b].astype(np.int64), minlength=KMAX)[:KMAX] / (b - a)
    wins.append((math.log2(a), math.log2(b), p))
Pm = pair_stat([p for (_, _, p) in wins])
commas = [(s, round(s * THETA), round(s * THETA) - s * THETA) for s in range(0, SMAX + 1)
          if abs(round(s * THETA) - s * THETA) < DMAX]
core = [(s, k, kap) for (s, k, kap) in commas if s <= 60 and Pm[k + KMAX - 1] > 0.004]


def evaluate(H):
    ps = [model_window(H, L0, L1) for (L0, L1, _) in wins]
    xs = np.concatenate(ps)
    ys = np.concatenate([p for (_, _, p) in wins])
    big = ys > 0.01
    Pp = pair_stat(ps)
    rel = np.array([abs(Pp[k + KMAX - 1] - Pm[k + KMAX - 1]) / Pm[k + KMAX - 1] for (s, k, kap) in core])
    obs = np.array([Pm[k + KMAX - 1] for (s, k, kap) in commas])
    pr = np.array([Pp[k + KMAX - 1] for (s, k, kap) in commas])
    res = {"window_mass_mean": float(np.mean([p.sum() for p in ps])),
           "window_mass_sd": float(np.std([p.sum() for p in ps])),
           "single_corr": float(np.corrcoef(xs, ys)[0, 1]),
           "single_mean_rel_err_p_above_0.01": float(np.mean(np.abs(xs - ys)[big] / ys[big])),
           "pair_mean_rel_err_core": float(rel.mean()), "pair_max_rel_err_core": float(rel.max()),
           "pair_R2": float(1 - ((obs - pr) ** 2).sum() / ((obs - obs.mean()) ** 2).sum()),
           "peaks": {str(k): float(Pp[k + KMAX - 1]) for (s, k, kap) in commas if s <= 60}}
    return res, xs, ys, Pp, ps


refs = {"out_of_sample": (27.0 - 4 * PER, 4), "two_octaves_lower": (27.0 - 8 * PER, 4), "in_sample": (27.0, 2)}
runs = {}
keep = {}
for name, (Llo, periods) in refs.items():
    H, st = joint(Llo, periods)
    Hprod = np.outer(H.sum(axis=1), H.sum(axis=0))
    rj, xj, yj, Pj, psj = evaluate(H)
    rp, xp, yp, Pq, _ = evaluate(Hprod)
    runs[name] = {"reference": st, "log2_range": [Llo, Llo + periods * PER], "joint": rj, "product": rp}
    print(f"reference {name}: n in [2^{Llo:.2f}, 2^{Llo + periods * PER:.2f}), {st['count']:,} integers; "
          f"corr(D, delta) = {st['corr_D_delta']:.4f}, sd D = {st['sd_D']:.2f}")
    for nm, r in (("product g(D) f(delta)", rp), ("joint rho(D, delta) ", rj)):
        print(f"   {nm}: one window, each stopping time: corr {r['single_corr']:.4f}, mean |rel err| {r['single_mean_rel_err_p_above_0.01']:.3f}"
              f"   | peak heights: mean |rel err| {r['pair_mean_rel_err_core']:.4f}, max {r['pair_max_rel_err_core']:.4f}, R2 {r['pair_R2']:.5f}"
              f"   | window mass {r['window_mass_mean']:.4f} +- {r['window_mass_sd']:.4f}")
    if name == "out_of_sample":
        keep = {"H": H, "xj": xj, "yj": yj, "xp": xp, "Pj": Pj, "Pq": Pq, "st": st, "ps": psj}
J["runs"] = runs
J["core_commas"] = len(core)
J["measured_peaks"] = {str(k): float(Pm[k + KMAX - 1]) for (s, k, kap) in commas if s <= 60}

# the endgame: what the correlation is made of
H = keep["H"]
cen, cm, cmass = conditional_mean(H, 0.004)
st = keep["st"]
coarse = {}
Dv = np.arange(ND) - DOFF
for lo_, hi_ in ((0.0, 0.02), (0.093, 0.12), (0.12, 0.16), (0.16, 0.20), (0.20, 0.24), (0.24, 0.28), (0.28, 0.34)):
    blk = H[:, int(lo_ / BW): int(hi_ / BW)].sum(axis=1)
    coarse[f"{lo_}-{hi_}"] = {"share": float(blk.sum()), "mean_D_minus_overall": float((blk * Dv).sum() / blk.sum() - st["mean_D"])}
J["endgame"] = {"by_detuning_band": coarse,
                "share_not_through_5": st["share_not_through_5"],
                "stopping_time_minus_trend": {"not_through_5": st["sigma_minus_trend_not_through_5"],
                                              "through_5": st["sigma_minus_trend_through_5"]}}
print("endgame: share with delta < 0.02 (never through 5):", round(st["share_not_through_5"], 4),
      "; their D is lower by", round(-coarse["0.0-0.02"]["mean_D_minus_overall"], 2),
      "; total stopping time about trend:", round(st["sigma_minus_trend_not_through_5"], 1), "against",
      round(st["sigma_minus_trend_through_5"], 1), "for the rest")
print("   mean D minus overall, by detuning band:", {b: (round(v["share"], 3), round(v["mean_D_minus_overall"], 2)) for b, v in coarse.items()})
print("top peaks (k: measured, joint, product):",
      [(k, round(float(Pm[k + KMAX - 1]), 4), round(float(keep["Pj"][k + KMAX - 1]), 4), round(float(keep["Pq"][k + KMAX - 1]), 4))
       for (s, k, kap) in sorted(core, key=lambda c: -Pm[c[1] + KMAX - 1])[:10]])
# diffraction: intensity at j*log_3(2), averaged over the windows
kk = np.arange(KMAX)
grid = (np.arange(NBIN) + 0.5) * BW
fd = H.sum(axis=0)
bragg = []
for j in range(1, 8):
    x0 = (j / THETA) % 1.0
    x0 = min(x0, 1 - x0)
    ph0 = np.exp(-2j * np.pi * x0 * kk)
    meas = float(np.mean([abs(ph0 @ p) ** 2 for (_, _, p) in wins]))
    pred = float(np.mean([abs(ph0 @ (p / p.sum())) ** 2 for p in keep["ps"]]))
    marg = float(abs((fd * np.exp(-2j * np.pi * (j / THETA) * grid)).sum()) ** 2)
    bragg.append({"j": j, "frequency": x0, "measured": meas, "joint_law": pred, "detuning_density_alone": marg})
J["diffraction"] = bragg
print("diffraction (j: measured, joint law, detuning density alone):",
      [(b["j"], round(b["measured"], 3), round(b["joint_law"], 3), round(b["detuning_density_alone"], 3)) for b in bragg])
J["seconds"] = time.time() - t0
mlib.save_json("m04c_joint_law", J)

# ------------------------------------------------------------------ figure
hstyle.apply()
fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))

ax = axes[0]
m = int(round(0.002 / BW))
img = H.reshape(ND, NBIN // m, m).sum(axis=2)
lo_d, hi_d = -36, 37
sub = img[lo_d + DOFF: hi_d + DOFF]
ax.imshow(np.sqrt(sub), origin="lower", aspect="auto", cmap="Blues",
          extent=[0, DTOP, lo_d - 0.5, hi_d - 0.5], interpolation="nearest")
okm = cmass > 2e-4
ax.plot(cen[okm], cm[okm], ".", color=hstyle.CAT[1], ms=4, label="mean D at each detuning")
ax.axhline(st["mean_D"], color=hstyle.INK2, lw=0.8, ls="--", label="overall mean")
ax.set_xlim(0, 0.33)
ax.set_xlabel("detuning δ (octaves)")
ax.set_ylabel("D = fifths minus octaves")
ax.set_title("Detuning and D are not independent")
ax.legend(loc="upper left", fontsize=8)

ax = axes[1]
sel = keep["yj"] > 2e-4
ax.loglog(keep["yj"][sel], np.maximum(keep["xp"][sel], 1e-6), ".", color=hstyle.AXIS, ms=3, label="product law (M4)", rasterized=True)
ax.loglog(keep["yj"][sel], np.maximum(keep["xj"][sel], 1e-6), ".", color=hstyle.CAT[0], ms=3, label="joint law", rasterized=True)
ax.plot([2e-4, 0.3], [2e-4, 0.3], color=hstyle.INK2, lw=0.8)
ax.set_xlim(2e-4, 0.3)
ax.set_ylim(2e-5, 0.6)
ax.set_xlabel("measured share of one stopping time in one window")
ax.set_ylabel("predicted from smaller integers")
ax.set_title("Every tooth of the comb, predicted")
ax.legend(loc="upper left", fontsize=8)

ax = axes[2]
xs_ = np.array([Pm[k + KMAX - 1] for (s, k, kap) in core])
rq = np.array([keep["Pq"][k + KMAX - 1] for (s, k, kap) in core]) / xs_
rj_ = np.array([keep["Pj"][k + KMAX - 1] for (s, k, kap) in core]) / xs_
ax.semilogx(xs_, rq, "o", color=hstyle.AXIS, ms=5, label="product law (M4)")
ax.semilogx(xs_, rj_, "o", color=hstyle.CAT[0], ms=5, label="joint law")
ax.axhline(1.0, color=hstyle.INK2, lw=0.8)
for (s, k, kap) in core:
    if k in (0, 19, 84, 8):
        ax.annotate(str(k), (Pm[k + KMAX - 1], keep["Pj"][k + KMAX - 1] / Pm[k + KMAX - 1]), textcoords="offset points",
                    xytext=(5, 6), fontsize=8, color=hstyle.INK2)
ax.set_ylim(0.2, 1.8)
ax.set_xlabel("measured probability of the difference")
ax.set_ylabel("predicted / measured")
ax.set_title("Peak heights: 17% error becomes 2%")
ax.legend(loc="upper right", fontsize=8)
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m04c_joint_law.png")
print(f"total {time.time() - t0:.0f} s")
