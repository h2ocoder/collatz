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

The law without bins (part C; this form was found by the second independent
review).  P = 2 - theta = log2(4/3).  So "the same lattice position at a smaller
size" means: the same window scaled by (3/4)^t, and there the same D goes with a
stopping time smaller by 2t.  The law is therefore the statement

    the comb of the window W  =  the comb of (3/4)^t W, moved up by 2t steps,

and the reference range [2^(27 - 4P), 2^27) is the average of the four copies
t = 1, 2, 3, 4.  Part C evaluates that directly, copy by copy, with no bins.
The copies are not independent of the window: every n = 1 mod 4 of W has
T^2(n) = (3n + 1)/4 in the first copy, with a stopping time smaller by 2.

Scoring.  Peak heights are scored on three sets, named for what they are:
  top24     the 24 commonest differences in the windows (they reach 122 steps);
  upto95    the 24 commonest differences of at most 95 steps (the set an earlier
            version scored, and wrongly called "the 24 commonest");
  above001  every difference with measured probability above 0.001 (47 of them).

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
wins_ab = []
for w in range(NW):
    a = int(round((1 << 27) * 2.0 ** (w / NW)))
    b = int(a * (1 + WREL))
    p = np.bincount(sig[a:b].astype(np.int64), minlength=KMAX)[:KMAX] / (b - a)
    wins.append((math.log2(a), math.log2(b), p))
    wins_ab.append((a, b))
Pm = pair_stat([p for (_, _, p) in wins])
commas = [(s, round(s * THETA), round(s * THETA) - s * THETA) for s in range(0, SMAX + 1)
          if abs(round(s * THETA) - s * THETA) < DMAX]
height = lambda c: Pm[c[1] + KMAX - 1]                                    # noqa: E731
SETS = {"top24": sorted(commas, key=lambda c: -height(c))[:24],
        "upto95": [c for c in commas if c[0] <= 60 and height(c) > 0.004],
        "above001": [c for c in commas if height(c) > 0.001]}
assert len(SETS["upto95"]) == 24
core = SETS["top24"]
TEETH = (0.01, 0.003, 0.001)                                              # single teeth: share of one window above this


def score(Pp, ps):
    """Errors of predicted pair probabilities Pp and predicted window histograms ps against the measurement."""
    out = {}
    for name, peaks in SETS.items():
        rel = np.array([(Pp[k + KMAX - 1] - Pm[k + KMAX - 1]) / Pm[k + KMAX - 1] for (s, k, kap) in peaks])
        out[name] = {"peaks": len(peaks), "mean_abs_rel_err": float(np.abs(rel).mean()), "max_abs_rel_err": float(np.abs(rel).max()),
                     "mean_signed_rel_err": float(rel.mean())}
    xs = np.concatenate(ps)
    ys = np.concatenate([p for (_, _, p) in wins])
    out["single_teeth"] = {"corr": float(np.corrcoef(xs, ys)[0, 1])}
    for thr in TEETH:
        big = ys > thr
        out["single_teeth"][f"above_{thr}"] = {"teeth": int(big.sum()), "mean_abs_rel_err": float(np.mean(np.abs(xs - ys)[big] / ys[big]))}
    out["signed_rel_err_by_difference"] = {str(k): float((Pp[k + KMAX - 1] - Pm[k + KMAX - 1]) / Pm[k + KMAX - 1])
                                           for (s, k, kap) in sorted(SETS["above001"], key=lambda c: c[1])}
    return out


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
           "score": score(Pp, ps),
           "peaks": {str(k): float(Pp[k + KMAX - 1]) for (s, k, kap) in commas}}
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
        sc = r["score"]
        print(f"   {nm}: single teeth: corr {sc['single_teeth']['corr']:.4f}, mean |rel err| "
              + ", ".join(f"{100 * sc['single_teeth'][f'above_{t}']['mean_abs_rel_err']:.1f}% (above {t})" for t in TEETH)
              + "   | peak heights, mean (worst): "
              + "; ".join(f"{nm2} {100 * sc[nm2]['mean_abs_rel_err']:.2f}% ({100 * sc[nm2]['max_abs_rel_err']:.1f}%)" for nm2 in SETS)
              + f"   | window mass {r['window_mass_mean']:.4f} +- {r['window_mass_sd']:.4f}")
    if name == "out_of_sample":
        keep = {"H": H, "xj": xj, "yj": yj, "xp": xp, "Pj": Pj, "Pq": Pq, "st": st, "ps": psj}
J["runs"] = runs
J["scoring_sets"] = {nm: [k for (s, k, kap) in peaks] for nm, peaks in SETS.items()}
J["measured_peaks"] = {str(k): float(Pm[k + KMAX - 1]) for (s, k, kap) in commas}
print("the 24 commonest differences:", J["scoring_sets"]["top24"])
print("   of at most 95 steps:      ", J["scoring_sets"]["upto95"])

# a reference that is not a whole number of periods counts some lattice positions more often than others
partial = {}
for label, Llo, octaves in (("[2^26, 2^27)", 26.0, 1.0), ("[2^25, 2^26)", 25.0, 1.0), ("[2^25.5, 2^27)", 25.5, 1.5), ("[2^25, 2^27)", 25.0, 2.0)):
    Hq, _ = joint(Llo, octaves / PER)
    rq, *_ = evaluate(Hq)
    e = [v for k, v in rq["score"]["signed_rel_err_by_difference"].items() if int(k) in J["scoring_sets"]["top24"]]
    partial[label] = {"periods": octaves / PER, "top24_signed_rel_err_mean": float(np.mean(e)), "min": float(min(e)), "max": float(max(e))}
J["references_that_are_not_whole_periods"] = partial
print("references that are not whole periods, signed error on the 24 commonest, mean (min to max):",
      {k: f"{100 * v['top24_signed_rel_err_mean']:+.1f}% ({100 * v['min']:+.1f} to {100 * v['max']:+.1f})" for k, v in partial.items()})


# ------------------------------------------------------------------ C the law without bins: scaled copies
def scaled(a, b, t):
    f = 0.75 ** t
    return int(round(a * f)), int(round(b * f))


def copy_hist(a, b, t):
    """Stopping-time histogram of the window scaled by (3/4)^t, moved up by 2t steps."""
    a2, b2 = scaled(a, b, t)
    return np.bincount(sig[a2:b2].astype(np.int64) + 2 * t, minlength=KMAX)[:KMAX] / (b2 - a2)


# the identity that ties the first copy to the window: n = 1 mod 4  ->  T^2(n) = (3n + 1)/4, two steps on
a, b = wins_ab[0]
n1 = np.arange(a + (1 - a) % 4, b, 4, dtype=np.int64)
img = (3 * n1 + 1) // 4
assert (sig[img] == sig[n1] - 2).all() and (odd[img] == odd[n1] - 1).all()
a2, b2 = scaled(a, b, 1)
inside = float(((img >= a2) & (img < b2)).mean())
C = {"identity_n_1_mod_4": {"window": [a, b], "checked": int(n1.size), "share_of_images_inside_the_scaled_window": inside,
                            "images_as_share_of_the_scaled_window": float(((img >= a2) & (img < b2)).sum() / (b2 - a2))}}
single = []
for t in range(1, 13):
    ps = [copy_hist(a, b, t) for a, b in wins_ab]
    sc = score(pair_stat(ps), ps)
    single.append({"t": t, "size_ratio": 0.75 ** t, "P0": float(pair_stat(ps)[KMAX - 1]),
                   **{k: sc[k] for k in (*SETS, "single_teeth", "signed_rel_err_by_difference")}})
C["one_copy"] = single
print("one scaled copy, error of the peak heights, mean (worst):")
for r in single:
    print(f"   t = {r['t']:2d}, size ratio {r['size_ratio']:.3f}: " + "; ".join(f"{nm} {100 * r[nm]['mean_abs_rel_err']:.2f}% ({100 * r[nm]['max_abs_rel_err']:.1f}%)" for nm in SETS)
          + f"; teeth above 1%: {100 * r['single_teeth']['above_0.01']['mean_abs_rel_err']:.1f}%")
avg = {}
for name in ("out_of_sample", "two_octaves_lower"):
    Llo, periods = refs[name]
    ps, used = [], set()
    for a, b in wins_ab:                      # the copies of this window that lie inside the reference range: always `periods` of them
        ts = [t for t in range(1, 40) if Llo <= math.log2(a * 0.75 ** t) and math.log2(b * 0.75 ** t) <= Llo + periods * PER]
        assert len(ts) == periods
        used.update(ts)
        ps.append(np.mean([copy_hist(a, b, t) for t in ts], axis=0))
    ts = (min(used), max(used))
    Pp = pair_stat(ps)
    avg[name] = {"copies_per_window": periods, "t_from": ts[0], "t_to": ts[1], **score(Pp, ps),
                 "peaks": {str(k): float(Pp[k + KMAX - 1]) for (s, k, kap) in commas}}
    print(f"the {periods} copies inside the reference '{name}' (t between {ts[0]} and {ts[1]}), without bins: "
          + "; ".join(f"{nm} {100 * avg[name][nm]['mean_abs_rel_err']:.2f}% ({100 * avg[name][nm]['max_abs_rel_err']:.1f}%)" for nm in SETS)
          + "; teeth: " + ", ".join(f"{100 * avg[name]['single_teeth'][f'above_{t}']['mean_abs_rel_err']:.1f}% (above {t})" for t in TEETH))
    print("   P(0), P(19), P(8), P(84):", [round(avg[name]["peaks"][str(k)], 4) for k in (0, 19, 8, 84)],
          "  signed error at 0, 84, 122, 141, 168:", [f"{100 * avg[name]['signed_rel_err_by_difference'][str(k)]:+.1f}%" for k in (0, 84, 122, 141, 168)])
C["average_of_copies"] = avg

# the same law at other window widths: the unison grows as the window narrows (m04f); does the copy follow?
rng = np.random.default_rng(5)
narrow = []
for wrel, nw in ((1e-2, 200), (1e-3, 400), (1e-4, 2000), (1e-5, 8000)):
    starts = rng.integers(1 << 27, int((1 << 28) / (1 + wrel)), size=nw)
    row = {"relative_width": wrel, "windows": nw}
    for t in (0, 1, 2, 4):
        tot = np.zeros(4)
        for a in starts:
            a2, b2 = scaled(int(a), int(a * (1 + wrel)), t)
            h = np.bincount(sig[a2:b2].astype(np.int64)).astype(np.float64)
            n = b2 - a2
            tot += np.array([(h * (h - 1)).sum()] + [(h[k:] * h[:-k]).sum() for k in (19, 38, 8)]) / (n * (n - 1))
        row[f"t={t}"] = {str(k): float(v) for k, v in zip((0, 19, 38, 8), tot / nw)}
    narrow.append(row)
    print(f"window width {wrel:.0e}: unison in the window {100 * row['t=0']['0']:.2f}%, in its copies t = 1, 2, 4: "
          + ", ".join(f"{100 * row[f't={t}']['0']:.2f}%" for t in (1, 2, 4))
          + f"; 19 steps: {100 * row['t=0']['19']:.2f}% against " + ", ".join(f"{100 * row[f't={t}']['19']:.2f}%" for t in (1, 2, 4)))
C["other_window_widths"] = narrow
J["scaled_copies"] = C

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
ax.set_title("Every tooth of the comb, from smaller integers")
ax.legend(loc="upper left", fontsize=8)

ax = axes[2]
pk = sorted(SETS["above001"], key=lambda c: c[1])
kx = np.array([k for (s, k, kap) in pk])
meas = np.array([Pm[k + KMAX - 1] for k in kx])
ax.plot(kx, np.array([keep["Pq"][k + KMAX - 1] for k in kx]) / meas, "o", color=hstyle.AXIS, ms=4.5, label="product law (M4)")
ax.plot(kx, np.array([keep["Pj"][k + KMAX - 1] for k in kx]) / meas, "o", color=hstyle.CAT[0], ms=4.5,
        label="joint law: integers 0.18 to 0.75 of the size")
ax.plot(kx, np.array([1 + C["one_copy"][0]["signed_rel_err_by_difference"][str(k)] for k in kx]), "o", color=hstyle.CAT[2], ms=3.5,
        label="one copy, 0.75 of the size")
ax.axhline(1.0, color=hstyle.INK2, lw=0.8)
ax.set_ylim(0.2, 2.3)
ax.set_xlabel("difference in stopping time (steps)")
ax.set_ylabel("predicted / measured")
ax.set_title("Peak heights: the far peaks come out too low")
ax.legend(loc="upper right", fontsize=8)
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m04c_joint_law.png")
print(f"total {time.time() - t0:.0f} s")
