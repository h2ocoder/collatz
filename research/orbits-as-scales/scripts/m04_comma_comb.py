"""M4 - The comma comb: total stopping times of same-size integers.

For n with sigma(n) = k Terras steps to 1, o of them odd,
        n * 3^o / 2^k * prod(1 + 1/(3x)) = 1     (product over the odd x on the orbit)
so      k - o*theta - log2(n) = delta(n) := log2 Res(n) >= 0,
where Res(n) = 2^k / (3^o n) is Roosendaal's residue.  In pitch language k
octaves down and o fifths up take n to 1 except for a detuning delta(n).
Roosendaal's strong residue conjecture: Res(n) <= Res(993) = 1.2531..., i.e.
0 <= delta <= 0.32555.

Consequences tested here
  A. delta is confined to [0, 0.32555] for n < 2^28 and has a fixed, lumpy density f.
  B. At a fixed size L = log2 n, (k, o) must be a lattice point of the strip
     0 <= k - o*theta - L <= 0.32555: the possible total stopping times form a
     cut-and-project comb with gaps 3, 5, 8 only.
  C. Two integers of the same size can differ in total stopping time only by k
     with |k - s*theta| < 0.32555 for some s: the "comma numbers"
     0, 3, 5, 8, 11, 13, 16, 19, ...; the commonest are the best commas.
  D. Law without free parameters:  P(delta_o = s) = Normal(s; 0, 2 Var o) * A(k_s - s*theta),
     A = autocorrelation of the density f of delta.
  E. Diffraction: the Fourier transform of the histogram of sigma at fixed size
     has peaks at multiples of log_3(2) with intensity |fhat(j log_3 2)|^2.
  F. The same comb for the mirror map 3x-1 (sign control).
"""
from __future__ import annotations

import math
import time

import numpy as np

import mlib
from mlib import THETA

hstyle = mlib.hstyle
import matplotlib.pyplot as plt  # noqa: E402

NB = 28
t0 = time.time()
sig, odd = mlib.load_tables(NB)
N = 1 << NB
J = {"NB": NB}
DMAX = math.log2(2 ** 61 / (3 ** 32 * 993))        # log2 Res(993)
J["delta_max_roosendaal"] = DMAX
print(f"log2 Res(993) = {DMAX:.9f}   Res(993) = {2**DMAX:.12f}")

# ------------------------------------------------------------------ A residue
best, arg, lowest = -1.0, 0, 9.0
BW = 0.0005
NBIN = int(round(0.34 / BW))
fh_top = np.zeros(NBIN)
fh_mid = np.zeros(NBIN)
for lo in range(1, N, 1 << 24):
    idx = np.arange(lo, min(N, lo + (1 << 24)), dtype=np.int64)
    d = sig[idx] - odd[idx] * THETA - np.log2(idx)
    i = int(d.argmax())
    if d[i] > best:
        best, arg = float(d[i]), int(idx[i])
    lowest = min(lowest, float(d.min()))
    if lo >= (1 << 27):
        sel = (idx & 1) == 1
        fh_top += np.histogram(d[sel], bins=NBIN, range=(0, 0.34))[0]
    if (1 << 20) <= lo < (1 << 24) or lo == 1:
        sel = ((idx & 1) == 1) & (idx >= (1 << 20)) & (idx < (1 << 24))
        fh_mid += np.histogram(d[sel], bins=NBIN, range=(0, 0.34))[0]
f_top = fh_top / fh_top.sum() / BW          # density of delta, odd n in [2^27, 2^28)
f_mid = fh_mid / fh_mid.sum() / BW
J["delta_max_found"] = best
J["delta_argmax"] = arg
J["delta_min_found"] = lowest
J["residue_bound_holds"] = bool(best <= DMAX + 1e-9)
grid = (np.arange(NBIN) + 0.5) * BW
J["delta_mean"] = float((f_top * grid).sum() * BW)
J["delta_sd"] = float(math.sqrt((f_top * grid ** 2).sum() * BW - J["delta_mean"] ** 2))
J["delta_mass_below_0.02"] = float(f_top[grid < 0.02].sum() * BW)
J["delta_mass_below_0.093"] = float(f_top[grid < 0.093].sum() * BW)
J["f_L1_between_sizes"] = float(np.abs(f_top - f_mid).sum() * BW)
print(f"delta in [{lowest:.6f}, {best:.6f}] (max at n = {arg}); bound holds: {J['residue_bound_holds']}")
print(f"mean {J['delta_mean']:.4f} sd {J['delta_sd']:.4f}; mass below 0.02: {J['delta_mass_below_0.02']:.4f}; "
      f"below 0.093: {J['delta_mass_below_0.093']:.4f}; L1(f at 2^27..28, f at 2^20..24) = {J['f_L1_between_sizes']:.4f}")

# autocorrelation A(kappa) of f
A = np.correlate(f_top, f_top, mode="full") * BW       # lag index NBIN-1 = 0
lagA = (np.arange(A.size) - (NBIN - 1)) * BW
J["A0"] = float(A[NBIN - 1])


def A_at(kappa):
    return float(np.interp(kappa, lagA, A, left=0.0, right=0.0))


# ------------------------------------------------------------------ B comb at fixed size
def admissible(L, kmin, kmax, dmax=DMAX):
    """total stopping times k allowed at size L: some o with 0 <= k - o*theta - L <= dmax."""
    out = []
    for k in range(kmin, kmax + 1):
        o = math.floor((k - L) / THETA)
        if o >= 0 and 0 <= k - o * THETA - L <= dmax:
            out.append(k)
    return out


gapcount = {}
for L in (20.0, 27.0, 27.31, 64.5, 200.123, 1000.7):
    ks = admissible(L, int(L), int(L) + 200000)
    g, c = np.unique(np.diff(ks), return_counts=True)
    gapcount[str(L)] = {int(a): int(b) for a, b in zip(g, c)}
J["admissible_gaps"] = gapcount
J["admissible_fraction_theory"] = DMAX / THETA
print("gaps between admissible total stopping times:", gapcount["27.0"], " fraction admissible:",
      round(DMAX / THETA, 4))

NW = 64
WREL = 2.0 ** -10
KMAX = 700
SMAX = 110
hist_k = np.zeros((NW, KMAX))
hist_o = np.zeros((NW, KMAX))
var_o, var_k, mean_k = [], [], []
occupied, predicted, outside = [], [], 0
gap_obs = {}
for w in range(NW):
    a = int(round((1 << 27) * 2.0 ** (w / NW)))
    b = int(a * (1 + WREL))
    idx = np.arange(a, b, dtype=np.int64)
    k = sig[idx].astype(np.int64)
    o = odd[idx].astype(np.int64)
    hist_k[w] = np.bincount(k, minlength=KMAX)[:KMAX]
    hist_o[w] = np.bincount(o, minlength=KMAX)[:KMAX]
    var_o.append(o.var())
    var_k.append(k.var())
    mean_k.append(k.mean())
    L = math.log2(a)
    adm = set(admissible(L, int(L), KMAX)) | set(admissible(L + math.log2(1 + WREL), int(L), KMAX))
    occ = np.unique(k)
    outside += int(sum(1 for v in occ if int(v) not in adm))
    occupied.append(len(occ))
    predicted.append(len([v for v in adm if occ.min() <= v <= occ.max()]))
    g, c = np.unique(np.diff(occ), return_counts=True)
    for gg, cc in zip(g, c):
        gap_obs[int(gg)] = gap_obs.get(int(gg), 0) + int(cc)
J["windows"] = {"count": NW, "relative_width": WREL, "mean_sigma": float(np.mean(mean_k)),
                "var_sigma": float(np.mean(var_k)), "var_odd": float(np.mean(var_o)),
                "occupied_values_mean": float(np.mean(occupied)),
                "admissible_values_in_range_mean": float(np.mean(predicted)),
                "occupied_outside_admissible": outside, "observed_gaps": gap_obs}
print(f"{NW} windows of relative width 2^-10 in [2^27, 2^28): mean sigma {np.mean(mean_k):.1f}, var {np.mean(var_k):.0f}; "
      f"occupied values {np.mean(occupied):.1f} of {np.mean(predicted):.1f} admissible in the same range; "
      f"outside the admissible set: {outside}")

# ------------------------------------------------------------------ C pair differences
pk = hist_k / hist_k.sum(axis=1, keepdims=True)
po = hist_o / hist_o.sum(axis=1, keepdims=True)
Pdk = np.zeros(2 * KMAX - 1)
Pdo = np.zeros(2 * KMAX - 1)
for w in range(NW):
    Pdk += np.correlate(pk[w], pk[w], mode="full")
    Pdo += np.correlate(po[w], po[w], mode="full")
Pdk /= NW
Pdo /= NW
lag = np.arange(-(KMAX - 1), KMAX)


def Pk(k):
    return float(Pdk[k + KMAX - 1])


def Po(s):
    return float(Pdo[s + KMAX - 1])


NAMES = {(0, 0): "unison", (3, 2): "whole tone 9/8", (5, 3): "minor third 32/27", (8, 5): "limma 256/243",
         (11, 7): "apotome 2187/2048", (13, 8): "", (16, 10): "", (19, 12): "Pythagorean comma",
         (27, 17): "", (38, 24): "two commas", (46, 29): "", (57, 36): "three commas",
         (65, 41): "41-fifths comma", (84, 53): "Mercator's comma", (103, 65): "Mercator + Pythagorean"}
table = []
for s in range(0, SMAX + 1):
    k = round(s * THETA)
    kap = k - s * THETA
    if abs(kap) >= DMAX:
        continue
    table.append({"k": k, "s": s, "collatz_steps": k + s, "kappa_bits": kap, "cents": 1200 * kap,
                  "P_plus": Pk(k), "P_minus": Pk(-k), "P_odd_diff": Po(s), "name": NAMES.get((k, s), "")})
mass_comma = sum(r["P_plus"] + (r["P_minus"] if r["k"] else 0.0) for r in table)
J["comma_table"] = table
J["mass_on_comma_numbers_k_le_%d" % round(SMAX * THETA)] = mass_comma
allowed_k = {r["k"] for r in table}
forbidden_mass = sum(Pk(k) + Pk(-k) for k in range(1, round(SMAX * THETA)) if k not in allowed_k)
J["mass_on_forbidden_differences"] = forbidden_mass
J["P_equal"] = Pk(0)
top = sorted(table, key=lambda r: -r["P_plus"])[:14]
print("commonest differences of total stopping time (Terras steps k; s fifths; k+s Collatz steps):")
for r in top:
    print(f"   k={r['k']:4d} s={r['s']:3d} steps={r['collatz_steps']:4d}  {r['cents']:+7.2f} cents  "
          f"P(+k)={r['P_plus']:.4f} P(-k)={r['P_minus']:.4f}  {r['name']}")
print(f"mass on comma numbers: {mass_comma:.6f}; mass on other differences below {round(SMAX*THETA)}: {forbidden_mass:.2e}")

# ------------------------------------------------------------------ D the law
# Single number:  P(o) = h(o) * f(delta_o),  h = smooth envelope of the odd count,
# delta_o = k_o - o*theta - L the detuning that the lattice forces on o at size L.
# Pair:           P(delta_o = s) = (h*h)(s) * A(kappa_s).
# h is estimated by smoothing the histogram of o (no fit to the pair data).
def smooth(v, sd):
    r = int(4 * sd)
    ker = np.exp(-0.5 * (np.arange(-r, r + 1) / sd) ** 2)
    ker /= ker.sum()
    return np.convolve(v, ker, mode="same")


SD_ENV = 9.0
hh = np.zeros(2 * KMAX - 1)
DB = 0.005
nb = int(round(0.33 / DB)) + 1
num = np.zeros(nb)
den = np.zeros(nb)
for w in range(NW):
    hw = smooth(po[w], SD_ENV)
    hw /= hw.sum()
    hh += np.correlate(hw, hw, mode="full")
    a = int(round((1 << 27) * 2.0 ** (w / NW)))
    Lc = math.log2(a) + 0.5 * math.log2(1 + WREL)
    for o in np.nonzero(hw > 1e-7)[0]:
        k = math.ceil(o * THETA + Lc)
        d_o = k - o * THETA - Lc
        if d_o <= DMAX + 0.002:
            b = min(nb - 1, int(d_o / DB))
            num[b] += po[w][o]
            den[b] += hw[o]
hh /= NW
single_obs = np.where(den > 0, num / np.maximum(den, 1e-300), 0.0)
f_coarse = np.array([f_top[(grid >= i * DB) & (grid < (i + 1) * DB)].mean() if ((grid >= i * DB) & (grid < (i + 1) * DB)).any() else 0.0
                     for i in range(nb)])
ok = den > 0
r_single = float(np.corrcoef(single_obs[ok], f_coarse[ok])[0, 1])
J["single_law"] = {"bin": DB, "observed": single_obs.tolist(), "f": f_coarse.tolist(), "corr": r_single,
                   "envelope_sd": SD_ENV}

rows = []
for s in range(-SMAX, SMAX + 1):
    k = round(s * THETA)
    kap = k - s * THETA
    if abs(kap) >= DMAX:
        continue
    env = float(hh[s + KMAX - 1])
    rows.append({"s": s, "k": k, "kappa": kap, "P": Po(s), "envelope": env, "ratio": Po(s) / env,
                 "A": A_at(kap), "P_model": env * A_at(kap)})
obs = np.array([r["ratio"] for r in rows])
pred = np.array([r["A"] for r in rows])
ss_res = float(((obs - pred) ** 2).sum())
ss_tot = float(((obs - obs.mean()) ** 2).sum())
core = [r for r in rows if abs(r["s"]) <= 60 and r["A"] > 1.0]
J["law"] = {"rows": rows, "R2": 1 - ss_res / ss_tot,
            "corr": float(np.corrcoef(obs, pred)[0, 1]),
            "mean_abs_rel_err_core": float(np.mean([abs(r["ratio"] - r["A"]) / r["A"] for r in core])),
            "P_equal_predicted": float(hh[KMAX - 1]) * A_at(0.0),
            "P19_predicted": float(hh[12 + KMAX - 1]) * A_at(19 - 12 * THETA),
            "P84_predicted": float(hh[53 + KMAX - 1]) * A_at(84 - 53 * THETA)}
print(f"single-number law P(o) = h(o) f(delta_o): correlation of P(o)/h(o) with f, in bins of {DB}: {r_single:.4f}")
print(f"pair law P(s) = (h*h)(s) A(kappa_s): R^2 = {J['law']['R2']:.4f}, corr {J['law']['corr']:.4f}; "
      f"mean |rel err| (|s|<=60, A>1) = {J['law']['mean_abs_rel_err_core']:.3f}")
print(f"   P(equal): predicted {J['law']['P_equal_predicted']:.4f}, measured {Pk(0):.4f};  "
      f"P(19): predicted {J['law']['P19_predicted']:.4f}, measured {Pk(19):.4f};  "
      f"P(84): predicted {J['law']['P84_predicted']:.4f}, measured {Pk(84):.4f}")

# ------------------------------------------------------------------ E diffraction
xi = np.linspace(0, 0.5, 5001)
kk = np.arange(KMAX)
power = np.zeros_like(xi)
for w in range(NW):
    ph = np.exp(-2j * np.pi * np.outer(xi, kk)) @ pk[w]
    power += np.abs(ph) ** 2
power /= NW
bragg = []
for j in range(1, 13):
    x0 = (j / THETA) % 1.0
    x0 = min(x0, 1 - x0)
    fhat = (f_top * np.exp(-2j * np.pi * (j / THETA) * grid)).sum() * BW
    ph0 = np.exp(-2j * np.pi * x0 * kk)
    here = float(np.mean([abs(ph0 @ pk[w]) ** 2 for w in range(NW)]))
    bragg.append({"j": j, "xi": x0, "predicted": float(abs(fhat) ** 2), "measured_peak": here})
J["bragg"] = bragg
print("diffraction peaks at j*log3(2) mod 1:", [(b["j"], round(b["xi"], 4), round(b["predicted"], 3), round(b["measured_peak"], 3)) for b in bragg])

# ------------------------------------------------------------------ F mirror map
sgm, odm, enm = mlib.minus_tables(1 << 25)
mm = np.arange(1 << 24, 1 << 25, dtype=np.int64)
dm = sgm[mm] - odm[mm] * THETA - np.log2(mm / enm[mm])
J["minus"] = {}
for c, members in ((1, (1,)), (5, (5, 7, 10)), (17, (17, 25, 37, 55, 82, 41, 61, 91, 136, 68, 34))):
    sel = np.isin(enm[mm], members)
    J["minus"][str(c)] = {"share": float(sel.mean()), "delta_min": float(dm[sel].min()), "delta_max": float(dm[sel].max())}
a = 1 << 24
idx = np.arange(a, int(a * (1 + 2.0 ** -7)), dtype=np.int64)
sel = enm[idx] == 1
km = np.bincount(sgm[idx][sel].astype(np.int64), minlength=KMAX)[:KMAX].astype(float)
km /= km.sum()
Pm = np.correlate(km, km, mode="full")
topm = sorted(((int(l), float(p)) for l, p in zip(lag, Pm) if 0 <= l <= 140), key=lambda t: -t[1])[:10]
J["minus"]["top_differences_basin_of_1"] = topm
print("3x-1: basins and residue ranges:", {k: {a_: round(b_, 4) for a_, b_ in v.items()} for k, v in J["minus"].items() if k in ("1", "5", "17")})
print("3x-1, basin of 1: commonest differences:", [(l, round(p, 4)) for l, p in topm])

mlib.save_json("m04_comma_comb", J)

# ------------------------------------------------------------------ figure
hstyle.apply()
fig = plt.figure(figsize=(13.2, 12.2))
gs = fig.add_gridspec(3, 2, height_ratios=[1.15, 1.0, 1.0], hspace=0.36, wspace=0.2)

# (1) the lattice picture
ax = fig.add_subplot(gs[0, 0])
x0, x1, y0, y1 = 20.0, 21.6, 60, 150
idx = np.arange(int(2 ** x0), int(2 ** x1), dtype=np.int64)
xs = np.log2(idx)
H, xe, ye = np.histogram2d(xs, sig[idx], bins=[800, y1 - y0], range=[[x0, x1], [y0 - 0.5, y1 - 0.5]])
ax.imshow(np.log1p(H.T), origin="lower", aspect="auto", extent=[x0, x1, y0 - 0.5, y1 - 0.5], cmap=hstyle.SEQ0)
hstyle.image_axes(ax)
ax.set_xticks([20, 20.4, 20.8, 21.2, 21.6])
ax.set_yticks(range(y0, y1 + 1, 19))
ax.tick_params(length=3)
ax.set_xlabel("log2 n")
ax.set_ylabel("total stopping time (ticks every 19)")
ax.set_title("Every dash is one lattice point (octaves k, fifths o)")

# (2) comb at fixed size
ax = fig.add_subplot(gs[0, 1])
w0 = 0
kv = np.nonzero(pk[w0])[0]
ax.vlines(kv, 0, pk[w0][kv], color=hstyle.BLUE, lw=1.4)
Lw = math.log2((1 << 27))
adm = admissible(Lw, 40, 330)
ax.plot(adm, [-0.004] * len(adm), "|", color=hstyle.INK2, ms=5, mew=0.8)
ax.set_xlim(40, 330)
big = [int(v) for v in kv if pk[w0][v] > 0.06]
for a_, b_ in zip(big[:-1], big[1:]):
    if b_ - a_ == 19:
        yy = min(pk[w0][a_], pk[w0][b_]) * 0.5
        ax.annotate("", (b_, yy), (a_, yy), arrowprops=dict(arrowstyle="<->", color=hstyle.INK2, lw=0.8))
        ax.annotate("19", ((a_ + b_) / 2, yy), textcoords="offset points", xytext=(0, 3), ha="center", fontsize=8, color=hstyle.INK2)
        break
ax.set_xlabel("total stopping time, n within 0.1% of 2^27 (grey ticks: allowed values)")
ax.set_ylabel("share of the integers")
ax.set_title("At one size only a comb of stopping times occurs")

# (3) pair differences
ax = fig.add_subplot(gs[1, 0])
ks = np.arange(-125, 126)
ax.vlines(ks, 0, [Pk(int(k)) for k in ks], color=hstyle.BLUE, lw=1.6)
for k, lab in ((19, "19\nPythagorean\ncomma"), (38, "38"), (57, "57"), (84, "84\nMercator"), (8, "8\nlimma"),
               (27, "27"), (46, "46"), (65, "65"), (103, "103")):
    ax.annotate(lab, (k, Pk(k)), textcoords="offset points", xytext=(0, 3), ha="center", fontsize=7.5, color=hstyle.INK)
ax.annotate("0", (0, Pk(0)), textcoords="offset points", xytext=(0, 3), ha="center", fontsize=7.5)
ax.set_xlim(-128, 128)
ax.set_ylim(0, Pk(0) * 1.32)
ax.set_xlabel("difference of total stopping times (Terras steps)")
ax.set_ylabel("probability")
ax.set_title("Two same-size integers differ by a comma number, or not at all")

# (4) residue density
ax = fig.add_subplot(gs[1, 1])
ax.fill_between(grid, f_top, step="mid", color=hstyle.BLUE, alpha=0.9, lw=0)
ax.set_xlim(0, 0.34)
ax.set_xlabel("detuning delta = log2 Res(n), in octaves")
ax.set_ylabel("density")
ax.axvline(DMAX, color=hstyle.INK2, lw=0.8, ls="--")
ax.annotate("n = 993", (DMAX, ax.get_ylim()[1] * 0.9), textcoords="offset points", xytext=(-4, 0), ha="right", fontsize=8, color=hstyle.INK2)
ax.annotate("orbits through 5", (0.0931, ax.get_ylim()[1] * 0.75), textcoords="offset points", xytext=(4, 0), fontsize=8, color=hstyle.INK2)
ax.axvline(math.log2(16 / 15), color=hstyle.INK2, lw=0.8, ls="--")
ax.set_title("The detuning of an orbit (Roosendaal's residue)")

# (5) the law
ax = fig.add_subplot(gs[2, 0])
ax.plot(lagA, A, "-", color=hstyle.INK2, lw=1.2, label="A(kappa): autocorrelation of the detuning density")
core = [r for r in rows if abs(r["s"]) <= 80]
ax.plot([r["kappa"] for r in core], [r["ratio"] for r in core], "o", color=hstyle.BLUE, ms=4,
        label="measured peak height / smooth envelope")
ax.set_xlim(-0.34, 0.34)
ax.set_xlabel("size of the comma, k - s·theta (octaves)")
ax.set_title("One curve explains every peak")
ax.legend(fontsize=8, loc="upper right")

# (6) diffraction
ax = fig.add_subplot(gs[2, 1])
ax.plot(xi, power, "-", color=hstyle.BLUE, lw=1.0)
for b in bragg[:9]:
    ax.plot([b["xi"]], [b["predicted"]], "o", mfc="none", mec=hstyle.ORANGE, ms=7, mew=1.3)
    ax.annotate(str(b["j"]), (b["xi"], b["predicted"]), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=8)
ax.set_xlim(0, 0.5)
ax.set_ylim(0, 1.05)
ax.set_xlabel("frequency (cycles per step); circles: prediction at j·log3(2) mod 1")
ax.set_ylabel("power of the stopping-time histogram")
ax.set_title("Diffraction pattern: peaks at multiples of log3(2)")
hstyle.save(fig, mlib.RESULTS / "m04_comma_comb.png")
print(f"done in {time.time()-t0:.0f}s")
