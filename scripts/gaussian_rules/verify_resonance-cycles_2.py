"""Skeptic verification of the 'resonance-cycles' claim (a): Fourier coefficients of the square-lattice tongue count
c(theta4) (dirichlet_square.py section (a), fourier_tail.py).

Checks, each from code run in this file (nothing transcribed):
  1. Independent SCALAR re-implementation of the tongue model from its stated definition (resonance_analyse.py
     docstring: delta_e = 2 sin(pi ||e theta|| / 4), disc window n_e = (1 - exp(-R^2 delta^2/(e kappa^2)))/(4 e delta^2),
     exclusion by 4e points per class out of (2R+1)^2, E = 3000, kappa^2 = 1/6, R = 60), compared with the cached
     4096 grid at ALL 4096 points (the builder checked only 512) and with the cached 262144 grid at random points.
  2. Fourier convention: brute-force DFT with the half-cell phase at a few m; realness; c_m = c_{-m}.
  3. Aliasing: c_m(4096) - c_m(262144) explained by sum_j (-1)^j a_{m + 4096 j} (half-offset grid); which of the
     claimed numbers come from the aliased 4096 grid (dyadic means to [1024,2047], slopes on [16..512, 2000]).
  4. Re-measured numbers: c_0 on 4096 / 262144 / 1048576 grids (midpoint-rule convergence), c(0) and the signed sum,
     plateau c_1..c_12, dyadic means and log-log slopes on BOTH grids, sum |c_m| (and the alias-corrected tail
     beyond 32767), largest |c_m| in [13, 2000], 7-smooth / divisor-count enrichment.
  5. Kink law: theta* from 4 n_1(theta*) = NWIN (bisection), slope jump J from one-sided finite differences of
     the scalar model and from the first-order formula J = -u_1'(theta*) * sum_{e>=2} n_e(theta*) (u_1 = 4 n_1/NWIN),
     A_pred = J/(2 pi^2) vs least-squares A on several bands, free-frequency scan around theta*.
  6. Other kinks: second differences x G on the 262144 grid, clustered, with the kink at theta* and at 1 - theta*;
     are there kinks near other rationals (1/2, 1/3, 1/4) that would add other cosines to the tail?
  7. E-cutoff dependence: c_0 and c_m for E = 1500 / 3000 / 6000 on the 4096 grid (the claimed c_0 is an E = 3000 number).
  8. theta* ratio square/hex vs the leading-order 1/sqrt(NWIN) scaling (exactly 2/3) and the hex reference numbers
     (c_0, A, theta*, sum|c_m|, slopes) read from the hex artifacts (item3a_results.json, verify_item3a_decay.json).
Writes verify_resonance-cycles_2.log / .json / .png.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_resonance-cycles_2.py
"""
import os, sys, json, math, time
import numpy as np
import sympy
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
HEXDIR = os.path.join(os.path.dirname(os.path.dirname(HERE)), "scripts", "bounce", "langlands_loop")
if not os.path.isdir(HEXDIR): HEXDIR = os.path.join(os.path.dirname(HERE), "bounce", "langlands_loop")
SCRATCH = os.environ.get("CLAUDE_SCRATCH", HERE)
R = 60; NWIN = (2 * R + 1) ** 2; K2 = 1.0 / 6.0; KAPPA = math.sqrt(K2); E = 3000
TAG = "verify_resonance-cycles_2"
LOG = os.path.join(HERE, TAG + ".log"); _f = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _f.write(s + "\n"); _f.flush()
out = {}


# ----------------------------------------------------------------------------------------------- 1. independent model
def model_scalar(theta, E=E, k2=K2, exclusion=True):
    """Scalar, from the definition. ||x|| = distance to the nearest integer."""
    tot = 0.0; used = 0.0
    for e in range(1, E + 1):
        x = e * theta; frac = abs(x - math.floor(x + 0.5))
        s = math.sin(math.pi * frac / 4.0); d2 = 4.0 * s * s
        if d2 < 1e-24: raw = R * R / (4.0 * e * e * k2)
        else: raw = (1.0 - math.exp(-R * R * d2 / (e * k2))) / (4.0 * e * d2)
        if exclusion:
            raw *= max(0.0, 1.0 - used); used = min(1.0, used + 4.0 * e * raw / NWIN)
        tot += raw
    return tot


def model_vec2(theta, E=E, k2=K2):
    """Second, algebraically different vectorised form: delta^2 = 2 (1 - cos(pi ||e theta|| / 2))."""
    theta = np.asarray(theta, float); tot = np.zeros_like(theta); used = np.zeros_like(theta)
    for e in range(1, E + 1):
        x = e * theta; frac = np.abs(x - np.floor(x + 0.5)); d2 = 2.0 * (1.0 - np.cos(np.pi * frac / 2.0))
        tiny = d2 < 1e-24; d2s = np.where(tiny, 1.0, d2)
        raw = np.where(tiny, R * R / (4.0 * e * e * k2), (1.0 - np.exp(-R * R * d2s / (e * k2))) / (4.0 * e * d2s))
        raw = raw * np.maximum(0.0, 1.0 - used); used = np.minimum(1.0, used + 4.0 * e * raw / NWIN); tot = tot + raw
    return tot


def n_e_terms(theta, E=E, k2=K2):
    """Unexcluded terms n_e(theta), e = 1..E (scalar)."""
    res = np.empty(E)
    for e in range(1, E + 1):
        x = e * theta; frac = abs(x - math.floor(x + 0.5)); s = math.sin(math.pi * frac / 4.0); d2 = 4.0 * s * s
        res[e - 1] = R * R / (4.0 * e * e * k2) if d2 < 1e-24 else (1.0 - math.exp(-R * R * d2 / (e * k2))) / (4.0 * e * d2)
    return res


def coeffs(cg):
    """c_m = (1/G) sum_k c(theta_k) e^{-2 pi i m theta_k}, theta_k = (k + 1/2)/G; returns the complex array."""
    G = len(cg); F = np.fft.fft(cg) / G; m = np.arange(G); return F * np.exp(-1j * np.pi * m / G)


def fitslope(m, y):
    return float(np.polyfit(np.log(np.asarray(m, float)), np.log(np.asarray(y, float)), 1)[0])


def dyadic(absc, mmax):
    rows = []; lo = 1
    while lo <= mmax:
        hi = min(2 * lo - 1, mmax); seg = absc[lo:hi + 1]; rows.append((lo, hi, float(seg.mean()), float(np.median(seg)), float(seg.max()))); lo *= 2
    return rows


t_all = time.time()
log("== 1. independent scalar model vs the cached grids ==")
d4 = np.load(os.path.join(HERE, "gauss_model_grid.npz")); grid4, cg4 = d4["grid"], d4["cg"]
dB = np.load(os.path.join(HERE, "gauss_model_grid_262144.npz")); gridB, cgB = dB["grid"], dB["cg"]; GB = len(cgB); G4 = len(cg4)
log("  cached 4096 grid metadata: kappa = %.12f (sqrt(1/6) = %.12f), R = %d, E = %d, window = %s, exclusion = %s" % (float(d4["kappa"]), KAPPA, int(d4["R"]), int(d4["E"]), str(d4["window"]), bool(d4["exclusion"])))
assert abs(float(d4["kappa"]) - KAPPA) < 1e-15 and int(d4["R"]) == R and int(d4["E"]) == E
t0 = time.time(); sc4 = np.array([model_scalar(t) for t in grid4]); dt = time.time() - t0
dev4 = np.abs(sc4 - cg4); out["scalar_vs_cached4096"] = dict(max_abs=float(dev4.max()), max_rel=float((dev4 / cg4).max()), n=int(G4), seconds=dt)
log("  scalar model at ALL %d grid points: max |diff| = %.3e, max rel = %.3e (%.0f s)" % (G4, dev4.max(), (dev4 / cg4).max(), dt))
rng = np.random.default_rng(20261003); idx = rng.choice(GB, 300, replace=False)
scB = np.array([model_scalar(t) for t in gridB[idx]]); devB = np.abs(scB - cgB[idx])
out["scalar_vs_cached262144"] = dict(max_abs=float(devB.max()), max_rel=float((devB / cgB[idx]).max()), n=300)
log("  scalar model at 300 random points of the 262144 grid: max |diff| = %.3e, max rel = %.3e" % (devB.max(), (devB / cgB[idx]).max()))
v2 = model_vec2(grid4); out["vec2_vs_cached4096_max_abs"] = float(np.abs(v2 - cg4).max())
log("  second vectorised form (cos) on the 4096 grid: max |diff| = %.3e" % np.abs(v2 - cg4).max())
# the exact grid theta_k = (k+1/2)/G
out["grid_is_half_offset"] = bool(np.allclose(grid4, (np.arange(G4) + 0.5) / G4) and np.allclose(gridB, (np.arange(GB) + 0.5) / GB))
log("  grids are theta_k = (k + 1/2)/G: %s ; c range 4096 [%.2f, %.2f], 262144 [%.2f, %.2f]" % (out["grid_is_half_offset"], cg4.min(), cg4.max(), cgB.min(), cgB.max()))

# ----------------------------------------------------------------------------------------------- 2. Fourier convention
log("== 2. Fourier convention ==")
C4 = coeffs(cg4); CB = coeffs(cgB); a4 = C4.real; aB = CB.real
out["max_imag"] = dict(g4096=float(np.abs(C4.imag).max()), g262144=float(np.abs(CB.imag).max()))
log("  max |Im c_m|: %.2e (4096), %.2e (262144)  [c even => real]" % (out["max_imag"]["g4096"], out["max_imag"]["g262144"]))
bf = {}
for m in (0, 1, 2, 6, 12, 18, 100, 1000):
    v = np.mean(cg4 * np.exp(-2j * np.pi * m * grid4)); bf[m] = (float(v.real), float(v.imag), float(a4[m]))
log("  brute-force (1/G) sum c(theta_k) e^{-2 pi i m theta_k} on the 4096 grid vs FFT: " + " ; ".join("m=%d: %.6f%+.1ei vs %.6f" % (m, v[0], v[1], v[2]) for m, v in bf.items()))
out["bruteforce"] = {str(m): v for m, v in bf.items()}
out["symmetry_c_m_plus_c_G-m"] = float(np.abs(a4[1:G4 // 2] + a4[G4 - 1:G4 // 2:-1]).max())
log("  half-offset grid: computed c_{G-m} = -c_m (alias sign (-1)^j): max |c_m + c_{G-m}| = %.2e" % out["symmetry_c_m_plus_c_G-m"])
# divisor support: the e-th tongue term is 1/e-periodic, so WITHOUT exclusion it feeds only c_m with e | m
def term_e(theta, e, k2=K2):
    theta = np.asarray(theta, float); x = e * theta; frac = np.abs(x - np.floor(x + 0.5)); d2 = 2.0 * (1.0 - np.cos(np.pi * frac / 2.0))
    tiny = d2 < 1e-24; d2s = np.where(tiny, 1.0, d2)
    return np.where(tiny, R * R / (4.0 * e * e * k2), (1.0 - np.exp(-R * R * d2s / (e * k2))) / (4.0 * e * d2s))
noex = np.zeros(G4); per_e = {}
for e in range(1, E + 1):
    te = term_e(grid4, e); noex += te
    if e <= 12: per_e[e] = coeffs(te).real
cnoex = coeffs(noex).real
div_ok = max(float(np.abs(per_e[e][[m for m in range(1, 2001) if m % e]]).max()) for e in range(2, 13))
log("  exclusion-free model: per-term coefficients c^(e)_m vanish unless e | m: max |c^(e)_m| over e <= 12, e not | m, m <= 2000: %.1e ; c^(e)_e for e = 1..12: %s"
    % (div_ok, " ".join("%.1f" % per_e[e][e] for e in range(1, 13))))
log("  exclusion-free c_m, m = 0..24: " + " ".join("%.1f" % v for v in cnoex[:25]))
log("  with exclusion  c_m, m = 0..24: " + " ".join("%.1f" % v for v in a4[:25]))
out["divisor_support"] = dict(max_offdivisor=div_ok, c_e_e=[float(per_e[e][e]) for e in range(1, 13)], c_noexcl_0_24=[float(v) for v in cnoex[:25]], c_excl_0_24=[float(v) for v in a4[:25]])

# ----------------------------------------------------------------------------------------------- 3. aliasing
log("== 3. aliasing of the 4096 grid ==")
# half-offset grid: computed c_m(G) = sum_j (-1)^j a_{m + jG}; use the 262144 coefficients as 'a' (a_{-n} = a_n)
def alias_pred(m, G, a, J=6):
    s = 0.0
    for j in range(-J, J + 1):
        n = abs(m + j * G)
        if n < len(a) // 2: s += (-1) ** j * a[n]
    return s
mm = np.arange(1, 2001); pred = np.array([alias_pred(m, G4, aB) for m in mm]); resid = a4[1:2001] - pred
raw_diff = np.abs(a4[1:2001] - aB[1:2001])
out["alias"] = dict(max_raw_diff_m_le_2000=float(raw_diff.max()), max_resid_after_alias_correction=float(np.abs(resid).max()),
                    rel_alias_err_gt_10pct_first_m=int(np.argmax(raw_diff / np.abs(aB[1:2001]) > 0.1) + 1) if np.any(raw_diff / np.abs(aB[1:2001]) > 0.1) else None,
                    frac_m_le_2000_rel_err_gt_10pct=float(np.mean(raw_diff / np.abs(aB[1:2001]) > 0.1)))
log("  max |c_m(4096) - c_m(262144)|, m <= 2000: %.3e ; after the (-1)^j a_{m+4096j} alias correction: %.3e" % (raw_diff.max(), np.abs(resid).max()))
log("  first m with relative aliasing error > 10%%: %s ; fraction of m <= 2000 with rel err > 10%%: %.3f" % (out["alias"]["rel_alias_err_gt_10pct_first_m"], out["alias"]["frac_m_le_2000_rel_err_gt_10pct"]))
for lo, hi in ((512, 1023), (1024, 2047)):
    seg = slice(lo, hi + 1); r = np.abs(a4[seg] - aB[seg]).mean() / np.abs(aB[seg]).mean()
    log("  band [%d,%d]: mean |alias error| / mean |c_m| = %.2f" % (lo, hi, r)); out["alias"]["band_%d_%d_err_ratio" % (lo, hi)] = float(r)

# ----------------------------------------------------------------------------------------------- 4. numbers
log("== 4. re-measured numbers ==")
c0_formula = R * R / (4 * K2)
g1m = os.path.join(SCRATCH, "verify_rc2_grid_1048576.npz")
if os.path.exists(g1m): cg1m = np.load(g1m)["cg"]; dt = 0.0
else:
    t0 = time.time(); G1 = 1048576; cg1m = model_vec2((np.arange(G1) + 0.5) / G1); dt = time.time() - t0
    try: np.savez(g1m, cg=cg1m)
    except Exception: pass
c0_1m = float(cg1m.mean())
out["c0"] = dict(g4096=float(a4[0]), g262144=float(aB[0]), g1048576=c0_1m, richardson=float(c0_1m + (c0_1m - aB[0]) / 15.0),
                 c_at_0_formula=c0_formula, c_first_gridpoint_262144=float(cgB[0]), signed_sum_262144=float(aB[0] + 2 * aB[1:GB // 2].sum()), signed_sum_4096=float(a4[0] + 2 * a4[1:G4 // 2].sum()))
log("  c_0 = mean of c: %.6f (4096) %.6f (262144) %.6f (1048576, %.0f s) ; differences %.2e, %.2e (midpoint rule, h^2 => ratio 16: %.1f) ; Richardson limit %.6f"
    % (a4[0], aB[0], c0_1m, dt, a4[0] - aB[0], aB[0] - c0_1m, (a4[0] - aB[0]) / (aB[0] - c0_1m) if aB[0] != c0_1m else float("nan"), out["c0"]["richardson"]))
log("  c(0) = R^2/(4 kappa^2) = %.1f ; model_scalar(0) = %.4f ; interpolant at 0 = c_0 + 2 sum c_m = %.4f (262144) %.4f (4096)" % (c0_formula, model_scalar(0.0), out["c0"]["signed_sum_262144"], out["c0"]["signed_sum_4096"]))
log("  c_1..c_12 (262144): " + " ".join("%.1f" % v for v in aB[1:13]) + " ; (4096): " + " ".join("%.1f" % v for v in a4[1:13]))
out["c1_12"] = dict(g262144=[float(v) for v in aB[1:13]], g4096=[float(v) for v in a4[1:13]], min=float(np.abs(aB[1:13]).min()), max=float(np.abs(aB[1:13]).max()))
log("  c_13..c_40 (262144): " + " ".join("%.1f" % v for v in aB[13:41]))
abs4 = np.abs(a4); absB = np.abs(aB)
dy4 = dyadic(abs4, 2047); dyB = dyadic(absB, 32767)
out["dyadic_4096"] = dy4; out["dyadic_262144"] = dyB
log("  dyadic means |c_m|  [lo,hi]: 4096-grid / 262144-grid / ratio")
for r4, rB in zip(dy4, dyB): log("    [%5d,%5d] %10.4g  %10.4g  %.3f" % (r4[0], r4[1], r4[2], rB[2], r4[2] / rB[2]))
for rB in dyB[len(dy4):]: log("    [%5d,%5d]      -      %10.4g" % (rB[0], rB[1], rB[2]))
sl = {}
for a_, b_ in ((16, 2000), (64, 2000), (256, 2000), (512, 2000), (2000, 32767), (8000, 32767), (32768, 131071)):
    m = np.arange(a_, b_ + 1)
    sl["%d-%d" % (a_, b_)] = dict(g262144=fitslope(m, absB[a_:b_ + 1]), g4096=fitslope(m, abs4[a_:b_ + 1]) if b_ <= 2047 else None)
dx4 = [math.sqrt(r[0] * r[1]) for r in dy4[4:]]; dxB = [math.sqrt(r[0] * r[1]) for r in dyB[4:11]]
sl["dyadic_16-2047"] = dict(g4096=fitslope(dx4, [r[2] for r in dy4[4:]]), g262144=fitslope(dxB, [r[2] for r in dyB[4:11]]))
sl["dyadic_16-32767"] = dict(g262144=fitslope([math.sqrt(r[0] * r[1]) for r in dyB[4:]], [r[2] for r in dyB[4:]]))
out["slopes"] = sl
log("  log-log slopes of |c_m|  (4096 / 262144): " + " ; ".join("[%s] %s / %s" % (k, "%.3f" % v["g4096"] if v.get("g4096") is not None else "-", "%.3f" % v["g262144"]) for k, v in sl.items()))
# alias-corrected pointwise tail: the band [32768,131071] on the 262144 grid is the (-1)^j alias-cancelled region; estimate the true tail from A
S2000 = float(abs4[1:2001].sum()); S2000B = float(absB[1:2001].sum()); S32767 = float(absB[1:32768].sum()); S131071 = float(absB[1:GB // 2].sum())
out["sum_abs"] = dict(m_le_2000_g4096=S2000, m_le_2000_g262144=S2000B, m_le_32767=S32767, m_le_131071=S131071, signed_sum_m_ge_1=float(aB[1:GB // 2].sum()), lower_bound_half_c0_gap=(c0_formula - aB[0]) / 2)
log("  sum |c_m|: m <= 2000: %.3f (4096) %.3f (262144) ; m <= 32767: %.3f ; m <= 131071: %.3f ; signed sum_{m>=1} c_m = %.3f = (c(0) - c_0)/2 = %.3f"
    % (S2000, S2000B, S32767, S131071, out["sum_abs"]["signed_sum_m_ge_1"], out["sum_abs"]["lower_bound_half_c0_gap"]))
top = np.argsort(-abs4[13:2001])[:12] + 13; topB = np.argsort(-absB[13:2001])[:12] + 13
out["largest_13_2000"] = dict(g4096=[(int(m), float(a4[m])) for m in top], g262144=[(int(m), float(aB[m])) for m in topB])
log("  largest |c_m|, 13 <= m <= 2000 (4096): " + ", ".join("%d (%.1f)" % (m, a4[m]) for m in top))
log("  largest |c_m|, 13 <= m <= 2000 (262144): " + ", ".join("%d (%.1f)" % (m, aB[m]) for m in topB))
# 'smooth m': rank vs divisor count / 7-smoothness
def smooth7(m):
    for p in (2, 3, 5, 7):
        while m % p == 0: m //= p
    return m == 1
band = np.arange(13, 37); sm = np.array([smooth7(int(m)) for m in band]); dcount = np.array([sympy.divisor_count(int(m)) for m in band], float)
out["smooth_13_36"] = dict(mean_abs_smooth=float(absB[band[sm]].mean()), mean_abs_nonsmooth=float(absB[band[~sm]].mean()), corr_log_abs_vs_log_d=float(np.corrcoef(np.log(absB[band]), np.log(dcount))[0, 1]),
                           top12_smooth_count=int(sum(smooth7(int(m)) for m in topB)), top12_prime_or_11_13=[int(m) for m in topB if sympy.isprime(int(m)) or max(sympy.factorint(int(m))) > 7],
                           omitted_smooth=[int(m) for m in band if smooth7(int(m)) and m not in set(int(x) for x in topB)])
log("  'smooth m' in [13,36]: mean |c_m| 7-smooth %.1f (n=%d) vs not %.1f (n=%d) ; corr(log|c_m|, log d(m)) = %.2f ; top-12 contains %d 7-smooth, non-7-smooth members %s ; 7-smooth m in [13,36] NOT in the top 12: %s"
    % (out["smooth_13_36"]["mean_abs_smooth"], sm.sum(), out["smooth_13_36"]["mean_abs_nonsmooth"], (~sm).sum(), out["smooth_13_36"]["corr_log_abs_vs_log_d"], out["smooth_13_36"]["top12_smooth_count"], out["smooth_13_36"]["top12_prime_or_11_13"], out["smooth_13_36"]["omitted_smooth"]))
enr = []
lo = 16
while lo <= 1024:
    hi = min(2 * lo - 1, 2047); ms = np.arange(lo, hi + 1); b = absB[lo:hi + 1]; s_ = np.array([smooth7(int(m)) for m in ms])
    enr.append((lo, hi, float(b[s_].mean() / b[~s_].mean()), float(np.median(b[s_]) / np.median(b[~s_])))); lo *= 2
out["smooth_enrichment_262144"] = enr
log("  7-smooth enrichment (262144 grid) mean/median ratio by dyad: " + " ; ".join("[%d,%d] %.2f/%.2f" % e for e in enr))

# ----------------------------------------------------------------------------------------------- 5. kink law
log("== 5. kink law ==")
def n1(t):
    s = math.sin(math.pi * abs(t - round(t)) / 4.0); d2 = 4 * s * s
    return (1 - math.exp(-R * R * d2 / K2)) / (4 * d2)
lo_, hi_ = 1e-4, 0.05
for _ in range(200):
    mid = 0.5 * (lo_ + hi_)
    if 4 * n1(mid) > NWIN: lo_ = mid
    else: hi_ = mid
ts = 0.5 * (lo_ + hi_)
log("  theta* : 4 n_1(theta*) = NWIN -> theta* = %.9f (4 n_1 = %.4f vs NWIN = %d) ; 1/theta* = %.2f (oscillation period in m)" % (ts, 4 * n1(ts), NWIN, 1 / ts))
# one-sided slopes of the full model
J_fd = {}
for h in (1e-5, 1e-6, 1e-7):
    fl = (model_scalar(ts) - model_scalar(ts - h)) / h; fr = (model_scalar(ts + h) - model_scalar(ts)) / h; J_fd[h] = (fl, fr, fr - fl)
    log("  h = %.0e: slope left %.2f, right %.2f, jump J = %.2f" % (h, fl, fr, fr - fl))
# first-order formula WITH the exclusion chain: for theta just above theta*, 1 - used_1 = eps, raw_e = n_e eps prod_{2<=e'<e} (1 - 4 e' n_e'/NWIN)
# (clipped to 0 once a factor is <= 0), so J = -u_1'(theta*) * sum_{e>=2} n_e prod(...).
hh = 1e-7; u1p = 4 * (n1(ts + hh) - n1(ts - hh)) / (2 * hh) / NWIN
terms = n_e_terms(ts); S2_plain = float(terms[1:].sum()); S2 = 0.0; fac = 1.0
for e in range(2, E + 1):
    S2 += terms[e - 1] * fac; fac *= (1 - 4 * e * terms[e - 1] / NWIN)
    if fac <= 0: break
J_formula = -u1p * S2
A_pred = J_fd[1e-7][2] / (2 * math.pi ** 2); A_pred_f = J_formula / (2 * math.pi ** 2)
log("  first order: u_1'(theta*) = %.4f ; sum_{e>=2} n_e(theta*) = %.1f plain, %.1f with the exclusion chain ; J = -u_1' * chain sum = %.1f -> A_pred = J/(2 pi^2) = %.1f ; from finite differences (h = 1e-7) A_pred = %.1f"
    % (u1p, S2_plain, S2, J_formula, A_pred_f, A_pred))
# jump from the 262144 grid second differences (builder's method: 5 cells)
s2 = (cgB[2:] - 2 * cgB[1:-1] + cgB[:-2]) * GB; i0 = int(np.argmin(np.abs(gridB[1:-1] - ts))); J_grid5 = float(s2[i0 - 2:i0 + 3].sum()); J_grid9 = float(s2[i0 - 4:i0 + 5].sum())
log("  grid second differences x G summed over 5 / 9 cells around theta*: J = %.1f / %.1f" % (J_grid5, J_grid9))
out["kink"] = dict(theta_star=ts, J_fd={str(h): v for h, v in J_fd.items()}, J_formula=J_formula, u1prime=u1p, sum_ne_ge2=S2, A_pred_fd=A_pred, A_pred_formula=A_pred_f, J_grid5=J_grid5, J_grid9=J_grid9, fits={})
for a_, b_ in ((256, 511), (512, 1023), (512, 2000), (1024, 2047), (2048, 4095), (4000, 32767), (8000, 32767), (16384, 32767)):
    m = np.arange(a_, b_ + 1); y = m * m * aB[a_:b_ + 1]; x = -np.cos(2 * np.pi * m * ts)
    A = float((x * y).sum() / (x * x).sum()); c = float(np.corrcoef(x, y)[0, 1]); rr = float(np.sqrt(np.mean((y - A * x) ** 2)) / np.sqrt(np.mean(y ** 2)))
    out["kink"]["fits"]["%d-%d" % (a_, b_)] = dict(A=A, corr=c, rms_resid_over_rms=rr)
    log("  fit m^2 c_m = -A cos(2 pi m theta*) on [%5d,%5d]: A = %.1f (A/A_pred = %.4f) corr %.4f rms resid/rms %.3f" % (a_, b_, A, A / A_pred, c, rr))
# free-frequency scan: is theta* the oscillation frequency?
m = np.arange(4000, 32768); y = m * m * aB[4000:32768]; best = None
for tf in np.linspace(0.9 * ts, 1.1 * ts, 2001):
    x = -np.cos(2 * np.pi * m * tf); c = abs(float(np.dot(x, y)) / math.sqrt(float(np.dot(x, x)) * float(np.dot(y, y))))
    if best is None or c > best[1]: best = (float(tf), c)
out["kink"]["free_frequency"] = dict(theta_fit=best[0], corr=best[1], rel_diff=(best[0] - ts) / ts)
log("  free-frequency scan on [4000,32767]: theta_fit = %.7f (theta* = %.7f, rel diff %.1e), |corr| = %.4f" % (best[0], ts, (best[0] - ts) / ts, best[1]))
# tail estimate and alias-corrected sum
Afit = out["kink"]["fits"]["4000-32767"]["A"]; tail_est = Afit * (2 / math.pi) / 32767.5
out["sum_abs"]["tail_beyond_32767_from_A"] = tail_est; out["sum_abs"]["limit_estimate"] = S32767 + tail_est
log("  tail sum_{m>32767} |c_m| ~ A (2/pi)/32767 = %.3f (grid gave %.3f on the alias-cancelled band) -> sum_{m>=1}|c_m| ~ %.2f" % (tail_est, S131071 - S32767, S32767 + tail_est))
# dyadic increments ratio (m^-2 => 2.000)
inc = [float(absB[M:2 * M].sum()) for M in (512, 1024, 2048, 4096, 8192, 16384)]
out["sum_abs"]["dyadic_increments_from_512"] = inc; out["sum_abs"]["increment_ratios"] = [inc[i] / inc[i + 1] for i in range(len(inc) - 1)]
log("  dyadic increments of sum|c_m| from M = 512: " + " ".join("%.4f" % v for v in inc) + " ; ratios " + " ".join("%.3f" % v for v in out["sum_abs"]["increment_ratios"]) + "  (m^-2 => 2.000)")

# ----------------------------------------------------------------------------------------------- 6. other kinks
log("== 6. other kinks (second differences x G on the 262144 grid) ==")
th = gridB[1:-1]; order = np.argsort(-np.abs(s2)); picked = []
for i in order:
    if all(abs(th[i] - th[j]) > 20.0 / GB for j in picked): picked.append(int(i))
    if len(picked) >= 10: break
base = float(np.median(np.abs(s2[(th > 0.2) & (th < 0.3)])))
out["kinks"] = dict(baseline_median_abs=base, top=[])
for i in picked:
    # nearest rational h/n with n <= 12
    bestr = min(((abs(th[i] - h / n), h, n) for n in range(1, 13) for h in range(0, n + 1) if math.gcd(h, n) == 1 or n == 1), key=lambda t: t[0])
    out["kinks"]["top"].append(dict(theta=float(th[i]), GD2=float(s2[i]), nearest=[bestr[1], bestr[2], float(bestr[0])], c=float(cgB[i + 1])))
    log("  theta = %.6f : G*D2 = %+10.1f (|.|/baseline %.0f) ; nearest h/n (n<=12): %d/%d at distance %.5f ; c = %.1f" % (th[i], s2[i], abs(s2[i]) / base, bestr[1], bestr[2], bestr[0], cgB[i + 1]))
# the smooth e=1 bump near 0 gives large *second derivative* (not a kink): check G-independence on the 4096 grid at theta ~ 0.01
s2_4 = (cg4[2:] - 2 * cg4[1:-1] + cg4[:-2]) * G4; th4 = grid4[1:-1]
j4 = int(np.argmin(np.abs(th4 - ts))); jB = i0
log("  G-independence at theta*: G*D2 (4096, cell containing theta*) = %.1f vs 5-cell sum on 262144 = %.1f ; smooth region theta~0.25: median |G*D2| 4096 %.2f vs 262144 %.2f (ratio %.3f; 1/G scaling => %.4f)"
    % (s2_4[j4], J_grid5, float(np.median(np.abs(s2_4[(th4 > 0.2) & (th4 < 0.3)]))), base, base / float(np.median(np.abs(s2_4[(th4 > 0.2) & (th4 < 0.3)]))), G4 / GB))
# does 'used' saturate anywhere else? scan the 262144 grid: fraction of points where the exclusion clips (used == 1 before e = E)
def sat_e(theta):
    used = 0.0
    for e in range(1, E + 1):
        x = e * theta; frac = abs(x - math.floor(x + 0.5)); s = math.sin(math.pi * frac / 4.0); d2 = 4 * s * s
        raw = R * R / (4.0 * e * e * K2) if d2 < 1e-24 else (1.0 - math.exp(-R * R * d2 / (e * K2))) / (4.0 * e * d2)
        raw *= max(0.0, 1.0 - used); used = min(1.0, used + 4.0 * e * raw / NWIN)
        if used >= 1.0: return e
    return None
probe = {}
for name, t in (("0.5", 0.5), ("1/3", 1 / 3), ("1/4", 0.25), ("0.5+1e-4", 0.5 + 1e-4), ("1/3+1e-4", 1 / 3 + 1e-4), ("theta*-1e-6", ts - 1e-6), ("theta*+1e-6", ts + 1e-6), ("0.1", 0.1)):
    probe[name] = sat_e(t)
out["kinks"]["saturation_e_at"] = probe
log("  first e at which 'used' saturates (None = never within E): " + " ; ".join("%s: %s" % kv for kv in probe.items()))
# saturation set on a coarse scan: where does used reach 1 at all?
scan = np.linspace(0, 0.5, 20001); satv = np.array([sat_e(t) is not None for t in scan])
runs = []; inrun = False
for k, v in enumerate(satv):
    if v and not inrun: inrun = True; start = scan[k]
    if (not v) and inrun: inrun = False; runs.append((float(start), float(scan[k - 1])))
if inrun: runs.append((float(start), float(scan[-1])))
out["kinks"]["saturation_intervals_0_to_half"] = runs
log("  theta in [0, 1/2] where exclusion saturates (20001-point scan): %s" % runs)

# ----------------------------------------------------------------------------------------------- 7. E dependence
log("== 7. dependence on the period cutoff E ==")
cgE = {Ev: model_vec2(grid4, E=Ev) for Ev in (1500, 3000, 6000, 12000)}
out["E_dep"] = {}
for Ev, cgv in cgE.items():
    cv = coeffs(cgv).real; out["E_dep"][str(Ev)] = dict(c0=float(cv[0]), max_abs_grid_diff_vs_3000=float(np.abs(cgv - cgE[3000]).max()), c1_12_max_diff=float(np.abs(cv[1:13] - coeffs(cgE[3000]).real[1:13]).max()), mean_c=float(cgv.mean()))
    log("  E = %5d: c_0 = %.4f (diff vs E=3000 %+.4f) ; max |c - c_3000| on grid %.3f ; max |c_m - c_m(3000)| m<=12: %.2e" % (Ev, cv[0], cv[0] - cgE[3000].mean(), out["E_dep"][str(Ev)]["max_abs_grid_diff_vs_3000"], out["E_dep"][str(Ev)]["c1_12_max_diff"]))
log("  (the plain-sum heuristic for generic theta: each extra e adds ~ (1 - used)/(4e); E -> infinity is cut off by the exclusion pool, not by convergence)")

# ----------------------------------------------------------------------------------------------- 8. hex comparison
log("== 8. hex reference numbers and the theta* ratio ==")
hexref = {}
try:
    j3 = json.load(open(os.path.join(HEXDIR, "item3a_results.json"))); jd = json.load(open(os.path.join(HEXDIR, "verify_item3a_decay.json")))
    hexref = dict(c0_4096=j3["c0"], c0_65536=j3["c0_65536"], abs_cm_1_12=j3["abs_cm_first_12"][1:], slopes_20_2000=j3["slopes"].get("4096_m20-2000"), slopes_20_2000_65536=j3["slopes"].get("65536_m20-2000"),
                  S32767=j3["S_abs_65536"].get("32767"), decay_keys=[k for k in jd.keys()][:40])
    for k in ("theta_star", "J_star", "A_fit_4000_32767", "A_pred", "sum_abs_limit", "S131071"):
        for kk in jd:
            if k.lower().replace("_", "") in kk.lower().replace("_", ""): hexref[kk] = jd[kk]
    log("  hex c_0 = %.4f (4096) %.4f (65536) ; |c_1..c_12| range [%.2f, %.2f] ; slopes [20,2000] 4096: %s ; 65536: %s ; S(32767) = %s" % (
        hexref["c0_4096"], hexref["c0_65536"], min(hexref["abs_cm_1_12"]), max(hexref["abs_cm_1_12"]), hexref["slopes_20_2000"], hexref["slopes_20_2000_65536"], hexref["S32767"]))
    log("  hex decay-verification json keys: %s" % ", ".join("%s=%s" % (k, (("%.6g" % v) if isinstance(v, (int, float)) else str(v)[:60])) for k, v in jd.items() if k not in ("top_kinks",)))
except Exception as ex:
    log("  could not read hex artifacts: %s" % ex)
out["hex_reference"] = hexref
# theta* for hex (kappa 0.372, six units) with the same construction, and the leading-order ratio
KH = 0.372
def n1h(t):
    s = math.sin(math.pi * abs(t - round(t)) / 6.0); d2 = 4 * s * s
    return (1 - math.exp(-R * R * d2 / (KH * KH))) / (6 * d2)
lo_, hi_ = 1e-4, 0.05
for _ in range(200):
    mid = 0.5 * (lo_ + hi_)
    if 6 * n1h(mid) > NWIN: lo_ = mid
    else: hi_ = mid
tsh = 0.5 * (lo_ + hi_)
lead_sq = 2 / (math.pi * math.sqrt(NWIN)); lead_hex = 3 / (math.pi * math.sqrt(NWIN))
out["theta_star_ratio"] = dict(square=ts, hex=tsh, ratio=ts / tsh, leading_order_square=lead_sq, leading_order_hex=lead_hex, leading_order_ratio=lead_sq / lead_hex,
                              exp_factor_square=1 - math.exp(-R * R * (2 * math.sin(math.pi * ts / 4)) ** 2 / K2), exp_factor_hex=1 - math.exp(-R * R * (2 * math.sin(math.pi * tsh / 6)) ** 2 / KH ** 2))
log("  theta*: square %.6f, hex %.6f (same construction), ratio %.4f ; leading order (delta = 1/sqrt(NWIN), no exponential): square %.6f hex %.6f ratio %.4f = 2/3 ; exponential factors 1 - e^{-R^2 d^2/kappa^2}: %.3f (sq) %.3f (hex)"
    % (ts, tsh, ts / tsh, lead_sq, lead_hex, lead_sq / lead_hex, out["theta_star_ratio"]["exp_factor_square"], out["theta_star_ratio"]["exp_factor_hex"]))
log("  A ratio square/hex: %.1f / %s" % (Afit, hexref.get("A_fit_4000_32767", "4190 (README)")))

# ----------------------------------------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
mB_ = np.arange(1, 32768); ax[0].loglog(mB_, absB[1:32768], ".", ms=1, color="0.6", label="|c_m| 262144 grid"); ax[0].loglog(np.arange(1, 2001), abs4[1:2001], ".", ms=1.5, color="C0", label="|c_m| 4096 grid (aliased)")
ax[0].loglog([math.sqrt(r[0] * r[1]) for r in dyB], [r[2] for r in dyB], "k-o", ms=3, label="dyadic mean 262144"); ax[0].loglog([math.sqrt(r[0] * r[1]) for r in dy4], [r[2] for r in dy4], "r--s", ms=3, label="dyadic mean 4096")
rr_ = np.array([30, 3e4]); ax[0].loglog(rr_, A_pred / rr_ ** 2, "g:", label="A_pred/m^2")
ax[0].set_xlabel("m"); ax[0].set_ylabel("|c_m|"); ax[0].legend(fontsize=7); ax[0].set_ylim(1e-7, 200); ax[0].set_title("Fourier coefficients: both grids")
m_ = np.arange(4000, 6000); ax[1].plot(m_, m_ * m_ * aB[4000:6000], "k.", ms=2, label="m^2 c_m"); ax[1].plot(m_, -Afit * np.cos(2 * np.pi * m_ * ts), "r-", lw=0.6, label="-A cos(2 pi m theta*), A = %.0f" % Afit)
ax[1].set_xlabel("m"); ax[1].legend(fontsize=8); ax[1].set_title("kink law, theta* = %.6f, A_pred = %.0f" % (ts, A_pred))
sel = (th > 0) & (th < 0.02); ax[2].plot(th[sel], s2[sel], "k-", lw=0.5); ax[2].axvline(ts, color="r", lw=0.6, label="theta*"); ax[2].set_xlabel("theta4"); ax[2].set_ylabel("G * second difference"); ax[2].legend(); ax[2].set_title("kink scan near 0 (262144 grid)")
plt.tight_layout(); plt.savefig(os.path.join(HERE, TAG + ".png"), dpi=120)

json.dump(out, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=str)
log("wrote %s.json / .png (%.0f s)" % (TAG, time.time() - t_all))
