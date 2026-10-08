"""Fourier tail of the square-lattice tongue model on a 262144-point grid (aliasing (m/(G-m))^2 < 2.1% up to
m = 32767; on the 65536 grid used in resonance_analyse.py the coefficients near m ~ 32767 are fully aliased).
Checks: c_0 and c_m (m <= 2000) agree with the 4096/65536 grids; log-log slope of |c_m| on [2000, 32767] and
[8000, 32767]; the kink law m^2 c_m -> -A cos(2 pi m theta*) with theta* from 4 n_1(theta*) = (2R+1)^2 and
A = J*/(2 pi^2) from the slope jump; sum |c_m| to 131071.  Writes fourier_tail.json / .log.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/fourier_tail.py
"""
import os, sys, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
R = 60; NWIN = (2 * R + 1) ** 2; KAPPA = math.sqrt(1 / 6); E = 3000
LOG = os.path.join(HERE, "fourier_tail.log"); _f = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _f.write(s + "\n"); _f.flush()

def model_vec(theta, kappa=KAPPA):
    theta = np.asarray(theta, float); tot = np.zeros_like(theta); used = np.zeros_like(theta); k2 = kappa * kappa
    for e in range(1, E + 1):
        x = e * theta; d = 2.0 * np.sin(np.pi * np.abs(x - np.round(x)) / 4.0); d2 = d * d; tiny = d < 1e-12
        with np.errstate(divide="ignore", invalid="ignore"):
            raw = (1.0 - np.exp(-R * R * d2 / (e * k2))) / (4.0 * e * d2)
        raw = np.where(tiny, R * R / (4.0 * e * e * k2), raw)
        raw = raw * np.maximum(0.0, 1.0 - used); used = np.minimum(1.0, used + 4.0 * e * raw / NWIN); tot = tot + raw
    return tot
def coeffs(cg):
    G = len(cg); F = np.fft.fft(cg) / G; m = np.arange(G); return (F * np.exp(-1j * np.pi * m / G)).real
def fitslope(m, y):
    x = np.log(m); y = np.log(y); return float(np.polyfit(x, y, 1)[0])

t0 = time.time(); G = 262144; grid = (np.arange(G) + 0.5) / G; cg = model_vec(grid); cm = coeffs(cg); log("grid %d built in %.0f s" % (G, time.time() - t0))
np.savez(os.path.join(HERE, "gauss_model_grid_262144.npz"), grid=grid, cg=cg)
d4 = np.load(os.path.join(HERE, "gauss_model_grid.npz")); cm4 = coeffs(d4["cg"])
log("c_0: %.5f (262144) vs %.5f (4096); max |c_m diff| m<=2000: %.2e" % (cm[0], cm4[0], np.abs(cm[1:2001] - cm4[1:2001]).max()))
absc = np.abs(cm[1:G // 2])
for a, b in ((512, 2000), (2000, 8000), (2000, 32767), (8000, 32767), (32768, 131071)):
    log("log-log slope of |c_m| on [%d, %d]: %.3f" % (a, b, fitslope(np.arange(a, b + 1), absc[a - 1:b])))
# kink
def n1(t): d = 2 * math.sin(math.pi * abs(t - round(t)) / 4); return (1 - math.exp(-R * R * d * d / KAPPA ** 2)) / (4 * d * d)
a_, b_ = 1e-4, 0.05
for _ in range(100):
    mid = (a_ + b_) / 2
    if 4 * n1(mid) > NWIN: a_ = mid
    else: b_ = mid
ts = (a_ + b_) / 2
s2 = (cg[2:] - 2 * cg[1:-1] + cg[:-2]) * G; i = np.argmin(np.abs(grid[1:-1] - ts)); J = float(s2[max(i - 2, 0):i + 3].sum())   # slope jump (sum over the cells around the kink)
log("theta* = %.6f ; slope jump J* = %.5g (sum of second differences x G over 5 cells); predicted A = J*/(2 pi^2) = %.1f" % (ts, J, J / (2 * math.pi ** 2)))
res = dict(c0=float(cm[0]), theta_star=ts, Jstar=J, A_pred=J / (2 * math.pi ** 2), slopes={})
for a, b in ((512, 2000), (4000, 32767), (8000, 32767), (32768, 131071)):
    m = np.arange(a, b + 1); y = m * m * cm[a:b + 1]; x = -np.cos(2 * np.pi * m * ts)
    A = float((x * y).sum() / (x * x).sum()); c = float(np.corrcoef(x, y)[0, 1]); res["tail_%d_%d" % (a, b)] = [A, c]
    log("m^2 c_m = -A cos(2 pi m theta*) on [%d, %d]: A = %.1f, corr %.4f" % (a, b, A, c))
# other kink frequencies: fit the tail with a few cosines at candidate kinks (saturation of e = 2, 3 tongues)
S = float(absc.sum()); log("sum_{1<=m<=131071} |c_m| = %.2f ; signed sum c_0 + 2 sum c_m = %.3f vs c(0) = R^2/(4 kappa^2) = %.1f" % (S, cm[0] + 2 * cm[1:G // 2].sum(), R * R / (4 * KAPPA ** 2)))
res.update(sum_abs=S, slopes={"512-2000": fitslope(np.arange(512, 2001), absc[511:2000]), "2000-32767": fitslope(np.arange(2000, 32768), absc[1999:32767]), "8000-32767": fitslope(np.arange(8000, 32768), absc[7999:32767])})
json.dump(res, open(os.path.join(HERE, "fourier_tail.json"), "w"), indent=1)
log("wrote fourier_tail.json, gauss_model_grid_262144.npz")
