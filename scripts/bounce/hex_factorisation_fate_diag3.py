"""hex_factorisation_fate_diag3.py -- is corr(T, local prime count) at fixed norm a chance alignment of two smooth
ANGULAR fields?  (Family A rule, R = 400; follows hex_factorisation_fate_diag2.py.)

For the Family-A rule an expansion z -> 2z + u keeps the direction of z up to O(1/|z|) and a division by pi rotates
by exactly 30 degrees, so the angle of z modulo 30 degrees is carried along the orbit until the orbit is small.  T at
fixed norm should therefore be a SMOOTH function of the angle (plus the 3-adic digit noise); the local prime count
is smooth over ~6 lattice units by construction.  Two smooth deterministic functions of the angle on a 30-degree
arc have few independent samples, so their correlation can sit at +-0.2 by chance, with a sign that wanders with
the radius as the prime field changes -- exactly what diag2 saw.  Three tests:
 1. angular smoothness of T: inside norm shells, the share of T27 (T minus mod-27/v_pi class mean) variance explained
    by 1-degree bins of the folded angle, minus the chance baseline (k-1)/(n-1); and the lag-1 autocorrelation of
    the bin means (smooth structure gives a large positive value).
 2. correlation of T27 with the raw count inside (norm bin x 1-degree angle bin) cells of ~25 classes, Fisher mean
    by norm range: if the correlation lives in the angular structure it disappears here.
 3. radial-shift null: correlate T27(z) with the local-count residual at the lattice point nearest to z scaled
    radially by (|z| + s)/|z| (same angle, different radius), s = 0, +-12, ..., +-60; the Fisher mean by norm range
    for each s.  If s = 0 is not exceptional among s != 0 the alignment is chance.
Output: stdout and hex_factorisation_fate_diag3.json.
"""
from __future__ import annotations
import sys, os, math, json
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, norm, to_complex, pi_divides, div_pi
import hex_factorisation_fate as H
from hex_factorisation_fate_followup import valuation

OUT = os.path.dirname(os.path.abspath(__file__)); RES = {}
R = 400
step = make_rule((2, 0), (1, 0))
z = (1, 0); cyc = [z]
while True:
    z = step(z)
    if z == (1, 0): break
    cyc.append(z)
T, PK = H.sweep_T(step, cyc, R)
pad = 13; ar = H.EisArith(3 * (R + pad) ** 2 + 10); g, S = H.prime_grid(R, pad, ar)
rows = list(H.build_table(R, ar, g, S, with_conj=True)[0].values())
lc_grid = H.local_counts(g, S, R).astype(float)
n_ = 2 * R + 1
A, Bv = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing="ij")
Ng = (A * A - A * Bv + Bv * Bv).astype(float); vg = Ng > 0
lNg = np.log(np.where(vg, Ng, 1.0))
lc_res_grid = np.zeros((n_, n_)); lc_res_grid[vg] = H.ols_resid(lc_grid[vg], H.poly3(lNg[vg]))
for r in rows:
    zz = r["z"]; a, b = r["zr"]; r["T"] = T[zz]; r["c27"] = (a % 27) * 27 + b % 27; r["vpi"] = valuation(zz, pi_divides, div_pi)
    c = to_complex(zz); th = math.degrees(math.atan2(c.imag, c.real)) % 60.0; r["phi"] = min(th, 60 - th); r["rad"] = abs(c)
n = len(rows); y = H.cols(rows, "T"); Nz = H.cols(rows, "N"); logN = np.log(Nz); lc = H.cols(rows, "lc")
c27v = H.relabel(H.relabel(H.cols(rows, "c27", int)) * 16 + np.minimum(H.cols(rows, "vpi", int), 15))
phi = H.cols(rows, "phi"); rad = H.cols(rows, "rad"); y27 = H.group_demean(y, c27v)
print("R = %d: %d classes" % (R, n))

def fisher_mean(rs, ns):
    zs = np.arctanh(np.clip(rs, -0.999, 0.999)); w = np.asarray(ns, float) - 3
    zm = (zs * w).sum() / w.sum(); se = 1 / math.sqrt(w.sum())
    return math.tanh(zm), math.tanh(zm - 1.96 * se), math.tanh(zm + 1.96 * se)

# 1. angular smoothness of T inside norm shells
print("\n[1] T27 angular structure inside norm shells (1-degree bins of the folded angle 0..30):")
print("     %10s %10s %7s %12s %12s %10s" % ("N from", "N to", "n", "R2(angle)", "baseline", "lag1 acf"))
shells = H.norm_bins(logN, 16); RES["angular"] = []
for k in range(shells.max() + 1):
    s = np.where(shells == k)[0]; ab = np.minimum((phi[s] // 1.0).astype(int), 29); g_ = H.relabel(ab)
    e = H.eta2(y27[s], g_); base = g_.max() / (len(s) - 1)
    means = np.bincount(g_, weights=y27[s]) / np.bincount(g_); mm = means - means.mean()
    acf = float((mm[:-1] * mm[1:]).sum() / (mm * mm).sum()) if len(mm) > 2 else float("nan")
    RES["angular"].append(dict(N_lo=float(Nz[s].min()), N_hi=float(Nz[s].max()), n=int(len(s)), R2_angle=float(e), baseline=float(base), lag1_acf=acf))
    print("     %10.0f %10.0f %7d %12.4f %12.4f %10.3f" % (Nz[s].min(), Nz[s].max(), len(s), e, base, acf))

# 2. within (norm bin x 1-degree angle bin) cells
ranges = [(0, 2000), (2000, 16875), (16875, 60000), (60000, 150000), (150000, 500000)]
print("\n[2] corr(T27, raw lc) inside (norm bin x 1-degree angle bin) cells (~25 classes), Fisher mean by norm range:")
RES["cell_corr"] = []
for lo, hi in ranges:
    idx = np.where((Nz >= lo) & (Nz < hi))[0]
    if len(idx) < 100: continue
    nbs = H.norm_bins(logN[idx], max(2, len(idx) // (25 * 30))); ab = np.minimum((phi[idx] // 1.0).astype(int), 29)
    cell = H.relabel(nbs * 30 + ab); rs = []; ns = []
    for c_ in range(cell.max() + 1):
        s = idx[cell == c_]
        if len(s) >= 12: rs.append(H.corr(y27[s], lc[s])); ns.append(len(s))
    fm = fisher_mean(rs, ns); RES["cell_corr"].append(dict(lo=lo, hi=hi, n_cells=len(ns), mean_cell_size=float(np.mean(ns)), fisher_mean=fm[0], ci=[fm[1], fm[2]]))
    print("     N in [%6d, %6d): %4d cells (mean %4.1f classes)  Fisher mean %+.4f  CI [%+.4f, %+.4f]" % (lo, hi, len(ns), np.mean(ns), *fm))

# 3. radial-shift null
print("\n[3] radial-shift null: corr(T27(z), lc residual at the point of the same angle and radius |z| + s), inside fine norm bins of z:")
shifts = [0, 12, -12, 18, -18, 24, -24, 36, -36, 48, -48, 60, -60]
nb = H.norm_bins(logN, n // 250)
cz = np.array([to_complex(r["z"]) for r in rows])
RES["radial_shift"] = {}
hdr = "     %6s" % "s" + "".join(" %22s" % ("N[%d,%d)" % (lo, hi)) for lo, hi in ranges); print(hdr)
for s_ in shifts:
    f = (rad + s_) / rad; cs = cz * f
    bb = np.rint(cs.imag / (math.sqrt(3) / 2)).astype(int); aa = np.rint(cs.real + bb / 2).astype(int)
    ok = (np.abs(aa) <= R) & (np.abs(bb) <= R) & (rad + s_ > 10)
    x = np.full(n, np.nan); x[ok] = lc_res_grid[aa[ok] + R, bb[ok] + R]
    line = "     %+6d" % s_; rec = {}
    for lo, hi in ranges:
        rs = []; ns = []
        for k in range(nb.max() + 1):
            s = np.where((nb == k) & ok & (Nz >= lo) & (Nz < hi))[0]
            if len(s) >= 50: rs.append(H.corr(y27[s], x[s])); ns.append(len(s))
        if ns:
            fm = fisher_mean(rs, ns); rec["N[%d,%d)" % (lo, hi)] = dict(fisher_mean=fm[0], ci=[fm[1], fm[2]], n_bins=len(ns)); line += " %+8.4f [%+.3f,%+.3f]" % fm
        else: line += " %22s" % "-"
    RES["radial_shift"][str(s_)] = rec; print(line)
json.dump(RES, open(os.path.join(OUT, "hex_factorisation_fate_diag3.json"), "w"), indent=1, default=float)
print("wrote", os.path.join(OUT, "hex_factorisation_fate_diag3.json"))
