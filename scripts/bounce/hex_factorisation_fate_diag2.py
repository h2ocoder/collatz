"""hex_factorisation_fate_diag2.py -- is the within-norm correlation between T and the local prime count geometric?

hex_factorisation_fate_diag.py showed that for the Family-A (mod 3) rule corr(T, local prime count) inside fine norm
bins is -0.11 on the disc N <= 16875 and +0.05 on the corners of the R = 150 square, and that the main run's -0.013
was the cancellation of the two.  Arithmetic forbids a dependence of the local count on the 3-adic digits that
decide T, so a shared dependence on POSITION is the candidate: the twelve rays through the origin (six axes = unit
directions, six 30-degree rays = pi x unit directions) are special for both fields.  Primes: a point on an axis is
prime iff it is +-(inert rational prime) x unit, density 1/log N against the generic 1.654/log N; a point k x v on
any other rational ray (k >= 2, v non-unit) is never prime.  Dynamics: the star of twelve rays is invariant (the
expansion 2z + u keeps a ray, division by pi rotates by 30 degrees) and on it the rule is the one-dimensional map
a -> 2a +- 1 -> /3.  The corners of the R = 150 square are exactly the sectors around the rays at large norm.

Window R = 400 (one representative per symmetry class, 80,600 classes).  d_ray = perpendicular lattice distance from
z to the nearest of the twelve rays.
 1. corr(T - mod27 class mean, raw local count) inside fine norm bins, Fisher-averaged over norm ranges;
 2. profiles against d_ray of: mean T residual (poly3 log N + z mod 27 + v_pi), mean lc residual (poly3 log N),
    prime fraction; separately for N <= 16875 and N > 16875;
 3. the partial correlation of lc_excess with the T residual with and without d_ray-bin dummies (and with
    d_ray x norm-range interaction), full window / inner disc / outer annulus; the v_2 placebo alongside.
Output: stdout and hex_factorisation_fate_diag2.json.
"""
from __future__ import annotations
import sys, os, math, json
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, norm, to_complex, pi_divides, div_pi
import hex_factorisation_fate as H
from hex_factorisation_fate_followup import lc_excess_of, valuation, two_divides, div2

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
for r in rows:
    zz = r["z"]; a, b = r["zr"]; r["T"] = T[zz]; r["c27"] = (a % 27) * 27 + b % 27
    r["vpi"] = valuation(zz, pi_divides, div_pi); r["v2"] = valuation(zz, two_divides, div2)
    c = to_complex(zz); rad = abs(c); th = math.degrees(math.atan2(c.imag, c.real)) % 60.0
    r["d_ray"] = rad * min(math.sin(math.radians(min(th, 60 - th))), abs(math.sin(math.radians(th - 30))))
n = len(rows); y = H.cols(rows, "T"); Nz = H.cols(rows, "N"); logN = np.log(Nz); X0 = H.poly3(logN)
lc = H.cols(rows, "lc"); c27 = H.relabel(H.cols(rows, "c27", int)); vpi = H.cols(rows, "vpi", int); v2 = H.cols(rows, "v2")
c27v = H.relabel(c27 * 16 + np.minimum(vpi, 15)); d_ray = H.cols(rows, "d_ray"); isp = H.cols(rows, "isprime")
y27 = H.group_demean(y, c27v)
print("R = %d: %d classes" % (R, n))

def fisher_mean(rs, ns):
    zs = np.arctanh(np.clip(rs, -0.999, 0.999)); w = np.asarray(ns, float) - 3
    zm = (zs * w).sum() / w.sum(); se = 1 / math.sqrt(w.sum())
    return math.tanh(zm), math.tanh(zm - 1.96 * se), math.tanh(zm + 1.96 * se)

# 1. per-bin correlation profile over the full norm range
nb = H.norm_bins(logN, n // 250)
per = []
for k in range(nb.max() + 1):
    s = nb == k
    if s.sum() >= 50: per.append((float(np.exp(logN[s].mean())), int(s.sum()), H.corr(y27[s], lc[s])))
ranges = [(0, 2000), (2000, 16875), (16875, 60000), (60000, 150000), (150000, 500000)]
RES["bin_corr_by_norm_range"] = []
print("\n[1] corr(T - mod27/v_pi class mean, raw local count) inside fine norm bins (~250 classes each), Fisher mean by norm range:")
for lo, hi in ranges:
    sel = [(m, c, r_) for m, c, r_ in per if lo <= m < hi]
    if not sel: continue
    fm = fisher_mean([r_ for _, _, r_ in sel], [c for _, c, _ in sel])
    RES["bin_corr_by_norm_range"].append(dict(lo=lo, hi=hi, n_bins=len(sel), fisher_mean=fm[0], ci=[fm[1], fm[2]]))
    print("     N in [%6d, %6d): %3d bins  Fisher mean %+.4f  CI [%+.4f, %+.4f]" % (lo, hi, len(sel), *fm))

# 2. profiles against distance to the nearest ray
r_T = H.fwl_resid(y, X0, c27v); r_lc = H.ols_resid(lc, X0)
edges = [0, 0.5, 1.5, 2.5, 3.5, 4.5, 6.5, 8.5, 12.5, 20.5, 1e9]
labels = ["on ray", "<1.5", "<2.5", "<3.5", "<4.5", "<6.5", "<8.5", "<12.5", "<20.5", ">20.5"]
RES["ray_profiles"] = {}
for sname, m in (("N<=16875", Nz <= 16875), ("N>16875", Nz > 16875)):
    print("\n[2] %s: profiles against perpendicular lattice distance to the nearest of the 12 rays" % sname)
    print("     %-8s %7s %12s %12s %10s" % ("d_ray", "n", "T resid", "lc resid", "prime frac"))
    prof = []
    for i in range(len(edges) - 1):
        s = m & (d_ray >= edges[i]) & (d_ray < edges[i + 1])
        if s.sum() < 20: continue
        rec = dict(bin=labels[i], n=int(s.sum()), T_resid=float(r_T[s].mean()), T_se=float(r_T[s].std() / math.sqrt(s.sum())),
                   lc_resid=float(r_lc[s].mean()), lc_se=float(r_lc[s].std() / math.sqrt(s.sum())), prime_frac=float(isp[s].mean()))
        prof.append(rec)
        print("     %-8s %7d %+8.3f±%.3f %+8.3f±%.3f %10.3f" % (rec["bin"], rec["n"], rec["T_resid"], rec["T_se"], rec["lc_resid"], rec["lc_se"], rec["prime_frac"]))
    RES["ray_profiles"][sname] = prof

# 3. partial correlations with and without ray-distance controls
dbin = np.clip(np.searchsorted(edges, d_ray, side="right") - 1, 0, len(labels) - 1)
nrange = np.searchsorted([2000, 16875, 60000, 150000], Nz)
def pr(idx, g, x, B=300, seed=7):
    r1 = H.fwl_resid(y[idx], X0[idx], g); xd = H.group_demean(x[idx], g); Xd = np.column_stack([np.ones(len(idx)), H.group_demean(X0[idx], g)])
    x1 = xd - Xd @ np.linalg.lstsq(Xd, xd, rcond=None)[0]
    r = H.corr(r1, x1); ci = H.boot_ci(lambda ii: H.corr(r1[ii], x1[ii]), len(idx), B=B, seed=seed)
    return r, ci
RES["partial"] = {}
print("\n[3] partial corr(lc_excess, T resid) under nested controls; v_2 placebo alongside")
print("     %-24s %-46s %10s %22s %10s %22s" % ("subset", "controls", "r(lc)", "CI", "r(v2)", "CI"))
for sname, m in (("full window", np.ones(n, bool)), ("inner disc N<=16875", Nz <= 16875), ("outer annulus N>16875", Nz > 16875)):
    idx = np.where(m)[0]; lce = lc_excess_of(lc[idx], logN[idx]); x_lc = np.zeros(n); x_lc[idx] = lce
    for cname, gl in (("poly3(logN) + mod27 + v_pi", c27v), ("... + d_ray bins (10)", H.relabel(c27v * 16 + dbin)),
                      ("... + d_ray bins x norm range", H.relabel((c27v * 16 + dbin) * 8 + nrange))):
        r, ci = pr(idx, H.relabel(gl[idx]), x_lc); r2_, ci2 = pr(idx, H.relabel(gl[idx]), v2, seed=8)
        RES["partial"]["%s | %s" % (sname, cname)] = dict(n=int(len(idx)), r_lc=r, ci_lc=ci, r_v2=r2_, ci_v2=ci2, n_groups=int(H.relabel(gl[idx]).max() + 1))
        print("     %-24s %-46s %+10.4f [%+.4f, %+.4f] %+10.4f [%+.4f, %+.4f]   (%d groups)" % (sname, cname, r, *ci, r2_, *ci2, H.relabel(gl[idx]).max() + 1))
# 3b. within-ray-bin correlation: inside (norm bin x d_ray bin) cells, corr(T, lc) Fisher-averaged -- no fits at all
print("\n[3b] no-fit check: corr(T - class mean, raw lc) inside (fine norm bin x d_ray bin) cells, Fisher mean:")
RES["cell_corr"] = {}
for sname, m in (("N<=16875", Nz <= 16875), ("N>16875", Nz > 16875)):
    idx = np.where(m)[0]; nbs = H.norm_bins(logN[idx], max(5, len(idx) // 400)); rs = []; ns = []
    for k in range(nbs.max() + 1):
        for d in range(len(labels)):
            s = idx[(nbs == k) & (dbin[idx] == d)]
            if len(s) >= 25: rs.append(H.corr(y27[s], lc[s])); ns.append(len(s))
    fm = fisher_mean(rs, ns); RES["cell_corr"][sname] = dict(n_cells=len(ns), fisher_mean=fm[0], ci=[fm[1], fm[2]])
    print("     %s: %d cells, Fisher mean %+.4f CI [%+.4f, %+.4f]" % (sname, len(ns), *fm))
json.dump(RES, open(os.path.join(OUT, "hex_factorisation_fate_diag2.json"), "w"), indent=1, default=float)
print("wrote", os.path.join(OUT, "hex_factorisation_fate_diag2.json"))
