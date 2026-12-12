"""hex_factorisation_fate_diag.py -- diagnosing a discrepancy in the Family-A (mod 3) factorisation probe.

hex_factorisation_fate.py (window R = 150) found partial corr(T residual, local Eisenstein-prime excess) = -0.013,
CI [-0.031, +0.009].  hex_factorisation_fate_followup.py part A, restricted to the inscribed disc N <= 16875 of
that window (the same 5199 symmetry classes), found -0.105 (z = -7.6) with controls fitted inside the disc, and
+0.004 on the outer annulus of the R = 400 window.  This script asks where the disc number comes from, with the
least modelling possible:

 1. inside fine norm bins (~200 classes each) the correlation of T with the RAW local prime count (no fits), and
    of T demeaned by z mod 27 with the raw count; per-bin values and their Fisher-weighted mean, for the disc and
    for the corners of the R = 150 window separately;
 2. the main run's statistic reproduced exactly (controls fitted on the whole R = 150 set), then the same
    correlation restricted to the disc; then controls fitted inside the disc; and the disc split by norm range;
 3. the local count by z mod 2: an even z has 36 of its 126 neighbours divisible by 2 (never prime) against 30
    for the other three classes, so lc depends on z mod 2 by ~1.5 counts; T must not (the placebo), checked;
 4. the within-bin distribution of the local count across T values (the discrete T bands).
"""
from __future__ import annotations
import sys, os, math
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, norm
import hex_factorisation_fate as H

R = 150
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
    r["T"] = T[r["z"]]; a, b = r["zr"]; r["c27"] = (a % 27) * 27 + b % 27; r["even"] = int(r["z"][0] % 2 == 0 and r["z"][1] % 2 == 0)
n = len(rows); y = H.cols(rows, "T"); Nz = H.cols(rows, "N"); logN = np.log(Nz); lc = H.cols(rows, "lc"); c27 = H.relabel(H.cols(rows, "c27", int))
even = H.cols(rows, "even", int); X0 = H.poly3(logN)
disc = Nz <= 16875
print("R = %d: %d classes, %d in the disc N <= 16875, %d in the corners" % (R, n, disc.sum(), (~disc).sum()))

def fisher_mean(rs, ns):
    zs = np.arctanh(np.clip(rs, -0.999, 0.999)); w = np.array(ns) - 3
    zm = (zs * w).sum() / w.sum(); se = 1 / math.sqrt(w.sum())
    return math.tanh(zm), math.tanh(zm - 1.96 * se), math.tanh(zm + 1.96 * se)

# 1. bin-stratified correlations with the raw count
y27 = H.group_demean(y, c27)                     # T minus its mod-27 class mean (over the whole window)
for label, m in (("disc", disc), ("corners", ~disc)):
    idx = np.where(m)[0]; nb = H.norm_bins(logN[idx], max(5, len(idx) // 200))
    rs_raw = []; rs_27 = []; ns = []; rows_out = []
    for k in range(nb.max() + 1):
        s = idx[nb == k]
        if len(s) < 30: continue
        r_raw = H.corr(y[s], lc[s]); r_27 = H.corr(y27[s], lc[s]); rs_raw.append(r_raw); rs_27.append(r_27); ns.append(len(s))
        rows_out.append((math.exp(logN[s].mean()), len(s), r_raw, r_27, y[s].std(), lc[s].std()))
    fm = fisher_mean(rs_raw, ns); fm27 = fisher_mean(rs_27, ns)
    print("\n[1] %s: within-bin corr(T, raw lc): Fisher mean %+.4f CI [%+.4f, %+.4f]; corr(T - mod27 mean, raw lc): %+.4f CI [%+.4f, %+.4f]  (%d bins)" % (label, *fm, *fm27, len(ns)))
    print("     %10s %6s %10s %10s %8s %8s" % ("mean N", "n", "r(T,lc)", "r(T27,lc)", "sd T", "sd lc"))
    for ro in rows_out: print("     %10.0f %6d %+10.3f %+10.3f %8.2f %8.2f" % ro)

# 2. the main run's statistic and its restrictions
def partial(y, lc_ex, Xc, g, sel=None):
    r1 = H.fwl_resid(y, Xc, g); xd = H.group_demean(lc_ex, g); Xd = np.column_stack([np.ones(len(y)), H.group_demean(Xc, g)])
    x1 = xd - Xd @ np.linalg.lstsq(Xd, xd, rcond=None)[0]
    if sel is None: return H.corr(r1, x1)
    return H.corr(r1[sel], x1[sel])
lc30 = H.group_demean(lc, H.norm_bins(logN, 30))
print("\n[2] main-run definition (controls fitted on the whole R=150 set, lc demeaned by 30 bins over the set):")
print("     all classes      %+.4f   (main run reported -0.0127)" % partial(y, lc30, X0, c27))
print("     restricted: disc %+.4f   corners %+.4f" % (partial(y, lc30, X0, c27, disc), partial(y, lc30, X0, c27, ~disc)))
from hex_factorisation_fate_followup import lc_excess_of
idx = np.where(disc)[0]
print("     controls fitted INSIDE the disc, lc_excess trend-removed + fine bins inside the disc: %+.4f" % partial(y[idx], lc_excess_of(lc[idx], logN[idx]), X0[idx], H.relabel(c27[idx])))
print("     controls fitted INSIDE the disc, lc demeaned by 30 bins inside the disc:            %+.4f" % partial(y[idx], H.group_demean(lc[idx], H.norm_bins(logN[idx], 30)), X0[idx], H.relabel(c27[idx])))
print("     controls fitted INSIDE the disc, RAW lc (residualised on the controls only):         %+.4f" % partial(y[idx], lc[idx], X0[idx], H.relabel(c27[idx])))
for lo, hi in ((1, 500), (500, 2000), (2000, 8000), (8000, 16875)):
    s = np.where((Nz >= lo) & (Nz <= hi))[0]
    print("     disc slice %5d <= N <= %5d (n %5d): controls inside slice, raw lc: %+.4f ; whole-set controls restricted: %+.4f"
          % (lo, hi, len(s), partial(y[s], lc[s], X0[s], H.relabel(c27[s])), partial(y, lc30, X0, c27, (Nz >= lo) & (Nz <= hi))))

# 3. z mod 2
r1 = H.fwl_resid(y, X0, c27); lcr = H.ols_resid(lc, X0)
print("\n[3] z mod 2: mean lc residual (after poly3 log N) even %+.3f vs other %+.3f; mean T residual even %+.3f vs other %+.3f; corr(lc resid, even) %+.3f, corr(T resid, even) %+.3f"
      % (lcr[even == 1].mean(), lcr[even == 0].mean(), r1[even == 1].mean(), r1[even == 0].mean(), H.corr(lcr, even.astype(float)), H.corr(r1, even.astype(float))))

# 4. lc across T bands inside bins (disc)
print("\n[4] disc: within fine norm bins, mean lc residual (lc minus bin mean) by T minus bin-median T:")
nb = H.norm_bins(logN[idx], max(5, len(idx) // 200)); lcd = H.group_demean(lc[idx], nb); dT = y[idx] - np.array([np.median(y[idx][nb == k]) for k in range(nb.max() + 1)])[nb]
for d in sorted(set(np.round(dT).astype(int))):
    m = np.round(dT).astype(int) == d
    if m.sum() >= 40: print("     T - median %+3d: n %5d  mean lc resid %+.3f (se %.3f)" % (d, m.sum(), lcd[m].mean(), lcd[m].std() / math.sqrt(m.sum())))
