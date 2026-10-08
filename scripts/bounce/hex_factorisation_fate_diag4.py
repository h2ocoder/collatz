"""hex_factorisation_fate_diag4.py -- is the small-norm correlation between T and the local prime count a property
of hex Collatz dynamics, or a chance alignment of one rule's angular T-profile with the fixed prime field?

diag3 left one non-null item for the Family-A rule mu = 2, rho = 1: inside fine norm bins with 2000 <= N <= 16875,
corr(T27, local prime count) = -0.14 at the point itself against +0.03 +- 0.05 for radially displaced counts.  The
prime field is fixed, so a DIFFERENT convergent rule gives an independent T: if the correlation is chance alignment
it comes out with a random sign and size; if prime-rich neighbourhoods really converge faster it recurs.

Rules (all Family A, pi | z -> z/pi, else z -> mu z + rho u):
  A1  mu = 2,       rho = 1      (universal 18-cycle; the original)
  A2  mu = 2 - w,   rho = -w^2   (same 18-cycle, README section 3)
  A3  mu = 2w,      rho = w      (three rotated 6-cycles; T = steps to any of them)
      RESULT: A3 is NOT an independent test.  step_A3(z) = 2wz + wu = w * step_A1(z), and multiplying by a unit never
      changes pi-divisibility, so the decision sequence and T are identical to A1 (confirmed: every number below agrees
      to four decimals).  Only A2 is an independent rule.
For each rule, R = 400: T27 = T minus (z mod 27, v_pi) class mean; the Fisher-mean within-bin correlation with the
local count by norm range at radial shifts s in {0, +-18, +-36}; and translation shifts v with 6 | v (mod-2 and mod-3
alignment preserved), |v| ~ 12..42.  Also for A1: the correlation by neighbour shell (which neighbours carry it),
and corr(T27, [2 | z]) (the parity channel).  Output: stdout and hex_factorisation_fate_diag4.json.
"""
from __future__ import annotations
import sys, os, math, json
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, norm, to_complex, pi_divides, div_pi, mul, UNITS
from modulus_scan import conj
import hex_factorisation_fate as H
from hex_factorisation_fate_followup import valuation

OUT = os.path.dirname(os.path.abspath(__file__)); RES = {}
R = 400
pad = 13; ar = H.EisArith(3 * (R + pad) ** 2 + 10); g, S = H.prime_grid(R, pad, ar)
n_ = 2 * R + 1
A, Bv = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing="ij")
Ng = (A * A - A * Bv + Bv * Bv).astype(float); vg = Ng > 0; lNg = np.log(np.where(vg, Ng, 1.0))
lc_grid = H.local_counts(g, S, R).astype(float)
lc_res_grid = np.zeros((n_, n_)); lc_res_grid[vg] = H.ols_resid(lc_grid[vg], H.poly3(lNg[vg]))
pgw = g[S - R: S + R + 1, S - R: S + R + 1].astype(float)
ranges = [(2000, 16875), (16875, 60000), (60000, 150000), (150000, 500000)]

def fisher_mean(rs, ns):
    zs = np.arctanh(np.clip(rs, -0.999, 0.999)); w = np.asarray(ns, float) - 3
    zm = (zs * w).sum() / w.sum(); se = 1 / math.sqrt(w.sum())
    return math.tanh(zm), math.tanh(zm - 1.96 * se), math.tanh(zm + 1.96 * se)

def find_cycles(step, starts):
    pts = set()
    for z0 in starts:
        seen = {}; z = z0; i = 0
        while z not in seen and i < 100000:
            seen[z] = i; z = step(z); i += 1
        if z in seen:
            w = z
            while True:
                pts.add(w); w = step(w)
                if w == z: break
    return pts

RULES = {"A1 mu=2 rho=1": ((2, 0), (1, 0)), "A2 mu=2-w rho=-w2": ((2, -1), (1, 1)), "A3 mu=2w rho=w": ((0, 2), (0, 1))}
for name, (mu, rho) in RULES.items():
    step = make_rule(mu, rho)
    cyc = find_cycles(step, [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1), (5, 2), (7, -3), (2, 9), (11, 4)])
    T, PK = H.sweep_T(step, cyc, R)
    rows = list(H.build_table(R, ar, g, S, with_conj=False)[0].values())        # units only: A3 is not conjugation-symmetric
    for r in rows:
        zz = r["z"]; a, b = r["zr"]; r["T"] = T[zz]; r["c27"] = (a % 27) * 27 + b % 27; r["vpi"] = valuation(zz, pi_divides, div_pi)
        c = to_complex(zz); r["rad"] = abs(c)
    n = len(rows); y = H.cols(rows, "T"); Nz = H.cols(rows, "N"); logN = np.log(Nz); rad = H.cols(rows, "rad")
    c27v = H.relabel(H.relabel(H.cols(rows, "c27", int)) * 16 + np.minimum(H.cols(rows, "vpi", int), 15))
    y27 = H.group_demean(y, c27v); nb = H.norm_bins(logN, n // 250)
    cz = np.array([to_complex(r["z"]) for r in rows]); zab = np.array([r["z"] for r in rows])
    out = dict(cycle_points=len(cyc), n_classes=int(n), T_max=int(y.max()), radial={}, translation={})
    print("\n=== %s: %d cycle points, %d unit classes, T max %d ===" % (name, len(cyc), n, int(y.max())))
    def corr_by_range(x, ok):
        rec = {}; line = ""
        for lo, hi in ranges:
            rs = []; ns = []
            for k in range(nb.max() + 1):
                s = np.where((nb == k) & ok & (Nz >= lo) & (Nz < hi))[0]
                if len(s) >= 50: rs.append(H.corr(y27[s], x[s])); ns.append(len(s))
            fm = fisher_mean(rs, ns) if ns else (float("nan"),) * 3
            rec["N[%d,%d)" % (lo, hi)] = dict(fisher_mean=fm[0], ci=[fm[1], fm[2]]); line += " %+8.4f [%+.3f,%+.3f]" % fm
        return rec, line
    print("     radial shift s     " + "".join(" %22s" % ("N[%d,%d)" % (lo, hi)) for lo, hi in ranges))
    for s_ in (0, 18, -18, 36, -36):
        f = (rad + s_) / rad; cs = cz * f
        bb = np.rint(cs.imag / (math.sqrt(3) / 2)).astype(int); aa = np.rint(cs.real + bb / 2).astype(int)
        ok = (np.abs(aa) <= R) & (np.abs(bb) <= R) & (rad + s_ > 10)
        x = np.full(n, np.nan); x[ok] = lc_res_grid[aa[ok] + R, bb[ok] + R]
        rec, line = corr_by_range(x, ok); out["radial"][str(s_)] = rec; print("     %+18d" % s_ + line)
    print("     translation v (6|v)" )
    for v in ((6, 0), (12, 6), (0, 18), (-18, -12), (24, 0), (30, 12), (-6, 24), (36, 18), (0, -42)):
        aa = zab[:, 0] + v[0]; bb = zab[:, 1] + v[1]; ok = (np.abs(aa) <= R) & (np.abs(bb) <= R)
        x = np.full(n, np.nan); x[ok] = lc_res_grid[aa[ok] + R, bb[ok] + R]
        rec, line = corr_by_range(x, ok); out["translation"][str(v)] = rec
        print("     %18s" % ("v=%s |v|=%.1f" % (v, math.sqrt(norm(v)))) + line)
    if name.startswith("A1"):
        # shell decomposition of the local count (which neighbours carry the correlation), N in [2000, 16875)
        shells = sorted({x * x - x * y + y * y for (x, y) in H.NEIGH})
        print("     shell decomposition, N in [2000, 16875): corr(T27, #primes in shell N(w) = m)")
        sh = {}
        for m in shells:
            offs = [(x, y) for (x, y) in H.NEIGH if x * x - x * y + y * y == m]
            cnt = np.zeros((n_, n_))
            for (x_, y_) in offs: cnt += g[S - R + x_: S + R + 1 + x_, S - R + y_: S + R + 1 + y_]
            xv = cnt[zab[:, 0] + R, zab[:, 1] + R]
            rs = []; ns = []
            for k in range(nb.max() + 1):
                s = np.where((nb == k) & (Nz >= 2000) & (Nz < 16875))[0]
                if len(s) >= 50 and xv[s].std() > 0: rs.append(H.corr(y27[s], xv[s])); ns.append(len(s))
            fm = fisher_mean(rs, ns); sh[str(m)] = dict(n_points=len(offs), fisher_mean=fm[0], ci=[fm[1], fm[2]])
            print("        N(w) = %2d (%2d points): %+.4f [%+.4f, %+.4f]" % (m, len(offs), *fm))
        out["shells_N2000_16875"] = sh
        even = np.array([(r["z"][0] % 2 == 0 and r["z"][1] % 2 == 0) for r in rows], float)
        rs = []; ns = []
        for k in range(nb.max() + 1):
            s = np.where((nb == k) & (Nz >= 2000) & (Nz < 16875))[0]
            if len(s) >= 50: rs.append(H.corr(y27[s], even[s])); ns.append(len(s))
        fm = fisher_mean(rs, ns); out["parity_channel_N2000_16875"] = dict(corr_T27_even=fm[0], ci=[fm[1], fm[2]])
        print("     parity channel, N in [2000, 16875): corr(T27, [2 | z]) = %+.4f [%+.4f, %+.4f]" % fm)
    RES[name] = out
json.dump(RES, open(os.path.join(OUT, "hex_factorisation_fate_diag4.json"), "w"), indent=1, default=float)
print("wrote", os.path.join(OUT, "hex_factorisation_fate_diag4.json"))
