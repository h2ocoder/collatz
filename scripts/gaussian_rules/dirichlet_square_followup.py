"""Item 2b follow-up: three bookkeeping checks on the caches written by dirichlet_square.py.

 1. Small-prime share of D(s): contribution of each of the first primes (q = 5, 13, 17, 29, ...) to D_exact(s), and the
    part of the M = 50 / 200 truncation error that is the single prime q = 13 (theta4 = 0.2513, 0.0013 from the 1/4 tongue,
    c = 358.7 = 2.1 c_0), i.e. the spike that a degree-M trigonometric polynomial cannot resolve.
 2. The m maximising |P_m(s)| (m = 24675 for all three s): fractional parts {m theta4(q)} for the first primes, to show
    it is a simultaneous alignment of the dominant small primes (a small-prime effect, not an arithmetic one).
 3. Fourier mass bookkeeping: sum_{m>=1} |c_m| vs the lower bound (c(0) - c_0)/2 = sum_{m>=1} c_m (exact, from the
    Fourier series at theta = 0), on both lattices, so the ratio sum|c_m|_square / sum|c_m|_hex = 2715/2147 is traced
    to c(0) = R^2/(4 kappa^2) vs R^2/(6 kappa^2).
Writes dirichlet_square_followup.log / .json.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/dirichlet_square_followup.py
"""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
LOG = os.path.join(HERE, "dirichlet_square_followup.log"); _f = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _f.write(s + "\n"); _f.flush()

R = 60; KAPPA_SQ = math.sqrt(1 / 6); KAPPA_HEX = 0.372
out = {}
d = np.load(os.path.join(HERE, "dirichlet_square_prime_counts.npz")); P, T, c = d["P"], d["T"], d["c_exact"]
pm = np.load(os.path.join(HERE, "dirichlet_square_Pm.npz")); S50, S200 = pm["S50"], pm["S200"]
res = json.load(open(os.path.join(HERE, "dirichlet_square.json")))
cB = np.load(os.path.join(HERE, "gauss_model_grid_262144.npz"))["cg"]
G = len(cB); F = np.fft.fft(cB) / G; cm = (F * np.exp(-1j * np.pi * np.arange(G) / G)).real

log("== 1. small-prime shares of D(s) and of the truncation error ==")
out["shares"] = {}
for s in (1.2, 1.5, 2.0):
    w = 2.0 * P.astype(float) ** (-s); D = float(np.dot(w, c))
    sh = [(int(P[i]), float(w[i] * c[i] / D)) for i in range(8)]
    e50 = float(np.dot(w, S50 - c)); e200 = float(np.dot(w, S200 - c))
    i13 = int(np.where(P == 13)[0][0])
    q13_50 = float(w[i13] * (S50[i13] - c[i13])); q13_200 = float(w[i13] * (S200[i13] - c[i13]))
    out["shares"]["s%g" % s] = dict(D=D, shares=sh, err_M50=e50, err_M50_from_q13=q13_50, err_M200=e200, err_M200_from_q13=q13_200,
                                   S50_at_13=float(S50[i13]), S200_at_13=float(S200[i13]), c_13=float(c[i13]))
    log("  s=%.1f: D = %.4f ; shares q=5..61: %s" % (s, D, " ".join("%d:%.3f" % x for x in sh)))
    log("         M=50 error %+.4f, of which q=13 alone %+.4f (%.0f%%) [S_50 c(0.2513) = %.1f vs c = %.1f] ; M=200 error %+.4f, q=13 part %+.4f (%.0f%%) [S_200 c = %.1f]"
        % (e50, q13_50, 100 * q13_50 / e50, S50[i13], c[i13], e200, q13_200, 100 * q13_200 / e200, S200[i13]))

log("== 2. the m maximising |P_m| (m = 24675): fractional parts {m theta4(q)} at the first primes ==")
m_star = res["Pm_sizes"]["s2"]["argmax"]; out["argmax_m"] = m_star
fr = [(int(P[i]), float((m_star * T[i]) % 1.0), float(math.cos(2 * math.pi * m_star * T[i]))) for i in range(8)]
out["alignment"] = fr
log("  m* = %d = %s ; (q, {m* theta4}, cos): %s" % (m_star, " x ".join(str(f) for f in __import__("sympy").factorint(m_star).items()), " ; ".join("%d: %.3f, %+.3f" % x for x in fr)))
w2 = 2.0 * P.astype(float) ** (-2.0); contrib = w2 * np.cos(2 * math.pi * m_star * T)
log("  s=2: P_m* = %.4f ; from q <= 100: %.4f ; iid sd %.4f" % (contrib.sum(), contrib[P <= 100].sum(), res["Pm_sizes"]["s2"]["sd_iid"]))
out["Pmstar_s2"] = dict(total=float(contrib.sum()), q_le_100=float(contrib[P <= 100].sum()))

log("== 3. Fourier mass: sum |c_m| vs the exact signed sum (c(0) - c_0)/2 ==")
half = G // 2
c0 = cm[0]; signed = float(cm[1:half].sum()); absum = float(np.abs(cm[1:half]).sum()); neg = float(-cm[1:half][cm[1:half] < 0].sum())
c0_sq_at0 = R * R / (4 * KAPPA_SQ ** 2); c0_hex_at0 = R * R / (6 * KAPPA_HEX ** 2)
hex_c0, hex_sum = 181.7560, 2147.0
out["mass"] = dict(square=dict(c0=float(c0), c_at_0=c0_sq_at0, signed_sum=signed, lower_bound=(c0_sq_at0 - c0) / 2, abs_sum=absum, neg_mass=neg, ratio=absum / ((c0_sq_at0 - c0) / 2)),
                   hex=dict(c0=hex_c0, c_at_0=c0_hex_at0, lower_bound=(c0_hex_at0 - hex_c0) / 2, abs_sum=hex_sum, ratio=hex_sum / ((c0_hex_at0 - hex_c0) / 2)),
                   c_at_0_ratio=c0_sq_at0 / c0_hex_at0, abs_sum_ratio=2715.29 / hex_sum)
log("  square: c(0) = %.1f, c_0 = %.2f, sum_{m>=1} c_m = %.2f (= (c(0)-c_0)/2 = %.2f), sum |c_m| = %.2f, negative mass %.1f (%.1f%%), ratio abs/signed = %.3f"
    % (c0_sq_at0, c0, signed, (c0_sq_at0 - c0) / 2, absum, neg, 100 * neg / absum, absum / signed))
log("  hex:    c(0) = R^2/(6 kappa^2) = %.1f, c_0 = %.2f, (c(0)-c_0)/2 = %.1f, sum |c_m| = %.0f (README), ratio = %.3f" % (c0_hex_at0, hex_c0, (c0_hex_at0 - hex_c0) / 2, hex_sum, hex_sum / ((c0_hex_at0 - hex_c0) / 2)))
log("  c(0) ratio square/hex = %.3f ; sum|c_m| ratio = %.3f ; (6/4)(kappa_hex/kappa_sq)^2 = %.3f" % (c0_sq_at0 / c0_hex_at0, 2715.29 / hex_sum, 1.5 * (KAPPA_HEX / KAPPA_SQ) ** 2))
json.dump(out, open(os.path.join(HERE, "dirichlet_square_followup.json"), "w"), indent=1)
log("wrote dirichlet_square_followup.json")
