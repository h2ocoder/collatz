"""verify_bh_calibration_framing_extra.py -- follow-up to verify_bh_calibration_framing.py.

The primes-vs-Bateman-Horn scatter over the 24 line families came out at chi^2/line = 0.22-0.26.  A Poisson
reference (variance = BH) is wrong for a line: the count is a sum over t of Bernoulli(p_t), p_t = C/log f(t),
with p_t up to ~1 at small t, so its variance is sum p_t (1 - p_t) < BH.  Here: the Bernoulli variance per line,
the implied expectation of chi^2/line, and the simulated distribution of (a) mean over lines of
(count - BH)^2 / BH and (b) the properly normalised (count - BH)^2 / var_Bern under the BH-Bernoulli model
(independent t), to see whether the primes are more regular than that model (as the angle statistics are).
"""
import os, sys, math, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hex_prime_angles import load_angles

X = 4000000
P4, T4 = load_angles(X); PSET = set(P4.tolist())
rng = np.random.default_rng(5)


def small_primes(L):
    s = bytearray([1]) * (L + 1); s[0] = s[1] = 0
    for i in range(2, int(L ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(L + 1) if s[i]]


PRIMES_L = small_primes(20000)


def rho_poly(c2, c1, c0, l):
    if l <= 50 or c2 % l == 0: return sum((c2 * t * t + c1 * t + c0) % l == 0 for t in range(l))
    D = (c1 * c1 - 4 * c2 * c0) % l
    return 1 if D == 0 else (2 if pow(D, (l - 1) // 2, l) == 1 else 0)


def bh_const(c2, c1, c0):
    C = 1.0
    for l in PRIMES_L: C *= (1 - rho_poly(c2, c1, c0, l) / l) / (1 - 1 / l)
    return C


def pi_line(k):
    t = np.arange(1, int(math.sqrt(X / 3)) + 3, dtype=np.int64); n = 3 * t * t + 3 * k * t + k * k; ok = (n <= X) & (n > 3)
    return (3, 3 * k, k * k), n[ok]


def unit_line(k):
    a = np.arange(k + 1, int(math.sqrt(X)) + 3, dtype=np.int64); n = a * a - a * k + k * k; ok = (n <= X) & (n > 3)
    return (1, -k, k * k), n[ok]


lines = []
for fam_name, fam in (("pi", pi_line), ("unit", unit_line)):
    for k in (1, 2, 4, 5, 7, 8, 10, 11, 13, 14, 25, 35):
        coeffs, n = fam(k); C = bh_const(*coeffs)
        p = np.minimum(1.0, C / np.log(n.astype(float)))
        cnt = sum(int(v) in PSET for v in n.tolist())
        lines.append(dict(name="%s%d" % (fam_name, k), p=p, BH=float(p.sum()), varB=float((p * (1 - p)).sum()), primes=cnt))
print("%-7s %7s %7s %8s %8s %7s %8s" % ("line", "primes", "BH", "var_Bern", "var/BH", "z_Bern", "p_t>0.5"))
for L in lines:
    print("%-7s %7d %7.1f %8.1f %8.3f %+7.2f %8d" % (L["name"], L["primes"], L["BH"], L["varB"], L["varB"] / L["BH"], (L["primes"] - L["BH"]) / math.sqrt(L["varB"]), int((L["p"] > 0.5).sum())))
chi_pois = np.mean([(L["primes"] - L["BH"]) ** 2 / L["BH"] for L in lines])
chi_bern = np.mean([(L["primes"] - L["BH"]) ** 2 / L["varB"] for L in lines])
print("\nobserved: mean (count-BH)^2/BH = %.3f ; mean (count-BH)^2/var_Bern = %.3f  over %d lines" % (chi_pois, chi_bern, len(lines)))
R = 4000
sp = np.empty(R); sb = np.empty(R)
for r in range(R):
    a = b = 0.0
    for L in lines:
        c = int((rng.random(len(L["p"])) < L["p"]).sum())
        a += (c - L["BH"]) ** 2 / L["BH"]; b += (c - L["BH"]) ** 2 / L["varB"]
    sp[r] = a / len(lines); sb[r] = b / len(lines)
print("BH-Bernoulli model (independent t), %d replicates: mean (count-BH)^2/BH: mean %.3f [5,95] = [%.3f, %.3f], P(<= observed) = %.4f" % (
    R, sp.mean(), *np.percentile(sp, [5, 95]), np.mean(sp <= chi_pois)))
print("                                                 mean (count-BH)^2/var_Bern: mean %.3f [5,95] = [%.3f, %.3f], P(<= observed) = %.4f" % (
    sb.mean(), *np.percentile(sb, [5, 95]), np.mean(sb <= chi_bern)))
# the same restricted to norm >= 1e4 (where p_t <= 0.4 and BH's C/log n is a sensible probability)
sub = []
for fam_name, fam in (("pi", pi_line), ("unit", unit_line)):
    for k in (1, 2, 4, 5, 7, 8, 10, 11, 13, 14, 25, 35):
        coeffs, n = fam(k); n = n[n >= 1e4]; C = bh_const(*coeffs); p = np.minimum(1.0, C / np.log(n.astype(float)))
        sub.append(dict(p=p, BH=float(p.sum()), varB=float((p * (1 - p)).sum()), primes=sum(int(v) in PSET for v in n.tolist())))
cb = np.mean([(L["primes"] - L["BH"]) ** 2 / L["varB"] for L in sub])
sbs = np.empty(R)
for r in range(R):
    sbs[r] = np.mean([((int((rng.random(len(L["p"])) < L["p"]).sum()) - L["BH"]) ** 2 / L["varB"]) for L in sub])
print("norm >= 1e4 only: observed mean (count-BH)^2/var_Bern = %.3f ; model mean %.3f [%.3f, %.3f], P(<= observed) = %.4f ; total primes %d vs BH %.1f" % (
    cb, sbs.mean(), *np.percentile(sbs, [5, 95]), np.mean(sbs <= cb), sum(L["primes"] for L in sub), sum(L["BH"] for L in sub)))
json.dump(dict(chi_pois=chi_pois, chi_bern=chi_bern, model_pois=[float(sp.mean()), *map(float, np.percentile(sp, [5, 95]))], model_bern=[float(sb.mean()), *map(float, np.percentile(sb, [5, 95]))],
               p_pois=float(np.mean(sp <= chi_pois)), p_bern=float(np.mean(sb <= chi_bern)), ge1e4=dict(obs=cb, model=[float(sbs.mean()), *map(float, np.percentile(sbs, [5, 95]))], p=float(np.mean(sbs <= cb)))),
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_bh_calibration_framing_extra.json"), "w"), indent=1)
