"""verify_bh_calibration_framing_extra2.py -- robustness of the sub-Bernoulli scatter of prime counts along lattice lines.

Extends verify_bh_calibration_framing_extra.py from 24 to all pi-lines k = 1..40 (3 does not divide k) and unit-lines
b = 1..40 at norm <= 4e6: per line, primes vs Bateman-Horn; the statistic S = mean over lines of (count - BH)^2 / var_Bern
with var_Bern = sum_t p_t (1 - p_t); its distribution under the BH-Bernoulli model (independent t); the same for the
sum over all lines (a thick strip, where Hecke L-function regularity is the expected mechanism); and a Cramer control
(CR_30 replicate counts on the same lines, which should be Bernoulli).  Also the per-line z-scores' histogram.
"""
import os, sys, math, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hex_prime_angles import load_angles

HERE = os.path.dirname(os.path.abspath(__file__))
X = 4000000
P4, T4 = load_angles(X); PSET = set(P4.tolist())
rng = np.random.default_rng(11)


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


# Cramer control: CR_30-type random 'primes' -- every integer n <= X coprime to 6 with no prime factor <= 30 (or n itself prime
# <= 30), included independently with probability q(n) = (split primes in window) / (such integers in window) -- on the integers,
# since the line counts only see norms.  (One integer per norm; the lattice has 2 points per split-prime norm, both on the line.)
def rough_integers(L):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for l in small_primes(L):
        s[2 * l::l] = False
    s[::2] = False; s[::3] = False  # coprime to 6 (prime 2 and 3 themselves are not split primes)
    return np.nonzero(s)[0]


ROUGH = rough_integers(30); ROUGH = ROUGH[ROUGH > 3]
hq = np.maximum(200.0, 0.05 * ROUGH); lo = np.maximum(ROUGH - hq, 7.0); hi = np.minimum(ROUGH + hq, float(X))
npr = np.searchsorted(P4, hi, "right") - np.searchsorted(P4, lo, "left"); nr = np.searchsorted(ROUGH, hi, "right") - np.searchsorted(ROUGH, lo, "left")
QR = np.minimum(1.0, npr / np.maximum(nr, 1))
print("Cramer control pool: %d 30-rough integers coprime to 6 <= 4e6 ; sum q = %.0f (split primes %d)" % (len(ROUGH), QR.sum(), len(P4)))
ROUGH_SET_INDEX = {int(v): i for i, v in enumerate(ROUGH.tolist())}

lines = []
for fam_name, fam, ks in (("pi", pi_line, [k for k in range(1, 41) if k % 3]), ("unit", unit_line, list(range(1, 41)))):
    for k in ks:
        coeffs, n = fam(k); C = bh_const(*coeffs)
        p = np.minimum(1.0, C / np.log(n.astype(float)))
        cnt = sum(int(v) in PSET for v in n.tolist())
        idx = np.array([ROUGH_SET_INDEX.get(int(v), -1) for v in n.tolist()])
        lines.append(dict(name="%s%d" % (fam_name, k), m=k, p=p, BH=float(p.sum()), varB=float((p * (1 - p)).sum()), primes=cnt, rough_idx=idx))
nl = len(lines)
z = np.array([(L["primes"] - L["BH"]) / math.sqrt(L["varB"]) for L in lines])
S_obs = float(np.mean(z ** 2))
tot_obs = sum(L["primes"] for L in lines); tot_BH = sum(L["BH"] for L in lines); tot_var = sum(L["varB"] for L in lines)
print("%d lines: total primes %d vs BH %.1f (Bernoulli sd %.1f, z = %+.2f) ; S = mean z^2 = %.3f ; max |z| = %.2f ; z quantiles [5,25,50,75,95]: %s" % (
    nl, tot_obs, tot_BH, math.sqrt(tot_var), (tot_obs - tot_BH) / math.sqrt(tot_var), S_obs, np.abs(z).max(), np.round(np.percentile(z, [5, 25, 50, 75, 95]), 2).tolist()))
for grp, sel in (("pi-lines", [i for i, L in enumerate(lines) if L["name"].startswith("pi")]), ("unit-lines", [i for i, L in enumerate(lines) if L["name"].startswith("unit")]),
                 ("index {2,3}-smooth", [i for i, L in enumerate(lines) if all(L["m"] % l for l in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37))]),
                 ("index has a prime factor >= 5", [i for i, L in enumerate(lines) if not all(L["m"] % l for l in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37))])):
    print("  %-30s n = %2d : S = %.3f ; sum primes %5d vs BH %7.1f" % (grp, len(sel), np.mean(z[sel] ** 2), sum(lines[i]["primes"] for i in sel), sum(lines[i]["BH"] for i in sel)))
R = 3000
S_mod = np.empty(R); tot_mod = np.empty(R)
for r in range(R):
    acc = 0.0; tt = 0.0
    for L in lines:
        c = int((rng.random(len(L["p"])) < L["p"]).sum()); acc += (c - L["BH"]) ** 2 / L["varB"]; tt += c
    S_mod[r] = acc / nl; tot_mod[r] = tt
print("BH-Bernoulli model, %d reps: S mean %.3f [5,95] = [%.3f, %.3f] ; P(S <= %.3f) = %.5f ; total-count sd %.1f (Bernoulli %.1f)" % (
    R, S_mod.mean(), *np.percentile(S_mod, [5, 95]), S_obs, np.mean(S_mod <= S_obs), tot_mod.std(), math.sqrt(tot_var)))
# Cramer control on the same lines: counts of selected rough integers on each line vs their expectation sum q, normalised by sum q(1-q)
Rc = 300; S_cr = np.empty(Rc)
for r in range(Rc):
    draw = rng.random(len(ROUGH)) < QR
    acc = 0.0
    for L in lines:
        idx = L["rough_idx"]; ok = idx >= 0; qq = QR[idx[ok]]
        c = int(draw[idx[ok]].sum()); e = qq.sum(); v = (qq * (1 - qq)).sum()
        acc += (c - e) ** 2 / v
    S_cr[r] = acc / nl
print("Cramer control (CR_30 on integers), %d reps: S mean %.3f [5,95] = [%.3f, %.3f]  (should be ~1: it is a Bernoulli model)" % (Rc, S_cr.mean(), *np.percentile(S_cr, [5, 95])))
# scale dependence: restrict each line to norm ranges
for lo_n, hi_n in ((1e4, 1e5), (1e5, 1e6), (1e6, X + 1)):
    zz = []
    for fam_name, fam, ks in (("pi", pi_line, [k for k in range(1, 41) if k % 3]), ("unit", unit_line, list(range(1, 41)))):
        for k in ks:
            coeffs, n = fam(k); n = n[(n >= lo_n) & (n < hi_n)]
            if len(n) < 30: continue
            C = bh_const(*coeffs); p = np.minimum(1.0, C / np.log(n.astype(float))); cnt = sum(int(v) in PSET for v in n.tolist())
            zz.append((cnt - p.sum()) / math.sqrt((p * (1 - p)).sum()))
    zz = np.array(zz)
    print("  norm in [%g, %g): %d lines, S = %.3f (Bernoulli 1.0 +- %.2f)" % (lo_n, hi_n, len(zz), np.mean(zz ** 2), math.sqrt(2 / len(zz))))
json.dump(dict(n_lines=nl, S_obs=S_obs, S_model=[float(S_mod.mean()), *map(float, np.percentile(S_mod, [5, 95]))], p=float(np.mean(S_mod <= S_obs)), S_cramer_control=[float(S_cr.mean()), *map(float, np.percentile(S_cr, [5, 95]))],
               z=z.tolist(), names=[L["name"] for L in lines], primes=[L["primes"] for L in lines], BH=[L["BH"] for L in lines], varB=[L["varB"] for L in lines]),
          open(os.path.join(HERE, "verify_bh_calibration_framing_extra2.json"), "w"), indent=1)
