"""verify_prime-angles-null_1.py -- skeptical re-check of claim (b) of prime_angles_null.py (the exclusion ladder).

Claim under test (build agent "prime-angles-null", 2026-10-03):
    theta4 = (4/pi) asin(|A-B|/sqrt(2q)),  1 - theta4 = (4/pi) asin(B/sqrt q)   exactly on all 141,502 cached primes;
    A - B odd  =>  theta4 >= (4/pi) asin(1/sqrt(2q)) > 2 sqrt2/(pi sqrt q), equality iff A = B+1 (q = 2k^2+2k+1);
                  1 - theta4 >= (4/pi) asin(1/sqrt q) > 4/(pi sqrt q),        equality iff B = 1   (q = k^2+1);
    minima over the cache 0.900316 (= 2 sqrt2/pi) at q = 3979021 = (1411,1410) and 1.273240 (= 4/pi) at q = 3960101 = (1990,1).

What this script checks, independently of prime_angles_null.py:
  1. cache completeness: the cached P equals the sieve's primes q = 1 mod 4, q <= 4e6 (count), A^2 + B^2 = q, A > B > 0;
  2. convention: cached T equals (-4 atan2(B, A)/pi) mod 1 and equals gauss.rotation_theta(pbar, p)[1] (the dynamical theta4);
  3. the two asin identities (float64 max error, and mpmath 40-digit check on the extremal primes and a random sample);
  4. parity and range of A - B and B; the two bounds; the equality sets (A = B+1, B = 1) exactly;
  5. the minima of theta4 sqrt q and (1 - theta4) sqrt q, the attaining primes, their primality (sympy), whether they are the
     largest rung members <= 4e6, and how far the minima sit ABOVE the limiting constants 2 sqrt2/pi and 4/pi (strict bound);
  6. the first OEIS-style terms of the two rung families, for comparison with A027862 / A001844 / A002496;
  7. convention-dependence of the 'two-sided asymmetric' statement: with both conjugates (prime ideals) the exclusion zone
     around theta4 = 0 on the circle is symmetric; the innermost rungs on each side are listed;
  8. hex constants quoted in the comparison (3/pi, 3 sqrt3/pi) and, if the hex cache is present, the hex minima.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_prime-angles-null_1.py
"""
import os, sys, json, math, time
import numpy as np
import mpmath as mp
import sympy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gauss_prime_angles import load_angles, primes_upto  # noqa: E402
from gauss import rotation_theta, conj  # noqa: E402

LOGF = os.path.join(HERE, "verify_prime-angles-null_1.log"); LOG = []; OUT = {}; t0 = time.time()


def say(s=""):
    print(s, flush=True); LOG.append(s)
    with open(LOGF, "w", encoding="utf-8") as f: f.write("\n".join(LOG) + "\n")


X = 4000000
P, T, A, B = load_angles(X)
P = P.astype(np.int64); A = A.astype(np.int64); B = B.astype(np.int64)
say("verify_prime-angles-null_1.py  (claim (b): exclusion ladder)")

# ---- 1. cache completeness and representatives
pr = primes_upto(X); p1 = pr[pr % 4 == 1]
ok_set = (len(p1) == len(P)) and bool(np.all(p1 == P))
say("1. cache: %d primes; sieve primes = 1 mod 4, <= %d: %d; identical arrays: %s" % (len(P), X, len(p1), ok_set))
say("   A^2 + B^2 = q for all: %s ; A > B > 0 for all: %s ; max q = %d ; min q = %d" % (bool(np.all(A * A + B * B == P)), bool(np.all((A > B) & (B > 0))), P.max(), P.min()))
OUT["cache"] = dict(n=int(len(P)), sieve_n=int(len(p1)), identical=ok_set, sum_of_squares=bool(np.all(A * A + B * B == P)), ordered=bool(np.all((A > B) & (B > 0))))

# ---- 2. convention of T
T_re = (-4.0 * np.arctan2(B.astype(float), A.astype(float)) / math.pi) % 1.0
dT = np.max(np.abs(T - T_re))
idx = np.concatenate([np.arange(3000), np.random.default_rng(1).choice(len(P), 3000, replace=False)])
dyn = np.array([rotation_theta(conj((int(A[i]), int(B[i]))), (int(A[i]), int(B[i])))[1] for i in idx])
d_dyn = np.max(np.abs(dyn - T[idx])); d_dyn_circ = np.max(np.minimum(np.abs(dyn - T[idx]), 1 - np.abs(dyn - T[idx])))
say("2. convention: max |T - ((-4 atan2(B,A)/pi) mod 1)| = %.1e ; vs gauss.rotation_theta(pbar, p)[1] on %d primes: max |diff| = %.1e (circular %.1e)" % (dT, len(idx), d_dyn, d_dyn_circ))
say("   T in (0, 1) for all: %s ; min T = %.3e ; max T = %.10f" % (bool(np.all((T > 0) & (T < 1))), T.min(), T.max()))
OUT["convention"] = dict(max_dT=float(dT), max_d_dyn=float(d_dyn_circ), all_in_open_unit_interval=bool(np.all((T > 0) & (T < 1))))

# ---- 3. the asin identities
sq = np.sqrt(P.astype(float)); K = A - B
e1 = np.abs(T - (4 / math.pi) * np.arcsin(K / (math.sqrt(2) * sq))); e2 = np.abs((1 - T) - (4 / math.pi) * np.arcsin(B / sq))
say("3. identities (float64): max |theta4 - (4/pi) asin((A-B)/sqrt(2q))| = %.2e (claim 4.4e-16) ; max |1 - theta4 - (4/pi) asin(B/sqrt q)| = %.2e (claim 3.3e-16)" % (e1.max(), e2.max()))
mp.mp.dps = 40
def mp_check(i):
    a, b, q = int(A[i]), int(B[i]), int(P[i])
    th = (-4 * mp.atan2(b, a) / mp.pi) % 1
    f1 = 4 / mp.pi * mp.asin(mp.mpf(a - b) / mp.sqrt(2 * q)); f2 = 4 / mp.pi * mp.asin(mp.mpf(b) / mp.sqrt(q))
    return float(abs(th - f1)), float(abs(1 - th - f2))
sample = list(idx[:200]) + [int(np.argmin(T * sq)), int(np.argmin((1 - T) * sq)), 0, len(P) - 1]
mpe = np.array([mp_check(i) for i in sample])
say("   mpmath 40 digits on %d primes (incl. both extremal primes, first and last): max errors %.1e / %.1e  -> the identities are exact (they are the addition formula sin(pi/4 - phi) = (cos phi - sin phi)/sqrt2 and sin phi = B/sqrt q)" % (len(sample), mpe[:, 0].max(), mpe[:, 1].max()))
OUT["identities"] = dict(float_err=[float(e1.max()), float(e2.max())], mp_err=[float(mpe[:, 0].max()), float(mpe[:, 1].max())])

# ---- 4. parity, bounds, equality sets
odd = bool(np.all(K % 2 == 1)); say("4. A - B odd for all: %s ; min A-B = %d ; min B = %d ; (A+B) odd for all: %s" % (odd, K.min(), B.min(), bool(np.all((A + B) % 2 == 1))))
lb1 = (4 / math.pi) * np.arcsin(1 / (math.sqrt(2) * sq)); lb2 = (4 / math.pi) * np.arcsin(1 / sq)
viol1 = int(np.sum(T < lb1 - 1e-13)); viol2 = int(np.sum(1 - T < lb2 - 1e-13))
eq1 = np.abs(T - lb1) < 1e-13; eq2 = np.abs((1 - T) - lb2) < 1e-13
say("   theta4 >= (4/pi) asin(1/sqrt(2q)): violations %d ; equality cases %d = #(A = B+1) %d ; sets identical: %s" % (viol1, int(eq1.sum()), int(np.sum(K == 1)), bool(np.all(eq1 == (K == 1)))))
say("   1 - theta4 >= (4/pi) asin(1/sqrt q): violations %d ; equality cases %d = #(B = 1) %d ; sets identical: %s" % (viol2, int(eq2.sum()), int(np.sum(B == 1)), bool(np.all(eq2 == (B == 1)))))
# strictness of the linearised bounds
c45, cu = 2 * math.sqrt(2) / math.pi, 4 / math.pi
s1 = T * sq; s2 = (1 - T) * sq
say("   linearised bounds strict: min theta4 sqrt q - 2 sqrt2/pi = %.3e > 0: %s ; min (1-theta4) sqrt q - 4/pi = %.3e > 0: %s" % (s1.min() - c45, s1.min() > c45, s2.min() - cu, s2.min() > cu))
OUT["bounds"] = dict(all_odd=odd, viol=[viol1, viol2], eq_counts=[int(eq1.sum()), int(eq2.sum())], rung_counts=[int(np.sum(K == 1)), int(np.sum(B == 1))],
                     eq_sets_match=[bool(np.all(eq1 == (K == 1))), bool(np.all(eq2 == (B == 1)))], gap_above_constant=[float(s1.min() - c45), float(s2.min() - cu)])

# ---- 5. the minima
i1, i2 = int(np.argmin(s1)), int(np.argmin(s2))
q1, a1, b1 = int(P[i1]), int(A[i1]), int(B[i1]); q2, a2, b2 = int(P[i2]), int(A[i2]), int(B[i2])
say("5. min theta4 sqrt q = %.9f at q = %d = (%d,%d), prime: %s, A = B+1: %s ; 2 sqrt2/pi = %.9f ; exact (4/pi) asin(1/sqrt(2q)) sqrt q = %.9f" % (
    s1.min(), q1, a1, b1, sympy.isprime(q1), a1 == b1 + 1, c45, (4 / math.pi) * math.asin(1 / math.sqrt(2 * q1)) * math.sqrt(q1)))
say("   min (1-theta4) sqrt q = %.9f at q = %d = (%d,%d), prime: %s, B = 1: %s ; 4/pi = %.9f ; exact (4/pi) asin(1/sqrt q) sqrt q = %.9f" % (
    s2.min(), q2, a2, b2, sympy.isprime(q2), b2 == 1, cu, (4 / math.pi) * math.asin(1 / math.sqrt(q2)) * math.sqrt(q2)))
# are they the largest rung members <= 4e6?
k1_max = max(2 * k * k + 2 * k + 1 for k in range(1, 1500) if 2 * k * k + 2 * k + 1 <= X and sympy.isprime(2 * k * k + 2 * k + 1))
j1_max = max(a * a + 1 for a in range(2, 2001) if a * a + 1 <= X and sympy.isprime(a * a + 1))
say("   largest prime 2k^2+2k+1 <= 4e6: %d (= q1: %s) ; largest prime k^2+1 <= 4e6: %d (= q2: %s)" % (k1_max, k1_max == q1, j1_max, j1_max == q2))
say("   claimed 6-digit equalities: %.6f vs %.6f (same to 6 dp: %s, differ at %.1e) ; %.6f vs %.6f (same to 6 dp: %s, differ at %.1e)" % (
    s1.min(), c45, "%.6f" % s1.min() == "%.6f" % c45, s1.min() - c45, s2.min(), cu, "%.6f" % s2.min() == "%.6f" % cu, s2.min() - cu))
OUT["minima"] = dict(min1=float(s1.min()), q1=q1, rep1=[a1, b1], prime1=bool(sympy.isprime(q1)), c45=c45, min2=float(s2.min()), q2=q2, rep2=[a2, b2], prime2=bool(sympy.isprime(q2)), cu=cu, k1_max=k1_max, j1_max=j1_max)

# ---- 6. rung families vs OEIS
fam1 = [2 * k * k + 2 * k + 1 for k in range(1, 40) if sympy.isprime(2 * k * k + 2 * k + 1)][:12]
fam2 = [k * k + 1 for k in range(1, 60) if sympy.isprime(k * k + 1)][:12]
cen = [2 * k * k + 2 * k + 1 for k in range(0, 12)]
say("6. primes 2k^2+2k+1 (claim: A027862): %s" % fam1)
say("   centred squares 2k^2+2k+1 (claim: A001844): %s" % cen)
say("   primes k^2+1 (claim: A002496): %s   <- note 2 = 1^2+1 is in A002496 but is ramified (A = B = 1), not in the cache" % fam2)
say("   cached B = 1 primes start: %s ; cached A = B+1 primes start: %s" % (P[B == 1][:8].tolist(), P[K == 1][:8].tolist()))
OUT["families"] = dict(f1=fam1, cen=cen, f2=fam2)

# ---- 7. convention dependence of the asymmetry statement
U = np.concatenate([T, 1 - T]); Q = np.concatenate([P, P]); sqU = np.sqrt(Q.astype(float))
near0 = U * sqU; near1 = (1 - U) * sqU
rungs_full = np.sort(np.unique(np.round(np.concatenate([near0[near0 < 4.2], near1[near1 < 4.2]]), 2)))
say("7. both conjugates (prime ideals, N = %d angles): min (U sqrt q) above 0 = %.6f ; min ((1-U) sqrt q) below 1 = %.6f -> SYMMETRIC exclusion zone of half-width ~ 2 sqrt2/pi; the 4/pi gap is the second rung on both sides" % (len(U), near0.min(), near1.min()))
say("   rung positions (U sqrt q, rounded, < 4.2) seen on each side with both conjugates: %s" % rungs_full[:12].tolist())
say("   with the A > B > 0 representative only: side theta4 -> 0 rungs %s ; side theta4 -> 1 rungs %s" % (
    np.sort(np.unique(np.round(s1[s1 < 4.2], 2)))[:6].tolist(), np.sort(np.unique(np.round(s2[s2 < 4.2], 2)))[:6].tolist()))
say("   => 'two-sided and asymmetric (0.900 one side, 1.273 the other)' is a statement about the representative convention arg p in (0, pi/4), not about the prime-ideal angle set.")
OUT["symmetry"] = dict(min_near0_full=float(near0.min()), min_near1_full=float(near1.min()), rungs_full=rungs_full[:12].tolist())

# ---- 8. hex constants
say("8. hex constants quoted: 3/pi = %.4f ; 3 sqrt3/pi = %.4f ; Z[i]: 2 sqrt2/pi = %.4f ; 4/pi = %.4f" % (3 / math.pi, 3 * math.sqrt(3) / math.pi, c45, cu))
hexf = os.path.join(HERE, "..", "bounce", "hex_prime_angles_4000000.npz")
if os.path.exists(hexf):
    d = np.load(hexf); keys = d.files; say("   hex cache fields: %s" % keys)
    if "T" in keys and "P" in keys:
        Th, Ph = d["T"], d["P"].astype(float); sh = np.sqrt(Ph)
        say("   hex: min theta6 sqrt p = %.4f (3/pi = %.4f) ; min (1-theta6) sqrt p = %.4f (3 sqrt3/pi = %.4f) ; N = %d" % ((Th * sh).min(), 3 / math.pi, ((1 - Th) * sh).min(), 3 * math.sqrt(3) / math.pi, len(Th)))
        OUT["hex"] = dict(min_t6=float((Th * sh).min()), min_1mt6=float(((1 - Th) * sh).min()), n=int(len(Th)))

say("\ndone in %.1fs" % (time.time() - t0))
with open(os.path.join(HERE, "verify_prime-angles-null_1.json"), "w") as f: json.dump(OUT, f, indent=1)
