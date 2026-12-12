"""verify_item4_cm.py -- independent skeptic re-check of ITEM 4 part (a) of the Langlands-adjacent loop (2026-10-03).

CLAIM under test (build agent "sato-tate"): the theta series  Theta(tau) = (1/6) sum_{z in Z[w]} z^6 q^{N(z)}
is the weight-7, level-3, nebentypus chi_{-3} CM newform LMFDB 3.7.b.a, coefficient by coefficient; level is 3,
not 27.  (Infinity type alpha^6, Hecke character chi_1((alpha)) = (alpha/|alpha|)^6, conductor (1).)

This script does NOT reuse the build agent's lattice-sum code path.  It checks the claim by three routes that
are independent of each other and of sato_tate_cm.py:

  R1  Multiplicative construction.  For every rational prime p <= 1000: if p = 3, a(3) = (1-w)^6 = -27 (exactly,
      in Z[w]); if p = 1 mod 3, find pi = x + y w with N(pi) = p by brute force and set a(p) = Tr(pi^6);
      if p = 2 mod 3, a(p) = 0.  Prime powers from the degree-2 Hecke recursion
      a(p^{r+1}) = a(p) a(p^r) - chi_{-3}(p) p^6 a(p^{r-1}) (with chi_{-3}(3) = 0), and a(n) multiplicatively.
      This is what "newform of weight 7, nebentypus chi_{-3}, Hecke eigenvalues a(p) = pi^6 + pibar^6" MEANS;
      if it reproduces the LMFDB traces, the Satake/nebentypus bookkeeping is right.  Compared to both
      (i) the LMFDB traces in lmfdb_3_7_b_a.json and (ii) a lattice sum coded here from scratch (sum over ideals
      via one generator per ideal, i.e. x + y w with the sector condition, NOT the /6 trick).
  R2  Modularity, numerically.  f(gamma tau) = chi_{-3}(d) (c tau + d)^7 f(tau) for gamma in Gamma_0(3) (several
      gamma, several tau), and the Fricke involution  f(-1/(3 tau)) = eta 3^{7/2} tau^7 f(tau) with eta forced to be
      i by evaluating at the fixed point tau = i/sqrt3.  A contrasting check that the same identities FAIL for the
      matrix S = [[0,-1],[1,0]] (level 1) shows the test has power.  Level 27 is an oldform statement, not a
      contradiction; the relevant fact is that level 3 already holds, and dim S_7(Gamma_1(3)) = 1 (graded ring of
      Gamma_1(3) is C[E_1, E_3]: dim M_k = floor(k/3) + 1, two cusps), so the form is the unique newform there.
  R3  LMFDB record re-fetched live from the API when the network allows (otherwise the on-disk json is used and
      this is said).  Also the full 1000-trace comparison for m = 2 (weight 13, 3.13.b.a), which the build agent
      only did for 60 traces.

Everything printed is computed here.  matplotlib not needed.  Output: verify_item4_cm.log (same directory).
"""
import os, sys, json, math, cmath, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(HERE, "verify_item4_cm.log"), "w", encoding="utf-8")
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n"); LOG.flush()

t0 = time.time()
NMAX = 1000

# ------------------------------------------------------------------ exact Z[w] arithmetic, w^2 = -1 - w
def emul(a, b):
    x1, y1 = a; x2, y2 = b
    return (x1 * x2 - y1 * y2, x1 * y2 + x2 * y1 - y1 * y2)
def epow(a, n):
    r = (1, 0)
    for _ in range(n): r = emul(r, a)
    return r
def norm(a): x, y = a; return x * x - x * y + y * y
def tr(a): x, y = a; return 2 * x - y

def primes_upto(X):
    s = bytearray([1]) * (X + 1); s[0] = s[1] = 0
    for i in range(2, int(X ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(X + 1) if s[i]]
def chi3(n): return 0 if n % 3 == 0 else (1 if n % 3 == 1 else -1)
def factor(n, P):
    f = {}
    for p in P:
        if p * p > n: break
        while n % p == 0: f[p] = f.get(p, 0) + 1; n //= p
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

say("=" * 100); say("R1  multiplicative construction vs LMFDB traces and vs an independent ideal sum"); say("=" * 100)
P = primes_upto(4000)      # also serves the longer coefficient list used by the modularity test (N2 = 4000)
def find_pi(p):
    R = int(math.isqrt(4 * p // 3)) + 2
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            if x * x - x * y + y * y == p: return (x, y)
    return None
def coeffs_mult(k6, X):
    """a(n), n <= X, for the newform of weight 1 + k6 (k6 = 6 or 12), nebentypus chi_{-3}, a(p) = Tr(pi^k6)."""
    kk = k6  # p^{k-1} = p^k6
    ap = {}
    for p in P:
        if p > X: break
        if p == 3:
            z = epow((1, -1), kk)                          # ONE ideal of norm 3, the ramified (1 - w): a(3) = (1-w)^kk, no trace
            assert z[1] == 0, z; ap[p] = z[0]
        elif p % 3 == 1:
            pi = find_pi(p); assert pi is not None and norm(pi) == p
            ap[p] = tr(epow(pi, kk))
        else: ap[p] = 0
    def a_pr(p, r):
        if r == 0: return 1
        if r == 1: return ap[p]
        return ap[p] * a_pr(p, r - 1) - chi3(p) * p ** kk * a_pr(p, r - 2)
    a = [0] * (X + 1); a[1] = 1
    for n in range(2, X + 1):
        v = 1
        for p, r in factor(n, P).items(): v *= a_pr(p, r)
        a[n] = v
    return a, ap
a7, ap7 = coeffs_mult(6, NMAX)
say("a(3) from (1-w)^6 exactly: %d ; a(7) = %d, a(13) = %d, a(19) = %d  (pi(7) = %s)" % (ap7[3], ap7[7], ap7[13], ap7[19], find_pi(7)))

# independent ideal sum: one generator per nonzero ideal.  The six associates of z are u z, u in <-w>, which rotate
# arg z by multiples of 60 deg; choose the one with argument in [0, 60 deg):  x + y w with x > 0, y >= 0 ... check:
# arg(x + y w) in [0, pi/3)  <=>  y >= 0 and x > y  (w = e^{2 pi i/3}; x + y w = (x - y/2) + i y sqrt3/2, angle < 60 deg
# iff y sqrt3/2 < sqrt3 (x - y/2) iff y < 2x - y iff y < x; angle >= 0 iff y >= 0; exclude y = x = 0).
Rr = int(math.isqrt(4 * NMAX // 3)) + 3
# alpha^6 per ideal is complex in general; the sum over all ideals of a given norm is real (closed under conjugation).
# An element sx + sy w is real iff sy == 0 (imaginary part sy sqrt3/2), and then equals sx.
acc = {}
for x in range(1, Rr + 1):
    for y in range(0, x):
        n = norm((x, y))
        if n <= NMAX:
            z6 = epow((x, y), 6); s = acc.get(n, (0, 0)); acc[n] = (s[0] + z6[0], s[1] + z6[1])
ideal_sum = [0] * (NMAX + 1)
for n, (sx, sy) in acc.items():
    assert sy == 0, (n, sx, sy)
    ideal_sum[n] = sx
# sector test sanity: number of generators enumerated with norm <= NMAX must equal the number of nonzero ideals
# of norm <= NMAX = sum_{n<=NMAX} r(n)/6 where r(n) = #{z: N(z) = n}
r_all = {}
for x in range(-Rr, Rr + 1):
    for y in range(-Rr, Rr + 1):
        n = norm((x, y))
        if 0 < n <= NMAX: r_all[n] = r_all.get(n, 0) + 1
n_ideals_lattice = sum(v // 6 for v in r_all.values()); assert all(v % 6 == 0 for v in r_all.values())
n_ideals_sector = sum(1 for x in range(1, Rr + 1) for y in range(0, x) if norm((x, y)) <= NMAX)
say("sector [0, 60deg) picks exactly one generator per ideal: %d generators vs %d = sum r(n)/6 ideals of norm <= %d: %s" %
    (n_ideals_sector, n_ideals_lattice, NMAX, n_ideals_sector == n_ideals_lattice))

lm = json.load(open(os.path.join(HERE, "lmfdb_3_7_b_a.json")))["data"][0]
trc = lm["traces"]
mm_mult_lmfdb = [n for n in range(1, NMAX + 1) if a7[n] != trc[n - 1]]
mm_mult_sum = [n for n in range(1, NMAX + 1) if a7[n] != ideal_sum[n]]
say("LMFDB on disk: label %s level %d weight %d char %s dim %d cm %s %s ; %d traces" % (lm["label"], lm["level"], lm["weight"], lm["char_orbit_label"], lm["dim"], lm["is_cm"], lm["cm_discs"], len(trc)))
say("  multiplicative a(n) vs LMFDB traces, n <= %d: %d mismatches %s" % (NMAX, len(mm_mult_lmfdb), mm_mult_lmfdb[:5]))
say("  multiplicative a(n) vs independent ideal sum sum_{N(a)=n} alpha^6, n <= %d: %d mismatches %s" % (NMAX, len(mm_mult_sum), mm_mult_sum[:5]))
mm_sum_lmfdb = [n for n in range(1, NMAX + 1) if ideal_sum[n] != trc[n - 1]]
say("  independent ideal sum vs LMFDB traces, n <= %d: %d mismatches %s" % (NMAX, len(mm_sum_lmfdb), mm_sum_lmfdb[:5]))
# what would the WRONG nebentypus give?  trivial character: a(p^2) = a(p)^2 - p^6 at inert p -> a(4) = -64
say("  a(4): nebentypus chi_{-3} gives %d; trivial nebentypus would give %d; LMFDB %d" % (a7[4], 0 - 2 ** 6, trc[3]))
say("  a(9) = %d (= a(3)^2, chi_{-3}(3) = 0); LMFDB %d" % (a7[9], trc[8]))
inert_q = [q for q in P if q % 3 == 2 and q <= NMAX]
say("  inert primes q <= %d: %d, all a(q) = 0 in LMFDB: %s" % (NMAX, len(inert_q), all(trc[q - 1] == 0 for q in inert_q)))
Q1e5 = [q for q in primes_upto(100000) if q % 3 == 2]
say("  (count check) primes q = 2 mod 3 with q <= 1e5: %d  (build agent reported 4807)" % len(Q1e5))

# ------------------------------------------------------------------ R2 modularity
say(""); say("=" * 100); say("R2  numerical modular transformation law: weight 7, Gamma_0(3), nebentypus chi_{-3}"); say("=" * 100)
# Use a longer coefficient list so that Im(tau) down to ~0.08 is fine: need a(n) up to N2.
N2 = 4000
a7L, _ = coeffs_mult(6, N2)
def f(tau):
    q = cmath.exp(2j * math.pi * tau); qn = 1; s = 0
    for n in range(1, N2 + 1):
        qn *= q; s += a7L[n] * qn
        if abs(qn) * (n ** 3) * 50 < 1e-18 * max(abs(s), 1e-300) and n > 50: break
    return s
def tail_bound(tau):
    y = tau.imag; r = math.exp(-2 * math.pi * y)
    return r ** (N2 + 1) * (N2 + 1) ** 3 * 2 / (1 - r)     # |a(n)| <= d(n) n^3 <= 2 n^3.5, crude
taus = [complex(0.13, 0.41), complex(-0.27, 0.33), complex(0.05, 0.62), complex(0.31, 0.29)]
gammas = [((1, 0), (3, 1)), ((2, -1), (3, -1)), ((1, 1), (0, 1)), ((4, 1), (3, 1)), ((5, 3), (3, 2)), ((-2, 1), (3, -2)), ((7, 2), (3, 1))]
worst = 0.0
for (a, b), (c, d) in gammas:
    assert a * d - b * c == 1 and c % 3 == 0
    for tau in taus:
        gt = (a * tau + b) / (c * tau + d)
        if gt.imag < 0.07: continue
        lhs = f(gt); rhs = chi3(d) * (c * tau + d) ** 7 * f(tau)
        rel = abs(lhs - rhs) / abs(rhs); worst = max(worst, rel)
    say("  gamma = [[%d,%d],[%d,%d]]  chi_{-3}(d) = %+d : max rel error over tau = %.1e" % (a, b, c, d, chi3(d), rel))
say("  worst relative error of f(gamma tau) = chi_{-3}(d) (c tau+d)^7 f(tau) over %d matrices x %d points: %.1e (q-tail bound at the lowest Im used ~ %.0e)" %
    (len(gammas), len(taus), worst, tail_bound(complex(0, 0.07))))
# Fricke W_3: f(-1/(3 tau)) = eta 3^{7/2} tau^7 f(tau); at tau0 = i/sqrt3 (fixed point) this forces eta = 1/(3^{7/2} tau0^7) = i
tau0 = 1j / math.sqrt(3)
eta = 1 / (3 ** 3.5 * tau0 ** 7)
say("  Fricke fixed point tau0 = i/sqrt3: f(tau0) = %s (|f| = %.4g, nonzero) -> eta = 1/(3^{7/2} tau0^7) = %s" % (f(tau0), abs(f(tau0)), eta))
worstF = 0.0
for tau in taus + [complex(0.0, 0.9), complex(0.2, 0.5)]:
    wt = -1 / (3 * tau)
    if wt.imag < 0.07: continue
    lhs = f(wt); rhs = eta * 3 ** 3.5 * tau ** 7 * f(tau)
    worstF = max(worstF, abs(lhs - rhs) / abs(rhs))
say("  Fricke W_3 with eta = i: worst relative error %.1e  (so f is a W_3-eigenform: consistent with a NEWFORM of level exactly 3)" % worstF)
# power of the test: the level-1 matrix S must fail
worstS = 0.0
for tau in taus:
    st = -1 / tau
    lhs = f(st); rhs = tau ** 7 * f(tau)
    worstS = max(worstS, abs(lhs - rhs) / abs(rhs))
say("  control: S = [[0,-1],[1,0]] (level 1) relative error %.2f  -> f is NOT on SL_2(Z); the Gamma_0(3) test has power" % worstS)
# W_27 as an eigen-test (expected to FAIL: f is old at level 27, not W_27-eigen in general)
worst27 = 0.0; tau27 = complex(0.02, 0.2)
w27 = -1 / (27 * tau27); lhs = f(w27)
best = min(abs(lhs - e * 27 ** 3.5 * tau27 ** 7 * f(tau27)) / abs(lhs) for e in (1, -1, 1j, -1j))
say("  W_27 eigen-test at tau = %s: best relative error over eta in {1,-1,i,-i} = %.2f (expected to fail: f is an OLDFORM at level 27, not new)" % (tau27, best))
say("  dim S_7(Gamma_1(3)) = dim M_7 - 2 = floor(7/3) + 1 - 2 = %d (graded ring C[E_1,E_3], two cusps) -> f is the UNIQUE newform of weight 7 on Gamma_0(3) with chi_{-3}" % (7 // 3 + 1 - 2))

# ------------------------------------------------------------------ R3 live LMFDB + m = 2 full comparison
say(""); say("=" * 100); say("R3  LMFDB live re-fetch and m = 2"); say("=" * 100)
live_ok = False
for label in ("3.7.b.a", "3.13.b.a"):
    url = "https://www.lmfdb.org/api/mf_newforms/?label=%s&_format=json" % label
    try:
        with urllib.request.urlopen(url, timeout=20) as r:
            live = json.load(r)["data"][0]
        disk = json.load(open(os.path.join(HERE, "lmfdb_%s.json" % label.replace(".", "_"))))["data"][0]
        same = live["traces"] == disk["traces"] and live["level"] == disk["level"] and live["weight"] == disk["weight"] and live["char_orbit_label"] == disk["char_orbit_label"]
        say("  live LMFDB %s: level %d weight %d char %s dim %d cm %s traces[:8] %s ; identical to on-disk json: %s" %
            (live["label"], live["level"], live["weight"], live["char_orbit_label"], live["dim"], live["cm_discs"], live["traces"][:8], same))
        live_ok = True
    except Exception as ex:
        say("  live LMFDB fetch of %s FAILED (%s) -> using on-disk json only; its provenance is the build agent's word" % (label, type(ex).__name__))
a13, ap13 = coeffs_mult(12, NMAX)
lm13 = json.load(open(os.path.join(HERE, "lmfdb_3_13_b_a.json")))["data"][0]
mm13 = [n for n in range(1, NMAX + 1) if a13[n] != lm13["traces"][n - 1]]
say("  m = 2: weight 13 multiplicative a(n) (a(p) = Tr pi^12, a(3) = (1-w)^12 = %d) vs LMFDB %s traces n <= %d: %d mismatches %s" %
    (ap13[3], lm13["label"], NMAX, len(mm13), mm13[:5]))
# sanity on the level formula for other conductors: a character with conductor (3) would give level 3 * N((3)) = 27;
# conductor (1 - w) would give 3 * 3 = 9.  Our chi_1 has conductor (1) iff it is trivial on units: u^6 = 1 for all six units.
units = [(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]
say("  units of Z[w]: %s ; u^6 = 1 for all: %s ; u^k = 1 for all units iff 6 | k (k = 1..6: %s)" %
    (units, all(epow(u, 6) == (1, 0) for u in units), [all(epow(u, k) == (1, 0) for u in units) for k in range(1, 7)]))
say("  -> (alpha/|alpha|)^{6m} is well defined on principal ideals for every m with NO congruence condition: conductor (1), level |d_K| N(f) = 3.")
say("")
say("runtime %.1fs" % (time.time() - t0))
LOG.close()
