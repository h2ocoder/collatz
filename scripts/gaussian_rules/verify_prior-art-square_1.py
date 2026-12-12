"""verify_prior-art-square_1.py -- skeptical check of the 'prior-art-square' claim (Kionke 2017 / Siegel-O'Dwyer 2026).

The claim is literature-only, so most of the verification was done by reading the primary sources
(arXiv 1511.05893 full text; arXiv abstract pages 2609.33018, 2601.17030, 2111.07882).  This script makes
the code-checkable parts reproducible:

  A. Kionke Thm 3 reads  prod_{w in L/dL} m_w < d^{d^e}  (scalar d, rank-e lattice).  Check |Z[i]/dZ[i]| = d^2
     by enumeration, so the build agent's rewriting d^{|L/dL|} is the same exponent.
  B. Specialise Thm 3 to the repo's rule with a RATIONAL inert prime modulus d (3, 7, 11 in Z[i]) and a positive
     rational multiplier mu: one coset has m_0 = 1, the other d^2 - 1 cosets have m_w = mu.  Thm 3's condition
     mu^{d^2-1} < d^{d^2} is EXACTLY  N(mu) < N(d) * N(d)^{1/(N(d)-1)}, i.e. gauss.Modulus.pred for Modulus([d]).
     So on that sub-family the repo's critical-norm law instantiates the provable half of Kionke's theorem.
  C. Why the general repo rule is OUTSIDE Kionke's class as stated: it divides by a single Gaussian prime p.
     Kionke's Z[sqrt2] example escapes this only because (sqrt2)^2 = 2 is a rational scalar, so T = C^2 has d = 2.
     For a split Gaussian prime no power p^k is a unit multiple of a rational integer (p-bar never divides p^k);
     for lam = 1+i, lam^2 = 2i is a UNIT times 2, which needs the 'm_w g_w, g_w in GL(Lambda)' extension that
     Kionke names only in his Outlook.  Checked by brute force below.
  D. Numerical sanity check (not a proof of anything): fraction of lattice points in a box with finite stopping
     time (norm drops below the start) under gauss.make_rule(Modulus([3]), mu) for rational mu = 2 (below both
     thresholds; Thm 3 applies) and mu = 4, 5 (above; Thm 3 silent), and for Gaussian mu = 3+i (N = 10, below the
     repo threshold 11.85 but outside Kionke's class) and 3+2i (N = 13, above).
  E. Optional network check (skipped on failure): the four arXiv abstract pages contain the strings the claim
     relies on (journal ref 'Monatsh. Math. 182 (2017), 851-863'; 'Withdrawn'; 'Dimension Constraint'; 'Hydra').

Outputs: verify_prior-art-square_1.log, verify_prior-art-square_1.json (same directory).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_prior-art-square_1.py
"""
from __future__ import annotations
import json, math, os, sys, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gauss  # noqa: E402
from gauss import Prime, Modulus, make_rule, mul, norm, UNITS  # noqa: E402

LOG = open(os.path.join(HERE, "verify_prior-art-square_1.log"), "w", encoding="utf-8")
OUT = {}


def log(s=""):
    print(s); LOG.write(s + "\n"); LOG.flush()


# ---------------- A. |Z[i]/dZ[i]| = d^2 ----------------
log("A. |Z[i]/dZ[i]| by enumeration (rank e = 2, so Kionke's d^{d^e} == d^{|L/dL|})")
A = {}
for d in (2, 3, 5, 7):
    reps = set()
    for a in range(-3 * d, 3 * d):
        for b in range(-3 * d, 3 * d):
            reps.add((a % d, b % d))
    A[d] = len(reps)
    log("   d=%d  |Z[i]/dZ[i]| = %d  d^2 = %d  ok=%s" % (d, len(reps), d * d, len(reps) == d * d))
OUT["A_index"] = A

# ---------------- B. Thm 3 on rational inert modulus == repo Modulus.pred ----------------
log("\nB. Kionke Thm 3 specialised to modulus (d), d inert rational prime, mu positive rational integer:")
log("   condition mu^{d^2-1} < d^{d^2}  <=>  N(mu) = mu^2 < d^{2 d^2/(d^2-1)} = N(d)^{N(d)/(N(d)-1)}")
B = {}
for d in (3, 7, 11):
    M = Modulus(str(d), [Prime(str(d), (d, 0))])
    Nd = d * d
    kionke_mu_bound = d ** (Nd / (Nd - 1))           # largest allowed |mu| (strict)
    kionke_Nmu_bound = kionke_mu_bound ** 2
    repo_pred = M.pred                                # N(m) * prod N(p)^{1/(N(p)-1)}
    closed = Nd * Nd ** (1 / (Nd - 1))
    ok = abs(kionke_Nmu_bound - repo_pred) < 1e-9 * repo_pred and abs(closed - repo_pred) < 1e-9 * repo_pred
    allowed = [m for m in range(1, 20) if math.gcd(m, d) == 1 and m ** (Nd - 1) < d ** Nd]
    B[d] = {"N(d)": Nd, "kionke_mu_bound": kionke_mu_bound, "kionke_Nmu_bound": kionke_Nmu_bound,
            "repo_pred": repo_pred, "equal": ok, "rational_mu_covered_by_Thm3": allowed}
    log("   d=%2d N(d)=%3d  Thm3: mu < %.5f  => N(mu) < %.5f ; repo Modulus.pred = %.5f ; equal=%s ; rational mu covered: %s"
        % (d, Nd, kionke_mu_bound, kionke_Nmu_bound, repo_pred, ok, allowed))
OUT["B_thm3_vs_pred"] = B

# ---------------- C. which repo divisors are scalar-d up to a power ----------------
log("\nC. Is some power of the divisor a (unit times) rational integer?  [Kionke's Z[sqrt2] trick needs exactly a rational scalar]")


def scalar_power(p, kmax=12):
    z = (1, 0)
    for k in range(1, kmax + 1):
        z = mul(z, p)
        if z[1] == 0:
            return k, "rational", z
        for u in UNITS:
            w = mul(u, z)
            if w[1] == 0:
                return k, "unit*rational", w
    return None, "none up to k=%d" % kmax, None


C = {}
for name, p in (("lam=1+i", (1, 1)), ("2+i", (2, 1)), ("3+2i", (3, 2)), ("4+i", (4, 1)), ("5+2i", (5, 2))):
    k, kind, w = scalar_power(p)
    C[name] = {"k": k, "kind": kind, "value": w}
    log("   %-8s N=%3d : %s%s" % (name, norm(p), kind, "" if k is None else " at k=%d, p^k = %s" % (k, w)))
log("   Z[sqrt2]: (sqrt2)^2 = 2 is rational -> Kionke's Example 1 uses T = C^2 with scalar d = 2 (checked by hand).")
log("   => split-prime moduli: no power is scalar (p-bar never divides p^k); lam: lam^2 = 2i needs the unit-twisted")
log("      multiplier class 'm_w g_w, g_w in GL(Lambda)' that Kionke lists only as an outlook (p.11).")
OUT["C_scalar_power"] = C

# ---------------- D. stopping-time sanity check, modulus (3) ----------------
log("\nD. Finite-stopping-time fraction in the box |a|,|b| <= R under make_rule(Modulus([3]), mu) (sanity only)")
M3 = Modulus("3", [Prime("3", (3, 0))])
R, CAP, NCAP = 20, 4000, 10 ** 14
D = {}
for mu in ((2, 0), (4, 0), (5, 0), (3, 1), (3, 2)):
    step = make_rule(M3, mu)
    n = stop = div = und = 0
    t0 = time.time()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0):
                continue
            n += 1; z = z0; n0 = norm(z0); fate = "undecided"
            for _ in range(CAP):
                z = step(z)
                nz = norm(z)
                if nz < n0:
                    fate = "stop"; break
                if nz > NCAP:
                    fate = "diverge"; break
            if fate == "stop": stop += 1
            elif fate == "diverge": div += 1
            else: und += 1
    rec = {"N(mu)": norm(mu), "below_repo_threshold": norm(mu) < M3.pred, "rational_mu": mu[1] == 0,
           "kionke_thm3_applies": mu[1] == 0 and math.gcd(mu[0], 3) == 1 and mu[0] ** 8 < 3 ** 9,
           "n": n, "stop_frac": stop / n, "diverge_frac": div / n, "undecided_frac": und / n, "secs": round(time.time() - t0, 2)}
    D[gauss.fmt(mu)] = rec
    log("   mu=%-5s N=%2d  below repo threshold %.2f: %-5s  Thm3 applies: %-5s  stop %.4f  diverge %.4f  undecided %.4f  (%.1fs)"
        % (gauss.fmt(mu), norm(mu), M3.pred, rec["below_repo_threshold"], rec["kionke_thm3_applies"],
           rec["stop_frac"], rec["diverge_frac"], rec["undecided_frac"], rec["secs"]))
log("   Note: 'finite stopping time' (Kionke) is one-sided -- orbits above threshold may still dip below the start.")
OUT["D_stopping"] = D

# ---------------- E. arXiv metadata strings ----------------
log("\nE. arXiv abstract pages (network; skipped on failure)")
checks = {
    "1511.05893": ["geometric approach to divergent points", "Monatsh. Math. 182 (2017), 851-863", "Kionke"],
    "2609.33018": ["Almost-Boundedness", "Hydra", "Dimension Constraint", "Siegel", "O'Dwyer", "Tao"],
    "2601.17030": ["Hydra Map and Numen", "global field", "Siegel"],
    "2111.07882": ["Withdrawn", "quotient of a ring of algebraic integers modulo an ideal", "Functional Equations"],
}
E = {}
for aid, needles in checks.items():
    try:
        req = urllib.request.Request("https://arxiv.org/abs/" + aid, headers={"User-Agent": "Mozilla/5.0 (verify script)"})
        html = urllib.request.urlopen(req, timeout=20).read().decode("utf-8", "replace").replace("&#39;", "'").replace("&#x27;", "'")
        found = {n: (n in html) for n in needles}
        E[aid] = found
        log("   %s: %s" % (aid, ", ".join("%s=%s" % (k, v) for k, v in found.items())))
    except Exception as ex:  # noqa: BLE001
        E[aid] = {"error": str(ex)[:120]}
        log("   %s: fetch failed (%s)" % (aid, str(ex)[:80]))
OUT["E_arxiv"] = E

# ---------------- F. is the repo's shift set acute?  (Kionke Thm 1-2 need S_r acute) ----------------
log("\nF. Shift set S_r = {c(z)} of make_rule: Kionke's Thm 1-2 (divergent cones) need S_r ACUTE (all non-zero shifts in an")
log("   open half-space).  Voronoi offsets should satisfy c(-z) = -c(z) up to boundary ties, giving antipodal pairs.")
F = {}
cases = [("3", [Prime("3", (3, 0))]), ("7", [Prime("7", (7, 0))]), ("lam", [Prime("lam", (1, 1))]),
         ("p5", [Prime("p5", (2, 1))]), ("p13", [Prime("p13", (3, 2))]), ("lam*3", [Prime("lam", (1, 1)), Prime("3", (3, 0))])]
for name, primes in cases:
    M = Modulus(name, primes); Nm, m = M.N, M.m
    for mu in ((2, 0), (3, 1), (-6, -1)):
        if not M.coprime(mu):
            continue
        shifts = set(); anti = ties = 0; nres = 0
        for a in range(Nm):
            for b in range(Nm):
                z = (a, b)
                if not M.coprime(z):
                    continue
                nres += 1
                c = gauss.small_rep(mul((-mu[0], -mu[1]), z), m, Nm)
                cm = gauss.small_rep(mul((-mu[0], -mu[1]), (-a, -b)), m, Nm)
                shifts.add(c)
                if cm == (-c[0], -c[1]): anti += 1
                else: ties += 1
        nonzero = [s for s in shifts if s != (0, 0)]
        antipodal_pairs = sum(1 for s in nonzero if (-s[0], -s[1]) in shifts)
        acute = antipodal_pairs == 0 and bool(nonzero)
        F["%s|mu=%s" % (name, gauss.fmt(mu))] = {"coprime_residues": nres, "antisymmetric": anti, "not_antisymmetric": ties,
                                                 "distinct_nonzero_shifts": len(nonzero), "shifts_with_antipode": antipodal_pairs, "acute": acute}
        log("   m=%-6s mu=%-6s residues %4d  c(-z)=-c(z): %4d  violations(ties) %3d  nonzero shifts %3d  with antipode %3d  acute=%s"
            % (name, gauss.fmt(mu), nres, anti, ties, len(nonzero), antipodal_pairs, acute))
log("   => For odd moduli c(-z) = -c(z) exactly (0 violations), so S_r is centrally symmetric and NOT acute: Kionke's")
log("      Thm 1-2 cannot apply.  For m = lam the two classes are closed under negation, S_r = {0, c} is trivially")
log("      acute, but the map divides by lam (not a scalar d), so it is outside the class of Thm 1-3 anyway.")
OUT["F_acute"] = F

json.dump(OUT, open(os.path.join(HERE, "verify_prior-art-square_1.json"), "w"), indent=1, default=str)
log("\nwritten verify_prior-art-square_1.json")
LOG.close()
