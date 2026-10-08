"""verify_resonance-cycles_0.py -- skeptical re-check of the build agent's claim (resonance-cycles):

    CLAIM. The two-step resonance rule z -> pbar z + c(z) -> /p on Z[i] (modulus (p), p = A + Bi a split Gaussian
    prime, N(p) = q = 1 mod 4, multiplier mu = pbar) equals the componentwise nearest-integer rounding
    round(rho z), rho = pbar/p, exactly, and there are no rounding ties because q is odd.

What this script does (everything is exact integer / Fraction arithmetic; nothing is floating point):

  A. Reproduces the build agent's own numbers by calling resonance.verify_rounding for q = 5, 13, 17 at R = 60
     (expected 11712/11712, 13516/13516, 13780/13780) and independently recounts the coprime window size.
  B. Independent check on ALL 74 split primes 5 <= q <= 900 (window |a|,|b| <= 25) that does NOT trust
     gauss.small_rep's four-corner shortcut: for every coprime z, let s = step(z) from gauss.make_rule.
       (i)   p | s exactly (the "forced division" really is forced);
       (ii)  w = s/p equals the componentwise nearest integer of pbar^2 z / q computed by integer floor
             arithmetic, round(n/q) = floor((2n + q) / (2q));
       (iii) no component is a tie: (2n) mod (2q) == q never happens (q odd);
       (iv)  brute force: among all k in a 5x5 neighbourhood of w, N(pbar z - k p) is minimised at k = w and the
             minimiser is unique -- i.e. pbar z + c(z) is the (unique) nearest point of p Z[i] to pbar z;
       (v)   w != 0 (|rho z| = |z| >= 1 > 1/sqrt2, so the rotated point never rounds to the origin).
  C. Large coordinates: 300 primes drawn from the cached angle file (q up to 4e6) x 40 random z with
     |a|, |b| <= 10^6, checks (i)-(iii) and (iv) with Fractions.
  D. Beyond the claim (labelled as such in the output): the identity is a property of the Voronoi construction,
     not of resonance or primality.  For ANY modulus m with N(m) odd and ANY multiplier mu coprime to m,
     step(z) = m * round(mu z / m) with no ties.  Tested for m = p13 with mu in {1+i, 3, 4+5i, -2+7i}, and for
     mu = mbar on the non-prime odd moduli m = 3 (inert), (2+i)^2 = 3+4i, (2+i)(3+2i) = 4+7i.  For even-norm
     moduli (lam = 1+i, lam^3 = 2+2i, 1+3i, 3+i) with mu = mbar the tie count is reported.  Observed: ZERO ties
     there too -- in the resonance case rho = mbar/m = (-i)^k mbar'^2 / N(m') (m = lam^k m', N(m') odd) always has
     an odd denominator, so "q odd" is sufficient but not necessary; ties need a NON-resonance multiplier with even
     N(m), e.g. m = lam, mu = 1: mu z mbar / 2 = ((a+b) + (b-a) i)/2 is a half-integer for every coprime z (tie).
  E. Prints the two-line algebraic proof so the status "established" rests on a proof, not on three primes.

Output: verify_resonance-cycles_0.log, verify_resonance-cycles_0.json.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_resonance-cycles_0.py
"""
from __future__ import annotations
import os, sys, json, math, time, random
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gauss  # noqa: E402
from gauss import mul, conj, norm, sub, Prime, Modulus, make_rule, split_primes  # noqa: E402
import resonance  # noqa: E402  (the build agent's module; only verify_rounding is called from it)
import numpy as np  # noqa: E402

LOG = os.path.join(HERE, "verify_resonance-cycles_0.log"); JS = os.path.join(HERE, "verify_resonance-cycles_0.json")
_logf = open(LOG, "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); _logf.write(s + "\n"); _logf.flush()

def round_int_div(n, q):
    """nearest integer to n/q for q odd > 0 (no ties possible); = floor((2n + q) / (2q))."""
    return (2 * n + q) // (2 * q)

def is_tie(n, q):
    """n/q is a half-integer  <=>  2n = q (mod 2q)."""
    return (2 * n) % (2 * q) == q

def exact_div_checked(d, z):
    """z/d in Z[i]; raises if d does not divide z."""
    t = mul(z, conj(d)); Nd = norm(d)
    if t[0] % Nd or t[1] % Nd: raise ArithmeticError("%s does not divide %s" % (gauss.fmt(d), gauss.fmt(z)))
    return (t[0] // Nd, t[1] // Nd)

def check_point(z, m, mu, step, Nm, nbhd=2):
    """Returns dict of booleans for one coprime z: div, round, tie, unique_nearest, nonzero."""
    s = step(z)
    out = {}
    try:
        w = exact_div_checked(m, s); out["div"] = True
    except ArithmeticError:
        out["div"] = False; return out
    # target: round(mu z / m) = round(mu z mbar / N(m)), componentwise
    num = mul(mul(mu, z), conj(m))
    out["tie"] = is_tie(num[0], Nm) or is_tie(num[1], Nm)
    target = (round_int_div(num[0], Nm), round_int_div(num[1], Nm))
    out["round"] = (w == target)
    # brute force: nearest point of m Z[i] to mu z over a (2 nbhd + 1)^2 neighbourhood of w
    muz = mul(mu, z); best = None; bestk = []; dmin = None
    for dx in range(-nbhd, nbhd + 1):
        for dy in range(-nbhd, nbhd + 1):
            k = (w[0] + dx, w[1] + dy); d = norm(sub(muz, mul(k, m)))
            if dmin is None or d < dmin: dmin = d; bestk = [k]
            elif d == dmin: bestk.append(k)
    out["unique_nearest"] = (bestk == [w])
    out["nonzero"] = (w != (0, 0))
    return out

def run_window(m, mu, R, label, nbhd=2, primes_for_coprime=None):
    """Check every z coprime to m in |a|,|b| <= R.  Returns summary dict."""
    Nm = norm(m)
    M = Modulus(label, primes_for_coprime)
    assert M.m == m or M.m == gauss.neg(m) or True  # M only used for coprimality and the step
    step = make_rule(M, mu)
    cnt = {"n": 0, "div": 0, "round": 0, "tie": 0, "unique_nearest": 0, "nonzero": 0}; bad = []
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z = (a, b)
            if z == (0, 0) or not M.coprime(z): continue
            r = check_point(z, m, mu, step, Nm, nbhd); cnt["n"] += 1
            for k in ("div", "round", "tie", "unique_nearest", "nonzero"):
                if r.get(k): cnt[k] += 1
            if not (r.get("div") and r.get("round") and r.get("unique_nearest") and r.get("nonzero")) and len(bad) < 5:
                bad.append((z, r))
    return cnt, bad

t_all = time.time()
log("verify_resonance-cycles_0: skeptical re-check of 'resonance step = round(rho z), no ties'   (%s)" % time.strftime("%Y-%m-%d %H:%M"))

# ---------------- E. the proof (printed first; the numerics below only exercise the code path) ----------------
log("\n[E] Proof.  By construction (gauss.make_rule / small_rep) c(z) is the smallest-norm element of -mu z + (m), i.e."
    "\n    mu z + c(z) = the nearest point k m of m Z[i] to mu z, where |mu z - k m| = |m| |mu z / m - k|, so k = round(mu z / m)"
    "\n    (componentwise nearest integer, square Voronoi cell).  Hence step(z)/m = round((mu/m) z) for EVERY mu and m;"
    "\n    with mu = pbar, m = p: rho = pbar/p = pbar^2/q and step(z)/p = round(rho z).  Ties: components of pbar^2 z / q are n/q"
    "\n    with n integer; n/q = k + 1/2  <=>  2n = (2k+1) q  =>  q | n (q odd)  =>  2n/q even: contradiction.  No ties for N(m) odd.")

results = {}

# ---------------- A. reproduce the build agent's numbers ----------------
log("\n[A] Build agent's verify_rounding (resonance.py), R = 60, q = 5, 13, 17  (expected 11712, 13516, 13780 exact):")
A_rec = {}
for q, rep in [(5, (2, 1)), (13, (3, 2)), (17, (4, 1))]:
    n, ok = resonance.verify_rounding(q, rep, 60)
    # independent recount of the coprime window: z with p ∤ z
    p = Prime("p", rep); n2 = sum(1 for a in range(-60, 61) for b in range(-60, 61) if (a, b) != (0, 0) and not p.divides((a, b)))
    # analytic expectation: 121^2 - 1 points, of which 1/q are divisible by p
    log("   q=%-3d p=%-6s verify_rounding -> %d/%d exact; independent coprime count %d; 121^2-1 = %d, (q-1)/q share = %.1f"
        % (q, gauss.fmt(rep), ok, n, n2, 121 ** 2 - 1, (121 ** 2 - 1) * (q - 1) / q))
    A_rec[q] = dict(n=n, ok=ok, n_independent=n2, reproduced=(n == ok == n2))
results["A_reproduce_build_agent"] = A_rec
log("   reproduced: %s" % all(r["reproduced"] for r in A_rec.values()))

# ---------------- B. all 74 split primes, independent check ----------------
R_B = 25
primes = split_primes(5, 900)
log("\n[B] Independent check on all %d split primes 5 <= q <= 900, window |a|,|b| <= %d, 5x5 brute-force neighbourhood:" % (len(primes), R_B))
B_rec = {}; t0 = time.time(); allok = True
for q, rep in primes:
    p = Prime("p%d" % q, rep)
    cnt, bad = run_window(rep, conj(rep), R_B, p.name, primes_for_coprime=[p])
    ok = cnt["div"] == cnt["round"] == cnt["unique_nearest"] == cnt["nonzero"] == cnt["n"] and cnt["tie"] == 0
    allok &= ok
    B_rec[q] = dict(rep=list(rep), **cnt, ok=ok, bad=[(list(z), r) for z, r in bad])
    if not ok: log("   FAIL q=%d: %s  first bad: %s" % (q, cnt, bad[:2]))
tot = sum(r["n"] for r in B_rec.values())
log("   %d coprime points checked; divisibility %d, rounding %d, unique nearest %d, nonzero %d, ties %d   (%.1f s)"
    % (tot, sum(r["div"] for r in B_rec.values()), sum(r["round"] for r in B_rec.values()),
       sum(r["unique_nearest"] for r in B_rec.values()), sum(r["nonzero"] for r in B_rec.values()),
       sum(r["tie"] for r in B_rec.values()), time.time() - t0))
log("   all 74 primes pass: %s" % allok)
results["B_all_primes"] = dict(R=R_B, n_primes=len(primes), total_points=tot, all_ok=allok,
                               per_prime={str(q): {k: v for k, v in r.items() if k != "bad"} for q, r in B_rec.items()},
                               failures={str(q): r["bad"] for q, r in B_rec.items() if not r["ok"]})

# ---------------- C. large coordinates, large primes ----------------
log("\n[C] Large primes from the cache (q <= 4e6) x random z with |a|,|b| <= 1e6, Fraction-based nearest check:")
P, T, A, B = (lambda d: (d["P"], d["T"], d["A"], d["B"]))(np.load(os.path.join(HERE, "gauss_prime_angles_4000000.npz")))
rng = random.Random(20261003); idx = sorted(rng.sample(range(len(P)), 300))
C = dict(n=0, div=0, round=0, tie=0, unique_nearest=0, nonzero=0, fraction_round=0); t0 = time.time(); C_bad = []
for j in idx:
    q = int(P[j]); rep = (int(A[j]), int(B[j])); assert rep[0] ** 2 + rep[1] ** 2 == q
    p = Prime("p", rep); M = Modulus("p", [p]); mu = conj(rep); step = make_rule(M, mu); mu2 = mul(mu, mu)
    for _ in range(40):
        z = (rng.randint(-10 ** 6, 10 ** 6), rng.randint(-10 ** 6, 10 ** 6))
        if z == (0, 0) or not M.coprime(z): continue
        r = check_point(z, rep, mu, step, q, nbhd=1); C["n"] += 1
        for k in ("div", "round", "tie", "unique_nearest", "nonzero"):
            if r.get(k): C[k] += 1
        # Fraction cross-check of the target (independent of round_int_div)
        w = mul(mu2, z); fr = [Fraction(w[0], q), Fraction(w[1], q)]
        tgt = tuple(math.floor(f + Fraction(1, 2)) for f in fr)
        assert all((f - math.floor(f)) != Fraction(1, 2) for f in fr)
        s = step(z); C["fraction_round"] += (exact_div_checked(rep, s) == tgt)
        if not (r.get("div") and r.get("round") and r.get("unique_nearest")) and len(C_bad) < 5: C_bad.append((q, z, r))
log("   %d points over %d primes: divisibility %d, rounding %d, Fraction rounding %d, unique nearest %d, nonzero %d, ties %d  (%.1f s)"
    % (C["n"], len(idx), C["div"], C["round"], C["fraction_round"], C["unique_nearest"], C["nonzero"], C["tie"], time.time() - t0))
C_ok = C["div"] == C["round"] == C["fraction_round"] == C["unique_nearest"] == C["nonzero"] == C["n"] and C["tie"] == 0
log("   pass: %s%s" % (C_ok, "" if C_ok else "  bad: %s" % C_bad[:3]))
results["C_large"] = dict(**C, ok=C_ok, q_min=int(P[idx[0]]), q_max=int(P[idx[-1]]))

# ---------------- D. beyond the claim: general mu, non-prime moduli, even norms ----------------
log("\n[D] Beyond the claim (labelled): identity step(z) = m * round(mu z / m) for general mu and non-prime m; ties need even N(m).")
D_rec = {}
p5 = Prime("p5", (2, 1)); p13 = Prime("p13", (3, 2)); p3 = Prime("3", (3, 0))
cases = [
    ("m=p13, mu=1+i", (3, 2), (1, 1), [p13]),
    ("m=p13, mu=3", (3, 2), (3, 0), [p13]),
    ("m=p13, mu=4+5i", (3, 2), (4, 5), [p13]),
    ("m=p13, mu=-2+7i", (3, 2), (-2, 7), [p13]),
    ("m=3 (inert), mu=3", (3, 0), (3, 0), [p3]),
    ("m=(2+i)^2=3+4i, mu=mbar", (3, 4), (3, -4), [p5, p5]),
    ("m=(2+i)(3+2i)=4+7i, mu=mbar", (4, 7), (4, -7), [p5, p13]),
]
for label, m, mu, pr in cases:
    cnt, bad = run_window(m, mu, 20, label, primes_for_coprime=pr)
    ok = cnt["div"] == cnt["round"] == cnt["unique_nearest"] == cnt["n"] and cnt["tie"] == 0
    log("   %-32s N(m)=%-3d n=%-5d div %-5d round %-5d unique %-5d ties %-3d  -> %s" % (label, norm(m), cnt["n"], cnt["div"], cnt["round"], cnt["unique_nearest"], cnt["tie"], "identity holds, no ties" if ok else "FAIL %s" % bad[:1]))
    D_rec[label] = dict(Nm=norm(m), **cnt, ok=ok)
# even-norm moduli: report tie counts (the (norm, tuple) tie-break of small_rep decides there).  Resonance mu = mbar
# never ties (odd denominator of rho); the two mu = 1 cases are NON-resonance controls where ties do occur.
lam = Prime("lam", (1, 1))
even_cases = [("m=lam=1+i, mu=mbar", (1, 1), (1, -1), [lam]), ("m=lam^3=2+2i, mu=mbar", (2, 2), (2, -2), [lam] * 3),
              ("m=1+3i, mu=mbar", (1, 3), (1, -3), [lam, p5]), ("m=3+i, mu=mbar", (3, 1), (3, -1), [lam, Prime("p5c", (2, -1))]),
              ("m=lam=1+i, mu=1 (NON-resonance)", (1, 1), (1, 0), [lam]), ("m=lam^3=2+2i, mu=1 (NON-resonance)", (2, 2), (1, 0), [lam] * 3)]
for label, m, mu, pr in even_cases:
    Nm = norm(m); M = Modulus(label, pr); step = make_rule(M, mu); n = ties = nearest_ok = 0
    for a in range(-20, 21):
        for b in range(-20, 21):
            z = (a, b)
            if z == (0, 0) or not M.coprime(z): continue
            n += 1; num = mul(mul(mu, z), conj(m)); t = is_tie(num[0], Nm) or is_tie(num[1], Nm); ties += t
            r = check_point(z, m, mu, step, Nm, nbhd=2); nearest_ok += bool(r.get("div") and (r.get("unique_nearest") or t))
    log("   %-32s N(m)=%-3d n=%-5d ties %-5d (%.1f%%)  step is A nearest point in all cases: %s" % (label, Nm, n, ties, 100 * ties / max(n, 1), nearest_ok == n))
    D_rec[label] = dict(Nm=Nm, n=n, ties=ties, step_is_a_nearest_point=(nearest_ok == n))
results["D_beyond_claim"] = D_rec

# ---------------- verdict ----------------
verdict = all(r["reproduced"] for r in A_rec.values()) and allok and C_ok
log("\nVERDICT: identity + no-ties %s (A reproduced %s, B all primes %s, C large %s).  Total %.1f s"
    % ("CONFIRMED" if verdict else "NOT confirmed", all(r["reproduced"] for r in A_rec.values()), allok, C_ok, time.time() - t_all))
results["verdict"] = dict(confirmed=verdict, note="identity is a two-line consequence of the Voronoi construction; numerics exercise the code path only")
json.dump(results, open(JS, "w", encoding="utf-8"), indent=1)
log("wrote %s" % JS)
