"""VERIFY injectivity-square (skeptical re-check, independent code path).

Claim under test: the resonance map F(z) = round(pbar z / p) on Z[i] (split prime p = A + Bi, A > B > 0,
q = A^2 + B^2) is injective iff A = B + 1; 87 injective primes 5 <= q <= 200000 out of 8977; K = 0 for all
p = (k+1) + ki, k <= 3000; K = 2 on the rung B = 1 (q >= 17).

Independent method (does NOT use the build agent's kick table / thin-strip code):
  (a) exact Fraction arithmetic: F(z) = round(rho z), rho = pbar/p, for z = (a, 0), a = 0..q-1 (a complete
      residue system of Z[i]/(p) since gcd(A, B) = 1), then the class of F(z) mod pbar via (F(z) p) mod q.
      F(z + p w) = F(z) + pbar w, so F is injective on Z[i] iff the induced map on residues is injective
      (image size q).  Deficit  M := q - #image.
  (b) direct lattice enumeration  K_geo := #{ y in Z[i] : y in pH and y + pbar in pH }  (open square cell).
  (c) the two are compared: M == 2 K_geo expected (each unordered colliding neighbour pair kills one image
      point when collisions are disjoint pairs), and K_geo == the build agent's K (injectivity_square.json).
  (d) unit / conjugation invariance of injectivity (choice of representative A > B > 0 is WLOG).
  (e) rung B = 1 (p = 2t + i), rung A = B + 1 with composite q as well (prime or not), via (a).
  (f) numpy version of (a) for ALL split primes <= 200000 (vectorised, int64, exact) -> count injective and
      compare with the 87-list.
Writes verify_injectivity-square_0.log / .json.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_injectivity-square_0.py
"""
import os, sys, json, math, time
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gauss import mul, conj, norm, small_rep, Prime, Modulus, make_rule, gauss_rep, split_primes, is_prime  # noqa: E402

LOG = open(os.path.join(HERE, "verify_injectivity-square_0.log"), "w", encoding="utf-8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()
t0 = time.time()
out = {}

def fround(x: Fraction) -> int:
    """nearest integer; q odd => never a tie for the inputs used here (asserted)."""
    fl = x.numerator // x.denominator; r = x - fl
    assert r != Fraction(1, 2), "tie"
    return fl if r < Fraction(1, 2) else fl + 1

def F_exact(z, p):
    """round(pbar z / p) with exact rationals."""
    pb = conj(p); q = norm(p); w = mul(pb, z)            # pbar z ; rho z = pbar z / p = pbar z pbar / q
    w2 = mul(w, pb)
    return (fround(Fraction(w2[0], q)), fround(Fraction(w2[1], q)))

def image_deficit_exact(p):
    """q - #image of the induced residue map (exact Fractions)."""
    q = norm(p); img = set()
    for a in range(q):
        w = F_exact((a, 0), p)
        t = mul(w, p); img.add((t[0] % q, t[1] % q))      # class of w mod pbar
    return q - len(img)

def image_deficit_np(A, B):
    """same as image_deficit_exact, vectorised. z = (a, 0): rho z = a pbar^2 / q = (a TX, a TY)/q."""
    q = A * A + B * B; TX, TY = A * A - B * B, -2 * A * B
    a = np.arange(q, dtype=np.int64)
    # round(n/q) for odd q, no ties: floor((2n + q) / (2q))
    def rnd(n): return (2 * n + q) // (2 * q)
    wx, wy = rnd(a * TX), rnd(a * TY)
    tx = (wx * A - wy * B) % q; ty = (wx * B + wy * A) % q
    idx = tx * q + ty
    return int(q - np.unique(idx).size)

def K_geo(p):
    """#{y in Z[i]: y in pH, y + pbar in pH}, open cells, via exact comparisons 2|X| < q."""
    A, B = p; q = A * A + B * B; pb = conj(p); R = math.isqrt(q) + 2; cnt = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            y = (a, b); X1 = mul(y, pb)
            if 2 * abs(X1[0]) < q and 2 * abs(X1[1]) < q:
                y2 = (a + pb[0], b + pb[1]); X2 = mul(y2, pb)
                if 2 * abs(X2[0]) < q and 2 * abs(X2[1]) < q: cnt += 1
    return cnt

def rule_matches_round(p, R=8):
    """gauss.make_rule with mu = pbar, divided by p, equals F_exact on coprime z in a window."""
    P = Prime("p", p); M = Modulus("p", [P]); step = make_rule(M, conj(p)); bad = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z = (a, b)
            if z == (0, 0) or not M.coprime(z): continue
            if P.div(step(z)) != F_exact(z, p): bad += 1
    return bad

# ---------- (a)-(c): exact check for q <= 3000, compare with the agent's json ----------
agent = json.load(open(os.path.join(HERE, "injectivity_square.json")))
agentK = dict(zip(agent["q_all"], agent["K_all"]))
log(f"# verify_injectivity-square_0.py  ({time.strftime('%Y-%m-%d %H:%M')})")
rows = []; mism_rule = 0
for q, (A, B) in split_primes(5, 3000):
    p = (A, B); M_ = image_deficit_exact(p); Kg = K_geo(p)
    rows.append((q, A, B, M_, Kg, agentK[q]))
    mism_rule += rule_matches_round(p)
n_ok_2K = sum(M_ == 2 * Kg for q, A, B, M_, Kg, Ka in rows)
n_ok_agent = sum(Kg == Ka for q, A, B, M_, Kg, Ka in rows)
inj_exact = [q for q, A, B, M_, Kg, Ka in rows if M_ == 0]
f1 = [q for q, A, B, M_, Kg, Ka in rows if A == B + 1]
log(f"[a-c] {len(rows)} split primes 5 <= q <= 3000 (exact Fractions):")
log(f"      gauss.make_rule(mu = pbar)/p == round(rho z) on |a|,|b| <= 8 coprime: mismatches {mism_rule}")
log(f"      deficit M = q - #image  ==  2 * K_geo  for {n_ok_2K}/{len(rows)}")
log(f"      K_geo == agent K (injectivity_square.json) for {n_ok_agent}/{len(rows)}")
log(f"      injective (M = 0): {inj_exact}")
log(f"      A = B + 1 primes : {f1}")
log(f"      injective <=> A = B + 1: {'holds' if inj_exact == f1 else 'FAILS'} on all {len(rows)}")
log(f"      (so the K of injectivity.log [q - #image] is exactly 2x the K of injectivity_square.log: e.g. q = 17: M = {rows[2][3]}, K_geo = {rows[2][4]})")
out["exact_q_le_3000"] = dict(n=len(rows), M_eq_2K=n_ok_2K, K_eq_agent=n_ok_agent, injective=inj_exact, F1=f1, rule_mismatch=mism_rule)

# ---------- (d): unit / conjugation invariance ----------
log("\n[d] injectivity (deficit) under units and conjugation, exact, q <= 400:")
inv_ok = True
for q, (A, B) in split_primes(5, 400):
    p = (A, B); base = image_deficit_exact(p)
    for u in [(1, 0), (0, 1), (-1, 0), (0, -1)]:
        for cj in (False, True):
            pp = mul(u, conj(p) if cj else p)
            if image_deficit_exact(pp) != base: inv_ok = False; log(f"      q = {q}: deficit differs for p' = {pp}")
log(f"      deficit identical for all 8 associates/conjugates of p, all {len(split_primes(5, 400))} primes <= 400: {inv_ok}")
out["unit_conj_invariant"] = inv_ok

# ---------- (e): rungs, prime or not ----------
log("\n[e] rung A = B + 1, p = (k+1) + ki, exact residue image, ALL k (q prime or not):")
badF1 = [k for k in range(1, 121) if image_deficit_exact((k + 1, k)) != 0]
log(f"      deficit 0 for all 1 <= k <= 120 (q up to {2 * 120 * 120 + 2 * 120 + 1}, composite q included): {'yes' if not badF1 else badF1}")
badF1np = [k for k in range(1, 401) if image_deficit_np(k + 1, k) != 0]
log(f"      numpy deficit 0 for all 1 <= k <= 400 (q up to {2 * 400 * 400 + 2 * 400 + 1}, prime or not): {'yes' if not badF1np else badF1np[:10]}")
log("      (the agent's k <= 3000 brute force uses the thin-strip count, which equals the independent lattice count K_geo and the image deficit/2 on every prime <= 3000 above)")
log("    rung B = 1, p = 2t + i, q = 4t^2 + 1 (prime or not):")
defB1 = {t: image_deficit_np(2 * t, 1) for t in range(1, 301)}
log(f"      deficit (= 2K) values for 2 <= t <= 300: {sorted(set(defB1[t] for t in range(2, 301)))};  t = 1 (q = 5): {defB1[1]}")
out["rungs"] = dict(F1_bad_k_exact=badF1, F1_bad_k_np=badF1np[:10], B1_deficit_values=sorted(set(defB1[t] for t in range(2, 301))))

# ---------- (f): all split primes <= 200000, vectorised exact ----------
log("\n[f] all split primes 5 <= q <= 200000, numpy exact residue image:")
def primes_upto(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, math.isqrt(X) + 1):
        if s[i]: s[i * i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]
split = [q for q in primes_upto(200000) if q % 4 == 1]
t1 = time.time(); inj = []; mismK = []; nF1 = 0
for q in split:
    A, B = gauss_rep(q); d = image_deficit_np(A, B)
    if d == 0: inj.append(q)
    if A == B + 1: nF1 += 1
    if d != 2 * agentK[q]: mismK.append((q, d, agentK[q]))
    if (d == 0) != (A == B + 1): log(f"      COUNTEREXAMPLE q = {q} (A, B) = {(A, B)} deficit {d}")
log(f"      split primes: {len(split)}; injective: {len(inj)} ({100 * len(inj) / len(split):.2f} %); A = B + 1 primes: {nF1}; agent list length {agent['n_injective']}")
log(f"      injective set == agent's 87-list: {inj == agent['injective_primes']}")
log(f"      deficit == 2 * agent K for all primes: {'yes' if not mismK else mismK[:5]}   ({time.time() - t1:.1f}s)")
out["all_primes"] = dict(n_split=len(split), n_injective=len(inj), injective=inj, matches_agent=(inj == agent['injective_primes']), nF1=nF1, deficit_2K_mismatches=mismK[:5])

# ---------- small symbolic sanity of the 'if' proof (no sympy needed) ----------
log("\n[g] 'if' proof identities (integer arithmetic, k = 1..3000): q/2 - B^2 = k + 1/2 > 0; A^2 - q/2 = k + 1/2 > 0; T_Y = -(q - 1); AB = (q-1)/2")
okg = all((2 * (k * k) < 2 * k * k + 2 * k + 1) and (2 * (k + 1) ** 2 > 2 * k * k + 2 * k + 1) and (-2 * (k + 1) * k == -(2 * k * k + 2 * k + 1 - 1)) and (2 * (k + 1) * k == 2 * k * k + 2 * k) for k in range(1, 3001))
log(f"      all identities hold: {okg}")
out["if_identities"] = okg
out["runtime_s"] = time.time() - t0
json.dump(out, open(os.path.join(HERE, "verify_injectivity-square_0.json"), "w"), indent=1)
log(f"\nwrote verify_injectivity-square_0.{{log,json}} ({time.time() - t0:.1f}s)")
