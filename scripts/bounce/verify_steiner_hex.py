"""Independent correctness check of the 'baker-hex' probe (steiner_hex.py / steiner_hex_runs.py).

Checks, each printed with PASS/FAIL:
  A. Covering radius: small_rep (modulus_scan.py) returns the minimal-norm representative of every
     class mod p, and N(c) <= N(p)/3 (hex covering radius |p|/sqrt3) -- the kick bound rests on this.
  B. Multiplicative independence of (N(p), N(mu)) for the six quoted pairs (N(p) prime => need
     N(mu) not a power of N(p)); this is the hypothesis of LMN95 Cor. 2 / Laurent 2008 Cor. 2.
  C. Recompute with mpmath the LMN95 Cor.2, Laurent08 Cor.2 and Baker-Wustholz93 lower bounds and the
     log10 of the per-e ball for the six (p, N(mu), e, k) quoted; compare with the claim's numbers.
     Also compute the RIGOROUS ball from Lambda <= -2e log(1 - delta) (instead of the first-order
     Lambda <= 2e delta) and report the relative difference.
  D. Per-cycle checks on steiner_hex_cycles.json: Lambda = |r|; Lambda <= first-order and rigorous
     kick bounds; b' in the constant regime; LMN bound < actual Lambda (sanity).
  E. Crossover e where the Baker ball first beats the trivial ball |x0| <= |S| (independent code).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_steiner_hex.py
"""
import sys, os, math, json
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from explore import mul, norm, UNITS
from modulus_scan import small_rep, sub, conj
import mpmath as mp
mp.mp.dps = 50
OUT = os.path.dirname(os.path.abspath(__file__))
PRIMES = {"p7": (3, 1), "p13": (4, 1), "p19": (5, 2), "p31": (6, 1)}
ok_all = True
def report(name, ok, detail=""):
    global ok_all; ok_all &= bool(ok)
    print("  [%s] %s %s" % ("PASS" if ok else "FAIL", name, detail))

# ---------- A. covering radius / minimality of small_rep ----------
print("=== A. small_rep minimality and N(c) <= N(p)/3 ===")
for name, p in PRIMES.items():
    Np = norm(p); worst = 0; bad_min = 0; classes = set()
    B = Np  # a box of side 2Np+1 covers every class many times
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            z = (a, b); c = small_rep(z, p, Np)
            # brute-force minimum over z - t p, t in a box CENTRED on the Euclidean quotient z/p
            q = mul(z, conj(p)); x0, y0 = q[0] // Np, q[1] // Np
            m = min(norm(sub(z, mul((s, t), p))) for s in range(x0 - 4, x0 + 6) for t in range(y0 - 4, y0 + 6))
            if norm(c) != m: bad_min += 1
            worst = max(worst, norm(c))
            q = mul(z, conj(p)); classes.add((q[0] % Np, q[1] % Np))
    report("%s: small_rep minimal for all %d box points" % (name, (2 * B + 1) ** 2), bad_min == 0, "(mismatches %d)" % bad_min)
    report("%s: max N(c) = %d <= N(p)/3 = %.2f" % (name, worst, Np / 3), 3 * worst <= Np)

# ---------- B. multiplicative independence ----------
print("\n=== B. multiplicative independence of (N(p), N(mu)) ===")
PAIRS = [("p7", 9, 117, 132), ("p7", 13, 9, 12), ("p13", 16, 248, 268), ("p19", 25, 225, 246), ("p31", 37, 114, 120), ("p31", 49, 45, 51)]
def is_power_of(n, q):
    while n % q == 0 and n > 1: n //= q
    return n == 1
for name, n, e, k in PAIRS:
    Np = norm(PRIMES[name])
    # N(p) prime?  then dependence <=> n is a power of Np
    prime = all(Np % d for d in range(2, int(Np ** 0.5) + 1))
    report("%s N(mu)=%d: N(p)=%d prime=%s, N(mu) power of N(p)=%s -> independent" % (name, n, Np, prime, is_power_of(n, Np)), prime and not is_power_of(n, Np))

# ---------- C. constants ----------
print("\n=== C. two-log lower bounds and the ball (mpmath) ===")
def LMN95(Np, Nmu, e, k):
    bp = k / mp.log(Nmu) + e / mp.log(Np)
    return -mp.mpf("24.34") * max(mp.log(bp) + mp.mpf("0.14"), 21, mp.mpf("0.5")) ** 2 * mp.log(Np) * mp.log(Nmu), bp
def L08(Np, Nmu, e, k):
    bp = k / mp.log(Nmu) + e / mp.log(Np)
    return -mp.mpf("17.9") * max(mp.log(bp) + mp.mpf("0.38"), 30, 1) ** 2 * mp.log(Np) * mp.log(Nmu)
def BW93(Np, Nmu, e, k):
    C = 18 * math.factorial(3) * 2 ** 3 * 32 ** 4 * mp.log(4)
    return -C * mp.log(Np) * mp.log(Nmu) * mp.log(max(e, k)), C
claimed = {("p7", 9): 19934, ("p7", 13): 23268, ("p13", 16): 33154, ("p19", 25): 44185, ("p31", 37): 57806, ("p31", 49): 62303}
print("  constant regime: 24.34*21^2 = %s ; 17.9*30^2 = %s ; boundary b' = e^20.86 = %s" % (mp.nstr(mp.mpf("24.34") * 441, 8), mp.nstr(mp.mpf("17.9") * 900, 8), mp.nstr(mp.e ** mp.mpf("20.86"), 6)))
for name, n, e, k in PAIRS:
    p = PRIMES[name]; Np = norm(p)
    lb, bp = LMN95(Np, n, e, k); lb2 = L08(Np, n, e, k); lbw, C = BW93(Np, n, e, k)
    pref = 2 * e * mp.sqrt(Np) / (mp.sqrt(3) * mp.sqrt(n))
    log10_first = (mp.log(pref) - lb) / mp.log(10)
    # rigorous: Lambda <= -2e log(1 - delta)  =>  delta >= 1 - exp(-Lambda/(2e)) >= 1 - exp(-exp(lb)/(2e))
    eps = mp.exp(lb) / (2 * e)
    delta_min = -mp.expm1(-eps)           # 1 - exp(-eps), computed stably
    log10_rig = (mp.log(mp.sqrt(Np) / (mp.sqrt(3) * mp.sqrt(n))) - mp.log(delta_min)) / mp.log(10)
    Lam = abs(e * mp.log(n) - k * mp.log(Np))
    report("%s N(mu)=%d (e,k)=(%d,%d): LMN95 log|L| >= %s (b'=%s, log b'+0.14=%s < 21), L08 %s, BW93 %s; actual log Lam = %s" %
           (name, n, e, k, mp.nstr(lb, 7), mp.nstr(bp, 5), mp.nstr(mp.log(bp) + mp.mpf("0.14"), 4), mp.nstr(lb2, 7), mp.nstr(lbw, 4), mp.nstr(mp.log(Lam), 5)),
           lb < mp.log(Lam) and lb2 < lb and lbw < lb2)
    report("      log10 ball first-order = %s  (claimed %d)  rigorous = %s  rel diff = %s" %
           (mp.nstr(log10_first, 7), claimed[(name, n)], mp.nstr(log10_rig, 7), mp.nstr((log10_rig - log10_first) * mp.log(10), 3)),
           int(mp.nint(log10_first)) == claimed[(name, n)])
    if (name, n) == ("p7", 9): print("      BW93 constant C(2,1) = %s" % mp.nstr(C, 6))

# ---------- D. per-cycle from json ----------
print("\n=== D. per-cycle checks on steiner_hex_cycles.json ===")
rows = json.load(open(os.path.join(OUT, "steiner_hex_cycles.json")))
nz = [a for a in rows if a["Lam"] > 0]
report("Lambda = |r| to 1e-9 for all %d cycles" % len(rows), all(abs(a["Lam"] - abs(a["r"])) < 1e-9 for a in rows))
report("Lambda <= 2 e delta (first order) for all", all(a["Lam"] <= a["bound1"] + 1e-12 for a in rows))
report("Lambda <= -2e log(1-delta) (rigorous) for all", all(a["Lam"] <= a["bound_rig"] + 1e-12 for a in rows))
report("first-order <= rigorous for all", all(a["bound1"] <= a["bound_rig"] + 1e-12 for a in rows))
bps = [a["k"] / math.log(a["Nmu"]) + a["e"] / math.log(a["Np"]) for a in rows]
report("all b' < e^20.86 (constant regime); max b' = %.1f" % max(bps), max(bps) < math.exp(20.86))
dep = [a for a in rows if a["dep"]]
print("  cycles flagged dep (log N(mu)/log N(p) rational): %d ; Lambda=0 cycles: %d (must coincide with dep or e=k=0)" % (len(dep), sum(a["Lam"] == 0 for a in rows)))
print("  max Lambda/first-order ratio = %.3f ; max delta = %.3f ; cycles with delta >= 1: %d" % (max(a["Lam"] / a["bound1"] for a in nz if a["bound1"] > 0), max(a["delta"] for a in rows), sum(a["delta"] >= 1 for a in rows)))
# the first-order bound is NOT a theorem: |log|1+u|^2| can exceed 2|u| when u is near -1; show the worst case over the cycles' actual kicks
print("  worst actual per-step |log|1+u|^2| / (2|u|) is bounded by -log(1-maxkick)/maxkick = %.3f" % max(-math.log(1 - a["maxkick"]) / a["maxkick"] for a in rows if 0 < a["maxkick"] < 1))

# ---------- E. crossover vs trivial ball (independent) ----------
print("\n=== E. crossover: Baker ball vs trivial |x0| <= |S| (p7, N(mu)=9) ===")
Np, n = 7, 9; x = mp.log(n) / mp.log(Np)
def triv_log10(e):
    k = int(mp.nint(e * x)); k = max(k, e)
    lp, lm = mp.log(Np) / 2, mp.log(n) / 2
    # |S| <= (|p|/sqrt3) sum_{j=0}^{e-1} |mu|^{e-1-j} |p|^{K_{j-1}},  K_{j-1} <= k - (e - j)
    terms = [(e - 1 - j) * lm + (k - e + j) * lp for j in range(e)]
    M = max(terms); s = M + mp.log(sum(mp.exp(t - M) for t in terms))
    return (lp - mp.log(3) / 2 + s) / mp.log(10)
def baker_log10(e):
    k = int(mp.nint(e * x)); lb, _ = LMN95(Np, n, e, k)
    return (mp.log(2 * e * mp.sqrt(Np) / (mp.sqrt(3) * mp.sqrt(n))) - lb) / mp.log(10)
lo, hi = 1, 200000
while hi - lo > 1:
    mid = (lo + hi) // 2
    if baker_log10(mid) < triv_log10(mid): hi = mid
    else: lo = mid
print("  Baker ball first beats trivial ball at e = %d (probe reported 37495); at e = 10: triv 10^%s, Baker 10^%s" % (hi, mp.nstr(triv_log10(10), 4), mp.nstr(baker_log10(10), 6)))
print("\nALL CHECKS PASS" if ok_all else "\nSOME CHECKS FAILED")
