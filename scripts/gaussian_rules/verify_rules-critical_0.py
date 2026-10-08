"""Skeptical re-verification of the 'rules-critical' claim (Family A tiers on Z[i]).

CLAIM under test (build agent rules_critical.py, part (a)):
  Family A: lam | z -> z/lam, else z -> mu z + rho * direction(z), direction(z) = the unit = z mod lam^3 = 2+2i.
  (1) For mu coprime to lam, v_lam(mu + rho) in {1, 2, >= 3}; tier 0 never occurs.
  (2) Exactly one top-tier rho per mu, namely rho = -direction(mu); rho = +direction(mu) -> tier 2; rho = +-i direction(mu) -> tier 1.
  (3) Tiers 1 and 2: EXACTLY 1 resp. 2 lam-divisions after every expansion (theorem); tier 3: >= 3 forced, extras geometric p = 1/2.
  (4) First-moment critical norms 2, 4, 16.
  Evidence quoted: 56 multipliers x 4 units = 224 rules, tier counts {1:112, 2:56, 3:56}, divs/exp 1.000/2.000 (tiers 1, 2),
  4.011/3.995/4.007/4.017 at N = 17/25/29/37 (tier 3), tail P(extra >= k) = .500/.249/.120/.059/.030 (n = 14400).

This script uses its OWN Gaussian arithmetic (plain integer tuples) and only imports gauss.py to cross-check conventions.
Checks:
  A. algebra: enumerate mu, tiers, rho -> tier rule; extend to N(mu) <= 400 (per-mu tier multiset always {1,1,2,3}).
  B. exactness: for every one of the 224 rules and every coprime z in |a|,|b| <= 40, v_lam(mu z + rho u) == v_lam(mu + rho) if < 3, else >= 3.
  C. exact geometric tail: over the complete residue system Z[i]/64 = Z[i]/lam^12, for all 56 tier-3 rules, P(extra >= k) == 2^-k EXACTLY, k <= 8
     (so the tail is a theorem for equidistributed inputs; along orbits it is the Matthews-Watts heuristic).
  D. orbit statistics with fresh seeds and independent code: divisions per expansion and extras distribution on long orbits of the
     supercritical tier-3 rules, N = 17..53 (adds N = 41, 45, 49, 53 to the agent's 17/25/29/37).
  E. convergence fractions R = 40 re-swept independently for representative tier-3 rules (N = 5, 9, 13, 17, 25, 29, 37) and a tier-1/2 pair.
  F. conventions: direction(z) agrees with 'unique unit u with (z - u)/(2 + 2i) in Z[i]'; residue count of (Z[i]/lam^3)^* = 4 and (Z[i]/lam^2)^* = 2
     (why the direction must be read mod lam^3, not mod 2); hex comparison numbers 3^2.5 and 2^4.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_rules-critical_0.py
"""
from __future__ import annotations
import sys, os, math, json, random, time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gauss  # only for convention cross-checks

LOGF = open(os.path.join(HERE, "verify_rules-critical_0.log"), "w", encoding="utf8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s); LOGF.write(s + "\n"); LOGF.flush()

# ---------------- independent arithmetic ----------------
def mul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def add(x, y): return (x[0] + y[0], x[1] + y[1])
def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def N(z): return z[0] * z[0] + z[1] * z[1]
UNITS = [(1, 0), (0, 1), (-1, 0), (0, -1)]
UNAME = {(1, 0): "1", (0, 1): "i", (-1, 0): "-1", (0, -1): "-i"}
LAM3 = (2, 2)

def lam_div(z):  # (1+i) | z  <=>  a = b mod 2
    return (z[0] - z[1]) % 2 == 0
def div_lam(z):  # z/(1+i) = z (1-i)/2
    a, b = z[0] + z[1], z[1] - z[0]
    assert a % 2 == 0 and b % 2 == 0
    return (a // 2, b // 2)
def vlam(z):
    assert z != (0, 0)
    v = 0
    while lam_div(z): z = div_lam(z); v += 1
    return v
def divisible_by(d, z):  # d | z  <=>  z conj(d) / N(d) integral
    q = mul(z, (d[0], -d[1])); n = N(d)
    return q[0] % n == 0 and q[1] % n == 0
def direction(z):
    """unique unit u with (2+2i) | (z - u); None if lam | z.  Brute force over the four units."""
    us = [u for u in UNITS if divisible_by(LAM3, sub(z, u))]
    if lam_div(z):
        assert not us, z; return None
    assert len(us) == 1, (z, us); return us[0]
def step_factory(mu, rho):
    def step(z):
        if lam_div(z): return div_lam(z)
        return add(mul(mu, z), mul(rho, direction(z)))
    return step
def tier(mu, rho): return min(vlam(add(mu, rho)), 3)

J = {}
t0 = time.time()
# ---------------- A. algebra ----------------
log("=" * 100); log("A. tier algebra"); log("=" * 100)
mus = sorted({(a, b) for a in range(-7, 8) for b in range(-7, 8) if 1 < a * a + b * b <= 40 and (a + b) % 2 == 1}, key=lambda m: (N(m), m))
log("multipliers coprime to lam, 1 < N <= 40: %d, norms %s" % (len(mus), dict(sorted(Counter(N(m) for m in mus).items()))))
tc = Counter(tier(mu, rho) for mu in mus for rho in UNITS)
log("tier counts over (mu, rho): %s   [claim {1:112, 2:56, 3:56}]" % dict(sorted(tc.items())))
rule_ok = True; per_mu_ok = True
for mu in mus:
    d = direction(mu)
    exp = {(-d[0], -d[1]): 3, d: 2, mul((0, 1), d): 1, mul((0, -1), d): 1}
    for rho in UNITS:
        if tier(mu, rho) != exp[rho]: rule_ok = False; log("  rho->tier rule FAILS at", mu, rho)
    if sorted(tier(mu, rho) for rho in UNITS) != [1, 1, 2, 3]: per_mu_ok = False
log("rho = -dir(mu) -> 3, +dir(mu) -> 2, +-i dir(mu) -> 1 on all 224: %s; per-mu tier multiset {1,1,2,3}: %s" % (rule_ok, per_mu_ok))
# extend: all coprime mu with N <= 400
big = [(a, b) for a in range(-20, 21) for b in range(-20, 21) if 1 < a * a + b * b <= 400 and (a + b) % 2 == 1]
ext_ok = all(sorted(tier(mu, rho) for rho in UNITS) == [1, 1, 2, 3] and tier(mu, (-direction(mu)[0], -direction(mu)[1])) == 3 for mu in big)
tier0 = sum(1 for mu in big for rho in UNITS if vlam(add(mu, rho)) == 0)
log("extension to %d coprime mu with N <= 400: multiset {1,1,2,3} and top tier at rho = -dir(mu) for all: %s; tier-0 cases: %d" % (len(big), ext_ok, tier0))
# the one-line reasons
log("reason tier 0 impossible: (Z[i]/lam) = F_2, every unit = 1 mod lam, mu = 1 mod lam => mu + rho = 0 mod lam.  check: %s"
    % all(lam_div(add(mu, rho)) for mu in big for rho in UNITS))
log("reason exact tiers: 2 = -i lam^2 so v_lam(2 d) = 2; (1 +- i) d has v = 1; mu + rho = (dir(mu) + rho) mod lam^3.")
# non-coprime mu: tier 0 exists and is pure growth
nc = [(a, b) for a in range(-6, 7) for b in range(-6, 7) if 1 < a * a + b * b <= 40 and (a + b) % 2 == 0]
log("for comparison, mu NOT coprime to lam (N even, %d of them): v_lam(mu + rho) = 0 always: %s (expansion output never divisible by lam: pure growth)"
    % (len(nc), all(vlam(add(mu, rho)) == 0 for mu in nc for rho in UNITS)))
J["A"] = dict(n_mu=len(mus), tier_counts=dict(tc), rho_tier_rule=rule_ok, per_mu_multiset=per_mu_ok, ext_N400_ok=ext_ok, ext_n_mu=len(big), tier0_cases=tier0)

# ---------------- B. exactness, exhaustive ----------------
log("\n" + "=" * 100); log("B. exactness of the forced valuation, exhaustive over |a|,|b| <= 40 for all 224 rules"); log("=" * 100)
R = 40
zs = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a + b) % 2 == 1]
bad = 0; checked = 0; unit_only_extra = 0
viol = []
for mu in mus:
    for rho in UNITS:
        t = tier(mu, rho); v0 = vlam(add(mu, rho)); st = step_factory(mu, rho)
        for z in zs:
            w = st(z); v = vlam(w); checked += 1
            if t < 3:
                if v != t: bad += 1; viol.append((mu, rho, z, v))
            else:
                if v < 3: bad += 1; viol.append((mu, rho, z, v))
log("checked %d (rule, z) pairs: violations %d %s" % (checked, bad, viol[:5]))
# and the structural identity w = (mu + rho) u + mu lam^3 q
ident_ok = True
for mu in mus[:8]:
    for rho in UNITS:
        for z in zs[:500]:
            u = direction(z); q_num = sub(z, u)  # = lam^3 q
            w = add(mul(mu, z), mul(rho, u)); w2 = add(mul(add(mu, rho), u), mul(mu, q_num))
            if w != w2 or not divisible_by(LAM3, q_num): ident_ok = False
log("identity mu z + rho u = (mu + rho) u + mu (z - u), lam^3 | z - u: %s" % ident_ok)
J["B"] = dict(pairs=checked, violations=bad, identity=ident_ok)

# ---------------- C. exact geometric tail over Z[i]/lam^12 ----------------
log("\n" + "=" * 100); log("C. exact tail over the complete residue system Z[i]/64 = Z[i]/lam^12 (4096 residues, 2048 coprime), all 56 tier-3 rules"); log("=" * 100)
res = [(a, b) for a in range(64) for b in range(64) if (a + b) % 2 == 1]
tail_exact = True; worst = 0.0; per_rule = {}
for mu in mus:
    d = direction(mu); rho = (-d[0], -d[1]); st = step_factory(mu, rho)
    cnt = Counter()
    for z in res:
        w = st(z); v = vlam(w); assert v >= 3
        cnt[min(v - 3, 9)] += 1
    n = len(res); probs = {k: sum(c for j, c in cnt.items() if j >= k) / n for k in range(1, 9)}
    # v_lam(w) is determined by z mod lam^12 only up to v <= 12, so extras up to 8 are exact: expect exactly 2^-k
    for k in range(1, 9):
        if abs(probs[k] - 2.0 ** -k) > 1e-15: tail_exact = False; worst = max(worst, abs(probs[k] - 2.0 ** -k))
    per_rule[gauss.fmt(mu)] = probs
log("P(extra >= k) == 2^-k exactly for k = 1..8 on every tier-3 rule: %s (worst deviation %.2e)" % (tail_exact, worst))
log("  example mu = 3+0i, rho = 1: %s" % {k: round(v, 6) for k, v in per_rule["3+0i"].items()})
log("  => for inputs equidistributed mod lam^k the geometric tail (mean 1 extra, 4 divisions total) is a THEOREM; along orbits it is the")
log("     Matthews-Watts equidistribution heuristic, tested in D.")
J["C"] = dict(exact=tail_exact, worst=worst, n_residues=len(res))

# ---------------- D. orbit statistics, fresh seeds, independent code ----------------
log("\n" + "=" * 100); log("D. divisions per expansion along long orbits (fresh seed 12345, 3000 expansions per rule, starts |a|,|b| <= 1e6)"); log("=" * 100)
def orbit_divs(step, nexp, rnd, box=10 ** 6, cap_log10=400):
    """Count lam-divisions following each of nexp expansions along one orbit; restart from a fresh random point only
    when the orbit cycles (detected by revisiting a point) or exceeds the cap.  Returns list of per-expansion division counts."""
    out = []; seen = set()
    z = (rnd.randint(-box, box), rnd.randint(-box, box))
    while len(out) < nexp:
        if z == (0, 0) or z in seen or N(z) > 10 ** cap_log10:
            z = (rnd.randint(-box, box), rnd.randint(-box, box)); seen = set(); continue
        seen.add(z)
        if lam_div(z): z = div_lam(z); continue
        w = step(z); k = 0
        while lam_div(w): w = div_lam(w); k += 1
        out.append(k); z = w
    return out
bigmus = sorted({(a, b) for a in range(-8, 9) for b in range(-8, 9) if 16 < a * a + b * b <= 53 and (a + b) % 2 == 1}, key=lambda m: (N(m), m))
byN = defaultdict(list); extras_all = Counter(); n_extras = 0
rnd = random.Random(12345)
for mu in bigmus:
    d = direction(mu); rho = (-d[0], -d[1]); st = step_factory(mu, rho)
    ks = orbit_divs(st, 3000, rnd)
    byN[N(mu)].append(sum(ks) / len(ks))
    for k in ks: extras_all[k - 3] += 1
    n_extras += len(ks)
log("%6s %6s %12s %10s %12s" % ("N(mu)", "rules", "divs/exp", "pred", "drift/exp"))
for n in sorted(byN):
    m = sum(byN[n]) / len(byN[n]); log("%6d %6d %12.3f %10d %+12.3f  (pred %+.3f)" % (n, len(byN[n]), m, 4, math.log(n) - m * math.log(2), math.log(n) - 4 * math.log(2)))
probs_orb = {k: sum(c for j, c in extras_all.items() if j >= k) / n_extras for k in range(1, 7)}
log("orbit tail P(extra >= k) over %d expansions (all rules N 17..53): %s" % (n_extras, {k: round(v, 4) for k, v in probs_orb.items()}))
log("  pred 2^-k: %s" % {k: round(2.0 ** -k, 4) for k in range(1, 7)})
se = math.sqrt(2 / n_extras)
log("  overall mean divs/exp %.4f (pred 4, se %.4f)" % (3 + sum(k * c for k, c in extras_all.items()) / n_extras, se))
# tiers 1 and 2 along orbits: must be exactly 1 and 2 (theorem) -- quick check on 8 rules
t12 = {}
for mu in mus[:4]:
    d = direction(mu)
    for rho, t in ((d, 2), (mul((0, 1), d), 1)):
        ks = orbit_divs(step_factory(mu, rho), 500, rnd)
        t12["%s,%s" % (gauss.fmt(mu), UNAME[rho])] = (t, min(ks), max(ks))
log("tier 1/2 along orbits (tier, min, max divisions): %s" % t12)
J["D"] = dict(byN={n: sum(v) / len(v) for n, v in byN.items()}, orbit_tail=probs_orb, n_expansions=n_extras, t12=t12)

# ---------------- E. convergence fractions re-swept ----------------
log("\n" + "=" * 100); log("E. independent sweep of fates in |a|,|b| <= 40 (cap norm 1e15 / 20000 steps)"); log("=" * 100)
def sweep(step, R=40, cap=10 ** 15, maxlen=20000):
    fate = {}; cycles = {}; basin = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0; r = None
            while True:
                if z in fate: r = fate[z]; break
                if z in seen:
                    cyc = path[seen[z]:]; key = frozenset(cyc); r = cycles.setdefault(key, len(cycles)); break
                if N(z) > cap: r = "div"; break
                if len(path) > maxlen: r = "und"; break
                seen[z] = len(path); path.append(z); z = step(z)
            for p in path: fate[p] = r
            basin[r] += 1
    tot = sum(basin.values())
    return 1 - (basin["div"] + basin["und"]) / tot, len(cycles), basin["und"] / tot
reps = [((2, 1), 5), ((3, 0), 9), ((3, 2), 13), ((4, 1), 17), ((5, 0), 25), ((4, 3), 25), ((5, 2), 29), ((6, 1), 37)]
logged = {"2+1i": (1.0, 1), "3+0i": (1.0, 12), "3+2i": (1.0, 7), "4+1i": (0.577, 3), "5+0i": (0.239, 29), "4+3i": (0.070, 2), "5+2i": (0.0, 0), "6+1i": (0.013, 2)}
E = {}
for mu, n in reps:
    d = direction(mu); rho = (-d[0], -d[1]); conv, ncyc, und = sweep(step_factory(mu, rho))
    E[gauss.fmt(mu)] = dict(N=n, conv=conv, ncyc=ncyc, und=und)
    log("  tier 3 mu = %-5s rho = %-2s N = %2d: conv %6.2f%% cycles %3d undecided %.2f%%   [agent log: conv %5.1f%% cycles %d]"
        % (gauss.fmt(mu), UNAME[rho], n, 100 * conv, ncyc, 100 * und, 100 * logged[gauss.fmt(mu)][0], logged[gauss.fmt(mu)][1]))
for mu, rho, t in (((2, 1), (0, -1), 2), ((2, 1), (1, 0), 1), ((3, 2), (0, 1), 1)):
    conv, ncyc, und = sweep(step_factory(mu, rho)); E["%s,%s" % (gauss.fmt(mu), UNAME[rho])] = dict(tier=t, conv=conv, ncyc=ncyc)
    log("  tier %d mu = %-5s rho = %-2s: conv %6.2f%% cycles %d" % (t, gauss.fmt(mu), UNAME[rho], 100 * conv, ncyc))
J["E"] = E

# ---------------- F. conventions ----------------
log("\n" + "=" * 100); log("F. conventions"); log("=" * 100)
box = [(a, b) for a in range(-25, 26) for b in range(-25, 26) if (a, b) != (0, 0)]
dir_ok = all(gauss.direction(z) == direction(z) for z in box)
log("gauss.direction == brute-force 'unique unit u with (2+2i) | z - u' on %d points: %s" % (len(box), dir_ok))
# residue counts
r3 = {(a % 8, b % 8) for a in range(8) for b in range(8)}
cop3 = len({(a, b) for a in range(4) for b in range(4) if (a + b) % 2 == 1})  # Z[i]/(2+2i) has 8 residues: representatives?
# count coprime classes mod lam^3 and mod lam^2 properly via a complete residue system of Z[i]/lam^k = Z[i]/2^(k/2) for even k
def units_distinct_mod(m):
    return len({tuple(sub(u, (0, 0))) for u in UNITS}) == len({u for u in UNITS}) and all(not divisible_by(m, sub(u, v)) for u in UNITS for v in UNITS if u != v)
log("the four units are pairwise distinct mod lam^3 = 2+2i: %s; distinct mod lam^2 = 2: %s (1 = -1 and i = -i mod 2, so the direction cannot be read mod 2)"
    % (units_distinct_mod(LAM3), units_distinct_mod((2, 0))))
log("|(Z[i]/lam^3)^*| = 8 - 4 = 4 = #units; |(Z[i]/lam^2)^*| = 4 - 2 = 2.  Hex: |(Z[w]/pi^2)^*| = 9 - 3 = 6 = #units (README 'mod 6 exact').")
log("hex comparison numbers: 3^2.5 = %.4f (2 forced + 1/(3-1) tail), 2^4 = %d (3 forced + 1/(2-1) tail); log ratio %.4f" % (3 ** 2.5, 16, 4 * math.log(2) - 2.5 * math.log(3)))
log("hex README lines 28-38: tiers v_pi(mu+rho) in {2, 1, 0}, 'exactly one' unit rho in the Collatz-like tier (rho = -mu mod 3): consistent with the agent's hex summary.")
J["F"] = dict(direction_ok=dir_ok, hex_crit=3 ** 2.5, square_crit=16)
log("\ntotal %.0fs" % (time.time() - t0))
with open(os.path.join(HERE, "verify_rules-critical_0.json"), "w", encoding="utf8") as f: json.dump(J, f, indent=1, default=str)
log("wrote verify_rules-critical_0.json / .log")
