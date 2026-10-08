"""Skeptical re-check of the 'rules-critical' claim (tier-3 direction rules on Z[i] vs the threshold 16).

CLAIM under test (build agent): N = 5, 9, 13 converge 100 %; N = 17 marginal (58 % at R = 40, 50 % at R = 80);
N = 25 gives 7-24 %; N = 29 gives 0 % with no cycle at all; N = 37 gives 1.4 %; mu = 5u has 29-59 cycles vs 1-4
for 3+4i-type at the same norm.  Hex comparison quoted from scripts/eisenstein_rules/README.md section 2.

Everything here is re-implemented from scratch (no import of gauss.py): own Gaussian arithmetic, own direction
function (brute force: the unit u with (2+2i) | z - u), own memoised window sweep with the SAME conventions as
rules_critical.sweep3 (cap 1e15 on the norm, path > 20000 = undecided).

Checks:
  1. the 56 tier-3 rules (mu coprime to lam, 1 < N(mu) <= 40, rho = -direction(mu)) at R = 40 and R = 80:
     convergent fraction, #cycles, #classes mod units, compared with rules_critical.json a.rules / a.spot80;
  2. unit-equivariance step(u z) = u step(z) (so 'classes mod units' is the right count), and lam-divisions per
     expansion on random inputs (3 forced + geometric tail -> 4, hence crit 2^4 = 16);
  3. window dependence: convergent fraction at R = 20, 40, 80, 120 for one rule per type, plus deep random-start
     probes (box 1e4, seed 11, 100k steps, cap 1e30) -- the claim's percentages are R = 40 numbers;
  4. 'no cycle at all' for N = 29: exhaustive enumeration of cycles with e <= 7 expansions and <= 12 extra
     lam-divisions (closed form z0 (lam^K - mu^e) = rho sum_j u_j mu^(e-1-j) lam^(K_j)), validated on the N = 17 and
     N = 25 rules where the sweeps did find small cycles, plus the a-priori bound |z0| <= 2^-1.5 sum_i (|mu|/2^1.5)^i
     / (1 - |mu|^e 2^(-K/2)) that puts every cycle with larger K inside the swept window;
  5. the hex table (README section 2) re-run from scripts/eisenstein_rules/explore.py at its actual window
     (analyse.py section B: R = 30, ONE mu per norm, run_orbit max 2000 steps / cap 1e14), and hex at R = 30/40/80
     with the square sweep convention, so that square and hex can be compared at matched windows.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_rules-critical_1.py
Output: verify_rules-critical_1.log / .json next to this file.
"""
from __future__ import annotations
import sys, os, math, json, random, time, itertools
from collections import Counter, defaultdict
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


class Tee:
    def __init__(self, path): self.f = open(path, "w", encoding="utf8"); self.out = sys.stdout
    def write(self, s): self.f.write(s); self.out.write(s)
    def flush(self): self.f.flush(); self.out.flush()


sys.stdout = Tee(os.path.join(HERE, "verify_rules-critical_1.log"))
J = {}

# ---------------------------------------------------------------------------------------------------------------
# independent Gaussian arithmetic
# ---------------------------------------------------------------------------------------------------------------
def gmul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def gadd(x, y): return (x[0] + y[0], x[1] + y[1])
def gnorm(z): return z[0] * z[0] + z[1] * z[1]
def gconj(z): return (z[0], -z[1])
def gfmt(z): return "%d%+di" % z
def gpow(z, n):
    r = (1, 0)
    for _ in range(n): r = gmul(r, z)
    return r

U1, UI, UM1, UMI = (1, 0), (0, 1), (-1, 0), (0, -1)
UNITS = [U1, UI, UM1, UMI]
UNAME = {U1: "1", UI: "i", UM1: "-1", UMI: "-i"}
LAM = (1, 1); LAM3 = gpow(LAM, 3)            # (1+i)^3 = -2 + 2i
assert LAM3 == (-2, 2) and gnorm(LAM3) == 8


def gdivides(d, z):
    q = gmul(z, gconj(d)); n = gnorm(d)
    return q[0] % n == 0 and q[1] % n == 0


def gdiv(d, z):
    q = gmul(z, gconj(d)); n = gnorm(d); assert q[0] % n == 0 and q[1] % n == 0
    return (q[0] // n, q[1] // n)


def lam_div(z): return (z[0] + z[1]) % 2 == 0          # (1+i) | a+bi  iff  a+b even
def by_lam(z): return gdiv(LAM, z)


def vlam(z):
    v = 0
    while z != (0, 0) and lam_div(z): z = by_lam(z); v += 1
    return v


def direction(z):
    """brute force: the unit u with lam^3 | z - u."""
    if lam_div(z): return None
    hits = [u for u in UNITS if gdivides(LAM3, gadd(z, (-u[0], -u[1])))]
    assert len(hits) == 1, (z, hits)
    return hits[0]


def make_step(mu, rho):
    def step(z):
        if lam_div(z): return by_lam(z)
        return gadd(gmul(mu, z), gmul(rho, direction(z)))
    return step


def canon(cyc):
    k = min(range(len(cyc)), key=lambda i: (gnorm(cyc[i]), cyc[i]))
    return tuple(cyc[k:] + cyc[:k])


def unit_class(cyc): return min(canon([gmul(u, z) for z in cyc]) for u in UNITS)


def sweep(step, R, cap=10 ** 15, maxlen=20000):
    """memoised window sweep, same conventions as rules_critical.sweep3."""
    fate = {}; cycles = {}; basin = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen: res = cycles.setdefault(canon(path[seen[z]:]), len(cycles)); break
                if gnorm(z) > cap: res = "div"; break
                if len(path) > maxlen: res = "undecided"; break
                seen[z] = len(path); path.append(z); z = step(z)
            for p in path: fate[p] = res
            basin[res] += 1
    tot = sum(basin.values())
    cyc = [dict(cyc=c, len=len(c), e=sum(1 for z in c if not lam_div(z)), basin=basin[i] / tot, cls=unit_class(c)) for c, i in cycles.items()]
    return dict(conv=1 - basin["div"] / tot - basin["undecided"] / tot, und=basin["undecided"] / tot, ncyc=len(cyc),
                ncls=len({c["cls"] for c in cyc}), cycles=cyc)


# ---------------------------------------------------------------------------------------------------------------
# 1. the 56 tier-3 rules at R = 40 and R = 80 vs the JSON
# ---------------------------------------------------------------------------------------------------------------
print("=" * 100); print("1. TIER-3 DIRECTION RULES, independent re-implementation, R = 40 and R = 80"); print("=" * 100)
mus = sorted({(a, b) for a in range(-7, 8) for b in range(-7, 8) if 1 < a * a + b * b <= 40 and (a + b) % 2 == 1}, key=lambda m: (gnorm(m), m))
print("mu coprime to lam, 1 < N(mu) <= 40: %d, norms %s" % (len(mus), sorted({gnorm(m) for m in mus})))
rules = []
for mu in mus:
    rho = tuple(-c for c in direction(mu)); s = gadd(mu, rho); v = vlam(s)
    assert v >= 3, (mu, rho, s, v)
    rules.append(dict(mu=mu, rho=rho, N=gnorm(mu), v=v))
print("v_lam(mu + rho) over the 56 rules: %s  (>= 3 everywhere: tier 3)" % dict(Counter(r["v"] for r in rules)))

with open(os.path.join(HERE, "rules_critical.json"), encoding="utf8") as f: JB = json.load(f)
bj40 = {(tuple(r["mu"]), r["rho"]): r for r in JB["a"]["rules"] if r["tier"] == 3}
bj80 = {(tuple(r["mu"]), r["rho"]): r for r in JB["a"]["spot80"] if r["tier"] == 3}
assert len(bj40) == 56 and len(bj80) == 56

t0 = time.time(); maxd = defaultdict(float); mism = []
print("\n%9s %3s %3s | %7s %4s %4s | %7s %4s %4s | json40 json80 (conv, ncyc, ncls)" % ("mu", "rho", "N", "conv40", "ncyc", "ncls", "conv80", "ncyc", "ncls"))
for r in rules:
    step = make_step(r["mu"], r["rho"])
    s40 = sweep(step, 40); s80 = sweep(step, 80)
    r.update(conv40=s40["conv"], ncyc40=s40["ncyc"], ncls40=s40["ncls"], conv80=s80["conv"], und80=s80["und"], ncyc80=s80["ncyc"], ncls80=s80["ncls"],
             cycles40=[(c["len"], c["e"], round(c["basin"], 4)) for c in sorted(s40["cycles"], key=lambda c: -c["basin"])],
             cycles80=s80["cycles"])
    key = (r["mu"], UNAME[r["rho"]]); b40 = bj40[key]; b80 = bj80[key]
    d = dict(conv40=abs(s40["conv"] - b40["conv"]), ncyc40=abs(s40["ncyc"] - b40["ncyc"]), ncls40=abs(s40["ncls"] - b40["ncls"]),
             conv80=abs(s80["conv"] - b80["conv80"]), ncyc80=abs(s80["ncyc"] - b80["ncyc80"]), ncls80=abs(s80["ncls"] - b80["ncls80"]))
    for k, v in d.items(): maxd[k] = max(maxd[k], v)
    if any(v > 1e-9 for v in d.values()): mism.append((key, d))
    print("%9s %3s %3d | %6.1f%% %4d %4d | %6.1f%% %4d %4d | %6.1f%% %3d %2d  %6.1f%% %3d %2d" % (
        gfmt(r["mu"]), UNAME[r["rho"]], r["N"], 100 * s40["conv"], s40["ncyc"], s40["ncls"], 100 * s80["conv"], s80["ncyc"], s80["ncls"],
        100 * b40["conv"], b40["ncyc"], b40["ncls"], 100 * b80["conv80"], b80["ncyc80"], b80["ncls80"]))
print("(%.0fs)  max |difference| vs JSON: %s" % (time.time() - t0, {k: round(v, 6) for k, v in maxd.items()}))
print("mismatching rules: %d" % len(mism))
for m in mism[:10]: print("   ", m)
J["part1"] = dict(max_abs_diff_vs_json=dict(maxd), n_mismatch=len(mism),
                  rules=[dict(mu=list(r["mu"]), rho=UNAME[r["rho"]], N=r["N"], v=r["v"], conv40=r["conv40"], ncyc40=r["ncyc40"], ncls40=r["ncls40"],
                              conv80=r["conv80"], und80=r["und80"], ncyc80=r["ncyc80"], ncls80=r["ncls80"], cycles40=r["cycles40"]) for r in rules])

print("\nby norm (mean / min / max over the rules of that norm):")
print("%4s %5s | %22s | %22s | %12s %12s" % ("N", "N/16", "conv R=40 mean[min,max]", "conv R=80 mean[min,max]", "ncyc40 range", "ncls40 range"))
byN = defaultdict(list)
for r in rules: byN[r["N"]].append(r)
summ = {}
for N in sorted(byN):
    rs = byN[N]; c40 = [r["conv40"] for r in rs]; c80 = [r["conv80"] for r in rs]
    summ[N] = dict(conv40=(sum(c40) / len(c40), min(c40), max(c40)), conv80=(sum(c80) / len(c80), min(c80), max(c80)),
                   ncyc40=(min(r["ncyc40"] for r in rs), max(r["ncyc40"] for r in rs)), ncls40=(min(r["ncls40"] for r in rs), max(r["ncls40"] for r in rs)))
    print("%4d %5.2f | %6.1f%% [%5.1f, %5.1f] | %6.1f%% [%5.1f, %5.1f] | %12s %12s" % (
        N, N / 16, 100 * summ[N]["conv40"][0], 100 * summ[N]["conv40"][1], 100 * summ[N]["conv40"][2],
        100 * summ[N]["conv80"][0], 100 * summ[N]["conv80"][1], 100 * summ[N]["conv80"][2], summ[N]["ncyc40"], summ[N]["ncls40"]))
J["part1"]["by_norm"] = summ

print("\nN = 25 split by multiplier type (rational angle mu = 5u vs 3+4i-type):")
for r in byN[25]:
    typ = "5u (angle 0 mod 90)" if 0 in r["mu"] else "3+4i-type"
    print("  %7s %-20s R40 conv %5.1f%% ncyc %3d ncls %2d | R80 conv %5.1f%% ncyc %3d ncls %2d | cycles40 (len,e,basin): %s" % (
        gfmt(r["mu"]), typ, 100 * r["conv40"], r["ncyc40"], r["ncls40"], 100 * r["conv80"], r["ncyc80"], r["ncls80"], r["cycles40"][:6]))
print("N = 9 (mu = 3u, also rational angle) for comparison: ncyc40 %s ncls40 %s; N = 5: ncyc40 %s; N = 13: ncyc40 %s" % (
    [r["ncyc40"] for r in byN[9]], [r["ncls40"] for r in byN[9]], [r["ncyc40"] for r in byN[5]], [r["ncyc40"] for r in byN[13]]))

# ---------------------------------------------------------------------------------------------------------------
# 2. unit-equivariance and lam-divisions per expansion on random inputs
# ---------------------------------------------------------------------------------------------------------------
print("\n" + "=" * 100); print("2. STRUCTURE: unit-equivariance, divisions per expansion"); print("=" * 100)
rnd = random.Random(3); ok = True
for r in rules:
    step = make_step(r["mu"], r["rho"])
    for _ in range(200):
        z = (rnd.randint(-10 ** 6, 10 ** 6), rnd.randint(-10 ** 6, 10 ** 6))
        if z == (0, 0): continue
        for u in UNITS:
            if step(gmul(u, z)) != gmul(u, step(z)): ok = False
print("step(u z) = u step(z) for all units, 56 rules x 200 random z: %s   (=> cycles come in unit orbits; 'classes mod units' well defined)" % ok)
print("\nlam-adic valuation of the expansion output mu z + rho u on random coprime z (2000 per rule), by N(mu):")
print("  prediction: v >= 3 always; P(v - 3 >= k) = 2^-k; mean v = 4  =>  mean log-contraction per expansion 4 log 2 = log 16")
vstat = {}
for N in sorted(byN):
    cnt = Counter(); n = 0
    for r in byN[N]:
        step = make_step(r["mu"], r["rho"])
        for _ in range(2000):
            z = (rnd.randint(-10 ** 7, 10 ** 7), rnd.randint(-10 ** 7, 10 ** 7))
            if lam_div(z): z = gadd(z, U1)
            w = step(z); v = vlam(w); assert v >= 3; cnt[v] += 1; n += 1
    mean = sum(k * c for k, c in cnt.items()) / n
    tail = [sum(c for k, c in cnt.items() if k - 3 >= j) / n for j in (1, 2, 3)]
    vstat[N] = dict(mean=mean, tail=tail, n=n)
    print("  N = %2d: mean v = %.3f  P(extra>=1,2,3) = %.3f %.3f %.3f  (n = %d)" % (N, mean, *tail, n))
J["part2"] = dict(unit_equivariant=ok, valuation_stats=vstat)

# the tier-3 direction rule IS the Voronoi modulus rule for m = lam^3 (smallest-norm rep of the coprime classes = the units)
cos = {}
for a in range(-6, 7):
    for b in range(-6, 7):
        z = (a, b)
        if lam_div(z): continue
        u = direction(z); cos.setdefault(u, []).append(gnorm(z))
print("smallest norm in each coprime class mod lam^3: %s -> the unit itself is the unique smallest-norm representative;" % {UNAME[u]: min(v) for u, v in cos.items()})
print("  so c(z) = small_rep(-mu z mod lam^3) = -direction(mu) direction(z): the tier-3 direction rule coincides with make_rule(lam^3, mu),")
print("  and its critical norm from the ideal formula is N(lam^3) * N(lam)^(1/(N(lam)-1)) = 8 * 2 = 16 (consistent with part (d) of the build log).")

# ---------------------------------------------------------------------------------------------------------------
# 3. window dependence and deep probes
# ---------------------------------------------------------------------------------------------------------------
print("\n" + "=" * 100); print("3. WINDOW DEPENDENCE of the 'convergent fraction' (supercritical rules have window-dependent basins)"); print("=" * 100)
reps = [(4, 1), (1, 4), (5, 0), (4, 3), (5, 2), (6, 1), (3, 2)]
win = {}
for mu in reps:
    r = next(x for x in rules if x["mu"] == mu); step = make_step(mu, r["rho"]); row = {}
    t0 = time.time()
    for R in (20, 40, 80, 120):
        s = sweep(step, R); row[R] = (s["conv"], s["ncyc"], s["und"])
    win[mu] = row
    print("  mu = %6s N = %2d (%.2f x 16): " % (gfmt(mu), r["N"], r["N"] / 16) + "  ".join("R=%3d: %5.1f%% (%2d cyc, und %.1f%%)" % (R, 100 * c, n, 100 * u) for R, (c, n, u) in row.items()) + "   (%.0fs)" % (time.time() - t0))
J["part3"] = dict(window={gfmt(k): {str(R): v for R, v in row.items()} for k, row in win.items()})


def deep(step, starts, max_steps=100000, cap=10 ** 30):
    c = Counter(); mx = 0.0; tcyc = []
    for z0 in starts:
        seen = set(); z = z0; k = 0; fate = "undecided"; m = gnorm(z0)
        while k < max_steps:
            if z in seen: fate = "cycle"; break
            seen.add(z); z = step(z); k += 1; nz = gnorm(z)
            if nz > m: m = nz
            if nz > cap: fate = "diverge"; break
        c[fate] += 1; mx = max(mx, math.log10(m))
        if fate == "cycle": tcyc.append(k)
    n = len(starts)
    return dict(cycle=c["cycle"] / n, diverge=c["diverge"] / n, undecided=c["undecided"] / n, max_log10=mx, median_steps=(sorted(tcyc)[len(tcyc) // 2] if tcyc else None))


print("\ndeep random-start probes (200 starts, |a|,|b| <= 10^4, seed 11, 100k steps, cap 1e30) -- build agent used box 1000, seed 2, 300 starts:")
rnd = random.Random(11); starts = []
while len(starts) < 200:
    z = (rnd.randint(-10 ** 4, 10 ** 4), rnd.randint(-10 ** 4, 10 ** 4))
    if z != (0, 0): starts.append(z)
dp = {}
for mu in reps:
    r = next(x for x in rules if x["mu"] == mu); t0 = time.time()
    d = deep(make_step(mu, r["rho"]), starts); dp[gfmt(mu)] = d
    print("  mu = %6s N = %2d: cycle %5.1f%%  diverge %5.1f%%  undecided %5.1f%%  max log10 N %.1f  median steps to cycle %s   (%.0fs)" % (
        gfmt(mu), r["N"], 100 * d["cycle"], 100 * d["diverge"], 100 * d["undecided"], d["max_log10"], d["median_steps"], time.time() - t0))
J["part3"]["deep"] = dp

# ---------------------------------------------------------------------------------------------------------------
# 4. 'no cycle at all' for N = 29: exhaustive small-cycle enumeration
# ---------------------------------------------------------------------------------------------------------------
print("\n" + "=" * 100); print("4. SMALL-CYCLE ENUMERATION (closed form), validation on N = 17 / 25, then the eight N = 29 rules"); print("=" * 100)
print("a cycle with e expansions, division counts k_j = 3 + x_j (x_j >= 0 extras) and directions u_j (u_0 = 1 by unit symmetry) has")
print("  z0 (lam^K - mu^e) = rho sum_j u_j mu^(e-1-j) lam^(K_j),  K_j = k_0 + .. + k_(j-1).  Integrality of z0 is tested exactly,")
print("  every integral candidate is verified by running the rule.")

UNIT_ROT = [lambda t: (t[0], t[1]), lambda t: (-t[1], t[0]), lambda t: (-t[0], -t[1]), lambda t: (t[1], -t[0])]


def compositions(total, parts):
    if parts == 1: yield (total,); return
    for first in range(total + 1):
        for rest in compositions(total - first, parts - 1): yield (first,) + rest


def enumerate_cycles(mu, rho, emax, xmax):
    """set of canonical cycles with e <= emax expansions and total extras <= xmax (all K_j)."""
    step = make_step(mu, rho); found = {}; ntested = 0
    for e in range(1, emax + 1):
        units_idx = (np.zeros((1, 0), dtype=np.int64) if e == 1 else
                     np.array(list(itertools.product(range(4), repeat=e - 1)), dtype=np.int64))  # u_1..u_{e-1}
        mupow = [gpow(mu, e - 1 - j) for j in range(e)]
        for x in range(xmax + 1):
            for xs in compositions(x, e):
                ks = [3 + xi for xi in xs]; Kj = [sum(ks[:j]) for j in range(e)]; K = sum(ks)
                D = gadd(gpow(LAM, K), tuple(-c for c in gpow(mu, e))); ND = gnorm(D); Dc = gconj(D)
                terms = [gmul(rho, gmul(mupow[j], gpow(LAM, Kj[j]))) for j in range(e)]
                # numerator over all unit choices (vectorised): u_0 = 1
                num_re = np.full(len(units_idx), terms[0][0], dtype=np.int64); num_im = np.full(len(units_idx), terms[0][1], dtype=np.int64)
                for j in range(1, e):
                    t = terms[j]; rot = np.array([UNIT_ROT[k](t) for k in range(4)], dtype=np.int64)  # 4 x 2
                    num_re = num_re + rot[units_idx[:, j - 1], 0]; num_im = num_im + rot[units_idx[:, j - 1], 1]
                q_re = num_re * Dc[0] - num_im * Dc[1]; q_im = num_re * Dc[1] + num_im * Dc[0]
                hit = np.nonzero((q_re % ND == 0) & (q_im % ND == 0))[0]; ntested += len(units_idx)
                for h in hit:
                    z0 = (int(q_re[h]) // ND, int(q_im[h]) // ND)
                    if z0 == (0, 0): continue
                    # verify by running the rule
                    z = z0; path = [z0]
                    for _ in range(K + e):
                        z = step(z)
                        if z == z0: break
                        path.append(z)
                    if z == z0:
                        c = canon(path); found[c] = (len(c), sum(1 for p in c if not lam_div(p)))
    return found, ntested


def zbound(mu, e, K):
    """a-priori bound on |z0| for a cycle with e expansions and K >= 3e divisions (valid when 2^(K/2) > |mu|^e)."""
    r = math.sqrt(gnorm(mu)) / 2 ** 1.5; s = sum(r ** i for i in range(e)); den = 1 - gnorm(mu) ** (e / 2) / 2 ** (K / 2)
    return None if den <= 0 else 2 ** -1.5 * s / den


EMAX, XMAX = 7, 12
val = {}
for mu in [(4, 1), (1, 4), (-4, -1), (-1, -4), (5, 0), (4, 3), (-4, -3), (3, 2)]:
    r = next(x for x in rules if x["mu"] == mu); t0 = time.time()
    found, nt = enumerate_cycles(mu, r["rho"], EMAX, XMAX)
    swept = {c["cyc"]: (c["len"], c["e"]) for c in r["cycles80"]}
    swept_small = {c: v for c, v in swept.items() if v[1] <= EMAX and v[0] - 4 * v[1] <= XMAX}
    missing = [v for c, v in swept_small.items() if c not in found]
    extra = [v for c, v in found.items() if c not in swept]
    val[gfmt(mu)] = dict(found=sorted(found.values()), swept_small=sorted(swept_small.values()), missing=missing, extra_vs_R80=extra, tested=nt)
    print("  mu = %6s rho = %2s N = %2d: enumeration found %2d cycles (len,e) %s; R=80 sweep has %d cycles with e <= %d & extras <= %d: %s; missing %s; found-but-not-in-R80-sweep %s  (%.0fs, %d candidates)" % (
        gfmt(mu), UNAME[r["rho"]], r["N"], len(found), sorted(found.values()), len(swept_small), EMAX, XMAX, sorted(swept_small.values()), missing, extra, time.time() - t0, nt))
J["part4"] = dict(validation=val, emax=EMAX, xmax=XMAX)

print("\nthe eight N = 29 rules:")
n29 = {}
for r in byN[29]:
    t0 = time.time(); found, nt = enumerate_cycles(r["mu"], r["rho"], EMAX, XMAX)
    n29[gfmt(r["mu"])] = dict(found=sorted(found.values()), tested=nt)
    print("  mu = %6s rho = %2s: cycles with e <= %d, extras <= %d: %d %s  (%.0fs, %d candidates)" % (gfmt(r["mu"]), UNAME[r["rho"]], EMAX, XMAX, len(found), sorted(found.values()), time.time() - t0, nt))
J["part4"]["N29"] = n29
print("\na-priori bound on |z0| for extras = %d + 1 (K = 3e + %d), N(mu) = 29 -- if <= 80 the R = 80 sweep already covers all larger K:" % (XMAX, XMAX + 1))
bd = {}
for e in range(1, EMAX + 1):
    K = 3 * e + XMAX + 1; b = zbound((5, 2), e, K); bd[e] = b
    print("  e = %d: K >= %2d  =>  |z0| <= %s   %s" % (e, K, ("%.1f" % b) if b else "no bound (2^(K/2) <= |mu|^e)", "COMPLETE for this e (enumeration + window)" if b and b <= 80 else "NOT complete: larger K not covered"))
J["part4"]["bound_N29"] = bd

# ---------------------------------------------------------------------------------------------------------------
# 5. the hex table, re-run at its true window, and at matched windows
# ---------------------------------------------------------------------------------------------------------------
print("\n" + "=" * 100); print("5. HEX FAMILY A (Z[w]) -- README section 2 table re-run from explore.py (analyse.py section B conventions)"); print("=" * 100)
sys.path.insert(0, os.path.join(ROOT, "scripts", "eisenstein_rules"))
import explore as hx  # noqa: E402

cands = []
for a in range(-7, 8):
    for b in range(-7, 8):
        mu = (a, b)
        if mu == (0, 0) or hx.pi_divides(mu) or hx.norm(mu) <= 1: continue
        cands.append(mu)
by_norm = {}
for mu in sorted(cands, key=lambda m: (hx.norm(m), m)): by_norm.setdefault(hx.norm(mu), mu)


def collatz_rho(mu):
    for rho in hx.UNITS:
        s = hx.add(mu, rho)
        if s[0] % 3 == 0 and s[1] % 3 == 0: return rho


def hex_sweep(step, R, cap=10 ** 15, maxlen=3000):
    """memoised sweep; maxlen 3000 (not 20000) because the hex N = 16 edge-of-chaos rule has 200k-step wanderers
    (README) and a 20000-step cap at R = 80 would take ~1e8 steps; the undecided fraction is reported."""
    fate = {}; cycles = {}; basin = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen: res = cycles.setdefault(hx.canonical(path[seen[z]:]), len(cycles)); break
                if hx.norm(z) > cap: res = "div"; break
                if len(path) > maxlen: res = "undecided"; break
                seen[z] = len(path); path.append(z); z = step(z)
            for p in path: fate[p] = res
            basin[res] += 1
    tot = sum(basin.values())
    return dict(conv=1 - basin["div"] / tot - basin["undecided"] / tot, und=basin["undecided"] / tot, ncyc=len(cycles))


print("analyse.py section B: ONE mu per norm (first in (norm, tuple) order), rho = the unit with 3 | mu + rho, window |a|,|b| <= 30 in")
print("Eisenstein coordinates a + b w, run_orbit(max_steps = 2000, norm_cap = 1e14); 'converging' = fate 'cycle', undecided counted separately.")
print("%6s %8s %4s | %7s %8s %6s %5s | memoised sweep (cap 1e15, maxlen 3000): R=30, R=40, R=80 conv (ncyc, undecided)" % ("N(mu)", "mu", "rho", "cycle", "diverge", "undec", "#cyc"))
hexrows = {}
for N in sorted(by_norm):
    if N > 40: break
    mu = by_norm[N]; rho = collatz_rho(mu); step = hx.make_rule(mu, rho); t0 = time.time()
    fates = Counter(); cycles = set()
    for a in range(-30, 31):
        for b in range(-30, 31):
            if (a, b) == (0, 0): continue
            fate, cyc, n, orbit = hx.run_orbit(step, (a, b))
            fates[fate] += 1
            if cyc: cycles.add(cyc)
    tot = sum(fates.values())
    sw = {R: hex_sweep(step, R) for R in (30, 40, 80)}
    hexrows[N] = dict(mu=list(mu), rho=hx.UNIT_NAME[rho], cycle=fates["cycle"] / tot, diverge=fates["diverge"] / tot, undecided=fates["undecided"] / tot, ncyc=len(cycles),
                      sweep={str(R): (s["conv"], s["ncyc"], s["und"]) for R, s in sw.items()})
    print("%6d %8s %4s | %6.1f%% %7.1f%% %5.1f%% %5d | " % (N, hx.fmt(mu), hx.UNIT_NAME[rho], 100 * fates["cycle"] / tot, 100 * fates["diverge"] / tot, 100 * fates["undecided"] / tot, len(cycles))
          + "  ".join("R=%d: %5.1f%% (%d, und %.1f%%)" % (R, 100 * s["conv"], s["ncyc"], 100 * s["und"]) for R, s in sw.items()) + "   (%.0fs)" % (time.time() - t0))
J["part5"] = dict(hex=hexrows)

print("\nMATCHED COMPARISON (memoised sweep, cap 1e15; square maxlen 20000, hex maxlen 3000; one hex mu per norm vs mean over all square mu of that norm):")
print("  square crit 16 (tier 3 = lam^3 Voronoi rule); hex crit 3^2.5 = 15.59")
print("  %-28s | %-28s" % ("square: N (N/16) R40 R80", "hex: N (N/15.59) R30 R40 R80"))
sq = sorted(summ); hxN = sorted(hexrows)
for i in range(max(len(sq), len(hxN))):
    left = ("%2d (%.2f) %5.1f%% %5.1f%%" % (sq[i], sq[i] / 16, 100 * summ[sq[i]]["conv40"][0], 100 * summ[sq[i]]["conv80"][0])) if i < len(sq) else ""
    right = ("%2d (%.2f) %5.1f%% %5.1f%% %5.1f%%" % (hxN[i], hxN[i] / 3 ** 2.5, *[100 * hexrows[hxN[i]]["sweep"][k][0] for k in ("30", "40", "80")])) if i < len(hxN) else ""
    print("  %-28s | %-28s" % (left, right))

with open(os.path.join(HERE, "verify_rules-critical_1.json"), "w", encoding="utf8") as f: json.dump(J, f, indent=1, default=str)
print("\nwritten verify_rules-critical_1.log / .json")
