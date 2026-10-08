"""Item 1 of the Z[i] programme: rule family, tiers, critical-norm law, Joseph's map, the N(mu) = 16 question.

Square-lattice twin of scripts/eisenstein_rules/{explore,analyse,modulus_scan4}.py.  Everything here is
computed; see rules_critical.log / .json / .png next to this file.

(a) Family A (direction rule, gauss.make_direction_rule): lam | z -> z/lam, else mu z + rho * direction(z),
    direction(z) = the unit congruent to z mod lam^3 = 2 + 2i.  Since z = u (mod lam^3),
    mu z + rho u = (mu + rho) u (mod lam^3), so t = min(v_lam(mu + rho), 3) lam-divisions are forced after an
    expansion.  For t < 3 the valuation is EXACT (w = (mu + rho) u + mu lam^3 q, so v_lam(w) = v_lam(mu + rho) when that
    is < 3: exactly 1 or exactly 2 divisions, never more -- the square twin of the hex 'tier 1 = exactly one' proof);
    only at t = 3 is the residue mod lam^4 free, and extras then arrive geometrically with p = 1/N(lam) = 1/2,
    expected 1/(N(lam) - 1) = 1.  Budget per expansion: t log 2 (t = 1, 2), 4 log 2 (t = 3)  =>  crit 2, 4, 16.
    For mu coprime to lam every unit is = 1 (mod lam), so mu + rho is ALWAYS divisible by lam: tier 0 does not
    exist (hex: tiers 0, 1, 2).  rho = -direction(mu) gives tier 3, rho = +direction(mu) tier 2, rho = +-i direction(mu)
    tier 1.  All mu with 1 < N(mu) <= 40 coprime to lam, all four rho, window R = 40 (spot checks R = 80),
    paired-block contraction budget on long random orbits, cycle lists, cycles through the units, cycles shared
    across rules.
(b) Critical-norm law N(mu)_crit = N(m) prod_{p | m} N(p)^{1/(N(p)-1)} on Gaussian ideal moduli (lam, inert 3, 7,
    11, eighteen split primes; singles, squares, lam*p, lam^2*p, lam^3*p, triple products), measured with the
    paired expansion -> contraction block budget of modulus_scan4.py (6000 complete blocks; the restart happens only
    at an expansion INPUT, so no forced contraction is ever dropped -- the restart bias of modulus_scan3.py).
(c) Joseph 1998 (Fib. Quart. 36, 309-317): T(z) = z/2 on [0], (3z+1)/2 on [1], (3z+i)/2 on [i], (3z+1+i)/2 on
    [1+i], classes of Z[i]/2Z[i].  Implemented verbatim; the 77 cycles of Kucinski 2000 (period <= 400) are
    checked; fates in R = 60; located in our family (m = 2 as an ELEMENT with four classes, mu = 3, offset = the
    residue of z itself, contraction by 2 only -- so Moller's d^{d/(d-1)} with d = 4 classes, 6.35, is the relevant
    threshold, not the ideal-lam version 8); the lam-refined variant (contract by lam whenever lam | z) is run too.
(d) N(mu) = 16: hex family A has 3^{2.5} = 15.59 (direction read mod pi^2: 2 forced + 1/2 tail), square family A
    has 2^4 = 16 (direction read mod lam^3: 3 forced + 1 tail).  16 = N(lam^4) is itself a norm of a power of lam,
    so NO multiplier coprime to lam has norm 16: mu = 4 u lies in (lam^3) and the rule degenerates (verified).
    The honest edge-of-chaos candidates are N(mu) = 13 (0.81 x crit) and 17 (1.06 x crit); deep probes.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/rules_critical.py
"""
from __future__ import annotations
import sys, os, math, json, random, time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gauss import (mul, add, sub, neg, conj, norm, fmt, UNITS, UNIT_NAME, ONE, I, LAMBDA, LAMBDA3, lam_divides,
                   div_lam, divides, exact_div, v_lam, direction, canonical, unit_class, small_rep, Prime, Modulus,
                   make_rule, make_direction_rule, LAM_PRIME, sweep_cycles)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

LOG2 = math.log(2)


class Tee:
    def __init__(self, path): self.f = open(path, "w", encoding="utf8"); self.out = sys.stdout
    def write(self, s): self.f.write(s); self.out.write(s)
    def flush(self): self.f.flush(); self.out.flush()


# ----------------------------------------------------------------------------------------------------------------
# generic tools
# ----------------------------------------------------------------------------------------------------------------
def not_lam(z): return not lam_divides(z)


def paired_budget(step, coprime, nblocks=6000, seed=0, restart_norm=10 ** 50, box=10 ** 7):
    """Mean log-contraction per expansion and mean contraction steps per expansion, from complete
    expansion -> contraction blocks (modulus_scan4.py).  Restart only at an expansion input."""
    rnd = random.Random(seed); tot = 0.0; n = 0; nsteps = 0
    def fresh(): return (rnd.randint(-box, box), rnd.randint(-box, box))
    z = fresh()
    while n < nblocks:
        guard = 0
        while not coprime(z):
            z = step(z); guard += 1
            if z == (0, 0) or guard > 10 ** 6: z = fresh(); guard = 0
        if norm(z) > restart_norm: z = fresh(); continue
        w = step(z); block = 0.0; k = 0
        while not coprime(w):
            v = step(w); block += math.log(norm(w)) - math.log(norm(v)); w = v; k += 1
        tot += block; n += 1; nsteps += k; z = w
    return tot / n, nsteps / n


def sweep3(step, coprime, R, cap=10 ** 15, maxlen=20000):
    """Like gauss.sweep_cycles but separates 'div' (norm > cap) from 'undecided' (path > maxlen)."""
    fate = {}; cycles = {}; basin = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen: res = cycles.setdefault(canonical(path[seen[z]:]), len(cycles)); break
                if norm(z) > cap: res = "div"; break
                if len(path) > maxlen: res = "undecided"; break
                seen[z] = len(path); path.append(z); z = step(z)
            for p in path: fate[p] = res
            basin[res] += 1
    tot = sum(basin.values()); out = []
    for cyc, cid in cycles.items():
        e = sum(1 for z in cyc if coprime(z))
        out.append(dict(cyc=cyc, len=len(cyc), e=e, minN=norm(cyc[0]), basin=basin[cid] / tot, cls=unit_class(cyc)))
    out.sort(key=lambda c: -c["basin"])
    return out, basin["div"] / tot, basin["undecided"] / tot, fate


def deep_probe(step, coprime, starts, max_steps=100000, cap=10 ** 30):
    """Long runs: fate, steps to decide, max log10 norm reached."""
    res = []
    for z0 in starts:
        seen = {}; z = z0; mx = norm(z0); k = 0; fate = "undecided"
        while k < max_steps:
            if z in seen: fate = "cycle"; break
            seen[z] = k; z = step(z); k += 1; nz = norm(z)
            if nz > mx: mx = nz
            if nz > cap: fate = "diverge"; break
        res.append(dict(z0=z0, fate=fate, steps=k, maxlog10=math.log10(mx)))
    return res


def summarise_probe(res):
    c = Counter(r["fate"] for r in res); n = len(res)
    mx = max(r["maxlog10"] for r in res)
    cyc_steps = [r["steps"] for r in res if r["fate"] == "cycle"]
    return dict(n=n, cycle=c["cycle"] / n, diverge=c["diverge"] / n, undecided=c["undecided"] / n,
                max_log10_norm=mx, median_steps_to_cycle=(sorted(cyc_steps)[len(cyc_steps) // 2] if cyc_steps else None),
                max_steps_to_cycle=(max(cyc_steps) if cyc_steps else None))


def cyc_str(cyc, n=12):
    return " -> ".join(fmt(z) for z in cyc[:n]) + (" ..." if len(cyc) > n else "")


# ----------------------------------------------------------------------------------------------------------------
# (a) family A
# ----------------------------------------------------------------------------------------------------------------
def part_a(J):
    print("=" * 110); print("(a) FAMILY A on Z[i]: lam | z -> z/lam, else mu z + rho * direction(z)"); print("=" * 110)
    print("tier t = min(v_lam(mu + rho), 3).  w = mu z + rho u = (mu + rho) u + mu lam^3 q  =>  v_lam(w) = v_lam(mu + rho) EXACTLY when < 3;")
    print("  tier 3: 3 forced + geometric tail 1/(N(lam)-1) = 1.  Budget per expansion: 1, 2, 4 x log 2  =>  crit N(mu) = 2, 4, 16.")
    print("hex: tier 0 none (crit 1), tier 1 exactly one (crit 3), tier 2: 2 forced + tail 1/(3-1) -> 3^2.5 = 15.59.")
    # structural fact: tier 0 impossible
    mus = sorted({(a, b) for a in range(-7, 8) for b in range(-7, 8) if 1 < a * a + b * b <= 40 and (a + b) % 2 == 1},
                 key=lambda m: (norm(m), m))
    tiers_seen = Counter()
    for mu in mus:
        for rho in UNITS: tiers_seen[min(v_lam(add(mu, rho)), 3)] += 1
    print("multipliers coprime to lam with 1 < N(mu) <= 40: %d (norms %s); tier counts over all (mu, rho): %s"
          % (len(mus), sorted({norm(m) for m in mus}), dict(sorted(tiers_seen.items()))))
    # check the rho -> tier rule
    ok = all(min(v_lam(add(mu, rho)), 3) == (3 if rho == neg(direction(mu)) else 2 if rho == direction(mu) else 1)
             for mu in mus for rho in UNITS)
    print("rho = -direction(mu) -> tier 3, rho = direction(mu) -> tier 2, rho = +-i direction(mu) -> tier 1: %s" % ok)

    rows = []
    t0 = time.time()
    for mu in mus:
        for rho in UNITS:
            t = min(v_lam(add(mu, rho)), 3)
            step = make_direction_rule(mu, rho)
            cyc, div = sweep_cycles(None, mu, R=40, step=step, coprime=not_lam)
            bud, spe = paired_budget(step, not_lam, nblocks=2000, seed=1)
            pd = t if t < 3 else 4
            row = dict(mu=mu, rho=UNIT_NAME[rho], N=norm(mu), tier=t, v=v_lam(add(mu, rho)), conv=1 - div, ncyc=len(cyc),
                       ncls=len({c["cls"] for c in cyc}), budget=bud, divs_per_exp=spe, pred_divs=pd,
                       pred_crit=2 ** pd, drift_per_exp=math.log(norm(mu)) - bud,
                       cycles=[dict(len=c["len"], e=c["e"], basin=round(c["basin"], 4), minN=c["minN"],
                                    has_unit=any(z in UNITS for z in c["cyc"]), cyc=[list(z) for z in c["cyc"]]) for c in
                               sorted(cyc, key=lambda c: -c["basin"])])
            rows.append(row)
    print("swept %d rules at R = 40 in %.1fs" % (len(rows), time.time() - t0))

    # table by tier and norm
    print("\nconvergent fraction (R = 40) by tier and N(mu) [mean over all mu of that norm and rho of that tier]:")
    byTN = defaultdict(list)
    for r in rows: byTN[(r["tier"], r["N"])].append(r)
    norms = sorted({r["N"] for r in rows})
    print("%6s %8s | " % ("tier", "crit") + " ".join("%7d" % n for n in norms))
    for t in (1, 2, 3):
        print("%6d %8d | " % (t, 2 ** (t if t < 3 else 4)) + " ".join(
            ("%6.1f%%" % (100 * sum(r["conv"] for r in byTN[(t, n)]) / len(byTN[(t, n)]))) if byTN[(t, n)] else "      -" for n in norms))
    print("cycles found (sum over rules) by tier and N(mu):")
    for t in (1, 2, 3):
        print("%6d %8s | " % (t, "") + " ".join(("%7d" % sum(r["ncyc"] for r in byTN[(t, n)])) if byTN[(t, n)] else "      -" for n in norms))
    print("\nmeasured lam-divisions per expansion vs predicted (exactly t for t < 3; 3 + 1 at tier 3), and drift per expansion log N(mu) - budget")
    print("  [long random orbits, 2000 paired blocks; for SUBCRITICAL rules the orbit falls into a cycle and the budget then measures that cycle, so")
    print("   only the supercritical rows (tier 3, N >= 17) test the tail prediction]:")
    print("%6s %6s | %10s %10s | %10s %10s" % ("tier", "N(mu)", "divs/exp", "pred", "drift/exp", "pred"))
    for t in (1, 2, 3):
        for n in norms:
            rs = byTN[(t, n)]
            if not rs: continue
            spe = sum(r["divs_per_exp"] for r in rs) / len(rs); dr = sum(r["drift_per_exp"] for r in rs) / len(rs)
            pd = t if t < 3 else 4
            print("%6d %6d | %10.3f %10d | %+10.3f %+10.3f" % (t, n, spe, pd, dr, math.log(n) - pd * LOG2))
    # geometric-tail check at tier 3 on the supercritical rules: distribution of v_lam(w) - 3 after an expansion
    print()
    print("geometric-tail check (tier 3, N(mu) >= 17, random inputs): P(extra divisions >= k) vs 2^-k")
    tail = Counter(); ntail = 0
    for r in rows:
        if r["tier"] != 3 or r["N"] < 17: continue
        rho = next(u for u in UNITS if UNIT_NAME[u] == r["rho"]); step = make_direction_rule(r["mu"], rho); rnd = random.Random(7)
        for _ in range(400):
            z = (rnd.randint(-10 ** 7, 10 ** 7), rnd.randint(-10 ** 7, 10 ** 7))
            if lam_divides(z): z = add(z, ONE)
            w = step(z); v = v_lam(w); assert v >= 3, (r, z, w); tail[v - 3] += 1; ntail += 1
    print("  " + "  ".join("k=%d: %.4f (pred %.4f)" % (k, sum(c for j, c in tail.items() if j >= k) / ntail, 2.0 ** -k) for k in range(1, 6)) + "   n = %d" % ntail)
    J.setdefault("a", {})["tail_check"] = {k: sum(c for j, c in tail.items() if j >= k) / ntail for k in range(1, 6)}

    # tier 3 detail
    print("\nTIER 3 (rho = -direction(mu)) rule by rule:")
    print("%9s %4s %4s %6s %5s %5s %9s | dominant cycle (len, e, basin) | cycles through units (len, e)")
    for r in rows:
        if r["tier"] != 3: continue
        dom = r["cycles"][0] if r["cycles"] else None
        uc = [(c["len"], c["e"]) for c in r["cycles"] if c["has_unit"]]
        print("%9s %4s %4d %5.1f%% %5d %5d %9.3f | %s | %s" % (fmt(r["mu"]), r["rho"], r["N"], 100 * r["conv"], r["ncyc"], r["ncls"],
              r["divs_per_exp"], ("(%d, %d, %.3f)" % (dom["len"], dom["e"], dom["basin"])) if dom else "-", uc))
    print("\nTIER 2 (rho = direction(mu)) rule by rule (exactly 2 divisions per expansion, crit 4 < 5: nothing predicted to converge):")
    for r in rows:
        if r["tier"] != 2: continue
        dom = r["cycles"][0] if r["cycles"] else None
        uc = [(c["len"], c["e"]) for c in r["cycles"] if c["has_unit"]]
        print("%9s %4s %4d %5.1f%% %5d %5d %9.3f | %s | %s" % (fmt(r["mu"]), r["rho"], r["N"], 100 * r["conv"], r["ncyc"], r["ncls"],
              r["divs_per_exp"], ("(%d, %d, %.3f)" % (dom["len"], dom["e"], dom["basin"])) if dom else "-", uc))
    t1 = [r for r in rows if r["tier"] == 1]
    print("\nTIER 1: %d rules, mean convergent fraction %.4f, total cycles %d (predicted: none, crit 2 < 5)"
          % (len(t1), sum(r["conv"] for r in t1) / len(t1), sum(r["ncyc"] for r in t1)))

    # cycles shared across rules
    print("\nCYCLES SHARED ACROSS RULES (exact point sets):")
    share = defaultdict(list)
    for r in rows:
        for c in r["cycles"]: share[tuple(map(tuple, c["cyc"]))].append((fmt(r["mu"]), r["rho"]))
    multi = sorted(((len(v), k, v) for k, v in share.items() if len(v) > 1), key=lambda x: -x[0])
    for cnt, cyc, who in multi[:12]:
        print("  in %2d rules: len %3d  %s   rules: %s" % (cnt, len(cyc), cyc_str(cyc, 10), ", ".join("(%s,%s)" % w for w in who[:8]) + (" ..." if len(who) > 8 else "")))
    if not multi: print("  none: no cycle is shared by two different (mu, rho) rules")
    for t in (2, 3):
        sets = [set(tuple(map(tuple, c["cyc"])) for c in r["cycles"]) for r in rows if r["tier"] == t]
        inter = set.intersection(*sets) if sets else set()
        print("  intersection of cycle sets over all tier-%d rules: %d cycles" % (t, len(inter)))
    # cycles through units, grouped by mu + rho
    print("\nUNIT CYCLES (orbit of the units) in tier 3, grouped by s = mu + rho (the expansion on a unit u is s u):")
    byS = defaultdict(list)
    for r in rows:
        if r["tier"] != 3: continue
        rho = next(u for u in UNITS if UNIT_NAME[u] == r["rho"]); s = add(r["mu"], rho)
        byS[s].append(r)
    for s, rs in sorted(byS.items(), key=lambda kv: (norm(kv[0]), kv[0])):
        ucs = Counter()
        for r in rs:
            for c in r["cycles"]:
                if c["has_unit"]: ucs[(c["len"], c["e"], tuple(sorted(UNIT_NAME[tuple(z)] for z in c["cyc"] if tuple(z) in UNITS)))] += 1
        print("  s = %-6s N(s) = %3d v_lam = %d  rules: %s  unit cycles (len, e, units):%s" % (
            fmt(s), norm(s), v_lam(s), ", ".join("(%s,%s)" % (fmt(r["mu"]), r["rho"]) for r in rs), " ".join("%s x%d" % (k, v) for k, v in ucs.items())))

    # spot checks at R = 80 for tier 3 and the tier-2 N = 5 rules
    print("\nSPOT CHECKS R = 80 (tier 3 and tier 2 N = 5):")
    spots = []
    for r in rows:
        if r["tier"] == 3 or (r["tier"] == 2 and r["N"] == 5):
            rho = next(u for u in UNITS if UNIT_NAME[u] == r["rho"])
            cyc, div, und, _ = sweep3(make_direction_rule(r["mu"], rho), not_lam, R=80)
            spots.append(dict(mu=r["mu"], rho=r["rho"], N=r["N"], tier=r["tier"], conv80=1 - div - und, undecided80=und, ncyc80=len(cyc),
                              ncls80=len({c["cls"] for c in cyc}), conv40=r["conv"], ncyc40=r["ncyc"]))
            print("  %9s %4s N=%2d tier %d: R=40 conv %5.1f%% %3d cyc | R=80 conv %5.1f%% undecided %4.1f%% %3d cyc %3d classes" % (
                fmt(r["mu"]), r["rho"], r["N"], r["tier"], 100 * r["conv"], r["ncyc"], 100 * (1 - div - und), 100 * und, len(cyc), len({c["cls"] for c in cyc})))
    J["a"].update(rules=[{k: (list(v) if isinstance(v, tuple) else v) for k, v in r.items()} for r in rows], spot80=[{k: (list(v) if isinstance(v, tuple) else v) for k, v in s.items()} for s in spots],
                  tier_rule_check=ok, tier_counts=dict(tiers_seen),
                  shared_cycles=[dict(count=cnt, len=len(cyc), cyc=[list(z) for z in cyc], rules=who) for cnt, cyc, who in multi])
    return rows, spots


# ----------------------------------------------------------------------------------------------------------------
# (b) critical-norm law on Gaussian ideal moduli
# ----------------------------------------------------------------------------------------------------------------
def pick_mu(M, factor=3.0):
    target = factor * M.pred; B = int(math.sqrt(target)) + 4; best = None
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            mu = (a, b)
            if norm(mu) <= 1 or not M.coprime(mu): continue
            if best is None or abs(norm(mu) - target) < abs(norm(best) - target): best = mu
    return best


def part_b(J):
    print("\n" + "=" * 110); print("(b) CRITICAL-NORM LAW  N(mu)_crit = N(m) prod_{p|m} N(p)^(1/(N(p)-1))  on Gaussian moduli"); print("=" * 110)
    lam = LAM_PRIME
    inert = [Prime("3", (3, 0)), Prime("7", (7, 0)), Prime("11", (11, 0))]
    split_reps = [(2, 1), (3, 2), (4, 1), (5, 2), (6, 1), (5, 4), (7, 2), (6, 5), (8, 3), (8, 5), (9, 4), (10, 1), (10, 3), (8, 7), (11, 4), (10, 7), (11, 6), (13, 2)]
    split = [Prime("p%d" % norm(p), p) for p in split_reps]
    for p in split: assert p.N % 4 == 1 and all(p.N % d for d in range(2, int(p.N ** .5) + 1)), p
    primes = [lam] + inert + split
    P = {p.name: p for p in primes}
    moduli = [Modulus(p.name, [p]) for p in primes]
    moduli += [Modulus("lam^2", [lam, lam]), Modulus("lam^3", [lam, lam, lam])]
    moduli += [Modulus(p.name + "^2", [p, p]) for p in inert + split if p.N <= 61]
    moduli += [Modulus("lam*" + p.name, [lam, p]) for p in inert + split]
    moduli += [Modulus("lam^2*" + p.name, [lam, lam, p]) for p in (inert + split) if p.N <= 61]
    moduli += [Modulus("lam^3*" + p.name, [lam, lam, lam, p]) for p in (inert + split) if p.N <= 29]
    moduli += [Modulus("lam*p5*p13", [lam, P["p5"], P["p13"]]), Modulus("p5*p13*p17", [P["p5"], P["p13"], P["p17"]]),
               Modulus("lam*3*p5", [lam, P["3"], P["p5"]]), Modulus("3*7*p5", [P["3"], P["7"], P["p5"]]),
               Modulus("lam^2*p5*p13", [lam, lam, P["p5"], P["p13"]]), Modulus("lam*p5*p13*p17", [lam, P["p5"], P["p13"], P["p17"]])]
    print("%d moduli from %d primes (lam, inert 3/7/11, %d split)" % (len(moduli), len(primes), len(split)))
    print("%-16s %7s %9s %10s %10s %7s %9s %9s" % ("m", "N(m)", "mu", "measured", "formula", "ratio", "steps/exp", "pred s/e"))
    rows = []; t0 = time.time()
    for M in moduli:
        mu = pick_mu(M); b, spe = paired_budget(make_rule(M, mu), M.coprime, nblocks=6000, seed=0); crit = math.exp(b)
        pred_spe = len(M.primes) + sum(1 / (p.N - 1) for p in {q.N: q for q in M.primes}.values())
        rows.append(dict(m=M.name, N=M.N, mu=list(mu), Nmu=norm(mu), crit=crit, pred=M.pred, ratio=crit / M.pred, spe=spe, pred_spe=pred_spe,
                         nprimes=len(M.primes), ndistinct=len({p.N for p in M.primes})))
        print("%-16s %7d %9s %10.2f %10.2f %7.4f %9.3f %9.3f" % (M.name, M.N, fmt(mu), crit, M.pred, crit / M.pred, spe, pred_spe))
    print("(%.0fs)" % (time.time() - t0))
    ratios = [r["ratio"] for r in rows]; mean = sum(ratios) / len(ratios); sd = (sum((x - mean) ** 2 for x in ratios) / len(ratios)) ** .5
    print("\n%d moduli: ratio measured/formula mean %.4f, sd %.4f, min %.4f, max %.4f   (hex, 96 moduli: 0.9998, 0.012)" % (len(rows), mean, sd, min(ratios), max(ratios)))
    dspe = [r["spe"] - r["pred_spe"] for r in rows]
    print("contraction steps per expansion: mean (measured - predicted) %+.4f, max |diff| %.4f" % (sum(dspe) / len(dspe), max(abs(x) for x in dspe)))
    print("\nper-prime bonus (single-prime moduli): measured exp(budget)/N(p) vs N(p)^(1/(N(p)-1)):")
    bon = []
    for r in rows:
        if r["nprimes"] == 1:
            p = P[r["m"]]; pred = p.N ** (1 / (p.N - 1)); bon.append((p.N, r["crit"] / p.N, pred, r["spe"] - 1, 1 / (p.N - 1), p.name))
            print("  %-5s N=%3d %-5s bonus %.4f pred %.4f (%+.2f%%)  extra divisions/exp %.4f pred %.4f" % (
                p.name, p.N, "ram" if p.name == "lam" else "inert" if p.name in ("3", "7", "11") else "split", r["crit"] / p.N, pred, 100 * (r["crit"] / p.N / pred - 1), r["spe"] - 1, 1 / (p.N - 1)))
    groups = defaultdict(list)
    for r in rows:
        k, s = r["nprimes"], r["ndistinct"]; nm = r["m"]
        g = ("single" if k == 1 else "lam-power" if nm in ("lam^2", "lam^3") else "square" if (k == 2 and s == 1) else
             "lam*p" if nm.startswith("lam*") and k == 2 else "lam^2*p" if nm.startswith("lam^2*") and k == 3 else
             "lam^3*p" if nm.startswith("lam^3*") and k == 4 else "3+ primes")
        groups[g].append(r["ratio"] - 1)
    print("\nresiduals (ratio - 1) by group:")
    for g, v in groups.items():
        m = sum(v) / len(v); print("  %-10s n=%2d mean %+.4f sd %.4f" % (g, len(v), m, (sum((x - m) ** 2 for x in v) / len(v)) ** .5))
    iner = [r["ratio"] - 1 for r in rows if r["nprimes"] == 1 and r["m"] in ("3", "7", "11")]
    spl = [r["ratio"] - 1 for r in rows if r["nprimes"] == 1 and r["m"].startswith("p")]
    print("  inert primes mean %+.4f, split primes mean %+.4f, lam %+.4f" % (sum(iner) / len(iner), sum(spl) / len(spl), next(r["ratio"] - 1 for r in rows if r["m"] == "lam")))
    xs = [math.log(r["N"]) for r in rows]; ys = [r["ratio"] - 1 for r in rows]; n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    print("  slope of residual vs log N(m): %+.5f per nat (intercept %+.4f)   (hex: +0.0007)" % (slope, my - slope * mx))
    J["b"] = dict(rows=rows, n=len(rows), ratio_mean=mean, ratio_sd=sd, ratio_min=min(ratios), ratio_max=max(ratios), slope_vs_logN=slope,
                  groups={g: dict(n=len(v), mean=sum(v) / len(v)) for g, v in groups.items()}, bonus=[dict(N=b[0], measured=b[1], pred=b[2], extra_divs=b[3], pred_extra=b[4], name=b[5]) for b in bon])
    return rows, bon


# ----------------------------------------------------------------------------------------------------------------
# (c) Joseph's map
# ----------------------------------------------------------------------------------------------------------------
def joseph(z):
    """Joseph 1998 verbatim: z/2 on [0]; (3z+1)/2 on [1]; (3z+i)/2 on [i]; (3z+1+i)/2 on [1+i]; classes mod 2Z[i]."""
    a, b = z; r = (a & 1, b & 1)
    if r == (0, 0): return (a // 2, b // 2)
    w = (3 * a + r[0], 3 * b + r[1]); assert w[0] % 2 == 0 and w[1] % 2 == 0
    return (w[0] // 2, w[1] // 2)


def two_divides(z): return z[0] % 2 == 0 and z[1] % 2 == 0
def not_two(z): return not two_divides(z)


KUCINSKI = [  # (rep, period, t) from Kucinski 2000, Table 2 (77 distinct cycles of period <= 400)
    ((0, 0), 1, 0), ((0, -1), 1, 1), ((-1, 0), 1, 1), ((-1, -1), 1, 1), ((0, 1), 2, 1), ((1, 0), 2, 1), ((1, 1), 2, 1),
    ((0, -5), 3, 2), ((-2, -3), 3, 2), ((-2, -5), 3, 2), ((-3, -2), 3, 2), ((-3, -5), 3, 2), ((-5, 0), 3, 2), ((-5, -2), 3, 2), ((-5, -3), 3, 2), ((-5, -5), 3, 2),
    ((2, 3), 5, 3), ((3, 2), 5, 3),
    ((4, 15), 8, 5), ((9, 10), 8, 5), ((9, 19), 8, 5), ((10, 9), 8, 5), ((10, 15), 8, 5), ((13, 15), 8, 5), ((15, 4), 8, 5), ((15, 10), 8, 5), ((15, 13), 8, 5), ((19, 9), 8, 5),
    ((0, -17), 11, 7), ((-11, -14), 11, 7), ((-14, -11), 11, 7), ((-17, 0), 11, 7), ((-17, -17), 11, 7),
    ((-24, -73), 19, 12), ((-54, -113), 19, 12), ((-73, -24), 19, 12), ((-73, -79), 19, 12), ((-79, -73), 19, 12), ((-79, -97), 19, 12), ((-81, -115), 19, 12),
    ((-87, -109), 19, 12), ((-87, -133), 19, 12), ((-90, -125), 19, 12), ((-93, -103), 19, 12), ((-93, -113), 19, 12), ((-97, -79), 19, 12), ((-99, -133), 19, 12),
    ((-101, -113), 19, 12), ((-101, -134), 19, 12), ((-103, -93), 19, 12), ((-105, -110), 19, 12), ((-107, -134), 19, 12), ((-109, -87), 19, 12), ((-110, -105), 19, 12),
    ((-113, -54), 19, 12), ((-113, -93), 19, 12), ((-113, -101), 19, 12), ((-115, -81), 19, 12), ((-125, -90), 19, 12), ((-133, -87), 19, 12), ((-133, -99), 19, 12),
    ((-134, -101), 19, 12), ((-134, -107), 19, 12),
    ((42, 59), 46, 29), ((59, 42), 46, 29),
    ((-461, -527), 84, 53), ((-527, -461), 84, 53), ((-903, -1117), 84, 53), ((-907, -934), 84, 53), ((-934, -907), 84, 53), ((-1012, -1033), 84, 53),
    ((-1033, -1012), 84, 53), ((-1117, -903), 84, 53), ((-1134, -1511), 84, 53), ((-1511, -1134), 84, 53),
    ((-187, -234), 103, 65), ((-234, -187), 103, 65)]
assert len(KUCINSKI) == 77 and Counter(k[1] for k in KUCINSKI) == {1: 4, 2: 3, 3: 9, 5: 2, 8: 10, 11: 5, 19: 30, 46: 2, 84: 10, 103: 2}


def part_c(J):
    print("\n" + "=" * 110); print("(c) JOSEPH'S GAUSSIAN 3z+1 (Fib. Quart. 36 (1998) 309-317) and KUCINSKI 2000"); print("=" * 110)
    print("T(z) = z/2 on [0], (3z+1)/2 on [1], (3z+i)/2 on [i], (3z+1+i)/2 on [1+i]   (classes of Z[i]/2Z[i])")
    print("Location in our family: modulus = the ELEMENT 2 (= -i lam^2) with its FOUR residue classes, mu = 3 (N = 9),")
    print("  offset c(z) = the residue of z itself in {1, i, 1+i} (3z + z = 4z = 0 mod 2: Carnielli-type 'parity equilibrium'),")
    print("  contraction by 2 ONLY (class [1+i], where lam | z but 2 does not, is an EXPANSION class).")
    print("  Our make_rule(Modulus('2',[lam,lam]), 3) differs: it contracts by lam whenever lam | z, and its small_rep offsets are")
    print("  -1, -i, -1-i (tie-break) = Joseph's offsets negated, i.e. that rule is conjugate (z -> -z) to the lam-REFINED Joseph map.")
    # verify the small_rep claim
    M2 = Modulus("2", [LAM_PRIME, LAM_PRIME]); st2 = make_rule(M2, (3, 0))
    offs = {}
    for a in range(-6, 7):
        for b in range(-6, 7):
            z = (a, b)
            if z == (0, 0) or lam_divides(z): continue
            offs[(a & 1, b & 1)] = sub(st2(z), mul((3, 0), z))
    print("  offsets of make_rule(2, mu=3) on the coprime classes: %s" % {k: fmt(v) for k, v in offs.items()})
    # predictions
    c_elem = 4 * 4 ** (1 / 3); c_ideal = 8
    print("\nThresholds: Moller d^{d/(d-1)} with d = 4 classes (contraction by the element 2): %.3f; ideal formula for (lam^2) with" % c_elem)
    print("  contraction by lam: N(m) * 2^{1/(2-1)} = %d; for (lam): 4; for (lam^3): 16.  N(mu) = 9 exceeds 6.35 and 8 (predicted divergent" % c_ideal)
    print("  off the invariant lines), but is below 16 (the tier-3 direction rule mu = 3, rho = 1 converges: part (a))." )
    print("  Predicted halvings per expansion for Joseph: 1 + 1/3 = 1.333 (budget %.4f nats); drift per expansion log 9 - budget = %+.4f" % (4 / 3 * math.log(4), math.log(9) - 4 / 3 * math.log(4)))
    # Joseph's expansion step (3z + r)/2 CONTAINS the forced halving, so the paired block only sees the extra halvings:
    bud_x, spe_x = paired_budget(joseph, not_two, nblocks=30000, seed=0)
    bud, spe = bud_x + math.log(4), spe_x + 1
    print("  MEASURED (30000 paired blocks; built-in halving log 4 added to the block): halvings/exp %.4f (extras %.4f vs 1/3), budget %.4f nats = exp %.3f (pred 6.35), drift/exp %+.4f (pred %+.4f)"
          % (spe, spe_x, bud, math.exp(bud), math.log(9) - bud, math.log(9) - 4 / 3 * math.log(4)))
    budL, speL = paired_budget(st2, M2.coprime, nblocks=30000, seed=0)
    print("  lam-refined variant make_rule(lam^2, 3): lam-divisions/exp %.4f (pred 3), budget %.4f = exp %.3f (pred 8), drift/exp %+.4f" % (speL, budL, math.exp(budL), math.log(9) - budL))

    # Kucinski's 77 cycles
    print("\nKucinski's 77 cycles (period <= 400): checking each representative is periodic with the stated period and t = #expansions")
    bad = 0; kuc_sets = {}
    for rep, per, t in KUCINSKI:
        z = rep; orb = [z]
        for _ in range(per): z = joseph(z); orb.append(z)
        ok = (orb[per] == rep) and all(orb[j] != rep for j in range(1, per)) and sum(1 for w in orb[:per] if not_two(w)) == t
        if not ok: bad += 1; print("  MISMATCH:", fmt(rep), per, t, [fmt(w) for w in orb[:6]])
        kuc_sets[frozenset(orb[:per])] = (rep, per, t)
    print("  %d / 77 verified exactly (%d mismatches)" % (77 - bad, bad))
    quad = Counter()
    for s in kuc_sets:
        for z in s:
            a, b = z; quad["Q2/Q4" if (a < 0 < b or b < 0 < a) else "Q1" if (a > 0 and b > 0) else "Q3" if (a < 0 and b < 0) else "axis"] += 1
    print("  points of those cycles by quadrant: %s  (Kucinski Thm 4: none in Q2/Q4)" % dict(quad))

    # fates in R = 60
    t0 = time.time(); cyc, div, und, fate = sweep3(joseph, not_two, R=60, cap=10 ** 15, maxlen=20000)
    print("\nR = 60 window (%d starts, %.0fs): converge %.2f%%, diverge (norm > 1e15) %.2f%%, undecided (> 20000 steps) %.2f%%, %d cycles (%d classes mod units)"
          % (121 * 121 - 1, time.time() - t0, 100 * (1 - div - und), 100 * div, 100 * und, len(cyc), len({c["cls"] for c in cyc})))
    # by slice: real axis, imaginary axis, diagonal, off-line; and by quadrant
    def slice_of(z):
        a, b = z
        if b == 0: return "real axis"
        if a == 0: return "imag axis"
        if a == b: return "diagonal y=x"
        if a == -b: return "anti-diagonal y=-x"
        return "off-line"
    sl = defaultdict(Counter)
    for z, f in fate.items():
        if max(abs(z[0]), abs(z[1])) <= 60: sl[slice_of(z)][f if isinstance(f, str) else "cycle"] += 1
    for k, c in sl.items():
        n = sum(c.values()); print("  %-20s n=%5d converge %6.2f%% diverge %6.2f%% undecided %5.2f%%" % (k, n, 100 * c["cycle"] / n, 100 * c["div"] / n, 100 * c["undecided"] / n))
    qd = defaultdict(Counter)
    for z, f in fate.items():
        a, b = z
        if max(abs(a), abs(b)) <= 60 and a and b: qd["Q1" if (a > 0 and b > 0) else "Q3" if (a < 0 and b < 0) else "Q2/Q4"][f if isinstance(f, str) else "cycle"] += 1
    for k, c in qd.items():
        n = sum(c.values()); print("  %-20s n=%5d converge %6.2f%%" % (k, n, 100 * c["cycle"] / n))
    # compare the found cycles with Kucinski
    found = {frozenset(c["cyc"]): c for c in cyc}
    hit = [kuc_sets[s] for s in found if s in kuc_sets]; new = [found[s] for s in found if s not in kuc_sets]
    print("\n  cycles reached from the window: %d; of these in Kucinski's table: %d; NOT in his table: %d" % (len(found), len(hit), len(new)))
    print("  Kucinski cycles reached, by period: %s" % dict(sorted(Counter(h[1] for h in hit).items())))
    print("  Kucinski cycles NOT reached from R = 60 (basin outside the window), by period: %s" % dict(sorted(Counter(k[1] for s, k in kuc_sets.items() if s not in found).items())))
    for c in new: print("  NEW (not in Kucinski, period <= 400 would contradict him): len %d e %d minN %d %s" % (c["len"], c["e"], c["minN"], cyc_str(c["cyc"])))
    print("  cycles by basin (R = 60):")
    for c in cyc[:12]:
        k = kuc_sets.get(frozenset(c["cyc"])); print("    len %3d e %3d basin %6.2f%% minN %6d %s  %s" % (c["len"], c["e"], 100 * c["basin"], c["minN"], "Kucinski rep %s" % fmt(k[0]) if k else "", cyc_str(c["cyc"], 6)))
    # the lam-refined variant and the direction rule for comparison
    cycL, divL, undL, _ = sweep3(st2, M2.coprime, R=60)
    print("\n  lam-refined variant (make_rule(lam^2, 3), conjugate by z -> -z to 'Joseph with contraction by lam'): converge %.2f%%, %d cycles, undecided %.2f%%"
          % (100 * (1 - divL - undL), len(cycL), 100 * undL))
    for c in cycL[:6]: print("    len %3d e %3d basin %6.2f%% %s" % (c["len"], c["e"], 100 * c["basin"], cyc_str(c["cyc"], 8)))
    stA = make_direction_rule((3, 0), ONE); cycA, divA, undA, _ = sweep3(stA, not_lam, R=60)
    print("  tier-3 direction rule mu = 3, rho = 1 (3z + direction(z), read mod lam^3; on Z: 3n+1 if n = 1 mod 4, 3n-1 if n = 3 mod 4): converge %.2f%%, %d cycles"
          % (100 * (1 - divA - undA), len(cycA)))
    J["c"] = dict(joseph_budget=bud, joseph_halvings_per_exp=spe, joseph_exp_budget=math.exp(bud), pred_element=c_elem, pred_ideal=c_ideal,
                  lam_refined_budget=budL, lam_refined_divs_per_exp=speL, kucinski_verified=77 - bad,
                  R60=dict(converge=1 - div - und, diverge=div, undecided=und, ncycles=len(cyc), nclasses=len({c["cls"] for c in cyc}),
                           slices={k: {f: v / sum(c.values()) for f, v in c.items()} for k, c in sl.items()},
                           quadrants={k: {f: v / sum(c.values()) for f, v in c.items()} for k, c in qd.items()},
                           in_kucinski=len(hit), not_in_kucinski=len(new), reached_periods=dict(Counter(h[1] for h in hit)),
                           cycles=[dict(len=c["len"], e=c["e"], basin=c["basin"], minN=c["minN"], cyc=[list(z) for z in c["cyc"]]) for c in cyc]),
                  lam_refined_R60=dict(converge=1 - divL - undL, ncycles=len(cycL)), direction_rule_mu3_R60=dict(converge=1 - divA - undA, ncycles=len(cycA)))
    return fate


# ----------------------------------------------------------------------------------------------------------------
# (d) the N(mu) = 16 question
# ----------------------------------------------------------------------------------------------------------------
def part_d(J):
    print("\n" + "=" * 110); print("(d) N(mu) = 16: hex family A crit 3^2.5 = %.3f, square family A (tier 3) crit 2^4 = 16" % 3 ** 2.5); print("=" * 110)
    print("Why: the direction is read mod pi^2 = 3 on the hex lattice (2 forced pi-divisions + geometric tail 1/(3-1) = 1/2 -> 3^2.5),")
    print("  and mod lam^3 = 2+2i on the square lattice (3 forced lam-divisions + tail 1/(2-1) = 1 -> 2^4).  Both are 'forced + tail'")
    print("  with the tail 1/(N(p)-1); the numbers 15.59 and 16 are close by accident of 3^2.5 vs 2^4 (log ratio %.3f)." % (4 * LOG2 - 2.5 * math.log(3)))
    print("  But 16 = N(lam^4) is the norm of a POWER OF lam: no multiplier coprime to lam has even norm, so N(mu) = 16 forces mu = 4u in (lam^3).")
    print("  Hex N(mu) = 16 is mu = 4u with 2 inert (coprime to pi): a genuine marginal rule.  Square mu = 4u is degenerate:")
    out = {}
    for mu in [(4, 0), (0, 4), (-4, 0), (0, -4)]:
        for rho in UNITS:
            step = make_direction_rule(mu, rho)
            cyc, div, und, _ = sweep3(step, not_lam, R=20)
            # fraction of expansion outputs coprime to lam (should be 100%: 4z + rho u = rho u mod lam^3)
            nz = sum(1 for a in range(-20, 21) for b in range(-20, 21) if (a, b) != (0, 0) and not_lam((a, b)))
            cop = sum(1 for a in range(-20, 21) for b in range(-20, 21) if (a, b) != (0, 0) and not_lam((a, b)) and not_lam(step((a, b))))
            out["%s,%s" % (fmt(mu), UNIT_NAME[rho])] = dict(conv=1 - div - und, ncyc=len(cyc), expansion_outputs_coprime=cop / nz)
    print("  direction rule mu = 4u, all rho (R = 20): convergent fraction %s, cycles %s, expansion outputs coprime to lam %s"
          % (sorted({round(v["conv"], 3) for v in out.values()}), sorted({v["ncyc"] for v in out.values()}), sorted({round(v["expansion_outputs_coprime"], 3) for v in out.values()})))
    print("  -> tier 0 (pure growth x16 in norm per step), 100%% divergent, no cycles: the N(mu) = 16 direction rule is not marginal, it is trivial.")
    M3 = Modulus("lam^3", [LAM_PRIME] * 3); st = make_rule(M3, (4, 0)); cyc, div, und, _ = sweep3(st, M3.coprime, R=20)
    zs = [(a, b) for a in range(-20, 21) for b in range(-20, 21) if (a, b) != (0, 0) and M3.coprime((a, b))]
    offs = {sub(st(z), mul((4, 0), z)) for z in zs}
    print("  modulus rule make_rule(lam^3, mu = 4): offsets c(z) = %s (4z is already in (lam^3), 4 = -lam^4): z -> 4z -> 3 divisions -> -lam z -> -z," % sorted(offs))
    print("  so every coprime point lies on a 10-cycle {z, -z}: convergent fraction %.3f, cycles %d in R = 20 (= half the %d coprime points).  Degenerate, not marginal."
          % (1 - div - und, len(cyc), len(zs)))
    print("  The nearest coprime norms are 13 (0.81 x 16) and 17 (1.06 x 16).")
    J["d"] = dict(mu4_direction=out, mu4_modulus=dict(conv=1 - div - und, ncyc=len(cyc), offsets=[list(o) for o in offs]))

    # edge-of-chaos probes at N = 13 and 17 (tier 3), plus N = 25 for contrast, and the modulus rule on lam^3 with the same mu
    print("\nEDGE-OF-CHAOS PROBES (tier-3 direction rule, rho = -direction(mu); hex N = 16 showed 44 cycles of length 28, excursions to 5e11,")
    print("  200k-step wanderers at 1e13, mostly eventually divergent).  Deep probe: 300 starts (|a|,|b| <= 1000, seed 2), 100k steps, cap 1e30.")
    rnd = random.Random(2); starts = [(rnd.randint(-1000, 1000), rnd.randint(-1000, 1000)) for _ in range(300)]
    probes = {}
    for mu in [(3, 2), (2, 3), (4, 1), (1, 4), (5, 0), (4, 3)]:
        rho = neg(direction(mu)); step = make_direction_rule(mu, rho)
        cyc40, div40, und40, _ = sweep3(step, not_lam, R=40); cyc80, div80, und80, _ = sweep3(step, not_lam, R=80)
        pr = summarise_probe(deep_probe(step, not_lam, starts))
        lens = Counter(c["len"] for c in cyc80)
        probes["%s,%s" % (fmt(mu), UNIT_NAME[rho])] = dict(N=norm(mu), ratio=norm(mu) / 16, R40=dict(conv=1 - div40 - und40, ncyc=len(cyc40), undecided=und40),
                                                         R80=dict(conv=1 - div80 - und80, ncyc=len(cyc80), undecided=und80, lens=dict(lens), maxlen=max(lens) if lens else 0), probe=pr)
        print("  mu = %-5s rho = %-2s N = %2d (%.3f x 16): R40 conv %5.1f%% %3d cyc | R80 conv %5.1f%% undec %4.1f%% %3d cyc (lengths %s) | deep: cycle %4.1f%% diverge %4.1f%% undecided %4.1f%%, max log10 N %.1f, median/max steps to cycle %s/%s"
              % (fmt(mu), UNIT_NAME[rho], norm(mu), norm(mu) / 16, 100 * (1 - div40 - und40), len(cyc40), 100 * (1 - div80 - und80), 100 * und80, len(cyc80),
                 sorted(lens.items())[:6], 100 * pr["cycle"], 100 * pr["diverge"], 100 * pr["undecided"], pr["max_log10_norm"], pr["median_steps_to_cycle"], pr["max_steps_to_cycle"]))
    # the modulus rule on lam^3 (Voronoi offsets, same critical 16) for N = 13, 17
    print("  modulus rule make_rule(lam^3, mu) (same crit 16, offsets from the Voronoi cell instead of units):")
    for mu in [(3, 2), (4, 1), (5, 0)]:
        step = make_rule(M3, mu); cyc80, div80, und80, _ = sweep3(step, M3.coprime, R=80); pr = summarise_probe(deep_probe(step, M3.coprime, starts))
        probes["lam3-modulus %s" % fmt(mu)] = dict(N=norm(mu), R80=dict(conv=1 - div80 - und80, ncyc=len(cyc80), undecided=und80), probe=pr)
        print("    mu = %-5s N = %2d: R80 conv %5.1f%% undec %4.1f%% %3d cyc | deep: cycle %4.1f%% diverge %4.1f%% undecided %4.1f%%, max log10 N %.1f"
              % (fmt(mu), norm(mu), 100 * (1 - div80 - und80), 100 * und80, len(cyc80), 100 * pr["cycle"], 100 * pr["diverge"], 100 * pr["undecided"], pr["max_log10_norm"]))
    J["d"]["probes"] = probes
    return probes


# ----------------------------------------------------------------------------------------------------------------
# figure
# ----------------------------------------------------------------------------------------------------------------
def figure(rowsA, rowsB, bon, fateJ, probes):
    fig, ax = plt.subplots(2, 2, figsize=(15, 11))
    # (a) convergent fraction vs N(mu) by tier
    for t, col in ((1, "C0"), (2, "C1"), (3, "C3")):
        xs = [r["N"] for r in rowsA if r["tier"] == t]; ys = [100 * r["conv"] for r in rowsA if r["tier"] == t]
        pd = t if t < 3 else 4
        ax[0, 0].plot(xs, ys, "o", color=col, alpha=.6, label="tier %d, crit 2^%d = %d" % (t, pd, 2 ** pd))
        ax[0, 0].axvline(2 ** pd, color=col, ls="--", lw=.8)
    ax[0, 0].axvline(3 ** 2.5, color="k", ls=":", lw=.8, label="hex family A crit 15.59")
    ax[0, 0].set_xlabel("N(mu)"); ax[0, 0].set_ylabel("convergent fraction (%) in |a|,|b| <= 40"); ax[0, 0].set_title("(a) family A on Z[i]: fates by tier"); ax[0, 0].legend(fontsize=8)
    # (b) measured vs formula and residuals
    ax[0, 1].loglog([r["pred"] for r in rowsB], [r["crit"] for r in rowsB], "o", ms=4)
    lo = min(r["pred"] for r in rowsB) * .8; hi = max(r["pred"] for r in rowsB) * 1.2; ax[0, 1].loglog([lo, hi], [lo, hi], "k--", lw=.7)
    ratios = [r["ratio"] for r in rowsB]; mean = sum(ratios) / len(ratios); sd = (sum((x - mean) ** 2 for x in ratios) / len(ratios)) ** .5
    ax[0, 1].set_xlabel("formula N(m) prod N(p)^(1/(N(p)-1))"); ax[0, 1].set_ylabel("measured critical N(mu)")
    ax[0, 1].set_title("(b) %d Gaussian moduli: ratio mean %.4f, sd %.4f" % (len(rowsB), mean, sd))
    ins = ax[0, 1].inset_axes([0.55, 0.08, 0.42, 0.35])
    xx = list(range(2, 200)); ins.plot(xx, [x ** (1 / (x - 1)) for x in xx], "k-", lw=1); ins.plot([b[0] for b in bon], [b[1] for b in bon], "o", color="C3", ms=3)
    ins.set_xscale("log"); ins.set_title("per-prime bonus", fontsize=8); ins.tick_params(labelsize=7)
    # (c) Joseph fate map
    R = 60; import numpy as np
    img = np.zeros((2 * R + 1, 2 * R + 1, 3))
    cyc_ids = {}
    for (a, b), f in fateJ.items():
        if max(abs(a), abs(b)) > R: continue
        if f == "div": col = (1, 1, 1)
        elif f == "undecided": col = (.5, .5, .5)
        else:
            k = cyc_ids.setdefault(f, len(cyc_ids)); col = plt.cm.tab20(k % 20)[:3]
        img[b + R, a + R] = col
    ax[1, 0].imshow(img, origin="lower", extent=(-R - .5, R + .5, -R - .5, R + .5), interpolation="nearest")
    ax[1, 0].set_title("(c) Joseph's map, |a|,|b| <= 60: white = diverge, colour = cycle basin"); ax[1, 0].set_xlabel("Re"); ax[1, 0].set_ylabel("Im")
    # (d) probes
    names = list(probes.keys()); xs = range(len(names))
    ax[1, 1].bar(xs, [100 * probes[n]["probe"]["cycle"] for n in names], color="C2", label="cycle")
    ax[1, 1].bar(xs, [100 * probes[n]["probe"]["diverge"] for n in names], bottom=[100 * probes[n]["probe"]["cycle"] for n in names], color="C3", label="diverge (> 1e30)")
    ax[1, 1].bar(xs, [100 * probes[n]["probe"]["undecided"] for n in names], bottom=[100 * (probes[n]["probe"]["cycle"] + probes[n]["probe"]["diverge"]) for n in names], color="C7", label="undecided (100k steps)")
    ax[1, 1].set_xticks(list(xs)); ax[1, 1].set_xticklabels(["%s\nN=%d" % (n.replace("lam3-modulus ", "mod lam^3\n"), probes[n]["N"]) for n in names], fontsize=7)
    ax[1, 1].set_ylabel("% of 300 deep-probe starts"); ax[1, 1].set_title("(d) edge of chaos near crit 16 (tier 3 / mod lam^3)"); ax[1, 1].legend(fontsize=8)
    plt.tight_layout(); f = os.path.join(HERE, "rules_critical.png"); plt.savefig(f, dpi=120); print("\nwrote", f)


if __name__ == "__main__":
    # usage: rules_critical.py [a|b|c|d|fig]   (no argument = all parts in sequence)
    import pickle
    parts = sys.argv[1:] or ["a", "b", "c", "d", "fig"]
    for part in parts:
        if part == "fig":
            sys.stdout = Tee(os.path.join(HERE, "rules_critical_fig.log"))
            P = {k: pickle.load(open(os.path.join(HERE, "rules_critical_%s.pkl" % k), "rb")) for k in "abcd"}
            figure(P["a"]["rowsA"], P["b"]["rowsB"], P["b"]["bon"], P["c"]["fateJ"], P["d"]["probes"])
            J = {}
            for k in "abcd": J.update(P[k]["J"])
            with open(os.path.join(HERE, "rules_critical.json"), "w", encoding="utf8") as f: json.dump(J, f, indent=1, default=str)
            with open(os.path.join(HERE, "rules_critical.log"), "w", encoding="utf8") as f:
                for k in ("a", "b", "c", "d", "fig"): f.write(open(os.path.join(HERE, "rules_critical_%s.log" % k), encoding="utf8").read() + "\n")
            print("wrote rules_critical.json and merged rules_critical.log"); continue
        sys.stdout = Tee(os.path.join(HERE, "rules_critical_%s.log" % part)); T0 = time.time(); J = {}; out = {}
        if part == "a": rowsA, spots = part_a(J); out = dict(rowsA=rowsA, spots=spots)
        if part == "b": rowsB, bon = part_b(J); out = dict(rowsB=rowsB, bon=bon)
        if part == "c": fateJ = part_c(J); out = dict(fateJ=fateJ)
        if part == "d": probes = part_d(J); out = dict(probes=probes)
        out["J"] = J; pickle.dump(out, open(os.path.join(HERE, "rules_critical_%s.pkl" % part), "wb"))
        print("part %s: %.0fs" % (part, time.time() - T0))
