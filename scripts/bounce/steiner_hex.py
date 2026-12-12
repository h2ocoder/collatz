"""Steiner's theorem on the hex lattice: can linear forms in logarithms bound far-out
cycles of the Eisenstein Collatz-type rules?

Setting (scripts/eisenstein_rules, README 'Cycle structure' / 'Resonance'): modulus a
single split prime p of Z[w], multiplier mu coprime to p.  Rule: p | z -> z/p, else
z -> mu z + c(z) with c(z) the smallest-norm representative of -mu z (mod p), so
|c| <= |p|/sqrt3 (hex covering radius) and the next step is a forced division.

Exact closure identity.  Walk a cycle from its minimum-norm point x_0 (always coprime
to p: a p-divisible minimum would be followed by a smaller point).  Blocks j = 0..e-1:
expansion with kick c_j, then d_j >= 1 divisions; K_j = d_0 + ... + d_j, k = K_{e-1}.
Then          x_0 (p^k - mu^e) = S,     S = sum_j mu^(e-1-j) p^(K_{j-1}) c_j
(checked exactly in Z[w] for every cycle).  Taking norms,
   Lambda := | e log N(mu) - k log N(p) | = | sum_j log|1 + c_j/(mu x_j)|^2 | =: |r|
and |c_j/(mu x_j)| <= delta := |p| / (sqrt3 |mu| sqrt(minN)), so
   first-order bound  Lambda <= 2 e delta,        rigorous  Lambda <= -2 e log(1 - delta).
The complex identity also forces the ARGUMENT:  |e arg mu - k arg p  mod 2pi| <~ e delta.

Baker side (off resonance, N(mu) not a power of N(p)):  Lambda is a non-zero linear form
in two logarithms of rational integers; Laurent-Mignotte-Nesterenko 1995, Cor. 2 and
Laurent 2008, Cor. 2 give explicit lower bounds (constants in BAKER below; see README).
Combined with the kick bound this gives, for every e, an effective ball containing all
cycles with e expansions ('hex Steiner inequality') -- the script evaluates it.

What the script does
  1. For the non-resonant (p, N(mu)) pairs of the task (all non-associate mu of each
     norm), enumerate cycles (sweep_cycles, R = 40) and per cycle record e, k, minN,
     Lambda, r, the first-order / rigorous / per-step kick bounds, the argument defect,
     the exact-identity check, whether k/e is a convergent of x = log N(mu)/log N(p),
     and whether the Legendre criterion (sqrt(minN) > 4 e^2 |p| / (sqrt3 |mu| log N(p)))
     applies -- when it does, k/e MUST be a convergent.
  2. Reproduce the README count '56/72' (cycles2.py section C, same parameters).
  3. Evaluate the LMN / Laurent constants for each pair and the resulting (astronomical)
     per-e bound; also the unconditional envelope B(e) = 2 e |p| / (sqrt3 |mu| log N(p) ||e x||).
  4. Resonance N(mu) = N(p): confirm e = k for every cycle; quotient periods e_q;
     check ||e_q theta6|| <= sqrt3 e_q / (2 |x_0|) and the Legendre criterion for theta6;
     evaluate the LMN Cor. 1 bound for |6 e theta - h| (alpha_1 = mu/p, alpha_2 = -1).
Figures: steiner_hex_lambda_vs_bound.png, steiner_hex_envelope.png.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/steiner_hex.py
"""
import sys, os, math, cmath, json
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from explore import mul, add, norm, fmt, to_complex, UNITS, canonical
from modulus_scan2 import Prime, Modulus, make_rule, small_rep
from modulus_scan import sub, conj
from cycles import sweep_cycles, mus_by_norm, P
import mpmath as mp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

mp.mp.dps = 60
OUT = os.path.dirname(os.path.abspath(__file__))
SQ3 = math.sqrt(3)
PR = dict(P); PR["p43"] = Prime("p43", (7, 1)); PR["p61"] = Prime("p61", (9, 4)); PR["p67"] = Prime("p67", (9, 2))

# Two-logarithm constants.  LMN95 = Laurent-Mignotte-Nesterenko, J. Number Theory 55 (1995) 285-321,
# Corollaire 2 (real case):  log|L| >= -24.34 D^4 (max{log b' + 0.14, 21/D, 1/2})^2 log A1 log A2,
# Corollaire 1 (general):    log|L| >= -30.9  D^4 (max{log b',        21/D, 1/2})^2 log A1 log A2,
# L = b2 log a2 - b1 log a1, b' = b1/(D log A2) + b2/(D log A1), log Ai >= max{h(ai), |log ai|/D, 1/D}.
# L08 = Laurent, Acta Arith. 133 (2008) 325-348, Cor. 2 (real case):
#   log|L| >= -17.9 D^4 (max{log b' + 0.38, 30/D, 1})^2 log A1 log A2.
BAKER = {"LMN95_real": (24.34, 0.14, 21.0, 0.5), "LMN95_general": (30.9, 0.0, 21.0, 0.5), "L08_real": (17.9, 0.38, 30.0, 1.0)}

# ---------------- Eisenstein helpers ----------------
def epow(z, n):
    r = (1, 0)
    for _ in range(n): r = mul(r, z)
    return r

def unit_canon(mu):
    return min(mul(u, mu) for u in UNITS)

def mu_classes(M, n):
    """All multipliers of norm n coprime to M, one per class modulo the six units."""
    B = int(math.sqrt(n)) + 2; out = set()
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            if norm((a, b)) == n and M.coprime((a, b)): out.add(unit_canon((a, b)))
    return sorted(out)

def convergents_mp(x, nmax=40, qmax=10 ** 12):
    """Convergents h/q of the real x (mpmath), as a list of (h, q)."""
    out = []; r = mp.mpf(x); h0, h1, q0, q1 = 0, 1, 1, 0
    for _ in range(nmax):
        a = int(mp.floor(r)); h0, h1 = h1, a * h1 + h0; q0, q1 = q1, a * q1 + q0
        out.append((h1, q1))
        if q1 > qmax or r == a: break
        r = 1 / (r - a)
    return out

def is_convergent(h, q, conv):
    g = math.gcd(h, q); h, q = h // g, q // g
    return (h, q) in set(conv)

def cf_denominators(x, n=10):
    """Exactly cycles2.py's version (floats), for the README reproduction."""
    out = []; r = x
    h0, h1, k0, k1 = 0, 1, 1, 0
    for _ in range(n):
        a = math.floor(r); h0, h1 = h1, a * h1 + h0; k0, k1 = k1, a * k1 + k0
        out.append((h1, k1))
        if abs(r - a) < 1e-12: break
        r = 1 / (r - a)
    return out

# ---------------- per-cycle analysis ----------------
def analyse_cycle(M, mu, cyc):
    """Walk a cycle (tuple from sweep_cycles, canonical: starts at the min-norm point)."""
    p = M.primes[0]; step = make_rule(M, mu); L = len(cyc)
    x0 = cyc[0]; assert M.coprime(x0), "minimum-norm point divisible by p?!"
    blocks = []  # (x_j, c_j, d_j)
    i = 0
    while i < L:
        z = cyc[i]; assert M.coprime(z)
        w = cyc[(i + 1) % L]; c = sub(w, mul(mu, z)); assert step(z) == w
        d = 0; i += 1
        while i < L and not M.coprime(cyc[i % L]): d += 1; i += 1
        if i == L and not M.coprime(cyc[0]): pass
        # count the divisions that bring us back to the next coprime point
        blocks.append([z, c, d])
    # the number of divisions after the last block runs up to the cycle start (coprime), so d was counted correctly
    e = len(blocks); k = sum(b[2] for b in blocks)
    assert e == sum(1 for z in cyc if M.coprime(z)) and k == L - e
    # exact identity x0 (p^k - mu^e) = S
    S = (0, 0); K = 0
    for j, (z, c, d) in enumerate(blocks):
        S = add(S, mul(mul(epow(mu, e - 1 - j), epow(p.p, K)), c)); K += d
    lhs = mul(x0, sub(epow(p.p, k), epow(mu, e)))
    exact_ok = (lhs == S)
    # norms / logs
    Nmu, Np = norm(mu), p.N; minN = min(norm(z) for z in cyc)
    Lam = abs(e * math.log(Nmu) - k * math.log(Np))
    r = sum(math.log(abs(1 + to_complex(c) / (to_complex(mu) * to_complex(z))) ** 2) for z, c, d in blocks)
    delta = math.sqrt(Np) / (SQ3 * math.sqrt(Nmu) * math.sqrt(minN))
    deltas = [abs(to_complex(c)) / (abs(to_complex(mu)) * abs(to_complex(z))) for z, c, d in blocks]
    bound1 = 2 * e * delta
    bound_rig = -2 * e * math.log(1 - delta) if delta < 1 else float("inf")
    bound_step = 2 * sum(deltas)
    bound_step_rig = -2 * sum(math.log(1 - d) for d in deltas) if max(deltas) < 1 else float("inf")
    maxkick = max(deltas)
    # Steiner leg (iii) test: longest cyclic run of extra-free blocks (d_j = 1) and the norm where it starts.
    # In Collatz a run of k odd steps forces n = -1 (mod 2^k), n >= 2^k - 1; here the analogue would be N(start) >~ N(p)^L.
    ds = [b[2] for b in blocks]; Lmax = 0; Nstart = None
    if all(d == 1 for d in ds):
        Lmax, Nstart = e, minN
    else:
        for s in range(e):
            if ds[s] == 1 and ds[(s - 1) % e] != 1:
                run = 0   # (an earlier version reused L here and clobbered the reported cycle length)
                while run < e and ds[(s + run) % e] == 1: run += 1
                if run > Lmax: Lmax, Nstart = run, norm(blocks[s][0])
    n_runs = sum(1 for j in range(e) if ds[j] != 1)   # number of 'descents' (blocks with >= 1 extra division)
    # complex form: e log mu - k log p mod 2 pi i
    argdef = (e * cmath.phase(to_complex(mu)) - k * cmath.phase(to_complex(p.p)) + math.pi) % (2 * math.pi) - math.pi
    LamC = math.hypot(Lam / 2, argdef)   # |e log mu - k log p - 2 pi i h|
    # convergent / Legendre
    x = mp.log(Nmu) / mp.log(Np); conv = convergents_mp(x)
    isconv = is_convergent(k, e, conv) if e > 0 else False
    legendre = math.sqrt(minN) > 4 * e * e * math.sqrt(Np) / (SQ3 * math.sqrt(Nmu) * math.log(Np))
    return dict(e=e, k=k, len=L, minN=minN, maxN=max(norm(z) for z in cyc), Lam=Lam, r=r, bound1=bound1, bound_rig=bound_rig,
                bound_step=bound_step, bound_step_rig=bound_step_rig, maxkick=maxkick, Lmax=Lmax, Nstart=Nstart, n_desc=n_runs, delta=delta, argdef=argdef, LamC=LamC, exact_ok=exact_ok,
                isconv=isconv, legendre=legendre, x=float(x), x0=x0)

def baker_lower_bound(Np, Nmu, e, k, which="LMN95_real"):
    """log|Lambda| >= -C D^4 (max{log b' + s, t/D, u})^2 log A1 log A2, with a1 = N(p), a2 = N(mu), b1 = k, b2 = e, D = 1."""
    C, s, t, u = BAKER[which]; D = 1
    logA1 = max(math.log(Np), 1 / D); logA2 = max(math.log(Nmu), 1 / D)
    bp = k / (D * logA2) + e / (D * logA1)
    return -C * D ** 4 * max(math.log(bp) + s, t / D, u) ** 2 * logA1 * logA2

# ---------------- main ----------------
PAIRS = [("p7", [9, 13, 16]), ("p13", [16, 19, 21]), ("p19", [25, 28, 39]), ("p31", [37, 39, 43, 49, 52])]
R = 40

if __name__ == "__main__":
    rows = []
    print("=== 1. Non-resonant pairs: per-cycle Lambda vs kick bound  (R = %d) ===" % R)
    for pname, norms in PAIRS:
        p = PR[pname]; M = Modulus(pname, [p])
        for n in norms:
            x = math.log(n) / math.log(p.N)
            dep = abs(x - round(x)) < 1e-12 or any(abs(x * q - round(x * q)) < 1e-12 for q in range(1, 6))
            for mu in mu_classes(M, n):
                cyc, dv = sweep_cycles(M, mu, R=R)
                for c in cyc:
                    a = analyse_cycle(M, mu, c["cyc"]); a.update(p=pname, Np=p.N, Nmu=n, mu=fmt(mu), basin=c["basin"], dep=dep)
                    rows.append(a)
                tag = "  (log N(mu)/log N(p) RATIONAL -> Baker n/a)" if dep else ""
                print("  %-4s N(mu)=%3d mu=%-7s  x=%.4f  %3d cycles, div %5.1f%%%s" % (pname, n, fmt(mu), x, len(cyc), 100 * dv, tag))
                for a in sorted((a for a in rows if a["p"] == pname and a["Nmu"] == n and a["mu"] == fmt(mu)), key=lambda a: -a["minN"])[:6]:
                    print("      len %4d e %4d k %4d minN %8d  Lam %.4f  r %+.4f  1st %.4f  rig %.4f  step %.4f  ratio %.2f  arg %+.3f  conv %s  Leg %s  exact %s"
                          % (a["len"], a["e"], a["k"], a["minN"], a["Lam"], a["r"], a["bound1"], a["bound_rig"], a["bound_step"],
                             a["Lam"] / a["bound1"] if a["bound1"] else float("nan"), a["argdef"], "Y" if a["isconv"] else "-", "Y" if a["legendre"] else "-", a["exact_ok"]))
    n_all = len(rows)
    print("\n--- summary over %d cycles, %d (p, mu) rules ---" % (n_all, len({(a["p"], a["mu"]) for a in rows})))
    print("  exact identity x0 (p^k - mu^e) = S holds: %d / %d" % (sum(a["exact_ok"] for a in rows), n_all))
    print("  |Lambda - |r|| < 1e-9: %d / %d" % (sum(abs(a["Lam"] - abs(a["r"])) < 1e-9 for a in rows), n_all))
    v1 = [a for a in rows if a["Lam"] > a["bound1"] + 1e-12]; vr = [a for a in rows if a["Lam"] > a["bound_rig"] + 1e-12]; vs = [a for a in rows if a["Lam"] > a["bound_step"] + 1e-12]
    vsr = [a for a in rows if a["Lam"] > a["bound_step_rig"] + 1e-12]
    print("  first-order bound 2 e delta violated: %d   rigorous -2e log(1-delta) violated: %d   per-step 2 sum delta_j violated: %d   per-step rigorous -2 sum log(1-delta_j) violated: %d" % (len(v1), len(vr), len(vs), len(vsr)))
    for a in vs[:5]: print("     per-step first-order exceeded: %s N(mu)=%d e=%d k=%d minN=%d Lam=%.4f 2sum=%.4f rig=%.4f maxkick=%.3f" % (a["p"], a["Nmu"], a["e"], a["k"], a["minN"], a["Lam"], a["bound_step"], a["bound_step_rig"], a["maxkick"]))
    # Steiner leg (iii): is the norm at the start of the longest extra-free run exponentially large in the run length?
    print("  Steiner leg (iii) test -- longest extra-free run L_max vs norm at its start (Collatz analogue would force N(start) >= N(p)^L_max):")
    print("  %-4s %5s %5s %5s %6s %6s %10s %14s %8s" % ("p", "N(mu)", "e", "k", "#desc", "L_max", "N(start)", "N(p)^L_max", "minN"))
    for a in sorted(rows, key=lambda a: -a["Lmax"])[:12]:
        print("  %-4s %5d %5d %5d %6d %6d %10d %14.3g %8d" % (a["p"], a["Nmu"], a["e"], a["k"], a["n_desc"], a["Lmax"], a["Nstart"], a["Np"] ** a["Lmax"], a["minN"]))
    small = [a for a in rows if a["Lmax"] >= 5 and a["Nstart"] < a["Np"] ** (a["Lmax"] / 4)]
    print("  cycles with L_max >= 5 whose run-start norm is below N(p)^(L_max/4): %d of %d with L_max >= 5" % (len(small), sum(1 for a in rows if a["Lmax"] >= 5)))
    for a in v1: print("     VIOLATION %s N(mu)=%d mu=%s e=%d k=%d minN=%d Lam=%.4f bound1=%.4f rig=%.4f delta=%.3f maxkick=%.3f" % (a["p"], a["Nmu"], a["mu"], a["e"], a["k"], a["minN"], a["Lam"], a["bound1"], a["bound_rig"], a["delta"], a["maxkick"]))
    ratios = sorted(a["Lam"] / a["bound1"] for a in rows if a["bound1"] > 0)
    qs = [ratios[int(f * (len(ratios) - 1))] for f in (0, .1, .25, .5, .75, .9, 1)]
    print("  ratio Lambda / first-order bound: min %.3f  p10 %.3f  q1 %.3f  median %.3f  q3 %.3f  p90 %.3f  max %.3f" % tuple(qs))
    ratios_s = sorted(a["Lam"] / a["bound_step"] for a in rows if a["bound_step"] > 0)
    print("  ratio Lambda / per-step bound:    min %.3f  median %.3f  max %.3f" % (ratios_s[0], ratios_s[len(ratios_s) // 2], ratios_s[-1]))
    big = [a for a in rows if a["minN"] >= 100]
    if big:
        rb = sorted(a["Lam"] / a["bound1"] for a in big)
        print("  cycles with minN >= 100: %d, ratio min %.3f median %.3f max %.3f" % (len(big), rb[0], rb[len(rb) // 2], rb[-1]))
    # argument condition
    print("  argument defect |e arg mu - k arg p mod 2pi| <= e delta (first order): violated %d / %d;  max |argdef|/(e delta) = %.3f"
          % (sum(abs(a["argdef"]) > a["e"] * a["delta"] + 1e-12 for a in rows), n_all, max(abs(a["argdef"]) / (a["e"] * a["delta"]) for a in rows)))
    for a in sorted(rows, key=lambda a: -a["minN"])[:8]:
        print("     far-out: %s N(mu)=%d e=%d k=%d minN=%d  Lam/2=%.4f  argdef=%+.4f  |LamC|=%.4f  e*delta=%.4f" % (a["p"], a["Nmu"], a["e"], a["k"], a["minN"], a["Lam"] / 2, a["argdef"], a["LamC"], a["e"] * a["delta"]))
    # balanced e = k off resonance: ball independent of e
    bal = [a for a in rows if a["e"] == a["k"]]
    print("  balanced cycles (e = k) off resonance: %d; predicted sqrt(minN) <= 2|p|/(sqrt3 |mu| |log(N(mu)/N(p))|):" % len(bal))
    for a in sorted(bal, key=lambda a: -a["minN"])[:6]:
        ball = 2 * math.sqrt(a["Np"]) / (SQ3 * math.sqrt(a["Nmu"]) * abs(math.log(a["Nmu"] / a["Np"])))
        print("     %s N(mu)=%d e=k=%d sqrt(minN)=%.2f  ball radius %.2f  ok %s" % (a["p"], a["Nmu"], a["e"], math.sqrt(a["minN"]), ball, math.sqrt(a["minN"]) <= ball + 1e-9))
    print("  all balanced cycles inside the ball: %s" % all(math.sqrt(a["minN"]) <= 2 * math.sqrt(a["Np"]) / (SQ3 * math.sqrt(a["Nmu"]) * abs(math.log(a["Nmu"] / a["Np"]))) + 1e-9 for a in bal))
    # convergents / Legendre
    nt = [a for a in rows if a["e"] >= 4 and a["k"] != a["e"]]
    print("  nontrivial cycles (e >= 4, k != e): %d; k/e an exact convergent of log N(mu)/log N(p): %d" % (len(nt), sum(a["isconv"] for a in nt)))
    leg = [a for a in rows if a["legendre"]]
    print("  Legendre criterion sqrt(minN) > 4 e^2 |p|/(sqrt3 |mu| log N(p)) holds for %d cycles; of these k/e convergent: %d  (must be all)" % (len(leg), sum(a["isconv"] for a in leg)))
    for a in leg: print("     Legendre: %s N(mu)=%d e=%d k=%d minN=%d x=%.4f k/e=%.4f" % (a["p"], a["Nmu"], a["e"], a["k"], a["minN"], a["x"], a["k"] / a["e"]))
    # weaker: Lam < log N(p)/(2e)  <=> |x - k/e| < 1/(2 e^2)  (Legendre applied to the actual Lambda, not the bound)
    leg2 = [a for a in rows if a["e"] >= 1 and a["Lam"] < math.log(a["Np"]) / (2 * a["e"])]
    print("  actual |x - k/e| < 1/(2e^2) for %d cycles; all convergent: %s" % (len(leg2), all(a["isconv"] for a in leg2)))

    # ---------------- 2. README 56/72 reproduction (cycles2.py section C, same parameters) ----------------
    print("\n=== 2. README '56/72' reproduction (cycles2.py section C: p7,p13,p19,p31; mus_by_norm up to 1.7x threshold; R=40; e>=4, k!=e) ===")
    tot = hits = 0; qlist = []
    for name in ("p7", "p13", "p19", "p31"):
        M = Modulus(name, [PR[name]]); p = PR[name]
        cands = mus_by_norm(M, int(1.7 * M.pred) + 1)
        for n, mu in sorted(cands.items()):
            if n == p.N: continue
            cyc, _ = sweep_cycles(M, mu, R=40); x = math.log(n) / math.log(p.N)
            conv = {(h, kk) for h, kk in cf_denominators(x, 12)}
            for c in cyc:
                e, k = c["e"], sum(c["k"].values())
                if e >= 4 and k != e:
                    tot += 1; isconv = any(k * kk == e * h for h, kk in conv); hits += isconv
                    qlist.append(e * e * abs(k / e - x))
    qlist.sort()
    print("  reproduced: %d / %d nontrivial cycles have k/e an exact convergent; median Dirichlet quality e^2|k/e - x| = %.2f" % (hits, tot, qlist[len(qlist) // 2] if qlist else float("nan")))

    # ---------------- 3. Baker constants and the hex Steiner inequality ----------------
    print("\n=== 3. Two-logarithm lower bounds and the per-e ball ===")
    print("  Lambda = e log N(mu) - k log N(p): a1 = N(p), a2 = N(mu), b1 = k, b2 = e, D = 1, log A_i = log N(.).")
    print("  %-4s %5s %6s %6s | %14s %14s %14s | %s" % ("p", "N(mu)", "e", "k", "LMN95 log|L|>=", "L08 log|L|>=", "actual log L", "sqrt(minN) <= 2e|p|/(sqrt3|mu|) * exp(-logLbound)"))
    seen = set()
    for a in sorted(rows, key=lambda a: (a["Np"], a["Nmu"], -a["minN"])):
        key = (a["p"], a["Nmu"])
        if key in seen or a["dep"] or a["Lam"] == 0: continue
        seen.add(key)
        lb1 = baker_lower_bound(a["Np"], a["Nmu"], a["e"], a["k"], "LMN95_real"); lb2 = baker_lower_bound(a["Np"], a["Nmu"], a["e"], a["k"], "L08_real")
        pref = 2 * a["e"] * math.sqrt(a["Np"]) / (SQ3 * math.sqrt(a["Nmu"]))
        print("  %-4s %5d %6d %6d | %14.0f %14.0f %14.3f | log10 bound = %.0f  (observed sqrt(minN) = %.1f)"
              % (a["p"], a["Nmu"], a["e"], a["k"], lb1, lb2, math.log(a["Lam"]), (math.log(pref) - max(lb1, lb2)) / math.log(10), math.sqrt(a["minN"])))
    # when does log b' + 0.14 exceed 21?  b' = k/log N(mu) + e/log N(p) ~ e (1/log N(p) + x/log N(mu)) = 2e/log N(p)
    print("  LMN95 is in its constant regime (max = 21) while b' < e^20.86 = %.2e, i.e. e <~ %.1e for p7; beyond that log|L| >= -24.34 (log b'+0.14)^2 log N(p) log N(mu)." % (math.exp(20.86), math.exp(20.86) * math.log(7) / 2))

    # unconditional envelope B(e) = 2 e |p| / (sqrt3 |mu| log N(p) ||e x||) for the pairs with the most cycles
    print("\n  Unconditional envelope: every cycle with e expansions has sqrt(minN) <= B(e) := 2 e |p| / (sqrt3 |mu| log N(p) ||e x||)  (first order).")
    env_pairs = [("p7", 9), ("p7", 16), ("p13", 16), ("p31", 37)]
    fig2, axes2 = plt.subplots(1, len(env_pairs), figsize=(5 * len(env_pairs), 4.6))
    for ax, (pname, n) in zip(axes2, env_pairs):
        Np = PR[pname].N; x = mp.log(n) / mp.log(Np); es = list(range(1, 2001))
        B = [2 * e * math.sqrt(Np) / (SQ3 * math.sqrt(n) * math.log(Np) * float(abs(e * x - mp.nint(e * x)))) for e in es]
        ax.loglog(es, B, color="0.6", lw=0.8, label="B(e) envelope")
        sub_ = [a for a in rows if a["p"] == pname and a["Nmu"] == n and a["e"] > 0]
        viol = [a for a in sub_ if math.sqrt(a["minN"]) > 2 * a["e"] * math.sqrt(Np) / (SQ3 * math.sqrt(n) * math.log(Np) * float(abs(a["e"] * x - mp.nint(a["e"] * x)))) + 1e-9]
        ax.loglog([a["e"] for a in sub_], [math.sqrt(a["minN"]) for a in sub_], "o", ms=4, color="C3", label="cycles (e, sqrt minN)")
        conv = convergents_mp(x, 12)
        for h, q in conv:
            if 1 <= q <= 2000: ax.axvline(q, color="C0", lw=0.5, ls=":")
        ax.set_title("%s, N(mu)=%d, x=%.4f (dotted: convergent q)" % (pname, n, float(x)), fontsize=9); ax.set_xlabel("e (expansions)"); ax.set_ylabel("sqrt(minN)")
        ax.legend(fontsize=7, loc="upper left")
        print("    %s N(mu)=%d: %d cycles, envelope violations %d; envelope minima at e = %s" % (pname, n, len(sub_), len(viol), [q for h, q in conv if q <= 2000][:8]))
    fig2.suptitle("Hex Steiner envelope: cycles must sit below B(e) = 2e|p| / (sqrt3 |mu| log N(p) ||e log N(mu)/log N(p)||)", fontsize=10)
    plt.tight_layout(); fig2.savefig(os.path.join(OUT, "steiner_hex_envelope.png"), dpi=130); print("  wrote steiner_hex_envelope.png")

    # ---------------- 4. Resonance ----------------
    print("\n=== 4. Resonance N(mu) = N(p): e = k for all cycles?  Angle Diophantine bound.  (R = 50) ===")
    res_rows = []
    for pname in ("p7", "p13", "p19", "p31", "p37", "p43", "p61", "p67"):
        p = PR[pname]; M = Modulus(pname, [p]); mu = p.conj if M.coprime(p.conj) else None
        assert mu is not None and norm(mu) == p.N
        cyc, dv = sweep_cycles(M, mu, R=50)
        rho = to_complex(mu) / to_complex(p.p); theta = (cmath.phase(rho) / (2 * math.pi)) % 1; theta6 = (6 * theta) % 1
        step = make_rule(M, mu)
        all_balanced = all(c["e"] == sum(c["k"].values()) for c in cyc)
        conv6 = convergents_mp(mp.mpf(theta6), 30)
        nleg = nlegconv = nviol = 0
        for c in cyc:
            a = analyse_cycle(M, mu, c["cyc"]); x0 = c["cyc"][0]; r0 = math.sqrt(norm(x0))
            # quotient period: blocks until z = h x0 for a unit h
            z = x0; eq = 0; h = None
            while True:
                z = step(z); eq += 1
                while not M.coprime(z): z = step(z)
                for u in UNITS:
                    if mul(u, x0) == z: h = u
                if h is not None or eq > 5000: break
            d6 = float(abs(eq * mp.mpf(theta6) - mp.nint(eq * mp.mpf(theta6))))
            kb = SQ3 * eq / (2 * r0)
            if d6 > kb + 1e-12: nviol += 1
            if r0 > SQ3 * eq * eq:  # Legendre hypothesis via the kick bound
                nleg += 1; hh = int(mp.nint(eq * mp.mpf(theta6))); nlegconv += is_convergent(hh, eq, conv6) if hh > 0 else (eq == 1)
            res_rows.append(dict(p=pname, e=a["e"], k=a["k"], eq=eq, r0=r0, d6=d6, kb=kb, minN=a["minN"]))
        # LMN Cor 1 (general case) for |6 e theta - h|:  L = h log(-1) - 6e log(rho);  a1 = rho (h(rho) = log N(p)/2, |log rho| = |arg rho|), a2 = -1
        logA1 = max(0.5 * math.log(p.N), abs(cmath.phase(rho)), 1.0); logA2 = math.pi
        emax = max(r["eq"] for r in res_rows if r["p"] == pname)
        bp = 6 * emax / logA2 + max(1, int(6 * emax * theta)) / logA1
        lb = -30.9 * max(math.log(bp), 21.0, 0.5) ** 2 * logA1 * logA2
        print("  %-4s mu=%-6s theta=%.4f theta6=%.4f  cycles %3d  all e=k: %s  quotient periods %s"
              % (pname, fmt(mu), theta, theta6, len(cyc), all_balanced, sorted({r["eq"] for r in res_rows if r["p"] == pname})))
        print("        ||e_q theta6|| <= sqrt3 e_q/(2|x0|) violated: %d / %d;  Legendre hypothesis |x0| > sqrt3 e_q^2 holds for %d, of which h/e_q is a convergent of theta6: %d"
              % (nviol, len(cyc), nleg, nlegconv))
        print("        LMN95 Cor.1 for |6 e theta - h| (a1 = mu/p, a2 = -1, D = 1, log A1 = %.3f, log A2 = pi): log|L| >= %.0f at e_q = %d  ->  |6 e theta - h| >= 10^%.0f" % (logA1, lb, emax, (lb - math.log(2 * math.pi)) / math.log(10)))
        # Yamada 2019/2025 (arXiv 1906.00419, Thm 1.2, from Laurent 2008): L1 = b2 log(alpha) - b1 pi i/2, |alpha| = 1 not a root of unity,
        # D = [Q(alpha):Q]/2, a = 9 pi + 2 D h(alpha), b' = |b1|/a + |b2|/(9 pi), H = max{17, D, D(log b' + 2.96) + 0.01}:  log|L1| > -(2.76701 a + 0.12945) H^2.
        # Here alpha = mu/p, h(alpha) = log N(p)/2, D = 1; 2 pi (6 e theta - h) = 6 e arg(alpha) - 2 pi h, so b2 = 6 e, b1 = 4 h.
        aY = 9 * math.pi + math.log(p.N); hY = int(round(6 * emax * theta)); bpY = 4 * hY / aY + 6 * emax / (9 * math.pi)
        HY = max(17.0, 1.0, math.log(bpY) + 2.96 + 0.01); lbY = -(2.76701 * aY + 0.12945) * HY ** 2
        print("        Yamada Thm 1.2 (Laurent 2008): a = %.2f, H = %.1f  ->  log|L1| > %.0f  ->  |6 e theta - h| > 10^%.0f  (e_q = %d; H = 17 regime holds while b' < e^14.03 ~ 1.2e6)" % (aY, HY, lbY, (lbY - math.log(2 * math.pi)) / math.log(10), emax))
    print("  resonance total: %d cycles, e = k for all: %s;  max e: %d" % (len(res_rows), all(r["e"] == r["k"] for r in res_rows), max(r["e"] for r in res_rows)))
    print("  resonance cycles are entirely extra-free (e = k): their minimum norm vs length (Collatz leg (iii) would force minN >= N(p)^e):")
    for r in sorted(res_rows, key=lambda r: -r["e"])[:6]:
        print("     %s e=%d minN=%d |x0|=%.1f  (N(p)^e = 10^%.0f)" % (r["p"], r["e"], r["minN"], r["r0"], r["e"] * math.log10(PR[r["p"]].N)))
    tiny = [r for r in res_rows if r["e"] >= 20 and r["minN"] <= 100]
    print("     cycles with e >= 20 and minN <= 100: %d of %d with e >= 20" % (len(tiny), sum(1 for r in res_rows if r["e"] >= 20)))

    # ---------------- figure 1: Lambda vs bound ----------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.6))
    cols = {"p7": "C0", "p13": "C1", "p19": "C2", "p31": "C3"}
    for pname in cols:
        sub_ = [a for a in rows if a["p"] == pname and a["Lam"] > 0]
        ax1.loglog([a["bound1"] for a in sub_], [a["Lam"] for a in sub_], "o", ms=4, alpha=0.7, color=cols[pname], label="%s (%d cycles)" % (pname, len(sub_)))
    zero = [a for a in rows if a["Lam"] == 0]
    lo = min(a["Lam"] for a in rows if a["Lam"] > 0) * 0.5; hi = max(a["bound1"] for a in rows) * 2
    ax1.loglog([lo, hi], [lo, hi], "k--", lw=0.8, label="Lambda = bound")
    ax1.set_xlabel("first-order kick bound  2 e |p| / (sqrt3 |mu| sqrt(minN))"); ax1.set_ylabel("Lambda = |e log N(mu) - k log N(p)|")
    ax1.set_title("Non-resonant cycles: Lambda vs kick bound (%d cycles; %d with Lambda = 0 not shown)" % (len(rows), len(zero)), fontsize=9); ax1.legend(fontsize=8)
    for pname, col in zip(("p7", "p13", "p19", "p31", "p37", "p43", "p61", "p67"), ("C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7")):
        sub_ = [r for r in res_rows if r["p"] == pname and r["d6"] > 0]
        ax2.loglog([r["kb"] for r in sub_], [r["d6"] for r in sub_], "o", ms=3.5, alpha=0.7, color=col, label="%s (%d)" % (pname, len([r for r in res_rows if r["p"] == pname])))
    lo2 = min(r["d6"] for r in res_rows if r["d6"] > 0) * 0.5; hi2 = max(r["kb"] for r in res_rows) * 2
    ax2.loglog([lo2, hi2], [lo2, hi2], "k--", lw=0.8)
    ax2.set_xlabel("kick bound  sqrt3 e_q / (2 |x0|)"); ax2.set_ylabel("||e_q theta6||  (distance of e_q theta6 to Z)")
    ax2.set_title("Resonance cycles (e = k, Lambda = 0): angle defect vs kick bound", fontsize=9); ax2.legend(fontsize=7, ncol=2)
    plt.tight_layout(); fig.savefig(os.path.join(OUT, "steiner_hex_lambda_vs_bound.png"), dpi=130); print("wrote steiner_hex_lambda_vs_bound.png")

    with open(os.path.join(OUT, "steiner_hex_cycles.json"), "w") as f:
        json.dump([{k: (v if not isinstance(v, tuple) else list(v)) for k, v in a.items()} for a in rows], f)
    print("wrote steiner_hex_cycles.json (%d non-resonant cycles)" % len(rows))
