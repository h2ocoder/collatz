"""Steiner on the hex lattice, part 2: why Steiner's leg (iii) has no analogue, and the
honest size of the Baker ball.  Companion to steiner_hex.py (same rules, same cycles).

Background.  Steiner 1977 (1-cycles) and Simons-de Weger 2005 (m-cycles) bound Collatz
cycles by combining
   (i)   Baker: |k log 2 - L log 3| >= exp(-C (log L)^2)              (two logarithms),
   (ii)  the cycle identity: |k log 2 - L log 3| <= C' L / n_min       (kick bound),
   (iii) STRUCTURE: a run of L consecutive odd steps forces n = -1 (mod 2^{L+1}), hence
         n_min >= 2^{L+1} - 1, so (ii) is EXPONENTIALLY small in L and (i)+(ii) bound L.
On Z[w] with a split prime p (residue field F_q, q = N(p) >= 7) the analogue of an odd
step is an 'extra-free block' (expansion followed by exactly one division):
   F(z) = (mu z + c(z)) / p,   run length  l(z) = #{j >= 1 : F(z), ..., F^j(z) coprime to p}.
Lemma (proved in the docstring of extra_free_classes below, checked here by brute force):
the set {z : l(z) >= L} is a union of exactly (q-1)^{L+1} residue classes mod p^{L+1},
i.e. a fraction ((q-1)/q)^L of the coprime classes -- NOT a single class as in Z (q = 2,
where n = -1 mod 2^{L+1} is one of the 2^L odd classes).  So nothing forces a
long extra-free run to start at a large norm, leg (iii) fails, and the Baker route can
only deliver a per-e ball, never a bound on e.  Z[w] has no prime of norm 2 (2 is inert,
N(2) = 4; pi = 1 - w has N = 3), so no Eisenstein rule can have leg (iii).

What the script does
  A. Dedupe the 161 non-resonant cycles of steiner_hex.py by unit class (the rule commutes
     with the six units, so cycles come in orbits of size 1, 2, 3, 6) and restate the
     ratio distribution Lambda / kick bound, the convergent fraction, and the README's
     '56/72' at the class level.
  B. Extra-free runs: for each (p, mu) tabulate m(L) = min N(z) over z with l(z) >= L in a
     window |a|, |b| <= W, the empirical density of {l >= L} against ((q-1)/q)^{L+1}, and
     the Collatz baseline (m(L) = 2^{L+1} - 1, density 2^{-(L+1)}).  Also count the
     residue classes mod p^{L+1} exactly for p7, L <= 4.
  C. Baker ball vs trivial ball per e: trivial |x_0| <= |S| <= (|p|/sqrt3) sum_j |mu|^{e-1-j} |p|^{K_{j-1}}
     (uses only p^k - mu^e != 0), Baker-LMN95 ball sqrt(minN) <= 2e|p|/(sqrt3|mu|) exp(-logLambda_bound),
     and the exact per-e envelope B(e) = 2e|p| / (sqrt3 |mu| log N(p) ||e x||).  Report the
     crossover e where Baker first beats trivial, and the Steiner-shape bound E(c) on e that
     WOULD follow from a hypothetical lower bound sqrt(minN) >= exp(c e).
  D. Baker-Wustholz 1993 (any nonzero form in logs of algebraic numbers, so it covers
     i pi theta): C(n,d) = 18 (n+1)! n^{n+1} (32 d)^{n+2} log(2 n d); evaluate for the real
     form (d = 1) and the angle form at resonance (d = 2) as the safe, fully unconditional
     constant, next to LMN95.
Figures: steiner_hex_runs.png (m(L) and density vs L, hex rules vs Collatz).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/steiner_hex_runs.py
"""
import sys, os, math, cmath, json
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from explore import mul, add, norm, fmt, to_complex, UNITS, canonical
from modulus_scan2 import Prime, Modulus, make_rule, small_rep
from modulus_scan import sub, conj
from cycles import sweep_cycles, P, unit_class
import mpmath as mp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

mp.mp.dps = 50
OUT = os.path.dirname(os.path.abspath(__file__))
SQ3 = math.sqrt(3)
PR = dict(P); PR["p43"] = Prime("p43", (7, 1)); PR["p61"] = Prime("p61", (9, 4)); PR["p67"] = Prime("p67", (9, 2))

def epow(z, n):
    r = (1, 0)
    for _ in range(n): r = mul(r, z)
    return r

def unit_canon(mu): return min(mul(u, mu) for u in UNITS)

def mu_classes(M, n):
    B = int(math.sqrt(n)) + 2; out = set()
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            if norm((a, b)) == n and M.coprime((a, b)): out.add(unit_canon((a, b)))
    return sorted(out)

def convergents_mp(x, nmax=60, qmax=10 ** 15):
    out = []; r = mp.mpf(x); h0, h1, q0, q1 = 0, 1, 1, 0
    for _ in range(nmax):
        a = int(mp.floor(r)); h0, h1 = h1, a * h1 + h0; q0, q1 = q1, a * q1 + q0
        out.append((h1, q1))
        if q1 > qmax or r == a: break
        r = 1 / (r - a)
    return out

def is_convergent(h, q, conv):
    g = math.gcd(h, q); return (h // g, q // g) in set(conv)

# ---------------- extra-free runs ----------------
def coprime_step(M, mu):
    """F(z) = (mu z + c(z))/p on z coprime to p (one expansion + the forced division)."""
    p = M.primes[0]; step = make_rule(M, mu)
    def F(z):
        w = step(z); assert p.divides(w); return p.div(w)
    return F

def run_length(M, mu, z, Lcap=400):
    F = coprime_step(M, mu); p = M.primes[0]; l = 0
    if not M.coprime(z): return -1
    while l < Lcap:
        z = F(z)
        if p.divides(z): return l
        l += 1
    return l

def extra_free_classes(M, mu, L):
    """Exact count of residue classes mod p^{L+1} with l(z) >= L, by brute force over a
    complete residue system of Z[w]/p^{L+1} (the points a + b w with 0 <= a, b < N where N = N(p)^{L+1}
    cover every class N times; we instead reduce each window point to its smallest representative
    mod p^{L+1} with small_rep and collect the distinct ones).
    Proof of the count (q-1)^{L+1}: z -> mu z + c(z) maps the q lifts (mod p^{j+1}) of a fixed coprime
    class r (mod p) bijectively onto the classes = 0 (mod p) of Z[w]/p^{j+1}, and division by p then
    gives a bijection onto Z[w]/p^j.  So among the q lifts of r exactly q-1 have F(z) coprime, and by
    induction {l >= L} is (q-1)^{L+1} classes mod p^{L+1}.  For q = 2 (Collatz) that is one class."""
    p = M.primes[0]; m = epow(p.p, L + 1); Nm = norm(m)
    reps = set(); W = int(math.sqrt(Nm)) + 3   # a window of side 2W+1 >= 2 sqrt(Nm) covers every class
    for a in range(-W, W + 1):
        for b in range(-W, W + 1):
            z = (a, b)
            if run_length(M, mu, z, Lcap=L) >= L: reps.add(small_rep(z, m, Nm))
    return len(reps), Nm

def collatz_run(n, Lcap=400):
    """Odd n; number of j >= 1 with T(n), ..., T^j(n) all odd, T(n) = (3n+1)/2."""
    l = 0
    while l < Lcap:
        n = (3 * n + 1) // 2
        if n % 2 == 0: return l
        l += 1
    return l

# ---------------- main ----------------
PAIRS = [("p7", [9, 13, 16]), ("p13", [16, 19, 21]), ("p19", [25, 28, 39]), ("p31", [37, 39, 43, 49, 52])]
R = 40

if __name__ == "__main__":
    # ---------- A. dedupe by unit class ----------
    print("=== A. Non-resonant cycles deduped by unit class (R = %d, same pairs as steiner_hex.py) ===" % R)
    rows = []
    for pname, norms in PAIRS:
        p = PR[pname]; M = Modulus(pname, [p])
        for n in norms:
            x = mp.log(n) / mp.log(p.N); conv = convergents_mp(x)
            for mu in mu_classes(M, n):
                cyc, dv = sweep_cycles(M, mu, R=R)
                classes = {}
                for c in cyc: classes.setdefault(c["cls"], []).append(c)
                for cls, cs in classes.items():
                    c = cs[0]; e, k = c["e"], sum(c["k"].values()); minN = c["minN"]
                    Lam = abs(e * math.log(n) - k * math.log(p.N))
                    delta = math.sqrt(p.N) / (SQ3 * math.sqrt(n) * math.sqrt(minN))
                    rows.append(dict(p=pname, Np=p.N, Nmu=n, mu=fmt(mu), e=e, k=k, minN=minN, Lam=Lam, bound1=2 * e * delta,
                                     orbit=len(cs), isconv=is_convergent(k, e, conv) if e else False, x=float(x), len=c["len"]))
    ncls = len(rows); ncyc = sum(r["orbit"] for r in rows)
    print("  %d cycles -> %d unit classes; orbit sizes: %s" % (ncyc, ncls, sorted(__import__("collections").Counter(r["orbit"] for r in rows).items())))
    # orbit size x stabiliser size must be 6 (otherwise the window missed unit copies)
    bad = 0
    for pname, norms in PAIRS:
        p = PR[pname]; M = Modulus(pname, [p])
        for n in norms:
            for mu in mu_classes(M, n):
                cyc, _ = sweep_cycles(M, mu, R=R); classes = {}
                for c in cyc: classes.setdefault(c["cls"], []).append(c)
                for cls, cs in classes.items():
                    S = set(cs[0]["cyc"]); stab = sum(1 for u in UNITS if {mul(u, z) for z in S} == S)
                    if stab * len(cs) != 6: bad += 1
    print("  orbit size x stabiliser size == 6 fails for %d classes (0 means every unit copy was found; sizes 1/2 are cycles with 6-/3-fold rotational symmetry)" % bad)
    viol = [r for r in rows if r["Lam"] > r["bound1"] + 1e-12]
    print("  first-order bound 2 e delta violated: %d / %d classes" % (len(viol), ncls))
    ratios = sorted(r["Lam"] / r["bound1"] for r in rows if r["bound1"] > 0)
    qs = [ratios[int(f * (len(ratios) - 1))] for f in (0, .1, .25, .5, .75, .9, 1)]
    print("  ratio Lambda / first-order bound (classes): min %.3f  p10 %.3f  q1 %.3f  median %.3f  q3 %.3f  p90 %.3f  max %.3f" % tuple(qs))
    nt = [r for r in rows if r["e"] >= 4 and r["k"] != r["e"]]
    print("  nontrivial classes (e >= 4, k != e): %d; k/e an exact convergent: %d  (cycle-level: %d / %d)"
          % (len(nt), sum(r["isconv"] for r in nt), sum(r["orbit"] for r in nt if r["isconv"]), sum(r["orbit"] for r in nt)))
    bal = [r for r in rows if r["e"] == r["k"]]; triv = [r for r in rows if r["e"] < 4 and r["k"] != r["e"]]
    print("  balanced e = k classes: %d (all with e <= %d);  e < 4 unbalanced: %d" % (len(bal), max(r["e"] for r in bal), len(triv)))
    print("  distinct (p, N(mu), e, k) among nontrivial classes: %d" % len({(r["p"], r["Nmu"], r["e"], r["k"]) for r in nt}))
    for r in sorted(nt, key=lambda r: (r["p"], r["Nmu"], -r["minN"])):
        print("     %-4s N(mu)=%3d mu=%-7s e=%4d k=%4d minN=%6d  Lam=%.4f  ratio=%.3f  conv=%s  orbit x%d" % (r["p"], r["Nmu"], r["mu"], r["e"], r["k"], r["minN"], r["Lam"], r["Lam"] / r["bound1"], "Y" if r["isconv"] else "-", r["orbit"]))
    # README 56/72 at class level (cycles2.py section C parameters)
    from cycles import mus_by_norm
    tot = hits = ctot = chits = 0
    for name in ("p7", "p13", "p19", "p31"):
        M = Modulus(name, [PR[name]]); p = PR[name]
        cands = mus_by_norm(M, int(1.7 * M.pred) + 1)
        for n, mu in sorted(cands.items()):
            if n == p.N: continue
            cyc, _ = sweep_cycles(M, mu, R=40); x = mp.log(n) / mp.log(p.N); conv = convergents_mp(x)
            seen = set()
            for c in cyc:
                e, k = c["e"], sum(c["k"].values())
                if e >= 4 and k != e:
                    ok = is_convergent(k, e, conv); tot += 1; hits += ok
                    if c["cls"] not in seen: seen.add(c["cls"]); ctot += 1; chits += ok
    print("  README '56/72' (cycles2.py §C parameters): cycle level %d / %d;  unit-class level %d / %d" % (hits, tot, chits, ctot))

    # ---------- B. extra-free runs ----------
    print("\n=== B. Extra-free runs: does a long run force a large norm?  (Collatz: n = -1 mod 2^{L+1}, so n >= 2^{L+1} - 1) ===")
    W = 150
    RUNS = [("p7", 9), ("p7", 13), ("p13", 16), ("p19", 25), ("p31", 37), ("p7", 7), ("p13", 13), ("p19", 19)]
    run_data = {}
    for pname, n in RUNS:
        p = PR[pname]; M = Modulus(pname, [p]); q = p.N
        mu = p.conj if n == q else mu_classes(M, n)[0]
        assert M.coprime(mu) and norm(mu) == n
        ls = {}
        for a in range(-W, W + 1):
            for b in range(-W, W + 1):
                z = (a, b)
                if z == (0, 0) or not M.coprime(z): continue
                ls[z] = run_length(M, mu, z)
        ncop = len(ls); Lmax = max(ls.values()); LCAP = 400
        mL = {}; dens = {}; mfin = {}
        for L in range(0, Lmax + 1):
            pts = [z for z, l in ls.items() if l >= L]
            if not pts: break
            mL[L] = min(norm(z) for z in pts); dens[L] = len(pts) / ncop
            fin = [norm(z) for z, l in ls.items() if L <= l < LCAP]   # exclude points whose run hit the cap (on/near balanced cycles)
            mfin[L] = min(fin) if fin else None
        run_data[(pname, n)] = (q, mL, dens, mfin)
        tag = "RESONANCE" if n == q else "x=%.4f" % (math.log(n) / math.log(q))
        ninf = sum(1 for l in ls.values() if l >= LCAP)
        print("  %s N(mu)=%d mu=%s (%s): %d coprime points, max run %d, runs hitting the cap %d: %d points (%.3f)" % (pname, n, fmt(mu), tag, ncop, Lmax, LCAP, ninf, ninf / ncop))
        print("     L : " + " ".join("%7d" % L for L in sorted(mL) if L <= 40))
        print("   m(L): " + " ".join("%7d" % mL[L] for L in sorted(mL) if L <= 40))
        print(" m_fin : " + " ".join("%7s" % (mfin[L] if mfin[L] is not None else "-") for L in sorted(mL) if L <= 40))
        print("  dens : " + " ".join("%7.4f" % dens[L] for L in sorted(mL) if L <= 40))
        print(" model : " + " ".join("%7.4f" % ((q - 1) / q) ** L for L in sorted(mL) if L <= 40))
        Lf = max(L for L in mL if mfin[L] is not None)
        print("  density model ((q-1)/q)^L: (q-1)^(L+1) classes mod p^(L+1) among (q-1) q^L coprime classes.  Finite-run minimum at L = %d: m_fin = %d vs (q/(q-1))^L = %.1f vs N(p)^(L+1) = 10^%.0f"
              % (Lf, mfin[Lf], (q / (q - 1)) ** Lf, (Lf + 1) * math.log10(q)))
    # Collatz baseline
    cl = {}
    for nn in range(1, 2 * 10 ** 5, 2): cl[nn] = collatz_run(nn)
    cm = {}; cd = {}
    for L in range(0, max(cl.values()) + 1):
        pts = [nn for nn, l in cl.items() if l >= L]
        if not pts: break
        cm[L] = min(pts); cd[L] = len(pts) / len(cl)
    print("  Collatz T(n) = (3n+1)/2, odd n < 2e5: m(L) = %s;  2^(L+1)-1 = %s;  density ratio to 2^-L (one class mod 2^(L+1) among 2^L odd classes): %s"
          % ([cm[L] for L in sorted(cm)], [2 ** (L + 1) - 1 for L in sorted(cm)], ["%.2f" % (cd[L] * 2 ** L) for L in sorted(cm)]))
    # exact class count for p7
    print("  exact residue-class count of {l >= L} mod p^{L+1}:")
    for pname, n, Ls in (("p7", 9, (0, 1, 2, 3)), ("p7", 7, (0, 1, 2, 3)), ("p13", 16, (0, 1, 2))):
        p = PR[pname]; M = Modulus(pname, [p]); mu = p.conj if n == p.N else mu_classes(M, n)[0]
        for L in Ls:
            cnt, Nm = extra_free_classes(M, mu, L)
            print("     %s N(mu)=%d L=%d: %d classes of %d  (predicted (q-1)^(L+1) = %d)  %s" % (pname, n, L, cnt, Nm, (p.N - 1) ** (L + 1), "OK" if cnt == (p.N - 1) ** (L + 1) else "MISMATCH"))

    # ---------- C. Baker ball vs trivial ball ----------
    print("\n=== C. Per-e balls: trivial (p^k - mu^e != 0) vs Baker (LMN95 Cor.2) vs exact envelope B(e) ===")
    print("  LMN95 Cor.2: log|Lambda| >= -24.34 (max{log b' + 0.14, 21})^2 log N(p) log N(mu), b' = k/log N(mu) + e/log N(p); constant regime while b' < e^20.86 = %.2e" % math.exp(20.86))
    LMN = lambda Np, Nmu, e, k: -24.34 * max(math.log(k / math.log(Nmu) + e / math.log(Np)) + 0.14, 21.0, 0.5) ** 2 * math.log(Np) * math.log(Nmu)
    print("  %-4s %5s %7s | %12s %12s %12s | %10s %8s" % ("p", "N(mu)", "e", "log10 triv", "log10 Baker", "log10 B(e)", "crossover", "E(c)"))
    for pname, n in (("p7", 9), ("p7", 13), ("p13", 16), ("p19", 25), ("p31", 37), ("p31", 49)):
        p = PR[pname]; Np = p.N; xm = mp.log(n) / mp.log(Np); xf = float(xm); lp, lmu = 0.5 * math.log(Np), 0.5 * math.log(n)
        def triv(e):
            k = int(round(e * xf)); kk = max(k, e)   # k >= e always (one forced division per expansion)
            # |S| <= (|p|/sqrt3) sum_j |mu|^{e-1-j} |p|^{K_{j-1}},  K_{j-1} <= k - (e - j): geometric series, ratio r = |p|/|mu|
            lead = (e - 1) * lmu + (kk - e) * lp; lr = lp - lmu   # log of j-th term = lead + j lr
            if abs(lr) < 1e-15: lsum = lead + math.log(e)
            elif lr < 0: lsum = lead + math.log((1 - math.exp(e * lr)) / (1 - math.exp(lr)))
            else: lsum = lead + e * lr + math.log((1 - math.exp(-e * lr)) / (math.exp(lr) - 1))
            return (lp - 0.5 * math.log(3) + lsum) / math.log(10)
        def baker(e):
            k = int(round(e * xf)); return (math.log(2 * e * math.sqrt(Np) / (SQ3 * math.sqrt(n))) - LMN(Np, n, e, k)) / math.log(10)
        def env(e):
            d = float(abs(e * xm - mp.nint(e * xm))); return (math.log(2 * e * math.sqrt(Np) / (SQ3 * math.sqrt(n) * math.log(Np) * d))) / math.log(10) if d > 0 else float("inf")
        cross = None
        for e in range(1, 10 ** 7):
            if baker(e) < triv(e): cross = e; break
        # Steiner-shape: if sqrt(minN) >= exp(c e) were forced, then c e <= log(2e|p|/(sqrt3|mu|)) - logLambda_bound => e <= E(c)
        c_heur = 0.5 * math.log(Np / (Np - 1))   # density-heuristic rate, HYPOTHETICAL
        E = None
        for e in range(1, 10 ** 8):
            if c_heur * e > math.log(2 * e * math.sqrt(Np) / (SQ3 * math.sqrt(n))) - LMN(Np, n, e, int(round(e * xf))): E = e; break
        for e in (10, 100, 1000):
            print("  %-4s %5d %7d | %12.1f %12.0f %12.2f | %10s %8s" % (pname, n, e, triv(e), baker(e), env(e), cross if e == 10 else "", ("%.2e (c=%.3f)" % (E, c_heur)) if e == 10 and E else ""))
        # radius of the ball containing ALL cycles with e <= E (first order): R(E) = max_{e <= E} B(e)
        best = {}; cur = 0.0; curE = None
        for e in range(1, 10 ** 5 + 1):
            b = env(e)
            if b > cur: cur, curE = b, e
            if e in (100, 1000, 10000, 100000): best[e] = (cur, curE)
        print("         all cycles with e <= E have sqrt(minN) <= R(E) = max_{e<=E} B(e):  " + "  ".join("E=%d: 10^%.2f (at e=%d)" % (E_, v[0], v[1]) for E_, v in best.items()))

    # ---------- D. Baker-Wustholz ----------
    print("\n=== D. Baker-Wustholz 1993 (unconditional, any nonzero form in logs of algebraic numbers) ===")
    def BW_C(nlog, d): return 18 * math.factorial(nlog + 1) * nlog ** (nlog + 1) * (32 * d) ** (nlog + 2) * math.log(2 * nlog * d)
    print("  C(2,1) = %.3e, C(2,2) = %.3e;  log|Lambda| >= -C(n,d) h'(a1) h'(a2) log B,  h'(a) = max{h(a), |log a|/d, 1/d}" % (BW_C(2, 1), BW_C(2, 2)))
    for pname, n, e, k in (("p7", 9, 117, 132), ("p13", 16, 248, 268), ("p31", 49, 45, 51)):
        Np = PR[pname].N; lb = -BW_C(2, 1) * math.log(Np) * math.log(n) * math.log(max(e, k))
        print("  real form %s N(mu)=%d (e,k)=(%d,%d): BW log|L| >= %.3e  vs LMN95 %.0f  vs actual %.3f" % (pname, n, e, k, lb, LMN(Np, n, e, k), math.log(abs(e * math.log(n) - k * math.log(Np)))))
    for pname, eq in (("p7", 44), ("p19", 114), ("p43", 150)):
        p = PR[pname]; rho = to_complex(p.conj) / to_complex(p.p); theta = (cmath.phase(rho) / (2 * math.pi)) % 1
        h1 = max(0.5 * math.log(p.N), abs(cmath.phase(rho)) / 2, 0.5); h2 = max(0.0, math.pi / 2, 0.5)   # alpha1 = pbar/p (degree 2), alpha2 = -1
        hh = int(round(6 * eq * theta)); B = max(6 * eq, 2 * hh, 3)
        lb = -BW_C(2, 2) * h1 * h2 * math.log(B)
        print("  angle form %s (e_q=%d): 2 pi i (6 e theta - h) = 6e log(pbar/p) - 2h log(-1);  BW log|L| >= %.3e  ->  ||6 e theta|| >= 10^%.0f  (LMN95 Cor.1 gives ~10^-2e4; observed ||6e theta|| ~ 1e-2..1e-3)"
              % (pname, eq, lb, (lb - math.log(2 * math.pi)) / math.log(10)))
    print("  Note: pbar/p is not a root of unity (p, pbar non-associate), so the angle form is nonzero whenever 6 e theta is not an integer, which holds for every e >= 1.")

    # ---------- E. resonance: does the kick bound alone force e = k? ----------
    print("\n=== E. Resonance N(mu) = N(p): is e = k forced by the kick bound, or merely observed?  (R = 50) ===")
    print("  Unbalanced (k > e) needs Lambda = (k-e) log N(p) >= log N(p) <= -2e log(1 - 1/(sqrt3 |x0|)), i.e. |x0| <= T(e) := 1/(sqrt3 (1 - N(p)^(-1/(2e)))).")
    tot_r = 0; unb = 0; not_excl = 0
    for pname in ("p7", "p13", "p19", "p31", "p37", "p43", "p61", "p67"):
        p = PR[pname]; M = Modulus(pname, [p]); mu = p.conj
        cyc, dv = sweep_cycles(M, mu, R=50); ne = 0
        for c in cyc:
            e, k = c["e"], sum(c["k"].values()); r0 = math.sqrt(c["minN"]); T = 1 / (SQ3 * (1 - p.N ** (-1 / (2 * e))))
            tot_r += 1; unb += (k != e); ne += (r0 <= T)
        not_excl += ne
        print("  %-4s %3d cycles, unbalanced %d, cycles with |x0| <= T(e) (unbalanced NOT excluded by the kick bound): %d" % (pname, len(cyc), sum(1 for c in cyc if c["e"] != sum(c["k"].values())), ne))
    print("  total %d resonance cycles: unbalanced %d; the kick bound fails to exclude an unbalanced cycle of the same (e, |x0|) for %d of them -> e = k is EMPIRICAL (heuristic: radial drift of |z| under the near-rotation is O(1/|z|) per step, so a norm drop by |p| is not recovered), not a consequence of the Steiner inequality." % (tot_r, unb, not_excl))

    # ---------- figure ----------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5))
    for i, ((pname, n), (q, mL, dens, mfin)) in enumerate(run_data.items()):
        Ls = sorted(L for L in mL if L <= 60); lab = "%s N(mu)=%d%s" % (pname, n, " (res.)" if n == q else "")
        Lf = [L for L in Ls if mfin[L] is not None]
        ax1.semilogy(Lf, [mfin[L] for L in Lf], "o-", ms=3, lw=0.8, label=lab, color="C%d" % i)
        ax1.semilogy(Ls, [(q / (q - 1)) ** L for L in Ls], ":", lw=0.7, color="C%d" % i)
        ax2.semilogy(Ls, [dens[L] for L in Ls], "o", ms=3, color="C%d" % i, label=lab)
        ax2.semilogy(Ls, [((q - 1) / q) ** L for L in Ls], "-", lw=0.7, color="C%d" % i)
    Lc = sorted(cm); ax1.semilogy(Lc, [2 ** (L + 1) - 1 for L in Lc], "k--", lw=1.2, label="Collatz: 2^(L+1)-1")
    ax1.semilogy(Lc, [cm[L] for L in Lc], "ks", ms=4, label="Collatz observed")
    ax2.semilogy(Lc, [cd[L] for L in Lc], "ks", ms=4, label="Collatz observed"); ax2.semilogy(Lc, [2.0 ** -L for L in Lc], "k--", lw=1.2, label="2^-L")
    ax1.set_xlabel("run length L of extra-free blocks (odd steps for Collatz)"); ax1.set_ylabel("min norm with finite run >= L   (dotted: (q/(q-1))^L)")
    ax1.set_title("Steiner leg (iii): Collatz forces n >= 2^(L+1)-1; hex rules do not", fontsize=9); ax1.legend(fontsize=6.5, ncol=2)
    ax2.set_xlabel("L"); ax2.set_ylabel("density of {run >= L} among coprime points"); ax2.set_title("density vs ((q-1)/q)^L  (lines; = (q-1)^(L+1) classes mod p^(L+1))", fontsize=9); ax2.legend(fontsize=6.5, ncol=2)
    plt.tight_layout(); fig.savefig(os.path.join(OUT, "steiner_hex_runs.png"), dpi=130); print("\nwrote steiner_hex_runs.png")
    with open(os.path.join(OUT, "steiner_hex_runs.json"), "w") as f:
        json.dump(dict(classes=rows, runs={"%s_%d" % k: dict(q=v[0], mL=v[1], dens=v[2], mfin=v[3]) for k, v in run_data.items()}, collatz=dict(mL=cm, dens=cd)), f)
    print("wrote steiner_hex_runs.json")
