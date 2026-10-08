"""Verifier for the prior-art claim 'prior-art-square' (Joseph 1998 / Kucinski 2000 on Z[i]).

Independent recomputation of the dynamical statements attributed to Kucinski 2000
('Cycles for the 3x+1 map on the Gaussian integers', preprint, monks.scranton.edu/files/pubs/kucinski.pdf):

  * Joseph's map on Z[i]:  T(z) = z/2 on [0], (3z+1)/2 on [1], (3z+i)/2 on [i], (3z+1+i)/2 on [1+i],
    classes of Z[i]/2Z[i].  Coordinate form (used for vectorisation, checked against the class form):
    T(a+bi) = (a/2, b/2) if a, b both even, else ((3a + [a odd])/2, (3b + [b odd])/2).
  * Part A: the 77 representatives of Kucinski's Table 2 are cyclic with the listed period and t_v,
    the cycles are pairwise distinct as point sets, and the period histogram is Table 1.
  * Part B: sweep every starting point in the window |a|, |b| <= R (default 1600 > 1511, the largest
    coordinate of any Table-2 representative, which is the <-least point of its cycle, so every Table-2
    cycle meets the window).  Every cycle met by any orbit from the window is collected and compared
    with the Table-2 set; extra cycles (any period) and undecided orbits are reported.
  * Part C: Theorem 3 conjugacies (h(x+yi) = y+xi on W1, W3, W8; h1(z) = iz and h2(z) = z(1+i) on Z) and
    Theorem 4(a) (quadrants 2 and 4 are forward-invariant, so a cycle meeting them would lie in them)
    checked numerically on the window; the sweep then checks that no cycle meets the open 2nd/4th quadrants.
  * Part D: the exact product identity behind Theorem 1, 2^n = 3^l prod_{v_j in {1,1+i}} (3 + 1/x_j),
    on every found cycle with Re z_j != 0 throughout; hence the two-sided inequality of Theorem 1 with
    alpha = minx, beta = maxx.

Outputs: verify_prior-art-square_0.log and verify_prior-art-square_0.json next to this script.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_prior-art-square_0.py [R]
"""
from __future__ import annotations
import json, math, sys, time, os
from collections import Counter
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(HERE, "verify_prior-art-square_0.log"), "w", encoding="utf-8")

def log(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n"); LOG.flush()

# ---------- Joseph's map, class form (reference) ----------
def T_class(z):
    a, b = z
    pa, pb = a & 1, b & 1
    if pa == 0 and pb == 0: return (a // 2, b // 2)                     # [0]
    if pa == 1 and pb == 0: return ((3 * a + 1) // 2, (3 * b) // 2)     # [1]:   (3z+1)/2
    if pa == 0 and pb == 1: return ((3 * a) // 2, (3 * b + 1) // 2)     # [i]:   (3z+i)/2
    return ((3 * a + 1) // 2, (3 * b + 1) // 2)                         # [1+i]: (3z+1+i)/2

def T_coord(z):
    a, b = z
    if (a & 1) == 0 and (b & 1) == 0: return (a // 2, b // 2)
    return ((3 * a + (a & 1)) // 2, (3 * b + (b & 1)) // 2)

def parity_symbol(z):
    a, b = z; return (a & 1) + 2 * (b & 1)   # 0, 1 (=[1]), 2 (=[i]), 3 (=[1+i])

def cycle_of(z, maxlen=5000, cap=1 << 60):
    """canonical (min-first) tuple of the cycle z lies on if z is periodic within maxlen steps, else None."""
    orb = [z]; w = T_coord(z)
    while w != z:
        if len(orb) >= maxlen or abs(w[0]) > cap or abs(w[1]) > cap: return None
        orb.append(w); w = T_coord(w)
    k = orb.index(min(orb)); return tuple(orb[k:] + orb[:k])

# ---------- Kucinski Table 2 (transcribed from the pdftotext of the preprint) ----------
TABLE2 = [
    ((0, 0), 1, 0), ((0, -1), 1, 1), ((-1, 0), 1, 1), ((-1, -1), 1, 1),
    ((0, 1), 2, 1), ((1, 0), 2, 1), ((1, 1), 2, 1),
    ((0, -5), 3, 2), ((-2, -3), 3, 2), ((-2, -5), 3, 2), ((-3, -2), 3, 2), ((-3, -5), 3, 2), ((-5, 0), 3, 2),
    ((-5, -2), 3, 2), ((-5, -3), 3, 2), ((-5, -5), 3, 2),
    ((2, 3), 5, 3), ((3, 2), 5, 3),
    ((4, 15), 8, 5), ((9, 10), 8, 5), ((9, 19), 8, 5), ((10, 9), 8, 5), ((10, 15), 8, 5), ((13, 15), 8, 5),
    ((15, 4), 8, 5), ((15, 10), 8, 5), ((15, 13), 8, 5), ((19, 9), 8, 5),
    ((0, -17), 11, 7), ((-11, -14), 11, 7), ((-14, -11), 11, 7), ((-17, 0), 11, 7), ((-17, -17), 11, 7),
    ((-24, -73), 19, 12), ((-54, -113), 19, 12), ((-73, -24), 19, 12), ((-73, -79), 19, 12), ((-79, -73), 19, 12),
    ((-79, -97), 19, 12), ((-81, -115), 19, 12), ((-87, -109), 19, 12), ((-87, -133), 19, 12), ((-90, -125), 19, 12),
    ((-93, -103), 19, 12), ((-93, -113), 19, 12), ((-97, -79), 19, 12), ((-99, -133), 19, 12), ((-101, -113), 19, 12),
    ((-101, -134), 19, 12), ((-103, -93), 19, 12), ((-105, -110), 19, 12), ((-107, -134), 19, 12),
    ((-109, -87), 19, 12), ((-110, -105), 19, 12), ((-113, -54), 19, 12), ((-113, -93), 19, 12), ((-113, -101), 19, 12),
    ((-115, -81), 19, 12), ((-125, -90), 19, 12), ((-133, -87), 19, 12), ((-133, -99), 19, 12), ((-134, -101), 19, 12),
    ((-134, -107), 19, 12),
    ((42, 59), 46, 29), ((59, 42), 46, 29),
    ((-461, -527), 84, 53), ((-527, -461), 84, 53), ((-903, -1117), 84, 53), ((-907, -934), 84, 53), ((-934, -907), 84, 53),
    ((-1012, -1033), 84, 53), ((-1033, -1012), 84, 53), ((-1117, -903), 84, 53), ((-1134, -1511), 84, 53), ((-1511, -1134), 84, 53),
    ((-187, -234), 103, 65), ((-234, -187), 103, 65),
]
TABLE1 = {1: 4, 2: 3, 3: 9, 5: 2, 8: 10, 11: 5, 19: 30, 46: 2, 84: 10, 103: 2}

def main():
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 1600
    out = {"R": R}
    t0 = time.time()

    # ---- sanity: class form == coordinate form on a window
    bad = [(a, b) for a in range(-60, 61) for b in range(-60, 61) if T_class((a, b)) != T_coord((a, b))]
    log("[map] class form == coordinate form on |a|,|b|<=60:", "OK" if not bad else bad[:5])
    out["map_forms_agree"] = not bad

    # ---- Part A: Table 2 representatives
    log("[A] Kucinski Table 2: %d representatives" % len(TABLE2))
    table_cycles = {}; mism = []
    for rep, per, tv in TABLE2:
        cyc = cycle_of(rep)
        if cyc is None: mism.append((rep, per, tv, "not periodic within 5000 steps")); continue
        n = len(cyc); t = sum(1 for z in cyc if parity_symbol(z) != 0)
        if n != per or t != tv: mism.append((rep, per, tv, "found period %d t=%d" % (n, t)))
        # representative should be the <-least point (|a| then |b|) of its own cycle (W1 u W4 u Z) -- check only the ordering claim loosely
        table_cycles[cyc] = (rep, per, tv)
    log("[A] mismatches:", mism if mism else "none")
    log("[A] distinct cycles as point sets: %d (expected 77)" % len(table_cycles))
    hist = Counter(len(c) for c in table_cycles)
    log("[A] period histogram:", dict(sorted(hist.items())), "== Table 1:", dict(hist) == TABLE1)
    out["A"] = {"n_reps": len(TABLE2), "mismatches": [str(m) for m in mism], "n_distinct": len(table_cycles),
                "histogram": {str(k): v for k, v in sorted(hist.items())}, "matches_table1": dict(hist) == TABLE1}

    # ---- Part B: sweep the window with numpy, compacting diverged points
    log("[B] sweeping |a|,|b| <= %d  (%d points)" % (R, (2 * R + 1) ** 2))
    g = np.arange(-R, R + 1, dtype=np.int64)
    A, B = np.meshgrid(g, g, indexing="ij"); a = A.ravel().copy(); b = B.ravel().copy(); del A, B
    CAP = np.int64(1 << 40); K = 3000; alive_hist = []
    def step(a, b):
        pa = a & 1; pb = b & 1; both_even = (pa == 0) & (pb == 0)
        na = np.where(both_even, a >> 1, (3 * a + pa) >> 1)     # >> on int64 is floor division; values even so exact
        nb = np.where(both_even, b >> 1, (3 * b + pb) >> 1)
        return na, nb
    for k in range(K):
        a, b = step(a, b)
        if k % 20 == 19:
            keep = (np.abs(a) <= CAP) & (np.abs(b) <= CAP)
            a = a[keep]; b = b[keep]; alive_hist.append((k + 1, int(a.size)))
            if a.size == 0: break
    log("[B] survivors after %d steps: %d   (%.1fs)" % (K, a.size, time.time() - t0))
    log("[B] alive counts:", alive_hist[:5], "...", alive_hist[-3:])
    # survivors: identify cycles (python memo over the survivor end-points)
    survivors = set(zip(a.tolist(), b.tolist()))
    log("[B] distinct survivor end-points: %d" % len(survivors))
    found = {}; undecided = 0
    memo = {}
    for z in survivors:
        if z in memo: continue
        cyc = cycle_of(z, maxlen=20000)
        if cyc is None: undecided += 1; memo[z] = None; continue
        found.setdefault(cyc, 0); found[cyc] += 1
        for w in cyc: memo[w] = cyc
        memo[z] = cyc
    log("[B] distinct cycles met from the window: %d ; undecided survivor points: %d" % (len(found), undecided))
    fh = Counter(len(c) for c in found)
    log("[B] period histogram of found cycles:", dict(sorted(fh.items())))
    extra = [c for c in found if c not in table_cycles]
    missing = [table_cycles[c] for c in table_cycles if c not in found]
    log("[B] cycles found but NOT in Table 2: %d" % len(extra))
    for c in extra[:20]: log("     period %d, min point %s, max |coord| %d" % (len(c), c[0], max(max(abs(z[0]), abs(z[1])) for z in c)))
    log("[B] Table 2 cycles NOT met from the window: %d %s" % (len(missing), missing[:10]))
    # quadrant check: any found cycle with a point in the open 2nd or 4th quadrant?
    q24 = [c for c in found if any((z[0] < 0 < z[1]) or (z[1] < 0 < z[0]) for z in c)]
    log("[B] found cycles meeting the open 2nd/4th quadrants (Thm 4a says none): %d" % len(q24))
    # Theorem 4(b) sets: {a - i | a <= -2} u {-1 + a i | a <= -2}
    t4b = [c for c in found if any((z[1] == -1 and z[0] <= -2) or (z[0] == -1 and z[1] <= -2) for z in c)]
    log("[B] found cycles meeting the Thm 4(b) sets: %d" % len(t4b))
    # largest coordinate over all found cycles (window coverage sanity)
    maxc = max(max(max(abs(z[0]), abs(z[1])) for z in c) for c in found)
    log("[B] largest |coordinate| over all found cycle points: %d" % maxc)
    out["B"] = {"K": K, "survivors": int(len(survivors)), "n_found": len(found), "undecided": undecided,
                "histogram": {str(k): v for k, v in sorted(fh.items())}, "n_extra": len(extra),
                "extra": [{"period": len(c), "min_point": list(c[0])} for c in extra],
                "n_missing": len(missing), "cycles_in_quadrants_2_4": len(q24), "cycles_in_thm4b_sets": len(t4b),
                "max_abs_coordinate_on_cycles": maxc, "alive_hist": alive_hist}

    # ---- Part C: conjugacies (Theorem 3) and invariance (Theorem 4a) on a window
    h = lambda z: (z[1], z[0]); h1 = lambda z: (-z[1], z[0]); h2 = lambda z: (z[0] - z[1], z[0] + z[1])  # iz, z(1+i)
    W = 300
    inW1 = lambda z: 0 < z[1] < z[0]; inW3 = lambda z: z[1] < z[0] < 0; inW8 = lambda z: z[0] < 0 < z[1]
    inQ2 = lambda z: z[0] < 0 < z[1]; inQ4 = lambda z: z[1] < 0 < z[0]
    c_fail = Counter()
    for x in range(-W, W + 1):
        for y in range(-W, W + 1):
            z = (x, y)
            if inW1(z) or inW3(z) or inW8(z):
                if h(T_coord(z)) != T_coord(h(z)): c_fail["h"] += 1
            if inQ2(z) and not inQ2(T_coord(z)): c_fail["Q2 invariant"] += 1
            if inQ4(z) and not inQ4(T_coord(z)): c_fail["Q4 invariant"] += 1
            if inW1(z) and not (inW1(T_coord(z)) or T_coord(z)[1] == 0 or T_coord(z)[0] == T_coord(z)[1]): c_fail["W1 not invariant (incl. boundary)"] += 1
        if h1(T_coord((x, 0))) != T_coord(h1((x, 0))): c_fail["h1"] += 1
        if h2(T_coord((x, 0))) != T_coord(h2((x, 0))): c_fail["h2"] += 1
    log("[C] conjugacy / invariance failures on |x|,|y|<=%d:" % W, dict(c_fail) if c_fail else "none")
    out["C"] = dict(c_fail)

    # ---- Part D: product identity behind Theorem 1 on every found cycle
    worst = 0.0; applicable = 0; viol = 0
    for c in found:
        xs = [z[0] for z in c]
        if any(x == 0 for x in xs): continue
        applicable += 1
        n = len(c); l = sum(1 for z in c if parity_symbol(z) == 2)
        s = l * math.log(3) + sum(math.log(3 + 1 / z[0]) for z in c if parity_symbol(z) in (1, 3))
        worst = max(worst, abs(s / math.log(2) - n))
        al, be = min(xs), max(xs); k_m = sum(1 for z in c if parity_symbol(z) in (1, 3))
        # alpha <= x_j <= beta with alpha*beta > 0  =>  1/beta <= 1/x_j <= 1/alpha for either sign (1/x decreasing)
        lo = (l * math.log(3) + k_m * math.log(3 + 1 / be)) / math.log(2)
        hi = (l * math.log(3) + k_m * math.log(3 + 1 / al)) / math.log(2)
        if not (lo - 1e-9 <= n <= hi + 1e-9): viol += 1
    log("[D] product identity 2^n = 3^l prod(3+1/x_j): cycles with Re != 0 throughout: %d, max |log2 residual| = %.2e, Thm-1 inequality violations: %d" % (applicable, worst, viol))
    out["D"] = {"applicable": applicable, "max_residual": worst, "violations": viol}

    # ---- Part E: Alvarado-Torchinsky-Knutsen-Ceja Ayala map (slides 'The Collatz Conjecture over the Gaussian
    # Integers', Colima 2 Apr 2025, fefoaranda.com/.../colima-alvarado-2025.pdf; manuscript 'Investigation of the
    # Collatz Function in the Gaussian and Eisenstein Integers' listed as submitted to Minn. J. Undergrad. Math.)
    #   C_{2+i,u}(z) = (2+i) z + u  if (1+i) does not divide z,   z/(1+i) otherwise  (u a unit).
    # (E1) the repo's make_rule(LAM_MODULUS, 2+i) equals C_{2+i,-1} (small_rep tie-break picks c = -1 on every odd z).
    # (E2) slide statistics for u = 1 on |a|,|b| <= 100: 'approximately 5.6% land [on a unit] within 10,000 steps',
    #      'slowest 251 steps (tie -91-98i, -91-99i)', 'none took between 252 and 10,000 steps'.
    # (E3) primary odd integers P_1 = i, P_n = P_{n-1} + 2^{n-1} i^n satisfy C_{2+i,1}(P_n) = (1+i)^{2n}.
    # (E4) coalescing points (even z with an odd preimage) satisfy a = 2b + 1 (mod 5).
    sys.path.insert(0, HERE)
    import gauss
    step_repo = gauss.make_rule(gauss.LAM_MODULUS, (2, 1))
    def C(z, u):
        if gauss.lam_divides(z): return gauss.div_lam(z)
        return gauss.add(gauss.mul((2, 1), z), u)
    e1_bad = sum(1 for x in range(-80, 81) for y in range(-80, 81) if (x, y) != (0, 0) and step_repo((x, y)) != C((x, y), (-1, 0)))
    log("[E1] repo make_rule(lam, 2+i) != Alvarado C_{2+i,-1} on |a|,|b|<=80 at %d points" % e1_bad)
    units = set(gauss.UNITS); landed = {}; CAPN = 10 ** 30; MAXS = 10_000
    for x in range(-100, 101):
        for y in range(-100, 101):
            z = (x, y)
            if z == (0, 0): continue
            w = z; s = 0
            while s < MAXS and w not in units and gauss.norm(w) < CAPN:
                w = C(w, (1, 0)); s += 1
            if w in units: landed[z] = s
    n_tot = 201 * 201 - 1; frac = len(landed) / n_tot; smax = max(landed.values()); slow = sorted(z for z, s in landed.items() if s == smax)
    gap = sorted(set(landed.values()))
    log("[E2] u=1, |a|,|b|<=100: %d of %d land on a unit (%.2f%%; slide: ~5.6%%); slowest %d steps at %s (slide: 251, -91-98i & -91-99i); step counts > 200: %s" % (len(landed), n_tot, 100 * frac, smax, slow, [g for g in gap if g > 200]))
    P = (0, 1); e3_bad = 0; pw = (1, 1)
    for n in range(1, 25):
        if n > 1: P = gauss.add(P, gauss.mul((2 ** (n - 1), 0), gauss.UNITS[n % 4]))   # i^n: UNITS = [1, i, -1, -i]
        lhs = C(P, (1, 0)); rhs = (1, 0)
        for _ in range(2 * n): rhs = gauss.mul(rhs, (1, 1))
        if lhs != rhs: e3_bad += 1
    log("[E3] primary odd integers P_n, n<=24: C(P_n) == (1+i)^(2n) fails %d times" % e3_bad)
    e4_bad = 0; e4_n = 0
    for x in range(-60, 61):
        for y in range(-60, 61):
            z = (x, y)
            if not gauss.lam_divides(z): continue
            w0 = gauss.sub(z, (1, 0))
            if gauss.divides((2, 1), w0) and not gauss.lam_divides(gauss.exact_div((2, 1), w0)):
                e4_n += 1
                if (x - 2 * y - 1) % 5 != 0: e4_bad += 1
    log("[E4] coalescing points under C_{2+i,1} on |a|,|b|<=60: %d found, %d violate a = 2b+1 mod 5" % (e4_n, e4_bad))
    out["E"] = {"repo_rule_equals_C_2+i_-1_mismatches": e1_bad, "land_frac_pct": 100 * frac, "n_land": len(landed),
                "slowest_steps": smax, "slowest_points": slow, "P_n_failures": e3_bad, "coalescing_checked": e4_n, "coalescing_violations": e4_bad}

    out["elapsed_s"] = time.time() - t0
    with open(os.path.join(HERE, "verify_prior-art-square_0.json"), "w") as f: json.dump(out, f, indent=1)
    log("done in %.1fs" % out["elapsed_s"])

if __name__ == "__main__":
    main()
