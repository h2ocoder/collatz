"""S6. The two papers seen from three points.

The papers: "The Geometric Collatz Correspondence" (2023, stopping points and
stopping lines) and "The Collatz Conjecture, Pythagorean Triples, and the
Riemann Hypothesis" (2024, the Orbital Triple Mapping and the complex
multiplier z0).  This script checks, in exact arithmetic,

  A. which of the papers' relations hold for every pair of integers (they are
     identities of Euclid's formula) and which one uses the Collatz map;
  B. that the papers' own tables are reproduced;
  C. that every dropping word has one stopping line, 3^s x + (2^e - 3^s) y = c_w,
     whose y-intercept is the word's fixed point and whose x-intercept is the
     quantity Theta of the lemma in S2, and that along a line the pair (n, d)
     steps by (2^e, 3^s);
  D. that each dropping word is a polynomial Pythagorean triple whose leading
     term is the triple of the pair (2^e, 3^s);
  E. that the shape of the triangle is the coordinate at infinity, d/n;
  F. that every odd prime in a primitive hypotenuse has dropping time 3;
  G. that the even leg 2mn is the carry, and that the triangle collapses in
     carry-free arithmetic.
"""
from __future__ import annotations

import random
import time
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd

from sympy import factorint

import slib
from slib import hstyle

plt = hstyle.plt
hstyle.apply()

S_MAX = 15
N_PAIRS = 200_001      # odd n below this for the identities
N_FACTOR = 60_001      # odd n below this for the hypotenuse factorisations


def first_drop(n: int):
    """(d, word): the first value below n on the Terras orbit of n, and the parity word that leads to it."""
    x, w = n, []
    while True:
        w.append(x & 1)
        x = slib.terras(x)
        if x < n:
            return x, tuple(w)


def triple(m: int, n: int):
    """Euclid's formula."""
    return m * m - n * n, 2 * m * n, m * m + n * n


def clmul(f: int, g: int) -> int:
    """Carry-less product (polynomials over F2 as bit strings)."""
    out = 0
    while g:
        if g & 1:
            out ^= f
        f <<= 1
        g >>= 1
    return out


def identities(n: int, d: int) -> dict:
    """Each relation of the 2024 paper, as True/False for the pair (n, d)."""
    a, b, c = triple(n, d)
    r = Fraction(a + b - c, 2)                      # inradius; the incentre is (r, r)
    out_y = Fraction(b, 2)                          # circumcentre is (a/2, b/2), a horizontal as in the paper's figure 3
    z0 = (Fraction((n - d) * n + d * n, 2 * n * n), Fraction(d * n - (n - d) * n, 2 * n * n))
    return {
        "a2+b2=c2": a * a + b * b == c * c,
        "b+c=(n+d)^2": b + c == (n + d) ** 2,
        "c-b=(n-d)^2": c - b == (n - d) ** 2,
        "inradius=d(n-d)": r == d * (n - d),
        "in.x/(out.y*2/n)=(n-d)/2": r / (out_y * 2 / n) == Fraction(n - d, 2),
        "in.x/(out.y/n)=n-d": r / (out_y / n) == n - d,
        "Re z0=1/2": z0[0] == Fraction(1, 2),
        "Im z0=d/n-1/2": z0[1] == Fraction(d, n) - Fraction(1, 2),
        "0<Im z0<1/2": 0 < z0[1] < Fraction(1, 2),
    }


def main():
    t0 = time.time()
    out = {}
    rng = random.Random(20261211)

    # ---- A. identities: Collatz pairs against arbitrary pairs -------------------
    fail_c, fail_r = Counter(), Counter()
    names = None
    pairs = 0
    for n in range(3, N_PAIRS, 2):
        d, _ = first_drop(n)
        res = identities(n, d)
        names = names or list(res)
        pairs += 1
        for k, ok in res.items():
            if not ok:
                fail_c[k] += 1
        dr = rng.randrange(1, n)                    # any integer below n in place of the dropping destination
        for k, ok in identities(n, dr).items():
            if not ok:
                fail_r[k] += 1
    out["A_identities"] = {
        "odd_n_from_3_below": N_PAIRS, "pairs": pairs,
        "failures_with_dropping_destination": {k: fail_c[k] for k in names},
        "failures_with_a_random_integer_below_n": {k: fail_r[k] for k in names},
        "note": "a relation with 0 failures in both columns holds for every pair and uses nothing about Collatz",
    }
    print("A:", out["A_identities"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- B. the papers' tables ---------------------------------------------------
    B = {}
    z0_paper = {3: (1, 6), 5: (3, 10), 7: (3, 14), 9: (5, 18), 11: (9, 22), 13: (7, 26), 15: (5, 30), 17: (9, 34), 27: (19, 54)}
    B["z0_table_2024_matches"] = all(
        Fraction(2 * first_drop(n)[0] - n, 2 * n) == Fraction(p, q) for n, (p, q) in z0_paper.items())
    sp_paper = {3: ((-1, 2), 6), 5: ((-1, 4), 3), 7: ((-2, 5), 11), 9: ((-2, 7), 3), 11: ((-1, 10), 8), 13: ((-3, 10), 3),
                15: ((-5, 10), 11), 17: ((-4, 13), 3), 19: ((-8, 11), 6), 21: ((-5, 16), 3), 23: ((-3, 20), 8),
                25: ((-6, 19), 3), 27: ((-4, 23), 96), 29: ((-7, 22), 3), 31: ((-8, 23), 91), 33: ((-8, 25), 3)}
    ok = True
    for n, (pt, k) in sp_paper.items():
        d, w = first_drop(n)
        ok &= (d - n, d) == pt and len(w) + sum(w) == k
    B["stopping_point_table_2023_matches"] = ok
    slopes_paper = {1: (-1, 1), 3: (-3, 1), 6: (-9, 7), 8: (-27, 5), 11: (-81, 47), 13: (-243, 13), 16: (-729, 295),
                    19: (-2187, 1909), 21: (-6561, 1631)}
    got = {}
    for s in range(0, 9):
        e = 1 if s == 0 else next(e for e in range(1, 64) if (1 << e) > 3 ** s)
        got[e + s] = Fraction(-3 ** s, (1 << e) - 3 ** s)
    B["slope_table_2023_matches"] = all(got[k] == Fraction(p, q) for k, (p, q) in slopes_paper.items())
    B["slope_formula"] = "-3^s / (2^e - 3^s)"
    circ = []
    for i, n in enumerate(range(5, 34, 4), start=1):
        d, _ = first_drop(n)
        x, y = d - n, d
        circ.append({"n": n, "centre": [x / 2, y / 2], "radius_squared": (x * x + y * y) / 4})
    B["stopping_circles_class_3"] = circ
    B["stopping_circle_is_thales"] = "centre (x/2, y/2), radius^2 = (x^2 + y^2)/4: the circle on the diameter from 0 to x + yi"
    hyd = []
    for i in range(1, 9):
        n = 4 * i + 1
        d, _ = first_drop(n)
        x, y = d - n, d
        t = Fraction(2 * i + 1, 2)                  # distance from (x, y) to (-n/2, n/2), over sqrt 2
        assert ((x + Fraction(n, 2)) ** 2 + (y - Fraction(n, 2)) ** 2) / 2 == t * t
        tp = Fraction(x * x + y * y, 2)
        hyd.append({"n": n, "t": float(t), "t_prime": float(tp), "difference": int(tp - t), "i(5i+2)": i * (5 * i + 2)})
    B["hydrogen_diagonal_class_3"] = hyd
    B["hydrogen_diagonal_matches_i(5i+2)"] = all(h["difference"] == h["i(5i+2)"] for h in hyd)
    out["B_tables"] = B
    print("B:", {k: v for k, v in B.items() if isinstance(v, bool)}, f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- C. one stopping line per dropping word ----------------------------------
    words = list(slib.dropping_words(S_MAX))
    data = [slib.word_data(w) for w in words]
    fails = Counter()
    cases = 0
    c_by_class = defaultdict(list)
    for w, dd in zip(words, data):
        e, s, c, r = dd["e"], dd["s"], dd["c"], dd["r"]
        A2, A3 = 1 << e, 3 ** s
        c_by_class[s].append(c)
        prev = None
        for t in (1, 2, 3):
            n = r + t * A2
            d = (A3 * n + c) // A2
            cases += 1
            if d * A2 != A3 * n + c:
                fails["affine"] += 1
            x, y = d - n, d
            if A3 * x + (A2 - A3) * y != c:
                fails["on_the_line"] += 1
            if prev is not None and (n - prev[0], d - prev[1]) != (A2, A3):
                fails["step_is_(2^e,3^s)"] += 1
            prev = (n, d)
        fx = Fraction(c, A2 - A3)                   # y-intercept
        if (A3 * fx + c) / A2 != fx:
            fails["y_intercept_is_fixed_point"] += 1
        if A3 * Fraction(c, A3) + 0 != c:           # x-intercept c/3^s, y = 0
            fails["x_intercept_is_theta"] += 1
    per_class = []
    for s in sorted(c_by_class):
        cs = c_by_class[s]
        e = 1 if s == 0 else next(e for e in range(1, 64) if (1 << e) > 3 ** s)
        A2, A3 = 1 << e, 3 ** s
        same_landing = len(cs) - len({c % A3 for c in cs})
        per_class.append({
            "s": s, "class_k": e + s, "lines": len(set(cs)), "words": len(cs),
            "slope": f"-{A3}/{A2 - A3}",
            "x_intercepts_min_max": [min(cs) / A3, max(cs) / A3],
            "x_intercept_spread": (max(cs) - min(cs)) / A3,
            "y_intercepts_min_max": [min(cs) / (A2 - A3), max(cs) / (A2 - A3)],
            "pairs_of_lines_whose_x_intercepts_differ_by_an_integer": same_landing,
        })
    out["C_stopping_lines"] = {
        "words": len(words), "member_cases": cases, "failures": dict(fails),
        "line": "3^s x + (2^e - 3^s) y = c_w, in the 2023 paper's coordinates x = d - n, y = d",
        "per_class": per_class,
    }
    print("C:", cases, "cases, failures", dict(fails), f"[{time.time() - t0:.1f}s]", flush=True)
    for p in per_class[:6] + per_class[-1:]:
        print("  ", p, flush=True)

    # ---- D. a dropping word is a polynomial triple ---------------------------------
    def pmul(p, q):
        o = [0] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                o[i + j] += a * b
        return o

    def padd(p, q, sign=1):
        m = max(len(p), len(q))
        return [(p[i] if i < len(p) else 0) + sign * (q[i] if i < len(q) else 0) for i in range(m)]

    fails = Counter()
    limit = {}
    for w, dd in zip(words, data):
        e, s, c, r = dd["e"], dd["s"], dd["c"], dd["r"]
        A2, A3 = 1 << e, 3 ** s
        npoly = [r, A2]                             # n(t) = r + 2^e t
        dpoly = [(A3 * r + c) // A2, A3]            # d(t) = d(r) + 3^s t
        n2, d2 = pmul(npoly, npoly), pmul(dpoly, dpoly)
        Apoly, Bpoly, Cpoly = padd(n2, d2, -1), [2 * v for v in pmul(npoly, dpoly)], padd(n2, d2)
        if padd(pmul(Apoly, Apoly), pmul(Bpoly, Bpoly)) != pmul(Cpoly, Cpoly):
            fails["A^2+B^2=C^2 in Z[t]"] += 1
        lead = (Apoly[2], Bpoly[2], Cpoly[2])
        if lead != triple(A2, A3):
            fails["leading_term_is_triple_of_(2^e,3^s)"] += 1
        if lead[2] - lead[1] != (A2 - A3) ** 2 or lead[2] + lead[1] != (A2 + A3) ** 2:
            fails["limit_c-b=(2^e-3^s)^2"] += 1
        if gcd(gcd(lead[0], lead[1]), lead[2]) != 1:
            fails["limit_triple_primitive"] += 1
        limit[e + s] = {"s": s, "e": e, "limit_triple": list(lead), "c_minus_b": lead[2] - lead[1], "2^e-3^s": A2 - A3}
    out["D_polynomial_triples"] = {
        "words": len(words), "failures": dict(fails),
        "limit_triples_by_class": {k: limit[k] for k in sorted(limit)[:9]},
    }
    print("D:", dict(fails), {k: limit[k]["limit_triple"] for k in sorted(limit)[:6]}, f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- E. the shape of the triangle is the coordinate at infinity ---------------
    fails = 0
    worst = 0.0
    for n in range(3, N_PAIRS, 2):
        d, w = first_drop(n)
        e, s = len(w), sum(w)
        c = d * (1 << e) - 3 ** s * n
        if Fraction(d, n) != Fraction(3 ** s, 1 << e) + Fraction(c, (1 << e) * n):
            fails += 1
        if n > 100_000:
            worst = max(worst, abs(d / n - 3 ** s / (1 << e)))
    out["E_shape"] = {
        "d/n = 3^s/2^e + c_w/(2^e n), failures": fails,
        "largest |d/n - 3^s/2^e| for 100000 < n < %d" % N_PAIRS: worst,
        "angle": "the triangle's angle between the hypotenuse and the leg n^2 - d^2 is 2 arctan(d/n), between 53.13 and 90 degrees",
    }
    print("E:", out["E_shape"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- F. the primes of a primitive hypotenuse have dropping time 3 -------------
    kinds = Counter()
    bad = 0
    primes_seen = set()
    gcd_fail = 0
    for n in range(3, N_FACTOR, 2):
        d, w = first_drop(n)
        e, s = len(w), sum(w)
        c_w = d * (1 << e) - 3 ** s * n
        g = gcd(n, d)
        if g != gcd(n, c_w):
            gcd_fail += 1
        m1, m2 = n // g, d // g
        h = m1 * m1 + m2 * m2
        if g > 1:
            kinds["n and d share a factor"] += 1
        elif d % 2 == 0:
            kinds["primitive as it stands"] += 1
        else:
            kinds["d odd: half the triple is primitive"] += 1
        if h % 2 == 0:
            h //= 2
        for p in factorint(h):
            primes_seen.add(p)
            if p % 4 != 1:
                bad += 1
    out["F_hypotenuse_primes"] = {
        "odd_n_from_3_below": N_FACTOR, "kinds": dict(kinds),
        "gcd(n, d) != gcd(n, c_w)": gcd_fail,
        "prime_factors_of_the_primitive_hypotenuse_not_1_mod_4": bad,
        "distinct_primes_seen": len(primes_seen),
        "note": "p = 1 mod 4 is the dropping class 3; true of every primitive triple (Fermat), not only these",
    }
    print("F:", out["F_hypotenuse_primes"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- G. the even leg is the carry ---------------------------------------------
    fails = Counter()
    for _ in range(20_000):
        m, n = rng.getrandbits(64), rng.getrandbits(64)
        if (m ^ n) + 2 * (m & n) != m + n:
            fails["m+n = (m xor n) + 2(m and n)"] += 1
        a, b, c = triple(m, n)
        if c + b != (m + n) ** 2:
            fails["(m+n)^2 = (m^2+n^2) + 2mn"] += 1
        if clmul(m ^ n, m ^ n) != clmul(m, m) ^ clmul(n, n):
            fails["carry-free: (f+g)^2 = f^2 + g^2"] += 1
    bits = all(((x + y) ** 2 - x * x - y * y) // 2 == (x & y) and (x * x + y * y) % 2 == (x ^ y)
               for x in (0, 1) for y in (0, 1))
    out["G_carry"] = {
        "random_64_bit_pairs": 20_000, "failures": dict(fails),
        "for_single_bits_the_carry_is_((x+y)^2-x^2-y^2)/2": bits,
        "consequence": "over F2[x] the triple of (f, g) is ((f+g)^2, 0, (f+g)^2): the triangle collapses",
    }
    print("G:", out["G_carry"], f"[{time.time() - t0:.1f}s]", flush=True)

    out["seconds"] = time.time() - t0
    slib.save_json("s06_the_two_papers", out)

    # ---- figure ---------------------------------------------------------------
    BLUE, ORANGE, AQUA = hstyle.BLUE, hstyle.ORANGE, hstyle.AQUA
    GRAY = "#b5b5b5"
    col = {3: BLUE, 6: ORANGE, 8: AQUA}
    lines = {  # class k -> (3^s, 2^e - 3^s, [c_w ...])
        3: (3, 1, [1]), 6: (9, 7, [5]), 8: (27, 5, [23, 19])}
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 5.0))

    # panel 1: the 2023 plot
    ax = axs[0]
    pts = defaultdict(list)
    for n in range(3, 132, 2):
        d, w = first_drop(n)
        pts[len(w) + sum(w)].append((d - n, d))
    other = [p for k, v in pts.items() if k not in col for p in v]
    ax.scatter([p[0] for p in other], [p[1] for p in other], s=14, color=GRAY, linewidths=0, label="other classes")
    for k in (3, 6, 8):
        A3, D, cs = lines[k]
        for c in cs:
            ys = [0, 118]
            ax.plot([(c - D * y) / A3 for y in ys], ys, color=col[k], lw=1.0, alpha=0.55)
        ax.scatter([p[0] for p in pts[k]], [p[1] for p in pts[k]], s=22, color=col[k], linewidths=0.6,
                   edgecolors="white", label=f"class {k}", zorder=3)
    ax.set_xlim(-62, 3)
    ax.set_ylim(-3, 122)
    ax.set_xlabel("x = d − n")
    ax.set_ylabel("y = d  (the dropping destination)")
    ax.set_title("The 2023 plot: one line per dropping word")
    ax.text(-38.5, 112, "3x + y = 1", color=hstyle.INK2, fontsize=9, ha="right")
    ax.text(-60, 86, "9x + 7y = 5", color=hstyle.INK2, fontsize=9, ha="left")
    ax.text(-15.5, 100, "27x + 5y = 23\nand 27x + 5y = 19", color=hstyle.INK2, fontsize=9, ha="left", va="center")
    ax.legend(loc="lower left")

    # panel 2: where the lines meet the axes
    ax = axs[1]
    ax.axhline(0, color=hstyle.AXIS, lw=1)
    ax.axvline(0, color=hstyle.AXIS, lw=1)
    for k in (3, 6, 8):
        A3, D, cs = lines[k]
        for c in cs:
            ys = [-0.6, 5.6]
            ax.plot([(c - D * y) / A3 for y in ys], ys, color=col[k], lw=1.4)
            ax.scatter([0], [c / D], s=46, color=col[k], edgecolors="white", linewidths=1.2, zorder=4)
            ax.scatter([c / A3], [0], s=46, marker="s", color=col[k], edgecolors="white", linewidths=1.2, zorder=4)
    for (x, y, lab) in [(-1, 2, "n = 3"), (-1, 4, "n = 5")]:
        ax.scatter([x], [y], s=22, color=hstyle.INK, zorder=5)
        ax.text(x + 0.04, y + 0.28, lab, ha="left", va="center", fontsize=9, color=hstyle.INK2)
    ax.text(0.06, 1.02, "1", fontsize=9, color=hstyle.INK2, va="bottom")
    ax.text(-0.06, 0.60, "5/7", fontsize=9, color=hstyle.INK2, ha="right", va="top")
    ax.text(0.06, 3.86, "19/5", fontsize=9, color=hstyle.INK2, va="bottom")
    ax.text(0.06, 4.66, "23/5", fontsize=9, color=hstyle.INK2, va="bottom")
    ax.text(0.33, -0.33, "1/3", fontsize=9, color=hstyle.INK2, ha="center")
    ax.text(0.53, 0.14, "5/9", fontsize=9, color=hstyle.INK2, ha="center")
    ax.text(0.90, -0.33, "19/27, 23/27", fontsize=9, color=hstyle.INK2, ha="center")
    ax.text(-1.2, -0.02, "● y-axis: the word's fixed point\n■ x-axis: Θ of the lemma in S2",
            fontsize=8.5, color=hstyle.INK2, va="top", linespacing=1.5)
    ax.set_xlim(-1.25, 1.25)
    ax.set_ylim(-0.6, 5.6)
    ax.set_xlabel("x = d − n")
    ax.set_ylabel("y = d")
    ax.set_title("Where the lines meet the axes")

    # panel 3: the complex multiplier of the 2024 paper
    ax = axs[2]
    xs, ys, cc = defaultdict(list), defaultdict(list), None
    for n in range(3, 20_001, 2):
        d, w = first_drop(n)
        k = len(w) + sum(w)
        key = k if k in col else 0
        xs[key].append(n)
        ys[key].append(d / n - 0.5)
    ax.scatter(xs[0], ys[0], s=3, color=GRAY, linewidths=0, label="other classes")
    for k in (3, 6, 8):
        ax.scatter(xs[k], ys[k], s=4, color=col[k], linewidths=0)
    for k, (s, e) in {3: (1, 2), 6: (2, 4), 8: (3, 5)}.items():
        h = 3 ** s / 2 ** e - 0.5
        ax.text(26_000, h, f"class {k}:  {3 ** s}/{2 ** e} − 1/2", fontsize=9, color=hstyle.INK2, va="center")
    ax.set_xscale("log")
    ax.set_xlim(2.5, 20_000)
    ax.set_ylim(0, 0.5)
    ax.set_xlabel("n (odd)")
    ax.set_ylabel("imaginary part of z₀  =  d/n − 1/2")
    ax.set_title("z₀ of the 2024 paper: one height per class")
    fig.subplots_adjust(wspace=0.28, right=0.9)
    hstyle.save(fig, slib.RESULTS / "s06_the_two_papers.png")


if __name__ == "__main__":
    main()
