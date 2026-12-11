"""S14. Drops built from loops.

The author's suggestion after S13: perhaps the loops (the cycles) are the unit
shapes, and the drops should be built from them.

A loop here is the fixed point of a parity word: the rational number x_w that
follows the word w and comes back to itself,

        x_w = c_w / (2^e - 3^s),        T_w(x) = (3^s x + c_w) / 2^e.

It is an integer for the five known cycles and a fraction otherwise.  This is
Known (Boehm and Sontacchi 1978, Lagarias 1990) and is already in the repo:
Periodic Point Proximity (September), Cycles as Temperaments (M2), S2 and S6.
What this script does is take the loops as the starting point.

A  Two loops make the map.  x/2 halves the distance to the loop 0.  (3x+1)/2
   multiplies the distance to the loop -1 by 3/2.  Their commutator is a
   translation by 1/4: the "+1" is the distance between the two loops.
   Every word is the same kind of map about its own loop, so a drop is
        n = x_w + 2^e tau   ->   d = x_w + 3^s tau,
   with the road the 2-adic ball of x_w and the landing road its 3-adic ball.
   The orbit of n along its word is the loop's own lap plus a pure
   multiplication of n - x_w.  All the +1s are in the loop.

B  Which loops are whole numbers.  Exhaustive over every word of at most 22
   steps.  Four cells have 2^e - 3^s = +-1 (Levi ben Gerson 1343), and every
   word there has an integer loop: 0, -1, {1, 2}, {-5, -7, -10}.  The cycle of
   -17 is the one loop that is an integer without being forced.

C  The loops 0, 1, -1 are zero and the units of Z.  The number of steps n
   copies a loop point y is the power of 2 in n - y.  For y = -1 that is the
   district of S10, and for y = +-1 it is 2 + the power of 2 in the 2-adic
   angle.  Odd powers of p stay at a fixed distance from -1 (S7).  Even powers
   wind round the loop 1: lifting the exponent.

D  Prefix loops.  The loops of the prefixes of the parity sequence of n tend
   to n at the prime 2 and to the cycle the orbit ends in at infinity.

E  In the plane of the 2023 paper.  The stopping circle of n is the circle of
   the trivial loop multiplied by the Gaussian integer d + (n - d) i, and that
   number is  x_w + tau * (3^s + (2^e - 3^s) i).

F  The -1 test.  For 3x - 1 every loop is mirrored.

Run:  python scripts/s14_drops_from_loops.py      (about three seconds)
"""
from __future__ import annotations

import math
import time
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np

import slib
from slib import hstyle
from s10_addresses import log5, roads_upto, v2
from s13_two_factorisations import affine, first_drop

plt = hstyle.plt
hstyle.apply()
LOG2_3 = math.log2(3)


# ----------------------------------------------------------------- basic pieces
def loop_of(word, q: int = 1) -> Fraction:
    """The fixed point of the word for the 3x + q map."""
    e, s, c = affine(word)
    return Fraction(q * c, (1 << e) - 3 ** s)


def step_letter(x, letter: int, q: int = 1):
    """One step chosen by the letter, not by the parity: works on fractions."""
    return (3 * x + q) / 2 if letter else x / 2


def run_word(x, word, q: int = 1):
    out = [x]
    for b in word:
        x = step_letter(x, b, q)
        out.append(x)
    return out


def terras(n: int, q: int = 1) -> int:
    return (3 * n + q) // 2 if n & 1 else n // 2


def parity_word(n: int, length: int, q: int = 1) -> tuple:
    w = []
    for _ in range(length):
        w.append(n & 1)
        n = terras(n, q)
    return tuple(w)


def v2_frac(x: Fraction) -> int:
    """Power of 2 in a fraction with odd denominator."""
    assert x.denominator % 2 == 1 and x != 0
    return v2(x.numerator)


# --------------------------------------------------------------------------- A
def part_a(roads):
    t0 = time.time()
    half = Fraction(1, 2)
    # the two branches as maps about their loops
    for x in [Fraction(k, 7) for k in range(-40, 41)]:
        assert x / 2 == 0 + half * (x - 0)
        assert (3 * x + 1) / 2 == -1 + Fraction(3, 2) * (x + 1)
    # the commutator of the two branches is a translation by 1/4
    def T0(x): return x / 2
    def T1(x): return (3 * x + 1) / 2
    def T0i(x): return 2 * x
    def T1i(x): return (2 * x - 1) / 3
    shifts = {T1(T0(T1i(T0i(x)))) - x for x in [Fraction(k, 5) for k in range(-20, 21)]}
    assert shifts == {Fraction(1, 4)}

    # every dropping word
    n_words = houses = 0
    inside = 0                # words with 0 < x_w < r
    equal = []                # words with x_w = r
    fixed_house_min, fixed_house_max = 0.0, -1.0
    not_minimum = 0
    xs = []
    for R in roads:
        w, e, s, c, r, d0 = R["word"], R["e"], R["s"], R["c"], R["r"], R["d0"]
        D = (1 << e) - 3 ** s
        assert D > 0
        x = Fraction(c, D)
        xs.append(float(x))
        # the road is the 2-adic ball of the loop, the landing road its 3-adic ball
        assert (r * D - c) % (1 << e) == 0
        assert (d0 * D - c) % (3 ** s) == 0
        # the loop is the lowest point of its own lap
        lap = run_word(x, w)
        assert lap[-1] == x
        if not all(v > x for v in lap[1:-1]):
            not_minimum += 1
        # where the loop sits on its road
        if 0 < x < r:
            inside += 1
        elif x == r:
            equal.append("".join(map(str, w)))
        th = float((x - r) / (1 << e))
        fixed_house_min, fixed_house_max = min(fixed_house_min, th), max(fixed_house_max, th)
        # the drop, measured from the loop
        for t in range(4):
            n = r + (t << e)
            tau = (n - x) / (1 << e)
            d = x + 3 ** s * tau
            assert d == d0 + 3 ** s * t
            assert n - d == D * tau
            assert (d < n) == (n > x)
            houses += 1
        n_words += 1

    # composition: the loop of "u then v" is a weighted mean of the two loops
    rng = np.random.default_rng(14)
    pairs = 0
    for _ in range(3000):
        u = roads[int(rng.integers(len(roads)))]["word"]
        v = roads[int(rng.integers(len(roads)))]["word"]
        eu, su, _ = affine(u)
        ev, sv, _ = affine(v)
        ru, rv = Fraction(3 ** su, 1 << eu), Fraction(3 ** sv, 1 << ev)
        xu, xv = loop_of(u), loop_of(v)
        a = rv * (1 - ru) / (1 - ru * rv)
        b = (1 - rv) / (1 - ru * rv)
        assert a + b == 1 and a > 0 and b > 0
        assert loop_of(u + v) == a * xu + b * xv
        assert min(xu, xv) <= loop_of(u + v) <= max(xu, xv)
        pairs += 1

    # variation of constants: orbit = the loop's lap + a pure multiplication
    checked_n = steps = 0
    for n in range(3, 20001, 2):
        w, d = first_drop(n)
        x = loop_of(w)
        lap = run_word(x, w)
        m, s_so_far = n, 0
        for j, b in enumerate(w):
            assert m == lap[j] + Fraction(3 ** s_so_far, 1 << j) * (n - x)
            m = terras(m)
            s_so_far += b
            steps += 1
        assert m == d == lap[-1] + Fraction(3 ** s_so_far, 1 << len(w)) * (n - x)
        checked_n += 1

    xs = np.array(xs)
    res = {"words": n_words, "houses": houses, "loop_inside_0_r": inside, "loop_equals_r": equal,
           "fixed_house_range": [fixed_house_min, fixed_house_max], "loop_not_lowest_point": not_minimum,
           "loop_median": float(np.median(xs)), "loop_max": float(xs.max()), "loop_min": float(xs.min()),
           "composition_pairs": pairs, "variation_of_constants_numbers": checked_n,
           "variation_of_constants_steps": steps, "commutator_shift": "1/4"}
    print(f"A  {n_words} dropping words: road = 2-adic ball of the loop, landing road = 3-adic ball, "
          f"n = x + 2^e tau -> x + 3^s tau on {houses} houses")
    print(f"   loop strictly between 0 and the first house of its road: {inside} words; "
          f"equal to it: {equal}; fixed house in ({fixed_house_min:.6f}, {fixed_house_max:.6f}]")
    print(f"   loop is the lowest point of its own lap: {n_words - not_minimum} of {n_words}; "
          f"loops run from {xs.min():.4f} to {xs.max():.2f}, median {np.median(xs):.3f}")
    print(f"   composition law on {pairs} pairs; orbit = lap + multiplication on {checked_n} numbers, "
          f"{steps} steps; commutator of the two branches = translation by 1/4   [{time.time() - t0:.1f}s]")
    return res


# --------------------------------------------------------------------------- B
def all_words_integer_loops(L: int, q: int = 1):
    """Every word of 1..L letters whose loop is an integer.  Index bits = letters, first letter lowest."""
    c = np.zeros(1, dtype=np.int64)
    s = np.zeros(1, dtype=np.int64)
    hits = []
    total = 0
    for e in range(1, L + 1):
        c = np.concatenate([c, 3 * c + (1 << (e - 1))])
        s = np.concatenate([s, s + 1])
        D = (1 << e) - np.power(3, s)
        assert not np.any(D == 0)
        idx = np.nonzero((q * c) % D == 0)[0]
        total += len(c)
        for i in idx:
            word = tuple((int(i) >> k) & 1 for k in range(e))
            hits.append((e, int(s[i]), (q * int(c[i])) // int(D[i]), word))
    return hits, total


def is_primitive(word) -> bool:
    e = len(word)
    return not any(e % p == 0 and word == word[:p] * (e // p) for p in range(1, e))


def mobius(n: int) -> int:
    m, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            m = -m
        p += 1
    return -m if n > 1 else m


def necklaces(e: int, s: int) -> int:
    """Primitive necklaces with e beads, s of them odd."""
    g = math.gcd(e, s)
    tot = sum(mobius(d) * math.comb(e // d, s // d) for d in range(1, g + 1) if g % d == 0)
    assert tot % e == 0
    return tot // e


def convergents_log2_3(count: int):
    getcontext().prec = 120
    x = Fraction(str(Decimal(3).ln() / Decimal(2).ln()))
    cf, y = [], x
    for _ in range(count):
        a = y.numerator // y.denominator
        cf.append(a)
        y = y - a
        if y == 0:
            break
        y = 1 / y
    conv = [(1, 0)]                       # the formal convergent 1/0
    h0, h1, k0, k1 = 1, cf[0], 0, 1
    conv.append((h1, k1))
    semi = []
    for a in cf[1:]:
        for m in range(1, a):
            semi.append((h0 + m * h1, k0 + m * k1))
        h0, h1, k0, k1 = h1, a * h1 + h0, k1, a * k1 + k0
        conv.append((h1, k1))
    return cf, conv, semi


def part_b():
    t0 = time.time()
    L = 22
    hits, total = all_words_integer_loops(L)
    points = sorted({x for _, _, x, _ in hits})
    prim = [(e, s, x, w) for e, s, x, w in hits if is_primitive(w)]
    cells = {}
    for e, s, x, w in prim:
        cells.setdefault((e, s), []).append(x)
    known = {0, 1, 2, -1, -5, -7, -10, -17, -25, -37, -55, -82, -41, -61, -91, -136, -68, -34}
    assert set(points) == known, points
    assert {k: len(v) for k, v in cells.items()} == {(1, 0): 1, (1, 1): 1, (2, 1): 2, (3, 2): 3, (11, 7): 11}
    # every word of a unit cell has an integer loop; no other cell is a unit cell
    units = [(e, s) for e in range(1, 401) for s in range(0, e + 1) if abs((1 << e) - 3 ** s) == 1]
    assert units == [(1, 0), (1, 1), (2, 1), (3, 2)]
    for e, s in units:
        assert len(cells[(e, s)]) == math.comb(e, s)
    # the one accident
    e17, s17 = 11, 7
    D17 = (1 << e17) - 3 ** s17
    w17 = parity_word(-17, 11)
    c17 = affine(w17)[2]
    assert D17 == -139 and c17 % 139 == 0 and Fraction(c17, D17) == -17

    # necklace counts against brute force, then the counting heuristic
    for e in range(1, 13):
        seen = {}
        for i in range(1 << e):
            w = tuple((i >> k) & 1 for k in range(e))
            if is_primitive(w):
                key = min(w[k:] + w[:k] for k in range(e))
                seen.setdefault(sum(w), set()).add(key)
        for s in range(0, e + 1):
            assert len(seen.get(s, ())) == necklaces(e, s)

    # The counting heuristic.  A necklace of the cell (e, s) has an integer loop when the comma divides c,
    # one chance in |comma| if c were random.  Size alone rules most cells out: going once round an integer
    # cycle, 2^e / 3^s is the product of (1 + 1/(3x)) over its odd elements x, and the odd elements are
    # distinct odd integers of absolute value at least 3 (only the loops 1 and -1 contain a unit).
    def allowed_cells(e_max):
        rows = []
        logP = logQ = 0.0
        for s in range(1, e_max + 1):
            logP += math.log2(1 + 1 / (3 * (2 * s + 1)))
            logQ += math.log2(1 - 1 / (3 * (2 * s + 1)))
            e_mid = int(s * LOG2_3)
            for e in range(max(1, e_mid - 3), e_mid + 5):
                if e > e_max:
                    continue
                D = (1 << e) - 3 ** s
                gap = e - s * LOG2_3                      # log2 of 2^e / 3^s
                if abs(D) == 1 or not (logQ <= gap <= logP):
                    continue
                N = necklaces(e, s)
                rows.append((math.exp(math.log(N) - math.log(abs(D))), e, s, D, N))
        return rows

    def totals(rows, e_max):
        con = sum(f for f, e, s, D, N in rows if D > 0 and e <= e_max)
        exp_ = sum(f for f, e, s, D, N in rows if D < 0 and e <= e_max)
        return con, exp_

    rows_all = allowed_cells(700)
    con22, exp22 = totals(rows_all, 22)
    con_all, exp_all = totals(rows_all, 500)
    con_more, exp_more = totals(rows_all, 700)
    assert abs(con_all - con_more) < 1e-4 and abs(exp_all - exp_more) < 1e-4
    rows = sorted([r for r in rows_all if r[1] <= 22], reverse=True)
    allowed22 = {(e, s) for f, e, s, D, N in rows}
    # every integer loop found lies in a unit cell or in an allowed cell
    assert all(k in allowed22 or k in units for k in cells)
    top = [{"e": e, "s": s, "comma": D, "necklaces": N, "expected": f,
            "found": len(cells.get((e, s), [])) // e} for f, e, s, D, N in rows]

    cf, conv, semi = convergents_log2_3(12)
    cell_status = {}
    for (e, s) in [(1, 0), (1, 1), (2, 1), (3, 2), (11, 7), (8, 5), (19, 12)]:
        cell_status[f"{e},{s}"] = ("convergent" if (e, s) in conv else
                                   "intermediate fraction" if (e, s) in semi else "neither")
    assert [cell_status[k] for k in ["1,0", "1,1", "2,1", "3,2"]] == ["convergent"] * 4
    assert cell_status["11,7"] == "intermediate fraction"
    loops_table = []
    for name, y in [("0", 0), ("-1", -1), ("1, 2", 1), ("-5, -7, -10", -5), ("-17 and ten more", -17)]:
        # one lap from y
        w, x = [], y
        while True:
            w.append(x & 1)
            x = terras(x)
            if x == y:
                break
        e, s, c = affine(tuple(w))
        D = (1 << e) - 3 ** s
        loops_table.append({"loop": name, "word": "".join(map(str, w)), "e": e, "s": s, "comma": D, "c": c,
                            "ratio": f"{3 ** s}/{1 << e}", "odd_share": s / e,
                            "side": "contracting" if D > 0 else "expanding"})
        assert Fraction(c, D) == y

    res = {"max_length": L, "words_searched": total, "integer_loop_words": len(hits),
           "primitive_integer_loop_words": len(prim), "integer_loop_points": points,
           "cells": {f"{e},{s}": sorted(v) for (e, s), v in cells.items()},
           "unit_cells_e_up_to_400": units, "comma_of_11_7": D17, "c_of_minus_17": c17,
           "c_over_139": c17 // 139, "necklaces_11_7": necklaces(11, 7),
           "expected_accidents_len22": {"contracting": con22, "expanding": exp22},
           "expected_accidents_all": {"contracting": con_all, "expanding": exp_all},
           "allowed_cells_e_up_to_22": top, "cf_log2_3": cf, "convergents": conv[:9], "cell_status": cell_status,
           "loops": loops_table, "critical_odd_share": 1 / LOG2_3}
    print(f"B  {total} words of at most {L} steps: {len(hits)} have an integer loop, {len(prim)} of them primitive, "
          f"on {len(points)} points")
    print(f"   cells: { {k: len(v) for k, v in cells.items()} };  |2^e - 3^s| = 1 for e <= 400: {units}")
    print(f"   -17: comma {D17}, c = {c17} = 139 x {c17 // 139}; {necklaces(11, 7)} necklaces in the cell")
    print(f"   expected accidental integer loops, words up to {L} steps: contracting {con22:.3f}, expanding {exp22:.3f};"
          f" all lengths: contracting {con_all:.3f}, expanding {exp_all:.3f}; found up to {L} steps: 0 and 1")
    print("   cells not ruled out by size, e <= 22: " + "; ".join(
        f"({r['e']},{r['s']}) comma {r['comma']}, {r['necklaces']} necklaces -> {r['expected']:.3f}, found {r['found']}"
        for r in top))
    print(f"   log2(3) = {cf};  cells {cell_status}   [{time.time() - t0:.1f}s]")
    return res, cells, rows


# --------------------------------------------------------------------------- C
def part_c(points):
    t0 = time.time()
    # copying: n follows the loop point y for exactly v2(n - y) steps, and the difference is multiplied
    pairs = steps = 0
    for y in points:
        for n in range(1, 4097):
            if n == y:
                continue
            k = v2(n - y)
            a, b, s_so_far = n, y, 0
            for j in range(k):
                assert (a & 1) == (b & 1)
                assert a - b == Fraction(3 ** s_so_far, 1 << j) * (n - y)
                s_so_far += a & 1
                a, b = terras(a), terras(b)
                steps += 1
            assert (a & 1) != (b & 1)
            pairs += 1

    # the unit loops and the 2-adic angle
    angle = 0
    for n in range(3, 1 << 14, 2):
        sign, lam = log5(n)
        assert v2(n - sign) == 2 + v2(lam)
        angle += 1

    # lifting the exponent
    lte = 0
    for p in range(3, 200, 2):
        for k in range(1, 200):
            n = p ** k
            if k % 2:
                assert v2(n + 1) == v2(p + 1) and v2(n - 1) == v2(p - 1)
            else:
                assert v2(n - 1) == v2(p * p - 1) + v2(k) - 1
            lte += 1

    # leading class-3 drops = laps round the loop 1
    def leading_laps(n):
        laps = 0
        while n > 1:
            w, d = first_drop(n)
            if w != (1, 0):
                break
            laps += 1
            n = d
        return laps, n

    lap_numbers = 0
    for n in range(5, 100001, 4):
        laps, m = leading_laps(n)
        assert laps == v2(n - 1) // 2
        assert m == 1 + 3 ** laps * ((n - 1) >> (2 * laps))
        lap_numbers += 1
    power_cases = 0
    longest = (0, 0, 0)
    for p in range(3, 100, 2):
        for k in range(2, 258, 2):
            laps, _ = leading_laps(p ** k)
            assert laps == (v2(p * p - 1) + v2(k) - 1) // 2
            power_cases += 1
            if laps > longest[0]:
                longest = (laps, p, k)
    example = []
    for j in range(1, 11):
        n = 3 ** (1 << j)
        laps, m = leading_laps(n)
        example.append({"k": 1 << j, "copies_loop_1_steps": v2(n - 1), "laps": laps})
        assert v2(n - 1) == j + 2

    # the first numbers on the orbit of 27 and the loop points they copy
    ex27 = []
    n = 27
    for _ in range(8):
        best = max(points, key=lambda y: v2(n - y) if n != y else -1)
        ex27.append({"n": n, "copies": best, "steps": v2(n - best)})
        n = terras(n)
    share = sum(1 for n in range(1, 1 << 12) if max(v2(n - y) for y in points if y != n) >= 6) / ((1 << 12) - 1)

    res = {"copy_pairs": pairs, "copy_steps": steps, "angle_numbers": angle, "lte_cases": lte,
           "lap_numbers": lap_numbers, "even_power_cases": power_cases, "longest_even_power": longest,
           "powers_of_3": example, "orbit_of_27": ex27, "share_copying_6_steps": share}
    print(f"C  copying: {pairs} pairs (n, loop point), {steps} steps, the number of steps copied is the power of 2 "
          f"in n - y every time")
    print(f"   2 + power of 2 in the angle = steps copying the unit loop of the same sign: {angle} odd numbers")
    print(f"   lifting the exponent: {lte} cases; laps round the loop 1 = floor(v2(n - 1) / 2): {lap_numbers} numbers, "
          f"{power_cases} even powers, longest {longest[0]} laps at {longest[1]}^{longest[2]}")
    print("   27: " + ", ".join(f"{r['n']} copies {r['copies']} for {r['steps']}" for r in ex27)
          + f"; share of n < 4096 copying some loop point for 6 steps or more: {share:.3f}   [{time.time() - t0:.1f}s]")
    return res


# --------------------------------------------------------------------------- D
def prefix_loops(n: int, J: int, q: int = 1):
    """(j, numerator, comma, orbit value, odd steps) for j = 1..J; the loop is numerator / comma."""
    out = []
    c = s = 0
    m = n
    for j in range(1, J + 1):
        if m & 1:
            c = 3 * c + (1 << (j - 1))
            s += 1
        m = terras(m, q)
        out.append((j, q * c, (1 << j) - 3 ** s, m, s))
    return out


def part_d():
    t0 = time.time()
    # 3x + 1: the prefix loops tend to n at 2 and to the trivial loop at infinity
    cases = 0
    worst = 0.0
    for n in range(2, 2001):
        pl = prefix_loops(n, 400)
        for j, num, D, m, s in pl[:60]:
            # x - n = (num - n D) / D with D odd
            assert (num - n * D) % (1 << j) == 0
        j, num, D, m, s = pl[-1]
        assert m in (1, 2)
        x = Fraction(num, D)
        gap = abs(float(x - m))
        worst = max(worst, gap)
        assert gap < 1e-12
        # exact relation between the two limits
        assert x - m == Fraction(3 ** s, 1 << j) * (x - n)
        cases += 1
    pl27 = [(j, Fraction(num, D), m, s) for j, num, D, m, s in prefix_loops(27, 120)]
    first_pos = next(j for j, x, m, s in pl27 if x > 0)
    x59 = pl27[first_pos - 1][1]
    neg = sum(1 for j, x, m, s in pl27[:first_pos - 1] if x < 0)
    assert first_pos == 59 and neg == 58
    lo = min(float(x) for j, x, m, s in pl27[:58])
    hi = max(float(x) for j, x, m, s in pl27[:58])
    # 3x - 1: an orbit that ends on the expanding loop of 5 or 17: the prefix loops tend to n itself
    minus = []
    for n in (9, 33):
        j, num, D, m, s = prefix_loops(n, 4000, q=-1)[-1]
        x = Fraction(num, D)
        minus.append({"n": n, "ends_at": m, "gap_to_n": abs(float(x - n))})
        assert abs(float(x - n)) < 1e-6
    res = {"numbers": cases, "worst_gap_to_cycle_at_step_400": worst, "first_positive_prefix_loop_of_27": first_pos,
           "loop_of_27": float(x59), "loop_of_27_exact": f"{x59.numerator}/{x59.denominator}",
           "shortfall_27": float(x59) / 27, "range_of_27_prefix_loops_before_drop": [lo, hi], "minus": minus}
    print(f"D  prefix loops of every n from 2 to 2000: agree with n to j binary digits (first 60 prefixes), "
          f"and lie within {worst:.1e} of the cycle 1, 2 after 400 steps")
    print(f"   27: the first 58 prefix loops are negative (from {lo:.2f} to {hi:.4f}), the 59th is {float(x59):.4f}; "
          f"x/n = {float(x59) / 27:.3f}")
    print(f"   3x - 1: " + ", ".join(f"n = {r['n']} ends on {r['ends_at']}, prefix loops within {r['gap_to_n']:.1e} of n"
                                     for r in minus) + f"   [{time.time() - t0:.1f}s]")
    return res, pl27


# --------------------------------------------------------------------------- E
def part_e():
    t0 = time.time()
    checked = 0
    for n in range(3, 20001, 2):
        w, d = first_drop(n)
        e, s, c = affine(w)
        D = (1 << e) - 3 ** s
        x = Fraction(c, D)
        tau = (n - x) / (1 << e)
        # the Gaussian number of n: real part d, imaginary part n - d
        assert d == x + 3 ** s * tau and n - d == D * tau
        # where the circle sits in the pencil: a fraction x/n of the way from the class circle to the loop circle
        rho = Fraction(3 ** s, 1 << e)
        sigma = x / n
        assert Fraction(d, n) == rho + (1 - rho) * sigma
        # the turn away from the loop circle
        assert Fraction(n - d, d) == Fraction(D * tau) / (x + 3 ** s * tau)
        checked += 1
    turns = []
    for e, s in [(2, 1), (4, 2), (5, 3), (7, 4), (8, 5)]:
        D = (1 << e) - 3 ** s
        turns.append({"class": e + s, "e": e, "s": s, "comma": D,
                      "tan": f"{D}/{3 ** s}", "degrees": math.degrees(math.atan2(D, 3 ** s))})
    res = {"numbers": checked, "class_turns": turns}
    print(f"E  Gaussian number d + (n - d) i = x + tau (3^s + (2^e - 3^s) i), and d/n = rho + (1 - rho) x/n: "
          f"{checked} odd numbers")
    print("   turn of the class circle from the loop circle: "
          + ", ".join(f"class {t['class']}: tan = {t['tan']} ({t['degrees']:.1f} deg)" for t in turns)
          + f"   [{time.time() - t0:.1f}s]")
    return res


# --------------------------------------------------------------------------- F
def part_f(roads):
    t0 = time.time()
    hits, total = all_words_integer_loops(22, q=-1)
    points = sorted({x for _, _, x, _ in hits})
    plus = {0, 1, 2, -1, -5, -7, -10, -17, -25, -37, -55, -82, -41, -61, -91, -136, -68, -34}
    assert set(points) == {-y for y in plus}
    # dropping words are the same words; their loops are mirrored, so they are negative
    for R in roads[:500]:
        assert loop_of(R["word"], q=-1) == -loop_of(R["word"]) < 0
    # the positive integer loops of 3x - 1 are on the expanding side
    sides = {}
    for y in (1, 5, 17):
        w, x = [], y
        while True:
            w.append(x & 1)
            x = terras(x, -1)
            if x == y:
                break
        e, s, _ = affine(tuple(w))
        sides[y] = {"e": e, "s": s, "ratio": f"{3 ** s}/{1 << e}", "expanding": 3 ** s > (1 << e)}
        assert 3 ** s > (1 << e)
    res = {"integer_loop_points": points, "positive_loops": sides}
    print(f"F  3x - 1, words of at most 22 steps: integer loops at {points}")
    print(f"   = the mirror image of the 3x + 1 list; the positive ones are all expanding: {sides}   "
          f"[{time.time() - t0:.1f}s]")
    return res


# ---------------------------------------------------------------------- figure
def figure(roads, cells, rows, pl27, res_b):
    BLUE, ORANGE, AQUA = hstyle.BLUE, hstyle.ORANGE, hstyle.AQUA
    INK, INK2, GRID, AXIS = hstyle.INK, hstyle.INK2, hstyle.GRID, hstyle.AXIS
    fig = plt.figure(figsize=(14.5, 10.4))
    gs = fig.add_gridspec(2, 3, hspace=0.42, wspace=0.26)

    # (a) every word is a line, its loop is where the line meets the diagonal
    ax = fig.add_subplot(gs[0, 0])
    xx = np.array([-8.0, 4.0])
    ax.plot(xx, xx, color=AXIS, lw=1.2, zorder=1, label="diagonal: x comes back to itself")
    lines = [(1 / 2, 0, 0, BLUE), (3 / 4, 1 / 4, 1, BLUE), (3 / 2, 1 / 2, -1, ORANGE), (9 / 8, 5 / 8, -5, ORANGE)]
    for a, b, x0, col in lines:
        ax.plot(xx, a * xx + b, color=col, lw=1.6, zorder=2)
        ax.plot([x0], [x0], "o", ms=8, mfc="white", mec=INK, mew=1.4, zorder=4)
    arrow = dict(arrowstyle="-", color=INK2, lw=0.7)
    ax.annotate("loop 0\nword 0\nx / 2", (0, 0), (0.25, -6.3), color=INK, fontsize=9, ha="left", arrowprops=arrow)
    ax.annotate("loop 1\nword 10\n(3x + 1) / 4", (1, 1), (1.7, -2.9), color=INK, fontsize=9, ha="left",
                arrowprops=arrow)
    ax.annotate("loop −1\nword 1: (3x + 1) / 2", (-1, -1), (-7.6, 1.6), color=INK, fontsize=9, ha="left",
                arrowprops=arrow)
    ax.annotate("loop −5\nword 110: (9x + 5) / 8", (-5, -5), (-4.4, -7.9), color=INK, fontsize=9, ha="left",
                arrowprops=arrow)
    ax.plot([], [], color=BLUE, lw=1.6, label="pulls towards its loop (2^e > 3^s)")
    ax.plot([], [], color=ORANGE, lw=1.6, label="pushes away from its loop (3^s > 2^e)")
    ax.legend(loc="upper left", fontsize=8.5, frameon=False, bbox_to_anchor=(0.0, 1.0))
    ax.set_xlim(-8, 4)
    ax.set_ylim(-8.8, 8.4)
    ax.set_xlabel("x")
    ax.set_ylabel("where the word sends x")
    ax.set_title("(a) A word is a line; its loop is the crossing")
    ax.grid(True, color=GRID, lw=0.6)

    # (b) the orbit of 27 = the lap of its loop + a pure multiplication
    ax = fig.add_subplot(gs[0, 1])
    w, d = first_drop(27)
    x = loop_of(w)
    lap = run_word(x, w)
    orbit, mult = [27], [float(27 - x)]
    m, s_so_far = 27, 0
    for j, b in enumerate(w):
        m = terras(m)
        s_so_far += b
        orbit.append(m)
        mult.append(float(Fraction(3 ** s_so_far, 1 << (j + 1)) * (27 - x)))
    js = np.arange(len(orbit))
    ax.plot(js, orbit, color=INK, lw=1.3, label="orbit of 27 = blue + orange, exactly")
    ax.plot(js, [float(v) for v in lap], color=BLUE, lw=1.6, label=f"lap of its loop, from {float(x):.2f}")
    ax.plot(js, mult, color=ORANGE, lw=1.6, label="(27 − loop) × 3^s / 2^j, no + 1 anywhere")
    ax.set_yscale("log")
    ax.set_xlabel("steps j (one step = halve, or triple-add-one-halve)")
    ax.set_ylabel("value")
    ax.set_ylim(3, 60000)
    ax.legend(loc="upper left", fontsize=8.5, frameon=False)
    ax.set_title("(b) Orbit of 27 = loop + multiplication")
    ax.grid(True, color=GRID, lw=0.6)

    # (c) every road starts at its loop
    ax = fig.add_subplot(gs[0, 2])
    show = [((1, 0), BLUE, "class 3: road 1 + 4t, loop 1"), ((1, 1, 0, 0), ORANGE, "class 6: road 3 + 16t, loop 5/7"),
            ((1, 1, 0, 1, 0), AQUA, "class 8: roads 11 + 32t and 23 + 32t,\nloops 23/5 and 19/5"),
            ((1, 1, 1, 0, 0), AQUA, None)]
    for word, col, lab in show:
        e, s, c = affine(word)
        D = (1 << e) - 3 ** s
        xw = Fraction(c, D)
        r = next(R["r"] for R in roads if R["word"] == word)
        taus = [(r + (t << e) - xw) / (1 << e) for t in range(0, 14)]
        px = [float(xw + 3 ** s * t) for t in taus]
        py = [float(D * t) for t in taus]
        ax.plot([float(xw), 60], [0, float(D * (60 - xw) / 3 ** s)], color=col, lw=1.0, alpha=0.7, zorder=2)
        ax.plot(px, py, "o", ms=5.5, color=col, mec="white", mew=0.8, zorder=3, label=lab)
        ax.plot([float(xw)], [0], "o", ms=7, mfc="white", mec=INK, mew=1.3, zorder=4, clip_on=False)
    ax.plot([], [], "o", ms=7, mfc="white", mec=INK, mew=1.3, label="the loop of the road: where its line begins")
    for (px_, py_), txt, (tx, ty) in [((4, 1), "5 → 4", (4.7, 0.95)), ((2, 1), "3 → 2", (0.1, 1.75)),
                                      ((10, 1), "11 → 10", (10.7, 0.5)), ((20, 3), "23 → 20", (20.7, 2.5)),
                                      ((11, 8), "19 → 11", (11.7, 7.9)), ((25, 8), "33 → 25", (20.6, 8.25))]:
        ax.text(tx, ty, txt, color=INK2, fontsize=8.5, va="center")
    ax.set_xlim(-0.6, 28)
    ax.set_ylim(0, 12.4)
    ax.set_xlabel("where n lands, d")
    ax.set_ylabel("size of the drop, n − d")
    ax.legend(loc="upper left", fontsize=8.2, frameon=False, bbox_to_anchor=(0.0, 1.0))
    ax.set_title("(c) Every road starts at its loop")
    ax.grid(True, color=GRID, lw=0.6)

    # (d) which cells can hold whole-number loops
    ax = fig.add_subplot(gs[1, 0])
    E = 22
    ee = np.linspace(0, E + 0.5, 10)
    ax.plot(ee, ee / LOG2_3, color=AXIS, lw=1.2, ls="--", zorder=1)
    ax.text(22.6, 10.0, "2^e = 3^s", color=INK2, fontsize=8.5, ha="right")
    gx = [e for e in range(1, E + 1) for s in range(0, e + 1)]
    gy = [s for e in range(1, E + 1) for s in range(0, e + 1)]
    ax.scatter(gx, gy, s=3, color=AXIS, lw=0, zorder=1, label="cell ruled out by size alone")
    ax.scatter([e for f, e, s, D, N in rows], [s for f, e, s, D, N in rows], s=[900 * f for f, e, s, D, N in rows],
               color=BLUE, alpha=0.6, lw=0, zorder=2, label="cell left over: area = whole loops expected")
    ux = [(1, 0), (1, 1), (2, 1), (3, 2)]
    ax.scatter([e for e, s in ux], [s for e, s in ux], s=70, color=ORANGE, zorder=4, edgecolor="white", lw=0.8,
               label="comma ±1: every loop is whole")
    ax.scatter([11], [7], s=70, color=AQUA, zorder=4, edgecolor="white", lw=0.8, label="the cycle of −17")
    info = {(e, s): (D, N) for f, e, s, D, N in rows}
    ax.annotate(f"(11, 7): comma {info[(11, 7)][0]}\n{info[(11, 7)][1]} necklaces, one is whole".replace("-", "−"),
                (11, 7), (0.6, 9.3), color=INK, fontsize=8.5, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
    ax.annotate(f"(8, 5): comma {info[(8, 5)][0]}\n{info[(8, 5)][1]} necklaces, none whole", (8, 5), (10.6, 1.0),
                color=INK, fontsize=8.5, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
    ax.annotate(f"(19, 12): comma {info[(19, 12)][0]}\n{info[(19, 12)][1]} necklaces, none whole".replace("-", "−"),
                (19, 12), (0.6, 13.2), color=INK, fontsize=8.5, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.7))
    ax.set_xlim(0, E + 0.8)
    ax.set_ylim(-0.8, E + 0.8)
    ax.set_xlabel("steps in one lap, e")
    ax.set_ylabel("odd steps in one lap, s")
    ax.legend(loc="upper left", fontsize=8.2, frameon=False, bbox_to_anchor=(0.0, 1.0))
    ax.set_title("(d) Where a loop can be a whole number")
    ax.grid(True, color=GRID, lw=0.6)

    # (e) powers of 3 and the two unit loops
    ax = fig.add_subplot(gs[1, 1])
    ks = np.arange(1, 33)
    minus = [v2(3 ** int(k) + 1) if k % 2 else 0 for k in ks]
    plus_ = [v2(3 ** int(k) - 1) if k % 2 == 0 else 0 for k in ks]
    ax.bar(ks, minus, width=0.72, color=ORANGE, label="odd k: copies the loop −1, always 2 steps")
    ax.bar(ks, plus_, width=0.72, color=BLUE, label="even k: copies the loop 1, longer the more 2s in k")
    for k in (8, 16, 32):
        ax.text(k, v2(3 ** k - 1) + 0.15, f"3^{k}", ha="center", fontsize=8.5, color=INK)
    ax.set_xlim(0, 33)
    ax.set_ylim(0, 9.4)
    ax.set_xlabel("k")
    ax.set_ylabel("steps for which 3^k copies the loop")
    ax.legend(loc="upper left", fontsize=8.5, frameon=False)
    ax.set_title("(e) Powers of 3 and the loops 1 and −1")
    ax.grid(True, axis="y", color=GRID, lw=0.6)

    # (f) the prefix loops of 27
    ax = fig.add_subplot(gs[1, 2])
    JF = 112
    js = [j for j, x, m, s in pl27 if j <= JF]
    xv = [float(x) for j, x, m, s in pl27 if j <= JF]
    orb = [m for j, x, m, s in pl27 if j <= JF]
    ax.plot(js, orb, color=INK, lw=1.1, label="orbit of 27", zorder=2)
    neg = [(j, x) for j, x in zip(js, xv) if x < 0]
    pos = [(j, x) for j, x in zip(js, xv) if x > 0]
    ax.plot([j for j, x in neg], [x for j, x in neg], "o", ms=3.8, color=ORANGE, mec="white", mew=0.4,
            label="loop of the first j steps, when it pushes (below 0)", zorder=3)
    ax.plot([j for j, x in pos], [x for j, x in pos], "o", ms=3.8, color=BLUE, mec="white", mew=0.4,
            label="when it pulls (above 0)", zorder=3)
    ax.axhline(0, color=AXIS, lw=1.0, zorder=1)
    ax.axvline(59, color=AXIS, lw=1.0, ls="--", zorder=1)
    ax.text(60.5, 9000, "first drop: step 59", color=INK2, fontsize=8.5, ha="left", va="center")
    ax.text(111, 5.5, "the loops close in\non the cycle 1, 2", color=INK2, fontsize=8.5, ha="right", va="bottom")
    ax.set_yscale("symlog", linthresh=1.0, linscale=0.6)
    ax.set_ylim(-20000, 30000)
    ax.set_xlim(-2, JF + 2)
    ax.set_xlabel("steps j")
    ax.set_ylabel("value (log scale both ways from 0)")
    ax.legend(loc="lower left", fontsize=8.2, frameon=False, bbox_to_anchor=(0.0, 0.0))
    ax.set_title("(f) The loops of the prefixes of 27")
    ax.grid(True, color=GRID, lw=0.6)

    fig.suptitle("Drops built from loops", x=0.125, y=0.955, ha="left", fontsize=14, fontweight="bold",
                 color=INK)
    out = slib.RESULTS / "s14_drops_from_loops.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")


def main():
    t0 = time.time()
    roads = roads_upto(12)
    res_a = part_a(roads)
    res_b, cells, rows = part_b()
    res_c = part_c(res_b["integer_loop_points"])
    res_d, pl27 = part_d()
    res_e = part_e()
    res_f = part_f(roads)
    slib.save_json("s14_drops_from_loops", {"A": res_a, "B": res_b, "C": res_c, "D": res_d, "E": res_e, "F": res_f})
    figure(roads, cells, rows, pl27, res_b)
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
