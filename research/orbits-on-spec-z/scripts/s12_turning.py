"""S12. Turning: the stopping circles, the + 1 on the circle diagram, and the imaginary term.

Three suggestions from the author after S10.

  1. Look at the stopping circles of the Geometric Collatz Correspondence paper
     for the primes, in the light of S7.
  2. Perhaps adding 1 is not a shuffle but a rotation of the circle diagram.
  3. Perhaps the route of the powers is related to the imaginary term of the
     zeta function: a rotation, and a bridge between algebra and analysis.

A  The stopping circles.  The stopping point of n is the Gaussian integer
   z_n = (d - n) + d i, d the dropping destination.  The stopping circle is the
   one fixed circle C0 (diameter from 0 to 1) multiplied by z_n.  Along a road
   z_n moves in equal steps w = (3^s - 2^e) + 3^s i, and det(z_r, w) = c_w.
   For every odd n, |z_n|^2 = gcd(n, d)^2 times a product of primes 1 mod 4.

B  Adding 1 on the circle diagram.  On a fine enough arc of the diagram the map
   n -> odd part of n + 1 sends block i to block u i + const, with the odd
   number u = n / m, where n + 1 = 2^a m.  A rotation would need u = 1.
   For a whole dropping word the gear is u = 3^s n / (odd part of d).
   As a real number the same ratio is n / (n + Theta_w), which tends to 1.

C  The second circle and the zeta function.  At infinity the orbit turns by
   log2(3) of a turn per odd step, plus log2(1 + Theta_w / n).  A Dirichlet
   character of conductor a power of 2 turns by the 2-adic logarithm, n^(-it)
   turns by the real one, and the Euler factor of p is the sum over the route
   of the powers of p.

E  The -1 test.  The whole of D holds for 3x - 1 as well, where 5 and 17 never
   drop.  So D cannot be turned into "every power drops" by an argument that
   does not tell + 1 from - 1.

D  What S7 gives towards a proof.  Almost every odd power of q drops: the share
   of exponents not dropped by depth e is the share of the district not dropped,
   exactly on full periods.  And the limit of that: a power q^k is tested by
   about log2(k) of its digits.

Run:  python scripts/s12_turning.py      (about a minute)
"""
from __future__ import annotations

import cmath
import math
import sys
import time
from collections import Counter
from fractions import Fraction

import numpy as np

import slib
from slib import hstyle
from s10_addresses import address, exp5, log5, roads_upto, sieve, v2

plt = hstyle.plt
hstyle.apply()

LOG2_3 = math.log2(3)


def stopping_point(n: int):
    d = address(n)["dest"]
    return d - n, d


# --------------------------------------------------------------------------- A
def part_a():
    print("A  the stopping circles", flush=True)
    # 1. the paper's Table 7 (class 3, n = 5, 9, ..., 33)
    printed = {5: (-0.5, 2, 4.25), 9: (-1, 3.5, 13.25), 13: (-1.5, 5, 27.25), 17: (-2, 6.5, 46.25),
               21: (-2.5, 8, 70.25), 25: (-3, 9.5, 99.25), 29: (-3.5, 11, 133.25), 33: (-5, 12.5, 172.25)}
    table, mism = [], []
    for n, (cx, cy, r2) in printed.items():
        x, y = stopping_point(n)
        mine = (x / 2, y / 2, (x * x + y * y) / 4)
        table.append({"n": n, "centre": mine[:2], "r2": mine[2]})
        if mine != (cx, cy, r2):
            mism.append((n, (cx, cy, r2), mine))
    print("   Table 7 of the paper: 8 circles recomputed; differences:", mism)
    assert [m[0] for m in mism] == [33]                     # the known misprint: centre x is -4, printed 5
    # 2. the circle is C0 multiplied by z_n: w = z / (1 + i tau) lies on it, for rational tau (exact)
    for n in (3, 5, 27, 311, 104723):
        x, y = stopping_point(n)
        for tau in (Fraction(0), Fraction(1), Fraction(-3, 7), Fraction(22, 5)):
            den = 1 + tau * tau                              # z / (1 + i tau) = z (1 - i tau) / (1 + tau^2)
            wx, wy = (x + y * tau) / den, (y - x * tau) / den
            assert (wx - Fraction(x, 2)) ** 2 + (wy - Fraction(y, 2)) ** 2 == Fraction(x * x + y * y, 4)
    print("   circle of n = z_n times the circle on the diameter [0, 1]: exact for 5 numbers, 4 points each")
    # 3. along a road: equal steps, and the determinant is the constant of the word
    roads = roads_upto(9)
    checked = 0
    for R in roads:
        e, s, r, c = R["e"], R["s"], R["r"], R["c"]
        wx, wy = 3 ** s - 2 ** e, 3 ** s
        zr = (R["d0"] - r, R["d0"])
        assert zr[0] * wy - zr[1] * wx == c
        for t in (1, 2, 17, 50):
            x, y = stopping_point(r + (t << e))
            assert (x, y) == (zr[0] + t * wx, zr[1] + t * wy)
            checked += 1
    print(f"   {len(roads)} roads: z = z_r + t w with w = (3^s - 2^e) + 3^s i, and det(z_r, w) = c_w ({checked} houses checked)")
    # 3b. so the squared diameter along a road is a quadratic A t^2 + 2 B t + C with B^2 - A C = -c_w^2
    for R in roads:
        e, s, r, c = R["e"], R["s"], R["r"], R["c"]
        wx, wy = 3 ** s - 2 ** e, 3 ** s
        zx, zy = R["d0"] - r, R["d0"]
        A_, B_, C_ = wx * wx + wy * wy, zx * wx + zy * wy, zx * zx + zy * zy
        assert B_ * B_ - A_ * C_ == -c * c
        for t in (3, 11):
            x, y = stopping_point(r + (t << e))
            assert x * x + y * y == A_ * t * t + 2 * B_ * t + C_
    print("   squared diameter along a road = A t^2 + 2 B t + C with B^2 - A C = -c_w^2 (all roads); road 1 + 4t: 10 t^2 + 6 t + 1")
    # 3c. the pencil: the circle of n passes through 0 and (-n/2, n/2), whatever d is
    for n in range(3, 20001, 2):
        x, y = stopping_point(n)
        assert y - x == n                                                    # z_n lies on the line y = x + n
        assert Fraction(-n, 2) * (x - Fraction(-n, 2)) + Fraction(n, 2) * (y - Fraction(n, 2)) == 0   # right angle at (-n/2, n/2)
    print("   every stopping circle of n passes through 0 and (-n/2, n/2): exact for all odd n below 20001")
    # 4. the norm: |z_n|^2 = gcd(n, d)^2 * (primes 1 mod 4)
    P = 200_000
    is_p = sieve(P)
    odd = np.arange(3, P, 2)
    X = np.empty(len(odd), dtype=np.int64)
    Y = np.empty(len(odd), dtype=np.int64)
    for j, n in enumerate(odd):
        X[j], Y[j] = stopping_point(int(n))
    G = np.gcd(odd, Y)
    N = (X // G) ** 2 + (Y // G) ** 2
    assert np.all(N % 2 == 1)
    lim = int(math.isqrt(int(N.max()))) + 1
    small = sieve(lim)
    bad = 0
    for ell in np.nonzero(small)[0]:
        if ell % 4 == 3:
            bad += int(np.count_nonzero(N % ell == 0))
    prime_mask = is_p[odd]
    n_primes = int(prime_mask.sum())
    assert np.all(G[prime_mask] == 1)
    coprime = int(np.count_nonzero(G == 1))
    print(f"   all {len(odd)} odd n below {P}: |z_n|^2 / gcd(n, d)^2 is odd and has no prime factor 3 mod 4 (violations {bad})")
    print(f"   gcd(n, d) = 1 for {coprime} of them, including all {n_primes} primes")
    assert bad == 0
    # how often is |z_p|^2 itself prime?
    def is_prime_big(m: int) -> bool:
        if m < 2:
            return False
        for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if m % q == 0:
                return m == q
        dd, r = m - 1, 0
        while dd % 2 == 0:
            dd //= 2
            r += 1
        for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            x = pow(a, dd, m)
            if x in (1, m - 1):
                continue
            for _ in range(r - 1):
                x = x * x % m
                if x == m - 1:
                    break
            else:
                return False
        return True
    idx_p = np.nonzero(prime_mask)[0]
    norm_prime = sum(is_prime_big(int(N[j])) for j in idx_p)
    idx_c = np.nonzero(~prime_mask & (G == 1))[0]
    norm_prime_c = sum(is_prime_big(int(N[j])) for j in idx_c)
    print(f"   |z_n|^2 is itself prime for {norm_prime} of the {n_primes} primes ({100 * norm_prime / n_primes:.1f}%)"
          f" and for {norm_prime_c} of {len(idx_c)} composites with gcd 1 ({100 * norm_prime_c / len(idx_c):.1f}%)")
    # z_p^2 = (x^2 - y^2) + 2xy i is a primitive Pythagorean triple with hypotenuse |z_p|^2, for every prime p
    Xp, Yp = X[prime_mask], Y[prime_mask]
    assert np.all(np.gcd(Xp * Xp - Yp * Yp, 2 * Xp * Yp) == 1)
    print(f"   for all {n_primes} primes the triple (x^2 - y^2, 2xy, x^2 + y^2) is primitive; p = 5 gives (15, 8, 17)")
    # a multiple of 5 with gcd(n, d) = 1 never has 5 | N (N = 2 d^2 mod 5); the other n do in about half the cases
    m5 = (odd % 5 == 0) & (G == 1)
    n5 = (odd % 5 != 0) & (G == 1)
    assert not np.any(N[m5] % 5 == 0)
    share5 = float(np.mean(N[n5] % 5 == 0))
    print(f"   5 divides |z_n|^2 for none of the {int(m5.sum())} multiples of 5 with gcd 1, and for {100 * share5:.1f}% of the other n with gcd 1")
    first = [(int(odd[j]), int(X[j]), int(Y[j]), int(N[j])) for j in idx_p[:10]]
    print("   first primes (p, x, y, x^2 + y^2):", first)
    # 5. the directions of the classes: slope of the line of a class, and the mantissa of 3^s
    dirs = []
    for s in range(1, 13):
        e = (3 ** s).bit_length()
        rho = Fraction(3 ** s, 2 ** e)
        assert abs(float(rho) - 2 ** ((s * LOG2_3) % 1 - 1)) < 1e-12
        dirs.append({"s": s, "e": e, "class": e + s, "rho": float(rho), "slope": float(-rho / (1 - rho))})
    print("   class slopes -3^s / (2^e - 3^s):", [round(d["slope"], 3) for d in dirs[:8]])
    return {"table7": table, "table7_misprint_at": 33, "roads_checked": len(roads), "houses_checked": checked,
            "odd_n_checked": len(odd), "violations": bad, "gcd_one": coprime, "primes": n_primes,
            "norm_prime_among_primes": norm_prime, "norm_prime_among_coprime_composites": norm_prime_c,
            "coprime_composites": len(idx_c), "first_primes": first, "class_directions": dirs}


# --------------------------------------------------------------------------- B
def part_b():
    print("B  adding 1 on the circle diagram", flush=True)
    rng = np.random.default_rng(12)
    D = 5
    M = 1 << D
    # 1. n -> odd part of n + 1
    fails = 0
    gears = Counter()
    examples = []
    for trial in range(2000):
        n0 = int(rng.integers(1, 1 << 48)) * 4 + 3
        a = v2(n0 + 1)
        Jd = a + D + 2
        DIG = Jd + D + 30
        lam0 = log5(n0, DIG)[1]
        out = []
        for i in range(M):
            n = exp5(-1, lam0 + (i << Jd), DIG)
            assert v2(n + 1) == a
            m = ((n + 1) >> a) % (1 << (DIG + 2 - a))
            out.append(log5(m, DIG - a))
        base = out[0][1]
        mod = 1 << (DIG - a)
        idx = [(((mu - base) % mod) >> (Jd - a)) % M for _, mu in out]
        low = all(((mu - base) % mod) % (1 << (Jd - a)) == 0 for _, mu in out)
        m0 = (n0 + 1) >> a
        u = (n0 * pow(m0, -1, M)) % M
        ok = low and len({sg for sg, _ in out}) == 1 and all(idx[i] == (u * i) % M for i in range(M))
        fails += not ok
        gears[u] += 1
        if len(examples) < 3 and u in (1, 7, 11) and u not in [ex["u"] for ex in examples]:
            examples.append({"n0": n0, "a": a, "u": u, "idx": idx})
    print(f"   n -> odd part of n + 1 on 32 neighbouring blocks: block i goes to u i + const with u = n / m mod 32, failures {fails} of 2000")
    assert fails == 0
    rot = gears[1]
    examples.sort(key=lambda ex: ex["u"])
    print(f"   the gear is 1 (a pure rotation of the 32 blocks) in {rot} of 2000 cases; chance for a random odd residue is 1/16 = 125")
    # 1b. the same for numbers that are 1 mod 4 (a = 1), with their own random numbers
    rng1 = np.random.default_rng(121)
    fails1 = 0
    for trial in range(2000):
        n0 = int(rng1.integers(1, 1 << 48)) * 4 + 1
        sg0, lam0 = log5(n0, 2 * D + 40)
        a = v2(n0 + 1)
        Jd = a + D + 2
        DIG = Jd + D + 30
        lam0 = log5(n0, DIG)[1]
        out = []
        for i in range(M):
            n = exp5(sg0, lam0 + (i << Jd), DIG)
            assert v2(n + 1) == a == 1
            m = ((n + 1) >> a) % (1 << (DIG + 2 - a))
            out.append(log5(m, DIG - a))
        base = out[0][1]
        mod = 1 << (DIG - a)
        idx = [(((mu - base) % mod) >> (Jd - a)) % M for _, mu in out]
        u = (n0 * pow((n0 + 1) >> a, -1, M)) % M
        fails1 += not (len({sg for sg, _ in out}) == 1 and all(idx[i] == (u * i) % M for i in range(M)))
    print(f"   the same for numbers that are 1 mod 4: failures {fails1} of 2000")
    assert fails1 == 0
    # 2. a whole dropping word: gear 3^s n / (odd part of d)
    fails_w = used = 0
    for _ in range(4000):
        n0 = int(rng.integers(1, 1 << 48)) * 4 + 3
        ad = address(n0)
        e, s, d0 = ad["e"], ad["s"], ad["dest"]
        v = v2(d0)
        if e + v > 40:
            continue
        used += 1
        c = slib.word_data(ad["word"])["c"]
        Jd = e + v + D + 2
        DIG = Jd + D + 30
        lam0 = log5(n0, DIG)[1]
        out = []
        for i in range(M):
            n = exp5(-1, lam0 + (i << Jd), DIG)
            d = ((3 ** s * n + c) % (1 << (DIG + 2))) >> e
            assert v2(d) == v
            out.append(log5((d >> v) % (1 << (DIG + 2 - e - v)), DIG - e - v))
        base = out[0][1]
        mod = 1 << (DIG - e - v)
        idx = [(((mu - base) % mod) >> (Jd - e - v)) % M for _, mu in out]
        u = (3 ** s * n0 * pow(d0 >> v, -1, M)) % M
        ok = len({sg for sg, _ in out}) == 1 and all(idx[i] == (u * i) % M for i in range(M))
        fails_w += not ok
    print(f"   a whole dropping word: block i goes to u i + const with u = 3^s n / (odd part of d) mod 32, failures {fails_w} of {used}")
    assert fails_w == 0
    # 3. the same ratio at infinity: d log d / d log n = n / (n + Theta), and the turn of the mantissa
    worst = 0.0
    turns = []
    for _ in range(2000):
        n0 = int(rng.integers(1 << 20, 1 << 40)) * 2 + 1
        ad = address(n0)
        e, s = ad["e"], ad["s"]
        c = slib.word_data(ad["word"])["c"]
        theta = Fraction(c, 3 ** s)
        lhs = math.log2(ad["dest"]) - math.log2(n0)
        rhs = s * LOG2_3 - e + math.log2(1 + float(theta) / n0)
        worst = max(worst, abs(lhs - rhs))
        turns.append(math.log2(1 + float(theta) / n0))
    print(f"   log2(d) - log2(n) = s log2(3) - e + log2(1 + Theta / n): 2000 numbers of 21 to 41 bits, largest error {worst:.1e}")
    print(f"   the part that is not a rotation, log2(1 + Theta / n): median {np.median(turns):.2e} of a turn")
    assert worst < 1e-9
    # 4. how far + 1 is from a rotation, at the two places
    two_sizes = [{"n": n, "at_infinity": 1 / (n + 1), "at_2": 2 ** v2(n + 1)} for n in range(3, 132, 4)]
    return {"plus_one_failures": fails, "plus_one_trials": 2000, "plus_one_failures_1_mod_4": fails1, "pure_rotations": rot, "word_failures": fails_w,
            "word_trials": used, "mantissa_identity_worst_error": worst,
            "median_non_rotation_turn": float(np.median(turns)), "examples": examples, "two_sizes": two_sizes}


# --------------------------------------------------------------------------- C
def chi_table(j: int, c: int, delta: int):
    """The character n -> sign^delta * exp(2 pi i c lam(n) / 2^j) of the odd residues modulo 2^(j+2)."""
    Mod = 1 << (j + 2)
    tab = np.zeros(Mod, dtype=complex)
    for n in range(1, Mod, 2):
        sg, lam = log5(n, j)
        tab[n] = (sg ** delta) * cmath.exp(2j * math.pi * c * lam / (1 << j))
    return tab


def part_c():
    print("C  the second circle and the zeta function", flush=True)
    # 1. these are the Dirichlet characters modulo 2^(j+2)
    j = 4
    Mod = 1 << (j + 2)
    count = 0
    for c in range(1 << j):
        for delta in (0, 1):
            tab = chi_table(j, c, delta)
            for m in range(1, Mod, 2):
                for n in (3, 5, 7, 23, 63):
                    assert abs(tab[(m * n) % Mod] - tab[m] * tab[n]) < 1e-12
            count += 1
    print(f"   sign^delta * exp(2 pi i c lam / 16): {count} multiplicative functions of period {Mod}, i.e. all phi({Mod}) = {Mod // 2} Dirichlet characters")
    assert count == Mod // 2
    # 2. S7 is their orthogonality along the route of the powers
    zero = nonzero = 0
    for p in (3, 7, 11, 23, 31, 47, 127):
        for c in range(1 << j):
            for delta in (0, 1):
                tab = chi_table(j, c, delta)
                tot = sum(tab[pow(p, k, Mod)] for k in range(1, 2 * (1 << j), 2))      # one full period of odd k
                chi_p2 = tab[pow(p, 2, Mod)]
                if abs(chi_p2 - 1) < 1e-9:
                    nonzero += 1
                    assert abs(abs(tot) - (1 << j)) < 1e-9
                else:
                    zero += 1
                    assert abs(tot) < 1e-9
    print(f"   sum of chi(p^k) over a period of odd k: zero in {zero} cases, full in the {nonzero} cases with chi(p^2) = 1")
    # 3. the Euler factor is the sum over the route; the product of the factors is L(s, chi)
    tab = chi_table(2, 1, 1)                                  # a primitive character modulo 16
    s = complex(2.0, 3.0)
    Nmax = 1_000_000
    n = np.arange(1, Nmax)
    series = np.sum(tab[n % 16] * np.exp(-s * np.log(n)))
    is_p = sieve(Nmax)
    ps = np.nonzero(is_p)[0]
    prod = np.prod(1.0 / (1.0 - tab[ps % 16] * np.exp(-s * np.log(ps))))
    route3 = sum((tab[3] * 3 ** (-s)) ** k for k in range(0, 80))
    factor3 = 1.0 / (1.0 - tab[3] * 3 ** (-s))
    print(f"   L(2 + 3i, chi mod 16): series {series:.8f}, product over primes {prod:.8f}, difference {abs(series - prod):.1e}")
    print(f"   Euler factor at 3 = sum over the powers of 3: difference {abs(route3 - factor3):.1e}")
    assert abs(series - prod) < 1e-5 and abs(route3 - factor3) < 1e-12
    # the angle of the k-th term: k * (angle of chi(3) - t ln 3)
    ang_chi = cmath.phase(tab[3])
    step = (ang_chi - s.imag * math.log(3)) / (2 * math.pi)
    print(f"   the k-th term of that sum turns by k * ({ang_chi / (2 * math.pi):+.4f} from the character, {-s.imag * math.log(3) / (2 * math.pi):+.4f} from t) turns = k * {step:+.4f}")
    # spiral data for the figure (sigma = 0.5 so that it is visible)
    s2 = complex(0.5, 3.0)
    terms = [(tab[3] * 3 ** (-s2)) ** k for k in range(0, 14)]
    # 4. the orbit on the circle at infinity: one odd step turns the mantissa by log2(3), up to log2(1 + 1/(3n))
    n0 = 27
    x, odd_steps, halvings, corr = n0, 0, 0, 0.0
    track = []
    while x != 1:
        if x & 1:
            corr += math.log2(1 + 1 / (3 * x))
            x = (3 * x + 1) // 2
            odd_steps += 1
            halvings += 1
        else:
            x //= 2
            halvings += 1
        resid = math.log2(x) - math.log2(n0) - odd_steps * LOG2_3 + halvings
        assert abs(resid - corr) < 1e-9
        track.append((odd_steps, corr))
    print(f"   orbit of 27 down to 1: {odd_steps} odd steps, each a turn of log2(3); all the + 1 together add {corr:.4f} of a turn")
    return {"characters": count, "orthogonality_zero": zero, "orthogonality_full": nonzero,
            "L_series": [series.real, series.imag], "L_product": [prod.real, prod.imag],
            "route_step_turns": step, "orbit27_total_correction": corr, "orbit27_odd_steps": odd_steps}, terms, track


# --------------------------------------------------------------------------- D
def surviving_share(a: int, e_max: int):
    """share[e] = share of district a whose orbit has not dropped after e steps."""
    # words: a odd steps, one halving, then free; alive while 3^s > 2^j
    counts = {a: 1} if 3 ** a > 2 ** (a + 1) else {}
    share = {a + 1: Fraction(sum(counts.values()), 1)}
    for jstep in range(a + 2, e_max + 1):
        new = Counter()
        for s, cnt in counts.items():
            if 3 ** s > 2 ** jstep:
                new[s] += cnt                      # a halving, still above
            new[s + 1] += cnt                      # an odd step never drops
        counts = new
        share[jstep] = Fraction(sum(counts.values()), 2 ** (jstep - a - 1))
    return share


def part_d():
    print("D  what the even filling gives towards a proof", flush=True)
    a = 2
    share = surviving_share(a, 400)
    # exact on full periods: the odd powers of 3 with k < 2^16
    m = 16
    MOD = 1 << 260
    x = 3
    e_of = []
    late = 0
    for _ in range(1 << (m - 1)):
        y, e, s = x, 0, 0
        while e < 250:
            if y & 1:
                y, s = (3 * y + 1) >> 1, s + 1
            else:
                y >>= 1
            e += 1
            if 3 ** s < 2 ** e:
                break
        else:
            late += 1
            e = 10 ** 6
        e_of.append(e)
        x = x * 9 % MOD
    e_arr = np.array(e_of)
    exact = 0
    for e in range(a + 1, m + a + 1):
        alive = int(np.count_nonzero(e_arr > e))
        assert Fraction(alive, 1 << (m - 1)) == share[e], (e, alive)
        exact += 1
    print(f"   odd k below 2^{m}: the share of 3^k not dropped after e steps equals the share of district 2, exactly, for e = {a + 1}..{m + a} ({exact} depths)")
    beyond = int(np.count_nonzero(e_arr > m + a))
    print(f"   exponents whose word is longer than the {m + a} steps that the count covers: {beyond} of {1 << (m - 1)}"
          f" (= share {float(share[m + a]):.4f}); every one of them drops all the same")
    rate = math.log2(float(share[200]) / float(share[400])) / 200
    th_ = 1 / LOG2_3
    eta = 1 + th_ * math.log2(th_) + (1 - th_) * math.log2(1 - th_)
    print(f"   the share falls like 2^(-{rate:.3f} e) between depth 200 and 400 (limit rate 1 - H(1 / log2 3) = {eta:.4f})")
    # the top digits of 3^k come from the real rotation, the bottom digits from the 2-adic one
    worst_top = 0.0
    xx = 3
    for kk in range(1, 4000, 2):
        L = xx.bit_length()
        mant = (xx >> (L - 60)) / 2 ** 59 if L > 60 else xx / 2 ** (L - 1)
        worst_top = max(worst_top, abs(mant - 2 ** ((kk * LOG2_3) % 1)))
        xx *= 9
    lam3 = log5(3, 14)[1]
    bottom_ok = all(exp5(-1, (kk * lam3) % (1 << 14), 14) == pow(3, kk, 1 << 16) for kk in range(1, 4000, 2))
    print(f"   3^k for odd k < 4000: leading digits = 2^frac(k log2 3) (largest error {worst_top:.1e}); last 16 digits = -5^(k lam(3)): {bottom_ok}")
    assert worst_top < 1e-9 and bottom_ok
    rows = [{"e": e, "share": float(share[e])} for e in (8, 16, 32, 64, 100, 200, 400)]
    for r in rows:
        print(f"      depth {r['e']:>3}: share not yet dropped {r['share']:.3e}")
    # how much of a power is tested
    kmax = int(np.argmax(np.where(e_arr < 10 ** 6, e_arr, 0)))
    print(f"   among those {1 << (m - 1)} powers: longest dropping word {int(e_arr[kmax])} steps, at k = {2 * kmax + 1},"
          f" a number of {int((2 * kmax + 1) * LOG2_3) + 1} binary digits; not dropped within 250 steps: {late}")
    med = float(np.median(e_arr))
    bits_needed = [int(e) for e in np.percentile(e_arr, [50, 90, 99, 100])]
    print(f"   steps needed (= binary digits of 3^k read): median {med:.0f}, 90% {bits_needed[1]}, 99% {bits_needed[2]}, max {bits_needed[3]};"
          f" the largest of these powers has {int(((1 << m) - 1) * LOG2_3) + 1} digits")
    return {"exact_depths": exact, "beyond_exact_range": beyond, "decay_rate": rate, "limit_rate": eta, "survival": rows, "longest_word": int(e_arr[kmax]), "longest_at_k": 2 * kmax + 1,
            "late": late, "percentiles_steps": bits_needed, "digits_of_largest_power": int(((1 << m) - 1) * LOG2_3) + 1}


# --------------------------------------------------------------------------- E
def part_e():
    """The same count for 3x - 1, where the conclusion "every power drops" is false."""
    print("E  the -1 test: the same theorem for 3x - 1", flush=True)
    q, a, m = 5, 2, 12                                   # 5 - 1 = 2^2; in 3x - 1 the district is the power of 2 in n - 1
    MOD = 1 << 400
    # share of the district {n = 5 mod 8} not dropped after e steps of the 3x - 1 map, from its residues
    def not_dropped_by(n, e_max):
        y, s_, out = n, 0, []
        alive = True
        for j in range(1, e_max + 1):
            if y & 1:
                y, s_ = (3 * y - 1) >> 1, s_ + 1
            else:
                y >>= 1
            if alive and 3 ** s_ < 2 ** j:
                alive = False
            out.append(alive)
        return out
    E_MAX = m + a
    district = [r for r in range(5, 1 << E_MAX, 8)]
    d_alive = np.array([not_dropped_by(r, E_MAX) for r in district]).mean(axis=0)
    powers, x = [], q
    for _ in range(1 << (m - 1)):
        powers.append(x)
        x = x * q * q % MOD
    assert sorted(pw % (1 << E_MAX) for pw in powers) == district          # the even filling, for 3x - 1
    p_alive = np.array([not_dropped_by(pw, E_MAX) for pw in powers]).mean(axis=0)
    assert np.array_equal(d_alive, p_alive)
    print(f"   3x - 1, powers of 5: the {len(powers)} odd powers fill the district 5 mod 8 evenly, and the shares not dropped agree exactly at depths 1..{E_MAX}")
    never = [2 * i + 1 for i, pw in enumerate(powers) if not_dropped_by(pw, 380)[-1]]
    print(f"   odd k below 2^{m} for which 5^k has not dropped after 380 steps of 3x - 1: {never}  (5 is on the cycle 5, 7, 10)")
    assert never == [1]
    never17 = []
    x = 17
    for i in range(1 << 9):
        if not_dropped_by(x, 380)[-1]:
            never17.append(2 * i + 1)
        x = x * 289 % MOD
    print(f"   the same for 17^k, odd k below 2^10: {never17}  (17 is on the second cycle)")
    assert never17 == [1]
    return {"depths_exact": E_MAX, "never_dropping_powers_of_5": never, "never_dropping_powers_of_17": never17}


# ------------------------------------------------------------------------ figure
def figure(res, terms, track):
    BLUE, ORANGE, AQUA = hstyle.BLUE, hstyle.ORANGE, hstyle.AQUA
    GREY = "#9aa3ad"
    fig = plt.figure(figsize=(14.5, 10.2))
    gs = fig.add_gridspec(2, 3, hspace=0.52, wspace=0.27)
    th = np.linspace(0, 2 * np.pi, 400)
    is_p = sieve(1000)

    # (a) the stopping circles of the road 1 + 4t (the paper's figure 8)
    ax = fig.add_subplot(gs[0, 0])
    for n in range(5, 34, 4):
        x, y = stopping_point(n)
        r = math.hypot(x, y) / 2
        col = BLUE if is_p[n] else GREY
        ax.plot(x / 2 + r * np.cos(th), y / 2 + r * np.sin(th), color=col, lw=1.3)
        ax.plot([x], [y], "o", color=col, ms=4)
        ax.text(x - 0.6, y + 0.5, str(n), fontsize=8, ha="right", color="#333")
    xs = np.array([stopping_point(n)[0] for n in range(5, 34, 4)])
    ys = np.array([stopping_point(n)[1] for n in range(5, 34, 4)])
    ax.plot(xs / 2, ys / 2, "-", color="#555", lw=0.8)
    ax.plot(xs / 2, ys / 2, ".", color="#555", ms=4)
    ax.plot([0], [0], "o", color="#191919", ms=4)
    ax.set_aspect("equal")
    ax.set_title("(a) Stopping circles of the road 1 + 4t", loc="left")
    ax.set_xlabel("x = d − n")
    ax.set_ylabel("y = d")
    from matplotlib.lines import Line2D
    ax.plot([-17, 0], [17, 0], "--", color=ORANGE, lw=1.0)
    ax.plot([-n / 2 for n in range(5, 34, 4)], [n / 2 for n in range(5, 34, 4)], "s", color=ORANGE, ms=3)
    ax.legend(handles=[Line2D([], [], color=BLUE, lw=1.5, label="n prime"), Line2D([], [], color=GREY, lw=1.5, label="n composite"),
                       Line2D([], [], color="#555", lw=0.8, marker=".", label="centres: equal steps"),
                       Line2D([], [], color=ORANGE, lw=1.0, ls="--", marker="s", ms=3, label="second common point (−n/2, n/2)")],
              loc="upper left", bbox_to_anchor=(-0.02, -0.14), ncol=2, frameon=False, fontsize=8.5)

    # (b) the circles of the odd powers of 3, each divided by 3^k
    ax = fig.add_subplot(gs[0, 1])
    cls = Counter()
    beta = {}
    x3 = 3
    for k in range(1, 512, 2):
        ad = address(x3)
        key = (ad["e"], ad["s"])
        cls[key] += 1
        beta[key] = ((ad["dest"] - x3) / x3, ad["dest"] / x3)
        x3 *= 9
    top = cls.most_common(6)
    top_sorted = sorted(top, key=lambda kc: -(3 ** kc[0][1] / 2 ** kc[0][0]))
    for row, (key, cnt) in enumerate(top_sorted):
        bx, by = 3 ** key[1] / 2 ** key[0] - 1, 3 ** key[1] / 2 ** key[0]
        r = math.hypot(bx, by) / 2
        ax.plot(bx / 2 + r * np.cos(th), by / 2 + r * np.sin(th), color=BLUE, lw=0.6 + 5 * cnt / 256)
        ax.plot([bx], [by], "o", color=BLUE, ms=3.5)
        ty = 1.0 - 0.115 * row
        ax.plot([bx, 0.52], [by, ty], "-", color="#b5bcc4", lw=0.6)
        ax.text(0.54, ty, f"class {key[0] + key[1]}: {cnt} powers", fontsize=8, color="#333", va="center")
    ax.plot([-0.5, 0], [0.5, 1], "--", color="#555", lw=0.8)
    ax.plot([0], [0], "o", color="#191919", ms=4)
    ax.plot([-0.5], [0.5], "s", color=ORANGE, ms=5)
    ax.text(-0.53, 0.5, "(−½, ½)", fontsize=8, color="#333", ha="right", va="center")
    ax.set_aspect("equal")
    ax.set_xlim(-1.0, 1.25)
    ax.set_ylim(-0.2, 1.1)
    ax.set_title("(b) Circles of 3, 3³, 3⁵, …, each divided by 3ᵏ", loc="left")
    ax.set_xlabel("(d − n) / n")
    ax.set_ylabel("d / n")
    ax.text(0.0, -0.26, "Line width: how many of the first 256 odd powers have that circle.\nAll pass through 0 and (−½, ½). Dashed: where the diameters end.",
            transform=ax.transAxes, fontsize=8, color="#444", va="top")

    # (c) adding 1 on 32 neighbouring blocks: a regular polygon becomes a star
    sub = gs[0, 2].subgridspec(1, 3, wspace=0.02)
    exs = res["B"]["examples"]
    for col, ex in enumerate(exs[:3]):
        ax = fig.add_subplot(sub[0, col])
        M = len(ex["idx"])
        ang_in = 2 * np.pi * np.arange(M + 1) / M
        ax.plot(0.62 * np.sin(ang_in), 0.62 * np.cos(ang_in), "-", color=BLUE, lw=1.0)
        pos = ex["idx"] + ex["idx"][:1]
        ang = 2 * np.pi * np.array(pos) / M
        ax.plot(np.sin(ang), np.cos(ang), "-", color=ORANGE, lw=1.0)
        ax.plot(np.sin(ang[:-1]), np.cos(ang[:-1]), "o", color=ORANGE, ms=3)
        ax.set_aspect("equal")
        ax.set_xlim(-1.2, 1.2)
        ax.set_ylim(-1.35, 1.2)
        ax.axis("off")
        ax.text(0, -1.22, f"gear {ex['u']}" + (" (a turn)" if ex["u"] == 1 else ""), ha="center", va="top", fontsize=9, color="#333")
        if col == 0:
            ax.set_title("(c) What + 1 does to 32 neighbouring blocks", loc="left")
    fig.text(0.665, 0.60, "Blue: 32 blocks visited in order. Orange: where + 1 sends them.", fontsize=8, color="#444")

    # (d) how far + 1 is from a rotation, at the two places
    ax = fig.add_subplot(gs[1, 0])
    ts = res["B"]["two_sizes"]
    ns = [t["n"] for t in ts]
    ax.semilogy(ns, [t["at_infinity"] for t in ts], "-o", color=BLUE, ms=3, lw=1.4, label="measured at infinity: 1/(n + 1)")
    ax.semilogy(ns, [t["at_2"] for t in ts], "-s", color=ORANGE, ms=3, lw=1.0, label="measured at 2: the power of 2 in n + 1")
    ax.axhline(1, color="#666", lw=0.8, ls="--")
    ax.set_xlabel("n (numbers that are 3 mod 4)")
    ax.set_ylabel("size of 1/(n + 1)")
    ax.set_title("(d) How far + 1 is from a rotation", loc="left")
    ax.set_ylim(2e-4, 3e2)
    ax.legend(loc="lower left", frameon=False, fontsize=8.5)

    # (e) the orbit of 27 on the circle at infinity
    ax = fig.add_subplot(gs[1, 1])
    ax.plot([t[0] for t in track], [t[1] for t in track], color=BLUE, lw=1.6)
    ax.set_xlabel("odd steps so far (each turns by log₂3)")
    ax.set_ylabel("extra turn from all the + 1 so far")
    ax.set_title("(e) Orbit of 27: the part that is not a rotation", loc="left")
    ax.text(0.97, 0.08, f"total {track[-1][1]:.3f} of a turn\nover {track[-1][0]} odd steps", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=9, color="#333")

    # (f) the route of the powers of 3 inside L(s, chi)
    ax = fig.add_subplot(gs[1, 2])
    pts = np.array(terms)
    ax.plot(pts.real, pts.imag, "-", color=GREY, lw=0.8)
    ax.plot(pts.real, pts.imag, "o", color=BLUE, ms=4, label="k-th term: (χ(3)·3^(−s))ᵏ")
    partial = np.cumsum(pts)
    ax.plot(partial.real, partial.imag, "-", color=ORANGE, lw=1.2)
    ax.plot(partial.real, partial.imag, ".", color=ORANGE, ms=5, label="their running sum")
    for k in (0, 1, 2, 3):
        ax.text(pts[k].real + 0.03, pts[k].imag + 0.03, str(k), fontsize=8, color="#333")
    ax.plot([0], [0], "+", color="#191919", ms=8)
    ax.set_aspect("equal")
    ax.set_xlabel("real part")
    ax.set_ylabel("imaginary part")
    ax.set_title("(f) The route of the powers of 3 inside L(s, χ)", loc="left")
    ax.set_ylim(-0.68, 0.62)
    ax.legend(loc="upper right", frameon=False, fontsize=8.5)

    out = slib.RESULTS / "s12_turning.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    t0 = time.time()
    res = {"A": part_a(), "B": part_b()}
    res["C"], terms, track = part_c()
    res["D"] = part_d()
    res["E"] = part_e()
    figure(res, terms, track)
    res["seconds"] = round(time.time() - t0, 1)
    slib.save_json("s12_turning", res)
    print(f"done in {res['seconds']} s")


if __name__ == "__main__":
    main()
