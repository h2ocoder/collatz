"""S16. The Gaussian lens.

The author asked to look again at what this thread said about the primes, this
time through factorisation in the Gaussian integers Z[i].  There a prime that
is 1 mod 4 splits, p = (a + bi)(a - bi) with p = a^2 + b^2; a prime that is
3 mod 4 stays prime; and 2 = -i (1 + i)^2.

A  One bit, and the street grid.  "p splits" is "p is on the road 1 mod 4"
   (S4).  On that road the house number of a^2 + b^2 is k(k+1) + m^2 with
   a = 2k + 1, b = 2m.  The number of such addresses of a house counts the
   Gaussian factorisations of its number; a house is prime exactly when it has
   one address, with b > 0 and gcd(a, b) = 1; two addresses give a factor
   (Euler's method, here as a common Gaussian factor).

B  A second address.  A split prime has a lattice point (a, b).  Beyond the
   road of p it holds two things: a real angle, and a second 2-adic
   coordinate.  The first digit of the second coordinate says whether 2 is a
   fourth power mod p (Gauss), the next whether it is an eighth power
   (Western).  Tests: neither is on any road, and no orbit statistic of p
   sees them.

C  The powers again (S7 in Z[i]).  The powers of one Gaussian prime fill a
   thread, not a sheet.  The products pi^j * conj(pi)^k fill, evenly, a
   subgroup of index 2^(v2(p-1) + v2(b) - 3) of the residues that are
   1 mod (2 + 2i).

D  Triangles.  The triple of a drop factors into prime triples (Eckert's
   group), but the factors depend on which of the two papers' conventions is
   used.  The Gaussian integers 2^e + 3^s i of the classes, factored.

E  Collatz maps on Z[i].  Three candidates: the map applied to the two
   coordinates (Joseph 1998 as printed in Lagarias's bibliography), the
   half-step map with a fixed + 1, and the half-step map in which the + 1 is
   turned to the unit that matches z ("turned map").  The turned map respects
   Gaussian factorisation, has the drift log(3/4) of the integer map, is
   trivial on the ordinary integers, and in a box every start ends in one of
   five cycles.  Its roads are the full Gaussian address.  Every step turns z
   by a multiple of 45 degrees except for the + 1, so the direction of z
   modulo 45 degrees is kept until z is small, and it decides the cycle.

F  What the second coordinate is about: 2 and 3 seen from p.  The quartic
   characters of 2 and of 3 at a Gaussian prime, read from (a, b) with no
   exponentiation, and the condition they put on p dividing 2^e - 3^s.

Run:  python scripts/s16_gaussian_lens.py        (about half a minute)
"""
from __future__ import annotations

import math
import random
import time
from collections import Counter

import mpmath as mp
import numba as nb
import numpy as np
from sympy import factorint

import slib
from slib import hstyle
from s13_two_factorisations import first_drop

plt = hstyle.plt
hstyle.apply()
BLUE, ORANGE, AQUA = hstyle.BLUE, hstyle.ORANGE, hstyle.AQUA
INK, INK2, GRID, AXIS = hstyle.INK, hstyle.INK2, hstyle.GRID, hstyle.AXIS

UNITS = [(1, 0), (0, 1), (-1, 0), (0, -1)]


# ----------------------------------------------------------------- basic pieces
def sieve(n: int) -> np.ndarray:
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i:: i] = False
    return s


def spf_sieve(n: int) -> np.ndarray:
    """smallest prime factor of every number up to n"""
    spf = np.zeros(n + 1, dtype=np.int32)
    for i in range(2, n + 1):
        if spf[i] == 0:
            spf[i::i] = np.where(spf[i::i] == 0, i, spf[i::i])
    return spf


def v2(x: int) -> int:
    assert x != 0
    return (x & -x).bit_length() - 1


def two_squares(n: int, b_min: int = 0):
    """All (a, b) with a odd > 0, b even >= b_min and a^2 + b^2 <= n."""
    lim = int(n ** 0.5) + 2
    a = np.arange(1, lim, 2, dtype=np.int64)
    b = np.arange(b_min, lim, 2, dtype=np.int64)
    A, B = np.meshgrid(a, b, indexing="ij")
    S = A * A + B * B
    ok = S <= n
    return S[ok], A[ok], B[ok]


def gmul(x, y, mod: int | None = None):
    r = (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
    if mod:
        r = (r[0] % mod, r[1] % mod)
    return r


def norm(z) -> int:
    return z[0] * z[0] + z[1] * z[1]


def is_primary(a: int, b: int) -> bool:
    """a + bi = 1 mod (2 + 2i): a odd, b even, a + b = 1 mod 4"""
    return a % 2 == 1 and b % 2 == 0 and (a + b) % 4 == 1


def prim(a: int, b: int):
    """the one associate of an odd Gaussian integer that is 1 mod (2 + 2i)"""
    for _ in range(4):
        if is_primary(a, b):
            return a, b
        a, b = -b, a
    raise AssertionError((a, b))


def lam_div(a: int, b: int):
    """(a + bi) / (1 + i), for a + b even"""
    return (a + b) // 2, (b - a) // 2


def odd_part(a: int, b: int):
    """divide by 1 + i as often as possible; returns ((a, b), how often)"""
    assert (a, b) != (0, 0)
    v = 0
    while (a + b) % 2 == 0:
        a, b = lam_div(a, b)
        v += 1
    return (a, b), v


def gdiv_exact(z, w):
    """z / w if w divides z in Z[i], else None"""
    n = norm(w)
    x = z[0] * w[0] + z[1] * w[1]
    y = z[1] * w[0] - z[0] * w[1]
    if x % n == 0 and y % n == 0:
        return x // n, y // n
    return None


def ggcd(z, w):
    """a greatest common divisor in Z[i] (Euclid with rounding)"""
    while w != (0, 0):
        n = norm(w)
        x = z[0] * w[0] + z[1] * w[1]
        y = z[1] * w[0] - z[0] * w[1]
        q = ((2 * x + n) // (2 * n), (2 * y + n) // (2 * n))
        r = (z[0] - (q[0] * w[0] - q[1] * w[1]), z[1] - (q[0] * w[1] + q[1] * w[0]))
        z, w = w, r
    return z


def prime_over(p: int):
    """(a, b), a odd > 0, b even > 0, with a^2 + b^2 = p, for a prime p = 1 mod 4"""
    for g in range(2, p):
        r = pow(g, (p - 1) // 4, p)
        if (r * r) % p == p - 1:
            break
    a, b = p, r
    lim = math.isqrt(p)
    while b > lim:
        a, b = b, a % b
    c = math.isqrt(p - b * b)
    assert b * b + c * c == p
    return (b, c) if b % 2 else (c, b)


def gfactor(z):
    """(unit, [(prime, exponent), ...]); odd primes are given in primary form, the even one as 1 + i"""
    fac = []
    for p, _ in sorted(factorint(norm(z)).items()):
        if p == 2:
            cands = [(1, 1)]
        elif p % 4 == 3:
            cands = [(-p, 0)]
        else:
            x, y = prime_over(p)
            cands = [prim(x, y), prim(x, -y)]
        for c in cands:
            k = 0
            while (q := gdiv_exact(z, c)) is not None:
                z, k = q, k + 1
            if k:
                fac.append((c, k))
    assert z in UNITS, z
    return z, fac


def gstr(z) -> str:
    a, b = z
    if b == 0:
        return f"{a}"
    if a == 0:
        return {1: "i", -1: "-i"}.get(b, f"{b}i")
    sign = "+" if b > 0 else "-"
    bb = "" if abs(b) == 1 else str(abs(b))
    return f"{a} {sign} {bb}i"


def fstr(z) -> str:
    u, fac = gfactor(z)
    parts = []
    if u != (1, 0):
        parts.append(gstr(u))
    for c, k in fac:
        parts.append(f"({gstr(c)})" + (f"^{k}" if k > 1 else ""))
    return " * ".join(parts) if parts else "1"


def chi2_p(chi2: float, df: int) -> float:
    """upper tail: the chance of a chi-square at least this large"""
    return float(mp.gammainc(df / 2, chi2 / 2, mp.inf, regularized=True))


def chi2_low(chi2: float, df: int) -> float:
    """lower tail: the chance of a chi-square at most this small"""
    return float(mp.gammainc(df / 2, 0, chi2 / 2, regularized=True))


def chi2_table(tab: np.ndarray):
    """chi-square test of independence on a table of counts"""
    tab = np.asarray(tab, dtype=float)
    exp = tab.sum(1, keepdims=True) * tab.sum(0, keepdims=True) / tab.sum()
    chi2 = float(((tab - exp) ** 2 / exp).sum())
    df = (tab.shape[0] - 1) * (tab.shape[1] - 1)
    return chi2, df, chi2_p(chi2, df)


# 2-adic logarithm in Z_2[i], to M bits
M_BITS = 80
MOD = 1 << M_BITS


def glog(a: int, b: int, terms: int = 140):
    """log(a + bi) mod 2^M for a primary a + bi, as (re, im)"""
    assert is_primary(a, b)
    x = (a - 1, b)
    re = im = 0
    pw = (1, 0)
    for n in range(1, terms + 1):
        pw = gmul(pw, x)                       # exact
        k = v2(n)
        assert pw[0] % (1 << k) == 0 and pw[1] % (1 << k) == 0
        inv = pow(n >> k, -1, MOD)
        sgn = 1 if n % 2 else -1
        re = (re + sgn * (pw[0] >> k) * inv) % MOD
        im = (im + sgn * (pw[1] >> k) * inv) % MOD
    return re, im


@nb.njit(cache=True)
def total_stopping(ns):
    out = np.zeros(len(ns), np.int32)
    for i in range(len(ns)):
        x = ns[i]
        k = 0
        while x != 1:
            if x & 1:
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
            k += 1
        out[i] = k
    return out


# ============================================================ A. one bit; houses
def part_a():
    print("A. One bit, and the street grid", flush=True)
    N = 1_000_000
    isp = sieve(N)
    # class 3 (word 10: one odd step, two halvings) is the road 1 mod 4
    for n in range(3, 200_001, 2):
        w, _ = first_drop(n)
        assert (w == (1, 0)) == (n % 4 == 1)
    primes = np.nonzero(isp)[0]
    split = int(np.sum(primes % 4 == 1))
    inert = int(np.sum(primes % 4 == 3))

    # Fermat houses on the road 1 mod 4: n = 1 + 4t = a^2 + b^2, t = k(k+1) + m^2
    T = N // 4
    S, A, B = two_squares(N)
    assert np.all(S % 4 == 1)
    K, Mm = (A - 1) // 2, B // 2
    assert np.all(K * (K + 1) + Mm * Mm == (S - 1) // 4)
    house = (S - 1) // 4
    keep = house < T
    house, A, B = house[keep], A[keep], B[keep]
    count = np.bincount(house, minlength=T)
    order = np.argsort(house, kind="stable")
    house, A, B = house[order], A[order], B[order]
    start = np.concatenate([[0], np.cumsum(count)])

    spf = spf_sieve(N)
    n_formula = 0
    for t in range(T):
        n = 1 + 4 * t
        prod, ok, x = 1, True, n
        while x > 1:
            p = int(spf[x])
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            if p % 4 == 1:
                prod *= e + 1
            elif e % 2:
                ok = False
        sq = 1 if math.isqrt(n) ** 2 == n else 0
        pred = (prod + sq) // 2 if ok else 0
        assert pred == count[t], (t, pred, count[t])
        n_formula += 1

    # prime  <=>  exactly one address, with b > 0 and gcd(a, b) = 1
    n_prime = n_one = n_one_not_prime = 0
    for t in range(1, T):
        n = 1 + 4 * t
        one = False
        if count[t] == 1:
            n_one += 1
            a, b = int(A[start[t]]), int(B[start[t]])
            one = b > 0 and math.gcd(a, b) == 1
            if not one:
                n_one_not_prime += 1
        assert one == bool(isp[n]), n
        n_prime += one

    # two addresses give a factor: a common Gaussian divisor of the two
    n_euler = 0
    for t in range(1, T):
        if count[t] >= 2:
            n = 1 + 4 * t
            i = start[t]
            g = ggcd((int(A[i]), int(B[i])), (int(A[i + 1]), int(B[i + 1])))
            f = norm(g)
            assert 1 < f < n and n % f == 0, (n, f)
            n_euler += 1

    hist = Counter(int(c) for c in count[1:])
    by_count = {}
    for c in sorted(hist):
        idx = np.nonzero(count[1:] == c)[0] + 1
        by_count[c] = {"houses": int(hist[c]), "prime": int(np.sum(isp[1 + 4 * idx]))}
    first_houses = [int(t) for t in range(1, 60) if isp[1 + 4 * t]]
    examples = []
    for n in (5, 13, 17, 29, 65, 85, 221, 325, 1105):
        t = (n - 1) // 4
        reps = [(int(A[i]), int(B[i])) for i in range(start[t], start[t + 1])]
        examples.append({"n": n, "house": t, "addresses": [((a - 1) // 2, b // 2) for a, b in reps],
                         "squares": reps})
    res = {
        "N": N, "split_primes": split, "inert_primes": inert,
        "houses": T - 1, "formula_checked": n_formula, "primes_on_road": n_prime,
        "one_address": n_one, "one_address_not_prime": n_one_not_prime,
        "euler_factored": n_euler, "by_number_of_addresses": by_count,
        "first_prime_houses": first_houses, "examples": examples,
        "max_addresses": int(count.max()), "house_of_max": int(count.argmax()),
    }
    print(f"   primes below {N:,}: {split:,} split (1 mod 4), {inert:,} inert (3 mod 4)")
    print(f"   houses 1..{T - 1:,} on the road 1 mod 4: address-count formula checked on all")
    print(f"   prime <=> one address with b > 0 and gcd 1: {n_prime:,} primes; "
          f"{n_one_not_prime:,} houses with one address are not prime")
    print(f"   houses with two or more addresses: {n_euler:,}, each factored from its first two")
    print(f"   first prime houses: {first_houses[:14]}")
    print(f"   by number of addresses: { {c: v['houses'] for c, v in by_count.items()} }")
    return res, (count, isp)


# ============================================================ B. a second address
def split_primes(N: int):
    isp = sieve(N)
    S, A, B = two_squares(N, b_min=2)
    keep = isp[S]
    P, A, B = S[keep], A[keep], B[keep]
    order = np.argsort(P)
    P, A, B = P[order], A[order], B[order]
    assert len(np.unique(P)) == len(P)
    assert len(P) == int(np.sum(np.nonzero(isp)[0] % 4 == 1))
    return P, A, B


def part_b():
    print("B. A second address", flush=True)
    N = 10_000_000
    P, A, B = split_primes(N)
    n_split = len(P)
    res = {"N": N, "split_primes": n_split}

    # B1. Gauss: for p = 1 mod 8, 2 is a fourth power mod p  <=>  b = 0 mod 8.  Western: eighth powers.
    m8 = P % 8 == 1
    P8, A8, B8 = P[m8].tolist(), A[m8].tolist(), B[m8].tolist()
    quart = np.zeros(len(P8), dtype=bool)
    oct_tab = Counter()
    for i, (p, b) in enumerate(zip(P8, B8)):
        q = pow(2, (p - 1) // 4, p) == 1
        quart[i] = q
        assert q == (b % 8 == 0), p
        if q:
            o = pow(2, (p - 1) // 8, p) == 1
            oct_tab[(p % 16, b % 16, o)] += 1
            assert o == ((p % 16 == 1) == (b % 16 == 0)), p
    res["gauss"] = {"primes_1_mod_8": len(P8), "fourth_power": int(quart.sum()),
                    "not": int(len(P8) - quart.sum()),
                    "octic_table": {f"p={k[0]} mod 16, b={k[1]} mod 16, eighth power={k[2]}": v
                                    for k, v in sorted(oct_tab.items())}}
    print(f"   Gauss's criterion on {len(P8):,} primes 1 mod 8: no exception "
          f"({int(quart.sum()):,} with 2 a fourth power, {int(len(P8) - quart.sum()):,} without)")
    print(f"   Western's criterion for eighth powers on the {int(quart.sum()):,}: no exception")

    # B2. the 2-adic logarithm of the Gaussian prime: Re = log(p)/2, v2(Im) = v2(b)
    n_log = 3000
    vals = Counter()
    for p, a, b in zip(P[:n_log].tolist(), A[:n_log].tolist(), B[:n_log].tolist()):
        a1, b1 = prim(a, b)
        re, im = glog(a1, b1)
        lp = glog(p, 0)[0]
        assert (2 * re - lp) % (1 << (M_BITS - 8)) == 0
        assert v2(re) == v2(p - 1) - 1 and v2(im) == v2(b)
        vals[(v2(p - 1), v2(b))] += 1
    res["log"] = {"primes": n_log}
    print(f"   2-adic logarithm of the first {n_log:,} Gaussian primes: real part = log(p)/2, "
          f"v2(real) = v2(p-1) - 1, v2(imaginary) = v2(b)")

    # B3. how often 2 divides b, given the road
    vb = np.array([v2(int(b)) for b in B.tolist()])
    vp = np.array([v2(int(p) - 1) for p in P.tolist()])
    tab = {}
    for j in range(2, 8):
        row = vb[vp == j]
        tab[j] = {int(k): int(np.sum(row == k)) for k in range(1, 9)}
    res["v2b_given_v2p"] = tab
    sub = vb[vp >= 3]
    geo = [float(np.mean(sub == k)) for k in range(2, 8)]
    res["v2b_shares_for_1_mod_8"] = geo
    print(f"   p = 1 mod 8: share with v2(b) = 2, 3, 4, ... : {[round(g, 4) for g in geo]}")

    # B4. the fourth-power digit against the road (p mod 1024), and the next digit
    P8a, B8a = np.array(P8), np.array(B8)
    cls = (P8a % 1024 - 1) // 8                      # 128 roads
    t1 = np.zeros((128, 2))
    np.add.at(t1, (cls, (B8a % 8 == 0).astype(int)), 1)
    chi, df, pv = chi2_table(t1)
    res["quartic_vs_road"] = {"roads": 128, "chi2": chi, "df": df, "p": pv, "p_low": chi2_low(chi, df)}
    sel = B8a % 8 == 0
    t2 = np.zeros((128, 2))
    np.add.at(t2, (cls[sel], (B8a[sel] % 16 == 0).astype(int)), 1)
    chi_b, df_b, pv_b = chi2_table(t2)
    res["next_digit_vs_road"] = {"chi2": chi_b, "df": df_b, "p": pv_b, "p_low": chi2_low(chi_b, df_b)}
    by64 = []
    for r in range(1, 64, 8):
        s = P8a % 64 == r
        n = int(s.sum())
        k = int((B8a[s] % 8 == 0).sum())
        by64.append({"road": r, "primes": n, "share": k / n, "sd": 0.5 / math.sqrt(n)})
    res["quartic_share_by_road_64"] = by64
    print(f"   fourth-power digit against 128 roads mod 1024: chi2 = {chi:.1f} on {df} df "
          f"(chance of more: {pv:.3f}; of less: {chi2_low(chi, df):.1e})")
    print(f"   next digit (b mod 16) against the same roads: chi2 = {chi_b:.1f} on {df_b} df "
          f"(chance of more: {pv_b:.3f}; of less: {chi2_low(chi_b, df_b):.1e})")

    # positive control for B4: a digit that IS on the road
    t3 = np.zeros((128, 2))
    np.add.at(t3, (cls, (P8a % 2048 > 1024).astype(int)), 1)
    chi_c, df_c, pv_c = chi2_table(t3)
    t4 = np.zeros((128, 2))
    np.add.at(t4, (cls, (P8a % 32 == 1).astype(int)), 1)
    chi_d, df_d, pv_d = chi2_table(t4)
    # the same table for coin flips, to show what chance alone gives
    rng = np.random.default_rng(16)
    sims = []
    for _ in range(200):
        tt = np.zeros((128, 2))
        np.add.at(tt, (cls, rng.integers(0, 2, len(cls))), 1)
        sims.append(chi2_table(tt)[0])
    res["controls_vs_road"] = {"next_road_digit": {"chi2": chi_c, "df": df_c, "p": pv_c, "p_low": chi2_low(chi_c, df_c)},
                               "a_digit_of_the_road": {"chi2": chi_d, "p": pv_d},
                               "coin_flips_200_runs": {"min": float(min(sims)), "mean": float(np.mean(sims)),
                                                       "max": float(max(sims))}}
    print(f"   controls: the next road digit (not yet read) chi2 = {chi_c:.1f}; "
          f"a digit of the road itself chi2 = {chi_d:.0f}; coin flips, 200 runs: "
          f"{min(sims):.0f} to {max(sims):.0f}, mean {np.mean(sims):.0f}")

    # B5. the real angle
    theta = np.arctan2(B.astype(float), A.astype(float))          # in (0, pi/2)
    nb_ = 16
    bins = np.minimum((theta / (math.pi / 2) * nb_).astype(int), nb_ - 1)
    cnt = np.bincount(bins, minlength=nb_).astype(float)
    exp = cnt.sum() / nb_
    chi_u = float(((cnt - exp) ** 2 / exp).sum())
    res["angle_uniform"] = {"bins": nb_, "chi2": chi_u, "df": nb_ - 1, "p": chi2_p(chi_u, nb_ - 1),
                            "p_low": chi2_low(chi_u, nb_ - 1), "shares": (cnt / cnt.sum()).tolist()}
    road64 = (P % 64 - 1) // 4                                     # 16 roads mod 64
    t5 = np.zeros((16, nb_))
    np.add.at(t5, (road64, bins), 1)
    chi_a, df_a, pv_a = chi2_table(t5)
    res["angle_vs_road"] = {"roads": 16, "bins": nb_, "chi2": chi_a, "df": df_a, "p": pv_a,
                            "p_low": chi2_low(chi_a, df_a)}
    shares = {}
    for name, s in (("p = 1 mod 8", P % 8 == 1), ("p = 5 mod 8", P % 8 == 5)):
        c = np.bincount(bins[s], minlength=nb_)
        shares[name] = (c / c.sum()).tolist()
    res["angle_shares_by_road_8"] = shares
    print(f"   angles of {n_split:,} split primes in {nb_} bins: uniform chi2 = {chi_u:.1f} on {nb_ - 1} df "
          f"(chance of less: {chi2_low(chi_u, nb_ - 1):.1e}); against 16 roads mod 64: chi2 = {chi_a:.1f} on {df_a} df "
          f"(chance of more: {pv_a:.3f}; of less: {chi2_low(chi_a, df_a):.1e})")

    # B6. does any orbit statistic of p see the Gaussian address?
    sig = total_stopping(P.astype(np.int64)).astype(float)

    def two_groups(x, y):
        d = x.mean() - y.mean()
        se = math.sqrt(x.var(ddof=1) / len(x) + y.var(ddof=1) / len(y))
        return {"n1": len(x), "n2": len(y), "mean1": float(x.mean()), "mean2": float(y.mean()),
                "diff": float(d), "z": float(d / se)}

    s8 = sig[m8]
    ctrl = two_groups(sig[P % 16 == 1], sig[P % 16 == 9])
    test_q = two_groups(s8[np.array(B8) % 8 == 0], s8[np.array(B8) % 8 == 4])
    r = float(np.corrcoef(theta, sig)[0, 1])
    rz = r * math.sqrt(len(sig))
    logp = np.log(P.astype(float))
    r_size = float(np.corrcoef(logp, sig)[0, 1])
    res["orbit_tests"] = {
        "statistic": "number of Terras steps to reach 1",
        "control_road_digit_p_1_vs_9_mod_16": ctrl,
        "fourth_power_digit": test_q,
        "angle_correlation": {"r": r, "z": rz, "n": len(sig)},
        "size_correlation_for_scale": {"r": r_size},
    }
    print(f"   steps to reach 1.  control, p = 1 against 9 mod 16: {ctrl['mean1']:.2f} against {ctrl['mean2']:.2f}, "
          f"z = {ctrl['z']:.1f}")
    print(f"   fourth-power digit: {test_q['mean1']:.2f} against {test_q['mean2']:.2f}, z = {test_q['z']:.2f}")
    print(f"   correlation of steps with the angle: r = {r:.5f} (z = {rz:.2f}); with log p: r = {r_size:.3f}")

    # the -1 test of A and B: for 3x - 1 the road that drops at once is 3 mod 4
    for n in range(3, 20_001, 2):
        assert ((3 * n - 1) // 2 % 2 == 0 and (3 * n - 1) // 4 < n) == (n % 4 == 3)
    return res, (P, A, B)


# ============================================================ C. the powers again
def group_size(gens, m: int) -> int:
    mod = 1 << m
    seen = {(1, 0)}
    frontier = [(1, 0)]
    gens = [(g[0] % mod, g[1] % mod) for g in gens]
    while frontier:
        nxt = []
        for z in frontier:
            for g in gens:
                w = gmul(z, g, mod)
                if w not in seen:
                    seen.add(w)
                    nxt.append(w)
        frontier = nxt
    return len(seen)


def part_c(P, A, B):
    print("C. The powers again", flush=True)
    m = 8
    district = sum(1 for x in range(1 << m) for y in range(1 << m) if is_primary(x, y))
    assert district == 1 << (2 * m - 3)
    rows = []
    n_checked = 0
    for p, a, b in zip(P[:150].tolist(), A[:150].tolist(), B[:150].tolist()):
        if v2(p - 1) > m or v2(b) > m - 1:
            continue
        a1, b1 = prim(a, b)
        size = group_size([(a1, b1), (a1, -b1)], m)
        index = district // size
        pred = 2 ** (v2(p - 1) + v2(b) - 3)
        assert index == pred and district % size == 0, (p, index, pred)
        n_checked += 1
        if len(rows) < 14:
            rows.append({"p": p, "pi": gstr((a1, b1)), "v2(p-1)": v2(p - 1), "v2(b)": v2(b), "index": index})
    # a single prime: its powers are a thread
    thread = []
    pi5 = prim(1, 2)
    for mm in range(3, 13):
        mod = 1 << mm
        z, k = (pi5[0] % mod, pi5[1] % mod), 1
        while z != (1, 0):
            z, k = gmul(z, pi5, mod), k + 1
        assert k == 1 << (mm - 1)
        thread.append({"m": mm, "powers": k, "district": 1 << (2 * mm - 3), "share": k / (1 << (2 * mm - 3))})
    # the real angle of the powers: an irrational rotation
    th = math.atan2(2, 1)
    K = 4096
    ang = (np.arange(1, K + 1) * th) % (math.pi / 2)
    cnt = np.bincount(np.minimum((ang / (math.pi / 2) * 16).astype(int), 15), minlength=16)
    res = {"m": m, "district": district, "primes_checked": n_checked, "rows": rows, "thread": thread,
           "angle_of_powers": {"K": K, "min_bin": int(cnt.min()), "max_bin": int(cnt.max()), "expected": K / 16}}
    print(f"   products pi^j conj(pi)^k mod 2^{m}: index = 2^(v2(p-1) + v2(b) - 3) for {n_checked} primes, no exception")
    print(f"   powers of {gstr(pi5)} alone mod 2^12: {thread[-1]['powers']:,} of {thread[-1]['district']:,} residues")
    print(f"   angles of its first {K} powers in 16 bins: between {int(cnt.min())} and {int(cnt.max())} per bin (even: {K // 16})")
    return res


# ============================================================ D. triangles
def part_d():
    print("D. Triangles", flush=True)
    random.seed(16)
    for _ in range(1500):
        z = (random.randrange(-10 ** 6, 10 ** 6), random.randrange(-10 ** 6, 10 ** 6))
        if z == (0, 0):
            continue
        u, fac = gfactor(z)
        w = u
        for c, k in fac:
            for _ in range(k):
                w = gmul(w, c)
        assert w == z

    # two conventions for the Gaussian integer of a drop
    same = total = extra_common = 0
    for n in range(3, 20_000, 2):
        _, d = first_drop(n)
        f24 = set(factorint(n * n + d * d)) - {2}
        f23 = set(factorint((d - n) ** 2 + d * d)) - {2}
        g = set(factorint(math.gcd(n, d))) - {2}
        assert g <= (f24 & f23)
        total += 1
        same += f24 == f23
        extra_common += bool((f24 & f23) - g)
    examples = []
    for n in (3, 5, 7, 9, 27, 31, 97):
        _, d = first_drop(n)
        examples.append({"n": n, "d": d, "paper_2024": f"{n} + {d}i = " + fstr((n, d)),
                         "norm_2024": n * n + d * d,
                         "paper_2023": f"{gstr((d - n, d))} = " + fstr((d - n, d)),
                         "norm_2023": (d - n) ** 2 + d * d})

    # the Gaussian integers of the classes, 2^e + 3^s i
    classes = []
    for s in range(0, 12):
        e = 1 if s == 0 else (3 ** s).bit_length()
        zeta = (2 ** e, 3 ** s)
        nrm = norm(zeta)
        row = {"class": e + s, "e": e, "s": s, "zeta": f"{zeta[0]} + {zeta[1]}i", "norm": nrm,
               "norm_factors": {int(k): int(v) for k, v in factorint(nrm).items()},
               "factors": fstr(zeta)}
        if s % 2 == 0 and e % 2 == 1 and s > 0:
            a_, b_ = 3 ** (s // 2), 2 ** ((e - 1) // 2)
            w = gmul((0, 1), gmul((a_ + b_, b_), (a_ - b_, -b_)))
            assert w == zeta
            row["algebraic"] = f"i * ({a_ + b_} + {b_}i) * ({a_ - b_} - {b_}i)"
        classes.append(row)
    assert gmul((0, 1), gmul((2, -1), (2, -1))) == (4, 3)
    res = {"conventions": {"numbers": total, "same_odd_primes": same, "shared_beyond_gcd": extra_common},
           "examples": examples, "classes": classes}
    print(f"   {total:,} odd numbers: the two papers' Gaussian integers have the same odd primes for {same:,}; "
          f"they share a prime not in gcd(n, d) for {extra_common:,}")
    for ex in examples[:5]:
        print(f"   n = {ex['n']}: {ex['paper_2024']}   |   {ex['paper_2023']}")
    for row in classes[:6]:
        print(f"   class {row['class']}: {row['zeta']} = {row['factors']}   (norm {row['norm']:,})")
    return res


# ============================================================ E. maps on Z[i]
def T(n: int) -> int:
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def product_map(z):
    return T(z[0]), T(z[1])


def fixed_map(z):
    """z / (1 + i) if that is whole, else (3z + 1) / (1 + i)"""
    a, b = z
    if (a + b) % 2 == 0:
        return lam_div(a, b)
    return lam_div(3 * a + 1, 3 * b)


def unit_of(a: int, b: int):
    """the unit that an odd a + bi is congruent to mod 2 + 2i"""
    for u in UNITS:
        da, db = a - u[0], b - u[1]
        if (da + db) % 4 == 0 and (db - da) % 4 == 0:
            return u
    raise AssertionError((a, b))


def turned_step(z):
    """z / (1 + i) if that is whole, else (3z + u) / (1 + i), u the unit that z is congruent to"""
    a, b = z
    if (a + b) % 2 == 0:
        return lam_div(a, b)
    u = unit_of(a, b)
    return lam_div(3 * a + u[0], 3 * b + u[1])


def S_mu(z, mu=(-3, 0)):
    """the turned map on primary z, one odd step with all its divisions: prim((mu z - 1) / (1 + i)^v)"""
    w = gmul(mu, z)
    (x, y), v = odd_part(w[0] - 1, w[1])
    return prim(x, y), v


def survey(step, starts, cap: int = 10 ** 40, max_steps: int = 100_000):
    """Follow every start to a cycle or past the cap.  Returns (ids, cycles, escapes, longest path)."""
    ids = {}
    cycles = []
    escapes = 0
    longest = 0
    for z0 in starts:
        z = z0
        path = []
        seen = {}
        cid = None
        while True:
            if z in ids:
                cid = ids[z]
                break
            if z in seen:
                cyc = path[seen[z]:]
                cid = len(cycles)
                cycles.append(cyc)
                break
            if norm(z) > cap or len(path) > max_steps:
                cid = -1
                break
            seen[z] = len(path)
            path.append(z)
            z = step(z)
        if cid == -1:
            escapes += 1
        for w in path:
            ids[w] = cid
        longest = max(longest, len(path))
    return ids, cycles, escapes, longest


def part_e(P, A, B):
    print("E. Collatz maps on Z[i]", flush=True)
    random.seed(160)
    res = {}

    # E1. the map on the two coordinates
    R = 150
    box = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1)]
    ids, cycles, esc, _ = survey(product_map, box)
    lens = [1, 2, 1, 3, 11]                    # the cycles of 0, {1,2}, -1, -5, -17 in Terras steps
    predicted = sum(math.gcd(x, y) for x in lens for y in lens)
    assert esc == 0 and len(cycles) == predicted == 38
    res["product_map"] = {"box": R, "starts": len(box), "cycles": len(cycles), "predicted": predicted,
                          "lengths": dict(Counter(len(c) for c in cycles))}
    print(f"   the map on the two coordinates, box {R}: {len(box):,} starts, {len(cycles)} cycles (predicted {predicted})")

    # E2. half-steps with a fixed + 1
    R2 = 40
    box2 = [(a, b) for a in range(-R2, R2 + 1) for b in range(-R2, R2 + 1)]
    ids2, cycles2, esc2, _ = survey(fixed_map, box2)
    res["fixed_plus_one"] = {"box": R2, "starts": len(box2), "escaped_past_1e40": esc2,
                             "share_escaped": esc2 / len(box2),
                             "cycles": [{"length": len(c), "basin": sum(1 for z in box2 if ids2[z] == i)}
                                        for i, c in enumerate(cycles2)]}
    print(f"   half-steps with a fixed + 1, box {R2}: {esc2:,} of {len(box2):,} starts pass norm 10^40; "
          f"{len(cycles2)} cycles hold the rest")

    # E3. the turned map
    # symmetry: commutes with multiplying by i and with conjugation
    for _ in range(4000):
        z = (random.randrange(-10 ** 9, 10 ** 9), random.randrange(-10 ** 9, 10 ** 9))
        w = turned_step(z)
        assert turned_step((-z[1], z[0])) == (-w[1], w[0])
        if (z[0] + z[1]) % 2:
            # on a primary number the macro step is 3z + 1 with all its divisions, made primary
            zp = prim(*z)
            (x, y), v = odd_part(3 * zp[0] + 1, 3 * zp[1])
            assert v >= 3 and S_mu(zp) == (prim(x, y), v)
            # ... and it commutes with conjugation
            sc, vc = S_mu((zp[0], -zp[1]))
            assert vc == v and sc == (S_mu(zp)[0][0], -S_mu(zp)[0][1])
    R3 = 400
    starts = [(a, b) for a in range(-R3, R3 + 1) for b in range(-R3, R3 + 1) if is_primary(a, b)]
    step = lambda z: S_mu(z)[0]                                    # noqa: E731
    ids3, cycles3, esc3, longest3 = survey(step, starts)
    assert esc3 == 0
    basin = Counter(ids3[z] for z in starts)
    cyc_rows = []
    for i, c in enumerate(cycles3):
        cyc_rows.append({"length": len(c), "members": [gstr(z) for z in c], "norms": [norm(z) for z in c],
                         "basin": basin[i], "share": basin[i] / len(starts),
                         "self_conjugate": {(a, -b) for a, b in c} == set(c)})
    cyc_rows.sort(key=lambda r: -r["basin"])
    big = Counter()
    steps30 = []
    for _ in range(4000):
        while True:
            a, b = random.randrange(-10 ** 30, 10 ** 30), random.randrange(-10 ** 30, 10 ** 30)
            if (a + b) % 2:
                break
        z, k = prim(a, b), 0
        while z not in ids3 and k < 20_000:
            z, k = step(z), k + 1
        big[ids3.get(z, -1)] += 1
        steps30.append(k)
    huge = Counter()
    for _ in range(300):
        while True:
            a, b = random.randrange(-10 ** 100, 10 ** 100), random.randrange(-10 ** 100, 10 ** 100)
            if (a + b) % 2:
                break
        z, k = prim(a, b), 0
        while z not in ids3 and k < 50_000:
            z, k = step(z), k + 1
        huge[ids3.get(z, -1)] += 1
    assert -1 not in big and -1 not in huge
    drift = []
    vcount = Counter()
    for _ in range(40_000):
        while True:
            a, b = random.randrange(-10 ** 12, 10 ** 12), random.randrange(-10 ** 12, 10 ** 12)
            if (a + b) % 2:
                break
        z = prim(a, b)
        w, v = S_mu(z)
        drift.append(0.5 * math.log(norm(w) / norm(z)))
        vcount[v] += 1
    # on the ordinary integers the turned map always shrinks
    worst = 0.0
    for n in range(-20_001, 20_002):
        if n % 4 == 1 and n != 1:
            w, _ = S_mu((n, 0))
            assert w[1] == 0 and abs(w[0]) < abs(n)
            # in positive terms: 3m + 1 if m = 1 mod 4, 3m - 1 if m = 3 mod 4, then halve
            mpos = abs(n)
            x = 3 * mpos + (1 if mpos % 4 == 1 else -1)
            while x % 2 == 0:
                x //= 2
            assert abs(w[0]) == x
            worst = max(worst, abs(w[0]) / abs(n))
    # the mirror: 3z - 1 on primary z is divisible by (1+i)^2 exactly and always grows
    for _ in range(5000):
        while True:
            a, b = random.randrange(-10 ** 9, 10 ** 9), random.randrange(-10 ** 9, 10 ** 9)
            if (a + b) % 2:
                break
        z = prim(a, b)
        _, v = odd_part(3 * z[0] - 1, 3 * z[1])
        assert v == 2
    total_v = sum(vcount.values())
    res["turned_map"] = {
        "box": R3, "starts": len(starts), "cycles": cyc_rows, "longest_path": longest3,
        "random_30_digit_starts": 4000, "ends_30": {str(k): v for k, v in big.items()},
        "median_steps_30": sorted(steps30)[len(steps30) // 2], "max_steps_30": max(steps30),
        "random_100_digit_starts": 300,
        "drift_measured": sum(drift) / len(drift), "drift_predicted": math.log(0.75),
        "v_shares": {int(k): vcount[k] / total_v for k in sorted(vcount)[:8]},
        "integers_max_ratio": worst,
    }
    print(f"   the turned map, box {R3}: {len(starts):,} primary starts, {len(cycles3)} cycles, no escape")
    for r in cyc_rows:
        print(f"      length {r['length']}, {100 * r['share']:.2f}% of starts: {r['members']}")
    print(f"   4,000 random 30-digit starts and 300 random 100-digit starts: all reach these cycles "
          f"(median {res['turned_map']['median_steps_30']} steps for 30 digits)")
    print(f"   drift: mean log|S(z)/z| = {sum(drift) / len(drift):.5f}; log(3/4) = {math.log(0.75):.5f}")
    print(f"   on ordinary integers |S(n)| / |n| is at most {worst:.4f}")

    # E4. other multipliers
    mults = []
    for name, mu in (("2 + i", prim(2, 1)), ("3", (-3, 0)), ("3 + 2i", prim(3, 2)), ("4 + i", prim(4, 1)),
                     ("5", prim(5, 0))):
        Rm = 100
        st = [(a, b) for a in range(-Rm, Rm + 1) for b in range(-Rm, Rm + 1) if is_primary(a, b)]
        idm, cym, escm, _ = survey(lambda z, mu=mu: S_mu(z, mu)[0], st, cap=10 ** 60, max_steps=50_000)
        dr = []
        for _ in range(20_000):
            while True:
                a, b = random.randrange(-10 ** 12, 10 ** 12), random.randrange(-10 ** 12, 10 ** 12)
                if (a + b) % 2:
                    break
            z = prim(a, b)
            w, _ = S_mu(z, mu)
            dr.append(0.5 * math.log(norm(w) / norm(z)))
        mults.append({"multiplier": name, "norm": norm(mu), "drift_predicted": math.log(math.sqrt(norm(mu)) / 4),
                      "drift_measured": sum(dr) / len(dr), "starts": len(st), "escaped_past_1e60": escm,
                      "cycles": len(cym), "cycle_lengths": sorted(len(c) for c in cym)})
        print(f"   multiplier {name}: drift {sum(dr) / len(dr):+.4f} (predicted {math.log(math.sqrt(norm(mu)) / 4):+.4f}); "
              f"box {Rm}: {len(cym)} cycles, {escm:,} of {len(st):,} starts pass norm 10^60")
    res["multipliers"] = mults

    # E5. roads of the turned map: the first valuations depend on z modulo a power of 1 + i
    n_road = 0
    for _ in range(3000):
        while True:
            a, b = random.randrange(-10 ** 8, 10 ** 8), random.randrange(-10 ** 8, 10 ** 8)
            if (a + b) % 2:
                break
        z = prim(a, b)
        vs, w = [], z
        for _ in range(5):
            w, v = S_mu(w)
            vs.append(v)
        V = sum(vs)
        lamV = (1, 0)
        for _ in range(V + 1):
            lamV = gmul(lamV, (1, 1))
        shift = gmul(lamV, (random.randrange(-999, 1000), random.randrange(-999, 1000)))
        z2 = (z[0] + shift[0], z[1] + shift[1])
        if not is_primary(*z2):
            continue
        vs2, w2 = [], z2
        for _ in range(5):
            w2, v = S_mu(w2)
            vs2.append(v)
        assert vs2 == vs
        n_road += 1
    res["roads_checked"] = n_road

    # E6. the first step of a prime's Gaussian factor reads the fourth-power digit
    m8 = P % 8 == 1
    n8 = 0
    tab = Counter()
    for p, a, b in zip(P[m8].tolist(), A[m8].tolist(), B[m8].tolist()):
        a1, b1 = prim(a, b)
        _, v = S_mu((a1, b1))
        assert v >= 4
        fourth = b % 8 == 0
        assert (v == 4) == ((p % 16 == 1) == fourth)
        tab[(p % 16, fourth, v == 4)] += 1
        n8 += 1
    res["first_step_reads_digit"] = {"primes": n8, "table": {f"p={k[0]} mod 16, fourth power={k[1]}, v=4: {k[2]}": c
                                                            for k, c in sorted(tab.items())}}
    print(f"   roads: first five valuations unchanged by adding a multiple of (1+i)^(V+1), {n_road:,} cases")
    print(f"   first step of the Gaussian factor of {n8:,} primes 1 mod 8: exactly four divisions "
          f"<=> (p = 1 mod 16) agrees with (2 is a fourth power mod p); no exception")

    # E8. the direction of z modulo an eighth of a turn is moved only by the + 1
    label_of = {}
    for i, c in enumerate(cycles3):
        norms = sorted(norm(z) for z in c)
        label_of[i] = 1 if norms == [5, 5] else 2 if norms == [29, 29] else 4 if norms == [1] else 3
    names = {1: "the two factors of 5", 2: "the two factors of 29", 3: "a cycle of five", 4: "the number 1"}
    eighth = math.pi / 4

    def fold(z):
        """direction modulo 45 degrees, then folded by conjugation: 0 to 22.5 degrees"""
        phi = math.degrees(math.atan2(float(z[1]), float(z[0])) % eighth)
        return min(phi, 45.0 - phi)

    def turn(z, w):
        """change of direction modulo 45 degrees from z to w, in radians, between -pi/8 and pi/8"""
        d = (math.atan2(float(w[1]), float(w[0])) - math.atan2(float(z[1]), float(z[0]))) % eighth
        return d - eighth if d > eighth / 2 else d

    # one step: the direction moves by the angle of 1 + 1/(3z), at most asin(1/(3|z|))
    for _ in range(4000):
        while True:
            a, b = random.randrange(-10 ** 6, 10 ** 6), random.randrange(-10 ** 6, 10 ** 6)
            if (a + b) % 2:
                break
        z = prim(a, b)
        w, _ = S_mu(z)
        exact = math.atan2(3.0 * z[1], 3.0 * z[0] + 1) - math.atan2(float(z[1]), float(z[0]))
        exact = (exact + math.pi) % (2 * math.pi) - math.pi
        assert abs(turn(z, w) - exact) < 1e-9
        assert abs(exact) <= math.asin(1 / (3 * math.sqrt(norm(z)))) + 1e-12
    drifts = []
    for _ in range(1500):
        while True:
            a, b = random.randrange(-10 ** 30, 10 ** 30), random.randrange(-10 ** 30, 10 ** 30)
            if (a + b) % 2:
                break
        z0_ = prim(a, b)
        z, total = z0_, 0.0
        while norm(z) > 10 ** 8:
            w, _ = S_mu(z)
            total += turn(z, w)
            z = w
        drifts.append(abs(math.degrees(total)))
    # the fate against the direction of the start; the starts are spread evenly over all directions
    width = 0.25
    nbin = int(22.5 / width)
    fate_tab = np.zeros((nbin, 5), dtype=int)
    n_dir = 80_000
    ranges = {k: [99.0, -1.0] for k in names}
    for _ in range(n_dir):
        th = random.uniform(0, 2 * math.pi)
        rad = 10 ** 12 * random.uniform(0.1, 1.0)
        a, b = round(rad * math.cos(th)), round(rad * math.sin(th))
        if (a + b) % 2 == 0:
            a += 1
        z = prim(a, b)
        phi = fold(z)
        while z not in ids3:
            z = step(z)
        lab = label_of[ids3[z]]
        fate_tab[min(int(phi / width), nbin - 1), lab] += 1
        ranges[lab][0] = min(ranges[lab][0], phi)
        ranges[lab][1] = max(ranges[lab][1], phi)
    tot_dir = fate_tab.sum(0)
    wedge = []
    for i in range(nbin):
        row = fate_tab[i]
        if row[2] or row[3]:
            wedge.append({"from_deg": i * width, "to_deg": (i + 1) * width, "starts": int(row.sum()),
                          "factors_of_5": int(row[1]), "factors_of_29": int(row[2]), "cycle_of_five": int(row[3])})
    cyc_dirs = []
    for r_ in cycles3:
        cyc_dirs.append({"members": [gstr(z) for z in r_], "directions_deg": [round(fold(z), 2) for z in r_]})
    # a square box holds fewer directions near 22.5 degrees than a disc does: weight sec^2
    mid = (np.arange(nbin) + 0.5) * width
    wsq = 1 / np.cos(np.radians(mid)) ** 2 + 1 / np.cos(np.radians(45 - mid)) ** 2
    rate = fate_tab / np.maximum(fate_tab.sum(1, keepdims=True), 1)
    square_pred = {names[k]: float((rate[:, k] * wsq).sum() / wsq.sum()) for k in (1, 2, 3)}
    square_seen = {names[k]: sum(r["share"] for r in cyc_rows
                                 if (sorted(r["norms"]) == [5, 5]) == (k == 1)
                                 and (sorted(r["norms"]) == [29, 29]) == (k == 2)
                                 and (r["length"] == 5) == (k == 3)) for k in (1, 2, 3)}
    res["direction"] = {
        "one_step_bound_checked": 4000,
        "drift_30_digits_down_to_1e4": {"starts": len(drifts), "median_deg": float(np.median(drifts)),
                                         "max_deg": float(max(drifts))},
        "square_box_predicted_from_directions": square_pred, "square_box_400_seen": square_seen,
        "fate_by_direction": {"starts": n_dir, "bin_deg": width,
                              "shares": {names[k]: int(tot_dir[k]) / n_dir for k in names},
                              "range_deg": {names[k]: ranges[k] for k in names if tot_dir[k]},
                              "bins_with_29_or_five": wedge},
        "directions_of_the_cycles": cyc_dirs,
    }
    print(f"   direction mod 45 degrees: one step moves it by the angle of 1 + 1/(3z) (4,000 cases); from 30 digits "
          f"down to |z| < 10^4 it moved by at most {max(drifts):.4f} degrees in {len(drifts):,} orbits")
    print(f"   fate of {n_dir:,} random 12-digit starts, evenly spread in direction (folded to 0..22.5 degrees):")
    for k in names:
        if tot_dir[k]:
            print(f"      {names[k]}: {100 * int(tot_dir[k]) / n_dir:.2f}% of starts, directions "
                  f"{ranges[k][0]:.2f} to {ranges[k][1]:.2f}")
    for cd in cyc_dirs:
        print(f"      cycle {cd['members']}: directions {cd['directions_deg']}")
    print("      a square box, predicted from these rates: "
          + ", ".join(f"{k} {100 * v:.2f}%" for k, v in square_pred.items())
          + "; seen in the box of 400: " + ", ".join(f"{100 * v:.2f}%" for v in square_seen.values()))

    # E9. the Gaussian factor of every split prime below 10^7: where it ends, and its direction
    fate_p = Counter()
    by_dir = Counter()
    wrong_side = 0
    lo29, hi29 = ranges[2]
    for p, a, b in zip(P.tolist(), A.tolist(), B.tolist()):
        z = prim(a, b)
        phi = fold(z)
        while z not in ids3:
            z = step(z)
        lab = label_of[ids3[z]]
        fate_p[lab] += 1
        if lab == 2:
            by_dir["29, direction inside the range seen for 29"] += lo29 <= phi <= hi29
            wrong_side += not (lo29 - 0.5 <= phi <= hi29 + 0.5)
    zs = {}
    for k in (1, 2, 3):
        q = int(tot_dir[k]) / n_dir
        zs[names[k]] = (fate_p[k] / len(P) - q) / math.sqrt(q * (1 - q) * (1 / n_dir + 1 / len(P)))
    res["fate_of_prime_factors_z_against_even_directions"] = zs
    res["fate_of_prime_factors"] = {"primes": len(P), "ends": {names[k]: fate_p[k] for k in names},
                                    "shares": {names[k]: fate_p[k] / len(P) for k in names},
                                    "to_29_with_direction_in_range": by_dir["29, direction inside the range seen for 29"],
                                    "to_29_more_than_half_a_degree_outside": wrong_side}
    print(f"   the Gaussian factor of each of the {len(P):,} split primes below 10^7 ends at: "
          + ", ".join(f"{names[k]} {100 * fate_p[k] / len(P):.2f}%" for k in names))
    print("      against the random starts of even direction, z = "
          + ", ".join(f"{v:+.2f}" for v in zs.values()))

    # E7. Collatz and its mirror as the two coordinates of one Gaussian number
    for n in range(1, 100_001, 2):
        assert lam_div(3 * n, 1) == ((3 * n + 1) // 2, -((3 * n - 1) // 2))
    for n in range(2, 100_001, 2):
        assert lam_div(n, 0) == (n // 2, -(n // 2))

    # E10. the line beside the axis.  On z = X + 2i (X odd) a step has exactly three divisions; if the next one has
    #      three as well the result is X'' + 2i up to a unit, X'' = (9X + c)/8 with c the one of 1, -1, 5, -5 that
    #      makes it whole, and that happens exactly when X'' is odd.  The four fixed points X = -c are the two
    #      cycles of length two.
    def on_line(z):
        for a, b in (z, (-z[1], z[0]), (-z[0], -z[1]), (z[1], -z[0])):
            if b == 2:
                return a
        return None

    cmap = {1: 1, 7: -1, 5: 5, 3: -5}                    # c = -X mod 8, taken among 1, -1, 5, -5
    n_line = stay = 0
    for X in range(-200_001, 200_002, 2):
        z = prim(X, 2)
        assert on_line(z) == X
        z1, v1 = S_mu(z)
        assert v1 == 3
        z2, v2 = S_mu(z1)
        X2, rem = divmod(9 * X + cmap[(-X) % 8], 8)
        assert rem == 0 and (v2 == 3) == (X2 % 2 == 1)
        if v2 == 3:
            assert on_line(z2) == X2
            stay += 1
        n_line += 1
    two_cycles = {(-1, 2), (-1, -2), (-5, 2), (-5, -2)}
    assert {prim(-c, 2) for c in (1, -1, 5, -5)} == two_cycles
    runs = {}
    for X in range(1001, 400_002, 2):
        z, r = prim(X, 2), 0
        while z not in two_cycles:
            z, v = S_mu(z)
            if v != 3:
                break
            r += 1
        runs[r] = runs.get(r, 0) + 1
    n_runs = sum(runs.values())
    assert all(r % 2 == 1 for r in runs)
    # an orbit that passes through the line: the Gaussian factor of the prime 99,999,999,977
    z = prim(5261, 316184)
    assert norm(z) == 99_999_999_977
    vseq, on = [], []
    while z not in two_cycles and len(vseq) < 10_000:
        on.append(on_line(z) is not None)
        z, v = S_mu(z)
        vseq.append(v)
    best = cur = 0
    for v in vseq:
        cur = cur + 1 if v == 3 else 0
        best = max(best, cur)
    res["line"] = {"X_checked": n_line, "second_step_stays": stay,
                   "runs_from": "X + 2i, X odd, 1001 to 400001", "n_runs": n_runs,
                   "share_by_run_length": {str(r): runs[r] / n_runs for r in sorted(runs)},
                   "longest_run": max(runs),
                   "example": {"prime": 99_999_999_977, "factor": "5261 + 316184i", "steps": len(vseq),
                               "longest_run_of_three_divisions": best, "steps_on_the_line": int(sum(on))}}
    print(f"      example: the factor 5261 + 316184i of 99,999,999,977 takes {len(vseq)} steps to the factors of 5; "
          f"longest run of steps with exactly 3 divisions {best}; {sum(on)} of its steps start on the line")
    print(f"   the line X + 2i: {n_line:,} odd X checked: the first step has exactly 3 divisions; the second has 3 "
          f"exactly when (9X + c)/8 is odd ({stay:,} cases) and then lands on the line at that X")
    print("      runs of steps with exactly 3 divisions, X from 1001 to 400001: "
          + ", ".join(f"{r}: {runs[r] / n_runs:.4f}" for r in sorted(runs)[:6]) + f", longest {max(runs)}")

    # for the figure: three maps from one start, and the map of destinies
    z0 = (27, 14)
    tracks = {}
    for name, f, nmax in (("the two coordinates", product_map, 130), ("fixed + 1", fixed_map, 130),
                          ("turned + 1", turned_step, 130)):
        z, tr = z0, []
        for _ in range(nmax):
            tr.append(max(norm(z), 1))
            z = f(z)
        tracks[name] = tr
    Rf = 90
    img = np.zeros((2 * Rf + 1, 2 * Rf + 1), dtype=int)
    for a in range(-Rf, Rf + 1):
        for b in range(-Rf, Rf + 1):
            if (a, b) == (0, 0):
                continue
            (x, y), _ = odd_part(a, b)
            img[b + Rf, a + Rf] = label_of[ids3[prim(x, y)]]
    return res, (tracks, z0, img, Rf)


# ============================================================ F. 2 and 3 seen from p
def qindex(x: int, a: int, b: int, p: int) -> int:
    """j with x^((p-1)/4) = i^j modulo the Gaussian prime a + bi (where i = -a/b mod p)"""
    im = (-a * pow(b, -1, p)) % p
    v = pow(x, (p - 1) // 4, p)
    for j in range(4):
        if v == pow(im, j, p):
            return j
    raise AssertionError


def part_f(P, A, B):
    print("F. 2 and 3 seen from p", flush=True)
    n = 0
    tab3 = {}
    primes = []
    for p, a, b in zip(P.tolist(), A.tolist(), B.tolist()):
        if p > 200_000:
            break
        a1, b1 = prim(a, b)
        j2 = qindex(2, a1, b1, p)
        assert j2 == (a1 * b1 // 2) % 4                      # Gauss
        j3 = qindex(3, a1, b1, p)
        key = (a1 % 3, b1 % 3, p % 8)
        assert tab3.setdefault(key, j3) == j3                # reciprocity: a function of the address
        primes.append((p, a1, b1, j2, j3))
        n += 1
    # a split prime divides 2^e - 3^s only if e*j2 = s*j3 mod 4
    events = 0
    allowed_share = []
    for p, a1, b1, j2, j3 in primes:
        allowed_share.append(sum(1 for e in range(4) for s in range(4) if (e * j2 - s * j3) % 4 == 0) / 16)
        if p > 3000:
            continue
        pw2 = [pow(2, e, p) for e in range(240)]
        where = {}
        for e, x in enumerate(pw2):
            where.setdefault(x, []).append(e)
        for s in range(240):
            for e in where.get(pow(3, s, p), ()):
                assert (e * j2 - s * j3) % 4 == 0
                events += 1
    rows = [{"p": p, "pi": gstr((a1, b1)), "j2": j2, "j3": j3,
             "allowed": [(e, s) for e in range(4) for s in range(4) if (e * j2 - s * j3) % 4 == 0]}
            for p, a1, b1, j2, j3 in primes[:8]]
    res = {"primes": n, "j3_table": {f"a={k[0]} mod 3, b={k[1]} mod 3, p={k[2]} mod 8": v for k, v in sorted(tab3.items())},
           "divisibility_events_checked": events, "mean_share_of_exponent_pairs_allowed": float(np.mean(allowed_share)),
           "rows": rows}
    print(f"   {n:,} split primes below 200,000: the index of 2 is a*b/2 mod 4 (Gauss), "
          f"the index of 3 is a function of (a mod 3, b mod 3, p mod 8)")
    print(f"   p | 2^e - 3^s forces e*j2 = s*j3 mod 4: {events:,} cases with e, s < 240, p < 3000, no exception")
    print(f"   on average {100 * float(np.mean(allowed_share)):.1f}% of the 16 pairs (e, s) mod 4 are allowed")
    return res


# ============================================================ figure
def figure(res_a, res_b, extra_a, PAB, extra_e, res_e):
    P, A, B = PAB
    tracks, z0, img, Rf = extra_e
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 10.4))
    fig.subplots_adjust(wspace=0.27, hspace=0.36, top=0.9)

    # (a) split primes as lattice points, coloured by how often 2 divides b
    ax = axes[0, 0]
    lim = 46
    sel = (A < lim) & (B < lim)
    a, b = A[sel], B[sel]
    vb = np.array([v2(int(x)) for x in b])
    for cond, col, lab in ((vb == 1, BLUE, "b = 2 mod 4:  p = 5 mod 8"),
                           (vb == 2, ORANGE, "b = 4 mod 8:  2 is a square, not a 4th power, mod p"),
                           (vb >= 3, AQUA, "b = 0 mod 8:  2 is a 4th power mod p (Gauss)")):
        ax.scatter(a[cond], b[cond], s=30, color=col, label=lab, zorder=3, linewidths=0)
    ax.annotate("5 = 1² + 2²", (1, 2), xytext=(9, -13), textcoords="offset points", fontsize=8, color=INK,
                arrowprops={"arrowstyle": "-", "color": INK2, "lw": 0.7})
    ax.set_xlim(-1, lim)
    ax.set_ylim(-3.5, lim + 11)
    ax.set_aspect("equal")
    ax.set_xlabel("a (odd)")
    ax.set_ylabel("b (even)")
    ax.legend(loc="upper left", fontsize=8.2, frameon=False, handletextpad=0.3)
    ax.set_title("(a) Split primes p = a² + b² as lattice points")

    # (b) houses on the road 1 mod 4 by number of addresses
    ax = axes[0, 1]
    bc = res_a["by_number_of_addresses"]
    keys = [0, 1, 2, 3, 4]
    tot = [bc.get(k, {"houses": 0})["houses"] for k in keys]
    pr = [bc.get(k, {"prime": 0})["prime"] for k in keys]
    more = sum(v["houses"] for k, v in bc.items() if k >= 5)
    tot.append(more)
    pr.append(0)
    xs = np.arange(len(tot))
    comp = [t - q for t, q in zip(tot, pr)]
    ax.bar(xs, pr, width=0.62, color=BLUE, label="the number is prime", zorder=3)
    ax.bar(xs, comp, width=0.62, bottom=[q + (1200 if q else 0) for q in pr], color=ORANGE,
           label="the number is composite", zorder=3)
    for x, t in zip(xs, tot):
        ax.text(x, t + 4500, f"{t:,}", ha="center", va="bottom", fontsize=8.5, color=INK)
    ax.set_xticks(xs)
    ax.set_xticklabels(["0", "1", "2", "3", "4", "5 or more"])
    ax.set_xlabel("addresses: ways to write 1 + 4t = a² + b²")
    ax.set_ylabel(f"houses t below {res_a['houses'] + 1:,}")
    ax.set_ylim(0, max(tot) * 1.14)
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{int(v):,}"))
    ax.legend(loc="upper right", fontsize=8.5, frameon=False)
    ax.grid(axis="x", visible=False)
    ax.set_title("(b) Houses on the road 1 mod 4, by addresses")

    # (c) the fourth-power digit, road by road
    ax = axes[0, 2]
    rows = res_b["quartic_share_by_road_64"]
    xs = np.arange(len(rows))
    ax.axhline(0.5, color=INK2, lw=1.0, ls="--", zorder=2)
    ax.errorbar(xs, [r["share"] for r in rows], yerr=[2 * r["sd"] for r in rows], fmt="o", color=BLUE,
                ecolor=BLUE, elinewidth=1.4, capsize=3, ms=6, zorder=3,
                label="share of primes with 2 a 4th power (bar: 2 standard errors)")
    ax.set_xticks(xs)
    ax.set_xticklabels([str(r["road"]) for r in rows])
    ax.set_ylim(0.47, 0.53)
    ax.set_xlabel("road of p: residue mod 64 (the eight roads inside 1 mod 8)")
    ax.set_ylabel("share")
    ax.text(0.02, 0.06, f"128 roads mod 1024: chi-square {res_b['quartic_vs_road']['chi2']:.0f} "
                        f"on {res_b['quartic_vs_road']['df']} degrees of freedom",
            transform=ax.transAxes, fontsize=8.5, color=INK2)
    ax.legend(loc="upper left", fontsize=8.2, frameon=False)
    ax.set_title("(c) The new digit is on no road")

    # (d) powers of one Gaussian prime: a thread in the district
    ax = axes[1, 0]
    ax.grid(False)
    mm = 6
    mod = 1 << mm
    dx = [x for x in range(mod) for y in range(mod) if is_primary(x, y)]
    dy = [y for x in range(mod) for y in range(mod) if is_primary(x, y)]
    ax.scatter(dx, dy, s=13, marker="s", color=GRID, zorder=2, linewidths=0,
               label=f"the sheet: {len(dx)} residues that are 1 mod 2 + 2i")
    pi5 = prim(1, 2)
    z, pts = (1, 0), []
    for _ in range(1 << (mm - 1)):
        pts.append(z)
        z = gmul(z, pi5, mod)
    assert z == (1, 0)
    ax.scatter([p_[0] for p_ in pts], [p_[1] for p_ in pts], s=22, marker="s", color=BLUE, zorder=3, linewidths=0,
               label=f"the {len(pts)} powers of −1 + 2i (a factor of 5)")
    ax.set_xlim(-1.5, mod + 0.5)
    ax.set_ylim(-1.5, mod + 13)
    ax.set_aspect("equal")
    ax.set_xticks(range(0, mod + 1, 16))
    ax.set_yticks(range(0, mod + 1, 16))
    ax.set_xlabel("real part mod 64")
    ax.set_ylabel("imaginary part mod 64")
    ax.legend(loc="upper left", fontsize=8.3, frameon=False, handletextpad=0.3)
    ax.set_title("(d) Powers of one Gaussian prime: a thread")

    # (e) three Gaussian maps from one start
    ax = axes[1, 1]
    for name, col in (("the two coordinates", BLUE), ("fixed + 1", ORANGE), ("turned + 1", AQUA)):
        tr = tracks[name]
        ax.plot(range(len(tr)), [0.5 * math.log10(t) for t in tr], color=col, lw=1.8, label=name, zorder=3)
    ax.set_xlabel("steps")
    ax.set_ylabel("size of z (log₁₀ of |z|)")
    ax.legend(loc="upper left", fontsize=8.8, frameon=False, title=f"start {z0[0]} + {z0[1]}i", title_fontsize=8.8)
    ax.set_title("(e) Three Gaussian maps from one start")

    # (f) where each start ends under the turned map
    ax = axes[1, 2]
    ax.grid(False)
    cmap = hstyle.ListedColormap(["#ffffff", BLUE, ORANGE, AQUA, INK])
    ax.imshow(img, origin="lower", extent=(-Rf - 0.5, Rf + 0.5, -Rf - 0.5, Rf + 0.5), cmap=cmap, vmin=0, vmax=4,
              interpolation="nearest", zorder=2)
    share = {1: 0.0, 2: 0.0, 3: 0.0, 4: 0.0}
    for r in res_e["turned_map"]["cycles"]:
        norms = sorted(r["norms"])
        lab = 1 if norms == [5, 5] else 2 if norms == [29, 29] else 4 if norms == [1] else 3
        share[lab] += r["share"]
    for lab, col, text in ((1, BLUE, "the two factors of 5"), (2, ORANGE, "the two factors of 29"),
                           (3, AQUA, "one of two cycles of five"), (4, INK, "the number 1")):
        ax.scatter([], [], s=40, marker="s", color=col, label=f"{text}: {100 * share[lab]:.1f}%")
    ax.set_xlim(-Rf - 0.5, Rf + 0.5)
    ax.set_ylim(-Rf - 0.5, Rf + 48)
    ax.set_aspect("equal")
    ax.set_xlabel("real part of the start")
    ax.set_ylabel("imaginary part of the start")
    ax.legend(loc="upper left", fontsize=8.3, frameon=False, ncol=2, columnspacing=1.0, handletextpad=0.3,
              title="the start ends at (share of the box of 400)", title_fontsize=8.3)
    ax.set_title("(f) Where each start ends, turned map")

    fig.suptitle("The Gaussian lens", x=0.125, y=0.955, ha="left", fontsize=14, fontweight="bold", color=INK)
    out = slib.RESULTS / "s16_gaussian_lens.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")


def main():
    t0 = time.time()
    res_a, extra_a = part_a()
    res_b, PAB = part_b()
    res_c = part_c(*PAB)
    res_d = part_d()
    res_e, extra_e = part_e(*PAB)
    res_f = part_f(*PAB)
    figure(res_a, res_b, extra_a, PAB, extra_e, res_e)
    slib.save_json("s16_gaussian_lens", {"A": res_a, "B": res_b, "C": res_c, "D": res_d, "E": res_e, "F": res_f})
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
