"""A registry of measurements: on a number, and on its orbit.

Two families, kept apart on purpose.

Properties of n are computed without running the Collatz map: size, binary
and ternary digits, and the classical arithmetic functions (number and sum of
divisors, totient, Moebius, radical, largest prime factor).

Properties of the orbit need the map run all the way to 1: length, odd and
even steps, peak, sums, the last odd value before the final halvings.

The question the registry serves: how much of each orbit property can a
description of n predict? See research/collatz-tree-and-orbit-properties/.

Each family has a single-integer function returning a dict of exact Python
integers, and a batch function returning a DataFrame with the same columns.

Two exact identities tie the orbit totals together (`sum_ledger`,
`product_ledger`). Both are elementary telescoping; the second is the orbit
formula of Boehm and Sontacchi 1978, and `stretch` is the quantity Rozier
2017 bounds.
"""

from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
import pandas as pd

__all__ = [
    "N_COLUMNS",
    "ORBIT_COLUMNS",
    "n_properties",
    "n_table",
    "orbit_properties",
    "orbit_table",
    "orbit_arithmetic",
    "factor_echo",
    "sum_ledger",
    "product_ledger",
]

N_COLUMNS = [
    "n",
    "bit_length",
    "popcount",
    "v2",
    "v3",
    "trailing_ones",
    "digit_sum_3",
    "digit_sum_10",
    "is_prime",
    "omega",
    "big_omega",
    "tau",
    "sigma",
    "phi",
    "mobius",
    "radical",
    "largest_prime_factor",
    "squarefree",
]

ORBIT_COLUMNS = [
    "n",
    "total_steps",
    "odd_steps",
    "even_steps",
    "dropping_time",
    "dropping_odd_steps",
    "peak",
    "peak_step",
    "orbit_sum",
    "odd_sum",
    "even_sum",
    "entry_odd",
    "records",
    "max_alpha",
    "log2_stretch",
]

_LOG2_3 = math.log2(3)


# ---------------------------------------------------------------------------
# Properties of n
# ---------------------------------------------------------------------------

def _valuation(n, p):
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def _digit_sum(n, base):
    s = 0
    while n:
        s += n % base
        n //= base
    return s


def _factorize(n):
    """Prime factorization of n >= 1 as a list of (prime, exponent), primes ascending."""
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        out.append((n, 1))
    return out


def n_properties(n):
    """Measurements on n that do not run the Collatz map.

    Keys (see N_COLUMNS):
    - bit_length, popcount: size in bits, number of 1 bits
    - v2, v3: how many times 2 and 3 divide n
    - trailing_ones: v2(n + 1), the run of 1s ending the binary form
    - digit_sum_3, digit_sum_10: digit sums in base 3 and base 10
    - is_prime, squarefree
    - omega, big_omega: prime factors without and with repeats
    - tau, sigma: number and sum of divisors
    - phi: Euler's totient
    - mobius: 0 if a square divides n, else (-1)^omega
    - radical: product of the distinct primes; largest_prime_factor (1 for n = 1)

    Example: n_properties(12)["sigma"] = 28, n_properties(12)["tau"] = 6.
    """
    if n <= 0:
        raise ValueError("n must be a positive integer")
    factors = _factorize(n)
    tau = sigma = radical = 1
    phi = n
    for p, e in factors:
        tau *= e + 1
        sigma *= (p ** (e + 1) - 1) // (p - 1)
        phi = phi // p * (p - 1)
        radical *= p
    squarefree = all(e == 1 for _, e in factors)
    return {
        "n": n,
        "bit_length": n.bit_length(),
        "popcount": bin(n).count("1"),
        "v2": _valuation(n, 2),
        "v3": _valuation(n, 3),
        "trailing_ones": _valuation(n + 1, 2),
        "digit_sum_3": _digit_sum(n, 3),
        "digit_sum_10": _digit_sum(n, 10),
        "is_prime": len(factors) == 1 and factors[0][1] == 1,
        "omega": len(factors),
        "big_omega": sum(e for _, e in factors),
        "tau": tau,
        "sigma": sigma,
        "phi": phi,
        "mobius": (-1) ** len(factors) if squarefree else 0,
        "radical": radical,
        "largest_prime_factor": factors[-1][0] if factors else 1,
        "squarefree": squarefree,
    }


def _vec_valuation(n, p):
    k = np.zeros(len(n), dtype=np.int64)
    rem = n.copy()
    mask = rem % p == 0
    while mask.any():
        rem[mask] //= p
        k[mask] += 1
        mask = mask & (rem % p == 0)
    return k


def _vec_digit_sum(n, base):
    s = np.zeros(len(n), dtype=np.int64)
    rem = n.copy()
    while rem.any():
        s += rem % base
        rem //= base
    return s


def n_table(limit):
    """`n_properties` for every n = 1 .. limit, as a DataFrame (columns N_COLUMNS).

    Factorizations come from a smallest-prime-factor sieve, so a million rows
    take a second or two.
    """
    if limit <= 0:
        raise ValueError("limit must be a positive integer")
    n = np.arange(1, limit + 1, dtype=np.int64)

    spf = np.arange(limit + 1, dtype=np.int64)
    for p in range(2, math.isqrt(limit) + 1):
        if spf[p] == p:
            spf[p * p :: p] = np.minimum(spf[p * p :: p], p)

    omega = np.zeros(limit, dtype=np.int64)
    big_omega = np.zeros(limit, dtype=np.int64)
    tau = np.ones(limit, dtype=np.int64)
    sigma = np.ones(limit, dtype=np.int64)
    phi = n.copy()
    mobius = np.ones(limit, dtype=np.int64)
    radical = np.ones(limit, dtype=np.int64)
    largest = np.ones(limit, dtype=np.int64)

    rem = n.copy()
    while True:
        active = rem > 1
        if not active.any():
            break
        p = np.where(active, spf[rem], 2)
        e = np.zeros(limit, dtype=np.int64)
        mask = active.copy()
        while mask.any():
            rem[mask] //= p[mask]
            e[mask] += 1
            mask = mask & (rem % p == 0)
        omega[active] += 1
        big_omega[active] += e[active]
        tau[active] *= e[active] + 1
        sigma[active] *= (p[active] ** (e[active] + 1) - 1) // (p[active] - 1)
        phi[active] = phi[active] // p[active] * (p[active] - 1)
        mobius[active] = np.where(e[active] > 1, 0, -mobius[active])
        radical[active] *= p[active]
        largest[active] = p[active]

    bit_length = np.zeros(limit, dtype=np.int64)
    popcount = np.zeros(limit, dtype=np.int64)
    shifted = n.copy()
    while shifted.any():
        bit_length += shifted > 0
        popcount += shifted & 1
        shifted >>= 1

    return pd.DataFrame(
        {
            "n": n,
            "bit_length": bit_length,
            "popcount": popcount,
            "v2": _vec_valuation(n, 2),
            "v3": _vec_valuation(n, 3),
            "trailing_ones": _vec_valuation(n + 1, 2),
            "digit_sum_3": _vec_digit_sum(n, 3),
            "digit_sum_10": _vec_digit_sum(n, 10),
            "is_prime": (spf[1:] == n) & (n > 1),
            "omega": omega,
            "big_omega": big_omega,
            "tau": tau,
            "sigma": sigma,
            "phi": phi,
            "mobius": mobius,
            "radical": radical,
            "largest_prime_factor": largest,
            "squarefree": mobius != 0,
        },
        columns=N_COLUMNS,
    )


# ---------------------------------------------------------------------------
# Properties of the orbit
# ---------------------------------------------------------------------------

def orbit_properties(n):
    """Measurements on the whole orbit of n, from n down to 1.

    Keys (ORBIT_COLUMNS, plus the exact `stretch`):
    - total_steps: steps to reach 1 (the depth of n in the Collatz tree)
    - odd_steps, even_steps: how many 3x+1 steps and how many halvings
    - dropping_time, dropping_odd_steps: steps, and 3x+1 steps, until the
      first value below n (both 0 for n = 1)
    - peak, peak_step: the largest value and the step at which it occurs
    - orbit_sum, odd_sum, even_sum: every value added up (n and the final 1
      included), in total and by parity
    - entry_odd: the last odd value above 1 (0 if the orbit has none)
    - records: how many times the orbit rises above everything before it
    - max_alpha: the longest run of halvings that follows a 3x+1 step
    - stretch: the product of (1 + 1/(3x)) over the odd values x above 1, an
      exact Fraction; log2_stretch is its base-2 logarithm

    Example: orbit_properties(27)["peak"] = 9232, reached at step 77 of 111.
    """
    if n <= 0:
        raise ValueError("n must be a positive integer")
    start = n
    steps = odd_steps = even_steps = 0
    dropping_time = dropping_odd = 0
    dropped = start == 1
    peak, peak_step = n, 0
    odd_sum = n if n % 2 else 0
    even_sum = 0 if n % 2 else n
    entry_odd = n if (n % 2 and n > 1) else 0
    records = 0
    run = max_alpha = 0
    seen_odd = False
    stretch = Fraction(1)
    while n != 1:
        if n % 2:
            stretch *= Fraction(3 * n + 1, 3 * n)
            odd_steps += 1
            if not dropped:
                dropping_odd += 1
            seen_odd = True
            run = 0
            n = 3 * n + 1
        else:
            even_steps += 1
            run += 1
            if seen_odd and run > max_alpha:
                max_alpha = run
            n >>= 1
        steps += 1
        if n % 2:
            odd_sum += n
            if n > 1:
                entry_odd = n
        else:
            even_sum += n
        if n > peak:
            peak, peak_step = n, steps
            records += 1
        if not dropped and n < start:
            dropped = True
            dropping_time = steps
    return {
        "n": start,
        "total_steps": steps,
        "odd_steps": odd_steps,
        "even_steps": even_steps,
        "dropping_time": dropping_time,
        "dropping_odd_steps": dropping_odd,
        "peak": peak,
        "peak_step": peak_step,
        "orbit_sum": odd_sum + even_sum,
        "odd_sum": odd_sum,
        "even_sum": even_sum,
        "entry_odd": entry_odd,
        "records": records,
        "max_alpha": max_alpha,
        "log2_stretch": math.log2(stretch.numerator) - math.log2(stretch.denominator),
        "stretch": stretch,
    }


def orbit_table(limit, start=1):
    """`orbit_properties` for every n = start .. limit, as a DataFrame.

    Columns are ORBIT_COLUMNS (the exact Fraction `stretch` is left out;
    `log2_stretch` is computed as even_steps - odd_steps * log2(3) - log2(n)).
    All orbits are stepped together with numpy, in 64-bit integers: safe for
    limits up to 10^8, where the largest value any orbit reaches is below 10^16.
    """
    if start <= 0 or limit < start:
        raise ValueError("need 1 <= start <= limit")
    n0 = np.arange(start, limit + 1, dtype=np.int64)
    size = len(n0)
    is_odd0 = (n0 & 1) == 1

    total = np.zeros(size, dtype=np.int64)
    odd_steps = np.zeros(size, dtype=np.int64)
    even_steps = np.zeros(size, dtype=np.int64)
    dropping_time = np.zeros(size, dtype=np.int64)
    dropping_odd = np.zeros(size, dtype=np.int64)
    peak = n0.copy()
    peak_step = np.zeros(size, dtype=np.int64)
    odd_sum = np.where(is_odd0, n0, 0)
    even_sum = np.where(is_odd0, 0, n0)
    entry_odd = np.where(is_odd0 & (n0 > 1), n0, 0)
    records = np.zeros(size, dtype=np.int64)
    max_alpha = np.zeros(size, dtype=np.int64)
    dropped = n0 == 1

    idx = np.flatnonzero(n0 > 1)
    cur = n0[idx].copy()
    run = np.zeros(len(idx), dtype=np.int64)
    seen_odd = np.zeros(len(idx), dtype=bool)
    t = 0
    while len(idx):
        t += 1
        odd = (cur & 1) == 1
        even = ~odd
        odd_steps[idx[odd]] += 1
        even_steps[idx[even]] += 1
        not_dropped = ~dropped[idx]
        dropping_odd[idx[not_dropped & odd]] += 1
        run = np.where(odd, 0, run + 1)
        seen_odd |= odd
        grow = seen_odd & even
        max_alpha[idx[grow]] = np.maximum(max_alpha[idx[grow]], run[grow])

        cur = np.where(odd, 3 * cur + 1, cur >> 1)

        now_odd = (cur & 1) == 1
        odd_sum[idx[now_odd]] += cur[now_odd]
        even_sum[idx[~now_odd]] += cur[~now_odd]
        enters = now_odd & (cur > 1)
        entry_odd[idx[enters]] = cur[enters]
        higher = cur > peak[idx]
        peak[idx[higher]] = cur[higher]
        peak_step[idx[higher]] = t
        records[idx[higher]] += 1
        newly = not_dropped & (cur < n0[idx])
        dropping_time[idx[newly]] = t
        dropped[idx[newly]] = True

        done = cur == 1
        total[idx[done]] = t
        keep = ~done
        idx, cur, run, seen_odd = idx[keep], cur[keep], run[keep], seen_odd[keep]

    return pd.DataFrame(
        {
            "n": n0,
            "total_steps": total,
            "odd_steps": odd_steps,
            "even_steps": even_steps,
            "dropping_time": dropping_time,
            "dropping_odd_steps": dropping_odd,
            "peak": peak,
            "peak_step": peak_step,
            "orbit_sum": odd_sum + even_sum,
            "odd_sum": odd_sum,
            "even_sum": even_sum,
            "entry_odd": entry_odd,
            "records": records,
            "max_alpha": max_alpha,
            "log2_stretch": even_steps - odd_steps * _LOG2_3 - np.log2(n0),
        },
        columns=ORBIT_COLUMNS,
    )


# ---------------------------------------------------------------------------
# Ledgers
# ---------------------------------------------------------------------------

def sum_ledger(n):
    """Residual of the sum identity; 0 for every n.

        even_sum = 4 * odd_sum + 2 * odd_steps - 6 + 2n

    Why: every value after the first is 3x + 1 for an odd x or e/2 for an
    even e. Adding those up gives (sum - n) = 3 * (odd_sum - 1) + odd_steps
    + even_sum / 2, which rearranges to the line above.
    """
    p = orbit_properties(n)
    return p["even_sum"] - (4 * p["odd_sum"] + 2 * p["odd_steps"] - 6 + 2 * n)


def product_ledger(n):
    """Residual of the product identity; 0 for every n.

        2^even_steps = 3^odd_steps * n * stretch

    Why: each odd step multiplies by 3 * (1 + 1/(3x)), each halving divides
    by 2, and the orbit ends at 1.
    """
    p = orbit_properties(n)
    return Fraction(2) ** p["even_steps"] - Fraction(3) ** p["odd_steps"] * n * p["stretch"]


# ---------------------------------------------------------------------------
# Arithmetic of the values an orbit visits
# ---------------------------------------------------------------------------

def orbit_arithmetic(n, primes=(5, 7, 11, 13)):
    """Arithmetic of the odd values above 1 on the orbit of n.

    Returns counts over those values: how many there are (`odd_values`), how
    many are prime (`primes`), multiples of 3 (`multiples_of_3`), squarefree
    (`squarefree`), the totals of their prime-factor counts (`sum_omega`,
    `sum_big_omega`), how many each small prime divides (`div_5`, ...), and
    `sum_inv_log`, the sum of 1/ln(x), which is the number of primes a random
    integer of the same sizes would give.

    After the first odd step no value is a multiple of 3, so `multiples_of_3`
    is 1 when the odd part of n is a multiple of 3 and 0 otherwise.

    Example: orbit_arithmetic(3)["primes"] = 2   # 3 and 5
    """
    from sympy import factorint

    if n <= 0:
        raise ValueError("n must be a positive integer")
    out = {
        "odd_values": 0,
        "primes": 0,
        "multiples_of_3": 0,
        "squarefree": 0,
        "sum_omega": 0,
        "sum_big_omega": 0,
        "sum_inv_log": 0.0,
    }
    out.update({f"div_{p}": 0 for p in primes})
    while n != 1:
        if n % 2:
            f = factorint(n)
            out["odd_values"] += 1
            out["primes"] += len(f) == 1 and next(iter(f.values())) == 1
            out["multiples_of_3"] += n % 3 == 0
            out["squarefree"] += all(e == 1 for e in f.values())
            out["sum_omega"] += len(f)
            out["sum_big_omega"] += sum(f.values())
            out["sum_inv_log"] += 1 / math.log(n)
            for p in primes:
                out[f"div_{p}"] += n % p == 0
            n = 3 * n + 1
        else:
            n >>= 1
    return out


def factor_echo(p, lags):
    """Chance that the prime p >= 5 divides the j-th odd value after n, given that p divides n, for j = 1 .. lags.

    Exact, as a list of Fractions. x and 3x + 1 share no factor, so the first
    entry is always 0: a prime factor of n never divides the next odd value.
    After that the remainder mod p follows a walk: multiply by 3, add 1, then
    divide by 2 exactly k times, where k = 1, 2, 3, ... has chance 1/2, 1/4,
    1/8, ... independently of the remainder. The entries are the chances that
    the walk started at 0 is back at 0.

    Example: factor_echo(5, 2) = [Fraction(0), Fraction(8, 15)]
    """
    if p < 5 or any(p % q == 0 for q in range(2, int(p ** 0.5) + 1)):
        raise ValueError("p must be a prime, 5 or larger")
    order, x = 1, 2 % p
    while x != 1:
        x = x * 2 % p
        order += 1
    # chance that the number of halvings is r modulo the order of 2
    weights = {r: Fraction(1, 2 ** r) / (1 - Fraction(1, 2 ** order)) for r in range(1, order + 1)}
    step = [[Fraction(0)] * p for _ in range(p)]
    for a in range(p):
        for r, w in weights.items():
            step[a][(3 * a + 1) * pow(2, -r, p) % p] += w
    row = [Fraction(0)] * p
    row[0] = Fraction(1)
    out = []
    for _ in range(lags):
        row = [sum(row[a] * step[a][b] for a in range(p)) for b in range(p)]
        out.append(row[0])
    return out
