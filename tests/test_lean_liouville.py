"""Exact cross-checks of the unconditional statements in lean/CollatzHopf/Collatz/Liouville.lean.

The conditional theorems there (those with `LiouvilleLogSaving` or `AffineCorrectedElliott` as a
hypothesis) cannot be tested by a finite computation; research/openai-math-results/scripts/
liouville_step.py measures them.  What is tested here is every identity the conditional proofs
rest on, restated independently of the `collatz` package and of that script.
"""

import pytest


def T(n):
    """Terras map on Z (PoSW.T)."""
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def iterate(k, n):
    for _ in range(k):
        n = T(n)
    return n


def odds(k, n):
    s = 0
    for _ in range(k):
        s += n % 2
        n = T(n)
    return s


def liouville(n):
    """(-1)^(number of prime factors with multiplicity); 0 at n = 0, as in Mathlib."""
    if n == 0:
        return 0
    sign, p = 1, 2
    while p * p <= n:
        while n % p == 0:
            n //= p
            sign = -sign
        p += 1
    return -sign if n > 1 else sign


def step_corr(k, n):
    """stepCorr k n = liouville n * liouville (T^k n)."""
    return liouville(n) * liouville(iterate(k, n))


def test_liouville_basics():
    """liouville_zero, liouville_two_mul, liouville_two_pow_mul, liouville_mul_self."""
    assert liouville(0) == 0 and liouville(1) == 1
    for m in range(0, 400):
        assert liouville(2 * m) == -liouville(m)
        for k in range(0, 8):
            assert liouville(2 ** k * m) == (-1) ** k * liouville(m)
        if m:
            assert liouville(m) ** 2 == 1


@pytest.mark.parametrize("k", range(0, 11))
def test_odds_pos_of_not_dvd(k):
    for n in range(-600, 601):
        if n % 2 ** k != 0:
            assert odds(k, n) > 0


@pytest.mark.parametrize("k", range(0, 11))
def test_iterate_two_pow_mul(k):
    for m in range(-50, 51):
        assert iterate(k, 2 ** k * m) == m


@pytest.mark.parametrize("k", range(0, 10))
def test_iterate_class_and_forms_not_proportional(k):
    """iterate_class, toNat_iterate_class, class_forms_not_proportional, iterate_nonneg."""
    for r in range(0, 2 ** k):
        s, d = odds(k, r), iterate(k, r)
        assert d >= 0
        for t in range(0, 12):
            assert iterate(k, 2 ** k * t + r) == 3 ** s * t + d
        if s > 0:
            assert 2 ** k * d != 3 ** s * r
            assert 2 ** k * d - 3 ** s * r > 0          # the carry
        else:
            assert r == 0                                 # only the class of 0 has no odd step


@pytest.mark.parametrize("k", range(0, 8))
def test_step_corr_on_multiples_of_two_pow(k):
    """stepCorr_two_pow_mul and sum_even_class."""
    for m in range(1, 200):
        assert step_corr(k, 2 ** k * m) == (-1) ** k
    M = 37
    assert sum(step_corr(k, 2 ** k * t) for t in range(M + 1)) == (-1) ** k * M


@pytest.mark.parametrize("k", range(0, 7))
def test_average_identity(k):
    """The exact identity behind liouville_iterate_average_of_logSaving:
    sum_{n < 2^k M} stepCorr k n - (-1)^k (M - 1) = sum over classes r != 0 of the class sums,
    each class sum being a two-point sum of the forms 2^k t + r and 3^s t + d."""
    M = 60
    total = sum(step_corr(k, n) for n in range(2 ** k * M))
    classes = 0
    for r in range(1, 2 ** k):
        s, d = odds(k, r), iterate(k, r)
        classes += sum(liouville(2 ** k * t + r) * liouville(3 ** s * t + d) for t in range(M))
    assert total - (-1) ** k * (M - 1) == classes


def test_odd_step_forms():
    """T_two_mul_add_one, and the determinants used for the mirror and the cousin."""
    for t in range(0, 500):
        assert T(2 * t + 1) == 3 * t + 2
        assert (3 * (2 * t + 1) - 1) // 2 == 3 * t + 1      # mirror 3x - 1
        assert (5 * (2 * t + 1) + 1) // 2 == 5 * t + 3      # cousin 5x + 1
    assert 2 * 2 != 3 * 1 and 2 * 1 != 3 * 1 and 2 * 3 != 5 * 1


def test_sum_range_identities():
    """sum_range_add_eq and sum_range_mul, on an arbitrary integer sequence."""
    g = [((7 * i * i + 3 * i) % 11) - 5 for i in range(400)]
    for M in range(0, 30):
        assert sum(g[:M]) + g[M] == g[0] + sum(g[1:M + 1])
    for K in range(1, 9):
        for M in range(0, 12):
            assert sum(g[:K * M]) == sum(g[K * t + r] for r in range(K) for t in range(M))
