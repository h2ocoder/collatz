"""Tests for collatz.properties: measurements on n, on its orbit, and the ledgers that tie them."""

from fractions import Fraction

import pandas as pd
import pytest

from collatz.core import orbit, stopping_time, total_stopping_time
from collatz.dropping import orbital_oddity
from collatz.properties import (
    N_COLUMNS,
    ORBIT_COLUMNS,
    factor_echo,
    n_properties,
    n_table,
    orbit_arithmetic,
    orbit_properties,
    orbit_table,
    product_ledger,
    sum_ledger,
)
from collatz.tree import odd_parent


# ---- properties of n ----

def test_n_properties_of_12():
    """12 = 2^2 * 3 = 1100 in binary = 110 in base 3."""
    p = n_properties(12)
    assert p["bit_length"] == 4
    assert p["popcount"] == 2
    assert p["v2"] == 2
    assert p["v3"] == 1
    assert p["trailing_ones"] == 0
    assert p["digit_sum_3"] == 2
    assert p["digit_sum_10"] == 3
    assert p["omega"] == 2
    assert p["big_omega"] == 3
    assert p["tau"] == 6
    assert p["sigma"] == 28
    assert p["phi"] == 4
    assert p["mobius"] == 0
    assert p["radical"] == 6
    assert p["largest_prime_factor"] == 3
    assert p["is_prime"] is False
    assert p["squarefree"] is False


def test_n_properties_of_one_and_of_a_prime():
    one = n_properties(1)
    assert (one["omega"], one["big_omega"], one["tau"], one["sigma"], one["phi"]) == (0, 0, 1, 1, 1)
    assert (one["mobius"], one["radical"], one["largest_prime_factor"]) == (1, 1, 1)
    assert one["is_prime"] is False and one["squarefree"] is True
    p = n_properties(31)  # 11111 in binary
    assert p["is_prime"] is True
    assert (p["tau"], p["sigma"], p["phi"], p["mobius"]) == (2, 32, 30, -1)
    assert p["trailing_ones"] == 5 == p["popcount"]


def test_n_properties_classical_identities():
    """Sum over divisors of phi is n; sigma and tau by direct count."""
    for n in range(1, 400):
        p = n_properties(n)
        divisors = [d for d in range(1, n + 1) if n % d == 0]
        assert p["tau"] == len(divisors)
        assert p["sigma"] == sum(divisors)
        assert sum(n_properties(d)["phi"] for d in divisors) == n
        assert p["squarefree"] == (p["mobius"] != 0)


def test_n_table_matches_single_calls():
    df = n_table(600)
    assert isinstance(df, pd.DataFrame)
    assert list(df.columns) == N_COLUMNS
    assert df["n"].tolist() == list(range(1, 601))
    for row in df.to_dict("records"):
        assert row == n_properties(row["n"])


def test_n_properties_rejects_non_positive():
    with pytest.raises(ValueError):
        n_properties(0)


# ---- properties of the orbit ----

def test_orbit_properties_of_3():
    """3 -> 10 -> 5 -> 16 -> 8 -> 4 -> 2 -> 1."""
    p = orbit_properties(3)
    assert p["total_steps"] == 7
    assert (p["odd_steps"], p["even_steps"]) == (2, 5)
    assert (p["peak"], p["peak_step"]) == (16, 3)
    assert (p["orbit_sum"], p["odd_sum"], p["even_sum"]) == (49, 9, 40)
    assert (p["dropping_time"], p["dropping_odd_steps"]) == (6, 2)
    assert p["entry_odd"] == 5
    assert p["records"] == 2          # 10, then 16
    assert p["max_alpha"] == 4        # 16 -> 8 -> 4 -> 2 -> 1
    assert p["stretch"] == Fraction(32, 27)


def test_orbit_properties_of_27():
    p = orbit_properties(27)
    assert p["total_steps"] == 111
    assert (p["odd_steps"], p["even_steps"]) == (41, 70)
    assert (p["peak"], p["peak_step"]) == (9232, 77)
    assert p["dropping_time"] == 96
    assert p["entry_odd"] == 5


def test_orbit_properties_edge_cases():
    one = orbit_properties(1)
    assert one["total_steps"] == 0 and one["orbit_sum"] == 1 and one["peak"] == 1
    assert one["dropping_time"] == 0 and one["entry_odd"] == 0 and one["stretch"] == 1
    eight = orbit_properties(8)
    assert eight["odd_steps"] == 0 and eight["records"] == 0 and eight["max_alpha"] == 0
    assert eight["peak"] == 8 and eight["peak_step"] == 0 and eight["stretch"] == 1


def test_orbit_properties_agree_with_the_core_library():
    for n in range(2, 1500):
        p = orbit_properties(n)
        o = orbit(n)
        assert p["total_steps"] == total_stopping_time(n) == len(o) - 1
        assert p["dropping_time"] == stopping_time(n)
        assert p["dropping_odd_steps"] == orbital_oddity(n)
        assert p["peak"] == max(o) and p["peak_step"] == o.index(max(o))
        assert p["orbit_sum"] == sum(o)
        assert p["odd_sum"] == sum(x for x in o if x % 2)
        assert p["odd_steps"] == sum(1 for x in o[:-1] if x % 2)


def test_orbit_table_matches_single_calls():
    df = orbit_table(1200)
    assert list(df.columns) == ORBIT_COLUMNS
    assert df["n"].tolist() == list(range(1, 1201))
    for row in df.to_dict("records"):
        p = orbit_properties(row["n"])
        for key in ORBIT_COLUMNS:
            if key == "log2_stretch":
                assert row[key] == pytest.approx(p[key], abs=1e-9)
            else:
                assert row[key] == p[key], (row["n"], key)


def test_orbit_table_start_argument():
    df = orbit_table(60, start=41)
    assert df["n"].tolist() == list(range(41, 61))
    assert df.loc[df["n"] == 54, "peak"].item() == 9232


# ---- ledgers ----

def test_sum_ledger_holds_for_every_orbit():
    """even_sum = 4 * odd_sum + 2 * odd_steps - 6 + 2n."""
    for n in range(1, 5000):
        p = orbit_properties(n)
        assert p["even_sum"] == 4 * p["odd_sum"] + 2 * p["odd_steps"] - 6 + 2 * n
        assert sum_ledger(n) == 0


def test_product_ledger_holds_for_every_orbit():
    """2^even_steps = 3^odd_steps * n * stretch, and stretch is the product of (1 + 1/(3x))."""
    for n in range(1, 3000):
        p = orbit_properties(n)
        assert Fraction(2) ** p["even_steps"] == Fraction(3) ** p["odd_steps"] * n * p["stretch"]
        prod = Fraction(1)
        for x in orbit(n)[:-1]:
            if x % 2:
                prod *= 1 + Fraction(1, 3 * x)
        assert p["stretch"] == prod
        assert product_ledger(n) == 0


# ---- arithmetic along the orbit ----

def test_orbit_arithmetic_of_3():
    """Odd values above 1 on the orbit of 3 are 3 and 5; both prime."""
    a = orbit_arithmetic(3)
    assert a["odd_values"] == 2
    assert a["primes"] == 2
    assert a["multiples_of_3"] == 1      # the start itself
    assert a["squarefree"] == 2


def test_orbit_arithmetic_never_meets_a_multiple_of_3_after_the_first_odd_step():
    for n in range(1, 600):
        a = orbit_arithmetic(n)
        odd_part = n
        while odd_part % 2 == 0:
            odd_part //= 2
        assert a["multiples_of_3"] == (1 if odd_part % 3 == 0 and odd_part > 1 else 0)


# ---- the echo of a prime factor ----

def test_factor_echo_first_step_is_zero_and_second_is_a_geometric_sum():
    """p never divides the next odd value. Two steps on it does exactly when p divides 2^k + 3, k = the first halvings."""
    for p in (5, 7, 11, 13, 17, 19, 23):
        echo = factor_echo(p, 2)
        assert echo[0] == 0
        expected = sum(Fraction(1, 2 ** k) for k in range(1, 400) if (2 ** k + 3) % p == 0)
        assert abs(echo[1] - expected) < Fraction(1, 2 ** 390)
    assert factor_echo(5, 2)[1] == Fraction(8, 15)
    assert factor_echo(7, 2)[1] == Fraction(2, 7)


def test_factor_echo_matches_real_orbits():
    """Count it on real numbers: odd multiples of p below 400,000, four odd steps."""
    for p in (5, 7):
        exact = factor_echo(p, 4)
        starts = [n for n in range(p, 400_000, 2 * p)]
        values = starts
        for lag in range(4):
            values = [odd_parent(v) for v in values]
            measured = sum(v % p == 0 for v in values) / len(values)
            assert abs(measured - float(exact[lag])) < 0.006


def test_factor_echo_rejects_bad_primes():
    for bad in (2, 3, 9, 15):
        with pytest.raises(ValueError):
            factor_echo(bad, 3)
