"""Numerical cross-checks of lean/CollatzHopf/Collatz/Circuits.lean and OpenAIAbc.lean.

Each test restates one Lean statement and checks it by brute force on a small range.  The Lean
kernel is what makes the theorems true; these tests guard against a statement that was written
down wrongly and still happens to be provable, and they pin the numbers quoted in
research/openai-math-results/.

The definitions are independent of the `collatz` package: they mirror `PoSW.T` on all of Z.
"""

from fractions import Fraction
from math import ceil, log10

import pytest


def T(n):
    """Terras map on Z (PoSW.T)."""
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def iterate(k, n):
    for _ in range(k):
        n = T(n)
    return n


def is_circuit_shape(n, a, b):
    """`IsCircuit n a b` without the condition 0 < n."""
    if a <= 0 or b <= 0:
        return False
    x = n
    for i in range(a + b):
        if (x % 2 == 1) != (i < a):
            return False
        x = T(x)
    return x == n


def circuit_of(n, cap=400):
    """The (a, b) with `is_circuit_shape n a b`, or None.  a and b are forced by n."""
    a, x = 0, n
    while x % 2 == 1 and a < cap:
        x, a = T(x), a + 1
    if a == 0 or a == cap:
        return None
    b = 0
    while x % 2 == 0 and b < cap:
        x, b = T(x), b + 1
        if x == n:
            return (a, b) if is_circuit_shape(n, a, b) else None
        if x % 2 == 1:
            return None
    return None


def radical(m):
    r, p = 1, 2
    while p * p <= m:
        if m % p == 0:
            r *= p
            while m % p == 0:
                m //= p
        p += 1
    return r * m if m > 1 else r


# --- Circuits.lean -------------------------------------------------------------------

def test_isCircuit_one_and_mirror_circuit():
    assert is_circuit_shape(1, 1, 1)
    assert is_circuit_shape(-5, 2, 1)
    assert [iterate(i, -5) for i in range(4)] == [-5, -7, -10, -5]
    assert -5 * (2 ** 3 - 3 ** 2) == 3 ** 2 - 2 ** 2


def test_only_circuits_in_a_window_are_one_and_minus_five():
    """steiner_of_rhin on the positive side; on the negative side the mirror circuit appears."""
    found = {n: circuit_of(n) for n in range(-200_000, 200_001) if circuit_of(n)}
    assert found == {1: (1, 1), -5: (2, 1)}


@pytest.mark.parametrize("a", range(0, 40))
def test_odd_run_multiplies_n_plus_one(a):
    """two_pow_mul_iterate_succ_of_odd_run and two_pow_dvd_succ_of_odd_run."""
    for n in range(-300, 301):
        run = all(iterate(i, n) % 2 == 1 for i in range(a))
        if run:
            assert 2 ** a * (iterate(a, n) + 1) == 3 ** a * (n + 1)
            assert (n + 1) % 2 ** a == 0
    for m in range(-5, 6):                      # and the run does occur: n = 2^a m - 1
        n = 2 ** a * m - 1
        assert all(iterate(i, n) % 2 == 1 for i in range(a))


@pytest.mark.parametrize("b", range(0, 30))
def test_even_run_divides(b):
    """two_pow_mul_iterate_of_even_run."""
    for m in range(-40, 41):
        x = 2 ** b * m
        assert all(iterate(i, x) % 2 == 0 for i in range(b))
        assert 2 ** b * iterate(b, x) == x


def test_steiner_equation_has_one_integer_solution_in_range():
    """IsCircuit.equation plus IsCircuit.two_pow_le: n (2^(a+b) - 3^a) = 3^a - 2^a with
    2^a | n + 1.  Positive side: only (n, a, b) = (1, 1, 1) for a, b <= 120."""
    sols = []
    for a in range(1, 121):
        for b in range(1, 121):
            comma = 2 ** (a + b) - 3 ** a
            if comma > 0 and (3 ** a - 2 ** a) % comma == 0:
                n = (3 ** a - 2 ** a) // comma
                if (n + 1) % 2 ** a == 0:
                    sols.append((n, a, b))
    assert sols == [(1, 1, 1)]


def test_length_le_shape():
    """IsCircuit.length_le: a sharp cell that could hold a circuit has b <= a.  Checked as the
    arithmetic fact used: if n >= 1 solves the equation then 2^(a+b) < 2 * 3^a."""
    for a in range(1, 60):
        for b in range(1, 80):
            comma = 2 ** (a + b) - 3 ** a
            if comma > 0 and Fraction(3 ** a - 2 ** a, comma) >= 1:
                assert 2 ** (a + b) < 2 * 3 ** a and a + b <= 2 * a


def test_two_mul_pow_fourteen_lt_two_pow():
    """two_mul_pow_fourteen_lt_two_pow: (2a)^14 < 2^a from a = 200 on.  The true threshold
    is lower; 200 is a round number that the Lean induction starts from."""
    assert all((2 * a) ** 14 < 2 ** a for a in range(200, 3000))
    threshold = next(a for a in range(1, 300) if all((2 * c) ** 14 < 2 ** c for c in range(a, 300)))
    assert threshold == 109


def test_abc_constant_threshold():
    """steiner_of_abc: 144 K 3^2966 <= 4^2966 allows K up to about 10^368;
    circuit_beyond_cutoff_of_openai uses K = 1/2."""
    assert 72 * 3 ** 2966 <= 4 ** 2966
    k_max = Fraction(4 ** 2966, 144 * 3 ** 2966)
    assert len(str(k_max.numerator // k_max.denominator)) - 1 == 368


def test_circuit_bound_of_gap_on_the_trivial_circuit():
    """circuit_bound_of_gap at (n, a, b) = (1, 1, 1): the hypothesis 2^2 <= K 6^2 forces
    K >= 1/9, and the conclusion 4 < 144 K 3 then holds."""
    K = Fraction(1, 9)
    assert 2 ** 2 <= K * (6 * (2 ** 2 - 3)) ** 2
    assert 4 < 144 * K * 3


# --- OpenAIAbc.lean ------------------------------------------------------------------

def test_openai_constants_at_delta_one():
    """eta 1 = 1/3 and ceil(64000 / eta) = 192000: the cutoff at exponent 2 is
    3 ^ 2 ^ (2 ^ (2 ^ 192000) ^ 50) ^ 3."""
    eta = Fraction(1) / (1 + 2 * 1)
    assert eta == Fraction(1, 3)
    assert ceil(Fraction(64000) / eta) == 192000


def test_ratio_one_one_two():
    """ratio_one_one_two: 2 / rad(1 * 1 * 2)^2 = 1/2."""
    assert Fraction(2, radical(1 * 1 * 2) ** 2) == Fraction(1, 2)


def test_odd_step_radical_inclusion():
    """odd_step_abc: for 3n + 1 = 2^v m, rad(1 * 3n * (3n+1)) divides 6 rad(n) rad(m)."""
    for n in range(1, 4000):
        c = 3 * n + 1
        v = (c & -c).bit_length() - 1
        m = c >> v
        assert (6 * radical(n) * radical(m)) % radical(3 * n * c) == 0


def test_odd_step_quality_is_small_in_range():
    """With exponent 2 and K = 1 (the folklore form) the inequality of odd_step_abc holds for every
    n below 20000: 3n + 1 < rad(3n(3n+1))^2.  The closest call over all n is n = 1458 = 2 * 3^6,
    giving the known abc triple 1 + 2 * 3^7 = 5^4 * 7, quality 1.568.  That n is even, so it is
    not a Collatz odd step (odd_step_abc assumes nothing about parity).  Over odd n, where
    3n + 1 is the step the map takes, the closest call is n = 19845 = 3^4 * 5 * 7^2, which lands
    on 59536 = 2^4 * 61^2, quality 1.162."""
    quality = {n: log10(3 * n + 1) / log10(radical(3 * n * (3 * n + 1))) for n in range(1, 20000)}
    worst = max(quality, key=quality.get)
    assert worst == 1458 and worst % 2 == 0 and 3 * worst + 1 == 5 ** 4 * 7
    assert abs(quality[worst] - 1.5679) < 1e-4
    assert all(q < 2 for q in quality.values())
    odd = {n: q for n, q in quality.items() if n % 2 == 1}
    worst_odd = max(odd, key=odd.get)
    assert worst_odd == 19845 == 3 ** 4 * 5 * 7 ** 2 and 3 * worst_odd + 1 == 2 ** 4 * 61 ** 2
    assert radical(3 * worst_odd * (3 * worst_odd + 1)) == 12810
    assert abs(odd[worst_odd] - 1.1624) < 1e-4


def test_comma_radical_bound():
    """Used by comma_log_gap_of_logRadicalBound and circuit_beyond_cutoff_of_openai:
    rad(3^s d 2^k) <= 6 d for d = 2^k - 3^s > 0."""
    for k in range(1, 40):
        for s in range(0, 26):
            d = 2 ** k - 3 ** s
            if d > 0:
                assert radical(3 ** s * d * 2 ** k) <= 6 * d
