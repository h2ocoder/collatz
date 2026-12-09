"""Numeric cross-checks of `lean/CollatzHopf/Collatz/Energy.lean`.

Each test restates one Lean theorem and brute-forces it on a finite range.  They are evidence
that the statements say what they are meant to say; the proofs are in Lean.
"""
from fractions import Fraction
from math import log2

import pytest


def T(n: int) -> int:
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def stretch(x: int) -> Fraction:
    """`Collatz.stretch`: 1 + 1/(3x) at an odd x, 1 at an even x."""
    return Fraction(3 * x + 1, 3 * x) if x % 2 == 1 else Fraction(1)


def walk(n: int, k: int):
    """Yield (j, T^j n, odds j n, totalStretch j n) for j = 0..k."""
    x, s, p = n, 0, Fraction(1)
    yield 0, x, s, p
    for j in range(1, k + 1):
        if x % 2 == 1:
            s += 1
        p *= stretch(x)
        x = T(x)
        yield j, x, s, p


def distinct_prefix(n: int, cap: int = 400):
    """Yield (k, T^k n, odds k n, totalStretch k n) for every k such that the first k iterates
    T^0 n, ..., T^(k-1) n are pairwise distinct (the hypothesis of the energy cap)."""
    seen = set()
    for j, x, s, p in walk(n, cap):
        yield j, x, s, p
        if x in seen:
            return
        seen.add(x)


# ------------------------------------------------------------------ the ledger


def test_prod_stretch_mul():
    """prod_stretch_mul: 3^s * totalStretch * n = 2^k * T^k n, for every integer n."""
    for n in list(range(-300, 0)) + list(range(1, 1500)):
        for k, x, s, p in walk(n, 40):
            assert 3**s * p * n == 2**k * x


def test_one_le_total_stretch_and_its_failure_for_negatives():
    """one_le_totalStretch: on the positive integers the total stretch is at least 1.
    On the negative side an odd step has stretch below 1."""
    for n in range(1, 3000):
        for _, _, _, p in walk(n, 30):
            assert p >= 1
    assert stretch(-1) == Fraction(2, 3)
    assert all(stretch(x) < 1 for x in range(-999, 0, 2))


# ------------------------------------------------------------------ the cap


def test_prod_cube_le():
    """prod_cube_le: for a finite set S of odd positive integers,
    prod (1 + 1/(3x))^3 <= 2|S| + 1."""
    import random

    rng = random.Random(1)
    for size in range(0, 40):
        for _ in range(60):
            S = rng.sample(range(1, 400, 2), size)
            p = Fraction(1)
            for x in S:
                p *= Fraction(3 * x + 1, 3 * x) ** 3
            assert p <= 2 * size + 1
    # the extreme case {1, 3, ..., 2c-1}
    p = Fraction(1)
    for c in range(1, 200):
        p *= Fraction(6 * c - 2, 6 * c - 3) ** 3
        assert p <= 2 * c + 1


def test_cube_is_the_largest_whole_exponent():
    """The exponent 3 cannot be raised to 4 with the same right-hand side: S = {1} fails."""
    assert Fraction(4, 3) ** 3 <= 3
    assert Fraction(4, 3) ** 4 > 3


def test_stretch_cube_le():
    """stretch_cube_le: for a >= 2c + 1, (1 + 1/(3a))^3 <= (2c + 3)/(2c + 1)."""
    for c in range(0, 60):
        for a in range(2 * c + 1, 2 * c + 80):
            assert Fraction(3 * a + 1, 3 * a) ** 3 <= Fraction(2 * c + 3, 2 * c + 1)
    # and it is false just below the threshold for some c (so the hypothesis matters)
    assert any(
        Fraction(3 * a + 1, 3 * a) ** 3 > Fraction(2 * c + 3, 2 * c + 1)
        for c in range(1, 400)
        for a in range(1, c // 2 + 1)
    )


def test_iterate_cube_le():
    """iterate_cube_le / totalStretch_cube_le: if the first k iterates of a positive n are
    pairwise distinct, (2^k T^k n)^3 <= (2s + 1) (3^s n)^3 and totalStretch^3 <= 2s + 1."""
    checked = 0
    for n in range(1, 12001):
        for k, x, s, p in distinct_prefix(n):
            assert (2**k * x) ** 3 <= (2 * s + 1) * (3**s * n) ** 3, (n, k)
            assert p**3 <= 2 * s + 1
            checked += 1
    assert checked > 500_000


def test_cap_needs_the_no_repeat_hypothesis():
    """Without `pairwise distinct` the cap is false: go round 1 -> 2 -> 1 ten times."""
    n, k = 1, 20
    *_, (kk, x, s, _) = walk(n, k)
    assert (kk, x, s) == (20, 1, 10)
    assert not (2**k * x) ** 3 <= (2 * s + 1) * (3**s * n) ** 3


def test_iterate_cube_le_fails_neg_one():
    """iterate_cube_le_fails_neg_one: at n = -1, k = 1 the signed inequality reads -8 <= -81.
    This is only the sign of a cube; see the tests of the negative side below."""
    n, k = -1, 1
    assert T(n) == -1
    lhs = (2**k * T(n)) ** 3
    rhs = (2 * 1 + 1) * (3**1 * n) ** 3
    assert (lhs, rhs) == (-8, -81) and not lhs <= rhs


def test_drop_of_energy():
    """drop_of_energy: pairwise distinct first k iterates and (2s + 1) 27^s < 8^k
    force T^k n < n."""
    hits = 0
    for n in range(2, 12001):
        for k, x, s, _ in distinct_prefix(n):
            if (2 * s + 1) * 27**s < 8**k:
                assert x < n, (n, k)
                hits += 1
    assert hits > 100_000


def test_margin_is_needed_only_as_a_margin():
    """The hypothesis is strictly stronger than a bare word drop 3^s < 2^k: there are (n, k)
    with a word drop and no margin.  (The open statement CST says that after a bare word drop
    the integer has dropped at some step j <= k.)"""
    bare = 0
    for n in range(2, 3000):
        for k, _, s, _ in distinct_prefix(n, 60):
            if 3**s < 2**k and not (2 * s + 1) * 27**s < 8**k:
                bare += 1
    assert bare > 0


# ------------------------------------------------------------------ EnergyDrops


def test_energy_drops_numerically():
    """EnergyDrops (open in general): for every 1 < n <= 20000 there is k with
    (2s + 1) 27^s < 8^k.  This is a finite check, not a proof."""
    longest = 0
    for n in range(2, 20001):
        for k, _, s, _ in walk(n, 4000):
            if (2 * s + 1) * 27**s < 8**k:
                longest = max(longest, k)
                break
        else:
            pytest.fail(f"no margin drop found for n = {n}")
    assert 60 < longest < 4000


def test_odds_two_mul_one():
    """odds_two_mul_one: odds (2t) 1 = t."""
    for t in range(0, 200):
        *_, (_, x, s, _) = walk(1, 2 * t)
        assert s == t and x == 1


def test_odds_add():
    """odds_add: odds (j + i) n = odds j n + odds i (T^j n)."""
    for n in range(-50, 400):
        w = list(walk(n, 40))
        for j in range(0, 20):
            xj = w[j][1]
            wj = list(walk(xj, 20))
            for i in range(0, 20):
                assert w[j + i][2] == w[j][2] + wj[i][2]


def test_exists_linear_lt_two_pow_witness():
    """exists_linear_lt_two_pow: (2t + c) A < 2^t at the witness t = 2 (A (c + 4) + 1)."""
    for A in range(0, 40):
        for c in range(0, 40):
            t = 2 * (A * (c + 4) + 1)
            assert (2 * t + c) * A < 2**t


def test_exists_energy_slack():
    """exists_energy_slack: for all a, b there is t with
    (2 (a + t) + 1) 27^(a + t) < 8^(b + 2t)."""
    for a in range(0, 25):
        for b in range(0, 25):
            assert any((2 * (a + t) + 1) * 27 ** (a + t) < 8 ** (b + 2 * t) for t in range(0, 400))


def test_exists_lt_of_repeat():
    """exists_lt_of_repeat: if T^i n = T^j n with i < j, every later value occurs among the
    first j."""
    for n in list(range(-40, 0)) + list(range(1, 300)):
        w = [x for _, x, _, _ in walk(n, 400)]
        first = {}
        rep = None
        for idx, x in enumerate(w):
            if x in first:
                rep = (first[x], idx)
                break
            first[x] = idx
        assert rep is not None
        i, j = rep
        early = set(w[:j])
        assert all(x in early for x in w)


# ------------------------------------------------------------------ energy in bits


def test_logb_iterate_and_energy_le():
    """logb_iterate: log2(T^k n) = log2 n + (s log2 3 - k) + energy.
    energy_le: energy <= log2(2s + 1)/3 while the iterates are pairwise distinct."""
    L3 = log2(3)
    for n in (3, 7, 27, 97, 703, 6171, 837799):
        for k, x, s, p in distinct_prefix(n):
            energy = log2(p.numerator) - log2(p.denominator)
            assert abs(log2(x) - (log2(n) + (s * L3 - k) + energy)) < 1e-9
            assert -1e-12 <= energy <= log2(2 * s + 1) / 3 + 1e-12


def test_energy_cycle():
    """energy_cycle: on a positive cycle with k steps and s odd steps the energy is
    k - s log2 3.  The only known positive cycle is 1 -> 2 -> 1, traversed t times."""
    for t in range(1, 30):
        *_, (k, x, s, p) = walk(1, 2 * t)
        assert x == 1 and p == Fraction(4, 3) ** t
        assert abs(log2(p) - (k - s * log2(3))) < 1e-9


# ------------------------------------------------------------------ the shifted coordinate


def test_shifted_coordinate():
    """T_add_one_of_odd: 2 (T n + 1) = 3 (n + 1) at odd n.
    T_add_one_of_even: 2 (T n + 1) = (n + 1) + 1 at even n."""
    for n in range(-2000, 5000):
        if n % 2 == 1:
            assert 2 * (T(n) + 1) == 3 * (n + 1)
        else:
            assert 2 * (T(n) + 1) == (n + 1) + 1


def test_prod_stretchEven_mul():
    """prod_stretchEven_mul (the second ledger): for every integer n,
    3^s * prod over even iterates of (1 + 1/(x + 1)) * (n + 1) = 2^k * (T^k n + 1)."""
    for n in list(range(-300, 0)) + list(range(0, 1500)):
        x, s, p = n, 0, Fraction(1)
        for k in range(0, 41):
            assert 3**s * p * (n + 1) == 2**k * (x + 1), (n, k)
            if x % 2 == 1:
                s += 1
            else:
                p *= Fraction(x + 2, x + 1)
            x = T(x)


def test_the_two_ledgers_differ_by_a_boundary_term():
    """Dividing the two ledgers: (odd-step stretch) / (even-step stretch)
    = (T^k n / n) / ((T^k n + 1) / (n + 1)), for positive n."""
    for n in range(1, 400):
        x, odd_p, even_p = n, Fraction(1), Fraction(1)
        for _ in range(40):
            if x % 2 == 1:
                odd_p *= Fraction(3 * x + 1, 3 * x)
            else:
                even_p *= Fraction(x + 2, x + 1)
            x = T(x)
            assert odd_p / even_p == Fraction(x, n) / Fraction(x + 1, n + 1)


def test_run_of_fifths():
    """run_of_fifths: n + 1 = 2^a m gives T^a n + 1 = 3^a m (any integer m)."""
    for a in range(0, 14):
        for m in range(-25, 80):
            n = 2**a * m - 1
            *_, (_, x, _, _) = walk(n, a)
            assert x + 1 == 3**a * m


def test_odds_of_two_pow_dvd_succ():
    """odds_of_two_pow_dvd_succ: if 2^a divides n + 1 the first a steps are all odd.
    (The converse also holds, by the Terras bijection; it is checked here, not stated in Lean.)"""
    for a in range(0, 11):
        for n in range(-600, 3000):
            *_, (_, _, s, _) = walk(n, a)
            assert (s == a) == ((n + 1) % 2**a == 0)


# ------------------------------------------------------------------ added after review


def test_drop_of_energy_needs_the_no_repeat_hypothesis():
    """Without `pairwise distinct`, drop_of_energy is false: n = 1, k = 4 has the margin
    (5 * 729 = 3645 < 4096) and T^4 1 = 1."""
    *_, (k, x, s, _) = walk(1, 4)
    assert (k, x, s) == (4, 1, 2)
    assert (2 * s + 1) * 27**s < 8**k and not x < 1


def test_cst_asks_for_less_than_a_drop_at_k():
    """CST concludes a drop at some j <= k, not at k itself: 7 has 3^5 = 243 < 256 = 2^8 at
    k = 8 while T^8 7 = 8 >= 7; it had dropped to 5 at step 7.  So drop_of_energy without its
    margin would be false."""
    w = list(walk(7, 8))
    k, x, s, _ = w[8]
    assert (k, x, s) == (8, 8, 5) and 3**s < 2**k and not x < 7
    assert w[7][1] == 5
    assert not (2 * s + 1) * 27**s < 8**k


def test_total_stretch_on_the_negative_side():
    """stretch_mem_of_neg, totalStretch_le_one_of_neg: for n < 0 every factor lies in [0, 1]
    (in fact in [2/3, 1]) and so does the total stretch.  totalStretch_neg_one: at -1 it is
    (2/3)^k."""
    for x in range(-999, 0):
        assert Fraction(2, 3) <= stretch(x) <= 1
    for n in range(-2000, 0):
        for _, _, _, p in walk(n, 30):
            assert 0 <= p <= 1
    for k, x, _, p in walk(-1, 40):
        assert x == -1 and p == Fraction(2, 3) ** k


def test_the_cap_does_not_separate_n_from_minus_n():
    """For n < 0 the rational cap totalStretch^3 <= 2s + 1 holds trivially and the integer form
    holds in absolute value.  Only the signed integer form reverses, as soon as s > 0."""
    for n in range(-600, 0):
        for k, x, s, p in walk(n, 40):
            assert p**3 <= 2 * s + 1
            assert abs(2**k * x) ** 3 <= (2 * s + 1) * abs(3**s * n) ** 3
            signed = (2**k * x) ** 3 <= (2 * s + 1) * (3**s * n) ** 3
            assert signed == (s == 0)


def test_mirror_of_energy_drops_fails_at_minus_five_and_minus_seventeen():
    """The negative analogue of EnergyDrops is false: starting from -1, -5 or -17 (the elements
    of smallest absolute value in the negative cycles) the word never drops, so the margin never
    holds."""
    for n in (-1, -5, -17):
        for k, _, s, _ in walk(n, 600):
            if k > 0:
                assert 3**s > 2**k
                assert not (2 * s + 1) * 27**s < 8**k


def test_pow_mul_add_le_and_lap_bound():
    """pow_mul_add_le: X < Y gives X^t (X + t) <= X Y^t.
    lap_bound: with 1 <= X < Y, 2s + 1 <= a + b t, 27^s <= D X^t and Y^t <= w,
    (2s + 1) 27^s <= ((a + b) D X + e) w."""
    import random

    for X in range(0, 12):
        for Y in range(X + 1, X + 6):
            for t in range(0, 12):
                assert X**t * (X + t) <= X * Y**t
    rng = random.Random(103)
    for _ in range(20000):
        X = rng.randint(1, 30)
        Y = X + rng.randint(1, 5)
        t, s, b, e = rng.randint(0, 8), rng.randint(0, 6), rng.randint(0, 5), rng.randint(0, 3)
        a = max(0, 2 * s + 1 - b * t) + rng.randint(0, 3)
        D = -(-(27**s) // X**t) + rng.randint(0, 2)
        w = Y**t + rng.randint(0, 3)
        assert 2 * s + 1 <= a + b * t and 27**s <= D * X**t and Y**t <= w
        assert (2 * s + 1) * 27**s <= ((a + b) * D * X + e) * w


def test_bounded_iff_energy_bounded_on_a_finite_range():
    """bounded_iff_energyBounded, both directions on orbits that are known to be bounded.
    energyBounded_of_bounded: every orbit from n < 2000 runs into 1 -> 2 -> 1, after which each
    lap multiplies 27^s / 8^k by 27/64, so (2s + 1) 27^s / 8^k has a finite supremum C, reached
    soon after the orbit arrives at 1.
    bounded_of_energyBounded: with that C, every iterate before the first repeat satisfies
    (T^k n)^3 <= C n^3 (the energy cap)."""
    for n in range(1, 2000):
        vals = list(walk(n, 500))
        ratios = [Fraction((2 * s + 1) * 27**s, 8**k) for k, _, s, _ in vals]
        C = max(ratios)
        first_one = next(k for k, x, _, _ in vals if x == 1)
        assert ratios.index(C) <= first_one + 4
        # the tail really is decreasing lap by lap once the orbit is in the cycle with s >= 1
        tail = ratios[first_one + 4 :: 2]
        assert all(u > v for u, v in zip(tail, tail[1:]))
        for k, x, s, _ in distinct_prefix(n, 500):
            assert x**3 <= C * n**3
