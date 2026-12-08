"""Numerical cross-checks of the statements proved in lean/CollatzHopf/Collatz.

Each test restates one Lean theorem and checks it by brute force on a range of
integers, negative ones included.  This is not what makes the theorems true (the
Lean kernel does that); it guards against a statement that was written down wrongly
and still happens to be provable, and it documents the statements in executable form.

The definitions here are deliberately independent of the `collatz` package: they
mirror `PoSW.T`, `PoSW.itin`, `PoSW.ones`, `PoSW.cc` in Lean, on all of Z.
Python's `//` and `%` agree with Lean's `Int` division and remainder for a positive divisor.
"""

from fractions import Fraction
from itertools import product
from math import prod

import pytest

RANGE = list(range(-400, 401))
STEPS = range(0, 25)


# --- the Lean definitions, transcribed -------------------------------------------

def T(n):
    """Terras map on Z (PoSW.T)."""
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def iterate(f, k, n):
    for _ in range(k):
        n = f(n)
    return n


def itin(k, n):
    """Parities of n, T n, ..., T^(k-1) n; True = odd (PoSW.itin)."""
    out = []
    for _ in range(k):
        out.append(n % 2 == 1)
        n = T(n)
    return out


def ones(v):
    return sum(v)


def cc(v):
    """PoSW.cc: cc [] = 0, cc (b :: v) = (3^ones v if b else 0) + 2 cc v."""
    if not v:
        return 0
    b, rest = v[0], v[1:]
    return (3 ** ones(rest) if b else 0) + 2 * cc(rest)


def odds(k, n):
    return ones(itin(k, n))


def carry(k, n):
    return cc(itin(k, n))


def k_of(s):
    """Collatz.kOf = Nat.clog 2 (3^s): the least k with 3^s <= 2^k."""
    k = 0
    while 2 ** k < 3 ** s:
        k += 1
    return k


def Tm(n):
    """The mirror map 3x - 1 (Collatz.Tm)."""
    return n // 2 if n % 2 == 0 else (3 * n - 1) // 2


def T5(n):
    """The cousin map 5x + 1 (Collatz.T5)."""
    return n // 2 if n % 2 == 0 else (5 * n + 1) // 2


# --- Basic.lean -------------------------------------------------------------------

def test_orbit_formula():
    """orbit_formula: 3^odds * n + carry = 2^k * T^k n, on all of Z."""
    for n in RANGE:
        for k in STEPS:
            assert 3 ** odds(k, n) * n + carry(k, n) == 2 ** k * iterate(T, k, n)


def test_carry_nonneg_and_positive_iff_an_odd_step():
    """cc_nonneg, cc_eq_zero_of_ones_eq_zero, cc_pos_of_ones_pos."""
    for n in RANGE:
        for k in STEPS:
            c, s = carry(k, n), odds(k, n)
            assert c >= 0
            assert (c == 0) == (s == 0)


def test_sign_is_preserved():
    """T_pos / T_neg: the orbit of a positive integer is positive, of a negative one negative."""
    for n in RANGE:
        if n > 0:
            assert T(n) > 0
        if n < 0:
            assert T(n) < 0


# --- Comma.lean -------------------------------------------------------------------

def test_comma_never_vanishes():
    """two_pow_ne_three_pow: 2^k != 3^s for k > 0."""
    for k in range(1, 200):
        for s in range(0, 130):
            assert 2 ** k != 3 ** s


def test_bit_destruction_window():
    """drop_ratio_window: 1/2 < 3^s / 2^kOf(s) < 1 for s >= 1."""
    for s in range(1, 400):
        ratio = Fraction(3 ** s, 2 ** k_of(s))
        assert Fraction(1, 2) < ratio < 1


def test_first_cells():
    assert [k_of(s) for s in (1, 5, 7, 12, 41)] == [2, 8, 12, 20, 65]


# --- Cycle.lean -------------------------------------------------------------------

def test_low_bits_are_read_and_the_rest_passes_through():
    """iterate_add_two_pow_mul."""
    for n in range(-60, 61):
        for k in range(0, 12):
            for t in range(-5, 6):
                m = n + 2 ** k * t
                assert itin(k, m) == itin(k, n)
                assert iterate(T, k, m) == iterate(T, k, n) + 3 ** odds(k, n) * t


def test_trichotomy():
    """drop_iff, fixed_iff, rise_iff: T^k n vs n is carry vs n (2^k - 3^s), reversed."""
    for n in RANGE:
        for k in STEPS:
            y = iterate(T, k, n)
            rhs = n * (2 ** k - 3 ** odds(k, n))
            c = carry(k, n)
            assert (y < n) == (c < rhs)
            assert (y == n) == (c == rhs)
            assert (y > n) == (c > rhs)


def test_sign_theorem():
    """pos_cycle_sharp / neg_cycle_flat on every cycle point in range."""
    seen_pos, seen_neg = set(), set()
    for n in RANGE:
        for k in range(1, 25):
            if n != 0 and iterate(T, k, n) == n:
                s = odds(k, n)
                if n > 0:
                    assert 3 ** s < 2 ** k
                    assert s > 0  # pos_cycle_odds_pos
                    seen_pos.add(n)
                else:
                    assert 2 ** k < 3 ** s
                    seen_neg.add(n)
    assert seen_pos == {1, 2}
    assert {-1, -5, -7, -10, -17} <= seen_neg


def test_known_cycles():
    """cycle_one, cycle_neg_one, cycle_neg_five, cycle_neg_seventeen, cells_of_known_cycles."""
    assert iterate(T, 2, 1) == 1 and odds(2, 1) == 1
    assert iterate(T, 1, -1) == -1 and odds(1, -1) == 1
    assert iterate(T, 3, -5) == -5 and odds(3, -5) == 2
    assert iterate(T, 11, -17) == -17 and odds(11, -17) == 7


def test_drop_of_class():
    """drop_of_class: if r > 0 drops after k steps, so does r + 2^k t for t >= 0."""
    for r in range(1, 200):
        for k in range(1, 14):
            if iterate(T, k, r) < r:
                for t in range(0, 6):
                    m = r + 2 ** k * t
                    assert iterate(T, k, m) < m


# --- Temperament.lean -------------------------------------------------------------

def temper(x):
    return 3 + Fraction(1, x) if x % 2 == 1 else Fraction(1)


def test_tempered_product():
    """prod_temper_mul: (prod temper) * n = 2^k * T^k n, for every integer."""
    for n in range(-80, 81):
        for k in range(0, 16):
            xs = [iterate(T, i, n) for i in range(k)]
            assert prod((temper(x) for x in xs), start=Fraction(1)) * n == 2 ** k * iterate(T, k, n)


def test_tempered_fifths_close_on_cycles():
    """tempered_fifths_close on the four known cycles."""
    for n, k in ((1, 2), (-1, 1), (-5, 3), (-17, 11)):
        xs = [iterate(T, i, n) for i in range(k)]
        assert prod((temper(x) for x in xs), start=Fraction(1)) == 2 ** k


def test_growth_bound():
    """two_pow_mul_iterate_le: if the first k iterates are >= m > 0 then
    2^k T^k n m^s <= (3m+1)^s n."""
    for n in range(1, 300):
        xs, x = [], n
        for k in range(0, 20):
            # xs holds n, T n, ..., T^(k-1) n; m is the tightest admissible lower bound
            m = min(xs) if xs else n
            s = odds(k, n)
            assert 2 ** k * x * m ** s <= (3 * m + 1) ** s * n
            xs.append(x)
            x = T(x)


def test_cycle_inequality_is_tight_on_the_trivial_cycle():
    """cycle_inequality with equality: 2^2 * 1^1 = (3*1+1)^1."""
    assert 3 ** 1 < 2 ** 2 and 2 ** 2 * 1 ** 1 == (3 * 1 + 1) ** 1


# --- Stopping.lean ----------------------------------------------------------------

def test_carry_upper_bound():
    """carry_le: carry <= 2^(k-s) (3^s - 2^s)."""
    for n in RANGE:
        for k in STEPS:
            s = odds(k, n)
            assert carry(k, n) <= 2 ** (k - s) * (3 ** s - 2 ** s)


def test_integer_drop_is_word_drop():
    """coef_lt_of_drop (n > 0)."""
    for n in range(1, 500):
        for k in STEPS:
            if iterate(T, k, n) < n:
                assert 3 ** odds(k, n) < 2 ** k


def test_word_drop_is_integer_drop_above_three_pow_k():
    """drop_of_coef_of_large: 3^s < 2^k and n >= 3^k give T^k n < n."""
    for k in range(0, 9):
        for n in range(3 ** k, 3 ** k + 400):
            if 3 ** odds(k, n) < 2 ** k:
                assert iterate(T, k, n) < n


def first_word_drop(n, cap=2000):
    """(k, s, dropped): the first k >= 1 with 3^s < 2^k, where s counts the odd steps among the
    first k, and whether some T^j n with j <= k is below n.  None if no word drop within cap
    steps (the words of the negative cycles never drop)."""
    x, s, dropped = n, 0, False
    for k in range(1, cap + 1):
        s += x % 2
        x = T(x)
        dropped = dropped or x < n
        if 3 ** s < 2 ** k:
            return k, s, dropped
    return None


def test_cst_numerically():
    """CST is a conjecture.  Evidence only: for every 1 < n < 20000, an integer drop has
    occurred by the first word drop.  (No n is skipped: 703 needs 81 steps.)"""
    longest = 0
    for n in range(2, 20000):
        found = first_word_drop(n)
        assert found is not None, n
        k, _, dropped = found
        assert dropped, (n, k)
        longest = max(longest, k)
    assert longest > 60  # the loop really did reach the slow starters


def test_word_drop_time_is_k_of():
    """word_drop_time_eq_kOf: at a first word drop at step k >= 2, k = kOf s.  The hypothesis
    k >= 2 is needed: every even n word-drops at k = 1 with s = 0, and kOf 0 = 0."""
    never = set()
    for n in list(range(-300, 0)) + list(range(1, 3000)):
        found = first_word_drop(n, cap=150)
        if found is None:
            assert n < 0  # only on the negative side, where the flat cycles live
            never.add(n)
            continue
        k, s, _ = found
        if k >= 2:
            assert k == k_of(s), (n, k, s)
        else:
            assert n % 2 == 0 and s == 0 and k_of(0) == 0
    assert {-1, -5, -17} <= never  # the words of the flat cycles never drop
    assert all(first_word_drop(n)[0] >= 2 for n in range(1, 3000, 2))


def test_stopping_time_of_large():
    """stopping_time_of_large: for n >= 3^k whose first word drop is at k, the stopping time
    is exactly k."""
    checked = 0
    for k in range(1, 11):
        for n in range(3 ** k, 3 ** k + 20 * 2 ** k):
            kk, _, _ = first_word_drop(n)
            if kk != k:
                continue
            checked += 1
            assert iterate(T, k, n) < n
            assert all(n <= iterate(T, j, n) for j in range(1, k))
    assert checked == 20 * 27  # 27 classes have their first word drop at some k <= 10


def test_minus_one_never_word_drops():
    """odds_neg_one, neg_one_never_word_drops."""
    for k in range(0, 60):
        assert odds(k, -1) == k
        assert not 3 ** k < 2 ** k


# --- Barriers.lean ----------------------------------------------------------------

def test_mirror_is_the_negative_side():
    """Tm_eq_neg_T_neg, Tm_iterate."""
    for n in RANGE:
        assert Tm(n) == -T(-n)
        for k in range(0, 15):
            assert iterate(Tm, k, n) == -iterate(T, k, -n)


def test_mirror_and_cousin_cycles():
    """mirror_cycles, cousin_cycles."""
    assert iterate(Tm, 1, 1) == 1 and iterate(Tm, 3, 5) == 5 and iterate(Tm, 11, 17) == 17
    assert iterate(T5, 7, 13) == 13 and iterate(T5, 7, 17) == 17


def test_no_finite_stage_suffices():
    """iterate_two_pow_sub_one, exists_no_drop_within."""
    for K in range(0, 30):
        for j in range(0, K + 1):
            assert iterate(T, j, 2 ** K - 1) == 3 ** j * 2 ** (K - j) - 1
        n = 2 ** (K + 2) - 1
        assert n > 1 and all(iterate(T, j, n) >= n for j in range(0, K + 1))


# --- Statement.lean / Divergence.lean ---------------------------------------------

def test_reformulations_agree_on_a_range():
    """For 1 < n < 3000: n reaches 1, n drops, and the comma beats the carry at the same k."""
    for n in range(2, 3000):
        k, x = 0, n
        while x >= n:
            x = T(x)
            k += 1
            assert k < 200
        assert carry(k, n) < n * (2 ** k - 3 ** odds(k, n))  # CommaBeatsCarry at the drop
    for n in range(1, 3000):
        x, steps = n, 0
        while x != 1:
            x = T(x)
            steps += 1
            assert steps < 400


# --- SmallCycles.lean -------------------------------------------------------------

@pytest.mark.parametrize("M, S", [(2 ** 10, 41), (2 ** 16, 306)])
def test_small_cycle_arithmetic(M, S):
    """The arithmetic side of Eliahou's method: for 0 < s < S no sharp cell can hold a
    cycle whose elements are all >= M; and S is the first s where one can."""
    for s in range(1, S):
        assert (3 * M + 1) ** s < 2 ** k_of(s) * M ** s
    assert not (3 * M + 1) ** S < 2 ** k_of(S) * M ** S


def test_everything_below_two_to_the_sixteen_reaches_one():
    """The verification side, at the larger bound."""
    for n in range(2, 2 ** 16):
        # falling below n is enough: by induction everything smaller already reaches 1
        assert dropping_time(n) <= 135, n


def dropping_time(n, cap=10_000):
    """Terras steps until the orbit first falls below n.  Fails, instead of hanging, on an
    input that has not dropped within `cap` steps."""
    x, steps = n, 0
    while x >= n:
        x = T(x)
        steps += 1
        assert steps <= cap, (n, "has not dropped within", cap)
    return steps


@pytest.mark.parametrize("M, fuel, slowest", [(2 ** 10, 81, 703), (2 ** 16, 135, 35655)])
def test_drop_check_fuel(M, fuel, slowest):
    """dropCheck_1024 / dropCheck_65536: every 2 <= x < M falls below itself within `fuel`
    Terras steps, and `slowest` needs all of them."""
    times = {x: dropping_time(x) for x in range(2, M)}
    assert max(times.values()) == fuel
    assert times[slowest] == fuel


def test_period_bound_cells():
    """kOf_306 and the cell behind nontrivial_cycle_period_ge_485; 65/41 and 485/306 are
    convergents of log2(3), which is why the arithmetic check first fails there."""
    assert k_of(41) == 65
    assert k_of(306) == 485
    # convergents of log2(3) = [1; 1, 1, 2, 2, 3, 1, 5, 2, 23, ...]
    quotients = [1, 1, 1, 2, 2, 3, 1, 5]
    p0, q0, p1, q1 = 1, 0, quotients[0], 1
    convergents = [(p1, q1)]
    for a in quotients[1:]:
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
        convergents.append((p1, q1))
    assert (65, 41) in convergents and (485, 306) in convergents
    # each is a convergent from above: 3^q < 2^p, and the comma 2^p / 3^q is close to 1
    for p, q in [(65, 41), (485, 306)]:
        assert 3 ** q < 2 ** p < 3 ** q + 3 ** q // 50


# --- Sieve.lean -------------------------------------------------------------------

def rep(K, r):
    return r + 2 ** K if r < 2 else r


def drops_within(K, n):
    x = n
    for _ in range(K):
        x = T(x)
        if x < n:
            return True
    return False


def survivors(K):
    return [r for r in range(2 ** K) if not drops_within(K, rep(K, r))]


def test_survivor_counts_match_oeis_a076227():
    """Residues mod 2^K whose representative has not dropped within K steps."""
    # survivors_length_table: K = 0 .. 16; these are a(0) .. a(16) of A076227 (offset 0)
    expected = [1, 1, 1, 2, 3, 4, 8, 13, 19, 38, 64, 128, 226, 367, 734, 1295, 2114]
    assert [len(survivors(K)) for K in range(17)] == expected
    assert survivors(4) == [7, 11, 15]
    # sieve_16: the fraction of integers that have dropped within 16 steps
    assert 1 - 2114 / 2 ** 16 > 0.967


def test_sieve_is_sound():
    """drops_of_not_survivor: an integer above 1 outside the survivor classes drops within K."""
    for K in (4, 8, 10):
        surv = set(survivors(K))
        for n in range(2, 20000):
            if n % 2 ** K not in surv:
                assert drops_within(K, n)


# --- Divisibility.lean ------------------------------------------------------------

def all_words(k):
    """Collatz.words: all parity words of length k."""
    return [list(v) for v in product([False, True], repeat=k)]


def gap(v):
    return 2 ** len(v) - 3 ** ones(v)


def test_word_cycle_iff_dvd():
    """Böhm–Sontacchi: a word with an odd step is the itinerary of a positive cycle point
    iff its gap is positive and divides its carry."""
    # "if": when the gap is positive and divides the carry, n = carry / gap is a cycle point
    # with this itinerary.
    for k in range(1, 13):
        for v in all_words(k):
            if ones(v) == 0:
                continue
            g, c = gap(v), cc(v)
            if g > 0 and c % g == 0:
                n = c // g
                assert n > 0 and itin(k, n) == v and iterate(T, k, n) == n
    # "only if", by a search that does not use the formula: find every positive n with
    # T^k n = n directly and compare the set of itineraries with the set of words that pass
    # the divisibility test.  A cycle point with itinerary v equals carry / gap <= carry < 3^k.
    for k in range(1, 11):
        found = {tuple(itin(k, n)) for n in range(1, 3 ** k) if iterate(T, k, n) == n}
        passing = {tuple(v) for v in all_words(k)
                   if ones(v) > 0 and gap(v) > 0 and cc(v) % gap(v) == 0}
        assert found == passing, k
        # and the search finds the trivial cycle, in both rotations, exactly when k is even
        trivial = {(True, False) * (k // 2), (False, True) * (k // 2)} if k % 2 == 0 else set()
        assert found == trivial, k


def test_divisibility_obstruction_up_to_length_12():
    """obstructionCheck_le_12: the gap divides the carry only with quotient 1 or 2 (or carry 0)."""
    total = 0
    for k in range(0, 13):
        for v in all_words(k):
            total += 1
            g, c = gap(v), cc(v)
            assert g <= 0 or c % g != 0 or c <= 2 * g
    assert total == 2 ** 13 - 1
    # the equivalence with cycles: a cycle point n > 2 would be a word with cc = n * gap
    for n in range(3, 3000):
        for k in range(1, 13):
            assert iterate(T, k, n) != n


def test_cell_8_5_has_gap_13_and_no_cycle():
    """no_cycle_in_cell_8_5: 13 divides the carry of none of the 56 words with (k, s) = (8, 5)."""
    cell = [v for v in all_words(8) if ones(v) == 5]
    assert len(cell) == 56
    assert all(gap(v) == 13 for v in cell)
    assert all(cc(v) % 13 != 0 for v in cell)


def test_flat_divisibility_succeeds():
    """On the flat side the same divisibility holds with a quotient of absolute value above 2."""
    for n, k, g in [(-5, 3, -1), (-17, 11, -139)]:
        v = itin(k, n)
        assert gap(v) == g
        assert cc(v) == n * g


# --- Abc.lean (the unconditional part) and Ladder.lean -----------------------------

def test_cycle_comma_gap_on_known_positive_cycles():
    """cycle_comma_gap_le and cycle_min_le_unconditional: for a positive cycle with smallest
    element m, 3 m (2^k - 3^s) <= s 2^k and 3 m <= s 2^k.  The only known positive cycle is
    the trivial one, traversed any number of times."""
    for n in (1, 2):
        for k in range(2, 41, 2):
            assert iterate(T, k, n) == n
            s, m = odds(k, n), 1
            assert 3 * m * (2 ** k - 3 ** s) <= s * 2 ** k
            assert 3 * m <= s * 2 ** k


def _drifting_walk(rng, k):
    """A walk P on the integers with P(t + k) = P(t) - c, c > 0: one random lap, repeated."""
    lap = [rng.uniform(-5, 5) for _ in range(k)]
    c = rng.uniform(0.1, 3)

    def P(t):
        return lap[t % k] - c * (t // k)

    return P, c


def test_dropping_start_unique():
    """droppingStart_unique: a walk that ends each lap lower than it began has at most one
    dropping start per lap."""
    import random
    rng = random.Random(103)
    for _ in range(300):
        k = rng.randint(1, 9)
        P, _ = _drifting_walk(rng, k)

        def dropping_start(i):
            return all(P(i) < P(i + j) for j in range(1, k))

        for base in range(-2 * k, 2 * k):
            starts = [i for i in range(base, base + k) if dropping_start(i)]
            assert len(starts) <= 1


def test_piece_between_records():
    """piece_between_records: between consecutive records the walk stays above the earlier
    record and ends below it.  For a drifting walk the minimum over all earlier positions is
    attained in the last lap, so 'record' can be decided by looking one lap back."""
    import random
    rng = random.Random(2026)
    for _ in range(300):
        k = rng.randint(1, 9)
        P, _ = _drifting_walk(rng, k)

        def is_record(t):
            return all(P(t) < P(u) for u in range(t - k, t))

        records = [t for t in range(-3 * k, 4 * k) if is_record(t)]
        for r, r2 in zip(records, records[1:]):
            assert all(P(r) < P(u) for u in range(r + 1, r2))
            assert P(r2) < P(r)
