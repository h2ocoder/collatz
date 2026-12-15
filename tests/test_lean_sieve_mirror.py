"""Exact cross-checks of the statements in lean/CollatzHopf/Collatz/SieveMirror.lean.

Restated independently of the `collatz` package and of
research/orbits-on-spec-z/scripts/s25_the_sign_in_the_sieve.py, on positive and negative
integers.  A finite test cannot check a theorem about all integers; what it can do is catch a
statement that was transcribed wrongly, and show that each hypothesis is needed.
"""

import pytest

SPAN = 70      # starts -SPAN .. SPAN
DEPTH = 7      # paths of 0 .. DEPTH steps


def T(n):
    """Terras map on Z (PoSW.T)."""
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def iterate(k, n):
    for _ in range(k):
        n = T(n)
    return n


def itin(k, n):
    """The first k parities of the orbit of n (PoSW.itin); True is an odd step."""
    word = []
    for _ in range(k):
        word.append(n % 2 == 1)
        n = T(n)
    return word


def ones(v):
    return sum(v)


def cc(v):
    """The carry of a word (PoSW.cc): 3^ones(tail) for an odd first letter, plus 2 * cc(tail)."""
    if not v:
        return 0
    return (3 ** ones(v[1:]) if v[0] else 0) + 2 * cc(v[1:])


def is_certificate(w, n, y):
    return 3 ** ones(w) * n + cc(w) == 2 ** len(w) * y


@pytest.fixture(scope="module")
def paths():
    """Every (n, word, landing) with 0 < |n| <= SPAN and at most DEPTH steps, by landing."""
    by_landing = {}
    for n in range(-SPAN, SPAN + 1):
        if n == 0:
            continue
        for k in range(DEPTH + 1):
            w = itin(k, n)
            y = iterate(k, n)
            assert is_certificate(w, n, y)          # PoSW.certificate, forward direction
            by_landing.setdefault(y, []).append((n, w))
    return by_landing


def pairs(paths):
    for y, items in paths.items():
        for n, w in items:
            for m, v in items:
                yield n, w, m, v, y


def test_certificates_relation(paths):
    seen = 0
    for n, w, m, v, _ in pairs(paths):
        left = 2 ** len(w) * 3 ** ones(v) * m
        right = 2 ** len(v) * 3 ** ones(w) * n + (2 ** len(v) * cc(w) - 2 ** len(w) * cc(v))
        assert left == right
        seen += 1
    assert seen > 10_000


def test_steep_abs_lt_on_both_sides_of_zero(paths):
    positive = negative = below_the_bound = 0
    for n, w, m, v, _ in pairs(paths):
        steep = 2 ** len(v) * 3 ** ones(w) < 2 ** len(w) * 3 ** ones(v)
        if not steep:
            continue
        constant = abs(2 ** len(v) * cc(w) - 2 ** len(w) * cc(v))
        if constant < abs(n):
            assert abs(m) < abs(n)                        # steep_abs_lt
            positive += n > 0
            negative += n < 0
        elif abs(m) >= abs(n):
            below_the_bound += 1
    assert positive > 100 and negative > 100
    # the height bound is needed: below it a steeper path can start higher
    assert below_the_bound > 0


def test_a_partner_above_the_constant_term_has_the_sign_of_n(paths):
    """steep_pos and steep_neg.  On true paths the sign is kept whatever the height, so this
    checks the statements as transcribed; the bound is what their arithmetic proof uses."""
    positive = negative = 0
    for n, w, m, v, _ in pairs(paths):
        constant = abs(2 ** len(v) * cc(w) - 2 ** len(w) * cc(v))
        if constant < n:
            assert m > 0
            positive += 1
        if constant < -n:
            assert m < 0
            negative += 1
    assert positive > 1000 and negative > 1000


def test_tie_lt_iff_and_its_two_sides(paths):
    ties = pos = neg = 0
    for n, w, m, v, _ in pairs(paths):
        if len(w) != len(v) or ones(w) != ones(v):
            continue
        assert (m < n) == (cc(w) < cc(v))                 # tie_lt_iff
        if cc(w) < cc(v):
            ties += 1
            if m > 0:                                     # tie_abs_pos
                assert abs(m) < abs(n)
                pos += 1
            if n < 0:                                     # tie_abs_neg
                assert abs(n) < abs(m)
                neg += 1
    assert ties > 100 and pos > 10 and neg > 10


def orbit_set(n):
    """The whole forward orbit of n; every orbit met in these tests enters a loop."""
    seen = set()
    while n not in seen:
        seen.add(n)
        n = T(n)
        assert abs(n) < 10 ** 12
    return seen


def size_merge(n):
    """SizeMerge n: a non-zero m, smaller in size, whose orbit meets the orbit of n."""
    mine = orbit_set(n)
    return any(mine & orbit_set(m)
               for a in range(1, abs(n)) for m in (a, -a))


def test_not_size_merge_neg_five():
    assert orbit_set(-5) == {-5, -7, -10}                 # orbit_neg_five
    for m in (-4, -3, -2, -1):                            # orbit_small_neg
        assert orbit_set(m) <= {-4, -3, -2, -1}
    assert not size_merge(-5)


def test_where_size_merge_fails_for_small_starts():
    """Coverage by smaller starts fails only at the least member of each loop, for both signs.

    This is the finite picture behind `reaches_of_coverage_on`: above |n| = 17 every start
    in the range has a smaller partner on both sides of zero, and the two sides differ in the
    loops that the small starts fall into.
    """
    failures = [n for a in range(1, 301) for n in (a, -a) if not size_merge(n)]
    assert failures == [1, -1, -5, -17]


def test_a_partner_keeps_the_sign():
    """partner_neg: the orbit of a negative start never meets the orbit of a positive one."""
    for n in range(-120, 0):
        mine = orbit_set(n)
        assert all(x < 0 for x in mine)
        assert not any(mine & orbit_set(m) for m in range(1, 121))


W_HIGH = [bool(int(c)) for c in "1101101101011011011010110110101101"]
W_LOW = [bool(int(c)) for c in "1111111111011100011111001100001100"]


def is_survivor(word):
    odd = 0
    for i, letter in enumerate(word, start=1):
        odd += letter
        if 3 ** odd <= 2 ** i:
            return False
    return True


def is_survivor_as_in_lean(word):
    """IsSurvivor: for every i in range(len), 2^(i+1) < 3^ones(take (i+1))."""
    return all(2 ** (i + 1) < 3 ** ones(word[:i + 1]) for i in range(len(word)))


def test_the_two_words_of_the_tie():
    assert itin(34, 7435082747) == W_HIGH and itin(34, 7435082751) == W_LOW
    assert len(W_HIGH) == len(W_LOW) == 34 and ones(W_HIGH) == ones(W_LOW) == 22
    assert cc(W_HIGH) == 165490842749 and cc(W_LOW) == 39966604313      # wHigh_wLow_shape
    assert is_survivor(W_HIGH) and is_survivor(W_LOW)
    assert is_survivor_as_in_lean(W_HIGH) and is_survivor_as_in_lean(W_LOW)   # wHigh_wLow_survivors
    # the definition is not empty: a word that drops fails it
    assert not is_survivor_as_in_lean([True, False]) and not is_survivor_as_in_lean([False])
    assert (cc(W_HIGH) - cc(W_LOW)) == 4 * 3 ** 22


@pytest.mark.parametrize("t", list(range(-40, 41)) + [10 ** 30, -10 ** 30])
def test_first_tie(t):
    high = 17179869184 * t + 7435082747
    low = 17179869184 * t + 7435082751
    landing = 31381059609 * t + 13581056558
    assert is_certificate(W_HIGH, high, landing)          # cert_high
    assert is_certificate(W_LOW, low, landing)            # cert_low
    assert itin(34, high) == W_HIGH and itin(34, low) == W_LOW          # tie34_words
    assert iterate(34, high) == iterate(34, low) == landing             # tie34_meet
    # they do not meet earlier
    assert all(iterate(j, high) != iterate(j, low) for j in range(34))
    if t >= 0:      # tie34_pos: the low word has the smaller positive partner low - 4
        assert 0 < high < low
    else:           # tie34_neg: on the negative side the high word has the partner high + 4
        assert abs(low) < abs(high) and low != 0
