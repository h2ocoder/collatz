"""Numeric cross-checks of `lean/CollatzHopf/Collatz/Staircase.lean`.

Each test restates one Lean theorem and brute-forces it on a finite range.  The staircase is the
carry of the certificate theorem read as a sum of numbers 2^a * 3^b, one for each odd step.
These are restatements of the Collatz problem; nothing here is evidence for or against it beyond
the finite ranges checked.
"""
from itertools import combinations, product


def T(n: int) -> int:
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def iterate(k: int, n: int) -> int:
    for _ in range(k):
        n = T(n)
    return n


def itin(k: int, n: int):
    """`PoSW.itin`: the parities of n, T n, ..., T^(k-1) n."""
    v = []
    for _ in range(k):
        v.append(n % 2 == 1)
        n = T(n)
    return v


def ones(v) -> int:
    return sum(1 for b in v if b)


def cc(v) -> int:
    """`PoSW.cc`: cc [] = 0, cc (b :: v) = (3^ones v if b else 0) + 2 * cc v."""
    total, seen = 0, 0
    for b in reversed(v):
        # here `total` is cc of the tail and `seen` its number of odd steps
        total = (3**seen if b else 0) + 2 * total
        seen += 1 if b else 0
    return total


def grid_points(v):
    """The staircase as grid points (a, b), each meaning 2^a * 3^b: the odd step at position i
    contributes 2^i * 3^(number of odd steps after it)."""
    s, seen, pts = ones(v), 0, []
    for i, b in enumerate(v):
        if b:
            seen += 1
            pts.append((i, s - seen))
    return pts


def has_staircase_equation(n: int, v) -> bool:
    """The defining equation of `Collatz.Staircase`: 3^s * n + cc v = 2^k."""
    return 3 ** ones(v) * n + cc(v) == 2 ** len(v)


WORDS = [list(w) for k in range(0, 13) for w in product([False, True], repeat=k)]


def test_cc_matches_its_recursive_definition():
    """The loop above computes the recursion of `PoSW.cc`."""
    def cc_rec(v):
        if not v:
            return 0
        return (3 ** ones(v[1:]) if v[0] else 0) + 2 * cc_rec(v[1:])

    for v in WORDS:
        assert cc(v) == cc_rec(v)


def test_carry_is_a_staircase_of_grid_points():
    """The module docstring: cc v is the sum of 2^a * 3^b over one grid point per odd step, and
    read in order the points go right (a increases) and down (b decreases by one)."""
    for v in WORDS:
        pts = grid_points(v)
        assert cc(v) == sum(2**a * 3**b for a, b in pts)
        assert len(pts) == ones(v)
        for (a1, b1), (a2, b2) in zip(pts, pts[1:]):
            assert a1 < a2 and b2 == b1 - 1
        if pts:
            assert pts[-1][1] == 0


def test_cc_snoc():
    """cc_snoc_false: an even step leaves the staircase alone.
    cc_snoc_true: an odd step multiplies it by 3 and adds 2^k."""
    for v in WORDS:
        assert cc(v + [False]) == cc(v)
        assert cc(v + [True]) == 3 * cc(v) + 2 ** len(v)


def test_certificate_identity():
    """The identity behind everything: 3^s * n + cc (itin k n) = 2^k * T^k n on all of Z."""
    for n in range(-300, 1500):
        for k in range(0, 25):
            v = itin(k, n)
            assert 3 ** ones(v) * n + cc(v) == 2**k * iterate(k, n)


def test_staircase_word_and_staircase_iff():
    """staircase_word: 3^s n + cc v = 2^k forces v = itin k n and T^k n = 1.
    staircase_iff (one length at a time): the equation has a solution word of length k exactly
    when T^k n = 1, and then the word is the parity word."""
    for n in range(-60, 400):
        for k in range(0, 13):
            sols = [v for v in WORDS if len(v) == k and has_staircase_equation(n, v)]
            if iterate(k, n) == 1:
                assert sols == [itin(k, n)], (n, k)
            else:
                assert sols == [], (n, k)


def test_every_small_positive_integer_has_a_staircase():
    """conjecture_iff_staircase, on a finite range: every n from 1 to 5000 reaches 1, and its
    parity word up to that point is a staircase."""
    for n in range(1, 5001):
        k, x = 0, n
        while x != 1:
            x = T(x)
            k += 1
            assert k < 400
        v = itin(k, n)
        assert has_staircase_equation(n, v)
        assert n == (2**k - cc(v)) // 3 ** ones(v) and (2**k - cc(v)) % 3 ** ones(v) == 0


def test_staircase_unique_and_injective():
    """staircase_unique: for a fixed length an integer has at most one word (this can fail: two
    words of the same length could give the same integer).
    staircase_injective: a word belongs to at most one integer.  That half is immediate from
    n = (2^k - cc v) / 3^s and is not tested separately."""
    found = 0
    for k in range(0, 15):
        owner = {}
        for w in product([False, True], repeat=k):
            v = list(w)
            num, den = 2**k - cc(v), 3 ** ones(v)
            if num % den == 0:
                n = num // den
                assert (k, n) not in owner
                owner[(k, n)] = v
                assert itin(k, n) == v and iterate(k, n) == 1
                found += 1
    assert found > 100


def first_word(n: int):
    """The parity word of n up to its first arrival at 1."""
    k, x = 0, n
    while x != 1:
        x = T(x)
        k += 1
    return itin(k, n)


def test_the_points_alone_do_not_determine_the_integer():
    """staircase_points_shared, and the figures quoted in the note.  The word (the staircase
    together with its length k) determines the integer; the set of grid points does not.
    5 and 21 share the one-point staircase 1, under the corners 2^4 and 2^6; 3 and 227 share
    3 + 2.  From 2 to 2999 there are 2998 different words and 2962 different sets of points."""
    assert cc(itin(4, 5)) == 1 and cc(itin(6, 21)) == 1
    assert has_staircase_equation(5, itin(4, 5)) and has_staircase_equation(21, itin(6, 21))
    assert grid_points(first_word(5)) == grid_points(first_word(21)) == [(0, 0)]
    assert grid_points(first_word(3)) == grid_points(first_word(227)) == [(0, 1), (1, 0)]
    assert len(first_word(3)) == 5 and len(first_word(227)) == 11
    words = {tuple(first_word(n)) for n in range(2, 3000)}
    points = {tuple(grid_points(first_word(n))) for n in range(2, 3000)}
    assert len(words) == 2998
    assert len(points) == 2962
    # every power of two has the empty staircase
    assert all(grid_points(first_word(2**j)) == [] for j in range(1, 12))


def test_not_staircase_of_neg():
    """not_staircase_of_neg: a negative integer has no staircase (it never reaches 1); neither
    has 0."""
    for n in range(-300, 1):
        assert not any(has_staircase_equation(n, v) for v in WORDS), n


def test_staircase_seven():
    """staircase_seven: 7 reaches 1 in eleven steps, five of them odd, and
    3^5 * 7 + (81 + 54 + 36 + 48 + 128) = 2^11."""
    v = itin(11, 7)
    assert v == [True, True, True, False, True, False, False, True, False, False, False]
    assert iterate(11, 7) == 1 and all(iterate(j, 7) != 1 for j in range(11))
    assert cc(v) == 81 + 54 + 36 + 48 + 128 == 347
    assert 3**5 * 7 + 347 == 2**11
    assert grid_points(v) == [(0, 4), (1, 3), (2, 2), (4, 1), (7, 0)]
    assert [2**a * 3**b for a, b in grid_points(v)] == [81, 54, 36, 48, 128]


def test_plain_sums_of_grid_points_are_not_unique():
    """The note's contrast: as an unordered sum of distinct numbers 2^a * 3^b, 7 has three
    representations, 1 + 6, 3 + 4 and 1 + 2 + 4."""
    smooth = sorted({2**a * 3**b for a in range(4) for b in range(3) if 2**a * 3**b <= 7})
    assert smooth == [1, 2, 3, 4, 6]
    reps = [c for r in range(1, 6) for c in combinations(smooth, r) if sum(c) == 7]
    assert sorted(reps) == [(1, 2, 4), (1, 6), (3, 4)]


def test_a_cycle_is_a_closed_staircase():
    """cycle_equation, as the note reads it: on a cycle of length k, n * (2^k - 3^s) = cc v.
    Checked on the known cycles, positive and negative."""
    for n, k in ((1, 2), (2, 2), (-1, 1), (-5, 3), (-7, 3), (-10, 3), (-17, 11), (-25, 11)):
        assert iterate(k, n) == n
        v = itin(k, n)
        assert n * (2**k - 3 ** ones(v)) == cc(v)
