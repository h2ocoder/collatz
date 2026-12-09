"""Numeric cross-checks of `lean/CollatzHopf/Collatz/CopyLevels.lean`.

Each test restates one Lean theorem and brute-forces it on a finite range.
"""
from decimal import Decimal, getcontext


def T(n: int) -> int:
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def odds(j: int, n: int) -> int:
    s, x = 0, n
    for _ in range(j):
        s += x % 2
        x = T(x)
    return s


def iterate(k: int, n: int) -> int:
    for _ in range(k):
        n = T(n)
    return n


def word_survives(K: int, n: int) -> bool:
    """`Collatz.WordSurvives K n`: for all j <= K, not 3^(odds j n) < 2^j."""
    s, x = 0, n
    for j in range(1, K + 1):
        s += x % 2
        x = T(x)
        if 3**s < 2**j:
            return False
    return True


def empty_octave(K: int) -> bool:
    """`Collatz.EmptyOctave K`: no power of three in [2^K, 2^(K+1))."""
    p = 1
    while p < 2 ** (K + 1):
        if 2**K <= p:
            return False
        p *= 3
    return True


def survivor_set(K: int):
    return [r for r in range(2**K) if word_survives(K, r)]


A076227 = [1, 1, 1, 2, 3, 4, 8, 13, 19, 38, 64, 128, 226, 367, 734, 1295, 2114]
SURV = {K: survivor_set(K) for K in range(0, 17)}


def test_counts_are_a076227():
    """The word-level survivor counts for K = 0..16 are OEIS A076227, the same table that
    `Sieve.lean` checks in the kernel for its own (integer-drop) survivor list."""
    assert [len(SURV[K]) for K in range(17)] == A076227


def test_wordSurvives_succ():
    """wordSurvives_succ: WordSurvives (K+1) n iff WordSurvives K n and
    not 3^(odds (K+1) n) < 2^(K+1)."""
    for K in range(0, 12):
        for n in range(-300, 700):
            rhs = word_survives(K, n) and not 3 ** odds(K + 1, n) < 2 ** (K + 1)
            assert word_survives(K + 1, n) == rhs


def test_wordSurvives_add():
    """wordSurvives_add: WordSurvives K (n + 2^K t) iff WordSurvives K n."""
    for K in range(0, 11):
        for n in range(-40, 2**K + 40):
            base = word_survives(K, n)
            for t in (-3, -1, 1, 2, 7):
                assert word_survives(K, n + 2**K * t) == base


def test_parity_flip():
    """parity_flip: T^K (n + 2^K) is odd iff T^K n is even."""
    for K in range(0, 12):
        for n in range(-200, 600):
            assert (iterate(K, n + 2**K) % 2 == 1) == (iterate(K, n) % 2 == 0)


def test_children_of_a_survivor():
    """wordSurvives_succ_of_odd: the half that takes the odd step survives.
    wordSurvives_succ_of_even: the half that takes the even step survives iff
    not 3^s < 2^(K+1)."""
    seen_odd = seen_even_alive = seen_even_dead = 0
    for K in range(0, 13):
        for r in SURV[K]:
            for n in (r, r + 2**K):
                s = odds(K, n)
                if iterate(K, n) % 2 == 1:
                    assert word_survives(K + 1, n)
                    seen_odd += 1
                else:
                    alive = not 3**s < 2 ** (K + 1)
                    assert word_survives(K + 1, n) == alive
                    seen_even_alive += alive
                    seen_even_dead += not alive
    assert seen_odd and seen_even_alive and seen_even_dead


def test_copy_level():
    """copy_level: if the octave [2^K, 2^(K+1)) holds no power of three, then for every n
    WordSurvives (K+1) n iff WordSurvives K n, and WordSurvives (K+1) (n + 2^K) iff
    WordSurvives K n."""
    levels = [K for K in range(0, 15) if empty_octave(K)]
    assert levels == [2, 5, 8, 10, 13]
    for K in levels:
        for n in list(range(-64, 0)) + list(range(2**K)):
            a = word_survives(K, n)
            assert word_survives(K + 1, n) == a
            assert word_survives(K + 1, n + 2**K) == a


def test_copy_fails_at_a_stamp_level():
    """At a level whose octave holds a power of three the copy statement is false for some box
    (so the hypothesis of copy_level is needed)."""
    for K in range(0, 13):
        if not empty_octave(K):
            assert any(
                word_survives(K + 1, n) != word_survives(K, n)
                or word_survives(K + 1, n + 2**K) != word_survives(K, n)
                for n in range(2**K)
            ), K


def test_octave_unique_and_bracket():
    """octave_unique: an octave holds at most one power of three.
    emptyOctave_of_bracket: 3^s < 2^K and 2^(K+1) <= 3^(s+1) make octave K empty."""
    for K in range(0, 300):
        inside = [s for s in range(0, 200) if 2**K <= 3**s < 2 ** (K + 1)]
        assert len(inside) <= 1
        bracket = [s for s in range(0, 200) if 3**s < 2**K and 2 ** (K + 1) <= 3 ** (s + 1)]
        assert bool(bracket) == empty_octave(K) == (not inside)


def test_named_octaves():
    """emptyOctave_2, _5, _8, _10, _13, _16 and not_emptyOctave_4."""
    assert [K for K in range(0, 18) if empty_octave(K)] == [2, 5, 8, 10, 13, 16]
    assert not empty_octave(4) and 2**4 <= 27 < 2**5


def test_copy_levels_are_a_beatty_sequence():
    """The docstring's description (not formalized): the copy levels K + 1 are the integers
    floor(j * log 3 / log (3/2)) + 1, j = 1, 2, ...  Checked for the first 300 of them."""
    getcontext().prec = 80
    beta = Decimal(3).ln() / Decimal("1.5").ln()
    beatty = [int(j * beta) + 1 for j in range(1, 301)]
    copy = [K + 1 for K in range(0, beatty[-1] + 1) if empty_octave(K)]
    assert copy[:300] == beatty
    assert beatty[:8] == [3, 6, 9, 11, 14, 17, 19, 22]
    # gaps are only 2 or 3
    assert {b - a for a, b in zip(beatty, beatty[1:])} == {2, 3}


def test_stamp_level():
    """stamp_level: if 2^K <= 3^s0 < 2^(K+1), a survivor of level K survives level K+1 iff
    not (T^K n is even and odds K n = s0)."""
    newly = []
    for K in range(0, 16):
        inside = [s for s in range(0, 30) if 2**K <= 3**s < 2 ** (K + 1)]
        if not inside:
            continue
        s0 = inside[0]
        count = 0
        for r in SURV[K]:
            for n in (r, r + 2**K):
                marked = iterate(K, n) % 2 == 0 and odds(K, n) == s0
                assert word_survives(K + 1, n) == (not marked)
                count += marked
        newly.append(count)
    # the numbers of newly marked boxes are the dropping-word counts
    # (`droppingCount_table`; OEIS A100982 from the second entry on)
    assert newly == [1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476]


def test_card_doubles_exactly_at_copy_levels():
    """card_survivorSet_succ_of_emptyOctave: |survivorSet (K+1)| = 2 |survivorSet K| when
    octave K is empty.  (Checked here: and only then, for K < 16.)"""
    for K in range(0, 16):
        doubled = len(SURV[K + 1]) == 2 * len(SURV[K])
        assert doubled == empty_octave(K)
        if empty_octave(K):
            assert SURV[K + 1] == SURV[K] + [r + 2**K for r in SURV[K]]


def test_survivor_sets_five_and_six():
    """survivorSet_five, survivorSet_six, card_survivorSet_six."""
    assert SURV[5] == [7, 15, 27, 31]
    assert SURV[6] == [7, 15, 27, 31, 39, 47, 59, 63]
    assert len(SURV[6]) == 2 * len(SURV[5])


def test_word_survivors_are_sieve_survivors():
    """mem_survivors_of_wordSurvives: a word-level survivor r < 2^K is in the survivor list of
    Sieve.lean (representative rep K r has no real drop within K steps).  The converse is CST
    for the representatives; it holds on this range but is not a theorem."""

    def rep(K, r):
        return r + 2**K if r < 2 else r

    def sieve_survivor(K, r):
        n = rep(K, r)
        x = n
        for _ in range(K):
            x = T(x)
            if x < n:
                return False
        return True

    for K in range(0, 15):
        sieve = [r for r in range(2**K) if sieve_survivor(K, r)]
        assert set(SURV[K]) <= set(sieve)
        assert SURV[K] == sieve  # observed, not proved


def test_coefficient_stopping_times_skip_the_copy_levels():
    """The docstring's remark (not formalized): the first word drop of an integer never happens
    at a copy level 3, 6, 9, 11, 14, 17, ..."""
    copy = {K + 1 for K in range(0, 400) if empty_octave(K)}
    seen = set()
    for n in range(2, 60001):
        s, x = 0, n
        for j in range(1, 400):
            s += x % 2
            x = T(x)
            if 3**s < 2**j:
                seen.add(j)
                break
    assert seen and not (seen & copy)
    assert {1, 2, 4, 5, 7, 8, 10, 12, 13} <= seen


def test_exists_stamped_and_copy_level_iff():
    """exists_stamped: if 3^s0 lies in [2^K, 2^(K+1)), the word "s0 odd steps, then even steps"
    survives level K and is marked at level K + 1 (odds_of_itin_replicate: it has min(j, s0) odd
    steps among its first j).  copy_level_iff: so level K + 1 is level K drawn twice exactly
    when the octave is empty."""
    for K in range(0, 14):
        copies = all(word_survives(K + 1, n) == word_survives(K, n) for n in range(2 ** (K + 1)))
        assert copies == empty_octave(K), K
        if empty_octave(K):
            continue
        s0 = next(s for s in range(K + 2) if 2**K <= 3**s < 2 ** (K + 1))
        target = [1] * s0 + [0] * (K + 1 - s0)
        witnesses = []
        for m in range(2 ** (K + 1)):
            x, word = m, []
            for _ in range(K + 1):
                word.append(x % 2)
                x = T(x)
            if word == target:
                witnesses.append(m)
        assert len(witnesses) == 1
        n = witnesses[0]
        assert word_survives(K, n) and not word_survives(K + 1, n)
        for j in range(K + 2):
            assert odds(j, n) == min(j, s0)

