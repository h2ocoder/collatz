"""Numerical cross-checks of lean/CollatzHopf/Collatz/Density.lean.

That file machine-checks an elementary, finite form of the Terras-Everett density theorem
("almost every integer falls below itself"; Terras 1976, Everett 1977).  Each test below restates
one Lean theorem in its docstring and checks it by brute force for small parameters.  This is
not what makes the theorems true (the Lean kernel does that); it guards against a statement that
was written down wrongly and still happens to be provable, and it documents the statements in
executable form.

The definitions are deliberately independent of the `collatz` package: they mirror `PoSW.T`,
`PoSW.itin`, `PoSW.ones`, `Collatz.words`, `Collatz.odds` and `Collatz.Density.notDropped` in
Lean.  Python's `//` and `%` agree with Lean's `Int` division and remainder for a positive
divisor, so `(n % 2 ^ K).toNat` in Lean is `n % 2 ** K` here.

Where a theorem cannot be brute-forced at the parameters its proof uses (the density theorems
need `K = 80 m` steps), the docstring says exactly what is checked instead.
"""

import random
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb

import pytest

K_MAX = 16  # residues mod 2^16 and words of length 16 are enumerated in full


# --- the Lean definitions, transcribed -------------------------------------------

def T(n):
    """Terras map on Z (PoSW.T)."""
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def iterate_T(k, n):
    for _ in range(k):
        n = T(n)
    return n


def itin(k, n):
    """Parities of n, T n, ..., T^(k-1) n; True = odd (PoSW.itin)."""
    out = []
    for _ in range(k):
        out.append(n % 2 == 1)
        n = T(n)
    return out


def ones(v):
    """Number of True entries (PoSW.ones)."""
    return sum(1 for b in v if b)


def odds(k, n):
    """Collatz.odds k n = ones (itin k n), computed without building the list."""
    s = 0
    for _ in range(k):
        if n % 2 == 1:
            s += 1
            n = (3 * n + 1) // 2
        else:
            n //= 2
    return s


def words(k):
    """Collatz.words: words 0 = [[]], words (k+1) = flatMap (v -> [False::v, True::v])."""
    out = [()]
    for _ in range(k):
        out = [w for v in out for w in ((False,) + v, (True,) + v)]
    return out


@lru_cache(maxsize=None)
def ones_histogram(k):
    """ones_histogram(k)[s] = number of Bool lists of length k with s True entries, by
    enumerating all 2^k lists (no binomial formula)."""
    return Counter(ones(v) for v in product((False, True), repeat=k))


def word_dropped(s, k):
    """The word-drop condition of the Lean file: 3 ^ s < 2 ^ k."""
    return 3 ** s < 2 ** k


@lru_cache(maxsize=None)
def not_dropped(k):
    """Collatz.Density.notDropped k: residues r < 2^k with not (3 ^ odds k r < 2 ^ k)."""
    return frozenset(r for r in range(2 ** k) if not word_dropped(odds(k, r), k))


def count_not_below(k, start, stop):
    """Number of n in [start, stop) with not (T^[k] n < n)."""
    return sum(1 for n in range(start, stop) if not iterate_T(k, n) < n)


# --- the words of length K ----------------------------------------------------------

@pytest.mark.parametrize("k", range(0, 13))
def test_words_lists_every_bool_list_once(k):
    """Density.mem_words_iff, Density.nodup_words, Density.length_words:
    v in words K <-> v.length = K;  (words K).Nodup;  (words K).length = 2 ^ K."""
    w = words(k)
    assert len(w) == 2 ** k
    assert len(set(w)) == len(w)
    assert set(w) == set(product((False, True), repeat=k))


# --- (a) the generating function -----------------------------------------------------

@pytest.mark.parametrize("k", range(0, K_MAX + 1))
def test_sum_two_pow_ones_words(k):
    """sum_two_pow_ones_words (K : N) :
    ((words K).map fun v => 2 ^ ones v).sum = 3 ^ K."""
    total = sum(2 ** ones(v) for v in product((False, True), repeat=k))
    assert total == 3 ** k


@pytest.mark.parametrize("k", range(0, 13))
def test_sum_two_pow_ones_over_lean_words(k):
    """The same sum taken over the transcription of the Lean list `words K` itself, and over
    its set of distinct members (sum_two_pow_ones_toFinset)."""
    w = words(k)
    assert sum(2 ** ones(v) for v in w) == 3 ** k
    assert sum(2 ** ones(v) for v in set(w)) == 3 ** k


# --- (b) the Markov-type count --------------------------------------------------------

@pytest.mark.parametrize("k", range(0, K_MAX + 1))
def test_countP_ones_ge_mul_le(k):
    """countP_ones_ge_mul_le (K a : N) :
    (words K).countP (fun v => decide (a <= ones v)) * 2 ^ a <= 3 ^ K."""
    hist = ones_histogram(k)
    for a in range(0, k + 3):
        count = sum(c for s, c in hist.items() if a <= s)
        assert count * 2 ** a <= 3 ** k, (k, a, count)


def test_markov_weight_cannot_be_three():
    """The weight in (b) is 2.  With 3 ^ a in place of 2 ^ a the inequality is false for some
    a (searched at K = 8), so the test above is not vacuous."""
    k = 8
    hist = ones_histogram(k)
    violations = [a for a in range(0, k + 1)
                  if sum(c for s, c in hist.items() if a <= s) * 3 ** a > 3 ** k]
    assert violations


# --- (c) a word that has not dropped has many odd steps ------------------------------

def test_five_mul_le_of_not_word_drop():
    """five_mul_le_of_not_word_drop {s K : N} (h : not ((3:Z) ^ s < 2 ^ K)) : 5 * K <= 8 * s."""
    for k in range(0, 200):
        for s in range(0, 200):
            if not word_dropped(s, k):
                assert 5 * k <= 8 * s, (s, k)


def test_five_eighths_cannot_be_two_thirds():
    """(c) with `2 * K <= 3 * s` in place of `5 * K <= 8 * s` is false: a search finds cells
    (K, s) that have not dropped with fewer than two thirds of the steps odd (the first is
    (11, 7), since 3^7 = 2187 > 2048 = 2^11).  So the test above is not vacuous."""
    bad = [(k, s) for k in range(0, 40) for s in range(0, 40)
           if not word_dropped(s, k) and not 2 * k <= 3 * s]
    assert bad
    assert min(bad) == (11, 7)


# --- (d) few words have not dropped ---------------------------------------------------

@pytest.mark.parametrize("k", range(0, K_MAX + 1))
def test_countP_not_word_drop_mul_le(k):
    """countP_not_word_drop_mul_le (K a : N) (ha : 8 * a <= 5 * K) :
    (words K).countP (fun v => decide (not ((3:Z) ^ ones v < 2 ^ K))) * 2 ^ a <= 3 ^ K."""
    hist = ones_histogram(k)
    count = sum(c for s, c in hist.items() if not word_dropped(s, k))
    for a in range(0, k + 1):
        if 8 * a <= 5 * k:
            assert count * 2 ** a <= 3 ** k, (k, a, count)


@pytest.mark.parametrize("j", [0, 1, 2])
def test_countP_not_word_drop_eight_mul(j):
    """countP_not_word_drop_eight_mul (j : N) :
    (words (8 * j)).countP (fun v => decide (not ((3:Z) ^ ones v < 2 ^ (8 * j)))) * 32 ^ j
      <= 6561 ^ j."""
    k = 8 * j
    hist = ones_histogram(k)
    count = sum(c for s, c in hist.items() if not word_dropped(s, k))
    assert count * 32 ** j <= 6561 ** j, (j, count)


# --- (e) residues -------------------------------------------------------------------

@pytest.mark.parametrize("k", range(0, K_MAX + 1))
def test_card_notDropped_le_word_count(k):
    """Density.card_notDropped_le_countP (K : N) :
    (notDropped K).card <= (words K).countP fun v => decide (not ((3:Z) ^ ones v < 2 ^ K)).
    (Lean proves <=; by the Terras bijection the two are equal, which is checked here too.)"""
    hist = ones_histogram(k)
    word_count = sum(c for s, c in hist.items() if not word_dropped(s, k))
    assert len(not_dropped(k)) <= word_count
    assert len(not_dropped(k)) == word_count


@pytest.mark.parametrize("k", range(0, 13))
def test_itin_is_injective_on_residues(k):
    """Density.eq_of_itin_eq (K : N) {r r' : N} (hr : r < 2 ^ K) (hr' : r' < 2 ^ K)
    (h : itin K r = itin K r') : r = r'  (the Terras bijection)."""
    seen = {tuple(itin(k, r)) for r in range(2 ** k)}
    assert len(seen) == 2 ** k


@pytest.mark.parametrize("k", range(0, K_MAX + 1))
def test_card_notDropped_mul_le(k):
    """card_notDropped_mul_le (K a : N) (ha : 8 * a <= 5 * K) :
    (notDropped K).card * 2 ^ a <= 3 ^ K."""
    card = len(not_dropped(k))
    for a in range(0, k + 1):
        if 8 * a <= 5 * k:
            assert card * 2 ** a <= 3 ** k, (k, a, card)


@pytest.mark.parametrize("j", [0, 1, 2])
def test_card_notDropped_eight_mul(j):
    """card_notDropped_eight_mul (j : N) : (notDropped (8 * j)).card * 32 ^ j <= 6561 ^ j."""
    card = len(not_dropped(8 * j))
    assert card * 32 ** j <= 6561 ** j, (j, card)


def test_notDropped_eight_card():
    """notDropped_eight_card : (notDropped 8).card = 37."""
    assert len(not_dropped(8)) == 37


@pytest.mark.parametrize("k", range(0, K_MAX + 1))
def test_two_pow_sub_one_mem_notDropped(k):
    """two_pow_sub_one_mem_notDropped (K : N) : 2 ^ K - 1 in notDropped K."""
    assert 2 ** k - 1 in not_dropped(k)


# --- (f) every other integer above 3^K drops ------------------------------------------

def _sample_above(k):
    """Integers n >= 3^k: three full blocks of residues just above 3^k, and a spread of
    larger ones."""
    base = 3 ** k
    near = range(base, base + min(3 * 2 ** k, 6000))
    far = (base * (10 ** e) + 7919 * i for e in (1, 3, 9) for i in range(300))
    return list(near) + list(far)


@pytest.mark.parametrize("k", range(0, 13))
def test_drop_of_not_mem_notDropped(k):
    """drop_of_not_mem_notDropped {K : N} {n : Z} (hn : 3 ^ K <= n)
    (h : (n % 2 ^ K).toNat not in notDropped K) : T^[K] n < n."""
    nd = not_dropped(k)
    checked = 0
    for n in _sample_above(k):
        if n % 2 ** k not in nd:
            assert iterate_T(k, n) < n, (k, n)
            checked += 1
    assert checked > 0 or k == 0  # at K = 0 the only residue is in notDropped 0


@pytest.mark.parametrize("k", range(0, 13))
def test_not_drop_of_mem_notDropped(k):
    """not_drop_of_mem_notDropped {K : N} {n : Z} (hn : 0 < n)
    (h : (n % 2 ^ K).toNat in notDropped K) : not (T^[K] n < n)."""
    nd = not_dropped(k)
    for n in list(range(1, 4000)) + _sample_above(k):
        if n % 2 ** k in nd:
            assert not iterate_T(k, n) < n, (k, n)


@pytest.mark.parametrize("k", range(0, 13))
def test_drop_iff_not_mem_notDropped(k):
    """drop_iff_not_mem_notDropped {K : N} {n : Z} (hn : 3 ^ K <= n) :
    T^[K] n < n <-> (n % 2 ^ K).toNat not in notDropped K."""
    nd = not_dropped(k)
    for n in _sample_above(k):
        assert (iterate_T(k, n) < n) == (n % 2 ** k not in nd), (k, n)


def test_size_hypothesis_of_f_is_needed():
    """Without `3 ^ K <= n`, (f) is false: there are n > 1 below 3^K whose residue is not in
    notDropped K and yet T^[K] n >= n (the carry holds a small integer up).  Found by search."""
    found = [(k, n) for k in range(1, 9) for n in range(2, 3 ** k)
             if n % 2 ** k not in not_dropped(k) and not iterate_T(k, n) < n]
    assert found
    assert all(n < 3 ** k for k, n in found)


# --- (g) the count in windows ----------------------------------------------------------

@pytest.mark.parametrize("k", range(0, 11))
def test_card_not_drop_window_le(k):
    """Density.card_not_drop_window_le (K N : N) {a : Z} (ha : 3 ^ K <= a) :
    ((Finset.Ico a (a + N * 2 ^ K)).filter fun n => not (T^[K] n < n)).card
      <= N * (notDropped K).card.
    (For windows above 3^K the count is in fact equal to N * card, checked here too.)"""
    card = len(not_dropped(k))
    for a in (3 ** k, 3 ** k + 1, 3 ** k + 2 ** k // 2 + 3, 5 * 3 ** k + 11):
        for big_n in (0, 1, 2, 3):
            count = count_not_below(k, a, a + big_n * 2 ** k)
            assert count <= big_n * card, (k, a, big_n, count)
            assert count == big_n * card, (k, a, big_n, count)


@pytest.mark.parametrize("j,big_n,offset", [
    (0, 0, 0), (0, 1, 0), (0, 5, 3),
    (1, 0, 0), (1, 1, 0), (1, 2, 0), (1, 3, 1), (1, 4, 12345), (1, 7, 10 ** 9),
    (2, 1, 0), (2, 2, 777),
])
def test_terras_everett_count(j, big_n, offset):
    """terras_everett_count (j N : N) {a : Z} (ha : 3 ^ (8 * j) <= a) :
    ((Finset.Ico a (a + N * 2 ^ (8 * j))).filter fun n => not (T^[8 * j] n < n)).card * 32 ^ j
      <= N * 6561 ^ j."""
    k = 8 * j
    a = 3 ** k + offset
    count = count_not_below(k, a, a + big_n * 2 ** k)
    assert count * 32 ** j <= big_n * 6561 ** j, (j, big_n, a, count)


def test_terras_everett_count_is_about_step_k_exactly():
    """The predicate in (g) is `not (T^[K] n < n)`: not below itself at step K exactly.  An
    integer that has not been below itself at any step up to K is counted, so the bound also
    covers "has not dropped within K steps".  Checked on one window at K = 8."""
    k, a = 8, 3 ** 8
    never_within = sum(1 for n in range(a, a + 256)
                       if all(iterate_T(i, n) >= n for i in range(1, k + 1)))
    at_step = count_not_below(k, a, a + 256)
    assert never_within <= at_step
    assert at_step * 32 <= 6561


# --- the share tends to zero ----------------------------------------------------------

def test_bernoulli_and_mul_pow_le_pow():
    """Density.bernoulli (j : N) : 6561 ^ j * (6561 + 1631 * j) <= 8192 ^ j * 6561, and
    Density.mul_pow_le_pow {m j : N} (hj : 5 * m <= j) : m * 6561 ^ j <= 8192 ^ j."""
    for j in range(0, 400):
        assert 6561 ** j * (6561 + 1631 * j) <= 8192 ** j * 6561, j
    for m in range(0, 60):
        for j in range(5 * m, 5 * m + 40):
            assert m * 6561 ** j <= 8192 ** j, (m, j)


def test_mul_pow_le_pow_needs_j_large():
    """The hypothesis `5 * m <= j` cannot simply be dropped: m * 6561 ^ j <= 8192 ^ j fails
    for some j < 5 * m."""
    assert any(m * 6561 ** j > 8192 ** j for m in range(1, 20) for j in range(0, 5 * m))


def _word_count_not_dropped(k):
    """Number of words of length k that have not dropped, by the binomial formula."""
    return sum(comb(k, s) for s in range(k + 1) if not word_dropped(s, k))


def test_binomial_formula_matches_residue_count():
    """The binomial count used in the next test equals the brute-force residue count
    (notDropped K).card for every K <= 16."""
    for k in range(0, K_MAX + 1):
        assert _word_count_not_dropped(k) == len(not_dropped(k)), k


def test_card_notDropped_mul_le_two_pow():
    """card_notDropped_mul_le_two_pow {m j : N} (hj : 5 * m <= j) :
    (notDropped (8 * j)).card * m <= 2 ^ (8 * j).

    For m >= 2 this needs K = 8 j >= 80, out of reach of enumeration.  Checked here with the
    binomial count of the words that have not dropped, which equals (notDropped K).card for
    K <= 16 by the previous test (and for all K by the Terras bijection)."""
    for m in range(0, 13):
        for j in range(5 * m, 5 * m + 12):
            k = 8 * j
            assert _word_count_not_dropped(k) * m <= 2 ** k, (m, j)


@pytest.mark.parametrize("m,j,big_n,offset", [(2, 10, 1, 0), (2, 10, 3, 10 ** 30), (3, 15, 2, 5)])
def test_almost_all_drop_sampled(m, j, big_n, offset):
    """almost_all_drop {m j : N} (hj : 5 * m <= j) (N : N) {a : Z} (ha : 3 ^ (8 * j) <= a) :
    ((Finset.Ico a (a + N * 2 ^ (8 * j))).filter fun n => not (T^[8 * j] n < n)).card * m
      <= N * 2 ^ (8 * j).

    For m >= 2 the window has at least 2^80 members and cannot be enumerated.  This is a
    sampled check, not an enumeration: 6000 integers are drawn from the window with a fixed
    seed, and the sampled share of failures is required to (i) be at most 1 / m, and (ii) agree
    with the exact share of words that have not dropped (binomial count) to within 0.01."""
    assert 5 * m <= j
    k = 8 * j
    a = 3 ** k + offset
    rng = random.Random(1976 + 1977 + m + j)
    samples = 6000
    fails = 0
    for _ in range(samples):
        n = a + rng.randrange(big_n * 2 ** k)
        if not iterate_T(k, n) < n:
            fails += 1
    assert fails * m <= samples, (m, j, fails)
    exact_share = _word_count_not_dropped(k) / 2 ** k
    assert abs(fails / samples - exact_share) < 0.01, (fails / samples, exact_share)


# --- natural density --------------------------------------------------------------------

@pytest.mark.parametrize("k", range(0, 9))
def test_card_initial_le(k):
    """Density.card_initial_le (K X : N) :
    ((Finset.Icc (1 : Z) X).filter fun n => not (T^[K] n < n)).card
      <= 3 ^ K + (X / 2 ^ K + 1) * (notDropped K).card."""
    card = len(not_dropped(k))
    flags = [0] + [0 if iterate_T(k, n) < n else 1 for n in range(1, 20001)]
    running = 0
    for x in range(0, 20001):
        running += flags[x]
        assert running <= 3 ** k + (x // 2 ** k + 1) * card, (k, x, running)


def test_density_not_dropped_shape_with_small_witness():
    """density_not_dropped (m : N) : exists K X0 : N, forall X : N, X0 <= X ->
    ((Finset.Icc (1 : Z) X).filter fun n => not (T^[K] n < n)).card * m <= X.

    The Lean witness is K = 80 m, X0 = 2 m * 3 ^ K + 2 ^ K: far too large to enumerate.  What is
    checked here is the same statement with a smaller witness, on a finite range of X:
    m = 2 and m = 3 with K = 8 (share 37/256), for X0 <= X <= X0 + 30000 where
    X0 = 2 m * 3 ^ K + 2 ^ K as in `Density.card_initial_mul_le`.  (The fact that makes this
    witness valid, (notDropped K).card * (2 m) <= 2 ^ K, is asserted.)"""
    k = 8
    for m in (2, 3):
        assert len(not_dropped(k)) * (2 * m) <= 2 ** k
        x0 = 2 * m * 3 ** k + 2 ** k
        running = count_not_below(k, 1, x0)
        for x in range(x0, x0 + 30001):
            running += 0 if iterate_T(k, x) < x else 1
            assert running * m <= x, (m, x, running)


def test_terras_everett_density_shape():
    """terras_everett_density (m : N) : exists X0 : N, forall X : N, X0 <= X ->
    forall S : Finset Z, (forall n in S, 0 < n /\\ n <= X /\\ forall k, not (T^[k] n < n))
      -> S.card * m <= X.

    Brute force cannot quantify over all k, so the largest admissible S is over-estimated by
    the integers in [1, X] that are not below themselves at any of the first 120 steps; for
    X <= 3000 that set is computed to be {1}.  With the witness X0 = m the inequality is then
    checked for m <= 50 and X <= 3000.  This checks the shape of the statement on a small
    range, not its proof: the Lean witness X0 is astronomically larger."""
    limit = 3000
    never = [n for n in range(1, limit + 1)
             if all(iterate_T(k, n) >= n for k in range(0, 121))]
    assert never == [1]
    for m in range(0, 51):
        for x in range(max(m, 1), limit + 1):
            s_card = sum(1 for n in never if n <= x)
            assert s_card * m <= x, (m, x, s_card)


# --- the -1 test ----------------------------------------------------------------------

def test_neg_rise_of_word_drop():
    """neg_rise_of_word_drop {n : Z} {K : N} (hn : n < 0)
    (h : (3:Z) ^ odds K n < 2 ^ K) : n < T^[K] n."""
    hits = 0
    for n in range(-3000, 0):
        for k in range(0, 25):
            if word_dropped(odds(k, n), k):
                assert n < iterate_T(k, n), (n, k)
                hits += 1
    assert hits > 0


@pytest.mark.parametrize("j,big_n,gap", [
    (0, 4, 0), (1, 1, 0), (1, 3, 0), (1, 2, 1), (1, 5, 99999), (2, 1, 0), (2, 1, 31),
])
def test_terras_everett_count_neg(j, big_n, gap):
    """terras_everett_count_neg (j N : N) {a : Z} (ha : a + N * 2 ^ (8 * j) <= 0) :
    ((Finset.Ico a (a + N * 2 ^ (8 * j))).filter fun n => not (n < T^[8 * j] n)).card * 32 ^ j
      <= N * 6561 ^ j."""
    k = 8 * j
    stop = -gap
    a = stop - big_n * 2 ** k
    assert a + big_n * 2 ** k <= 0
    count = sum(1 for n in range(a, stop) if not n < iterate_T(k, n))
    assert count * 32 ** j <= big_n * 6561 ** j, (j, big_n, a, count)


def test_negative_cycles_are_among_the_failures():
    """The -1 test in words: -1, -5 and -17 lie on cycles, and none of them is ever strictly
    above itself, so each is a failure of `n < T^[K] n` at every stage K.  The density count
    holds on the negative integers all the same; it cannot see a cycle."""
    for n, period in ((-1, 1), (-5, 3), (-17, 11)):
        assert iterate_T(period, n) == n
        for k in range(0, 80):
            assert not n < iterate_T(k, n), (n, k)
