"""Brute-force cross-checks of lean/CollatzHopf/Collatz/DroppingWords.lean.

Each test restates one Lean theorem in its docstring and checks it on every parity word up to
a fixed length (or every cell, or every class, up to a bound).  This is not what makes the
theorems true (the Lean kernel does that).  It guards against a statement that was written down
wrongly and still happens to be provable, and it documents the statements in executable form.

The definitions here are written from the Lean definitions, not from the Lean proofs:
a word is a tuple of bools (True = odd step), `dropped` is `Collatz.WordDropped`,
`is_dropping` is `Collatz.IsDroppingWord`, `rotate` is `List.rotate`.

Nothing in this file bears on the Collatz conjecture: every statement is about words.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb

MAXLEN = 14  # every word of length <= MAXLEN is enumerated: 32767 words


# --- the Lean definitions, transcribed -------------------------------------------

def ones(v):
    """PoSW.ones: the number of odd steps."""
    return sum(v)


def dropped(v):
    """Collatz.WordDropped: 3 ^ ones v < 2 ^ v.length."""
    return 3 ** ones(v) < 2 ** len(v)


@lru_cache(maxsize=None)
def is_dropping(v):
    """Collatz.IsDroppingWord: dropped at the end and at no proper nonempty prefix."""
    return dropped(v) and not any(dropped(v[:j]) for j in range(1, len(v)))


def no_prefix_dropped(r):
    """Collatz.NoPrefixDropped: no nonempty prefix of r (r itself included) has dropped."""
    return not any(dropped(r[:j]) for j in range(1, len(r) + 1))


def rotate(v, n):
    """List.rotate: l.rotate n = l.drop (n % l.length) ++ l.take (n % l.length)."""
    if not v:
        return v
    n %= len(v)
    return v[n:] + v[:n]


def is_rotated(a, b):
    """List.IsRotated: some rotation of a equals b."""
    return any(rotate(a, n) == b for n in range(max(len(a), 1)))


def drop_len(s):
    """Collatz.dropLen = Nat.log2 (3 ^ s) + 1: the least k with 3 ^ s < 2 ^ k."""
    return (3 ** s).bit_length()


def k_of(s):
    """Collatz.kOf = Nat.clog 2 (3 ^ s): the least k with 3 ^ s <= 2 ^ k."""
    k = 0
    while 2 ** k < 3 ** s:
        k += 1
    return k


def monus(a, b):
    """Subtraction on the naturals, as in Lean: a - b = 0 when b > a."""
    return max(a - b, 0)


def words(n):
    return product((False, True), repeat=n)


def all_words(max_len):
    for n in range(max_len + 1):
        yield from words(n)


def factorizations(v):
    """Every (ws, r) with each piece of ws a dropping word, r with no dropped nonempty prefix
    and concat(ws) + r == v.  Exhaustive: every dropping prefix is tried, not only the first."""
    out = []
    if no_prefix_dropped(v):
        out.append(((), v))
    for j in range(1, len(v) + 1):
        if is_dropping(v[:j]):
            out.extend(((v[:j],) + ws, r) for ws, r in factorizations(v[j:]))
    return out


def chains(v):
    """Every way to write v exactly as a concatenation of dropping words."""
    return [ws for ws, r in factorizations(v) if r == ()]


# --- dropping words, listed two independent ways ---------------------------------

FULL_S = 10  # classes whose words are found by filtering all 2 ^ dropLen s words
TABLE = [1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045]  # Collatz.droppingCount_table
LENGTHS = [1, 2, 4, 5, 7, 8, 10, 12, 13, 15, 16, 18, 20, 21]  # Collatz.dropLen_table
A100982 = [1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045]  # OEIS, offset 1: a(1), a(2), ...


@lru_cache(maxsize=None)
def dropping_words_by_filter(s):
    """Filter every word of length dropLen s (what Collatz.droppingWords does)."""
    return tuple(v for v in words(drop_len(s)) if ones(v) == s and is_dropping(v))


@lru_cache(maxsize=None)
def dropping_words_by_growth(s):
    """Grow undropped prefixes letter by letter and keep those that drop with s odd steps.
    No length is assumed: a branch stops when it drops or exceeds s odd steps."""
    found = []
    stack = [()]
    while stack:
        u = stack.pop()
        for b in (False, True):
            w = u + (b,)
            if ones(w) > s:
                continue
            if dropped(w):
                if ones(w) == s:
                    found.append(w)
            else:
                stack.append(w)
    return tuple(found)


def count(s):
    return len(dropping_words_by_growth(s))


# --- words: prefix-freeness and the unique factorisation ---------------------------

def test_the_two_listings_agree():
    """Collatz.mem_droppingWords: v ∈ droppingWords s ↔ IsDroppingWord v ∧ ones v = s.
    Filtering the words of length dropLen s finds every dropping word with s odd steps."""
    for s in range(FULL_S + 1):
        by_filter = set(dropping_words_by_filter(s))
        by_growth = set(dropping_words_by_growth(s))
        assert by_filter == by_growth
        assert len(by_growth) == len(dropping_words_by_growth(s))  # no word listed twice


def test_prefix_free():
    """Collatz.IsDroppingWord.eq_of_prefix:
    IsDroppingWord u → IsDroppingWord v → u <+: v → u = v."""
    droppers = {v for v in all_words(MAXLEN) if is_dropping(v)}
    assert len(droppers) > 100
    for v in droppers:
        for j in range(len(v)):
            assert v[:j] not in droppers


def test_unique_factorization():
    """Collatz.existsUnique_factorization: for every word v,
    ∃! (ws, r), DroppingChain ws ∧ NoPrefixDropped r ∧ ws.flatten ++ r = v."""
    with_remainder = with_pieces = 0
    for v in all_words(MAXLEN):
        found = factorizations(v)
        assert len(found) == 1, (v, found)
        ws, r = found[0]
        with_remainder += bool(r)
        with_pieces += len(ws) >= 2
    assert with_remainder > 1000 and with_pieces > 1000


def test_linear_sharp_word_may_leave_a_remainder():
    """Why the remainder is in the statement: "every sharp word is a chain of dropping words"
    is false for a word read from its first letter.  1 0 0 1 has dropped (9 < 16) and is
    10 · 0 followed by the remainder 1.  Read around the circle it is the dropping word 1100
    (Collatz.exists_chain_rotation)."""
    v = (True, False, False, True)
    assert dropped(v)
    assert factorizations(v) == [(((True, False), (False,)), (True,))]
    assert chains(v) == []
    assert is_dropping(rotate(v, 3)) and rotate(v, 3) == (True, True, False, False)


def test_control_dropped_words_are_not_prefix_free():
    """Control: with "dropped" in place of "dropping word" the factorisation is not unique, so
    the test above can fail.  The word 1 0 0 is 10·0 and also the single dropped word 100."""
    v = (True, False, False)
    assert dropped(v) and dropped(v[:2]) and dropped(v[2:])
    assert not is_dropping(v)
    assert factorizations(v) == [(((True, False), (False,)), ())]


# --- cyclic words --------------------------------------------------------------------

def test_dropping_rotation_unique():
    """Collatz.dropping_rotation_unique: i < v.length → j < v.length →
    IsDroppingWord (v.rotate i) → IsDroppingWord (v.rotate j) → i = j.
    Also: a word with a dropping rotation has dropped (no sharpness hypothesis is needed)."""
    with_one = 0
    for v in all_words(MAXLEN):
        starts = [i for i in range(len(v)) if is_dropping(rotate(v, i))]
        assert len(starts) <= 1, (v, starts)
        if starts:
            assert dropped(v)
            with_one += 1
    assert with_one > 1000


def test_control_flat_side_has_several_good_rotations():
    """Control: drop the requirement that the word has dropped at its end and uniqueness fails.
    On the flat cell (7, 5) a word can have several rotations none of whose nonempty prefixes
    has dropped, so the uniqueness test above is not vacuous."""
    best = 0
    for v in words(7):
        if ones(v) == 5:
            best = max(best, sum(no_prefix_dropped(rotate(v, i)) for i in range(7)))
    assert best >= 2


def test_sharp_cyclic_word_is_a_chain_in_one_way():
    """Collatz.sharp_cyclic_word_chain: WordDropped v → ∃ ws, DroppingChain ws ∧
    ws.flatten ~r v ∧ ∀ ws', DroppingChain ws' → ws'.flatten ~r v → ws' ~r ws.
    Collatz.chain_rotation_unique: two chains spelling rotations of one cyclic word are
    rotations of each other.  Checked on every word of length <= 13, with every chain of every
    rotation enumerated; the cut positions on the circle are compared as well."""
    several = 0
    for v in all_words(13):
        found = [(i, ws) for i in range(len(v)) for ws in chains(rotate(v, i))]
        if not dropped(v):
            # DroppingWords.wordDropped_flatten: a nonempty chain has dropped
            assert [ws for _, ws in found if ws] == []
            continue
        assert found, v
        _, ws0 = found[0]
        cuts0 = None
        for i, ws in found:
            assert is_rotated(ws, ws0), (v, ws, ws0)
            cuts, pos = set(), i
            for w in ws:
                cuts.add(pos % len(v))
                pos += len(w)
            if cuts0 is None:
                cuts0 = cuts
            assert cuts == cuts0, (v, i)
        # a chain starts at each cut and nowhere else
        assert {i for i, _ in found} == cuts0
        several += len(ws0) >= 2
    assert several > 1000


def test_dropping_rotation_iff_one_link():
    """Collatz.exists_dropping_rotation_iff: for a chain ws of dropping words,
    (∃ i, IsDroppingWord (ws.flatten.rotate i)) ↔ ws.length = 1."""
    both = [0, 0]
    for v in all_words(12):
        for ws in chains(v):
            has = any(is_dropping(rotate(v, i)) for i in range(max(len(v), 1)))
            assert has == (len(ws) == 1), (v, ws)
            both[has] += 1
    # the one-link chains are the dropping words themselves: 1 + 1 + 1 + 2 + 3 + 7 + 12 + 30
    assert both[True] == sum(TABLE[:8]) and both[False] > 1000


def test_seven_note_tunings():
    """The note's example (M2): of the 66 necklaces of the cell (12, 7), 30 have a dropping
    rotation and 36 are chains of two or more dropping words, with pieces of classes
    7 | 1+6 | 2+5 | 3+4 | 1+1+5 | 1+3+3 in numbers 30, 12, 7, 6, 7, 4.  Not a Lean theorem:
    it is here because it uses the chain of sharp_cyclic_word_chain."""
    seen, tally = set(), Counter()
    for v in words(12):
        if ones(v) != 7:
            continue
        necklace = min(rotate(v, i) for i in range(12))
        if necklace in seen:
            continue
        seen.add(necklace)
        ws = next(c for i in range(12) for c in chains(rotate(v, i)))
        tally[tuple(sorted(ones(w) for w in ws))] += 1
    assert len(seen) == 66
    assert tally == {(7,): 30, (1, 6): 12, (2, 5): 7, (3, 4): 6, (1, 1, 5): 7, (1, 3, 3): 4}


# --- the forced length ---------------------------------------------------------------

def test_length_is_forced():
    """Collatz.IsDroppingWord.length_eq: IsDroppingWord v → v.length = dropLen (ones v).
    Collatz.IsDroppingWord.length_eq_kOf: … → 0 < ones v → v.length = kOf (ones v).
    Collatz.dropLen_le_iff: dropLen s ≤ k ↔ 3 ^ s < 2 ^ k.  Collatz.dropLen_eq_kOf (s ≥ 1)."""
    n = 0
    for v in all_words(MAXLEN):
        if is_dropping(v):
            n += 1
            assert len(v) == drop_len(ones(v))
            if ones(v) > 0:
                assert len(v) == k_of(ones(v))
    assert n > 100
    for s in range(60):
        for k in range(110):
            assert (drop_len(s) <= k) == (3 ** s < 2 ** k)
        assert s == 0 or drop_len(s) == k_of(s)
    assert drop_len(0) == 1 and k_of(0) == 0
    assert [drop_len(s) for s in range(14)] == LENGTHS  # Collatz.dropLen_table


def test_dropLen_strictly_increasing():
    """Collatz.dropLen_lt_dropLen: i < s → dropLen i < dropLen s."""
    for s in range(200):
        assert drop_len(s) < drop_len(s + 1)


# --- the link to integers -----------------------------------------------------------

def T(n):
    """Terras map on Z (PoSW.T)."""
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def itin(k, n):
    """Parities of n, T n, ..., T^(k-1) n; True = odd (PoSW.itin)."""
    out = []
    for _ in range(k):
        out.append(n % 2 == 1)
        n = T(n)
    return tuple(out)


def test_itinerary_is_dropping_iff_coefficient_stopping_time():
    """Collatz.isDroppingWord_itin_iff: IsDroppingWord (itin k n) ↔
    3 ^ odds k n < 2 ^ k ∧ ∀ j, 0 < j → j < k → ¬ 3 ^ odds j n < 2 ^ j."""
    hits = 0
    for n in range(-300, 301):
        for k in range(0, 16):
            rhs = (3 ** ones(itin(k, n)) < 2 ** k and
                   all(not 3 ** ones(itin(j, n)) < 2 ** j for j in range(1, k)))
            assert is_dropping(itin(k, n)) == rhs
            hits += rhs
    assert hits > 300


def test_stopping_time_of_dropping_word():
    """Collatz.stopping_time_of_droppingWord: 3 ^ k ≤ n → IsDroppingWord (itin k n) →
    T^[k] n < n ∧ ∀ j, 0 < j → j < k → n ≤ T^[j] n."""
    hits = 0
    for k in range(1, 9):
        for n in range(3 ** k, 3 ** k + 4000):
            if is_dropping(itin(k, n)):
                orbit = [n]
                for _ in range(k):
                    orbit.append(T(orbit[-1]))
                assert orbit[k] < n
                assert all(n <= orbit[j] for j in range(1, k))
                hits += 1
    assert hits > 3000


# --- counts ------------------------------------------------------------------------

def test_counts_table():
    """Collatz.droppingCount_table: (List.range 14).map droppingCount =
    [1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045].
    Collatz.droppingCount_eq_ncard: droppingCount s is the number of dropping words with
    exactly s odd steps.  Classes 0 to 10 are counted by filtering all words of the forced
    length, classes 11 to 13 by growing undropped prefixes."""
    assert [len(dropping_words_by_filter(s)) for s in range(FULL_S + 1)] == TABLE[:FULL_S + 1]
    assert [count(s) for s in range(14)] == TABLE


def test_offset_against_oeis():
    """The counts are OEIS A100982 from s = 1 on (A100982 has offset 1).  The value at s = 0
    is the single halving and is not a term of A100982.  In particular the counts for
    s = 0, 1, 2, … do not begin 1, 1, 2, 3, 7: they begin 1, 1, 1, 2, 3, 7."""
    assert [count(s) for s in range(1, 14)] == A100982
    assert dropping_words_by_growth(0) == ((False,),)
    assert [count(s) for s in range(10)] != A100982[:10]


def scan(p, q, v):
    """Collatz.DroppingWords.scan, transcribed."""
    if not v:
        return False
    b, rest = v[0], v[1:]
    p2 = 3 * p if b else p
    if p2 < 2 * q:
        return not rest
    return scan(p2, 2 * q, rest)


def count_from(n, m, p, q):
    """Collatz.DroppingWords.countFrom, transcribed."""
    if n == 0:
        return 0
    n -= 1
    if p < 2 * q:
        a = 1 if (n == 0 and m == 0) else 0
    else:
        a = count_from(n, m, p, 2 * q)
    if m == 0:
        b = 0
    elif 3 * p < 2 * q:
        b = 1 if (n == 0 and m - 1 == 0) else 0
    else:
        b = count_from(n, m - 1, 3 * p, 2 * q)
    return a + b


def test_scan_decides_dropping_words():
    """Collatz.DroppingWords.scan_one_iff: scan 1 1 v = true ↔ IsDroppingWord v."""
    for v in all_words(MAXLEN):
        assert scan(1, 1, v) == is_dropping(v)


def test_count_from():
    """Collatz.DroppingWords.countP_scan: the number of words v with n steps and m odd steps
    such that scan p q v is countFrom n m p q.
    Collatz.droppingCount_eq_countFrom: droppingCount s = countFrom (dropLen s) s 1 1."""
    for p, q in [(1, 1), (3, 2), (9, 8), (27, 16), (5, 3)]:
        for n in range(0, 11):
            for m in range(0, n + 2):
                direct = sum(1 for v in words(n) if ones(v) == m and scan(p, q, v))
                assert count_from(n, m, p, q) == direct
    assert [count_from(drop_len(s), s, 1, 1) for s in range(14)] == TABLE


def test_cell_sizes():
    """Collatz.DroppingWords.card_cell: the cell (n, m) has C(n, m) words."""
    for n in range(MAXLEN + 1):
        sizes = Counter(ones(v) for v in words(n))
        for m in range(n + 3):
            assert sizes[m] == comb(n, m)


# --- the first-crossing recursion ------------------------------------------------------

def test_first_crossing_by_enumeration():
    """The bijection behind Collatz.choose_eq_sum_droppingCount, on every sharp cell with
    n <= 14: each word of the cell begins with exactly one dropping word, and the words whose
    first piece has i odd steps number droppingCount i * C(n - dropLen i, m - i)."""
    cells = 0
    for n in range(MAXLEN + 1):
        by_class = {}
        for v in words(n):
            m = ones(v)
            if not 3 ** m < 2 ** n:
                continue
            firsts = [v[:j] for j in range(1, n + 1) if is_dropping(v[:j])]
            assert len(firsts) == 1, v
            by_class.setdefault(m, Counter())[ones(firsts[0])] += 1
        for m, tally in by_class.items():
            cells += 1
            for i in range(m + 1):
                assert tally[i] == count(i) * comb(monus(n, drop_len(i)), m - i), (n, m, i)
    assert cells > 60


def test_first_crossing_identity():
    """Collatz.choose_eq_sum_droppingCount: 3 ^ m < 2 ^ n →
    n.choose m = ∑ i ∈ range (m + 1), droppingCount i * (n - dropLen i).choose (m - i)
    (natural-number subtraction)."""
    cells = 0
    for n in range(0, 40):
        for m in range(0, 14):
            if 3 ** m < 2 ** n:
                cells += 1
                rhs = sum(count(i) * comb(monus(n, drop_len(i)), m - i) for i in range(m + 1))
                assert comb(n, m) == rhs, (n, m)
    assert cells > 300


def test_control_first_crossing_fails_on_flat_cells():
    """Control: the hypothesis 3 ^ m < 2 ^ n matters.  On a flat cell some words never drop
    (m odd steps first, then the halvings), and the identity fails on most of them, for
    instance on (3, 3); so the test above can fail.  Where it holds on a flat cell it does so
    only through truncated subtraction, e.g. on (dropLen m - 1, m)."""
    flat = failures = 0
    for n in range(1, 22):
        for m in range(0, 14):
            if m <= n and not 3 ** m < 2 ** n:
                flat += 1
                rhs = sum(count(i) * comb(monus(n, drop_len(i)), m - i) for i in range(m + 1))
                failures += comb(n, m) != rhs
                if n == 3 and m == 3:
                    assert (comb(n, m), rhs) == (1, 2)
    assert flat == 60 and failures >= 30


def test_recursion_uniform():
    """Collatz.droppingCount_recursion: (dropLen s).choose s = droppingCount s +
    ∑ i ∈ range s, droppingCount i * (dropLen s - dropLen i).choose (s - i)."""
    for s in range(14):
        k = drop_len(s)
        rhs = count(s) + sum(count(i) * comb(monus(k, drop_len(i)), s - i) for i in range(s))
        assert comb(k, s) == rhs, s


def test_recursion_of_the_note():
    """Collatz.droppingCount_first_crossing: 0 < s → droppingCount s +
    ∑ i ∈ Ico 1 s, droppingCount i * (dropLen s - 1 - dropLen i).choose (s - i)
      = (dropLen s - 2).choose (s - 1).
    This is the elementary recursion of `Cycles as Temperaments.md`, item 7."""
    for s in range(1, 14):
        k = drop_len(s)
        lhs = count(s) + sum(count(i) * comb(monus(monus(k, 1), drop_len(i)), s - i)
                             for i in range(1, s))
        assert lhs == comb(monus(k, 2), s - 1), s
    # the hypothesis 0 < s is needed: at s = 0 the left side is 1 and the right side is C(0, 0)
    # only because of truncated subtraction; the statement is not claimed there.


def test_dropping_words_begin_odd_and_end_even():
    """The reason for C(k - 2, s - 1) in the note's recursion: a dropping word with an odd step
    begins with an odd step and ends with a halving.  (Used in the docstring of
    Collatz.droppingCount_first_crossing; the Lean proof does not need it.)"""
    for s in range(1, FULL_S + 1):
        for v in dropping_words_by_filter(s):
            assert v[0] is True and v[-1] is False


# --- not Lean theorems: numerical evidence only -------------------------------------------

def counts_by_dp(limit):
    """The counts for s < limit by a polynomial-time lattice-path recursion."""
    out = []
    for s in range(limit):
        k = drop_len(s)
        alive, total = {0: 1}, 0
        for j in range(1, k + 1):
            nxt = {}
            for o, c in alive.items():
                for b in (0, 1):
                    o2 = o + b
                    if o2 > s:
                        continue
                    if 3 ** o2 < 2 ** j:
                        if j == k and o2 == s:
                            total += c
                    else:
                        nxt[o2] = nxt.get(o2, 0) + c
            alive = nxt
        out.append(total)
    return out


def f_lt(j, s):
    """f(j) < f(s) for f(j) = dropLen j - j log2 3, exactly: 2^k(j) / 3^j < 2^k(s) / 3^s."""
    return 2 ** drop_len(j) * 3 ** s < 2 ** drop_len(s) * 3 ** j


def test_circular_recursion_numerically():
    """NOT proved in Lean.  The note's circular recursion (M2, item 7), with k = dropLen s:
        k d(s) = C(k, s) - Σ k(j) d(j) V(s - j),   V(s) = d(s) + Σ d(j) V(s - j),   V(0) = 1,
    both sums over 0 < j < s with f(j) < f(s), where f(j) = dropLen j - j log2 3.
    Checked for s <= 54 in exact integer arithmetic.  Evidence, not a proof."""
    limit = 55
    d = counts_by_dp(limit)
    assert d[:14] == TABLE
    V = [1]
    for s in range(1, limit):
        V.append(d[s] + sum(d[j] * V[s - j] for j in range(1, s) if f_lt(j, s)))
    for s in range(1, limit):
        k = drop_len(s)
        rhs = comb(k, s) - sum(drop_len(j) * d[j] * V[s - j] for j in range(1, s) if f_lt(j, s))
        assert k * d[s] == rhs, s


def test_record_classes_numerically():
    """NOT proved in Lean.  The note (M2, item 5; Known, Winkler): when f(s) is smaller than
    every earlier f(j), every word of the cell (dropLen s, s) is a rotation of a dropping word,
    so d(s) = C(k, s) / k.  Below 55 that happens at s = 1, 3, 5, 17, 29, 41 and nowhere else."""
    d = counts_by_dp(55)
    records = [s for s in range(1, 55) if all(f_lt(s, j) for j in range(1, s))]
    assert records == [1, 3, 5, 17, 29, 41]
    for s in range(1, 55):
        k = drop_len(s)
        assert (k * d[s] == comb(k, s)) == (s in records), s
