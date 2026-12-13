"""Tests for research/openai-math-results/scripts/tensor_orbits.py and for the statements of
lean/CollatzHopf/Collatz/OpenAIExponent.lean.

The claims of `research/openai-math-results/Tensor Geometry.md` are rebuilt here from scratch
(the three maps, the 2x2 blocks, the mirror, the cycles, the smallest denominator in an
interval, the digit-level tensor) and the script's functions and its results file are then
checked against them.  Helpers whose names start with an underscore use nothing from the script;
every call into the script is written `to.<name>`.
"""

import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "research" / "openai-math-results" / "scripts"))

import tensor_orbits as to  # noqa: E402

RESULTS = ROOT / "research" / "openai-math-results" / "results" / "tensor_orbits.json"
MAPS = {"3x+1": (3, 1), "3x-1": (3, -1), "5x+1": (5, 1)}


# ---- independent helpers: nothing from the script is used inside them ----

def _step(n, a, b):
    return n // 2 if n % 2 == 0 else (a * n + b) // 2


def _word(n, k, a, b):
    out = []
    for _ in range(k):
        out.append(n % 2)
        n = _step(n, a, b)
    return tuple(out)


def _apply(word, n, a, b):
    """Follow the itinerary as affine maps on the rationals, whatever the parity of n."""
    x = Fraction(n)
    for bit in word:
        x = x / 2 if bit == 0 else (a * x + b) / 2
    return x


def _affine(word, a, b):
    """(slope, intercept) of the composite map x -> slope * x + intercept."""
    slope, intercept = Fraction(1), Fraction(0)
    for bit in word:
        if bit == 0:
            slope, intercept = slope / 2, intercept / 2
        else:
            slope, intercept = a * slope / 2, (a * intercept + b) / 2
    return slope, intercept


@pytest.mark.parametrize("name", MAPS)
def test_itineraries_and_residues_match_one_to_one(name):
    a, b = MAPS[name]
    for k in range(1, 11):
        words = [_word(r, k, a, b) for r in range(2 ** k)]
        assert len(set(words)) == 2 ** k
        # the itinerary depends only on the residue, for negative numbers too
        for r in range(0, 2 ** k, 7):
            assert _word(r + 2 ** k, k, a, b) == words[r]
            assert _word(r - 3 * 2 ** k, k, a, b) == words[r]


@pytest.mark.parametrize("name", MAPS)
def test_the_itinerary_table_is_the_same_table_after_renaming_residues(name):
    """Sending each residue to its itinerary turns the table into the identity."""
    a, b = MAPS[name]
    k = 8
    renamed = sorted(_word(r, k, a, b) for r in range(2 ** k))
    assert renamed == sorted(itertools.product((0, 1), repeat=k))
    assert to.itinerary_cut_ranks(k, a, b) == [2 ** (k - j) for j in range(k + 1)]


@pytest.mark.parametrize("name", MAPS)
def test_chain_of_blocks_is_the_map(name):
    a, b = MAPS[name]
    for k in range(1, 9):
        for n in range(-60, 61):
            word = _word(n, k, a, b)
            x = n
            for _ in range(k):
                x = _step(x, a, b)
            slope, intercept = _affine(word, a, b)
            assert slope * n + intercept == x
            assert slope == Fraction(a ** sum(word), 2 ** k)
            assert (intercept * 2 ** k).denominator == 1
            m = to.chain(word, a, b)
            assert (m[0][0], m[0][1]) == (slope, intercept)
            assert m[1] == (Fraction(0), Fraction(1))


def test_mirror_is_a_change_of_sign_of_one_coordinate():
    """M_v(3x - 1) = D M_v(3x + 1) D: slope equal, intercept negated, for every itinerary."""
    for k in range(1, 11):
        for word in itertools.product((0, 1), repeat=k):
            plus = _affine(word, 3, 1)
            minus = _affine(word, 3, -1)
            assert minus == (plus[0], -plus[1])
    # the two letters, as matrices, with D = diag(-1, 1)
    for bit in (0, 1):
        assert to.letter(bit, 3, -1) == to.mul(to.FLIP, to.mul(to.letter(bit, 3, 1), to.FLIP))
    assert to.mul(to.FLIP, to.FLIP) == to.IDENTITY
    ok, count = to.mirror_gauge_holds(10)
    assert ok and count == 2 ** 11 - 2


def test_mirror_does_not_hold_for_the_cousin():
    """A guard: the identity is special to b -> -b, it is not a property of every pair of maps."""
    assert to.letter(1, 5, 1) != to.mul(to.FLIP, to.mul(to.letter(1, 3, 1), to.FLIP))


def test_the_same_itineraries_close_up_with_opposite_sign():
    """Brute force, itinerary by itinerary, up to length 12 (the note says 12 for this check;
    lengths 13 to 16 are covered by the script's search and the proved identity)."""
    fixed = {"3x+1": {}, "3x-1": {}}
    for k in range(1, 13):
        for word in itertools.product((0, 1), repeat=k):
            for name in fixed:
                a, b = MAPS[name]
                slope, intercept = _affine(word, a, b)
                if slope == 1:
                    continue
                x = intercept / (1 - slope)
                if x.denominator == 1 and _word(int(x), k, a, b) == word:
                    fixed[name][word] = int(x)
    assert set(fixed["3x+1"]) == set(fixed["3x-1"])
    for word, x in fixed["3x+1"].items():
        assert fixed["3x-1"][word] == -x
    assert set(fixed["3x+1"].values()) == {0, 1, 2, -1, -5, -7, -10, -17, -25, -37, -55, -82,
                                          -41, -61, -91, -136, -68, -34}
    assert fixed["3x+1"][(1, 1, 0)] == -5 and fixed["3x-1"][(1, 1, 0)] == 5


def test_script_cycle_search():
    plus = to.integer_cycles(12, 3, 1)
    minus = to.integer_cycles(12, 3, -1)
    cousin = to.integer_cycles(12, 5, 1)
    shape = lambda found: {key: (v["steps"], v["odd_steps"]) for key, v in found.items()}  # noqa: E731
    assert shape(plus) == {0: (1, 0), 1: (2, 1), -1: (1, 1), -5: (3, 2), -17: (11, 7)}
    assert shape(minus) == {0: (1, 0), -1: (2, 1), 1: (1, 1), 5: (3, 2), 17: (11, 7)}
    assert shape(cousin) == {0: (1, 0), -1: (2, 1), 1: (5, 2), 13: (7, 3), 17: (7, 3)}
    for key, value in plus.items():
        assert minus[-key]["cycle"] == [-x for x in value["cycle"]]
    for found, (a, b) in ((plus, (3, 1)), (minus, (3, -1)), (cousin, (5, 1))):
        for value in found.values():
            cyc = value["cycle"]
            assert all(_step(cyc[i], a, b) == cyc[(i + 1) % len(cyc)] for i in range(len(cyc)))


# ---- the exponent of log 2 / log 3 ----

def _min_odd_steps_brute(m_exponent, limit):
    """Smallest s with an integer k such that 0 < k ln 2 - s ln 3 <= s / (3 * 2^j)."""
    ln2, ln3 = mp.log(2), mp.log(3)
    for s in range(1, limit):
        k = int(mp.ceil(s * ln3 / ln2))
        gap = k * ln2 - s * ln3
        if 0 < gap <= mp.mpf(s) / (3 * mp.mpf(2) ** m_exponent):
            return s, k
    raise AssertionError("limit too small")


def test_smallest_denominator_against_brute_force():
    mp.mp.dps = 60
    for j in (4, 8, 10, 12, 16, 20):
        row = to.min_odd_steps(j)
        assert (row["min_odd_steps"], row["steps_at_min"]) == _min_odd_steps_brute(j, 5000)


def test_smallest_denominator_matches_the_lean_library_and_the_literature():
    """306 and 485, 2966 and 4701 are proved in Collatz/SmallCycles.lean and Collatz/Verify.lean;
    114,208,327,604 steps is the figure usually quoted for a verification below 2^68."""
    mp.mp.dps = 120
    assert (to.min_odd_steps(16)["min_odd_steps"], to.min_odd_steps(16)["steps_at_min"]) == (306, 485)
    assert (to.min_odd_steps(20)["min_odd_steps"], to.min_odd_steps(20)["steps_at_min"]) == (2966, 4701)
    row = to.min_odd_steps(68)
    assert (row["min_odd_steps"], row["steps_at_min"]) == (72057431991, 114208327604)
    assert to.min_odd_steps(71)["steps_at_min"] == 114208327604


def test_convergents_and_measured_exponent():
    mp.mp.dps = 120
    theta = mp.log(3) / mp.log(2)
    cf = to.continued_fraction(theta, 12)
    assert cf[:10] == [1, 1, 1, 2, 2, 3, 1, 5, 2, 23]
    assert to.convergents(cf)[:8] == [(1, 1), (2, 1), (3, 2), (8, 5), (19, 12), (65, 41),
                                      (84, 53), (485, 306)]
    table = to.exponent_table(40)
    assert [(row["steps"], row["odd_steps"]) for row in table[:4]] == [(2, 1), (8, 5), (65, 41),
                                                                         (485, 306)]
    for row in table:
        k, s = row["steps"], row["odd_steps"]
        assert math.gcd(k, s) == 1
        assert row["linear_form"] > 0
        # a convergent is within 1/k^2, so the measured exponent is above 2
        assert 2 < row["exponent"] < 3
    big = [row for row in table if row["steps"] >= 100]
    assert len(big) == 16
    assert 2.0 < min(row["exponent"] for row in big) < 2.01
    assert 2.31 < max(row["exponent"] for row in big) < 2.33


def test_lean_cycle_min_le_of_exponent_on_the_one_positive_cycle():
    """`cycle_min_le_of_exponent` at the cycle 1 -> 2 -> 1 (k = 2, s = 1, m = 1).

    The hypothesis `LogRatioExponent w N` with N <= 2 forces, at k = 2,
    2^(-w) <= min over s of |log 2 / log 3 - s/2|, that is w >= 2.93; the conclusion
    3 m <= s k^(w - 1) reads 3 <= 2^(w - 1), that is w >= 2.585.  So wherever the hypothesis can
    hold the conclusion does.
    """
    xi = math.log(2) / math.log(3)
    nearest = min(abs(xi - s / 2) for s in range(0, 5))
    w_needed_by_hypothesis = -math.log(nearest) / math.log(2)
    w_needed_by_conclusion = 1 + math.log(3) / math.log(2)
    assert w_needed_by_hypothesis == pytest.approx(2.9331, abs=1e-3)
    assert w_needed_by_conclusion < w_needed_by_hypothesis


def test_lean_log_gap_ge_of_exponent_identity():
    """k log 2 - s log 3 = (k log 3)(log 2 / log 3 - s/k), the identity behind the theorem."""
    for k, s in ((2, 1), (8, 5), (19, 12), (485, 306), (1000, 1)):
        lhs = k * math.log(2) - s * math.log(3)
        rhs = k * math.log(3) * (math.log(2) / math.log(3) - s / k)
        assert lhs == pytest.approx(rhs, abs=1e-9)
    assert math.log(3) >= 1


def test_negative_cycles_obey_the_same_bound_with_absolute_values():
    """The mirror: |k log 2 - s log 3| against the smallest absolute value on the cycle."""
    for cycle in ([-5, -7, -10], [-17, -25, -37, -55, -82, -41, -61, -91, -136, -68, -34]):
        k = len(cycle)
        s = sum(x % 2 for x in cycle)
        gap = abs(k * math.log(2) - s * math.log(3))
        total = sum(-math.log(1 - 1 / (3 * abs(x))) for x in cycle if x % 2)
        assert gap == pytest.approx(total, abs=1e-12)
        # the cycle is far below the square of its length, as for every known cycle
        m = min(abs(x) for x in cycle)
        assert m < k * k
        # the inequality quoted in the note and in the Lean header for negative cycles
        assert gap <= s / (3 * m - 1)
    # at the fixed point -1 the positive-cycle form s / (3 m) fails and s / (3 m - 1) holds
    gap = abs(math.log(2) - math.log(3))
    assert 1 / 3 < gap <= 1 / 2
    # the cousin: its cycles through 13 and 17 have length 7 and sit below 49
    for start in (13, 17):
        cyc, x = [], start
        while True:
            cyc.append(x)
            x = _step(x, 5, 1)
            if x == start:
                break
        assert len(cyc) == 7 and min(cyc) < 49


# ---- one slot per binary digit ----

def _bit_tensor(k, a, b):
    t = np.zeros((2,) * (2 * k), dtype=np.int8)
    for r in range(2 ** k):
        t[tuple((r >> i) & 1 for i in range(k)) + _word(r, k, a, b)] = 1
    return t


def _rank(t, left):
    right = tuple(i for i in range(t.ndim) if i not in left)
    rows = int(np.prod([t.shape[i] for i in left]))
    m = np.transpose(t, left + right).reshape(rows, t.size // rows)
    return int(np.linalg.matrix_rank(m.astype(float)))


def _all_ranks(t):
    out = {}
    for mask in range(1, 2 ** t.ndim - 1):
        if mask & 1:
            left = tuple(i for i in range(t.ndim) if mask >> i & 1)
            out[left] = _rank(t, left)
    return out


def test_digit_level_tensor_separates_the_three_maps():
    """With one slot per binary digit, ranks across cuts differ between the maps."""
    expected = {2: (7, 1, 1, 0), 3: (31, 7, 3, 5), 4: (127, 39, 38, 40),
                5: (511, 202, 166, 205)}
    for k, (cuts, mirror, cousin, mirror_cousin) in expected.items():
        ranks = {name: _all_ranks(_bit_tensor(k, *ab)) for name, ab in MAPS.items()}
        keys = list(ranks["3x+1"])
        assert len(keys) == cuts == 2 ** (2 * k - 1) - 1
        assert sum(ranks["3x+1"][c] != ranks["3x-1"][c] for c in keys) == mirror
        assert sum(ranks["3x+1"][c] != ranks["5x+1"][c] for c in keys) == cousin
        assert sum(ranks["3x-1"][c] != ranks["5x+1"][c] for c in keys) == mirror_cousin
        # the script's enumeration agrees cut by cut
        for name, (a, b) in MAPS.items():
            assert to.all_cut_ranks(to.bit_slot_tensor(k, a, b)) == ranks[name]
    # the smallest example: r0, v1 | r1, v2 at k = 2 (axes 0 and 2)
    assert [_rank(_bit_tensor(2, a, b), (0, 2)) for a, b in MAPS.values()] == [1, 2, 2]
    # by hand: for 3x + 1 the itinerary of r is its own two digits; for 3x - 1 the second
    # parity is the sum of the two digits modulo 2
    assert all(_word(r, 2, 3, 1) == (r & 1, r >> 1) for r in range(4))
    assert all(_word(r, 2, 3, -1) == (r & 1, (r ^ (r >> 1)) & 1) for r in range(4))
    # and at k = 3: r0, r1, v1 | r2, v2, v3 (axes 0, 1 and 3)
    assert _rank(_bit_tensor(3, 3, 1), (0, 1, 3)) == 3
    assert _rank(_bit_tensor(3, 3, -1), (0, 1, 3)) == 2


def test_digit_level_mirror_difference_is_one_carry_bit():
    """Each of the two ranks is at most b + 1 times the other, b being the number of places
    where the cut separates neighbouring digits (negation = digit flip + a carry).  On a cut
    with the digits r_0..r_{i-1} on one side and the other digits on the other, b = 1."""
    worst = {}
    for k in (2, 3, 4):
        plus = _all_ranks(_bit_tensor(k, 3, 1))
        minus = _all_ranks(_bit_tensor(k, 3, -1))
        low = [c for c in plus if [i for i in c if i < k] == list(range(sum(i < k for i in c)))]
        assert len(low) == k * 2 ** k - 1
        for c in low:
            assert plus[c] <= 2 * minus[c] and minus[c] <= 2 * plus[c]
        for c in plus:
            b = sum((i in c) != (i + 1 in c) for i in range(k - 1))
            assert plus[c] <= (b + 1) * minus[c] and minus[c] <= (b + 1) * plus[c]
            if b == 0:
                assert plus[c] == minus[c]
        worst[k] = max(max(plus[c] / minus[c], minus[c] / plus[c]) for c in low)
        # the tensor of 3x - 1 is the tensor of 3x + 1 with r replaced by -r
        assert all(_word(r, k, 3, -1) == _word(-r % 2 ** k, k, 3, 1) for r in range(2 ** k))
    assert worst[2] == 2.0 and worst[3] == 1.5 and worst[4] == pytest.approx(4 / 3)
    data = json.loads(RESULTS.read_text(encoding="utf-8"))["T6_bit_slot_cuts"]
    assert [data[k]["low_digit_cuts"] for k in "2345"] == [7, 23, 63, 159]
    assert all(data[k]["mirror_max_ratio_low_digit_cuts"] <= 2 for k in "2345")
    assert data["5"]["mirror_max_ratio_low_digit_cuts"] == pytest.approx(10 / 7)
    assert all(data[k]["mirror_ratio_at_most_separations_plus_one"] for k in "2345")
    assert all(data[k]["mirror_max_ratio_by_separations"]["0"] == 1.0 for k in "2345")
    assert all(data[k]["mirror_max_ratio_all_cuts"] == 2.0 for k in "2345")
    assert data["4"]["mirror_difference_range"] == [-1, 4]
    assert data["5"]["mirror_difference_range"] == [-2, 8]


def test_one_slot_for_the_residue_hides_the_difference():
    """The same table with the residue in one slot: every cut rank agrees for the three maps."""
    for k in (3, 4):
        ranks = []
        for a, b in MAPS.values():
            t = _bit_tensor(k, a, b).reshape((2 ** k,) + (2,) * k)
            ranks.append(_all_ranks(t))
        assert ranks[0] == ranks[1] == ranks[2]


def test_causal_cut_formula_against_brute_force():
    """`causal_cut_rank(j, q)` is the rank of the digit-level tensor of k = j + q steps across
    {r_0..r_{j-1}, v_1..v_j} | the rest."""
    for j in range(1, 5):
        for q in range(1, 4):
            k = j + q
            left = tuple(range(j)) + tuple(range(k, k + j))
            for a, b in MAPS.values():
                pairs, rank = to.causal_cut_rank(j, q, a, b)
                assert rank == _rank(_bit_tensor(k, a, b), left)
                assert rank <= pairs <= 2 ** j


def _pairs(j, q, a, b, skip_zero=False):
    out = set()
    for r in range(1 if skip_zero else 0, 2 ** j):
        x, s = r, 0
        for _ in range(j):
            s += x % 2
            x = _step(x, a, b)
        out.add((pow(a, s, 2 ** q), x % 2 ** q))
    return out


def _span(pairs, q):
    """Dimension of the span of the permutation matrices x -> c + m x, as flat 0/1 vectors."""
    size = 2 ** q
    rows = np.zeros((len(pairs), size * size))
    for i, (m, c) in enumerate(sorted(pairs)):
        for x in range(size):
            rows[i, x * size + (c + m * x) % size] = 1
    return int(np.linalg.matrix_rank(rows))


def test_causal_cut_mirror_pair_differs_by_at_most_one():
    """The proof in the note, step by step, with code that shares nothing with the script."""
    for j in range(1, 10):
        for q in range(1, 6):
            mod = 2 ** q
            core = _pairs(j, q, 3, 1, skip_zero=True)
            # 1. the pairs of 3x - 1 over r != 0 are the reflected pairs of 3x + 1
            assert _pairs(j, q, 3, -1, skip_zero=True) == {(m, (m - c) % mod) for m, c in core}
            # 2. so the two ranks are the span of the same set plus one matrix each
            plus = _span(_pairs(j, q, 3, 1), q)
            minus = _span(_pairs(j, q, 3, -1), q)
            base = _span(core, q)
            assert plus == _span(core | {(1, 0)}, q)
            assert minus == _span(core | {(1, 1 % mod)}, q)
            assert base <= plus <= base + 1 and base <= minus <= base + 1
            # 3. and the script's formula gives the same numbers
            assert to.causal_cut_rank(j, q, 3, 1)[1] == plus
            assert to.causal_cut_rank(j, q, 3, -1)[1] == minus
    # the all-odd itinerary: residue -1 for 3x + 1 gives (3^j, 3^j - 1), residue 1 for 3x - 1
    # gives (3^j, 1)
    for j in range(1, 9):
        x = 2 ** j - 1
        for _ in range(j):
            assert x % 2 == 1
            x = _step(x, 3, 1)
        assert x == 3 ** j - 1
    assert all(_step(1, 3, -1) == 1 for _ in range(3))


def test_causal_cut_results():
    data = json.loads(RESULTS.read_text(encoding="utf-8"))
    rows, summary = data["T7_causal_cut"], data["T7_summary"]
    assert len(rows) == summary["sizes"] == 132 and summary["largest_j"] == 22
    assert summary["mirror_identities_hold_at_every_size"] is True
    assert summary["mirror_difference_values"] == [0, 1]
    differ = {q: [row["j"] for row in rows if row["q"] == q and row["mirror_differs"]]
              for q in range(1, 7)}
    assert differ == {1: [1], 2: [2, 3], 3: [2, 3], 4: [4, 5, 6], 5: [8, 9], 6: [16, 17]}
    assert sum(len(v) for v in differ.values()) == 12
    # the first size where they differ is the first j with 3^j = 1 modulo 2^q
    for q, js in differ.items():
        first = next(j for j in range(1, 100) if pow(3, j, 2 ** q) == 1 % 2 ** q)
        assert js[0] == first == summary["order_of_3"][str(q)]
    assert summary["cousin_differs_from_3x+1"] == 100
    # once every pair occurs the mirror pair has the same rank; the cousin has another
    full = summary["all_pairs_present"]
    assert [full["3x+1"][str(q)]["ranks"] for q in range(1, 7)] == [
        [2], [6], [14], [46], [174], [686]]
    assert full["3x-1"] == {**full["3x+1"], "1": {"pairs": 2, "from_j": 1, "ranks": [2]}}
    assert [full["5x+1"][str(q)]["ranks"] for q in range(1, 7)] == [
        [2], [4], [12], [44], [172], [684]]
    # a spot check that the file is what the script computes
    for row in rows[::17]:
        if row["j"] > 16:
            continue
        for name, (a, b) in MAPS.items():
            pairs, rank = to.causal_cut_rank(row["j"], row["q"], a, b)
            assert row[name] == {"pairs": pairs, "rank": rank}


# ---- positivity ----

def test_positive_fixed_point_needs_the_power_of_two_on_top():
    """Perron-Frobenius for the chain, and `pos_cycle_sharp`: with no negative entries a positive
    fixed point exists exactly when a^s < 2^k; for 3x - 1 exactly when 3^s > 2^k."""
    counts = {name: 0 for name in MAPS}
    for k in range(1, 13):
        for word in itertools.product((0, 1), repeat=k):
            s = sum(word)
            if s == 0:
                continue
            for name, (a, b) in MAPS.items():
                slope, intercept = _affine(word, a, b)
                x = intercept / (1 - slope)
                counts[name] += 1
                if b > 0:
                    assert intercept > 0
                    assert (x > 0) == (a ** s < 2 ** k)
                else:
                    assert intercept < 0
                    assert (x > 0) == (a ** s > 2 ** k)
    assert set(counts.values()) == {sum(2 ** k - 1 for k in range(1, 13))} == {8178}
    for name, (a, b) in MAPS.items():
        rule = to.positive_fixed_point_rule(10, a, b)
        assert rule["positive_iff_sharp"] is (b > 0)
        assert rule["positive_iff_flat"] is (b < 0)
    # the cycles of 3x - 1 through 5 and 17 sit where 3^s is on top
    assert 3 ** 2 > 2 ** 3 and 3 ** 7 > 2 ** 11


def test_results_file_matches_the_script():
    data = json.loads(RESULTS.read_text(encoding="utf-8"))
    for name in MAPS:
        assert data["T1_itinerary_tensor"][name]["bijection"] is True
        assert data["T1_itinerary_tensor"][name]["depends_only_on_residue"] is True
        assert data["T1_itinerary_tensor"][name]["cut_ranks"] == data["T1_cut_ranks_expected"]
        assert data["T2_chain"][name] == {"chain_reproduces_orbit": True,
                                          "shape_and_dyadic_entries": True}
    assert data["T3_mirror_gauge"] == {"holds": True, "words_checked": 8190, "max_length": 12}
    cycles = data["T4_cycles_from_words"]["cycles"]
    assert data["T4_cycles_from_words"]["max_length"] == 16
    assert sorted(map(int, cycles["3x+1"])) == [-17, -5, -1, 0, 1]
    assert sorted(map(int, cycles["3x-1"])) == [-1, 0, 1, 5, 17]
    assert sorted(map(int, cycles["5x+1"])) == [-1, 0, 1, 13, 17]
    rows = {row["verified_below_2_pow"]: row for row in data["T5_min_odd_steps"]}
    assert rows[16]["min_odd_steps"] == 306 and rows[20]["min_odd_steps"] == 2966
    assert rows[40]["steps_at_min"] == 17087915 and rows[60]["steps_at_min"] == 630138897
    assert rows[71]["steps_at_min"] == 114208327604
    assert [rows[j]["rhin_closed_form_min_steps"] for j in (16, 20, 40, 60, 68, 71)] == [
        3, 3, 8, 20, 30, 34]
    for j in (16, 20, 40, 60, 68, 71):
        assert 0.1 < rows[j]["steps_at_min"] / rows[j]["sqrt_3M"] < 10
        assert rows[j]["ceiling_for_min_element"] >= 2 ** j
    assert data["T5_largest_exponent_for_steps_ge_100"] == pytest.approx(2.3196, abs=1e-3)
    assert data["T5_smallest_exponent_for_steps_ge_100"] == pytest.approx(2.0034, abs=1e-3)
    bits = data["T6_bit_slot_cuts"]
    assert bits["3"]["rank_across_r0_r1_v1"] == {"3x+1": 3, "3x-1": 2, "5x+1": 3}
    assert [(bits[k]["cuts"], bits[k]["cuts_where_3x+1_and_3x-1_differ"],
             bits[k]["cuts_where_3x+1_and_5x+1_differ"],
             bits[k]["cuts_where_3x-1_and_5x+1_differ"]) for k in "2345"] == [
        (7, 1, 1, 0), (31, 7, 3, 5), (127, 39, 38, 40), (511, 202, 166, 205)]
    positive = data["T8_positive_fixed_points"]
    assert positive["3x+1"] == {"words": 8178, "positive_iff_sharp": True,
                                "positive_iff_flat": False}
    assert positive["3x-1"] == {"words": 8178, "positive_iff_sharp": False,
                                "positive_iff_flat": True}
    assert positive["5x+1"]["positive_iff_sharp"] is True
    for name in MAPS:
        assert data["T1_itinerary_tensor"][name]["bijection_for_k_up_to"] == 14
