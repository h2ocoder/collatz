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


# ---- T9: OpenAI's price on the digit-level tensor ----

def _negate_by_digits(r, k):
    """-r mod 2^k without subtraction: keep the digits up to the lowest set one, flip those above."""
    out, passed = 0, False
    for i in range(k):
        d = (r >> i) & 1
        out |= ((1 - d) if passed else d) << i
        passed = passed or d == 1
    return out


def _digit_entries(k, a, b):
    """Support of the digit-level tensor: (r_0, .., r_{k-1}, v_1, .., v_k) for each residue r."""
    return {tuple((r >> i) & 1 for i in range(k)) + _word(r, k, a, b) for r in range(2 ** k)}


def _site_entries(k, a, b):
    """The same support with the parity v_{i+1} grouped with the digit r_i."""
    return {tuple(((r >> i) & 1, _word(r, k, a, b)[i]) for i in range(k)) for r in range(2 ** k)}


def _site_array(entries):
    """A set of tuples of (digit, parity) pairs as a 0/1 array, index digit + 2 * parity."""
    k = len(next(iter(entries)))
    t = np.zeros((4,) * k, dtype=np.int64)
    for entry in entries:
        t[tuple(d + 2 * v for d, v in entry)] = 1
    return t


def _apply_maps(t, mats):
    """Apply one matrix per axis, written with einsum and nothing from the script."""
    letters = "abcdefgh"[:t.ndim]
    for axis, mat in enumerate(mats):
        target = letters[:axis] + "z" + letters[axis + 1:]
        t = np.einsum(f"z{letters[axis]},{letters}->{target}", np.asarray(mat), t)
    return t


def _prime_set(n):
    """The primes dividing n, by trial division."""
    return {p for p in range(2, n + 1) if n % p == 0 and all(p % q for q in range(2, p))}


def _point_ranks(t):
    """Rank across 'one axis | the rest' for each axis."""
    return [int(np.linalg.matrix_rank(np.moveaxis(t, i, 0).reshape(t.shape[i], -1).astype(float)))
            for i in range(t.ndim)]


def test_negation_keeps_the_digits_up_to_the_lowest_set_one_and_flips_the_rest():
    for k in range(1, 12):
        assert all(_negate_by_digits(r, k) == (-r) % 2 ** k for r in range(2 ** k))


@pytest.mark.parametrize("a", [3, 5])
def test_mirror_tensor_is_k_local_pieces_of_the_original(a):
    """Piece j < k - 1 takes the entries of the a x + 1 tensor whose lowest set digit is j and
    flips the digits above j.  The last piece takes the entries whose k - 1 lowest digits are 0
    (r = 0 and r = 2^(k-1)) and changes nothing.  Each piece is one map per digit slot.  The k
    images are disjoint and together they are the a x - 1 tensor."""
    for k in range(1, 10):
        assert all(_word(r, k, a, -1) == _word((-r) % 2 ** k, k, a, 1) for r in range(2 ** k))
        plus, minus = _digit_entries(k, a, 1), _digit_entries(k, a, -1)
        images = [set() for _ in range(k)]
        for entry in plus:
            digits, word = entry[:k], entry[k:]
            j = next((i for i in range(k - 1) if digits[i]), k - 1)
            if j < k - 1:
                digits = tuple(d if i <= j else 1 - d for i, d in enumerate(digits))
            images[j].add(digits + word)
        assert sum(len(image) for image in images) == 2 ** k
        assert set().union(*images) == minus
    for k in range(1, 7):
        assert to.mirror_word_identity(k, a)
        assert to.mirror_is_sum_of_restrictions(k, a)


def test_the_three_digit_tables_are_three_different_tables():
    plus, minus, cousin = (_digit_entries(3, a, b) for a, b in MAPS.values())
    assert plus != minus and plus != cousin and minus != cousin
    # negating the residue does not turn 3x + 1 into 5x + 1
    assert any(_word(r, 3, 5, 1) != _word((-r) % 8, 3, 3, 1) for r in range(8))


def test_script_negation_identities():
    for k in range(1, 8):
        n = to.negation_matrix(k)
        assert all(n[(-r) % 2 ** k, r] == 1 for r in range(2 ** k)) and n.sum() == 2 ** k
        assert (n @ n == np.eye(2 ** k, dtype=np.int64)).all()      # negation undoes itself
        terms = to.negation_local_terms(k)
        assert len(terms) == k and all(len(term) == k for term in terms)
        assert to.negation_is_sum_of_local_terms(k)
        assert to.negation_is_two_state_chain(k)
    # no term of this decomposition can be left out (this does not show that k is the fewest)
    terms = to.negation_local_terms(4)
    for skip in range(4):
        partial = sum(to.kron_low_first(t) for i, t in enumerate(terms) if i != skip)
        assert not np.array_equal(partial, to.negation_matrix(4))
    # kron_low_first really puts the first matrix on the lowest digit
    flip_lowest = to.kron_low_first([to.DIGIT_FLIP, np.eye(2, dtype=np.int64)])
    assert all(flip_lowest[r ^ 1, r] == 1 for r in range(4))
    # one digit: negation modulo 2 is the identity, one term, and the label bound log2(1) is 0
    assert np.array_equal(to.kron_low_first(to.negation_local_terms(1)[0]), np.eye(2))


def test_two_steps_a_product_against_one_wire():
    """With each parity on its own digit, two steps of 3x + 1 share nothing between the two
    points, and two steps of 3x - 1 share exactly one bit."""
    plus = _site_entries(2, 3, 1)
    assert plus == {(f, s) for f in {e[0] for e in plus} for s in {e[1] for e in plus}}
    minus = _site_entries(2, 3, -1)
    assert all(second == (second[0], first[0] ^ second[0]) for first, second in minus)
    assert minus != {(f, s) for f in {e[0] for e in minus} for s in {e[1] for e in minus}}
    assert _point_ranks(_site_array(plus)) == [1, 1]
    assert _point_ranks(_site_array(minus)) == [2, 2]
    # 5x + 1 gives the same table as 3x - 1 at two steps, and a different one at three
    assert _site_entries(2, 5, 1) == minus
    assert _site_entries(3, 5, 1) != _site_entries(3, 3, -1)
    cases = to.small_price_cases()
    assert cases["k2_rank_across_the_two_points"] == {"3x+1": 1, "3x-1": 2, "5x+1": 2}
    assert cases["k2_5x+1_table_equals_3x-1_table"] is True


def test_three_steps_one_shared_bit_against_two_wires():
    # the parity rules quoted in the note
    for r in range(8):
        r0, r1, r2 = r & 1, (r >> 1) & 1, (r >> 2) & 1
        assert _word(r, 3, 3, 1) == (r0, r1, r2 ^ (r0 & (1 - r1)))
        assert _word(r, 3, 3, -1) == (r0, r0 ^ r1, r2 ^ r0 ^ r1)
        assert _word(r, 3, 5, 1) == (r0, r0 ^ r1, r2 ^ ((1 - r0) & r1))
    # 3x + 1, by hand: the table "c = a and not b" is two product terms whose vectors are
    # independent at each of the three points, which is one shared bit after a change of basis
    core = np.zeros((2, 2, 2), dtype=int)
    for a in (0, 1):
        for b in (0, 1):
            core[a, b, a & (1 - b)] = 1
    ones, e0, e1 = np.array([1, 1]), np.array([1, 0]), np.array([0, 1])
    two_terms = (np.einsum("i,j,k->ijk", ones, ones, e0)
                 + np.einsum("i,j,k->ijk", e1, e0, e1 - e0))
    assert (core == two_terms).all()
    for pair in ((ones, e1), (ones, e0), (e0, e1 - e0)):
        assert round(abs(np.linalg.det(np.array(pair, dtype=float)))) == 1
    # 3x - 1, by hand: point 1 holds r_1 and r_0 xor r_1, hence r_0 (shared with point 0) and
    # c = r_0 xor r_1 (shared with point 2), and r_0, c are free
    minus = _site_entries(3, 3, -1)
    assert {(first[0], second[0] ^ second[1], second[1], third[0] ^ third[1])
            for first, second, third in minus} == {(a, a, c, c) for a in (0, 1) for c in (0, 1)}
    # the script's explicit maps, applied here with einsum to tables built here
    built = {"3x+1": _site_array(_site_entries(3, 3, 1)),
             "3x-1": _site_array(minus),
             "5x+1": _site_array(_site_entries(3, 5, 1))}
    bit = np.zeros((2, 2, 2), dtype=np.int64)
    bit[0, 0, 0] = bit[1, 1, 1] = 1
    wires = np.zeros((2, 4, 2), dtype=np.int64)
    for a in (0, 1):
        for c in (0, 1):
            wires[a, a + 2 * c, c] = 1
    ends = {"3x+1_to_one_shared_bit": (built["3x+1"], bit),
            "one_shared_bit_to_3x+1": (bit, built["3x+1"]),
            "3x-1_to_two_wires": (built["3x-1"], wires),
            "two_wires_to_3x-1": (wires, built["3x-1"]),
            "5x+1_to_one_shared_bit": (built["5x+1"], bit),
            "two_wires_to_5x+1": (wires, built["5x+1"])}
    witnesses = to.price_case_witnesses()
    assert set(witnesses) == set(ends)
    for name, (source, maps, target) in witnesses.items():
        assert np.array_equal(source, ends[name][0]) and np.array_equal(target, ends[name][1])
        assert np.array_equal(_apply_maps(ends[name][0], maps), ends[name][1]), name
    # the two are different tensors under maps at the points: the rank at point 1 differs
    assert [_point_ranks(built[name]) for name in MAPS] == [[2, 2, 2], [2, 4, 2], [2, 3, 2]]
    cases = to.small_price_cases()
    assert all(cases["k3_witnesses"].values()) and len(cases["k3_witnesses"]) == 6


def test_three_steps_of_the_cousin_sit_between_the_two():
    """5x + 1, by hand.  With a = r_0 and c = (not r_0 and r_1), point 0 depends on a alone,
    point 2 on c alone, and point 1 holds every r_1 that fits (a, c): that is the two wires with
    a map at each point.  Keeping (r_0, r_1) = (0, 1) and (1, 0) with r_2 = 0 leaves two entries
    that differ at every point: one shared bit."""
    table = _site_entries(3, 5, 1)
    rebuilt = set()
    for a in (0, 1):
        for c in (0, 1):
            for r1 in (0, 1):
                if ((1 - a) & r1) != c:
                    continue
                for r2 in (0, 1):
                    rebuilt.add(((a, a), (r1, a ^ r1), (r2, r2 ^ c)))
    assert rebuilt == table
    kept = [e for e in table if e[2][0] == 0 and (e[0][0], e[1][0]) in {(0, 1), (1, 0)}]
    assert len(kept) == 2 and all(kept[0][i] != kept[1][i] for i in range(3))


def test_shared_label_test_passes_products_and_catches_the_tables():
    # products of shared labels pass
    assert to.shared_label_obstruction(to.shared_bit(3)) is None
    assert to.shared_label_obstruction(to.two_wires()) is None
    three_valued = np.zeros((3, 3, 2), dtype=np.int64)       # a 3-valued label on points 0, 1
    for j in range(3):
        three_valued[j, j, 0] = 1
    assert to.shared_label_obstruction(three_valued) is None
    # the test is one-sided: e100 + e010 + e001 is not a product of shared labels and passes
    w = np.zeros((2, 2, 2), dtype=np.int64)
    w[1, 0, 0] = w[0, 1, 0] = w[0, 0, 1] = 1
    assert to.shared_label_obstruction(w) is None
    # rebuilt here: a prime at one point only, or a prime across a cut that no point has
    mixed = np.zeros((2, 6, 3), dtype=np.int64)      # a bit on points 0, 1 and a 3-valued label on 1, 2
    for a_bit in range(2):
        for c in range(3):
            mixed[a_bit, a_bit + 2 * c, c] = 1
    assert to.shared_label_obstruction(mixed) is None
    for name, (a, b) in MAPS.items():
        for k in range(2, 9):
            t = _site_array(_site_entries(k, a, b))
            assert np.array_equal(t, to.site_tensor(k, a, b))
            ranks = _point_ranks(t)
            assert ranks == to.one_site_ranks(t)
            lonely = [p for i, r in enumerate(ranks) for p in _prime_set(r)
                      if not any(q % p == 0 for j, q in enumerate(ranks) if j != i)]
            cut_primes = set()
            for size in range(1, k):
                for left in itertools.combinations(range(k), size):
                    right = tuple(i for i in range(k) if i not in left)
                    mat = np.transpose(t, left + right).reshape(4 ** size, -1)
                    rank = int(np.linalg.matrix_rank(mat.astype(float)))
                    cut_primes |= _prime_set(rank)
            foreign = {p for p in cut_primes if not any(r % p == 0 for r in ranks)}
            found = to.shared_label_obstruction(t)
            assert (found is not None) == bool(lonely or foreign), (name, k)
            assert bool(lonely or foreign) == (k >= 4 or (k, name) == (3, "5x+1")), (name, k)
    data = to.small_price_cases()["not_a_product_of_shared_labels"]
    passes = {(k, name) for k in data for name in data[k] if data[k][name] is None}
    assert passes == {("2", "3x+1"), ("2", "3x-1"), ("2", "5x+1"), ("3", "3x+1"), ("3", "3x-1")}
    assert sorted(data) == [str(k) for k in range(2, 9)]


def test_price_examples_bounds_and_the_cut_average():
    tri = to.price_gap_bounds([(3.0, 0.0), (0.0, 0.0), (0.0, 4.0)])
    assert tri["price_3x+1"] == pytest.approx(6.0)          # half of 3 + 4 + 5
    assert tri["price_3x-1"] == pytest.approx(7.0)          # 3 + 4
    assert tri["gap"] == pytest.approx(1.0)
    assert tri["label_bound"] == pytest.approx(6.0 * math.log2(3))
    equilateral = to.price_gap_bounds([(0.0, 0.0), (1.0, 0.0), (0.5, 3 ** 0.5 / 2)])
    assert equilateral["price_3x+1"] == pytest.approx(1.5)
    assert equilateral["price_3x-1"] == pytest.approx(2.0)
    assert equilateral["cut_average"]["5x+1"] == pytest.approx(1 + math.log2(3) / 2)
    line = to.price_gap_bounds([(0.0, 0.0), (1.0, 0.0), (2.5, 0.0)])
    assert line["gap"] == pytest.approx(0.0)                # in a line, in order: no gap
    assert line["price_5x+1_lies_between"] == pytest.approx([2.5, 2.5])
    # two digits: the label bound is the distance, and two steps attain it (0 against one wire)
    two = to.price_gap_bounds([(0.0, 0.0), (0.0, 2.0)])
    assert two["chain_bound"] == two["label_bound"] == pytest.approx(2.0)
    # The average of log-ranks over straight cuts obeys the four rules, so it must give the
    # forced values.  Ranks are rebuilt here; the weights are the script's.
    ranks = {name: _point_ranks(_site_array(_site_entries(3, a, b))) for name, (a, b) in MAPS.items()}
    rng = np.random.default_rng(0)
    for _ in range(200):
        pts = [tuple(p) for p in rng.uniform(-5, 5, size=(3, 2))]
        d = lambda i, j: math.dist(pts[i], pts[j])
        half_perimeter, two_sides = (d(0, 1) + d(1, 2) + d(0, 2)) / 2, d(0, 1) + d(1, 2)
        assert to.cut_average_three_points(ranks["3x+1"], pts) == pytest.approx(half_perimeter)
        assert to.cut_average_three_points(ranks["3x-1"], pts) == pytest.approx(two_sides)
        between = to.cut_average_three_points(ranks["5x+1"], pts)
        assert half_perimeter - 1e-9 <= between <= two_sides + 1e-9
    # a wrong assignment of the weights would be caught: swap the roles of points 0 and 1
    pts = [(0.0, 0.0), (1.0, 0.0), (5.0, 0.0)]
    assert to.cut_average_three_points([4, 2, 2], pts) != pytest.approx(
        to.cut_average_three_points([2, 4, 2], pts))


def _line_average(t, points, angles=6000):
    """Half the integral of log2(rank of t across the line) over the straight lines of the plane,
    axis i of t at points[i]: midpoint rule in the direction of the line, exact in its offset.
    Uses nothing from the script."""
    pts = np.asarray(points, dtype=float)
    n = len(pts)
    log_rank, total = {}, 0.0
    for step in range(angles):
        theta = math.pi * (step + 0.5) / angles
        proj = pts @ np.array([math.cos(theta), math.sin(theta)])
        order = sorted(range(n), key=lambda i: proj[i])
        for m in range(1, n):
            gap = proj[order[m]] - proj[order[m - 1]]
            if gap <= 0:
                continue
            left = tuple(sorted(order[:m]))
            if left not in log_rank:
                right = tuple(i for i in range(n) if i not in left)
                rows = math.prod(t.shape[i] for i in left)
                mat = np.transpose(t, left + right).reshape(rows, -1).astype(float)
                log_rank[left] = math.log2(np.linalg.matrix_rank(mat))
            total += log_rank[left] * gap
    return 0.5 * total * math.pi / angles


def _digit_array(entries):
    """A set of 0/1 tuples as a 0/1 array with one axis of size 2 per position."""
    t = np.zeros((2,) * len(next(iter(entries))), dtype=np.int64)
    for entry in entries:
        t[entry] = 1
    return t


def test_cut_average_gives_the_values_the_rules_fix():
    wire = np.zeros((2, 2), dtype=np.int64)
    wire[0, 0] = wire[1, 1] = 1
    bit3 = np.zeros((2, 2, 2), dtype=np.int64)
    bit3[0, 0, 0] = bit3[1, 1, 1] = 1
    bit4 = np.zeros((2, 2, 2, 2), dtype=np.int64)
    bit4[0, 0, 0, 0] = bit4[1, 1, 1, 1] = 1
    three_valued = np.zeros((3, 3, 3), dtype=np.int64)
    for j in range(3):
        three_valued[j, j, j] = 1
    for average in (to.cut_average_in_plane, _line_average):
        close = lambda value: pytest.approx(value, abs=1e-3)
        assert average(wire, [(0, 0), (3, 4)]) == close(5.0)                      # rule 3, two points
        assert average(bit3, [(3, 0), (0, 0), (0, 4)]) == close(6.0)              # half of 3 + 4 + 5
        assert average(three_valued, [(3, 0), (0, 0), (0, 4)]) == close(6.0 * math.log2(3))
        assert average(bit4, [(0, 0), (1, 0), (1, 1), (0, 1)]) == close(2.0)      # half the square
        # a fourth copy inside the triangle is free: the rubber band does not move
        assert average(bit4, [(4, 0), (0, 0), (0, 3), (1, 1)]) == close(6.0)
        # rule 4: a factor living at one point costs nothing, wherever that point is
        with_factor = np.einsum("ab,c->abc", wire, np.array([1, 1]))
        assert average(with_factor, [(0, 0), (3, 4), (-7, 2)]) == close(5.0)
        # rule 2: two tables side by side add (a wire on each of two sides of a triangle)
        side_by_side = np.einsum("ab,cd->abcd", wire, wire).reshape(2, 4, 2)
        assert average(side_by_side, [(3, 0), (0, 0), (0, 4)]) == close(7.0)
        # all the points in one place: no line separates anything
        assert average(bit3, [(1, 1), (1, 1), (1, 1)]) == close(0.0)


def test_cut_average_of_the_three_step_tables():
    scalene = [(0.3, -1.2), (2.1, 0.4), (-1.0, 1.7)]
    d = lambda i, j: math.dist(scalene[i], scalene[j])
    for name, (a, b) in MAPS.items():
        t = _site_array(_site_entries(3, a, b))
        direct = _line_average(t, scalene)
        assert to.cut_average_in_plane(t, scalene) == pytest.approx(direct, abs=1e-3)
        assert to.cut_average_three_points(_point_ranks(t), scalene) == pytest.approx(direct, abs=1e-3)
        if name == "3x+1":
            assert direct == pytest.approx((d(0, 1) + d(1, 2) + d(0, 2)) / 2, abs=1e-3)
        if name == "3x-1":
            assert direct == pytest.approx(d(0, 1) + d(1, 2), abs=1e-3)


def test_cousin_is_not_between_the_mirror_pair_in_every_placement():
    """With the six slots at six different places the cut average, which obeys the four rules, puts 5x + 1
    above both 3x + 1 and 3x - 1.  So "5x + 1 lies between" is a fact about the placement with
    each parity on its digit, and not a consequence of the rules."""
    places = [(3, 1), (2, 0), (1, 2), (2, 1), (0, 1), (1, 3)]        # r0 r1 r2 v1 v2 v3
    assert list(to.SIX_SLOT_EXAMPLE.values()) == places and len(set(places)) == 6
    values = {name: _line_average(_digit_array(_digit_entries(3, a, b)), places)
              for name, (a, b) in MAPS.items()}
    assert values["5x+1"] > max(values["3x+1"], values["3x-1"]) + 0.15
    assert values["3x+1"] > values["3x-1"] + 0.1                     # the order of the pair is not fixed either
    script = to.cut_average_examples()["six_slots_apart"]["values"]
    assert script == pytest.approx(values, abs=1e-3)
    # the bound on the mirror pair holds here as everywhere
    path = math.dist(places[0], places[1]) + math.dist(places[1], places[2])
    assert abs(values["3x+1"] - values["3x-1"]) <= path


def test_cut_average_breaks_the_rule_for_alternatives():
    """On the corners of the unit square a horizontal wire costs 1 and a vertical wire costs 1.
    OpenAI's rule for 'one or the other' then needs 2 log2(2^(1/2) + 2^(1/2)) = 3.  The cut
    average gives 3.12, so it is not their price."""
    corners = [(0, 0), (1, 0), (0, 1), (1, 1)]
    horizontal = np.zeros((2, 2, 1, 1), dtype=np.int64)
    horizontal[0, 0, 0, 0] = horizontal[1, 1, 0, 0] = 1
    vertical = np.zeros((2, 1, 2, 1), dtype=np.int64)
    vertical[0, 0, 0, 0] = vertical[1, 0, 1, 0] = 1
    both = np.zeros((4, 3, 3, 2), dtype=np.int64)
    both[:2, :2, :1, :1] = horizontal
    both[2:, 2:, 1:, 1:] = vertical
    assert np.array_equal(to.wire_on((0, 1), 4), horizontal)
    assert np.array_equal(to.wire_on((0, 2), 4), vertical)
    assert np.array_equal(to.direct_sum(horizontal, vertical), both)
    assert _line_average(horizontal, corners) == pytest.approx(1.0, abs=1e-3)
    assert _line_average(vertical, corners) == pytest.approx(1.0, abs=1e-3)
    value = _line_average(both, corners)
    assert value == pytest.approx(3.1202, abs=1e-3) and value > 3.1
    data = to.cut_average_examples()["alternatives_on_the_unit_square"]
    assert data["what_the_rule_for_alternatives_needs"] == pytest.approx(3.0)
    assert data["one_or_the_other"] == pytest.approx(value, abs=1e-3)


def test_price_results():
    data = json.loads(RESULTS.read_text(encoding="utf-8"))["T9_price"]
    assert data["cut_average"]["six_slots_apart"]["values"] == pytest.approx(
        {"3x+1": 5.4849, "3x-1": 5.3251, "5x+1": 5.6779}, abs=1e-4)
    assert data["cut_average"]["alternatives_on_the_unit_square"] == pytest.approx(
        {"horizontal_wire": 1.0, "vertical_wire": 1.0, "one_or_the_other": 3.1202,
         "what_the_rule_for_alternatives_needs": 3.0}, abs=1e-4)
    assert data["negation_checked_for_k_up_to"] == 9
    assert data["negation_is_sum_of_k_local_terms"] is True
    assert data["negation_is_two_state_chain"] is True
    assert data["mirror_sum_checked_for_k_up_to"] == 6
    assert data["mirror_is_sum_of_restrictions"] == {
        "3x+1 against 3x-1": True, "5x+1 against 5x-1": True}
    assert data["small_cases"] == json.loads(json.dumps(to.small_price_cases()))
    ranks = data["small_cases"]["one_site_ranks"]
    assert ranks["4"]["3x+1"] == [2, 2, 3, 2] and ranks["5"]["3x+1"] == [2, 2, 4, 3, 2]
    assert ranks["6"]["3x+1"] == [2, 2, 4, 4, 4, 2] and ranks["4"]["3x-1"] == [2, 4, 4, 2]
    blocked = data["small_cases"]["not_a_product_of_shared_labels"]
    assert all(blocked[str(k)][name] is not None for k in range(4, 9) for name in MAPS)
    examples = data["examples_k3"]
    assert examples["equilateral_side_1"]["gap"] == pytest.approx(0.5)
    assert examples["equilateral_side_1"]["cut_average"]["5x+1"] == pytest.approx(1.7925, abs=1e-4)
    assert examples["in_a_line_spacing_1"]["gap"] == pytest.approx(0.0)
    assert examples["in_a_line_spacing_1"]["cut_average"] == pytest.approx(
        {"3x+1": 2.0, "3x-1": 2.0, "5x+1": 2.0})
    assert examples["right_angle_3_4_5"]["price_3x+1"] == pytest.approx(6.0)
    assert examples["right_angle_3_4_5"]["price_3x-1"] == pytest.approx(7.0)
    assert examples["right_angle_3_4_5"]["cut_average"]["5x+1"] == pytest.approx(6.585, abs=1e-3)
