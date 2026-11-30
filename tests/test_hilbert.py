"""Tests for collatz.hilbert: Hilbert layouts, parity vectors, the pair chain."""
from fractions import Fraction

import pytest

from collatz import core
from collatz import hilbert as H


# ---------------------------------------------------------------- Hilbert curve

@pytest.mark.parametrize("order", [1, 2, 3, 5])
def test_hilbert_is_a_bijection_with_adjacent_steps(order):
    cells = [H.hilbert_d2xy(order, d) for d in range(4 ** order)]
    assert len(set(cells)) == 4 ** order
    for (x0, y0), (x1, y1) in zip(cells, cells[1:]):
        assert abs(x0 - x1) + abs(y0 - y1) == 1
    for d, (x, y) in enumerate(cells):
        assert H.hilbert_xy2d(order, x, y) == d


def test_hilbert_first_order():
    assert [H.hilbert_d2xy(1, d) for d in range(4)] == [(0, 0), (0, 1), (1, 1), (1, 0)]


def test_bit_reverse():
    assert H.bit_reverse(0b0011, 4) == 0b1100
    assert all(H.bit_reverse(H.bit_reverse(v, 9), 9) == v for v in range(512))


# ---------------------------------------------------------------- parity vectors

@pytest.mark.parametrize("k", [1, 4, 10])
def test_parity_vector_is_a_prefix_preserving_bijection(k):
    table = [H.parity_vector(r, k) for r in range(1 << k)]
    assert sorted(table) == list(range(1 << k))
    if k > 1:
        low = (1 << (k - 1)) - 1
        assert all(table[r] & low == H.parity_vector(r & low, k - 1) for r in range(1 << k))


def test_parity_vector_inverse_is_bernsteins_formula():
    k = 12
    for r in range(1 << k):
        assert H.parity_vector_inverse(H.parity_vector(r, k), k) == r


def test_conjugacy_with_the_shift():
    for n in [27, 0, 1, -1, -5, -17, 2 ** 70 + 12345, -(3 ** 40)]:
        assert H.parity_vector(H.terras_step(n), 30) == H.parity_vector(n, 31) >> 1


def test_coefficient_stopping_time_examples():
    assert H.coefficient_stopping_time(27) == (59, 37)
    assert H.coefficient_stopping_time(2) == (1, 0)
    assert H.coefficient_stopping_time(5) == (2, 1)
    assert H.coefficient_stopping_time(-1, 500) == (None, None)
    assert H.coefficient_stopping_time(-5, 500) == (None, None)
    assert H.coefficient_stopping_time(-17, 500) == (None, None)
    assert H.coefficient_stopping_time(-7, 500) == (2, 1)


def test_coefficient_stopping_time_matches_collatz_dropping_time():
    for n in range(2, 3000):
        tau, odd = H.coefficient_stopping_time(n)
        assert core.stopping_time(n) == tau + odd


def test_coefficient_stopping_time_is_periodic():
    for n in range(2, 400):
        tau, odd = H.coefficient_stopping_time(n)
        assert H.coefficient_stopping_time(n + (1 << tau)) == (tau, odd)
        assert H.coefficient_stopping_time(n - (1 << tau) * 5) == (tau, odd)


# ---------------------------------------------------------------- layouts

def test_layouts_are_bijections():
    k = 8
    for layout in H.LAYOUTS:
        assert sorted(H.layout_index(r, k, layout) for r in range(1 << k)) == list(range(1 << k))
        assert len({H.layout_xy(r, k, layout) for r in range(1 << k)}) == 1 << k


def test_two_adic_and_parity_layouts_keep_residue_classes_in_squares():
    k, j = 10, 4                    # classes mod 2^4 are squares of side 2^3 in a 32 x 32 grid
    for layout in ("2-adic", "parity"):
        for r in range(1 << k):
            x, y = H.layout_xy(r, k, layout)
            x0, y0 = H.layout_xy(r % (1 << j), k, layout)
            assert (x >> 3, y >> 3) == (x0 >> 3, y0 >> 3)


def test_layout_rejects_bad_arguments():
    with pytest.raises(ValueError):
        H.layout_index(5, 8, "spiral")
    with pytest.raises(ValueError):
        H.layout_xy(5, 7)


def test_classify_range_columns():
    df = H.classify_range(2, 40, k=8)
    assert list(df.columns) == ["n", "tau", "odd_steps", "decided", "parity_vector",
                                "idx_natural", "idx_2adic", "idx_parity"]
    row = df[df.n == 27].iloc[0]
    assert (row.tau, row.odd_steps, bool(row.decided)) == (59, 37, False)
    assert bool(df[df.n == 5].iloc[0].decided)


# ---------------------------------------------------------------- pair chain

def test_pair_states_classic_example():
    # 8k+4 and 8k+5 both reach 3k+2 after three steps
    assert H.pair_states(1004, 1, 3) == [(0, 1), (1, 2), (1, 1), (0, 0)]


def test_pair_step_reproduces_real_orbits():
    """The four rules, driven by the parity of the trailing orbit, give the same
    states as the two orbits themselves."""
    for n in list(range(1, 600)) + [2 ** 61 + 9, 10 ** 30 + 7, -1, -5, -17, -1000]:
        for delta in (1, 2, 3, 5, 12, 64):
            states = H.pair_states(n, delta, 40)
            x, y, sx, sy = n, n + delta, 0, 0
            for (d, c), expected in zip(states, states[1:]):
                # the trailing orbit is the one that has tripled less often
                lo = x if sy > sx else y if sy < sx else min(x, y)
                assert H.pair_step(d, c, bool(lo & 1)) == expected
                sx += x & 1
                sy += y & 1
                x, y = H.terras_step(x), H.terras_step(y)


def test_pair_merge_probability_small_values():
    p = H.pair_merge_probability(1, 6)
    assert p[:6] == [0, 0, 0, Fraction(1, 8), Fraction(3, 16), Fraction(1, 4)]


def test_pair_chain_equals_brute_force():
    J = 12
    for delta in (1, 2, 3, 5):
        merged = 0
        first = [0] * (J + 1)
        for r in range(1 << J):
            x, y, sx, sy = r, r + delta, 0, 0
            for i in range(1, J + 1):
                sx += x & 1
                sy += y & 1
                x, y = H.terras_step(x), H.terras_step(y)
                if x == y and sx == sy:
                    first[i] += 1
                    merged += 1
                    break
        assert H.pair_merge_probability(delta, J)[J] == Fraction(merged, 1 << J)
        if delta == 1:
            # residues mod 2^i that first merge at exactly step i
            assert [first[i] >> (J - i) for i in range(1, J + 1)] == [0, 0, 1, 1, 2, 2, 3, 4, 6, 11, 19, 34]
