"""Tests for collatz.tree: the Collatz tree, the odd tree, addresses, merging, traffic, seeds."""

from fractions import Fraction
from itertools import combinations

import pandas as pd
import pytest

from collatz.core import (
    alpha_sequence,
    collatz_step,
    orbit,
    syracuse_step,
    total_stopping_time,
)
from collatz.tree import (
    children,
    coalescence,
    depth,
    entry_odd,
    from_address,
    from_signature,
    is_odd_leaf,
    kinship,
    kinship_table,
    level,
    level_sizes,
    lowest_ancestor,
    merge_point,
    odd_children,
    odd_parent,
    parent,
    seeds,
    shape_above,
    shape_leaves,
    siblings,
    signature_table,
    traffic,
    tree_address,
    tree_by_depth,
    tree_by_value,
    tree_distance,
    tree_signature,
)

# OEIS A005186: number of integers with total stopping time d, d = 0, 1, 2, ...
A005186 = [
    1, 1, 1, 1, 1, 2, 2, 4, 4, 6, 6, 8, 10, 14, 18, 24, 29, 36, 44, 58,
    72, 91, 113, 143, 179, 227, 287, 366,
]


# ---- one step backwards ----

def test_children_of_small_nodes():
    """1 <- 2 <- 4 <- 8 <- 16, and 16 is the first node with two children."""
    assert children(1) == [2]
    assert children(2) == [4]
    assert children(4) == [8]  # (4 - 1)/3 = 1 would close the cycle 1 -> 4 -> 2 -> 1
    assert children(8) == [16]
    assert children(16) == [32, 5]
    assert children(10) == [20, 3]
    assert children(5) == [10]


def test_children_and_parent_are_inverse():
    """Every child's parent is the node, and every node is a child of its parent."""
    for n in range(1, 5000):
        for c in children(n):
            assert parent(c) == n
        if n > 1:
            assert n in children(parent(n))


def test_parent_is_the_collatz_step_and_root_has_none():
    assert parent(1) is None
    for n in range(2, 200):
        assert parent(n) == collatz_step(n)


def test_second_child_exactly_when_4_mod_6():
    """A node has two children exactly when n = 4 (mod 6), except n = 4."""
    for n in range(1, 3000):
        assert (len(children(n)) == 2) == (n % 6 == 4 and n != 4)


def test_children_reject_non_positive():
    with pytest.raises(ValueError):
        children(0)


# ---- levels ----

def test_level_sizes_match_oeis_a005186():
    assert level_sizes(27) == A005186


def test_level_is_the_set_of_numbers_with_that_total_stopping_time():
    """Level d holds exactly the n that take d steps to reach 1 (max member 2^d)."""
    by_depth = {}
    for n in range(1, 2 ** 14 + 1):
        by_depth.setdefault(total_stopping_time(n), []).append(n)
    for d in range(0, 15):
        assert level(d) == sorted(by_depth[d])


def test_depth_of_27():
    assert depth(27) == 111
    assert depth(1) == 0


def test_tree_by_depth_is_a_consistent_table():
    df = tree_by_depth(12)
    assert isinstance(df, pd.DataFrame)
    assert list(df.columns) == ["n", "parent", "depth", "branch"]
    assert df["n"].is_unique
    assert df.groupby("depth").size().tolist() == A005186[:13]
    rows = df.set_index("n")
    for n, row in rows.iterrows():
        assert row["depth"] == total_stopping_time(n)
        if n == 1:
            assert row["branch"] == "root"
        else:
            assert row["parent"] == collatz_step(n)
            assert row["branch"] == ("odd" if n % 2 else "double")


def test_tree_by_value_covers_every_integer_once():
    df = tree_by_value(500)
    assert df["n"].tolist() == list(range(1, 501))
    for n, d in zip(df["n"], df["depth"]):
        assert d == total_stopping_time(n)


# ---- the odd tree ----

def test_odd_children_examples():
    assert odd_children(1, count=3) == [5, 21, 85]
    assert odd_children(5, count=3) == [3, 13, 53]
    assert odd_children(7, count=2) == [9, 37]
    assert odd_children(3, count=5) == []


def test_odd_children_map_back_to_the_parent():
    for m in range(1, 400, 2):
        for c in odd_children(m, count=4):
            assert c % 2 == 1
            assert odd_parent(c) == m == syracuse_step(c)


def test_odd_children_below_a_bound_are_complete():
    """Every odd n < 3000 appears among the children of its odd parent."""
    for n in range(3, 3000, 2):
        assert n in odd_children(syracuse_step(n), below=3000)


def test_odd_leaves_are_the_multiples_of_three():
    for m in range(1, 300, 2):
        assert is_odd_leaf(m) == (m % 3 == 0)
        assert (odd_children(m, count=1) == []) == (m % 3 == 0)


def test_siblings_follow_4n_plus_1():
    """Odd numbers with the same odd parent: each is 4 times the last, plus 1."""
    assert siblings(3, count=4) == [3, 13, 53, 213]
    for n in range(3, 400, 2):
        sib = siblings(n, count=4)
        assert n in sib
        for a, b in zip(sib, sib[1:]):
            assert b == 4 * a + 1
            assert syracuse_step(a) == syracuse_step(b)


# ---- addresses ----

def test_tree_address_is_the_reversed_alpha_sequence():
    assert tree_address(7) == ((4, 3, 2, 1, 1), 0)
    for n in range(1, 2000, 2):
        assert tree_address(n) == (tuple(reversed(alpha_sequence(n))), 0)


def test_tree_address_of_even_numbers_carries_a_tail():
    assert tree_address(12) == (tree_address(3)[0], 2)
    assert tree_address(8) == ((), 3)
    assert tree_address(1) == ((), 0)


def test_from_address_rebuilds_the_number():
    assert from_address((4, 3, 2, 1, 1)) == 7
    for n in range(1, 3000):
        exponents, tail = tree_address(n)
        assert from_address(exponents, tail) == n


def test_from_address_rejects_routes_that_do_not_exist():
    with pytest.raises(ValueError):
        from_address((1,))  # (1*2 - 1)/3 is not an integer
    with pytest.raises(ValueError):
        from_address((2,))  # (1*4 - 1)/3 = 1 is the root itself, not a child


def test_tree_signature_is_level_and_rank():
    assert tree_signature(1) == (0, 0)
    assert tree_signature(5) == (5, 0)   # level 5 is [5, 32]
    assert tree_signature(32) == (5, 1)
    for n in range(1, 400):
        d, r = tree_signature(n)
        assert d == total_stopping_time(n)
        assert r == sum(1 for m in range(1, n) if total_stopping_time(m) == d)


def test_from_signature_inverts_tree_signature():
    for n in range(1, 1500):
        assert from_signature(*tree_signature(n)) == n


def test_signature_table_matches_single_calls():
    df = signature_table(300)
    assert df["n"].tolist() == list(range(1, 301))
    for n, d, r in zip(df["n"], df["depth"], df["rank"]):
        assert (d, r) == tree_signature(n)


# ---- merging ----

def test_merge_point_examples():
    """8k+4 and 8k+5 join after three steps each (Lagarias's classic example)."""
    assert merge_point(4, 5) == 4
    assert coalescence(12, 13) == (10, 3, 3)
    assert tree_distance(12, 13) == 6
    assert kinship(12, 13) == total_stopping_time(10) == 6
    for k in range(1, 200):
        m, sa, sb = coalescence(8 * k + 4, 8 * k + 5)
        assert (m, sa, sb) == (6 * k + 4, 3, 3)


def test_merge_point_is_the_first_common_value():
    for a, b in combinations(range(1, 60), 2):
        m = merge_point(a, b)
        oa, ob = orbit(a), orbit(b)
        common = set(oa) & set(ob)
        assert m in common
        assert oa.index(m) == min(oa.index(x) for x in common)
        assert set(orbit(m)) == common  # the shared part is exactly the orbit of the merge point


def test_kinship_basic_identities():
    for n in range(1, 300):
        assert kinship(n, n) == depth(n)
        assert kinship(n, 2 * n) == depth(n)
        assert tree_distance(n, 2 * n) == 1
        assert tree_distance(n, n) == 0
    for a, b in combinations(range(1, 80), 2):
        assert kinship(a, b) == kinship(b, a)
        assert tree_distance(a, b) == depth(a) + depth(b) - 2 * kinship(a, b)


def test_tree_distance_is_a_tree_metric():
    """Triangle inequality, and the four-point condition that characterises trees."""
    pts = [3, 7, 12, 27, 31, 40, 97, 128, 255]
    d = {(a, b): tree_distance(a, b) for a in pts for b in pts}
    for a in pts:
        for b in pts:
            for c in pts:
                assert d[a, c] <= d[a, b] + d[b, c]
    for a, b, c, e in combinations(pts, 4):
        sums = sorted([d[a, b] + d[c, e], d[a, c] + d[b, e], d[a, e] + d[b, c]])
        assert sums[1] == sums[2]


def test_kinship_table_shape():
    df = kinship_table([3, 5, 12, 13])
    assert df.shape == (4, 4)
    assert df.loc[12, 13] == 6
    assert df.loc[3, 3] == depth(3)


# ---- traffic ----

def _brute_traffic(limit):
    counts = {}
    for s in range(1, limit + 1):
        for x in orbit(s):
            counts[x] = counts.get(x, 0) + 1
    return counts


def test_traffic_matches_brute_force():
    limit = 400
    small, big = traffic(limit, return_big=True)
    brute = _brute_traffic(limit)
    for n in range(1, limit + 1):
        assert small[n] == brute[n]
    assert big == {x: c for x, c in brute.items() if x > limit}


def test_traffic_through_the_trunk():
    """Everything passes through 1; all but 1 pass through 2; and so on up the trunk."""
    limit = 5000
    small = traffic(limit)
    assert small[1] == limit
    assert small[2] == limit - 1
    assert small[4] == limit - 2
    assert small[8] == limit - 3
    assert small[16] == limit - 4


def test_entry_odd():
    assert entry_odd(27) == 5
    assert entry_odd(170) == 85
    assert entry_odd(21) == 21
    assert entry_odd(8) is None
    assert entry_odd(1) is None


# ---- shapes ----

def test_shape_above_is_fixed_by_the_residue_mod_3_to_the_k():
    """Halved map: the k levels above a depend only on a mod 3^k (Applegate-Lagarias)."""
    for k in range(1, 5):
        mod = 3 ** k
        seen = {}
        for a in range(1, 5 * mod + 1):
            s = shape_above(a, k, halved=True)
            assert seen.setdefault(a % mod, s) == s


def test_mean_leaves_is_four_thirds_to_the_k():
    for k in range(1, 6):
        mod = 3 ** k
        total = sum(shape_leaves(shape_above(a, k, halved=True)) for a in range(1, mod + 1))
        assert Fraction(total, mod) == Fraction(4, 3) ** k


def test_shape_above_for_the_plain_map():
    assert shape_above(16, 1) == (("leaf",), ("leaf",))   # 32 and 5
    assert shape_above(5, 1) == (("leaf",),)              # 10 only
    assert shape_leaves(shape_above(16, 1)) == 2


# ---- seeds ----

def test_seeds_match_the_definition():
    limit = 300
    on_other_orbit = set()
    for s in range(1, limit + 1):
        on_other_orbit.update(x for x in orbit(s)[1:] if x <= limit)
    assert seeds(limit) == [n for n in range(1, limit + 1) if n not in on_other_orbit]


def test_seeds_live_in_three_residue_classes_mod_6():
    assert {s % 6 for s in seeds(20000)} == {0, 1, 3}


# ---- lowest ancestor ----

def test_lowest_ancestor_matches_its_definition():
    """L(n) is the smallest start, other than n, whose orbit passes through n."""
    limit = 300
    low = lowest_ancestor(limit)
    orbits = {s: set(orbit(s)) for s in range(2, 2 * limit + 1)}
    for n in range(1, limit + 1):
        assert low[n] == min(s for s in orbits if s != n and n in orbits[s])


def test_lowest_ancestor_bounds_and_multiples_of_three():
    """L(n) <= 2n, with equality exactly for the multiples of 3: only their doublings lie above them."""
    low = lowest_ancestor(3000)
    for n in range(1, 3001):
        assert low[n] <= 2 * n
        assert (low[n] == 2 * n) == (n % 3 == 0 or n == 1)


def test_seeds_are_the_numbers_whose_lowest_ancestor_exceeds_the_limit():
    low = lowest_ancestor(2000)
    for limit in (12, 100, 999, 2000):
        assert seeds(limit) == [n for n in range(1, limit + 1) if low[n] > limit]


def test_pure_numbers_from_lowest_ancestor():
    """Pure numbers (OEIS A061641): on the orbit of no smaller number. From 3 on: 3, 6, 7, 9, 12, 15, 18, 19, 21."""
    limit = 400
    low = lowest_ancestor(limit)
    seen = set()
    pure = []
    for n in range(1, limit + 1):
        if n not in seen:
            pure.append(n)
        seen.update(orbit(n))
    assert [n for n in range(3, limit + 1) if low[n] > n] == [n for n in pure if n >= 3]
    assert [n for n in range(3, 22) if low[n] > n] == [3, 6, 7, 9, 12, 15, 18, 19, 21]


def test_siblings_at_the_root_leave_out_one():
    """1 steps to itself; the tree cuts that loop, so 1 is not listed among the numbers that step to 1."""
    assert odd_parent(1) == 1
    assert siblings(1, 3) == [5, 21, 85]
    assert 13 in siblings(13, 4)


def test_tripling_families_meet_where_the_algebra_says():
    """Three classes of a for which a and 3a always meet early, at a value linear in a."""
    families = [(23, 32, 27, 19, 16, 7, 6), (15, 64, 81, 65, 32, 9, 8), (59, 128, 81, 85, 64, 10, 9)]
    for r, m, p, q, d, i, j in families:
        for a in range(r, r + 300 * m, m):
            assert (p * a + q) % d == 0
            assert coalescence(a, 3 * a) == ((p * a + q) // d, i, j)
