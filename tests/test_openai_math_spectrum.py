"""Tests for research/openai-math-results/scripts/spectrum_connected.py.

The claims of `research/openai-math-results/The Connected Spectrum.md` are rebuilt here from
scratch (the pieces of the three maps, their loops, the powers of a small graph, the largest
arrow-free set by trying every subset, the digit table) and the script's functions and its
results file are then checked against them.  Helpers whose names start with an underscore use
nothing from the script; every call into the script is written `sc.<name>`.
"""

import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "research" / "openai-math-results" / "scripts"))

import spectrum_connected as sc  # noqa: E402

RESULTS = ROOT / "research" / "openai-math-results" / "results" / "spectrum_connected.json"
MAPS = {"3x+1": (3, 1), "3x-1": (3, -1), "5x+1": (5, 1)}


# ---- independent helpers: nothing from the script is used inside them ----

def _step(n, a, b, short):
    if n % 2 == 0:
        return n // 2
    return (a * n + b) // 2 if short else a * n + b


def _piece(size, a, b, short):
    out = {}
    for n in range(1, size + 1):
        m = _step(n, a, b, short)
        out[n] = m if (m != n and 1 <= m <= size) else None
    return out


def _loops(succ):
    """Loops of length two or more: points that come back to themselves, grouped."""
    seen, found = set(), []
    for start in succ:
        if start in seen:
            continue
        v, trail = start, [start]
        for _ in range(len(succ)):
            v = succ[v]
            if v is None or v == start:
                break
            trail.append(v)
        if v == start and len(trail) >= 2:
            seen.update(trail)
            turn = trail.index(min(trail))
            found.append(trail[turn:] + trail[:turn])
    return sorted(found)


def _arc(succ, x, y):
    return x != y and all(p == q or succ[p] == q for p, q in zip(x, y))


def _largest_free_set_by_subsets(succ, n):
    """Try every subset of the n-th power, largest first.  Only for very small graphs."""
    vertices = list(itertools.product(sorted(succ), repeat=n))
    joined = {(i, j) for i, x in enumerate(vertices) for j, y in enumerate(vertices)
              if i < j and (_arc(succ, x, y) or _arc(succ, y, x))}
    for size in range(len(vertices), 0, -1):
        for subset in itertools.combinations(range(len(vertices)), size):
            if not any(pair in joined for pair in itertools.combinations(subset, 2)):
                return size
    return 0


def _word(n, k, a, b):
    out = []
    for _ in range(k):
        out.append(n % 2)
        n = _step(n, a, b, True)
    return tuple(out)


# ---- the pieces and their loops ----

@pytest.mark.parametrize("name", list(MAPS))
@pytest.mark.parametrize("short", [True, False])
def test_loops_of_the_three_maps(name, short):
    a, b = MAPS[name]
    for size in (10, 136, 208, 1000):
        mine = _loops(_piece(size, a, b, short))
        assert sc.piece(size, a, b, short) == _piece(size, a, b, short)
        assert sc.loops(sc.piece(size, a, b, short)) == mine
        assert mine == sorted(loop for loop in sc.KNOWN_LOOPS[(name, short)] if max(loop) <= size)


def test_every_known_loop_is_a_loop():
    for (name, short), known in sc.KNOWN_LOOPS.items():
        a, b = MAPS[name]
        for loop in known:
            assert all(_step(v, a, b, short) == w for v, w in zip(loop, loop[1:] + loop[:1]))
            assert loop[0] == min(loop) and len(set(loop)) == len(loop) >= 2


def test_values_on_one_to_a_thousand():
    got = {}
    for name, (a, b) in MAPS.items():
        found = _loops(_piece(1000, a, b, True))
        two = sum(1 for loop in found if len(loop) == 2)
        got[name] = (1000 - len(found), 1000 - two)
        facts = sc.interval(sc.piece(1000, a, b, True))
        assert (facts["lowest_value"], facts["highest_value"]) == got[name]
    assert got == {"3x+1": (999, 999), "3x-1": (998, 1000), "5x+1": (997, 1000)}


def test_what_the_rules_report_depends_on_how_the_map_is_written():
    def ends(name, short):
        facts = sc.interval(sc.piece(1000, *MAPS[name], short))
        return facts["lowest_value"], facts["highest_value"]

    assert ends("3x+1", True) == (999, 999) and ends("3x+1", False) == (999, 1000)
    assert ends("3x-1", True) == (998, 1000) and ends("3x-1", False) == (997, 999)
    assert ends("5x+1", True) == (997, 1000) and ends("5x+1", False) == (997, 1000)
    # cycles with fixed points counted are the same in both forms: the fixed point 1 of the
    # short form of 3x - 1 is the loop 1 -> 2 -> 1 of the plain form
    for name, (a, b) in MAPS.items():
        fixed = {s: sum(1 for n in range(1, 1001) if _step(n, a, b, s) == n) for s in (True, False)}
        cycles = {s: len(_loops(_piece(1000, a, b, s))) + fixed[s] for s in (True, False)}
        assert cycles[True] == cycles[False]
        assert fixed[False] == 0 and fixed[True] == (1 if name == "3x-1" else 0)


# ---- the matrix that fits the graph ----

@pytest.mark.parametrize("name", list(MAPS))
def test_rank_is_points_minus_loops(name):
    a, b = MAPS[name]
    for short in (True, False):
        for size in (10, 60, 136, 210):
            succ = _piece(size, a, b, short)
            matrix = np.eye(size)
            for v, w in succ.items():
                if w is not None:
                    matrix[v - 1, w - 1] = -1
            expected = size - len(_loops(succ))
            assert np.linalg.matrix_rank(matrix) == expected
            assert np.array_equal(sc.fitting_matrix(succ), matrix.astype(np.int64))
            assert sc.fits(succ)
            assert sc.rank_mod(sc.fitting_matrix(succ), 2) == expected
            assert sc.rank_mod(sc.fitting_matrix(succ), 1_000_003) == expected


def test_rank_mod_against_known_matrices():
    assert sc.rank_mod(np.array([[1, 1], [1, 1]]), 2) == 1
    assert sc.rank_mod(np.array([[2, 0], [0, 1]]), 2) == 1
    assert sc.rank_mod(np.array([[2, 0], [0, 1]]), 3) == 2
    assert sc.rank_mod(np.array([[1, 2, 3], [4, 5, 6], [7, 8, 9]]), 1_000_003) == 2


# ---- small powers ----

SMALL = {
    "loop of 3": ({1: 2, 2: 3, 3: 1}, 2),
    "loop of 4": ({1: 2, 2: 3, 3: 4, 4: 1}, 2),
    "loop of 2": ({1: 2, 2: 1}, 3),
    "path of 3": ({1: 2, 2: 3, 3: None}, 2),
    "loop of 3 with a tail": ({1: 2, 2: 3, 3: 1, 4: 1}, 2),
    "loop of 2 with a tail": ({1: 2, 2: 1, 3: 1, 4: 3}, 2),
}


@pytest.mark.parametrize("name", list(SMALL))
def test_largest_free_set_against_every_subset(name):
    succ, top = SMALL[name]
    bound = len(succ) - len(_loops(succ))
    for n in range(1, top + 1):
        mine = _largest_free_set_by_subsets(succ, n)
        vertices = sc.power_vertices(succ, n)
        assert sc.largest_free_set(sc.joined_masks(succ, vertices)) == mine
        assert mine <= bound ** n


def _largest_free_set_by_search(succ, n):
    """A second exact method, for powers too large for the subset search."""
    vertices = list(itertools.product(sorted(succ), repeat=n))
    joined = [{j for j, y in enumerate(vertices) if _arc(succ, x, y) or _arc(succ, y, x)}
              for x in vertices]
    best = 0

    def grow(candidates, size):
        nonlocal best
        if size + len(candidates) <= best:
            return
        if not candidates:
            best = size
            return
        v = candidates[0]
        grow([u for u in candidates[1:] if u not in joined[v]], size + 1)
        grow(candidates[1:], size)

    grow(list(range(len(vertices))), 0)
    return best


def test_third_powers_quoted_in_the_note():
    loop3 = {1: 2, 2: 3, 3: 1}
    path3 = {1: 2, 2: 3, 3: None}
    assert [_largest_free_set_by_search(loop3, n) for n in (1, 2, 3)] == [1, 3, 4]
    assert [_largest_free_set_by_search(path3, n) for n in (1, 2, 3)] == [2, 4, 8]
    for succ in (loop3, path3):
        for n in (1, 2):
            assert _largest_free_set_by_search(succ, n) == _largest_free_set_by_subsets(succ, n)


def test_bounds_stored_for_small_powers():
    stored = json.loads(RESULTS.read_text(encoding="utf-8"))["G3_small_powers"]
    assert len(stored) == len(sc.SMALL_GRAPHS)
    for name, (arrows, _) in sc.SMALL_GRAPHS.items():
        if arrows is None:
            which, size = name.split(" on 1..")
            arrows = _piece(int(size), *MAPS[which], True)
        points, count = len(arrows), len(_loops(arrows))
        assert (stored[name]["points"], stored[name]["loops"]) == (points, count)
        for row in stored[name]["rows"]:
            n = row["power"]
            assert row["bound_(points_minus_loops)^power"] == (points - count) ** n
            assert row["vertices"] == points ** n
            floor = row["largest_level_after_cutting_the_loops"]
            assert floor <= row["largest_free_set"] <= (points - count) ** n
            if points ** n <= 30:
                assert row["largest_free_set"] == _largest_free_set_by_search(arrows, n)
    # the upper bound is reached by a loop of two and missed by a bare loop of three
    assert [r["largest_free_set"] for r in stored["loop of 2"]["rows"]] == [1, 1, 1]
    assert [r["largest_free_set"] for r in stored["loop of 3"]["rows"]] == [1, 3, 4]


def test_floor_from_levels_is_an_arrow_free_set_size():
    """After one point is cut from each loop, a level of the power has no arrows inside it."""
    for name, (arrows, powers) in sc.SMALL_GRAPHS.items():
        if arrows is None:
            continue
        gone = {min(loop) for loop in _loops(arrows)}
        cut = {v: (w if w not in gone else None) for v, w in arrows.items() if v not in gone}
        assert sc.cut_loops(arrows) == cut and _loops(cut) == []
        height = {}
        for v in cut:
            steps, u = 0, v
            while cut[u] is not None:
                u, steps = cut[u], steps + 1
            height[v] = steps
        for n in powers:
            if len(cut) ** n > 300:
                continue
            levels = {}
            for x in itertools.product(sorted(cut), repeat=n):
                levels.setdefault(sum(height[v] for v in x), []).append(x)
            for members in levels.values():
                assert not any(_arc(arrows, x, y) for x in members for y in members)
            largest = max(len(m) for m in levels.values())
            assert sc.floor_from_levels(arrows, n) == largest
            assert largest * (n * max(height.values()) + 1) >= len(cut) ** n


def test_the_first_drafts_lower_bound_is_false():
    """(N - c)^n / (n h + 1) with h taken before cutting the loops fails for a bare loop of three."""
    loop3 = {1: 2, 2: 3, 3: 1}
    assert max(sc.heights(loop3).values()) == 0          # so the draft bound was 2^n
    assert _largest_free_set_by_search(loop3, 3) == 4 < 2 ** 3


def test_a_loop_of_two_is_worth_one_point():
    succ = {1: 2, 2: 1}
    for n in (1, 2, 3):
        assert _largest_free_set_by_subsets(succ, n) == 1


def test_levels_of_a_loop_free_graph_are_arrow_free():
    succ = {1: 2, 2: 3, 3: None, 4: 2}
    height = {1: 2, 2: 1, 3: 0, 4: 2}
    assert sc.heights(succ) == height
    for n in (1, 2, 3):
        vertices = list(itertools.product(sorted(succ), repeat=n))
        for x in vertices:
            for y in vertices:
                if sum(height[v] for v in x) == sum(height[v] for v in y):
                    assert not _arc(succ, x, y)


@pytest.mark.parametrize("name", list(MAPS))
def test_inside_a_level_tree_arrows_do_nothing(name):
    a, b = MAPS[name]
    succ = _piece(10, a, b, True)
    on_loop = {v for loop in _loops(succ) for v in loop}
    bare = {v: (w if v in on_loop else None) for v, w in succ.items()}
    assert sc.without_tree_arrows(succ) == bare
    height = {}
    for v in succ:
        steps, u = 0, v
        while u not in on_loop and succ[u] is not None:
            u, steps = succ[u], steps + 1
        height[v] = steps
    assert sc.heights(succ) == height
    vertices = list(itertools.product(sorted(succ), repeat=2))
    for x in vertices:
        for y in vertices:
            if sum(height[v] for v in x) == sum(height[v] for v in y):
                assert _arc(succ, x, y) == _arc(bare, x, y)
    assert sc.level_lemma_holds(succ, 2)[0]


def test_the_level_statement_fails_across_levels():
    """A check that the test above can fail: with levels ignored the two graphs differ."""
    succ = _piece(10, 3, 1, True)
    bare = sc.without_tree_arrows(succ)
    assert any(_arc(succ, (u,), (v,)) != _arc(bare, (u,), (v,)) for u in succ for v in succ)


# ---- the digit table ----

@pytest.mark.parametrize("name", list(MAPS))
def test_single_slots_are_fair_coins(name):
    a, b = MAPS[name]
    for k in range(2, 7):
        rows = [tuple((r >> i) & 1 for i in range(k)) + _word(r, k, a, b) for r in range(2 ** k)]
        for slot in range(2 * k):
            assert sum(row[slot] for row in rows) == 2 ** (k - 1)
        assert sc.single_slot_ranks(k, a, b) == [2] * (2 * k)
        assert sc.slots_are_fair_coins(k, a, b)


def _site_table(a, b):
    """Three steps, index r_i + 2 v_{i+1} at point i, rebuilt without the script."""
    t = np.zeros((4, 4, 4), dtype=np.int64)
    for r in range(8):
        word = _word(r, 3, a, b)
        t[tuple(((r >> i) & 1) + 2 * word[i] for i in range(3))] = 1
    return t


def _ranks_at_points(t):
    return [int(np.linalg.matrix_rank(np.moveaxis(t, axis, 0).reshape(t.shape[axis], -1)))
            for axis in range(t.ndim)]


def test_three_steps():
    facts = sc.three_step_spectra()
    assert all(facts["witnesses"].values())
    for name, (a, b) in MAPS.items():
        assert facts["rank_at_each_point"][name] == _ranks_at_points(_site_table(a, b))
    assert facts["rank_at_each_point"] == {"3x+1": [2, 2, 2], "3x-1": [2, 4, 2], "5x+1": [2, 3, 2]}
    assert facts["shared_bit_inside_two_wires"]
    assert facts["values"] == {"3x+1": {"lowest": 2, "highest": 2}, "3x-1": {"lowest": 2, "highest": 4},
                               "5x+1": {"lowest": 2, "highest": 3}}
    formula = facts["the_papers_formula_2^(1+w)_on_two_wires_(not_computed_from_the_table)"]
    assert formula["weight 0.5 on the middle point"] == round(2 ** 1.5, 4) == 2.8284


def test_five_x_plus_one_is_three_simple_terms():
    """r_0 = 0, r_1 = 0 | r_0 = 1 | r_0 = 0, r_1 = 1: each a product of one vector per point."""
    table = _site_table(5, 1)
    assert np.array_equal(sc.cousin_three_terms(), table)
    parts = [np.zeros((4, 4, 4), dtype=np.int64) for _ in range(3)]
    for r in range(8):
        word = _word(r, 3, 5, 1)
        index = tuple(((r >> i) & 1) + 2 * word[i] for i in range(3))
        which = 1 if r & 1 else (2 if r & 2 else 0)
        parts[which][index] = 1
    assert np.array_equal(sum(parts), table)
    for part in parts:
        assert _ranks_at_points(part) == [1, 1, 1]       # a simple term has rank 1 at every point


def test_nested_chain_ranks_at_five_steps():
    got = sc.nested_chain_ranks(5)
    assert got == {"3x+1": [2, 3, 4, 2], "3x-1": [2, 4, 5, 2], "5x+1": [2, 3, 3, 2]}
    for name, (a, b) in MAPS.items():
        for j in range(1, 5):
            # rebuild the matrix: rows by (low j digits, first j parities), columns by the rest
            rows = {}
            for r in range(32):
                word = _word(r, 5, a, b)
                left = (r % 2 ** j, word[:j])
                right = (r >> j, word[j:])
                rows.setdefault(left, set()).add(right)
            lefts = sorted(rows)
            rights = sorted({c for cols in rows.values() for c in cols})
            matrix = np.array([[1 if c in rows[row] else 0 for c in rights] for row in lefts])
            assert np.linalg.matrix_rank(matrix) == got[name][j - 1]


# ---- polynomial multiplication ----

def test_polynomial_tensor_is_multiplication_without_carries():
    facts = sc.polynomial_tensor_checks(4)
    count = 0
    for x in range(16):
        for y in range(16):
            carryless = 0
            for i in range(4):
                if (y >> i) & 1:
                    carryless ^= x << i
            assert sc.carryless_product(x, y) == carryless
            count += carryless == x * y
    assert facts == {"digits": 4, "pairs": 256, "pairs_where_no_carry_is_needed": count}
    assert count == 161


# ---- the results file ----

def test_the_checkers_can_say_no(monkeypatch):
    """Each yes/no checker is run once on something for which the answer is no."""
    path = {1: 2, 2: None}
    assert sc.level_lemma_holds(path, 1)[0]
    with monkeypatch.context() as m:
        m.setattr(sc, "heights", lambda succ: {v: 0 for v in succ})    # one level: the lemma fails
        assert not sc.level_lemma_holds(path, 1)[0]

    loop3 = {1: 2, 2: 3, 3: 1}
    assert sc.fits(loop3)
    with monkeypatch.context() as m:
        m.setattr(sc, "fitting_matrix", lambda succ: np.ones((len(succ), len(succ)), dtype=np.int64))
        assert not sc.fits(loop3)                                       # non-zero at a non-arc
    with monkeypatch.context() as m:
        m.setattr(sc, "fitting_matrix", lambda succ: np.zeros((len(succ), len(succ)), dtype=np.int64))
        assert not sc.fits(loop3)                                       # zero on the diagonal

    assert sc.shared_bit_inside_two_wires()
    with monkeypatch.context() as m:
        m.setattr(sc.to, "shared_bit", lambda points: np.zeros((2, 2, 2), dtype=np.int64))
        assert not sc.shared_bit_inside_two_wires()
    wires = sc.to.two_wires()
    with monkeypatch.context() as m:
        m.setattr(sc.to, "two_wires", lambda: np.zeros_like(wires))      # nothing to find a bit in
        assert not sc.shared_bit_inside_two_wires()

    assert sc.slots_are_fair_coins(3, 3, 1)
    unfair = np.zeros((2,) * 6, dtype=np.int64)
    unfair[0, 0, 0, 0, 0, 0] = unfair[1, 0, 0, 0, 0, 0] = 1
    unfair[0, 1, 0, 0, 0, 0] = unfair[1, 1, 0, 0, 0, 0] = 1
    unfair[0, 0, 1, 0, 0, 0] = unfair[1, 0, 1, 0, 0, 0] = 1
    unfair[0, 1, 1, 0, 0, 0] = unfair[1, 1, 1, 0, 0, 0] = 1            # the parities are always 0
    with monkeypatch.context() as m:
        m.setattr(sc.to, "bit_slot_tensor", lambda k, a, b: unfair)
        assert not sc.slots_are_fair_coins(3, 3, 1)


def test_largest_ratio_between_the_mirror_pair():
    from fractions import Fraction

    ranks = {name: [] for name in ("3x+1", "3x-1")}
    for name in ranks:
        a, b = MAPS[name]
        for j in range(1, 5):
            rows = {}
            for r in range(32):
                word = _word(r, 5, a, b)
                past = (r % (1 << j), tuple(word[:j]))
                future = (r >> j, tuple(word[j:]))
                rows.setdefault(past, set()).add(future)
            futures = sorted({f for fs in rows.values() for f in fs})
            table = np.array([[1 if f in fs else 0 for f in futures] for fs in rows.values()])
            ranks[name].append(int(np.linalg.matrix_rank(table)))
    assert ranks == {"3x+1": [2, 3, 4, 2], "3x-1": [2, 4, 5, 2]}
    largest = max(Fraction(max(p, m), min(p, m)) for p, m in zip(ranks["3x+1"], ranks["3x-1"]))
    assert largest == Fraction(4, 3) == sc.largest_mirror_ratio(sc.nested_chain_ranks(5))
    stored = json.loads(RESULTS.read_text(encoding="utf-8"))["T3_nested_chain_ranks"]
    assert stored["largest_ratio_between_the_mirror_pair"] == str(largest)


def test_results_file_matches_a_fresh_computation():
    stored = json.loads(RESULTS.read_text(encoding="utf-8"))
    for name, (a, b) in MAPS.items():
        for short in (True, False):
            key = f"{name}, {'Terras' if short else 'plain'} map"
            for size in (10, 100, 136, 208, 1000, 10000):
                found = _loops(_piece(size, a, b, short))
                row = stored["G1_pieces"][key][str(size)]
                assert row["loop_lengths"] == [len(loop) for loop in found]
                assert row["lowest_value"] == size - len(found)
                assert row["highest_value"] == size - sum(1 for loop in found if len(loop) == 2)
    fresh = json.loads(json.dumps({
        "T2": sc.three_step_spectra(), "T3": sc.nested_chain_ranks(5), "P": sc.polynomial_tensor_checks(4)}))
    assert stored["T2_three_steps"] == fresh["T2"]
    assert stored["T3_nested_chain_ranks"]["ranks_for_j_1_to_k_minus_1"] == fresh["T3"]
    assert stored["P_polynomial_multiplication"] == fresh["P"]
    assert sum(stored["G4_level_lemma_pairs_checked"].values()) == 112145
    assert len(stored["G4_level_lemma_pairs_checked"]) == 20
    assert len(stored["G2_rank_of_I_minus_A"]["rank_equals_points_minus_loops"]) == 30
    for graph in stored["G3_small_powers"].values():
        for row in graph["rows"]:
            assert row["largest_free_set"] <= row["bound_(points_minus_loops)^power"]
