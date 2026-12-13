"""Pleccative numbers (a third sign) and the Collatz map.

The claims of `docs/Explorations/Pleccative Numbers.md` are rebuilt here with small independent
helpers (names starting with an underscore use nothing from the script), and the script
`scripts/pleccative/pleccative.py` and its results file are then checked against them.
"""
from __future__ import annotations

import cmath
import importlib.util
import itertools
import json
import math
import random
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "pleccative" / "pleccative.py"
RESULTS = ROOT / "scripts" / "pleccative" / "results.json"

spec = importlib.util.spec_from_file_location("pleccative", SCRIPT)
pl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pl)

W = cmath.exp(2j * cmath.pi / 3)
PLUS, MINUS, BAR = 0, 1, 2


# ---- the meme's arithmetic, written out again ----

def _madd(x, y):
    (s, a), (t, b) = x, y
    if a == 0:
        return y if b else (0, 0)
    if b == 0:
        return x
    if s == t:
        return (s, a + b)
    if a == b:
        return (0, 0)
    return (s, a - b) if a > b else (t, b - a)


def test_meme_examples_quoted_by_the_explainers():
    # "(-3 + 5) + |4 = 2 + |4 = |2" against "-3 + (5 + |4) = -3 + 1 = -2"
    assert _madd(_madd((MINUS, 3), (PLUS, 5)), (BAR, 4)) == (BAR, 2)
    assert _madd((MINUS, 3), _madd((PLUS, 5), (BAR, 4))) == (MINUS, 2)
    # "((+5) + (-3)) + (|2) gives 0, whereas (+5) + ((-3) + (|2)) gives +4"
    assert _madd(_madd((PLUS, 5), (MINUS, 3)), (BAR, 2)) == (0, 0)
    assert _madd((PLUS, 5), _madd((MINUS, 3), (BAR, 2))) == (PLUS, 4)
    # "+5 + |2 == +3", "|5 + -2 == |3", "|2 + |3 == |5", "|3 + 5 == +2"
    assert _madd((PLUS, 5), (BAR, 2)) == (PLUS, 3)
    assert _madd((BAR, 5), (MINUS, 2)) == (BAR, 3)
    assert _madd((BAR, 2), (BAR, 3)) == (BAR, 5)
    assert _madd((BAR, 3), (PLUS, 5)) == (PLUS, 2)
    for x, y in itertools.product([(s, a) for s in range(3) for a in range(5)], repeat=2):
        assert pl.m_add(x, y) == _madd(pl.m_norm(x), pl.m_norm(y))


def test_meme_addition_fails_exactly_when_three_signs_meet():
    elems = [(0, 0)] + [(s, a) for s in range(3) for a in range(1, 6)]
    bad = 0
    for x, y, z in itertools.product(elems, repeat=3):
        same = _madd(_madd(x, y), z) == _madd(x, _madd(y, z))
        signs = {t[0] for t in (x, y, z) if t[1]}
        if len(signs) <= 2:
            assert same                      # two signs: ordinary signed arithmetic
        bad += not same
    assert bad > 0
    facts = pl.meme_arithmetic_facts(5)
    assert facts["triples_where_grouping_matters"] == bad == facts["of_which_use_all_three_signs"]
    assert facts["every_nonzero_has_exactly_two_opposites"]
    assert facts["multiplication_associative"] and facts["distributive"]
    assert facts["sign_table"] == {"+ x +": "+", "+ x -": "-", "+ x |": "|",
                                   "- x -": "|", "- x |": "+", "| x |": "-"}


# ---- the associative version: cube roots of unity ----

def _c(z):
    return z[0] + z[1] * W


def test_signs_are_the_cube_roots_of_unity():
    assert [abs(_c(u) - W ** i) < 1e-12 for i, u in enumerate(pl.SIGNS)] == [True] * 3
    assert abs(1 + W + W * W) < 1e-12
    rng = random.Random(1)
    for _ in range(300):
        x = (rng.randint(-50, 50), rng.randint(-50, 50))
        y = (rng.randint(-50, 50), rng.randint(-50, 50))
        assert abs(_c(pl.e_mul(x, y)) - _c(x) * _c(y)) < 1e-8
        assert abs(_c(pl.e_rot(x)) - W * _c(x)) < 1e-9
        assert abs(_c(pl.e_swap(x)) - _c(x).conjugate()) < 1e-9
        assert abs(abs(_c(x)) ** 2 - pl.e_norm(x)) < 1e-7
    # the meme's sign table is the multiplication table of 1, w, w^2
    for s, t in itertools.product(range(3), repeat=2):
        assert abs(W ** s * W ** t - W ** ((s + t) % 3)) < 1e-12


def test_two_sign_form_and_negatives():
    for a, b in itertools.product(range(-9, 10), repeat=2):
        p, m, bar = pl.to_triple((a, b))
        assert min(p, m, bar) == 0                     # so all three are >= 0
        assert abs(p + m * W + bar * W * W - _c((a, b))) < 1e-9
    # uniqueness: two different triples with a zero entry give different numbers
    seen = {}
    for t in itertools.product(range(7), repeat=3):
        if min(t) == 0:
            assert seen.setdefault(pl.from_triple(*t), t) == t
    # an ordinary negative number is the same amount of each of the other two signs
    assert pl.to_triple((-5, 0)) == (0, 5, 5)
    # |3 + 4 is not 1: it is 4 of the sign + and 3 of the sign |
    assert pl.to_triple(pl.e_add(pl.e_scale(3, pl.SIGNS[2]), (4, 0))) == (4, 0, 3)


def test_odd_comes_in_three_kinds():
    """Modulo 2 a number is even or congruent to exactly one sign: the odd-one-out."""
    for a, b in itertools.product(range(-9, 10), repeat=2):
        z = (a, b)
        hits = [u for u in pl.SIGNS if (a - u[0]) % 2 == 0 and (b - u[1]) % 2 == 0]
        u = pl.parity_sign(z)
        if a % 2 == 0 and b % 2 == 0:
            assert hits == [] and u is None
        else:
            assert hits == [u]
        par = [x % 2 for x in pl.to_triple(z)]
        if u is None:
            assert len(set(par)) == 1
        else:
            assert par.count(par[pl.SIGNS.index(u)]) == 1


# ---- Collatz ----

def _int_step(n, a=3, b=1):
    return n // 2 if n % 2 == 0 else (a * n + b) // 2


def _step(z, sign=1):
    """The three-sign rule, found by trying the three signs."""
    a, b = z
    if a % 2 == 0 and b % 2 == 0:
        return (a // 2, b // 2)
    for u in ((1, 0), (0, 1), (-1, -1)):
        x, y = 3 * a + sign * u[0], 3 * b + sign * u[1]
        if (a - u[0]) % 2 == 0 and (b - u[1]) % 2 == 0:
            assert x % 2 == 0 and y % 2 == 0
            return (x // 2, y // 2)
    raise AssertionError(z)


def test_meme_collatz_is_one_copy_of_3x_plus_1_and_two_of_3x_minus_1():
    for a in range(1, 400):
        three = (a * 3)
        assert _madd((PLUS, three), (PLUS, 1)) == (PLUS, 3 * a + 1)
        assert _madd((MINUS, three), (PLUS, 1)) == (MINUS, 3 * a - 1)
        assert _madd((BAR, three), (PLUS, 1)) == (BAR, 3 * a - 1)
        assert pl.m_collatz((BAR, a)) == (BAR, _int_step(a, 3, -1))
        assert pl.m_collatz((PLUS, a)) == (PLUS, _int_step(a, 3, 1))
    facts = pl.meme_collatz_facts(300)
    assert facts["sign_never_changes"] and facts["other_rays_are_3x-1"]
    assert facts["cycles_on_the_bar_ray"] == {"|5": {"returns_to_start": True, "length": 3},
                                              "|17": {"returns_to_start": True, "length": 11}}


def test_three_sign_rule_symmetries():
    rng = random.Random(2)
    for _ in range(2000):
        z = (rng.randint(-10 ** 6, 10 ** 6), rng.randint(-10 ** 6, 10 ** 6))
        assert pl.e_step(z) == _step(z)
        rot, swap, neg = pl.e_rot(z), pl.e_swap(z), pl.e_neg(z)
        assert _step(rot) == pl.e_rot(_step(z))              # a sign is a symmetry
        assert _step(swap) == pl.e_swap(_step(z))            # so is the swap of w and w^2
        assert pl.e_neg(_step(neg)) == _step(z, sign=-1)     # negation gives the 3z - u rule
        if pl.parity_sign(z) is not None:
            assert _step(neg) != pl.e_neg(_step(z))          # and is not a symmetry
    a = np.array([rng.randint(-10 ** 9, 10 ** 9) for _ in range(5000)], dtype=np.int64)
    b = np.array([rng.randint(-10 ** 9, 10 ** 9) for _ in range(5000)], dtype=np.int64)
    na, nb = pl.np_step(a, b)
    assert [(int(x), int(y)) for x, y in zip(na, nb)] == [
        _step((int(x), int(y))) for x, y in zip(a, b)]


def test_sign_lines_carry_the_integer_map_and_its_mirror():
    for u in pl.SIGNS:
        for n in range(-600, 601):
            assert _step((n * u[0], n * u[1])) == tuple(_int_step(n) * c for c in u)
        for n in range(1, 600):          # the opposite ray: 3x - 1 on the size
            image = _step((-n * u[0], -n * u[1]))
            assert image == tuple(-_int_step(n, 3, -1) * c for c in u)
    facts = pl.symmetry_facts(12, 300)
    assert facts["commutes_with_a_sign"] and facts["commutes_with_the_swap"]
    assert not facts["commutes_with_negation"]
    assert facts["points_where_negation_fails"] == facts["odd_points"]
    assert facts["sign_lines_carry_the_integer_map"] and facts["opposite_rays_carry_3x-1"]


def test_pair_form_of_the_rule():
    """A number that uses two signs keeps using those two: the rule on the pair of sizes."""
    for m, b in itertools.product(range(70), repeat=2):
        z = (-b, m - b)                               # m w + b w^2
        mm, bb = pl.pair_step(m, b)
        assert _step(z) == (-bb, mm - bb) and mm >= 0 and bb >= 0
        if m % 2 == 1 and b % 2 == 1:                 # both odd: the absent sign is added,
            assert pl.parity_sign(z) == (1, 0)        # and one + is minus one of each other sign
            assert (mm, bb) == ((3 * m - 1) // 2, (3 * b - 1) // 2)
    for n in range(1, 500):
        assert pl.pair_step(n, 0) == (_int_step(n), 0)             # an edge: 3x + 1
        assert pl.pair_step(0, n) == (0, _int_step(n))
        assert pl.pair_step(n, n) == (_int_step(n, 3, -1),) * 2    # the diagonal: 3x - 1
    facts = pl.symmetry_facts(10, 200)
    assert facts["pair_rule_matches_and_no_orbit_changes_its_two_signs"]
    assert facts["five_z_plus_u_rule_has_the_same_symmetry_and_is_5x+1_on_the_lines"]


def test_why_the_list_of_loops_is_complete():
    rng = random.Random(3)
    for _ in range(3000):
        z = (rng.randint(-10 ** 5, 10 ** 5), rng.randint(-10 ** 5, 10 ** 5))
        size = abs(_c(z))
        assert abs(_c(_step(z))) + 1 <= 1.5 * (size + 1) + 1e-6     # growth per step
        assert max(abs(z[0]), abs(z[1])) <= 2 / math.sqrt(3) * size + 1e-6
    assert pl.complete_up_to(1400, 3 * 10 ** 18) == 83
    assert pl.complete_up_to(45, 3 * 10 ** 18) == 18
    assert pl.cycle_bound(84, 53) > 1400 > pl.cycle_bound(65, 41)
    assert 3 * (3 * 10 ** 18) + 1 < 2 ** 63                         # the fast census cannot overflow


def _cycle_from(z):
    out, x = [], z
    while True:
        out.append(x)
        x = _step(x)
        if x == z:
            return out


def test_the_loops_off_the_lines():
    """Three loops written out in the note, the carry rule, and the size bound."""
    loops = {(-3, -2): (3, 2), (-5, -3): (8, 5), (-6, -1): (8, 5), (-9, -2): (19, 12),
             (-665, -584): (84, 53)}
    for start, (k, s) in loops.items():
        cyc = _cycle_from(start)
        odd = [z for z in cyc if pl.parity_sign(z) is not None]
        assert (len(cyc), len(odd)) == (k, s)
        assert not any(z[1] == 0 or z[0] == 0 or z[0] == z[1] for z in cyc)
        # 2^k / 3^s = product over the odd steps of (1 + u / (3 z))
        prod = 1
        for z in odd:
            prod *= 1 + _c(pl.parity_sign(z)) / (3 * _c(z))
        assert abs(prod - 2 ** k / 3 ** s) < 1e-9
        # so some odd element is no larger than the bound
        least = min(abs(_c(z)) for z in odd)
        assert least <= pl.cycle_bound(k, s)
        data = pl.cycle_data(cyc)
        assert data["fixed_point_formula_holds"] and data["carries_congruent_mod_gap"]
        assert data["gap"] == 2 ** k - 3 ** s
    # in two-sign form the 3-step loop is 1(-)+3(|) -> 1(-)+4(|) -> 2(-)+6(|)
    assert [pl.to_triple(z) for z in _cycle_from((-3, -2))] == [(0, 1, 3), (0, 1, 4), (0, 2, 6)]
    # the ordinary integers have no loop of these kinds: the single carry is never divisible
    for k, s in ((8, 5), (19, 12)):
        gap = abs(2 ** k - 3 ** s)
        assert not any(
            sum(3 ** (s - 1 - j) * 2 ** i for j, i in enumerate(pos)) % gap == 0
            for pos in itertools.combinations(range(k), s))
    assert pl.cycle_bound(8, 5) == pytest.approx(32.31, abs=0.01)
    assert pl.cycle_bound(19, 12) == pytest.approx(295.51, abs=0.01)
    # the gaps are the musical commas: 9/8, 256/243, the Pythagorean comma, Mercator's comma
    assert Fraction(3 ** 2, 2 ** 3) == Fraction(9, 8)
    assert Fraction(2 ** 8, 3 ** 5) == Fraction(256, 243)
    assert 3 ** 12 / 2 ** 19 == pytest.approx(1.013643, abs=1e-6)
    assert 3 ** 53 / 2 ** 84 == pytest.approx(1.002090, abs=1e-6)


def _closing_patterns_brute(k, s):
    """Every pattern (odd positions, signs) whose three carries agree modulo 2^k - 3^s."""
    gap = 2 ** k - 3 ** s
    hits = []
    for pos in itertools.combinations(range(k), s):
        weights = [3 ** (s - 1 - j) * 2 ** i for j, i in enumerate(pos)]
        for signs in itertools.product(range(3), repeat=s):
            carry = [0, 0, 0]
            for w, sign in zip(weights, signs):
                carry[sign] += w
            if (carry[0] - carry[2]) % gap == 0 and (carry[1] - carry[2]) % gap == 0:
                hits.append((pos, signs, ((carry[0] - carry[2]) // gap,
                                          (carry[1] - carry[2]) // gap)))
    return hits


def test_loops_counted_without_searching_for_them():
    """An independent count: a pattern closes exactly when the gap divides its carry."""
    expected = {(3, 2): (27, 9, 6), (5, 3): (0, 0, 0), (8, 5): (96, 12, 12), (11, 7): (33, 3, 0)}
    for (k, s), (patterns, loops, off_rays) in expected.items():
        hits = _closing_patterns_brute(k, s)
        assert len(hits) == patterns
        orbits = set()
        for pos, signs, z in hits:
            orbit, x = [], z
            for i in range(k):                       # the fixed point follows its own pattern
                u = pl.parity_sign(x)
                if i in pos:
                    assert u == pl.SIGNS[signs[pos.index(i)]]
                else:
                    assert u is None
                orbit.append(x)
                x = _step(x)
            assert x == z
            orbits.add(frozenset(orbit))
        assert len(orbits) == loops
        on_ray = sum(1 for o in orbits
                     if all(q[1] == 0 or q[0] == 0 or q[0] == q[1] for q in o))
        assert loops - on_ray == off_rays
        assert pl.closing_patterns(k, s)["agree"] == patterns
    # the meet-in-the-middle count at the Pythagorean comma: 19 rotations of each of 78 loops
    comma = pl.closing_patterns(19, 12)
    assert comma["patterns"] == math.comb(19, 12) * 3 ** 12 == 26778249108
    assert comma["agree"] == 1482 == 19 * 78


def test_exact_and_fast_census_agree():
    exact = pl.census(45, 40, 6000)
    fast = pl.census_fast(45, rows_per_chunk=60)
    assert fast["undecided"] == 0 and fast["starts"] == exact["starts"]
    assert fast["counts"]["off_line"]["left"] == exact["counts"]["off_line"]["left"]
    assert (fast["counts"]["off_line"]["cycle_off_the_lines"]
            == exact["counts"]["off_line"]["cycle_off_the_lines"])
    assert fast["counts"]["on_line"]["cycle_on_a_line"] == exact["counts"]["on_line"][
        "cycle_on_a_line"]
    assert ({tuple(c["a_point"]) for c in fast["cycles_up_to_signs_and_swap"]}
            == {tuple(c["a_point"]) for c in exact["cycles_up_to_signs_and_swap"]})
    assert exact["every_cycle_satisfies_the_carry_rule"]
    kinds = fast["kinds"]
    assert (kinds["3,2,off"]["cycles"], kinds["3,2,line"]["cycles"]) == (6, 3)
    assert (kinds["8,5,off"]["classes"], kinds["8,5,off"]["cycles"]) == (2, 12)
    assert kinds["8,5,off"]["complete"] and not kinds["19,12,off"]["complete"]
    # every word works when the gap is -1: 27 words = 9 loops of length 3
    assert kinds["3,2,off"]["words"] == 27


# ---- the three-sign Liouville function ----

def _omega(n):
    count, p = 0, 2
    while p * p <= n:
        while n % p == 0:
            n //= p
            count += 1
        p += 1
    return count + (n > 1)


def test_three_sign_liouville_small_case():
    n_max = 2 ** 12
    for name, (a, b) in {"3x+1": (3, 1), "3x-1": (3, -1)}.items():
        for k in (1, 2, 3):
            total = 0
            for n in range(1, n_max):
                x = n
                for _ in range(k):
                    x = _int_step(x, a, b)
                term = W ** (_omega(n) - _omega(x))
                if n % 2 ** k == 0:
                    assert abs(term - W ** k) < 1e-9          # exact on multiples of 2^k
                total += term
            got = pl.liouville3(12, {"3x+1": 3, "3x-1": 3, "5x+1": 1}, 7)["maps"][name][k - 1]
            assert complex(*got["mean"]) == pytest.approx(total / n_max, abs=1e-9)
            assert got["multiples_of_2^k_give_exactly_w^k"]
    table = pl.big_omega_mod3(5000)
    assert all(int(table[m]) == _omega(m) % 3 for m in range(1, 5001))


# ---- one step modulo a prime ----

def test_mod_p_sign_symmetry():
    for p in (7, 13, 19, 31):
        r = pl.cube_root_of_unity(p)
        assert r != 1 and pow(r, 3, p) == 1 and (1 + r + r * r) % p == 0
        half = pow(2, -1, p)
        k3 = np.zeros((p, p))
        for x in range(p):
            for y in [x * half % p] + [(3 * x + u) * half % p for u in (1, r, r * r % p)]:
                k3[x, y] += 0.25
        assert np.allclose(k3, pl.step_operator(p, [1, r, r * r % p]))
        rot = np.zeros((p, p))
        neg = np.zeros((p, p))
        for x in range(p):
            rot[x, r * x % p] = 1
            neg[x, -x % p] = 1
        assert np.allclose(k3 @ rot, rot @ k3)
        assert not np.allclose(k3 @ neg, neg @ k3)
        assert np.allclose(neg @ k3 @ neg, pl.step_operator(p, [1, r, r * r % p], sign=-1))


# ---- the results file ----

def test_results_file():
    data = json.loads(RESULTS.read_text(encoding="utf-8"))
    assert data["P1_meme_arithmetic"]["examples"]["|3 + 4"] == "+1"
    assert data["P2_P3_eisenstein"]["example_|3_plus_4"] == [4, 0, 3]
    assert data["P5_symmetry"]["negation_gives_the_minus_rule"]
    p1 = data["P1_meme_arithmetic"]
    assert (p1["elements"], p1["triples"], p1["triples_where_grouping_matters"],
            p1["of_which_use_all_three_signs"]) == (19, 6859, 1086, 1086)
    assert data["P4_meme_collatz"]["bar_ray_ends_in_the_loop_through"] == {
        "1": 2923, "5": 2909, "17": 3168}
    box = data["P5_census_box"]
    assert box["starts"] == 121 * 121 - 1 and box["undecided"] == 0
    assert box["fraction_of_all_starts_that_left"] == pytest.approx(0.8667, abs=1e-4)
    off = box["counts"]["off_line"]
    assert off["left"] / (off["left"] + off["cycle_off_the_lines"]) == pytest.approx(
        0.8885, abs=1e-4)
    est = data["P5_estimates"]
    assert {k: round(v["three_signs"], 1) for k, v in est.items() if k != "485,306"} == {
        "3,2": 9.0, "5,3": 2.2, "8,5": 10.1, "11,7": 3.4, "13,8": 0.2, "19,12": 27.5,
        "27,17": 1.6, "46,29": 0.9, "65,41": 1.3, "84,53": 13.3}
    assert {k: round(v["integers"], 2) for k, v in est.items() if k != "485,306"} == {
        "3,2": 1.0, "5,3": 0.4, "8,5": 0.54, "11,7": 0.22, "13,8": 0.06, "19,12": 0.37,
        "27,17": 0.06, "46,29": 0.02, "65,41": 0.01, "84,53": 0.03}
    assert est["485,306"]["three_signs"] == pytest.approx(3.66e-6, rel=0.01)
    assert data["P5_integer_patterns_that_close"] == {"8,5": 0, "19,12": 0}
    closing = data["P5_closing_patterns"]
    assert (closing["8,5"]["agree"], closing["11,7"]["agree"],
            closing["19,12"]["agree"]) == (96, 33, 1482)
    assert closing["19,12 modulo 23"]["agree"] == 50638971
    assert closing["19,12 modulo 311"]["agree"] == 271890
    assert closing["19,12"]["expected_if_uniform"] == pytest.approx(523.4, abs=0.1)
    chance = data["P5_chance_at_the_pythagorean_comma"]
    assert chance["families_found"] == 13
    assert chance["families_expected"] == pytest.approx(4.59, abs=0.01)
    tail = 1 - sum(math.exp(-4.5909) * 4.5909 ** i / math.factorial(i) for i in range(13))
    assert chance["chance_of_that_many_or_more"] == pytest.approx(tail, rel=0.01)
    assert 5e-4 < chance["chance_of_that_many_or_more"] < 2e-3
    c = data["P5_census"]
    assert c["radius"] >= 400 and c["undecided"] == 0
    if c["radius"] == 1400:
        assert c["starts"] == 7110108
        assert c["counts"] == {"on_line": {"left": 0, "cycle_on_a_line": 8400},
                               "off_line": {"left": 7053288, "cycle_off_the_lines": 48420}}
        assert c["every_cycle_with_at_most_this_many_steps_is_listed"] == 83
        assert c["kinds"]["84,53,off"]["cycles"] == 6 and not c["kinds"]["84,53,off"]["complete"]
        assert set(c["kinds_checked_and_empty"]) == {"5,3", "13,8", "27,17", "46,29", "65,41"}
    assert c["every_cycle_with_at_most_this_many_steps_is_listed"] == pl.complete_up_to(
        c["radius"], c["left_means_a_coordinate_above"])
    assert {"5,3", "13,8", "27,17"} <= set(c["kinds_checked_and_empty"])
    exact = data["P5_census_exact"]
    assert exact["counts"]["off_line"] == {"left": 11184, "cycle_off_the_lines": 1512}
    assert exact["undecided"] == 0
    assert c["every_cycle_satisfies_the_carry_rule"]
    kinds = c["kinds"]
    assert {k: (v["classes"], v["cycles"]) for k, v in kinds.items() if v["complete"]
            and v["steps"] <= 19} == {
        "1,1,line": (1, 3), "2,1,line": (1, 3), "3,2,off": (1, 6), "3,2,line": (1, 3),
        "8,5,off": (2, 12), "11,7,line": (1, 3), "19,12,off": (13, 78)}
    # every loop off the lines has (steps, odd steps) among the convergents of log 3 / log 2
    convergents = {(1, 1), (2, 1), (3, 2), (8, 5), (19, 12), (65, 41), (84, 53), (485, 306)}
    for cyc in c["cycles_up_to_signs_and_swap"]:
        if not cyc["on_a_sign_line"]:
            assert (cyc["steps"], cyc["odd_steps"]) in convergents
        assert math.sqrt(cyc["least_norm"]) <= pl.cycle_bound(cyc["steps"], cyc["odd_steps"]) + 1
    d = data["P5_drift"]
    assert d["even_right_after_an_odd_step"] == pytest.approx(0.25, abs=0.005)
    assert d["mean_growth_of_log_size_per_step"] == pytest.approx(
        0.75 * math.log(1.5) - 0.25 * math.log(2), abs=0.002)
    for name, rows in data["P6_liouville3"]["maps"].items():
        for row in rows:
            assert row["distance"] < 0.003 and row["multiples_of_2^k_give_exactly_w^k"]
    trend = data["P6_liouville3"]["trend"]
    means = [row["mean_of_L3"] for row in trend]
    assert means == sorted(means, reverse=True) and means[-1] > 0.02       # slow decay
    assert all(1.4 < row["mean_of_L3_times_log_N_to_1.5"] < 1.8 for row in trend)
    assert trend[-1]["distance_times_sqrt_N"] > 2 * trend[0]["distance_times_sqrt_N"]
    m = data["P7_mod_p"]
    assert m["integer_has_modulus_one_half_whenever_3_has_even_order"]
    assert m["primes_where_three_sign_has_modulus_one_half"] == 0
    assert (m["primes"], m["primes_where_3_has_even_order"],
            m["primes_where_integer_has_modulus_one_half"],
            m["primes_where_mirror_has_modulus_one_half"]) == (37, 31, 31, 31)
    assert (m["primes_where_5_has_even_order"],
            m["primes_where_cousin_has_modulus_one_half"]) == (25, 2)
    assert m["primes_with_three_sign_modulus_one_quarter"] == [37, 43]
    assert m["median_second_modulus_three_sign"] == pytest.approx(0.481, abs=0.001)
    assert m["median_second_modulus_integer"] == pytest.approx(0.699, abs=0.001)
    assert m["three_sign_operator_commutes_with_w"] and m["negation_exchanges_plus_and_minus_rules"]
    assert m["integer_operator_never_commutes_with_negation"]
