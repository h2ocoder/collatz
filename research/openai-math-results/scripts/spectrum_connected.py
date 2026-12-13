"""Vrana and Zuiddam, "The asymptotic spectrum of tensors is connected" (arXiv:2611.34664v1,
25 November 2026), read against the Collatz graph and the digit tensor.

Note: research/openai-math-results/The Connected Spectrum.md

The paper studies "spectral points": ways of giving every object of a family a non-negative
number so that (1) two objects side by side get the sum, (2) the product of two objects gets
the product, (3) an object that can be turned into another never gets more, and (4) m loose
points get m.  It proves that the set of all such rules is in one piece.  Its Section 7.2
covers finite directed graphs, and a finite piece of the Collatz graph is one.  This script
checks what those rules can see of such a piece.

Conventions of the paper's Section 7.2, used below.

- A directed graph has arcs (u, v) with u != v.  A fixed point of a map gives no arc.
- In the n-th power, (x, y) is an arc when x != y and every coordinate is equal or an arc.
- s <= t when some map of the vertices sends every non-arc of s to a non-arc of t.
- Q(s) is the largest set of vertices no two of which are joined by an arc (either way).
  R(s) is the smallest number of groups covering the vertices, where inside a group every
  two vertices are joined both ways.

Parts.

G1  The pieces {1..N} of 3x + 1, 3x - 1 and 5x + 1, in both conventions (the Terras map
    that halves straight after an odd step, and the plain map), with their loops.
G2  The rank of I - A, with A the arrow matrix, is N minus the number of loops (length two
    or more).  Checked modulo 2 and modulo a large prime.  This is the bound Q(s^n) <=
    (N - loops)^n: the rows of I - A "fit" the graph in the sense of Haemers' bound.
G3  Small powers by exhaustive search: the largest arc-free set in s^n against the bounds
    (N - loops)^n from above and, from below, the largest level of the graph with one point
    cut out of each loop.
G4  The lemma behind "the trees are erased": inside one level of total height, the n-th power
    of the graph and of the graph with its tree arrows deleted have the same arcs.
T1  The digit tensor: every single-slot flattening rank is 2, for all three maps.
T2  Three steps with each parity on its digit: 3x + 1 is one shared bit, 3x - 1 is two wires,
    5x + 1 is a sum of three simple terms.
T3  The nested family "first j digits and parities | the rest" (a non-crossing family whose
    tree is a path): its flattening ranks for the three maps.
P   Polynomial multiplication is multiplication with the carries deleted.

Run:  python research/openai-math-results/scripts/spectrum_connected.py
"""

from __future__ import annotations

import itertools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import tensor_orbits as to

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"

MAPS = {"3x+1": (3, 1), "3x-1": (3, -1), "5x+1": (5, 1)}
PIECE_SIZES = (10, 100, 136, 208, 1000, 10000)
RANK_SIZES = (10, 100, 136, 208, 300)
PRIMES = (2, 1_000_003)
K_SINGLE = 7
K_CHAIN = 5

# the loops of the three maps on the positive whole numbers, as known (smallest element first)
KNOWN_LOOPS = {
    ("3x+1", True): [[1, 2]],
    ("3x-1", True): [[5, 7, 10], [17, 25, 37, 55, 82, 41, 61, 91, 136, 68, 34]],
    ("5x+1", True): [[1, 3, 8, 4, 2], [13, 33, 83, 208, 104, 52, 26], [17, 43, 108, 54, 27, 68, 34]],
    ("3x+1", False): [[1, 4, 2]],
    ("3x-1", False): [[1, 2], [5, 14, 7, 20, 10],
                      [17, 50, 25, 74, 37, 110, 55, 164, 82, 41, 122, 61, 182, 91, 272, 136, 68, 34]],
    ("5x+1", False): [[1, 6, 3, 16, 8, 4, 2], [13, 66, 33, 166, 83, 416, 208, 104, 52, 26],
                      [17, 86, 43, 216, 108, 54, 27, 136, 68, 34]],
}


# ---------------------------------------------------------------------------------------------
# G1: pieces of the graph of a map, and their loops
# ---------------------------------------------------------------------------------------------

def step(n: int, a: int, b: int, short: bool = True) -> int:
    """One step.  short=True halves straight after an odd step (the Terras form)."""
    if n % 2 == 0:
        return n // 2
    return (a * n + b) // 2 if short else a * n + b


def piece(size: int, a: int, b: int, short: bool = True) -> dict[int, int | None]:
    """The graph on 1..size: n points to its image when that is another number of the piece."""
    succ: dict[int, int | None] = {}
    for n in range(1, size + 1):
        m = step(n, a, b, short)
        succ[n] = m if (1 <= m <= size and m != n) else None
    return succ


def loops(succ: dict[int, int | None]) -> list[list[int]]:
    """The loops of length two or more, each rotated to start at its smallest element."""
    state: dict[int, int] = {}
    found = []
    for start in succ:
        if state.get(start):
            continue
        path = []
        v: int | None = start
        while v is not None and not state.get(v):
            state[v] = 1
            path.append(v)
            v = succ[v]
        if v is not None and state[v] == 1:
            loop = path[path.index(v):]
            turn = loop.index(min(loop))
            found.append(loop[turn:] + loop[:turn])
        for u in path:
            state[u] = 2
    return sorted(found)


def interval(succ: dict[int, int | None]) -> dict:
    """What every spectral point of Section 7.2 must give this piece (see the note for proofs).

    N - loops <= f(piece) <= N - (loops of length two).  The top end is reached; the bottom
    end is reached if the paper's Corollary 7.9 holds (not checked here).
    """
    found = loops(succ)
    two = sum(1 for loop in found if len(loop) == 2)
    return {"points": len(succ), "loops": len(found), "loops_of_length_two": two,
            "loop_lengths": [len(loop) for loop in found],
            "lowest_value": len(succ) - len(found), "highest_value": len(succ) - two}


def without_tree_arrows(succ: dict[int, int | None]) -> dict[int, int | None]:
    """The same points, keeping only the arrows that lie on a loop."""
    on_loop = {v for loop in loops(succ) for v in loop}
    return {v: (w if v in on_loop else None) for v, w in succ.items()}


def heights(succ: dict[int, int | None]) -> dict[int, int]:
    """Arrows from each point to the first point that is on a loop or has no arrow out."""
    on_loop = {v for loop in loops(succ) for v in loop}
    out: dict[int, int] = {}
    for start in succ:
        path = []
        v = start
        while v not in out and v not in on_loop and succ[v] is not None:
            path.append(v)
            v = succ[v]
        base = out.get(v, 0)
        for i, u in enumerate(reversed(path), start=1):
            out[u] = base + i
        out.setdefault(v, 0)
    return out


# ---------------------------------------------------------------------------------------------
# G2: the rank of I - A
# ---------------------------------------------------------------------------------------------

def fitting_matrix(succ: dict[int, int | None]) -> np.ndarray:
    """Row u is 1 at u and -1 at the image of u.  It is zero wherever (u, v) is a non-arc."""
    order = {v: i for i, v in enumerate(sorted(succ))}
    m = np.zeros((len(order), len(order)), dtype=np.int64)
    for v, w in succ.items():
        m[order[v], order[v]] = 1
        if w is not None:
            m[order[v], order[w]] = -1
    return m


def rank_mod(matrix: np.ndarray, p: int) -> int:
    """Rank over the field of whole numbers modulo the prime p, by elimination."""
    m = matrix.astype(np.int64) % p
    rank = 0
    rows, cols = m.shape
    for col in range(cols):
        pivots = np.nonzero(m[rank:, col])[0]
        if pivots.size == 0:
            continue
        pivot = rank + int(pivots[0])
        if pivot != rank:
            m[[rank, pivot]] = m[[pivot, rank]]
        m[rank] = (m[rank] * pow(int(m[rank, col]), -1, p)) % p
        others = np.nonzero(m[:, col])[0]
        for r in others:
            if r != rank:
                m[r] = (m[r] - m[r, col] * m[rank]) % p
        rank += 1
        if rank == rows:
            break
    return rank


def fits(succ: dict[int, int | None]) -> bool:
    """Is the fitting matrix non-zero on the diagonal and zero at every non-arc?"""
    order = sorted(succ)
    m = fitting_matrix(succ)
    for i, u in enumerate(order):
        if m[i, i] == 0:
            return False
        for j, v in enumerate(order):
            if u != v and succ[u] != v and m[i, j] != 0:
                return False
    return True


# ---------------------------------------------------------------------------------------------
# G3: small powers by exhaustive search
# ---------------------------------------------------------------------------------------------

def power_vertices(succ: dict[int, int | None], n: int) -> list[tuple[int, ...]]:
    return list(itertools.product(sorted(succ), repeat=n))


def is_arc(succ: dict[int, int | None], x: tuple[int, ...], y: tuple[int, ...]) -> bool:
    """Is (x, y) an arc of the power: x != y and every coordinate is equal or an arc."""
    return x != y and all(xi == yi or succ[xi] == yi for xi, yi in zip(x, y))


def joined_masks(succ: dict[int, int | None], vertices: list[tuple[int, ...]]) -> list[int]:
    """For each vertex, the bit mask of the vertices joined to it by an arc in either direction."""
    masks = [0] * len(vertices)
    for i, x in enumerate(vertices):
        for j in range(i + 1, len(vertices)):
            y = vertices[j]
            if is_arc(succ, x, y) or is_arc(succ, y, x):
                masks[i] |= 1 << j
                masks[j] |= 1 << i
    return masks


def largest_free_set(masks: list[int]) -> int:
    """The largest set of vertices no two of which are joined (exact, branch and bound)."""
    best = 0

    def search(cand: int, size: int) -> None:
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        pick, pick_degree = -1, 0
        rest = cand
        while rest:
            v = (rest & -rest).bit_length() - 1
            rest &= rest - 1
            degree = (masks[v] & cand).bit_count()
            if degree > pick_degree:
                pick, pick_degree = v, degree
        if pick < 0:                       # nothing left is joined to anything left
            best = max(best, size + cand.bit_count())
            return
        search(cand & ~masks[pick] & ~(1 << pick), size + 1)
        search(cand & ~(1 << pick), size)

    search((1 << len(masks)) - 1, 0)
    return best


def largest_level(succ: dict[int, int | None], n: int) -> int:
    """The largest set of vertices of the n-th power with the same total height."""
    h = heights(succ)
    counts: dict[int, int] = {}
    for x in power_vertices(succ, n):
        total = sum(h[v] for v in x)
        counts[total] = counts.get(total, 0) + 1
    return max(counts.values())


def cut_loops(succ: dict[int, int | None]) -> dict[int, int | None]:
    """Remove the smallest point of each loop.  What is left has no loop."""
    gone = {min(loop) for loop in loops(succ)}
    return {v: (w if w not in gone else None) for v, w in succ.items() if v not in gone}


def floor_from_levels(succ: dict[int, int | None], n: int) -> int:
    """A set of this size in the n-th power is arrow-free: the largest level of the graph with
    its loops cut.  It is at least (N - c)^n / (n h' + 1), h' the largest height after cutting."""
    cut = cut_loops(succ)
    assert not loops(cut)
    floor = largest_level(cut, n)
    tallest = max(heights(cut).values())
    assert floor * (n * tallest + 1) >= len(cut) ** n
    return floor


SMALL_GRAPHS = {
    # name: (arrows, powers to search)
    "loop of 3": ({1: 2, 2: 3, 3: 1}, (1, 2, 3)),
    "loop of 4": ({1: 2, 2: 3, 3: 4, 4: 1}, (1, 2)),
    "loop of 5": ({1: 2, 2: 3, 3: 4, 4: 5, 5: 1}, (1, 2)),
    "loop of 2": ({1: 2, 2: 1}, (1, 2, 3)),
    "path of 3": ({1: 2, 2: 3, 3: None}, (1, 2, 3)),
    "star into one point": ({1: 4, 2: 4, 3: 4, 4: None}, (1, 2)),
    "loop of 3 with a tail": ({1: 2, 2: 3, 3: 1, 4: 1}, (1, 2)),
    "loop of 2 with a tail": ({1: 2, 2: 1, 3: 1, 4: 3}, (1, 2)),
    "3x+1 on 1..6": (None, (1, 2)),
    "3x-1 on 1..10": (None, (1,)),
}


def small_power_checks() -> dict:
    out = {}
    for name, (arrows, powers) in SMALL_GRAPHS.items():
        if arrows is None:
            which, size = name.split(" on 1..")
            arrows = piece(int(size), *MAPS[which])
        facts = interval(arrows)
        base = facts["lowest_value"]
        rows = []
        for n in powers:
            vertices = power_vertices(arrows, n)
            q = largest_free_set(joined_masks(arrows, vertices))
            floor = floor_from_levels(arrows, n)
            assert floor <= q <= base ** n, (name, n, floor, q, base)
            rows.append({"power": n, "vertices": len(vertices), "largest_free_set": q,
                         "bound_(points_minus_loops)^power": base ** n,
                         "largest_level_after_cutting_the_loops": floor})
        out[name] = {"points": facts["points"], "loops": facts["loops"], "rows": rows}
    return out


# ---------------------------------------------------------------------------------------------
# G4: inside one level, the tree arrows do nothing
# ---------------------------------------------------------------------------------------------

def level_lemma_holds(succ: dict[int, int | None], n: int) -> tuple[bool, int]:
    """Among vertices of the n-th power with equal total height: arcs of the graph = arcs of
    the graph with its tree arrows deleted.  Returns (holds, ordered pairs checked)."""
    bare = without_tree_arrows(succ)
    h = heights(succ)
    levels: dict[int, list[tuple[int, ...]]] = {}
    for x in power_vertices(succ, n):
        levels.setdefault(sum(h[v] for v in x), []).append(x)
    checked = 0
    for members in levels.values():
        for x in members:
            for y in members:
                checked += 1
                if is_arc(succ, x, y) != is_arc(bare, x, y):
                    return False, checked
    return True, checked


# ---------------------------------------------------------------------------------------------
# T: the digit tensor
# ---------------------------------------------------------------------------------------------

def single_slot_ranks(k: int, a: int, b: int) -> list[int]:
    t = to.bit_slot_tensor(k, a, b)
    return [to.flattening_rank(t, (axis,)) for axis in range(t.ndim)]


def slots_are_fair_coins(k: int, a: int, b: int) -> bool:
    """Over the 2^k residues, is every digit and every parity 0 exactly half the time?"""
    t = to.bit_slot_tensor(k, a, b)
    half = 2 ** (k - 1)
    for axis in range(t.ndim):
        counts = np.moveaxis(t, axis, 0).reshape(2, -1).sum(axis=1)
        if list(counts) != [half, half]:
            return False
    return True


def shared_bit_inside_two_wires() -> bool:
    """Keeping a = c at the middle point of the two wires leaves one bit shared by all three."""
    keep = to.columns((2, 4), {0: (1, 0), 3: (0, 1)})
    eye = np.eye(2, dtype=np.int64)
    return bool(np.array_equal(to.apply_at_axes(to.two_wires(), (eye, keep, eye)),
                               to.shared_bit(3)))


def unit(index: int, size: int = 4) -> np.ndarray:
    v = np.zeros(size, dtype=np.int64)
    v[index] = 1
    return v


def simple_term(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    return np.einsum("i,j,k->ijk", x, y, z)


def cousin_three_terms() -> np.ndarray:
    """Three steps of 5x + 1 as a sum of three simple terms (found by the reviewer).

    Site index r_i + 2 v_{i+1}.  The terms: r_0 = 0 and r_1 = 0; r_0 = 1; r_0 = 0 and r_1 = 1.
    """
    e, f, g = unit, unit, unit
    return (simple_term(e(0), f(0), g(0) + g(3))
            + simple_term(e(3), f(1) + f(2), g(0) + g(3))
            + simple_term(e(0), f(3), g(1) + g(2)))


def three_step_spectra() -> dict:
    """Three steps, each parity grouped with its digit: a table on three points.

    For such a table every rule gives at least 2 when it contains a shared bit, at most the
    number of simple terms it is a sum of, and the flattening ranks are themselves rules.  So
    the smallest value is 2 when some point has rank 2, and the largest value is the largest
    rank at a point when the table is a sum of that many simple terms.
    """
    witnesses = {name: bool(np.array_equal(to.apply_at_axes(source, maps), target))
                 for name, (source, maps, target) in to.price_case_witnesses().items()}
    ranks = {name: to.one_site_ranks(to.site_tensor(3, a, b)) for name, (a, b) in MAPS.items()}
    wires = to.two_wires()
    cousin_ok = bool(np.array_equal(cousin_three_terms(), to.site_tensor(3, 5, 1)))
    # the number of simple terms each table is a sum of
    terms = {
        # equivalent to one shared bit, which is a sum of two simple terms
        "3x+1": 2 if witnesses["3x+1_to_one_shared_bit"] and witnesses["one_shared_bit_to_3x+1"] else None,
        # equivalent to two wires, which has four entries
        "3x-1": int(wires.sum()) if witnesses["3x-1_to_two_wires"] and witnesses["two_wires_to_3x-1"] else None,
        "5x+1": 3 if cousin_ok else None,
    }
    contains_shared_bit = {
        "3x+1": witnesses["3x+1_to_one_shared_bit"],
        "3x-1": witnesses["3x-1_to_two_wires"] and shared_bit_inside_two_wires(),
        "5x+1": witnesses["5x+1_to_one_shared_bit"],
    }
    values = {}
    for name in MAPS:
        assert contains_shared_bit[name] and min(ranks[name]) == 2, name
        assert terms[name] == max(ranks[name]), (name, terms[name], ranks[name])
        values[name] = {"lowest": min(ranks[name]), "highest": max(ranks[name])}
    return {
        "witnesses": witnesses,
        "rank_at_each_point": ranks,
        "two_wires_rank_at_each_point": to.one_site_ranks(wires),
        "two_wires_has_four_entries": int(wires.sum()),
        "shared_bit_inside_two_wires": shared_bit_inside_two_wires(),
        "5x+1_is_a_sum_of_three_simple_terms": cousin_ok,
        "values": values,
        "the_papers_formula_2^(1+w)_on_two_wires_(not_computed_from_the_table)": {
            f"weight {w} on the middle point": round(2 ** (1 + w), 4) for w in (0, 0.25, 0.5, 0.75, 1)},
    }


def nested_chain_ranks(k: int) -> dict:
    """Ranks across the cuts 'first j digits and first j parities | the rest', j = 1..k-1.

    These cuts are nested, so they form a non-crossing family; its tree is a path."""
    out = {}
    for name, (a, b) in MAPS.items():
        t = to.bit_slot_tensor(k, a, b)
        out[name] = [to.flattening_rank(t, tuple(range(j)) + tuple(range(k, k + j)))
                     for j in range(1, k)]
    return out


def largest_mirror_ratio(ranks: dict[str, list[int]]) -> Fraction:
    """The largest ratio, over the nested cuts, of the ranks of 3x + 1 and 3x - 1."""
    return max(Fraction(max(p, m), min(p, m)) for p, m in zip(ranks["3x+1"], ranks["3x-1"]))


# ---------------------------------------------------------------------------------------------
# P: polynomial multiplication is multiplication without carries
# ---------------------------------------------------------------------------------------------

def polynomial_tensor(m: int, n: int) -> np.ndarray:
    """P_{m,n} of the paper: ones at (u, v, u + v - 1), written here with indices from 0."""
    t = np.zeros((m, n, m + n - 1), dtype=np.int64)
    for u in range(m):
        for v in range(n):
            t[u, v, u + v] = 1
    return t


def carryless_product(x: int, y: int) -> int:
    out = 0
    while y:
        if y & 1:
            out ^= x
        x <<= 1
        y >>= 1
    return out


def polynomial_tensor_checks(k: int) -> dict:
    """Feed the binary digits of x and y into P_{k,k}; read the result modulo 2."""
    t = polynomial_tensor(k, k)
    same = 0
    for x in range(2 ** k):
        for y in range(2 ** k):
            dx = np.array([(x >> i) & 1 for i in range(k)], dtype=np.int64)
            dy = np.array([(y >> i) & 1 for i in range(k)], dtype=np.int64)
            columns = np.einsum("uvw,u,v->w", t, dx, dy)
            # each entry counts the digit products landing in that column
            assert sum(int(c) << i for i, c in enumerate(columns)) == x * y
            # read modulo 2, with nothing carried, it is the carry-less product
            assert sum((int(c) % 2) << i for i, c in enumerate(columns)) == carryless_product(x, y)
            same += int(carryless_product(x, y) == x * y)
    return {"digits": k, "pairs": 4 ** k, "pairs_where_no_carry_is_needed": same}


# ---------------------------------------------------------------------------------------------

def main() -> None:
    out: dict = {"paper": "arXiv:2611.34664v1"}

    # G1
    g1: dict = {}
    for (name, short), known in KNOWN_LOOPS.items():
        a, b = MAPS[name]
        key = f"{name}, {'Terras' if short else 'plain'} map"
        g1[key] = {}
        for size in PIECE_SIZES:
            succ = piece(size, a, b, short)
            facts = interval(succ)
            expected = sorted(loop for loop in known if max(loop) <= size)
            assert loops(succ) == expected, (key, size, loops(succ))
            g1[key][str(size)] = facts
    out["G1_pieces"] = g1
    terras_1000 = {name: g1[f"{name}, Terras map"]["1000"] for name in MAPS}
    assert [(v["lowest_value"], v["highest_value"]) for v in terras_1000.values()] == [
        (999, 999), (998, 1000), (997, 1000)]

    # G2
    g2 = {}
    for (name, short) in KNOWN_LOOPS:
        a, b = MAPS[name]
        for size in RANK_SIZES:
            succ = piece(size, a, b, short)
            assert fits(succ)
            expected = size - len(loops(succ))
            ranks = [rank_mod(fitting_matrix(succ), p) for p in PRIMES]
            assert ranks == [expected] * len(PRIMES), (name, short, size, ranks, expected)
            g2[f"{name}, {'Terras' if short else 'plain'}, {size}"] = expected
    out["G2_rank_of_I_minus_A"] = {"primes": list(PRIMES), "rank_equals_points_minus_loops": g2}

    # G3
    out["G3_small_powers"] = small_power_checks()
    triangle = [row["largest_free_set"] for row in out["G3_small_powers"]["loop of 3"]["rows"]]
    assert triangle[0] == 1 and all(q <= 2 ** n for n, q in enumerate(triangle, start=1))

    # G4
    g4 = {}
    for name, (a, b) in MAPS.items():
        for short in (True, False):
            for size, n in ((12, 2), (6, 3)):
                holds, checked = level_lemma_holds(piece(size, a, b, short), n)
                assert holds, (name, short, size, n)
                g4[f"{name}, {'Terras' if short else 'plain'}, 1..{size}, power {n}"] = checked
    for name, (arrows, _) in SMALL_GRAPHS.items():
        if arrows is not None:
            holds, checked = level_lemma_holds(arrows, 3)
            assert holds, name
            g4[f"{name}, power 3"] = checked
    out["G4_level_lemma_pairs_checked"] = g4

    # T1
    t1 = {}
    for name, (a, b) in MAPS.items():
        for k in range(2, K_SINGLE + 1):
            assert single_slot_ranks(k, a, b) == [2] * (2 * k), (name, k)
            assert slots_are_fair_coins(k, a, b), (name, k)
        t1[name] = f"all single-slot ranks are 2 and every slot is a fair coin, k = 2..{K_SINGLE}"
    out["T1_single_slots"] = t1

    # T2
    t2 = three_step_spectra()
    assert all(t2["witnesses"].values())
    assert t2["rank_at_each_point"] == {"3x+1": [2, 2, 2], "3x-1": [2, 4, 2], "5x+1": [2, 3, 2]}
    assert t2["two_wires_rank_at_each_point"] == [2, 4, 2] and t2["two_wires_has_four_entries"] == 4
    assert t2["shared_bit_inside_two_wires"] and t2["5x+1_is_a_sum_of_three_simple_terms"]
    assert t2["values"] == {"3x+1": {"lowest": 2, "highest": 2}, "3x-1": {"lowest": 2, "highest": 4},
                            "5x+1": {"lowest": 2, "highest": 3}}
    out["T2_three_steps"] = t2

    # T3
    t3 = nested_chain_ranks(K_CHAIN)
    assert all(abs(p - m) <= 1 for p, m in zip(t3["3x+1"], t3["3x-1"]))
    ratio = largest_mirror_ratio(t3)
    assert ratio == Fraction(4, 3)
    out["T3_nested_chain_ranks"] = {"k": K_CHAIN, "ranks_for_j_1_to_k_minus_1": t3,
                                    "largest_ratio_between_the_mirror_pair": str(ratio)}

    # P
    out["P_polynomial_multiplication"] = polynomial_tensor_checks(4)

    RESULTS.mkdir(exist_ok=True)
    path = RESULTS / "spectrum_connected.json"
    path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"all checks passed; wrote {path.name}")
    for name, facts in terras_1000.items():
        print(f"  {name} on 1..1000 (Terras): loops {facts['loop_lengths']}, "
              f"values from {facts['lowest_value']} to {facts['highest_value']}")
    print("  loop of 3, largest arc-free set in powers 1, 2, 3:", triangle)
    print("  nested chain ranks, k = 5:", t3)


if __name__ == "__main__":
    main()
