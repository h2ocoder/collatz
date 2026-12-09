"""Numerical cross-checks of lean/CollatzHopf/Collatz/Verify.lean.

That file proves, by kernel computation, that every positive integer below 2^20 reaches 1
under the Terras map, and reads off that a nontrivial positive cycle has no element below
2^20, at least 2966 odd steps and at least 4701 steps.  The Lean kernel is what makes those
theorems true.  The tests here guard the numbers and the programs instead:

* the constants (fuel 328, S = 2966, kOf S = 4701) are recomputed exactly and shown to be the
  least values that work;
* the Boolean programs of `Collatz.Verify` are transcribed line by line (`lane_step`,
  `lane_run`, `chunk_check`, `arith_from`, ...) and compared with the plain definitions,
  on inputs where they must answer `True` and on inputs where they must answer `False`;
* the statements of the soundness lemmas (`land_split`, `laneStep_pack`, `lanesBelow_sound`,
  `drops_of_mod_four_ne_three`) are tested on random data, together with an example showing
  that each hypothesis is needed.

Nothing is sampled: the scans below visit every integer below 2^20 (the whole file runs in
about fifteen seconds).  The definitions are independent of the `collatz` package.
"""

import random
from functools import lru_cache

import pytest

M = 2 ** 20        # the verified range of Verify.lean
S = 2966           # nontrivial_cycle_odds_ge_2966
K_OF_S = 4701      # kOf_2966, nontrivial_cycle_period_ge_4701
WIDTH = 40         # bits per lane (Verify.block)
LANES = 16384      # lanes per block
BLOCK = 65536      # integers per block
BLOCKS = 16
FUEL = 328         # Terras steps per block


# --- plain definitions --------------------------------------------------------------

def T(n):
    """Terras map (PoSW.T; SmallCycles.stepN on the natural numbers)."""
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def iterate(k, n):
    for _ in range(k):
        n = T(n)
    return n


def k_of(s):
    """Collatz.kOf = Nat.clog 2 (3^s): the least k with 3^s <= 2^k, by direct search."""
    k = 0
    while 2 ** k < 3 ** s:
        k += 1
    return k


def k_of_fast(s):
    """The same number from the bit length, checked against the defining property."""
    p = 3 ** s
    k = p.bit_length() if s > 0 else 0
    assert p <= 2 ** k and (k == 0 or 2 ** (k - 1) < p)
    return k


def first_failing_s(m, cap=10 ** 5):
    """The least s >= 1 with not (3 m + 1)^s < 2^kOf(s) * m^s."""
    a = b = 1
    for s in range(1, cap):
        a *= 3 * m + 1
        b *= m
        if not a < 2 ** k_of_fast(s) * b:
            return s
    raise AssertionError("no failure below the cap")


# --- the Lean programs of Collatz.Verify, transcribed ---------------------------------

def pack(w, xs):
    """Verify.pack: base-2^w digits, lowest first."""
    out = 0
    for x in reversed(xs):
        out = x + 2 ** w * out
    return out


def unpack(w, n, x):
    """The n lowest lanes of x (the inverse of pack when every entry is below 2^w).
    Read off the binary expansion: shifting a long number once per lane is too slow."""
    bits = format(x, "b").zfill(w * n)
    end = len(bits)
    return [int(bits[end - w * (i + 1):end - w * i], 2) for i in range(n)]


def repunit(w, n):
    return (2 ** (w * n) - 1) // (2 ** w - 1)


def ramp(w, n):
    return (n * 2 ** (w * n) - 2 ** w * repunit(w, n)) // (2 ** w - 1)


def lane_step(w, u, x):
    return (x + (x & u) + 2 * (x & ((x & u) * (2 ** w - 1)))) // 2


def lanes_below(u, k, x):
    return (x & (u * (2 ** k - 1))) == x


def lane_run(w, u, fuel, x):
    for _ in range(fuel):
        if not lanes_below(u, w - 2, x):
            return False
        x = lane_step(w, u, x)
    return lanes_below(u, 2, x)


def chunk_check(w, n, fuel, lo):
    u = repunit(w, n)
    return lo + 4 * n <= 2 ** w and lane_run(w, u, fuel, (lo + 3) * u + 4 * ramp(w, n))


def block(c, fuel=FUEL, width=WIDTH):
    return chunk_check(width, LANES, fuel, c * BLOCK)


def next_k(s, k):
    return k + 2 if 2 ** (k + 1) < 3 ** (s + 1) else k + 1


def arith_from(m, fuel, s, k):
    for _ in range(fuel):
        k = next_k(s, k)
        s += 1
        if not 2 ** k < 2 * 3 ** s:
            return False
        if not (3 * m + 1) ** s < 2 ** k * m ** s:
            return False
    return True


def arith_check_fast(m, bound):
    return arith_from(m, bound - 1, 0, 0)


# --- exhaustive scans of the range, done once ----------------------------------------

@lru_cache(maxsize=None)
def dropping_scan():
    """For e = 17 .. 20: (largest dropping time over 2 <= x < 2^e, the first x attaining it).
    The dropping time of x is the number of Terras steps until the orbit is below x."""
    out, best, arg = {}, 0, None
    for x in range(2, M):
        if x & (x - 1) == 0 and x >= 2 ** 17:
            out[x.bit_length() - 1] = (best, arg)
        y, steps = x, 0
        while y >= x:
            y = T(y)
            steps += 1
        if steps > best:
            best, arg = steps, x
    out[20] = (best, arg)
    return out


@lru_cache(maxsize=None)
def lane_scan():
    """Over every x = 3 (mod 4) below 2^20: the largest number of Terras steps before the
    orbit is in {1, 2}, an x attaining it, the largest value met on the way, and where."""
    worst, arg, top, top_arg = 0, None, 0, None
    for x in range(3, M, 4):
        y, steps = x, 0
        while y > 2:
            y = T(y)
            steps += 1
            if y > top:
                top, top_arg = y, x
        if steps > worst:
            worst, arg = steps, x
    return worst, arg, top, top_arg


# --- the table of bounds ---------------------------------------------------------------

# exponent e, least fuel F for the one-at-a-time check of SmallCycles (dropCheck F 2^e),
# the first x needing all of it, the first failing s, kOf of it
TABLE = [
    (17, 135, 35655, 971, 1539),
    (18, 135, 35655, 971, 1539),
    (19, 173, 381727, 1636, 2593),
    (20, 183, 1027431, 2966, 4701),
]


@pytest.mark.parametrize("e, fuel, slowest, s_bound, k_bound", TABLE)
def test_table_of_bounds(e, fuel, slowest, s_bound, k_bound):
    """Every 2 <= x < 2^e falls below itself within `fuel` Terras steps and `slowest` needs
    all of them; `s_bound` is the first s at which the arithmetic check fails for M = 2^e."""
    assert dropping_scan()[e] == (fuel, slowest)
    assert first_failing_s(2 ** e) == s_bound
    assert k_of(s_bound) == k_bound


def test_chosen_bounds():
    """arith_1048576, arith_1048576_fails_at_2966, kOf_2966, with every power recomputed."""
    assert TABLE[-1][0] == 20 and TABLE[-1][3:] == (S, K_OF_S)
    for s in list(range(1, 60)) + [S - 1]:
        assert (3 * M + 1) ** s < 2 ** k_of(s) * M ** s
    assert not (3 * M + 1) ** S < 2 ** k_of(S) * M ** S
    assert k_of(S) == K_OF_S and 3 ** S < 2 ** K_OF_S < 2 * 3 ** S


def test_bound_is_an_intermediate_fraction():
    """The docstrings: 4701/2966 lies between the convergents 485/306 and 24727/15601 of
    log2(3), as the fourth intermediate fraction (485 + t * 1054) / (306 + t * 665)."""
    def side(p, q):  # +1 if p/q > log2(3), -1 if below
        return 1 if 2 ** p > 3 ** q else -1

    # convergents, each quotient checked exactly: it is the largest a that keeps
    # (p0 + a p1) / (q0 + a q1) on the side of p0 / q0
    quotients = [1, 1, 1, 2, 2, 3, 1, 5, 2, 23]
    p0, q0, p1, q1 = 1, 0, quotients[0], 1
    convergents = [(p1, q1)]
    for a in quotients[1:]:
        assert side(p0 + a * p1, q0 + a * q1) == side(p0, q0) or q0 == 0
        assert side(p0 + (a + 1) * p1, q0 + (a + 1) * q1) != side(p0 + a * p1, q0 + a * q1)
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
        convergents.append((p1, q1))
    assert convergents[-3:] == [(485, 306), (1054, 665), (24727, 15601)]
    assert (485 + 4 * 1054, 306 + 4 * 665) == (K_OF_S, S)
    # the other rows of the table are the intermediate fractions with t = 1 and t = 2
    assert [(485 + t * 1054, 306 + t * 665) for t in (1, 2)] == [(1539, 971), (2593, 1636)]


# --- the arithmetic program ---------------------------------------------------------------

def test_arith_program_on_the_chosen_bound():
    """arithCheckFast_1048576, and the program answers False one step further."""
    assert arith_check_fast(M, S)
    assert not arith_check_fast(M, S + 1)


@pytest.mark.parametrize("m", [1, 2, 3, 7, 100, 2 ** 10, 2 ** 16, 2 ** 17 + 5])
def test_arith_program_agrees_with_the_definition(m):
    """arith_of_arithCheckFast and its converse on small cases: the program answers True
    exactly as long as the inequality with the true kOf holds."""
    fail = first_failing_s(m)
    # every bound when the failure comes early; otherwise the small ones and those around it
    bounds = set(range(1, min(fail, 60) + 3)) | {fail - 1, fail, fail + 1, fail + 2}
    for bound in sorted(b for b in bounds if b >= 1):
        assert arith_check_fast(m, bound) == (bound <= fail)


def test_carried_exponent_is_k_of():
    """nextK reproduces kOf, and le_kOf_of_lt: 2^k < 2 * 3^s forces k <= kOf s."""
    k = 0
    for s in range(0, 400):
        assert k == k_of_fast(s)
        k = next_k(s, k)
    for s in range(0, 60):
        for kk in range(0, 110):
            if 2 ** kk < 2 * 3 ** s:
                assert kk <= k_of(s)
        assert not 2 ** (k_of(s) + 1) < 2 * 3 ** s  # the bound is sharp


# --- lanes: the statements of the soundness lemmas -----------------------------------

def test_pack_lemmas():
    """pack_append, pack_map_affine, pack_replicate_mul, pack_repunit, pack_range."""
    rng = random.Random(20)
    for _ in range(300):
        w = rng.randint(1, 12)
        xs = [rng.randrange(0, 5000) for _ in range(rng.randint(0, 6))]
        ys = [rng.randrange(0, 5000) for _ in range(rng.randint(0, 6))]
        a, c, m, n = (rng.randrange(0, 50) for _ in range(4))
        ones = pack(w, [1] * len(xs))
        assert pack(w, xs + ys) == pack(w, xs) + 2 ** (w * len(xs)) * pack(w, ys)
        assert pack(w, [a + c * x for x in xs]) == a * ones + c * pack(w, xs)
        assert pack(w, [1] * n) * m == pack(w, [m] * n)
        assert pack(w, [1] * n) == repunit(w, n)
        assert pack(w, list(range(n))) == ramp(w, n)
    assert unpack(40, 5, repunit(40, 5)) == [1] * 5
    assert unpack(40, 5, ramp(40, 5)) == [0, 1, 2, 3, 4]
    assert unpack(40, 4, 103 * repunit(40, 4) + 4 * ramp(40, 4)) == [103, 107, 111, 115]


def test_land_split():
    """land_split: `&` acts lane by lane when the low lanes fit; and the hypothesis matters."""
    rng = random.Random(40)
    for _ in range(2000):
        w = rng.randint(1, 10)
        a, c = rng.randrange(2 ** w), rng.randrange(2 ** w)
        b, d = rng.randrange(2 ** 30), rng.randrange(2 ** 30)
        assert (a + 2 ** w * b) & (c + 2 ** w * d) == (a & c) + 2 ** w * (b & d)
    w, a, b, c, d = 2, 4, 0, 0, 1  # a does not fit in w bits
    assert (a + 2 ** w * b) & (c + 2 ** w * d) != (a & c) + 2 ** w * (b & d)


def test_lane_step_is_terras_in_every_lane():
    """laneStep_pack: for lanes below 2^w, laneStep is `pack` of the Terras images (as a
    number: an image may be wider than a lane).  With a lane that does not fit, it is not."""
    rng = random.Random(328)
    for _ in range(2000):
        w = rng.randint(1, 16)
        xs = [rng.randrange(2 ** w) for _ in range(rng.randint(0, 8))]
        u = pack(w, [1] * len(xs))
        assert lane_step(w, u, pack(w, xs)) == pack(w, [T(x) for x in xs])
    w, xs = 4, [17, 2]
    assert lane_step(w, pack(w, [1, 1]), pack(w, xs)) != pack(w, [T(x) for x in xs])


def test_lanes_below():
    """lanesBelow_sound and its converse: the mask test is `all lanes < 2^k`."""
    rng = random.Random(4701)
    seen = set()
    for _ in range(3000):
        w = rng.randint(2, 12)
        k = rng.randint(0, w)
        xs = [rng.randrange(2 ** rng.randint(0, w)) for _ in range(rng.randint(1, 6))]
        u = pack(w, [1] * len(xs))
        answer = lanes_below(u, k, pack(w, xs))
        assert answer == all(x < 2 ** k for x in xs)
        seen.add(answer)
    assert seen == {True, False}


def chunk_check_plain(w, n, fuel, lo):
    """What chunkCheck is meant to decide, one integer at a time."""
    if lo + 4 * n > 2 ** w:
        return False
    for i in range(n):
        x = lo + 3 + 4 * i
        for _ in range(fuel):
            if x >= 2 ** (w - 2):
                return False
            x = T(x)
        if x >= 4:
            return False
    return True


def test_chunk_check_agrees_with_the_plain_definition():
    """chunkCheck_sound and its converse, on small blocks: enough fuel and wide lanes give
    True, too little fuel or lanes too narrow give False."""
    seen = {True: 0, False: 0}
    for w in (6, 8, 10, 12, 16, 20):
        for n in (1, 3, 16):
            for lo in (0, 4, 64, 256):
                for fuel in range(0, 130, 6):
                    answer = chunk_check(w, n, fuel, lo)
                    assert answer == chunk_check_plain(w, n, fuel, lo), (w, n, fuel, lo)
                    seen[answer] += 1
    assert seen[True] > 50 and seen[False] > 50
    # 27 climbs to 4616 on its way down: fine in 16-bit lanes, a spill in 14-bit ones
    assert chunk_check(16, 1, 70, 24) and not chunk_check(14, 1, 70, 24)


def test_integers_outside_the_lanes_drop_within_two_steps():
    """drops_of_mod_four_ne_three, for every 1 < x < 2^20; and the case x = 3 of
    drops_of_chunkCheck, where "below 4" says nothing."""
    for x in range(2, M):
        if x % 2 == 0:
            assert T(x) < x
        elif x % 4 == 1:
            assert T(T(x)) < x
    assert iterate(4, 3) == 2
    assert not any(iterate(j, 3) < 3 for j in range(4))


def test_blocks_cover_the_range():
    """block_all and drops_below_1048576: the lanes of block c are exactly the integers
    3 (mod 4) of [65536 c, 65536 (c + 1)), and the sixteen blocks tile [0, 2^20)."""
    assert BLOCK == 4 * LANES and BLOCKS * BLOCK == M and M <= 2 ** WIDTH
    for c in (0, 5, 15):
        lo = c * BLOCK
        lanes = unpack(WIDTH, LANES, (lo + 3) * repunit(WIDTH, LANES) + 4 * ramp(WIDTH, LANES))
        assert lanes == [x for x in range(lo, lo + BLOCK) if x % 4 == 3]
    for x in (0, 3, 65535, 65536, 837799, M - 1):
        assert (x // BLOCK) * BLOCK <= x < (x // BLOCK) * BLOCK + BLOCK and x // BLOCK < BLOCKS


# --- the lane check of the whole range ------------------------------------------------

def test_lane_fuel_is_least():
    """Every x = 3 (mod 4) below 2^20 is in {1, 2} after 328 Terras steps (hence below 4 from
    then on), 837799 is not before, and no value on the way reaches 2^38, the lane limit."""
    worst, arg, top, _ = lane_scan()
    assert (worst, arg) == (FUEL, 837799)
    assert iterate(FUEL - 1, 837799) == 4 and iterate(FUEL, 837799) == 2
    assert top < 2 ** (WIDTH - 2)
    assert top.bit_length() == 36


def test_all_sixteen_blocks_pass():
    """block_0 … block_15, with the program of the Lean file."""
    assert all(block(c) for c in range(BLOCKS))


def test_blocks_can_fail():
    """One step less fails in the block of 837799; lanes of 36 bits fail in the block of the
    highest climber (its orbit passes 2^34)."""
    assert 837799 // BLOCK == 12
    assert not block(12, fuel=FUEL - 1)
    _, _, top, top_arg = lane_scan()
    assert top >= 2 ** 34
    assert not block(top_arg // BLOCK, width=36)


def test_reaching_one_below_two_to_the_twenty():
    """reachesOne_below_1048576, directly: falling below oneself is enough, by induction."""
    fuel, slowest = dropping_scan()[20]
    assert (fuel, slowest) == (183, 1027431)
    x, steps = slowest, 0
    while x != 1:
        x = T(x)
        steps += 1
        assert steps < 1000
