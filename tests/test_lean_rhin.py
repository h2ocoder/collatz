"""Numerical cross-checks for lean/CollatzHopf/Collatz/Rhin.lean.

That file takes Rhin's bound as a hypothesis (`Collatz.RhinBound`):

    for integers u0, u1, u2 with H = max(|u1|, |u2|) >= 2,
    |u0 + u1 log 2 + u2 log 3| >= H^(-13.3)        (natural logarithms)

and derives bounds on cycles of the Terras map from it.  The tests here are of two kinds.

1. **Evidence for the hypothesis.**  The inequality is checked on every pair (u1, u2) of height
   up to `H_MAX` (with the best u0), and on the convergents and intermediate convergents of
   log2(3) up to 10^60, where the form `p log 2 - q log 3` is smallest.  This is evidence that
   the hypothesis was transcribed correctly.  It is not a proof of it: Rhin's theorem covers
   all heights, and no finite computation does.
2. **Restatements** of the unconditional lemmas (`cycle_log_gap_pos`, `cycle_log_gap_le`) and of
   the conclusions of the conditional theorems, on the known cycles, with the negative cycles
   as the mirror where the positive statements fail.

All comparisons are made in exact integer arithmetic on rigorous enclosures of log 2 and log 3
(`decimal` rounds `ln` correctly; the enclosures are widened by a unit on each side), so a
failing test means a wrong inequality, not a rounding accident.  The exponent 13.3 is the exact
rational 133/10 throughout: `x >= H^(-133/10)` is tested as `x^10 * H^133 >= 1`.
"""

import importlib.util
import re
from decimal import ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from math import log
from pathlib import Path

import pytest

LEAN_FILE = Path(__file__).resolve().parents[1] / "lean" / "CollatzHopf" / "Collatz" / "Rhin.lean"

EXP_NUM, EXP_DEN = 133, 10          # Rhin's exponent 13.3, exactly
H_MAX = 600                          # exhaustive range of heights
CONVERGENT_LIMIT = 10 ** 60          # convergents p/q of log2(3) with p below this


# --- enclosures of log 2 and log 3 -------------------------------------------------

@lru_cache(maxsize=None)
def log_enclosure(n, digits):
    """Integers (lo, hi) with lo < log(n) * 10^digits < hi and hi - lo = 3."""
    with localcontext() as ctx:
        ctx.prec = digits + 30
        scaled = Decimal(n).ln() * (10 ** digits)
        floor = int(scaled.to_integral_value(rounding=ROUND_FLOOR))
    return floor - 1, floor + 2


def form_enclosure(u0, u1, u2, digits):
    """Integers (lo, hi) with lo < (u0 + u1 log 2 + u2 log 3) * 10^digits < hi."""
    lo2, hi2 = log_enclosure(2, digits)
    lo3, hi3 = log_enclosure(3, digits)
    base = u0 * 10 ** digits
    lo = base + (u1 * lo2 if u1 >= 0 else u1 * hi2) + (u2 * lo3 if u2 >= 0 else u2 * hi3)
    hi = base + (u1 * hi2 if u1 >= 0 else u1 * lo2) + (u2 * hi3 if u2 >= 0 else u2 * lo3)
    return lo, hi


def abs_form_enclosure(u0, u1, u2, digits):
    """Integers (lo, hi) with lo <= |u0 + u1 log 2 + u2 log 3| * 10^digits <= hi, lo >= 0."""
    lo, hi = form_enclosure(u0, u1, u2, digits)
    if lo > 0:
        return lo, hi
    if hi < 0:
        return -hi, -lo
    return 0, max(-lo, hi)


def at_least_power(lower, digits, height, num=EXP_NUM, den=EXP_DEN):
    """True if lower / 10^digits >= height^(-num/den), decided exactly."""
    return lower ** den * height ** num >= (10 ** digits) ** den


def below_power(upper, digits, height, num=EXP_NUM, den=EXP_DEN):
    """True if upper / 10^digits < height^(-num/den), decided exactly."""
    return upper ** den * height ** num < (10 ** digits) ** den


def nearest_integer_distance(u1, u2, digits):
    """Enclosure (lo, hi) of min over u0 of |u0 + u1 log 2 + u2 log 3|, times 10^digits."""
    lo, hi = form_enclosure(0, u1, u2, digits)
    scale = 10 ** digits
    u0 = -(((lo + hi) // 2 + scale // 2) // scale)    # minus an integer nearest to the form
    candidates = [abs_form_enclosure(u0 + d, u1, u2, digits) for d in (-1, 0, 1)]
    return min(candidates)


# --- the Lean definitions, transcribed ----------------------------------------------

def T(n):
    """Terras map on Z (PoSW.T)."""
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def orbit(n, k):
    """n, T n, ..., T^(k-1) n."""
    out = []
    for _ in range(k):
        out.append(n)
        n = T(n)
    return out


def iterate(k, n):
    for _ in range(k):
        n = T(n)
    return n


def odds(k, n):
    """Number of odd steps among the first k (Collatz.odds)."""
    return sum(x % 2 for x in orbit(n, k))


# the four known cycles of nonzero integers: (starting point, period)
TRIVIAL = (1, 2)
NEGATIVE_CYCLES = [(-1, 1), (-5, 3), (-17, 11)]


# --- 0. the Lean hypothesis is the statement tested here ------------------------------

def test_lean_hypothesis_is_a_definition_with_these_constants():
    """`RhinBound` is a `def ... : Prop` (not an axiom, not a theorem) and carries the
    constants this file tests: heights from 2, exponent -13.3, natural logarithms."""
    src = LEAN_FILE.read_text(encoding="utf-8")
    match = re.search(r"^def RhinBound : Prop :=\n((?:[ \t]+.*\n)+)", src, re.M)
    assert match, "RhinBound must be introduced by `def RhinBound : Prop :=`"
    body = " ".join(match.group(1).split())
    assert body.startswith("∀ u₀ u₁ u₂ : ℤ, 2 ≤ max |u₁| |u₂| →")
    assert "((max |u₁| |u₂| : ℤ) : ℝ) ^ (-13.3 : ℝ) ≤" in body
    assert body.endswith("|(u₀ : ℝ) + (u₁ : ℝ) * Real.log 2 + (u₂ : ℝ) * Real.log 3|")
    assert Fraction(EXP_NUM, EXP_DEN) == Fraction("13.3")
    assert len(re.findall(r"\bRhinBound : Prop\b", src)) == 1


def test_lean_file_has_no_forbidden_construct():
    """No `sorry`, no axiom declaration, no compiler-trusting tactic in the Lean file, by the
    package's own scanner (which strips comments, so the prose may use these words)."""
    path = LEAN_FILE.parents[1] / "scripts" / "check_sources.py"
    spec = importlib.util.spec_from_file_location("check_sources", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert list(module.scan(LEAN_FILE.read_text(encoding="utf-8"))) == []
    assert list(module.scan("axiom RhinBound : Prop"))      # the scanner can fail


def test_log_enclosures_are_sane():
    """The enclosures contain the familiar decimals, and exact integer facts agree with them."""
    lo2, hi2 = log_enclosure(2, 20)
    lo3, hi3 = log_enclosure(3, 20)
    assert lo2 < 69314718055994530942 < hi2          # log 2 = 0.69314718055994530941723...
    assert lo3 < 109861228866810969140 < hi3         # log 3 = 1.09861228866810969139524...
    # 2^p > 3^q exactly when p log 2 - q log 3 > 0
    for p in range(0, 60):
        for q in range(0, 40):
            if (p, q) == (0, 0):
                continue
            lo, hi = form_enclosure(0, p, -q, 40)
            assert (lo > 0) == (2 ** p > 3 ** q) and (hi < 0) == (2 ** p < 3 ** q)


# --- 1. evidence for the hypothesis ---------------------------------------------------

def shell_minimum(height, digits=60):
    """(lo, hi, (u1, u2)): an enclosure of the smallest |u0 + u1 log 2 + u2 log 3| * 10^digits
    over all u0 and all (u1, u2) with max(|u1|, |u2|) = height, and a pair where the smallest
    computed value occurs.  The form changes sign with (u0, u1, u2), so u1 >= 0 is enough.

    Fast path: log 2 and log 3 are replaced by integers within 2 units of log * 10^digits, so
    the computed distance to the nearest integer is within 4 * height units of the true one."""
    scale = 10 ** digits
    l2 = log_enclosure(2, digits)[0] + 1
    l3 = log_enclosure(3, digits)[0] + 1
    pairs = [(height, u2) for u2 in range(-height, height + 1)]
    pairs += [(u1, height) for u1 in range(0, height)]
    pairs += [(u1, -height) for u1 in range(1, height)]
    best, where = scale, None
    for u1, u2 in pairs:
        r = (u1 * l2 + u2 * l3) % scale
        d = r if 2 * r <= scale else scale - r
        if d < best:
            best, where = d, (u1, u2)
    margin = 4 * height + 1
    return max(best - margin, 0), best + margin, where


@pytest.fixture(scope="module")
def shell_minima():
    return {h: shell_minimum(h) for h in range(1, H_MAX + 1)}


def test_shell_minima_agree_with_the_careful_enclosure(shell_minima):
    """The fast path and the interval computation overlap at every minimising pair, and the
    shells are the right size: 8 H pairs of height H, half of them up to sign."""
    for height, (lo, hi, (u1, u2)) in shell_minima.items():
        assert max(abs(u1), abs(u2)) == height
        careful_lo, careful_hi = nearest_integer_distance(u1, u2, 60)
        assert lo <= careful_hi and careful_lo <= hi, height
        assert 0 < lo and hi - lo <= 8 * height + 2
    assert shell_minima[3][2] in [(1, 3), (-1, -3)]


def test_rhin_bound_on_every_small_height(shell_minima):
    """EVIDENCE, NOT PROOF.  For every (u0, u1, u2) with 2 <= max(|u1|, |u2|) <= H_MAX,
    |u0 + u1 log 2 + u2 log 3| >= H^(-13.3)."""
    for height in range(2, H_MAX + 1):
        lower = shell_minima[height][0]
        assert at_least_power(lower, 60, height), height


def test_rhin_bound_is_far_from_tight_on_small_heights(shell_minima):
    """How much room there is: on this range the form is never below H^(-5), let alone
    H^(-13.3).  The closest call is at height 3: |-4 + log 2 + 3 log 3| = |log 54 - 4|
    = 0.0110..., about 3^(-4.10).  (An observation about this range, recorded so that a change
    in the data is noticed.  It is not part of Rhin's statement.)"""
    def exponent(height):
        return (60 * log(10) - log(shell_minima[height][0])) / log(height)

    worst = max(range(2, H_MAX + 1), key=exponent)
    assert worst == 3
    assert 4.10 < exponent(3) < 4.11
    lo, hi = abs_form_enclosure(-4, 1, 3, 60)
    assert 11015 * 10 ** 54 < lo < hi < 11016 * 10 ** 54
    assert shell_minima[3][0] <= hi and lo <= shell_minima[3][1]
    for height in range(2, H_MAX + 1):
        assert at_least_power(shell_minima[height][0], 60, height, num=5, den=1), height
    assert not at_least_power(shell_minima[3][1], 60, 3, num=4, den=1)


def test_the_checker_can_fail(shell_minima):
    """Negative controls: the same exact comparison rejects bounds that are false."""
    heights = range(2, H_MAX + 1)
    # exponent 1 instead of 13.3 is false on most shells: the form does get below 1/H
    violations = [h for h in heights if below_power(shell_minima[h][1], 60, h, num=1, den=1)]
    assert len(violations) > H_MAX // 2
    # exponent 2 is false too, at the heights where good approximations live
    assert any(below_power(shell_minima[h][1], 60, h, num=2, den=1) for h in heights if h > 50)
    # a value exactly on the line H^(-1) counts as satisfying the bound; one unit less does not
    assert at_least_power(10 ** 20, 30, 10 ** 10, num=1, den=1)
    assert not below_power(10 ** 20, 30, 10 ** 10, num=1, den=1)
    assert below_power(10 ** 20 - 1, 30, 10 ** 10, num=1, den=1)
    assert not at_least_power(10 ** 20 - 1, 30, 10 ** 10, num=1, den=1)


def test_height_one_is_excluded_for_a_reason(shell_minima):
    """Rhin.height_one_fails: at H = 1 the inequality would read |form| >= 1, and it is false
    for every pair (u1, u2) of height 1 with the best u0 (a distance to the nearest integer is
    at most 1/2).  So the condition H >= 2 in the hypothesis cannot be dropped."""
    upper = shell_minima[1][1]
    assert below_power(upper, 60, 1)
    for u1, u2 in [(1, 0), (0, 1), (1, 1), (1, -1)]:
        _, hi = nearest_integer_distance(u1, u2, 60)
        assert max(abs(u1), abs(u2)) == 1 and below_power(hi, 60, 1)
    # explicit triples: (0, 1, 0) is the one used in Lean, |log 2| < 1; (0, 1, -1) is the cell
    # of the fixed point -1, |log 2 - log 3| < 1; (-1, 0, 1) is the smallest, |log 3 - 1|
    for triple in [(0, 1, 0), (0, 1, -1), (-1, 0, 1)]:
        lo, hi = abs_form_enclosure(*triple, 60)
        assert 0 < lo and hi < 10 ** 60, triple
    # with a bad u0 the form is of course large: |0 + 0 log 2 + 1 log 3| > 1
    assert abs_form_enclosure(0, 0, 1, 60)[0] > 10 ** 60


def continued_fraction(num, den, limit):
    out = []
    while den and len(out) < limit:
        a, r = divmod(num, den)
        out.append(a)
        num, den = den, r
    return out


@lru_cache(maxsize=None)
def log2_3_quotients(digits=400):
    """Partial quotients of log2(3) = log 3 / log 2 that are certain: the common prefix of the
    expansions of a lower and an upper rational bound, less its last term."""
    lo2, hi2 = log_enclosure(2, digits)
    lo3, hi3 = log_enclosure(3, digits)
    below = continued_fraction(lo3, hi2, 2000)
    above = continued_fraction(hi3, lo2, 2000)
    common = 0
    while common < min(len(below), len(above)) and below[common] == above[common]:
        common += 1
    return tuple(below[:common - 1])


def convergents_and_intermediates(limit=CONVERGENT_LIMIT):
    """(convergents, intermediates) of log2(3) as pairs (p, q), p/q ~ log2(3), with p < limit."""
    quotients = log2_3_quotients()
    p0, q0, p1, q1 = 1, 0, quotients[0], 1
    convergents, intermediates = [(p1, q1)], []
    for a in quotients[1:]:
        for j in range(1, a):
            intermediates.append((p0 + j * p1, q0 + j * q1))
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
        if p1 >= limit:
            return convergents, [pq for pq in intermediates if pq[0] < limit]
        convergents.append((p1, q1))
    raise AssertionError("not enough certain partial quotients: raise the precision")


def test_convergents_of_log2_3_are_the_known_ones():
    assert log2_3_quotients()[:16] == (1, 1, 1, 2, 2, 3, 1, 5, 2, 23, 2, 2, 1, 1, 55, 1)
    convergents, _ = convergents_and_intermediates()
    assert convergents[:10] == [(1, 1), (2, 1), (3, 2), (8, 5), (19, 12), (65, 41), (84, 53),
                                (485, 306), (1054, 665), (24727, 15601)]
    assert len(convergents) > 100 and convergents[-1][0] > CONVERGENT_LIMIT // 10 ** 3
    # convergents alternate around log2(3): exact, for the ones small enough to exponentiate
    for i, (p, q) in enumerate(convergents[:12]):
        assert (2 ** p > 3 ** q) == (i % 2 == 1), (p, q)


def test_rhin_bound_on_convergents_of_log2_3():
    """EVIDENCE, NOT PROOF.  The form p log 2 - q log 3 is smallest at the convergents p/q of
    log2(3); the bound |p log 2 - q log 3| >= p^(-13.3) holds at every convergent and every
    intermediate convergent with 2 <= p < 10^60 (height H = max(p, q) = p)."""
    convergents, intermediates = convergents_and_intermediates()
    checked = 0
    for p, q in convergents + intermediates:
        if p < 2:
            continue
        assert q <= p
        lower, _ = abs_form_enclosure(0, p, -q, 400)
        assert lower > 0
        assert at_least_power(lower, 400, p), (p, q)
        checked += 1
    assert checked > 300


def test_convergents_show_the_true_size_of_the_form():
    """At a convergent the form is about 1/p, nowhere near p^(-13.3): at every convergent in
    range (H >= 2) it lies between p^(-2) and p^(-9/10).  So the checker would reject an
    exponent of 9/10 at every one of them.  (An observation about this range, not part of
    Rhin's statement.)"""
    convergents, _ = convergents_and_intermediates()
    for p, q in convergents:
        if p < 2:
            continue
        lower, upper = abs_form_enclosure(0, p, -q, 400)
        assert at_least_power(lower, 400, p, num=2, den=1), (p, q)
        assert below_power(upper, 400, p, num=9, den=10), (p, q)


def test_comma_gap_under_rhin_in_exact_integers():
    """EVIDENCE, NOT PROOF, for the conclusion of comma_gap_of_rhin: for 2 <= k and
    3^s < 2^k, 3^s * k^(-13.3) <= 2^k - 3^s, i.e. (2^k - 3^s)^10 * k^133 >= 3^(10 s).
    No logarithms at all.  Every sharp cell with k <= 120, then the tightest cell of each
    k up to 2000 (the largest s with 3^s < 2^k)."""
    def holds(k, s):
        return (2 ** k - 3 ** s) ** EXP_DEN * k ** EXP_NUM >= 3 ** (EXP_DEN * s)

    for k in range(2, 121):
        for s in range(0, k + 1):
            if 3 ** s < 2 ** k:
                assert holds(k, s), (k, s)
    s = 0
    for k in range(2, 2001):
        while 3 ** (s + 1) < 2 ** k:
            s += 1
        assert 3 ** s < 2 ** k < 3 ** (s + 1) and holds(k, s), (k, s)
    # the comparison can fail: with exponent 1/2 in place of 13.3 it does, at the cell (8, 5)
    assert not (2 ** 8 - 3 ** 5) ** 2 * 8 ** 1 >= 3 ** (2 * 5)


# --- 2. the unconditional lemmas, on the known cycles ---------------------------------

def cycle_data(n, k):
    """(k, s, elements) of the cycle through n with period k."""
    assert iterate(k, n) == n
    return k, odds(k, n), orbit(n, k)


def log_gap_enclosure(k, s, digits=60):
    """Enclosure of (k log 2 - s log 3) * 10^digits."""
    return form_enclosure(0, k, -s, digits)


@pytest.mark.parametrize("laps", range(1, 13))
@pytest.mark.parametrize("start", [1, 2])
def test_cycle_log_gap_on_the_trivial_cycle(start, laps):
    """cycle_log_gap_pos and cycle_log_gap_le on 1 -> 2 -> 1 traversed `laps` times:
    0 < k log 2 - s log 3 <= s / (3 m) with m = 1, the smallest element."""
    k, s, elements = cycle_data(start, 2 * laps)
    m = min(elements)
    assert (k, s, m) == (2 * laps, laps, 1)
    lo, hi = log_gap_enclosure(k, s)
    assert lo > 0                                   # cycle_log_gap_pos
    assert hi * 3 * m <= s * 10 ** 60               # cycle_log_gap_le
    # the bound is used at its hypothesis: m = 2 is not a lower bound for the cycle,
    # and with m = 2 the inequality is false (0.2877 s against s / 6)
    assert lo * 3 * 2 > s * 10 ** 60


def test_log_gap_is_the_sum_of_the_temperings():
    """The identity behind both lemmas, on all four known cycles, either sign:
    k log 2 - s log 3 = sum over the odd elements x of log(1 + 1/(3x))."""
    with localcontext() as ctx:
        ctx.prec = 60
        for n, k in [TRIVIAL] + NEGATIVE_CYCLES:
            k, s, elements = cycle_data(n, k)
            gap = k * Decimal(2).ln() - s * Decimal(3).ln()
            total = sum(((Decimal(3 * x + 1) / Decimal(3 * x)).ln() for x in elements if x % 2),
                        Decimal(0))
            assert abs(gap - total) < Decimal(10) ** -50, n


@pytest.mark.parametrize("n, k", NEGATIVE_CYCLES)
def test_positivity_fails_on_the_negative_cycles(n, k):
    """The mirror of cycle_log_gap_pos: on the cycles through -1, -5, -17 the form is
    negative (neg_cycle_flat), so the positive statement is false there."""
    k, s, elements = cycle_data(n, k)
    assert all(x < 0 for x in elements)
    lo, hi = log_gap_enclosure(k, s)
    assert hi < 0
    assert 2 ** k < 3 ** s


def test_upper_bound_mirror_on_the_negative_cycles():
    """The mirror of cycle_log_gap_le with |m| for m: |k log 2 - s log 3| <= s / (3 |m|).
    It is FALSE at -1 (log(3/2) = 0.405 against 1/3), and happens to hold at -5 and -17.
    The correct mirror has 3|m| - 1 in the denominator, and holds on all three."""
    naive, correct = {}, {}
    for n, k in NEGATIVE_CYCLES:
        k, s, elements = cycle_data(n, k)
        m = min(abs(x) for x in elements)
        lo, hi = abs_form_enclosure(0, k, -s, 60)
        naive[n] = hi * 3 * m <= s * 10 ** 60
        assert naive[n] or lo * 3 * m > s * 10 ** 60          # decided, not borderline
        correct[n] = hi * (3 * m - 1) <= s * 10 ** 60
    assert naive == {-1: False, -5: True, -17: True}
    assert correct == {-1: True, -5: True, -17: True}


# --- 3. the conclusions of the conditional theorems -----------------------------------

@pytest.mark.parametrize("laps", range(1, 13))
def test_cycle_min_bound_on_the_trivial_cycle(laps):
    """Conclusions of cycle_min_le_of_rhin and cycle_min_le_of_rhin_length on the only known
    positive cycle: 3 m <= s k^13.3 and 3 m <= k^14.3, as (3m)^10 <= s^10 k^133 and
    (3m)^10 <= k^143.  Also Rhin.two_le_period and the height of the cell."""
    k, s, elements = cycle_data(1, 2 * laps)
    m = min(elements)
    assert k >= 2 and max(k, s) == k
    assert (3 * m) ** 10 <= s ** 10 * k ** 133
    assert (3 * m) ** 10 <= k ** 143
    # the hypothesis itself at this cell: k^(-13.3) <= k log 2 - s log 3
    lo, _ = log_gap_enclosure(k, s)
    assert lo > 0 and at_least_power(lo, 60, k)


def test_cycle_min_bound_mirror_on_the_negative_cycles():
    """The mirror of cycle_min_le_of_rhin, 3 |m| <= s k^13.3, fails at the fixed point -1:
    there k = 1, the cell (1, 1) has height 1, and Rhin's bound does not apply
    (|log 2 - log 3| = 0.405 < 1).  At -5 and -17 the cells have height >= 2 and it holds."""
    mirror = {}
    for n, k in NEGATIVE_CYCLES:
        k, s, elements = cycle_data(n, k)
        m = min(abs(x) for x in elements)
        mirror[n] = (3 * m) ** 10 <= s ** 10 * k ** 133
        lower, upper = abs_form_enclosure(0, k, -s, 60)
        if max(k, s) >= 2:
            assert at_least_power(lower, 60, max(k, s))
        else:
            assert below_power(upper, 60, max(k, s))
    assert mirror == {-1: False, -5: True, -17: True}


def test_no_positive_fixed_point():
    """Rhin.two_le_period: a positive cycle has k >= 2, i.e. T has no positive fixed point
    (its fixed points are 0 and -1)."""
    assert [n for n in range(-1000, 1001) if T(n) == n] == [-1, 0]


@pytest.mark.parametrize("M, first_k", [(2 ** 16, 3), (2 ** 68, 30)])
def test_length_bound_from_a_verification_bound(M, first_k):
    """nontrivial_cycle_of_rhin_of_verified read as a bound on the length: 3 M <= k^14.3
    first holds at k = 3 for M = 2^16 and at k = 30 for M = 2^68 (the numbers quoted in the
    Lean module docstring).  Far weaker than the unconditional k >= 485 for M = 2^16."""
    def allowed(k):
        return (3 * M) ** 10 <= k ** 143

    assert allowed(first_k) and not allowed(first_k - 1)
    assert first_k < 485


def test_instance_at_65536_is_implied_unconditionally():
    """nontrivial_cycle_bound_unconditional: with s >= 306 and k >= 485,
    s k^13.3 >= 306 * 485^2 >= 3 * 65536, without Rhin's bound."""
    assert 306 * 485 ** 2 >= 3 * 65536
    assert (3 * 65536) ** 10 <= 306 ** 10 * 485 ** 133
