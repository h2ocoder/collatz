"""Numerical cross-checks for lean/CollatzHopf/Collatz/Liouville.lean and for
research/openai-math-results/scripts/liouville_step.py.

The Lean file proves, from a statement of OpenAI's December 2026 release that this repository
has not rebuilt (two-point Chowla sums, taken as the hypothesis `LiouvilleLogSaving`), that

    S_k(2^k M) = sum over n < 2^k M of lambda(n) lambda(T^k n) = (-1)^k (M - 1) + o(M).

The tests here are of three kinds.

1. **Exact restatements** of the unconditional lemmas, on small cases, with a Terras map and a
   Liouville function written in this file (plain Python, no numpy, nothing imported from the
   script): `stepCorr_two_pow_mul` (claim 1), `iterate_class` with
   `class_forms_not_proportional` (claim 2), and the same for the mirror 3x - 1 and the cousin
   5x + 1, where the carry changes sign or the multiplier changes but the two forms stay
   non-proportional.
2. **The script against brute force.**  The script's numpy path (segmented sieve, vectorised
   iteration, trial division above the table, control signs) must return exactly the sums that
   the plain Python definitions give for N = 2^14.
3. **The recorded results**, if the script has been run: the measured average is within 0.01 of
   (-1)^k / 2^k on every 3x + 1 row with N >= 2^22.  That is EVIDENCE on a finite range for a
   statement about a limit, not a proof of it.
"""

import json
import sys
from math import isqrt
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "research" / "openai-math-results" / "results" / "liouville_step.json"
sys.path.insert(0, str(ROOT / "research" / "openai-math-results" / "scripts"))

import liouville_step as ls  # noqa: E402

MAPS = {"3x+1": (3, 1), "3x-1": (3, -1), "5x+1": (5, 1)}
K_MAX = 8
N_SMALL = 2 ** 14
REFERENCE_LIMIT = 2 ** 20


# --- definitions written here, independent of the script ---------------------------------

def T(n, a=3, c=1):
    """n/2 for even n, (a n + c)/2 for odd n."""
    return n // 2 if n % 2 == 0 else (a * n + c) // 2


def iterate(n, k, a=3, c=1):
    for _ in range(k):
        n = T(n, a, c)
    return n


def odds(n, k, a=3, c=1):
    """Number of odd steps among the first k (Collatz.odds)."""
    count = 0
    for _ in range(k):
        count += n % 2
        n = T(n, a, c)
    return count


@pytest.fixture(scope="module")
def lam():
    """lambda(n) for 0 <= n <= REFERENCE_LIMIT from a smallest-prime-factor sieve:
    lambda(n) = -lambda(n / p) for the smallest prime p dividing n.  lambda(0) = 0 as in Lean."""
    limit = REFERENCE_LIMIT
    spf = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if spf[p] == p:
            for m in range(p * p, limit + 1, p):
                if spf[m] == m:
                    spf[m] = p
    table = [0, 1] + [0] * (limit - 1)
    for n in range(2, limit + 1):
        table[n] = -table[n // spf[n]]
    return table


def brute_products(lam, a, c, k, n_top):
    """[lambda(n) lambda(T^k n) for n < n_top], and the images T^k(n)."""
    images = [iterate(n, k, a, c) for n in range(n_top)]
    return [lam[n] * lam[image] for n, image in enumerate(images)], images


def fold(products, k, n_top):
    """[sum of products[n] over n < n_top, n = r mod 2^k] for r < 2^k."""
    return [sum(products[r:n_top:1 << k]) for r in range(1 << k)]


def brute_class_sums(lam, a, c, k, n_top):
    """[sum of lambda(n) lambda(T^k n) over n < n_top, n = r mod 2^k] for r < 2^k."""
    return fold(brute_products(lam, a, c, k, n_top)[0], k, n_top)


# --- 0. the reference lambda is the Liouville function --------------------------------------

def test_reference_lambda_on_known_values(lam):
    assert lam[:21] == [0, 1, -1, -1, 1, -1, 1, -1, -1, 1, 1, -1, -1, -1, 1, 1, 1, -1, -1, -1, -1]
    # the summatory function L(x) at powers of ten (OEIS A090410)
    assert [sum(lam[1:10 ** e + 1]) for e in range(1, 7)] == [0, -2, -14, -94, -288, -530]
    # completely multiplicative
    for m in range(1, 300):
        for n in range(1, 300):
            assert lam[m * n] == lam[m] * lam[n]


# --- 1. claim 1: on multiples of 2^k the product is exactly (-1)^k --------------------------

@pytest.mark.parametrize("name", MAPS)
def test_claim_1_product_on_multiples_of_two_pow_k(lam, name):
    """stepCorr_two_pow_mul: for n = 2^k m, m > 0: T^k(n) = m and
    lambda(n) lambda(T^k n) = (-1)^k.  Only halvings are used, so the map does not matter."""
    a, c = MAPS[name]
    for k in range(0, K_MAX + 1):
        for m in range(1, REFERENCE_LIMIT // 2 ** K_MAX + 1):
            n = 2 ** k * m
            assert iterate(n, k, a, c) == m
            assert lam[n] * lam[m] == (-1) ** k


def test_claim_1_needs_the_power_of_two(lam):
    """Negative control: off the multiples of 2^k the product is not constant.  Among the odd
    n below 2^14 both signs of lambda(n) lambda(T n) occur about equally often."""
    values = [lam[n] * lam[T(n)] for n in range(1, N_SMALL, 2)]
    assert set(values) == {1, -1}
    assert abs(sum(values)) < len(values) // 10


# --- 2. claim 2: the k-th iterate on a class modulo 2^k ---------------------------------------

@pytest.mark.parametrize("name", MAPS)
def test_claim_2_affine_form_on_every_class(name):
    """iterate_class: T^k(2^k t + r) = a^s t + d with s = odds k r, d = T^k r, for every
    0 <= r < 2^k and t = 0..20.  Exact integers."""
    a, c = MAPS[name]
    for k in range(1, K_MAX + 1):
        for r in range(2 ** k):
            s, d = odds(r, k, a, c), iterate(r, k, a, c)
            for t in range(21):
                assert iterate(2 ** k * t + r, k, a, c) == a ** s * t + d, (k, r, t)
                assert odds(2 ** k * t + r, k, a, c) == s


@pytest.mark.parametrize("name", MAPS)
def test_claim_2_odd_step_and_carry_sign(name):
    """odds_pos_of_not_dvd and class_forms_not_proportional: for 0 < r < 2^k there is an odd
    step, and 2^k d - a^s r is not zero.  It is positive for 3x + 1 and 5x + 1 and NEGATIVE
    for 3x - 1: the sign of the carry is the sign of the constant, and the two forms are
    non-proportional either way."""
    a, c = MAPS[name]
    for k in range(1, K_MAX + 1):
        for r in range(1, 2 ** k):
            s, d = odds(r, k, a, c), iterate(r, k, a, c)
            carry = 2 ** k * d - a ** s * r
            assert s >= 1, (k, r)
            assert carry * c > 0, (k, r)


def test_claim_2_fails_where_it_should():
    """Negative controls.  On the class r = 0 there is no odd step and the two forms ARE
    proportional (that class carries the whole main term).  With the wrong exponent the
    affine form is false."""
    for k in range(1, K_MAX + 1):
        assert odds(0, k) == 0 and iterate(0, k) == 0
        assert 2 ** k * iterate(0, k) == 3 ** odds(0, k) * 0
    k, r = 3, 7
    s, d = odds(r, k), iterate(r, k)
    assert (s, d) == (3, 26)
    assert iterate(2 ** k * 5 + r, k) == 3 ** s * 5 + d
    assert iterate(2 ** k * 5 + r, k) != 3 ** (s - 1) * 5 + d


def test_one_odd_step_forms_of_the_lean_file():
    """The three forms named in Liouville.lean: 2t + 1 goes to 3t + 2 (3x + 1), to 3t + 1
    (the mirror) and to 5t + 3 (the cousin); none is proportional to 2t + 1."""
    for t in range(2000):
        assert T(2 * t + 1, 3, 1) == 3 * t + 2
        assert T(2 * t + 1, 3, -1) == 3 * t + 1
        assert T(2 * t + 1, 5, 1) == 5 * t + 3
    assert 2 * 2 != 3 * 1 and 2 * 1 != 3 * 1 and 2 * 3 != 5 * 1      # a1 b2 != a2 b1


# --- 3. the script's building blocks against the definitions here -----------------------------

def test_script_sieve_is_the_reference_lambda(lam):
    """The segmented sieve, with a block length that is not a power of two, on [0, 3 * 10^5]."""
    table = ls.liouville_sieve(300_000, block=10_007)
    assert table.dtype == np.int8 and table.tolist() == lam[:300_001]
    assert ls.liouville_sieve(REFERENCE_LIMIT).tolist() == lam


def test_script_trial_division_is_the_reference_lambda(lam):
    values = np.arange(1, 50_001)
    assert ls.liouville_direct(values).tolist() == lam[1:50_001]
    assert [ls.liouville_slow(n) for n in range(5001)] == lam[:5001]
    # beyond any table: a Mersenne prime, its double, squares of primes, pure powers
    big = [2 ** 31 - 1, 2 * (2 ** 31 - 1), 999_983 ** 2, 65_537 ** 2 * 3, 2 ** 40, 2 * 3 ** 20,
           6_400_000_007]
    expected = [-1, 1, 1, -1, 1, -1, ls.liouville_slow(6_400_000_007)]
    assert ls.liouville_direct(np.array(big, dtype=np.int64)).tolist() == expected
    with pytest.raises(ValueError):
        ls.liouville_direct(np.array([3, 0]))


@pytest.mark.parametrize("name", MAPS)
def test_script_step_is_the_map(name):
    a, c = MAPS[name]
    x = np.arange(0, 5000, dtype=np.int64)
    expected = list(range(5000))
    for _ in range(K_MAX):
        ls.step_array(x, a, c)
        expected = [T(n, a, c) for n in expected]
        assert x.tolist() == expected
    # the bound used to decide whether a value can leave the table is a bound
    for k in range(1, K_MAX + 1):
        assert max(iterate(n, k, a, c) for n in range(5000)) <= ls.growth_bound(a, k, 5000)


def test_script_control_signs_are_splitmix64_bits():
    """The control sign eps_j(m) is bit j of SplitMix64 at position m, computed here from the
    published constants in plain integers."""
    mask = 2 ** 64 - 1

    def mix(m, seed):
        z = (seed + m * 0x9E3779B97F4A7C15) & mask
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & mask
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & mask
        return z ^ (z >> 31)

    values = np.array(list(range(300)) + [2 ** 31 + 5, 6_400_000_007], dtype=np.int64)
    signs = ls.control_signs(values, seed=12345, count=19)
    assert signs.shape == (len(values), 19)
    for i, m in enumerate(values.tolist()):
        assert signs[i].tolist() == [1 - 2 * ((mix(m, 12345) >> j) & 1) for j in range(19)]
    # roughly balanced, as signs of a pseudo-random sequence should be
    many = ls.control_signs(np.arange(100_000), count=8)
    assert np.abs(many.sum(axis=0)).max() < 4 * 100_000 ** 0.5


# --- 4. the script's sums against brute force ---------------------------------------------------

@pytest.mark.parametrize("name, n_by_k", [
    ("3x+1", {k: N_SMALL for k in range(1, K_MAX + 1)}),
    ("3x-1", {k: N_SMALL for k in range(1, K_MAX + 1)}),
    ("5x+1", {1: N_SMALL, 2: N_SMALL, 3: N_SMALL, 4: N_SMALL, 5: 2 ** 12, 6: 2 ** 11,
              7: 2 ** 10, 8: 2 ** 9}),
])
def test_script_sums_equal_brute_force(lam, name, n_by_k):
    """S_k(N) and every class sum, N = 2^14 (smaller for the cousin at k >= 5, so that the
    reference table reaches T^k(n)).  The script is run twice: with a table that covers every
    value, and with a table that stops at 2^15, so that most values T^k(n) go through its
    trial division; and in several chunks with a different N for different k."""
    a, c = MAPS[name]
    marks = [2 ** 9, 2 ** 12, 2 ** 13, 2 ** 14]
    short_table = ls.liouville_sieve(2 ** 15)
    full = ls.measure(a, c, n_by_k, np.array(lam, dtype=np.int8), checkpoints=marks, chunk=2 ** 12)
    short = ls.measure(a, c, n_by_k, short_table, checkpoints=marks)
    for k, n in n_by_k.items():
        products, images = brute_products(lam, a, c, k, n)
        brute = fold(products, k, n)
        m = n // 2 ** k
        assert brute[0] == (-1) ** k * (m - 1)                     # claim 1, summed
        for result in (full[k], short[k]):
            assert result["class_sums"].tolist() == brute
            assert int(result["class_sums"].sum()) == sum(products)
            for mark in marks:
                if mark <= n:
                    assert result["checkpoints"][mark].tolist() == fold(products, k, mark)
            assert set(result["checkpoints"]) == {mark for mark in marks if mark <= n}
        assert full[k]["overflow"] == 0
        assert short[k]["overflow"] == sum(1 for image in images if image > 2 ** 15)
        assert ls.correlation(a, c, k, n, short_table) == sum(products)
        assert ls.main_term(k, n) == (-1) ** k * (m - 1)
    assert short[K_MAX]["overflow"] > 0


def test_script_sum_at_two_to_the_fourteen_is_not_trivially_zero(lam):
    """The number the comparison above is about, written out: S_1(2^14) for 3x + 1 is the main
    term -(2^13 - 1) plus a deviation that is small next to it but not zero."""
    total = sum(lam[n] * lam[T(n)] for n in range(1, N_SMALL))
    assert total == ls.correlation(3, 1, 1, N_SMALL, ls.liouville_sieve(N_SMALL * 2))
    deviation = total + (N_SMALL // 2 - 1)
    assert deviation != 0 and abs(deviation) < 4 * N_SMALL ** 0.5


def test_script_control_sums_equal_brute_force(lam):
    """The control: lambda at the position T^k(n) replaced by the SplitMix64 sign."""
    n, seeds, seed = 2 ** 11, 11, 777
    table = np.array(lam[:2 ** 16], dtype=np.int8)
    for name, (a, c) in MAPS.items():
        result = ls.measure(a, c, {k: n for k in (1, 3, 5)}, table, seeds=seeds, seed=seed, chunk=2 ** 9)
        for k in (1, 3, 5):
            images = np.array([iterate(i, k, a, c) for i in range(n)], dtype=np.int64)
            eps = ls.control_signs(images, seed, seeds).tolist()
            expected = [[0] * seeds for _ in range(2 ** k)]
            for i in range(n):
                for j in range(seeds):
                    expected[i % 2 ** k][j] += lam[i] * eps[i][j]
            assert result[k]["control"].tolist() == expected, (name, k)


def test_script_rejects_a_table_that_is_too_short_or_a_ragged_n():
    table = ls.liouville_sieve(1000)
    with pytest.raises(ValueError):
        ls.measure(3, 1, {2: 2048}, table)          # n itself is not covered
    with pytest.raises(ValueError):
        ls.measure(3, 1, {3: 500}, table)           # 500 is not a multiple of 8


def test_script_claim_verifiers_report_no_failure():
    for a, c in MAPS.values():
        one = ls.verify_claim_1(6, 200, a, c)
        two = ls.verify_claim_2(6, 5, a, c)
        assert one["checked"] == 6 * 200 and one["failures"] == 0
        assert two["classes"] == sum(2 ** k - 1 for k in range(1, 7))
        assert two["checked"] == two["classes"] * 6
        assert two["failures"] == {"form": 0, "odd": 0, "carry": 0}


def test_script_claim_verifiers_can_fail(monkeypatch):
    """Negative controls: fed a wrong Liouville function or a wrong count of odd steps, the
    script's verifiers report failures."""
    monkeypatch.setattr(ls, "liouville_slow", lambda n: 1)
    one = ls.verify_claim_1(6, 200)
    assert one["failures"] == 3 * 200                 # every odd k
    monkeypatch.undo()
    monkeypatch.setattr(ls, "odd_steps", lambda n, k, a=3, c=1: 0)
    two = ls.verify_claim_2(6, 5)
    assert two["failures"]["odd"] == two["classes"]
    assert two["failures"]["form"] > 0


# --- 4b. an exact relation between the classes ----------------------------------------------------

@pytest.mark.parametrize("name", MAPS)
def test_even_classes_repeat_the_previous_k(lam, name):
    """For n = 2 m: T^k(n) = T^(k-1)(m) and lambda(n) = -lambda(m).  So the sum over the class
    of 2 r' modulo 2^k, n < N, is minus the sum over the class of r' modulo 2^(k-1), n < N/2.
    Only the odd classes are new at each k."""
    a, c = MAPS[name]
    n = 2 ** 12
    for k in range(2, 6):
        here = brute_class_sums(lam, a, c, k, n)
        before = brute_class_sums(lam, a, c, k - 1, n // 2)
        assert [here[2 * r] for r in range(2 ** (k - 1))] == [-v for v in before]


# --- 5. the recorded measurement -----------------------------------------------------------------

@pytest.fixture(scope="module")
def recorded():
    if not RESULTS.exists():
        pytest.skip("results/liouville_step.json is absent: run liouville_step.py to create it")
    return json.loads(RESULTS.read_text(encoding="utf-8"))


def test_recorded_sieve_self_check(recorded):
    check = recorded["sieve_check"]
    assert check["trial_division"]["limit"] >= 100_000 and check["trial_division"]["mismatches"] == 0
    assert check["summatory"]["1e6"] == {"computed": -530, "expected": -530, "ok": True}
    assert check["ok"]


def test_recorded_exact_claims(recorded):
    for name in MAPS:
        claims = recorded["claims"][name]
        assert claims["claim_1"]["k_max"] >= 12 and claims["claim_1"]["failures"] == 0
        assert claims["claim_2"]["k_max"] >= 12 and claims["claim_2"]["t_max"] >= 20
        assert claims["claim_2"]["failures"] == {"form": 0, "odd": 0, "carry": 0}


def test_recorded_rows_are_consistent(recorded):
    """Each row's derived numbers follow from N, k and S, and the class of 0 is exactly the
    main term (claim 1 summed over 2^k t < N)."""
    assert {(row["map"], row["k"]) for row in recorded["rows"]} >= {
        (name, k) for name in MAPS for k in range(1, K_MAX + 1)}
    for row in recorded["rows"]:
        k, n = row["k"], row["N"]
        assert n >= 2 ** 22 and n % 2 ** k == 0
        main = (-1) ** k * (n // 2 ** k - 1)
        assert row["main_term"] == main == row["zero_class_sum"]
        assert row["D"] == row["S"] - main
        assert row["S_over_N"] == pytest.approx(row["S"] / n, abs=1e-15)
        assert row["D_over_sqrt_N"] == pytest.approx(row["D"] / n ** 0.5, abs=1e-12)
        assert row["checkpoints"][-1]["N"] == n and row["checkpoints"][-1]["S"] == row["S"]


def test_recorded_average_is_near_the_prediction(recorded):
    """EVIDENCE, NOT PROOF.  On every 3x + 1 row with N >= 2^22 the measured S_k(N)/N is
    within 0.01 of (-1)^k / 2^k."""
    rows = [row for row in recorded["rows"] if row["map"] == "3x+1" and row["N"] >= 2 ** 22]
    assert len(rows) >= K_MAX
    for row in rows:
        assert abs(row["S"] / row["N"] - (-1) ** row["k"] / 2 ** row["k"]) < 0.01, row["k"]


def test_recorded_class_sums_add_up(recorded):
    """The per-class rows of each (map, k) sum to S, and the class of 0 has ratio (-1)^k."""
    totals = {(row["map"], row["k"]): row["S"] for row in recorded["rows"]}
    seen = {}
    for entry in recorded["classes"]:
        seen.setdefault((entry["map"], entry["k"]), []).append(entry)
    assert {("3x+1", k) for k in (1, 2, 3)} <= set(seen)
    for key, entries in seen.items():
        assert sorted(entry["r"] for entry in entries) == list(range(2 ** key[1]))
        assert sum(entry["sum"] for entry in entries) == totals[key]
        zero = next(entry for entry in entries if entry["r"] == 0)
        assert zero["sum"] == (-1) ** key[1] * zero["size"]
    # the exact relation of test_even_classes_repeat_the_previous_k, on the recorded numbers:
    # class 2r' mod 2^k at N against class r' mod 2^(k-1) at N/2 (two different passes)
    by_class = {(e["map"], e["k"], e["r"]): e for e in recorded["classes"]}
    compared = 0
    for (name, k, r), entry in by_class.items():
        earlier = by_class.get((name, k - 1, r // 2))
        half = str(entry["N"].bit_length() - 2)
        if r % 2 == 0 and earlier is not None and half in earlier["sum_at_checkpoints"]:
            assert entry["sum"] == -earlier["sum_at_checkpoints"][half], (name, k, r)
            compared += 1
    assert compared >= 3 * (2 + 4)
