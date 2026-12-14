"""Tests for research/openai-math-results/scripts/multiplicative_basis.py.

The Terras kernel mod p, (K f)(x) = 1/2 f(x/2) + 1/2 f((3x+1)/2), in the basis of multiplicative
characters.  Claims C1-C5 of the script are rebuilt here from scratch (characters from a
brute-force discrete logarithm, sums over the integers with the repo's own Terras step) and
checked to 1e-9 at small primes; the script's functions are then checked against the same
numbers.  The eigenvalue survey (claim C6) is not run here.
"""

import cmath
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from collatz.hilbert import terras_step

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "research" / "openai-math-results" / "scripts"))

import multiplicative_basis as mb  # noqa: E402

PRIMES = (5, 7, 11, 13, 17, 101)
TOL = 1e-9
RESULTS = ROOT / "research" / "openai-math-results" / "results" / "multiplicative_basis.json"


# ---- an independent construction: no function of the script is used below this line ----

def _primitive_root(p):
    for g in range(2, p):
        if len({pow(g, k, p) for k in range(p - 1)}) == p - 1:
            return g
    raise AssertionError(p)


def _characters(p):
    """X[x, j] = chi_j(x) for the p - 1 multiplicative characters mod p; chi(0) = 0; j = 0 trivial."""
    g, n = _primitive_root(p), p - 1
    log = {pow(g, k, p): k for k in range(n)}
    X = np.zeros((p, n), dtype=complex)
    for x in range(1, p):
        for j in range(n):
            X[x, j] = cmath.exp(2j * cmath.pi * ((j * log[x]) % n) / n)
    return X


def _apply(X, p, multiplier=3, shift=1):
    """(K f)(x) = 1/2 f(x/2) + 1/2 f((multiplier x + shift)/2), column by column."""
    inv2 = pow(2, -1, p)
    return np.array([0.5 * X[x * inv2 % p] + 0.5 * X[(multiplier * x + shift) * inv2 % p] for x in range(p)])


def _gram(X, KX, p):
    """G[i, j] = <K chi_j, chi_i> with <f, g> = (1/p) sum_x f(x) conj(g(x))."""
    return X.conj().T @ KX / p


def _orbit_average(X, p, j, N):
    """(1/N) sum_{n=1}^{N} chi_j(T(n)) conj(chi_j(n)), one integer at a time."""
    return sum(X[terras_step(n) % p, j] * X[n % p, j].conjugate() for n in range(1, N + 1)) / N


def _order(a, p):
    k, x = 1, a % p
    while x != 1:
        x, k = x * a % p, k + 1
    return k


# ---- the operator ----

@pytest.mark.parametrize("p", PRIMES)
def test_kernel_row_is_the_terras_map_averaged_over_a_full_period(p):
    K = mb.kernel(p)
    for x in range(p):
        row = np.zeros(p)
        members = [n for n in range(1, 2 * p + 1) if n % p == x]      # one even, one odd
        assert sorted(n % 2 for n in members) == [0, 1]
        for n in members:
            row[terras_step(n) % p] += 0.5
        assert np.array_equal(K[x], row)


@pytest.mark.parametrize("p", PRIMES)
def test_script_character_table_agrees_with_the_independent_one(p):
    X, Y = _characters(p), mb.character_table(p)
    assert Y.shape == (p, p - 1) and np.all(Y[0] == 0)
    for x in range(1, p):
        for y in (2, 3, p - 1):
            assert np.max(np.abs(Y[x * y % p] - Y[x] * Y[y])) < TOL    # multiplicative
    overlap = np.abs(X.conj().T @ Y) / (p - 1)                           # same set of characters
    assert np.max(np.abs(np.sort(overlap, axis=0)[-1] - 1)) < TOL
    assert np.max(np.abs(overlap.sum(axis=0) - 1)) < TOL


# ---- C1: the diagonal entry is an average over integers ----

@pytest.mark.parametrize("p", PRIMES)
def test_c1_orbit_average_equals_the_inner_product_on_full_periods(p):
    X = _characters(p)
    G = _gram(X, _apply(X, p), p)
    for j in range(1, p - 1):
        for m in (1, 2, 3):
            assert abs(_orbit_average(X, p, j, 2 * p * m) - G[j, j]) < TOL


@pytest.mark.parametrize("p", PRIMES)
def test_c1_fails_off_a_full_period(p):
    X = _characters(p)
    G = _gram(X, _apply(X, p), p)
    assert max(abs(_orbit_average(X, p, j, 2 * p + 1) - G[j, j]) for j in range(1, p - 1)) > 1e-4


# ---- C2: the diagonal in closed form ----

@pytest.mark.parametrize("p", PRIMES)
def test_c2_diagonal_closed_form(p):
    X = _characters(p)
    G = _gram(X, _apply(X, p), p)
    for j in range(1, p - 1):
        chi2, chi3 = X[2, j], X[3, j]
        assert abs(G[j, j] - 0.5 * chi2.conjugate() * (1 - (1 + chi3) / p)) < TOL


# ---- C3: flat off-diagonal modulus ----

@pytest.mark.parametrize("p", PRIMES)
def test_c3_off_diagonal_entries_have_modulus_one_over_two_root_p(p):
    X = _characters(p)
    G = _gram(X, _apply(X, p), p)
    for i in range(1, p - 1):
        for j in range(1, p - 1):
            if i != j:
                assert abs(abs(G[i, j]) - 0.5 / math.sqrt(p)) < TOL


@pytest.mark.parametrize("p", PRIMES)
def test_c3_needs_psi_nontrivial(p):
    X = _characters(p)
    G = _gram(X, _apply(X, p), p)
    for j in range(1, p - 1):
        assert abs(abs(G[0, j]) - 0.5 / p) < TOL          # <K chi, chi_0>: modulus 1/(2p), not 1/(2 sqrt p)
        assert abs(abs(G[j, 0]) - 0.5 / p) < TOL          # <K chi_0, psi>


# ---- C4: without the +1 the characters are eigenvectors ----

@pytest.mark.parametrize("p", PRIMES)
def test_c4_characters_are_eigenvectors_of_the_map_without_plus_one(p):
    X = _characters(p)
    K0X = _apply(X, p, 3, 0)
    for j in range(p - 1):
        lam = 0.5 * X[2, j].conjugate() * (1 + X[3, j])
        assert np.max(np.abs(K0X[:, j] - lam * X[:, j])) < TOL


@pytest.mark.parametrize("p", PRIMES)
def test_c4_the_plus_one_also_moves_the_diagonal_by_modulus_one_half(p):
    X = _characters(p)
    G, G0 = _gram(X, _apply(X, p), p), _gram(X, _apply(X, p, 3, 0), p)
    off = ~np.eye(p - 1, dtype=bool)
    assert np.max(np.abs(G0[off])) < TOL                  # K0 is diagonal in this basis
    for j in range(1, p - 1):
        shift = G[j, j] - G0[j, j]
        assert abs(shift + 0.5 * X[2, j].conjugate() * X[3, j]) < TOL
        assert abs(abs(shift) - 0.5) < TOL


# ---- the cousin 5x + 1: the same formulas with 5 in place of 3 (the picture does not separate it) ----

@pytest.mark.parametrize("p", [q for q in PRIMES if q != 5])
def test_cousin_has_the_same_diagonal_and_flat_off_diagonal(p):
    X = _characters(p)
    G = _gram(X, _apply(X, p, 5, 1), p)
    for i in range(1, p - 1):
        chi2, chi5 = X[2, i], X[5, i]
        assert abs(G[i, i] - 0.5 * chi2.conjugate() * (1 - (1 + chi5) / p)) < TOL
        for j in range(1, p - 1):
            if i != j:
                assert abs(abs(G[i, j]) - 0.5 / math.sqrt(p)) < TOL


@pytest.mark.parametrize("p", PRIMES)
def test_bare_plus_one_is_flat_off_the_diagonal_and_minus_one_over_p_on_it(p):
    """The shift f(x) -> f(x + 1) alone: <chi(x + 1), psi(x)> has modulus 1/sqrt(p) for psi != chi
    (both non-trivial) and equals -1/p for psi = chi."""
    X = _characters(p)
    S = np.array([X[(x + 1) % p] for x in range(p)])
    G = _gram(X, S, p)
    for i in range(1, p - 1):
        assert abs(G[i, i] + 1 / p) < TOL
        for j in range(1, p - 1):
            if i != j:
                assert abs(abs(G[i, j]) - 1 / math.sqrt(p)) < TOL


@pytest.mark.parametrize("p", PRIMES)
def test_nontrivial_characters_are_not_an_invariant_subspace(p):
    """(K chi)(0) = 1/2 chi(2)^-1, not 0, and <chi, chi> = (p - 1)/p: the table in the note is K
    seen through the non-trivial characters, not a matrix of K on an invariant subspace."""
    X = _characters(p)
    KX = _apply(X, p)
    G0 = X.conj().T @ X / p
    for j in range(1, p - 1):
        assert abs(KX[0, j] - 0.5 * X[2, j].conjugate()) < TOL
        assert abs(G0[j, j] - (p - 1) / p) < TOL


# ---- C5: Schur ----

@pytest.mark.parametrize("p", PRIMES)
def test_c5_frobenius_norm_and_schur_inequality(p):
    inv2 = pow(2, -1, p)
    K = np.zeros((p, p))
    for x in range(p):
        K[x, x * inv2 % p] += 0.5
        K[x, (3 * x + 1) * inv2 % p] += 0.5
    assert np.array_equal(K, mb.kernel(p))
    assert float(np.sum(K * K)) == (p + 1) / 2            # one row has a single entry 1 (x = -1/2)
    lam = np.linalg.eigvals(K)
    total = float(np.sum(np.abs(lam) ** 2))
    assert total <= (p + 1) / 2 + TOL
    assert (total - 1) / (p - 1) <= 0.5 + TOL             # mean-zero part: root mean square <= 1/sqrt 2


# ---- the script's own path at the same primes ----

@pytest.mark.parametrize("p", PRIMES)
def test_script_check_claims_agrees(p):
    out = mb.check_claims(p)
    for key in ("c1", "c2", "c3", "c3_trivial_psi", "c3_trivial_chi", "c4", "c4_diag_shift", "c5_fro_err"):
        assert out[key] < TOL, key
    assert out["c5_ratio"] <= 1 + TOL
    assert out["c1_off_period"] > 1e-4
    X = _characters(p)
    a, b = np.diag(mb.gram(p)), np.diag(_gram(X, _apply(X, p), p))      # same numbers, order aside
    gaps = np.abs(a[:, None] - b[None, :])
    assert max(np.max(np.min(gaps, axis=0)), np.max(np.min(gaps, axis=1))) < TOL


# ---- exact spectra from the earlier work (pinball vault, results/exact_spectra.txt) ----

def test_spectrum_mod_5_is_golden():
    phi = (1 + math.sqrt(5)) / 2
    lam = np.sort_complex(np.linalg.eigvals(mb.kernel(5)))
    assert np.max(np.abs(lam - np.sort_complex(np.array([1, -phi / 2, 0.5, 1 / (2 * phi), 0], dtype=complex)))) < TOL
    assert abs(np.max(np.abs(mb.mean_zero_spectrum(mb.kernel(5)))) - math.cos(math.pi / 5)) < TOL


@pytest.mark.parametrize("p, factors", [
    (7, ([1, 0], [2, 1], [16, -8, 4, -6, 1])),
    (11, ([2, -1], [2, 1], [64, 0, 16, 0, 8, 0, -1, 0, 1])),
    (13, ([256, 0, 0, 0, -32, 0, 0, 0, 11, 0, 0, 0, -1],)),
])
def test_mean_zero_spectrum_matches_the_earlier_exact_factorisations(p, factors):
    poly = np.array([1.0])
    for f in factors:
        poly = np.polymul(poly, f)
    lam = mb.mean_zero_spectrum(mb.kernel(p))
    assert len(lam) == len(poly) - 1 == p - 1
    assert np.max(np.abs(np.polyval(poly, lam))) < 1e-7 * np.max(np.abs(poly))


# ---- the proved eigenvalue -1/2 chi(2) for chi(3) = -1, seen as a left eigenvector ----

@pytest.mark.parametrize("p", PRIMES)
def test_half_ladder_left_eigenvector(p):
    X = _characters(p)
    lam = np.linalg.eigvals(mb.kernel(p))
    inv2, inv3 = pow(2, -1, p), pow(3, -1, p)
    found = 0
    for j in range(1, p - 1):
        if abs(X[3, j] + 1) > 1e-9:
            continue
        found += 1
        w = np.array([X[(x + inv2) % p, j] - X[(x + 1) % p, j] for x in range(p)])
        # (K^T w)(y) = 1/2 w(2y) + 1/2 w((2y - 1)/3): the two preimages of y
        ktw = np.array([0.5 * w[2 * y % p] + 0.5 * w[(2 * y - 1) * inv3 % p] for y in range(p)])
        target = -0.5 * X[2, j]
        assert np.max(np.abs(ktw - target * w)) < TOL
        assert np.max(np.abs(w)) > 1.0
        assert np.min(np.abs(lam - target)) < 1e-7
        assert abs(np.vdot(X[:, j], w)) / p < TOL         # no component along chi itself
    assert found == ((p - 1) // _order(3, p) if _order(3, p) % 2 == 0 else 0)
    assert len(mb.half_ladder_targets(p)) == found


# ---- helpers of the survey ----

@pytest.mark.parametrize("p", PRIMES)
def test_mirror_kernel_is_the_collatz_kernel_conjugated_by_negation(p):
    K, Km = mb.kernel(p, 3, 1), mb.kernel(p, 3, -1)
    neg = (-np.arange(p)) % p
    assert np.array_equal(Km, K[np.ix_(neg, neg)])
    a, b = (np.sort(np.abs(mb.mean_zero_spectrum(M))) for M in (K, Km))
    assert np.max(np.abs(a - b)) < TOL


def test_free_law_and_kolmogorov_distance():
    assert mb.free_cdf(0.0) == 0 and abs(mb.free_cdf(0.5) - 1 / 3) < 1e-15
    assert abs(mb.free_cdf(mb.INV_SQRT2) - 1) < 1e-12 and mb.free_cdf(0.9) == 1
    n = 1000
    u = (np.arange(n) + 0.5) / n
    sample = np.sqrt(u / (1 + u))                         # exact quantiles of t^2/(1 - t^2)
    d, _, _ = mb.ks_against(sample)
    assert abs(d - 0.5 / n) < 1e-9
    assert mb.ks_two_sample(sample, sample) == 0
    assert abs(mb.ks_two_sample(sample, sample[: n // 2]) - 0.5) < 1e-9
    d_bulk, t_bulk, _ = mb.ks_against(sample, t_max=0.6)
    assert d_bulk <= d + 1e-12 and t_bulk <= 0.6


def test_control_is_seeded_and_transitive():
    a, b, _ = mb.control_maps(101)
    a2, b2, _ = mb.control_maps(101)
    assert np.array_equal(a, a2) and np.array_equal(b, b2)
    assert sorted(a.tolist()) == list(range(101)) and mb.is_transitive(a, b)
    assert not mb.is_transitive(np.arange(7), np.arange(7))
    lam = mb.mean_zero_spectrum(mb.kernel_from_maps(a, b))
    assert len(lam) == 100 and np.max(np.abs(lam)) < 1 - 1e-6


def test_results_file_reports_the_claims_as_confirmed():
    if not RESULTS.exists():
        pytest.skip("run research/openai-math-results/scripts/multiplicative_basis.py first")
    claims = json.loads(RESULTS.read_text(encoding="utf-8"))["claims"]
    for name in ("C1", "C2", "C3", "C4"):
        assert claims[name]["status"] == "confirmed" and claims[name]["max_abs_err"] < TOL
    assert claims["C5"]["status"] == "confirmed"
    assert claims["C5"]["max_ratio_sum_sq_over_frobenius"] <= 1
