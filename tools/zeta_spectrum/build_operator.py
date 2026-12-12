"""Build Collatz/Syracuse transfer operators and compute their spectra.

We construct several candidate operators on the odd residues mod 2^B, study
their spectra, and look for level-spacing statistics matching GUE (the
Riemann-zeros / Hilbert-Polya signature) or other RMT ensembles.

Operators built:

  M_perm   Forward Syracuse map mod 2^B as a 0/1 matrix
              S_B(r) = ((3r+1)/2^alpha(r)) mod 2^B
           This map is a *function* but not a permutation (Syracuse is a
           contraction in Z, so reducing mod 2^B drains residues into a
           small attractor).  Its spectrum is mostly 0 with a few unit-circle
           survivors -- the cycle lengths of the limit attractor.

  L_ifs    Inverse Syracuse IFS transfer operator (the natural Ruelle
           operator for this map).  For each y in (Z/2^B Z)_odd with
           y != 0 mod 3, the preimages under S are
              x_alpha = (2^alpha * y - 1) / 3,    valid alpha in Z_>0
           Valid alpha must satisfy 2^alpha * y == 1 mod 3.  We weight
           the alpha-branch by 2^{-alpha} (the Bernoulli mass of that
           inverse step).  Then
              L_ifs[x_alpha, y] += 2^{-alpha}
           up to alpha_max = B + 4.  This operator's leading eigenvalue
           is well below 1 (it's the geometric-mean contraction ratio of
           the inverse IFS).  The full spectrum is what we want.

  P_ifs    Markov-normalized version of L_ifs: divide each column by its
           sum so rows of P_ifs.T sum to 1.  This makes P_ifs a proper
           backward-time Markov chain on (Z/2^B Z)_odd whose stationary
           measure should match the Syracuse 2-adic invariant measure.
           Leading eigenvalue = 1; sub-leading eigenvalues are the
           thing to study (analog of Riemann zeros).

Outputs are pickled to tools/zeta_spectrum/output/spectrum_B{B}.npz.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(exist_ok=True)


# ---------------------------------------------------------------------------
# Syracuse arithmetic
# ---------------------------------------------------------------------------

def v2(n: int) -> int:
    if n <= 0:
        raise ValueError("n must be positive")
    return (n & -n).bit_length() - 1


def syracuse_step(n: int) -> int:
    m = 3 * n + 1
    return m // (m & -m)


def alpha(n: int) -> int:
    return v2(3 * n + 1)


# ---------------------------------------------------------------------------
# Operators
# ---------------------------------------------------------------------------

def odd_residues(B: int) -> np.ndarray:
    return np.arange(1, 1 << B, 2, dtype=np.int64)


def syracuse_forward_matrix(B: int) -> np.ndarray:
    """Forward Syracuse map mod 2^B as a {0,1}-matrix (one 1 per row)."""
    res = odd_residues(B)
    N = len(res)
    M = (1 << B)
    idx_of = {int(r): i for i, r in enumerate(res)}
    A = np.zeros((N, N), dtype=np.float64)
    for r in res:
        m = syracuse_step(int(r)) % M
        if m == 0:
            m = 1  # absorbing handle
        A[idx_of[int(r)], idx_of[m]] = 1.0
    return A


def syracuse_inverse_ifs(B: int, alpha_max_extra: int = 6) -> np.ndarray:
    """Inverse Syracuse IFS transfer operator on (Z/2^B Z)_odd.

    L[x, y] = sum_{alpha valid : x = (2^alpha y - 1)/3} 2^{-alpha}

    Truncated at alpha = B + alpha_max_extra (geometric tail is < 2^{-B-6}).
    """
    res = odd_residues(B)
    N = len(res)
    M = (1 << B)
    idx_of = {int(r): i for i, r in enumerate(res)}

    L = np.zeros((N, N), dtype=np.float64)
    alpha_max = B + alpha_max_extra

    for y in res:
        y_int = int(y)
        # Find smallest alpha with 2^alpha * y == 1 mod 3.
        # y mod 3 in {0, 1, 2}; if 0, no preimages.
        ymod = y_int % 3
        if ymod == 0:
            continue
        # 2^alpha mod 3 cycles: alpha=1 -> 2, alpha=2 -> 1, ...
        # need 2^alpha y == 1 mod 3.
        # If y == 1: need 2^alpha == 1 mod 3 -> alpha even (2,4,...)
        # If y == 2: need 2^alpha == 2 mod 3 -> alpha odd  (1,3,...)
        alpha0 = 2 if ymod == 1 else 1
        for a in range(alpha0, alpha_max + 1, 2):
            num = (1 << a) * y_int - 1
            assert num % 3 == 0, (a, y_int, num)
            x = (num // 3) % M
            if x == 0:
                continue
            if x not in idx_of:
                continue  # x must be odd; (2^a y - 1)/3 is odd when a >= 1 and y odd
            weight = 2.0 ** (-a)
            L[idx_of[x], idx_of[y_int]] += weight

    return L


def normalize_columns(L: np.ndarray) -> np.ndarray:
    """Column-normalize L so each non-zero column sums to 1."""
    cs = L.sum(axis=0)
    cs_safe = np.where(cs > 0, cs, 1.0)
    return L / cs_safe


def normalize_rows(P: np.ndarray) -> np.ndarray:
    rs = P.sum(axis=1, keepdims=True)
    rs_safe = np.where(rs > 0, rs, 1.0)
    return P / rs_safe


# ---------------------------------------------------------------------------
# Spectrum + diagnostics
# ---------------------------------------------------------------------------

def spectrum(A: np.ndarray) -> np.ndarray:
    eigs = np.linalg.eigvals(A)
    order = np.argsort(-np.abs(eigs))
    return eigs[order]


def report_spec(B: int, A: np.ndarray, name: str) -> dict:
    t0 = time.time()
    eigs = spectrum(A)
    dt = time.time() - t0
    mags = np.abs(eigs)
    rank_est = int(np.sum(mags > 1e-10))
    print(f"  [{name:>22s}]  N={A.shape[0]:6d}  diag {dt:5.1f}s  "
          f"|l1|={mags[0]:.5f}  |l2|={mags[1]:.5f}  |l3|={mags[2]:.5f}  "
          f"rank>1e-10={rank_est}  trace={np.trace(A):.4f}")
    return {"name": name, "B": B, "eigs": eigs}


def main():
    Bs = [int(s) for s in sys.argv[1:]] or [6, 8, 10, 12, 13, 14]
    print(f"Computing spectra for B = {Bs}\n")

    for B in Bs:
        N = 1 << (B - 1)
        print(f"=== B = {B}  (N = {N} odd residues) ===")
        results = {}

        A_perm = syracuse_forward_matrix(B)
        results["forward"] = report_spec(B, A_perm, "forward Syracuse")

        L = syracuse_inverse_ifs(B)
        results["L_ifs"] = report_spec(B, L, "inverse IFS L")

        P_back = normalize_columns(L)  # backward Markov chain
        results["P_ifs_col"] = report_spec(B, P_back, "IFS col-normalized")

        P_for = normalize_rows(L)  # forward in alternative direction
        results["P_ifs_row"] = report_spec(B, P_for, "IFS row-normalized")

        outpath = OUT / f"spectrum_B{B}.npz"
        np.savez(
            outpath,
            B=B,
            eigs_forward=results["forward"]["eigs"],
            eigs_L_ifs=results["L_ifs"]["eigs"],
            eigs_P_col=results["P_ifs_col"]["eigs"],
            eigs_P_row=results["P_ifs_row"]["eigs"],
        )
        print(f"  -> saved {outpath}\n")


if __name__ == "__main__":
    main()
