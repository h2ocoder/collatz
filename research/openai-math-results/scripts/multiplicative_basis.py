"""The Terras kernel mod p in the basis of multiplicative characters: measurement.

The object.  p is a prime >= 5.  The Markov operator on functions f : Z/p -> C is

    (K f)(x) = 1/2 f(x/2) + 1/2 f((3x + 1)/2)            (division by 2 is mod p).

As a matrix, K[x, x/2] = 1/2 and K[x, (3x+1)/2] = 1/2 (one entry 1 in the row x = -1/2, where
the two branches agree).  It is the exact average of f(T(n) mod p) over the integers n in the
class x mod p when n runs over full periods mod 2p, T the Terras map T(n) = n/2 or (3n+1)/2.

This is the same matrix as the "Terras Markov kernel on Z/p" of the pinball vault
(`research/investigate-pinball-analogy/Colours - Representation Theory.md` section 6b-6c and
`Overnight Log - 2026-09-22.md` entries AJ, AS, AZ on the branch
feature/SCRUM-30_InvestigatePinballAnalogy; code: `scripts/half_circle_ladder.py::circle`,
`scripts/signed_kernel_half_float.py`).  Those scripts are not on this branch, so the kernel is
rebuilt here with the same convention (row x, columns x/2 and (3x+1)/2).

Claims under test (chi a nontrivial multiplicative character mod p with chi(0) = 0, and
<f, g> = (1/p) sum_x f(x) conj(g(x))):

  C1  (1/N) sum_{n=1}^{N} chi(T(n)) conj(chi(n)) = <K chi, chi>  whenever 2p divides N.
  C2  <K chi, chi> = 1/2 conj(chi(2)) [1 - (1 + chi(3))/p].
  C3  |<K chi, psi>| = 1/(2 sqrt p) for nontrivial psi != chi  (a Jacobi sum).
  C4  for the map without the +1, (K0 f)(x) = 1/2 f(x/2) + 1/2 f(3x/2), every chi is an
      eigenvector with eigenvalue 1/2 conj(chi(2)) (1 + chi(3)).
  C5  (Schur) sum_i |lambda_i|^2 <= ||K||_F^2 = (p + 1)/2.
  C6  (a hypothesis, not a claim) K = (P1 + P2)/2 with P1, P2 permutation matrices.  If they
      behaved like free Haar unitaries, the eigenvalues on mean-zero functions would fill the
      disc of radius 1/sqrt 2 with the Haagerup-Larsen law: the fraction with |lambda| <= t is
      t^2/(1 - t^2) for 0 <= t <= 1/sqrt 2, and the second-largest eigenvalue modulus rho(p)
      would tend to 1/sqrt 2 = 0.70711.

What is measured for C6
  (a) rho(p) for every prime 5 <= p <= P_MAX and a sparse sample of larger primes, binned.
  (b) the radial distribution of the p - 1 mean-zero eigenvalue moduli against t^2/(1 - t^2):
      the largest absolute gap between the two distribution functions (Kolmogorov distance).
  (c) the same for a control K_rand = (Q1 + Q2)/2 with Q1, Q2 independent uniform random
      permutation matrices of the same size (fixed seed, redrawn until the pair is transitive
      so that "mean-zero" removes the only eigenvalue 1).
  (d) the same for the mirror 3x - 1 and the cousin 5x + 1 (cousin from p = 7).

Also checked, because the earlier work proved it: for chi(3) = -1 the number -1/2 chi(2) is an
eigenvalue of K.  In this basis the eigenvector is a LEFT eigenvector (a row vector, an
eigenvector of the transpose): w_chi(x) = chi(x + 1/2) - chi(x + 1), two shifted copies of chi,
centred at -1/2 (where the branches agree) and -1 (the fixed point of the odd branch).

What a finite computation can and cannot say.  C1-C5 are identities; the script reports the
largest numerical error over the primes tested.  C6 is a statement about a limit; the script
reports what the primes computed do.  Eigenvalues come from numpy's dense solver in double
precision; the mirror kernel is the Collatz kernel conjugated by x -> -x, so the difference
between the two computed spectra is a direct measure of the rounding error.

Nothing here is tuned: a mismatch is reported, never adjusted.

Run (measured: 40 minutes on 12 processes, about 1 GB per process at the largest primes; the
ten sparse primes above 3000 and the primes above 2700 are the first 28 minutes of it):

    python -X utf8 research/openai-math-results/scripts/multiplicative_basis.py
    python -X utf8 research/openai-math-results/scripts/multiplicative_basis.py --quick   # seconds, p <= 600

Output: tables on stdout and `research/openai-math-results/results/multiplicative_basis.json`.
"""
from __future__ import annotations

import os

for _var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_var, "1")       # one BLAS thread per process; the pool does the rest

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

SEED = 20261212
INV_SQRT2 = 1.0 / math.sqrt(2.0)
FREE_SECOND_MOMENT = 1.0 - math.log(2.0)          # mean of |lambda|^2 under the Haagerup-Larsen law
GRID = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.65, 0.68, 0.69, 0.70, INV_SQRT2)
BULK_EDGE = 0.6                                   # "bulk" Kolmogorov distance: t <= 0.6 only
BIN_EDGES = (5, 100, 300, 1000, 2000)             # the last dense bin runs to P_MAX
KINDS = ("collatz", "mirror", "cousin", "control")
MAPS = {"collatz": (3, 1), "mirror": (3, -1), "cousin": (5, 1)}
HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"


# ---------------------------------------------------------------------------
# arithmetic
# ---------------------------------------------------------------------------

def primes_between(lo: int, hi: int) -> list[int]:
    """All primes p with lo <= p <= hi."""
    if hi < 2:
        return []
    sieve = np.ones(hi + 1, dtype=bool)
    sieve[:2] = False
    for i in range(2, math.isqrt(hi) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    return [int(p) for p in np.nonzero(sieve)[0] if p >= lo]


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    return all(n % d for d in range(2, math.isqrt(n) + 1))


def first_prime_at_least(n: int) -> int:
    while not is_prime(n):
        n += 1
    return n


def prime_factors(n: int) -> list[int]:
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def primitive_root(p: int) -> int:
    """The least primitive root mod the prime p."""
    factors = prime_factors(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in factors):
            return g
    raise ValueError(f"no primitive root mod {p}")


def dlog_table(p: int) -> np.ndarray:
    """dl[x] = k with g^k = x mod p for x = 1 .. p-1 (g the least primitive root); dl[0] = -1."""
    g = primitive_root(p)
    dl = np.full(p, -1, dtype=np.int64)
    x = 1
    for k in range(p - 1):
        dl[x] = k
        x = x * g % p
    return dl


def multiplicative_order(a: int, p: int) -> int:
    n = p - 1
    for q in prime_factors(n):
        while n % q == 0 and pow(a, n // q, p) == 1:
            n //= q
    return n


def character_table(p: int) -> np.ndarray:
    """X[x, j] = chi_j(x): the p - 1 multiplicative characters mod p, chi_j(g^k) = e(jk/(p-1)).

    Row 0 is zero (chi(0) = 0, also for the trivial character j = 0).
    """
    n = p - 1
    dl = dlog_table(p)
    X = np.zeros((p, n), dtype=complex)
    k = dl[1:]
    X[1:, :] = np.exp(2j * np.pi * ((k[:, None] * np.arange(n)[None, :]) % n) / n)
    return X


# ---------------------------------------------------------------------------
# the kernel
# ---------------------------------------------------------------------------

def terras(n):
    """T(n) = n/2 for even n, (3n + 1)/2 for odd n; integers or integer arrays."""
    n = np.asarray(n, dtype=np.int64)
    return np.where(n % 2 == 0, n // 2, (3 * n + 1) // 2)


def branch_maps(p: int, q: int = 3, c: int = 1) -> tuple[np.ndarray, np.ndarray]:
    """Index arrays (e, o): e[x] = x/2 and o[x] = (q x + c)/2 mod p."""
    inv2 = (p + 1) // 2
    x = np.arange(p, dtype=np.int64)
    return x * inv2 % p, (q * x + c) * inv2 % p


def kernel_from_maps(e: np.ndarray, o: np.ndarray) -> np.ndarray:
    """K with (K f)(x) = 1/2 f(e[x]) + 1/2 f(o[x])."""
    p = len(e)
    x = np.arange(p)
    M = np.zeros((p, p))
    M[x, e] += 0.5
    M[x, o] += 0.5
    return M


def kernel(p: int, q: int = 3, c: int = 1) -> np.ndarray:
    """The kernel of n -> n/2 or (q n + c)/2 mod p: (K f)(x) = 1/2 f(x/2) + 1/2 f((qx + c)/2)."""
    return kernel_from_maps(*branch_maps(p, q, c))


def is_transitive(a: np.ndarray, b: np.ndarray) -> bool:
    """Do the two permutations move the point 0 to every point?"""
    al, bl = a.tolist(), b.tolist()
    seen = [False] * len(al)
    seen[0] = True
    stack, count = [0], 1
    while stack:
        x = stack.pop()
        for y in (al[x], bl[x]):
            if not seen[y]:
                seen[y] = True
                stack.append(y)
                count += 1
    return count == len(al)


def control_maps(p: int, seed: int = SEED) -> tuple[np.ndarray, np.ndarray, int]:
    """Two independent uniform permutations of Z/p (seeded by (seed, p)), redrawn until transitive.

    Returns (a, b, number of redraws).
    """
    rng = np.random.default_rng([seed, p])
    redraws = 0
    while True:
        a, b = rng.permutation(p), rng.permutation(p)
        if is_transitive(a, b):
            return a, b, redraws
        redraws += 1


def gram(p: int, q: int = 3, c: int = 1) -> np.ndarray:
    """G[i, j] = <K chi_j, chi_i> = (1/p) sum_x (K chi_j)(x) conj(chi_i(x)), i, j = 0 .. p-2."""
    X = character_table(p)
    e, o = branch_maps(p, q, c)
    return X.conj().T @ (0.5 * (X[e] + X[o])) / p


def orbit_averages(X: np.ndarray, N: int, chunk: int = 1024) -> np.ndarray:
    """(1/N) sum_{n=1}^{N} chi_j(T(n)) conj(chi_j(n)) for every j, summed over the integers."""
    p = X.shape[0]
    total = np.zeros(X.shape[1], dtype=complex)
    for lo in range(1, N + 1, chunk):
        n = np.arange(lo, min(N, lo + chunk - 1) + 1, dtype=np.int64)
        total += np.einsum("nj,nj->j", X[terras(n) % p], X[n % p].conj())
    return total / N


def half_ladder_targets(p: int) -> np.ndarray:
    """The numbers -1/2 chi(2), one for each character chi mod p with chi(3) = -1 (may repeat)."""
    n = p - 1
    dl = dlog_table(p)
    j = np.arange(n, dtype=np.int64)
    sel = (j * int(dl[3])) % n == n // 2
    return -0.5 * np.exp(2j * np.pi * ((j[sel] * int(dl[2])) % n) / n)


# ---------------------------------------------------------------------------
# C1 - C5 at one prime
# ---------------------------------------------------------------------------

def check_claims(p: int, multiples: tuple[int, ...] = (1, 3)) -> dict:
    """Largest numerical error of each of C1-C5 at the prime p, over all nontrivial characters."""
    n = p - 1
    X = character_table(p)
    e, o = branch_maps(p, 3, 1)
    G = X.conj().T @ (0.5 * (X[e] + X[o])) / p         # G[i, j] = <K chi_j, chi_i>
    chi2c, chi3 = np.conj(X[2]), X[3]
    d = np.diag(G)
    out: dict = {"p": p}

    # C2: the diagonal
    closed = 0.5 * chi2c * (1 - (1 + chi3) / p)
    out["c2"] = float(np.max(np.abs(d[1:] - closed[1:])))

    # C1: the same number as an average over integers, N a multiple of 2p
    c1 = 0.0
    for m in multiples:
        avg = orbit_averages(X, 2 * p * m)
        c1 = max(c1, float(np.max(np.abs(avg[1:] - d[1:]))))
    out["c1"] = c1
    out["c1_off_period"] = float(np.max(np.abs(orbit_averages(X, 2 * p + 1)[1:] - d[1:])))

    # C3: off-diagonal moduli
    A = np.abs(G[1:, 1:])
    off = ~np.eye(n - 1, dtype=bool)
    out["c3"] = float(np.max(np.abs(A[off] - 0.5 / math.sqrt(p))))
    out["c3_trivial_psi"] = float(np.max(np.abs(np.abs(G[0, 1:]) - 0.5 / p)))   # <K chi, chi_0>
    out["c3_trivial_chi"] = float(np.max(np.abs(np.abs(G[1:, 0]) - 0.5 / p)))   # <K chi_0, psi>

    # C4: without the +1 every character is an eigenvector
    e0, o0 = branch_maps(p, 3, 0)
    lam0 = 0.5 * chi2c * (1 + chi3)
    out["c4"] = float(np.max(np.abs(0.5 * (X[e0] + X[o0]) - X * lam0[None, :])))
    # ... and the diagonal of K differs from the diagonal of K0 by exactly -1/2 conj(chi(2)) chi(3)
    shift = d - lam0 * (p - 1) / p                    # <K chi, chi> - <K0 chi, chi>
    out["c4_diag_shift"] = float(np.max(np.abs(shift[1:] + 0.5 * chi2c[1:] * chi3[1:])))
    out["c4_diag_shift_modulus_min"] = float(np.min(np.abs(shift[1:])))
    out["c4_diag_shift_modulus_max"] = float(np.max(np.abs(shift[1:])))

    # C5: Schur
    K = kernel_from_maps(e, o)
    ev = np.linalg.eigvals(K)
    fro2 = float(np.sum(K * K))
    out["c5_fro_err"] = abs(fro2 - (p + 1) / 2)
    out["c5_ratio"] = float(np.sum(np.abs(ev) ** 2) / fro2)     # must be <= 1

    # the proved eigenvalue -1/2 chi(2) for chi(3) = -1: left eigenvector chi(x + 1/2) - chi(x + 1)
    sel = np.abs(chi3 + 1) < 1e-9
    out["ladder_characters"] = int(sel.sum())
    if sel.any():
        x = np.arange(p)
        W = X[(x + (p + 1) // 2) % p][:, sel] - X[(x + 1) % p][:, sel]
        KTW = np.zeros_like(W)
        KTW[e] += 0.5 * W
        KTW[o] += 0.5 * W
        target = -0.5 * X[2][sel]
        out["ladder_left_residual"] = float(np.max(np.abs(KTW - W * target[None, :])))
        out["ladder_left_norm_min"] = float(np.min(np.max(np.abs(W), axis=0)))
        out["ladder_spec_dist"] = float(np.max(np.min(np.abs(ev[None, :] - target[:, None]), axis=1)))
        coeff = np.abs(X.conj().T @ W / p)            # |<w_chi, psi>| in the character basis
        out["ladder_own_coefficient_max"] = float(np.max(coeff[sel, np.arange(int(sel.sum()))]))
    return out


# ---------------------------------------------------------------------------
# spectra
# ---------------------------------------------------------------------------

def free_cdf(t):
    """Haagerup-Larsen radial law of (U + V)/2: fraction of eigenvalues with |lambda| <= t."""
    t = np.asarray(t, dtype=float)
    s = np.clip(t, 0.0, INV_SQRT2)
    return np.where(t >= INV_SQRT2, 1.0, np.minimum(1.0, s * s / (1.0 - s * s)))


def mean_zero_spectrum(M: np.ndarray) -> np.ndarray:
    """Eigenvalues of the doubly stochastic matrix M with one eigenvalue 1 (the constants) removed."""
    ev = np.linalg.eigvals(M)
    i = int(np.argmin(np.abs(ev - 1.0)))
    if abs(ev[i] - 1.0) > 1e-8:
        raise ArithmeticError("no eigenvalue 1 found")
    return np.delete(ev, i)


def ks_against(r: np.ndarray, cdf=free_cdf, t_max: float | None = None) -> tuple[float, float, float]:
    """Kolmogorov distance between the empirical law of the sorted sample r and cdf.

    Returns (distance, t where it is attained, signed gap: empirical minus cdf).  With t_max the
    supremum is over t <= t_max only (ranks still refer to the whole sample).
    """
    n = len(r)
    Fv = cdf(r)
    above = np.arange(1, n + 1) / n - Fv              # at each point, after its jump
    below = np.arange(0, n) / n - Fv                  # just before each point
    ts = r
    if t_max is not None:
        k = int(np.searchsorted(r, t_max, side="right"))
        end = k / n - float(cdf(t_max))               # the gap at t_max itself
        above, below, ts = np.append(above[:k], end), np.append(below[:k], end), np.append(r[:k], t_max)
    i, j = int(np.argmax(above)), int(np.argmin(below))
    if above[i] >= -below[j]:
        return float(above[i]), float(ts[i]), float(above[i])
    return float(-below[j]), float(ts[j]), float(below[j])


def ks_two_sample(a: np.ndarray, b: np.ndarray) -> float:
    """Kolmogorov distance between the empirical laws of two sorted samples."""
    pts = np.concatenate([a, b])
    return float(np.max(np.abs(np.searchsorted(a, pts, side="right") / len(a)
                               - np.searchsorted(b, pts, side="right") / len(b))))


def summarize(ev: np.ndarray) -> dict:
    """Numbers quoted from one mean-zero spectrum."""
    r = np.sort(np.abs(ev))
    n = len(r)
    ks, ks_t, ks_gap = ks_against(r)
    bulk, bulk_t, bulk_gap = ks_against(r, t_max=BULK_EDGE)
    return {
        "rho": float(r[-1]),
        "n_unit": int(np.sum(r > 1 - 1e-8)),          # further eigenvalues of modulus 1 (0 expected)
        "ks": ks, "ks_t": ks_t, "ks_gap": ks_gap,
        "ks_bulk": bulk, "ks_bulk_t": bulk_t, "ks_bulk_gap": bulk_gap,
        "m2": float(np.mean(r * r)),
        "frac_above": float(np.mean(r > INV_SQRT2)),
        "cdf_070": float(np.searchsorted(r, 0.70 + 1e-9, side="right") / n),
        "cdf": [float(np.searchsorted(r, t + 1e-9, side="right") / n) for t in GRID],   # atoms at 1/2 counted in
        "n_zero_1e-6": int(np.sum(r < 1e-6)), "n_zero_1e-3": int(np.sum(r < 1e-3)),
        "n_plus_half": int(np.sum(np.abs(ev - 0.5) < 1e-7)),
        "n_minus_half": int(np.sum(np.abs(ev + 0.5) < 1e-7)),
        "n_circle_half": int(np.sum(np.abs(np.abs(ev) - 0.5) < 1e-7)),
    }


def spectrum_job(args: tuple[int, str]) -> dict:
    """One (prime, kind) eigenvalue computation; returns the summary and the sorted moduli."""
    p, kind = args
    t0 = time.time()
    extra: dict = {}
    if kind == "control":
        e, o, redraws = control_maps(p)
        extra["redraws"] = redraws
    else:
        e, o = branch_maps(p, *MAPS[kind])
    M = kernel_from_maps(e, o)
    fro2 = float(np.sum(M * M))
    ev = mean_zero_spectrum(M)
    out = {"p": p, "kind": kind, **summarize(ev), **extra}
    out["fro2"] = fro2
    out["schur_ratio"] = float((np.sum(np.abs(ev) ** 2) + 1.0) / fro2)
    if kind == "collatz":
        out["fro2_err"] = abs(fro2 - (p + 1) / 2)
        ord3 = multiplicative_order(3, p)
        out["ord3"] = ord3
        out["ladder_characters"] = (p - 1) // ord3 if ord3 % 2 == 0 else 0
        if ord3 % 2 == 0:
            target = np.unique(np.round(half_ladder_targets(p), 12))
            out["ladder_spec_dist"] = float(np.max(np.min(np.abs(ev[None, :] - target[:, None]), axis=1)))
    if kind == "mirror":
        # the mirror kernel is the Collatz kernel conjugated by x -> -x: check it on the index maps
        ec, oc = branch_maps(p, 3, 1)
        neg = (-np.arange(p)) % p
        out["conjugate_exact"] = bool(np.array_equal(e, neg[ec[neg]]) and np.array_equal(o, neg[oc[neg]]))
    out["moduli"] = np.sort(np.abs(ev))
    out["seconds"] = time.time() - t0
    return out


def claims_job(p: int) -> dict:
    t0 = time.time()
    out = check_claims(p)
    out["seconds"] = time.time() - t0
    return out


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------

def bin_rows(rows: list[dict], edges: list[tuple[int, int, str]]) -> list[dict]:
    """Binned statistics of rho (and of the Kolmogorov distances) for one kind."""
    out = []
    for lo, hi, label in edges:
        sel = [r for r in rows if lo <= r["p"] <= hi]
        if not sel:
            continue
        rho = np.array([r["rho"] for r in sel])
        imin, imax = int(np.argmin(rho)), int(np.argmax(rho))
        out.append({
            "bin": label, "lo": lo, "hi": hi, "n": len(sel),
            "mean": float(rho.mean()), "sd": float(rho.std(ddof=1)) if len(sel) > 1 else 0.0,
            "sem": float(rho.std(ddof=1) / math.sqrt(len(sel))) if len(sel) > 1 else 0.0,
            "median": float(np.median(rho)),
            "min": float(rho[imin]), "min_p": sel[imin]["p"],
            "max": float(rho[imax]), "max_p": sel[imax]["p"],
            "frac_above_inv_sqrt2": float(np.mean(rho > INV_SQRT2)),
            "mean_ks": float(np.mean([r["ks"] for r in sel])),
            "mean_ks_bulk": float(np.mean([r["ks_bulk"] for r in sel])),
            "mean_m2": float(np.mean([r["m2"] for r in sel])),
        })
    return out


def trend(rows: list[dict], p_min: int) -> dict:
    """Least-squares slope of rho against ln p over the primes p >= p_min, with its standard error."""
    sel = [r for r in rows if r["p"] >= p_min]
    x = np.log([r["p"] for r in sel])
    y = np.array([r["rho"] for r in sel])
    xc = x - x.mean()
    slope = float(np.sum(xc * (y - y.mean())) / np.sum(xc * xc))
    resid = y - y.mean() - slope * xc
    se = float(math.sqrt(np.sum(resid ** 2) / (len(sel) - 2) / np.sum(xc * xc)))
    return {"p_min": p_min, "n": len(sel), "mean": float(y.mean()), "median": float(np.median(y)),
            "sem": float(y.std(ddof=1) / math.sqrt(len(sel))),
            "slope_per_ln_p": slope, "slope_se": se,
            "gap_to_inv_sqrt2": float(INV_SQRT2 - y.mean())}


def fmt_bins(kind: str, bins: list[dict]) -> str:
    lines = []
    for b in bins:
        lines.append(f"  {kind:<8} {b['bin']:<22} {b['n']:>4}  {b['mean']:.4f}  {b['sd']:.4f}  {b['sem']:.4f}  "
                     f"{b['median']:.4f}  {b['min']:.4f} ({b['min_p']:>4})  {b['max']:.4f} ({b['max_p']:>4})  "
                     f"{b['frac_above_inv_sqrt2']:.2f}   {b['mean_ks']:.4f}  {b['mean_ks_bulk']:.4f}")
    return "\n".join(lines)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--pmax", type=int, default=3000, help="dense eigenvalues for every prime 5 <= p <= pmax")
    ap.add_argument("--sparse", type=str, default="3500:8000:500",
                    help="lo:hi:step, the first prime at or above each grid point; '' for none")
    ap.add_argument("--claims-pmax", type=int, default=1000, help="C1-C5 for every prime 5 <= p <= this")
    ap.add_argument("--claims-extra", type=str, default="1999,2999", help="further primes for C1-C5")
    ap.add_argument("--workers", type=int, default=min(12, max(1, (os.cpu_count() or 2) // 2)))
    ap.add_argument("--quick", action="store_true", help="p <= 600, no sparse sample (about a minute)")
    ap.add_argument("--earlier", type=str, default="",
                    help="optional path to the earlier survey lambda2_to_20000.json, for a side-by-side")
    ap.add_argument("--out", type=str, default=str(RESULTS / "multiplicative_basis.json"))
    args = ap.parse_args()
    if args.quick:
        args.pmax, args.sparse, args.claims_pmax, args.claims_extra = 600, "", 200, ""

    t_start = time.time()
    dense = primes_between(5, args.pmax)
    sparse: list[int] = []
    if args.sparse:
        lo, hi, step = (int(v) for v in args.sparse.split(":"))
        sparse = sorted({first_prime_at_least(k) for k in range(lo, hi + 1, step)} - set(dense))
    claim_primes = sorted(set(primes_between(5, args.claims_pmax))
                          | {int(v) for v in args.claims_extra.split(",") if v})
    all_primes = dense + sparse
    jobs = [(p, kind) for p in sorted(all_primes, reverse=True) for kind in KINDS
            if not (kind == "cousin" and p == 5)]
    print(f"Terras kernel mod p in the multiplicative basis: {len(dense)} primes 5..{args.pmax}"
          f" + sparse {sparse}; C1-C5 on {len(claim_primes)} primes; {args.workers} processes, seed {SEED}",
          flush=True)

    spectra: dict[tuple[int, str], dict] = {}
    claims: list[dict] = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(spectrum_job, j) for j in jobs]
        futures += [pool.submit(claims_job, p) for p in sorted(claim_primes, reverse=True)]
        done = 0
        for fut in as_completed(futures):
            res = fut.result()
            if "kind" in res:
                spectra[(res["p"], res["kind"])] = res
            else:
                claims.append(res)
            done += 1
            if done % 200 == 0 or done == len(futures):
                print(f"   {done}/{len(futures)} jobs ({time.time() - t_start:.0f}s)", flush=True)
    claims.sort(key=lambda c: c["p"])

    # ---- C1-C5 ----
    def worst(key: str) -> dict:
        vals = [(c[key], c["p"]) for c in claims if key in c]
        v, p = max(vals)
        return {"max_abs_err": v, "at_p": p, "n_primes": len(vals)}

    tol = 1e-9
    c_summary = {
        "primes": f"all {len(primes_between(5, args.claims_pmax))} primes 5..{args.claims_pmax}"
                  + (f" and {args.claims_extra}" if args.claims_extra else ""),
        "n_primes": len(claims), "p_min": claims[0]["p"], "p_max": claims[-1]["p"], "tolerance": tol,
        "C1": {**worst("c1"), "N": "2p and 6p", "all_nontrivial_characters": True,
               "off_period_N_2p_plus_1_min_dev": min(c["c1_off_period"] for c in claims),
               "off_period_N_2p_plus_1_max_dev": max(c["c1_off_period"] for c in claims)},
        "C2": worst("c2"),
        "C3": {**worst("c3"), "trivial_psi_modulus_is_1_over_2p": worst("c3_trivial_psi"),
               "trivial_chi_modulus_is_1_over_2p": worst("c3_trivial_chi")},
        "C4": {**worst("c4"), "diag_shift_is_minus_half_conj_chi2_chi3": worst("c4_diag_shift"),
               "diag_shift_modulus_min": min(c["c4_diag_shift_modulus_min"] for c in claims),
               "diag_shift_modulus_max": max(c["c4_diag_shift_modulus_max"] for c in claims)},
        "C5": {"frobenius_is_p_plus_1_over_2": worst("c5_fro_err"),
               "max_ratio_sum_sq_over_frobenius": max(c["c5_ratio"] for c in claims),
               "min_ratio_sum_sq_over_frobenius": min(c["c5_ratio"] for c in claims)},
        "half_ladder_left_eigenvector": {
            "formula": "w_chi(x) = chi(x + 1/2) - chi(x + 1), K^T w_chi = -1/2 chi(2) w_chi when chi(3) = -1",
            "primes_with_such_chi": sum(1 for c in claims if c["ladder_characters"]),
            "characters_checked": sum(c["ladder_characters"] for c in claims),
            "residual": worst("ladder_left_residual") if any("ladder_left_residual" in c for c in claims) else None,
            "min_sup_norm_of_w": min((c["ladder_left_norm_min"] for c in claims if "ladder_left_norm_min" in c),
                                     default=None),
            "distance_to_computed_spectrum": worst("ladder_spec_dist")
            if any("ladder_spec_dist" in c for c in claims) else None,
            "coefficient_on_chi_itself": worst("ladder_own_coefficient_max")
            if any("ladder_own_coefficient_max" in c for c in claims) else None,
        },
    }
    for name in ("C1", "C2", "C3", "C4"):
        c_summary[name]["status"] = "confirmed" if c_summary[name]["max_abs_err"] < tol else "REFUTED"
    c_summary["C5"]["status"] = ("confirmed" if c_summary["C5"]["frobenius_is_p_plus_1_over_2"]["max_abs_err"] < tol
                                 and c_summary["C5"]["max_ratio_sum_sq_over_frobenius"] <= 1 + tol else "REFUTED")

    print(f"\nC1-C5, {c_summary['primes']} ({len(claims)} primes), every nontrivial character; tolerance {tol:g}")
    print(f"  C1  orbit average = <K chi, chi> at N = 2p, 6p        max err {c_summary['C1']['max_abs_err']:.2e}"
          f" (p = {c_summary['C1']['at_p']})   {c_summary['C1']['status']}")
    print(f"      (at N = 2p + 1 the two differ by {c_summary['C1']['off_period_N_2p_plus_1_min_dev']:.1e}"
          f" to {c_summary['C1']['off_period_N_2p_plus_1_max_dev']:.1e}: full periods are needed)")
    print(f"  C2  <K chi, chi> = 1/2 conj chi(2) [1 - (1 + chi(3))/p]   max err {c_summary['C2']['max_abs_err']:.2e}"
          f" (p = {c_summary['C2']['at_p']})   {c_summary['C2']['status']}")
    print(f"  C3  |<K chi, psi>| = 1/(2 sqrt p), psi != chi nontrivial  max err {c_summary['C3']['max_abs_err']:.2e}"
          f" (p = {c_summary['C3']['at_p']})   {c_summary['C3']['status']}")
    print(f"      (against the trivial character the modulus is 1/(2p): err"
          f" {c_summary['C3']['trivial_psi_modulus_is_1_over_2p']['max_abs_err']:.1e})")
    print(f"  C4  K0 chi = 1/2 conj chi(2) (1 + chi(3)) chi              max err {c_summary['C4']['max_abs_err']:.2e}"
          f" (p = {c_summary['C4']['at_p']})   {c_summary['C4']['status']}")
    print(f"      (diagonal of K minus diagonal of K0 = -1/2 conj chi(2) chi(3), modulus"
          f" {c_summary['C4']['diag_shift_modulus_min']:.6f}..{c_summary['C4']['diag_shift_modulus_max']:.6f},"
          f" err {c_summary['C4']['diag_shift_is_minus_half_conj_chi2_chi3']['max_abs_err']:.1e}:"
          f" the +1 also removes chi(3) from the diagonal)")
    print(f"  C5  ||K||_F^2 = (p+1)/2 (err {c_summary['C5']['frobenius_is_p_plus_1_over_2']['max_abs_err']:.1e});"
          f" sum |lambda|^2 / ||K||_F^2 in [{c_summary['C5']['min_ratio_sum_sq_over_frobenius']:.4f},"
          f" {c_summary['C5']['max_ratio_sum_sq_over_frobenius']:.4f}] <= 1   {c_summary['C5']['status']}")
    lad = c_summary["half_ladder_left_eigenvector"]
    if lad["residual"]:
        print(f"  ladder  K^T w = -1/2 chi(2) w for w(x) = chi(x + 1/2) - chi(x + 1), chi(3) = -1:"
              f" {lad['characters_checked']} characters at {lad['primes_with_such_chi']} primes,"
              f" residual {lad['residual']['max_abs_err']:.1e}, w never zero (min sup norm {lad['min_sup_norm_of_w']:.3f}),"
              f" -1/2 chi(2) within {lad['distance_to_computed_spectrum']['max_abs_err']:.1e} of the computed spectrum")

    # ---- C6 ----
    by_kind = {k: sorted((s for (_, kk), s in spectra.items() if kk == k), key=lambda s: s["p"]) for k in KINDS}
    edges = [(BIN_EDGES[i], BIN_EDGES[i + 1] - 1, f"{BIN_EDGES[i]}-{BIN_EDGES[i + 1] - 1}")
             for i in range(len(BIN_EDGES) - 1) if BIN_EDGES[i] <= args.pmax]
    edges = [(lo, min(hi, args.pmax), f"{lo}-{min(hi, args.pmax)}") for lo, hi, _ in edges]
    if args.pmax > BIN_EDGES[-1]:
        edges.append((BIN_EDGES[-1], args.pmax, f"{BIN_EDGES[-1]}-{args.pmax}"))
    if sparse:
        edges.append((args.pmax + 1, max(sparse), f"{sparse[0]}-{sparse[-1]} (sparse, {len(sparse)})"))
    bins = {k: bin_rows(by_kind[k], edges) for k in KINDS}
    p_trend = 300 if args.pmax >= 1000 else 50
    trends = {k: trend(by_kind[k], p_trend) for k in KINDS}
    p_large = 1000 if args.pmax >= 2000 else args.pmax // 2
    large = {k: trend(by_kind[k], p_large) for k in KINDS}

    print(f"\nC6(a) second-largest eigenvalue modulus rho(p); 1/sqrt 2 = {INV_SQRT2:.4f}")
    print("  kind     primes                    n  mean    sd      sem     median  min (p)        max (p)"
          "        >1/√2  KS      KS(t<=0.6)")
    for k in KINDS:
        print(fmt_bins(k, bins[k]))
    print(f"\n  trend over p >= {p_trend} (slope of rho against ln p) and level over p >= {p_large}:")
    for k in KINDS:
        tr, lg = trends[k], large[k]
        print(f"  {k:<8} slope {tr['slope_per_ln_p']:+.4f} ± {tr['slope_se']:.4f};  p >= {p_large}: n = {lg['n']},"
              f" mean {lg['mean']:.4f} ± {lg['sem']:.4f}, median {lg['median']:.4f},"
              f" 1/sqrt2 - mean = {lg['gap_to_inv_sqrt2']:+.4f} ({lg['gap_to_inv_sqrt2'] / lg['sem']:+.1f} sem)")

    extremes = {}
    for k in KINDS:
        srt = sorted(by_kind[k], key=lambda s: s["rho"])
        extremes[k] = {"smallest": [[s["p"], round(s["rho"], 6)] for s in srt[:10]],
                       "largest": [[s["p"], round(s["rho"], 6)] for s in srt[::-1][:10]]}
    print("\n  primes with the largest rho (Collatz): " + ", ".join(f"{p} ({r:.4f})" for p, r in extremes["collatz"]["largest"]))
    print("  primes with the smallest rho (Collatz): " + ", ".join(f"{p} ({r:.4f})" for p, r in extremes["collatz"]["smallest"]))

    # radial law
    radial_primes = (dense[-4:] if len(dense) >= 4 else dense) + sparse
    print(f"\nC6(b) radial law: fraction of the p - 1 mean-zero eigenvalues with |lambda| <= t,"
          f" against t^2/(1 - t^2)")
    print("  t                     " + " ".join(f"{t:6.3f}" for t in GRID) + "     KS     at t    KS(t<=0.6)  rho")
    print("  free law              " + " ".join(f"{float(free_cdf(t)):6.3f}" for t in GRID))
    radial = []
    for p in radial_primes:
        entry: dict = {"p": p}
        for k in KINDS:
            s = spectra[(p, k)]
            entry[k] = {key: s[key] for key in ("rho", "ks", "ks_t", "ks_gap", "ks_bulk", "m2", "cdf", "frac_above",
                                                "n_zero_1e-6", "n_zero_1e-3", "n_plus_half", "n_minus_half",
                                                "n_circle_half")}
            print(f"  p = {p:<5} {k:<8}    " + " ".join(f"{v:6.3f}" for v in s["cdf"])
                  + f"   {s['ks']:.4f}  {s['ks_t']:.4f}  {s['ks_bulk']:.4f}      {s['rho']:.4f}")
        entry["ks_collatz_vs_control"] = ks_two_sample(spectra[(p, "collatz")]["moduli"], spectra[(p, "control")]["moduli"])
        entry["ks_cousin_vs_control"] = ks_two_sample(spectra[(p, "cousin")]["moduli"], spectra[(p, "control")]["moduli"])
        print(f"            two-sample KS: Collatz vs control {entry['ks_collatz_vs_control']:.4f},"
              f" cousin vs control {entry['ks_cousin_vs_control']:.4f}")
        radial.append(entry)

    def radial_stats(kind: str, key: str, p_lo: int) -> dict:
        vals = np.array([s[key] for s in by_kind[kind] if s["p"] >= p_lo])
        return {"n": int(len(vals)), "mean": float(vals.mean()), "min": float(vals.min()), "max": float(vals.max())}

    p_rad = 2000 if args.pmax >= 3000 else args.pmax // 2
    radial_summary = {k: {"p_min": p_rad, "ks": radial_stats(k, "ks", p_rad), "ks_bulk": radial_stats(k, "ks_bulk", p_rad),
                          "m2": radial_stats(k, "m2", p_rad),
                          "fraction_within_0.70": radial_stats(k, "cdf_070", p_rad)} for k in KINDS}
    two_sample = [ks_two_sample(spectra[(p, "collatz")]["moduli"], spectra[(p, "control")]["moduli"])
                  for p in all_primes if p >= p_rad]
    radial_summary["collatz_vs_control_two_sample"] = {"n": len(two_sample), "mean": float(np.mean(two_sample)),
                                                       "min": float(np.min(two_sample)), "max": float(np.max(two_sample))}
    print(f"\n  Kolmogorov distance to the free law over the {radial_summary['collatz']['ks']['n']} primes p >= {p_rad}"
          f" (mean [min, max]); mean |lambda|^2 (free law {FREE_SECOND_MOMENT:.4f}, Schur bound 0.5)")
    for k in KINDS:
        a, b, m = radial_summary[k]["ks"], radial_summary[k]["ks_bulk"], radial_summary[k]["m2"]
        print(f"  {k:<8} KS {a['mean']:.4f} [{a['min']:.4f}, {a['max']:.4f}]   KS(t<=0.6) {b['mean']:.4f}"
              f" [{b['min']:.4f}, {b['max']:.4f}]   mean |lambda|^2 {m['mean']:.4f} [{m['min']:.4f}, {m['max']:.4f}]")
    ts = radial_summary["collatz_vs_control_two_sample"]
    print(f"  Collatz against the control draw of the same size: {ts['mean']:.4f} [{ts['min']:.4f}, {ts['max']:.4f}]")

    # exact eigenvalues, mirror check, Schur on every spectrum
    col = by_kind["collatz"]
    even3 = [s for s in col if s["ord3"] % 2 == 0]
    exact = {
        "primes": len(col), "primes_with_ord3_even": len(even3),
        "zero_count_equals_index_of_3_1e-6": sum(1 for s in col if s["n_zero_1e-6"] == s["ladder_characters"]),
        "zero_count_equals_index_of_3_1e-3": sum(1 for s in col if s["n_zero_1e-3"] == s["ladder_characters"]),
        "half_circle_count_equals_index_of_3": sum(1 for s in col if s["n_circle_half"] == s["ladder_characters"]),
        "half_circle_count_at_least_index_of_3": sum(1 for s in col if s["n_circle_half"] >= s["ladder_characters"]),
        "primes_with_plus_half": sum(1 for s in col if s["n_plus_half"]),
        "primes_with_minus_half": sum(1 for s in col if s["n_minus_half"]),
        "max_fraction_at_zero_or_half_circle_p_ge_100": max(
            ((s["n_zero_1e-6"] + s["n_circle_half"]) / (s["p"] - 1), s["p"]) for s in col if s["p"] >= 100),
        "ladder_max_distance_to_spectrum": max(((s["ladder_spec_dist"], s["p"]) for s in even3), default=None),
    }
    mirror_diff = max((float(np.max(np.abs(spectra[(p, "collatz")]["moduli"] - spectra[(p, "mirror")]["moduli"]))), p)
                      for p in all_primes)
    mirror = {"conjugate_by_negation_exact_for_all": all(s["conjugate_exact"] for s in by_kind["mirror"]),
              "max_abs_difference_of_sorted_moduli": mirror_diff[0], "at_p": mirror_diff[1]}
    schur = {k: {"max_ratio": max(s["schur_ratio"] for s in by_kind[k]),
                 "min_ratio": min(s["schur_ratio"] for s in by_kind[k])} for k in KINDS}
    schur["collatz"]["frobenius_max_err"] = max(s["fro2_err"] for s in col)
    control_info = {"redraws_total": sum(s["redraws"] for s in by_kind["control"]),
                    "primes_redrawn": [s["p"] for s in by_kind["control"] if s["redraws"]],
                    "extra_unit_eigenvalues": sum(s["n_unit"] for s in by_kind["control"])}
    unit = {k: sum(s["n_unit"] for s in by_kind[k]) for k in KINDS}

    print(f"\n  exact eigenvalues (Collatz, {exact['primes']} primes; ord_p(3) even at {exact['primes_with_ord3_even']}):")
    print(f"    #(|lambda| < 1e-6) = (p-1)/ord_p(3) [0 if the order is odd] at {exact['zero_count_equals_index_of_3_1e-6']}"
          f" primes (with 1e-3 instead: {exact['zero_count_equals_index_of_3_1e-3']}; the looser count"
          f" also catches small nonzero eigenvalues);"
          f"  #(|lambda| = 1/2) equals it at {exact['half_circle_count_equals_index_of_3']},"
          f" is at least it at {exact['half_circle_count_at_least_index_of_3']}")
    print(f"    +1/2 at {exact['primes_with_plus_half']} primes, -1/2 at {exact['primes_with_minus_half']};"
          f" largest share of the spectrum at 0 or on |lambda| = 1/2 for p >= 100:"
          f" {exact['max_fraction_at_zero_or_half_circle_p_ge_100'][0]:.4f}"
          f" (p = {exact['max_fraction_at_zero_or_half_circle_p_ge_100'][1]})")
    if exact["ladder_max_distance_to_spectrum"]:
        print(f"    every -1/2 chi(2), chi(3) = -1, is within {exact['ladder_max_distance_to_spectrum'][0]:.1e}"
              f" of a computed eigenvalue (worst p = {exact['ladder_max_distance_to_spectrum'][1]})")
    print(f"  mirror: conjugate of Collatz by x -> -x exactly at every prime: {mirror['conjugate_by_negation_exact_for_all']};"
          f" computed moduli differ by at most {mirror['max_abs_difference_of_sorted_moduli']:.1e} (p = {mirror['at_p']})")
    print("  Schur ratio sum |lambda|^2 / ||K||_F^2 over all spectra: "
          + ", ".join(f"{k} [{schur[k]['min_ratio']:.4f}, {schur[k]['max_ratio']:.4f}]" for k in KINDS))
    print(f"  control: {control_info['redraws_total']} redraws for transitivity (primes {control_info['primes_redrawn']});"
          f" eigenvalues of modulus 1 beyond the constants: {unit}")

    # optional side-by-side with the earlier survey (bias iteration, not eigenvalues)
    earlier = None
    if args.earlier and Path(args.earlier).exists():
        prev = {int(r["p"]): float(r["lam2"]) for r in json.loads(Path(args.earlier).read_text(encoding="utf-8"))}
        common = [s for s in col if s["p"] in prev]
        diff = np.array([s["rho"] - prev[s["p"]] for s in common])
        iw = int(np.argmax(np.abs(diff)))
        earlier = {"file": Path(args.earlier).name, "branch": "feature/SCRUM-30_InvestigatePinballAnalogy",
                   "n_common": len(common), "mean_diff": float(diff.mean()), "max_abs_diff": float(np.abs(diff).max()),
                   "max_abs_diff_at_p": common[iw]["p"], "median_abs_diff": float(np.median(np.abs(diff))),
                   "n_abs_diff_above_1e-3": int(np.sum(np.abs(diff) > 1e-3)),
                   "mean_here": float(np.mean([s["rho"] for s in common])),
                   "mean_earlier": float(np.mean([prev[s["p"]] for s in common]))}
        print(f"\n  earlier survey ({earlier['file']}): {earlier['n_common']} common primes; mean here {earlier['mean_here']:.4f}"
              f" vs earlier {earlier['mean_earlier']:.4f}; rho - lam2: mean {earlier['mean_diff']:+.5f},"
              f" median |.| {earlier['median_abs_diff']:.1e}, max |.| {earlier['max_abs_diff']:.4f}"
              f" (p = {earlier['max_abs_diff_at_p']}), {earlier['n_abs_diff_above_1e-3']} primes differ by more than 1e-3")

    runtime = time.time() - t_start
    per_prime = []
    for p in all_primes:
        row = {"p": p}
        for k in KINDS:
            if (p, k) in spectra:
                s = spectra[(p, k)]
                row[k] = [round(s["rho"], 6), round(s["ks"], 5), round(s["ks_bulk"], 5), round(s["m2"], 5)]
        per_prime.append(row)
    result = {
        "meta": {
            "script": "research/openai-math-results/scripts/multiplicative_basis.py",
            "operator": "(K f)(x) = 1/2 f(x/2) + 1/2 f((3x+1)/2) on Z/p; matrix K[x, x/2] += 1/2, K[x, (3x+1)/2] += 1/2",
            "seed": SEED, "numpy": np.__version__, "workers": args.workers, "runtime_seconds": round(runtime, 1),
            "dense_primes": [dense[0], dense[-1], len(dense)], "sparse_primes": sparse,
            "inv_sqrt2": INV_SQRT2, "free_second_moment": FREE_SECOND_MOMENT, "grid": list(GRID),
            "bulk_edge": BULK_EDGE, "quick": bool(args.quick),
            "per_prime_columns": ["rho", "ks_to_free_law", "ks_to_free_law_t<=0.6", "mean_|lambda|^2"],
        },
        "claims": c_summary,
        "c6": {
            "bins": bins, "trend": trends, "level_large_p": large, "extremes": extremes,
            "radial": radial, "radial_summary": radial_summary, "free_cdf_on_grid": [float(free_cdf(t)) for t in GRID],
            "exact_eigenvalues": exact, "mirror": mirror, "schur": schur, "control": control_info,
            "extra_unit_eigenvalues": unit, "earlier_survey": earlier,
        },
        "per_prime": per_prime,
    }
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=1), encoding="utf-8")
    print(f"\nwrote {out_path}  ({runtime:.0f}s)")


if __name__ == "__main__":
    sys.exit(main())
