"""Level-spacing statistics of the Collatz transfer-operator spectra.

Compares against:
  - GUE Wigner surmise: P(s) = (32/pi^2) s^2 exp(-4 s^2/pi)
  - GOE Wigner surmise: P(s) = (pi/2) s exp(-pi s^2/4)
  - Poisson:            P(s) = exp(-s)
  - First N Riemann zero spacings (computed with mpmath)

Procedure:
  1. Load eigenvalues from spectrum_B{B}.npz for the largest B available.
  2. Build the energy spectrum E_k = -log|lambda_k| for |lambda_k| > eps.
     (For unitary/Markov operators the natural choice is the angle:
      theta_k = arg(lambda_k); we'll do both.)
  3. Sort, unfold via cumulative-density-of-states (smoothed).
  4. Compute nearest-neighbor spacings s_k = E_{k+1} - E_k after unfolding
     so mean spacing is 1.
  5. Histogram s and compare to Wigner / Poisson predictions.
  6. Compute the unfolded Riemann-zero spacings up to ~1000 zeros.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import mpmath

OUT = Path(__file__).resolve().parent / "output"


# ---------------------------------------------------------------------------
# Theoretical level-spacing distributions
# ---------------------------------------------------------------------------

def wigner_gue(s):
    return (32.0 / np.pi ** 2) * s ** 2 * np.exp(-4.0 * s ** 2 / np.pi)


def wigner_goe(s):
    return (np.pi / 2.0) * s * np.exp(-np.pi * s ** 2 / 4.0)


def poisson(s):
    return np.exp(-s)


# ---------------------------------------------------------------------------
# Unfolding
# ---------------------------------------------------------------------------

def unfold(levels: np.ndarray) -> np.ndarray:
    """Unfold a sorted level sequence so the mean spacing is 1.

    Uses a polynomial fit to the cumulative density of states.
    """
    levels = np.sort(levels)
    n = len(levels)
    cumulative = np.arange(1, n + 1, dtype=float)
    # Fit cubic polynomial to (level, cumulative)
    deg = min(5, n // 4)
    coeffs = np.polyfit(levels, cumulative, deg)
    unfolded = np.polyval(coeffs, levels)
    return unfolded


def nearest_neighbor_spacings(unfolded: np.ndarray) -> np.ndarray:
    diffs = np.diff(unfolded)
    diffs = diffs[diffs > 0]
    return diffs / diffs.mean()


# ---------------------------------------------------------------------------
# Riemann zeros (imaginary parts of non-trivial zeros)
# ---------------------------------------------------------------------------

def riemann_zeros(n: int = 500) -> np.ndarray:
    """First n imaginary parts of Riemann zeros via mpmath."""
    print(f"  computing first {n} Riemann zeros...")
    mpmath.mp.dps = 25
    zs = np.array([float(mpmath.zetazero(k).imag) for k in range(1, n + 1)])
    return zs


def unfold_riemann(zs: np.ndarray) -> np.ndarray:
    """Unfold Riemann zeros via the Riemann-von Mangoldt density:
       N(t) ~ (t / 2 pi) (log(t / 2 pi) - 1)
    """
    t = zs
    N = (t / (2.0 * np.pi)) * (np.log(t / (2.0 * np.pi)) - 1.0)
    return N


# ---------------------------------------------------------------------------
# Spectrum loaders + energy maps
# ---------------------------------------------------------------------------

def load_spectrum(B: int, op: str = "L_ifs") -> np.ndarray:
    p = OUT / f"spectrum_B{B}.npz"
    data = np.load(p)
    key = f"eigs_{op}"
    return data[key]


def energy_logmag(eigs: np.ndarray, eps: float = 1e-9) -> np.ndarray:
    """E_k = -log |lambda_k|, dropping near-zero eigs."""
    mags = np.abs(eigs)
    keep = mags > eps
    return -np.log(mags[keep])


def energy_arg(eigs: np.ndarray, eps: float = 1e-6) -> np.ndarray:
    """theta_k = arg(lambda_k) in [-pi, pi], dropping near-zero eigs."""
    mags = np.abs(eigs)
    keep = mags > eps
    return np.angle(eigs[keep])


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def plot_level_spacing(B_values: list[int], op: str = "L_ifs"):
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))

    for j, energy_fn in enumerate([energy_logmag, energy_arg]):
        # row j: 0 = log-magnitude energies, 1 = arg energies
        kind = "-log|lambda|" if j == 0 else "arg(lambda)"

        # Collatz spectra at multiple B
        ax_collatz = axes[j, 0]
        for B in B_values:
            eigs = load_spectrum(B, op)
            E = energy_fn(eigs)
            if len(E) < 20:
                continue
            E.sort()
            U = unfold(E)
            s = nearest_neighbor_spacings(U)
            ax_collatz.hist(
                s, bins=40, density=True, alpha=0.5, label=f"B={B} (n={len(s)})",
            )
        x = np.linspace(0, 4, 200)
        ax_collatz.plot(x, wigner_gue(x), "k-", lw=2, label="GUE")
        ax_collatz.plot(x, wigner_goe(x), "r--", lw=1.5, label="GOE")
        ax_collatz.plot(x, poisson(x), "b:", lw=1.5, label="Poisson")
        ax_collatz.set_xlim(0, 4)
        ax_collatz.set_xlabel("s (unfolded spacing)")
        ax_collatz.set_ylabel("P(s)")
        ax_collatz.set_title(f"Collatz [{op}] level spacings\n(energy = {kind})")
        ax_collatz.legend(fontsize=8)

        # Riemann zeros
        ax_rie = axes[j, 1]
        zs = riemann_zeros(500)
        U_rie = unfold_riemann(zs)
        s_rie = np.diff(U_rie)
        s_rie = s_rie[s_rie > 0]
        s_rie /= s_rie.mean()
        ax_rie.hist(s_rie, bins=40, density=True, alpha=0.6, label="Riemann zeros (500)")
        ax_rie.plot(x, wigner_gue(x), "k-", lw=2, label="GUE")
        ax_rie.plot(x, wigner_goe(x), "r--", lw=1.5, label="GOE")
        ax_rie.plot(x, poisson(x), "b:", lw=1.5, label="Poisson")
        ax_rie.set_xlim(0, 4)
        ax_rie.set_xlabel("s")
        ax_rie.set_ylabel("P(s)")
        ax_rie.set_title("Reference: Riemann zero spacings")
        ax_rie.legend(fontsize=8)

        # Eigenvalue scatter for largest B
        ax_scat = axes[j, 2]
        Bmax = max(B_values)
        eigs = load_spectrum(Bmax, op)
        ax_scat.scatter(eigs.real, eigs.imag, s=4, alpha=0.4)
        ax_scat.axhline(0, color="k", lw=0.5)
        ax_scat.axvline(0, color="k", lw=0.5)
        # Unit circle
        th = np.linspace(0, 2 * np.pi, 200)
        ax_scat.plot(np.cos(th), np.sin(th), "g--", lw=0.7, alpha=0.6)
        ax_scat.set_aspect("equal")
        ax_scat.set_title(f"Spectrum scatter [{op}, B={Bmax}]")
        ax_scat.set_xlabel("Re lambda")
        ax_scat.set_ylabel("Im lambda")

    plt.tight_layout()
    out = OUT / f"level_spacing_{op}.png"
    plt.savefig(out, dpi=130)
    print(f"saved {out}")
    plt.close()


# ---------------------------------------------------------------------------
# Wider analysis: K-S distances
# ---------------------------------------------------------------------------

def ks_distance(s_emp: np.ndarray, target_pdf) -> float:
    """Kolmogorov-Smirnov distance between empirical CDF of s_emp and target."""
    s_sorted = np.sort(s_emp)
    grid = np.linspace(0, 6, 600)
    target_cdf = np.cumsum(target_pdf(grid)) * (grid[1] - grid[0])
    target_cdf /= target_cdf[-1]  # normalize
    # Interpolate empirical CDF onto same grid
    emp_cdf = np.searchsorted(s_sorted, grid, side="right") / len(s_sorted)
    return float(np.max(np.abs(emp_cdf - target_cdf)))


def report_ks(B_values: list[int], op: str = "L_ifs"):
    print(f"\n=== K-S distance to GUE / GOE / Poisson [{op}] ===")
    print(f"{'B':>4s}  {'energy':>14s}  {'n':>5s}  {'GUE':>8s}  {'GOE':>8s}  {'Poisson':>8s}")

    # Riemann reference
    zs = riemann_zeros(500)
    U = unfold_riemann(zs)
    s = np.diff(U)
    s = s[s > 0]
    s /= s.mean()
    print(f"{'rie':>4s}  {'(zero)':>14s}  {len(s):>5d}  "
          f"{ks_distance(s, wigner_gue):>8.4f}  "
          f"{ks_distance(s, wigner_goe):>8.4f}  "
          f"{ks_distance(s, poisson):>8.4f}")

    for B in B_values:
        eigs = load_spectrum(B, op)
        for kind, fn in [("log|lambda|", energy_logmag), ("arg(lambda)", energy_arg)]:
            E = fn(eigs)
            if len(E) < 30:
                continue
            E = np.sort(E)
            U = unfold(E)
            s = nearest_neighbor_spacings(U)
            print(f"{B:>4d}  {kind:>14s}  {len(s):>5d}  "
                  f"{ks_distance(s, wigner_gue):>8.4f}  "
                  f"{ks_distance(s, wigner_goe):>8.4f}  "
                  f"{ks_distance(s, poisson):>8.4f}")


def main():
    B_values = [int(x) for x in sys.argv[1:] if x.isdigit()] or [8, 10, 12]

    log = open(OUT / "level_stats.log", "w")

    def out(msg):
        print(msg, flush=True)
        log.write(msg + "\n")
        log.flush()

    # Patch report_ks to also log
    import builtins
    real_print = builtins.print
    def hooked(*a, **kw):
        msg = " ".join(str(x) for x in a)
        log.write(msg + "\n")
        log.flush()
        real_print(*a, **kw)
    builtins.print = hooked

    try:
        for op in ["L_ifs", "P_col", "P_row"]:
            if not (OUT / f"spectrum_B{B_values[0]}.npz").exists():
                out(f"skipping {op}: no spectrum file")
                continue
            plot_level_spacing(B_values, op=op)
            report_ks(B_values, op=op)
    finally:
        builtins.print = real_print
        log.close()


if __name__ == "__main__":
    main()
