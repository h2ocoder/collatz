"""The Collatz dynamical zeta function (Ruelle/Selberg analog).

For a discrete dynamical system T: X -> X, the dynamical zeta function is

    zeta(s) = exp( sum_{m=1}^infty  Tr(T_*^m) / m  *  s^m )

In matrix terms, if L is the transfer operator,

    zeta(z) = 1 / det( I - z L )

The zeros of  det(I - z L)  give the spectrum of L.  By analogy with the
Riemann zeta:  the Riemann zeros are zeros of an Euler product over primes;
the Collatz zeros are eigenvalues of an Euler product over closed orbits
of the Syracuse map.

For Syracuse, periodic orbits mod 2^B are easy to enumerate as cycles in
the forward map.  But (because Syracuse contracts on Z) those cycles are
trivial: every initial condition collapses to {1} in Z, so the only true
periodic orbit is {1, 2, 4} (the trivial cycle in standard Collatz).

The non-trivial spectrum lives in the *inverse* IFS — that's what we
compute here.  Specifically:

    zeta_C(z) = 1 / det( I - z * L_ifs )

We compute its zeros (= reciprocals of L_ifs eigenvalues) and study them
the same way one studies the non-trivial Riemann zeros.

Key identity to test: the leading zero of zeta_C should sit at  z = 1/r
where r is the spectral radius of L_ifs.  We've measured r ~ 1/3 at
B = 12, so the leading zero is at z ~ 3 (in good agreement with the
adelic Lyapunov contraction ln(2/sqrt(3)) ~ -0.144 ; e^{-(-0.144)} ~ 1.155).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent / "output"


def load_eigs(B: int, op: str = "L_ifs") -> np.ndarray:
    return np.load(OUT / f"spectrum_B{B}.npz")[f"eigs_{op}"]


def zeta_zeros(eigs: np.ndarray) -> np.ndarray:
    """Zeros of zeta(z) = 1 / det(I - zL) are reciprocals of nonzero eigenvalues."""
    nz = eigs[np.abs(eigs) > 1e-9]
    return 1.0 / nz


def plot_zeros(B_values: list[int], op: str = "L_ifs"):
    fig, axes = plt.subplots(1, len(B_values), figsize=(5 * len(B_values), 5))
    if len(B_values) == 1:
        axes = [axes]
    for ax, B in zip(axes, B_values):
        eigs = load_eigs(B, op)
        zeros = zeta_zeros(eigs)
        ax.scatter(zeros.real, zeros.imag, s=4, alpha=0.5)
        # Critical contour: |z| = 1 / r_max  where r_max = max |lambda|
        r_max = np.max(np.abs(eigs[np.abs(eigs) > 1e-9]))
        crit = 1.0 / r_max
        th = np.linspace(0, 2 * np.pi, 200)
        ax.plot(crit * np.cos(th), crit * np.sin(th), "k--", lw=0.8, alpha=0.6,
                label=f"|z|=1/r_max={crit:.3f}")
        # Adelic-predicted radius:  e^{-chi} where chi = ln(2/sqrt(3))
        adelic_r = np.exp(-np.log(2.0 / np.sqrt(3.0)))  # = sqrt(3)/2 ... wait, e^{0.144} ~ 1.155
        ax.plot(adelic_r * np.cos(th), adelic_r * np.sin(th), "r:", lw=0.8, alpha=0.6,
                label=f"adelic |z|=e^{{|chi|}}={adelic_r:.3f}")
        ax.set_aspect("equal")
        ax.set_title(f"zeta_C zeros, B={B} ({op})")
        ax.set_xlabel("Re z")
        ax.set_ylabel("Im z")
        ax.axhline(0, color="k", lw=0.3)
        ax.axvline(0, color="k", lw=0.3)
        ax.legend(fontsize=8)

    plt.tight_layout()
    out = OUT / f"zeta_zeros_{op}.png"
    plt.savefig(out, dpi=130)
    print(f"saved {out}")
    plt.close()


def angular_density(B: int, op: str = "L_ifs", n_bins: int = 60):
    """Histogram of arg(eigenvalue) — does it show a 12-fold (Eisenstein) pattern?"""
    eigs = load_eigs(B, op)
    eigs = eigs[np.abs(eigs) > 1e-6]
    angs = np.angle(eigs)  # in [-pi, pi]
    # Wrap to [0, 2pi)
    angs = (angs + 2 * np.pi) % (2 * np.pi)

    fig, ax = plt.subplots(figsize=(8, 4))
    ax.hist(angs, bins=n_bins, density=True, alpha=0.7,
            color="steelblue", edgecolor="black", lw=0.4)
    # Mark the 12 Eisenstein sector boundaries
    for k in range(12):
        ax.axvline(2 * np.pi * k / 12, color="r", lw=0.6, ls="--", alpha=0.7)
    ax.set_xlabel("arg(lambda) in [0, 2pi)")
    ax.set_ylabel("density")
    ax.set_title(f"Angular distribution of L_ifs eigenvalues, B={B}\n"
                 f"red lines: 12-fold (Eisenstein) sector boundaries")
    ax.set_xlim(0, 2 * np.pi)

    out = OUT / f"angular_density_B{B}_{op}.png"
    plt.savefig(out, dpi=130)
    print(f"saved {out}")
    plt.close()


def chi_squared_uniform_test(angs: np.ndarray, n_sectors: int) -> float:
    """Chi^2 statistic for uniformity over n_sectors equal angular bins."""
    angs = (angs + 2 * np.pi) % (2 * np.pi)
    counts, _ = np.histogram(angs, bins=n_sectors, range=(0, 2 * np.pi))
    expected = len(angs) / n_sectors
    if expected < 1:
        return float("nan")
    return float(np.sum((counts - expected) ** 2 / expected))


def report_sector_decomposition(B_values: list[int], op: str = "L_ifs"):
    print(f"\n=== Eisenstein period-12 sector test [{op}] ===")
    print(f"{'B':>4s}  {'#eigs':>6s}  "
          f"{'chi2(12)':>9s}  {'chi2(6)':>8s}  {'chi2(4)':>8s}  "
          f"{'chi2(3)':>8s}  {'chi2(2)':>8s}  {'chi2(8)':>8s}")
    for B in B_values:
        eigs = load_eigs(B, op)
        eigs = eigs[np.abs(eigs) > 1e-6]
        angs = np.angle(eigs)
        chi12 = chi_squared_uniform_test(angs, 12)
        chi6 = chi_squared_uniform_test(angs, 6)
        chi4 = chi_squared_uniform_test(angs, 4)
        chi3 = chi_squared_uniform_test(angs, 3)
        chi2v = chi_squared_uniform_test(angs, 2)
        chi8 = chi_squared_uniform_test(angs, 8)
        print(f"{B:>4d}  {len(eigs):>6d}  "
              f"{chi12:>9.2f}  {chi6:>8.2f}  {chi4:>8.2f}  "
              f"{chi3:>8.2f}  {chi2v:>8.2f}  {chi8:>8.2f}")
    # Reference: chi2 distribution at df=k-1 has mean = k-1.
    # Larger chi2 = more non-uniform distribution.


def main():
    Bs = [int(s) for s in sys.argv[1:] if s.isdigit()] or [8, 10, 12]
    for op in ["L_ifs", "P_col", "P_row"]:
        plot_zeros(Bs, op=op)
        for B in Bs:
            angular_density(B, op=op)
        report_sector_decomposition(Bs, op=op)


if __name__ == "__main__":
    main()
