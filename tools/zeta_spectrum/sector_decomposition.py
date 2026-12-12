"""Block-decompose the IFS transfer operator by arithmetic sector.

If the user's '3-adic lock' theorem (destinations never == 0 mod 3) plus
some hidden symmetry forces the operator to decompose, the spectrum should
factor cleanly along that decomposition.  We test:

  Decomposition A:  x mod 3 in {1, 2}  (3-adic doublet)
  Decomposition B:  x mod 4 in {1, 3}  (mod-4 wall)
  Decomposition C:  x mod 6 (full Eisenstein doublet * 3-adic)
  Decomposition D:  x mod 12 (period-12 Eisenstein)

For each: project L onto each residue block and compute spectrum of the
restricted operator.  If the union of block-spectra equals the full
spectrum, the decomposition is exact.

This is the analog of how the Riemann zeta function factors via the
functional equation: the L-functions of Dirichlet characters split the
spectrum into arithmetic-character sectors.  If we find a clean sector
decomposition for Collatz, we have an *explicit* arithmetic origin for
the spectral structure.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_operator import (  # noqa: E402
    odd_residues,
    syracuse_inverse_ifs,
    normalize_columns,
)

OUT = Path(__file__).resolve().parent / "output"


def block_spectrum(L: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Spectrum of L restricted to indices where mask is True (both rows+cols)."""
    sub = L[np.ix_(mask, mask)]
    eigs = np.linalg.eigvals(sub)
    return eigs[np.argsort(-np.abs(eigs))]


def decompose_and_compare(B: int):
    print(f"\n=== B = {B} sector decomposition ===")
    L = syracuse_inverse_ifs(B)
    P = normalize_columns(L)
    res = odd_residues(B)

    full_spec = np.linalg.eigvals(L)
    full_mags = np.abs(full_spec)
    full_mags.sort()
    print(f"  full spectrum:  N={len(full_spec)}, "
          f"|l1|={full_mags[-1]:.5f} |l2|={full_mags[-2]:.5f} "
          f"|l3|={full_mags[-3]:.5f}  rank={np.sum(full_mags > 1e-9)}")

    decompositions = {
        "x mod 3 in {1,2}": [(res % 3 == 1), (res % 3 == 2)],
        "x mod 4 in {1,3}": [(res % 4 == 1), (res % 4 == 3)],
        "x mod 6 in {1,5}": [(res % 6 == 1), (res % 6 == 5)],
        "x mod 12 (6 blocks)": [(res % 12 == k) for k in [1, 5, 7, 11]],
    }

    for name, masks in decompositions.items():
        # Sum block sizes
        sizes = [int(m.sum()) for m in masks]
        total = sum(sizes)
        # Block spectra
        all_block_eigs = []
        for m in masks:
            be = block_spectrum(L, m)
            all_block_eigs.extend(be.tolist())
        block_mags = sorted(np.abs(all_block_eigs), reverse=True)
        print(f"  {name:>22s}  blocks=[{','.join(str(s) for s in sizes)}]  "
              f"total={total}  "
              f"|l1|_block_max={block_mags[0]:.5f}  "
              f"|l2|_block_max={block_mags[1]:.5f}")

    return L, P


def block_decomp_full(B: int):
    """Full mod-12 sector decomposition with histograms."""
    L = syracuse_inverse_ifs(B)
    res = odd_residues(B)
    fig, axes = plt.subplots(2, 4, figsize=(16, 7))

    valid_residues = [1, 5, 7, 11]
    full_spec = np.linalg.eigvals(L)

    # Top row: per-sector spectra
    for i, k in enumerate(valid_residues):
        ax = axes[0, i]
        mask = (res % 12 == k)
        if mask.sum() == 0:
            continue
        block_eigs = block_spectrum(L, mask)
        ax.scatter(block_eigs.real, block_eigs.imag, s=4, alpha=0.5)
        ax.scatter(full_spec.real, full_spec.imag, s=2, alpha=0.1, color="grey")
        ax.set_aspect("equal")
        ax.set_title(f"x mod 12 = {k}\n({mask.sum()} states)")
        ax.set_xlabel("Re lambda")
        ax.axhline(0, color="k", lw=0.3)
        ax.axvline(0, color="k", lw=0.3)

    # Bottom row: x mod 3
    for i, kmod in enumerate([1, 2]):
        ax = axes[1, i]
        mask = (res % 3 == kmod)
        block_eigs = block_spectrum(L, mask)
        ax.scatter(block_eigs.real, block_eigs.imag, s=4, alpha=0.5)
        ax.scatter(full_spec.real, full_spec.imag, s=2, alpha=0.1, color="grey")
        ax.set_aspect("equal")
        ax.set_title(f"x mod 3 = {kmod}\n({mask.sum()} states)")
        ax.set_xlabel("Re lambda")
        ax.axhline(0, color="k", lw=0.3)
        ax.axvline(0, color="k", lw=0.3)

    # Bottom right: x mod 4
    for i, kmod in enumerate([1, 3]):
        ax = axes[1, 2 + i]
        mask = (res % 4 == kmod)
        block_eigs = block_spectrum(L, mask)
        ax.scatter(block_eigs.real, block_eigs.imag, s=4, alpha=0.5)
        ax.scatter(full_spec.real, full_spec.imag, s=2, alpha=0.1, color="grey")
        ax.set_aspect("equal")
        ax.set_title(f"x mod 4 = {kmod}\n({mask.sum()} states)")
        ax.set_xlabel("Re lambda")
        ax.axhline(0, color="k", lw=0.3)
        ax.axvline(0, color="k", lw=0.3)

    plt.suptitle(f"Sector-restricted spectra of L_ifs (B={B})", y=1.02)
    plt.tight_layout()
    out = OUT / f"sector_spectra_B{B}.png"
    plt.savefig(out, dpi=120, bbox_inches="tight")
    print(f"saved {out}")
    plt.close()


def main():
    Bs = [int(x) for x in sys.argv[1:] if x.isdigit()] or [10, 12]
    for B in Bs:
        decompose_and_compare(B)
        block_decomp_full(B)


if __name__ == "__main__":
    main()
