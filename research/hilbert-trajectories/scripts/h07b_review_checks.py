"""H7b - Three follow-ups on the 3-adic law, prompted by the independent review.

1. The singular points.  H7 said the density has one singular point, -1.
   That is wrong: y -> y/2 is an isometry of Z_3 and stationarity gives
   pi(B(y/2, r)) >= pi(B(y, r)) / 2, so every -2^(-k) is as singular as -1,
   and those points are dense in the units.  Measured here.
2. The growth of the squared L2 norm, as an exact identity found by the review:
       3^n sum pi_n^2 - 3^(n-1) sum pi_(n-1)^2 = sum_{k != 0} 4^(-|k|) c_k(n-1),
       c_k(m) = 3^m sum_r pi_m(r) pi_m(psi_k r),   psi_k(y) = 4^k y + (4^k - 1)/3.
   Re-checked here for n <= 12.
3. A check against real orbits that goes beyond the regime where parities are
   exactly independent: 256-bit integers iterated 600 steps (2.3 times their
   bit length), residues mod 81 against the law.

Output: results/h07b_review_checks.json
"""
from __future__ import annotations

import random
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402


def stationary(m):
    """Stationary law of y -> y/2 | (3y+1)/2 on Z/3^m by power iteration (independent of h07's method)."""
    M = 3 ** m
    inv2 = pow(2, -1, M)
    r = np.arange(M, dtype=np.int64)
    e = (r * inv2) % M
    o = ((3 * r + 1) * inv2) % M
    p = np.full(M, 1.0 / M)
    for _ in range(300):
        new = np.bincount(e, weights=0.5 * p, minlength=M) + np.bincount(o, weights=0.5 * p, minlength=M)
        p = new
    return p


def orbit_residues(args):
    seed, count, bits, steps, mod = args
    rnd = random.Random(seed)
    hist = [0] * mod
    for _ in range(count):
        n = rnd.getrandbits(bits - 1) | (1 << (bits - 1))
        for _ in range(steps):
            n = (3 * n + 1) >> 1 if n & 1 else n >> 1
        hist[n % mod] += 1
    return hist


if __name__ == "__main__":
    out = {}
    MMAX = 12
    with hlib.Timer("stationary laws to level 12"):
        pis = {m: stationary(m) for m in range(1, MMAX + 1)}

    # 1. singular points
    sing = {}
    for kk in range(0, 6):
        loc = []
        for m in (10, 11, 12):
            M = 3 ** m
            y = (-pow(2, -kk, M)) % M
            loc.append(float(pis[m][y]))
        M = 3 ** 12
        sing[f"-1/{2 ** kk}"] = {
            "density_level_12": loc[2] * M,
            "mass_ratio_to_minus_1_level_12": loc[2] / float(pis[12][M - 1]),
            "local_dimension_levels_11_12": float(-np.log(loc[2] / loc[1]) / np.log(3)),
        }
    out["singular_points"] = sing
    out["median_density_on_units_level_12"] = float(np.median(pis[12][pis[12] > 0]) * 3 ** 12)

    # 2. the identity for the L2 increments
    l2 = {m: 3 ** m * float((pis[m] ** 2).sum()) for m in pis}
    ident = {}
    for n in range(2, MMAX + 1):
        m = n - 1
        M = 3 ** m
        p = pis[m]
        r = np.arange(M, dtype=np.int64)
        tot = 0.0
        cks = {}
        for k in range(-30, 31):
            if k == 0:
                continue
            fourk = pow(4, k, 3 * M)
            c = ((fourk - 1) % (3 * M)) // 3
            idx = (c + (fourk % M) * r) % M
            ck = M * float((p * p[idx]).sum())
            cks[k] = ck
            tot += 4.0 ** (-abs(k)) * ck
        ident[n] = {"increment": l2[n] - l2[n - 1], "sum_4^-|k|_c_k": tot,
                    "c_1": cks[1], "c_-1": cks[-1], "c_2": cks[2], "c_3": cks[3]}
        assert abs(ident[n]["increment"] - tot) < 1e-9, (n, ident[n])
    out["l2_increment_identity"] = ident

    # 3. real orbits beyond the independent-parity regime
    BITS, STEPS, MOD = 256, 600, 81
    with hlib.Timer("256-bit orbits, 600 steps"):
        with Pool(4) as pool:
            parts = pool.map(orbit_residues, [(s, 30000, BITS, STEPS, MOD) for s in (11, 22, 33, 44)])
    obs = np.sum(np.array(parts), axis=0).astype(float)
    exp = pis[4] * obs.sum()
    ok = np.arange(MOD) % 3 != 0          # the law gives no mass to multiples of 3
    out["orbit_check_beyond_bit_length"] = {
        "bits": BITS, "steps": STEPS, "samples": int(obs.sum()), "modulus": MOD,
        "chi2": float(((obs[ok] - exp[ok]) ** 2 / exp[ok]).sum()), "dof": int(ok.sum() - 1),
        "mass_on_multiples_of_3": float(obs[~ok].sum() / obs.sum()),
    }
    hlib.save_json("h07b_review_checks", out)
    for k_, v in sing.items():
        print(k_, {a: round(b, 4) for a, b in v.items()})
    print("median density on units:", out["median_density_on_units_level_12"])
    print("identity n=12:", ident[12])
    print("orbit check:", out["orbit_check_beyond_bit_length"])
