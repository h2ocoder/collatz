"""S1. An orbit as a walk over the points of Spec Z.

Read an integer n as a function on the shape whose points are the primes:
its value at the point p is n mod p, and it vanishes there when p divides n.
The orbit of n is then a sequence of functions; "which points does the orbit
pass through" means "which primes divide a term of the orbit".

Parts
  A  the orbit of 27: every prime below 100 that divides each term (the score).
  B  long orbits of large random integers: how often each prime p < 100 divides a
     term, against 1/p.  Expected: 1/2 for p = 2 (Terras steps), never for p = 3
     after the first odd step, 1/p for every other prime.
  C  the same count for the residue n mod p hitting each class, p = 5, 7, 11, 13
     (uniform on all p classes).  Successive terms of one orbit are not independent
     samples, so every error bar here comes from the scatter between orbits.
"""
from __future__ import annotations

import random
import time

import numpy as np
from sympy import primerange

import slib
from slib import hstyle

plt = hstyle.plt
hstyle.apply()

PRIMES = list(primerange(2, 100))


def main():
    t0 = time.time()
    out = {}

    # ---- A. the score of 27 -------------------------------------------------
    orbit = [27]
    while orbit[-1] != 1:
        orbit.append(slib.terras(orbit[-1]))
    score = [[p for p in PRIMES if v % p == 0] for v in orbit]
    out["A_orbit_of_27"] = {
        "terras_steps": len(orbit) - 1,
        "terms_divisible_by_3_after_start": sum(1 for v in orbit[1:] if v % 3 == 0),
        "consecutive_terms_share_an_odd_prime": sum(
            1 for a, b in zip(orbit, orbit[1:])
            if a & 1 and any(a % p == 0 and b % p == 0 for p in PRIMES[1:])),
        "first_terms_factor_support": [[v, s] for v, s in zip(orbit[:12], score[:12])],
    }

    # ---- B, C. long orbits ---------------------------------------------------
    rng = random.Random(20261210)
    visits = {p: 0 for p in PRIMES}
    per_orbit = {p: [] for p in PRIMES}
    resid = {p: np.zeros(p, dtype=np.int64) for p in (5, 7, 11, 13)}
    resid_orbits = {p: [] for p in resid}
    steps = 0
    bits, n_orbits, n_steps = 4096, 240, 6000
    for _ in range(n_orbits):
        before = dict(visits)
        before_r = {p: resid[p].copy() for p in resid}
        n = rng.getrandbits(bits) | (1 << (bits - 1))
        for _ in range(8):                 # let the first odd step happen (clears the point 3)
            n = slib.terras(n)
        while n % 2 == 0:
            n //= 2
        n = slib.terras(n)
        for _ in range(n_steps):
            for p in PRIMES:
                if n % p == 0:
                    visits[p] += 1
            for p in resid:
                resid[p][n % p] += 1
            n = slib.terras(n)
            steps += 1
        for p in PRIMES:
            per_orbit[p].append((visits[p] - before[p]) / n_steps)
        for p in resid:
            resid_orbits[p].append((resid[p] - before_r[p]) / n_steps)
    rate = {p: visits[p] / steps for p in PRIMES}
    out["B_visit_rates"] = {
        "orbits": n_orbits, "bits_at_start": bits, "steps_counted": steps,
        "rate_times_p": {p: rate[p] * p for p in PRIMES},
        "visits_to_3": visits[3],
        "standard_error_of_rate_times_p_(from_orbit_to_orbit_scatter)": {
            p: float(np.std(per_orbit[p], ddof=1) / np.sqrt(n_orbits) * p) for p in PRIMES},
    }
    se = out["B_visit_rates"]["standard_error_of_rate_times_p_(from_orbit_to_orbit_scatter)"]
    zs = {p: (rate[p] * p - 1) / se[p] for p in PRIMES if p != 3}
    out["B_visit_rates"]["z_scores_against_1_over_p"] = zs
    out["B_visit_rates"]["largest_abs_z"] = max(abs(z) for z in zs.values())
    chi = {}
    for p in resid:
        arr = np.array(resid_orbits[p])                 # orbits x residues, frequencies
        mean = arr.mean(axis=0)
        se_r = arr.std(axis=0, ddof=1) / np.sqrt(n_orbits)
        z = (mean - 1 / p) / se_r
        chi[p] = {"frequency_times_p_by_residue": (mean * p).tolist(),
                  "z_by_residue_(orbit_to_orbit_standard_error)": z.tolist(),
                  "largest_abs_z": float(np.abs(z).max())}
    out["C_residue_uniformity"] = chi
    print("B: largest |z| over primes", out["B_visit_rates"]["largest_abs_z"],
          "C: largest |z| by p", {p: v["largest_abs_z"] for p, v in chi.items()}, f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- figure ---------------------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1.5, 1]})
    ax = axs[0]
    xs, ys, cs = [], [], []
    for i, sc in enumerate(score):
        for p in sc:
            xs.append(i)
            ys.append(PRIMES.index(p))
            cs.append(hstyle.ORANGE if p == 2 else hstyle.BLUE)
    ax.scatter(xs, ys, s=14, c=cs, linewidths=0)
    ax.set_yticks(range(len(PRIMES)))
    ax.set_yticklabels([str(p) for p in PRIMES], fontsize=7)
    ax.set_xlabel("Terras step")
    ax.set_ylabel("point p (prime)")
    ax.set_title("The orbit of 27: the points where each term vanishes")
    ax.axhline(1, color=hstyle.RED, lw=0.8)
    ax.text(len(orbit) - 1, 1.25, "never 3", color=hstyle.INK2, fontsize=8, ha="right")

    ax = axs[1]
    ps = [p for p in PRIMES]
    ax.axhline(1, color=hstyle.AXIS, lw=1)
    ax.errorbar(range(len(ps)), [rate[p] * p for p in ps], yerr=[2 * se[p] for p in ps], fmt="o",
                color=hstyle.BLUE, ecolor=hstyle.INK2, elinewidth=0.8, ms=4)
    ax.set_xticks(range(len(ps)))
    ax.set_xticklabels([str(p) for p in ps], fontsize=7, rotation=90)
    ax.set_xlabel("point p (prime)")
    ax.set_ylabel("share of terms divisible by p, times p  (± 2 s.e.)")
    ax.set_title("Long orbits visit every point but 3 at rate 1/p")
    fig.tight_layout()
    hstyle.save(fig, slib.RESULTS / "s01_walk_over_the_points.png")

    out["seconds"] = time.time() - t0
    slib.save_json("s01_walk_over_the_points", out)


if __name__ == "__main__":
    main()
