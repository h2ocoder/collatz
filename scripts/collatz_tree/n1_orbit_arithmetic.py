"""SCRUM-106 N1: arithmetic along orbits. Do the numbers on an orbit look like ordinary numbers?

S(x) is the next odd number after x: S(x) = (3x + 1) / 2^k with all the 2s
removed. S_j(n) is the j-th odd number after n.

A. Generic check. Every S_j(n), j >= 1, is odd and not a multiple of 3.
   Against a matched control (a number of the same size and the same
   remainder mod 6) do they have the same share of primes, the same number
   of prime factors, the same share of squarefree numbers, the same
   divisibility by 5, 7, 11, 13?

B. Erasure and echo. x and 3x + 1 share no factor, so a prime p >= 5 that
   divides n never divides S_1(n). After that the remainders mod p follow a
   small random walk (multiply by 3, add 1, divide by 2 a random number of
   times), which gives an exact chance that p divides S_j(n) given p | n.

C. Primes after primes. If n is prime, S_1(n) avoids no small prime in
   particular, but n itself already avoided all of them, and that changes
   the count: the standard prime-pair heuristic (Bateman-Horn) predicts that
   S_1(n) is prime 0.8802 times as often as a matched number
   (0.8802 = twin prime constant / (3/4)).

Run: python -X utf8 scripts/collatz_tree/n1_orbit_arithmetic.py
Writes research/collatz-tree-and-orbit-properties/results/n1_orbit_arithmetic.json
       .../figures/factor_echo.png
"""


import numpy as np

import common
from common import BLUE, INK, INK_2, ORANGE, plt

from collatz.properties import factor_echo

LO, HI = 1_000_000, 2_000_000
LAGS = 6
SMALL_PRIMES = (5, 7, 11, 13)
RNG = np.random.default_rng(106)


def syracuse(x):
    """Next odd number: (3x + 1) with every factor 2 removed. Vectorised."""
    y = 3 * x + 1
    return y // (y & -y)


def spf_sieve(bound):
    """Smallest prime factor of every m <= bound (0 for primes and for 0, 1)."""
    spf = np.zeros(bound + 1, dtype=np.int32)
    for p in range(2, int(bound ** 0.5) + 1):
        if spf[p] == 0:
            seg = spf[p * p::p]
            seg[seg == 0] = p
    return spf


def facts(values, spf):
    """is_prime, omega, big_omega, squarefree for an array of values >= 1."""
    v = values.astype(np.int64).copy()
    omega = np.zeros(len(v), dtype=np.int64)
    big = np.zeros(len(v), dtype=np.int64)
    squarefree = np.ones(len(v), dtype=bool)
    prime = (spf[v] == 0) & (v > 1)
    active = np.flatnonzero(v > 1)
    while len(active):
        cur = v[active]
        p = spf[cur].astype(np.int64)
        p = np.where(p == 0, cur, p)
        e = np.zeros(len(cur), dtype=np.int64)
        while True:
            div = cur % p == 0
            if not div.any():
                break
            cur = np.where(div, cur // p, cur)
            e += div
        omega[active] += 1
        big[active] += e
        squarefree[active] &= e == 1
        v[active] = cur
        active = active[cur > 1]
    return prime, omega, big, squarefree


def rate(mask):
    p = float(mask.mean())
    return p, float(np.sqrt(p * (1 - p) / len(mask)))


def generic(spf):
    n = np.arange(LO + 1, HI, 2, dtype=np.int64)
    rows = []
    x = n
    for lag in range(1, LAGS + 1):
        x = syracuse(x)
        keep = x > 1000                       # the few orbits already near 1 are not "typical numbers"
        m = x[keep]
        control = m + 6 * RNG.integers(1, 51, size=len(m))
        row = {"lag": lag, "values": int(len(m)), "median_value": float(np.median(m))}
        fo, fc = facts(m, spf), facts(control, spf)
        for name, a, b in (("prime", fo[0], fc[0]), ("squarefree", fo[3], fc[3])):
            (pa, sa), (pb, sb) = rate(a), rate(b)
            row[name] = {"orbit": pa, "control": pb, "z": (pa - pb) / np.hypot(sa, sb)}
        for name, a, b in (("distinct_prime_factors", fo[1], fc[1]), ("prime_factors_with_repeats", fo[2], fc[2])):
            se = np.hypot(a.std() / np.sqrt(len(a)), b.std() / np.sqrt(len(b)))
            row[name] = {"orbit": float(a.mean()), "control": float(b.mean()), "z": float((a.mean() - b.mean()) / se)}
        for p in SMALL_PRIMES:
            pa, sa = rate(m % p == 0)
            row[f"divisible_by_{p}"] = {"orbit": pa, "expected": 1 / p, "z": (pa - 1 / p) / sa}
        row["prime_rate_times_ln"] = float(fo[0].mean() * np.log(m).mean())
        rows.append(row)
    return rows


def order_of_two(p):
    k, x = 1, 2 % p
    while x != 1:
        x = x * 2 % p
        k += 1
    return k


def walk_matrix(p):
    """K[x][y] = chance that the remainder mod p goes from x to y in one odd step (floats, for the eigenvalues)."""
    order = order_of_two(p)
    k = np.zeros((p, p))
    for x in range(p):
        for r in range(1, order + 1):
            k[x, (3 * x + 1) * pow(2, -r, p) % p] += 0.5 ** r / (1 - 0.5 ** order)
    return k


def echo(lags=8):
    n = np.arange(LO + 1, HI, 2, dtype=np.int64)
    out = []
    for p in (5, 7, 11, 13, 17):
        x = n[n % p == 0]
        starts = len(x)
        exact = factor_echo(p, lags)
        measured = []
        for _ in range(lags):
            x = syracuse(x)
            measured.append(rate(x % p == 0))
        eig = np.sort(np.abs(np.linalg.eigvals(walk_matrix(p))))[::-1]
        out.append({
            "p": p, "starts": starts, "no_memory": 1 / p,
            "exact": [str(e) for e in exact], "exact_float": [float(e) for e in exact],
            "measured": [m[0] for m in measured], "standard_error": [m[1] for m in measured],
            "largest_z": float(max(abs(m[0] - float(e)) / max(m[1], 1e-12) for m, e in zip(measured, exact) if 0 < float(e) < 1)),
            "second_eigenvalue_modulus": float(eig[1]),
        })
    return out


def prime_sieve(bound):
    is_prime = np.ones(bound + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, int(bound ** 0.5) + 1):
        if is_prime[p]:
            is_prime[p * p::p] = False
    return is_prime


TWIN = 0.6601618158468696          # twin prime constant, product over q >= 3 of 1 - 1/(q-1)^2
BASE = TWIN / 0.75                 # the same product over q >= 5


def predicted_prime_ratio(lag, kmax=24, prime_cap=10_000):
    """Prime-pair (Bateman-Horn) prediction: chance S_lag(n) is prime for prime n, relative to a matched number.

    With k_1, k_2, ... the numbers of halvings, S_lag(n) = (3^lag * n + c) / 2^(k_1 + ... + k_lag), where
    c = sum over i < lag of 3^(lag-1-i) * 2^(k_1 + ... + k_i). For prime n, a prime q >= 5 divides S_lag(n)
    with chance 1/(q-1), unless q divides c, when it never does. So the ratio is
    BASE * average over the k's of the product over q | c of (q-1)/(q-2); each k_i is 1, 2, 3, ...
    with chance 1/2, 1/4, 1/8, ... (The k's are shared by all q, so the average is taken outside the product.)
    """
    from itertools import product

    small = [int(q) for q in np.flatnonzero(prime_sieve(prime_cap)) if q >= 5]
    total, seen = 0.0, 0.0
    for ks in product(range(1, kmax + 1), repeat=lag - 1):
        weight = 2.0 ** -sum(ks)
        c, shift = 0, 0
        for i in range(lag):
            c += 3 ** (lag - 1 - i) * 2 ** shift
            if i < lag - 1:
                shift += ks[i]
        lift = 1.0
        for q in small:
            if c % q == 0:
                lift *= (q - 1) / (q - 2)
        total += weight * lift
        seen += weight
    return BASE * (total + (1 - seen))


def lift_from_factors(n, spf):
    """Product over primes q >= 5 dividing n of (q-1)/(q-2), for an array of n."""
    v = n.astype(np.int64).copy()
    lift = np.ones(len(v))
    active = np.flatnonzero(v > 1)
    while len(active):
        cur = v[active]
        q = spf[cur].astype(np.int64)
        q = np.where(q == 0, cur, q)
        lift[active] *= np.where(q >= 5, (q - 1) / np.maximum(q - 2, 1), 1.0)
        while True:
            div = cur % q == 0
            if not div.any():
                break
            cur = np.where(div, cur // q, cur)
        v[active] = cur
        active = active[cur > 1]
    return lift


def primes_after_primes(spf, lags=3):
    lo, hi = 1_000_000, 10_000_000
    bound = int(hi * 1.5 ** lags) + 1000
    is_prime = prime_sieve(bound)
    n = np.flatnonzero(is_prime[lo:hi]) + lo
    out = {"window": [lo, hi], "primes": int(len(n)), "lags": []}
    x = n
    for lag in range(1, lags + 1):
        x = syracuse(x)
        keep = x > 1000
        m = x[keep]
        control = m + 6 * RNG.integers(1, 51, size=len(m))
        (pa, sa), (pb, sb) = rate(is_prime[m]), rate(is_prime[control])
        ratio = pa / pb
        out["lags"].append({
            "lag": lag, "orbit_prime_rate": pa, "control_prime_rate": pb, "ratio": ratio,
            "ratio_standard_error": ratio * float(np.hypot(sa / pa, sb / pb)),
            "predicted_ratio": predicted_prime_ratio(lag),
        })
    # composites: every prime q >= 5 dividing n lifts the chance by (q - 1) / (q - 2)
    lo2, hi2 = 1_000_001, 6_000_000
    n = np.arange(lo2, hi2, 2, dtype=np.int64)
    m = syracuse(n)
    control = m + 6 * RNG.integers(1, 51, size=len(m))
    lift = lift_from_factors(n, spf)
    groups = []
    for label, mask in (
        ("n prime", is_prime[n]),
        ("5 divides n (7, 11 do not)", (n % 5 == 0) & (n % 7 != 0) & (n % 11 != 0)),
        ("7 divides n (5, 11 do not)", (n % 7 == 0) & (n % 5 != 0) & (n % 11 != 0)),
        ("35 divides n (11 does not)", (n % 35 == 0) & (n % 11 != 0)),
        ("385 = 5 x 7 x 11 divides n", n % 385 == 0),
    ):
        (pa, sa), (pb, sb) = rate(is_prime[m[mask]]), rate(is_prime[control[mask]])
        ratio = pa / pb
        groups.append({"group": label, "numbers": int(mask.sum()), "ratio": ratio,
                       "ratio_standard_error": ratio * float(np.hypot(sa / pa, sb / pb)),
                       "predicted_ratio": BASE * float(lift[mask].mean())})
    out["by_small_factors_of_n"] = groups
    (pa, sa), (pb, sb) = rate(is_prime[m]), rate(is_prime[control])
    out["all_odd_n"] = {"numbers": int(len(n)), "ratio": pa / pb,
                        "ratio_standard_error": (pa / pb) * float(np.hypot(sa / pa, sb / pb)),
                        "predicted_ratio": BASE * float(lift.mean())}
    out["note"] = ("Predicted ratio for one n: %.4f times the product, over the primes q >= 5 dividing n, of "
                   "(q-1)/(q-2): 4/3 for 5, 6/5 for 7, 10/9 for 11. Group predictions average that over the group." % BASE)
    return out


def fig_echo(rows):
    fig, axes = plt.subplots(1, 4, figsize=(12, 3.7), sharex=True)
    for ax, row in zip(axes, rows[:4]):
        lags = range(1, len(row["exact_float"]) + 1)
        ax.axhline(row["no_memory"], color=INK_2, linewidth=1, linestyle=(0, (4, 3)),
                   label="1/p: the chance with no memory")
        ax.plot(lags, row["exact_float"], color=BLUE, linewidth=1.8, label="exact chance (random walk mod p)")
        ax.scatter(lags, row["measured"], s=34, color=ORANGE, edgecolor="white", linewidth=1, zorder=3,
                   label="measured, odd n from 1 to 2 million")
        ax.annotate(f"1/{row['p']}", (len(row["exact_float"]), row["no_memory"]), xytext=(12, 0),
                    textcoords="offset points", fontsize=8.5, color=INK, ha="left", va="center",
                    annotation_clip=False)
        ax.set_title(f"p = {row['p']}", fontsize=10.5)
        ax.set_xticks(list(lags))
        ax.set_ylim(bottom=0)
        ax.grid(axis="x", visible=False)
    axes[0].set_ylabel("chance that p divides the odd value")
    fig.supxlabel("odd steps after n", fontsize=9.5, color=INK_2)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.suptitle("A prime factor of n is wiped out at the next odd step, then echoes",
                 x=0.01, ha="left", fontsize=12, fontweight="semibold", y=0.99)
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.005, 0.925), ncol=3, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    common.save_fig(fig, "factor_echo")


def main():
    common.style()
    spf = spf_sieve(int(HI * 1.5 ** LAGS) + 1000)
    rows = generic(spf)
    print("N1 A (generic): lag, prime orbit/control (z), Ω orbit/control (z), squarefree (z), div by 5 (z)")
    for r in rows:
        print(f"   {r['lag']}: prime {r['prime']['orbit']:.4f}/{r['prime']['control']:.4f} ({r['prime']['z']:+.1f})  "
              f"Ω {r['prime_factors_with_repeats']['orbit']:.3f}/{r['prime_factors_with_repeats']['control']:.3f} "
              f"({r['prime_factors_with_repeats']['z']:+.1f})  sqfree ({r['squarefree']['z']:+.1f})  "
              f"5: {r['divisible_by_5']['orbit']:.4f} ({r['divisible_by_5']['z']:+.1f})  "
              f"rate × ln m = {r['prime_rate_times_ln']:.3f}")
    echoes = echo()
    print("N1 B (echo): chance p | S_j(n) given p | n")
    for e in echoes:
        print(f"   p={e['p']}: exact {[round(v, 4) for v in e['exact_float'][:5]]} measured "
              f"{[round(v, 4) for v in e['measured'][:5]]} largest z {e['largest_z']:.1f} "
              f"|λ2| = {e['second_eigenvalue_modulus']:.4f}")
    primes = primes_after_primes(spf)
    print("N1 C (primes after primes):")
    for r in primes["lags"]:
        print(f"   lag {r['lag']}: ratio {r['ratio']:.4f} ± {r['ratio_standard_error']:.4f}, predicted {r['predicted_ratio']:.4f}")
    for g in primes["by_small_factors_of_n"]:
        print(f"   {g['group']}: ratio {g['ratio']:.4f} ± {g['ratio_standard_error']:.4f}, predicted "
              f"{g['predicted_ratio']:.4f} ({g['numbers']:,} numbers)")
    g = primes["all_odd_n"]
    print(f"   all odd n: ratio {g['ratio']:.4f} ± {g['ratio_standard_error']:.4f}, predicted {g['predicted_ratio']:.4f}")
    fig_echo(echoes)
    common.save_json("n1_orbit_arithmetic", {
        "window": [LO, HI],
        "generic_check": rows,
        "erasure_and_echo": echoes,
        "primes_after_primes": primes,
        "twin_prime_constant_over_three_quarters": BASE,
    })


if __name__ == "__main__":
    main()
