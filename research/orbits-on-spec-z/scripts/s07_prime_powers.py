"""S7. Prime powers.

The repo looked at the powers of primes twice before (`docs/Explorations/Prime
Factorization and Dropping Rate.md`, finding 4, and `research/investigate-
ternary-llms/Primes and the Circuit.md`, items B' and C).  Both found the class
of p^k to be periodic in k with a 2-power period.  This script does the three
things those notes left open.

A  The powers of one prime, at the point 2.
   p^k is the k-th power of the Frobenius of p in Z_2^x.  Lifting the exponent:
   for odd k, v2(p^k + 1) = v2(p + 1) = a, so every odd power of p starts with
   exactly a odd steps, and the odd powers fill the ball
        B_a = (2^a - 1) + 2^(a+1) Z_2
   evenly.  So the share of odd exponents k with p^k in a given dropping class
   is the share of B_a in that class.  It depends on p only through a.
   A1  lifting the exponent, checked.
   A2  the odd powers hit every residue of the ball once per period.
   A3  exact class shares for a = 2..8, from the dropping words.
   A4  dropping times of p^k computed directly, k odd below 2048, against A3.
   A5  the exponents k for which 3^k follows the word of 27.

B  Riemann's count.  Count p^k with weight 1/k (the count that the logarithm of
   an Euler product makes).  The bias of S4 is the prime squares, all of which
   lie in class 3, so with Riemann's weights no dropping class should run ahead
   or behind.  Primes and prime powers below 10^9, same 61 checkpoints as S4.

C  Orders of vanishing along orbits.  For p >= 5 and every j, both branches of
   the map are one-to-one on Z/p^j, so a term is divisible by p^j at the rate
   p^-j whatever the parity word.  Exact check on full periods, and the long
   orbits of S1 again, now to third order.  At 3 the residue mod 3^s is fixed
   by the word instead.
"""
from __future__ import annotations

import math
import random
import time
from fractions import Fraction

import numpy as np

import slib
import s04_primes_as_loops_around_2 as s04
from slib import hstyle

plt = hstyle.plt
hstyle.apply()

E_MAX = 24                      # dropping words of at most 24 Terras steps (15 odd steps)
J = 1024                        # odd exponents k = 1, 3, ..., 2J - 1
PRIMES_BY_A = {2: [3, 11, 19], 3: [7, 23], 4: [47, 79], 5: [31, 223], 6: [191], 7: [127]}


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def first_drop(n: int):
    """(Terras steps, odd steps) to the first value below n."""
    x, e, s = n, 0, 0
    while True:
        s += x & 1
        x = slib.terras(x)
        e += 1
        if x < n:
            return e, s


def main():
    t0 = time.time()
    out = {}

    # =====================================================================
    # A. the powers of one prime
    # =====================================================================
    odd_primes = [int(p) for p in s04.base_primes(400) if p > 2]

    # A1. lifting the exponent
    bad = 0
    for p in odd_primes:
        q = 1
        for k in range(1, 201):
            q *= p
            if k & 1:
                bad += v2(q + 1) != v2(p + 1)
                bad += v2(q - 1) != v2(p - 1)
            else:
                bad += v2(q - 1) != v2(p * p - 1) + v2(k) - 1
    out["A1_lifting_the_exponent"] = {"odd_primes_below": 400, "exponents_to": 200, "failures": bad}
    assert bad == 0

    # A2. the odd powers fill the ball p + 2^v Z_2, v = v2(p^2 - 1), one residue per period
    fills = []
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 31, 47, 79, 127, 191, 223, 257):
        if p % 4 == 3:
            v = v2(p * p - 1)
            for m in range(v + 1, v + 11):
                mod = 1 << m
                got = {pow(p, 2 * j + 1, mod) for j in range(1 << (m - v))}
                want = set(range(p % (1 << v), mod, 1 << v))
                fills.append(got == want)
        else:
            a1 = v2(p - 1)                      # all powers fill 1 + 2^a1 Z_2
            for m in range(a1 + 1, a1 + 11):
                mod = 1 << m
                got = {pow(p, k, mod) for k in range(1 << (m - a1))}
                want = set(range(1, mod, 1 << a1))
                fills.append(got == want)
    out["A2_powers_fill_the_ball"] = {"cases": len(fills), "failures": fills.count(False)}
    assert all(fills)

    # A3. exact class shares inside the ball B_a
    words = [slib.word_data(w) for w in slib.dropping_words(15, e_max=E_MAX)]
    words = [d for d in words if d["s"] >= 1]
    e_of = {}
    for d in words:
        e_of.setdefault(d["s"], d["e"])
        assert e_of[d["s"]] == d["e"]
    shares = {}
    for a in range(2, 9):
        sh = {}
        for d in words:
            if d["e"] > a + 1 and d["r"] % (1 << (a + 1)) == (1 << a) - 1:
                sh[d["s"]] = sh.get(d["s"], Fraction(0)) + Fraction(1, 1 << (d["e"] - a - 1))
        shares[a] = sh
        # every class with at least a odd steps is met, none with fewer; the first has one word
        assert sorted(sh) == list(range(a, 16)), (a, sorted(sh))
        assert sh[a] == Fraction(1, 1 << (e_of[a] - a - 1))
    out["A3_class_shares_among_odd_powers"] = {
        "class_k_of_s": {s: e_of[s] + s for s in sorted(e_of)},
        "by_a": {a: {"first_class_k": e_of[a] + a,
                     "share_by_class_k": {e_of[s] + s: [str(f), float(f)] for s, f in sorted(sh.items())},
                     "share_beyond_15_odd_steps": float(1 - sum(sh.values()))}
                 for a, sh in shares.items()},
    }
    print("A3:", {a: {e_of[s] + s: str(f) for s, f in sorted(sh.items())[:5]} for a, sh in shares.items()},
          f"[{time.time() - t0:.1f}s]", flush=True)

    # A4. dropping times of p^k computed directly
    direct = {}
    seqs = {}
    hists_by_prime = {}
    for a, plist in PRIMES_BY_A.items():
        for p in plist:
            assert v2(p + 1) == a
            q, p2 = p, p * p
            hist, seq, longest = {}, [], (0, 0)
            for j in range(J):
                e, s = first_drop(q)
                hist[s] = hist.get(s, 0) + 1
                if j < 16:
                    seq.append(e + s)
                if e + s > longest[0]:
                    longest = (e + s, 2 * j + 1)
                q *= p2
            exact, loose = 0, []
            for s in range(a, 16):
                want = shares[a][s] * J
                if e_of[s] - (a + 1) <= 10:             # J is a whole number of periods
                    assert hist.get(s, 0) == want, (p, s, hist.get(s, 0), want)
                    exact += 1
                else:
                    loose.append([e_of[s] + s, hist.get(s, 0), float(want)])
            assert min(hist) == a
            hists_by_prime[p] = hist
            direct[p] = {"a": a, "odd_exponents": J,
                         "classes_matched_exactly": exact,
                         "later_classes_[k, observed, expected]": loose,
                         "exponents_beyond_15_odd_steps": sum(c for s, c in hist.items() if s > 15),
                         "expected_beyond_15_odd_steps": float((1 - sum(shares[a].values())) * J),
                         "longest_dropping_time_[k, exponent]": list(longest)}
            seqs[p] = seq
    # even powers, and every power of a prime that is 1 mod 4: class 3
    even_bad = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 31, 127):
        q = 1
        for k in range(1, 201):
            q *= p
            if k % 2 == 0 or p % 4 == 1:
                even_bad += first_drop(q) != (2, 1)
    assert even_bad == 0
    out["A4_direct"] = {"by_prime": direct,
                        "dropping_classes_of_p^1,p^3,...,p^31": seqs,
                        "even_powers_and_powers_of_primes_1_mod_4_not_in_class_3": even_bad}
    print("A4:", {p: (d["classes_matched_exactly"], d["longest_dropping_time_[k, exponent]"])
                  for p, d in direct.items()}, f"[{time.time() - t0:.1f}s]", flush=True)

    # A5. which powers of 3 follow the word of 27
    e27, s27 = first_drop(27)
    out["A5_word_of_27"] = {
        "terras_steps": e27, "odd_steps": s27, "dropping_time": e27 + s27,
        "3^(3 + 2^57) = 27 mod 2^59": pow(3, 3 + 2 ** 57, 2 ** e27) == 27,
        "3^(3 + 2^56) = 27 mod 2^59": pow(3, 3 + 2 ** 56, 2 ** e27) == 27,
        "order_of_9_mod_2^59_is_2^56": pow(9, 2 ** 56, 2 ** e27) == 1 and pow(9, 2 ** 55, 2 ** e27) != 1,
    }
    assert out["A5_word_of_27"]["3^(3 + 2^57) = 27 mod 2^59"]
    assert not out["A5_word_of_27"]["3^(3 + 2^56) = 27 mod 2^59"]
    print("A5:", out["A5_word_of_27"], flush=True)

    # =====================================================================
    # B. Riemann's count of prime powers, by dropping class
    # =====================================================================
    Q, PHI, X_MAX = s04.Q, s04.PHI, s04.X_MAX
    checkpoints = [int(round(10 ** (6 + i / 20))) for i in range(61)]
    hists = s04.prime_residue_histograms(checkpoints)
    pi_odd = np.array([int(h.sum()) for h in hists])
    assert pi_odd[-1] + 1 == 50847534
    powers = []                                         # (p^k, k) for k >= 2, odd p
    for p in s04.base_primes(int(X_MAX ** 0.5) + 1):
        p = int(p)
        if p == 2:
            continue
        q, k = p * p, 2
        while q <= X_MAX:
            powers.append((q, k))
            q *= p
            k += 1
    pw = np.array([q for q, _ in powers], dtype=np.int64)
    pk = np.array([k for _, k in powers], dtype=np.int64)
    assert all((q % 8 == 1) for q, k in powers if k % 2 == 0)
    sq_h, hi_h = [], []                                  # weighted histograms: squares, cubes and higher
    for x in checkpoints:
        m2 = (pw <= x) & (pk == 2)
        m3 = (pw <= x) & (pk >= 3)
        sq_h.append(np.bincount(pw[m2] & (Q - 1), weights=np.full(m2.sum(), 0.5), minlength=Q))
        hi_h.append(np.bincount(pw[m3] & (Q - 1), weights=1.0 / pk[m3], minlength=Q))
    xs = np.array(checkpoints, dtype=np.float64)
    norm = np.log(xs) / np.sqrt(xs)
    a_all = np.arange(Q)
    cvals = np.where(a_all % 8 == 1, 3.0, -1.0)

    def curves_for(ind):
        rho = ind.sum() / PHI
        e_pi = np.array([(h * ind).sum() - rho * h.sum() for h in hists]) * norm
        d_sq = np.array([(h * ind).sum() - rho * h.sum() for h in sq_h]) * norm
        d_hi = np.array([(h * ind).sum() - rho * h.sum() for h in hi_h]) * norm
        return e_pi, d_sq, d_hi

    classes = {}
    for w in slib.dropping_words(10, e_max=s04.M):
        d = slib.word_data(w)
        if d["s"]:
            classes.setdefault(d["s"], []).append(d)
    rows, keep = [], {}
    for s in sorted(classes):
        e = classes[s][0]["e"]
        ind = np.zeros(Q)
        for d in classes[s]:
            ind[d["r"]::1 << e] = 1.0
        e_pi, d_sq, d_hi = curves_for(ind)
        e_Pi = e_pi + d_sq + d_hi
        keep[s] = (e_pi, e_Pi)
        rows.append({
            "s": s, "class_k": e + s,
            "predicted_mean_primes": -float((ind * cvals).sum()) / PHI,
            "observed_mean_primes": float(e_pi.mean()),
            "shift_from_squares": float(d_sq.mean()),
            "shift_from_cubes_and_higher": float(d_hi.mean()),
            "observed_mean_riemann_count": float(e_Pi.mean()),
            "checkpoints_behind_primes": int((e_pi < 0).sum()),
            "checkpoints_behind_riemann": int((e_Pi < 0).sum()),
        })
        print("B:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows[-1].items()}, flush=True)
    mod8 = {}
    for a in (1, 3, 5, 7):
        ind = (a_all % 8 == a).astype(float)
        e_pi, d_sq, d_hi = curves_for(ind)
        e_Pi = e_pi + d_sq + d_hi
        mod8[a] = {"predicted_mean_primes": -float((ind * cvals).sum()) / PHI,
                   "observed_mean_primes": float(e_pi.mean()),
                   "observed_mean_riemann_count": float(e_Pi.mean()),
                   "checkpoints_behind_primes": int((e_pi < 0).sum()),
                   "checkpoints_behind_riemann": int((e_Pi < 0).sum())}
    rms_pi = math.sqrt(sum(r["observed_mean_primes"] ** 2 for r in rows) / len(rows))
    rms_Pi = math.sqrt(sum(r["observed_mean_riemann_count"] ** 2 for r in rows) / len(rows))
    out["B_riemann_count"] = {
        "x_max": X_MAX, "checkpoints": len(checkpoints),
        "odd_prime_powers_k>=2_below_x_max": len(powers),
        "of_which_squares": int((pk == 2).sum()),
        "even_powers_all_1_mod_8": True,
        "by_class": rows, "race_mod_8": mod8,
        "rms_of_class_means_primes": rms_pi, "rms_of_class_means_riemann": rms_Pi,
    }
    print("B: mod 8", {a: {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()} for a, r in mod8.items()},
          "rms", round(rms_pi, 4), round(rms_Pi, 4), f"[{time.time() - t0:.1f}s]", flush=True)

    # =====================================================================
    # C. orders of vanishing along orbits
    # =====================================================================
    # exact: on a full period 2^e * p^j, each parity word sees p^j | T^e(n) exactly once
    e = 10
    exact = {}
    for p, j in ((5, 1), (5, 2), (5, 3), (7, 2), (7, 3), (11, 2), (13, 2)):
        pj = p ** j
        n = np.arange((1 << e) * pj, dtype=np.int64)
        x = n.copy()
        for _ in range(e):
            x = np.where(x & 1, (3 * x + 1) // 2, x // 2)
        per_word = np.bincount(n[x % pj == 0] & ((1 << e) - 1), minlength=1 << e)
        exact[f"{p}^{j}"] = {"words": 1 << e, "multiples_of_p^j_per_word_min_max": [int(per_word.min()), int(per_word.max())]}
        assert per_word.min() == per_word.max() == 1
    # at 3: the residue of T^e(n) mod 3^min(s, 3) is fixed by the word, and is never 0 mod 3 once s >= 1
    n = np.arange((1 << e) * 27, dtype=np.int64)
    x, s_arr = n.copy(), np.zeros(len(n), dtype=np.int64)
    for _ in range(e):
        s_arr += x & 1
        x = np.where(x & 1, (3 * x + 1) // 2, x // 2)
    fixed, div3 = True, 0
    for r in range(1 << e):
        sel = slice(r, None, 1 << e)
        s = int(s_arr[sel][0])
        mod = 3 ** min(s, 3)
        fixed &= len(np.unique(x[sel] % mod)) == 1
        if s:
            div3 += int((x[sel] % 3 == 0).sum())
    assert fixed and div3 == 0
    exact["3"] = {"residue_mod_3^min(s,3)_fixed_by_word": bool(fixed), "terms_divisible_by_3_after_an_odd_step": div3}

    # measured: the long orbits of S1, to third order
    rng = random.Random(20261210)
    pjs = [(p, j, p ** j) for p in (5, 7, 11, 13) for j in (1, 2, 3)]
    visits = {(p, j): 0 for p, j, _ in pjs}
    per_orbit = {(p, j): [] for p, j, _ in pjs}
    v2_hist = np.zeros(12, dtype=np.int64)
    odd_terms = 0
    bits, n_orbits, n_steps = 4096, 240, 6000
    for _ in range(n_orbits):
        before = dict(visits)
        m = rng.getrandbits(bits) | (1 << (bits - 1))
        for _ in range(8):
            m = slib.terras(m)
        while m % 2 == 0:
            m //= 2
        m = slib.terras(m)
        for _ in range(n_steps):
            for p in (5, 7, 11, 13):
                if m % p == 0:
                    r = m % p ** 3
                    visits[(p, 1)] += 1
                    if r % (p * p) == 0:
                        visits[(p, 2)] += 1
                        if r == 0:
                            visits[(p, 3)] += 1
            if m & 1:
                odd_terms += 1
                v2_hist[min(v2(3 * m + 1), 11)] += 1
            m = slib.terras(m)
        for key in visits:
            per_orbit[key].append((visits[key] - before[key]) / n_steps)
    steps = n_orbits * n_steps
    meas = {}
    for p, j, pj in pjs:
        rate = visits[(p, j)] / steps
        se = float(np.std(per_orbit[(p, j)], ddof=1) / np.sqrt(n_orbits))
        meas[f"{p}^{j}"] = {"visits": visits[(p, j)], "expected": steps / pj,
                            "rate_times_p^j": rate * pj, "standard_error": se * pj,
                            "z": (rate * pj - 1) / (se * pj)}
    out["C_orders_of_vanishing"] = {
        "exact_full_periods_e=10": exact,
        "orbits": n_orbits, "bits_at_start": bits, "steps_counted": steps,
        "measured": meas,
        "largest_abs_z": max(abs(v["z"]) for v in meas.values()),
        "odd_terms": odd_terms,
        "share_of_odd_terms_with_v2(3x+1)=j_times_2^j": {j: float(v2_hist[j] / odd_terms * 2 ** j) for j in range(1, 9)},
    }
    print("C:", {k: (v["visits"], round(v["expected"], 1), round(v["z"], 2)) for k, v in meas.items()},
          f"[{time.time() - t0:.1f}s]", flush=True)

    # =====================================================================
    # figure
    # =====================================================================
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 4.7))
    ax = axs[0]
    s_show = list(range(2, 11))
    for a, col in ((2, hstyle.BLUE), (3, hstyle.ORANGE), (4, hstyle.AQUA)):
        ss = [s for s in s_show if s >= a]
        ax.plot([s_show.index(s) for s in ss], [float(shares[a][s]) for s in ss], "-", color=col, lw=1.6)
        p = PRIMES_BY_A[a][0]
        ob = [hists_by_prime[p].get(s, 0) / J for s in ss]
        ax.plot([s_show.index(s) for s in ss], ob, "o", color=col, ms=5,
                label=f"a = {a}:  powers of {p}   (also {', '.join(str(x) for x in PRIMES_BY_A[a][1:])})")
    ax.set_yscale("log")
    ax.set_xticks(range(len(s_show)))
    ax.set_xticklabels([str(e_of[s] + s) for s in s_show])
    ax.set_xlabel("dropping class k")
    ax.set_ylabel("share of the odd exponents")
    ax.set_ylim(0.007, 6)
    ax.set_title("Odd powers of p: shares set by a = v₂(p + 1)")
    ax.legend(loc="upper right", title="line: share of the ball B_a in the class\ndots: counted over p, p³, …, p²⁰⁴⁷")

    ax = axs[1]
    e_pi, e_Pi = keep[1]
    ax.axhline(0, color=hstyle.AXIS, lw=1)
    ax.plot(xs, e_pi, color=hstyle.BLUE, label="primes")
    ax.plot(xs, e_Pi, color=hstyle.ORANGE, label="prime powers p^k, each with weight 1/k")
    ax.axhline(-0.5, color=hstyle.INK2, lw=1, ls="--", label="predicted mean for the primes, −1/2")
    ax.set_ylim(-1.15, 1.0)
    ax.set_xscale("log")
    ax.set_xlabel("x")
    ax.set_ylabel("excess in class 3, in units of √x / log x")
    ax.set_title("Class 3: counted with their powers, the primes run level")
    ax.legend(loc="upper left")

    ax = axs[2]
    ax.axhline(1, color=hstyle.AXIS, lw=1)
    plist = (5, 7, 11, 13)
    for j, col, dx in ((1, hstyle.BLUE, -0.22), (2, hstyle.ORANGE, 0.0), (3, hstyle.AQUA, 0.22)):
        y = [meas[f"{p}^{j}"]["rate_times_p^j"] for p in plist]
        err = [2 * meas[f"{p}^{j}"]["standard_error"] for p in plist]
        ax.errorbar(np.arange(len(plist)) + dx, y, yerr=err, fmt="o", color=col, ms=5, lw=1.4, capsize=3,
                    label=("p", "p²", "p³")[j - 1] + " divides the term")
    ax.set_xticks(range(len(plist)))
    ax.set_xticklabels([f"p = {p}" for p in plist])
    ax.set_ylabel("rate of visits × p^j   (bars: ± 2 standard errors)")
    ax.set_title("Along orbits, p^j divides one term in p^j")
    ax.legend(loc="upper left")
    fig.tight_layout()
    hstyle.save(fig, slib.RESULTS / "s07_prime_powers.png")

    out["seconds"] = time.time() - t0
    slib.save_json("s07_prime_powers", out)


if __name__ == "__main__":
    main()
