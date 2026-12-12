"""S9. The dropping times of p, p^3, p^5, ... determine p.

Open question from S7: the *set* of classes met by the odd powers of p only
gives a = v2(p + 1).  What does the *order* give?

Theorem (proved in the note).  Let q != q' be integers that are 3 mod 4.  Then
for some j the numbers q^(2j+1) and q'^(2j+1) have different dropping times.

Proof idea.  For odd k, v2(q^k - q'^k) = v2(q - q') = m.  So the two k-th powers
share their first m parity steps and take different branches at step m + 1.  The
odd powers of q are dense in a ball, so some power follows any chosen word of
that ball: choose "a prefix of length m that stays above, then halvings until
the drop".  The other number takes the odd branch at step m + 1 and ends with
at least one more odd step.

This script measures how many powers are needed.

A  For B = 6..24: the least J such that all integers 3 mod 4 below 2^B have
   different J-term sequences.  Also for primes only.
B  q against q + 2^m: the first index where they differ, m up to 50, for
   q = 3, 7, 31, 127, against the share of the ball that survives m steps.
C  A worked decoding: how the candidates for a hidden prime shrink term by term.

All arithmetic is exact modulo 2^64: the class of x is decided by x mod 2^e when
x drops within e <= 62 Terras steps; otherwise the symbol "late" is used, which
can only merge sequences, never split them.
"""
from __future__ import annotations

import time

import numpy as np
from numba import njit, prange

import slib
from slib import hstyle

plt = hstyle.plt
hstyle.apply()

LATE = 255
MAXSTEPS = 62


def drop_table():
    """E[s] = Terras steps at which a walk with s odd steps drops: least e with 2^e > 3^s."""
    return np.array([(3 ** s).bit_length() for s in range(64)], dtype=np.int64)


@njit(cache=True)
def odd_steps_to_drop(x, E):
    """Number of odd steps to the first drop of any large n = x mod 2^64, or LATE."""
    s = 0
    e = 0
    while e < MAXSTEPS:
        if x & np.uint64(1):
            x = (np.uint64(3) * x + np.uint64(1)) >> np.uint64(1)
            s += 1
        else:
            x = x >> np.uint64(1)
        e += 1
        if e >= E[s]:
            return s
    return LATE


@njit(parallel=True, cache=True)
def sequences(q, j0, j1, E):
    """out[i, j - j0] = class symbol of q[i]^(2j+1) for j0 <= j < j1."""
    n = len(q)
    out = np.zeros((n, j1 - j0), dtype=np.uint8)
    for i in prange(n):
        p = np.uint64(q[i])
        p2 = p * p
        x = p
        for _ in range(j0):
            x = x * p2
        for j in range(j0, j1):
            out[i, j - j0] = odd_steps_to_drop(x, E)
            x = x * p2
    return out


@njit(cache=True)
def first_difference(p, p_other, jmax, E):
    a = np.uint64(p)
    b = np.uint64(p_other)
    a2 = a * a
    b2 = b * b
    x = a
    y = b
    for j in range(jmax):
        if odd_steps_to_drop(x, E) != odd_steps_to_drop(y, E):
            return j
        x = x * a2
        y = y * b2
    return -1


@njit(parallel=True, cache=True)
def first_difference_many(q, m, jmax, E):
    out = np.zeros(len(q), dtype=np.int64)
    bit = np.uint64(1) << np.uint64(m)
    for i in prange(len(q)):
        out[i] = first_difference(q[i], q[i] ^ bit, jmax, E)
    return out


def terms_needed(q, E, block=32, jcap=1 << 16):
    """Least J such that all numbers in q have different first-J sequences; also the survivors per J."""
    alive = np.arange(len(q))
    group = np.zeros(len(q), dtype=np.int64)          # id of the set of numbers still identical
    history = []
    j0 = 0
    while len(alive) and j0 < jcap:
        seq = sequences(q[alive], j0, j0 + block, E)
        for t in range(block):
            key = group[alive].astype(np.int64) * 256 + seq[:, t]
            _, inv, counts = np.unique(key, return_inverse=True, return_counts=True)
            keep = counts[inv] > 1
            group[alive] = inv
            alive = alive[keep]
            seq = seq[keep]
            history.append(int(len(alive)))
            if len(alive) == 0:
                return j0 + t + 1, history
        j0 += block
    return None, history


def sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.flatnonzero(s)


def survival(a, m_max):
    """Share of the ball B_a (exactly a leading odd steps) that has not dropped after m steps, m = 0..m_max.

    With a = 0: the share of all numbers that are 3 mod 4.
    """
    # paths as (steps, odd steps); alive iff 3^odd > 2^steps at every step so far
    if a == 0:
        cur, out, steps = {2: 1.0}, [1.0] * 3, 2      # after the two forced odd steps
    else:
        cur, out, steps = {a: 1.0}, [1.0] * (a + 2), a + 1   # a odd steps, one even; unit = the ball
    while steps < m_max:
        nxt = {}
        for s, w in cur.items():
            for ds in (0, 1):
                s2 = s + ds
                if 3 ** s2 > 2 ** (steps + 1):
                    nxt[s2] = nxt.get(s2, 0.0) + w / 2
        cur = nxt
        steps += 1
        out.append(sum(cur.values()))
    return out


def main():
    t0 = time.time()
    out = {}
    E = drop_table()

    # sanity: the symbols agree with exact dropping on big integers
    def exact(n):
        x, e, s = n, 0, 0
        while True:
            s += x & 1
            x = slib.terras(x)
            e += 1
            if x < n:
                return s, e
    bad = 0
    for p in (3, 7, 11, 19, 23, 31, 47, 127, 191, 223):
        x = p
        for j in range(200):
            s, e = exact(x)
            sym = int(odd_steps_to_drop(np.uint64(x % 2 ** 64), E))
            bad += sym != (s if e <= MAXSTEPS else LATE)
            x *= p * p
    assert bad == 0
    out["sanity_symbols_against_exact_dropping"] = {"cases": 2000, "failures": bad}

    # ---- A. how many terms separate everything below 2^B ---------------------
    arow = []
    for B in range(6, 25, 2):
        q = np.arange(3, 1 << B, 4, dtype=np.uint64)
        J, hist = terms_needed(q, E)
        arow.append({"B": B, "numbers": int(len(q)), "terms_needed": J,
                     "still_tied_after_1_2_4_8_16_32_terms": [hist[i - 1] if i <= len(hist) else 0 for i in (1, 2, 4, 8, 16, 32)]})
        print("A:", arow[-1], f"[{time.time() - t0:.1f}s]", flush=True)
    primes = sieve(1 << 24)
    primes = primes[primes % 4 == 3].astype(np.uint64)
    prow = []
    for B in (12, 16, 20, 24):
        q = primes[primes < (1 << B)]
        J, hist = terms_needed(q, E)
        prow.append({"B": B, "primes_3_mod_4": int(len(q)), "terms_needed": J,
                     "still_tied_after_1_2_4_8_16_32_terms": [hist[i - 1] if i <= len(hist) else 0 for i in (1, 2, 4, 8, 16, 32)]})
        print("A primes:", prow[-1], f"[{time.time() - t0:.1f}s]", flush=True)
    out["A_terms_needed"] = {"all_integers_3_mod_4_below_2^B": arow, "primes_3_mod_4_below_2^B": prow}

    # ---- B. q against q + 2^m -----------------------------------------------------
    brow = {}
    for p in (3, 7, 31, 127):
        a = ((p + 1) & -(p + 1)).bit_length() - 1
        surv = survival(a, 52)
        rows = []
        for m in range(a + 1, 51):
            j = int(first_difference(p, p + (1 << m), 1 << 22, E))
            rows.append({"m": m, "first_index_where_they_differ": j, "share_of_ball_alive_after_m_steps": surv[m],
                         "one_over_that_share": 1 / surv[m]})
        brow[p] = {"a": a, "rows": rows}
        print("B:", p, [(r["m"], r["first_index_where_they_differ"]) for r in rows if r["m"] % 5 == 0],
              f"[{time.time() - t0:.1f}s]", flush=True)
    out["B_q_against_q_plus_2^m"] = brow
    # the same for random q: flip bit m of q and count the powers needed to notice
    rng = np.random.default_rng(20261211)
    qs = (rng.integers(0, 2 ** 62, size=4000, dtype=np.uint64) << np.uint64(2)) | np.uint64(3)
    surv_all = survival(0, 52)
    srow = []
    for m in range(2, 51):
        fd = first_difference_many(qs, m, 1 << 16, E)
        ok = fd[fd >= 0] + 1
        srow.append({"m": m, "median_powers_needed": float(np.median(ok)),
                     "tenth_and_ninetieth_percentile": [float(np.percentile(ok, 10)), float(np.percentile(ok, 90))],
                     "not_separated_within_65536_powers": int((fd < 0).sum()),
                     "share_of_3_mod_4_alive_after_m_steps": surv_all[m]})
    out["B_random_q_bit_flip"] = {"samples": int(len(qs)), "rows": srow}
    print("B random:", [(r["m"], r["median_powers_needed"], round(1 / r["share_of_3_mod_4_alive_after_m_steps"], 1))
                        for r in srow if r["m"] % 6 == 0], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- C. decoding a hidden prime ----------------------------------------------------
    hidden = 104723
    assert hidden in set(int(x) for x in primes[primes < 200000])
    q = np.arange(3, 1 << 24, 4, dtype=np.uint64)
    target = sequences(np.array([hidden], dtype=np.uint64), 0, 64, E)[0]
    cand = q
    trace = []
    for j in range(64):
        col = sequences(cand, j, j + 1, E)[:, 0]
        cand = cand[col == target[j]]
        trace.append(int(len(cand)))
        if len(cand) == 1:
            break
    out["C_decoding"] = {"hidden_prime": hidden, "searched": "all integers 3 mod 4 below 2^24",
                         "symbols_(odd_steps_to_drop)": [int(x) for x in target[:len(trace)]],
                         "candidates_left_after_each_term": trace, "recovered": int(cand[0])}
    assert int(cand[0]) == hidden
    print("C:", out["C_decoding"], flush=True)

    # ---- figure ---------------------------------------------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 4.7))
    ax = axs[0]
    ax.plot([r["B"] for r in arow], [r["terms_needed"] for r in arow], "o-", color=hstyle.BLUE, ms=5,
            label="all integers that are 3 mod 4")
    ax.plot([r["B"] for r in prow], [r["terms_needed"] for r in prow], "s", color=hstyle.ORANGE, ms=7, mfc="none", mew=1.6,
            label="primes only")
    ax.set_yscale("log")
    ax.set_xticks([r["B"] for r in arow])
    ax.set_xlabel("B  (numbers below 2^B)")
    ax.set_ylabel("odd powers needed to tell all of them apart")
    ax.set_title("The dropping times of q, q³, q⁵, … identify q")
    ax.legend(loc="upper left")

    ax = axs[1]
    ms = [r["m"] for r in srow]
    ax.fill_between(ms, [r["tenth_and_ninetieth_percentile"][0] for r in srow],
                    [r["tenth_and_ninetieth_percentile"][1] for r in srow], color=hstyle.BLUE, alpha=0.2, lw=0,
                    label="middle 80% of 4,000 random q")
    ax.plot(ms, [r["median_powers_needed"] for r in srow], "o-", color=hstyle.BLUE, ms=3.5, lw=1.2, label="median")
    ax.plot(ms, [1 / r["share_of_3_mod_4_alive_after_m_steps"] for r in srow], "-", color=hstyle.ORANGE, lw=1.6,
            label="1 / share of numbers not yet dropped after m steps")
    ax.set_yscale("log")
    ax.set_xlabel("m  (bit of q that is flipped)")
    ax.set_ylabel("odd powers needed to notice")
    ax.set_title("Deeper bits of q need more powers")
    ax.legend(loc="upper left")

    ax = axs[2]
    tr = out["C_decoding"]["candidates_left_after_each_term"]
    ax.semilogy(range(1, len(tr) + 1), tr, "o-", color=hstyle.BLUE, ms=5)
    ax.set_xlabel("dropping times used  (of q, q³, q⁵, …)")
    ax.set_ylabel("candidates left below 2²⁴")
    ax.set_title(f"Recovering the hidden prime {hidden}")
    fig.tight_layout()
    hstyle.save(fig, slib.RESULTS / "s09_powers_determine_the_prime.png")

    out["seconds"] = time.time() - t0
    slib.save_json("s09_powers_determine_the_prime", out)


if __name__ == "__main__":
    main()
