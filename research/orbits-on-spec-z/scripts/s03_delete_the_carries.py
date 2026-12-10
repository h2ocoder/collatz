"""S3. Delete the carries: the Collatz map over F_2[x], where the integers really are a curve.

A polynomial over F_2 is stored as a Python/NumPy integer: bit i is the
coefficient of x^i.  Addition is XOR, multiplication by x is a left shift.
So the "qx+1 map without carries" is

    T_q(f) = f >> 1                      if bit 0 of f is 0     (divide by x)
           = ((q (*) f) XOR 1) >> 1      if bit 0 of f is 1

where (*) is carry-less multiplication and q is read as a polynomial:
3 = x+1, 5 = x^2+1, 7 = x^2+x+1, 15 = (x+1)^3.

Parts
  A  q = 3 twin, every polynomial of degree <= 22: all reach 1; stopping time law.
  B  dropping-word counts of the twins of 3, 5, 7 against Collatz (A100982).
  C  what the carries are worth: bits gained at an odd step along integer orbits.
  D  fate of the twins of 5, 7 (critical) and 15 (Matthews-Leigh divergent example).
  E  figure.
"""
from __future__ import annotations

import math
import random
import time
from collections import Counter

import numpy as np
from numba import njit

import slib
from slib import hstyle

plt = hstyle.plt
hstyle.apply()


# ---------------------------------------------------------------------------
# the maps
# ---------------------------------------------------------------------------

def clmul_small(f: int, q: int) -> int:
    """Carry-less product of f with a small constant q."""
    r = 0
    j = 0
    while q >> j:
        if (q >> j) & 1:
            r ^= f << j
        j += 1
    return r


def twin(f: int, q: int) -> int:
    return f >> 1 if not f & 1 else (clmul_small(f, q) ^ 1) >> 1


def deg(f: int) -> int:
    return f.bit_length() - 1


@njit(cache=True)
def twin3_census(D):
    """q = 3 twin on every f with 2 <= f < 2^(D+1) (uint64 is ample: degree never grows).

    Returns per degree: max and sum of total stopping time (steps to reach 1),
    count of f whose stopping time differs from 1 + v_x(f+1) (odd f) or 1 (even f),
    and the count of f that failed to reach 1 within the cap.
    """
    mx = np.zeros(D + 1, dtype=np.int64)
    sm = np.zeros(D + 1, dtype=np.int64)
    arg = np.zeros(D + 1, dtype=np.int64)
    bad_law = 0
    not_reached = 0
    hist = np.zeros(D + 3, dtype=np.int64)       # stopping-time histogram, all f of degree D
    for f0 in range(2, 1 << (D + 1)):
        d0 = 0
        t = f0
        while t > 1:
            t >>= 1
            d0 += 1
        # predicted stopping time
        if f0 & 1:
            g = f0 ^ 1
            v = 0
            while g & 1 == 0:
                g >>= 1
                v += 1
            pred = 1 + v
        else:
            pred = 1
        f = f0
        steps = 0
        stop = 0
        while f != 1 and steps < 100000:
            if f & 1:
                f = ((f << 1) ^ f ^ 1) >> 1
            else:
                f >>= 1
            steps += 1
            if stop == 0:
                d = 0
                t = f
                while t > 1:
                    t >>= 1
                    d += 1
                if d < d0:
                    stop = steps
        if f != 1:
            not_reached += 1
        if stop != pred:
            bad_law += 1
        if d0 == D and stop < D + 3:
            hist[stop] += 1
        if steps > mx[d0]:
            mx[d0] = steps
            arg[d0] = f0
        sm[d0] += steps
    return mx, sm, arg, bad_law, not_reached, hist


def first_passage_counts(q: int, e_max: int):
    """Number of residue classes mod x^e whose first drop in degree is at step e.

    The first e parities of f depend only on f mod x^e (same proof as Terras),
    and the degree after j steps is deg f + (deg q - 1) * odd - even, so the
    count is over the 2^e residues, using a high-degree representative.
    """
    gain = deg(q) - 1
    out = {}
    for e in range(1, e_max + 1):
        cnt = 0
        top = 1 << (e + 40)                      # a representative far above the low bits
        for r in range(1 << e):
            f = top | r
            h = 0
            dropped_at = 0
            for j in range(1, e + 1):
                if f & 1:
                    h += gain
                else:
                    h -= 1
                f = twin(f, q)
                if h < 0:
                    dropped_at = j
                    break
            if dropped_at == e:
                cnt += 1
        out[e] = cnt
    return out


def collatz_first_passage(e_max: int):
    """Same count for the integers: dropping words of length e (A100982 by length)."""
    out = Counter()
    for w in slib.dropping_words(e_max, e_max=e_max):
        out[len(w)] += 1
    return {e: out.get(e, 0) for e in range(1, e_max + 1)}


def census(q: int, D: int, cap: int):
    """Fate of every f of degree <= D under the twin of q: which cycle, or unresolved."""
    cyc = {}
    fate = Counter()
    unresolved = 0
    maxdeg_unres = 0
    for f0 in range(1, 1 << (D + 1)):
        power = lam = 1
        tort = f0
        hare = twin(f0, q)
        steps = 1
        ok = True
        while tort != hare:
            if power == lam:
                tort = hare
                power *= 2
                lam = 0
            hare = twin(hare, q)
            lam += 1
            steps += 1
            if steps > cap:
                ok = False
                break
        if not ok:
            unresolved += 1
            maxdeg_unres = max(maxdeg_unres, deg(hare))
            continue
        m = hare
        c = twin(hare, q)
        L = 1
        while c != hare:
            m = min(m, c)
            c = twin(c, q)
            L += 1
        cyc[m] = L
        fate[m] += 1
    return cyc, fate, unresolved, maxdeg_unres


def main():
    out = {}
    t0 = time.time()

    # ---- A. the twin of 3 --------------------------------------------------
    D = 22
    mx, sm, arg, bad_law, not_reached, hist = twin3_census(D)
    cnt = np.array([0, 1] + [1 << d for d in range(1, D + 1)])[1:]   # number of f of degree d (d>=1): 2^d
    mean = [sm[d] / (1 << d) for d in range(1, D + 1)]
    out["A_twin3"] = {
        "max_degree": D,
        "polynomials_checked": (1 << (D + 1)) - 2,
        "failed_to_reach_1": int(not_reached),
        "stopping_time_law_violations": int(bad_law),
        "max_total_stopping_time_by_degree": {d: int(mx[d]) for d in range(1, D + 1)},
        "argmax_by_degree": {d: int(arg[d]) for d in range(1, D + 1)},
        "mean_total_stopping_time_by_degree": {d: mean[d - 1] for d in range(1, D + 1)},
        "stopping_time_histogram_degree_D": {j: int(hist[j]) for j in range(1, D + 3)},
    }
    ds = np.arange(8, D + 1)
    slope = np.polyfit(np.log(ds), np.log(mx[8:D + 1]), 1)[0]
    out["A_twin3"]["loglog_slope_of_max_vs_degree_8_to_D"] = float(slope)
    print(f"A: {(1 << (D + 1)) - 2} polynomials, failed {not_reached}, law violations {bad_law}, "
          f"max(d={D}) = {mx[D]}, mean(d={D}) = {mean[-1]:.3f}, slope {slope:.3f}  [{time.time() - t0:.1f}s]", flush=True)

    # ---- B. dropping-word counts -------------------------------------------
    E = 17
    fp = {q: first_passage_counts(q, E) for q in (3, 5, 7)}
    fpz = collatz_first_passage(E)
    catalan = {2 * j + 1: math.comb(2 * j, j) // (j + 1) for j in range(0, E // 2 + 1)}
    out["B_first_passage"] = {
        "length_e": list(range(1, E + 1)),
        "twin_of_3": [fp[3][e] for e in range(1, E + 1)],
        "twin_of_5": [fp[5][e] for e in range(1, E + 1)],
        "twin_of_7": [fp[7][e] for e in range(1, E + 1)],
        "catalan_at_odd_e": [catalan.get(e, 0) for e in range(1, E + 1)],
        "collatz_3x+1": [fpz[e] for e in range(1, E + 1)],
    }
    assert [fp[5][e] for e in range(1, E + 1)] == [catalan.get(e, 0) for e in range(1, E + 1)]
    assert [fp[7][e] for e in range(1, E + 1)] == [catalan.get(e, 0) for e in range(1, E + 1)]
    assert [fp[3][e] for e in range(1, E + 1)] == [1] + [1] * (E - 1)
    print("B:", out["B_first_passage"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- C. what the carries are worth ------------------------------------
    rng = random.Random(20261210)
    res_c = {}
    for q in (3, 5, 7):
        gains = Counter()
        odd_steps = 0
        for _ in range(40):
            n = rng.getrandbits(3000) | (1 << 2999) | 1
            for _ in range(1500):                      # stay in the regime where n is huge
                if n & 1:
                    m = q * n + 1
                    gains[m.bit_length() - n.bit_length()] += 1
                    odd_steps += 1
                    n = m >> 1
                else:
                    n >>= 1
        base = int(math.floor(math.log2(q)))
        res_c[q] = {
            "odd_steps": odd_steps,
            "bits_gained_histogram": dict(sorted(gains.items())),
            "share_with_one_extra_bit": gains[base + 1] / odd_steps,
            "fractional_part_of_log2_q": math.log2(q) - base,
            "bits_without_carries": base,
        }
    out["C_carry_ledger"] = res_c
    print("C:", res_c, f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- D. fate of the other twins ---------------------------------------
    res_d = {}
    for q, D2, cap in ((3, 10, 4000), (5, 10, 4000), (7, 10, 4000)):
        cyc, fate, unresolved, mdu = census(q, D2, cap)
        lens = Counter(cyc.values())
        res_d[q] = {
            "starts": (1 << (D2 + 1)) - 1, "degree_at_most": D2, "step_cap": cap,
            "cycles_found": len(cyc),
            "cycle_lengths": dict(sorted(lens.items())),
            "unresolved": unresolved,
            "degree_of_unresolved_at_cap_max": mdu,
            "largest_basins": [[int(m), int(c)] for m, c in fate.most_common(5)],
        }
        print("D:", q, res_d[q], f"[{time.time() - t0:.1f}s]", flush=True)
    # unresolved share against the cap, for the critical twins (random-walk tail ~ cap^-1/2)
    tail = {}
    for q in (5, 7):
        row = {}
        for cap in (250, 1000, 4000, 16000):
            _, _, unresolved, _ = census(q, 8, cap)
            row[cap] = unresolved / ((1 << 9) - 1)
        tail[q] = row
    res_d["unresolved_share_vs_cap_degree_le_8"] = tail
    print("D tail:", tail, f"[{time.time() - t0:.1f}s]", flush=True)
    # Matthews-Leigh: multiplier (x+1)^3, start 1 + x + x^3
    f = 0b1011
    ml = []
    for _ in range(20000):
        ml.append(deg(f))
        f = twin(f, 15)
    res_d["matthews_leigh"] = {
        "multiplier": "(x+1)^3", "start": "1 + x + x^3",
        "degree_after_steps": {t: ml[t] for t in (0, 10, 100, 1000, 10000, 19999)},
        "min_degree_after_step_100": min(ml[100:]),
    }
    print("D ML:", res_d["matthews_leigh"], f"[{time.time() - t0:.1f}s]", flush=True)
    out["D_other_twins"] = res_d

    # ---- E. figure ---------------------------------------------------------
    fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.2))

    def spacetime(ax, start, step, title, rows=72, cols=16):
        img = np.zeros((rows, cols), dtype=np.uint8)
        v = start
        for i in range(rows):
            for j in range(cols):
                img[i, cols - 1 - j] = (v >> j) & 1
            if v == 1 and i > 0:
                img[i + 1:, :] = 0
                break
            v = step(v)
        ax.imshow(img, cmap=hstyle.SEQ0, aspect="auto", vmin=0, vmax=1.6)
        hstyle.image_axes(ax, title)
        ax.set_ylabel("time (steps), downward")

    ax = axs[0, 0]
    gs = ax.get_subplotspec().subgridspec(1, 2, wspace=0.12)
    ax.remove()
    a1 = fig.add_subplot(gs[0, 0])
    a2 = fig.add_subplot(gs[0, 1])
    spacetime(a1, 27, slib.terras, "27 with carries (integers)")
    spacetime(a2, 27, lambda f: twin(f, 3), "27 without carries (F₂[x])")
    a2.set_ylabel("")

    ax = axs[0, 1]
    v, tr_int = 27, []
    while v != 1:
        tr_int.append(math.log2(v))
        v = slib.terras(v)
    tr_int.append(0)
    v, tr_pol = 27, []
    while v != 1:
        tr_pol.append(deg(v))
        v = twin(v, 3)
    tr_pol.append(0)
    ax.plot(tr_int, color=hstyle.BLUE, label="integers: log₂ of the value")
    ax.plot(tr_pol, color=hstyle.ORANGE, label="F₂[x]: degree")
    ax.set_xlabel("steps")
    ax.set_ylabel("size")
    ax.set_title("Size along the orbit of 27")
    ax.legend()

    ax = axs[1, 0]
    es = np.arange(1, E + 1)
    z = np.array([fpz[e] for e in es], dtype=float)
    c5 = np.array([fp[5][e] for e in es], dtype=float)
    c3 = np.array([fp[3][e] for e in es], dtype=float)
    ax.plot(es[z > 0], z[z > 0], "o-", color=hstyle.BLUE, label="3x+1 over the integers (slope log₂3)")
    ax.plot(es[c5 > 0], c5[c5 > 0], "s-", color=hstyle.ORANGE, label="twins of 5 and 7 (slope 2): Catalan")
    ax.plot(es, c3, "^-", color=hstyle.AQUA, label="twin of 3 (slope 1): always 1")
    ax.set_yscale("log")
    ax.set_xlabel("length of the dropping word (Terras steps)")
    ax.set_ylabel("number of dropping words")
    ax.set_title("How many ways to drop")
    ax.legend()

    ax = axs[1, 1]
    dd = np.arange(1, D + 1)
    ax.plot(dd, mx[1:D + 1], "o-", color=hstyle.BLUE, label="longest orbit to 1")
    ax.plot(dd, mean, "s-", color=hstyle.ORANGE, label="average")
    ax.plot(dd, dd ** 1.5, color=hstyle.INK2, lw=1, ls="--", label="degree^1.5")
    ax.set_xlabel("degree")
    ax.set_ylabel("steps to reach 1")
    ax.set_title("The twin of 3: every polynomial reaches 1")
    ax.legend()
    fig.tight_layout()
    hstyle.save(fig, slib.RESULTS / "s03_delete_the_carries.png")

    out["seconds"] = time.time() - t0
    slib.save_json("s03_delete_the_carries", out)


if __name__ == "__main__":
    main()
