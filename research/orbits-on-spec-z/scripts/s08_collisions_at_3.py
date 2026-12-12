"""S8. Where the tree at 3 stops being one-to-one.

Open question 1 of the thread.  S2 proved that for s <= 15 odd steps no two
dropping words of a class land on the same residue mod 3^s, and left larger s
open.  This script settles it.

Reformulation.  A word w with s odd steps at Terras positions k_0 < ... < k_(s-1)
has T_w(x) = (3^s x + c_w) / 2^e = (3^s / 2^e)(x + Theta_w), with
    c_w = sum_i 3^(s-1-i) 2^(k_i),      Theta_w = c_w / 3^s.
Two words of one class land on the same residue mod 3^s iff c_w = c_w' mod 3^s,
iff Theta_w - Theta_w' is a non-zero integer (a multiple of 4, S2), iff there
are integers n (following w') and n' = n - (Theta_w - Theta_w') (following w)
with T_w'(n) = T_w(n').  So:

    a collision at 3  <=>  two different integers with the same dropping time
                           and the same dropping destination.

Parts
  A  exact extremes of Theta in each class.  max - min < 4 for s <= 20: no
     collision is possible there.
  B  for s >= 21: every word with Theta >= min + 4 is enumerated (depth-first,
     pruned with the exact upper bound), and c - 4m 3^s is decoded back into a
     word if it is one.  Counts of colliding pairs per class.
  C  the pairs of the first class that has any, as integers, checked by direct
     iteration.
  D  independent check: every n = 3 mod 4 below 2^33 is iterated to its first
     drop; all pairs with equal (time, destination) are listed.
  E  how many collisions chance would give: the distribution of Theta over a
     whole class against the lattice of possible values.
"""
from __future__ import annotations

import math
import time
from fractions import Fraction

import numpy as np
from numba import njit, prange

import slib
from slib import hstyle

plt = hstyle.plt
hstyle.apply()

S_SEARCH_MAX = 30           # B: classes searched (int64 arithmetic is safe to s = 36)
SCAN_BITS = 33              # D: all n below 2^33
S_FULL = (22, 23, 24)       # E: classes enumerated in full


def kmax(i: int) -> int:
    """Largest position allowed for the odd step number i (from 0): 2^k < 3^i."""
    return 0 if i == 0 else (3 ** i).bit_length() - 1


def e_of(s: int) -> int:
    return (3 ** s).bit_length()            # smallest e with 2^e > 3^s


def extremes(s: int):
    cmin = 3 ** s - 2 ** s                                   # all odd steps first
    cmax = sum(3 ** (s - 1 - i) << kmax(i) for i in range(s))  # every odd step as late as allowed
    return cmin, cmax


def count_words(s_max: int):
    """N(s): number of dropping words with s odd steps, by dynamic programming."""
    out = {1: 1}
    ways = {1: 1}                                            # position of odd step 1 -> count
    for i in range(2, s_max):
        new = {}
        acc = 0
        prev = sorted(ways)
        j = 0
        for k in range(i, kmax(i) + 1):
            while j < len(prev) and prev[j] < k:
                acc += ways[prev[j]]
                j += 1
            new[k] = acc
        ways = new
        out[i + 1] = sum(ways.values())
    out[2] = 1
    return out


@njit(cache=True)
def decode(c, s, KM, P3, ks_out):
    """If c is the constant of a dropping word with s odd steps, write its positions and return True."""
    R = c
    prev = -1
    for i in range(s):
        if R <= 0:
            return False
        k = 0
        while (R >> k) & 1 == 0:
            k += 1
        if k <= prev or k > KM[i]:
            return False
        ks_out[i] = k
        R -= P3[s - 1 - i] << k
        prev = k
    return R == 0


@njit(cache=True)
def search(s, KM, P3, U, cmin, step, cap):
    """All words with c >= cmin + step, and their partners c - m*step.  Returns counts and the first pairs."""
    target = cmin + step
    ks = np.zeros(s, dtype=np.int64)
    C = np.zeros(s + 1, dtype=np.int64)
    nxt = np.zeros(s, dtype=np.int64)          # next k to try at each level
    lo = np.zeros(s, dtype=np.int64)
    hi_out = np.zeros((cap, s), dtype=np.int64)
    lo_out = np.zeros((cap, s), dtype=np.int64)
    m_out = np.zeros(cap, dtype=np.int64)
    n_high = 0
    n_pairs = 0
    n_high_with_partner = 0
    ks[0] = 0
    ks[1] = 1
    C[2] = P3[s - 1] + 2 * P3[s - 2]
    i = 2
    nxt[2] = KM[2]
    while i >= 2:
        if i == s:
            n_high += 1
            c = C[s]
            c2 = c - step
            m = 1
            found = False
            while c2 >= cmin:
                if decode(c2, s, KM, P3, lo):
                    found = True
                    if n_pairs < cap:
                        hi_out[n_pairs, :] = ks
                        lo_out[n_pairs, :] = lo
                        m_out[n_pairs] = m
                    n_pairs += 1
                c2 -= step
                m += 1
            if found:
                n_high_with_partner += 1
            i -= 1
            continue
        k = nxt[i]
        if k <= ks[i - 1]:
            i -= 1
            continue
        c_new = C[i] + (P3[s - 1 - i] << k)
        if c_new + U[i + 1] < target:
            i -= 1                               # smaller k only lowers the bound
            continue
        nxt[i] = k - 1
        ks[i] = k
        C[i + 1] = c_new
        i += 1
        if i < s:
            nxt[i] = KM[i]
    return n_high, n_pairs, n_high_with_partner, hi_out, lo_out, m_out


@njit(cache=True)
def theta_histogram(s, KM, P3, cmin, width, nbins):
    """Histogram of c over the whole class, in bins of the given width starting at cmin.

    Also split by a1 = number of leading odd steps (agreement with the orbit of -1)
    and by a5 = number of leading steps that agree with the orbit of -5 (1,1,0 repeated).
    """
    hist = np.zeros(nbins, dtype=np.int64)
    h1 = np.zeros((64, nbins), dtype=np.int64)
    h5 = np.zeros((64, nbins), dtype=np.int64)
    ks = np.zeros(s, dtype=np.int64)
    C = np.zeros(s + 1, dtype=np.int64)
    nxt = np.zeros(s, dtype=np.int64)
    ks[1] = 1
    C[2] = P3[s - 1] + 2 * P3[s - 2]
    i = 2
    nxt[2] = KM[2]
    total = 0
    while i >= 2:
        if i == s:
            total += 1
            b = (C[s] - cmin) // width
            hist[b] += 1
            a1 = 0
            while a1 < s and ks[a1] == a1:
                a1 += 1
            a5 = -1
            for j in range(s):
                p = 3 * (j // 2) + (j % 2)          # where -5 has its odd step number j
                if ks[j] != p:
                    a5 = min(ks[j], p)
                    break
            if a5 < 0:
                a5 = 63
            h1[min(a1, 63), b] += 1
            h5[min(a5, 63), b] += 1
            i -= 1
            continue
        k = nxt[i]
        if k <= ks[i - 1]:
            i -= 1
            continue
        nxt[i] = k - 1
        ks[i] = k
        C[i + 1] = C[i] + (P3[s - 1 - i] << k)
        i += 1
        if i < s:
            nxt[i] = KM[i]
    return total, hist, h1, h5


@njit(parallel=True, cache=True)
def scan_block(start, nsub, sublen, s_min, cap):
    """First drops of all n = 3 mod 4 in [start, start + nsub*sublen).  Records (n, e, d) when s >= s_min."""
    out_n = np.zeros((nsub, cap), dtype=np.uint64)
    out_e = np.zeros((nsub, cap), dtype=np.int64)
    out_d = np.zeros((nsub, cap), dtype=np.uint64)
    cnt = np.zeros(nsub, dtype=np.int64)
    ovf = np.zeros(nsub, dtype=np.int64)
    limit = np.uint64(6148914691236517204)               # (2^64 - 2) / 3
    for b in prange(nsub):
        a = start + b * sublen
        n = a + ((3 - a) % 4)
        end = a + sublen
        while n < end:
            x = np.uint64(n)
            nn = np.uint64(n)
            e = 0
            s = 0
            bad = False
            while True:
                if x & np.uint64(1):
                    if x > limit:
                        bad = True
                        break
                    x = (np.uint64(3) * x + np.uint64(1)) >> np.uint64(1)
                    s += 1
                else:
                    x = x >> np.uint64(1)
                e += 1
                if x < nn:
                    break
            if bad:
                ovf[b] += 1
            elif s >= s_min:
                j = cnt[b]
                if j < cap:
                    out_n[b, j] = nn
                    out_e[b, j] = e
                    out_d[b, j] = x
                cnt[b] += 1
            n += 4
    return out_n, out_e, out_d, cnt, ovf


def first_drop(n: int):
    x, e, s = n, 0, 0
    while True:
        s += x & 1
        x = slib.terras(x)
        e += 1
        if x < n:
            return e, s, x


def first_drop_minus(n: int):
    """First drop under the 3x - 1 map: x/2, or (3x - 1)/2 for odd x."""
    x, e, s = n, 0, 0
    while True:
        if x & 1:
            x, s = (3 * x - 1) // 2, s + 1
        else:
            x //= 2
        e += 1
        if x < n:
            return e, s, x


def residue_of(ks, s):
    e = e_of(s)
    c = sum(3 ** (s - 1 - i) << int(k) for i, k in enumerate(ks))
    return (-c * pow(3 ** s, -1, 1 << e)) % (1 << e), c


def main():
    t0 = time.time()
    out = {}

    # ---- A. exact extremes -------------------------------------------------
    rows = []
    for s in range(3, 41):
        cmin, cmax = extremes(s)
        rows.append({"s": s, "class_k": e_of(s) + s,
                     "theta_min": float(Fraction(cmin, 3 ** s)), "theta_max": float(Fraction(cmax, 3 ** s)),
                     "spread": float(Fraction(cmax - cmin, 3 ** s)),
                     "spread_below_4": cmax - cmin < 4 * 3 ** s,
                     "spread_below_8": cmax - cmin < 8 * 3 ** s})
    last_safe = max(r["s"] for r in rows if r["spread_below_4"])
    first_8 = min(r["s"] for r in rows if not r["spread_below_8"])
    assert all(r["spread_below_4"] for r in rows if r["s"] <= last_safe)
    out["A_extremes"] = {"rows": rows, "largest_s_with_spread_below_4": last_safe,
                         "smallest_s_with_spread_at_least_8": first_8}
    print("A: spread < 4 up to s =", last_safe, "; spread >= 8 from s =", first_8, flush=True)

    # ---- B. search -----------------------------------------------------------
    N = count_words(S_SEARCH_MAX + 1)
    assert [N[s] for s in range(1, 16)] == [1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045, 17637, 51033]
    brows = []
    first_pairs = None
    for s in range(last_safe + 1, S_SEARCH_MAX + 1):
        P3 = np.array([3 ** j for j in range(s + 1)], dtype=np.int64)
        KM = np.array([kmax(i) for i in range(s)], dtype=np.int64)
        cmin, cmax = extremes(s)
        assert cmax < 2 ** 62
        U = np.zeros(s + 1, dtype=np.int64)
        for i in range(s - 1, -1, -1):
            U[i] = U[i + 1] + (int(P3[s - 1 - i]) << int(KM[i]))
        t1 = time.time()
        n_high, n_pairs, n_hp, hi, lo, mm = search(s, KM, P3, U, cmin, 4 * 3 ** s, 64)
        brows.append({"s": s, "class_k": e_of(s) + s, "e": e_of(s), "words_in_class": N[s],
                      "words_with_theta_at_least_min_plus_4": n_high,
                      "colliding_pairs": n_pairs, "upper_words_with_a_partner": n_hp,
                      "share_of_class_in_a_collision": 2 * n_hp / N[s],
                      "density_of_integers_in_a_collision": 2 * n_hp / 2 ** e_of(s),
                      "seconds": time.time() - t1})
        print("B:", {k: (float(f"{v:.3g}") if isinstance(v, float) else v) for k, v in brows[-1].items()}, flush=True)
        if n_pairs and first_pairs is None:
            first_pairs = (s, hi[:n_pairs].copy(), lo[:n_pairs].copy(), mm[:n_pairs].copy())
    first_s = first_pairs[0]
    out["B_search"] = {"rows": brows, "first_class_with_a_collision_s": first_s,
                       "its_dropping_time": e_of(first_s) + first_s}

    # ---- C. the first pairs as integers --------------------------------------
    s, hi, lo, mm = first_pairs
    e = e_of(s)
    pairs = []
    for h, l, m in zip(hi, lo, mm):
        r_h, c_h = residue_of(h, s)
        r_l, c_l = residue_of(l, s)
        assert c_h - c_l == int(m) * 4 * 3 ** s
        assert (r_l - r_h) % (1 << e) == 4 * int(m)
        # direct iteration, on the residues themselves and on residues + 2^e
        for shift in (0, 1 << e, 5 << e):
            a, b = r_h + shift, r_l + shift
            fa, fb = first_drop(a), first_drop(b)
            assert fa == fb and fa[0] == e and fa[1] == s, (a, b, fa, fb)
        # where the two orbits meet
        xa, xb, t = r_h, r_l, 0
        while xa != xb:
            xa, xb, t = slib.terras(xa), slib.terras(xb), t + 1
        fa = first_drop(r_h)
        # the -1 test: the same two words collide for 3x - 1, on the numbers -r mod 2^e
        ma, mb = 3 * (1 << e) - r_h, 3 * (1 << e) - r_l
        ga, gb = first_drop_minus(ma), first_drop_minus(mb)
        assert ga == gb and ga[0] == e and ga[1] == s and ma - mb == 4 * int(m), (ma, mb, ga, gb)
        pairs.append({"n": r_h, "n_plus_4m": r_l, "difference": r_l - r_h,
                      "mirror_pair_for_3x-1": [mb, ma], "mirror_dropping_destination": ga[2],
                      "dropping_time": fa[0] + fa[1], "terras_steps": fa[0], "odd_steps": fa[1],
                      "destination": fa[2], "orbits_meet_after_terras_steps": t,
                      "odd_positions_of_n": [int(k) for k in h], "odd_positions_of_n_plus_4m": [int(k) for k in l],
                      "n_mod_16": r_h % 16, "partner_mod_16": r_l % 16})
    pairs.sort(key=lambda p: p["n"])
    out["C_first_pairs"] = {"s": s, "pairs": pairs}
    for p in pairs:
        print("C:", p["n"], p["n_plus_4m"], "time", p["dropping_time"], "destination", p["destination"],
              "meet after", p["orbits_meet_after_terras_steps"], flush=True)

    # ---- D. independent scan of all n below 2^SCAN_BITS ------------------------
    t1 = time.time()
    top = 1 << SCAN_BITS
    sublen, nsub, cap = 1 << 22, 64, 120000
    ns, keys = [], []
    overflow = 0
    for start in range(0, top, sublen * nsub):
        o_n, o_e, o_d, cnt, ovf = scan_block(start, nsub, sublen, first_s, cap)
        assert cnt.max() <= cap, cnt.max()
        overflow += int(ovf.sum())
        for b in range(nsub):
            ns.append(o_n[b, :cnt[b]].copy())
            # one sort key: the Terras time in the top bits, the destination (below 2^SCAN_BITS) under it
            keys.append((o_e[b, :cnt[b]].astype(np.uint64) << np.uint64(48)) | o_d[b, :cnt[b]])
        del o_n, o_e, o_d
    ns, keys = np.concatenate(ns), np.concatenate(keys)
    order = np.argsort(keys, kind="stable")
    keys = keys[order]
    ns = ns[order]
    del order
    same = keys[1:] == keys[:-1]
    found = []
    for i in np.flatnonzero(same):
        a, b = int(ns[i]), int(ns[i + 1])
        fa, fb = first_drop(a), first_drop(b)
        assert fa == fb
        xa, xb, t = a, b, 0
        while xa != xb:
            xa, xb, t = slib.terras(xa), slib.terras(xb), t + 1
        v = a + 5
        found.append({"n": a, "partner": b, "difference": b - a, "dropping_time": fa[0] + fa[1],
                      "terras_steps": fa[0], "odd_steps": fa[1], "destination": fa[2],
                      "orbits_meet_after_terras_steps": t,
                      "n_mod_16": a % 16, "v2(n+5)": (v & -v).bit_length() - 1})
    found.sort(key=lambda p: p["n"])
    by_time = {}
    for p in found:
        by_time[p["dropping_time"]] = by_time.get(p["dropping_time"], 0) + 1
    out["D_scan"] = {"all_n_below": top, "numbers_with_at_least_first_s_odd_steps": int(len(ns)),
                     "overflows_of_64_bit": overflow, "pairs_found": len(found),
                     "differences_seen": sorted({p["difference"] for p in found}),
                     "n_mod_16_seen": sorted({p["n_mod_16"] for p in found}),
                     "smallest_v2(n+5)": min(p["v2(n+5)"] for p in found),
                     "pairs_below_2^29": sum(1 for p in found if p["partner"] < 2 ** 29),
                     "pairs_by_dropping_time": dict(sorted(by_time.items())),
                     "smallest_dropping_time_seen": min(by_time),
                     "first_40_pairs": found[:40], "seconds": time.time() - t1}
    assert overflow == 0
    print("D:", len(ns), "numbers with s >=", first_s, "below 2^%d;" % SCAN_BITS, len(found), "pairs; first:",
          [(p["n"], p["partner"], p["dropping_time"], p["v2(n+5)"]) for p in found[:6]],
          "min v2(n+5):", out["D_scan"]["smallest_v2(n+5)"], f"[{time.time() - t1:.0f}s]", flush=True)
    # the scan must find exactly the word-level pairs whose smaller member is below 2^SCAN_BITS
    small = [(p["n"], p["n_plus_4m"]) for p in pairs if p["n_plus_4m"] < top]
    assert [(p["n"], p["partner"]) for p in found if p["odd_steps"] == first_s] == small

    # ---- E. what chance would give ---------------------------------------------
    erows = []
    hist_keep = None
    for s in S_FULL:
        P3 = np.array([3 ** j for j in range(s + 1)], dtype=np.int64)
        KM = np.array([kmax(i) for i in range(s)], dtype=np.int64)
        cmin, cmax = extremes(s)
        nb = 400
        width = (cmax - cmin) // nb + 1
        total, hist, h1, h5 = theta_histogram(s, KM, P3, cmin, width, nb)
        assert total == N[s]
        # expected number of pairs if a word at Theta had a partner at Theta - 4 with the
        # probability (local number of words) / (local number of lattice points c = c0 mod 4)
        shift = 4 * 3 ** s / width                       # bins
        dens = hist / (width / 4.0)                      # words per lattice point, by bin
        expect = 0.0
        for j in range(nb):
            src = j - shift
            if src >= 0:
                j0 = int(math.floor(src))
                frac = src - j0
                d_here = dens[j0] * (1 - frac) + (dens[j0 + 1] if j0 + 1 < nb else 0.0) * frac
                expect += hist[j] * d_here
        # the same, but using that the two numbers are tied 2-adically: if n agrees with -5 to exactly
        # a bits, then n + 4 agrees with -1 to exactly a bits, and the constants of such words lie in
        # one residue class mod 2^(a+1)
        expect_tied = 0.0
        for a in range(2, 63):
            if h5[a].sum() == 0 or h1[a].sum() == 0:
                continue
            dens_a = h1[a] / (width / 2.0 ** (a + 1))
            for j in np.flatnonzero(h5[a]):
                src = j - shift
                if src >= 0:
                    j0 = int(math.floor(src))
                    frac = src - j0
                    expect_tied += h5[a][j] * (dens_a[j0] * (1 - frac) + (dens_a[j0 + 1] if j0 + 1 < nb else 0.0) * frac)
        obs = next(r["colliding_pairs"] for r in brows if r["s"] == s)
        centres = (np.arange(nb) + 0.5) * width / 3 ** s + cmin / 3 ** s
        erows.append({"s": s, "words": int(total), "expected_pairs_by_chance": float(expect),
                      "expected_pairs_by_chance_given_the_2-adic_tie": float(expect_tied), "observed_pairs": obs,
                      "median_theta": float(centres[np.searchsorted(np.cumsum(hist), total / 2)]),
                      "share_with_theta_below_max_minus_4": float(hist[centres <= (cmax - 4 * 3 ** s) / 3 ** s].sum() / total)})
        if s == first_s:
            hist_keep = (centres, hist / total / (width / 3 ** s), cmin / 3 ** s, cmax / 3 ** s)
        print("E:", erows[-1], flush=True)
    out["E_chance"] = erows

    # ---- figure ------------------------------------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 4.7))
    ax = axs[0]
    ss = [r["s"] for r in rows if r["s"] <= 32]
    ax.plot(ss, [r["spread"] for r in rows if r["s"] <= 32], "o-", color=hstyle.BLUE, ms=4,
            label="largest gap between two words of a class")
    ax.axhline(4, color=hstyle.INK2, lw=1, ls="--")
    ax.text(3.2, 4.08, "a collision needs a gap of exactly 4", color=hstyle.INK2, fontsize=8.5, va="bottom")
    ax.axvline(first_s, color=hstyle.ORANGE, lw=1.4)
    ax.text(first_s + 0.3, 0.6, f"first collision:\n{first_s} odd steps,\ndropping time {e_of(first_s) + first_s}",
            color=hstyle.ORANGE, fontsize=9, va="bottom")
    ax.set_xlabel("odd steps s")
    ax.set_ylabel("spread of Θ over the class")
    ax.set_title("Room for a collision opens at 21 odd steps")
    ax.legend(loc="upper left")

    ax = axs[1]
    centres, dens_plot, tmin, tmax = hist_keep
    ax.fill_between(centres, dens_plot, color=hstyle.BLUE, alpha=0.25, lw=0)
    ax.plot(centres, dens_plot, color=hstyle.BLUE, lw=1.4)
    for p in pairs:
        s_ = out["C_first_pairs"]["s"]
        th_hi = sum(3 ** (s_ - 1 - i) << k for i, k in enumerate(p["odd_positions_of_n"])) / 3 ** s_
        th_lo = th_hi - p["difference"]
        ax.plot([th_lo, th_hi], [0.02 * dens_plot.max()] * 2, "o", color=hstyle.ORANGE, ms=5)
    ax.annotate("", xy=(tmax - 0.2, 0.09 * dens_plot.max()), xytext=(tmax - 4.2, 0.09 * dens_plot.max()),
                arrowprops=dict(arrowstyle="<->", color=hstyle.ORANGE, lw=1.4))
    ax.text(tmax - 0.9, 0.11 * dens_plot.max(), "exactly 4 apart", color=hstyle.ORANGE, fontsize=9.5,
            ha="center", va="bottom")
    ax.set_xlabel("Θ = c / 3^s")
    ax.set_ylabel("share of the class per unit of Θ")
    ax.set_title(f"Class {e_of(first_s) + first_s}: the five pairs sit at the two ends")

    ax = axs[2]
    bs = [r["s"] for r in brows if r["colliding_pairs"]]
    ax.semilogy(bs, [r["colliding_pairs"] for r in brows if r["colliding_pairs"]], "o-", color=hstyle.ORANGE, ms=5,
                label="colliding pairs found")
    ax.semilogy([r["s"] for r in erows], [r["expected_pairs_by_chance_given_the_2-adic_tie"] for r in erows], "s",
                color=hstyle.BLUE, ms=8, mfc="none", mew=1.6, label="expected by chance")
    ax.text(21, 1.2, "21: none", color=hstyle.INK2, fontsize=9, ha="center")
    ax.set_xlim(20.3, S_SEARCH_MAX + 0.7)
    ax.set_xlabel("odd steps s")
    ax.set_ylabel("pairs of words landing on one residue mod 3^s")
    ax.set_title("From 22 odd steps on, every class has collisions")
    ax.legend(loc="upper left")
    fig.tight_layout()
    hstyle.save(fig, slib.RESULTS / "s08_collisions_at_3.png")

    out["seconds"] = time.time() - t0
    slib.save_json("s08_collisions_at_3", out)


if __name__ == "__main__":
    main()
