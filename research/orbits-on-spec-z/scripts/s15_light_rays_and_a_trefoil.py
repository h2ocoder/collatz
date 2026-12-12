"""S15. Light rays, a trefoil and a decoy test.

The author sent a tweet: "trapped light on a 4D donut", a (2,3) "spinor
winding" on a torus, a "2/9 rad phase", and "three perpendicular modes" that
are said to force the Koide ratio Q = 2/3 of the electron, muon and tau masses.
The questions: is there a spinor or a (2,3) winding in the orbits, and can a
test be set up for "physics from the orbits"?

A  The tweet's numbers.  Koide's Q from the measured masses, what Q means as
   an angle (45 degrees from the diagonal, Foot 1994), what "three
   perpendicular modes" do and do not force, the 2/9 phase (Brannen), and the
   fact that Q cannot depend on a choice of units such as c = pi.

B  The (2,3) winding in the orbits.  Write a loop in the two original letters
   T (triple and add one) and H (halve).  The loop of -5 is T H T H H: two
   triplings and three halvings, the cutting sequence of the straight (2,3)
   curve on a torus, because 3^2 - 2^3 = 1.  The windings of the five
   whole-number loops, which of them are straight, and the knot each one makes
   when its word is drawn as a Lorenz braid.

   Two short theorems on first drops.  In each class the road whose odd
   steps come as late as the drop allows has the largest loop, and its odd
   steps are at the places floor(i log2(3)).  A class has a straight road
   exactly when s/e is a best approximation of log3(2) from below (a lower
   convergent or intermediate fraction), and it is then that road.

C  The spinor.  Euclid's two numbers (p, q) are a spinor and the triple
   (p^2 - q^2, 2pq, p^2 + q^2) is the light ray it squares to (Kocik 2007).
   For a drop n -> d the spinor is (n, d) and the class has the spinor
   (2^e, 3^s).  The drop equation 2^e d - 3^s n = c_w is the area between the
   two spinors, and its square is the Lorentz product of the two light rays.
   A word acts on light rays as a boost whose two fixed rays are infinity and
   its loop; its speed is the Pythagorean ratio (4^e - 9^s)/(4^e + 9^s).
   No word, and no product of words and inverses, is a rotation.

D  Two tests.  (1) Koide's Q on triples that the orbits supply.  (2) A decoy
   test: a family of expressions in 2, 3, pi and log2(3), fixed before
   looking, matched against measured constants and against random targets of
   the same size.  A real constant counts only if it is matched better than
   the decoys.

E  The -1 test.  Everything in B and C for 3x - 1.

Masses and constants: CODATA 2022 as shipped in scipy.constants 1.18.1, typed
in here so that the script needs no scipy.  The tau mass of the Particle Data
Group's 2024 tables is typed from memory and is used only as a second opinion.

Run:  python scripts/s15_light_rays_and_a_trefoil.py      (about two seconds)
"""
from __future__ import annotations

import cmath
import itertools
from decimal import Decimal, getcontext
import math
import time
from fractions import Fraction

import numpy as np

import slib
from slib import hstyle
from s13_two_factorisations import affine, first_drop
from s14_drops_from_loops import is_primitive, loop_of, necklaces

plt = hstyle.plt
hstyle.apply()
BLUE, ORANGE, AQUA = hstyle.BLUE, hstyle.ORANGE, hstyle.AQUA
INK, INK2, GRID, AXIS = hstyle.INK, hstyle.INK2, hstyle.GRID, hstyle.AXIS
LOG2_3 = math.log2(3)

# ---- measured values (CODATA 2022) -------------------------------------------
M_E = 0.51099895069                  # MeV, +- 1.6e-10
M_MU = 105.6583755                   # MeV, +- 2.3e-6
M_TAU, M_TAU_ERR = 1776.86, 0.12     # MeV
M_TAU_PDG24, M_TAU_PDG24_ERR = 1776.93, 0.09   # MeV, from memory, second opinion only
MU_E, MU_E_ERR = 206.7682827, 4.6e-6
TAU_E, TAU_E_ERR = 3477.23, 0.23
P_E, P_E_ERR = 1836.152673426, 3.2e-8
ALPHA_INV, ALPHA_INV_ERR = 137.035999177, 2.1e-8


# ----------------------------------------------------------------- A: the tweet
def koide_q(m) -> float:
    m = np.asarray(m, dtype=float)
    return float(m.sum() / np.sqrt(m).sum() ** 2)


def brannen(m):
    """(A, B, delta) with sqrt(m_k) = A (1 + B cos(delta + 2 pi k / 3)) for one
    ordering of the three masses, delta in [0, pi/3].  Any three positive
    numbers can be written this way: three numbers in, three numbers out."""
    for perm in itertools.permutations(range(3)):
        r = [math.sqrt(m[i]) for i in perm]
        a = sum(r) / 3
        f = sum(r[k] * cmath.exp(-2j * math.pi * k / 3) for k in range(3)) / 3
        delta = cmath.phase(f)
        if -1e-15 <= delta <= math.pi / 3 + 1e-15:
            return a, 2 * abs(f) / a, delta, perm
    raise AssertionError


def part_a():
    rng = np.random.default_rng(15)
    m = (M_E, M_MU, M_TAU)
    q = koide_q(m)
    # error: the tau mass dominates by five orders of magnitude
    draws = rng.normal(M_TAU, M_TAU_ERR, 200_000)
    qs = (M_E + M_MU + draws) / (math.sqrt(M_E) + math.sqrt(M_MU) + np.sqrt(draws)) ** 2
    q_err = float(qs.std())
    theta = math.degrees(math.acos(1 / math.sqrt(3 * q)))
    q24 = koide_q((M_E, M_MU, M_TAU_PDG24))
    draws24 = rng.normal(M_TAU_PDG24, M_TAU_PDG24_ERR, 200_000)
    q24_err = float(((M_E + M_MU + draws24) /
                     (math.sqrt(M_E) + math.sqrt(M_MU) + np.sqrt(draws24)) ** 2).std())

    # Q is the angle to the diagonal and nothing else: Q = 1 / (3 cos^2 theta)
    for trial in range(2000):
        v = np.abs(rng.normal(size=3)) + 1e-9
        cos = v.sum() / math.sqrt(3) / np.linalg.norm(v)
        assert abs(koide_q(v ** 2) - 1 / (3 * cos * cos)) < 1e-12
    assert abs(koide_q((1, 1, 1)) - 1 / 3) < 1e-15 and abs(koide_q((1, 0, 0)) - 1) < 1e-15
    # no dependence on units: scale every mass by any factor
    for lam in (math.pi, 1 / math.pi, 299792458.0, 1e-30):
        assert abs(koide_q([lam * x for x in m]) - q) < 1e-13

    # what "three perpendicular modes" force: nothing.  Random directions in the
    # positive octant (the three amplitudes along three perpendicular axes).
    v = np.abs(rng.normal(size=(2_000_000, 3)))
    qq = (v ** 2).sum(axis=1) / v.sum(axis=1) ** 2
    near = float((np.abs(qq - 2 / 3) < abs(q - 2 / 3)).mean())
    pct = [float(x) for x in np.percentile(qq, [5, 25, 50, 75, 95])]

    # the 2/9 phase
    a, b, delta, perm = brannen(m)
    assert abs(q - (1 / 3 + b * b / 6)) < 1e-13            # Q = 1/3 + B^2/6
    rr = np.stack([np.full_like(draws, math.sqrt(M_E)), np.full_like(draws, math.sqrt(M_MU)), np.sqrt(draws)])
    rr = rr[list(perm)]
    f = sum(rr[k] * cmath.exp(-2j * math.pi * k / 3) for k in range(3)) / 3
    delta_err = float(np.angle(f).std())
    # prediction of the two mass ratios from B = sqrt 2 and delta = 2/9, no free number
    rk = sorted(1 + math.sqrt(2) * math.cos(2 / 9 + 2 * math.pi * k / 3) for k in range(3))
    pred_mu_e, pred_tau_e = (rk[1] / rk[0]) ** 2, (rk[2] / rk[0]) ** 2
    # with Q = 2/3 exact, the measured muon/electron ratio fixes the phase
    def mu_e_of(dl):
        rr_ = sorted(1 + math.sqrt(2) * math.cos(dl + 2 * math.pi * k / 3) for k in range(3))
        return (rr_[1] / rr_[0]) ** 2, (rr_[2] / rr_[0]) ** 2
    lo_, hi_ = 0.21, 0.23
    for _ in range(200):
        mid = (lo_ + hi_) / 2
        if (mu_e_of(mid)[0] - MU_E) * (mu_e_of(lo_)[0] - MU_E) > 0:
            lo_ = mid
        else:
            hi_ = mid
    delta_star = (lo_ + hi_) / 2
    dmu = (mu_e_of(delta_star + 1e-9)[0] - mu_e_of(delta_star - 1e-9)[0]) / 2e-9
    delta_star_err = MU_E_ERR / abs(dmu)
    # Koide's own prediction of the tau from the other two
    s2 = math.sqrt(M_E) + math.sqrt(M_MU)
    x = 2 * s2 + math.sqrt(6 * s2 * s2 - 3 * (M_E + M_MU))
    tau_pred = x * x
    assert abs(koide_q((M_E, M_MU, tau_pred)) - 2 / 3) < 1e-14
    # a geometric progression 1, r, r^2 has Q = 2/3 at one ratio
    tt = (5 + math.sqrt(21)) / 2
    assert abs(koide_q((1, tt ** 2, tt ** 4)) - 2 / 3) < 1e-14

    res = {
        "Q": q, "Q_err": q_err, "Q_minus_two_thirds": q - 2 / 3, "sigmas": (q - 2 / 3) / q_err,
        "angle_deg": theta, "Q_pdg24": q24, "Q_pdg24_err": q24_err, "sigmas_pdg24": (q24 - 2 / 3) / q24_err,
        "random_octant_share_as_close": near, "random_octant_Q_percentiles_5_25_50_75_95": pct,
        "brannen_B": b, "sqrt2": math.sqrt(2), "brannen_delta": delta, "delta_err": delta_err,
        "delta_minus_2_9": delta - 2 / 9, "delta_sigmas": (delta - 2 / 9) / delta_err,
        "pred_mu_e": pred_mu_e, "pred_mu_e_rel_err": pred_mu_e / MU_E - 1,
        "pred_tau_e": pred_tau_e, "pred_tau_e_rel_err": pred_tau_e / TAU_E - 1,
        "tau_e_rel_uncertainty": TAU_E_ERR / TAU_E,
        "koide_tau_prediction_MeV": tau_pred, "tau_measured": M_TAU, "tau_err": M_TAU_ERR,
        "delta_if_Q_exact": delta_star, "delta_if_Q_exact_err": delta_star_err,
        "delta_if_Q_exact_minus_2_9": delta_star - 2 / 9,
        "delta_if_Q_exact_sigmas": (delta_star - 2 / 9) / delta_star_err,
        "pred_mu_e_sigmas": (pred_mu_e - MU_E) / MU_E_ERR,
        "tau_e_if_Q_exact": mu_e_of(delta_star)[1],
        "geometric_ratio_with_Q_two_thirds": tt ** 2,
    }
    print(f"A  Koide Q = {q:.7f} +- {q_err:.7f}   (Q - 2/3 = {q - 2/3:+.2e}, {res['sigmas']:+.2f} sigma)"
          f"   angle to the diagonal {theta:.4f} deg")
    print(f"   with the 2024 tau mass (from memory): Q = {q24:.7f} +- {q24_err:.7f} ({res['sigmas_pdg24']:+.2f} sigma)")
    print(f"   three perpendicular amplitudes at random: Q 5%..95% = {pct[0]:.3f}..{pct[4]:.3f}, median {pct[2]:.3f};"
          f" share as close to 2/3 as the leptons: {near:.2e}")
    print(f"   Brannen: B = {b:.6f} (sqrt 2 = {math.sqrt(2):.6f}), delta = {delta:.6f} +- {delta_err:.6f}"
          f"  (2/9 = {2/9:.6f}, {res['delta_sigmas']:+.2f} sigma)")
    print(f"   B = sqrt 2 and delta = 2/9 predict m_mu/m_e = {pred_mu_e:.4f} (measured {MU_E:.4f}, off by"
          f" {res['pred_mu_e_rel_err']:+.1e}) and m_tau/m_e = {pred_tau_e:.2f} (measured {TAU_E} +- {TAU_E_ERR})")
    print(f"   that muon ratio is off by {res['pred_mu_e_sigmas']:.0f} of its measurement errors."
          f"  With Q = 2/3 exact the measured ratio needs delta = {delta_star:.10f} +- {delta_star_err:.1e},"
          f" which is 2/9 {delta_star - 2/9:+.2e}")
    print(f"   Koide's tau from e and mu: {tau_pred:.3f} MeV (measured {M_TAU} +- {M_TAU_ERR})")
    return res


# ------------------------------------------------------- B: the (2,3) winding
def th_word(terras_word) -> str:
    """The same stretch of orbit in the two original letters: 1 -> TH, 0 -> H."""
    return "".join("TH" if b else "H" for b in terras_word)


def cycle_word(start: int, q: int = 1):
    """Terras word of the cycle through `start` for 3x + q."""
    x, w = start, []
    while True:
        if x & 1:
            x = (3 * x + q) // 2
            w.append(1)
        else:
            x //= 2
            w.append(0)
        if x == start:
            return tuple(w)
        assert len(w) < 1000


def necklace_of(word: str) -> str:
    return min(word[i:] + word[:i] for i in range(len(word)))


def is_balanced(word: str, letter: str = "T") -> bool:
    """Cyclically balanced: every two stretches of equal length hold counts of
    `letter` that differ by at most one.  These are the straight windings."""
    n = len(word)
    ww = word + word
    for length in range(1, n):
        counts = {ww[i:i + length].count(letter) for i in range(n)}
        if max(counts) - min(counts) > 1:
            return False
    return True


def christoffel(p: int, q: int) -> str:
    """The straight word with p T's and q H's (p, q coprime)."""
    n = p + q
    return "".join("T" if (k + 1) * p // n > k * p // n else "H" for k in range(n))


def cutting_sequence(p: int, q: int, x0: float = 0.137, y0: float = 0.071) -> str:
    """A straight line on the square grid going q across for every p up:
    H when it crosses a vertical line, T when it crosses a horizontal one."""
    ev = [((i - x0) / q, "H") for i in range(1, q + 1)] + [((j - y0) / p, "T") for j in range(1, p + 1)]
    return "".join(c for _, c in sorted(ev))


def lorenz(word: str):
    """Draw a cyclic two-letter word as a Lorenz braid.  The n rotations of the
    word are put in dictionary order; each goes to the place of its shift.
    Strands that start with the same letter never cross.  Returns the
    permutation, the number of crossings, the number of components and, for a
    knot, the genus (c - n + 1)/2 of the closed positive braid."""
    n = len(word)
    lo, hi = sorted(set(word)) if len(set(word)) == 2 else (word[0], None)
    shifts = [word[i:] + word[:i] for i in range(n)]
    order = sorted(range(n), key=lambda i: shifts[i])
    assert len({shifts[i] for i in range(n)}) == n, "word must be primitive"
    rank = {i: r for r, i in enumerate(order)}
    perm = [rank[(order[r] + 1) % n] for r in range(n)]
    for letter in (lo, hi):
        same = [r for r in range(n) if shifts[order[r]][0] == letter]
        assert all(perm[a] < perm[b] for a, b in zip(same, same[1:]))     # a Lorenz braid
    crossings = sum(1 for i in range(n) for j in range(i + 1, n) if perm[i] > perm[j])
    assert (crossings - n + 1) % 2 == 0
    return perm, crossings, (crossings - n + 1) // 2


def binary_necklaces(e: int, s: int):
    seen, out = set(), []
    for ones in itertools.combinations(range(e), s):
        w = tuple(1 if i in ones else 0 for i in range(e))
        key = min(w[i:] + w[:i] for i in range(e))
        if key not in seen:
            seen.add(key)
            if is_primitive(key):
                out.append(key)
    return out


def part_b():
    loops = [("0", (0,)), ("-1", (1,)), ("1, 2", cycle_word(1)), ("-5, -7, -10", cycle_word(-5)),
             ("-17 ...", cycle_word(-17))]
    rows = []
    for name, w in loops:
        e, s, c = affine(w)
        word = th_word(w)
        t, h = word.count("T"), word.count("H")
        assert (t, h) == (s, e)
        comma = 2 ** e - 3 ** s
        x = loop_of(w)
        straight = is_balanced(word) if t else True
        row = {"loop": name, "terras_word": "".join(map(str, w)), "word": word, "triplings": t, "halvings": h,
               "comma": comma, "x": str(x), "straight": straight}
        if t and len(word) > 2:
            perm, cr, g = lorenz(word)
            row.update({"crossings": cr, "genus": g})
            if len(w) > 2:
                _, cr2, g2 = lorenz("".join("x" if b else "y" for b in w))
                row.update({"terras_crossings": cr2, "terras_genus": g2})
            if straight:
                assert necklace_of(word) == necklace_of(christoffel(t, h))
                assert necklace_of(word) == necklace_of(cutting_sequence(t, h))
        rows.append(row)
        print(f"B  loop {name:12s} {word:20s} winds ({t}, {h})  comma {comma:5d}  straight {straight}"
              + (f"  crossings {row['crossings']}  genus {row['genus']}" if "genus" in row else ""))
    w5 = th_word(cycle_word(-5))
    assert w5 == "THTHH" and lorenz(w5)[0] in ([3, 4, 0, 1, 2], [2, 3, 4, 0, 1]) and lorenz(w5)[1:] == (6, 1)

    # straight words are torus knots: the braid is a rotation, p strands over q
    checked = 0
    for p in range(1, 21):
        for q in range(p + 1, 22):
            if math.gcd(p, q) == 1 and p + q > 2:
                w = christoffel(p, q)
                assert is_balanced(w) and necklace_of(w) == necklace_of(cutting_sequence(p, q))
                perm, cr, g = lorenz(w)
                n = p + q
                assert perm in ([(i + q) % n for i in range(n)], [(i + p) % n for i in range(n)])
                assert cr == p * q and g == (p - 1) * (q - 1) // 2
                checked += 1

    # how forced is the straight shape?  Necklaces of each cell, in T/H letters.
    cell_rows = []
    for (e, s) in [(2, 1), (3, 2), (5, 3), (8, 5), (11, 7)]:
        necks = binary_necklaces(e, s)
        assert len(necks) == necklaces(e, s)
        words = [th_word(w) for w in necks]
        nstraight = sum(is_balanced(w) for w in words)
        genera = sorted(lorenz(w)[2] for w in words)
        cell_rows.append({"e": e, "s": s, "necklaces": len(necks), "straight": nstraight,
                          "genus_min": genera[0], "genus_max": genera[-1],
                          "torus_knot_genus": (s - 1) * (e - 1) // 2, "genera": genera})
        assert nstraight == 1
        print(f"   cell ({s} triplings, {e} halvings): {len(necks)} necklaces, {nstraight} straight,"
              f" genus {genera[0]}..{genera[-1]} (torus knot ({s},{e}): {(s - 1) * (e - 1) // 2})")
    w17 = th_word(cycle_word(-17))
    g17 = lorenz(w17)[2]
    genera17 = cell_rows[-1]["genera"]
    rank17 = sum(g < g17 for g in genera17)

    # first drops: which dropping words are straight
    straight_by_class = {}
    tot = st = 0
    straight_roads = []
    for w in slib.dropping_words(12):
        if w[0] == 1:
            word = th_word(w)
            k = len(word)
            ok = is_balanced(word)
            if ok:
                wd = slib.word_data(w)
                straight_roads.append({"class": k, "e": wd["e"], "s": wd["s"], "road": wd["r"],
                                       "modulus": 2 ** wd["e"], "word": word, "loop": str(loop_of(w))})
            a, b = straight_by_class.get(k, (0, 0))
            straight_by_class[k] = (a + ok, b + 1)
            tot += 1
            st += ok
    assert all(a <= 1 for a, b in straight_by_class.values())        # at most one straight road per class
    straight_classes = sorted(k for k, (a, b) in straight_by_class.items() if a)
    res = {"loops": rows, "christoffel_cases_checked": checked, "cells": cell_rows,
           "minus17_genus": g17, "minus17_rank_among_30": rank17,
           "dropping_words": tot, "dropping_words_straight": st,
           "classes": len(straight_by_class), "classes_with_a_straight_road": straight_classes,
           "straight_roads": straight_roads}
    print(f"   straight words checked against the torus-knot braid: {checked} pairs (p, q)")
    print(f"   the loop of -17: genus {g17}; {rank17} of the 30 necklaces of its cell have a smaller genus")
    print(f"   dropping words with at most 12 odd steps: {tot} in {len(straight_by_class)} classes;"
          f" straight: {st}, in classes {straight_classes}")
    for r in straight_roads:
        print(f"     class {r['class']}: road {r['road']} mod {r['modulus']}, word {r['word']}, loop {r['loop']}")
    return res


def lower_approximations(max_den: int):
    """Lower convergents and lower intermediate fractions of log3(2), as (s, e)."""
    getcontext().prec = 700
    x = Decimal(2).ln() / Decimal(3).ln()
    cf = []
    for _ in range(40):
        t = int(x)
        cf.append(t)
        x = 1 / (x - t)
    out = []
    p0, q0, p1, q1 = 1, 0, cf[0], 1          # convergents k-1 and k, starting at k = 0
    out.append((p1, q1))                       # 0/1 is below
    for k in range(1, len(cf)):
        a = cf[k]
        if k % 2 == 0:                         # even k: fractions on the lower side
            for t in range(1, a + 1):
                out.append((p0 + t * p1, q0 + t * q1))
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
        if q1 > 40 * max_den:
            break
    return [(sn, e) for sn, e in out if e <= max_den], cf[:12]


def part_b2(s_max: int = 1000):
    # the places of the odd steps of the tight road: P_i = floor((i - 1) log2(3)), exactly
    places = []
    for i in range(s_max + 1):
        places.append((3 ** i).bit_length() - 1)          # floor(i log2 3)
    # tight road of class s: odd steps at places[0..s-1], then one more even step
    def tight_word(sn):
        e = (3 ** sn).bit_length()
        w = [0] * e
        for i in range(sn):
            w[places[i]] = 1
        return tuple(w)

    # (1) it is a dropping word and it has the largest loop of its class
    by_class = {}
    for w in slib.dropping_words(12):
        if w[0] == 1:
            by_class.setdefault(sum(w), []).append(w)
    rows = []
    for sn, words in sorted(by_class.items()):
        tw = tight_word(sn)
        assert tw in words
        loops = {w: loop_of(w) for w in words}
        assert max(loops.values()) == loops[tw] and sum(v == loops[tw] for v in loops.values()) == 1
        e = len(tw)
        frac = sn * LOG2_3 - (e - 1)
        closed = sum(2.0 ** -((i * LOG2_3) % 1.0) for i in range(sn)) / (3 * (2 ** (1 - frac) - 1))
        assert abs(closed / float(loops[tw]) - 1) < 1e-9
        assert sn / 6 < loops[tw]
        rows.append({"s": sn, "e": e, "class": e + sn, "roads": len(words), "largest_loop": str(loops[tw]),
                     "largest_loop_float": float(loops[tw]), "road": slib.word_data(tw)["r"],
                     "smallest_loop_float": float(min(loops.values()))})

    # (2) straight roads: the tight road is straight iff ones(j) = ceil(j s / e) for all j < e
    straight = []
    c = 0
    big = []
    for sn in range(1, s_max + 1):
        e = (3 ** sn).bit_length()
        c = 3 * c + (1 << places[sn - 1])                 # c of the tight road of class sn
        comma = (1 << e) - 3 ** sn
        loop = Fraction(c, comma)
        big.append((float(loop), sn, e))
        ok = True
        ones = 0
        nxt = 0
        for j in range(1, e):
            if nxt < sn and places[nxt] < j:
                ones += 1
                nxt += 1
            if ones != -((-j * sn) // e):
                ok = False
                break
        if ok:
            straight.append((sn, e))
        if sn <= 40:                                       # cross-check with the direct test on the word
            assert ok == is_balanced(th_word(tight_word(sn)))
    predicted, cf = lower_approximations((3 ** s_max).bit_length())
    predicted = [(sn, e) for sn, e in predicted if 1 <= sn <= s_max]
    assert straight == predicted, (straight, predicted)
    big.sort(reverse=True)
    res = {"classes_checked_for_largest_loop": len(rows), "largest_loops": rows, "s_max": s_max,
           "straight_roads_s_e": straight, "continued_fraction_of_log3_2": cf,
           "largest_loops_up_to_s_max": [{"s": sn, "e": e, "loop": x} for x, sn, e in big[:8]]}
    print(f"B2 the tight road has the largest loop of its class in all {len(rows)} classes with at most 12 odd steps")
    print(f"   largest loops by class: {[round(r['largest_loop_float'], 2) for r in rows]}")
    print(f"   straight roads for s <= {s_max}: {straight}")
    print(f"   = lower convergents and intermediate fractions of log3(2) = {cf}")
    print(f"   largest loops for s <= {s_max}: {[(sn, e, round(x, 1)) for x, sn, e in big[:6]]}")
    return res



# ------------------------------------------------------------- C: the spinor
def ray(p, q):
    """Euclid: the light ray of the spinor (p, q)."""
    return (p * p - q * q, 2 * p * q, p * p + q * q)


def mink(u, v):
    return u[0] * v[0] + u[1] * v[1] - u[2] * v[2]


def area(u, v):
    """The area form on spinors."""
    return u[0] * v[1] - u[1] * v[0]


def lorentz_of(a, b, e):
    """The 3x3 matrix by which [[a, b], [0, e]] moves light rays (a, b, c)."""
    h = Fraction(1, 2)
    return [[h * (a * a - b * b + e * e), a * b, h * (a * a + b * b - e * e)],
            [-b * e, a * e, b * e],
            [h * (a * a - b * b - e * e), a * b, h * (a * a + b * b + e * e)]]


def apply3(m, v):
    return tuple(sum(m[i][j] * v[j] for j in range(3)) for i in range(3))


def part_c():
    rng = np.random.default_rng(151)
    # C1  the identity behind everything: <ray(u), ray(v)> = -2 area(u, v)^2
    for _ in range(20000):
        u = tuple(int(x) for x in rng.integers(-10 ** 6, 10 ** 6, 2))
        v = tuple(int(x) for x in rng.integers(-10 ** 6, 10 ** 6, 2))
        ru, rv = ray(*u), ray(*v)
        assert mink(ru, ru) == 0 and mink(ru, rv) == -2 * area(u, v) ** 2
        assert ray(-u[0], -u[1]) == ru                               # two spinors, one ray
    # a spinor turned by phi gives a ray turned by 2 phi
    for _ in range(2000):
        p, q, phi = rng.normal(), rng.normal(), rng.uniform(0, 2 * math.pi)
        z = complex(p, q) * cmath.exp(1j * phi)
        a, b, c = ray(z.real, z.imag)
        w = complex(*ray(p, q)[:2]) * cmath.exp(2j * phi)
        assert abs(a - w.real) < 1e-9 and abs(b - w.imag) < 1e-9

    # C2  the drop equation is an area; C3 the road is a parabola on the cone
    n_checked = 0
    for n in range(3, 20000, 2):
        w, d = first_drop(n)
        e, s, c = affine(w)
        cls, num = (2 ** e, 3 ** s), (n, d)
        assert area(num, cls) == -c and 2 ** e * d - 3 ** s * n == c
        tri, k = ray(n, d), ray(*cls)
        assert tri == (n * n - d * d, 2 * n * d, n * n + d * d)         # the 2024 paper's triple
        assert mink(tri, k) == -2 * c * c
        # the same thing as a parabola with its focus at the origin:
        # distance to the focus (the hypotenuse) = distance to a fixed line
        assert k[2] * tri[2] - k[0] * tri[0] - k[1] * tri[1] == 2 * c * c
        # 2023 paper: the stopping point d + (n - d) i, a second spinor for the same drop
        assert ray(d, n - d)[2] == d * d + (n - d) ** 2
        n_checked += 1
    assert ray(4, 1) == (15, 8, 17)                                    # n = 5 in the 2023 paper

    # C4  a word is a boost
    words = [w for w in slib.dropping_words(12) if w[0] == 1]
    speeds = {}
    for w in words:
        e, s, c = affine(w)
        a, ee = 3 ** s, 2 ** e
        lam = lorentz_of(a, c, ee)
        det = a * ee
        # it keeps the cone: Lambda^T eta Lambda = det^2 eta
        eta = [[1, 0, 0], [0, 1, 0], [0, 0, -1]]
        for i in range(3):
            for j in range(3):
                assert sum(lam[k][i] * eta[k][k] * lam[k][j] for k in range(3)) == det * det * eta[i][j]
        # it moves the ray of n to the ray of T_w(n), for integers and fractions alike
        r = slib.word_data(w)["r"]
        for n in (r, r + ee, r + 5 * ee):
            d = (a * n + c) // ee
            assert apply3(lam, ray(n, 1)) == tuple(ee * ee * x for x in ray(d, 1))
        # two fixed rays: infinity (stretched by 9^s) and the loop (stretched by 4^e)
        comma = ee - a
        assert apply3(lam, ray(1, 0)) == tuple(a * a * x for x in ray(1, 0))
        assert apply3(lam, ray(c, comma)) == tuple(ee * ee * x for x in ray(c, comma))
        assert Fraction(c, comma) == loop_of(w)
        # its speed: beta = tanh(log(2^e/3^s)) = a / c of the class triple, gamma = c / b
        ka, kb, kc = ray(ee, a)
        beta, gamma = Fraction(ka, kc), Fraction(kc, kb)
        assert gamma * gamma * (1 - beta * beta) == 1                  # Pythagoras
        assert abs(math.tanh(math.log(ee / a)) - float(beta)) < 1e-12
        speeds[(e, s)] = beta
        # never a rotation: the two stretch factors are real and different
        assert (a + ee) ** 2 - 4 * det == comma ** 2 > 0
    # speeds add like velocities when words are chained
    pairs = 0
    for _ in range(3000):
        u = words[int(rng.integers(len(words)))]
        v = words[int(rng.integers(len(words)))]
        eu, su, _ = affine(u)
        ev, sv, _ = affine(v)
        bu, bv = speeds[(eu, su)], speeds[(ev, sv)]
        e2, s2, _ = affine(u + v)
        ka, _, kc = ray(2 ** e2, 3 ** s2)
        assert Fraction(ka, kc) == (bu + bv) / (1 + bu * bv)
        pairs += 1

    # C5  the commutator of the two steps is a null rotation (one fixed ray)
    def mul(x, y):
        return [[sum(x[i][k] * y[k][j] for k in range(2)) for j in range(2)] for i in range(2)]

    def inv(x):
        det = x[0][0] * x[1][1] - x[0][1] * x[1][0]
        return [[x[1][1] / det, -x[0][1] / det], [-x[1][0] / det, x[0][0] / det]]
    m0 = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(2)]]
    m1 = [[Fraction(3), Fraction(1)], [Fraction(0), Fraction(2)]]
    com = mul(mul(m1, m0), mul(inv(m1), inv(m0)))
    assert com == [[1, Fraction(1, 4)], [0, 1]]

    # C6  the one law on three numbers that every drop obeys (the product formula)
    #     is at 90 degrees to the diagonal; Koide's is at 45
    angles = set()
    for (e, s) in list(speeds)[:200]:
        v = np.array([s * math.log(3) - e * math.log(2), e * math.log(2), -s * math.log(3)])
        angles.add(round(math.degrees(math.acos(abs(v.sum()) / math.sqrt(3) / np.linalg.norm(v))), 6))
    assert angles == {90.0}

    # C7  three-cycles: a cycle of three steps is three numbers on a circle of three
    cyc = {}
    for w in [(1, 1, 0), (1, 0, 0)]:
        x = loop_of(w)
        pts = [x]
        for b in w[:-1]:
            pts.append((3 * pts[-1] + 1) / 2 if b else pts[-1] / 2)
        vals = [abs(float(p)) for p in pts]
        _, bb, dd, _ = brannen(vals)
        cyc["".join(map(str, w))] = {"points": [str(p) for p in pts], "Q": koide_q(vals), "B": bb, "delta": dd,
                                     "angle_deg": math.degrees(math.acos(1 / math.sqrt(3 * koide_q(vals))))}

    table = []
    for (e, s) in [(1, 0), (2, 1), (4, 2), (5, 3), (7, 4), (8, 5), (10, 6), (12, 7), (13, 8)]:
        b = Fraction(4 ** e - 9 ** s, 4 ** e + 9 ** s)
        table.append({"class": e + s, "e": e, "s": s, "triple": list(ray(2 ** e, 3 ** s)), "speed": str(b),
                      "speed_float": float(b)})
    loop_speeds = {name: str(Fraction(4 ** e - 9 ** s, 4 ** e + 9 ** s)) for name, (e, s) in
                   {"0": (1, 0), "-1": (1, 1), "1": (2, 1), "-5": (3, 2), "-17": (11, 7)}.items()}
    res = {"numbers_checked": n_checked, "words_checked": len(words), "velocity_addition_pairs": pairs,
           "commutator": "[[1, 1/4], [0, 1]]", "class_speeds": table, "loop_speeds": loop_speeds,
           "three_cycles": cyc, "product_formula_angle_deg": 90.0}
    print(f"C  area and cone identities for {n_checked} odd numbers; boost checks for {len(words)} words;"
          f" velocity addition on {pairs} pairs")
    for t in table[:5]:
        print(f"   class {t['class']:2d}: triple {tuple(t['triple'])}  speed {t['speed']} = {t['speed_float']:.4f}")
    print(f"   loops: {loop_speeds}")
    for k, v in cyc.items():
        print(f"   three-cycle {k}: points {v['points']}  Q = {v['Q']:.4f}  angle {v['angle_deg']:.2f} deg"
              f"  B = {v['B']:.4f}  delta = {v['delta']:.4f}")
    return res, speeds


# --------------------------------------------------------------- D: the tests
def collatz_triples(limit: int):
    """Three families of triples that the orbits supply, fixed before looking.
    F1  (n, highest point before the drop, landing)   for odd n
    F2  (n, first landing, second landing)            for odd n, landings > 1
    F3  (2^e, 3^s, c_w)                               for each dropping word"""
    f1, f2 = [], []
    for n in range(3, limit, 2):
        x, peak = n, n
        while True:
            x = (3 * x + 1) >> 1 if x & 1 else x >> 1
            peak = max(peak, x)
            if x < n:
                break
        f1.append((n, peak, x))
        if x > 1:
            _, d2 = first_drop(x)
            f2.append((n, x, d2))
    f3 = []
    for w in slib.dropping_words(12):
        if w[0] == 1:
            e, s, c = affine(w)
            f3.append((2 ** e, 3 ** s, c))
    return f1, f2, f3


def q_of(arr):
    a = np.asarray(arr, dtype=float)
    return a.sum(axis=1) / np.sqrt(a).sum(axis=1) ** 2


def family(k: int):
    """All 2^a 3^b pi^c L^d with |a| + |b| + |c| + |d| <= k, L = log2(3)."""
    logs, labels = [], []
    l2, l3, lp, ll = math.log(2), math.log(3), math.log(math.pi), math.log(LOG2_3)
    for a in range(-k, k + 1):
        for b in range(-(k - abs(a)), k - abs(a) + 1):
            rest = k - abs(a) - abs(b)
            for c in range(-rest, rest + 1):
                r2 = rest - abs(c)
                for d in range(-r2, r2 + 1):
                    logs.append(a * l2 + b * l3 + c * lp + d * ll)
                    labels.append((a, b, c, d))
    order = np.argsort(logs)
    return np.array(logs)[order], [labels[i] for i in order]


def best_match(logs, targets):
    t = np.log(np.asarray(targets, dtype=float))
    i = np.searchsorted(logs, t)
    lo = np.clip(i - 1, 0, len(logs) - 1)
    hi = np.clip(i, 0, len(logs) - 1)
    dlo, dhi = np.abs(t - logs[lo]), np.abs(t - logs[hi])
    idx = np.where(dlo <= dhi, lo, hi)
    return np.minimum(dlo, dhi), idx


def label_str(lab):
    parts = []
    for base, p in zip(("2", "3", "pi", "L"), lab):
        if p:
            parts.append(base if p == 1 else f"{base}^{p}")
    return " ".join(parts) if parts else "1"


def part_d(res_a):
    rng = np.random.default_rng(1515)
    # ---- D1: Koide's Q on Collatz triples
    f1, f2, f3 = collatz_triples(200_001)
    out1 = {}
    hists = {}
    edges = np.linspace(1 / 3, 1, 168)                     # bins about 0.004 wide
    for name, fam in (("F1 start, peak, landing", f1), ("F2 three drop starts", f2), ("F3 2^e, 3^s, c", f3)):
        q = q_of(fam)
        h, _ = np.histogram(q, bins=edges)
        near = int((np.abs(q - 2 / 3) < 0.002).sum())
        # the same window slid across the whole range: where does 2/3 rank?
        centres = np.arange(0.34, 0.995, 0.004)
        counts = np.array([(np.abs(q - cc) < 0.002).sum() for cc in centres])
        rank = float((counts <= near).mean())
        as_close = int((np.abs(q - 2 / 3) < abs(res_a["Q"] - 2 / 3)).sum())
        out1[name] = {"triples": len(fam), "Q_min": float(q.min()), "Q_median": float(np.median(q)),
                      "Q_max": float(q.max()), "within_0.002_of_two_thirds": near,
                      "expected_if_flat_on_its_range": float(len(fam) * 0.004 / (q.max() - q.min())),
                      "share_of_windows_with_no_more": rank, "as_close_as_the_leptons": as_close}
        hists[name] = (q, h)
        print(f"D1 {name:26s} {len(fam):6d} triples  Q {q.min():.3f}..{q.max():.3f}  median {np.median(q):.3f}"
              f"  within 0.002 of 2/3: {near}  (window rank {rank:.2f})  as close as the leptons: {as_close}")

    # ---- D2: the decoy test.  Family and targets fixed before the first run.
    delta = res_a["brannen_delta"]
    targets = [
        ("m_mu / m_e", MU_E, MU_E_ERR / MU_E, "log"),
        ("m_tau / m_e", TAU_E, TAU_E_ERR / TAU_E, "log"),
        ("m_p / m_e", P_E, P_E_ERR / P_E, "log"),
        ("1 / alpha", ALPHA_INV, ALPHA_INV_ERR / ALPHA_INV, "log"),
        ("Koide Q", res_a["Q"], res_a["Q_err"] / res_a["Q"], "Q"),
        ("Brannen phase", delta, res_a["delta_err"] / delta, "delta"),
    ]
    n_decoy = 20000
    out2 = {}
    plot_rows = []
    for k in (6, 8, 10):
        logs, labels = family(k)
        rows = []
        for name, val, relunc, kind in targets:
            err, idx = best_match(logs, [val])
            err, lab = float(err[0]), labels[int(idx[0])]
            if kind == "log":
                decoys = val * np.exp(rng.uniform(-math.log(2), math.log(2), n_decoy))
            elif kind == "Q":
                decoys = rng.uniform(1 / 3, 1, n_decoy)
            else:
                decoys = rng.uniform(0.01, math.pi / 3, n_decoy)
            derr, _ = best_match(logs, decoys)
            p = float(((derr <= err).sum() + 1) / (n_decoy + 1))
            row = {"target": name, "value": val, "best": label_str(lab), "complexity": int(sum(abs(x) for x in lab)),
                   "best_value": float(math.exp(logs[int(idx[0])])), "rel_err": err, "measured_rel_uncertainty": relunc,
                   "inside_measurement": bool(err <= relunc), "measurement_errors_away": err / relunc,
                   "decoy_median": float(np.median(derr)),
                   "decoy_5": float(np.percentile(derr, 5)), "decoy_95": float(np.percentile(derr, 95)),
                   "share_of_decoys_matched_as_well": p}
            rows.append(row)
            if k == 8:
                plot_rows.append(row)
        # a planted law: a target that is in the family, with the precision of 1/alpha
        planted = math.exp(2 * math.log(2) - math.log(3) + 2 * math.log(math.pi) + math.log(LOG2_3))
        perr, _ = best_match(logs, [planted * (1 + 2e-10)])
        dd = planted * np.exp(rng.uniform(-math.log(2), math.log(2), n_decoy))
        derr, _ = best_match(logs, dd)
        planted_p = float(((derr <= perr[0]).sum() + 1) / (n_decoy + 1))
        out2[f"K={k}"] = {"expressions": len(logs), "rows": rows, "planted_law_share": planted_p,
                          "smallest_share": min(r["share_of_decoys_matched_as_well"] for r in rows),
                          "smallest_share_times_targets": min(1.0, len(rows) * min(
                              r["share_of_decoys_matched_as_well"] for r in rows))}
        print(f"D2 family K = {k}: {len(logs)} expressions; planted law found at share {planted_p:.1e}")
        for r in rows:
            print(f"   {r['target']:14s} {r['value']:<16.10g} best {r['best']:22s} = {r['best_value']:<14.8g}"
                  f" rel err {r['rel_err']:.1e}  decoys median {r['decoy_median']:.1e}"
                  f"  share matched as well {r['share_of_decoys_matched_as_well']:.4f}"
                  f"  inside measurement: {r['inside_measurement']}")
    # ---- a second family, from numbers only the loops supply: 2^a 3^b times
    #      5, 7, 17, 139 (the loop points and the comma of the loop of -17), each to the power -1, 0 or 1
    logs2, labels2 = [], []
    for a in range(-6, 7):
        for b in range(-(6 - abs(a)), 6 - abs(a) + 1):
            for ex in itertools.product((-1, 0, 1), repeat=4):
                logs2.append(a * math.log(2) + b * math.log(3) + sum(x * math.log(m) for x, m in zip(ex, (5, 7, 17, 139))))
                labels2.append((a, b) + ex)
    order = np.argsort(logs2)
    logs2 = np.array(logs2)[order]
    labels2 = [labels2[i] for i in order]
    rows2 = []
    for name, val, relunc, kind in targets:
        err, idx = best_match(logs2, [val])
        err, lab = float(err[0]), labels2[int(idx[0])]
        if kind == "log":
            decoys = val * np.exp(rng.uniform(-math.log(2), math.log(2), n_decoy))
        elif kind == "Q":
            decoys = rng.uniform(1 / 3, 1, n_decoy)
        else:
            decoys = rng.uniform(0.01, math.pi / 3, n_decoy)
        derr, _ = best_match(logs2, decoys)
        p = float(((derr <= err).sum() + 1) / (n_decoy + 1))
        text = " ".join(b_ if p_ == 1 else f"{b_}^{p_}" for b_, p_ in zip(("2", "3", "5", "7", "17", "139"), lab) if p_) or "1"
        rows2.append({"target": name, "value": val, "best": text, "best_value": float(math.exp(logs2[int(idx[0])])),
                      "rel_err": err, "measured_rel_uncertainty": relunc, "inside_measurement": bool(err <= relunc),
                      "measurement_errors_away": err / relunc,
                      "decoy_median": float(np.median(derr)), "share_of_decoys_matched_as_well": p})
    out2["loop numbers"] = {"expressions": len(logs2), "rows": rows2}
    print(f"D2 family of loop numbers: {len(logs2)} expressions")
    for r in rows2:
        print(f"   {r['target']:14s} best {r['best']:26s} = {r['best_value']:<14.8g} rel err {r['rel_err']:.1e}"
              f"  decoys median {r['decoy_median']:.1e}  share matched as well {r['share_of_decoys_matched_as_well']:.4f}"
              f"  inside measurement: {r['inside_measurement']}")
    # the old favourite, for scale
    six_pi5 = 6 * math.pi ** 5
    out2["6 pi^5"] = {"value": six_pi5, "rel_err_vs_mp_me": six_pi5 / P_E - 1,
                      "measurement_rel_uncertainty": P_E_ERR / P_E,
                      "sigmas_away": abs(six_pi5 - P_E) / P_E_ERR}
    print(f"   6 pi^5 = {six_pi5:.6f}: off m_p/m_e by {six_pi5 / P_E - 1:+.2e}, which is"
          f" {abs(six_pi5 - P_E) / P_E_ERR:.0f} measurement errors")
    return {"D1": out1, "D2": out2}, hists, plot_rows


# -------------------------------------------------------------- E: the -1 test
def part_e():
    # loops of 3x - 1 in the two letters
    rows = []
    for start in (1, 5, 17):
        w = cycle_word(start, q=-1)
        word = th_word(w)
        rows.append({"start": start, "word": word, "triplings": word.count("T"), "halvings": word.count("H"),
                     "straight": is_balanced(word)})
    assert rows[1]["word"] == "THTHH" and rows[2]["word"] == th_word(cycle_word(-17))
    # the area identity with the sign of c reversed
    checked = skipped = 0
    for n in range(3, 20000, 2):
        x, w = n, []
        while len(w) < 400:
            if x & 1:
                x = (3 * x - 1) >> 1
                w.append(1)
            else:
                x >>= 1
                w.append(0)
            if x < n:
                break
        if x >= n:
            skipped += 1                                   # 5, 7, 17, ... sit on a loop and never drop
            continue
        e, s, c = affine(tuple(w))
        assert 2 ** e * x - 3 ** s * n == -c
        assert mink(ray(n, x), ray(2 ** e, 3 ** s)) == -2 * c * c
        checked += 1
    print(f"E  3x - 1: loops {[(r['start'], r['word'], r['straight']) for r in rows]}")
    print(f"   area and cone identities for {checked} odd numbers ({skipped} never drop)")
    return {"loops": rows, "numbers_checked": checked, "never_drop": skipped}


# -------------------------------------------------------------------- figure
def figure(res_a, res_b, res_c, speeds, hists, plot_rows):
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 10.2))
    fig.subplots_adjust(wspace=0.31, hspace=0.36, top=0.9)

    # (a) the staircase of the loop of -5 against the straight (2,3) line
    ax = axes[0, 0]
    ax.plot([0, 3], [0, 2], color=INK2, lw=1.2, ls="--", zorder=2)
    vals = [-5, -14, -7, -20, -10, -5]
    pts = [(0, 0), (0, 1), (1, 1), (1, 2), (2, 2), (3, 2)]
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        up = x0 == x1
        ax.plot([x0, x1], [y0, y1], color=ORANGE if up else AQUA, lw=3.0, solid_capstyle="round", zorder=3)
        ax.text((x0 + x1) / 2 + (0.09 if up else 0), (y0 + y1) / 2 + (0 if up else -0.09),
                "T" if up else "H", color=INK, fontsize=11, fontweight="bold",
                ha="left" if up else "center", va="center" if up else "top")
    for (x, y), v in zip(pts, vals):
        ax.plot([x], [y], "o", ms=7, color="white", mec=INK, mew=1.2, zorder=4)
    offs = [(0.1, -0.16, "left", "center"), (-0.1, 0.0, "right", "center"), (0.12, 0.0, "left", "center"),
            (-0.1, 0.0, "right", "center"), (0.0, 0.12, "center", "bottom"), (0.0, 0.12, "center", "bottom")]
    for (x, y), v, (dx, dy, ha, va) in zip(pts, vals, offs):
        ax.text(x + dx, y + dy, f"{v}".replace("-", "−"), color=INK, fontsize=10, ha=ha, va=va)
    ax.plot([], [], color=ORANGE, lw=3, label="T: triple and add one (2 of them)")
    ax.plot([], [], color=AQUA, lw=3, label="H: halve (3 of them)")
    ax.plot([], [], color=INK2, lw=1.2, ls="--", label="the straight line 2 up, 3 across")
    ax.set_xlim(-0.35, 3.45)
    ax.set_ylim(-0.75, 2.45)
    ax.set_xticks(range(4))
    ax.set_yticks(range(3))
    ax.set_aspect("equal")
    ax.set_xlabel("halvings so far")
    ax.set_ylabel("triplings so far")
    ax.legend(loc="lower right", fontsize=8.3, frameon=False)
    ax.set_title("(a) The loop of −5 is 2 triplings, 3 halvings")

    # (b) the same word on a doughnut, seen from above: a trefoil
    ax = axes[0, 1]
    ax.grid(False)
    t = np.linspace(0, 2 * math.pi, 1500)
    rad = 2 + np.cos(3 * t)
    ax.plot(rad * np.cos(2 * t), rad * np.sin(2 * t), color=BLUE, lw=2.4, zorder=2)
    for t0 in (math.pi / 6, 3 * math.pi / 2, 5 * math.pi / 6):          # the strand on top at each crossing
        tt = np.linspace(t0 - 0.13, t0 + 0.13, 40)
        rr = 2 + np.cos(3 * tt)
        ax.plot(rr * np.cos(2 * tt), rr * np.sin(2 * tt), color="white", lw=10, solid_capstyle="butt", zorder=3)
        ax.plot(rr * np.cos(2 * tt), rr * np.sin(2 * tt), color=BLUE, lw=2.4, zorder=4)
    th0 = math.radians(20)
    ax.plot([0.75 * math.cos(th0), 3.35 * math.cos(th0)], [0.75 * math.sin(th0), 3.35 * math.sin(th0)],
            color=AXIS, lw=1.4, zorder=1)
    circ = np.linspace(0, 2 * math.pi, 300)
    ax.plot(3 * np.cos(circ), 3 * np.sin(circ), color=AXIS, lw=1.0, ls=":", zorder=1)
    t_marks = [th0 / 2, th0 / 2 + math.pi]
    h_marks = [0.0, 2 * math.pi / 3, 4 * math.pi / 3]
    for tm in t_marks:
        r0 = 2 + math.cos(3 * tm)
        ax.plot([r0 * math.cos(2 * tm)], [r0 * math.sin(2 * tm)], "o", ms=9, color=ORANGE, mec="white", mew=1.2, zorder=6)
    for tm in h_marks:
        r0 = 2 + math.cos(3 * tm)
        ax.plot([r0 * math.cos(2 * tm)], [r0 * math.sin(2 * tm)], "o", ms=9, color=AQUA, mec="white", mew=1.2, zorder=6)
    # the value carried on each stretch, in the order T H T H H starting at the first T
    order = [(t_marks[0], h_marks[1], "−14"), (h_marks[1], t_marks[1], "−7"),
             (t_marks[1], h_marks[2], "−20"), (h_marks[2], 2 * math.pi, "−10"),
             (0.0, t_marks[0], "−5")]
    for t1, t2, lab in order:
        tm = (t1 + t2) / 2
        r0 = 2 + math.cos(3 * tm)
        push = 0.42 if r0 > 2 else -0.42
        if lab == "−5":
            push = 0.5
        ax.text((r0 + push) * math.cos(2 * tm), (r0 + push) * math.sin(2 * tm), lab, color=INK, fontsize=10,
                ha="center", va="center", zorder=7)
    ax.plot([], [], "o", ms=8, color=ORANGE, label="T: crosses the grey line (2)")
    ax.plot([], [], "o", ms=8, color=AQUA, label="H: touches the outer rim (3)")
    ax.set_xlim(-3.9, 3.9)
    ax.set_ylim(-4.6, 3.6)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.legend(loc="lower center", fontsize=8.3, frameon=False, ncol=2, columnspacing=1.2)
    ax.set_title("(b) The same winding on a doughnut: a trefoil")

    # (c) Koide's Q is an angle
    ax = axes[0, 2]
    th = np.linspace(0, math.degrees(math.acos(1 / math.sqrt(3))), 400)
    ax.plot(th, 1 / (3 * np.cos(np.radians(th)) ** 2), color=BLUE, lw=2.0, zorder=3)
    ax.axhline(2 / 3, color=AXIS, lw=1.0, ls="--", zorder=1)
    ax.plot([res_a["angle_deg"]], [res_a["Q"]], "o", ms=9, color=ORANGE, mec="white", mew=1.2, zorder=5)
    ax.annotate("electron, muon, tau\n45.000°,  Q = 0.66666", (res_a["angle_deg"], res_a["Q"]), xytext=(-12, 16),
                textcoords="offset points", ha="right", va="bottom", fontsize=9, color=INK)
    ax.plot([0], [1 / 3], "o", ms=6, color=INK2, zorder=5)
    ax.annotate("three equal masses, Q = 1/3", (0, 1 / 3), xytext=(8, -7), textcoords="offset points",
                fontsize=8.6, color=INK2, va="top")
    ax.plot([th[-1]], [1], "o", ms=6, color=INK2, zorder=5)
    ax.annotate("one mass only\nQ = 1", (th[-1], 1), xytext=(-8, -4), textcoords="offset points", fontsize=8.6,
                color=INK2, ha="right", va="top")
    for k, v in res_c["three_cycles"].items():
        ax.plot([v["angle_deg"]], [v["Q"]], "o", ms=8, color=AQUA, mec="white", mew=1.0, zorder=5)
    c1, c2 = res_c["three_cycles"]["110"], res_c["three_cycles"]["100"]
    ax.annotate("two three-step loops:\n(5, 7, 10) and (1, 8, 4)/5", ((c1["angle_deg"] + c2["angle_deg"]) / 2,
                                                                     (c1["Q"] + c2["Q"]) / 2 + 0.006),
                xytext=(3.0, 0.47), textcoords="data", fontsize=8.6, color=INK, ha="left", va="bottom",
                arrowprops=dict(arrowstyle="-", color=AXIS, lw=0.8))
    ax.text(1.0, 2 / 3 + 0.012, "Q = 2/3", color=INK2, fontsize=8.6, va="bottom")
    ax.set_xlim(-2, 57.5)
    ax.set_ylim(0.25, 1.06)
    ax.set_xlabel("angle between (√m₁, √m₂, √m₃) and the diagonal (1, 1, 1), degrees")
    ax.set_ylabel("Koide's Q")
    ax.set_title("(c) Koide's 2/3 is an angle of 45°, not 90°")

    # (d) the speed of each class
    ax = axes[1, 0]
    ss = list(range(0, 21))
    ee = [(3 ** s).bit_length() if s else 1 for s in ss]
    beta = [(4 ** e - 9 ** s) / (4 ** e + 9 ** s) for e, s in zip(ee, ss)]
    ax.axhline(0, color=AXIS, lw=1.0, zorder=1)
    ax.axhline(0.6, color=AXIS, lw=1.0, ls="--", zorder=1)
    ax.plot(ss, beta, color=BLUE, lw=0.8, alpha=0.35, zorder=2)
    ax.plot(ss, beta, "o", ms=6.5, color=BLUE, mec="white", mew=0.8, zorder=3, label="first drops, by class")
    labs = {0: "3/5", 1: "7/25", 2: "175/337", 3: "295/1753"}
    for s, lab in labs.items():
        ax.annotate(lab, (s, beta[s]), xytext=(7, -3) if s != 0 else (6, 7), textcoords="offset points",
                    fontsize=8.4, color=INK)
    loops = [(1, 1, "−1:  −5/13"), (2, 3, "−5:  −17/145"), (7, 11, "−17")]
    lx = [s for s, e, _ in loops]
    ly = [(4 ** e - 9 ** s) / (4 ** e + 9 ** s) for s, e, _ in loops]
    ax.plot(lx, ly, "o", ms=6.5, color=ORANGE, mec="white", mew=0.8, zorder=3, label="whole-number loops that push")
    for (s, e, lab), y in zip(loops, ly):
        ax.annotate(lab, (s, y), xytext=(6, -11), textcoords="offset points", fontsize=8.4, color=INK)
    ax.text(20.3, 0.612, "3/5: the even numbers, the fastest", color=INK2, fontsize=8.4, ha="right", va="bottom")
    ax.set_xlim(-0.8, 20.8)
    ax.set_ylim(-0.5, 0.72)
    ax.set_xticks(range(0, 21, 2))
    ax.set_xlabel("odd steps s in the word")
    ax.set_ylabel("speed, as a share of the speed of light")
    ax.legend(loc="lower right", fontsize=8.3, frameon=False)
    ax.set_title("(d) A word is a boost; its speed is a triple")

    # (e) the decoy test
    ax = axes[1, 1]
    nice = {"m_mu / m_e": "muon : electron", "m_tau / m_e": "tau : electron", "m_p / m_e": "proton : electron",
            "1 / alpha": "1 / alpha", "Koide Q": "Koide's Q", "Brannen phase": "Brannen's phase"}
    names = [nice[r["target"]] for r in plot_rows]
    ypos = np.arange(len(names))[::-1]
    for y, r in zip(ypos, plot_rows):
        ax.plot([r["decoy_5"], r["decoy_95"]], [y, y], color=BLUE, lw=7, alpha=0.28, solid_capstyle="butt", zorder=2)
        ax.plot([r["decoy_median"]], [y], "|", ms=14, mew=2.2, color=BLUE, zorder=3)
        ax.plot([r["rel_err"]], [y], "o", ms=8.5, color=ORANGE, mec="white", mew=1.1, zorder=5)
        ax.plot([r["measured_rel_uncertainty"]], [y], "D", ms=6, color="white", mec=AQUA, mew=1.8, zorder=4)
        ax.text(2.2e-2, y, f"{r['share_of_decoys_matched_as_well']:.2f}" if r["share_of_decoys_matched_as_well"] >= 0.01
                else f"{r['share_of_decoys_matched_as_well']:.4f}", color=INK, fontsize=9, ha="left", va="center")
    ax.text(2.2e-2, len(names) - 0.42, "share of decoys\nmatched as well", color=INK2, fontsize=8.2, ha="left", va="bottom")
    ax.plot([], [], "o", ms=8, color=ORANGE, label="the real constant")
    ax.plot([], [], color=BLUE, lw=7, alpha=0.28, label="random targets, 5% to 95%")
    ax.plot([], [], "|", ms=12, mew=2.2, color=BLUE, label="their median")
    ax.plot([], [], "D", ms=6, color="white", mec=AQUA, mew=1.8, label="how well it is measured")
    ax.set_xscale("log")
    ax.set_xlim(3e-11, 0.6)
    ax.set_ylim(-1.9, len(names) + 0.25)
    ax.set_yticks(ypos)
    ax.set_yticklabels(names, color=INK, fontsize=9.5)
    ax.set_xlabel("distance to the nearest expression in 2, 3, π, log₂3  (relative)")
    ax.legend(loc="lower left", fontsize=8.2, frameon=False, ncol=2, columnspacing=1.0, handletextpad=0.6)
    ax.grid(True, axis="x", color=GRID, lw=0.6)
    ax.grid(False, axis="y")
    ax.set_title("(e) Decoy test: real constants against random ones")

    # (f) Q on Collatz triples
    ax = axes[1, 2]
    edges = np.linspace(1 / 3, 1, 168)
    mids = (edges[:-1] + edges[1:]) / 2
    for (name, (q, h)), col, lab in zip(hists.items(), (BLUE, AQUA, None),
                                        ("start, highest point, landing", "three drop starts in a row", None)):
        if col is None:
            continue
        ax.step(mids, h / h.sum(), where="mid", color=col, lw=1.6, label=lab, zorder=3)
    ax.axvline(2 / 3, color=ORANGE, lw=2.0, zorder=2, label="the leptons: Q = 2/3")
    ax.set_yscale("log")
    ax.set_xlim(0.325, 1.005)
    ax.set_xlabel("Koide's Q of the triple")
    ax.set_ylabel("share of triples (log scale)")
    ax.legend(loc="upper right", fontsize=8.3, frameon=False)
    ax.set_title("(f) Koide's Q on triples from the orbits")

    fig.suptitle("Light rays, a trefoil and a decoy test", x=0.125, y=0.955, ha="left", fontsize=14,
                 fontweight="bold", color=INK)
    out = slib.RESULTS / "s15_light_rays_and_a_trefoil.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {out}")


def main():
    t0 = time.time()
    res_a = part_a()
    res_b = part_b()
    res_b2 = part_b2()
    res_c, speeds = part_c()
    res_d, hists, plot_rows = part_d(res_a)
    res_e = part_e()
    slib.save_json("s15_light_rays_and_a_trefoil", {"A": res_a, "B": res_b, "B2": res_b2, "C": res_c,
                                                   "D": res_d, "E": res_e})
    figure(res_a, res_b, res_c, speeds, hists, plot_rows)
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
