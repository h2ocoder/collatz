"""S13. Two factorisations of a number.

Two suggestions from the author after S12.

  1. Perhaps a number can be represented uniquely by its dropping orbit.
  2. Knowing the prime factorisation, the stopping circle of a number could be
     generated from the "primitive" circles, those of its primes.

A  The orbit as a product of dropping words.  Follow n until it first falls
   below itself; that is its dropping word.  Do the same from the number it
   lands on, and so on down to 1.  The dropping words form a prefix code, so
   this cuts the orbit in exactly one way, and the list of words gives n back.
   The list is a second factorisation of n, of its orbit instead of its value.
   For a random n the words are independent, each with probability 2^(-length).

B  The circle of a product from the circles of its factors.
   What multiplies: the two common points of the circles of n (the pencil).
   What does not: which circle of the pencil.  The roads of p and q fix the
   road of pq exactly when pq is 1 mod 4.
   What does generate it: the 2-adic angles.  The angle of n is the sum of the
   angles of its primes, and the first e - 2 binary digits of it fix the road,
   hence the circle.  A prime's own circle shows only e_p - 2 digits of its
   angle; the circles of its odd powers show the rest (S9), in the 3x + 1
   system if p is 3 mod 4 and in the 3x - 1 system if p is 1 mod 4.

C  The -1 test.  For 3x - 1 the same cutting works, and the list of words ends
   at 1, 5 or 17: the numbers 5 and 17 have no dropping word.

Run:  python scripts/s13_two_factorisations.py      (about half a minute)
"""
from __future__ import annotations

import math
import time
from collections import Counter, defaultdict

import numpy as np

import slib
from slib import hstyle
from s10_addresses import exp5, log5, roads_upto, sieve

plt = hstyle.plt
hstyle.apply()
LOG2_3 = math.log2(3)


# ----------------------------------------------------------------- basic pieces
def first_drop(n: int):
    """(word, destination) of n >= 2: the steps until the orbit is first below n."""
    if n % 2 == 0:
        return (0,), n // 2
    x, w = n, []
    while True:
        if x & 1:
            x = (3 * x + 1) >> 1
            w.append(1)
        else:
            x >>= 1
            w.append(0)
        if x < n:
            return tuple(w), x


def affine(word):
    """T_word(x) = (3^s x + c) / 2^e."""
    c = e = s = 0
    for b in word:
        if b:
            c = 3 * c + (1 << e)
            s += 1
        e += 1
    return e, s, c


def chain(n: int):
    """The dropping words of n, of its destination, and so on down to 1."""
    out = []
    while n > 1:
        w, n = first_drop(n)
        out.append(w)
    return out


def decode(words) -> int:
    x = 1
    for w in reversed(words):
        e, s, c = affine(w)
        num = (x << e) - c
        assert num % 3 ** s == 0
        x = num // 3 ** s
    return x


def coeff_word(n: int, cap: int, sign: int = 1):
    """Dropping word of n read from its residue: stop when 3^s < 2^j.  sign = -1 is the 3x - 1 map."""
    x, s, w = n, 0, []
    for j in range(1, cap + 1):
        if x & 1:
            x = (3 * x + sign) >> 1
            s += 1
            w.append(1)
        else:
            x >>= 1
            w.append(0)
        if 3 ** s < 2 ** j:
            return tuple(w)
    return None


# --------------------------------------------------------------------------- A
def part_a():
    print("A  the orbit as a product of dropping words", flush=True)
    # 1. the dropping words are a prefix code
    roads = roads_upto(12)
    words = [(0,)] + [tuple(R["word"]) for R in roads]
    wset = set(words)
    assert len(wset) == len(words)
    prefix_hits = 0
    for w in words:
        for j in range(1, len(w)):
            prefix_hits += w[:j] in wset
    kraft = sum(2.0 ** -len(w) for w in words)
    print(f"   {len(words)} dropping words with at most 12 odd steps: one is a prefix of another in {prefix_hits} cases; sum of 2^-length = {kraft:.6f}")
    assert prefix_hits == 0
    # 2. the chain gives the number back
    N = 200_000
    nwords = np.zeros(N + 1, dtype=np.int32)
    first = {}
    for n in range(2, N + 1):
        w, d = first_drop(n)
        first[n] = (w, d)
        nwords[n] = nwords[d] + 1
    bad = 0
    for n in range(2, N + 1, 7):
        ws, x = [], n
        while x > 1:
            w, x = first[x]
            ws.append(w)
        bad += decode(ws) != n
    print(f"   the chain of dropping words decoded from 1 gives n back: checked every 7th n up to {N}, failures {bad}")
    assert bad == 0
    ch27 = chain(27)
    print("   27 =", " . ".join(f"[{len(w)} steps, {sum(w)} odd]" for w in ch27), " through", [27] + [decode(ch27[i:]) for i in range(1, len(ch27))] + [1])
    # 3. how long the list is
    rng = np.random.default_rng(13)
    big = []
    for bits in (64, 128, 256, 512):
        ks = [len(chain(int.from_bytes(rng.bytes(bits // 8), "big") | (1 << (bits - 1)) | 1)) for _ in range(150)]
        big.append({"bits": bits, "mean_words": float(np.mean(ks)), "sd": float(np.std(ks))})
    # mean length of a dropping word, from the exact shares (all integers, word '0' included)
    counts, alive_sum = {0: 1}, 1.0                      # counts[s] = words of j steps still above their start
    for j in range(1, 1500):
        new = defaultdict(int)
        for s, cnt in counts.items():
            if 3 ** s > 2 ** j:
                new[s] += cnt
            new[s + 1] += cnt
        counts = new
        alive_sum += sum(counts.values()) / 2 ** j
    mean_len = alive_sum
    mu = mean_len * (1 - LOG2_3 / 2)                     # bits lost per word (Wald): each step loses 1 - log2(3)/2 on average
    print(f"   mean length of a dropping word = {mean_len:.4f} steps; mean bits lost per word = {mu:.4f}; so about {1 / mu:.4f} words per binary digit of n")
    for b in big:
        print(f"      random {b['bits']}-bit numbers: {b['mean_words']:.1f} words on average, predicted {b['bits'] / mu:.1f}")
    small_mean = float(nwords[N // 2:].mean())
    print(f"      n from {N // 2} to {N}: {small_mean:.2f} words on average, predicted {math.log2(0.75 * N) / mu:.2f}")
    # 4. the first two words of a random number are independent, exactly
    E = 16
    base = 1 << 40
    pair = Counter()
    for r in range(1 << E):
        n = base + r
        w1, d = first_drop(n)
        w2, _ = first_drop(d)
        if len(w1) + len(w2) <= E:
            pair[(w1, w2)] += 1
    exact = all(cnt == 1 << (E - len(a) - len(b)) for (a, b), cnt in pair.items())
    print(f"   2^{E} consecutive numbers: {len(pair)} different pairs (first word, second word) of total length at most {E};"
          f" each occurs exactly 2^({E} - total length) times: {exact}")
    assert exact
    return {"words": len(words), "prefix_hits": prefix_hits, "kraft": kraft, "decode_failures": bad,
            "chain_27": [[len(w), sum(w)] for w in ch27], "mean_word_length": mean_len, "bits_per_word": mu,
            "big": big, "pairs": len(pair), "pairs_exact": exact}, nwords, mu


# --------------------------------------------------------------------------- B
def part_b():
    print("B  the circle of a product from the circles of its factors", flush=True)
    N = 200_000
    is_p = sieve(N)
    spf = np.zeros(N + 1, dtype=np.int64)
    for p in range(2, N + 1):
        if is_p[p]:
            idx = np.arange(p, N + 1, p)
            spf[idx[spf[idx] == 0]] = p
    # 1. the pencil multiplies
    for p, q in ((7, 13), (23, 31), (101, 103)):
        bp, bq, bpq = complex(-p / 2, p / 2), complex(-q / 2, q / 2), complex(-p * q / 2, p * q / 2)
        assert abs(bpq - (-(1 + 1j)) * bp * bq) < 1e-9
    print("   second common point: b_pq = -(1 + i) b_p b_q, where b_n = (-n/2, n/2)")
    # 2. roads of the factors fix the road of the product exactly when the product is 1 mod 4
    primes = [int(p) for p in np.nonzero(is_p[:2000])[0] if p > 2]
    e_of = {p: len(first_drop(p)[0]) for p in primes}
    fixed = notfixed = agree = 0
    rng = np.random.default_rng(131)
    for i, p in enumerate(primes):
        for q in primes[i:]:
            ep, eq = e_of[p], e_of[q]
            w0 = coeff_word(p * q, 400)
            # the next house on the road of p, then on the road of q: if either moves the product off its road, it is not fixed
            same = coeff_word((p + (1 << ep)) * q, 400) == w0 and coeff_word(p * (q + (1 << eq)), 400) == w0
            for _ in range(2):                           # and two random members of both roads
                p2 = p + (int(rng.integers(1, 1 << 20)) << ep)
                q2 = q + (int(rng.integers(1, 1 << 20)) << eq)
                same &= coeff_word(p2 * q2, 400) == w0
            if same:
                fixed += 1
            else:
                notfixed += 1
            agree += same == ((p * q) % 4 == 1)
    tot = fixed + notfixed
    print(f"   {tot} pairs of odd primes below 2000: the roads of p and q fix the road of pq in {fixed} ({100 * fixed / tot:.1f}%),"
          f" and that is exactly when pq is 1 mod 4: {agree == tot}")
    assert agree == tot
    # 3. the angles generate the road, hence the circle
    comps = [n for n in range(9, N + 1, 2) if not is_p[n]]
    words = {}
    emax = 0
    for n in comps:
        w, d = first_drop(n)
        words[n] = (w, d)
        emax = max(emax, len(w))
    D = emax
    plog = {int(p): log5(int(p), D) for p in np.nonzero(is_p[: N // 3 + 1])[0] if p > 2}
    fails = short_fails = 0
    digits = []
    lack = 0
    lack_tot = 0
    for n in comps:
        w, d = words[n]
        e = len(w)
        sign, lam, m, es = 1, 0, n, []
        while m > 1:
            p = int(spf[m])
            sg, l = plog[p]
            sign, lam, m = sign * sg, lam + l, m // p
            es.append(len(first_drop(p)[0]))
        need = e - 2
        digits.append(need)
        n_rebuilt = exp5(sign, lam % (1 << need), need) if need > 0 else (1 if sign == 1 else 3)
        if n_rebuilt % (1 << e) != n % (1 << e) or coeff_word(n_rebuilt + (1 << (e + 40)), e + 5) != w:
            fails += 1
        if need > 0:                                     # one digit fewer is not enough
            other = (n % (1 << e)) ^ (1 << (e - 1))
            short_fails += coeff_word(other + (1 << (e + 40)), e) == w
        if n % 4 == 3:
            lack_tot += 1
            lack += min(es) < e
    digits = np.array(digits)
    print(f"   all {len(comps)} odd composites up to {N}: adding the angles of the prime factors, kept to e - 2 binary digits, gives the road of n: failures {fails}")
    print(f"   with one digit fewer the road is not fixed: exceptions {short_fails}")
    print(f"   digits of the angle needed (e - 2): median {int(np.median(digits))}, 90% at most {int(np.percentile(digits, 90))}, largest {int(digits.max())}")
    d3 = digits[np.array([n % 4 == 3 for n in comps])]
    print(f"   for the composites that are 3 mod 4: median {int(np.median(d3))}, 90% at most {int(np.percentile(d3, 90))}")
    print(f"   composites that are 3 mod 4: {lack} of {lack_tot} need more digits of some prime's angle than that prime's own circle shows")
    assert fails == 0 and short_fails == 0
    # 4. where the missing digits are: the circles of the odd powers, each prime in the system of its own sheet
    def terms_needed(B, residue, sign):
        qs = [q for q in range(residue, 1 << B, 4) if q > 1]
        seqs = {q: [] for q in qs}
        MOD = 1 << 700
        cur = {q: q for q in qs}
        M = 0
        while True:
            M += 1
            for q in qs:
                w = coeff_word(cur[q], 600, sign)
                seqs[q].append(-1 if w is None else len(w) + sum(w))      # -1: no drop in 600 steps (5 and 17 under 3x - 1)
                cur[q] = cur[q] * q * q % MOD
            if len({tuple(v) for v in seqs.values()}) == len(qs):
                return M, len(qs), sorted(q for q in qs if -1 in seqs[q])
    m_plus, n_plus, never_plus = terms_needed(12, 3, +1)
    m_minus, n_minus, never_minus = terms_needed(12, 1, -1)
    assert never_plus == [] and never_minus == [5, 17]
    print(f"   3x + 1: the dropping times of the first {m_plus} odd powers tell apart all {n_plus} numbers that are 3 mod 4 below 2^12 (S9 found 36)")
    print(f"   3x - 1: the dropping times of the first {m_minus} odd powers tell apart all {n_minus} numbers that are 1 mod 4 below 2^12"
          f" (two of them, {never_minus}, have a first power that never drops)")
    return {"pairs": tot, "pairs_fixed": fixed, "fixed_iff_1_mod_4": agree == tot, "composites": len(comps),
            "angle_failures": fails, "one_digit_fewer_exceptions": short_fails,
            "digits_needed": {"median": int(np.median(digits)), "p90": int(np.percentile(digits, 90)), "max": int(digits.max()),
                              "median_3_mod_4": int(np.median(d3)), "p90_3_mod_4": int(np.percentile(d3, 90))},
            "need_more_than_own_circle": [lack, lack_tot], "terms_needed_plus": m_plus, "terms_needed_minus": m_minus}


# --------------------------------------------------------------------------- C
def part_c():
    """The -1 test: the same factorisation for 3x - 1, where the list can end at 1, 5 or 17."""
    print("C  the -1 test", flush=True)
    N = 100_000
    end = np.zeros(N + 1, dtype=np.int64)
    end[1] = 1
    stuck = []
    for n in range(2, N + 1):
        x, steps = n, 0
        while x >= n and steps < 2000:
            x = (3 * x - 1) >> 1 if x & 1 else x >> 1
            steps += 1
        if x < n:
            end[n] = end[x]
        else:
            end[n] = n
            stuck.append(n)
    cnt = Counter(int(v) for v in end[1:])
    print(f"   3x - 1, n up to {N}: numbers with no dropping word: {stuck}; the lists end at", dict(sorted(cnt.items())))
    assert stuck == [5, 17]
    return {"no_dropping_word": stuck, "ends": {str(k): v for k, v in sorted(cnt.items())}}


def example_for_figure():
    """One prime p that is 3 mod 4 and three primes q that are 1 mod 4, whose products have three different classes."""
    is_p = sieve(40_000)
    p = next(n for n in range(7 + 128 * 157, 40_000, 128) if is_p[n])     # on the road 7 + 128 t (class 11)
    assert first_drop(p)[0] == first_drop(7)[0]
    found = {}
    for q in range(20_001, 40_000, 4):
        if not is_p[q]:
            continue
        w = first_drop(p * q)[0]
        key = len(w) + sum(w)
        if key in (6, 8, 13) and key not in found:
            found[key] = q
        if len(found) == 3:
            break
    return p, [found[k] for k in (6, 8, 13)]


# ------------------------------------------------------------------------ figure
def figure(res, nwords, mu):
    BLUE, ORANGE, AQUA = hstyle.BLUE, hstyle.ORANGE, hstyle.AQUA
    GREY = "#9aa3ad"
    INK = "#191919"
    fig = plt.figure(figsize=(14.5, 9.6))
    gs = fig.add_gridspec(2, 2, hspace=0.36, wspace=0.2)
    th = np.linspace(0, 2 * np.pi, 400)

    # (a) the orbit of 27 cut into dropping words
    ax = fig.add_subplot(gs[0, 0])
    xs, x = [27], 27
    while x != 1:
        x = (3 * x + 1) // 2 if x & 1 else x // 2
        xs.append(x)
    ax.plot(range(len(xs)), np.log2(xs), color=BLUE, lw=1.4)
    pos, x = 0, 27
    marks = [(0, 27)]
    for w in chain(27):
        pos += len(w)
        x = xs[pos]
        marks.append((pos, x))
    ax.plot([m[0] for m in marks], [math.log2(m[1]) for m in marks], "o", color=ORANGE, ms=6, zorder=3)
    for (t, v) in marks:
        ax.axvline(t, color="#d5dae0", lw=0.8, zorder=0)
    for (t, v), dx in zip(marks, (1.2, -1.5, 0, 0, 0, 0, 0, 0)):
        if v in (27, 23, 20):
            ax.text(t + dx, math.log2(v) + 0.45, str(v), fontsize=9, color="#333", ha="left" if dx > 0 else "right")
    ax.text(0.5, 13.0, "first word: 59 steps, 37 of them odd", fontsize=9, color="#333", ha="left")
    ax.text(71, 12.2, "then 6 short words:\n23 → 20 → 10 → 5 → 4 → 2 → 1", fontsize=9, color="#333", ha="right")
    ax.set_ylim(-0.6, 14)
    ax.set_xlabel("step")
    ax.set_ylabel("log₂ of the value")
    ax.set_title("(a) The orbit of 27 cut into dropping words", loc="left")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], color=BLUE, lw=1.4, label="orbit"),
                       Line2D([], [], color=ORANGE, lw=0, marker="o", ms=6, label="a new lowest value: one word ends, the next begins")],
              loc="lower left", frameon=False, fontsize=8.5)

    # (b) how many words
    ax = fig.add_subplot(gs[0, 1])
    N = len(nwords) - 1
    edges = np.unique(np.round(2 ** np.arange(3, math.log2(N) + 0.01, 0.5)).astype(int))
    cx, cy = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        cx.append(math.log2((lo + hi) / 2))
        cy.append(nwords[lo:hi].mean())
    ax.plot(cx, cy, "o", color=BLUE, ms=4, label=f"all n up to {N:,}, averaged in bins")
    bx = [b["bits"] for b in res["A"]["big"]]
    ax.plot(bx, [b["mean_words"] for b in res["A"]["big"]], "s", color=ORANGE, ms=6, label="150 random numbers of 64, 128, 256, 512 bits")
    xx = np.array([3, 520])
    ax.plot(xx, xx / mu, "-", color="#555", lw=1, label=f"predicted: log₂ n / {mu:.3f}")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log", base=2)
    ax.set_xlabel("log₂ n")
    ax.set_ylabel("dropping words in the orbit of n")
    ax.set_title("(b) How many words a number has", loc="left")
    ax.legend(loc="upper left", frameon=False, fontsize=8.5)

    # (c) same circles of the factors, different circles of the products
    p, qs = example_for_figure()
    ax = fig.add_subplot(gs[1, 0])
    def ring(n, colour, lw, ls="-"):
        d = first_drop(n)[1]
        bx_, by_ = d / n - 1, d / n
        r = math.hypot(bx_, by_) / 2
        ax.plot(bx_ / 2 + r * np.cos(th), by_ / 2 + r * np.sin(th), color=colour, lw=lw, ls=ls)
        ax.plot([bx_], [by_], "o", color=colour, ms=5)
        return bx_, by_
    ring(p, INK, 1.6, "--")
    for q in qs:
        ring(q, GREY, 1.6, "--")
    for q, col in zip(qs, (BLUE, ORANGE, AQUA)):
        ring(p * q, col, 2.0)
    ax.plot([0], [0], "o", color=INK, ms=4)
    ax.plot([-0.5], [0.5], "s", color=INK, ms=5)
    ax.set_aspect("equal")
    ax.set_xlim(-1.0, 1.55)
    ax.set_ylim(-0.25, 1.08)
    ax.set_xlabel("(d − n) / n")
    ax.set_ylabel("d / n")
    ax.set_title("(c) The same circles in, three different circles out", loc="left")
    hs = [Line2D([], [], color=INK, lw=1.6, ls="--", label=f"p = {p}"),
          Line2D([], [], color=GREY, lw=1.6, ls="--", label="q = " + ", ".join(str(q) for q in qs) + " (one circle)")]
    hs += [Line2D([], [], color=col, lw=2, label=f"p × {q}") for q, col in zip(qs, (BLUE, ORANGE, AQUA))]
    ax.legend(handles=hs, loc="center right", frameon=False, fontsize=8.5)

    # (d) the dial: the same turn takes each q to p q
    ax = fig.add_subplot(gs[1, 1])
    DG = 16
    ang = lambda n: 2 * np.pi * log5(n, DG)[1] / 2 ** DG
    R_OUT, R_IN = 1.0, 0.72
    ax.plot(R_OUT * np.cos(th), R_OUT * np.sin(th), color="#c5ccd3", lw=1)
    ax.plot(R_IN * np.cos(th), R_IN * np.sin(th), color="#c5ccd3", lw=1)
    turn = ang(p)
    full = turn / (2 * np.pi)
    if turn > np.pi:
        turn -= 2 * np.pi                                # draw the short way round; it is the same turn
    for q, col in zip(qs, (BLUE, ORANGE, AQUA)):
        a0 = ang(q)
        a1 = ang(p * q)
        assert abs(((a1 - a0 - turn + np.pi) % (2 * np.pi)) - np.pi) < 1e-6
        tt = np.linspace(0, 1, 120)
        rr = R_OUT + (R_IN - R_OUT) * tt
        aa = a0 + turn * tt
        ax.plot(rr * np.sin(aa), rr * np.cos(aa), color=col, lw=1.3)
        ax.plot([R_OUT * np.sin(a0)], [R_OUT * np.cos(a0)], "o", mfc="white", mec=col, mew=1.8, ms=7)
        ax.plot([R_IN * np.sin(a1)], [R_IN * np.cos(a1)], "o", color=col, ms=7)
    ax.plot([R_IN * np.sin(turn)], [R_IN * np.cos(turn)], "D", color=INK, ms=6)
    ax.text(R_IN * np.sin(turn) * 0.8, R_IN * np.cos(turn) * 0.8, "p", fontsize=10, color="#333", ha="center", va="center")
    ax.plot([0, 0], [R_OUT, R_OUT + 0.06], color="#555", lw=1)
    ax.text(0, R_OUT + 0.09, "angle 0", fontsize=8.5, color="#333", ha="center")
    ax.text(-2.9, 0.55, "Outer ring: numbers that are 1 mod 4.\nInner ring: numbers that are 3 mod 4.", fontsize=8.5, color="#333", va="center")
    ax.text(-2.9, -0.35, f"Each q (hollow) is carried to p × q (filled)\nby the same turn: {full:.4f} of a circle\nclockwise, drawn here the short way round.\nThe three q are those of panel (c).", fontsize=8.5, color="#333", va="center")
    ax.set_aspect("equal")
    ax.set_xlim(-2.95, 1.25)
    ax.set_ylim(-1.2, 1.2)
    ax.axis("off")
    ax.set_title("(d) On the dial, multiplying by p is one fixed turn", loc="left")

    out = slib.RESULTS / "s13_two_factorisations.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"wrote {out}")
    return p, qs


def main():
    t0 = time.time()
    res = {}
    res["A"], nwords, mu = part_a()
    res["B"] = part_b()
    res["C"] = part_c()
    p, qs = figure(res, nwords, mu)
    res["figure_example"] = {"p": p, "q": qs, "classes_of_products": [len(first_drop(p * q)[0]) + sum(first_drop(p * q)[0]) for q in qs]}
    res["seconds"] = round(time.time() - t0, 1)
    slib.save_json("s13_two_factorisations", res)
    print(f"done in {res['seconds']} s")


if __name__ == "__main__":
    main()
