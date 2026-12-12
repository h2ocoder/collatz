"""S10. Addresses: roads, houses, and the two logarithms of a number.

A question from the author, after S7: the odd powers of a prime fill a set of
residue classes evenly, so the classes look like addresses.  Is that a map of
the primes, and does the factorisation of n then give a constructive handle on
the dropping problem?

The script makes the picture exact and tests what it implies.

A  The address of an odd number n >= 3.
     district  a = v2(n + 1)             (how many odd steps the orbit opens with)
     road      the dropping word w, i.e. the residue class r_w mod 2^e
     house     t, with n = r_w + 2^e t   (a road is a linear polynomial in t)
   The drop sends house t of the road to house t of a paired road at 3:
   destination = d_w + 3^s t.  Checked against the repo's dropping_time,
   dropping_destination and stopping_signature (Paper 2's time, page, offset).

B  The primes on the roads.  Every road has primes, in order of house number.
   Counted for all roads with at most S_GRID odd steps.

C  The 2-adic logarithm.  Every odd n is  sign * 5^lam  for one sign and one
   2-adic integer lam.  Multiplying numbers adds (sign, lam).  On the sheet
   n = 3 mod 4 the district is 2 + v2(lam).  The odd powers of p are the points
   k * lam(p): equally spaced.

D  A composite from its factors.  The class of p q is decided by the addresses
   of p and q; how much do the classes of p and q alone say about it?

E  The step in these coordinates.  Multiplying by 3 is a slide; adding 1 is not.
   Measured: how many digits of lam are needed to know the next address.

Run:  python scripts/s10_addresses.py      (about 40 seconds)
"""
from __future__ import annotations

import math
import sys
import time
from collections import Counter, defaultdict

import numpy as np

import slib
from slib import hstyle

plt = hstyle.plt
hstyle.apply()

sys.path.insert(0, str(slib.ROOT.parent.parent))

S_GRID = 9            # roads with at most this many odd steps
HOUSES = 200          # houses per road looked at in part B
J = 40                # digits of the 2-adic logarithm kept
P_MAX = 4000          # primes below this are multiplied in pairs in part D


def v2(x: int) -> int:
    return (x & -x).bit_length() - 1


def drop_word(n: int) -> tuple:
    x, w = n, []
    while True:
        w.append(x & 1)
        x = slib.terras(x)
        if x < n:
            return tuple(w)


def address(n: int) -> dict:
    """District, road and house of an odd n >= 3, and where the drop lands."""
    w = drop_word(n)
    wd = slib.word_data(w)
    e, s, r = wd["e"], wd["s"], wd["r"]
    t = (n - r) >> e
    assert r + (t << e) == n
    d0 = (3 ** s * r + wd["c"]) >> e
    return {"n": n, "district": v2(n + 1), "class": e + s, "e": e, "s": s, "road": r,
            "house": t, "dest_road": d0, "dest": d0 + 3 ** s * t, "word": w}


def log5(n: int, digits: int = J):
    """(sign, lam): n = sign * 5^lam modulo 2^(digits + 2), lam modulo 2^digits."""
    M = 1 << (digits + 2)
    sign = 1 if n % 4 == 1 else -1
    x = (n * sign) % M
    lam, g = 0, 5
    for i in range(digits):
        if (x >> (i + 2)) & 1:
            lam |= 1 << i
            x = x * pow(g, -1, M) % M
        g = g * g % M
    assert x == 1
    return sign, lam


def exp5(sign: int, lam: int, digits: int = J) -> int:
    M = 1 << (digits + 2)
    return (sign * pow(5, lam, M)) % M


def sieve(n: int) -> np.ndarray:
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def entropy(counter) -> float:
    tot = sum(counter.values())
    return -sum(c / tot * math.log2(c / tot) for c in counter.values() if c)


def mutual_information(xs, ys) -> float:
    return entropy(Counter(xs)) + entropy(Counter(ys)) - entropy(Counter(zip(xs, ys)))


# --------------------------------------------------------------------------- A
def part_a():
    print("A  the address of an odd number", flush=True)
    from collatz import dropping, stopping

    checked = 0
    for n in range(3, 20001, 2):
        ad = address(n)
        assert ad["class"] == dropping.dropping_time(n)
        assert ad["dest"] == dropping.dropping_destination(n)
        assert ad["district"] == min(i for i, b in enumerate(ad["word"]) if b == 0)
        checked += 1
    print(f"   {checked} odd numbers below 20001: class and destination agree with the repo library")

    # Paper 2's signature (time, page, offset): page = house + 1, offset = rank of the road in its class
    roads_by_class = defaultdict(list)
    for w in slib.dropping_words(6):
        if w[0] == 1:
            wd = slib.word_data(w)
            roads_by_class[wd["e"] + wd["s"]].append(wd["r"])
    sig_checked = 0
    for k, rs in roads_by_class.items():
        rs.sort()
    for n in range(3, 1500, 2):
        ad = address(n)
        k = ad["class"]
        if k not in roads_by_class or k > 13:
            continue
        sig = stopping.stopping_signature(n)
        # the library counts pages from 1; on the road 1 mod 4 house 0 is the number 1, which is in no class
        page = ad["house"] + (0 if ad["road"] == 1 else 1)
        assert sig == (k, page, roads_by_class[k].index(ad["road"])), (n, sig, ad)
        sig_checked += 1
    print(f"   {sig_checked} numbers: (class, house + 1, rank of the road) equals stopping_signature (time, page, offset)"
          " (on the road 1 mod 4 the page is the house: its house 0 is the number 1)")

    examples = [address(p) for p in (3, 7, 11, 23, 27, 31, 47, 71, 104723)]
    for ad in examples:
        print("   n = %d: district %d, class %d, road %d mod 2^%d, house %d -> %d = %d + 3^%d * %d"
              % (ad["n"], ad["district"], ad["class"], ad["road"], ad["e"], ad["house"], ad["dest"],
                 ad["dest_road"], ad["s"], ad["house"]))
    return {"checked_library": checked, "checked_signature": sig_checked,
            "examples": [{k: (list(v) if isinstance(v, tuple) else v) for k, v in ad.items()} for ad in examples]}


# --------------------------------------------------------------------------- B
def roads_upto(s_max: int):
    out = []
    for w in slib.dropping_words(s_max):
        if w[0] == 1:
            wd = slib.word_data(w)
            district = w.index(0)
            out.append({"word": w, "e": wd["e"], "s": wd["s"], "r": wd["r"], "c": wd["c"],
                        "class": wd["e"] + wd["s"], "district": district,
                        "d0": (3 ** wd["s"] * wd["r"] + wd["c"]) >> wd["e"]})
    out.sort(key=lambda R: (R["district"], R["class"], R["r"]))
    return out


def part_b():
    print("B  the primes on the roads", flush=True)
    roads = roads_upto(S_GRID)
    e_max = max(R["e"] for R in roads)
    top = (1 << e_max) * HOUSES
    is_p = sieve(top)
    n_by_s = Counter(R["s"] for R in roads)
    print("   roads by number of odd steps:", dict(sorted(n_by_s.items())), "total", len(roads))

    grid = np.zeros((HOUSES, len(roads)), dtype=np.int8)      # 1 prime, 2 multiple of 3, 0 other
    per_road = []
    for j, R in enumerate(roads):
        ns = R["r"] + (np.arange(HOUSES, dtype=np.int64) << R["e"])
        pr = is_p[ns]
        grid[:, j] = np.where(pr, 1, np.where(ns % 3 == 0, 2, 0))
        # the drop keeps the house number, on the paired road at 3
        for t in (0, 1, 7):
            n = int(ns[t])
            if n >= 3:
                assert address(n)["dest"] == R["d0"] + 3 ** R["s"] * t
        per_road.append(int(pr.sum()))
    # equal shares within one modulus (Dirichlet, prime number theorem for progressions)
    by_e = defaultdict(list)
    for R, c in zip(roads, per_road):
        by_e[R["e"]].append(c)
    table = []
    for e in sorted(by_e):
        cs = by_e[e]
        # expected number of primes among r + 2^e t, t < HOUSES: sum of 2 / ln(n)
        ns = (1 << e) * (np.arange(HOUSES) + 0.5)
        expect = float(np.sum(2.0 / np.log(ns)))
        table.append({"e": e, "roads": len(cs), "min": min(cs), "mean": float(np.mean(cs)), "max": max(cs),
                      "expected": expect})
        print("   modulus 2^%-2d: %3d roads, primes among the first %d houses: min %d, mean %.1f, max %d  (2/ln n predicts %.1f)"
              % (e, len(cs), HOUSES, min(cs), np.mean(cs), max(cs), expect))
    assert min(per_road) > 0
    # the first prime houses on the first few roads
    first = []
    for R in roads[:8] + [R for R in roads if R["r"] in (27, 703 % (1 << 13))][:1]:
        ns = R["r"] + (np.arange(HOUSES, dtype=np.int64) << R["e"])
        ts = [int(t) for t in np.nonzero(is_p[ns])[0][:8]]
        first.append({"road": R["r"], "e": R["e"], "s": R["s"], "class": R["class"], "district": R["district"],
                      "d0": R["d0"], "prime_houses": ts, "primes": [int(ns[t]) for t in ts]})
        print("   road %d + 2^%d t (district %d, class %d) -> %d + 3^%d t: prime houses t = %s"
              % (R["r"], R["e"], R["district"], R["class"], R["d0"], R["s"], ts))
    return roads, grid, {"roads": len(roads), "by_odd_steps": dict(sorted(n_by_s.items())), "houses": HOUSES,
                         "per_modulus": table, "first_prime_houses": first,
                         "share_of_cells_prime": float((grid == 1).mean()),
                         "share_of_cells_multiple_of_3": float((grid == 2).mean())}


# --------------------------------------------------------------------------- C
def part_c():
    print("C  the 2-adic logarithm", flush=True)
    rng = np.random.default_rng(10)
    # 1. it is a logarithm: products add
    fails = 0
    for _ in range(20000):
        m = int(rng.integers(1, 1 << 40)) * 2 + 1
        n = int(rng.integers(1, 1 << 40)) * 2 + 1
        sm, lm = log5(m)
        sn, ln = log5(n)
        sp, lp = log5(m * n)
        fails += not (sp == sm * sn and lp == (lm + ln) % (1 << J))
        assert exp5(sm, lm) == m % (1 << (J + 2))
    print(f"   20000 random pairs: log(mn) = log(m) + log(n), failures {fails}")
    assert fails == 0
    # 2. the district is the distance of lam from 0
    bad = 0
    for n in range(3, 200001, 4):                     # n = 3 mod 4
        s, lam = log5(n)
        assert s == -1
        bad += v2(n + 1) != 2 + v2(lam)
    for n in range(5, 200001, 4):                     # n = 1 mod 4
        s, lam = log5(n)
        assert s == 1 and v2(n + 1) == 1
        bad += v2(n - 1) != 2 + v2(lam)
    print(f"   all odd n below 200001: v2(n + 1) = 2 + v2(lam) on the sheet 3 mod 4, v2(n - 1) = 2 + v2(lam) on the sheet 1 mod 4, failures {bad}")
    assert bad == 0
    # 3. powers are multiples
    pf = 0
    for p in (3, 7, 11, 23, 31, 47, 127, 104723):
        s, lam = log5(p)
        for k in range(1, 400, 2):
            sk, lk = log5(pow(p, k, 1 << (J + 2)))
            pf += not (sk == s and lk == (k * lam) % (1 << J))
    print(f"   8 primes, odd k < 400: log(p^k) = k log(p), failures {pf}")
    assert pf == 0
    # 4. the district of a product
    tie = diff = wrong = 0
    for p in range(3, 2000, 4):                       # 3 mod 4
        for q in range(5, 2000, 4):                   # 1 mod 4
            a, b = v2(p + 1), v2(q - 1)
            got = v2(p * q + 1)
            if a != b:
                diff += 1
                wrong += got != min(a, b)
            else:
                tie += 1
                wrong += not got > a
    both = sum(1 for p in range(3, 600, 4) for q in range(3, 600, 4) if address(p * q)["class"] != 3)
    print(f"   district of pq (p = 3, q = 1 mod 4): min(v2(p+1), v2(q-1)) in {diff} cases, larger in the {tie} ties, exceptions {wrong}")
    print(f"   p, q both 3 mod 4: pq has class 3 always (exceptions {both})")
    assert wrong == 0 and both == 0
    table = {str(p): {"sign": log5(p)[0], "lam_mod_2^16": log5(p)[1] % (1 << 16), "v2_lam": v2(log5(p)[1]),
                      "district": v2(p + 1)} for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 127)}
    for p, row in table.items():
        print("   %4s = %s 5^lam, lam = %5d mod 2^16, v2(lam) = %d" % (p, "+" if row["sign"] == 1 else "-", row["lam_mod_2^16"], row["v2_lam"]))
    return {"pairs_checked": 20000, "district_rule_cases": diff, "district_rule_ties": tie, "logs": table}


# --------------------------------------------------------------------------- D
def part_d():
    print("D  a composite from its factors", flush=True)
    is_p = sieve(P_MAX)
    primes = [int(p) for p in np.nonzero(is_p)[0] if p > 2]
    cls = {p: address(p)["class"] for p in primes}
    plus = [p for p in primes if p % 4 == 1]
    minus = [p for p in primes if p % 4 == 3]
    # products on the sheet 3 mod 4: one factor from each sheet
    X_cls, X_dist, X_lam, Y = [], [], [], []
    e_needed = []
    for p in minus:
        ap, bp = cls[p], v2(p + 1)
        for q in plus:
            ad = address(p * q)
            Y.append(ad["class"])
            X_cls.append((ap, cls[q]))
            X_dist.append((bp, v2(q - 1)))
            e_needed.append(ad["e"])
    N = len(Y)
    H = entropy(Counter(Y))
    mi_cls = mutual_information(X_cls, Y)
    mi_dist = mutual_information(X_dist, Y)
    rng = np.random.default_rng(4)
    Ysh = list(Y)
    base_cls, base_dist = [], []
    for _ in range(20):
        rng.shuffle(Ysh)
        base_cls.append(mutual_information(X_cls, Ysh))
        base_dist.append(mutual_information(X_dist, Ysh))
    b_cls, b_dist = float(np.mean(base_cls)), float(np.mean(base_dist))
    # the address of the product is known exactly from the addresses of the factors, to as many digits as wanted
    exact = 0
    for p in minus[:60]:
        sp, lp = log5(p)
        for q in plus[:60]:
            sq, lq = log5(q)
            n = exp5(sp * sq, (lp + lq) % (1 << J))                   # p q modulo 2^(J+2), from the logs alone
            big = n + (1 << (J + 2)) * 5                               # any number with those low digits
            ad = address(p * q)
            if ad["e"] <= J + 2:
                exact += address(big)["class"] == ad["class"] and address(big)["road"] == ad["road"]
            else:
                exact += 1
    assert exact == 3600
    print(f"   {len(minus)} primes 3 mod 4 times {len(plus)} primes 1 mod 4 below {P_MAX}: {N} products")
    print(f"   entropy of the class of pq: {H:.3f} bits")
    print(f"   information in (class of p, class of q): {mi_cls:.3f} bits, of which {b_cls:.3f} is small-sample bias (shuffled)")
    print(f"   information in (v2(p+1), v2(q-1)):        {mi_dist:.3f} bits, bias {b_dist:.3f}")
    print(f"   from the two logarithms: the road of pq recovered in {exact} of 3600 cases")
    print(f"   digits of each factor needed (= halvings of pq's word): median {int(np.median(e_needed))}, 90% below {int(np.percentile(e_needed, 90))}, max {max(e_needed)}")
    # a product of two primes that are both 1 mod 4 or both 3 mod 4 is 1 mod 4: class 3
    same = sum(1 for i, p in enumerate(minus[:200]) for q in minus[i:200] if address(p * q)["class"] != 3)
    assert same == 0
    return {"primes_minus": len(minus), "primes_plus": len(plus), "products": N, "entropy_class_pq": H,
            "mi_classes": mi_cls, "mi_classes_shuffled": b_cls, "mi_districts": mi_dist,
            "mi_districts_shuffled": b_dist, "exact_from_logs": exact,
            "digits_needed_median": int(np.median(e_needed)), "digits_needed_p90": int(np.percentile(e_needed, 90)),
            "digits_needed_max": max(e_needed)}


# --------------------------------------------------------------------------- E
def part_e():
    print("E  the step in log coordinates", flush=True)
    D = 12                                            # digits shown
    # multiplying by 3: lam -> lam + lam(3), sign flips.  A slide.
    s3, l3 = log5(3)
    slide = 0
    for n in range(3, 40001, 2):
        s, lam = log5(n)
        s2, lam2 = log5(3 * n)
        slide += not (s2 == s * s3 and lam2 == (lam + l3) % (1 << J))
    assert slide == 0
    print(f"   n -> 3n is (sign, lam) -> (-sign, lam + {l3 % (1 << 16)} mod 2^16): checked for all odd n below 40001")
    # adding 1 to n = 3 mod 4: n + 1 = 2^a m.  How many digits of lam(n) fix the first D digits of lam(m)?
    need = Counter()
    rng = np.random.default_rng(3)
    for _ in range(4000):
        n = int(rng.integers(1, 1 << 50)) * 4 + 3
        a = v2(n + 1)
        m = (n + 1) >> a
        target = (log5(m)[0], log5(m)[1] % (1 << D))
        _, lam = log5(n, 60)
        # least number of digits of lam that already determines the target
        for digits in range(1, 60):
            lo = lam % (1 << digits)
            n1 = exp5(-1, lo, 60)                       # the number with those digits and zeros above
            n2 = exp5(-1, lo + (1 << digits), 60)       # ... and with the next digit flipped
            ok = True
            for cand in (n1, n2):
                if v2(cand + 1) != a:
                    ok = False
                    break
                mc = (cand + 1) >> a
                sc, lc = log5(mc % (1 << 40) | 1, 30)
                if (sc, lc % (1 << D)) != target:
                    ok = False
                    break
            if ok:
                need[digits - (D + a - 1)] += 1
                break
    print("   digits of lam(n) needed to know the sign and %d digits of lam((n+1)/2^a), minus (%d + a - 1): %s"
          % (D, D, dict(sorted(need.items()))))
    # the same map in the chart N = n + 1: N even -> 3N/2, N odd -> (N + 1)/2
    for n in range(1, 20001):
        N = n + 1
        assert slib.terras(n) + 1 == (3 * N // 2 if N % 2 == 0 else (N + 1) // 2)
    print("   in the chart N = n + 1 the map is N -> 3N/2 (N even), (N + 1)/2 (N odd): checked for n up to 20000")
    # addresses on no road: the cycles among the negative integers never satisfy 2^e > 3^s
    no_road = {}
    for z in (-1, -5, -17):
        x, e, s, dropped = z, 0, 0, False
        for _ in range(3000):
            if x & 1:
                x, s = (3 * x + 1) // 2, s + 1
            else:
                x //= 2
            e += 1
            if 3 ** s < 2 ** e:
                dropped = True
                break
        no_road[str(z)] = not dropped
        assert not dropped
    print("   -1, -5 and -17 are on no road: 3^s > 2^e along 3000 steps of each")
    # scatter data for the figure: lam(n) against lam of the odd part of n + 1, district 2, 10 digits
    xs, ys = [], []
    for lam in range(1, 1 << 11, 2):                   # district 2: lam odd
        n = exp5(-1, lam, 40)
        m = (n + 1) >> 2
        if m % 2 == 0:
            continue
        sm, lm = log5(m % (1 << 40), 30)
        xs.append(lam)
        ys.append((lm % (1 << 10), sm))
    return {"lam3_mod_2^16": l3 % (1 << 16), "digits_needed_offset": dict(sorted(need.items())),
            "digits_shown": D, "on_no_road": no_road}, (xs, ys)


# ------------------------------------------------------------------------ figure
def figure(roads, grid, res_d, scatter):
    BLUE, ORANGE, AQUA = hstyle.BLUE, hstyle.ORANGE, hstyle.AQUA
    fig = plt.figure(figsize=(13.5, 11.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1.0], hspace=0.36, wspace=0.3)

    # (a) the street grid
    ax = fig.add_subplot(gs[0, :])
    show = [j for j, R in enumerate(roads) if R["s"] <= 8]
    T = 100
    sub = grid[:T][:, show]
    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#ffffff", BLUE, "#dcdcdc"])
    ax.imshow(sub, aspect="auto", origin="lower", cmap=cmap, vmin=0, vmax=2, interpolation="nearest",
              extent=(-0.5, len(show) - 0.5, -0.5, T - 0.5))
    # district brackets
    dist = [roads[j]["district"] for j in show]
    start = 0
    for i in range(1, len(dist) + 1):
        if i == len(dist) or dist[i] != dist[start]:
            ax.plot([start - 0.4, i - 0.6], [T + 1.5, T + 1.5], color="#444", lw=1.5, clip_on=False)
            if i - start >= 4:
                ax.text((start + i - 1) / 2, T + 3.5, f"district {dist[start]}", ha="center", va="bottom", fontsize=9)
            start = i
    ax.set_ylim(-0.5, T + 0.5)
    ax.set_xlabel(f"roads: the {len(show)} dropping words with at most 8 odd steps, grouped by district, then by class")
    ax.set_ylabel("house number t")
    ax.set_title("(a) Primes at their addresses: road r + 2^e t, house t", loc="left", pad=28)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=BLUE, label="prime"), Patch(color="#dcdcdc", label="multiple of 3"),
                       Patch(facecolor="#ffffff", edgecolor="#999", label="other composite")],
              loc="upper right", bbox_to_anchor=(1.0, 1.22), ncol=3, frameon=False, fontsize=9)
    ax.grid(False)

    # (b) the powers of 3 are equally spaced in the logarithm: a regular star
    sub_gs = gs[1, 0].subgridspec(1, 2, wspace=0.05)
    s, lam = log5(3)
    D = 5
    M = 1 << D
    ks = np.arange(1, 2 * M, 2)
    pos_log = [(((int(k) * lam) % (2 * M)) - 1) // 2 for k in ks]        # district 2 = lam odd
    pos_bin = []
    for k in ks:
        n = pow(3, int(k), 1 << (D + 3))                                # 3 mod 8
        pos_bin.append(int(format((n - 3) >> 3, f"0{D}b")[::-1], 2))    # ordered by low digits first
    assert sorted(pos_log) == list(range(M)) and sorted(pos_bin) == list(range(M))
    for col, (pos, colour, name) in enumerate(((pos_log, BLUE, "ordered by logarithm"),
                                               (pos_bin, ORANGE, "ordered by binary digits"))):
        ax = fig.add_subplot(sub_gs[0, col])
        ang = 2 * np.pi * (np.array(pos + pos[:1]) / M)
        ax.plot(np.sin(ang), np.cos(ang), "-", color=colour, lw=1.0)
        ax.plot(np.sin(ang[:-1]), np.cos(ang[:-1]), "o", color=colour, ms=3.5)
        ax.plot(np.sin(ang[0]), np.cos(ang[0]), "o", color="#191919", ms=5)
        ax.text(1.24 * np.sin(ang[0]), 1.24 * np.cos(ang[0]), "3", ha="center", va="center", fontsize=9)
        ax.set_aspect("equal")
        ax.set_xlim(-1.25, 1.25)
        ax.set_ylim(-1.25, 1.25)
        ax.axis("off")
        ax.text(0, -1.38, name, ha="center", va="top", fontsize=9, color="#444")
        if col == 0:
            ax.set_title("(b) The route 3, 3³, 3⁵, … in district 2", loc="left")
    fig.text(0.125, 0.125, f"The {M} blocks of district 2 on a circle.\nA line joins each power to the next one.",
             fontsize=8.5, color="#444", va="top")

    # (c) multiplying by 3 slides the logarithm; adding 1 does not
    ax = fig.add_subplot(gs[1, 1])
    xs, ys = scatter
    xv = np.array(xs)
    yv = np.array([y for y, _ in ys])
    ax.plot((xv - 1) // 2, yv, ".", ms=2.5, color=ORANGE, label="n → odd part of n + 1")
    l3 = log5(3)[1]
    lam_all = np.arange(1, 1 << 11, 2)
    ax.plot((lam_all - 1) // 2, (lam_all + l3) % (1 << 10), ".", ms=2.5, color=BLUE, label="n → 3n")
    ax.set_xlabel("logarithm of n (district 2, 10 digits)")
    ax.set_ylabel("logarithm of the result (10 digits)")
    ax.set_title("(c) Coarse view: × 3 slides, + 1 scatters", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False, fontsize=9, markerscale=4)

    # (d) what the factors say about the product
    ax = fig.add_subplot(gs[1, 2])
    H = res_d["entropy_class_pq"]
    vals = [res_d["mi_classes"] - res_d["mi_classes_shuffled"], res_d["mi_districts"] - res_d["mi_districts_shuffled"], H]
    labels = ["classes of\np and q", "districts of\np and q", "logarithms of\np and q"]
    bars = ax.bar(labels, vals, color=BLUE, width=0.55)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.05, f"{abs(v):.2f}", ha="center", va="bottom", fontsize=10)
    ax.axhline(H, color="#666", lw=1, ls="--")
    ax.text(-0.38, H + 0.05, f"all there is to know: {H:.2f} bits", fontsize=9, color="#444", va="bottom")
    ax.set_ylim(0, H * 1.25)
    ax.set_ylabel("bits known about the class of pq")
    ax.set_title("(d) Knowing a product from its factors", loc="left")
    ax.grid(axis="x", visible=False)

    out = slib.RESULTS / "s10_addresses.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    t0 = time.time()
    res = {}
    res["A"] = part_a()
    roads, grid, res["B"] = part_b()
    res["C"] = part_c()
    res["D"] = part_d()
    res["E"], scatter = part_e()
    figure(roads, grid, res["D"], scatter)
    res["seconds"] = round(time.time() - t0, 1)
    slib.save_json("s10_addresses", res)
    print(f"done in {res['seconds']} s")


if __name__ == "__main__":
    main()
