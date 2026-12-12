"""S11. The climbing orbits of the carry-free twins of 5 and 7.

Open question 3 of the thread.  Over F2[x] the map is
    T(f) = f / x              if f(0) = 0,
    T(f) = (q f + 1) / x      if f(0) = 1,
with q = x^2 + 1 (the twin of 5) or q = x^2 + x + 1 (the twin of 7).  An odd
step raises the degree by 1, a halving lowers it by 1.  S3 found starts that
kept climbing and asked whether they truly diverge.

What the note proves, and this script checks by exact computation:

A  (both twins)  Let F = 1 / (x + q) as a power series.  The number of odd steps
   an orbit opens with is the number of low coefficients in which f agrees
   with F.  (The integer statement is: the number of opening odd steps of n is
   the power of 2 in n + 1, i.e. the agreement of n with -1.)

B  (twin of 5)  Let f_D = F cut after x^D, for D divisible by 3.  If
   D = (4^b - 1) 2^k, then after exactly D + 2^(k+1) steps the orbit of f_D
   stands at f_2D.  So it diverges, gaining 4^b - 1 in degree every 4^b + 1
   steps.  b = 1 is the orbit of x^3 + 1 (slope 3/5).

C  (twin of 5)  Census of all starts of small degree: cycle, joins the b = 1
   orbit, or neither within the cap.

D  (twin of 7)  c_j = (1 + x^(2^j)) / (1 + x)^2 lies on a cycle of length
   exactly 2^(j+1), for every j >= 1.  The climbing start x^6 + x^2 + x + 1 is
   followed for 300,000 steps; no closed form was found.

Polynomials are Python integers: bit i is the coefficient of x^i.

Run:  python scripts/s11_carry_free_twins.py      (under a minute)
"""
from __future__ import annotations

import random
import time
from collections import Counter

import slib
from slib import hstyle

plt = hstyle.plt
hstyle.apply()

Q5, Q7 = 0b101, 0b111
CAP = 20000                    # steps before a start is called unresolved
CENSUS_DEGREES = (10, 12)
LONG_STEPS = 300_000


def clmul(a: int, b: int) -> int:
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def T(f: int, q: int) -> int:
    return f >> 1 if not f & 1 else (clmul(f, q) ^ 1) >> 1


def T_sets(f: set, q: set) -> set:
    """The same map on sets of exponents: an independent implementation."""
    if 0 not in f:
        return {e - 1 for e in f}
    prod = set()
    for a in f:
        for b in q:
            prod ^= {a + b}
    prod ^= {0}
    return {e - 1 for e in prod}


def series_inverse(u: int, K: int) -> int:
    """1 / u modulo x^K over F2, for u with constant term 1."""
    inv = 1
    for i in range(1, K):
        if (clmul(inv, u) >> i) & 1:
            inv |= 1 << i
    return inv


def trunc5(D: int) -> int:
    """(1 + x^(D+1) + x^(D+2)) / (1 + x + x^2), for 3 | D."""
    num = 1 | (0b11 << (D + 1))
    a = num ^ (num << 1)                 # times (1 + x); then divide by 1 + x^3
    out = 0
    while a:
        low = a & -a
        out |= low
        a ^= low | (low << 3)
    return out


def is_trunc5(f: int) -> int:
    D = f.bit_length() - 1
    if D % 3:
        return 0
    return D if (f ^ (f << 1) ^ (f << 2)) == (1 | (0b11 << (D + 1))) else 0


# --------------------------------------------------------------------------- A
def part_a():
    print("A  the opening run of odd steps", flush=True)
    rng = random.Random(11)
    K = 80
    out = {}
    for name, q in (("twin of 5", Q5), ("twin of 7", Q7)):
        F = series_inverse(q ^ 0b10, K)          # x + q
        bad = 0
        hist = Counter()
        for _ in range(20000):
            f = rng.getrandbits(rng.randint(2, 60)) | 1
            run, g = 0, f
            while g & 1:
                g = T(g, q)
                run += 1
            agree = ((f ^ F) & -(f ^ F)).bit_length() - 1
            bad += run != agree
            hist[run] += 1
        print(f"   {name}: opening run = agreement with F in 20000 random odd starts, failures {bad}")
        assert bad == 0
        out[name] = {"failures": bad, "F_first_coefficients": [(F >> i) & 1 for i in range(12)]}
    # the two implementations of the map agree
    for q, qs in ((Q5, {0, 2}), (Q7, {0, 1, 2})):
        f = 0b1000111
        fs = {0, 1, 2, 6}
        for _ in range(400):
            f, fs = T(f, q), T_sets(fs, qs)
            assert f == sum(1 << e for e in fs)
    print("   bit implementation = set implementation along 400 steps for both twins")
    return out


# --------------------------------------------------------------------------- B
def part_b():
    print("B  the twin of 5: orbits that provably climb", flush=True)
    rows = []
    for b in (1, 2, 3, 4):
        n = 4 ** b - 1
        k = 0
        while (n << k) <= 40000:
            D = n << k
            f = trunc5(D)
            assert is_trunc5(f) == D and f.bit_length() - 1 == D
            pattern = [1] * (D + 1) + [0, 1] * ((1 << k) - 1) + [0]
            g = f
            for step, want in enumerate(pattern):
                assert (g & 1) == want, (b, k, step)
                g = T(g, Q5)
            assert g == trunc5(2 * D), (b, k)
            assert len(pattern) == D + (2 << k)
            rows.append({"b": b, "k": k, "D": D, "steps": len(pattern)})
            k += 1
        print(f"   b = {b} (n = {n}): f_D -> f_2D in D + 2^(k+1) steps, with the predicted parity pattern, for k = 0..{k - 1} (D up to {n << (k - 1)})")
    # other odd parts do not do this
    others = []
    for n in (9, 21, 27, 45):
        D = n
        g = trunc5(D)
        target = trunc5(2 * D)
        hit = False
        for _ in range(60 * D):
            g = T(g, Q5)
            if g == target:
                hit = True
                break
        others.append({"n": n, "reaches_f_2D_within_60D_steps": hit})
    print("   odd parts 9, 21, 27, 45 (not of the form 4^b - 1):", [(o["n"], o["reaches_f_2D_within_60D_steps"]) for o in others])
    # the orbit of x^3 + 1
    f = 0b1001
    degs = []
    marks = {}
    for t in range(0, 5 * 2 ** 13):
        if is_trunc5(f) and f & 1:
            D = f.bit_length() - 1
            if D % 3 == 0 and (D // 3) & (D // 3 - 1) == 0:
                marks[t] = D
        if t % 16 == 0:
            degs.append((t, f.bit_length() - 1))
        f = T(f, Q5)
    assert all(t == 5 * (D // 3) - 3 for t, D in marks.items()), marks
    print("   from x^3 + 1: f_D is reached at step 5 D / 3 - 3 for D = 3, 6, 12, ...,", max(marks.values()))
    return {"families": rows, "others": others, "x3_plus_1_marks": marks}, degs


# --------------------------------------------------------------------------- C
def fate5(f: int):
    seen = {}
    t = 0
    while t < CAP:
        if f in seen:
            return "cycle", t - seen[f]
        seen[f] = t
        if f & 1:
            D = is_trunc5(f)
            if D and (D // 3) & (D // 3 - 1) == 0:       # D = 3 * 2^k: on the orbit of x^3 + 1
                return "joins", t
        f = T(f, Q5)
        t += 1
    return "unresolved", 0


def fate7(f: int):
    seen = {}
    t = 0
    while t < CAP:
        if f in seen:
            return "cycle", t - seen[f]
        seen[f] = t
        f = T(f, Q7)
        t += 1
    return "unresolved", 0


def part_c():
    print("C  census of small starts", flush=True)
    out = {}
    for name, fate in (("twin of 5", fate5), ("twin of 7", fate7)):
        for maxdeg in CENSUS_DEGREES:
            c = Counter()
            cyc = Counter()
            worst = 0
            for f in range(1, 1 << (maxdeg + 1)):
                kind, val = fate(f)
                c[kind] += 1
                if kind == "cycle":
                    cyc[val] += 1
                elif kind == "joins":
                    worst = max(worst, val)
            tot = sum(c.values())
            out[f"{name}, degree <= {maxdeg}"] = {"starts": tot, **dict(c), "max_steps_to_join": worst,
                                                  "cycle_lengths": dict(sorted(cyc.items()))}
            print(f"   {name}, degree <= {maxdeg}: {tot} starts: {dict(c)}"
                  + (f"; longest wait before joining {worst} steps" if worst else ""))
            print("      cycle lengths:", dict(sorted(cyc.items())))
    return out


# --------------------------------------------------------------------------- D
def part_d():
    print("D  the twin of 7", flush=True)
    # Nichols's printed 8-cycle
    cyc = [0b101, 0b1101, 0b10001, 0b111011, 0b1010000, 0b101000, 0b10100, 0b1010]
    f = cyc[0]
    for want in cyc[1:] + cyc[:1]:
        f = T(f, Q7)
        assert f == want
    print("   the 8-cycle through x^2 + 1 printed by Nichols (2018) is reproduced")
    lengths = {}
    for j in range(1, 14):
        c = 0
        for i in range(0, 2 ** j, 2):
            c |= 1 << i                       # 1 + x^2 + ... + x^(2^j - 2)
        assert clmul(c, 0b101) == 1 | (1 << 2 ** j)
        f, t = c, 0
        pattern = []
        while True:
            pattern.append(f & 1)
            f = T(f, Q7)
            t += 1
            if f == c:
                break
            assert t <= 2 ** (j + 1)
        assert t == 2 ** (j + 1) and pattern == [1] * 2 ** j + [0] * 2 ** j
        lengths[j] = t
    print("   c_j = (1 + x^(2^j)) / (1 + x)^2 has period exactly 2^(j+1), 2^j odd steps then 2^j halvings, for j = 1..13")
    # the climber
    f = 0b1000111
    degs = []
    checkpoints = {}
    run = rec = 0
    records = []
    start_t = 0
    for t in range(LONG_STEPS + 1):
        if t % 64 == 0:
            degs.append((t, f.bit_length() - 1))
        if t in (1000, 10000, 60000, 100000, 200000, 300000):
            checkpoints[t] = f.bit_length() - 1
        if f & 1:
            if run == 0:
                start_t = t
            run += 1
        else:
            if run > rec:
                rec = run
                records.append((start_t, run))
            run = 0
        f = T(f, Q7)
    for t, d in checkpoints.items():
        print(f"   x^6 + x^2 + x + 1 after {t} steps: degree {d}, degree / steps = {d / t:.4f}")
    print("   record runs of odd steps (start step, length):", records)
    return {"cycle_lengths": lengths, "climber_checkpoints": checkpoints, "record_runs": records}, degs


def figure(degs5, degs7, res_c):
    BLUE, ORANGE, AQUA = hstyle.BLUE, hstyle.ORANGE, hstyle.AQUA
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    ax = axes[0]
    t5 = [t for t, _ in degs5]
    ax.plot(t5, [d for _, d in degs5], color=BLUE, lw=1.6, label="twin of 5 from x³ + 1 (proved)")
    ax.plot(t5, [0.6 * t for t in t5], color="#666", lw=0.8, ls="--")
    ax.text(t5[-1] * 0.52, 0.6 * t5[-1] * 0.62, "slope 3/5", fontsize=9, color="#444", rotation=33)
    t7 = [t for t, d in degs7 if t <= t5[-1]]
    ax.plot(t7, [d for t, d in degs7 if t <= t5[-1]], color=ORANGE, lw=1.6, label="twin of 7 from x⁶ + x² + x + 1 (open)")
    ax.set_xlabel("steps")
    ax.set_ylabel("degree")
    ax.set_title("(a) Two climbing orbits", loc="left")
    ax.legend(loc="upper left", frameon=False, fontsize=9)

    ax = axes[1]
    ax.plot([t for t, _ in degs7], [d / t if t else 0 for t, d in degs7], color=ORANGE, lw=1.4)
    ax.axhline(0.2, color="#666", lw=0.8, ls="--")
    ax.text(degs7[-1][0] * 0.98, 0.205, "1/5", ha="right", va="bottom", fontsize=9, color="#444")
    ax.set_ylim(0.15, 0.32)
    ax.set_xlabel("steps")
    ax.set_ylabel("degree / steps")
    ax.set_title("(b) Twin of 7: the climb per step", loc="left")

    ax = axes[2]
    keys = [k for k in res_c if k.endswith(f"<= {CENSUS_DEGREES[-1]}")]
    names = ["twin of 5", "twin of 7"]
    parts = [("cycle", "ends in a cycle", BLUE), ("joins", "joins the proved orbit", AQUA), ("unresolved", f"neither in {CAP:,} steps", ORANGE)]
    bottom = [0.0, 0.0]
    for key, label, colour in parts:
        vals = [100.0 * res_c[k].get(key, 0) / res_c[k]["starts"] for k in keys]
        bars = ax.bar(names, vals, bottom=bottom, color=colour, label=label, width=0.5, edgecolor="white", linewidth=2)
        for i, (b, v) in enumerate(zip(bars, vals)):
            if v >= 4:
                ax.text(b.get_x() + b.get_width() / 2, bottom[i] + v / 2, f"{v:.1f}%", ha="center", va="center", fontsize=9,
                        color="white" if colour == BLUE else "#191919")
        bottom = [x + v for x, v in zip(bottom, vals)]
    ax.set_ylabel(f"share of the starts of degree ≤ {CENSUS_DEGREES[-1]} (%)")
    ax.set_title("(c) What small starts do", loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1, frameon=False, fontsize=9)
    ax.grid(axis="x", visible=False)
    fig.tight_layout()
    out = slib.RESULTS / "s11_carry_free_twins.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    t0 = time.time()
    res = {"A": part_a()}
    res["B"], degs5 = part_b()
    res["D"], degs7 = part_d()
    res["C"] = part_c()
    figure(degs5, degs7, res["C"])
    res["seconds"] = round(time.time() - t0, 1)
    slib.save_json("s11_carry_free_twins", res)
    print(f"done in {res['seconds']} s")


if __name__ == "__main__":
    main()
