"""MH3 on both sides of the line: Z[sqrt(-2)] (MH3 holds) vs Z[omega] (MH3 fails).

Z[sqrt(-2)]:  pi = sqrt(-2), N = 2, q = 2 branches;  m = 1 + sqrt(-2), N(m) = 3
     rho_H = sqrt(3)/2 = 0.8660   MH1 ok    (q-1)^2 rho^2 = 0.750  MH3 OK
     E2(z) = z/pi            if a even
           = (m z + 1)/pi    if a odd

Z[omega]:     pi = 1 - omega, N = 3, q = 3 branches;  m = 2, N(m) = 4
     rho_H = 4/(3 sqrt3) = 0.7698  MH1 ok   (q-1)^2 rho^2 = 2.370  MH3 FAILS

If the MH3-failing map behaves just like the MH3-satisfying one, that is evidence
MH3 is an artifact of the archimedean method rather than a property of the dynamics.
"""

import math
from collections import Counter

# ---------------------------------------------------------------- Z[sqrt(-2)]
def n2(z):
    a, b = z
    return a * a + 2 * b * b


def mul2(z, w):
    a, b = z
    c, d = w
    return (a * c - 2 * b * d, a * d + b * c)


M2 = (1, 1)                       # 1 + sqrt(-2), norm 3


def step2(z):
    a, b = z
    if a % 2 == 0:
        return (b, -a // 2)       # z / sqrt(-2)
    w = mul2(M2, z)
    w = (w[0] + 1, w[1])
    assert w[0] % 2 == 0
    return (w[1], -w[0] // 2)


# ---------------------------------------------------------------- Z[omega]
def nw(z):
    a, b = z
    return a * a - a * b + b * b


def stepw(z):
    a, b = z
    r = (a + b) % 3
    if r == 1:
        a, b = 2 * a + 1, 2 * b
    elif r == 2:
        a, b = 2 * a - 1, 2 * b
    return ((2 * a - b) // 3, (a + b) // 3)


def census(step, norm, R, cap=6000, ceiling=10**30):
    out = Counter()
    cycles = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if (a, b) == (0, 0):
                continue
            z = (a, b)
            seen = {}
            path = []
            kind = "capped"
            for t in range(cap):
                if z in seen:
                    cyc = path[seen[z]:]
                    i = min(range(len(cyc)), key=lambda j: (norm(cyc[j]), cyc[j]))
                    cycles[tuple(cyc[i:] + cyc[:i])] += 1
                    kind = "cycle"
                    break
                seen[z] = t
                path.append(z)
                z = step(z)
                if norm(z) > ceiling:
                    kind = "diverged"
                    break
            out[kind] += 1
    return out, cycles


for label, step, norm, R, rho, mh3 in [
    ("Z[sqrt(-2)]  MH3 HOLDS", step2, n2, 40, math.sqrt(3) / 2, 0.75),
    ("Z[omega]     MH3 FAILS", stepw, nw, 40, 4 / (3 * math.sqrt(3)), 2.370),
]:
    out, cycles = census(step, norm, R)
    tot = sum(out.values())
    print(f"=== {label} ===")
    print(f"    rho_H = {rho:.5f}   (q-1)^2 rho_H^2 = {mh3:.3f}")
    print(f"    starts |a|,|b| <= {R}: {tot}   outcomes: {dict(out)}")
    print(f"    distinct cycles: {len(cycles)}")
    for cyc, cnt in sorted(cycles.items(), key=lambda kv: (len(kv[0]), norm(kv[0][0])))[:8]:
        els = "  ".join(str(e) for e in cyc[:6])
        print(f"      norm {norm(cyc[0]):>5}  len {len(cyc):>3}  basin {cnt:>6}   {els}{' ...' if len(cyc) > 6 else ''}")
    print()
