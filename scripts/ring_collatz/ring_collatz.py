"""Collatz maps in Z[i] and Z[omega], built from the ramified prime of each ring.

The rational map works because the ramified prime is 2 and the multiplier is 3: you
divide by 2 an expected 2 times per odd step, so the value is multiplied by 3 and
divided by 4. 3 < 4, so it contracts.

Each ring has its own ramified prime, so each has its own version:

  Z       pi = 2,      N(pi) = 2   residues mod pi: {0,1}      multiplier 3
  Z[i]    pi = 1+i,    N(pi) = 2   residues mod pi: {0,1}      multiplier 3 (N = 9)
  Z[w]    pi = 1-w,    N(pi) = 3   residues mod pi: {0,1,2}    multiplier 2 (N = 4)

In Z[w] the roles SWAP: 3 is the thing you divide by and 2 is the thing you multiply
by. The contraction test is  N(multiplier)  vs  N(pi)^E  where E = N(pi)/(N(pi)-1)
is the expected number of divisions per step.

  Z     : 3 vs 2^2   = 4      -> contracts   (this is why 3x+1 is the special one)
  Z[i]  : 9 vs 2^2   = 4      -> DIVERGES
  Z[w]  : 4 vs 3^1.5 = 5.196  -> contracts

Z[w] should therefore have a genuine Collatz analogue and Z[i] should not.
Test both.
"""

import math
from collections import Counter

# ---------------------------------------------------------------- Z[omega]
# element a + b*w,  w^2 = -1 - w.  N(a,b) = a^2 - ab + b^2.
# pi = 1 - w has norm 3;  Z[w]/pi = F_3  and  w = 1 (mod pi), so residue = (a+b) mod 3.
def n_w(z):
    a, b = z
    return a * a - a * b + b * b


def div_pi_w(z):
    """z / (1-w) = z*(2+w)/3, exact when (a+b) = 0 mod 3."""
    a, b = z
    return ((2 * a - b) // 3, (a + b) // 3)


def E_step(z):
    a, b = z
    r = (a + b) % 3
    if r == 0:
        return div_pi_w(z)
    if r == 1:
        return (2 * a + 1, 2 * b)      # 2z+1 : residue 1 -> 3 = 0
    return (2 * a - 1, 2 * b)          # 2z-1 : residue 2 -> 3 = 0


# ---------------------------------------------------------------- Z[i]
def n_i(z):
    a, b = z
    return a * a + b * b


def div_pi_i(z):
    """z / (1+i) = z*(1-i)/2, exact when a+b is even."""
    a, b = z
    return ((a + b) // 2, (b - a) // 2)


def G_step(z):
    a, b = z
    if (a + b) % 2 == 0:
        return div_pi_i(z)
    return (3 * a + 1, 3 * b)


# ---------------------------------------------------------------- orbits
def orbit(z, step, norm, cap=4000, ceiling=10**24):
    seen = {}
    path = []
    for t in range(cap):
        if z in seen:
            return "cycle", path[seen[z]:], t
        seen[z] = t
        path.append(z)
        z = step(z)
        if norm(z) > ceiling:
            return "diverged", path, t
    return "capped", path, cap


def canon_w(cyc):
    """canonical form of a cycle: rotate to the smallest-norm, smallest element."""
    i = min(range(len(cyc)), key=lambda j: (n_w(cyc[j]), cyc[j]))
    return tuple(cyc[i:] + cyc[:i])


print("=" * 74)
print("Z[omega]:  E(z) = z/(1-w) if z=0 mod pi,  2z+1 if z=1,  2z-1 if z=2")
print("=" * 74)
R = 26
cycles = Counter()
outcome = Counter()
for a in range(-R, R + 1):
    for b in range(-R, R + 1):
        if (a, b) == (0, 0):
            continue
        kind, path, t = orbit((a, b), E_step, n_w)
        outcome[kind] += 1
        if kind == "cycle":
            cycles[canon_w(path)] += 1
tot = sum(outcome.values())
print(f"  starts tested: {tot}   outcomes: {dict(outcome)}")
print(f"  distinct cycles found: {len(cycles)}")
print(f"\n  {'norm':>6}  {'len':>4}  {'basin':>7}   cycle")
for cyc, cnt in sorted(cycles.items(), key=lambda kv: (len(kv[0]), n_w(kv[0][0]))):
    els = "  ".join(f"{a}{'+' if b >= 0 else '-'}{abs(b)}w" for a, b in cyc)
    print(f"  {n_w(cyc[0]):>6}  {len(cyc):>4}  {cnt:>7}   {els}")

print("\n" + "=" * 74)
print("Z[i]:  G(z) = z/(1+i) if z=0 mod pi,  3z+1 otherwise")
print("=" * 74)
out2 = Counter()
cyc2 = Counter()
for a in range(-12, 13):
    for b in range(-12, 13):
        if (a, b) == (0, 0):
            continue
        kind, path, t = orbit((a, b), G_step, n_i, cap=900, ceiling=10**28)
        out2[kind] += 1
        if kind == "cycle":
            i = min(range(len(path)), key=lambda j: (n_i(path[j]), path[j]))
            cyc2[tuple(path[i:] + path[:i])] += 1
print(f"  starts tested: {sum(out2.values())}   outcomes: {dict(out2)}")
print(f"  distinct cycles: {len(cyc2)}")
for c, n in sorted(cyc2.items(), key=lambda kv: len(kv[0]))[:6]:
    print(f"    len {len(c):>2}  basin {n:>5}   {c[:6]}")

print("\n" + "=" * 74)
print("The contraction criterion,  N(multiplier)  vs  N(pi)^(N(pi)/(N(pi)-1))")
print("=" * 74)
print(f"  {'ring':>8} {'pi':>6} {'N(pi)':>6} {'mult':>6} {'N(mult)':>8} {'N(pi)^E':>9}  verdict")
for ring, pi, Npi, mult, Nm in [("Z", "2", 2, "3", 3), ("Z[i]", "1+i", 2, "3", 9), ("Z[w]", "1-w", 3, "2", 4)]:
    E = Npi / (Npi - 1)
    thr = Npi ** E
    print(f"  {ring:>8} {pi:>6} {Npi:>6} {mult:>6} {Nm:>8} {thr:>9.3f}  "
          f"{'CONTRACTS' if Nm < thr else 'DIVERGES'}")

# empirical drift
print("\n  empirical drift, mean change in log N per step:")
for name, step, norm, start in [("Z[w]", E_step, n_w, (5, 3)), ("Z[i]", G_step, n_i, (5, 2))]:
    z, tot_, cnt = start, 0.0, 0
    for _ in range(300):
        nz = step(z)
        if norm(nz) == 0 or norm(z) == 0:
            break
        tot_ += math.log(norm(nz) / norm(z))
        z = nz
        cnt += 1
        if norm(z) > 10**40:
            break
    print(f"    {name:>6}  {tot_/max(cnt,1):+.5f} per step over {cnt} steps")
