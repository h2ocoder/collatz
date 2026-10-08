"""Mirror screen: which dropping-orbit statistics can tell 3x+1 from 3x-1?

Any quantity that takes the same values for both maps is dead for the conjecture,
because 3x-1 has non-trivial positive cycles and 3x+1 is conjectured not to. So
before investing in a richer invariant, screen it.

Structure of the comparison (this is the whole point):
  along a fixed parity word w with s odd steps and k steps total,
      3x+1 :  d = m n + c
      3x-1 :  d = m n - c
  with the SAME m = 3^s/2^(k-s) and the SAME c = r(w) > 0.
The two maps differ only in the sign of c. So a statistic sees the difference
only if it depends on sign(c), not on |c| or c^2.

Part A  affine-determination control: which orbit statistics are exact affine
        functions of n within a subgroup (hence carry no information beyond
        (word, n))?
Part B  mirror screen: compute each statistic for both maps and report whether
        the distributions differ.
Part C  the threshold n* = c/(1-m): positive for +1, negative for -1. This is
        where the sign actually lives.
"""

import sys
from collections import Counter, defaultdict
from fractions import Fraction

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200000


def drop_orbit(n, sign):
    """Dropping orbit of n under x -> x/2 | 3x+sign. Returns list [n, ..., d] or None."""
    x, orb = n, [n]
    for _ in range(100000):
        x = x // 2 if x % 2 == 0 else 3 * x + sign
        orb.append(x)
        if x < n:
            return orb
        if x <= 0:
            return None
    return None


def stats(orb):
    """Candidate statistics of a dropping orbit."""
    n, d, k = orb[0], orb[-1], len(orb) - 1
    inner = orb[:-1]
    s = sum(1 for x in inner if x % 2 == 1)
    mx = max(orb)
    return {
        "k  dropping time": k,
        "s  odd steps": s,
        "d  destination": d,
        "d/n  ratio": round(d / n, 9),
        "sum  orbit sum": sum(orb),
        "max  orbit max": mx,
        "max/n  excursion": round(mx / n, 9),
        "argmax/k  peak position": round(orb.index(mx) / k, 9),
        "area  sum/(n k)": round(sum(orb) / (n * k), 9),
        "tv  total variation": sum(abs(orb[i + 1] - orb[i]) for i in range(k)),
        "runs  longest even run": max((len(r) for r in "".join("1" if x % 2 else "0" for x in inner).split("1")), default=0),
        "word  parity word": "".join("1" if x % 2 else "0" for x in inner),
    }


# ---------------------------------------------------------------- Part A
print("=" * 78)
print("PART A  Are orbit statistics affine in n within a subgroup?")
print("        (affine => determined by (word, n) => no new information)")
print("=" * 78)

groups = defaultdict(list)
for n in range(3, min(NMAX, 60000), 2):
    orb = drop_orbit(n, +1)
    if orb is None:
        continue
    st = stats(orb)
    groups[st["word  parity word"]].append((n, st))

affine_report = {}
NUMERIC = ["sum  orbit sum", "max  orbit max", "tv  total variation", "d  destination"]
for key in NUMERIC:
    exact, total = 0, 0
    for w, rows in groups.items():
        if len(rows) < 3:
            continue
        total += 1
        (n0, s0), (n1, s1) = rows[0], rows[1]
        if n1 == n0:
            continue
        slope = Fraction(s1[key] - s0[key], n1 - n0)
        inter = Fraction(s0[key]) - slope * n0
        if all(Fraction(st[key]) == slope * n + inter for n, st in rows):
            exact += 1
    affine_report[key] = (exact, total)
    verdict = "EXACTLY AFFINE in every subgroup" if exact == total else f"affine in {exact}/{total}"
    print(f"  {key:24s} {verdict}")

print("\n  Reading: these are all determined by (parity word, n). The dropping orbit")
print("  contains no information beyond its word and its starting value -- so 'orbit")
print("  sum', 'average height', 'peak' etc. are re-encodings, not new data.")

# ---------------------------------------------------------------- Part B
print("\n" + "=" * 78)
print("PART B  Mirror screen: does the statistic differ between 3x+1 and 3x-1?")
print("=" * 78)

both = []
for n in range(3, NMAX, 2):
    op, om = drop_orbit(n, +1), drop_orbit(n, -1)
    if op is None or om is None:
        continue
    both.append((n, stats(op), stats(om)))
print(f"  {len(both)} odd n < {NMAX} where both maps drop\n")

keys = list(both[0][1].keys())
print(f"  {'statistic':26s} {'identical':>10s} {'differs':>9s}  verdict")
for key in keys:
    same = sum(1 for _, a, b in both if a[key] == b[key])
    diff = len(both) - same
    if diff == 0:
        verdict = "BLIND  - cannot ever separate the maps"
    elif same == 0:
        verdict = "SEES   - always differs"
    else:
        verdict = f"partial - agrees {100*same/len(both):.1f}% of the time"
    print(f"  {key:26s} {same:10d} {diff:9d}  {verdict}")

# distribution-level check: same multiset of values?
print("\n  Distribution-level (do the two maps produce the same MULTISET of values?):")
for key in ["k  dropping time", "s  odd steps", "word  parity word", "max/n  excursion"]:
    ca = Counter(a[key] for _, a, _ in both)
    cb = Counter(b[key] for _, _, b in both)
    common = sum((ca & cb).values())
    print(f"    {key:26s} overlap {100*common/len(both):5.1f}%  "
          f"{'SAME distribution' if ca == cb else 'different distribution'}")

# ---------------------------------------------------------------- Part C
print("\n" + "=" * 78)
print("PART C  The threshold n* = c/(1-m): where the sign actually lives")
print("=" * 78)

rows = []
seen = set()
for n, a, b in both:
    w = a["word  parity word"]
    if w in seen:
        continue
    k, s = len(w), w.count("1")
    q, p = 2 ** (k - s), 3**s
    m = Fraction(p, q)
    c = Fraction(a["d  destination"]) - m * n           # 3x+1 intercept
    cm = Fraction(b["d  destination"]) - m * n          # 3x-1 intercept (same word?)
    if b["word  parity word"] != w:
        continue
    seen.add(w)
    rows.append((k, s, c, cm, c / (1 - m), cm / (1 - m)))

rows.sort()
print(f"  {len(rows)} parity words realised by BOTH maps at the same n\n")
print(f"  {'(k,s)':>9} {'c (3x+1)':>12} {'c (3x-1)':>12} {'n* (3x+1)':>12} {'n* (3x-1)':>12}")
for k, s, c, cm, ns, nsm in rows[:12]:
    print(f"  {str((k,s)):>9} {str(c):>12} {str(cm):>12} {float(ns):12.3f} {float(nsm):12.3f}")

pos_plus = sum(1 for *_, ns, nsm in rows if ns > 0)
pos_minus = sum(1 for *_, ns, nsm in rows if nsm > 0)
print(f"\n  thresholds n* > 0:   3x+1: {pos_plus}/{len(rows)}   3x-1: {pos_minus}/{len(rows)}")
print("""
  Reading: c > 0 for 3x+1 and c < 0 for 3x-1, with the same |c|. Since m < 1,
  the threshold n* = c/(1-m) is POSITIVE for 3x+1 and NEGATIVE for 3x-1.
  Membership in a class requires n > n*, so for 3x+1 that is a real constraint
  excluding small integers, and for 3x-1 it is vacuous. This is the one place
  in the whole framework where the sign of the +1 survives un-squared.""")
