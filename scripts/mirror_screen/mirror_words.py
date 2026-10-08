"""Word-indexed mirror comparison of 3x+1 and 3x-1.

A dropping word is determined by n mod 2^B. For each odd residue we read off the
word and its affine data (m = 3^s/2^(k-s), intercept c, threshold n* = c/(q-p)),
for BOTH maps, and compare the two catalogues.

The claim under test: the two maps share identical word-indexed data except for
sign(c). If so, every "for all n" argument built from words, slopes, densities or
|intercepts| is mirror-blind, and the ONLY sign-aware handle is the threshold n*
(equivalently, which residues are excluded because they sit below it).
"""

import sys
from collections import Counter
from fractions import Fraction

B = int(sys.argv[1]) if len(sys.argv) > 1 else 16
BASE = 1 << B
OFF = BASE * 97  # push n large so the word is the generic one for its residue


def word_data(n, sign):
    x, s, k, word = n, 0, 0, []
    while True:
        if x % 2 == 0:
            x //= 2
            word.append(0)
        else:
            x = 3 * x + sign
            s += 1
            word.append(1)
        k += 1
        if x < n:
            return "".join(map(str, word)), k, s, x
        if k > 400 or x <= 0:
            return None


cat = {}
for sign in (+1, -1):
    d = {}
    for r in range(1, BASE, 2):
        res = word_data(r + OFF, sign)
        if res is None:
            continue
        w, k, s, dest = res
        q, p = 2 ** (k - s), 3**s
        c = dest * q - p * (r + OFF)          # exact integer intercept numerator
        d.setdefault(w, []).append((k, s, c, r % (2 ** (k - s))))
    cat[sign] = d

print(f"B = {B}: {BASE//2} odd residues\n")
for sign in (+1, -1):
    ws = cat[sign]
    print(f"  3x{sign:+d}: {len(ws)} distinct dropping words, "
          f"{sum(len(v) for v in ws.values())} residues classified")

wp, wm = set(cat[+1]), set(cat[-1])
print(f"\n  words in common: {len(wp & wm)}   only 3x+1: {len(wp - wm)}   only 3x-1: {len(wm - wp)}")

# Per shared word: same (k, s)?  same |c|?  opposite sign(c)?  which residue?
same_ks = same_absc = opp_sign = 0
rows = []
for w in sorted(wp & wm, key=lambda x: (len(x), x)):
    kp, sp, cp, rp = cat[+1][w][0]
    km, sm, cm, rm = cat[-1][w][0]
    if (kp, sp) == (km, sm):
        same_ks += 1
    if abs(cp) == abs(cm):
        same_absc += 1
    if cp > 0 > cm:
        opp_sign += 1
    q, p = 2 ** (kp - sp), 3**sp
    rows.append((kp, sp, cp, cm, Fraction(cp, q - p), Fraction(cm, q - p), rp, rm))

N = len(wp & wm)
print(f"  of those {N} shared words:")
print(f"    same (k, s):            {same_ks}/{N}")
print(f"    same |intercept|:       {same_absc}/{N}")
print(f"    intercept sign flipped: {opp_sign}/{N}")

print(f"\n  {'(k,s)':>8} {'c(+1)':>8} {'c(-1)':>8} {'n*(+1)':>10} {'n*(-1)':>10} {'rho(+1)':>8} {'rho(-1)':>8}")
for k, s, cp, cm, np_, nm_, rp, rm in rows[:14]:
    print(f"  {str((k,s)):>8} {cp:>8} {cm:>8} {float(np_):10.3f} {float(nm_):10.3f} {rp:>8} {rm:>8}")

pos_p = sum(1 for *_, np_, nm_, rp, rm in rows if np_ > 0)
pos_m = sum(1 for *_, np_, nm_, rp, rm in rows if nm_ > 0)
print(f"\n  thresholds n* > 0:  3x+1: {pos_p}/{N}    3x-1: {pos_m}/{N}")

# Are the residues negatives of one another mod q?
neg = sum(1 for k, s, cp, cm, np_, nm_, rp, rm in rows if (rp + rm) % (2 ** (k - s)) == 0)
print(f"  residues satisfying rho(+1) + rho(-1) = 0 (mod q): {neg}/{N}")

# Density comparison: identical multiset of (k, s) over residues?
dp = Counter((k, s) for v in cat[+1].values() for (k, s, c, r) in v)
dm = Counter((k, s) for v in cat[-1].values() for (k, s, c, r) in v)
print(f"\n  class-density multisets identical: {dp == dm}")
print(f"  {'(k,s)':>8} {'#res 3x+1':>11} {'#res 3x-1':>11}")
for ks in sorted(set(dp) | set(dm))[:9]:
    print(f"  {str(ks):>8} {dp.get(ks,0):>11} {dm.get(ks,0):>11}")

print("""
  READING
  If (k,s), |c| and the class densities all match while sign(c) flips, then every
  quantity built from words, slopes, densities or |intercepts| takes identical
  values on both maps and cannot separate them. The exceptions are the threshold
  n* = c/(q-p) -- positive for 3x+1, negative for 3x-1 -- and the residue rho.
  Those are the only two sign-aware handles in the entire framework.""")
