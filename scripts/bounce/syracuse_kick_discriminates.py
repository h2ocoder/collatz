"""Verifier for probe 'syracuse-rotation': does the log-circle 'rigid rotation + kick'
framing carry any Collatz-specific content?

Two decisive checks (odd n < 10^6 unless stated):

1. The identity  x' = x + log2(a) + log2(1 + b/(a n))  (mod 1),  x = log2 n mod 1,
   holds for EVERY map n -> (a n + b)/2^{v2(a n + b)}, because the 2^k factor is an
   integer shift of log2 and drops out mod 1.  We check it for 3n+1 (conjecturally
   convergent), 3n-1 (= 3n+1 on negatives; three known cycles) and 5n+1 (conjecturally
   divergent).  If the identity is verified to float64 precision in all three, the
   framing cannot distinguish convergent from divergent rules ('must fail for -1' test).

2. 'All Collatz content is radial' is only meaningful if the radial step
   k = v2(3n+1) is driven by the radial coordinate r = floor(log2 n) (or by the circle
   coordinate x).  We measure the conditional distribution of k given r (dyadic block)
   and given x (20 bins): if P(k=j | r) = P(k=j | x) = 2^-j for all r, x, then k is
   independent of both coordinates -- it is a function of the 2-adic digits of n, not of
   (r, x), and the decomposition is NOT a skew product over the rotation.

3. Cycle identity: for any cycle of n -> (3n+1)/2^k with L odd steps and K total
   halvings,  sum of kicks = K - L*log2(3)  exactly.  Check on the trivial cycle {1}
   and on the 3n-1 cycles {5,7} and {17,...}: this is the classical cycle equation
   (Steiner 1977 / Eliahou 1993 / Simons-de Weger), i.e. the 'kick' sum is the known
   2^K - 3^L obstruction, not a new object.
"""
import math
import numpy as np

N = 10**6
n = np.arange(1, N, 2, dtype=np.int64)
nf = n.astype(float)


def syr(a, b, n):
    t = a * n + b
    k = np.zeros_like(n)
    while True:
        even = (t & 1) == 0
        if not even.any():
            break
        t[even] >>= 1
        k[even] += 1
    return t, k


print("=== 1. identity check for three rules (odd n < 1e6) ===")
for a, b, name in [(3, 1, "3n+1"), (3, -1, "3n-1"), (5, 1, "5n+1")]:
    S, k = syr(a, b, n)
    x = np.log2(nf) % 1.0
    xp = np.log2(S.astype(float)) % 1.0
    meas = (xp - x - math.log2(a)) % 1.0
    pred = np.log2(1.0 + b / (a * nf))
    # compare mod 1 (the kick for 3n-1 at n=1 is log2(2/3) = -0.585, beyond half a turn,
    # so a centred representative would differ by exactly 1 -- a wrap artifact, not a failure)
    d = ((meas - pred + 0.5) % 1.0) - 0.5
    err = np.max(np.abs(d))
    print("  %-5s  max|meas-pred| mod 1 = %.2e   predicted kick sign: all %s (|kick|>1/2 at %d n)   mean k = %.5f   drift log2(S/n) = %.5f (theory %.5f)"
          % (name, err, "positive" if (pred > 0).all() else ("negative" if (pred < 0).all() else "mixed"),
             int((np.abs(pred) > 0.5).sum()), k.mean(), np.log2(S.astype(float) / nf).mean(), math.log2(a) - 2))
print("  -> identity holds for all three; sign of kick = sign of b.  5n+1 has a positive one-sided kick too.")

print("\n=== 2. is k = v2(3n+1) a function of the radial / circle coordinate? ===")
S, k = syr(3, 1, n)
r = np.floor(np.log2(nf)).astype(int)
x = np.log2(nf) % 1.0
print("  P(k=j | r) for dyadic blocks r = 10..19, j = 1..4 (theory 2^-j):")
for rr in range(10, 20):
    sel = r == rr
    row = [(k[sel] == j).mean() for j in range(1, 5)]
    print("    r=%2d  n=%6d  " % (rr, sel.sum()) + "  ".join("%.4f" % v for v in row))
print("  P(k=j | x in bin) for 20 bins of x = log2 n mod 1, j = 1..3 (n >= 2^10):")
sel0 = nf >= 1024
maxdev = 0.0
for bi in range(20):
    sel = sel0 & (x >= bi / 20) & (x < (bi + 1) / 20)
    row = [(k[sel] == j).mean() for j in range(1, 4)]
    maxdev = max(maxdev, max(abs(row[j] - 2.0 ** -(j + 1)) for j in range(3)))
print("    max |P(k=j|x-bin) - 2^-j| over 20 bins, j=1..3: %.2e  (binomial sd ~ %.1e)"
      % (maxdev, math.sqrt(0.25 / (sel0.sum() / 20))))
# mutual information between k and r, and between k and x-bin (in bits)
def mi(a, b):
    ja = np.unique(a, return_inverse=True)[1]; jb = np.unique(b, return_inverse=True)[1]
    joint = np.zeros((ja.max() + 1, jb.max() + 1)); np.add.at(joint, (ja, jb), 1); joint /= joint.sum()
    pa = joint.sum(1, keepdims=True); pb = joint.sum(0, keepdims=True)
    nz = joint > 0
    return float((joint[nz] * np.log2(joint[nz] / (pa @ pb)[nz])).sum())
kk = np.minimum(k, 8)
xb = np.minimum((x * 20).astype(int), 19)
print("  mutual information I(k; r) = %.2e bits, I(k; x-bin) = %.2e bits  (H(k) = %.3f bits; finite-sample floor ~ %.1e)"
      % (mi(kk[sel0], r[sel0]), mi(kk[sel0], xb[sel0]), -(np.bincount(kk)/len(kk))[1:] @ np.log2((np.bincount(kk)/len(kk))[1:]),
         (8 * 20) / (2 * math.log(2) * sel0.sum())))
# by contrast k IS determined by n mod 2^j:
print("  k is determined by n mod 2^(k+1):  v2(3n+1) = j  <=>  n = (2^j - 1)/3 mod 2^(j+1) (j even) or (2^(j+1)-1)/3 ... ; check:")
for j in range(1, 6):
    sel = k == j
    res = np.unique(n[sel] % 2 ** (j + 1))
    print("    k=%d: n mod 2^%d takes %d value(s): %s" % (j, j + 1, len(res), res[:4]))

print("\n=== 3. cycle identity: sum of kicks = K - L*log2(3) ===")
def cyc(a, b, start):
    seq = [start]; K = 0
    while True:
        t = a * seq[-1] + b; kk = 0
        while t % 2 == 0: t //= 2; kk += 1
        K += kk
        if t == start: break
        seq.append(t)
    return seq, K
for a, b, s in [(3, 1, 1), (3, -1, 5), (3, -1, 17)]:
    seq, K = cyc(a, b, s)
    L = len(seq)
    kick = sum(math.log2(1 + b / (a * m)) for m in seq)
    print("  %s cycle %s: L=%d, K=%d, sum kicks = %.12f, K - L log2 3 = %.12f, diff = %.1e"
          % ("3n+1" if b > 0 else "3n-1", seq if L < 8 else str(seq[:3]) + "...", L, K, kick, K - L * math.log2(3), kick - (K - L * math.log2(3))))
print("  -> the kick sum over a cycle is log2(2^K / 3^L): the classical cycle equation.")
