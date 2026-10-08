"""verify_dropping-class-symmetry_0.py -- independent verifier for ITEM 4 sections (a), (a2), (a3), (a4)
of dropping_symmetry.py (noble-polyhedra investigation, 2026-10-03).

Written by a skeptical verifier; shares NO code with dropping_symmetry.py.

Checks (all exact integer arithmetic, pure Python unless noted):
 V1  sigma(n) (uncompressed-map stopping time), number of odd steps, destination and the length-sigma
     parity vector for every 2 <= n <= 2^20, by a plain per-n loop.
 V2  set of sigma values <= 21 that occur; compare with OEIS A122437 (fetched 2026-10-03:
     1,3,6,8,11,13,16,19,21,...).
 V3  per class k: the set of odd-step counts (must be a single s); m = k - s; the residue set of members mod
     2^m; two-way test sigma(n) = k <=> n mod 2^m in that set over all n <= 2^20; its size vs OEIS A100982
     (fetched 2026-10-03, offset 1: 1,1,2,3,7,12,30,85,...,794919136728 for s = 1..32).
 V4  the same residue set recomputed WITHOUT running orbits to a drop: r in [0,2^m) is counted iff the
     coefficient 3^{#odd}/2^j of its first j T-steps (parities determined by r mod 2^m) first goes below 1
     at j = m  (Terras coefficient stopping time tau).  Equality of the data residue set with this set on
     n <= 2^20 is exactly 'sigma = tau on that range'.
 V5  the length-k parity vectors of members: number of distinct ones, each with s ones; the lift to
     mod 2^k: number of residues and two-way test.
 V6  repo library collatz.core.stopping_time / stopping_destination and collatz.dropping.orbital_oddity
     against V1 on ALL 2 <= n <= 2^17 and 50000 random n <= 2^20.
 V7  N(s) by Zarubin's recursion (OEIS A100982 Theorem 1, a formula independent of word enumeration) for
     s <= 64, compared with OEIS data (s <= 32) and with dropping_symmetry.json 'N_dp' (s <= 64).
Outputs: verify_dropping-class-symmetry_0.log / .json in this directory.
"""
import json
import math
import os
import random
import sys
import time

sys.path.insert(0, "C:/repos/collatz")

OUT = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(OUT, "verify_dropping-class-symmetry_0.log"), "w", encoding="utf-8")


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.write(s + "\n")
    LOG.flush()


OEIS_A122437 = [1, 3, 6, 8, 11, 13, 16, 19, 21, 24, 26, 29, 32, 34, 37, 39, 42, 44, 47, 50]
OEIS_A100982 = [1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045, 17637, 51033, 108950, 312455,
                663535, 1900470, 5936673, 13472296, 39993895, 87986917, 257978502,
                820236724, 1899474678, 5723030586, 12809477536, 38036848410, 84141805077,
                248369601964, 794919136728]  # a(1..32), offset 1 = number of odd steps s

NMAX = 2 ** 20
t0 = time.time()
# ---------------- V1
sig = [0] * (NMAX + 1)
odd = [0] * (NMAX + 1)
dst = [0] * (NMAX + 1)
pv = [0] * (NMAX + 1)  # parity vector bits, bit i = parity of i-th iterate (i = 0..sigma-1)
for n in range(2, NMAX + 1):
    x, j, o, bits = n, 0, 0, 0
    while True:
        if x & 1:
            bits |= 1 << j
            o += 1
            x = 3 * x + 1
        else:
            x >>= 1
        j += 1
        if x < n:
            break
    sig[n], odd[n], dst[n], pv[n] = j, o, x, bits
log("V1 sigma etc computed for 2..2^20 in %.1fs; max sigma = %d" % (time.time() - t0, max(sig)))

# ---------------- V2
present = sorted({sig[n] for n in range(2, NMAX + 1) if sig[n] <= 21})
log("V2 sigma values <= 21 occurring on 2..2^20:", present)
log("   equals OEIS A122437 terms <= 21:", present == [a for a in OEIS_A122437 if a <= 21])
res = {"present_le_21": present, "classes": {}}


# ---------------- V3 / V4 / V5
def tau_residues(m):
    """r in [0, 2^m) whose Terras coefficient stopping time (T-map) equals m."""
    out = []
    for r in range(2 ** m):
        x, o, t = r, 0, None
        for j in range(1, m + 1):
            if x & 1:
                o += 1
                x = (3 * x + 1) // 2
            else:
                x //= 2
            if 3 ** o < 2 ** j:
                t = j
                break
        if t == m:
            out.append(r)
    return out


allok = True
for k in present:
    mem = [n for n in range(2, NMAX + 1) if sig[n] == k]
    svals = sorted({odd[n] for n in mem})
    assert len(svals) == 1, (k, svals)
    s = svals[0]
    m = k - s
    R = sorted({n % 2 ** m for n in mem})
    Rset = set(R)
    fwd = sum(1 for n in range(2, NMAX + 1) if (n % 2 ** m in Rset) and sig[n] != k)
    Rtau = tau_residues(m) if s > 0 else [0]
    if s == 0:  # tau for even n is 1 (one halving): residue 0 mod 2
        Rtau = [r for r in range(2 ** m) if r % 2 == 0]
    oeis = OEIS_A100982[s - 1] if s >= 1 else None
    pvs = {pv[n] for n in mem}
    ones_ok = all(bin(v).count("1") == s for v in pvs)
    # lift of R to mod 2^k (built from R, NOT from data: for k >= 21 > log2 NMAX the data cannot realise every
    # residue mod 2^k, so the lifted count N*2^s is arithmetic, and the mod-2^k test is implied by the mod-2^m one)
    L = sorted({r + j * 2 ** m for r in R for j in range(2 ** s)})
    Lset = set(L)
    realised = len({n % 2 ** k for n in mem})
    lift_fwd = sum(1 for n in range(2, NMAX + 1) if ((n % 2 ** k) in Lset) != (sig[n] == k))
    ok = (fwd == 0 and R == Rtau and (oeis is None or len(R) == oeis) and len(pvs) == len(R) and ones_ok
          and len(L) == len(R) * 2 ** s and lift_fwd == 0)
    allok &= ok
    log("k=%2d s=%d m=%2d members=%7d |R|=%3d OEIS=%s  R==tau-residues:%s  backward-exceptions=%d  distinct parity vectors=%d"
        " ones==s:%s  |lift mod 2^k|=%d (=N*2^s:%s; realised by n<=2^20: %d) lift-exceptions(two-way)=%d  OK=%s"
        % (k, s, m, len(mem), len(R), oeis, R == Rtau, fwd, len(pvs), ones_ok, len(L), len(L) == len(R) * 2 ** s, realised, lift_fwd, ok))
    res["classes"][k] = dict(s=s, m=m, members=len(mem), N=len(R), oeis=oeis, R_equals_tau=R == Rtau, backward_exceptions=fwd,
                             distinct_parity_vectors=len(pvs), ones_equal_s=ones_ok, lift_size=len(L), lift_realised=realised, lift_exceptions=lift_fwd, ok=ok)
log("V3-V5 all classes OK:", allok)

# ---------------- V6
from collatz.core import stopping_destination, stopping_time  # noqa: E402
from collatz.dropping import orbital_oddity  # noqa: E402

random.seed(31337)
sample = list(range(2, 2 ** 17 + 1)) + [random.randint(2 ** 17 + 1, NMAX) for _ in range(50000)]
bad = [n for n in sample if (stopping_time(n), stopping_destination(n), orbital_oddity(n)) != (sig[n], dst[n], odd[n])]
log("V6 repo library vs V1 on all n <= 2^17 + 50000 random n <= 2^20: mismatches =", len(bad), bad[:10])
res["library_mismatches"] = len(bad)

# ---------------- V7
alpha = math.log(3) / math.log(2)


def fl(x_num):  # floor(j*log2 3) exactly: largest e with 2^e <= 3^j
    return (3 ** x_num).bit_length() - 1


a = {1: 1}
for kk in range(1, 64):
    tot = 0
    for mm in range(1, kk + 1):
        tot += (-1) ** (mm - 1) * math.comb(fl(kk - mm + 1) + mm - 1, mm) * a[kk - mm + 1]
    a[kk + 1] = tot
zar = [a[i] for i in range(1, 65)]
log("V7 Zarubin recursion == OEIS A100982 for s=1..32:", zar[:32] == OEIS_A100982)
with open(os.path.join(OUT, "dropping_symmetry.json"), encoding="utf-8") as f:
    J = json.load(f)
Ndp = J.get("N_dp")
log("   dropping_symmetry.json N_dp[1..64] == Zarubin:", Ndp is not None and [int(x) for x in Ndp[1:65]] == zar,
    " N_dp[0] =", Ndp[0] if Ndp else None)
pow2 = [s for s in range(1, 65) if zar[s - 1] & (zar[s - 1] - 1) == 0]
log("   s in 1..64 with N(s) a power of 2:", pow2, "  N(64) =", zar[63])
res["zarubin_equals_oeis_32"] = zar[:32] == OEIS_A100982
res["N_dp_json_equals_zarubin_64"] = Ndp is not None and [int(x) for x in Ndp[1:65]] == zar
res["pow2_s"] = pow2
json.dump(res, open(os.path.join(OUT, "verify_dropping-class-symmetry_0.json"), "w"), indent=1)
from collatz.dropping import _dropping_modulus_count  # noqa: E402
from collatz.stopping import stopping_modulus_for_class  # noqa: E402
rm = {k: (res["classes"][k]["N"], stopping_modulus_for_class(k), _dropping_modulus_count(k)) for k in present}
log("V8 repo modulus heuristics with DEFAULT limits, (N, stopping_modulus_for_class, _dropping_modulus_count):", rm)
res["repo_modulus_default"] = rm
json.dump(res, open(os.path.join(OUT, "verify_dropping-class-symmetry_0.json"), "w"), indent=1)
log("done in %.1fs" % (time.time() - t0))
