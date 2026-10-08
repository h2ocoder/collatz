"""verify_item6_satake.py -- skeptical re-verification of item6_satake_check.py (Langlands loop, 2026-10-03).

Claim under test (build agent "langlands-lit"):
    e^{2 pi i theta6(p)} = conj chi_2(p) exactly, chi_m(p) = (p/|p|)^{6m}; theta6 is (+-) the Satake angle of the
    chi_2 CM form (LMFDB 3.13.b.a), twice that of the chi_1 form (3.7.b.a); the m-th Weyl sum of theta6 is the
    Hecke sum of chi_{2m}; theta6 encodes arg p mod 30 deg and sees only even-index characters.

What item6_satake_check.py actually did: compared the cached T against {-12 arg z / 2 pi} -- but the cache
hex_prime_angles_4000000.npz was BUILT by hex_prime_angles.theta6_from_rep, which is that same formula
((-12 arctan2)/2pi mod 1), so "max error 0.0" is a tautology, not an independent check.  Its docstring also
asserted "the npz stores the conjugate representative, so T = {+12 arg z/2pi}", which its own output refuted.

Independent checks here (nothing read from the build agent's output):
 A. representative convention of the cache vs hecke_bias.rep (pure-Python double loop) on a sample; wedge of arg z.
 B. the identity as complex numbers: e^{2 pi i T} vs conj((z/|z|)^12) and vs (z/|z|)^12, using
    hecke_bias.theta6 (cmath.phase(conj z / z), a different formula) on a sample and np.angle(conj z / z) on all.
 C. Satake angles from LMFDB a_p (external data, lmfdb_3_7_b_a.json / lmfdb_3_13_b_a.json, exact-integer check of
    a_p = 2 Re pi^{6m} first): phi^(2)_p = arccos(a_p / 2p^6) vs 2 pi min(T, 1-T); phi^(1)_p = arccos(a_p / 2p^3)
    vs the folded 2 pi T / 2.
 D. Weyl sums with ONE representative vs over BOTH conjugate prime ideals; W_m = conj S_{2m} (reps) and
    W_m = S_{2m}/(2N) real (ideals); sector artifact of S_odd (reps) vs -2i/(pi k); cross-correlation of the
    theta6 modes with chi_k, k = 1..8 (even-only).
 E. README definition of chi_k (line ~540) to judge the "index correction".
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/langlands_loop/verify_item6_satake.py
"""
import sys, os, math, cmath, json, re
import numpy as np

ROOT = "C:/repos/collatz"
sys.path.insert(0, ROOT + "/scripts/eisenstein_rules")
from hecke_bias import rep, theta6 as theta6_hb  # noqa: E402

W = complex(-0.5, math.sqrt(3) / 2)
d = np.load(ROOT + "/scripts/bounce/hex_prime_angles_4000000.npz")
P, T, A, B = d["P"].astype(np.int64), d["T"], d["A"].astype(np.int64), d["B"].astype(np.int64)
N = len(P)
z = A.astype(float) + B.astype(float) * W
assert np.all(A * A - A * B + B * B == P)
print(f"cache: N = {N} split primes, max p = {P.max()}")

# ---------------------------------------------------------------- A. representative convention
print("\nA. representative convention")
print(f"   A >= 0 and -A <= B <= A for all: {bool(np.all((A >= 0) & (-A <= B) & (B <= A)))}")
argz = np.angle(z)
print(f"   arg z range (deg): [{np.degrees(argz.min()):.4f}, {np.degrees(argz.max()):.4f}]  (expected within [-30, 0])")
rng = np.random.default_rng(7)
idx = np.concatenate([np.arange(min(1500, N)), rng.choice(np.arange(N // 2, N), 8, replace=False)])
mism = [(int(P[i]), (int(A[i]), int(B[i])), rep(int(P[i]))) for i in idx if rep(int(P[i])) != (int(A[i]), int(B[i]))]
print(f"   hecke_bias.rep(p) == cached (A, B) on {len(idx)} primes (incl. 8 with p > {P[N // 2]}): mismatches = {len(mism)} {mism[:3]}")
t_hb = np.array([theta6_hb((int(A[i]), int(B[i]))) for i in idx])
e = np.abs(t_hb - T[idx]) % 1.0; e = np.minimum(e, 1 - e)
print(f"   hecke_bias.theta6 (cmath.phase(conj z/z)) vs cached T on the sample: max circ. diff = {e.max():.2e}")
print("   => the cache uses the SAME representative and the SAME theta6 as hecke_bias; the 'conjugate representative'")
print("      remark in item6's docstring/claim is wrong (harmless for the identity, which is stated per representative).")

# ---------------------------------------------------------------- B. the identity, as complex numbers
print("\nB. e^{2 pi i theta6} vs chi_2 and conj chi_2  (chi_m(z) = (z/|z|)^{6m})")
u = z / np.abs(z)
chi1, chi2 = u ** 6, u ** 12
E = np.exp(2j * np.pi * T)
print(f"   all N:   max |e^(2 pi i T) - conj(chi_2)| = {np.abs(E - np.conj(chi2)).max():.2e}")
print(f"            max |e^(2 pi i T) -      chi_2 | = {np.abs(E - chi2).max():.2e}   (plus sign fails)")
print(f"            max |e^(2 pi i T) - conj(chi_1)| = {np.abs(E - np.conj(chi1)).max():.2e}   (chi_1 is not it)")
T_vec = (6 * np.angle(np.conj(z) / z) / (2 * np.pi)) % 1.0        # hecke_bias formula, vectorised
e = np.abs(T_vec - T) % 1.0; e = np.minimum(e, 1 - e)
print(f"   {{6 arg(conj z / z)/2pi}} (hecke_bias formula) vs cached T, all N: max circ. diff = {e.max():.2e}")
Ehb = np.exp(2j * np.pi * t_hb)
print(f"   sample via pure-Python hecke_bias.theta6: max |e^(2 pi i theta6) - conj chi_2| = {np.abs(Ehb - np.conj(chi2[idx])).max():.2e}")
# algebra: e^{6 i arg(zbar/z)} = (zbar/z)^6 = zbar^12/|z|^12 = conj((z/|z|)^12)  -- exact, no mod ambiguity.

# ---------------------------------------------------------------- C. Satake angles from LMFDB a_p
print("\nC. Satake angles of the CM newforms from LMFDB a_p (external data)")
def emul(x, y):
    a, b = x; c, d_ = y
    return (a * c - b * d_, a * d_ + b * c - b * d_)          # w^2 = -1 - w
def epow(x, k):
    r = (1, 0)
    while k:
        if k & 1: r = emul(r, x)
        x = emul(x, x); k >>= 1
    return r
def two_re(x): return 2 * x[0] - x[1]                          # 2 Re(a + b w) = 2a - b
for m, fn in ((1, "lmfdb_3_7_b_a.json"), (2, "lmfdb_3_13_b_a.json")):
    rec = json.load(open(f"{ROOT}/scripts/bounce/langlands_loop/{fn}"))["data"][0]
    tr = rec["traces"]; k = rec["weight"]
    print(f"   {rec['label']}: level {rec['level']}, weight {k}, dim {rec['dim']}, is_cm {rec['is_cm']} by {rec['cm_discs']}, traces n <= {len(tr)}")
    assert k == 6 * m + 1 and rec["level"] == 3 and rec["dim"] == 1 and rec["is_cm"] and rec["cm_discs"] == [-3]
    sel = np.nonzero(P <= len(tr))[0]
    bad = 0; phis = []
    for i in sel:
        p = int(P[i]); ap = two_re(epow((int(A[i]), int(B[i])), 6 * m))
        if ap != tr[p - 1]: bad += 1
        lam = tr[p - 1] / (2 * p ** (3 * m))                   # normalised eigenvalue, |lam| <= 1 (Deligne)
        phis.append(math.acos(max(-1.0, min(1.0, lam))))       # Satake angle in [0, pi]
    phis = np.array(phis)
    print(f"      exact a_p = 2 Re pi^{6*m} vs LMFDB trace, {len(sel)} split primes: mismatches = {bad}")
    fold = 2 * np.pi * np.minimum(T[sel], 1 - T[sel])          # 2 pi * min(theta6, 1 - theta6) in [0, pi]
    if m == 2:
        print(f"      max |2 pi min(T,1-T) - phi_p(3.13.b.a)| = {np.abs(fold - phis).max():.2e}   -> theta6 = +-(Satake angle of chi_2 form)/2pi mod 1")
    else:
        fold1 = np.abs(((2 * phis + np.pi) % (2 * np.pi)) - np.pi)   # 2 phi_p folded into [0, pi]
        print(f"      max |2 pi min(T,1-T) - fold(2 phi_p(3.7.b.a))| = {np.abs(fold - fold1).max():.2e}   -> 2 pi theta6 = -+2 phi_p mod 2pi (twice the chi_1 angle)")
        # the 2:1 loss: phi_p and pi - phi_p give the same theta6-fold
        print(f"      phi_p(3.7.b.a) in (pi/2, pi] for {np.mean(phis > np.pi / 2):.3f} of these primes -- information theta6 cannot see")

# ---------------------------------------------------------------- D. Weyl sums, one rep vs both conjugate ideals
print("\nD. Weyl / Hecke sums")
for m in (1, 2, 3):
    Wm = np.exp(2j * np.pi * m * T).mean()
    S2m = (u ** (12 * m)).mean()
    Sm = (u ** (6 * m)).mean()
    # over both conjugate ideals (2N ideals): e^{2 pi i m theta6} takes values e^{+-...}
    Wm_id = (np.exp(2j * np.pi * m * T).sum() + np.exp(-2j * np.pi * m * T).sum()) / (2 * N)
    S2m_id = ((u ** (12 * m)).sum() + (np.conj(u) ** (12 * m)).sum()) / (2 * N)
    print(f"   m={m}: reps  W_m = {Wm:+.5f}  conj S_2m = {np.conj(S2m):+.5f}  |diff| = {abs(Wm - np.conj(S2m)):.1e} ;  S_m = {Sm:+.5f}")
    print(f"         ideals (2N): W_m = {Wm_id:+.5f}  S_2m/(2N) = {S2m_id:+.5f}  (real; = Re of the rep sums)")
print("   sector artifact of the odd rep-sums: arg z in [-30, 0] deg => 6k arg z in [-k pi, 0]; mean e^{i phi} over it = ")
for k in (1, 3, 5):
    pred = (1 - cmath.exp(-1j * k * math.pi)) / (1j * k * math.pi)
    Sk = (u ** (6 * k)).mean(); Sk_id = ((u ** (6 * k)).sum() + (np.conj(u) ** (6 * k)).sum()) / (2 * N)
    print(f"      k={k}: predicted {pred:+.5f}  measured S_k(reps) = {Sk:+.5f}  ; over ideals S_k/(2N) = {Sk_id:+.5f} (no artifact)")
print("   cross-correlation |<e^{2 pi i m T}, chi_k>| over primes, k = 1..8 (1 at k = 2m by identity; otherwise a Weyl-type sum):")
for m in (1, 2):
    row = [abs(np.mean(np.exp(2j * np.pi * m * T) * (u ** (6 * k)))) for k in range(1, 9)]
    print(f"      m={m}: " + "  ".join(f"k{k}:{v:.4f}" for k, v in zip(range(1, 9), row)))

# ---------------------------------------------------------------- E. README definition of chi_k
print("\nE. README convention")
txt = open(ROOT + "/scripts/eisenstein_rules/README.md", encoding="utf-8").read().splitlines()
for i, line in enumerate(txt, 1):
    if re.search(r"χ_k\(z\) = \(z/\|z\|\)\^\{6k\}|zeros of L\(s, χ_m\)", line):
        print(f"   L{i}: {line.strip()[:150]}")
print("   Under the README's own chi_k = (z/|z|)^{6k}, W_m = N^-1 sum e^{2 pi i m theta6} = conj S_{2m}: the Finite-N section's")
print("   'L(s, chi_m)' is an index slip for 'L(s, chi_{2m})' -- already noted in hecke_explicit_formula.py and hex_prime_waves.py docstrings.")
