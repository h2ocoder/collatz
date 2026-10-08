"""
item6_satake_check.py -- which Hecke character / CM newform does theta6 instantiate?
(Langlands-loop item 6, literature classification; this is the only computation in that item.)

Checks, on the cached split primes <= 4e6 (scripts/bounce/hex_prime_angles_4000000.npz, fields P, T, A, B):

1. theta6 is the Satake angle of the chi_2 CM form, not chi_1.
   With chi_m(p) = (p/|p|)^{6m} = e^{6 i m arg p} (trivial on the six units), the code definition
   theta6 = {6 * arg(pbar/p) / 2pi} = {-12 arg(p) / 2pi} gives e^{2 pi i theta6} = conj(chi_2(p)).
   The npz stores the conjugate representative, so there T = {+12 arg(z)/2pi}; both signs are checked.
   Consequence: the Weyl sum W_m = N^{-1} sum_p e^{2 pi i m theta6(p)} equals conj(S_{2m}),
   S_k = N^{-1} sum_p chi_k(p); the m-th Fourier mode of a test function c(theta6) is tied to
   L(s, chi_{2m}), and theta6 sees only the even-index characters (arg p mod 30 degrees).

2. The chi_1 CM newform is LMFDB 3.7.b.a (weight 7, level 3, nebentypus chi_{-3}, CM by Q(sqrt-3)),
   whose a_p = psi(p) + psi(pbar) = 2 Re(pi^6) for split p (pi a generator of p). LMFDB lists
   a_7 = -286, a_13 = 506, a_19 = -10582. STATE.md item 1 calls this form "level 27"; the
   unramified infinity-type-z^6 character of Z[w] gives level |D_K| * N(conductor) = 3 * 1 = 3.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/langlands_loop/item6_satake_check.py
"""
import numpy as np

W = complex(-0.5, 3 ** 0.5 / 2)  # w = e^{2 pi i / 3}

d = np.load("scripts/bounce/hex_prime_angles_4000000.npz")
P, T, A, B = d["P"], d["T"], d["A"], d["B"]
z = A + B * W
assert np.all(np.rint(np.abs(z) ** 2).astype(np.int64) == P), "A + B w is not a representative of p"
arg = np.angle(z)
N = len(P)
print(f"cached split primes: N = {N}, p <= {P.max()}")

# 1. theta6 vs +-12 arg(p) / 2pi  (mod 1)
plus = (12 * arg / (2 * np.pi)) % 1.0
minus = (-12 * arg / (2 * np.pi)) % 1.0
def circ(a, b):
    e = np.abs(a - b) % 1.0
    return np.minimum(e, 1 - e)
dp, dm = circ(T, plus), circ(T, minus)
print(f"max |T - {{+12 arg z/2pi}}| = {dp.max():.2e}   max |T - {{-12 arg z/2pi}}| = {dm.max():.2e}")
print(f"primes matching + sign to 1e-9: {(dp < 1e-9).sum()}, - sign: {(dm < 1e-9).sum()}")
six = (6 * arg / (2 * np.pi)) % 1.0
print(f"for comparison, max |T - {{6 arg z/2pi}}| (the chi_1 angle) = {circ(T, six).max():.3f}  (not an identity)")

# Weyl sums of theta6 vs Hecke character sums S_k = N^-1 sum chi_k(p), chi_k = e^{6 i k arg p}
for m in (1, 2, 3):
    Wm = np.exp(2j * np.pi * m * T).mean()
    S = {k: np.exp(6j * k * arg).mean() for k in (m, 2 * m)}
    print(f"m={m}: W_m = {Wm:.5f}   S_{2*m} = {S[2*m]:.5f}   conj(S_{2*m}) = {np.conj(S[2*m]):.5f}   S_{m} = {S[m]:.5f}")

# 2. a_p of the chi_1 CM form (infinity type z^6) for split p <= 100, vs LMFDB 3.7.b.a
lmfdb = {7: -286, 13: 506, 19: -10582}
print("a_p = 2 Re(pi^6) for split p <= 100 (LMFDB 3.7.b.a in brackets where listed):")
for p, zz in zip(P[P <= 100], z[P <= 100]):
    ap = int(np.rint((zz ** 6).real * 2))
    tag = f" [LMFDB {lmfdb[p]}] {'OK' if lmfdb[p] == ap else 'MISMATCH'}" if p in lmfdb else ""
    print(f"  p={p:3d}: a_p = {ap}{tag}")
