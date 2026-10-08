"""verify_hex_prime_waves_conventions.py -- skeptical re-check of the CONVENTION claims of hex_prime_waves.py.

Claim under test (build agent "angle-staircase", 3 Oct 2026):
  (1) all 141,448 cached reps (A, B), z = A + B w, have arg z in [-29.9856, -0.0249] deg (the 30-degree wedge);
  (2) raw phi = 6 arg(rep) mod 2pi lies in [3.1431, 6.2806], fraction in [pi, 2pi] = 1;
  (3) rep-only staircase has c_0 = N/2 - sum phi / 2pi = -35347;
  (4) x_p = -6 arg(rep) = pi * theta6(p) to 1e-9; ideal set {x_p, 2pi - x_p} has c_0 = 0 and W_m = 2 sum cos(m x_p) real;
  (5) theta6 mode k == Hecke character chi_{2k}: sum_p e^{2 pi i k theta6} = sum_p e^{2 i k x_p};
  (6) the "canonical Hecke object" wording: the full prime-ideal set also has inert (phi = 0) and ramified (phi = pi) ideals.
Everything here is computed from the cache + exact integer arithmetic, independently of hex_prime_waves.py's code paths
(the wedge is checked by enumerating ALL 12 solutions of a^2 - ab + b^2 = p per prime and re-applying the stated rule).
"""
import os, sys, math, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
d = np.load(os.path.join(HERE, "hex_prime_angles_4000000.npz"))
P, T, A, B = d["P"], d["T"], d["A"], d["B"]; N = len(P)
out = {}
print("N =", N, "; max p =", int(P.max()), "; all p = 1 mod 3:", bool(np.all(P % 3 == 1)), "; A^2-AB+B^2 = p for all:", bool(np.all(A * A - A * B + B * B == P)))

# --- (1) wedge, exact integer form: arg in (-30 deg, 0) <=> B < 0 and A + B > 0 ... derive:
# Im z = B sqrt3/2 < 0 <=> B < 0.  arg > -30 deg <=> z lies above the ray of (1 - w) = (3/2, -sqrt3/2):
# cross((3/2,-sqrt3/2),(A - B/2, B sqrt3/2)) = (3/2) B sqrt3/2 + (sqrt3/2)(A - B/2) = sqrt3/2 (A + B) > 0 <=> A + B > 0.
wedge_int = bool(np.all(B < 0) and np.all(A + B > 0))
arg = np.arctan2(B * math.sqrt(3) / 2.0, A - B / 2.0)
print("(1) exact-integer wedge test (B < 0 and A + B > 0 for all reps):", wedge_int)
print("    arg(rep) range deg: [%.4f, %.4f]" % (math.degrees(arg.min()), math.degrees(arg.max())))
i0, i1 = int(np.argmin(arg)), int(np.argmax(arg))
print("    extreme reps: nearest -30: p=%d (A,B)=(%d,%d) ; nearest 0: p=%d (A,B)=(%d,%d)" % (P[i0], A[i0], B[i0], P[i1], A[i1], B[i1]))
out["wedge_int"] = wedge_int; out["arg_deg_min"] = math.degrees(arg.min()); out["arg_deg_max"] = math.degrees(arg.max())

# re-apply the stated selection rule to all 12 associates/conjugates of each rep (exact integers)
UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
def emul(x, y):
    a, b = x; c, dd = y
    return (a * c - b * dd, a * dd + b * c - b * dd)
Ua = np.array([u[0] for u in UNITS]); Ub = np.array([u[1] for u in UNITS])
# vectorised: for z=(A,B) and conj zbar = (A-B, -B); unit (ua,ub): (ua*A - ub*B, ua*B + ub*A - ub*B)
def assoc(Az, Bz):
    a = Ua[None, :] * Az[:, None] - Ub[None, :] * Bz[:, None]
    b = Ua[None, :] * Bz[:, None] + Ub[None, :] * Az[:, None] - Ub[None, :] * Bz[:, None]
    return a, b
a1, b1 = assoc(A, B); a2, b2 = assoc(A - B, -B)
CA = np.concatenate([a1, a2], axis=1); CB = np.concatenate([b1, b2], axis=1)          # 12 candidates per prime
assert np.all(CA * CA - CA * CB + CB * CB == P[:, None])
ok = (CA >= 0) & (CB >= -CA) & (CB <= CA)
n_ok = ok.sum(axis=1)
key = np.where(ok, CA.astype(np.int64) * (1 << 32) + (CB + (1 << 31)), np.iinfo(np.int64).max)   # lexicographic (A, B)
pick = np.argmin(key, axis=1)
selA = CA[np.arange(N), pick]; selB = CB[np.arange(N), pick]
rule_ok = bool(np.all(selA == A) and np.all(selB == B))
print("    candidates in the 90-deg region A>=0, -A<=B<=A per prime: counts", {int(k): int(v) for k, v in zip(*np.unique(n_ok, return_counts=True))})
print("    re-applied rule (smallest A, then smallest B) reproduces the cached rep for ALL primes:", rule_ok)
# also: how many of the 12 land in the wedge (-30, 0)? exactly one expected
in_wedge = ((CB < 0) & (CA + CB > 0)).sum(axis=1)
print("    number of the 12 associates/conjugates in the open wedge (-30,0) deg: unique values", np.unique(in_wedge).tolist())
out["rule_reproduces_cache"] = rule_ok; out["candidates_in_region"] = {int(k): int(v) for k, v in zip(*np.unique(n_ok, return_counts=True))}

# --- (2) raw phi of the reps
TWO_PI = 2 * math.pi
phi_rep = (6.0 * arg) % TWO_PI
frac_upper = float(np.mean((phi_rep >= math.pi) & (phi_rep <= TWO_PI)))
print("(2) phi_rep = 6 arg mod 2pi: min %.4f max %.4f ; fraction in [pi, 2pi]: %.6f ; min - pi = %.3e" % (phi_rep.min(), phi_rep.max(), frac_upper, phi_rep.min() - math.pi))
out["phi_rep_min"] = float(phi_rep.min()); out["phi_rep_max"] = float(phi_rep.max()); out["frac_upper"] = frac_upper

# --- (3) c_0 of the rep-only staircase, two ways (formula and direct mean of D on a fine grid)
c0_rep = N / 2 - phi_rep.sum() / TWO_PI
G = 1 << 20; grid = TWO_PI * np.arange(G) / G
D_rep = np.searchsorted(np.sort(phi_rep), grid, "right") - (N / TWO_PI) * grid
print("(3) rep-only c_0: formula %.3f ; grid mean of D %.3f ; -N/4 = %.1f" % (c0_rep, D_rep.mean(), -N / 4))
print("    rep-only D on [0, pi): D(phi) = -(N/2pi) phi exactly (no steps) -> D(pi^-) = %.1f = -N/2" % (-(N / TWO_PI) * math.pi))
out["c0_rep_formula"] = float(c0_rep); out["c0_rep_grid"] = float(D_rep.mean())

# --- (4) x_p vs pi*theta6 ; ideal set c_0 ; W_m real
X = -6.0 * arg
dev = np.abs(X - math.pi * T).max()
print("(4) max |x_p - pi*theta6| = %.2e ; x in (0,pi): %s ; min x %.6f max x %.6f" % (dev, bool(X.min() > 0 and X.max() < math.pi), X.min(), X.max()))
# independent theta6 from the cache's own definition {6 arg(pbar/p)/2pi}:
z = (A - B / 2.0) + 1j * B * math.sqrt(3) / 2.0
t6_direct = (6 * np.angle(np.conj(z) / z) / TWO_PI) % 1.0
print("    cache T vs direct {6 arg(zbar/z)/2pi}: max diff %.2e" % np.abs(t6_direct - T).max())
ideal = np.concatenate([X, TWO_PI - X])
c0_ideal = len(ideal) / 2 - ideal.sum() / TWO_PI
print("    ideal set: 2N = %d ; c_0 = %.3e" % (len(ideal), c0_ideal))
ms = np.arange(1, 13)
W_cplx = np.array([np.exp(-1j * m * ideal).sum() for m in ms])
W_real = np.array([2 * np.cos(m * X).sum() for m in ms])
print("    W_m = sum_ideals e^{-im phi}, m=1..12: max |Im| = %.2e ; max |Re - 2 sum cos| = %.2e" % (np.abs(W_cplx.imag).max(), np.abs(W_cplx.real - W_real).max()))
print("    W_1..W_6 = %s" % np.round(W_real[:6], 2).tolist())
out["x_vs_piT_maxdev"] = float(dev); out["c0_ideal"] = float(c0_ideal); out["W_1to12"] = W_real.tolist(); out["W_max_imag"] = float(np.abs(W_cplx.imag).max())

# --- (5) theta6 mode k vs chi_{2k}
ks = np.array([1, 2, 3, 4, 6, 12])
S_t6 = np.array([np.exp(2j * math.pi * k * T).sum() for k in ks])
S_x = np.array([np.exp(2j * k * X).sum() for k in ks])
print("(5) sum_p e^{2 pi i k theta6} vs sum_p e^{2ik x_p}: max |diff| = %.2e ; sqrt(N)|W_k(theta6)| at k=1,2,3,4,6,12: %s" % (np.abs(S_t6 - S_x).max(), np.round(np.abs(S_t6) / math.sqrt(N), 3).tolist()))
print("    real part 2*Re(sum e^{2ikx}) vs W_{2k}: %s vs %s" % (np.round(2 * S_x.real[:3], 2).tolist(), np.round([2 * np.cos(2 * k * X).sum() for k in ks[:3]], 2).tolist()))
# the imaginary part of the theta6 sums is the convention-dependent piece (flips sign under p -> pbar)
print("    |Im sum e^{2ikx}|/sqrt(N) (convention-dependent half): %s" % np.round(np.abs(S_x.imag) / math.sqrt(N), 3).tolist())
out["theta6_vs_chi2k_maxdiff"] = float(np.abs(S_t6 - S_x).max())

# odd Hecke modes over ONE ideal per prime would be convention-biased: E sum sin(m x) over uniform (0,pi) = 2N/(pi m) for odd m
for m in (1, 3, 5):
    print("    odd m=%d: sum_p sin(m x_p) = %.1f ; uniform-on-(0,pi) expectation 2N/(pi m) = %.1f  (so one-ideal-per-prime odd sums are NOT character sums; the symmetric set fixes this)" % (m, np.sin(m * X).sum(), 2 * N / (math.pi * m)))

# --- (6) the rest of Hecke's prime-ideal set
def primes_upto(Xm):
    s = bytearray([1]) * (Xm + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(Xm) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(Xm + 1) if s[i]]
inert = [q for q in primes_upto(2000) if q % 3 == 2 and q * q <= 4000000]
print("(6) inert rational primes q = 2 mod 3 with q^2 <= 4e6: %d (incl. q = 2: %s ; max q = %d) ; chi_m((q)) = (q/|q|)^{6m} = 1 -> Hecke angle 0" % (len(inert), 2 in inert, max(inert)))
pi_ram = (1 - (-0.5 + 1j * math.sqrt(3) / 2))
print("    ramified (1 - w): arg = %.1f deg -> phi = 6 arg mod 2pi = %.6f (= pi: %s) ; chi_m = e^{-i pi m} = (-1)^m" % (math.degrees(np.angle(pi_ram)), (6 * np.angle(pi_ram)) % TWO_PI, abs((6 * np.angle(pi_ram)) % TWO_PI - math.pi) < 1e-12))
full = np.concatenate([np.zeros(len(inert)), ideal, [math.pi]])
c0_full = len(full) / 2 - full.sum() / TWO_PI
print("    full prime-ideal staircase: %d points ; c_0 = %.3f (= n_inert/2 = %.1f) ; W_m^full - W_m^split = %s for m=1..4 (expect 154 + (-1)^m)" % (
    len(full), c0_full, len(inert) / 2, np.round([np.exp(-1j * m * full).sum().real - W_real[m - 1] for m in (1, 2, 3, 4)], 6).tolist()))
out["n_inert"] = len(inert); out["c0_full"] = float(c0_full)

# split prime count sanity: pi(4e6; 1 mod 3) ~ pi(4e6)/2
print("    sanity: pi(4e6) = %d ; split (1 mod 3) = %d ; inert (2 mod 3) = %d ; ratio split/(split+inert) = %.4f" % (
    len(primes_upto(4000000)), N, len(primes_upto(4000000)) - 1 - N, N / (len(primes_upto(4000000)) - 1)))

with open(os.path.join(HERE, "verify_hex_prime_waves_conventions.json"), "w") as f: json.dump(out, f, indent=1)
print("wrote verify_hex_prime_waves_conventions.json")
