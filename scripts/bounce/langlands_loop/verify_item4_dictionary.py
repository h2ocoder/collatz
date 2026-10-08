"""verify_item4_dictionary.py -- skeptic re-check of ITEM 4 part (b) (the 'exact dictionary' theta6 <-> Sato-Tate angle),
Langlands-adjacent loop, 2026-10-03.

CLAIM under test (build agent "sato-tate", sato_tate_cm.py):
    e^{2 pi i theta6(p)} = (pibar/|pi|)^{12} = conj(chi_2(pi)) = conj(chi_1(pi))^2 ;
    theta6 = {-phi_p/pi}  where a(p) = 2 p^3 cos(phi_p) is the Hecke eigenvalue of 3.7.b.a ;
    phi6 = min(theta6, 1 - theta6) = min(phi_p, pi - phi_p)/pi ;  |a(p)|/(2p^3) = cos(pi phi6) ;
    N Re W_m(theta6) = S_{2m}(x)/2 with S_m(x) = sum_{N(P) <= x} chi_m(P) over prime IDEALS.

What is checked here, independently of the build agent's code path (only the cached angles npz is shared):
  T1  Representative convention of the cache: arg(pi) in (-30 deg, 0] for every cached pi = A + B w.
  T2  theta6 vs phi_p/pi and vs {-phi_p/pi}, with phi_p = arccos(a(p)/(2p^3)), a(p) = Tr(pi^6) exact in Z[w].
      (sato_tate_cm.py checks theta6 vs {-6 arg(pi)/pi} and phi6 vs the folded angle, but never theta6 vs {-phi_p/pi}.)
  T3  The sign-free version: cos(2 pi theta6) = a_13(p)/(2 p^6) with a_13 = Tr(pi^12) the eigenvalue of 3.13.b.a,
      and e^{2 pi i theta6} = conj(pi^12)/p^6 exactly (complex, from exact integers).
  T4  Weyl sum vs Hecke sum: N Re W_m(theta6) = (1/2) sum over SPLIT prime ideals of chi_{2m}; the sum over ALL prime
      ideals of norm <= x additionally contains the inert ideals (q), q = 2 mod 3, q^2 <= x (chi_{2m} = +1 each) and
      the ramified (1-w) (chi_{2m} = (-1)^{2m} = +1).  Size of that omitted term vs the split sum.
  T5  Im W_m is NOT a Hecke sum: it flips sign under pi -> pibar; with a random conjugate choice per prime it has
      iid size sqrt(N)/sqrt2 while Re W_m is unchanged.
  T6  Symmetry of the tongue-model count c under theta6 -> 1 - theta6 (grid, and hecke_bias.model_count directly).
  T7  Exclusion zone in Hecke language: 2p^3 - |a(p)| >= 2p^3 (1 - cos(6 asin(1/(2 sqrt p)))), equality iff p is cuban.
Everything printed is computed here.  Output: verify_item4_dictionary.log (same directory).  No figure.
"""
import os, sys, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "C:/repos/collatz/scripts/bounce")
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
LOG = open(os.path.join(HERE, "verify_item4_dictionary.log"), "w", encoding="utf-8")
OUT = {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n"); LOG.flush()

t0 = time.time()
def emul(a, b):
    x1, y1 = a; x2, y2 = b
    return (x1 * x2 - y1 * y2, x1 * y2 + x2 * y1 - y1 * y2)
def epow(a, n):
    r = (1, 0)
    for _ in range(n): r = emul(r, a)
    return r
def tr(a): x, y = a; return 2 * x - y
def norm(a): x, y = a; return x * x - x * y + y * y
def primes_upto(X):
    s = bytearray([1]) * (X + 1); s[0] = s[1] = 0
    for i in range(2, int(X ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(X + 1) if s[i]]

X = 4000000
d = np.load("C:/repos/collatz/scripts/bounce/hex_prime_angles_%d.npz" % X)
P, T, A, B = d["P"], d["T"], d["A"], d["B"]
N = len(P)
assert np.all(A * A - A * B + B * B == P)
say("cached split primes <= %d: N = %d ; all A^2 - AB + B^2 = p: True" % (X, N))

# T1 representative wedge
argpi = np.arctan2(B * math.sqrt(3) / 2.0, A - B / 2.0)
say("T1  arg(pi) of the cached representative: min %.6f deg, max %.6f deg ; all in (-30, 0]: %s" %
    (np.degrees(argpi.min()), np.degrees(argpi.max()), bool(np.all((argpi > -math.pi / 6) & (argpi <= 0)))))
OUT["T1"] = {"argmin_deg": float(np.degrees(argpi.min())), "argmax_deg": float(np.degrees(argpi.max()))}

# exact Hecke eigenvalues
a7 = np.empty(N, dtype=object); a13 = np.empty(N, dtype=object); re12 = np.empty(N); im12 = np.empty(N)
for i in range(N):
    z = (int(A[i]), int(B[i])); z6 = epow(z, 6); z12 = emul(z6, z6)
    a7[i] = tr(z6); a13[i] = tr(z12)
    p6 = int(P[i]) ** 6
    re12[i] = (z12[0] - z12[1] / 2) / p6; im12[i] = (z12[1] * math.sqrt(3) / 2) / p6
p3 = P.astype(float) ** 3; p6f = P.astype(float) ** 6
lam7 = np.array([float(v) for v in a7]) / (2 * p3)
lam13 = np.array([float(v) for v in a13]) / (2 * p6f)
phi = np.arccos(np.clip(lam7, -1, 1))
say("    exact a_7(p) = Tr(pi^6), a_13(p) = Tr(pi^12) computed for all primes; |lambda_7| <= 1: %s ; |lambda_13| <= 1: %s" %
    (bool(np.all(np.abs(lam7) <= 1 + 1e-12)), bool(np.all(np.abs(lam13) <= 1 + 1e-12))))

# T2 theta6 vs +phi_p/pi and vs {-phi_p/pi}
def circ(a, b):
    e = np.abs((a - b) % 1.0); return np.minimum(e, 1 - e)
e_plus = circ(T, phi / math.pi); e_minus = circ(T, (-phi / math.pi) % 1.0)
n_plus = int(np.sum(e_plus < 1e-9)); n_minus = int(np.sum(e_minus < 1e-9))
say("T2  theta6 = +phi_p/pi : max circular error %.2e ; primes satisfying it to 1e-9: %d of %d" % (e_plus.max(), n_plus, N))
say("    theta6 = {-phi_p/pi} (the build agent's statement): max circular error %.3f ; primes satisfying it to 1e-9: %d of %d ; median |error| %.3f" %
    (e_minus.max(), n_minus, N, np.median(e_minus)))
say("    reason: the cache stores arg(pi) in (-30 deg, 0], so 6 arg(pi) = -phi_p and theta6 = {-6 arg(pi)/pi} = +phi_p/pi.")
say("    For the conjugate representative pibar (arg in [0, 30 deg)) one gets theta6 -> 1 - theta6 = {-phi_p/pi}: the")
say("    statement is representative-dependent, true for pibar, false for every cached pi.  Convention-free content:")
phi6 = np.minimum(T, 1 - T)
say("    phi6 = min(phi_p, pi - phi_p)/pi : max error %.2e ; cos(pi phi6) = |lambda_7| : max error %.2e" %
    (np.max(np.abs(phi6 - np.minimum(phi, math.pi - phi) / math.pi)), np.max(np.abs(np.cos(math.pi * phi6) - np.abs(lam7)))))
OUT["T2"] = {"max_err_plus": float(e_plus.max()), "n_plus": n_plus, "max_err_minus": float(e_minus.max()), "n_minus": n_minus,
             "median_err_minus": float(np.median(e_minus))}

# T3 sign-free dictionary with 3.13.b.a
e_cos13 = np.max(np.abs(np.cos(2 * math.pi * T) - lam13))
e_cplx = np.max(np.hypot(np.cos(2 * math.pi * T) - re12, np.sin(2 * math.pi * T) + im12))
say("T3  cos(2 pi theta6) = a_13(p)/(2 p^6)  [normalised eigenvalue of 3.13.b.a, no folding, no sign]: max error %.2e" % e_cos13)
say("    e^{2 pi i theta6} = conj(pi^12)/p^6 (complex, exact integers): max |error| %.2e   -> e^{2 pi i theta6} = conj(chi_2(pi)) holds" % e_cplx)
say("    double angle: lambda_13 = 2 lambda_7^2 - 1 : max error %.2e" % np.max(np.abs(lam13 - (2 * lam7 ** 2 - 1))))
OUT["T3"] = {"max_err_cos13": float(e_cos13), "max_err_complex": float(e_cplx)}

# T4 Weyl sum vs Hecke sum, split-only vs all prime ideals
say("T4  N Re W_m(theta6) vs Hecke sums (chi_{2m}(P) = e^{12 i m arg P}; the two conjugates give the same cosine):")
PR = primes_upto(2000)
for n in (16892, N):
    x = int(P[n - 1]); sx = math.isqrt(x)
    inert = [q for q in PR if q % 3 == 2 and q <= sx]; n_in = len(inert)
    rows = []
    for m in range(1, 13):
        lhs = float(np.sum(np.cos(2 * math.pi * m * T[:n])))
        split = 2.0 * float(np.sum(np.cos(12 * m * argpi[:n])))        # both conjugates, degree-1 ideals
        full = split + n_in + 1                                       # + inert (q) with q^2 <= x, + (1-w) at norm 3
        rows.append((m, lhs, split, full))
    maxerr = max(abs(r[1] - r[2] / 2) for r in rows)
    say("    N = %6d, x = %7d: max |N Re W_m - S^split_{2m}/2| over m = 1..12 = %.2e ; inert ideals with q^2 <= x: %d (+1 ramified)" % (n, x, maxerr, n_in))
    say("      m=1: S^split_2 = %+.1f, S^all_2 = %+.1f ; m=2: S^split_4 = %+.1f, S^all_4 = %+.1f ; sqrt(2N) = %.0f ; sqrt(x)/log x = %.1f" %
        (rows[0][2], rows[0][3], rows[1][2], rows[1][3], math.sqrt(2 * n), math.sqrt(x) / math.log(x)))
    OUT.setdefault("T4", {})[str(n)] = {"x": x, "max_identity_err_split": maxerr, "n_inert_sq_le_x": n_in,
                                        "S2_split": rows[0][2], "S2_all": rows[0][3], "S4_split": rows[1][2], "S4_all": rows[1][3]}
say("    => the identity is exact for the sum over SPLIT (degree-one) prime ideals only; the all-prime-ideal Hecke sum differs by")
say("       pi_inert(sqrt x) + 1, which at x = 4e6 is larger than |S^split_2| itself.  (For the GL(2)/Q form, sum_{p<=x} a_{2m}(p)/p^{6m}")
say("       over rational primes = S^split_{2m} + 1 [p = 3]; inert rational primes contribute a(q) = 0.)")

# T5 Im W_m is representative-dependent
rng = np.random.default_rng(7)
flip = rng.random(N) < 0.5
Trand = np.where(flip, 1 - T, T)
say("T5  Im W_m: N Im W_m with cache convention / with pibar for all / with a random conjugate per prime (iid scale sqrt(N/2) = %.0f):" % math.sqrt(N / 2))
for m in (1, 2, 3):
    i_c = float(np.sum(np.sin(2 * math.pi * m * T))); i_b = float(np.sum(np.sin(2 * math.pi * m * (1 - T)))); i_r = float(np.sum(np.sin(2 * math.pi * m * Trand)))
    r_c = float(np.sum(np.cos(2 * math.pi * m * T))); r_r = float(np.sum(np.cos(2 * math.pi * m * Trand)))
    say("    m = %d: N Im W_m = %+.1f / %+.1f / %+.1f ; N Re W_m = %+.1f (cache) = %+.1f (random conjugates): Re invariant, Im is convention" % (m, i_c, i_b, i_r, r_c, r_r))
say("    (cache convention puts theta6 = phi_p/pi in (0,1), so sum sin(2 pi m theta6) is the odd-harmonic content of a half-circle-supported")
say("     density, cf. README 'Direction 1'; it carries no Hecke-character information.)")

# T6 symmetry of the model count
from hex_prime_angles import load_model_grid  # noqa: E402
from hecke_bias import model_count            # noqa: E402
grid, cg, chat = load_model_grid(); G = len(cg)
sym = np.max(np.abs(cg - cg[::-1]) / np.maximum(cg, 1e-9))
pts = [0.013, 0.07, 0.2, 0.3333, 0.41, 0.49]
direct = [(t, float(model_count(t)), float(model_count(1 - t))) for t in pts]
say("T6  model grid (G = %d, cell-centred): max relative |c(theta) - c(1 - theta)| = %.2e ; direct model_count(t) vs model_count(1-t): %s" %
    (G, sym, ["%.5g/%.5g" % (a, b) for _, a, b in direct]))
say("    -> c(theta6) = f(phi6) = f(arccos|lambda_7|/pi) = f(arccos(lambda_13)/(2 pi)) for the TONGUE MODEL count.  The observed cycle-class")
say("       count is matched by the model only to ~1.3x (README 'Tongue model'); no evidence here that the observed count depends on p through theta6 alone.")
OUT["T6"] = {"grid_sym_rel": float(sym), "direct": direct}

# T7 exclusion zone in Hecke language
gap = np.array([float(2 * int(P[i]) ** 3 - abs(a7[i])) for i in range(N)])
bound = 2 * p3 * (1 - np.cos(6 * np.arcsin(1 / (2 * np.sqrt(P.astype(float))))))
ratio = gap / bound
cuban = np.array([math.isqrt(12 * int(p) - 3) ** 2 == 12 * int(p) - 3 for p in P])
eq = np.abs(ratio - 1) < 1e-9
say("T7  2p^3 - |a_7(p)| >= 2p^3(1 - cos(6 asin(1/(2 sqrt p)))): min ratio gap/bound = %.12f ; equality (1e-9) at %d primes, cuban primes %d, equality set == cuban set: %s" %
    (ratio.min(), int(eq.sum()), int(cuban.sum()), bool(np.array_equal(eq, cuban))))
say("    (For a CM form |a(p)| <= 2 p^{(k-1)/2} is the trivial bound |pi^6 + pibar^6| <= 2|pi|^6 (Hecke), not Deligne's theorem; calling it")
say("     'the Deligne bound' is harmless but misattributes the difficulty.)")
OUT["T7"] = {"min_ratio": float(ratio.min()), "n_equality": int(eq.sum()), "n_cuban": int(cuban.sum()), "sets_equal": bool(np.array_equal(eq, cuban))}

say("runtime %.1fs" % (time.time() - t0))
json.dump(OUT, open(os.path.join(HERE, "verify_item4_dictionary.json"), "w"), indent=1, default=float)
LOG.close()
