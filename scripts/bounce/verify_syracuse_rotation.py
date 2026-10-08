"""Skeptical verification of the 'syracuse-rotation' bridge claim (scripts/bounce/syracuse_kick.py,
bridge_penalty.py).  The claim: the Syracuse step on the log2-circle is the 'same structure' as the
Eisenstein resonance step z -> rho z + c/p -- irrational rotation + O(1/radius) kick of the SAME
lattice-unit magnitude (rms 1/2^k = sqrt(1/7) = 0.378 vs kappa_rms 0.350-0.377) -- differing only in
drift (-0.415 vs 0), kick sign (one-sided vs antisymmetric) and dimension.

Tests here (all numbers printed come from this run):
 (1) Where does kappa_rms come from?  Compare the per-prime kappa_rms (tongue_model.py routine) with
     the second moment of the hexagonal Voronoi cell, rms = sqrt(5)/6 = 0.37268 (continuum limit of
     'smallest representative mod p' on Z[w]), and with the Z (1/sqrt 12 = 0.289) and Z[i]
     (sqrt(1/6) = 0.408) analogues.  sqrt(1/7) is sum_k 2^-k 4^-k: a different object.
 (2) Like-for-like kick normalisation.  Collatz forced step only: kick c/p = 1/2 exactly (rms 0.5);
     with extra halvings: rms sqrt(1/7).  Eisenstein forced step only: rms kappa; with extra divisions
     by p (prob 1/N each): rms kappa*sqrt(N/(N+1)).  The probe compared Collatz-with-extras to
     Eisenstein-without-extras.
 (3) Like-for-like drift.  Eisenstein resonance orbits DO have extra divisions (hazard ~1/N(p)), so the
     drift per expansion on generic orbits is -(1/2) log2 N(p)/(N(p)-1) bits of log2|z| (measured
     here on long random orbits for p7, p13, p19, p43, p181), not 0.  Collatz forced step only:
     +log2(3/2) = +0.585; with extras -0.415.
 (4) Kick sign.  Eisenstein angular kick Im(c/(mu z)) is EVEN under z -> -z (c(-z) = -c(z) cancels in
     the ratio), so antisymmetry of c does not make the angular kick mean-zero; measure its mean and
     rms over annuli for several primes.  Collatz: the lattice kick c = +1 is the same for n < 0
     (not antisymmetric); the log-circle kick eps(n) = log2(1 + 1/(3n)) is negative for n < 0.
 (5) Angular kick magnitude in turns: Collatz 1/(3 n ln2) vs Eisenstein ~ kappa/(2 pi |z|) -- the
     probe's own numbers, recomputed: they differ by a factor ~8, so 'same magnitude' holds only
     for the raw rms of 1/2^k vs |c|/|p|, not for the angular effect.
"""
import os, sys, json, math, cmath, random
import numpy as np

OUT = os.path.dirname(os.path.abspath(__file__))
EIS = os.path.normpath(os.path.join(OUT, "..", "eisenstein_rules"))
sys.path.insert(0, EIS)
from explore import mul, add, norm, to_complex                     # noqa: E402
from modulus_scan2 import Prime, Modulus, make_rule, small_rep     # noqa: E402


def conj(z):
    return (z[0] - z[1], -z[1])


def kappa_rms(rep):
    """identical to tongue_model.py / bridge_penalty.py."""
    p = Prime("p", rep); Nm = p.N; m = rep
    reps = {small_rep((a, b), m, Nm) for a in range(Nm) for b in range(Nm)}
    vals = [abs(to_complex(c)) / abs(to_complex(m)) for c in reps]
    return (sum(v * v for v in vals) / len(vals)) ** .5, len(reps)


recs = sorted((json.loads(l) for l in open(os.path.join(EIS, "resonance3.jsonl"), encoding="utf-8")), key=lambda r: r["q"])
HEX = math.sqrt(5) / 6          # rms radius of the hexagonal Voronoi cell, nearest-neighbour distance 1
SQ = math.sqrt(1 / 6)           # square lattice (Z[i]) analogue
LINE = math.sqrt(1 / 12)        # Z analogue: smallest rep in (-p/2, p/2] / p
S17 = math.sqrt(1 / 7)

print("=== (1) kappa_rms per prime vs lattice Voronoi constants ===")
print("  hex Voronoi rms sqrt(5)/6 = %.5f ; square sqrt(1/6) = %.5f ; line sqrt(1/12) = %.5f ; Collatz sqrt(1/7) = %.5f"
      % (HEX, SQ, LINE, S17))
ks = []
for r in recs:
    k, n = kappa_rms(tuple(r["rep"])); ks.append((r["q"], k, n))
for q, k, n in ks[:6] + ks[-4:]:
    print("  p%-4d classes %4d  kappa_rms %.5f  kappa/hex %.4f  kappa/sqrt(1/7) %.4f" % (q, n, k, k / HEX, k / S17))
big = [k for q, k, n in ks if q >= 200]
print("  N(p) >= 200 (n=%d): mean kappa %.5f, sd %.5f ; hex constant %.5f ; sqrt(1/7) %.5f ; |mean - hex| = %.5f, |mean - sqrt(1/7)| = %.5f"
      % (len(big), np.mean(big), np.std(big), HEX, S17, abs(np.mean(big) - HEX), abs(np.mean(big) - S17)))
# Monte-Carlo check of the hex constant: rms distance of a uniform point in the hex Voronoi cell of a unit lattice
rng = np.random.default_rng(1)
# sample uniformly in a fundamental parallelogram (coefficients in [0,1)^2), so the offset to the nearest
# lattice point is exactly uniform over the Voronoi cell (a box sample has edge bias).
B = np.array([[1.0, 0.0], [0.5, math.sqrt(3) / 2]])
coef = rng.uniform(0, 1, size=(400000, 2))
pts = coef @ B
best = np.full(len(pts), np.inf)
for dx in (-1, 0, 1, 2):
    for dy in (-1, 0, 1, 2):
        lat = np.array([dx, dy]) @ B
        d2 = ((pts - lat) ** 2).sum(1); best = np.minimum(best, d2)
print("  Monte-Carlo rms distance to nearest point of the unit hex lattice: %.5f (analytic %.5f)" % (math.sqrt(best.mean()), HEX))
print("  -> kappa_rms is the hexagonal-lattice Voronoi second moment; sqrt(1/7) = sum_k 2^-k 4^-k is a geometric series. 1.4%% apart by coincidence.")

print("\n=== (2) like-for-like kick normalisation ===")
print("  Collatz forced step (3n+1)/2: kick c/p = 1/2 exactly, rms 0.50000 ; with extra halvings: rms sqrt(1/7) = %.5f" % S17)
for q, k, n in ks[:5] + [t for t in ks if t[0] in (181, 691)]:
    print("  p%-4d forced only: rms %.4f ; with extra divisions (prob 1/N each, kick c/p^(1+j)): rms kappa*sqrt(N/(N+1)) = %.4f"
          % (q, k, k * math.sqrt(q / (q + 1))))
print("  comparisons: forced-only  Collatz 0.500 vs Eisenstein 0.35-0.37 ; with-extras  Collatz 0.378 vs Eisenstein 0.33-0.37.")
print("  The probe's 0.378 vs 0.35-0.377 pairs Collatz-with-extras against Eisenstein-forced-only.")

print("\n=== (3) like-for-like drift: Eisenstein resonance orbits with extra divisions ===")
print("  %5s %10s %10s %10s %10s %10s" % ("p", "extras/exp", "1/(N-1)", "bits/exp", "formula", "Collatz"))
for q in (7, 13, 19, 43, 181):
    r = next(r for r in recs if r["q"] == q); rep = tuple(r["rep"])
    p = Prime("p%d" % q, rep); M = Modulus(p.name, [p]); step = make_rule(M, conj(rep))
    random.seed(0); nexp = 0; ndiv = 0; dlog = 0.0
    for _ in range(40):
        z = (random.randint(-10 ** 9, 10 ** 9), random.randint(-10 ** 9, 10 ** 9))
        # complete expansion -> contraction blocks only (avoid the restart bias noted in the README)
        blocks = 0
        while blocks < 60:
            if M.coprime(z):
                z0 = z; z = step(z); nexp += 1
                while not M.coprime(z):
                    z = step(z); ndiv += 1
                dlog += 0.5 * (math.log2(norm(z)) - math.log2(norm(z0))); blocks += 1
            else:
                z = step(z)
            if norm(z) > 10 ** 40 or norm(z) < 10 ** 6:
                z = (random.randint(-10 ** 9, 10 ** 9), random.randint(-10 ** 9, 10 ** 9))
    ex = ndiv / nexp - 1
    print("  %5d %10.4f %10.4f %10.4f %10.4f %10s" % (q, ex, 1 / (q - 1), dlog / nexp, -0.5 * math.log2(q) / (q - 1), "-0.415"))
print("  (bits/exp = mean change of log2|z| per expansion incl. forced + extra divisions; forced step alone has |mu/p| = 1 so 0.)")
print("  Collatz forced step alone: log2(3/2) = %+.3f bits ; with extras %.3f.  So '0 vs -0.415' pairs forced-only (Eis) with full-step (Collatz)." % (math.log2(1.5), math.log2(3) - 2))

print("\n=== (4) kick sign: is the Eisenstein ANGULAR kick mean-zero? ===")
print("  Im(c(z)/(mu z)) at -z: c(-z)/(mu (-z)) = c(z)/(mu z)  -> the angular kick is EVEN under negation, antisymmetry of c cancels.")
print("  %5s %8s %12s %12s %12s %10s" % ("p", "radius", "mean ang", "rms ang", "mean rad", "n"))
for q in (7, 13, 19, 43, 181):
    r = next(r for r in recs if r["q"] == q); rep = tuple(r["rep"]); mu = conj(rep)
    p = Prime("p%d" % q, rep); M = Modulus(p.name, [p]); step = make_rule(M, mu)
    muc = to_complex(mu)
    for R0 in (30, 100):
        ang, rad = [], []
        for a in range(-R0 - 8, R0 + 9):
            for b in range(-R0 - 8, R0 + 9):
                z = (a, b)
                if z == (0, 0) or not M.coprime(z):
                    continue
                zc = to_complex(z)
                if not (R0 - 1 <= abs(zc) < R0 + 1):
                    continue
                w = step(z)                                   # mu z + c
                c = (w[0] - mul(mu, z)[0], w[1] - mul(mu, z)[1])
                ratio = to_complex(c) / (muc * zc)            # z' = rho z (1 + ratio)
                ang.append(ratio.imag / (2 * math.pi)); rad.append(math.log2(abs(1 + ratio)))
        ang = np.array(ang); rad = np.array(rad)
        se = ang.std() / math.sqrt(len(ang))
        print("  %5d %8d %12.2e %12.2e %12.2e %10d   mean/se = %+.1f ; expected rms ~ kappa/(2 pi R sqrt2) = %.2e"
              % (q, R0, ang.mean(), math.sqrt((ang ** 2).mean()), rad.mean(), len(ang), ang.mean() / se if se > 0 else 0,
                 next(k for qq, k, n in ks if qq == q) / (2 * math.pi * R0 * math.sqrt(2))))
print("  Collatz: lattice kick c = +1 for every n in Z (S(n) = (3n+1)/2^k also for n < 0): NOT antisymmetric; eps(n) = log2(1 + 1/(3n)) < 0 for n < 0:")
for n in (-5, -7, -17, -25):
    print("    n=%4d eps = %+.5f" % (n, math.log2(1 + 1 / (3 * n))))

print("\n=== (5) angular kick magnitude in turns ===")
print("  Collatz 1/(3 ln2 n) = %.4f / n ;  Eisenstein kappa/(2 pi |z|) with kappa = 0.373: %.4f / |z| ; ratio %.1f"
      % (1 / (3 * math.log(2)), 0.373 / (2 * math.pi), (1 / (3 * math.log(2))) / (0.373 / (2 * math.pi))))
print("  log2-circle has circumference ln 2 = 0.693 in natural log units; the geometric circle has 2 pi: the two 'turns' are not commensurable units.")
