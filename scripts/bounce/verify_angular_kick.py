"""Verifier check for the syracuse-rotation probe: measure (do not just write down) the
angular kick of the Eisenstein resonance step and compare with the probe's formula.

Probe claim: "Angular kick in turns: Collatz 1/(3 ln2 n) = 0.481/n; Eisenstein ~ kappa/(2 pi |z|)
= 0.059/|z|."  The Eisenstein number is kappa_rms / (2 pi), i.e. it uses the FULL kick length
|c/p| as if it were all tangential.  Only the tangential component of c/p moves the angle; the
radial component moves |z|.  For an isotropic kick the tangential rms is kappa/sqrt(2), so the
measured angular kick should be ~0.042/|z| in turns, not 0.059/|z|.

For each listed split prime p (mu = pbar, rho = mu/p), over all lattice points z coprime to p
with |z| in [R, R+2] for R = 20, 40, 80:
    theta_kick(z) = arg( (rho z + c(z)/p) / (rho z) ) / (2 pi)     (turns)
    radial_kick(z) = log(|rho z + c/p| / |rho z|)                 (nats; log-circle analogue)
and report rms(theta_kick) * |z|, mean(theta_kick) * |z|, rms(radial_kick) * |z|, and the
kappa_rms over residue classes (same routine as tongue_model.py) for reference.
Also prints the Collatz analogue for the same radii: rms of log2(1 + 1/(3n)) * n over odd n in
[2^R', 2^R'+...] is trivially 1/(3 ln 2) = 0.4809, and the lattice-unit kick 1/2^k rms sqrt(1/7).
Uses scripts/eisenstein_rules modules unchanged.
"""
import os, sys, json, math, cmath
HERE = os.path.dirname(os.path.abspath(__file__))
EIS = os.path.normpath(os.path.join(HERE, "..", "eisenstein_rules"))
sys.path.insert(0, EIS)
from explore import to_complex, mul, norm
from modulus_scan2 import Prime, small_rep

recs = {json.loads(l)["q"]: json.loads(l) for l in open(os.path.join(EIS, "resonance3.jsonl"), encoding="utf-8")}
W = cmath.exp(2j * math.pi / 3)


def eis(a, b):
    return a + b * W


def residue_mod(z, m, Nm):
    # z, m as (a, b) tuples; returns small representative of z mod m (reuse small_rep)
    return small_rep(z, m, Nm)


print("%5s %5s %6s | %10s %10s %10s | %9s %9s" % ("p", "R", "n_pts", "rms(ang)*r", "mean(ang)*r", "rms(rad)*r", "kappa", "kappa/sqrt2"))
for q in (7, 13, 43, 97, 181, 409):
    rep = tuple(recs[q]["rep"]); p = Prime("p", rep); Nm = p.N
    m = rep
    mc = to_complex(m)
    mu = (m[0] - m[1], -m[1])  # conjugate of a + b w  is  (a - b) - b w
    muc = to_complex(mu)
    rho = muc / mc
    assert abs(abs(rho) - 1) < 1e-12
    reps = {small_rep((a, b), m, Nm) for a in range(Nm) for b in range(Nm)}
    kappa = (sum((abs(to_complex(c)) / abs(mc)) ** 2 for c in reps) / len(reps)) ** .5
    for R in (20, 40, 80):
        ang, rad, n_pts = [], [], 0
        A = int(R * 1.3) + 3
        for a in range(-A, A + 1):
            for b in range(-A, A + 1):
                zc = eis(a, b); r = abs(zc)
                if r < R or r > R + 2:
                    continue
                # coprime to p: residue nonzero
                mz = mul(mu, (a, b))
                c = small_rep((-mz[0], -mz[1]), m, Nm)   # smallest rep of -mu z mod p
                if (mz[0] + c[0]) == 0 and (mz[1] + c[1]) == 0:
                    pass
                # skip z divisible by p: then c = 0 and step is division, not expansion
                if c == (0, 0):
                    continue
                znew = rho * zc + to_complex(c) / mc
                base = rho * zc
                ang.append(cmath.phase(znew / base) / (2 * math.pi) * r)
                rad.append(math.log(abs(znew) / abs(base)) * r)
                n_pts += 1
        rms_a = (sum(x * x for x in ang) / len(ang)) ** .5
        mean_a = sum(ang) / len(ang)
        rms_r = (sum(x * x for x in rad) / len(rad)) ** .5
        print("%5d %5d %6d | %10.4f %10.4f %10.4f | %9.4f %9.4f" % (q, R, n_pts, rms_a, mean_a, rms_r, kappa, kappa / math.sqrt(2)))

print()
print("probe formula kappa/(2 pi) with kappa = 0.373: %.4f turns*|z|" % (0.373 / (2 * math.pi)))
print("isotropic expectation kappa/(sqrt2 * 2 pi):     %.4f turns*|z|" % (0.373 / (math.sqrt(2) * 2 * math.pi)))
print("Collatz log2-circle kick n*log2(1+1/(3n)) -> 1/(3 ln 2) = %.4f (turns of the log2-circle, a different circle)" % (1 / (3 * math.log(2))))
print("Collatz lattice-unit kick 1/2^k: rms sqrt(1/7) = %.4f ; Eisenstein large-p hexagon rms sqrt(5/36) = %.4f" % (math.sqrt(1 / 7), math.sqrt(5 / 36)))
