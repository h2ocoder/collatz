"""Recompute the Eisenstein resonance kick statistics for direct comparison with the Collatz
lattice kick 1/2^k (mean 1/3, rms sqrt(1/7) = 0.378, strictly positive).

For the resonance rule with modulus a split prime p and mu = pbar, the coprime step is
z -> (mu/p) z + c(z)/p with c(z) the smallest-norm representative of -mu z mod p.  Over one
representative per residue class mod p we report mean(c/p) (complex; antisymmetry c(-z) = -c(z)
forces 0), rms |c/p| (kappa), and max |c/p|.  Uses scripts/eisenstein_rules modules unchanged.
"""
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "eisenstein_rules"))
from explore import to_complex
from modulus_scan2 import Prime, small_rep

EIS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "eisenstein_rules")
recs = {json.loads(l)["q"]: json.loads(l) for l in open(os.path.join(EIS, "resonance3.jsonl"), encoding="utf-8")}
print("%6s %8s %22s %8s %8s %8s" % ("p", "N(p)", "mean c/p (complex)", "rms", "max", "P(c=0)"))
for q in (7, 13, 43, 97, 181, 409, 619, 691):
    rep = tuple(recs[q]["rep"]); p = Prime("p", rep); Nm = p.N
    reps = {small_rep((a, b), rep, Nm) for a in range(Nm) for b in range(Nm)}
    vals = [to_complex(c) / to_complex(rep) for c in reps]
    mean = sum(vals) / len(vals)
    rms = (sum(abs(v) ** 2 for v in vals) / len(vals)) ** .5
    print("%6d %8d %22s %8.4f %8.4f %8.4f" % (q, Nm, "%.2e%+.2ei" % (mean.real, mean.imag), rms, max(abs(v) for v in vals), sum(1 for v in vals if abs(v) < 1e-12) / len(vals)))
print("Collatz for comparison: kick 1/2^k, mean 1/3 = 0.3333 (one-sided), rms sqrt(1/7) = 0.3780, max 1/2, P(kick=0) = 0.")
import math
print("Uniform distribution on the Voronoi hexagon of Z[w] (inradius 1/2, side 1/sqrt3): rms radius = sqrt(5/36) = %.4f -- the large-p limit above." % math.sqrt(5 / 36))
print("Collatz geometric kick rms sqrt(1/7) = %.4f.  The near-equality 0.378 vs 0.373 is a coincidence of two different distributions." % math.sqrt(1 / 7))
