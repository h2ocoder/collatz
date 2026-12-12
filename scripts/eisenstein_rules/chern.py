"""Chern numbers of the triangular-lattice Hofstadter subbands vs the TKNN Diophantine equation.
Flux per TRIANGLE phi (the fundamental plaquette; Aharonov-Bohm period 1 in phi).  Rhombus flux alpha = 2 phi.
Gauge A = (0, 2 pi alpha x):  hop (0,1): e^{i(ky + 2 pi alpha x)};  hop (1,-1): e^{-i(ky + 2 pi alpha (x+1/2))};
hop (1,0): e^{ikx} across the cell edge.  (Checked: both triangles carry flux pi*alpha = 2 pi phi.)
For phi = h/q we use a q-site cell (alpha q = 2h is an integer, so x -> x+q is a symmetry).  Let alpha = P/Q in lowest
terms; the magnetic BZ is kx in [0,2pi) x ky in [0, 2pi/Q).  We integrate the Berry curvature over the full torus
ky in [0, 2pi) (an integer multiple of the magnetic BZ) and divide by the multiplicity q/ (q/Q) ... = Q * (q/Q)?  Simplest:
Chern = (total over full torus) / (number of magnetic-BZ copies) where copies = 2pi / (2pi/Q) * (cell ratio q/Q) = q.
TKNN: r filled subbands (out of Q) at alpha = P/Q  =>  sigma_xy = t_r,  r = s_r Q + t_r P,  |t_r| <= Q/2.
"""
import sys, os, math
from fractions import Fraction
import numpy as np

def bloch_H(alpha, q, kx, ky):
    O = np.zeros((q, q), complex); D = np.zeros(q)
    for x in range(q):
        xn = (x + 1) % q; bloch = np.exp(1j * kx) if xn == 0 else 1.0
        O[xn, x] += bloch
        O[xn, x] += bloch * np.exp(-1j * (ky + 2 * math.pi * alpha * (x + 0.5)))
        D[x] = 2 * math.cos(ky + 2 * math.pi * alpha * x)
    return O + O.conj().T + np.diag(D)

def chern_filled(h, q, r, n=60):
    """Chern number of the lowest r of the q bands at triangle flux h/q (FHS over the full torus / copies)."""
    alpha = 2 * h / q
    kxs = np.linspace(0, 2 * math.pi, n, endpoint=False); kys = np.linspace(0, 2 * math.pi, n, endpoint=False)
    V = np.empty((n, n, q, r), complex); gap = np.inf
    for i, kx in enumerate(kxs):
        for j, ky in enumerate(kys):
            w, v = np.linalg.eigh(bloch_H(alpha, q, kx, ky)); V[i, j] = v[:, :r]
            if r < q: gap = min(gap, w[r] - w[r - 1])
    link = lambda a, b: np.linalg.det(a.conj().T @ b)
    F = 0.0
    for i in range(n):
        for j in range(n):
            F += np.angle(link(V[i, j], V[(i + 1) % n, j]) * link(V[(i + 1) % n, j], V[(i + 1) % n, (j + 1) % n])
                          * link(V[(i + 1) % n, (j + 1) % n], V[i, (j + 1) % n]) * link(V[i, (j + 1) % n], V[i, j]))
    return F / (2 * math.pi), gap     # supercell Chern number over its own BZ: no division needed

def tknn(h, q, r):
    fr = Fraction(2 * h, q); P, Q = fr.numerator, fr.denominator
    # our q-site cell holds q/Q copies of the Q-band spectrum: r of our bands = r*Q/q of the true bands
    if (r * Q) % q: return "n/a", P, Q, None
    rr = r * Q // q
    sols = sorted({t for t in range(-Q, Q + 1) for s in range(-Q, Q + 1) if s * Q + t * P == rr and abs(t) <= Q / 2})
    return "/".join(str(t) for t in sols), P, Q, rr

if __name__ == "__main__":
    print("flux per triangle phi = h/q ;  rhombus flux alpha = P/Q ;  r = filled bands of the q-site cell")
    print("%7s %7s %3s %12s %10s %8s" % ("phi", "alpha", "r", "Chern(FHS)", "TKNN t", "gap"))
    for h, q in ((1, 2), (1, 3), (2, 3), (1, 4), (3, 4), (1, 5), (2, 5), (3, 5), (4, 5), (1, 6), (1, 7), (2, 7), (3, 7)):
        for r in range(1, q):
            C, gap = chern_filled(h, q, r); t, P, Q, rr = tknn(h, q, r)
            if gap <= 1e-3: print("%7s %7s %3d %12s %10s %8.4f   (gap closed)" % ("%d/%d" % (h, q), "%d/%d" % (P, Q), r, "-", t, gap)); continue
            Ci = round(C); dio = "ok" if rr is not None and (rr - Ci * P) % Q == 0 else ("n/a" if rr is None else "FAIL")
            branch = "" if str(Ci) in t.split("/") else "   <- other Diophantine branch (|t| > Q/2)"
            print("%7s %7s %3d %12d %10s %8.4f   Diophantine r = sQ + tP: %s%s" % ("%d/%d" % (h, q), "%d/%d" % (P, Q), r, Ci, t, gap, dio, branch))
    print("\nTongue primes -> triangle flux -> Hall plateaus sigma_xy (e^2/h) in the gaps:")
    for pr, t6, h, q in ((181, 0.4974, 1, 2), (619, 0.3341, 1, 3), (409, 0.6678, 2, 3), (523, 0.6642, 2, 3), (283, 0.5997, 3, 5), (367, 0.8002, 4, 5)):
        out = []
        for r in range(1, q):
            C, gap = chern_filled(h, q, r, n=40); out.append("%+d" % round(C) if gap > 1e-3 else "x")
        print("  p%-4d theta6 %.4f ~ %d/%d : %s" % (pr, t6, h, q, " ".join(out)))
