"""Hofstadter butterfly on the triangular (Eisenstein) lattice vs flux per TRIANGLE phi (AB period 1), primes at phi = theta6.
Lattice = Z^2 with hops (1,0), (0,1), (1,-1)  (the three axes of the triangular lattice; six directions with signs).
Landau gauge A = (0, 2 pi alpha x): hop (0,1) from (x,y) gets e^{2 pi i alpha x}; hop (1,-1) gets e^{-i(ky + 2 pi alpha (x+1/2))}.
For alpha = p/q the magnetic cell is q sites along x; Bloch Hamiltonian H(kx, ky) is q x q.
"""
import sys, os, math, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
def dist(x): return abs(x - round(x))
def proximity(t, qmax=30): return max(1 / (q * q * max(dist(q * t), 1e-12)) for q in range(1, qmax + 1))

def bloch_H(alpha, q, kx, ky):
    O = np.zeros((q, q), complex); D = np.zeros(q)
    for x in range(q):
        xn = (x + 1) % q; bloch = np.exp(1j * kx) if xn == 0 else 1.0
        O[xn, x] += bloch                                                        # hop (1,0)
        O[xn, x] += bloch * np.exp(-1j * (ky + 2 * math.pi * alpha * (x + 0.5)))   # hop (1,-1): +x, -y  (A_y * dy with dy = -1)
        D[x] = 2 * math.cos(ky + 2 * math.pi * alpha * x)                         # hop (0,1) and back
    return O + O.conj().T + np.diag(D)
def spectrum(h, q, nk=10):
    """spectrum at triangle flux h/q (rhombus flux 2h/q), q-site cell"""
    E = []
    for i in range(nk):
        for j in range(nk):
            H = bloch_H(2 * h / q, q, 2 * math.pi * i / nk, 2 * math.pi * j / nk)
            E.extend(np.linalg.eigvalsh(H))
    return np.array(E)

def gaps_measure(E, lo=-3.5, hi=6.5, bins=600):
    h, _ = np.histogram(E, bins=bins, range=(lo, hi)); return 1 - (h > 0).mean()

if __name__ == "__main__":
    # sanity: alpha = 0 triangular band is [-3, 6]
    E0 = spectrum(0, 1, nk=40); print("phi=0 band: [%.3f, %.3f]  (triangular lattice: [-3, 6])" % (E0.min(), E0.max()))
    recs = {}
    for line in open(os.path.join(OUT, "resonance3.jsonl"), encoding="utf-8"):
        r = json.loads(line); recs[r["q"]] = r
    recs = [recs[q] for q in sorted(recs)]

    fig, ax = plt.subplots(figsize=(13, 8))
    QMAX = 40
    for q in range(1, QMAX + 1):
        for p in range(0, q + 1):
            if math.gcd(p, q) != 1 and not (p == 0 and q == 1): continue
            E = spectrum(p, q, nk=max(4, 24 // q + 3))
            ax.plot(np.full(E.size, p / q), E, ",", color="k", alpha=0.5)   # p/q = flux per triangle
    # primes on the flux axis
    pr = np.array([proximity(r["theta6"]) for r in recs])
    for r, P in zip(recs, pr):
        ax.axvline(r["theta6"], color=plt.cm.viridis((math.log(P) - math.log(pr.min())) / (math.log(pr.max()) - math.log(pr.min()))), lw=0.8, alpha=0.8)
    for r in recs:
        if r["ncls"] > 400: ax.annotate("p%d" % r["q"], (r["theta6"], 6.6), fontsize=8, ha="center", color="C3")
    ax.set_xlabel("flux per triangle φ  (vertical lines: θ₆ of the primes; colour = Diophantine proximity)")
    ax.set_ylabel("energy  (units of the hopping)"); ax.set_ylim(-3.6, 7.0)
    ax.set_title("Hofstadter butterfly on the triangular lattice (flux per triangle), with the 59 resonance primes placed at φ = θ₆")
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "hex_hofstadter.png"), dpi=130)

    print("wrote hex_hofstadter.png")
