"""Quantum kicked rotor on the hexagonal (Eisenstein) momentum lattice.
States |z>, z = a + b w on the torus (a, b) mod L (centred representatives).  One period:
    U = exp(-i tau N(z)) . exp(-i K T),     N(z) = a^2 - ab + b^2 (kinetic phase, the norm),
    T = sum over the six units of hopping z -> z + u   (diagonal in the dual torus: 2[cos k1 + cos k2 + cos(k1 - k2)]).
Scan tau/2pi in (0,1): <N> after n kicks from z = 0.  Quantum resonances expected at rational tau/2pi.
The primes' theta and theta6 are marked to see whether either lands on resonance structure.
"""
import sys, os, math, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
L = 128; K = 1.0; NKICK = 60

a = np.arange(L); a = np.where(a >= L // 2, a - L, a); A, B = np.meshgrid(a, a, indexing="ij")
NORM = (A * A - A * B + B * B).astype(float)
k1 = 2 * math.pi * np.fft.fftfreq(L); K1, K2 = np.meshgrid(k1, k1, indexing="ij")
HOP = 2 * (np.cos(K1) + np.cos(K2) + np.cos(K1 - K2))          # eigenvalue of T on the dual torus
KICK = np.exp(-1j * K * HOP)

def evolve(alpha, n=NKICK):
    psi = np.zeros((L, L), complex); psi[0, 0] = 1.0; kin = np.exp(-2j * math.pi * alpha * NORM); out = []
    for _ in range(n):
        psi = kin * np.fft.ifft2(KICK * np.fft.fft2(psi))
        out.append(float((np.abs(psi) ** 2 * NORM).sum()))
    return out

if __name__ == "__main__":
    alphas = np.linspace(0.001, 0.999, 999); spread = np.array([evolve(al)[-1] for al in alphas])
    recs = {}
    for line in open(os.path.join(OUT, "resonance3.jsonl"), encoding="utf-8"):
        r = json.loads(line); recs[r["q"]] = r
    recs = [recs[q] for q in sorted(recs)]
    def theta_of(rep):
        z = complex(rep[0] - rep[1] / 2, rep[1] * math.sqrt(3) / 2); zc = z.conjugate(); return (np.angle(zc / z) / (2 * math.pi)) % 1
    th = [theta_of(r["rep"]) for r in recs]; th6 = [r["theta6"] for r in recs]
    def sample(al): return float(np.interp(al, alphas, spread))
    s_th = np.array([sample(t) for t in th]); s_th6 = np.array([sample(t) for t in th6]); cls = np.array([r["ncls"] for r in recs], float)
    print("hex QKR, L=%d, K=%.1f, %d kicks: <N> range over alpha: %.1f .. %.1f  (saturation ~ %.0f)" % (L, K, NKICK, spread.min(), spread.max(), NORM.mean()))
    # local maxima of the spreading profile, with nearest small rational
    from math import gcd
    peaks = [i for i in range(2, len(alphas) - 2) if spread[i] > spread[i-1] and spread[i] > spread[i+1] and spread[i] > spread[i-2] and spread[i] > spread[i+2]]
    peaks = sorted(peaks, key=lambda i: -spread[i])[:16]
    def near_rat(x, qmax=12): return min(((abs(x - h / q), h, q) for q in range(1, qmax + 1) for h in range(0, q + 1) if gcd(h, q) == 1), key=lambda t: t[0])
    print("strongest resonance peaks (alpha, <N>, nearest h/q with q<=12):")
    for i in sorted(peaks):
        d, h, q = near_rat(alphas[i]); print("   alpha=%.3f  <N>=%6.1f   ~ %d/%d (off by %.3f)" % (alphas[i], spread[i], h, q, d))
    print("median <N> over alpha: %.1f ; at exact 1/2: %.1f ; at 1/3: %.1f ; at 1/4: %.1f" % (np.median(spread), evolve(0.5)[-1], evolve(1/3)[-1], evolve(0.25)[-1]))
    print("corr(log <N> at alpha=theta6, log classical count) = %.3f ;  at alpha=theta: %.3f" % (np.corrcoef(np.log(s_th6), np.log(cls))[0, 1], np.corrcoef(np.log(s_th), np.log(cls))[0, 1]))
    print("corr(log <N> at alpha=theta6, log proximity(theta6)) = %.3f" % np.corrcoef(np.log(s_th6), np.log([max(1 / (q * q * max(abs(t * q - round(t * q)), 1e-12)) for q in range(1, 31)) for t in th6]))[0, 1])

    fig, ax = plt.subplots(2, 1, figsize=(13, 9), sharex=True)
    ax[0].plot(alphas, spread, "k-", lw=0.8); ax[0].set_yscale("log"); ax[0].set_ylabel("<N(z)> after %d kicks" % NKICK)
    ax[0].set_title("Hex-lattice quantum kicked rotor: spreading vs kinetic phase τ/2π  (resonances at rationals)")
    for t in th6: ax[0].axvline(t, color="C3", lw=0.6, alpha=0.5)
    for r in recs:
        if r["ncls"] > 400: ax[0].annotate("p%d" % r["q"], (r["theta6"], spread.max() * 1.1), fontsize=8, ha="center", color="C3")
    ax[0].text(0.01, 0.92, "red: θ₆ of the 59 primes", transform=ax[0].transAxes, color="C3", fontsize=9)
    ax[1].plot(alphas, spread, "k-", lw=0.8); ax[1].set_yscale("log"); ax[1].set_ylabel("<N(z)> after %d kicks" % NKICK); ax[1].set_xlabel("τ / 2π")
    for t in th: ax[1].axvline(t, color="C0", lw=0.6, alpha=0.5)
    ax[1].text(0.01, 0.92, "blue: θ (full angle) of the 59 primes", transform=ax[1].transAxes, color="C0", fontsize=9)
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "hex_qkr.png"), dpi=130); print("wrote hex_qkr.png")
