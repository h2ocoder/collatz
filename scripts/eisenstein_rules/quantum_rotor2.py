"""Quantum rotor from the Eisenstein resonance map, second pass.
Fixes vs quantum_rotor.py: no edge filter (IPR over all Floquet states); perturbative kick strength;
the small-divisor sum computed directly from the kick's Fourier modes; short-time spreading;
a coarse-grained kick variant (low-pass to |k| <= KMAX) to isolate the small-divisor mechanism.
"""
import sys, os, math, cmath, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from quantum_rotor import lattice_kick, floquet, M, NG, LMODES, proximity, conj, dist
from explore import to_complex
import quantum_rotor as QR
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
KMAX = 60

def xi_all(U):
    w, v = np.linalg.eig(U); P = np.abs(v) ** 2; P /= P.sum(axis=0, keepdims=True)
    return float(np.median(1 / (P ** 2).sum(axis=0)))

def small_divisor_sum(V, theta, only6=True):
    Vh = np.fft.fft(V) / NG; S = 0.0
    for k in range(1, M + 1):
        if only6 and k % 6: continue
        S += 2 * abs(Vh[k]) ** 2 * k * k / abs(1 - cmath.exp(2j * math.pi * k * theta)) ** 2
    return S

def lowpass(V, kmax):
    Vh = np.fft.fft(V); k = np.fft.fftfreq(NG, 1 / NG); Vh[np.abs(k) > kmax] = 0
    return np.fft.ifft(Vh).real

def spread_time(U, frac=0.25, nmax=400):
    psi = np.zeros(NG, complex); psi[M] = 1.0; l = LMODES
    for t in range(nmax): psi = U @ psi
    return float((np.abs(psi) ** 2 * l * l).sum())

recs = {}
for line in open(os.path.join(OUT, "resonance3.jsonl"), encoding="utf-8"):
    r = json.loads(line); recs[r["q"]] = r
recs = [recs[q] for q in sorted(recs)]

V31 = lattice_kick((6, 1)); Vh = np.abs(np.fft.fft(V31))[: M + 1]
print("Fourier content of the raw lattice kick (p31): |V_k| rms over k in [1,12]: %.4f  [13,60]: %.4f  [61,192]: %.4f  -> roughly white"
      % (Vh[1:13].mean(), Vh[13:61].mean(), Vh[61:].mean()))
print("fraction of weight in k = 0 mod 6: %.4f" % (Vh[6::6].sum() / Vh[1:].sum()))

for K in (0.5, 2.0):
    QR.K = K
    print("\n=== K = %.1f ===" % K)
    print("%5s %7s %9s %9s %9s %9s %11s %7s" % ("p", "theta6", "xi_raw", "xi_lp", "xi_scr", "S6_lp", "prox6", "classes"))
    rows = []
    for r in recs:
        rep = tuple(r["rep"]); rho = to_complex(conj(rep)) / to_complex(rep); theta = (cmath.phase(rho) / (2 * math.pi)) % 1
        V = lattice_kick(rep); Vlp = lowpass(V, KMAX); Vs = lattice_kick(rep, scramble=True)
        xi_raw = xi_all(floquet(V, theta)); xi_lp = xi_all(floquet(Vlp, theta)); xi_scr = xi_all(floquet(Vs, theta))
        S6 = small_divisor_sum(Vlp, theta); S1s = small_divisor_sum(Vs, theta, only6=False)
        rows.append(dict(q=r["q"], theta6=r["theta6"], theta=theta, xi_raw=xi_raw, xi_lp=xi_lp, xi_scr=xi_scr, S6=S6, S1s=S1s,
                         prox6=proximity(r["theta6"]), prox1=proximity(theta), ncls=r["ncls"]))
        if r["q"] in (7, 43, 97, 181, 409, 457, 619, 631, 691):
            print("%5d %7.4f %9.1f %9.1f %9.1f %9.2f %11.1f %7d" % (r["q"], r["theta6"], xi_raw, xi_lp, xi_scr, S6, rows[-1]["prox6"], r["ncls"]))
    def corr(a, b): return float(np.corrcoef(np.log(np.array(a, float)), np.log(np.array(b, float)))[0, 1])
    g = lambda key: [x[key] for x in rows]
    print("  corr(log xi_raw, log prox6) = %+.3f   corr(log xi_raw, log classes) = %+.3f" % (corr(g("xi_raw"), g("prox6")), corr(g("xi_raw"), g("ncls"))))
    print("  corr(log xi_lp,  log prox6) = %+.3f   corr(log xi_lp,  log classes) = %+.3f   corr(log xi_lp, log S6_lp) = %+.3f"
          % (corr(g("xi_lp"), g("prox6")), corr(g("xi_lp"), g("ncls")), corr(g("xi_lp"), g("S6"))))
    print("  corr(log xi_scr, log prox6) = %+.3f   corr(log xi_scr, log prox(theta)) = %+.3f   corr(log xi_scr, log S1_scr) = %+.3f"
          % (corr(g("xi_scr"), g("prox6")), corr(g("xi_scr"), g("prox1")), corr(g("xi_scr"), g("S1s"))))
    print("  corr(log S6_lp, log prox6) = %+.3f   corr(log S6_lp, log classes) = %+.3f" % (corr(g("S6"), g("prox6")), corr(g("S6"), g("ncls"))))
    top = sorted(rows, key=lambda x: -x["xi_lp"])[:6]
    print("  most extended (low-pass kick): " + ", ".join("p%d (xi %.0f, theta6 %.3f)" % (x["q"], x["xi_lp"], x["theta6"]) for x in top))
    if K == 0.5: ROWS = rows

# spreading times (K=0.5, low-pass kick) for contrasting primes
QR.K = 0.5
print("\nkicks to reach 25%% of saturation (low-pass kick, K=0.5):")
for q in (181, 619, 409, 97, 43, 457, 577, 691):
    r = next(r for r in recs if r["q"] == q); rep = tuple(r["rep"]); rho = to_complex(conj(rep)) / to_complex(rep); theta = (cmath.phase(rho) / (2 * math.pi)) % 1
    t = spread_time(floquet(lowpass(lattice_kick(rep), KMAX), theta))
    print("  p%-4d theta6 %.4f prox6 %6.1f  classes %4d  -> <l^2> = %.1f" % (q, r["theta6"], proximity(r["theta6"]), r["ncls"], t))

fig, ax = plt.subplots(1, 3, figsize=(19, 5.5))
ax[0].scatter([x["prox6"] for x in ROWS], [x["xi_raw"] for x in ROWS], s=22, color="C7", label="raw lattice kick")
ax[0].scatter([x["prox6"] for x in ROWS], [x["xi_lp"] for x in ROWS], s=30, color="C0", label="coarse-grained kick (|k| ≤ 60)")
ax[0].scatter([x["prox6"] for x in ROWS], [x["xi_scr"] for x in ROWS], s=18, marker="x", color="C3", label="scrambled kick (control)")
for x in ROWS:
    if x["prox6"] > 12: ax[0].annotate("p%d" % x["q"], (x["prox6"], x["xi_lp"]), fontsize=7, textcoords="offset points", xytext=(3, 2))
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel("Diophantine proximity of θ₆"); ax[0].set_ylabel("Floquet localisation length ξ (modes), K=0.5"); ax[0].legend(fontsize=8)
ax[0].set_title("localisation vs θ₆")
ax[1].scatter([x["S6"] for x in ROWS], [x["xi_lp"] for x in ROWS], s=30)
ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("small-divisor sum Σ_m |V̂₆ₘ|²(6m)²/|1−e^{2πi m θ₆}|²"); ax[1].set_ylabel("ξ (coarse-grained kick)")
ax[1].set_title("mechanism check: ξ vs small divisors")
ax[2].scatter([x["ncls"] for x in ROWS], [x["xi_lp"] for x in ROWS], s=30)
for x in ROWS:
    if x["ncls"] > 400: ax[2].annotate("p%d" % x["q"], (x["ncls"], x["xi_lp"]), fontsize=7, textcoords="offset points", xytext=(3, 2))
ax[2].set_xscale("log"); ax[2].set_yscale("log"); ax[2].set_xlabel("classical cycle classes"); ax[2].set_ylabel("ξ (coarse-grained kick)"); ax[2].set_title("quantum ξ vs classical count")
plt.tight_layout(); plt.savefig(os.path.join(OUT, "quantum_rotor2.png"), dpi=130); print("wrote quantum_rotor2.png")
