"""Quantum kicked rotor built from the Eisenstein resonance map.

Classical step at resonance (N(mu)=N(p)):  z -> rho z + c(z)/p,  |rho| = 1,  rho = mu/p.
Quantisation on the circle of radius r:   U = exp(i K V(phi)) . R_theta
  R_theta = diag(exp(2 pi i l theta)) on angular-momentum modes l in [-M, M]   (exact rotation)
  V(phi)  = Re( c(z_phi)/p . e^{-i phi} ),  z_phi = nearest coprime lattice point to r e^{i phi}   (real lattice kick)
Prediction: c(uz) = u c(z)  =>  V has exact 6-fold symmetry  =>  only modes k = 0 mod 6  =>  small divisors
1 - exp(2 pi i m theta6).  Floquet eigenstates localised in l for Diophantine theta6, extended near rationals.
Control: scramble V (break the 6-fold symmetry) -> dependence should move from theta6 to theta.
"""
import sys, os, math, cmath, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, to_complex, UNITS
from modulus_scan2 import Prime, Modulus, small_rep
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
M = 192; NG = 2 * M; R_CIRCLE = 40.0; K = 3.0   # NG = 384 is divisible by 6 so the grid has exact 6-fold symmetry
LMODES = np.arange(-M, M)
def dist(x): return abs(x - round(x))
def conj(z): return (z[0] - z[1], -z[1])
def proximity(t, qmax=30): return max(1 / (q * q * max(dist(q * t), 1e-12)) for q in range(1, qmax + 1))

def nearest_lattice(w):
    """nearest Eisenstein integer to complex w (check the 4 cell corners)."""
    b = w.imag / (math.sqrt(3) / 2); a = w.real + b / 2
    best = None
    for da in (0, 1):
        for db in (0, 1):
            z = (math.floor(a) + da, math.floor(b) + db); d = abs(to_complex(z) - w)
            if best is None or d < best[0]: best = (d, z)
    return best[1]

def lattice_kick(rep, scramble=False, seed=0):
    """V(phi_j) on the NG-point angular grid at radius R_CIRCLE."""
    p = Prime("p", rep); Nm = p.N; pc = to_complex(rep); mu = conj(rep)
    V = np.zeros(NG)
    for j in range(NG):
        phi = 2 * math.pi * j / NG; w = R_CIRCLE * cmath.exp(1j * phi)
        z = nearest_lattice(w)
        if p.divides(z): continue                        # p | z: no expansion kick (unit-equivariant choice)
        c = small_rep(mul((-mu[0], -mu[1]), z), rep, Nm)
        V[j] = (to_complex(c) / pc * cmath.exp(-1j * phi)).real
    if scramble:
        rng = np.random.default_rng(seed); V = rng.permutation(V)   # same values, symmetry destroyed
    return V

def floquet(V, theta):
    """U in the l-basis: F . diag(e^{iKV}) . F^{-1} . diag(e^{2 pi i l theta})."""
    l = LMODES
    F = np.exp(1j * np.outer(np.arange(NG) * 2 * math.pi / NG, l)) / math.sqrt(NG)   # grid <- modes
    kick = F.conj().T @ (np.exp(1j * K * V)[:, None] * F)                              # modes -> modes
    return kick * np.exp(2j * math.pi * l * theta)[None, :]

def loc_length(U):
    """mean localisation length of Floquet eigenstates in the l basis (1 / IPR), excluding edge-touching states."""
    w, v = np.linalg.eig(U); P = np.abs(v) ** 2; P /= P.sum(axis=0, keepdims=True)
    ipr = (P ** 2).sum(axis=0); edge = P[:8, :].sum(axis=0) + P[-8:, :].sum(axis=0)
    ok = edge < 0.05
    xi = 1 / ipr
    return float(np.median(xi[ok])) if ok.sum() > 10 else float(np.median(xi)), float(ok.mean())

def spreading(U, n=300):
    psi = np.zeros(NG, complex); psi[M] = 1.0; l = LMODES; out = []
    for t in range(n):
        psi = U @ psi; out.append(float((np.abs(psi) ** 2 * l * l).sum()))
    return out

if __name__ == "__main__":
    recs = {}
    for line in open(os.path.join(OUT, "resonance3.jsonl"), encoding="utf-8"):
        r = json.loads(line); recs[r["q"]] = r
    recs = [recs[q] for q in sorted(recs)]

    # ---- symmetry check on one prime ----
    V = lattice_kick((6, 1)); Vh = np.abs(np.fft.rfft(V)); tot = Vh[1:].sum(); six = Vh[6::6].sum()
    print("kick symmetry check (p31): fraction of Fourier weight in modes k = 0 mod 6: %.4f   (rms kick %.3f)" % (six / tot, V.std()))

    print("\n%5s %8s %8s %9s %9s %10s %10s" % ("p", "theta", "theta6", "xi(latt)", "xi(scr)", "prox6", "classes"))
    rows = []
    for r in recs:
        rep = tuple(r["rep"]); rho = to_complex(conj(rep)) / to_complex(rep); theta = (cmath.phase(rho) / (2 * math.pi)) % 1
        V = lattice_kick(rep); xi, okf = loc_length(floquet(V, theta))
        Vs = lattice_kick(rep, scramble=True); xis, _ = loc_length(floquet(Vs, theta))
        rows.append(dict(q=r["q"], theta=theta, theta6=r["theta6"], xi=xi, xis=xis, prox6=proximity(r["theta6"]), prox1=proximity(theta), ncls=r["ncls"], okf=okf))
        print("%5d %8.4f %8.4f %9.2f %9.2f %10.1f %10d" % (r["q"], theta, r["theta6"], xi, xis, rows[-1]["prox6"], r["ncls"]))

    def corr(a, b):
        a = np.log(np.array(a, float)); b = np.log(np.array(b, float)); return float(np.corrcoef(a, b)[0, 1])
    print("\n=== correlations (log-log), 59 primes ===")
    print("  lattice kick:   corr(xi, proximity of theta6) = %.3f   corr(xi, proximity of theta) = %.3f   corr(xi, classical cycle count) = %.3f"
          % (corr([x["xi"] for x in rows], [x["prox6"] for x in rows]), corr([x["xi"] for x in rows], [x["prox1"] for x in rows]), corr([x["xi"] for x in rows], [x["ncls"] for x in rows])))
    print("  scrambled kick: corr(xi, proximity of theta6) = %.3f   corr(xi, proximity of theta) = %.3f"
          % (corr([x["xis"] for x in rows], [x["prox6"] for x in rows]), corr([x["xis"] for x in rows], [x["prox1"] for x in rows])))
    print("  fraction of eigenstates clear of the truncation edge (lattice kick): median %.2f" % np.median([x["okf"] for x in rows]))
    top = sorted(rows, key=lambda x: -x["xi"])[:6]; bot = sorted(rows, key=lambda x: x["xi"])[:6]
    print("  most extended: " + ", ".join("p%d (xi %.0f, theta6 %.3f)" % (x["q"], x["xi"], x["theta6"]) for x in top))
    print("  most localised: " + ", ".join("p%d (xi %.1f, theta6 %.3f)" % (x["q"], x["xi"], x["theta6"]) for x in bot))

    # ---- wavepacket spreading for two contrasting primes ----
    pair = [next(r for r in recs if r["q"] == 181), next(r for r in recs if r["q"] == 457)]
    spreads = {}
    for r in pair:
        rep = tuple(r["rep"]); rho = to_complex(conj(rep)) / to_complex(rep); theta = (cmath.phase(rho) / (2 * math.pi)) % 1
        spreads[r["q"]] = spreading(floquet(lattice_kick(rep), theta))
        print("  <l^2> after 300 kicks, p%d (theta6 %.4f): %.1f" % (r["q"], r["theta6"], spreads[r["q"]][-1]))

    fig, ax = plt.subplots(1, 3, figsize=(19, 5.5))
    ax[0].scatter([x["prox6"] for x in rows], [x["xi"] for x in rows], s=30, label="lattice kick (6-fold symmetric)")
    ax[0].scatter([x["prox6"] for x in rows], [x["xis"] for x in rows], s=18, marker="x", color="C3", label="scrambled kick (control)")
    for x in rows:
        if x["xi"] > np.percentile([y["xi"] for y in rows], 88): ax[0].annotate("p%d" % x["q"], (x["prox6"], x["xi"]), fontsize=7, textcoords="offset points", xytext=(3, 2))
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel("Diophantine proximity of θ₆"); ax[0].set_ylabel("Floquet localisation length ξ (modes)"); ax[0].legend(fontsize=8)
    ax[0].set_title("quantum rotor: localisation vs θ₆  (corr %.2f)" % corr([x["xi"] for x in rows], [x["prox6"] for x in rows]))
    ax[1].scatter([x["ncls"] for x in rows], [x["xi"] for x in rows], s=30)
    for x in rows:
        if x["ncls"] > 400: ax[1].annotate("p%d" % x["q"], (x["ncls"], x["xi"]), fontsize=7, textcoords="offset points", xytext=(3, 2))
    ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("classical cycle classes (R=60)"); ax[1].set_ylabel("ξ")
    ax[1].set_title("quantum ξ vs classical cycle count  (corr %.2f)" % corr([x["xi"] for x in rows], [x["ncls"] for x in rows]))
    for q, col in ((181, "C3"), (457, "C0")):
        ax[2].plot(range(1, 301), spreads[q], color=col, label="p%d  θ₆=%.3f" % (q, next(r for r in recs if r["q"] == q)["theta6"]))
    ax[2].set_xlabel("kicks"); ax[2].set_ylabel("<l²>"); ax[2].set_yscale("log"); ax[2].legend(); ax[2].set_title("wavepacket spreading: near-rational vs Diophantine θ₆")
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "quantum_rotor.png"), dpi=130); print("wrote quantum_rotor.png")
