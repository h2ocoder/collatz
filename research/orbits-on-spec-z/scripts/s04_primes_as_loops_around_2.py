"""S4. The dropping class of a prime is its Frobenius in the tower branched at 2.

For an odd prime p the dropping class depends only on p mod 2^e, and p mod 2^e
is the Frobenius element of p in Gal(Q(zeta_{2^e})/Q) = (Z/2^e)^x.  So "which
dropping class is p in" is a Chebotarev question, and the generalised Riemann
hypothesis for the Dirichlet characters of 2-power conductor says how well the
primes fill each class.

Under GRH and linear independence of the zeros (Rubinstein and Sarnak 1994),
for a set D of odd residues mod q = 2^m,

    E_D(x) = (pi_D(x) - |D|/phi(q) * pi_odd(x)) * log(x) / sqrt(x)

has, in logarithmic scale, mean  mu_D  = -(1/phi) * sum_{a in D} c(a),
                          variance  V_D = (1/phi^2) * sum_{chi != chi0} |D^(chi)|^2 b(chi),
with c(a) = 3 if a = 1 mod 8, else -1          (the prime squares),
     b(chi) = sum over zeros of 1/(1/4 + gamma^2)
            = log(q*/pi) - gamma_E - (1 + chi(-1)) log 2 + 2 Re L'/L(1, chi).

Parts
  A  b(chi) for every character mod 2^16, from Hurwitz zeta expansions; checks.
  B  primes below 10^9 by residue mod 2^16, at 61 checkpoints from 10^6.
  C  each dropping class: predicted mean and spread against the observed E_D(x).
  D  hyper-uniformity: chi-square per degree of freedom over residue classes
     mod 2^m against the prediction (B(q) + 3) / (phi - 1) / log x.
  E  figure.
"""
from __future__ import annotations

import math
import time

import numpy as np

import slib
from slib import hstyle

plt = hstyle.plt
hstyle.apply()

M = 16
Q = 1 << M
PHI = Q // 2
T_LEN = Q // 4                 # order of 5 mod 2^M
X_MAX = 10 ** 9
EULER = 0.5772156649015329


# ---------------------------------------------------------------------------
# A. characters mod 2^M and b(chi)
# ---------------------------------------------------------------------------

def group_coordinates():
    """a = (-1)^eps * 5^t mod Q  ->  arrays eps[a], t[a] for odd a."""
    eps = np.zeros(Q, dtype=np.int64)
    tt = np.zeros(Q, dtype=np.int64)
    v = 1
    for t in range(T_LEN):
        eps[v] = 0
        tt[v] = t
        eps[Q - v] = 1
        tt[Q - v] = t
        v = v * 5 % Q
    return eps, tt


def psi_and_gamma1(x, N=2000):
    """Digamma psi(x) and the Stieltjes constant gamma_1(x), 0 < x < 1, by Euler-Maclaurin."""
    n = np.arange(N, dtype=np.float64)
    psi = np.empty_like(x)
    g1 = np.empty_like(x)
    for i0 in range(0, len(x), 4096):
        xs = x[i0:i0 + 4096, None] + n[None, :]
        y = x[i0:i0 + 4096] + N
        ly = np.log(y)
        psi[i0:i0 + 4096] = ly - 1 / (2 * y) - 1 / (12 * y ** 2) + 1 / (120 * y ** 4) - (1 / xs).sum(axis=1)
        f = ly / y
        f1 = (1 - ly) / y ** 2
        f3 = (11 - 6 * ly) / y ** 4
        g1[i0:i0 + 4096] = (np.log(xs) / xs).sum(axis=1) - ly ** 2 / 2 + f / 2 - f1 / 12 + f3 / 720
    return psi, g1


def character_transform(vals, eps, tt):
    """sum_a chi(a) vals[a] for every character chi_{eta,u}(a) = (-1)^(eps*eta) e(u t / T_LEN).

    Returns an array [2, T_LEN] indexed by (eta, u).
    """
    odd = np.arange(1, Q, 2)
    G = np.zeros((2, T_LEN), dtype=np.complex128)
    np.add.at(G, (eps[odd], tt[odd]), vals[odd])
    F = np.fft.ifft(G, axis=1) * T_LEN            # sum_t G[eps, t] e(+u t / T_LEN)
    return np.stack([F[0] + F[1], F[0] - F[1]])   # eta = 0, 1


def conductors():
    """Conductor exponent j (conductor 2^j) of chi_{eta,u}; 0 for the principal character."""
    cond = np.zeros((2, T_LEN), dtype=np.int64)
    for u in range(1, T_LEN):
        v = (u & -u).bit_length() - 1             # 2-adic valuation of u
        ell = (M - 2) - v                          # the character on <5> has order 2^ell
        cond[:, u] = ell + 2
    cond[1, 0] = 2                                 # chi_{-4}
    cond[0, 0] = 0
    return cond


def b_of_characters(eps, tt):
    x = np.zeros(Q)
    odd = np.arange(1, Q, 2)
    psi, g1 = psi_and_gamma1(odd / Q)
    vpsi = np.zeros(Q)
    vg1 = np.zeros(Q)
    vpsi[odd] = psi
    vg1[odd] = g1
    Spsi = character_transform(vpsi, eps, tt)
    Sg1 = character_transform(vg1, eps, tt)
    L1 = -Spsi / Q
    Lp = -math.log(Q) * L1 - Sg1 / Q
    cond = conductors()
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = Lp / L1
    eta = np.array([0, 1])[:, None]
    b = cond * math.log(2) - math.log(math.pi) - EULER - 2 * (1 - eta) * math.log(2) + 2 * ratio.real
    b[0, 0] = 0.0                                  # principal character: not used
    return b, L1, ratio, cond


# ---------------------------------------------------------------------------
# B. primes by residue mod 2^M
# ---------------------------------------------------------------------------

def base_primes(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.flatnonzero(s)


def prime_residue_histograms(checkpoints):
    """Histogram of odd primes <= x by residue mod Q, at each checkpoint x (ascending)."""
    bp = base_primes(int(X_MAX ** 0.5) + 1)
    bp = bp[bp > 2]
    SEG = 1 << 25                                   # odd numbers per segment
    hist = np.zeros(Q, dtype=np.int64)
    out = []
    ci = 0
    lo = 1                                          # segment covers odd numbers lo, lo+2, ...
    while lo <= X_MAX and ci < len(checkpoints):
        hi = min(lo + 2 * SEG, X_MAX + 2)
        size = (hi - lo + 1) // 2
        seg = np.ones(size, dtype=bool)
        if lo == 1:
            seg[0] = False                          # 1 is not prime
        for p in bp:
            p = int(p)
            if p * p >= hi:
                break
            start = max(p * p, ((lo + p - 1) // p) * p)
            if start % 2 == 0:
                start += p
            seg[(start - lo) // 2::p] = False
        primes = np.flatnonzero(seg) * 2 + lo
        while ci < len(checkpoints) and checkpoints[ci] < hi:
            part = primes[primes <= checkpoints[ci]]
            h = hist + np.bincount(part & (Q - 1), minlength=Q)
            out.append(h)
            ci += 1
        hist += np.bincount(primes & (Q - 1), minlength=Q)
        lo = hi if hi % 2 == 1 else hi + 1
    return out


def main():
    t0 = time.time()
    out = {}

    # ---- A ---------------------------------------------------------------
    eps, tt = group_coordinates()
    b, L1, ratio, cond = b_of_characters(eps, tt)
    out["A_characters"] = {
        "modulus": Q,
        "L(1,chi_-4)": [float(L1[1, 0].real), math.pi / 4],
        "L'/L(1,chi_-4)": float(ratio[1, 0].real),
        "b(chi_-4)": float(b[1, 0]),
        "b_min_over_nonprincipal": float(b.ravel()[1:].min()),
        "mean_b_by_conductor_exponent": {int(j): float(b[cond == j].mean()) for j in range(2, M + 1)},
    }
    print("A:", out["A_characters"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- B ---------------------------------------------------------------
    checkpoints = [int(round(10 ** (6 + i / 20))) for i in range(61)]
    hists = prime_residue_histograms(checkpoints)
    pi_odd = np.array([int(h.sum()) for h in hists])
    out["B_primes"] = {"x_max": X_MAX, "pi(10^9)": int(pi_odd[-1]) + 1, "checkpoints": len(checkpoints)}
    assert pi_odd[-1] + 1 == 50847534, pi_odd[-1]
    print("B:", out["B_primes"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- C. dropping classes ----------------------------------------------
    classes = {}
    for w in slib.dropping_words(10, e_max=M):
        d = slib.word_data(w)
        if d["s"] == 0:
            continue
        classes.setdefault(d["s"], []).append(d)
    xs = np.array(checkpoints, dtype=np.float64)
    norm = np.log(xs) / np.sqrt(xs)
    rows = []
    curves = {}
    a_all = np.arange(Q)
    cvals = np.where(a_all % 8 == 1, 3.0, -1.0)
    for s in sorted(classes):
        e = classes[s][0]["e"]
        ind = np.zeros(Q)
        for d in classes[s]:
            ind[d["r"]::1 << e] = 1.0
        size = int(ind.sum())
        rho = size / PHI
        # chi-bar transform of the indicator has the same absolute values as the chi transform
        Fh = character_transform(ind, eps, tt)
        w2 = np.abs(Fh) ** 2
        w2[0, 0] = 0.0
        V = float((w2 * b).sum()) / PHI ** 2
        mu = -float((ind * cvals).sum()) / PHI
        E = np.array([(h * ind).sum() - rho * po for h, po in zip(hists, pi_odd)]) * norm
        curves[s] = E
        # which conductors carry the class
        by_cond = {int(j): float(w2[cond == j].sum()) for j in range(2, M + 1)}
        tot = sum(by_cond.values())
        rows.append({
            "s": s, "class_k": e + s, "modulus_exponent_e": e,
            "residues_mod_2^e": len(classes[s]), "density_among_odd": rho,
            "share_of_residues_1_mod_8": float((ind * (a_all % 8 == 1)).sum()) / size,
            "predicted_mean": mu, "predicted_std": math.sqrt(V),
            "observed_mean_over_log_window": float(E.mean()),
            "observed_min_max": [float(E.min()), float(E.max())],
            "observed_at_1e7_1e8_1e9": [float(E[20]), float(E[40]), float(E[60])],
            "excess_primes_at_1e7_1e8_1e9": [float(E[i] / norm[i]) for i in (20, 40, 60)],
            "poisson_std_in_same_units_at_1e9": float(math.sqrt(rho * (1 - rho) * pi_odd[-1]) * norm[-1]),
            "spectral_weight_by_conductor_exponent": {j: v / tot for j, v in by_cond.items() if v / tot > 1e-9},
        })
        print("C:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in rows[-1].items()
                     if k not in ("spectral_weight_by_conductor_exponent",)}, flush=True)
    out["C_dropping_classes"] = rows

    # ---- D. hyper-uniformity ------------------------------------------------
    hyper = []
    for m in range(3, M + 1):
        q = 1 << m
        phi = q // 2
        Bq = float(b[cond <= m].sum())             # characters of conductor dividing 2^m (principal has b = 0)
        row = {"m": m, "phi": phi, "B(q)": Bq, "B(q)/phi": Bq / phi}
        for label, i in (("1e7", 20), ("1e8", 40), ("1e9", 60)):
            h = hists[i].reshape(Q // q, q).sum(axis=0)[1::2]
            exp = pi_odd[i] / phi
            chi2 = float(((h - exp) ** 2 / exp).sum())
            x = xs[i]
            pred = (Bq + 3) / (phi - 1) * x / (pi_odd[i] * math.log(x) ** 2)
            row[f"chi2_per_dof_{label}"] = chi2 / (phi - 1)
            row[f"predicted_{label}"] = pred
        hyper.append(row)
        print("D:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    out["D_hyperuniformity"] = hyper

    # ---- E. figure ------------------------------------------------------------
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 4.6))
    ax = axs[0]
    row3 = rows[0]
    ax.axhline(0, color=hstyle.AXIS, lw=1)
    ax.plot(xs, curves[1], color=hstyle.BLUE, label="observed")
    ax.axhline(row3["predicted_mean"], color=hstyle.ORANGE, lw=1.4, label="predicted mean  −1/2")
    ax.axhspan(row3["predicted_mean"] - row3["predicted_std"], row3["predicted_mean"] + row3["predicted_std"],
               color=hstyle.ORANGE, alpha=0.15, lw=0)
    ax.set_xscale("log")
    ax.set_xlabel("x")
    ax.set_ylabel("excess primes, in units of √x / log x")
    ax.set_title("Class 3 (p ≡ 1 mod 4) runs behind")
    ax.legend()

    ax = axs[1]
    ss = [r["s"] for r in rows]
    mu = np.array([r["predicted_mean"] for r in rows])
    sd = np.array([r["predicted_std"] for r in rows])
    ob = np.array([r["observed_mean_over_log_window"] for r in rows])
    lo_ = np.array([r["observed_min_max"][0] for r in rows])
    hi_ = np.array([r["observed_min_max"][1] for r in rows])
    po = np.array([r["poisson_std_in_same_units_at_1e9"] for r in rows])
    xpos = np.arange(len(ss))
    ax.axhline(0, color=hstyle.AXIS, lw=1)
    ax.bar(xpos - 0.2, 2 * sd, 0.36, bottom=mu - sd, color=hstyle.ORANGE, alpha=0.35, lw=0, label="predicted mean ± spread")
    ax.plot(xpos - 0.2, mu, "_", color=hstyle.ORANGE, ms=14, mew=2)
    ax.vlines(xpos + 0.2, lo_, hi_, color=hstyle.BLUE, lw=3, alpha=0.5, label="observed range, 10⁶ to 10⁹")
    ax.plot(xpos + 0.2, ob, "o", color=hstyle.BLUE, ms=4)
    ax.set_xticks(xpos)
    ax.set_xticklabels([str(r["class_k"]) for r in rows])
    ax.set_xlabel("dropping class k")
    ax.set_ylabel("excess primes, in units of √x / log x")
    ax.set_title("Every class: the excess is of square-root size")
    ax.legend(loc="lower right")

    ax = axs[2]
    ms = [r["m"] for r in hyper]
    for label, col in (("1e7", hstyle.AQUA), ("1e8", hstyle.ORANGE), ("1e9", hstyle.BLUE)):
        ax.plot(ms, [r[f"chi2_per_dof_{label}"] for r in hyper], "o", color=col, label=f"observed, x = 10^{label[-1]}")
        ax.plot(ms, [r[f"predicted_{label}"] for r in hyper], "-", color=col, lw=1.2)
    ax.axhline(1, color=hstyle.INK2, lw=1, ls="--")
    ax.text(3.1, 1.02, "independent sampling", color=hstyle.INK2, fontsize=8, va="bottom")
    ax.set_xlabel("m  (residue classes mod 2^m)")
    ax.set_ylabel("chi-square per degree of freedom")
    ax.set_title("Primes fill the classes more evenly than chance")
    ax.legend()
    fig.tight_layout()
    hstyle.save(fig, slib.RESULTS / "s04_primes_as_loops_around_2.png")

    out["seconds"] = time.time() - t0
    slib.save_json("s04_primes_as_loops_around_2", out)


if __name__ == "__main__":
    main()
