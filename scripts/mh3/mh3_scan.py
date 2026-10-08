"""Where does MH3 bind?  A scan over imaginary quadratic fields.

For a Hydra map on O_K with Lambda = (pi) prime of norm q (so p = q branches: one
"divide" branch z -> z/pi and q-1 "multiply" branches z -> (m z + c_j)/pi):

    ||r_0||_Mink = 1/|pi|,   ||r_j||_Mink = |m|/|pi|   (j != 0)
    rho_H = |m|^(q-1) / |pi|^q

    MH1:  rho_H < 1
    MH3:  (q-1)^2 rho_H^d < 1,  d = [K:Q] = 2 here

Call the map GENUINE if some branch grows the norm, i.e. |m| > |pi|  (N(m) > q).
A map with no growing branch is just a disguised division and converges trivially.

Question: for which (K, pi, m) do MH1 and MH3 both hold with a genuine map?
"""

import math
from itertools import product

from sympy import isprime, primerange


def ring(D):
    """O_K for K = Q(sqrt(-D)), D squarefree > 0. Returns (tau_label, norm_fn)."""
    if (-D) % 4 == 1:
        # O_K = Z[(1+sqrt(-D))/2];  N(a+b*tau) = a^2 + ab + (1+D)/4 b^2
        c = (1 + D) // 4
        return f"Z[(1+sqrt(-{D}))/2]", (lambda a, b, c=c: a * a + a * b + c * b * b)
    return f"Z[sqrt(-{D})]", (lambda a, b, D=D: a * a + D * b * b)


def elements(nf, R=6):
    out = {}
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            n = nf(a, b)
            if n > 0:
                out.setdefault(n, []).append((a, b))
    return out


SQUAREFREE = [1, 2, 3, 5, 6, 7, 11, 15, 19, 23, 31, 43, 67, 163]
print("Scan: imaginary quadratic fields, d = 2.  GENUINE means N(m) > N(pi).")
print(f"{'field':>22} {'N(pi)=q':>8} {'N(m)':>6} {'rho_H':>9} {'MH1':>5} {'(q-1)^2 rho^2':>14} {'MH3':>5}")
hits = []
for D in SQUAREFREE:
    name, nf = ring(D)
    els = elements(nf)
    for q in sorted(els):
        if not isprime(q):
            continue                      # want Lambda prime, index p = q
        for Nm in sorted(els):
            if Nm <= q:
                continue                  # require genuine growth
            if Nm > 60:
                continue
            if Nm % q == 0:
                continue                  # m must be coprime to pi
            rho = (Nm ** 0.5) ** (q - 1) / (q ** 0.5) ** q
            mh1 = rho < 1
            mh3v = (q - 1) ** 2 * rho ** 2
            if mh1:
                hits.append((name, q, Nm, rho, mh1, mh3v, mh3v < 1))
for h in sorted(hits, key=lambda x: (not x[6], x[1], x[2]))[:18]:
    name, q, Nm, rho, mh1, mh3v, mh3 = h
    print(f"{name:>22} {q:>8} {Nm:>6} {rho:>9.5f} {str(mh1):>5} {mh3v:>14.5f} {str(mh3):>5}")

print(f"\n  MH1-satisfying genuine maps found: {len(hits)}")
print(f"  of which MH3 also holds:           {sum(1 for h in hits if h[6])}")

print("\nWHY.  With all multiply-branches sharing m:")
print("   MH1: N(m)^(q-1) < q^q          MH3: N(m)^(q-1) < q^q/(q-1)^2")
print("   genuine: N(m) > q  =>  N(m)^(q-1) > q^(q-1)")
print("   so MH3 + genuine needs  q^(q-1) (q-1)^2 < q^q,  i.e.  (q-1)^2 < q.")
for q in range(2, 7):
    print(f"     q={q}: (q-1)^2 = {(q-1)**2:>2}  vs  q = {q:>2}   -> {'possible' if (q-1)**2 < q else 'IMPOSSIBLE'}")
print("\n   => for d = 2, MH3 with genuine growth forces q = 2, and then N(m) = 3.")
print("      A prime of norm 2 needs 2 non-inert; an element of norm 3 needs 3 non-inert.")
print(f"\n{'field':>22} {'2 non-inert?':>13} {'3 non-inert?':>13}  both?")
for D in SQUAREFREE:
    name, nf = ring(D)
    els = elements(nf)
    has2, has3 = 2 in els, 3 in els
    print(f"{name:>22} {str(has2):>13} {str(has3):>13}  {'YES <-- MH3 reachable' if has2 and has3 else ''}")
