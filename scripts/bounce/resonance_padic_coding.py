"""Bosio-Vivaldi 'Theorem 1' for the Eisenstein resonance map.

Bosio & Vivaldi (Nonlinearity 13, 2000; Vivaldi, AIP Conf. Proc. 826, 2006, Thm 1) prove for
the discretised rotation with lambda = q/p (p prime) that two lattice points have the same
k-symbol code iff they are congruent modulo a lattice L_k of index p^k.  Here the symbol is
the kick c(z) (equivalently z mod p) of the resonance step z -> (mu z + c(z))/p, mu = pbar.
Claim (by induction, mu coprime to p): same k-code  <=>  z1 = z2 (mod p^k Z[w]).
This script checks the claim exhaustively in a window for p7, p13, p19 and k = 1..3, and that
every k-code is realised (complete symbolic dynamics on N(p) symbols, cylinder density N(p)^-k).
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'eisenstein_rules'))
from explore import mul, add, norm
from modulus_scan2 import Prime, Modulus, small_rep

def conj(z): return (z[0] - z[1], -z[1])
def divides(P, z):
    """P | z in Z[w]:  z * conj(P) / N(P) integral."""
    t = mul(z, conj(P)); n = norm(P)
    return t[0] % n == 0 and t[1] % n == 0

for q, (a, b) in {7: (3, 1), 13: (4, 1), 19: (5, 2)}.items():
    p = Prime(f"p{q}", (a, b)); M = Modulus(p.name, [p]); mu = conj(p.p); negmu = (-mu[0], -mu[1])
    def step(z):
        c = small_rep(mul(negmu, z), M.m, M.N)
        return p.div(add(mul(mu, z), c)), c
    R = 45 if q < 19 else 60
    pts = [(x, y) for x in range(-R, R + 1) for y in range(-R, R + 1) if not p.divides((x, y))]
    for k in (1, 2, 3):
        Pk = (1, 0)
        for _ in range(k): Pk = mul(Pk, p.p)
        codes = {}
        for z in pts:
            w = z; code = []
            ok = True
            for _ in range(k):
                if p.divides(w): ok = False; break      # orbit hit a p-multiple: code undefined in the pure resonance step
                w, c = step(w); code.append(c)
            if ok: codes.setdefault(tuple(code), []).append(z)
        # check: same code => congruent mod p^k (test each class against its first member), and different codes => not congruent
        bad_same = sum(1 for cl in codes.values() for z in cl[1:] if not divides(Pk, (z[0] - cl[0][0], z[1] - cl[0][1])))
        reps = [cl[0] for cl in codes.values()]
        bad_diff = sum(1 for i in range(len(reps)) for j in range(i + 1, len(reps))
                       if divides(Pk, (reps[i][0] - reps[j][0], reps[i][1] - reps[j][1])))
        n_codes = len(codes); expected = (q - 1) * q ** (k - 1)   # first symbol: z coprime -> q-1 nonzero kicks; later symbols free
        print(f"p{q} k={k}: points with full code {sum(len(c) for c in codes.values()):6d}; distinct codes {n_codes:5d} "
              f"(expected (N-1)N^(k-1) = {expected}); same-code-not-congruent {bad_same}; different-code-but-congruent {bad_diff}")
print("\n0/0 everywhere => k-code <=> residue mod p^k Z[w]  (Bosio-Vivaldi Thm 1 with L_k = p^k Z[w]); all codes realised => complete symbolic dynamics.")
print("Note the first symbol is never 0 because z is coprime to p; after the first step the orbit may land in pZ[w] (prob ~1/N(p)), where the FULL rule divides instead.")
