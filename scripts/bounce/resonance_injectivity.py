"""Is the resonance map a lattice PERMUTATION (Vivaldi class) or a non-injective
map with contraction (Collatz class)?

Resonance step on z coprime to p (scripts/eisenstein_rules/modulus_scan2.make_rule):
    z -> (mu z + c(z)) / p,  mu = pbar,  c(z) = small_rep(-mu z mod p)  (kick depends on z mod p).
A collision (two z with the same image) needs mu (z1 - z2) = c2 - c1.  Since
|c| <= covering radius of pZ[w] = |p|/sqrt3, N(c2 - c1) <= 4N(p)/3 < 3N(p), and
c2 - c1 lies in mu Z[w], so c2 - c1 is 0 or an associate of pbar and z1 - z2 is a UNIT:
collisions can only occur between ADJACENT lattice points.  This script
  (1) enumerates all residue classes mod p and counts adjacent-class collisions exactly;
  (2) in a window of radius R counts distinct images, images divisible by p (extra
      contraction events of the full rule), and the kick set for p7 (claimed = {0, units}).
Uses the repo's own small_rep, so the numbers are for the map actually studied.
"""
import sys, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'eisenstein_rules'))
from explore import mul, add, norm, UNITS
from modulus_scan2 import Prime, Modulus, small_rep

def conj(z): return (z[0] - z[1], -z[1])
def is_split_prime(q): return q % 3 == 1 and all(q % d for d in range(2, int(q**0.5) + 1))
def eis_rep(q):
    for a in range(1, int(2*q**0.5) + 2):
        for b in range(0, a + 1):
            if norm((a, b)) == q: return (a, b)
    raise ValueError(q)

R = 60
print(f"{'N(p)':>5} {'kickmax^2':>9} {'adjacent collisions':>19} {'coprime z':>9} {'distinct images':>15} {'img div by p':>12} {'frac':>6}")
tot_coll = 0
for q in [q for q in range(7, 400) if is_split_prime(q)]:
    a, b = eis_rep(q); p = Prime(f"p{q}", (a, b)); M = Modulus(p.name, [p]); mu = conj(p.p)
    negmu = (-mu[0], -mu[1])
    # kick table over all residue classes (coordinates mod N(p) index a superset of classes)
    kick = {}
    for r0 in range(q):
        for r1 in range(q):
            z = (r0, r1)
            if p.divides(z): continue
            kick[z] = small_rep(mul(negmu, z), M.m, M.N)
    kmax2 = max(norm(c) for c in kick.values())
    # (1) exact collision count: z and z+u (u unit) with mu*u = c(z) - c(z+u)
    coll = 0
    for z, c in kick.items():
        for u in UNITS:
            z2 = ((z[0] + u[0]) % q, (z[1] + u[1]) % q)
            if z2 in kick and add(mul(mu, u), kick[z2]) == c: coll += 1
    tot_coll += coll
    # (2) window statistics
    imgs = set(); ncop = 0; ndiv = 0
    for x0 in range(-R, R + 1):
        for x1 in range(-R, R + 1):
            z = (x0, x1)
            if p.divides(z): continue
            ncop += 1
            c = kick[(x0 % q, x1 % q)]
            w = p.div(add(mul(mu, z), c))
            imgs.add(w)
            if p.divides(w): ndiv += 1
    print(f"{q:>5} {kmax2:>9} {coll:>19} {ncop:>9} {len(imgs):>15} {ndiv:>12} {ndiv/ncop:6.3f}")
    if q == 7:
        ks = sorted(set(kick.values()))
        print("      p7 kick set:", ks, " (0 and the six units?)", set(ks) == set([(0, 0)] + list(UNITS)))
print(f"\nTotal adjacent-class collisions over all primes tested: {tot_coll}  (0 => the resonance step is injective on coprime z)")
print("Images divisible by p: fraction ~ 1/N(p) would be the 'random' expectation; these are the contraction events that make the FULL rule non-invertible.")

# ---- figure: collision fraction and extra-division fraction vs N(p) ----
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
# re-collect the printed numbers (cheap: kick tables only + window counts already computed above are not stored, so recompute compactly)
rows = []
for q in [q for q in range(7, 400) if is_split_prime(q)]:
    a, b = eis_rep(q); p = Prime(f"p{q}", (a, b)); M = Modulus(p.name, [p]); mu = conj(p.p); negmu = (-mu[0], -mu[1])
    kick = {(r0, r1): small_rep(mul(negmu, (r0, r1)), M.m, M.N) for r0 in range(q) for r1 in range(q) if not p.divides((r0, r1))}
    coll = sum(1 for z, c in kick.items() for u in UNITS
               if ((z[0]+u[0]) % q, (z[1]+u[1]) % q) in kick and add(mul(mu, u), kick[((z[0]+u[0]) % q, (z[1]+u[1]) % q)]) == c)
    ncop = ndiv = 0
    for x0 in range(-R, R + 1):
        for x1 in range(-R, R + 1):
            z = (x0, x1)
            if p.divides(z): continue
            ncop += 1
            if p.divides(p.div(add(mul(mu, z), kick[(x0 % q, x1 % q)]))): ndiv += 1
    rows.append((q, coll / (q * q - 1), ndiv / ncop))
qs = [r[0] for r in rows]
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].bar(qs, [r[1] for r in rows], width=4, color="tab:red")
ax[0].set_xlabel("N(p)"); ax[0].set_ylabel("fraction of residue classes with a collision partner")
ax[0].set_title("Resonance step z -> (pbar z + c(z))/p is NOT injective\nfor about half the split primes (minimal-norm kick)")
ax[1].loglog(qs, [r[2] for r in rows], "o", label="images divisible by p (window R=60)")
ax[1].loglog(qs, [1 / q for q in qs], "-", label="1/N(p)")
ax[1].set_xlabel("N(p)"); ax[1].set_ylabel("fraction of coprime z"); ax[1].legend()
ax[1].set_title("Extra-division (contraction) events occur at the\nrandom rate 1/N(p): the full rule is dissipative")
plt.tight_layout(); plt.savefig(os.path.join(HERE, "resonance_injectivity.png"), dpi=130)
print("saved resonance_injectivity.png")
