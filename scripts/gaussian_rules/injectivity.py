"""Injectivity of the Z[i] resonance map F(z) = round(rho z), rho = pbar/p, for split primes.

F(z + p w) = F(z) + pbar w, so F induces f: Z[i]/(p) -> Z[i]/(pbar) on the q residues, and F is injective
iff f is a bijection (proof: f bijective => F(z1) = F(z2) forces z1 = z2 mod p, then w = 0; f(r1) = f(r2),
r1 != r2 => F(r2 - p w) = F(r1) for the w with F(r2) = F(r1) + pbar w).  Collision count K = q - #image(f).
Hex twin: scripts/bounce/langlands_loop/injectivity_* (injective iff q cuban 3t^2+3t+1 or a^2-a+1, Pluta et al.
JMIV 2018).  Square-lattice prior art to compare with: Nouvel-Remila 2005, Roussillon-Coeurjolly 2016
(bijective digitized rotations on Z^2).  Tests the families A = B+1 (q = 2k^2+2k+1, p nearest to the 45-degree
ray, D^2 = 2 dist^2 ... ) and B = 1 (q = k^2+1, nearest to the unit ray).
Writes injectivity.json / .log.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/injectivity.py [QMAX]
"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import gauss
from gauss import mul, conj, norm, small_rep, split_primes, Prime, Modulus, make_rule

LOG = os.path.join(HERE, "injectivity.log"); _f = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _f.write(s + "\n"); _f.flush()

def collisions(q, rep):
    p = Prime("p", rep); M = Modulus("p", [p]); mu = conj(rep); step = make_rule(M, mu); pb = conj(rep)
    img = set()
    for a in range(q):               # residues mod p: {a + 0 i} is a complete residue system since N(p) = q prime (Z[i]/p = F_q)
        z = (a, 0)
        w = (0, 0) if a == 0 else p.div(step(z))     # F(z) = (pbar z + c)/p ; F(0) = 0
        # residue of w mod pbar: pbar | x  <=>  x p = 0 mod q componentwise, so the class is (w p) mod q
        t = mul(w, rep); img.add((t[0] % q, t[1] % q))
    return q - len(img)

if __name__ == "__main__":
    QMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    sp = split_primes(5, QMAX); out = []
    famA = famB = inj = 0; inj_not_fam = []; fam_not_inj = []
    for q, rep in sp:
        A, B = rep; K = collisions(q, rep); isA = (A == B + 1); isB = (B == 1)
        out.append(dict(q=q, A=A, B=B, K=K, injective=(K == 0), A_eq_B1=isA, B_eq_1=isB))
        inj += (K == 0); famA += isA; famB += isB
        if K == 0 and not isA: inj_not_fam.append((q, rep, isB))
        if K > 0 and isA: fam_not_inj.append((q, rep, K))
    log("split primes 5 <= q <= %d: %d ; injective (K = 0): %d ; A = B+1 (q = 2k^2+2k+1): %d ; B = 1 (q = k^2+1): %d" % (QMAX, len(sp), inj, famA, famB))
    log("injective but not A = B+1: %s" % (inj_not_fam[:20] or "none"))
    log("A = B+1 but not injective: %s" % (fam_not_inj[:20] or "none"))
    KB = [(r["q"], r["K"]) for r in out if r["B_eq_1"]]; log("K on the B = 1 family (q = k^2+1): %s" % KB[:15])
    KA2 = [(r["q"], r["K"]) for r in out if r["A"] == r["B"] + 3]; log("K on A = B+3: %s" % KA2[:15])
    log("K for q <= 900: %s" % [(r["q"], r["K"]) for r in out if r["q"] <= 900])
    # K vs the distance of p to the nearest 45-degree line: strip-width heuristic W = 2 dist^2 ... report K against |A-B| and B
    import collections
    byd = collections.defaultdict(list)
    for r in out: byd[min(r["A"] - r["B"], 2 * r["B"])].append(r["K"])   # |A-B| = sqrt2 * dist to the 45 line; 2B ~ 2 * dist to the unit ray... crude
    log("K grouped by min(|A-B|, 2B) (first 8 groups: value -> (n, min K, max K)): %s" % {k: (len(v), min(v), max(v)) for k, v in sorted(byd.items())[:8]})
    json.dump(dict(QMAX=QMAX, n=len(sp), injective=inj, famA=famA, famB=famB, inj_not_famA=inj_not_fam[:50], famA_not_inj=fam_not_inj[:50], table=[r for r in out if r["q"] <= 2000]),
              open(os.path.join(HERE, "injectivity.json"), "w"), indent=1)
    log("wrote injectivity.json")
