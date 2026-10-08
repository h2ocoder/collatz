"""Cycle-count law at resonance over many primes.
For each split prime p (one associate mu = pbar), count cycle classes mod units in the
window R=60, record quotient periods, theta6 = {6 theta}, its continued fraction.
Regress log(#classes) on log N(p); correlate residual with Diophantine data of theta6.
Usage: python resonance3.py [start_index] [end_index]   (batches; results appended to resonance3.jsonl)
"""
import sys, os, math, cmath, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, fmt, to_complex, UNITS
from modulus_scan2 import Prime, Modulus, make_rule
from cycles import sweep_cycles
from resonance import conj, cf, best_approx_denoms, dist
from resonance2 import quotient_data, ORD

OUT = os.path.dirname(os.path.abspath(__file__)); JL = os.path.join(OUT, "resonance3.jsonl")

def split_primes(lo, hi):
    out = []
    for q in range(lo, hi + 1):
        if q % 3 != 1 or any(q % d == 0 for d in range(2, int(q ** .5) + 1)): continue
        rep = next(((a, b) for a in range(0, int(q ** .5) + 2) for b in range(-a, a + 1) if a * a - a * b + b * b == q), None)
        if rep: out.append((q, rep))
    return out

def run_prime(q, rep, R=60):
    p = Prime("p%d" % q, rep); M = Modulus(p.name, [p]); mu = conj(rep)
    assert norm(mu) == q and M.coprime(mu)
    step = make_rule(M, mu)
    rho = to_complex(mu) / to_complex(rep); theta = (cmath.phase(rho) / (2 * math.pi)) % 1; theta6 = (6 * theta) % 1
    cyc, dv = sweep_cycles(M, mu, R=R, maxlen=60000)
    seen = set(); qps = []; ok = 0
    for c in cyc:
        if c["cls"] in seen: continue
        seen.add(c["cls"]); eq, h = quotient_data(c["cyc"], step, M); qps.append(eq)
        if eq is not None and c["e"] == eq * ORD[h]: ok += 1
    a = cf(theta6, 10); ba = set(best_approx_denoms(theta6, 10000)); qp = sorted(set(x for x in qps if x))
    rec = dict(q=q, rep=rep, theta6=theta6, cf=a[:9], ncls=len(seen), ncyc=len(cyc), div=dv, q1=(ok, len(seen)),
               qp=qp[:30], ba_frac=sum(1 for e in qp if e in ba) / max(len(qp), 1), maxpq=max(a[1:8]) if len(a) > 1 else 0,
               S=sum(1 / max(dist(e * theta6), 1e-9) for e in range(1, 401)))
    return rec

if __name__ == "__main__":
    primes = split_primes(131, 700)
    lo = int(sys.argv[1]) if len(sys.argv) > 1 else 0; hi = int(sys.argv[2]) if len(sys.argv) > 2 else len(primes)
    for q, rep in primes[lo:hi]:
        rec = run_prime(q, rep)
        with open(JL, "a", encoding="utf-8") as f: f.write(json.dumps(rec) + "\n")
        print("p%-4d theta6 %.4f cf %-28s classes %4d  div %5.1f%%  Q1 %s  ba %.0f%%  qp %s" % (
            q, rec["theta6"], rec["cf"][:7], rec["ncls"], 100 * rec["div"], "%d/%d" % rec["q1"], 100 * rec["ba_frac"], rec["qp"][:10]), flush=True)
