"""Collatz-like rules on the Eisenstein integers Z[w], w = e^{2 pi i/3}.

z = a + b w is stored as (a, b).  Norm N(z) = a^2 - ab + b^2.
pi = 1 - w is the ramified prime above 3 (N = 3).  Residues mod 3 are
{0, +-pi} (divisible by pi) and the six units -- so every z not divisible
by pi has a canonical *direction* u with z = u (mod 3).

Rule family A (pi-contraction):
    pi | z :  z -> z / pi
    else   :  z -> mu*z + rho*u        (u = direction of z, rho a unit)
"""
from __future__ import annotations
import math, sys, itertools
from collections import Counter

# ---------- Eisenstein arithmetic ----------
def mul(x, y):
    a, b = x; c, d = y
    # (a+bw)(c+dw) = ac + (ad+bc)w + bd w^2,  w^2 = -1 - w
    return (a*c - b*d, a*d + b*c - b*d)

def add(x, y): return (x[0]+y[0], x[1]+y[1])
def neg(x): return (-x[0], -x[1])
def norm(x): a, b = x; return a*a - a*b + b*b
def to_complex(x): a, b = x; return complex(a - b/2, b*math.sqrt(3)/2)

ONE, W, W2 = (1, 0), (0, 1), (-1, -1)
UNITS = [ONE, W, W2, neg(ONE), neg(W), neg(W2)]
UNIT_NAME = {ONE: "1", W: "w", W2: "w2", neg(ONE): "-1", neg(W): "-w", neg(W2): "-w2"}
PI = (1, -1)            # 1 - w
PIBAR = (2, 1)          # 1 - w^2 = 2 + w ;  pi * pibar = 3

def div_pi(z):
    """z / pi, assuming pi | z  (equivalently 3 | a+b)."""
    a, b = mul(z, PIBAR)
    assert a % 3 == 0 and b % 3 == 0
    return (a // 3, b // 3)

def pi_divides(z): return (z[0] + z[1]) % 3 == 0

def mod3(z): return (z[0] % 3, z[1] % 3)
UNIT_BY_RESIDUE = {mod3(u): u for u in UNITS}
assert len(UNIT_BY_RESIDUE) == 6

def direction(z):
    """The unique unit u with z = u (mod 3); None if pi | z."""
    return UNIT_BY_RESIDUE.get(mod3(z))

# ---------- the rule ----------
def make_rule(mu, rho):
    def step(z):
        if pi_divides(z):
            return div_pi(z)
        u = direction(z)
        return add(mul(mu, z), mul(rho, u))
    return step

def run_orbit(step, z0, max_steps=2000, norm_cap=10**14):
    """Return (fate, cycle_or_None, path_len, orbit)."""
    seen = {}
    orbit = [z0]
    z = z0
    for i in range(max_steps):
        if z in seen:
            cyc = orbit[seen[z]:-1]
            return "cycle", canonical(cyc), i, orbit
        seen[z] = i
        z = step(z)
        orbit.append(z)
        if norm(z) > norm_cap:
            return "diverge", None, i, orbit
    return "undecided", None, max_steps, orbit

def canonical(cyc):
    k = min(range(len(cyc)), key=lambda i: (norm(cyc[i]), cyc[i]))
    return tuple(cyc[k:] + cyc[:k])

def fmt(z):
    a, b = z
    return f"{a}{b:+d}w"

def analyse(mu, rho, R=25, verbose=True):
    step = make_rule(mu, rho)
    fates = Counter(); cycles = Counter()
    drift = []; winding = []; lens = []
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            z0 = (a, b)
            if z0 == (0, 0): continue
            fate, cyc, n, orbit = run_orbit(step, z0)
            fates[fate] += 1
            if cyc: cycles[cyc] += 1
            lens.append(n)
            # drift of log-norm per step and net angle turned per step
            if n > 0:
                drift.append((math.log(max(norm(orbit[n]),1)) - math.log(norm(z0))) / n)
                tot = 0.0
                for p, q in zip(orbit, orbit[1:n+1]):
                    cp, cq = to_complex(p), to_complex(q)
                    if cp != 0 and cq != 0:
                        d = math.atan2(cq.imag, cq.real) - math.atan2(cp.imag, cp.real)
                        d = (d + math.pi) % (2*math.pi) - math.pi
                        tot += d
                winding.append(tot / n)
    tot = sum(fates.values())
    res = dict(mu=mu, rho=rho, fates=fates, cycles=cycles,
               mean_drift=sum(drift)/len(drift) if drift else 0,
               mean_wind=sum(winding)/len(winding) if winding else 0,
               mean_len=sum(lens)/len(lens))
    if verbose:
        print(f"\n=== mu = {fmt(mu)} (N={norm(mu)}), rho = {UNIT_NAME[rho]} ===")
        print("  fates:", {k: f"{v/tot:.1%}" for k, v in fates.items()})
        print(f"  mean log-norm drift/step = {res['mean_drift']:+.3f}   "
              f"mean turn/step = {math.degrees(res['mean_wind']):+.1f} deg   "
              f"mean steps = {res['mean_len']:.1f}")
        for cyc, cnt in cycles.most_common(6):
            print(f"  cycle len {len(cyc):2d} basin {cnt/tot:5.1%}: "
                  + " -> ".join(fmt(z) for z in cyc[:8]) + (" ..." if len(cyc) > 8 else ""))
    return res

if __name__ == "__main__":
    MUS = {"2": (2, 0), "2w": (0, 2), "-2": (-2, 0), "pi": PI, "pibar": PIBAR,
           "1+pi=2-w": (2, -1), "w-1=-pibar... (1-2w?)": None}
    MUS = {k: v for k, v in MUS.items() if v is not None}
    summary = []
    for mname, mu in MUS.items():
        for rho in UNITS:
            r = analyse(mu, rho, R=25)
            summary.append(r)
    print("\n\n==== SUMMARY (sorted by drift) ====")
    print(f"{'mu':>10} {'rho':>4} {'cycle':>7} {'diverge':>8} {'undec':>6} {'drift':>7} {'turn':>7} {'#cycles':>7}")
    tot = (2*25+1)**2 - 1
    for r in sorted(summary, key=lambda r: r["mean_drift"]):
        f = r["fates"]
        print(f"{fmt(r['mu']):>10} {UNIT_NAME[r['rho']]:>4} {f['cycle']/tot:7.1%} {f['diverge']/tot:8.1%} "
              f"{f['undecided']/tot:6.1%} {r['mean_drift']:+7.3f} {math.degrees(r['mean_wind']):+7.1f} {len(r['cycles']):7d}")
