import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import *
from collections import Counter

def collatz_rho(mu):
    for rho in UNITS:
        s = add(mu, rho)
        if s[0] % 3 == 0 and s[1] % 3 == 0: return rho

def label(z):
    if z in UNIT_NAME: return "unit " + UNIT_NAME[z]
    v = 0; w = z
    while pi_divides(w): w = div_pi(w); v += 1
    return "pi^%d * %s" % (v, UNIT_NAME.get(w, fmt(w)))

print("=== Full 18-cycle for mu=2, rho=1 ===")
step = make_rule((2,0), (1,0))
_, cyc, _, _ = run_orbit(step, (1,0))
for z in cyc: print("  %8s   %s" % (fmt(z), label(z)))
print("units visited:", sorted(UNIT_NAME[z] for z in cyc if z in UNIT_NAME))
step7 = make_rule((2,-1), collatz_rho((2,-1)))
print("mu=2-w map agrees on all 18 cycle points:", all(step(z)==step7(z) for z in cyc))

print()
print("=== Three 6-cycles for mu=2w, rho=w ===")
step = make_rule((0,2), (0,1))
for u in [(1,0),(0,1),(-1,-1)]:
    _, cyc, _, _ = run_orbit(step, u)
    print("  " + " -> ".join("%s[%s]" % (fmt(z), label(z)) for z in cyc))

def deep(mu, rho, R, cap=10**15, maxlen=20000):
    step = make_rule(mu, rho); fate = {}; cycles = {}; basin = Counter(); exc = []
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            z0 = (a, b)
            if z0 == (0,0) or z0 in fate: continue
            path=[]; seen={}; z=z0; res=None; peak=norm(z0)
            while True:
                if z in fate: res = fate[z]; break
                if z in seen: res = cycles.setdefault(canonical(path[seen[z]:]), len(cycles)); break
                if norm(z) > cap or len(path) > maxlen: res = "div"; break
                seen[z]=len(path); path.append(z); peak=max(peak,norm(z)); z=step(z)
            for p in path: fate[p]=res
            basin[res]+=1; exc.append((len(path), peak/norm(z0)))
    return fate, {v:k for k,v in cycles.items()}, basin, exc

for N, mu in [(13, (-4,-3)), (16, (-4,-4))]:
    rho = collatz_rho(mu)
    fate, cycles, basin, exc = deep(mu, rho, R=80)
    tot = sum(basin.values())
    print()
    print("=== N=%d  mu=%s rho=%s : %d cycles, diverge/undecided %.1f%% ===" % (N, fmt(mu), UNIT_NAME[rho], len(cycles), 100*basin["div"]/tot))
    for cid, cyc in sorted(cycles.items(), key=lambda kv: -basin[kv[0]])[:12]:
        print("  len %3d basin %6.2f%% minnorm %5d  %s" % (len(cyc), 100*basin[cid]/tot, norm(cyc[0]), " ".join(fmt(z) for z in cyc[:6])))
    lens = sorted(l for l,_ in exc); peaks = sorted(p for _,p in exc)
    print("  path length: median %d, 90%% %d, max %d" % (lens[len(lens)//2], lens[int(.9*len(lens))], lens[-1]))
    print("  peak/start norm: median %.1f, 90%% %.1f, max %.2e" % (peaks[len(peaks)//2], peaks[int(.9*len(peaks))], peaks[-1]))
