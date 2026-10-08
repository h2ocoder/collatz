"""Family B: contract by the inert prime 2 (norm 4), expand by mu with
direction read mod 2.  Z[w]/2 = F_4, nonzero classes {1, w, w2} = 3 directions.
    2 | z : z -> z/2
    else  : z -> mu z + rho u,   z = u (mod 2), u in {1, w, w2}
Critical heuristic: mu z + rho u = (mu+rho) u (mod 2); if 2 | mu+rho one
halving is forced, extras with prob 1/4 each => contracting iff N(mu) < 4^(4/3) = 6.35.
"""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, add, neg, norm, fmt, canonical, UNITS, UNIT_NAME, PI, PIBAR, to_complex
from collections import Counter
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
DIRS = {(1,0):(1,0), (0,1):(0,1), (1,1):(-1,-1)}   # residue mod 2 -> unit rep (1, w, w2 = -1-w = 1+w mod 2)
def mod2(z): return (z[0]%2, z[1]%2)
def two_divides(z): return z[0]%2==0 and z[1]%2==0
def direction2(z): return DIRS.get(mod2(z))

def make_rule(mu, rho):
    def step(z):
        if two_divides(z): return (z[0]//2, z[1]//2)
        return add(mul(mu, z), mul(rho, direction2(z)))
    return step

def deep(mu, rho, R, cap=10**15, maxlen=20000):
    step = make_rule(mu, rho); fate={}; cycles={}; basin=Counter(); drift=[]
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            z0=(a,b)
            if z0==(0,0) or z0 in fate: continue
            path=[]; seen={}; z=z0; res=None
            while True:
                if z in fate: res=fate[z]; break
                if z in seen: res=cycles.setdefault(canonical(path[seen[z]:]), len(cycles)); break
                if norm(z)>cap or len(path)>maxlen: res="div"; break
                seen[z]=len(path); path.append(z); z=step(z)
            for p in path: fate[p]=res
            basin[res]+=1
            if len(path)>0: drift.append((math.log(max(norm(z),1))-math.log(norm(z0)))/len(path))
    return fate, {v:k for k,v in cycles.items()}, basin, sum(drift)/len(drift)

print("Family B critical norm 4^(4/3) = %.2f" % 4**(4/3))
print("%6s %8s %4s %7s %8s %7s %5s" % ("N(mu)","mu","rho","cycle","diverge","drift","#cyc"))
rows=[]
mus = sorted({(a,b) for a in range(-6,7) for b in range(-6,7) if (a,b)!=(0,0) and not two_divides((a,b)) and norm((a,b))>1}, key=lambda m:(norm(m),m))
seen_norm=set(); results={}
for mu in mus:
    N=norm(mu)
    if N in seen_norm or N>30: continue
    # rho with 2 | mu + rho
    rhos=[r for r in UNITS if two_divides(add(mu,r))]
    if not rhos: continue
    rho=rhos[0]; seen_norm.add(N)
    fate,cycles,basin,dr=deep(mu,rho,R=60)
    tot=sum(basin.values()); results[N]=(mu,rho,fate,cycles,basin)
    print("%6d %8s %4s %6.1f%% %7.1f%% %+7.3f %5d" % (N,fmt(mu),UNIT_NAME[rho],100*basin.get("cycle",0) if False else 100*(tot-basin["div"])/tot,100*basin["div"]/tot,dr,len(cycles)))
    for cid,cyc in sorted(cycles.items(), key=lambda kv:-basin[kv[0]])[:5]:
        print("          len %3d basin %6.2f%%  %s" % (len(cyc),100*basin[cid]/tot," ".join(fmt(z) for z in cyc[:8])))

# plot: basins + orbits for the N=3 (mu = pi) rule and the marginal N=7 rule
fig, axes = plt.subplots(2, 2, figsize=(14, 12))
for col,N in enumerate([3,7]):
    if N not in results: continue
    mu,rho,fate,cycles,basin=results[N]; step=make_rule(mu,rho)
    ax=axes[0][col]; R=60; xs=[];ys=[];cs=[]
    for a in range(-R,R+1):
        for b in range(-R,R+1):
            z=(a,b)
            if z==(0,0): continue
            c=to_complex(z); xs.append(c.real); ys.append(c.imag); f=fate[z]; cs.append(-1 if f=="div" else f)
    ax.scatter(xs,ys,c=cs,s=6,cmap="tab20",marker="h"); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title("Family B basins: mu=%s rho=%s (%d cycles, %.0f%% diverge)" % (fmt(mu),UNIT_NAME[rho],len(cycles),100*basin["div"]/sum(basin.values())))
    ax=axes[1][col]
    for z0,c in zip([(97,31),(-53,71),(41,-89)],["C0","C1","C2"]):
        z=z0; pts=[to_complex(z)]
        for _ in range(400):
            z=step(z); pts.append(to_complex(z))
            if norm(z)>10**6 or (z in fate and fate[z]!="div" and len(pts)>60): break
        ax.plot([p.real for p in pts],[p.imag for p in pts],"-",color=c,lw=0.7); ax.plot(pts[0].real,pts[0].imag,"o",color=c)
    ax.plot(0,0,"k+",ms=10); ax.set_aspect("equal"); ax.set_title("orbits")
plt.tight_layout(); plt.savefig(os.path.join(OUT,"family_b.png"),dpi=120)
print("wrote family_b.png")
