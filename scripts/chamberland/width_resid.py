import math, json, sys
from collections import defaultdict
from mpmath import mp, mpf, cos, pi, isfinite
mp.dps=34
NMAX=int(sys.argv[1]); PER=int(sys.argv[2]); L3=math.log2(3)
def f(x): return (4*x+1-(2*x+1)*cos(pi*x))/4
def rdt(x,K=400):
    x0=x;y=x
    for k in range(1,K+1):
        y=f(y)
        if not isfinite(y) or y>mpf(10)**18 or y<-(mpf(10)**18): return None
        if y<x0: return k
    return None
def idrop(n):
    x,k,s=n,0,0
    while True:
        if x%2==0: x//=2
        else: x=(3*x+1)//2; s+=1
        k+=1
        if x<n: return k,s,x
        if k>3000: return None
def hw(n,kn):
    hi=mpf('0.5')
    for _ in range(90):
        if rdt(mpf(n)+hi)==kn and rdt(mpf(n)-hi)==kn: break
        hi/=2
    else: return 0.0
    lo=hi; hi=lo*2
    for _ in range(40):
        mid=(lo+hi)/2
        if rdt(mpf(n)+mid)==kn and rdt(mpf(n)-mid)==kn: lo=mid
        else: hi=mid
    return float(lo)
sub=defaultdict(list)
for n in range(3,NMAX,2):
    r=idrop(n)
    if not r: continue
    k,s,d=r
    sub[(k,s,d*(2**k)-(3**s)*n)].append(n)
rows=[];done=0
for (k,s,c),ns in sorted(sub.items(), key=lambda kv:(kv[0][0],kv[0][2])):
    if k>22: continue
    for n in ns[:PER]:
        w=hw(n,k)
        if w>0: rows.append(dict(n=n,k=k,s=s,c=c,lw=math.log2(w)))
        done+=1
    if done>1100: break
json.dump(rows, open(sys.argv[3],'w'))
print(f"{len(rows)} widths measured, saved")
