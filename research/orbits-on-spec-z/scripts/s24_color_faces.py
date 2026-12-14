#!/usr/bin/env python3
"""Exact colored-cycle and two-color split tests; no dependencies.
A word is a sequence of forced corrections 0,1,w,w^2 in Z[w].
All counts refer to marked words/starting points, not primitive cycles.
"""
from itertools import combinations, product
from collections import Counter
import json
from math import gcd

UNITS=((1,0),(0,1),(-1,-1))
def T(n): return (3*n+1)//2 if n&1 else n//2

def TE(a,b):
    if a%2==b%2==0:return a//2,b//2
    u,v={(1,0):(1,0),(0,1):(0,1),(1,1):(-1,-1)}[a%2,b%2]
    return (3*a+u)//2,(3*b+v)//2

def polarity(a,b):return (2*a-b)*(a-2*b)*(a+b)
def sign(x):return (x>0)-(x<0)

def weights(positions):
    s=len(positions)
    return [3**(s-i-1)*2**j for i,j in enumerate(positions)]

def count_cell(k,s):
    D=2**k-3**s; M=abs(D)
    assert M and gcd(M,6)==1
    out=Counter(); bypol=Counter(); scalar=[]; examples={}
    for pos in combinations(range(k),s):
        h=weights(pos); H=sum(h); q=H%D==0
        out['binary_words']+=1
        if q: scalar.append(H//D)
        valid=Counter()
        zero_subsets=sum(sum(h[i] for i in range(s) if (mask>>i)&1)%M==0 for mask in range(1<<s)) if q else 0
        for cs in product(range(3),repeat=s):
            a=b=0
            for weight,color in zip(h,cs):
                u,v=UNITS[color];a+=weight*u;b+=weight*v
            if a%D or b%D: continue
            used=len(set(cs)); valid[used]+=1; out[f'used_{used}']+=1
            z=(a//D,b//D); bypol[f'{used}:{sign(polarity(*z))}']+=1
            p=z; colors=[]; ppos=[]
            for j in range(k):
                if p[0]%2 or p[1]%2:
                    ppos.append(j); colors.append({(1,0):0,(0,1):1,(1,1):2}[p[0]%2,p[1]%2])
                p=TE(*p)
            assert p==z and tuple(ppos)==pos and tuple(colors)==cs
            if used not in examples:examples[used]={'point':list(z),'positions':list(pos),'colors':list(cs),'polarity':sign(polarity(*z))}
        assert valid[1]==3*int(q)
        assert valid[2]==(3*(zero_subsets-2) if q else 0)
        assert sum(valid.values())%6==3*int(q)
    return {'k':k,'s':s,'D':D,**{f'used_{i}':out[f'used_{i}'] for i in (1,2,3)},'binary_words':out['binary_words'],'scalar_points':sorted(scalar),'total':sum(out[f'used_{i}'] for i in (1,2,3)),'polarity_counts':dict(bypol),'examples':examples}

def splits(n,kmax=200):
    x=n; live=set(range(1,n)); death=drop=None; rows=[]
    for k in range(1,kmax+1):
        if x&1: live={(3*a+(a&1))//2 for a in live}
        else: live={a//2 for a in live if not a&1}
        x=T(x)
        if not live and death is None:death=k
        if x<n and drop is None:drop=k
        rows.append((k,x,len(live)))
        assert all(0<a<x for a in live)
        if death is not None and drop is not None:break
    return {'n':n,'split_extinction':death,'first_drop':drop,'trace':rows}

def split_residue_check(K=8):
    total=0
    for k in range(1,K+1):
        B=2**k
        for n in range(B):
            x=n;pos=[]
            for j in range(k):
                if x&1:pos.append(j)
                x=T(x)
            h=weights(pos); A=3**len(pos)
            predicted={-sum(h[i] for i in range(len(h)) if (mask>>i)&1)*pow(A,-1,B)%B for mask in range(1<<len(h))}
            observed=set()
            for a in range(B):
                aa,bb=a,n-a
                for _ in range(k):
                    if aa&1 and bb&1:break
                    aa,bb=TE(aa,bb)
                else: observed.add(a)
            assert predicted==observed and len(predicted)==2**len(pos)
            total+=B
    return total

def main():
    cells=[count_cell(k,s) for k,s in [(1,1),(2,1),(3,2),(5,3),(8,5),(11,7)]]
    examples=[splits(n) for n in (3,7,15,27,31,63,127,255,511)]
    count=Counter()
    for n in range(2,1001):
        x=splits(n); d=x['split_extinction']; t=x['first_drop']
        count['tested']+=1
        if d is None or t is None:count['censored']+=1
        else:count['extinction_before_drop' if d<t else 'same' if d==t else 'drop_before_extinction']+=1
    return {'cells':cells,'split_examples':examples,'split_census_2_to_1000':dict(count),'split_residue_checks':split_residue_check()}
if __name__=='__main__':print(json.dumps(main(),indent=2))
