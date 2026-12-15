#!/usr/bin/env python3
"""Mixed-depth inverse-fiber sieve and local admissibility of odd collision packets.
Exact arithmetic; no claim of infinite coverage. For each K, bound applies to n > 2*6**K.
"""
import json
from collections import defaultdict
from math import isqrt

def step(x,sign=1): return (3*x+sign)//2 if x%2 else x//2

def orbit(x,k,sign=1):
    for _ in range(k):x=step(x,sign)
    return x

def word_table(K, sign):
    layers=[[(0,0,0)]]
    for k in range(1,K+1):
        B=2**(k-1); new=[]
        for r,c,s in layers[-1]:
            A=3**s; y=(A*r+c)//B
            for t in (0,1):
                odd=(y+A*t)%2
                new.append((r+B*t,3*c+sign*B if odd else c,s+odd))
        layers.append(new)
    return layers

def combined(K,J,sign):
    assert J>=2
    M=3**J; full=(1<<M)-1
    # Barina's 3^2 predecessor sieve: n mod 9 in {2,4,5,8}, mirrored for -1.
    bad9={2,4,5,8} if sign==1 else {(-a)%9 for a in (2,4,5,8)}
    pred=sum(1<<a for a in range(M) if a%9 not in bad9)
    units=sum(1<<a for a in range(M) if a%3!=0)
    layers=word_table(K,sign)
    p3=[3**i for i in range(K+1)]
    # Shortest inverse word is best asymptotically; maximal signed carry breaks ties.
    lookup=[{} for _ in range(K+1)]
    for l,layer in enumerate(layers):
        for r,c,s in layer:
            A=p3[s]; b=c*pow(2**l,-1,A)%A
            old=lookup[s].get(b)
            if old is None or old[0]==l and c>old[1]:lookup[s][b]=(l,c)
    coef={0}; masks={0:full}; eq_masks={0:full}; rows=[]
    for k in range(1,K+1):
        B=2**k; nxt=set(); nxt_masks={}; nxt_eq={}
        best=[{} for _ in range(k+1)]
        for r,c,s in layers[k]:
            A=p3[s]; b=c%A
            best[s][b]=max(c,best[s].get(b,c))
        for r,c,s in layers[k]:
            par=r%(B//2); A=p3[s]
            if par not in coef or A<=B:continue
            nxt.add(r)
            for mixed,old,dest in ((False,eq_masks,nxt_eq),(True,masks,nxt_masks)):
                mask=old.get(par,0)
                if not mask:continue
                # Shorter/equal odd-count inverse words: no dependence on n mod M.
                if mixed:
                    for ss in range(s+1):
                        AA=p3[ss]; key=c*pow(B,-1,AA)%AA
                        hit=lookup[ss].get(key)
                        if hit is None:continue
                        l,cc=hit
                        if A*2**l<AA*B or A*2**l==AA*B and cc>c:
                            mask=0;break
                else:
                    if best[s][c%A]>c:mask=0
                # Higher odd count: test at most 3^J residue classes.
                for ss in range(s+1,min(s+J,K if mixed else k)+1):
                    if not mask:break
                    AA=p3[ss]; inv=pow(B,-1,AA); bits=mask
                    while bits:
                        bit=bits & -bits;bits-=bit; a=bit.bit_length()-1
                        key=(A*a+c)%AA
                        if mixed:
                            hit=lookup[ss].get(key*inv%AA)
                            if hit is None:continue
                            l,cc=hit
                            if A*2**l>=AA*B:continue
                        else:
                            cc=best[ss].get(key)
                            if cc is None:continue
                            l=k
                        mask &= ~bit
                if mask:dest[r]=mask
        coef=nxt;masks=nxt_masks;eq_masks=nxt_eq
        rows.append({'k':k,'coef_words':len(coef),'coef_x_mod3':len(coef)*M,
                     'same_depth_after_mod9':sum((x&pred).bit_count() for x in eq_masks.values()),
                     'mixed_depth_after_mod9':sum((x&pred).bit_count() for x in masks.values()),
                     'same_depth_prime_after_mod9':sum((x&pred&units).bit_count() for x in eq_masks.values()),
                     'mixed_depth_prime_after_mod9':sum((x&pred&units).bit_count() for x in masks.values())})
    # Independent direct inverse-tree verification of a sample of excluded classes.
    bound=2*6**K; tested=0; examples=[]
    for r,em in eq_masks.items():
        diff=em&pred&~masks.get(r,0)
        while diff and tested<100:
            bit=diff&-diff;diff-=bit;a=bit.bit_length()-1;B=2**K
            n=r+B*((a-r)*pow(B,-1,M)%M)
            n+=max(0,(bound+1-n+B*M-1)//(B*M))*B*M
            ys=[n]
            for _ in range(K):ys.append(step(ys[-1],sign))
            assert min(ys)==n
            found=None
            for k,y in enumerate(ys):
                frontier={y}
                for l in range(1,K+1):
                    nxt=set()
                    for d in frontier:
                        nxt.add(2*d)
                        if (2*d-sign)%3==0:
                            m=(2*d-sign)//3
                            if m>0 and m%2:nxt.add(m)
                    poss=[m for m in nxt if m<n]
                    if poss:
                        m=min(poss); assert orbit(m,l,sign)==y
                        found={'n':n,'m':m,'forward_n':k,'forward_m':l,'destination':y,
                               'residue_2K':r,'residue_3J':a};break
                    frontier=nxt
                if found:break
            assert found, (K,r,a,n)
            if len(examples)<3:examples.append(found)
            tested+=1
        if tested>=100:break
    return {'K':K,'J':J,'sign':sign,'bound_exclusive':bound,'rows':rows,
            'direct_inverse_checks':tested,'examples':examples}

def isprime(n):
    return n>=2 and all(n%p for p in range(2,isqrt(n)+1))

def packet_census(K=14):
    layers=word_table(K,1); rows=[]; examples={}
    for k,layer in enumerate(layers[1:],1):
        packets=defaultdict(list)
        for r,c,s in layer:
            if r%2:packets[s,c%3**s].append((r,c))
        counts={'k':k,'packets_ge3':0,'admissible_ge3':0,'blocked_ge3':0,
                'blocked_by':{},'max_multiplicity':0}
        for (s,_),items in packets.items():
            counts['max_multiplicity']=max(counts['max_multiplicity'],len(items))
            if len(items)<3:continue
            A=3**s; C=max(c for _,c in items); r=next(r for r,c in items if c==C)
            offsets=sorted((C-c)//A for _,c in items)
            # Only primes <= number of forms can obstruct; 2 never blocks odd starts.
            bad=[q for q in range(3,len(items)+1,2)
                 if isprime(q) and len({d%q for d in offsets})==q]
            counts['packets_ge3']+=1
            counts['blocked_ge3' if bad else 'admissible_ge3']+=1
            for q in bad: counts['blocked_by'][q]=counts['blocked_by'].get(q,0)+1
            key='blocked' if bad else 'admissible'
            if key not in examples:
                ex={'k':k,'s':s,'r':r,'offsets':offsets,'obstructions':bad,
                    'starts':None,'destination':None}
                if not bad:
                    for t in range(1,10001):
                        ns=[r+2**k*t+d for d in offsets]
                        if all(isprime(n) for n in ns):
                            dest={orbit(n,k) for n in ns}; assert len(dest)==1
                            ex.update(starts=ns,destination=dest.pop(),t=t);break
                examples[key]=ex
        rows.append(counts)
    return {'rows':rows,'examples':examples}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--depth',type=int,default=14)
    p.add_argument('--digits',type=int,default=3);a=p.parse_args()
    print(json.dumps({'mixed':[combined(a.depth,a.digits,s) for s in (1,-1)],
                      'packets':packet_census(a.depth)},indent=2))
