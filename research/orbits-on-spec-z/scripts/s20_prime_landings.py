#!/usr/bin/env python3
"""Independent finite checks for prime-conditioned Collatz landing geometry.
Standard library only; deterministic primality for n < 2**64.
All word lengths use the shortened map (class label = e+s).
"""
import json
from math import gcd, isqrt
from fractions import Fraction

BASES = [5348744187, 7435082747, 11843133435, 15231450875, 32437795835]

def prime(n):
    assert 0 <= n < 2**64
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, k = n-1, 0
    while d % 2 == 0: d //= 2; k += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0: continue
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(k-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def first_drop(n):
    x=n; e=s=c=0; word=[]
    while e < 10000:
        b=x%2; word.append(b)
        if b: c=3*c+2**e; s+=1; x=(3*x+1)//2
        else: x//=2
        e+=1
        assert 2**e*x == 3**s*n+c
        if x<n: return e,s,c,x,tuple(word)
    raise RuntimeError('censored')

def v2(n): return (n & -n).bit_length()-1

def collision_search(s):
    """Enumerate all coefficient first-drop collisions for spread < 8.
    For position i (zero based), max position is floor(log2(3**i)).
    c_min=3**s-2**s. Prune only if maximal possible c < c_min+4*3**s.
    Distinct constants with matching residue mod 3**s differ by multiples of 4*3**s
    (for these s, every word starts 11). Decode the lower constant independently.
    """
    A=3**s; e=A.bit_length(); M=[(3**i).bit_length()-1 for i in range(s)]
    coef=[3**(s-1-i) for i in range(s)]
    tail=[0]*(s+1)
    for i in range(s-1,-1,-1): tail[i]=tail[i+1]+coef[i]*2**M[i]
    cmin=A-2**s; assert tail[0]-cmin<8*A
    threshold=cmin+4*A
    candidates=0; pairs=[]
    def decode(c):
        rem=c; prev=-1; pos=[]
        for i in range(s):
            if rem<=0: return None
            j=v2(rem)
            if not prev<j<=M[i]: return None
            rem-=coef[i]*2**j; prev=j; pos.append(j)
        return pos if rem==0 else None
    def visit(i,prev,c):
        nonlocal candidates
        if c+tail[i]<threshold:return
        if i==s:
            candidates+=1; lo=c-4*A
            if decode(lo) is not None:
                # First-drop word high c starts at residue r, low c at r+4.
                r=(-c*pow(A,-1,2**e))%(2**e)
                pairs.append((r,r+4))
            return
        for j in range(prev+1,M[i]+1): visit(i+1,j,c+coef[i]*2**j)
    visit(0,-1,0)
    return {'s':s,'e':e,'class':s+e,'candidates':candidates,'pairs':sorted(pairs)}

def main():
    enum=[collision_search(s) for s in range(20,25)]
    assert [len(row['pairs']) for row in enum]==[0,0,5,20,267]
    assert [a for a,b in enum[2]['pairs']]==BASES
    rows=[]
    for base in BASES:
        a=first_drop(base); b=first_drop(base+4)
        assert a[:2]==b[:2]==(35,22) and a[3]==b[3]
        assert a[2]-b[2]==4*3**22
        hits=[]
        for t in range(10000):
            n=base+2**35*t
            if prime(n) and prime(n+4):
                da,db=first_drop(n),first_drop(n+4)
                assert da[:2]==db[:2]==(35,22) and da[3]==db[3]
                assert da[4]==a[4] and db[4]==b[4]
                hits.append((t,n,n+4,da[3]))
        rows.append({'base':base,'base_destination':a[3],'word_high':''.join(map(str,a[4])),'word_low':''.join(map(str,b[4])),'hits':len(hits),'first_hit':hits[0]})
    # Exact prime-conditioned residue law for all odd-start words of length <= 8.
    checks=0
    for e in range(1,9):
        for w in range(1,2**e,2):
            A=1;c=0
            for i in range(e):
                if (w>>i)&1: A*=3;c=3*c+2**i
            assert gcd(c,6)==1
            for q in (5,7,11,13):
                for j in (1,2):
                    m=q**j; inv=pow(2**e,-1,m)
                    ys=[(A*u+c)*inv % m for u in range(m) if u%q]
                    assert len(set(ys))==m-m//q
                    assert (0 in ys)==(c%q!=0)
                    assert sum(y==0 for y in ys)==int(c%q!=0)
                    assert all((y-c*inv)%q for y in ys)
                    checks+=1
    # Concrete finite population: prime starts in road 3 mod 16.
    observed=[0]*5
    for n in range(3,1000001,16):
        if prime(n):
            d=(9*n+5)//16; assert gcd(d,5)==1
            observed[d%5]+=1
    return {'collision_enumeration':[{**r,'pairs':r['pairs'] if r['s']==22 else len(r['pairs'])} for r in enum], 'prime_pair_search':rows,'total_prime_pairs':sum(r['hits'] for r in rows),'local_residue_checks':checks,'class6_mod5_prime_starts_le_1e6':observed}

if __name__=='__main__': print(json.dumps(main(),indent=2))
