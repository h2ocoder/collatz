#!/usr/bin/env python3
"""Exact checks of the three-sign (Eisenstein) polarity and transverse lift.

Represent a+b*omega by (a,b), omega**2=-1-omega.
This is the same unit-correction extension as docs/Explorations/Pleccative Numbers.md.
Finite checks are not proofs; see S23 for general arguments.
"""
from collections import Counter
from itertools import product
import json

def step(a,b):
    if a%2==b%2==0:
        return a//2,b//2
    u,v={(1,0):(1,0),(0,1):(0,1),(1,1):(-1,-1)}[a%2,b%2]
    return (3*a+u)//2,(3*b+v)//2

def sign(x):
    return (x>0)-(x<0)

def axis_signature(a,b):
    return sign(a),sign(b),sign(a-b)

def polarity(a,b):
    # 2*Re((a+b*omega)**3)
    return (2*a-b)*(a-2*b)*(a+b)

def main():
    transitions=Counter()
    checks=0
    for a,b in product(range(-100,101),repeat=2):
        x,y=step(a,b)
        assert axis_signature(a,b)==axis_signature(x,y)
        p,q=sign(polarity(a,b)),sign(polarity(x,y))
        assert p==q or (p,q)==(0,-1)
        transitions[(p,q)]+=1
        checks+=1
    # Every nonzero neutral point in this window eventually enters negative polarity.
    neutral=0
    for a,b in product(range(-100,101),repeat=2):
        if (a,b)==(0,0) or polarity(a,b):continue
        neutral+=1
        for _ in range(20):
            a,b=step(a,b)
            if polarity(a,b)<0:break
        else:raise AssertionError("neutral point did not leave")
    # Lift scalar trajectory into the transverse coordinate by 2^k omega.
    lifts=0
    for n in range(-50,51):
        for k in range(1,13):
            a,b=n,2**k
            x=n;s=0
            for i in range(k):
                odd=x%2;s+=odd
                x=(3*x+1)//2 if odd else x//2
                a,b=step(a,b)
                assert (a,b)==(x,3**s*2**(k-i-1))
                lifts+=1
    # Check every colored word through length eight: the omega component
    # of the carry is nonzero iff any transverse correction was used.
    states=[(0,0,False)]
    words=0
    for i in range(8):
        states=[(a,b,h) if u==v==0 else
                (3*a+2**i*u,3*b+2**i*v,h or v!=0)
                for a,b,h in states
                for u,v in [(0,0),(1,0),(0,1),(-1,-1)]]
        for a,b,h in states:
            assert (b!=0)==h
            words+=1
    return {"axis_signature_checks":checks,
            "polarity_transitions":{f"{p}->{q}":v for (p,q),v in sorted(transitions.items())},
            "nonzero_neutral_points":neutral,
            "transverse_lift_steps":lifts,"colored_words":words}

if __name__=="__main__":
    print(json.dumps(main(),indent=2))
