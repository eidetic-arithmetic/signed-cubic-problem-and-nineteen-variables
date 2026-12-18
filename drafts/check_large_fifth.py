"""Deterministic sparse search. Never interpret this as an interval exclusion."""
from collections import Counter
from math import gcd, isqrt
from random import Random

def legendre53(x):
    return pow(x%53,26,53)

def test(x,y,k):
    s=x*x-3*y*y+k
    if s<0: return None
    z=isqrt(s)
    if z*z==s:
        assert (3*x-1)*y*y+x*z*z==x**3-2
        return z
    return None

def run():
    counts=Counter(); hits=set()
    def visit(label,x,y,k):
        if not 10**10<=abs(x)<=10**20 or y%4!=2 or x%16!=2: return
        if legendre53(x)!=(1 if x>0 else 52): return
        if x*x-3*y*y+k<0: return
        assert y*y-x*k==2
        counts[label,1 if x>0 else -1]+=1
        z=test(x,y,k)
        if z is not None: hits.add((x,y,z))
    # Consecutive portions of fixed columns, stratified by magnitude.
    for b in range(3,34,2):
        for d in range(2,b,2):
            if gcd(b,d)>1 or b*b<=3*d*d: continue
            a0=pow(d,-1,b); c0=(a0*d-1)//b
            for j in range(10,20):
                start=isqrt(10**j)//b
                for t in range(start,start+1200):
                    a=a0+b*t; c=c0+d*t
                    visit('column',a*a-2*b*b,a*c-2*b*d,c*c-2*d*d)
    # Balanced first rows, on both signs, reproducible independently of Python's randrange.
    rng=Random(1212026)
    for j in range(10,20):
        scale=isqrt(10**j)
        for _ in range(90000):
            a=4*(rng.getrandbits(64)%scale)+2
            b=2*(rng.getrandbits(64)%scale)+1
            if gcd(a,b)!=1: continue
            x=a*a-2*b*b; h=abs(x)
            d=pow(a,-1,b) if b>1 else 0
            residue=((x*d-a)//b)%h
            for y in (residue,residue-h):
                visit('row',x,y,(y*y-2)//x)
    print(sorted(counts.items()),'hits',sorted(hits))
if __name__=='__main__': run()
