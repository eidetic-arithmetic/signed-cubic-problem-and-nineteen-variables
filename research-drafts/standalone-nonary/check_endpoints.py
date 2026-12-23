"""Exact checks for Hasse.tex. Python 3, no third-party packages."""
from fractions import Fraction as F
from itertools import product
from math import comb

def check():
    # Twice the exponent contribution of each digit.
    profiles = 0
    for singular in (False, True):
        def first(u):
            if singular:
                return min(4,9-u,max(0,2*u-3))
            return min(u+2,7 if u<=6 else 8)
        def later(h):
            return min(9 if singular else 8,h+3)
        # Inserting any extra interior digit costs <= 0 after paying 6.
        assert all(2*later(h)-h <= (12 if singular else 11) for h in range(10))
        for u in range(10):
            assert 2*first(u)+9-u<=18
            for a,j in product((1,2),(-1,0,1)):
                e=3*a+j
                if e<3: continue
                for h in range(u,10) if a==2 else [u]:
                    mass=2*(-6*a+j+first(u))-u-j*h
                    if a==2: mass+=2*later(h)-h
                    if singular:
                        bound={-1:-4,0:-8,1:-10 if a==1 else -12}[j]
                    else:
                        bound={-1:1-a,0:-2-a,1:-5-a-2*(u>=6)}[j]
                    assert mass<=bound,(singular,a,j,u,h,mass)
                    if j==-1 and not singular:
                        # For a>=3 one smooth interior digit pays at least 1/2.
                        assert all(mass+2*later(i)-i-12<=-2 for i in range(u,h+1))
                    if j==1 and u<=5: assert 9-u-1>=3
                    profiles+=1
    # The simultaneous flag and all mixed-modulus costs are in check_progression.py.
    assert 1-F(7,2)+F(7,3)==-F(1,6)
    # Rank-six contradiction: s+r=9, symmetric-square source too small.
    assert all(comb(s,2)<9-s+2 for s in range(1,5))
    print(profiles,"endpoint profiles. Digit and real endpoint checks passed.")

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Enable assertions")
    check()
