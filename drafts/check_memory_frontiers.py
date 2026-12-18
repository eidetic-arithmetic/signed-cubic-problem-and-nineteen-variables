"""Exact finite-horizon checks for the counter and noisy-state readout experiments."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb, sqrt


def counter_check():
    joint=Counter({(0,0):1})
    for t in range(1,31):
        more=Counter()
        for (b,c),n in joint.items():
            more[b,c+b]+=n
            more[b+1,c]+=n
        joint=more
        assert sum(joint.values())==2**t
        assert len(joint)==t+1+comb(t+1,3)
        assert all((b,c) in joint for b in range(t+1) for c in range(b*(t-b)+1))
    print('T=30: support',len(joint),'largest probability',Fraction(max(joint.values()),2**30))


def readout_check():
    for m in range(2,12):
        for k in range(1,m+1):
            for delta in (0.25,0.75,1):
                affinity=lambda sizes:sum(sqrt((1-delta)*n*n+delta*n) for n in sizes)/m
                balanced=[m//k+(i<m%k) for i in range(k)]
                optimum=max(affinity(p) for p in combinations_with_replacement(range(1,m-k+2),k)
                            if sum(p)==m)
                assert abs(optimum-affinity(balanced))<1e-12
    print('Noisy readout: balanced cells verified for every width and group size 2 to 11.')


if __name__=='__main__':
    counter_check()
    readout_check()
