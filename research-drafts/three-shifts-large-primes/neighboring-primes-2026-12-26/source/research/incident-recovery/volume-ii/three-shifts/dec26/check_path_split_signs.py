"""Finite sign laws and the one-row covariance for path-split-signs.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def check_cells():
    signs = list(product((-1, 1), repeat=3))
    subsets = list(product((0, 1), repeat=3))
    trials = 0
    joint = Counter()
    for clean in subsets:
        masked = Counter()
        for y, d in product(signs, repeat=2):
            w = tuple(a if c else a*b for a,b,c in zip(y,d,clean))
            for which in subsets:
                z = prod(a for a,j in zip(y,which) if j)
                masked[w,which] += z
                if clean != (1,1,1):
                    joint[w,which] += z
        for tau, which in product(signs, subsets):
            target = prod(a*c for a,c,j in zip(tau,clean,which) if j)
            assert masked[tau,which] == 8*target
            trials += 1
    for tau in signs:
        m = joint[tau,(0,0,0)]
        assert m == 56
        triple = F(joint[tau,(1,1,1)], m)
        ab = F(joint[tau,(1,1,0)], m)
        c = F(joint[tau,(0,0,1)], m)
        assert (triple - ab*c)/2 == -prod(tau)*F(3,98)
    return trials


def chi(n, q):
    a = pow(n, (q-1)//2, q)
    assert a
    return 1 if a == 1 else -1


def check_primes():
    primes = [p for p in range(23, 2000)
              if all(p % i for i in range(2, int(p**0.5)+1))]
    split = {p for p in primes if p % 3 == 1 and pow(2, (p-1)//3, p) == 1}
    inert = {p for p in primes if p % 3 == 1} - split
    trials = 0
    for a, b, q in product(primes, primes[:16], (5, 7, 11, 13, 17, 19)):
        t = prod(p for p in (a,b) if p in split)
        d = prod(p for p in (a,b) if p in inert)
        w = prod(p for p in (a,b) if p % 3 == 1)
        assert chi(t,q) == chi(w,q)*chi(d,q)
        trials += 1
    return trials


if __name__ == "__main__":
    print(check_cells(), "conditional signed products and eight covariances")
    print(check_primes(), "quadratic character identities")
