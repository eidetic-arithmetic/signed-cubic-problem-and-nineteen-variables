"""Finite identities in the one-anchor spacing calculation."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod


def valuation_at_two(n):
    return (n & -n).bit_length()-1


def check_fibers():
    # Same class modulo 108 permits one-prime swaps even in a small example.
    # Every prime used here is 2 modulo 3.
    pool = (5, 11, 17, 23, 29, 41, 47, 53, 59, 71, 113, 131, 137, 149, 167, 179)
    D = 2**16
    weights = {}
    for p, q in combinations(pool, 2):
        u = p*q
        r = 0
        while 2**r*u < D:
            r += 1
        d = 2**r*u
        assert D <= d < 2*D
        weights[d] = 2**r
    total = shared = redraws = 0
    for i in range(3):
        fibers = defaultdict(list)
        for t in range(2001, 4001):
            if t % 108 != 3:
                continue
            for d in weights:
                fibers[d*(t-i)].append((d, t))
        for x, fiber in fibers.items():
            total += 1
            assert len({weights[d] for d, t in fiber}) == 1
            if len(fiber) == 1:
                continue
            shared += 1
            mass = sum(weights[d] for d, t in fiber)
            for d, t in fiber:
                assert mass == weights[d]*len(fiber)
                assert valuation_at_two(x) == valuation_at_two(d)+(i == 1)
                for e, u in fiber:
                    assert e*(u-i) == d*(t-i) == x
                    for j in (-2, -1, 1, 2):
                        assert e*(u-i+j) == d*(t-i+F(e*j, d))
                    redraws += 1
    assert shared and redraws
    return total, shared, redraws


def check_combinatorics():
    cases = 0
    for n, k in product(range(1, 13), range(10)):
        assert F(comb(n+k, k), factorial(n+k)) == F(1, factorial(n)*factorial(k))
        for count in range(k+1):
            # A fixed count-subset of the old names occurs with this probability.
            overlap = F(comb(n+k-count, k-count), comb(n+k, k))
            assert overlap <= F(k, n+k)**count
            cases += 1
    return cases


def check_mesh():
    for m in range(2, 100):
        alpha = F(3, 4)
        points = [alpha*j/(m+1) for j in range(m+1)]
        c = sum(F(2, 3)*(b-a)*(alpha-b) for a, b in zip(points, points[1:]))
        assert c == alpha**2*m/(3*(m+1))
        assert 1+alpha-4+F(2, 3)*points[-1] < 0


if __name__ == "__main__":
    check_mesh()
    print(*check_fibers(), "fibers, nontrivial fibers, redraws")
    print(check_combinatorics(), "subset bounds")
