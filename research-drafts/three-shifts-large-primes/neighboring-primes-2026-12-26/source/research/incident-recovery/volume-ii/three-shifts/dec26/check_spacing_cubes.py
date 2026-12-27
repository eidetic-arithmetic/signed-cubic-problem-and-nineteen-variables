"""Exact examples of coordinate doubling, pool partitions and common-prime bounds."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, prod


def check_doubling():
    # Three binary axes. A good pair has unequal entries on its axis.
    # Count all tests at once using a histogram of required corners.
    n = 3
    points = list(product(range(2), repeat=n))
    all_tests = range(1 << len(points))
    probabilities = []
    for h in range(n+1):
        masks = Counter()
        for v in points:
            for w in product(range(2), repeat=h):
                if any(v[j] == w[j] for j in range(h)):
                    continue
                required = 0
                for bits in product(range(2), repeat=h):
                    current = tuple(w[j] if j < h and bits[j] else v[j] for j in range(n))
                    required |= 1 << points.index(current)
                masks[required] += 1
        den = 1 << (n+h)
        probabilities.append([F(sum(k for b, k in masks.items() if t & b == b), den)
                              for t in all_tests])
    checked = 0
    for h in range(1, n+1):
        for t in all_tests:
            # The diagonal contribution is exactly half of the previous mean.
            p, q = probabilities[h-1][t], probabilities[h][t]
            assert q >= p*p-p/2
            checked += 1
    return checked


def check_partitions():
    counts = Counter()
    urn = set(range(8))
    for first in combinations(urn, 4):
        for left in combinations(first, 1):
            for right in combinations(urn.difference(first), 2):
                counts[frozenset(left+right)] += 1
    assert len(counts) == comb(8, 3)
    assert len(set(counts.values())) == 1
    return sum(counts.values())


def check_common_primes():
    checked = 0
    axes = ((5, 11), (17, 23), (29, 41), (47, 53), (59, 71))
    names = [prod(selection) for selection in product(*axes)]
    assert len(set(names)) == 2**len(axes)
    for anchor in range(3):
        offsets = [anchor-j for j in range(3) if j != anchor]
        for m in (17, 241, 123456789):
            for (q,k), (r,h) in combinations(product(names, offsets), 2):
                d = gcd(m*q+k, m*r+h)
                assert 0 < abs(r*k-q*h) <= 4*max(q,r)
                assert (r*k-q*h) % d == 0
                checked += 1
    return checked


def check_induction():
    for exponent in (1, 6, 12):
        lower = F(1, 3**exponent)
        for h in range(1, 9):
            n = 2**h
            new = F(1, 2**(n-1)*3**(n*exponent))
            assert lower**2 - F(1, 3**((exponent+2)*n)) >= new
            lower = new


if __name__ == "__main__":
    check_induction()
    print(check_doubling(), "doubling inequalities")
    print(check_partitions(), "partition samples")
    print(check_common_primes(), "common-prime tests")
