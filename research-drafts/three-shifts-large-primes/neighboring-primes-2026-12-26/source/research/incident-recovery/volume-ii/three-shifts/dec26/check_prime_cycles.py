"""Exact checks for prime-cycles.md. Standard library only."""
from fractions import Fraction as F
from itertools import permutations
from math import isqrt, prod


def exponents():
    total = 0
    for k in range(5, 181):
        for c in (11, 29, 101, 333):
            delta = F(1, c*k)
            a, b = (1-delta/2)/k, (1-delta/4)/k
            assert 0 < delta < a < b < F(1, k)
            assert (k+1)*a > 1
            assert 1-k*a == delta/2 and 1-k*b == delta/4
            total += 1
    return total


def interpolation():
    total = 0
    for k in range(5, 26):
        xs = [1-F(i+1, 1000*k) for i in range(k+1)]
        weights = [1/prod(x-y for y in xs if y != x) for x in xs]
        for h in range(k+1):
            assert sum(w*x**h for x, w in zip(xs, weights)) == int(h == k)
            total += 1
    return total


def largest_factor(n):
    q = 1
    for p in range(2, isqrt(n)+1):
        if p*p > n:
            break
        while n % p == 0:
            q = p
            n //= p
    return max(q, n)


def rows():
    x = 108*800
    count = 0
    seen = set()
    for t in range(x+3, 2*x, 108):
        ns = [(t-i)//(3-i) for i in range(3)]
        qs = list(map(largest_factor, ns))
        for a, b, c in permutations(range(3)):
            if not all(qs[i]**2 > 2*x and qs[i] % 3 == 2 for i in (a, b)):
                continue
            qa, qb = qs[a], qs[b]
            ga, gb = ns[a]//qa, ns[b]//qb
            assert (3-a)*qa*ga-(3-b)*qb*gb == b-a
            assert qa != qb and ga < qa and gb < qb
            assert (qa, qb, a, b) not in seen
            seen.add((qa, qb, a, b))
            assert (t-c) % qa and (t-c) % qb
            count += 1
    assert count > 0
    return count


if __name__ == "__main__":
    print(exponents(), "bands and residual sizes")
    print(interpolation(), "leading coefficient identities")
    print(rows(), "ordered giant prime edges")
