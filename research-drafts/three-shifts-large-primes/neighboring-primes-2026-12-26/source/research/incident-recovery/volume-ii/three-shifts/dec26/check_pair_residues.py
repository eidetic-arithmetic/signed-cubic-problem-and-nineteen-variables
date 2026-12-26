"""Finite calculations for pair-residues.md. Analytic bounds are separate."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod


def norm(x, y):
    return x*x - x*y + y*y


def prime(n):
    return n >= 2 and all(n % i for i in range(2, isqrt(n)+1))


# Primary Eisenstein generators have x = 1, y = 0 modulo 3.
# The real part of xi is 1 on residue 1 and -1/2 on the other two.
counts = defaultdict(Q)
for x, y in product(range(-60, 61), repeat=2):
    n = norm(x, y)
    if x % 3 == 1 and y % 3 == 0 and gcd(n, 6) == 1:
        counts[n] += 1 if (x % 2, y % 2) == (1, 0) else Q(-1, 2)
tested = 0
for p in range(5, 2000):
    if not prime(p):
        continue
    rho = int(any(pow(x, 3, p) == 2 for x in range(p)))
    sign = 1 if p % 3 == 1 else -1
    assert 3 * rho == 2 - sign + counts[p]
    tested += 1

# Orthogonality of products of Legendre symbols on selected quotient groups.
primes = (5, 7, 11, 13, 17)
masks = list(product((0, 1), repeat=len(primes)))


def legendre(x, p):
    return 1 if pow(x, (p-1)//2, p) == 1 else -1


def characters(signs):
    return tuple(prod(s**b for s, b in zip(signs, mask)) for mask in masks)


rows = [characters(signs) for signs in product((-1, 1), repeat=len(primes))]
for i, r in enumerate(rows):
    for j, s in enumerate(rows):
        assert sum(a*b for a, b in zip(r, s)) == len(rows) * (i == j)

ratios = 0
for w, v in product(range(1, 201), repeat=2):
    if gcd(w*v, prod(primes)) != 1:
        continue
    x = characters([legendre(w, p) for p in primes])
    y = characters([legendre(v, p) for p in primes])
    ratio = characters([legendre(w * pow(v, -1, p), p) for p in primes])
    assert ratio == tuple(a*b for a, b in zip(x, y))
    ratios += 1

print(tested, "prime coefficients,", len(rows)**2, "row products,", ratios, "ratios")
