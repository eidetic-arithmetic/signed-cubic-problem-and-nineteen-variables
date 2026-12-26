"""Finite checks of the identities in pair-transfer.md and pair-asymptotic.md.

The dilation graph, phase bounds, and asymptotic estimates are analytic inputs.
"""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import gcd, lcm, prod

# Third-site ratio, including the nonunits and the reverse orientation.
count = 0
for i, j, ell in permutations(range(3)):
    k, c = i - j, i - ell
    for b in range(1, 301):
        if gcd(6, b) != 1:
            continue
        goal = c * pow(c - k, -1, b) % b
        for w in range(b):
            units = gcd(w * (w + k), b) == 1
            test = units and w * pow(w + k, -1, b) % b == goal
            assert test == ((w + c) % b == 0)
            count += 1

# When restricting to 1 mod 108, unit residues modulo m range uniformly over
# the kernel of reduction to gcd(m,108). The number of distinct characters
# after identifying restrictions must be exactly the kernel size.
groups = 0
for m in range(1, 401):
    common = gcd(108, m)
    residues = {u % m for u in range(1, lcm(m, 108) + 1, 108) if gcd(u, m) == 1}
    kernel = {u for u in range(m) if gcd(u, m) == 1 and (u - 1) % common == 0}
    assert residues == kernel
    for t in range(m):
        if gcd(t, m) == 1:
            assert {t * u % m for u in kernel} == {
                u for u in range(m) if gcd(u, m) == 1 and (u - t) % common == 0
            }
    groups += 1

# Low Mellin cancellation survives a model index sharing primes with the
# additive period. Only the separate, centered divisor must be a unit.
phases = 0
for period in range(1, 91):
    for d in range(1, 31):
        if gcd(d, period) != 1:
            continue
        for e in range(1, 22):
            assert sorted(e * r % period for r in range(period)) == sorted(
                e * d * r % period for r in range(period)
            )
            phases += 1

# The conditional third-site factor given two-site avoidance.
for p in (7, 13, 19, 31, 37, 43, 61, 67):
    assert Fraction(p - 2, p) * (1 - Fraction(1, p - 2)) == Fraction(p - 3, p)

# All possible degrees of truncation at the large factors, with arbitrary
# lower and upper values on the shorter sieve.
cases = 0
primes = [7, 13, 19, 31, 37, 43]
for size in range(len(primes) + 1):
    terms = sorted(
        (prod(J), (-1) ** r)
        for r in range(size + 1)
        for J in combinations(primes[:size], r)
    )
    for j in range(1, len(terms) + 1):
        signed = sum(x for _, x in terms[:j])
        for small, lo, hi in product([0, 1], [-3, 0, 1], [0, 1, 3]):
            if not lo <= small <= hi:
                continue
            actual = small * (size == 0)
            assert abs(hi * signed - actual) <= (hi - lo) * j + small * (len(terms) - j)
            cases += 1
print(count, "ratios,", groups, "unit groups,", phases, "period tests,", cases, "truncations")
