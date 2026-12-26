"""Exact finite arithmetic checks for pair-partitions.md.

These test the varying divisor cutoff, duality, and the density change of
variables.  They do not check the asymptotic estimates.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def subsets(primes):
    return [
        (prod(subset), (-1) ** size)
        for size in range(len(primes) + 1)
        for subset in combinations(primes, size)
    ]


# Different marked divisors e have different inclusion-exclusion lengths.
# The signs of their coefficients need not agree.
inert = subsets([7, 13, 19, 37])
allowed = subsets([11, 17, 23, 29])
eta = {e: s * Q(e % 7, 7) for e, s in allowed}
indices = {d * e: (d, e) for d, _ in inert for e, _ in allowed}
assert len(indices) == len(inert) * len(allowed)
truncations = 0
for a, _ in allowed:
    for b, _ in inert:
        total = sum(eta[e] for e, _ in allowed if a % e == 0)
        polynomial = 0
        retained = 0
        excluded = sum(a % e == 0 for e, _ in allowed) * sum(
            b % d == 0 for d, _ in inert
        )
        for n, (d, e) in sorted(indices.items()):
            if a % e or b % d:
                continue
            polynomial += dict(inert)[d] * eta[e]
            retained += 1
            excluded -= 1
            for small, lo, hi in product([0, 1], [-2, 0, 1], [0, 1, 3]):
                if lo <= small <= hi:
                    error = abs(hi * polynomial - small * (b == 1) * total)
                    assert error <= (hi - lo) * retained + small * excluded
                    truncations += 1

# Conditional L1 distance is the optimum over all bounded tests of the
# observed integer.  Here probabilities are unnormalized integer weights.
duality = 0
for v in product([-2, -1, 1, 2], repeat=5):
    keys = (1, 1, 2, 3, 3)
    obs = {k: sum(x for x, j in zip(v, keys) if j == k) for k in set(keys)}
    optimum = max(
        sum(g[j - 1] * x for x, j in zip(v, keys)) for g in product([-1, 1], repeat=3)
    )
    assert optimum == sum(map(abs, obs.values()))
    duality += 1

# Cube both densities to eliminate the -1/3 power.  The triangular
# transform x_i = u_i * (1 - x_1 - ... - x_{i-1}) has this Jacobian.
densities = 0
for draws in product([Q(1, 5), Q(1, 3), Q(3, 4)], repeat=4):
    for labels in product(['S', 'T'], repeat=4):
        jacobian = residual = Q(1)
        joint = independent = Q(1)
        for u, label in zip(draws, labels):
            x = residual * u
            jacobian *= residual
            joint *= ({'S': Q(1, 6), 'T': Q(1, 2)}[label] / residual) ** 3
            independent *= (Q(2, 3) * {'S': Q(1, 4), 'T': Q(3, 4)}[label]) ** 3 / (1 - u)
            residual -= x
        assert jacobian ** 3 * joint / residual == independent
        densities += 1
print(truncations, "truncations,", duality, "conditional tests,", densities, "density changes")
