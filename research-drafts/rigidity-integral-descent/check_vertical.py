"""Finite arithmetic checks for the cover arguments in Sections 19–20."""

from fractions import Fraction as Q
from math import gcd


def reduction_counts():
    # The chart x=1 on D and the three flexes x=0.
    orders = []
    for p in (5, 7):
        chart = [(y, z) for y in range(p) for z in range(p)
                 if (y*z*(y+z)-6) % p == 0]
        orders.append(len(chart)+3)
    assert orders == [6, 9] and gcd(*orders) == 3
    print("Boundary counts at 5 and 7:", orders)


def character_sums():
    # Compare the actual contributions, including non-full inertia, with
    # the sorted lower bound and the weaker expression used after RH.
    tests = 0
    for m in range(2, 151):
        for e in range(2, m+1):
            if m % e:
                continue
            minimum = Q((m-e)*(e-1), 4*e) + Q(e*e-1, 6*e)
            lower = Q(m*(e*e-1), 6*e*e)
            assert minimum-lower == Q((m-e)*(e-1)*(e-2), 12*e**2)
            assert lower-Q(m*(e-1), 6*e) == Q(m*(e-1), 6*e**2)
            values = []
            for u in range(1, e):
                if gcd(u, e) == 1:
                    values.append(Q(sum(((-j) % m) * ((u*j) % e)
                                        for j in range(m)), m*e))
                    tests += 1
            assert min(values) == minimum >= lower
    print("Cyclic branch contributions checked:", tests)


def diagonal_examples():
    # Connected cyclic covers of P1. Local monodromy exponents sum to zero.
    # Compute all eigenspace dimensions and pair them under the diagonal.
    cases = 0
    for m in range(3, 42):
        for a in range(1, m-1):
            exps = (1, a, m-1-a)
            dims = [0]
            for j in range(1, m):
                val = sum((j*r) % m for r in exps)
                assert val % m == 0 and val >= m
                dims.append(val//m-1)
            indices = [m//gcd(m, r) for r in exps]
            g = sum(dims)
            assert 2*g-2 == -2*m + sum(m-m//e for e in indices)
            for t in range(1, m):
                if gcd(t, m) != 1:
                    continue
                weight = Q(sum(dims[j]*((-j*t) % m)
                               for j in range(1, m)), m)
                bound = Q(g-1, 3) - Q(m-3, 6) + sum(
                    Q(m*(e-1), 6*e**2) for e in indices)
                assert weight >= bound
                inv = sum(dims[j] * dims[(-t*j) % m] for j in range(m))
                total = sum(Q(dims[j]*((-t*j*r) % m), m)
                            for j in range(m) for r in exps)
                assert total - g == inv
                cases += 1
    print("Diagonal character calculations checked:", cases)


def margins():
    for k in range(1, 10001):
        # Smallest admissible g-1, rounded up, using the genus of C.
        d = max(1, (15*(k-1)+1)//2)
        margin = Q(d, 3)-1-Q(3*(k-1), 2)+(k == 1)
        assert margin > 0
    print("Positive margins for k = 1,...,10000")


if __name__ == "__main__":
    reduction_counts()
    character_sums()
    diagonal_examples()
    margins()
