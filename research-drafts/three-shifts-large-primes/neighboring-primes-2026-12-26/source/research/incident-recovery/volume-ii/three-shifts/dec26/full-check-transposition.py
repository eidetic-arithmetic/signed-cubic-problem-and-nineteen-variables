"""Exact checks for full-transposition.md, independent of the analytic estimates."""

from fractions import Fraction as F
from itertools import product
from math import prod


def lower_cube(x):
    lo, hi = 0, 200000000
    assert 0 <= x < 8
    while hi > lo + 1:
        mid = (lo+hi)//2
        if mid**3 * x.denominator <= 10**24 * x.numerator:
            lo = mid
        else:
            hi = mid
    return F(lo, 10**8)


def upper_cube(x):
    return lower_cube(x) + F(1, 10**8)


def K(a):
    # pi < 355/113 by the alternating series in Machin's identity.
    atan = lambda x, n: sum((-1)**k * x**(2*k+1)/(2*k+1) for k in range(n))
    pi = 16*atan(F(1, 5), 7) - 4*atan(F(1, 239), 2)
    assert pi < F(355, 113)
    assert F(173205, 100000)**2 < 3
    factor = 2*pi/(3*F(173205, 100000))
    return factor*(upper_cube(F(3))*F(3, 2)*(1-lower_cube(F(9, 16)))
                   + upper_cube(F(4))*(a-F(1, 4)))


def lower_fraction():
    c = F(2, 5)
    x = 1-c
    first = lower_cube(x*x)*sum(2*x**r/(3*r+2) for r in range(32))
    # On each panel both E and 1/(u*(1-u)^(1/3)) decrease.
    N = 1024
    step = (1-2*c)/N
    correction = 0
    for j in range(N):
        u = c+j*step
        x = 1-c/(1-u)
        assert 0 < x <= F(1, 3)
        series = sum(2*x**r/(3*r+2) for r in range(13)) + x**13/(1-x)
        term = upper_cube(x*x)*series/(3*u*lower_cube(1-u))
        correction += (int(term*10**10)+1)*step/10**10
    return first-correction


def derivative():
    # Replace the logarithms by independent integer weights on the factors.
    count = 0
    for n in range(1, 10):
        for sign in product((1, -1), repeat=n):
            if prod(sign) != -1:
                continue
            t = [j for j, s in enumerate(sign) if s < 0]
            for w in (list(range(1, n+1)), [2**j for j in range(n)]):
                D = 0
                for subset in product((0, 1), repeat=n):
                    D += prod(s**u for s, u in zip(sign, subset))*sum(
                        v for v, u in zip(w, subset) if not u)
                assert D == (w[t[0]]*2**(n-1) if len(t) == 1 else 0)
                count += 1
    return count


def local():
    for q in (108, 54, 36):
        counts = [0]*q
        for a, b in product(range(q), repeat=2):
            counts[(a*a-a*b+b*b) % q] += 1
        for r in range(1, q, 6):
            assert counts[r] == 3*q


if __name__ == "__main__":
    first = K(F(".53"))
    second = K(F(".5005"))
    alpha = lower_fraction()
    print(float(first), float(second), float(alpha))
    assert first < F(".995")
    assert second < F(".938")
    assert alpha > F(".939")
    local()
    print(derivative(), "derivative identities, local classes and margins passed.")
