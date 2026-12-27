"""Finite local identities and exponent checks for divisor-separation.md."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, prod


def check_inverse():
    total = 0
    for a, b, d in product(range(1, 15), range(1, 15), range(1, 12)):
        if gcd(a, b*d) != 1 or gcd(b, d) != 1:
            continue
        for k, r in product((-2, -1, 1, 2), range(d)):
            n = -k * pow(a, -1, b*d) + b * (r+k) * pow(a*b, -1, d)
            assert (a*n+k) % b == 0 and (a*n-r) % d == 0
            total += 1
    return total


def check_denominator():
    total = 0
    for t, other in product(range(111, 3000, 108), range(50, 3100, 13)):
        if not (t != other and t < 2*other and other < 2*t):
            continue
        for i, j in product(range(3), repeat=2):
            if i == j:
                continue
            k = i-j
            m, h = gcd(t-i, other-i), gcd(t-j, other-j)
            a, b = (t-i)//m, (other-i)//m
            assert gcd(m, h) == 1
            assert F(a*(m*b+k), b-a).denominator == abs(b-a)//h
            assert abs(t-other) % (m*h) == 0
            total += 1
    return total


def check_tilt():
    total = 0
    for r in range(1, 6):
        for removed, hits in product(range(1 << r), repeat=2):
            z = F(7, 13)
            outside = 0
            for selected in range(1 << r):
                if selected & hits & ~removed:
                    continue
                k = selected.bit_count()
                outside += (1-z)**k * z**(r-k)
            assert outside * z**((removed & hits).bit_count()) == z**hits.bit_count()
            total += 1
    for r in range(2, 20):
        for a in range(0, r+1, 2):
            assert sum((-1)**j * comb(r, j) for j in range(a+1)) >= 0
    for u in range(1, 10):
        primes = [F(1, p) for p in (5, 11, 17, 23)][:u]
        assert sum(prod(subset) for k in range(len(primes)+1)
                   for subset in combinations(primes, k)) == prod(1+p for p in primes)
    return total


def check_exponents():
    kappa, nu, n = F(1, 10**6), F(1, 10**4), F(502, 1000)
    assert 2*n - n/12 < F(963, 1000)
    assert 2*n + nu/32 - n/8 < F(963, 1000)
    assert n + nu/2 < F(963, 1000)
    assert F(963, 1000) + nu + 3*kappa < F(9995, 10000)
    assert F(999, 1000) + kappa < F(9995, 10000)
    # log(2) = 2 atanh(1/3). Bound the tail by a geometric sum.
    lo = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(12))
    hi = lo + F(2, 25*3**25)*F(9, 8)
    assert F(758, 10**4) < 1-4*hi/3 < 1-4*lo/3 < F(759, 10**4)
    assert F(4, 3) < F(925, 1000)/hi < 1/lo < F(8, 3)


if __name__ == "__main__":
    check_exponents()
    print(check_inverse(), "inverse classes")
    print(check_denominator(), "reduced denominators")
    print(check_tilt(), "prime selections")
