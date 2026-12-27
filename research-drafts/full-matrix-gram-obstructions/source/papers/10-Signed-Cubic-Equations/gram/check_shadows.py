"""Finite checks for the two cubics in shadows.md, using exact integers."""

from itertools import product
from math import gcd, isqrt
from random import Random

rng = Random(271227)


def four_squares(n):
    assert n >= 0
    for a in range(isqrt(n), -1, -1):
        m = n-a*a
        for b in range(isqrt(m), -1, -1):
            p = m-b*b
            for c in range(isqrt(p), -1, -1):
                q = p-c*c
                d = isqrt(q)
                if q == d*d:
                    return (a, b, c, d)
    raise AssertionError(n)


def evaluate(v, y, z, r):
    # Sample original list u'=w^2. Order u, e, u', w.
    u, e, up, w = v
    residuals = (e, up-u+y[0][1], up-y[3][3])
    s = sum(x*x for x in v)
    g = (sum(x*x for row in y for x in row)
         - 2*sum(v[i]*v[j]*y[i][j] for i, j in product(range(4), repeat=2))
         + z*z + sum(q*q for q in residuals) + sum(x*x for x in r))
    return g, u*(1-4*(s-z))


def test_section(g, h, delta):
    m = 1-4*delta
    assert h % m == 0
    u = h//m
    v = (u, 1, 0, 0)
    y = [[a*b for b in v] for a in v]
    z = u*u + 1 - delta
    r = four_squares(g-1-delta*delta+2*delta*(u*u+1))
    assert evaluate(v, y, z, r) == (g, h)


def test_progressions():
    count = 0
    for g, h, a, b in product(range(-3, 4), repeat=4):
        if not a and not b:
            continue
        if b == 0:
            t = 1 if a > 0 else -1
            while g+a*t < 1:
                t *= 2
            test_section(g+a*t, h, 0)
            count += 1
            continue
        delta = abs(b)
        mod = 4*delta-1
        assert gcd(mod, b) == 1
        base = (-h*pow(b, -1, mod)) % mod
        for sign in (-1, 1):
            k = sign
            while True:
                t = base + k*mod
                u = (h+b*t)//(-mod)
                if g+a*t >= 1+delta*delta-2*delta*(u*u+1):
                    break
                k *= 2
            test_section(g+a*t, h+b*t, delta)
            count += 1
    return count


def test_dyadics():
    count = 0
    for n in range(12):
        for d in range(-500, 501):
            assert ((1 << n) % (1-4*d) == 0) == (d == 0)
            count += 1
    return count


def test_cancellation():
    # Four times the squared norm of the two Gaussian section entries.
    for g in range(-1000, 1001):
        assert g*g-(g-2)**2 == 4*(g-1)
    # Top monomials (u^2 Y)^i (u^3)^j have distinct exponent pairs.
    pairs = [(2*i+3*j, i) for i in range(101) for j in range(101-i)]
    assert len(set(pairs)) == len(pairs)
    return len(pairs)


def test_density_classes():
    count = 0
    for _ in range(25):
        h = rng.randint(-100, 100)
        b = rng.choice([v for v in range(-15, 16) if v])
        primes = [p for p in (3, 7, 11, 19) if b % p]
        period, expected = 1, 1
        for p in primes:
            period *= p
            expected *= p-1
        assert sum(all((h+b*t) % p for p in primes) for t in range(period)) == expected
        count += period
    return count


if __name__ == "__main__":
    print("Dyadic factors:", test_dyadics())
    print("Progression witnesses:", test_progressions())
    print("Distinct exponent pairs:", test_cancellation())
    print("Prime classes counted:", test_density_classes())
