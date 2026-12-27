"""Exact examples for stable-witnesses.md on the integral model of 37.a1."""

from fractions import Fraction
from functools import cache
from math import gcd, isqrt


@cache
def point(i):
    """Affine coordinates of the i-th multiple of (0,4), for i nonzero."""
    if i < 0:
        x, y = point(-i)
        return x, -y
    assert i > 0
    if i == 1:
        return Fraction(0), Fraction(4)
    if i % 2:
        x, y = point(i-1)
        slope = (y-4)/x
        z = slope*slope-x
    else:
        x, y = point(i//2)
        slope = (3*x*x-16)/(2*y)
        z = slope*slope-2*x
    return z, slope*(x-z)-y


@cache
def code(i):
    x, y = point(i)
    a, b, c = x.numerator, isqrt(x.denominator), y.numerator
    assert b**2 == x.denominator and b**3 == y.denominator
    assert c*c == a**3-16*a*b**4+16*b**6
    h = a*a+b**4
    u = pow(a, -1, b) if b > 1 else 0
    u -= b if 2*u > b else 0
    v = (1-a*u)//b
    assert a*u+b*v == 1 and u*u+v*v <= 4*h
    return a, b, c, h


def divisibility():
    count = 0
    for j in range(1, 121):
        b = code(j)[1]
        for r in range(1, 121):
            assert gcd(b, code(r)[1]) == code(gcd(j, r))[1]
            count += 1
    return count


def quotient(j, m):
    a, b, c, _ = code(j)
    u, v, w, _ = code(m*j)
    assert v % b == 0
    assert gcd(a*w, b) == 1
    assert (u*(v//b)*c-m*a*w) % b == 0


def formal():
    count = 0
    bad = {2: 0, 37: 0}
    for j in range(1, 49):
        b = code(j)[1]
        for m in range(1, 9):
            for sj in (j, -j):
                for sm in (m, -m):
                    quotient(sj, sm)
                    count += 1
                    for p in bad:
                        bad[p] += int(b % p == 0)
    assert all(bad.values())
    return count, bad


def witnesses():
    # Test constants for the displayed finite examples only.
    lower, upper = 10**12, 64
    count = 0
    for e in range(1, 6):
        for n in range(23, 27):
            for x in (n, -n):
                j = e*(x//e)
                if code(j)[3] > upper*code(j)[1]**4 or code(j)[1] < (1+x*x)**2:
                    j += e
                r = x*j
                assert j % e == r % e == 0
                code(j//e)
                code(r//e)
                _, b, _, h = code(j)
                q, t = code(r)[3], code(r+1)[3]
                assert lower <= h <= upper*b**4
                assert q*h <= t <= q*h**3
                assert (1+x*x)**2 <= b
                assert (1+x*x)**2 < b**3
                assert all(code(g)[1] < b for g in range(1, abs(j)) if j % g == 0)
                quotient(j, x)
                count += 1
    return count


if __name__ == "__main__":
    total, primes = formal()
    print(f"{divisibility()} denominator gcds, {total} signed congruences "
          f"({primes[2]} at 2, {primes[37]} at 37), {witnesses()} lifts")
