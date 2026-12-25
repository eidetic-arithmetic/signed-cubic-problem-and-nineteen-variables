"""Finite checks at smooth points on translated constant levels, sections 32-33."""
from itertools import product
from math import gcd
from sympy import Poly, symbols
from jets import basis, chart, correction, cross, dot, gradient, minimum


def verify_lattice():
    count = 0
    for n in product(range(-5, 6), repeat=3):
        if gcd(*n) != 1:
            continue
        data = basis(n)
        r, s, e = data
        assert dot(n, e) == 1 and cross(r, s) in (n, tuple(-x for x in n))
        m = minimum(n)
        assert all(dot(n, v) for v in product(range(1-m, m), repeat=3) if any(v))
        for k in [-10001, -1, 0, 1, 31337]:
            v = correction(n, data, k)
            assert dot(n, v) == k
            assert 2*abs(dot(n, cross(v, s))) <= dot(n, n)
            assert 2*abs(dot(n, cross(r, v))) <= dot(n, n)
        count += 1
    print(count, "primitive normals and", 5*count, "corrections passed")


def verify_charts():
    s, t = symbols("s t")
    order = 8
    count = 0
    for surface in [3, 4]:
        for p in [(1, 2, 7), (2, -3, 6), (0, 1, 1), (-145, 90, 2), (1, 0, 0)]:
            series = chart(surface, p, order)
            row = gradient(surface, p)
            g = gcd(*row)
            n = tuple(a//g for a in row)
            assert all(all(x % g == 0 for x in v)
                       for k, v in series.items() if k != (0, 0))
            det = cross(series[1, 0], series[0, 1])
            assert det in [tuple(sign*g*g*x for x in n) for sign in [-1, 1]]
            x, y, z = [Poly(sum(v[h]*s**i*t**j for (i, j), v in series.items()), s, t)
                       for h in range(3)]
            f = (y*z*(y+z)-6*x**3-x*x-1 if surface == 3
                 else (3*x-1)*y*y+x*z*z-x**3+2)
            assert all(i+j > order or i+j == 0 for (i, j), a in f.terms() if a)
            assert f.nth(0, 0) != 0  # none of these test inputs is a benchmark solution
            count += 1
    print(count, "translated cubic charts passed through total degree", order)


if __name__ == "__main__":
    verify_lattice()
    verify_charts()
