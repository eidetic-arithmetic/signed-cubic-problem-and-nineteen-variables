"""Finite tests for Sections 43-44 on translated cubic levels. No V input."""
from fractions import Fraction
from math import comb, gcd

from sympy import Poly, symbols
from jets import bezout


def density(surface, point, order, modulus=None):
    """Compute F_z(point)/F_z along the implicit z branch via its discriminant."""
    x0, y0, z0 = point
    s, t = symbols("s t")
    x, y = x0+s, y0+t
    if surface == 3:
        k = y0*z0*(y0+z0)-6*x0**3-x0**2
        disc = y**4+4*y*(6*x**3+x**2+k)
        c = y0*(2*z0+y0)
    else:
        k = x0**3-(3*x0-1)*y0**2-x0*z0**2
        disc = 4*x*(x**3-k-(3*x-1)*y**2)
        c = 2*x0*z0
    assert c != 0
    disc = Poly(disc, s, t)
    assert disc.nth(0, 0) == c*c
    delta = [(i, j, int(a)) for (i, j), a in disc.terms() if i+j > 0]
    rho, power = {}, {(0, 0): 1}

    def reduce_num(n):
        return n if modulus is None else n % modulus

    for k in range(order+1):
        den = (-4*c*c)**k
        factor = (Fraction(comb(2*k, k), den) if modulus is None
                  else comb(2*k, k)*pow(den, -1, modulus) % modulus)
        nxt = {}
        for (i, j), a in power.items():
            rho[i, j] = reduce_num(rho.get((i, j), 0) + factor*a)
            for r, b, v in delta:
                if i+j+r+b <= order:
                    key = i+r, j+b
                    nxt[key] = reduce_num(nxt.get(key, 0)+v*a)
        power = nxt
    return c, rho


def central(surface, n):
    if surface == 4:
        return 3**((n-1)//2)*comb(n-1, (n-1)//2)
    if (n-1) % 3:
        return 0
    k = (n-1)//3
    return (-6)**k*comb(3*k, k)*comb(2*k, k)


def test_central():
    for surface in (3, 4):
        for point in ((1, 1, 1), (2, 1, -1), (-1, 2, 2)):
            for p in (5, 7, 11, 13):
                n = p*p if surface == 3 and p % 3 == 2 else p
                _, data = density(surface, point, 2*n-2, n)
                assert data[n-1, n-1] == central(surface, n) % n
                assert gcd(data[n-1, n-1], n) == n//p
                if n > p:
                    assert all(a % p == 0 for (i, j), a in data.items()
                               if (i+1) % p == (j+1) % p == 0)
    print("24 central coefficients checked, including the second step mod 25 and 121")


def normalizer(rho, order):
    """Return S=s+U,T=t+V with prescribed Jacobian rho through order-1."""
    u, v = {}, {}
    for degree in range(2, order+1):
        ds, dt = {}, {}
        for (i, j), a in rho.items():
            if i+j != degree-1:
                continue
            g, x, y = bezout(i+1, j+1)
            dt[i+1, j] = a*x/g
            ds[i, j+1] = -a*y/g
        for (i, j), a in u.items():
            for (r, b), h in v.items():
                if i+j+r+b-1 != degree:
                    continue
                for mult, key, out in ((r, (i+r-1, j+b), ds), (b, (i+r, j+b-1), dt)):
                    if mult:
                        out[key] = out.get(key, 0)-a*mult*h
        u.update({key: value for key, value in dt.items() if value})
        v.update({key: -value for key, value in ds.items() if value})
    u[1, 0] = v[0, 1] = Fraction(1)
    return u, v


def test_normalizer():
    for surface in (3, 4):
        order = 14
        c, rho = density(surface, (1, 1, 1), order-1)
        u, v = normalizer(rho, order)
        jac = {}
        for (i, j), a in u.items():
            for (r, b), h in v.items():
                if i+j+r+b-2 < order and i*b != j*r:
                    key = i+r-1, j+b-1
                    jac[key] = jac.get(key, 0)+a*h*(i*b-j*r)
        assert all(jac.get(key, 0) == rho.get(key, 0) for key in jac.keys() | rho.keys())
        for p in (5, 7):
            assert c % p
            first = min((i+j for col in (u, v) for (i, j), a in col.items()
                         if a.denominator % p == 0), default=None)
            expected = None if (surface, p) == (3, 5) else 2*p-1
            assert first == expected
    print("Both rational changes of parameters checked through order 14")


if __name__ == "__main__":
    test_normalizer()
    test_central()
