"""Hermite data of the (x,l) projection. Tests use shifted constant levels."""
from itertools import product
from math import gcd, lcm
from jets import basis, bezout, gradient


def projected(p, k):
    x, y, z = p
    if not y*z:
        raise ValueError("nonzero y,z required")
    row = gradient(4, p)
    g = gcd(*row)
    v, w, _ = basis(tuple(a//g for a in row))

    def dl(u):
        return (k+2*x)*u[0]-6*y*u[1]-2*z*u[2]

    m, a, b = bezout(v[0], w[0])
    n = abs(v[0]*dl(w)-w[0]*dl(v))//m
    return m, (a*dl(v)+b*dl(w)) % n, n


def check():
    count = 0
    for x, y, z in product(range(-3, 4), repeat=3):
        if not y*z:
            continue
        p = x, y, z
        g = gcd(*gradient(4, p))
        m0, r0, n0 = projected(p, 0)
        assert m0*n0*g == 4*abs(y*z)
        assert n0 == lcm(2*abs(y)//gcd(x, 2*y),
                         2*abs(z)//gcd(3*x-1, 2*z))
        # Varying the constant in F changes the constant in f, not f_x or q_x.
        for k in [-13, 0, 1, 18]:
            m, r, n = projected(p, k)
            assert (m, r, n) == (m0, (r0+k*m0) % n0, n0)
            level = k*x-(3*y*y+z*z-x*x)
            fx = 2*k*x-level
            qx = 2*(1-3*k)*x+3*level+k
            for a, b in product(range(-7, 8), repeat=2):
                member = a % m == 0 and (b-r*(a//m)) % n == 0
                rows = ((x*b-fx*a) % (2*y) == 0 and
                        ((3*x-1)*b+qx*a) % (2*z) == 0)
                assert rows == member
                count += 1
    print(count, "lattice membership tests passed")


if __name__ == "__main__":
    check()
