"""Arithmetic and polar checks for split.md. Run with python3 -B."""

from fractions import Fraction as F
from itertools import product
from math import gcd
from cmath import exp, pi


def test_example():
    p = 7
    for x, y, z in product(range(p), repeat=3):
        value = x**3 + 2*y**3 + 4*z**3 - 6*x*y*z
        assert (value % p == 0) == (x == y == z == 0)
        # u and v derivatives force x=y=0 and then the last one forces z=0.
        assert (x*x % p == y*y % p == (12*z*z-6*x*y) % p == 0) == (
            x == y == z == 0)
    # Verify the obstruction on both successive residue grades.
    for y in product(range(p), repeat=3):
        n = y[0]**3 + 2*y[1]**3 + 4*y[2]**3 - 6*y[0]*y[1]*y[2]
        assert (p*n % (p*p) == 0) == (y == (0, 0, 0))


def test_levels():
    # Test the two-coordinate elimination before taking any absolute value.
    for p in [5, 7, 11]:
        psi = lambda u: exp((2j*pi/p)*(u % p))
        gauss = sum(psi(x*x+y*y) for x, y in product(range(p), repeat=2))
        assert abs(abs(gauss)-p) < 1e-8
        for v in range(1, p):
            raw = sum(psi(a*((x+z*z)**2 + (y+z)**2 + z**3-z)+v*z)
                      for x, y, z in product(range(p), repeat=3)
                      for a in range(1, p))
            reduced = gauss*p*sum(psi(v*z) for z in range(p)
                                  if (z**3-z) % p == 0)
            assert abs(raw-reduced) < 1e-7
    # Stationary lifting at squares permits arbitrary lifts of both
    # eliminated frequencies. Check a three-variable model at p=3.
    p = 3
    q = p*p
    for u, v, w in [(0, 0, 1), (3, 6, 2), (6, 3, 4)]:
        psi = lambda b: exp((2j*pi/q)*(b % q))
        def phase(a, x, y, z):
            return a*((x+z*z)**2+(y+z)**2+z**3-z) + u*x+v*y+w*z

        raw = sum(psi(phase(a, x, y, z)) for a, x, y, z in
                  product(range(q), repeat=4) if gcd(a, p) == 1)
        stat = sum(psi(phase(a, -z*z, -z, z)) for a in range(1, p)
                   for z in range(p) if (z**3-z) % p == 0
                   and (a*(3*z*z-1)+w) % p == 0)
        assert abs(raw - p**4*stat) < 1e-7


def test_margins():
    savings = [0, F(3, 2), F(8, 3), F(9, 2), 6, F(15, 2)]
    assert max(F(j, 2) - F(r, 3) for j, r in enumerate(savings)) == F(1, 9)
    assert 6-1-F(8, 3) >= 1
    assert F(1, 9) > F(1, 16)
    assert -F(7, 2) + F(1, 9) + F(10, 3) == -F(1, 18)
    assert -F(7, 2) + F(1, 9) + 10 - 6 == F(11, 18)
    assert -1 + F(3, 2)*F(11, 18) == -F(1, 12)


if __name__ == "__main__":
    test_example()
    test_levels()
    test_margins()
    print("The singular plane, both local exponents and global margins pass.")
