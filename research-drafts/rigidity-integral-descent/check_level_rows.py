"""Exact finite steps in December-15.md. No Vojta constant is used."""
from math import isqrt

from sympy import Rational, discriminant, expand, factorint, resultant, symbols


def check():
    x, t = symbols("x L")
    f = 18*x**2 - t*x + 2
    g = -53*x**2 + 3*(t+6)*x - t - 6
    a, b = t**2-144, (t+6)*(9*t-158)
    r = t**3-108*t-11668
    assert expand(discriminant(f, x)-a) == expand(discriminant(g, x)-b) == 0
    assert expand(resultant(f, g, x)+r) == 0
    bad = {2, 3, 5, 11, 23, 53}
    for n in (resultant(r, a*b, t), discriminant(r, t), 18*53):
        assert set(factorint(abs(n))) <= bad
    approximations = [
        (a, t, -144),
        (b, 3*t-Rational(52, 3), -Rational(11236, 9)),
        (a*b, 3*t**2-52*t/3-Rational(11450, 27),
         22256*t/81-Rational(31585252, 729)),
    ]
    for value, poly, remainder in approximations:
        assert expand(value-poly**2-remainder) == 0
    small = []
    for level in range(-9997, 10000, 8):
        assert level % 8 == 3
        A = level**2-144
        B = (level+6)*(9*level-158)
        if any(n >= 0 and isqrt(n)**2 == n for n in (A, B, A*B)):
            small.append(level)
    assert small == [-37, -13]
    for p in (17, 6263, 7607):
        assert all(pow(int(d.subs(t, 3931)), (p-1)//2, p) == 1 for d in (a, b))
    print("Discriminants, resultant, bad primes, approximations, 2500 levels and three sign rows passed.")


if __name__ == "__main__":
    check()
