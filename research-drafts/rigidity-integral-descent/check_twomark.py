"""Section 53. One nonplanar rational quartic and a small CRT test.

The parametrization is [T^4:T^3:T:(T^2-2)^2] in the affine parameter
chart. This checks the plane construction on a curve only, without
asserting that the curve lies on either benchmark.
"""
from math import gcd
from sympy import Poly, symbols, isprime
from sympy.ntheory.modular import crt

T = symbols('T')


def section(row):
    a, b, c, d = row
    return a*(T*T-2)**2 + b*T**4 + c*T**3 + d*T


def check(row):
    expr = section(row)
    for p, expected in [(5, [4]), (7, [1, 3])]:
        f = Poly(expr, T, modulus=p)
        assert f.degree() == 4 and f.gcd(f.diff()).degree() == 0
        assert sorted(g.degree() for g, _ in f.factor_list()[1]) == expected
    # 11 is inert, so test both marks in the quadratic residue field.
    assert pow(2, 5, 11) == 10
    p = Poly(expr, T)
    at_mark = p.rem(Poly(T*T-2, T))
    assert (at_mark.nth(0) % 121, at_mark.nth(1) % 121) == (0, 11)
    derivative = p.diff().rem(Poly(T*T-2, T))
    assert derivative.nth(0) % 11 != 0 or derivative.nth(1) % 11 != 0
    assert p.eval(0) % 11 == 0 and p.diff().eval(0) % 11 != 0
    assert p.gcd(Poly(T*T-2, T)).degree() == 0


def main():
    residues = [(1, 1, 1, 3), (1, 1, 1, 1), (0, 0, 1, 9)]
    J = 5*7*121
    row = tuple(int(crt([5, 7, 121], r)[0]) for r in zip(*residues))
    for c in (0, J, -2*J, 139*J, J**2):
        check((row[0]+c, *row[1:]))
    # A shifted small complement cannot survive the fresh prime.
    count = 0
    for A in [10**8, 10**9]:
        for b in range(-30, 31):
            if not b:
                continue
            value = b*(1+A)
            p = next(p for p in range(2, 1000)
                     if isprime(p) and gcd(p, J*(value-b)) == 1)
            c = (-b*pow(J, -1, p) % p)*J
            for shift in (c, c+J*p):
                small = b+shift
                assert (value+shift-small) % A == 0
                assert abs(small) < A//2
                assert small % p == 0 and (value+shift) % p
                assert small == 0 or (value+shift) % small
                count += 1
    print("quartic plane class", row, "mod", J, "and", count, "shifts passed")


if __name__ == "__main__":
    main()
