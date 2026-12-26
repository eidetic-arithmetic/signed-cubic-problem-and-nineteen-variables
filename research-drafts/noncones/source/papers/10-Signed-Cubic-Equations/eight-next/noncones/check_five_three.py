"""Exact checks for five-three.md. Run with python3 -B."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product


def test_norm():
    # In the pure cubic algebra modulo seven.
    assert all((a**3-2) % 7 for a in range(7))
    for x, y in product(range(7), repeat=2):
        assert ((x**3+2*y**3) % 7 == 0) == (x == y == 0)
        for z in range(7):
            n = x**3 + 2*y**3 + 4*z**3 - 6*x*y*z
            assert (n % 7 == 0) == (x == y == z == 0)


def test_sieve():
    # Logarithms to base D_0 with Y=D_0^(1/3). At J=0 a concave
    # lower bound minus the linear cost takes its minimum at a vertex.
    for a, b, c in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
        saving = (2*min(F(1, 3), F(a+b+c, 2)) + min(F(1, 3), F(b+c, 2))
                  + 2*min(F(1, 3), F(c, 2)))
        assert saving >= F(a+2*b+3*c, 2)
    # J=1,2. Radical exponents paid after counting all progressions.
    assert 4 - 1 - F(3, 2) >= 1
    assert 6 - 1 - F(3, 2) >= 2
    assert 6 - 1 - 3 >= 1
    assert F(5, 3) >= F(3, 2)
    for j, rho in enumerate([0, F(3, 2), 3, F(9, 2), 6, 8]):
        assert rho >= F(3*j, 2)


def rows(e):
    b = (e+1)//3
    j = e-3*b
    if e == 5:
        return [(1, F(3, 2)), (2, -2)]
    if j == -1:
        return [(b, b-3)]
    if j == 0:
        return [(b, b-1)]
    return [(b, 0 if b == 1 else b)]


def test_digits():
    for d in range(11):
        assert F(d, 2) - max(0, d-2) <= 1
        assert d - max(0, d-2) <= 2
        for old in range(d, 11):
            assert -F(old, 2) + F(d, 2) <= 0
    for e in range(3, 18):
        b = (e+1)//3
        j = e-3*b
        for ds in combinations_with_replacement(range(10, -1, -1), b):
            nu, mu = rows(e)[int(e == 5 and ds[0] >= 4)]
            if e == 5 and ds[0] <= 3:
                assert nu == 1 and F(ds[0], 2) <= mu
            else:
                charge = (F(sum(ds) + j*ds[-1], 2) - ds[0]
                          - sum(max(0, d-2) for d in ds[1:]))
                assert nu == b and charge <= mu

    def margin(e, nu, mu):
        return (F(9*e, 16) - mu - F(10, 3)*max(0, 3*nu-e) - 1)/e

    margins = [(margin(e, nu, mu), e) for e in range(3, 9)
               for nu, mu in rows(e)]
    assert min(margins) == (F(1, 48), 8)
    # The bound repeats every three digits with this linear improvement.
    assert F(1, 48) >= F(1, 50) and F(11, 16) >= F(3, 50)
    for e in range(6, 9):
        nu, mu = rows(e)[0]
        assert rows(e+3) == [(nu+1, mu+1)]
        assert (e+3)*margin(e+3, nu+1, mu+1)-e*margin(e, nu, mu) == F(11, 16)
    assert F(1, 16) < F(1, 10)
    assert -F(17, 5) + F(10, 3) == -F(1, 15)
    assert -1 + F(3, 5)*F(3, 2) == -F(1, 10)


if __name__ == "__main__":
    test_norm()
    test_sieve()
    test_digits()
    print("The norm obstruction, collision sieve and Hessian exponents pass.")
