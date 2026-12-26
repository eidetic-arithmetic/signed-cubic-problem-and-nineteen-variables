"""Exact finite tests for trace-norm.md. Run with Python 3 and SymPy."""

from itertools import product

import sympy as s


def characteristic_checks():
    z, a, u, m, r = s.symbols("z a u m r")
    f = z**3 - a*z**2 + u*z - m
    comp = s.Matrix([[0, 0, m], [1, 0, -u], [0, 1, a]])
    gram = s.Matrix([[0, 0, 1], [0, 1, a], [1, a, a**2-u]])
    assert gram.det() == -1
    assert (gram * comp - comp.T * gram).applyfunc(s.expand).is_zero_matrix
    assert s.expand(comp.charpoly(z).as_expr() - f) == 0
    disc = s.discriminant(f, z)
    params = {m: r**2*(a - 2*r), u: 2*a*r - 3*r**2}
    assert s.expand(f.subs(params) - (z-r)**2 * (z-a+2*r)) == 0
    assert s.expand(s.diff(disc, u).subs(params) + 4*r*(3*r-a)**3) == 0
    for p in (5, 7, 11, 13):
        for trace, norm in product(range(p), range(1, p)):
            bad = {(norm - x**3 + trace*x**2)*pow(x, -1, p) % p
                   for x in range(1, p)}
            middle = min(set(range(p)) - bad)
            assert all((x**3 - trace*x**2 + middle*x - norm) % p
                       for x in range(p))
    print("characteristic polynomial, pairing, discriminant, irreducible residues")


def matrix_checks():
    r1, r2, r3, t = s.symbols("r1 r2 r3 t")
    diag = s.diag(r1, r2, r3)
    root = s.eye(3)
    root[0, 1] = t
    result = root.inv()*diag*root - diag
    assert result == s.Matrix([[0, t*r1 - t*r2, 0], [0]*3, [0]*3])
    basis = []
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        base = s.zeros(3)
        base[j, j], base[k, k] = 1, -1
        for row, col in ((i, i), (i, j), (j, i)):
            y = base.copy()
            if row != col:
                y[row, col] = 1
            basis.append(list(y.adjugate()))
    assert s.Matrix(basis).rank() == 9
    print("elementary conjugation and all nine independent adjugates")


def cyclic_checks():
    theta = s.Symbol("theta")
    minimal = theta**3 + theta**2 - 2*theta - 1
    assert s.discriminant(minimal, theta) == 49
    assert all(minimal.subs(theta, i) % 5 for i in range(5))
    conjugates = [theta]
    for _ in range(3):
        conjugates.append(s.rem(conjugates[-1]**2-2, minimal, theta))
    assert conjugates[-1] == theta
    assert s.rem(minimal.subs(theta, conjugates[1]), minimal, theta) == 0
    assert sum(conjugates[:3]) == -1
    assert s.rem(sum(x*x for x in conjugates[:3]), minimal, theta) == 5
    a, b, c = (s.symbols(f"{letter}0:3") for letter in ("a", "b", "c"))
    d = (3+4*s.I)/5
    assert s.expand(d*(2-s.I)) == 2+s.I
    shift = s.Matrix([[0, 1, 0], [0, 0, 1], [d, 0, 0]])
    assert (shift*shift.conjugate().T).applyfunc(s.expand) == s.eye(3)
    assert shift**3 == d*s.eye(3)
    x = s.diag(*a) + s.diag(*b)*shift + shift.inv()*s.diag(*c)
    rhs = (s.prod(a) + d*s.prod(b) + d.conjugate()*s.prod(c)
           - sum(a[j]*b[(j+1) % 3]*c[(j+1) % 3] for j in range(3)))
    assert s.expand(x.det() - rhs) == 0
    assert s.expand(5*(d+d.conjugate())) == 6
    for p in (2, 5, 7):
        assert s.Rational(140, 6).as_numer_denom()[0] % p == 0
        assert 3 % p != 0
    print("cyclic algebra, inert prime, norm identity and initial local boxes")


if __name__ == "__main__":
    characteristic_checks()
    matrix_checks()
    cyclic_checks()
