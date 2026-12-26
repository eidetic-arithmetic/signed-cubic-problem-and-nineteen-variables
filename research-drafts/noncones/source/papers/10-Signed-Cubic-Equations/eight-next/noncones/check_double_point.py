"""Checks for double-point.md, including the nonsplitting certificate."""

from itertools import product
from math import gcd

import sympy as sp


def norm(a, b, c):
    # Multiplication matrix for theta^3 + theta + 1 = 0.
    companion = sp.Matrix([[0, 0, -1], [1, 0, -1], [0, 1, 0]])
    return (a * sp.eye(3) + b * companion + c * companion**2).det()


def example():
    variables = sp.symbols('x1 x2 x3 y1 y2 y3 s t')
    x, y = variables[:3], variables[3:6]
    s, t = variables[6:]
    C = norm(*x) + 2*norm(*y) + 4*norm(s, t, 0)
    B = sum(a*b for a, b in zip(x, y)) + s*x[0] + t*y[0]
    F = C + B
    assert all(int(norm(*r)) % 2 for r in product([0, 1], repeat=3) if any(r))
    residue = dict(zip(variables, (1, 0, 0, 0, 0, 0, -1, 0)))
    assert F.subs(residue) % 2 == 0
    assert sp.diff(F, y[0]).subs(residue) % 2 == 1
    Q = sp.hessian(B, variables)
    assert Q.det() != 0
    # Every rational affine additive split supplies a nonscalar projection
    # self-adjoint for all these simultaneous forms.
    unknowns = sp.symbols('a:64')
    A = sp.Matrix(8, 8, unknowns)
    forms = [sp.hessian(sp.diff(C, u), variables) for u in variables] + [Q]
    equations = [eq for matrix in forms for eq in A.T*matrix-matrix*A if eq != 0]
    system, _ = sp.linear_eq_to_matrix(equations, unknowns)
    assert system.rank() == 63
    print('Dyadic data, nonsingular quadratic and 63 independent split constraints.')


def dimensions():
    for n in range(6, 10):
        for k in range(n - 5):
            assert n - 2 - 3 > k  # two-dimensional loss, then a norm factor
            for rank in range(3, n + 1):
                if n - rank + rank//2 >= n - 2:
                    assert rank in (3, 4)
                    assert n - rank + rank//2 == n - 2 and n - rank > k
    assert [(d, orbit, mult) for d, orbit, mult in product(range(2, 7), range(3, 7), range(1, 7))
            if d * orbit * mult <= 6] == [(2, 3, 1)]
    assert 4 + 2 - 1 < 6  # rank-two projective image cost in the dual space
    print('Dimension and degree inequalities checked.')


def prime_adjustment():
    for D in (-24, -15, -8, -4, 5, 8, 12, 13, 17, 21, 24):
        modulus = 24 * abs(D)
        units = [i for i in range(modulus) if gcd(i, modulus) == 1]
        char = {i: sp.kronecker_symbol(D, i) for i in units}
        negative = next(i for i in units if char[i] == -1)
        for i in units:
            factor = negative if char[i] == -1 else 1
            assert char[i * factor**3 % modulus] == 1
    print('Quadratic character adjustment checked at eleven discriminants.')


if __name__ == '__main__':
    example()
    dimensions()
    prime_adjustment()
