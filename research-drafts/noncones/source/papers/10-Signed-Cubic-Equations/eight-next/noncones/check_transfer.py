"""Exact checks on the geometric composition in transfer.md."""

from itertools import combinations_with_replacement

import sympy as s


def sparse_rank(columns, prime=101):
    """Modular rank is a lower bound for rational rank."""
    pivots = {}
    for column in columns:
        row = {key: int(val) % prime for key, val in column.items() if val % prime}
        while row:
            key = max(row)
            if key not in pivots:
                inv = pow(row[key], -1, prime)
                pivots[key] = {idx: val * inv % prime for idx, val in row.items()}
                break
            factor = row[key]
            for idx, val in pivots[key].items():
                new = (row.get(idx, 0) - factor * val) % prime
                if new:
                    row[idx] = new
                else:
                    row.pop(idx, None)
    return len(pivots)


x = s.symbols("x1:4")
y = s.symbols("y1:4")
z = s.symbols("z1:4")
u, v = s.symbols("u v")
source = x + y + z
target = x + y + (u, v)


def column(poly):
    return s.Poly(poly, *source).as_dict()


def check_smooth():
    # The target is the sum of two copies of this block, in disjoint variables.
    block = s.prod(x) + u * sum(t**2 for t in x) + u**3
    equations = [s.diff(block, t) for t in x + (u,)]
    for axis in (u, x[0]):  # all the other x charts are equivalent
        basis = s.groebner(equations + [axis - 1], *x, u)
        assert list(basis) == [1]


def check_composition():
    T = s.prod(x) + s.prod(y)
    C = T + u * sum(t**2 for t in x) + v * sum(t**2 for t in y) + u**3 + v**3
    # Index i-1 and i-2 are read cyclically in three coordinates.
    X = [z[i] * x[i] + y[i-1] * y[i-2] for i in range(3)]
    Y = [z[i] * y[i] - x[i-1] * x[i-2] for i in range(3)]
    H = X + Y + [0, 0]
    A = s.prod(z) + sum(xi * yi * zi for xi, yi, zi in zip(x, y, z))
    A += s.prod(y) - s.prod(x)
    determinant = s.Matrix([[z[0], -x[2], y[1]],
                            [y[2], z[1], -x[0]],
                            [-x[1], y[0], z[2]]]).det()
    assert s.expand(A - determinant) == 0
    substitution = dict(zip(target, H))
    assert s.expand(C.xreplace(substitution) - A*T) == 0

    # dC_H(B) - T G_2 - A R_2. All 9 translations occur in the kernel.
    derivative = [s.diff(C, t).xreplace(substitution) for t in target]
    squares = [a*b for a, b in combinations_with_replacement(source, 2)]
    columns = [column(row * t) for row in derivative for t in source]
    columns.extend(column(-T * q) for q in squares)
    columns.extend(column(-A * q) for q in squares)
    for t in source:
        lhs = sum(d * s.diff(h, t) for d, h in zip(derivative, H))
        assert s.expand(lhs - T * s.diff(A, t) - A * s.diff(T, t)) == 0
    assert sparse_rank([column(s.diff(A, t)) for t in source]) == 9
    assert len(columns) == 162 and sparse_rank(columns) == 153


def check_cone():
    T = s.prod(x) + 2*s.prod(y)
    A = s.prod(z) - 2*s.prod(x) + 4*s.prod(y)
    A += 2*sum(xi*yi*zi for xi, yi, zi in zip(x, y, z))
    X = [z[i] * x[i] + 2*y[i-1] * y[i-2] for i in range(3)]
    Y = [z[i] * y[i] - x[i-1] * x[i-2] for i in range(3)]
    assert s.expand(s.prod(X) + 2*s.prod(Y) - A*T) == 0
    assert s.Poly(u**3+u**2-2*u-1, u, modulus=2).is_irreducible


def check_conjugation():
    g = s.Matrix(3, 3, source)
    a = s.diag(1, 2, -3)
    b = g * a * g.adjugate()
    assert s.expand(s.trace(b)) == 0
    assert s.expand(b.det() - a.det()*g.det()**3) == 0


if __name__ == "__main__":
    check_smooth()
    check_composition()
    check_cone()
    check_conjugation()
    print("Smooth block, quadratic composition, 153 pivots and conjugation checked.")
