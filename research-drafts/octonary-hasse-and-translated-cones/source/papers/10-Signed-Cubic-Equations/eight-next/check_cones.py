"""Exact symbolic and dimension checks accompanying cones.md.

Run inside the shared environment:
    leancap-run python3 -B check_cones.py
These tests check the displayed models and counts. The arguments in the text
prove the geometric assertions about general cubics and the arithmetic descent.
"""

from itertools import combinations_with_replacement as tuples, product
from math import prod
from sympy import Matrix, Poly, expand, groebner, hessian, symbols


# All degree-three weight-zero terms in both degenerations.
def weight_zero(weights):
    return {m for m in tuples(range(len(weights)), 3)
            if sum(weights[i] for i in m) == 0}


def family(*blocks):
    return {tuple(sorted(m)) for m in product(*blocks)}


t, z, w = range(1, 3), range(3, 5), range(5, 8)
assert weight_zero((-4, -1, -1, 0, 0, 2, 2, 2)) == (
    family([0], w, w) | family(t, t, w) | family(z, z, z))
z, w = range(1, 6), range(6, 8)
assert weight_zero((-4, 0, 0, 0, 0, 0, 2, 2)) == (
    family([0], w, w) | family(z, z, z))
assert max(min(5-i, 2*i-3) for i in range(6)) == 2
print("Both initial supports and the quinary flag bound agree")


# Ambient gradient on a projective five-space, retaining the original eight
# equations. Set all three diagonal entries equal after taking derivatives.
x, y, z, s, t, u, v, w = variables = symbols("x y z s t u v w")
A = Matrix([[x, s, t], [s, y, u], [t, u, z]])
C = A.det() + v**3 + w**3
assert expand(C - (x*(y*z-u**2)-s**2*z+2*s*t*u-t**2*y+v**3+w**3)) == 0
gradient = [C.diff(b).subs({y: x, z: x}) for b in variables]


def initial_monomials(chart):
    basis = groebner([q.subs(x, chart) for q in gradient], u, s, t, v, w,
                     order="lex", domain="QQ")
    return {q.monoms()[0] for q in basis.polys}


assert initial_monomials(0) == {
    powers for powers in product(range(3), repeat=5)
    if (sum(powers[:3]) == 2 and sum(powers[3:]) == 0)
    or (not any(powers[:3]) and sorted(powers[3:]) == [0, 2])}
bounds = (1, 2, 2, 2, 2)
assert initial_monomials(1) == {
    tuple(bound if i == j else 0 for i in range(5))
    for j, bound in enumerate(bounds)}
assert prod(bounds) == 16
H = hessian(C, variables)
for i, j in product((-1, 1), repeat=2):
    P = dict(zip(variables, (1, 1, 1, i, j, i*j, 0, 0)))
    assert all(q.subs(P) == 0 for q in gradient)
    assert H.subs(P).rank() == 3
print("Transverse length 16 at four rank-three points, none at infinity")


# Four possible length-three base schemes of a plane polar net.
nets = [
    ((y*z, x*z, x*y), (x, -y, 0), (x, 0, -z)),
    ((x*z, y*z, y**2), (y, -x, 0), (0, y, -z)),
    ((x*z-y**2, y*z, z**2), (z, y, -x), (0, z, -y)),
    ((y**2, y*z, z**2), (z, -y, 0), (0, z, -y)),
]
for index, (forms, row, other) in enumerate(nets):
    assert Matrix(row).cross(Matrix(other)) == Matrix(forms)
    # Line x+y+z=0 misses each of the support points.
    binary = [Poly(q.subs(z, -x-y), x, y) for q in forms]
    assert Matrix([[q.coeff_monomial(m) for m in (x*x, x*y, y*y)]
                   for q in binary]).rank() == 3
    for degree in range(2, 7):
        monomials = [prod(m) for m in tuples((x, y, z), degree)]
        values = [Poly(q*prod(m), x, y, z)
                  for m in tuples((x, y, z), degree-2) for q in forms]
        rank = Matrix([[f.coeff_monomial(m) for m in monomials]
                       for f in values]).rank()
        assert len(monomials) - rank == 3
    rows_at_a = Matrix([row, other]).subs({x: 1, y: 0, z: 0})
    assert rows_at_a.rank() == (0 if index == 3 else 1)
print("Four Hilbert–Burch nets, binary restrictions, lengths and row ranks")


# Nullity count in vector dimension n and quotient rank r.
def null_cost(n, r, j):
    assert 0 <= j <= 2 and 2*j <= r and 2-j <= n-r
    return (2-j)*(n-r-(2-j)) + j*(r-j) - j*(j+1)//2 + j*(n-r-(2-j))


large = []
for d in range(3):
    for r in range(2, 8):
        if 2*r < 4+d or d+r > 7 or (d, r) == (2, 3):
            continue
        direction = 6-r - int(r in (2, 3))
        assert d + direction <= 4  # double support
        if r == 2:
            direction = 1  # singular on the quinary
        assert d + direction + 6-r <= 6  # arc of length three
        assert d + 7-r - int(r in (2, 3)) <= 5
        assert d + direction + 6-r != 6 or r in (3, 4)
        for j in range(3):
            if 2*j > r or 2-j > 8-r:
                continue
            cost = null_cost(8, r, j)
            assert cost == (12-2*r, 12-r, 9)[j]
            assert d + cost <= 11
            if d + cost > 10:
                large.append((d, r, j))
assert large == [(2, 4, 2), (2, 5, 2)]
for r in range(1, 6):
    for j in range(3):
        if 2*j <= r and 2-j <= 5-r:
            assert null_cost(5, r, j) <= 4
print("The only dimension-eleven triples (stratum, rank, image rank)", large)


# Ruling motion for det([[x,y],[z,s]]), including the four kernel variables.
a, b, c, d, p = symbols("a b c d p")
B = Matrix.eye(8)[:, :6]
B[6, 4] = B[7, 5] = p
Q = hessian(x*s-y*z, (a, b, c, d, x, y, z, s))
assert B.T*Q*B == Matrix.zeros(6)
derivative = B.diff(p)
assert derivative[:, :4] == Matrix.zeros(8, 4)
assert B.row_join(derivative[:, 4:]).det() == 1
row = B[:, 4].T*Q
assert row*B == Matrix.zeros(1, 6)
assert row*derivative[:, 4] == Matrix.zeros(1, 1)
assert row*derivative[:, 5] == Matrix.eye(1)
print("Rank-four ruling has surjective motion with the prescribed kernel")

# Higher-dimensional slicing. The inequalities for n>=9 extend from these
# representatives because n advances by three and the flag bound by two.
for n in range(9, 12):
    dimension = 8*(n-8)
    assert (2*n-3)//3-1 <= n-5
    assert n-5+7*(n-8) == dimension+3
    assert n-2+7*(n-9) == dimension-1
print("Section incidences at the extremal representatives agree")
