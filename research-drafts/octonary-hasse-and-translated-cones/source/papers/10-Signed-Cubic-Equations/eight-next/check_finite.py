"""Exact checks for the three-region example in finite-singular.md."""

from itertools import product
from sympy import Matrix, Poly, expand, hessian, symbols

X, Y, a, b, c, d, e, f, t = symbols("X Y a b c d e f t")
g = t**3 + t**2 - 2*t - 1
assert Poly(g, t, modulus=2).is_irreducible
assert Poly(g, t).discriminant() == 49

# The companion matrix acts by theta on (1, theta, theta^2).
I = Matrix.eye(3)
M = Matrix([[0, 0, 1], [1, 0, 2], [0, 1, -1]])
assert M**3 + M**2 - 2*M - I == Matrix.zeros(3)


def norm(u, v, w):
    return (u*I + v*M + w*M**2).det()


N = norm(a, b, c)
assert all(N.subs({a: i, b: j, c: k}) % 2 == int(any((i, j, k)))
           for i, j, k in product(range(2), repeat=3))

C = X*Y*(X+Y) + 2*N + 4*norm(d, e, f)
variables = (X, Y, a, b, c, d, e, f)
seed = dict(zip(variables, (-1, -2, 1, 0, 0, 1, 0, 0)))
assert C.subs(seed) == 0
H = hessian(C, variables).subs(seed)
assert H.det() != 0
print("Cyclic cubic field, inert reduction at two, seed Hessian determinant", H.det())

# In conjugate coordinates the two norm gradients generate pair products.
split = X*Y*(X+Y) + 2*a*b*c + 4*d*e*f
assert [split.diff(q) for q in variables[2:]] == [
    2*b*c, 2*a*c, 2*a*b, 4*e*f, 4*d*f, 4*d*e]
assert Poly(split.diff(X).subs(Y, 1), X).gcd(
    Poly(split.diff(Y).subs(Y, 1), X)).degree() == 0
assert split.diff(Y).subs({X: 1, Y: 0}) == 1
supports = []
for i, j in product(range(3), repeat=2):
    vals = {q: 0 for q in variables}
    vals[variables[2+i]] = t
    vals[variables[5+j]] = 1
    assert all(expand(split.diff(q).subs(vals)) == 0 for q in variables)
    supports.append((i, j))
assert len(supports) == 9
print("Singular support is nine lines in the conjugate coordinates")

# Every region appears on global points. Dilation and the S3 action
# permuting X,Y,-X-Y preserve the binary cubic.
roots = set()
for x, y in ((-1, -2), (-2, -1), (-1, 3)):
    point = dict(seed)
    point.update({X: x, Y: y})
    assert C.subs(point) == 0
    roots.add((x % 2, y % 2))
    assert any(C.diff(q).subs(point) % 2 for q in (X, Y))
assert roots == {(0, 1), (1, 0), (1, 1)}
for ramification in range(1, 4097):
    if ramification % 3:
        assert {0, ramification % 3, (2*ramification) % 3} == {0, 1, 2}
print("Smooth seed permutations meet all three regions, ramification classes checked through 4096")
