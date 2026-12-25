"""Exact checks for the all-level fourth moment example."""
from itertools import product
from math import isqrt
from sympy import symbols, groebner, hessian, discriminant

x, y, z = xyz = symbols('x y z')
T = x**3 + 2*y**3 + 4*z**3 - 6*x*y*z + 7*(x*x*y+y*y*z+x*z*z)
for a in xyz:
    assert list(groebner([T.diff(b) for b in xyz]+[a-1], *xyz, modulus=5)) == [1]
for point in product(range(7), repeat=3):
    if any(point):
        assert T.subs(dict(zip(xyz, point))) % 7
D = hessian(T.subs(z, 0), (x, y)).det().expand()
assert D == -196*x*x+72*x*y+168*y*y
d = int(discriminant(D.subs(y, 1), x))
assert d == 136896 and isqrt(d)**2 < d
assert all((42*4+294*2) % p == 0 for p in (2, 3, 7))
assert {(42*i**3+294*j**3) % 5 for i,j in product(range(5), repeat=2)} == set(range(5))
print('Smoothness, norm, Hessian and small-prime checks passed.')
