"""Exact chart and differential computations for sections 28, 30 and 31."""
from sympy import Poly, expand, factor, I, Rational, simplify, sqrt, symbols

x, y, z, t, w, a, b, d = symbols("x y z t w a b d")
P = 6*x**3+x**2+1
F3 = y*z*(y+z)-P
F4 = (3*x-1)*y**2+x*z**2-x**3+2
for f, flat in [(F3, y*z*(y+z)-6-t-t**3),
                (F4, (3-t)*y**2+z**2-1+2*t**3)]:
    sub = {x: 1/t, y: y/t, z: z/t}
    assert simplify(t**3*f.subs(sub)-flat) == 0
    assert simplify(t**2*f.diff(z).subs(sub)-flat.diff(z)) == 0

# The first conic, its unit parameter and the second pencil.
r = sqrt(2)
A = ((-2-sqrt(5))*w+(-2+sqrt(5))/w)/2
Z = ((-2-sqrt(5))*w-(-2+sqrt(5))/w)/(2*I*sqrt(5))
assert simplify(A**2+5*Z**2+1) == 0
assert (A.subs(w, 1), simplify(Z.subs(w, 1))) == (-2, I)
for sign in [-1, 1]:
    rhs = (1-3*t*t)*x*x+(t*t-6*sign*r*t)*x+2*sign*r*t-6
    assert expand(F4.subs(y, sign*r+t*x)-x*(z*z-rhs)) == 0
    assert simplify(rhs.subs({t: sign/sqrt(3), x: 0})) != 0
assert simplify(F4.subs({x: (A+7)/5, y: r*(1-(A+7)/5), z: Z})) == 0

# Affine changes on the level line. Depress the cubic.
assert Poly(P, x).is_irreducible
assert Poly(P.subs(x, x-Rational(1, 18)), x).nth(1) != 0
q = x*(1-3*x)
for aa, bb in [(1, 0), (-1, Rational(1, 3))]:
    assert expand(q.subs(x, aa*x+bb)-q) == 0
h = Poly(q.subs(x, a*x+b)-a*a*q, x)
assert factor(h.nth(0)-b*(1-3*b)) == 0
assert factor(h.nth(1)-a*(1-6*b-a)) == 0

# Relative logarithmic differential on a split conic, d^2 = 1/x - 3.
T = z+d*y
assert simplify((T.diff(y)+T.diff(z)*d**2*y/z)/T-d/z) == 0
assert simplify((x*(z*z-(1/x-3)*y*y)-(x**3-2))-F4) == 0
print("infinity charts, unit orbit, affine level changes and residues checked")
