"""Check the eight residual slots and the two generating sections (SymPy)."""

from itertools import product

from sympy import Poly, symbols

t = symbols("T")
slots = [(0, 2), (0, 3), (0, 4), (0, 5), (1, 1), (1, 6), (3, 2), (3, 5)]


def poly(f):
    return Poly(f, t, modulus=7)


# Depress any cubic, then scale the parameter and all three slots.
units = range(1, 7)
mu3 = [1, 2, 4]
seen = set()
for a, b in slots:
    y = poly(t**3 + a * t + b)
    assert y.is_irreducible
    assert ((y**3 - 3) * (y**3 - 5)).is_sqf
    orbit = {(c * u**3 % 7, c * u * a % 7, c * b % 7)
             for u, c in product(units, mu3)}
    assert not seen.intersection(orbit)
    seen.update(orbit)
assert seen == {(d, a, b) for d in units for a, b in product(range(7), repeat=2)
                if all((d * x**3 + a * x + b) % 7 for x in range(7))}

# Work with X = A/D^2 and L = B/D^3 on 5y L^2 = X^3 - 3X + q.
y = poly(t**3 + t + 6)
q = 1 + 5 * y**3
sections = [
    (2*t**3 + 5, 5*t**3 + 2*t + 2, 1),
    (t**7 + 4*t**6 + 2*t**4 + 4*t**3 + 6*t**2 + 5*t + 4,
     2*t**9 + 3*t**8 + 3*t**7 + 6*t**5 + t**2 + 2,
     t**2 + 3*t + 5),
]
xs = []
for (A, B, D), height in zip(sections, [3, 7]):
    A, B, D = map(poly, (A, B, D))
    assert 5*y*B**2 == A**3 - 3*A*D**4 + q*D**6
    assert D.is_monic and D.gcd(A*y).degree() == 0
    assert A.degree() == 3 + 2*D.degree() == height
    assert B.degree() == 3 + 3*D.degree()
    # At infinity the model is v^2 = u^3 + 5^4.
    x, v = 5*A.LC() % 7, 25*B.LC() % 7
    assert (v**2 - x**3 - 5**4) % 7 == 0
    assert (3*x*(x**3 + 4*5**4)) % 7 == 0 and v
    xs.append(x)
assert xs[0] != xs[1]
print("Eight cubic classes and two independent specializations verified.")
