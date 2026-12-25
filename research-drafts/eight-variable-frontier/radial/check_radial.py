"""Exact checks for the examples, restriction differential and determinant calculation."""
from itertools import product
from math import gcd

import sympy as sp


def obstruction():
    variables = sp.symbols("x:3")
    columns = sp.Matrix([[179, -257, 224], [35, -38, 23], [-153, 74, 147]]).T
    primes = (2, 5, 17)
    matrix = columns * sp.diag(*primes)
    assert matrix.det() == 33986400
    form = sp.Poly(sum(t**3 for t in matrix * sp.Matrix(variables)) / 170,
                   *variables, domain=sp.ZZ)
    for i, p in enumerate(primes):
        assert form.coeff_monomial(variables[i]**3) == p**3
        assert gcd(*[q for q in primes if q != p]) == 1
    for p, line in zip(primes, ((1, 0, 1), (1, 2, 1), (1, 13, 6))):
        assert sum(a**3 for a in line) % p == 0
        for i in range(3):
            col = matrix[:, i]
            assert all((a - col[0]*b) % p == 0 for a, b in zip(col, line))
        assert any(a % p for a in matrix[0, :])
        first = columns[:, 0]
        target = (1, 1, 0) if p == 2 else line
        assert first[0] % p != 0
        assert all((a - first[0]*b) % p == 0 for a, b in zip(first, target))
    # In F4 write zeta^i for a nonzero residue, exponents modulo 3.
    z = sp.symbols("z")
    for x, y, exponent in [(1, 0, 2), (1, 1, 1)]:
        diff = z**2 * (x + z**2*y) - z**exponent * (x + z*y)
        assert sp.rem(diff, z**2+z+1, z, modulus=2) == 0
    assert 170 % 9 == 8
    print("Ternary form, marked cubes, all residue lines and F4 ratios verified.")


def differential():
    # Fermat septenary source. The derivatives in frame entries are
    # multiples of the seven squared row forms by the four coordinates.
    x = sp.symbols("x:4")
    rows = [sum(t**j * x[j] for j in range(4)) for t in range(7)]
    monomials = [a for a in product(range(4), repeat=4) if sum(a) == 3]
    polys = [sp.Poly(3*row**2 * v, *x) for row in rows for v in x]
    jac = sp.Matrix([[f.coeff_monomial(m) for f in polys] for m in monomials])
    assert jac.shape == (20, 28) and jac.rank() == 20
    print("Fermat restriction differential has rank 20 on the Vandermonde frame.")


def smooth_example():
    def ternary(a, b, c):
        return a**3 + b**3 + c**3 + a*a*b + b*b*c + c*c*a + a*b*c

    def binary(u, t):
        return u**3 + u*u*t + t**3

    for n, form in [(3, ternary), (2, binary)]:
        assert all(form(*v) % 2 for v in product(range(2), repeat=n) if any(v))
    v = sp.symbols("v:8")
    x, y, u, t = v[:3], v[3:6], v[6], v[7]
    for a in x:
        partials = [sp.diff(ternary(*x), b).subs(a, 1) for b in x]
        assert list(sp.groebner(partials, *x, modulus=5)) == [1]
    assert sp.discriminant(binary(u, 1), u) == -31
    top = (ternary(*x) + 2*ternary(*y) + 4*binary(u, t)
           + 40*t*sum(a*b for a, b in zip(x, y)))
    matrix = sp.Matrix(8, 8, sp.symbols("m:64"))
    hess = sp.hessian(top, v)
    rows = [f.expand().coeff(z) for f in hess*matrix - matrix.T*hess for z in v]
    coeff = sp.Matrix(rows).jacobian(list(matrix))
    mod11 = sp.polys.matrices.DomainMatrix.from_Matrix(coeff).convert_to(sp.GF(11))
    assert mod11.rank() == 63
    f = top + 20*sum(v[:7])**2 + t
    e1 = dict(zip(v, [1]+[0]*7))
    assert f.subs(e1) == 21 and sp.diff(f, v[0]).subs(e1) == 43
    witness = [-6, 0, 14, 0, 0, 0, -7, 0]
    assert [a % 7 for a in witness] == list(e1.values())
    assert f.subs(dict(zip(v, witness))) == 0
    print("Smooth example: parity, gradient charts, rank 63, lift and witness verified.")


def norm_and_border():
    x, y, z, u, v, T = sp.symbols("x y z u v T")
    h = T**3 + T**2 - 2*T - 1
    assert sp.discriminant(h, T) == 49
    norm = sp.resultant(h, x+y*T+z*T**2, T)
    a, b = x+7*u, -2*x+7*v
    f = norm-a*b*(3*x-a-b)
    assert sp.expand(f.subs(x, 0) - (y**3-y*y*z-2*y*z*z+z**3+343*u*v*(u+v))) == 0
    at_seven = {x: 1, y: -1, z: 0, u: 0, v: 0}
    assert f.subs(at_seven) == 7 and sp.diff(f, y).subs(at_seven) % 7 == 6
    assert sp.diff(norm, y).subs({x: 1, y: 0, z: 0}) == -1

    # Check the entire linear space of corrections B in the border lemma.
    q = r, s, t = sp.symbols("r s t")
    w = sp.symbols("w:4")
    W = sp.Matrix(2, 2, w)
    U, V = sp.Matrix([r, s]), sp.Matrix([r, t])
    W0 = (-V*U.T).adjugate()
    bordered = sp.Matrix([x]).row_join(-U.T).col_join(V.row_join(W.adjugate()))
    assert sp.expand(bordered.det()-x*W.det()-(U.T*W*V)[0]) == 0

    def span_rank(forms, variables):
        polys = [sp.Poly(f, *variables) for f in forms]
        basis = sorted(set().union(*(p.monoms() for p in polys)))
        return sp.Matrix([[p.coeff_monomial(m) for m in basis] for p in polys]).rank()

    substitution = dict(zip(w, W0))
    images = [(i*j*k).subs(substitution) for i in q for h, j in enumerate(w) for k in w[h:]]
    translations = [i*j for i in list(U.T*W) + list(W*V) for j in w]
    assert all(sp.expand(f.subs(substitution)) == 0 for f in translations)
    assert span_rank(translations, q+w) == len(images)-span_rank(images, q) == 15
    print("Norm residues, bordered determinant and 15-dimensional correction space verified.")


def coordinate_planes():
    x, y, z, t, h = sp.symbols("x y z t h")
    q = x*x+y*y+z*z
    e = -3*x**3-17*y**3-5*z**3-x*y**2-x*z**2-y*z**2-15*x*y*z
    top = t**3+2*(t*q+e)
    d = top.subs(t, 7*h+3*x+17*y+5*z)
    assert d.subs({h: -2, x: 1, y: 1, z: -1}) == 1
    for variable, p in zip((h, x, y, z), (7, 3, 17, 5)):
        assert sp.Poly(d, h, x, y, z).coeff_monomial(variable**3) == p**3
    assert all(e.subs(dict(zip((x, y, z), v))) % 2 for v in product(range(2), repeat=3) if any(v))
    for form, variables in [(e, (x, y, z)), (top, (t, x, y, z))]:
        for j in variables:
            polys = [sp.diff(form, i).subs(j, 1) for i in variables]
            assert list(sp.groebner(polys, *variables, modulus=5)) == [1]

    f = sp.resultant(q.subs(x, 1), e.subs(x, 1), z)
    assert sp.Poly(f, y).all_coeffs() == [281, -150, 268, -236, 301, -154, 29]
    # Degrees of gcd with Y^(p^j)-Y count all roots in F_(p^j).
    for p, degrees in [(13, (6,)), (7, (1, 5)), (53, (1, 1, 1, 1, 2))]:
        poly = sp.Poly(f, y, modulus=p)
        assert poly.degree() == 6 and poly.discriminant() % p
        Y = value = sp.Poly(y, y, modulus=p)
        for j in range(1, 7):
            value = (value**p).rem(poly)
            assert poly.gcd(value-Y).degree() == sum(i for i in degrees if j % i == 0)

    for a, b, R in [(3, 17, 293), (3, 5, 29), (17, 5, 281)]:
        assert sp.resultant(1+t**2, -a-t**2-b*t**3, t) == R
        assert sp.isprime(R) and R % 7 in (1, 6)
        for i, j in product(range(7), repeat=2):
            if (i or j) and i*j*(b*i+(a-1)*j) % 7 == 0:
                assert (-a*i**3-i*j*j-b*j**3) % 7 not in (0, 1, 6)
    print("Four prime axes, witness, smoothness, S6 and three plane exclusions verified.")


def conic_net():
    x, y, z, t = sp.symbols("x y z t")
    f, g = 2*x+y-z, x-2*y-z
    matrix = sp.Matrix([[2*x, z, f], [z, 2*y, g], [f, g, -2*x-2*y]])
    e = sp.expand(matrix.det()/2)
    q = x*y+z*(x+y)+(x+y)**2
    d = z*z-4*x*y
    assert sp.expand(d+4*q-(z+2*x+2*y)**2) == 0
    for a in (x, y, z):
        chart = [e.diff(i).subs(a, 1) for i in (x, y, z)]
        assert list(sp.groebner(chart, x, y, z, modulus=5)) == [1]
    assert sp.resultant((g-t*f).subs({x: 1, y: t*t, z: 2*t}), t*t+t+1, t) == 16
    form = sp.cancel(-(1+t)**3*e.subs({x: 1, y: t, z: -(t+(1+t)**2)/(1+t)}))
    assert sp.Poly(form, t).all_coeffs() == [1, 17, 66, 125, 118, 53, 9]
    assert form.subs(t, -1)
    for p, degrees in [(5, (6,)), (7, (1, 5)), (79, (1, 1, 1, 1, 2))]:
        poly = sp.Poly(form, t, modulus=p)
        assert poly.discriminant() % p
        var = h = sp.Poly(t, t, modulus=p)
        for j in range(1, 7):
            h = (h**p).rem(poly)
            assert poly.gcd(h-var).degree() == sum(i for i in degrees if j % i == 0)
    b = sp.Matrix([7, 7, 3])
    at_b = dict(zip((x, y, z), b))
    assert d.subs(at_b) % 3 == 2 and e.subs(at_b) % 9 in (3, 6)
    A = sp.Matrix([[-124, 20, 16], [155, -160, 16], [-372, 60, -24]])
    assert A.det()
    for i, p in enumerate((17, 71, 73)):
        a = A[:, i]
        assert sp.isprime(p) and all(j % 9 == 0 for j in a-p*b)
        at_a = dict(zip((x, y, z), a))
        assert e.subs(at_a) == -3*p*q.subs(at_a) != 0
    # Certification in the original integral coordinates before changing t.
    t, h = sp.symbols("t h")
    change = dict(zip((x, y, z), A*sp.Matrix([x, y, z])))
    quad = 3*q.subs(change, simultaneous=True)
    cubic = e.subs(change, simultaneous=True)
    linear = 17*x+71*y+73*z
    a = 16*quad.subs({x: 1, y: 0, z: 0})-17
    assert a == -1429985
    F = (h*quad+cubic+t*(a*h*h+x*x-y*y)+t*t*(linear-h)).expand()
    assert 3*(-5)+17-1 == 1
    assert F.subs({x: 1, y: 0, z: 0, t: 1, h: 1}) == 0
    for form, variables in [(F, (x, y, z, t, h)), (F.subs(h, 0), (x, y, z, t))]:
        for j in variables:
            polys = [form.diff(i).subs(j, 1) for i in variables]
            assert list(sp.groebner(polys, *variables, modulus=7)) == [1]
    print("Smooth affine extension and off-tangent integral witness verified.")
    print("Conic net, three cycle types, nonsplit place and three prime marks verified.")


if __name__ == "__main__":
    obstruction()
    differential()
    smooth_example()
    norm_and_border()
    coordinate_planes()
    conic_net()
