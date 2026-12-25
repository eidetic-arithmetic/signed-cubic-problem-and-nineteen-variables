"""Exact examples for The Last Denominator. Python 3 with SymPy."""
from fractions import Fraction as F
from itertools import product
from math import gcd
from sympy import symbols, expand, diff, resultant, Poly, cancel, Matrix, prod


def pencil():
    x, y, z, s, t = symbols("x y z s t")
    Q = x*x+y*y+z*z
    E = -3*x**3-17*y**3-5*z**3-x*y*y-x*z*z-y*z*z-15*x*y*z
    for Y, Z, expected in [(1, -1, 3), (1, 2, 3), (-2, 2, 9)]:
        # n=(Ys-Zt,-s,t). Eliminate z on t != 0, then divide by
        # the sixth power of the determinant of the binary basis.
        sub = {x: 1, z: (s*y-Y*s+Z*t)/t}
        f = cancel(t**2*Q.subs(sub))
        g = cancel(t**3*E.subs(sub))
        P = Poly(cancel(resultant(f, g, y)/t**6), s, t)
        assert P.is_homogeneous and P.total_degree() == 6
        assert P.content() == expected
        values = [int(h.subs({x: 1, y: Y, z: Z})) for h in (Q, E)]
        assert gcd(*values) == expected
        if Z == -1:
            assert [abs(v) for v in P.coeffs()] == [339,2178,7029,13764,16542,11694,4617]
        print("Pencil", (1,Y,Z), values, int(P.content()))


def polar():
    s, t = symbols("s t")
    h = [s, t, s+2*t, -2*s-3*t]
    A = prod(h)
    x = symbols("x:4")
    b = [prod(h[:i]+h[i+1:]) for i in range(4)]
    cubic = sum(prod(x[:i]+x[i+1:]) for i in range(4))
    sub = dict(zip(x,b))
    assert expand(cubic.subs(sub)) == 0
    for i in range(4):
        assert expand(diff(cubic,x[i]).subs(sub)+A*h[i]**2) == 0
    assert Matrix([[expand(a*a).coeff(s,2),expand(a*a).coeff(s).coeff(t),expand(a*a).coeff(t,2)]
                   for a in h]).rank() == 3
    print("Four-vertex polar system has rank 3")


def continuation():
    # f=x^2+y^2+z^2-x^3 on the smooth patch (1,0,0).
    def f(x,y,z):
        return x*x+y*y+z*z-x**3
    for p, a in [(3,2), (3,3), (5,2)]:
        q = p**a
        seen = set()
        for u in product(range(1,q,p), range(0,q,p), range(0,q,p)):
            if f(*u)%q:
                continue
            x,y,z = u
            grad = (2*x-3*x*x, 2*y, 2*z)
            unit = pow(grad[0], -1, q)
            normal = tuple(g*unit%q for g in grad)
            assert normal not in seen
            seen.add(normal)
            for w in product(range(q),repeat=3):
                full = f(*(m+q*n for m,n in zip(u,w)))
                row = f(*u)//q + sum(g*n for g,n in zip(grad,w))
                assert (full-q*row)%(q*q) == 0
        assert len(seen) == (q//p)**2
        print("Low words, distinct normals", q, len(seen))


def chord():
    p,j,c,B,L,beta,C,t = symbols("p j c B L beta C t")
    f = j*(j+1)*beta + t*L + t**2*B + t**3*C
    M = Matrix([[1,0,0],[j**3,p*j**2,p**2*j],
                [(j+1)**3,p*(j+1)**2,p**2*(j+1)]])
    residual = Matrix([C-c*p**2, B-p**2*beta+p*c*(2*j+1),
                       L-c*j*(j+1)+p*(2*j+1)*beta])
    raw = Matrix([C-c*p**2,p**3*f.subs(t,j/p),p**3*f.subs(t,(j+1)/p)])
    assert all(expand(e)==0 for e in M*residual-raw)
    assert expand(M.det()+p**3*j*(j+1))==0
    ident = f.subs({C:c*p**2, B:p**2*beta-p*c*(2*j+1),
                    L:c*j*(j+1)-p*(2*j+1)*beta})
    assert expand(ident-(p*t-j)*(p*t-j-1)*(c*t+beta))==0
    assert 14-8-13+3 == -4
    print("Chord chart, residual determinant and density exponent verified")


def exponents():
    cases = [(1,F(17,20),F(22,25)), (2,F(17,20),F(91,100)),
             (F(5,2),F(899,1000),F(47,50))]
    for alpha, width, cutoff in cases:
        base = -F(9,4)-F(alpha,10)
        pair = (base+F(5,2)*cutoff,base-width+F(7,2)*cutoff)
        assert max(pair) < -F(1,10)
        print("Shell endpoints", *pair)
    assert -F(9,2)-F(17,20)+F(201,100) == -F(334,100)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    pencil()
    polar()
    continuation()
    exponents()
    chord()
