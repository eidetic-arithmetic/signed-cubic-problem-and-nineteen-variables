"""Finite checks for the conics, Smith formulas, weights and iteration."""
from fractions import Fraction
from math import gcd, isqrt, prod
from sympy import Matrix, Poly, QQ, expand, factorint, rem, symbols, ZZ
from sympy.matrices.normalforms import smith_normal_form


def conics():
    t, s, w = symbols("t s w")
    P = lambda x: 6*x**3+x**2+1
    assert Poly(P(w), w, domain=QQ).is_irreducible
    assert P(1) == 2*(5-1)
    a, b, c = t**2+24/t, 4*(18*w+1)/t, 4*(18*w*w+2*w)/t
    assert expand(t*s*(a*s*s+b*s+c-t*t*s*s)-4*(P(w+s)-P(w))) == 0
    assert rem(expand((a*(1-w)**2).subs(t, 2/(1-w)).cancel()), P(w), w) == 38*w*w-36*w+18
    assert rem(((b*b-4*a*c).subs(t, 2/(1-w))).cancel().as_numer_denom()[0], P(w), w) != 0
    assert expand((3*s-1)*2*(1-s)**2-s*(5*s*s-14*s+10)-s**3+2) == 0
    assert 14**2-4*5*10 == -4
    print("Both seed fibers and discriminants checked")


def smith():
    for y in range(1, 36):
        for z in range(1, 36):
            # Mix legs by unimodular matrices before computing the orders.
            d = Matrix.diag(y, z, y+z)
            u = Matrix([[1,y,z],[0,1,y],[0,0,1]])
            vals = smith_normal_form(u*d*u.T, domain=ZZ).diagonal()
            assert abs(prod(vals)) == y*z*(y+z)
            assert all(b % a == 0 for a, b in zip(vals, vals[1:]))
    print("1225 mixed Smith matrices checked")


def weights():
    for l in range(1, 1001):
        assert 6-3*l == 3*l-6*(l-1) <= 3*(l == 1)
        assert 6-l == 5*l-6*(l-1) <= max(6-l, 0)
    for g in range(30):
        for r in range(1, 31):
            for d in range(1, 31):
                W = 14*d - 6*(2*d+2*g-2) - 5*r
                assert 6*(2*g-2+r)+W-2*d == r
    print("1000 local orders and 27000 curve margins checked")


def C_over_den_sq(a, b):
    assert gcd(a, b) == 1
    assert all(isqrt(x)**2 == x for x in (a, a-b, a+b))
    return Fraction(prod(p**max(6-e, 0) for p,e in factorint(b).items()), b*b)


def step(a, b):
    x, y = (a*a+b*b)**2, 4*a*b*(a*a-b*b)
    assert x-y == (a*a-2*a*b-b*b)**2
    assert x+y == (a*a+2*a*b-b*b)**2
    h = gcd(x,y)
    assert h == (4 if a*b % 2 else 1)
    return x//h, y//h


def iterations():
    for A in range(2, 5002):
        a, b = step(A, 1)
        assert b % 8 == 0
        C_over_den_sq(a,b)
        c,d = step(a,b)
        assert d % 32 == 0 and d//(4*b) == a*(a-b)*(a+b)
        if A < 251:
            assert C_over_den_sq(c,d) <= C_over_den_sq(a,b)
        if A <= 10:
            a,b = step(c,d)
            assert C_over_den_sq(a,b) <= Fraction(A**9, 2**8)
    # Longer iterations via prime exponents. New odd primes have even
    # orders, hence no positive cost. Keep every possible order one prime.
    for A in range(2, 20002):
        _,b = step(A,1)
        e = (b & -b).bit_length()-1
        odd = b >> e
        simple = prod(p for p,r in factorint(odd).items() if r == 1)
        j = 2 + ((A**9-1).bit_length()+3)//4
        assert e+2*(j-1) >= 6
        assert simple**3 * 16 <= 2**(2*(e+2*(j-1)))
    print("5000 initial doublings and 20000 stopping bounds checked")


if __name__ == "__main__":
    conics()
    smith()
    weights()
    iterations()
