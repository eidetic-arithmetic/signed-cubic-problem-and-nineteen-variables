"""Exact identities and certificates for Section 27. Run with SymPy."""
from math import gcd
from sympy import Rational, expand, factorint, isprime, rem, symbols


def character(a, p):
    r = pow(a % p, (p-1)//2, p)
    assert r
    return 1 if r == 1 else -1


def main():
    t, x = symbols("t x")
    a, b = t*t-144, (t+6)*(9*t-158)
    R = t**3-108*t-11668
    levels = [12, -12, -6, Rational(158, 9)]
    for z, root in zip(levels, [106, 110, 106, Rational(2438, 27)]):
        assert -R.subs(t, z) == root**2
    for sign in (1, -1):
        assert rem(x**2+18*x+sign*12-(3*x**2+sign*x)**2, x**3-2, x) == 0
    assert 8**3 % 17 == 2 and character(8**2+18*8+6, 17) < 0
    L = 5515
    A, B = int(a.subs(t, L)), int(b.subs(t, L))
    assert factorint(A) == {5503: 1, 5527: 1}
    assert factorint(B) == {5521: 1, 49477: 1}
    assert factorint(R.subs(t, L)) == {3: 1, 184967: 1, 302287: 1}
    assert set(factorint(abs(53**2*A-18**2*B))) == {11, 43, 589793}
    f = lambda x, w=1: 18*x*x-L*x*w+2*w*w
    g = lambda x, w=1: -53*x*x+(L+6)*(3*x-w)*w
    F, G = (1127, -8877, -9), (147455, 1082843, 954)
    for fun, (u, v, w) in [(f, F), (g, G)]:
        assert gcd(u, v, w) == 1 and fun(u, w) == v*v
    assert 36*F[0]-L*F[2] > 0 and G[2] > 0
    assert f(Rational(1, 3)) < 0 and min(f(310), g(310)) > 0
    assert expand((36*x-L)**2-72*f(x)) == A
    assert expand((106*x-3*(L+6))**2+212*g(x)) == B
    assert f(18) % 32 == 4 and g(18) % 8 == 1
    assert f(1) % 3 == 1 and g(1) % 3 == 0 and (-106+3*(L+6)) % 3
    local = {5: 3, 7: 0, 11: 5, 43: 1, 53: 4, 5503: 1, 5521: 1,
             5527: 4, 49477: 1, 184967: 3, 302287: 5, 589793: 0}
    for p, r in local.items():
        assert isprime(p) and character(f(r), p) == character(g(r), p) == 1
    for p, r in [(184967, 170824), (302287, 269844)]:
        assert f(r) % p == g(r) % p == 0
        assert (36*r-L)*(-106*r+3*(L+6)) % p
        assert [character(q, p) for q in [-1, 2, 5503, 5521, 5527, 49477]] == [-1]+[1]*5
        assert character((F[0]-r*F[2])*(G[0]-r*G[2]), p) == -1
    print("Shift identities, both oriented rows, seeds and all local tables passed.")


if __name__ == "__main__":
    main()
