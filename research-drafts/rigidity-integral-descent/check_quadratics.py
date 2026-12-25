"""Exact finite checks for Section 25. No height constants are assumed."""
from functools import lru_cache
from math import isqrt
from sympy import Rational, Matrix, Poly, cancel, factorint, prod, symbols


@lru_cache(None)
def decompose(m):
    """Return s,d,h with m = s d^3 h^2 for positive m."""
    exps = factorint(m)
    s = int(prod(p for p, e in exps.items() if e == 1))
    d = int(prod(p for p, e in exps.items() if e > 1 and e % 2))
    h = isqrt(m // (s*d**3))
    assert s*d**3*h*h == m
    return s, d, h


def coefficients(T):
    for u in range(-T, T+1):
        for v in range(-T, T+1):
            B = max(2, abs(u), abs(v))
            if u*u != 4*v:
                yield u, v, B


def direct(X, T):
    for x in range(-X, X+1):
        for u, v, B in coefficients(T):
            m = x*x + u*x + v
            if m and B*decompose(abs(m))[0] <= T:
                yield x, u, v


def strips(X, T):
    # Positive q only, for levels beyond 2T. Generate from square strips
    # without factoring q(x), keeping every u allowed by the same difference.
    for s in range(1, T//2+1):
        for d in range(1, X+T+1):
            if s*d**3 > (X+T)**2:
                break
            start = s*d**3
            for h in range(1, isqrt((X+T)**2//start)+1):
                m = start*h*h
                if decompose(m) != (s, d, h):
                    continue
                b = T//s
                lo = isqrt(max(0, 4*m-4*b))
                hi = isqrt(4*m+b*b+4*b)
                for n in range(lo, hi+1):
                    delta = n*n - 4*m
                    if not delta:
                        continue
                    for u in range(-b, b+1):
                        if (n-u) % 2:
                            continue
                        v = (u*u-delta)//4
                        x = (n-u)//2
                        if 2*T < x <= X and abs(v) <= b:
                            yield x, u, v
                            yield -x, -u, v


def geometry():
    t, a, N, w, theta, x = symbols("t a N w theta x")
    f = a+(t+N/t)/2
    assert cancel((f-a)**2-N-(t-N/t)**2/4) == 0
    assert cancel(f.diff(t)-(t*t-N)/(2*t*t)) == 0
    assert cancel(2*t*(f-theta) - (t*t+2*(a-theta)*t+N)) == 0
    c = Rational(1, 6)
    f0 = f.subs({a:c, N:c*c})
    assert cancel((3*f0-1)*(t+c)**2 - 3*f0*(t-c)**2) == 0
    assert Poly(6*x**3+x**2+1, x).is_irreducible
    for n in range(1, 10):
        poly = Poly((w**n+c)**6-16*w**(3*n), w)
        assert poly.degree() == 6*n and poly.is_sqf and poly.eval(0) != 0
    gram = Matrix([[3, 1], [1, -1]])
    for m in (0, 1):
        h = Matrix([1, m])
        assert h.dot(gram.inv()*h) != -1
    for degree in range(1, 60):
        for r, p in ((1, 1), (2, 1), (2, 2)):
            if p <= degree:
                l = 2*degree - 2*(degree+p-2) - (r-p)
                assert l+2*(r-2) == r-p


if __name__ == "__main__":
    geometry()
    for x in range(2, 100001):
        j = isqrt(x)
        u, v = 2*j+1, j*j-x
        assert x*x + u*x + v == (x+j)**2
        assert u*u-4*v == 4*x+4*j+1
        assert max(2, u, abs(v)) <= 2*j+1
    for T in (2, 5, 8, 11):
        X = 256
        a = {p for p in direct(X, T) if abs(p[0]) > 2*T}
        b = set(strips(X, T))
        assert a == b
        print(f"T={T}, X={X}, {len(a)} matching triples outside |x| <= 2T")
    print("Geometry and universal construction checks passed.")
