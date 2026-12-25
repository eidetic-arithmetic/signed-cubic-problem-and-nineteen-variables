"""Finite controls for Section 58, using exact arithmetic with SymPy."""
from math import factorial, gcd, lcm, prod
from random import Random
from sympy import Matrix, Poly, Symbol, QQ, resultant

T = Symbol("T")


def reading(V):
    r = len(V)
    return Poly(T**r + 2 + 4*V[0] +
                sum(2*V[i]*T**i for i in range(1, r)), T, domain=QQ)


def decode(r, reports, errors):
    """Rational interpolation with at most errors incorrect ratios."""
    assert len(reports) >= 2*r+2*errors
    a = r+errors
    M = Matrix([[t**i for i in range(a)] +
                [(1-q)*t**i for i in range(a+1)] for t, q in reports.items()])
    basis = M.nullspace()
    if not basis:
        raise ValueError("no interpolant")
    v = basis[0]
    N = Poly.from_list(v[:a][::-1], T, domain=QQ)
    D = Poly.from_list(v[a:][::-1], T, domain=QQ)
    if D.is_zero:
        raise ValueError("zero denominator")
    common = N.gcd(D)
    D, N = D.exquo(common), N.exquo(common)
    F, G = D.monic(), N.mul_ground(1/D.LC())
    if F.degree() != r or G.is_zero or G.degree() >= r:
        raise ValueError("wrong degrees")

    def coords(P):
        V = (int((P.nth(0)-2)/4),) + tuple(int(P.nth(i)/2) for i in range(1, r))
        if P != reading(V):
            raise ValueError("not integral readings")
        return V
    if sum((F+G).eval(t) != q*F.eval(t) for t, q in reports.items()) > errors:
        raise ValueError("too many errors")
    return coords(F), coords(F+G)


def run():
    rng = Random(582)
    rows = tests = shared = 0
    for r in range(1, 7):
        for k in range(100):
            V = tuple(rng.randint(-30, 30) for _ in range(r))
            F = reading(V)
            a = 2*rng.randint(1, 7)
            I = [5+a*j for j in range(rng.randint(6*r, 10*r))]
            c = lcm(*(abs(int(F.eval(t))) for t in I[:k % 12]))
            H = Poly.from_list([c*rng.randint(1, 50) for _ in range(r)], T)
            d = [gcd(int(F.eval(t)), int(H.eval(t))) for t in I]
            R = abs(int(resultant(F.as_expr(), H.as_expr(), T)))
            assert R and (R*(a**(len(I)-1)*factorial(len(I)-1))**r) % prod(d) == 0
            shared += prod(d) != lcm(*d)
            tests += 1
        for errors in range(4):
            for corrupt in {0, errors}:
                I = [1+2*j for j in range(max(6*r, 2*r+2*errors))]
                A = 60
                V = tuple(rng.randint(-10, 10) for _ in range(r))
                F = reading(V)
                jump = A*lcm(*(abs(int(F.eval(t))) for t in I))
                W = tuple(x+rng.randint(1, 8)*jump for x in V)
                reports = {t: reading(W).eval(t)/F.eval(t) for t in I}
                assert all((q-1) % A == 0 for q in reports.values())
                while len(reports) > 2*r+2*errors:
                    reports.pop(rng.choice(list(reports)))
                for t in rng.sample(list(reports), corrupt):
                    reports[t] += A*rng.randrange(1, 99)
                assert decode(r, reports, errors) == (V, W)
                rows += 1
    print(tests, "factorial divisibility checks,", shared, "with shared factors")
    print(rows, "exact decodings in dimensions 1 through 6 with up to 3 errors")


if __name__ == "__main__":
    run()
