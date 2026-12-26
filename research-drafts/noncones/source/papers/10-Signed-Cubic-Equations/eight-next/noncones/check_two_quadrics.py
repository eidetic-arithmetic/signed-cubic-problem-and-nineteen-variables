"""Exact coefficient checks for the two successive quadrics."""

import random
from itertools import combinations_with_replacement, product

from sympy import Matrix, Rational, symbols


p = 5
t, b, w, x0, x1, x2, c, z, s = variables = symbols("t b w x0 x1 x2 c z s")
outside = variables[3:8]
affine = variables[:-1]


def norm(a, b0, c0):
    return Matrix([[a, -c0, -b0], [b0, a-c0, -b0-c0],
                   [c0, b0, a-c0]]).det()


def test_example():
    assert all((u**3 + u + 1) % p for u in range(p))
    assert all((norm(*v) % p == 0) == (v == (0, 0, 0))
               for v in product(range(p), repeat=3))
    assert (norm(w, b, 0) - w**3 - w*b**2 + b**3).expand() == 0

    rng = random.Random(431)
    def perturb(degree):
        terms = combinations_with_replacement(affine, degree)
        return sum(rng.randint(-2, 2)*monomial(v)
                   for v in terms if set(v).intersection(outside))

    def monomial(v):
        m = 1
        for x in v:
            m *= x
        return m

    C = (t*t*w + p*t*b*b + norm(x0, x1, x2) + p*norm(w, b, c)
         + p*p*z**3 + p**3*perturb(3))
    Q = -t*t - 2*p*w*w + p*b*b + p*perturb(2)
    L = w+t-b
    G = p*C + s*Q + s*s*L
    basis = Matrix.eye(9)
    V, S, E, P = (basis[:, 0], basis[:, 0]+basis[:, 1],
                  basis[:, 2]/p + basis[:, 8], basis[:, 8])
    hessian = Matrix([G]).jacobian(variables).jacobian(variables)
    def H(A):
        return hessian.xreplace(dict(zip(variables, A)))
    def d(A):
        return A.T*H(A)/2
    def lin(A, B):
        return (d(A)*B)[0]
    def tri(A, B, D):
        return (A.T*H(B)*D)[0]
    for A in (V, S, E, P):
        assert lin(A, A) == 0
    assert lin(V, S) == lin(V, E) == lin(E, P) == 0
    assert lin(E, S) == lin(P, S) == 0
    assert tri(V, S, E) == tri(E, S, P) == 0
    assert (lin(S, V), lin(E, V), lin(P, E)) == (p*p, 1, Rational(1, p))
    assert H(S).rank() == 9
    for A, B in ((V, E), (E, P)):
        M = d(A).col_join(A.T*H(S))
        assert M.rank() == 2
        assert M.col_join(B.T*H(S)).rank() == 3
        K = Matrix.hstack(*M.nullspace())
        assert (K.T*H(S)*K).rank() >= 5
    T = Matrix.hstack(*(d(P).col_join(basis[8, :])).nullspace())
    assert (T.T*H(P)*T).rank() >= 5

    # Hold P,V fixed and differentiate the nine equations in S,E.
    zero = Matrix.zeros(1, 9)
    rows = [(d(S), zero), (d(V), zero), (zero, d(E)), (zero, d(V)),
            (d(E), S.T*H(E)), (V.T*H(E), V.T*H(S)),
            (zero, P.T*H(E)), (d(P), zero), (P.T*H(E), P.T*H(S))]
    J = Matrix.vstack(*(a[:, :8].row_join(e[:, :8]) for a, e in rows))
    assert J.rank() == 9
    assert J.extract(list(range(9)), list(range(1, 16))).rank() == 9
    print("The norm, flag equations, quadric ranks and projection rank pass.")


if __name__ == "__main__":
    test_example()
