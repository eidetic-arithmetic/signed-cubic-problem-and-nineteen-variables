"""Exact example checks for Semidefinite slopes and linear factors of a cubic."""

from sympy import Matrix, Rational, expand, hessian, symbols

t, s, z, x, y, w = symbols("t s z x y w")


def check_exchange():
    cubic = t*(x**2 + y**2 + w**2) + 2*s**2*x + s**3 + t*s*y + t**2*w
    recut = expand(cubic.subs(x, (z-s)/2))
    fibres = (s, y, w)
    gram = hessian(recut, fibres)/2
    assert recut.subs({t: 0, z: 0}) == 0
    assert gram.diff(z) == Matrix.diag(1, 0, 0)
    assert gram.diff(t)[1:, 1:] == Matrix.eye(2)
    indefinite = gram.subs({t: 1, z: -2})
    assert indefinite[0, 0] < 0 < indefinite[1, 1]


def check_fixed_slope():
    a = Matrix.diag(3, 5, 7)
    b = Matrix([2*s+1, s-4, 3*s])
    variables = Matrix([x, y, w])
    c = -3*s**3 + s**2 + 1
    det = a.det()
    shifted = det*variables + a.adjugate()*b
    target = expand((a.adjugate()*b).dot(a*a.adjugate()*b) - det**2*c)
    equation = variables.dot(a*variables) + 2*b.dot(variables) + c
    assert expand(shifted.dot(a*shifted) - target - det**2*equation) == 0
    assert target.coeff(s, 3) == 3*det**2


def check_bounded_conjugate():
    quadratic = 2*t**2 + (w**2+4)*t + 2*w**2
    assert expand(quadratic-(2*t+w**2)*(t+2)) == 0
    for value in range(-100, 101):
        for root in (-2, -Rational(value**2, 2)):
            assert quadratic.subs({w: value, t: root}) == 0
        assert min(2, Rational(value**2, 2)) <= Rational(4*value**2, value**2+4)


def check_affine_remainder():
    q = x**2+y**2+w**2
    ell = 2*t+1
    lower = -2*t**3+2*t**2*x+3*y+1
    remainder = lower.subs(t, -Rational(1, 2))
    assert remainder == x/2+3*y+Rational(5, 4)
    quotient = (lower-remainder).cancel()/ell
    quotient = quotient.cancel().expand()
    assert expand(ell*(q+quotient)+remainder-(ell*q+lower)) == 0
    assert all(4*c == int(4*c) for c in quotient.as_poly(t, x, y, w).coeffs())


if __name__ == "__main__":
    check_exchange()
    check_fixed_slope()
    check_bounded_conjugate()
    check_affine_remainder()
    print("Verified the base exchange, ternary completion, Vieta roots, and affine remainder.")
