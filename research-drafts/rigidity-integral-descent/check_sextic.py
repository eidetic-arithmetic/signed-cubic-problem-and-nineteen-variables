"""Exact degree-six obstruction in lowpowers.tex. Run with SymPy and python-flint."""
import sympy as s
from flint import fmpz, fmpz_poly, fmpz_mpoly_ctx

B, C, D, u, r, q, L, t = s.symbols("B C D u r q L t")


def linear_zero(f, z):
    """Only eliminate when the leading coefficient is a nonzero constant."""
    p = s.Poly(f, z)
    assert p.degree() == 1 and p.LC().is_Rational and p.LC() != 0
    return s.expand(-p.nth(0) / p.LC())


def equations():
    # Reversed monic polynomials. The defect is left minus right.
    Y = 1 + q*t**2 + r*t**3
    X = 1
    for i in range(1, 6):
        W = Y**2 + B*t*X + C*t**3*Y + D*t**6
        f = s.Poly(Y*W**2 - L*t**6*Y**3 - X**3 - u*t**5*X**2 - 36*u**3*t**15, t)
        X += f.nth(i)*t**i / 3
    W = Y**2 + B*t*X + C*t**3*Y + D*t**6
    f = s.Poly(Y*W**2 - L*t**6*Y**3 - X**3 - u*t**5*X**2 - 36*u**3*t**15, t)
    assert all(f.nth(i) == 0 for i in range(6))
    d = linear_zero(f.nth(6), D)
    return {i: s.expand(f.nth(i).subs(D, d)) for i in range(7, 16)}


def zero_branch(eq):
    f = {i: v.subs(B, 0) for i, v in eq.items()}
    assert s.expand(f[10].subs(q, 0) - u**2/3) == 0
    assert s.expand(f[7] + q**2*(2*C+5*r)/9) == 0
    f = {i: v.subs(C, -5*r/2) for i, v in f.items()}
    assert s.expand(81*f[10] - q**5 - 27*u**2) == 0
    assert s.expand(f[15].subs(r, 0) + s.Rational(974, 27)*u**3) == 0
    assert s.expand(216*f[9] - 5*r*(-108*L+4*q**3+27*r**2)) == 0
    v = f[12].subs(L, (4*q**3+27*r**2)/108).subs(u**2, -q**5/27)
    assert s.expand(729*v - (q**3-27*r**2)*(4*q**3+27*r**2)) == 0
    print("B = 0: all identities verified")


def one_branch(eq):
    f = {i: v.subs(B, 1) for i, v in eq.items()}
    ell = linear_zero(f[7], L)
    f = {i: s.expand(v.subs(L, ell)) for i, v in f.items()}
    v = s.Dummy()
    a = linear_zero(f[10].subs(u**2, v), v)
    assert u not in a.free_symbols
    f = {i: s.expand(w.subs(u**2, a)) for i, w in f.items()}
    c = -s.Rational(974, 27)
    k = s.expand(f[15] - c*u**3)
    triple = f[9], f[12], s.expand(k**2 - c**2*a**3)
    assert all(w.free_symbols <= {q, r, C} for w in triple)
    return triple, a


def interpolate_resultant(j, w):
    # Both inputs are in Z[C,q]. Specialize q only at degree-preserving values.
    def table(p):
        m0, m, n = p.degrees()
        assert m0 == 0
        return [fmpz_poly([p[0, i, k] for k in range(n+1)]) for i in range(m+1)]

    left, right = table(j), table(w)
    bound = (len(left)-1)*w.degrees()[2] + (len(right)-1)*j.degrees()[2]

    def value(i):
        a, b = (fmpz_poly([p(i) for p in row]) for row in (left, right))
        assert a.degree() == len(left)-1 and b.degree() == len(right)-1
        return a.resultant(b)

    values = [value(i) for i in range(1, bound+2)]
    z, term = fmpz_poly(), fmpz_poly([1])
    for i in range(bound+1):
        factorial = fmpz.fac_ui(i)
        assert values[0] % factorial == 0
        z += term * (values[0] // factorial)
        term *= fmpz_poly([-1-i, 1])
        values = [b-a for a, b in zip(values, values[1:])]
    assert z.degree() == 538 and z(-1) == value(-1)
    return z // z.content()


def rational_candidates(triple):
    ring = fmpz_mpoly_ctx.get(("r", "C", "q"))

    def integral(p):
        terms = s.Poly(p, r, C, q, domain=s.QQ).clear_denoms(convert=True)[1].terms()
        return ring.from_dict({m: int(v) for m, v in terms})

    f, g, k = map(integral, triple)
    j0 = f.resultant(g, 0)
    factor = (3*ring.gen(2)+1)**4
    j = j0 // factor
    assert j*factor == j0
    w = f.resultant(k, 0)
    assert j.degrees() == (0, 10, 16) and w.degrees() == (0, 25, 49)
    z = interpolate_resultant(j, w)
    divisor = fmpz_poly([0, 1])**6 * fmpz_poly([1, 3])**192
    residual = z // divisor
    assert divisor*residual == z and residual.degree() == 340
    assert residual.leading_coefficient() % 67
    assert all(residual(i) % 67 for i in range(67))
    print("B = 1: degree 538, residual degree 340 has no projective root mod 67")
    return [0, -s.Rational(1, 3)]


if __name__ == "__main__":
    equations_by_order = equations()
    zero_branch(equations_by_order)
    constraints, square = one_branch(equations_by_order)
    for candidate in rational_candidates(constraints):
        polynomials = [p.subs(q, candidate) for p in (*constraints, 1-t*square)]
        ideal = s.groebner(polynomials, t, C, r, order="lex", domain=s.QQ)
        assert list(ideal) == [1]
        print(f"q = {candidate}: unit ideal over Q")

    # The companion quartic obstruction.
    d, c = s.symbols("d c")
    m = (2*d+c)/3
    rhs = s.expand(9*(m*(m-d**2-6)+2*c))
    discriminant = s.discriminant(rhs, d)
    assert discriminant == 36*(3*c**5+c**4-396*c**3-204*c**2+9376*c-30528)
    assert not s.ground_roots(discriminant, c)
    print("Quartic: discriminant has no rational root")
