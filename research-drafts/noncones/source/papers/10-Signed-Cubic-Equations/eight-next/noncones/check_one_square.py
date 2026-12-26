"""Finite arithmetic checks for one-square.md. Run with python3 -B."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product


def test_norm():
    # Multiplication by a+bT+cT^2 in the power basis, with T^3=-T-1.
    def norm(a, b, c):
        m = [(a, -c, -b), (b, a-c, -b-c), (c, b, a-c)]
        return sum(m[0][i] * (m[1][(i+1) % 3] * m[2][(i+2) % 3]
                              - m[1][(i+2) % 3] * m[2][(i+1) % 3])
                   for i in range(3))

    assert all((t**3 + t + 1) % 5 for t in range(5))
    assert all((norm(*v) % 5 == 0) == (v == (0, 0, 0))
               for v in product(range(5), repeat=3))
    for r in range(1, 10):
        assert len({j + 3*r for j in range(3)}) == 3
    assert (1 + 5) * norm(1, 0, 0) + 1**2 == 7
    # In geometric coordinates the gradient requires at most one
    # nonzero member of each triple, and z vanishes.
    assert max(sum(v) for v in product([0, 1], repeat=7)
               if sum(v[:3]) <= 1 and sum(v[3:6]) <= 1 and not v[6]) == 2


def rows(e):
    b = (e+1) // 3
    j = e-3*b
    if e == 5:
        return [(1, F(2)), (2, F(-1, 2))]
    if e == 4:
        return [(1, F(1))]
    return [(b, b+F(2*j-1, 2))]


def test_digits():
    # These four elementary maxima bound every length of digit string.
    for subtract, multiplier, bound in [(1, 1, F(1, 2)), (2, 1, 1),
                                        (1, 2, 1), (2, 2, 2)]:
        assert max(F(d*multiplier, 2) - max(0, d-subtract)
                   for d in range(8)) == bound
    # Also expand short profiles, including both fifth-power treatments.
    for e in range(3, 20):
        b = (e+1) // 3
        j = e-3*b
        for ds in combinations_with_replacement(range(7, -1, -1), b):
            short = e == 5 and ds[0] <= 2
            if short:
                cost = F(3*ds[0], 2) - max(0, ds[0]-1)
            else:
                cost = (F(sum(ds)+j*ds[-1], 2) - max(0, ds[0]-1)
                        - sum(max(0, d-2) for d in ds[1:]))
            nu, mu = rows(e)[int(e == 5 and not short)]
            assert nu == b - int(short)
            assert cost <= mu, (e, ds, cost, mu)

    def margin(e, nu, mu):
        return (F(5*e, 8) - mu - F(7, 3)*max(0, 3*nu-e) - 1)/e

    # After 5 each row repeats at e+3 with nu+1 and mu+1.
    # The unscaled gain then increases by 7/8, greater than 3/50.
    margins = [(margin(e, nu, mu), e) for e in range(3, 9)
               for nu, mu in rows(e)]
    assert min(margins) == (F(1, 48), 8)
    assert F(1, 48) >= F(1, 50) and F(7, 8) > F(3, 50)
    for e in range(6, 9):
        nu, mu = rows(e)[0]
        assert rows(e+3) == [(nu+1, mu+1)]
        assert (e+3)*margin(e+3, nu+1, mu+1)-e*margin(e, nu, mu) == F(7, 8)


def test_sieve():
    # At Y=D^(1/3), level zero uses r_i >= log_D(d_i)/2.
    # The total saving is concave on the unit simplex, so check vertices.
    for c, d in [(0, 0), (1, 0), (0, 1)]:
        s = 2*min(F(1, 3), F(c+d, 2)) + 2*min(F(1, 3), F(d, 2))
        assert s >= F(c, 2)+d
    # At level one the two pieces meet when log_D(d_4)=1/4.
    def exponent(d):
        return F(1, 2) + d/2 - max(F(1, 2), min(F(4, 3), 2*d))

    assert max(map(exponent, (F(0), F(1, 4), F(2, 3), F(1)))) == F(1, 8)
    for j, rho in [(2, 3), (3, 5), (4, 6)]:
        assert 3*j <= 2*rho <= 12
    assert 1 + F(7, 3) - F(7, 2) + F(1, 8) == -F(1, 24)


if __name__ == "__main__":
    test_norm()
    test_digits()
    test_sieve()
    print("Norm example, Hessian digits, Euler exponents and sieve bounds passed.")
