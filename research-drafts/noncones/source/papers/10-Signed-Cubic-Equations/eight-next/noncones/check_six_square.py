"""Exact checks for six-square.md. Run with python3 -B."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product

from check_one_square import test_norm


tau = F(1, 100)


def test_geometry():
    test_norm()
    # Over the algebraic closure use xyz+uvw and x*y^2+zuv+w^3.
    # The two torus computations scale the first coordinate to one.
    # Scalar coefficients on the disjoint blocks are immaterial here.
    def polars(x, y, z, u, v, w):
        return ((y*z, x*z, x*y, v*w, u*w, u*v),
                (y*y, 2*x*y, u*v, z*v, z*u, 3*w*w))

    def ranks(x, y, z, u, v, w):
        def triple(a, b, c):
            return (0, 2, 2, 3)[a+b+c]

        return (triple(x, y, z) + triple(u, v, w),
                (2 if y else x) + triple(z, u, v) + w)

    for i in (0, 1):
        sigma = 0
        for pt in product((0, 1), repeat=6):
            rank = ranks(*pt)[i]
            assert rank >= sum(pt)
            if not any(polars(*pt)[i]):
                sigma = max(sigma, sum(pt))
        assert sigma == 2
        for p in (5, 7):
            target = polars(*([1]*6))[i]
            roots = []
            for a in product(range(1, p), repeat=5):
                g = polars(1, *a)[i]
                if all((v-g[0]*w) % p == 0 for v, w in zip(g, target)):
                    roots.append((1, *a))
            assert len(roots) == (2, 4)[i]

    # Semistable six-variable weights and the sharp failure candidate.
    assert [(r, d) for r in range(7) for d in range(3, 7)
            if d <= min(6-r, 2*r-3)] == [(3, 3)]
    assert [(r, d, a) for r in range(7) for d in range(r+1, 6)
            for a in range(min(6-r, 2)+1)
            if -3+a-3*d+4*r >= 0] == [(4, 5, 2)]


def rows(e):
    j = (e+1)//3
    i = e-3*j
    if e == 5:
        return [(1, 1), (2, F(-3, 2))]
    return [(j, max(0, j-2+i))]


def test_digits():
    for e in range(3, 28):
        j = (e+1)//3
        i = e-3*j
        for ds in combinations_with_replacement(range(6, -1, -1), j):
            short = e == 5 and ds[0] <= 2
            if short:
                cost = F(3*ds[0], 2)-ds[0]
            else:
                cost = (F(sum(ds)+i*ds[-1], 2)-ds[0]
                        - sum(max(0, d-2) for d in ds[1:]))
            period, bound = rows(e)[int(e == 5 and not short)]
            assert cost <= bound and period == j-int(short)

    def margin(e, nu, mu):
        return (F(1, 2)-tau)*e-mu-2*max(0, 3*nu-e)-1

    # After e=5 each row repeats with an increase 1/2-3*tau in margin.
    assert min((margin(e, nu, mu)/e, e) for e in range(3, 9)
               for nu, mu in rows(e)) == (F(9, 100), 5)
    assert F(9, 100) > F(1, 12) and F(1, 2)-3*tau > F(3, 12)
    for e in range(6, 9):
        nu, mu = rows(e)[0]
        assert rows(e+3) == [(nu+1, mu+1)]
        assert margin(e+3, nu+1, mu+1)-margin(e, nu, mu) == F(1, 2)-3*tau


def test_sieve_and_collisions():
    # The sieve saving minus charge is concave in log_D(d2),log_D(d3).
    for a, b in [(0, 0), (1, 0), (0, 1)]:
        saving = min(F(1, 3), F(a+b, 2)) + 2*min(F(1, 3), F(b, 2))
        assert saving >= tau*(a+b)+F(b, 2)
    for j, rho in [(1, F(5, 3)), (2, F(4)), (3, F(5))]:
        assert rho/3-F(j, 2) >= F(1, 18) > tau
        assert rho <= 6
    exact = max(6+1+F(5, 3), 11-F(19, 10)-F(1, 3))
    assert exact == F(263, 30) and exact+3 < 12


if __name__ == "__main__":
    test_geometry()
    test_digits()
    test_sieve_and_collisions()
    print("Six-coordinate geometry, periods, tail and collision checks passed.")
