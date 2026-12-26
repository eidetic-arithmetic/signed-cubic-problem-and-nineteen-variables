"""Exact inequalities in cofactor-moments.md and sign-deletion.md."""
from fractions import Fraction as Q
from math import comb


def log_interval(x):
    assert x >= 1
    w = (x - 1) / (x + 1)
    lo = 2 * sum(w**j / j for j in range(1, 10, 2))
    return lo, lo + 2 * w**11 / (11 * (1 - w*w))


def check():
    # Cauchy saving s*(1-1/sqrt(2))/2 > .035
    s, v = Q(24, 100), Q(35, 1000)
    assert 2*s < Q(1, 2) and s - 2*v > 0 and (s - 2*v)**2 > s*s/2
    d = (Q(2, 8) - (Q(1, 2)-v)/2) / 3
    assert d/2 > Q(2, 1000)

    b, r = Q(3, 10), Q(5, 14)
    assert b < r and b + 2*r > 1 and 3*b < 1 < 3*r
    q = (1-b)**2 - (2*b-Q(1, 2))**2/2
    assert q == Q(485, 1000)

    def integral_lower(x, y):
        # Integral of log((1-u)/r) for x <= u <= y <= 1-r.
        assert x < y <= 1-r
        return ((1-x)*(log_interval((1-x)/r)[0]-1)
                - (1-y)*(log_interval((1-y)/r)[1]-1))

    h = Q(2, 3)*(1-r) + Q(2, 9)*integral_lower(r, 1-r) + Q(2, 3)*integral_lower(b, r)
    assert h > Q(473, 1000)
    gap = 3*q*Q(473, 1000) - 2*(1-b)**3
    assert gap > Q(2, 1000)

    a, b, c = Q(1, 7), Q(3, 7), Q(15, 28)
    assert 4*a+b <= 1 and min(c, a+b) > Q(1, 2) and b+c <= 1
    # Iterate V(J,I) = -(3 V(J) + V(J,S))/2.
    coeff = [Q(1)]
    for _ in range(4):
        coeff = [-(3*x+y)/2 for x, y in zip(coeff+[0], [0]+coeff, strict=True)]
    assert coeff == [Q(comb(4, k)*3**(4-k), 16) for k in range(5)]
    assert 2*coeff[0] > 6
    print(f"Two allowed giants > {d/2}, all three above 5/14 > {gap}")
    print(f"Deletion forces V >= {2*coeff[0]}, exceeding 6")


if __name__ == "__main__":
    check()
