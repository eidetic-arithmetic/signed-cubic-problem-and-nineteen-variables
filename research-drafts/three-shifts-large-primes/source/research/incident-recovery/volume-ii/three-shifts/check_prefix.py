"""Integer certificate for the two polynomials in the weighted label lemma."""

from itertools import product
from math import comb, prod

DENOMINATOR = 10**7
H = (227647, 147673, 115748, 156351, 48338, 196204, 131918,
     139014, 149668, 58959, 71341, 26701, -7646, 20288,
     21955, 31974, 104477, -17007, -38952, 44556, -57259, -45521)
G = (21475, 29112, 25278, 28892, 35482, 35295, 1886, 36747, 27228,
     -518, 15302, 10798, 33284, 18543, -130, 21044, 9694)
GROUPS = (3, 2, 2)
TABLE = list(product(*(range(n + 1) for n in GROUPS)))
BASE = [t for t in TABLE if t[0] >= 1 and sum(t[:2]) >= 2 and sum(t) >= 3]
SPARE = [t for t in BASE if sum(t) >= 4]


def symmetric(n, bad, degree):
    """Elementary symmetric sum of degree d on bad copies of -2, others 1."""
    return sum(comb(bad, j) * comb(n-bad, degree-j) * (-2)**j
               for j in range(degree + 1))


def numerator(counts, indices, coefficients):
    return sum(a * prod(symmetric(n, m, d) for n, m, d in zip(GROUPS, counts, t))
               for t, a in zip(indices, coefficients, strict=True))


def check():
    assert numerator((0, 0, 0), BASE, H) == DENOMINATOR
    for counts in TABLE:
        h = numerator(counts, BASE, H)
        g = numerator(counts, SPARE, G)
        assert abs(h) <= DENOMINATOR
        assert 5 * abs(g) < DENOMINATOR
        for k in range(13):
            den = DENOMINATOR * 5**k
            num = (-4)**k * h
            if k:
                num += 9 * k * (-4)**(k-1) * g
            assert -den <= 2 * num <= 2 * den
            if any(counts) or k:
                assert 10000 * min(2*num + den, 2*den - 2*num) > 6 * den
    # (4/5)^k * (1 + 9k/20) decreases from k = 13 on.
    assert 2 * 4**13 * (20 + 9*13) < 5**13 * 20
    assert 4 * (20 + 9*14) < 5 * (20 + 9*13)
    print('36 coefficient rows and 13 continuation lengths passed with integer arithmetic.')


if __name__ == '__main__':
    check()
