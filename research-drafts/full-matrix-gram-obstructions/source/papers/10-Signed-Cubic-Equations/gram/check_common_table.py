"""Exact checks for common-table.md on sample residuals and coupled shifts."""

from fractions import Fraction
from itertools import product
from math import isqrt, prod
from random import Random

from check_coupled import gram
from check_shadows import evaluate

rng = Random(12027)


def sum_table(y, a, c):
    return [[x+a*z for x, z in zip(u, v, strict=True)]
            for u, v in zip(y, c, strict=True)]


def vector_shift(v, a, r):
    return [x+a*z for x, z in zip(v, r, strict=True)]


def score(v, y, z):
    return evaluate(v, y, z, [0]*4)[0]


def fixed():
    # h, lambda, score slope and height shift. Both groups use one parameter.
    count = 0
    for h, multiplier, slope, b in product(range(-2, 3), (1, 3), (2, -2), (1, -1)):
        if slope <= multiplier*b:
            continue
        for _ in range(6):
            a = [rng.randint(-2, 2) for _ in range(4)]
            a[0] = 1
            c = gram([rng.randint(-1, 1) for _ in range(4)])
            t = 1
            while True:
                t *= 2
                assert t <= 2**14
                e = isqrt(multiplier*t**6//2)
                v, s = [h, e, 0, 0], h*h+e*e
                y = sum_table(gram(v), t**5//8, [[int(i == j) for i in range(4)]
                                                  for j in range(4)])
                assert evaluate(v, y, s, [0]*4)[1] == h
                # Position with identical vector and table.
                if score(v, y, s+t**4*b) >= slope*t**10-20:
                    continue
                # A moving vector using the same table or a forced matrix shift.
                w = vector_shift(v, t**4, a)
                if max(score(w, z, s+t**4*b)
                       for z in (y, sum_table(y, t**4, c))) < -5*t**10:
                    break
            count += 3
    return count


def cyclotomic_divisor(x, p, l):
    n = p*l
    dividend = 1-x**n
    rest = ((x**p-1)//(x-1))*((x**l-1)//(x-1))
    assert dividend % rest == 0
    f = dividend//rest
    assert f < 0 and f % 4 == 1
    assert 10*(1+(p-1)*(l-1)) > 8*n
    return f, rest


def valuation(r, p):
    def val(a):
        m = 0
        while a % p == 0:
            a //= p
            m += 1
        return m
    return val(r.numerator)-val(r.denominator)


def constants():
    # R_i and n_i for three unrelated slopes, c specified by prime valuations.
    pairs = [(11, 13), (17, 19), (23, 29)]
    n = [p*l for p, l in pairs]
    mod = prod(n)
    count = 0
    for _ in range(50):
        rr = [Fraction(rng.randint(1, 19), rng.randint(1, 19)) for _ in n]
        for p in (2, 3, 5, 7, 11, 13, 17, 19):
            residues = [valuation(r, p) for r in rr]
            e = sum((mod//a)*pow(mod//a, -1, a)*b
                    for a, b in zip(n, residues, strict=True)) % mod + mod
            for a, b in zip(n, residues, strict=True):
                assert (e-b) % a == 0 and (e-b)//a >= 2
                count += 1
    return count


def moving():
    # Pick k = -3 + 4 T^10 and R=4 for all slopes. This gives an integral x.
    count = 0
    for p, l in ((11, 13), (17, 19)):
        for t in (2, 3):
            big = (4*t)**(p*l)
            k = -3+4*big**10
            f, other = cyclotomic_divisor((4*t)**10, p, l)
            delta = (1-f)//4
            assert delta > big**8
            for slope in (-4, -1, 1, 5):
                h = -slope+k*slope
                u = -4*slope*other
                assert u*f == h
                v = [u, isqrt(delta), 0, 0]
                y = gram(v)
                z = sum(x*x for x in v)-delta
                assert evaluate(v, y, z, [0]*4)[1] == h
                for _ in range(4):
                    a = [rng.randint(-2, 2) for _ in range(4)]
                    c = gram([rng.randint(-1, 1) for _ in range(4)])
                    b = rng.randint(-8, 8)
                    w = vector_shift(v, big**4, a)
                    assert score(w, sum_table(y, big**4, c), z+big**4*b) < -10*k
                    count += 1
    return count


if __name__ == "__main__":
    print("Fixed-group scores:", fixed())
    print("Simultaneous exponent conditions:", constants())
    print("Forced moving scores:", moving())
