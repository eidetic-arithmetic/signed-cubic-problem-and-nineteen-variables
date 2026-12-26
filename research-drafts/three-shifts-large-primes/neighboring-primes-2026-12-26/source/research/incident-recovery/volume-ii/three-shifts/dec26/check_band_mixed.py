"""Exact checks for the identities and exponent constraints in band-mixed.md."""
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt


def verify_exponents():
    count = 0
    for k in range(2, 13):
        delta = F(1, 10*k)
        b = (1-delta/4) / k
        power = F(1, 8*k)
        level = F(1, 2) - 4*power
        assert level + power + delta < (1-delta) * (F(1, 2)-power)
        assert k*b + delta/8 + delta/17 < 1
        for r in product(range(k+1), repeat=3):
            if 2 * (sum(r) - max(r)) < k:
                assert (sum(r) - max(r))*b <= level
                count += 1
    return count


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def verify_steps(inert):
    V = v = F(1)
    count = 0
    for p in inert:
        for x, b in product([F(1), F(2, 7)], [F(0), F(1, 11), F(1, p)]):
            T = V/v * x
            H = V/v * (b + 2*(x-b)/(p-1))
            assert (T/V - (T-H)/(V*(1-F(3, p))) ==
                    x/v - (x-b)/(v*(1-F(1, p))))
            count += 1
        V *= 1 - F(3, p)
        v *= 1 - F(1, p)
    return count


def verify_rows(inert):
    band = [q for q in range(83, 180) if prime(q) and q % 3 == 2]
    count = exceptions = 0
    for j in range(1000, 3500):
        t = 108*j+3
        marks = []
        for i in range(3):
            n = (t-i)//(3-i)
            prior_hits = []
            for p in inert:
                a = all(n % h for h in inert if h < p)
                assert a == 1 - sum(prior_hits)
                prior_hits.append(a and n % p == 0)
            assert sum(prior_hits) <= 1
            qs = [q for q in band if n % q == 0]
            marks.append(len(qs))
            if any(n % (q*q) == 0 for q in qs):
                exceptions += 1
                continue
            for r in range(1, len(qs)+2):
                marked = sum(comb(sum((n//q) % h == 0 for h in band), r-1)
                             for q in qs)
                assert marked == r*comb(len(qs), r)
        coeff = [0]*(sum(marks)+1)
        for x, y, z in product(*(range(m+1) for m in marks)):
            coeff[x+y+z] += comb(marks[0], x)*comb(marks[1], y)*comb(marks[2], z)
        assert coeff == [comb(sum(marks), s) for s in range(sum(marks)+1)]
        count += 1
    assert exceptions
    return count, exceptions


if __name__ == '__main__':
    inert = [p for p in range(7, 82) if prime(p) and p % 3 == 1
             and pow(2, (p-1)//3, p) != 1]
    constraints = verify_exponents()
    algebra = verify_steps(inert)
    rows, exceptions = verify_rows(inert)
    print(f'{constraints} mixed index bounds, {algebra} local identities, '
          f'{rows} rows including {exceptions} square exceptions passed.')
