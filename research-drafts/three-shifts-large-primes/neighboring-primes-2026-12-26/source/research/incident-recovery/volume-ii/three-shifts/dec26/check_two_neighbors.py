"""Integer checks for the CRT and differencing identities in two-neighbors.md."""

from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, prod


def crt(moduli, residues):
    total = prod(moduli)
    return sum(b * (total // m) * pow(total // m, -1, m)
               for m, b in zip(moduli, residues)) % total


def phase(D, r, s, t, residues):
    V = D * r * s * t
    A = crt((D, r, s, t), residues)
    return V, A


def check_crt():
    count = 0
    for i, j, k in permutations(range(3)):
        c1, c2 = j-i, k-i
        for a, other, d in product(range(5, 10), range(5, 10), range(1, 5)):
            if a == other or (a-other) % d or gcd(a, d) != 1:
                continue
            D = d*a*other
            for r, t1, t2 in permutations((23, 29, 31)):
                for q, s in permutations((101, 103, 107), 2):
                    residues = (a*other-c1*other, (c2-c1)*other,
                                c1*(a-other), c2*a-c1*other)
                    V1, A1 = phase(D, r, s, t1, residues)
                    V2, A2 = phase(D, r, s, t2, residues)
                    U = (c1*other + A1*q*pow(q, -1, V1)) % (q*V1)
                    m, rem = divmod(U, a*other)
                    assert not rem and (m-1) % d == 0
                    assert (a*m-c1) % q == (a*m-c2) % r == 0
                    assert (other*m-c1) % s == (other*m-c2) % t1 == 0
                    l = 7
                    M = D*r*t1*s*t2
                    B0 = l*(A1*t2-A2*t1)
                    assert B0*pow(M//s, -1, s) % s == (
                        l*c1*(a-other)*pow(D*r, -1, s) *
                        (pow(t1, -1, s)-pow(t2, -1, s))) % s != 0
                    assert B0*pow(M//t2, -1, t2) % t2 == (
                        -l*(c2*a-c1*other)*pow(D*r*s, -1, t2)) % t2 != 0
                    assert gcd(B0, s*t2) == 1
                    count += 1
    return count


def check_shifts():
    n, exceptions = 0, 0
    for p1, p2, s, t in product((30, 42, 66), (17, 19), (1009, 1013), (23, 29)):
        M = p1*p2*s*t
        B0 = 13
        B = B0*pow(p1*p2, -1, s*t)
        for h in range(1, 9):
            bad = 0
            for k in range(1, 9):
                A, C = h*p1, k*p2
                offsets = (0, A, C, A+C)
                assert len({o % s for o in offsets}) == 4
                bad += len({o % t for o in offsets}) < 4
                for x in range(70):
                    xs = tuple(x+o for o in offsets)
                    test = gcd(prod(xs), M) == 1
                    assert test == (gcd(x*(x+C), p1) == gcd(x*(x+A), p2)
                                    == gcd(prod(xs), s*t) == 1)
                    if test:
                        def diff(m):
                            z1, z2, z3, z4 = (pow(y, -1, m) for y in xs)
                            return z1-z2-z3+z4
                        assert (B0*diff(M)-p1*p2*B*diff(s*t)) % M == 0
                    n += 1
            assert bad <= 2
            exceptions += bad
    assert exceptions > 0
    return n


def check_exponents():
    # In units of b we have v >= 1000 and u-v >= 1000.
    assert F("4.2") + 1 + 100 < 1000
    assert (1000-1)/2 > 490
    assert 8 < 1000  # mode smaller than either prime
    assert 4 + 3 - F("12.5") < -3
    assert (3-2)/2 > F(".4")
    assert F(".4")-F(".1") > F(".2")


if __name__ == "__main__":
    check_exponents()
    print(f"Passed {check_crt()} CRT cases, {check_shifts()} shift cases, and exponent checks.")
