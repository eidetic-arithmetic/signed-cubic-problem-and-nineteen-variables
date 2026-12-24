"""Finite checks for PUB30, PI-13. Run with Python 3, no dependencies.

The local tests at x = 898 supply the finite cases for the argument in
fifth-window.md. They do not assert an integral point or prove necessity
of a screen from sample data.
"""
from itertools import product
from math import gcd, isqrt


def legendre(a, p):
    residue = pow(a % p, (p - 1) // 2, p)
    return -1 if residue == p - 1 else residue


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def necessary_residues(m):
    return {(x, y % 4) for x, y, z in product(range(m), repeat=3)
            if ((3*x - 1)*y*y + x*z*z - x**3 + 2) % m == 0}


def screen(x, argument):
    return argument % 53 == 0 or legendre(argument, 53) == (1 if x > 0 else -1)


def main():
    d = necessary_residues(16)
    assert d == {(2, 2), (6, 0), (5, 1), (5, 3), (13, 1), (13, 3)}
    assert {x for x, _ in necessary_residues(9)} == {1, 4, 7}
    print("mod 16 (x, y mod 4)", sorted(d))
    print("mod 9 allowed x", [1, 4, 7])

    x = 898
    a, n = 3*x - 1, x**3 - 2
    assert x == 2*449 == 30**2 - 2
    assert a == 2693 and n == 2*5*11*6583189
    assert all(prime(p) for p in (5, 11, 449, 2693, 6583189))
    assert x % 16 == 2 and x % 3 == 1
    assert not screen(x, x) and screen(x, a)
    # y = 2 makes z^2 an odd 2-adic unit congruent to 1 modulo 8.
    assert (n - 4*a) % 2 == 0
    assert ((n - 4*a)//2 * pow(x//2, -1, 8)) % 8 == 1
    # Nonsingular solutions, covering every odd divisor of a*x*n.
    for p, y, z in [(449, 30, 0), (2693, 0, 423),
                    (5, 1, 2), (11, 1, 4), (6583189, 1, 1650510)]:
        assert (a*y*y + x*z*z - n) % p == 0
        assert gcd(2*a*y, 2*x*z, p) == 1
    print("x = 898, exceptional local checks passed")

    # Actual first row (A,B) = (30,1), d = 0 in the public program.
    ys = [y for y in range(-x, x+1) if (y+30) % x == 0 and y % 4 == 2]
    assert ys == [-30]
    square = x*x - 3*30**2 + (30**2-2)//x
    assert isqrt(square)**2 != square
    print("A = 30, B = 1, y candidates", ys, "nonsquare target", square)

    # One full signed residue period of the combined screens.
    for x in range(-16*3*53, 16*3*53+1):
        if x % 16 != 2 or x % 3 != 1:
            continue
        a = 3*x-1
        expected = (a % 53 == 0 or legendre(a, 53) == (1 if x > 0 else -1))
        table = {i*i % 53 for i in range(1, 53)}
        keep = (a % 53 == 0 or (a % 53 in table) == (x > 0))
        assert expected == keep
    print("corrected residue rule misses no expected class on either sign")

    # Count residues only. This is neither the number of norm rows nor
    # the number of locally soluble fibres.
    lost = [x for x in range(2, 10**6+1, 16) if x % 3 == 1
            and x % 53 and (3*x-1) % 53
            and screen(x, 3*x-1) and not screen(x, x)]
    assert len(lost) == 4716
    print("positive candidates off both divisibility cases", len(lost), lost[:5])


if __name__ == "__main__":
    main()
