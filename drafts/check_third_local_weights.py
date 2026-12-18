"""Exact local densities and a certified Euler-product interval for the third cubic."""
import argparse
from collections import Counter
from fractions import Fraction
from math import isqrt
from itertools import permutations, product
from pathlib import Path
from runpy import run_path


def primes_through(limit):
    sieve = bytearray(b'\1') * (limit + 1)
    sieve[:2] = b'\0\0'
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit - p*p) // p + 1)
    return [p for p in range(2, limit + 1) if sieve[p]]


def direct_count(modulus):
    rhs = Counter(((6*t + 1)*t*t + 1) % modulus for t in range(modulus))
    return sum(rhs[y*z*(y+z) % modulus]
               for y in range(modulus) for z in range(modulus))


def artin_numerator(roots, twist, p):
    """det(p - twist * Frobenius | standard representation of S3)."""
    trace = roots - 1
    sign = -1 if roots == 1 else 1
    return p*p - twist*trace*p + sign


def good_prime(p):
    roots_1 = sum(((6*t+1)*t*t+1) % p == 0 for t in range(p))
    roots_2 = sum((t*t*t-122) % p == 0 for t in range(p))
    sign_1 = -1 if roots_1 == 1 else 1
    trace = 2*(roots_1-1) + sign_1*(roots_2-1)
    squares = {x*x % p for x in range(1, (p+1)//2)}
    # The boundary has model Y^2 = X^3 + 576 away from 2 and 3.
    ap = 0
    for x in range(p):
        value = (x*x*x+576) % p
        if value:
            ap += -1 if value in squares else 1
    points = p*p + p*trace + ap
    determinant = artin_numerator(roots_1, 1, p)**2 * artin_numerator(roots_2, sign_1, p)
    return points, Fraction(points*determinant*(p**3-ap*p+1), p**11)


def check_picard_character():
    """Use the published 27-line action to test the character on every group element."""
    line_data = run_path(str(Path(__file__).with_name('check_third_picard.py')))
    elements = product(permutations(range(3)), range(3), [1, -1])
    for (perm, shift, eps), matrix in zip(elements, line_data['actions'], strict=True):
        i = sum(z == perm[z] for z in range(3))
        j = sum(z == (eps*z+shift) % 3 for z in range(3))
        sign = -1 if i == 1 else 1
        assert matrix.trace() == 2*(i-1) + sign*(j-1)


def compute(limit):
    if limit < 61:
        raise ValueError("choose a cutoff of at least 61")
    check_picard_character()
    assert direct_count(16) == 3*16**2//4
    assert direct_count(9) == 2*9**2//9
    bad_61 = Fraction(direct_count(61)-1, 61**2)
    assert direct_count(61**2) == bad_61 * 61**4
    # Outward round to a fixed grid after every multiplication.
    scale = 10**18
    lo = hi = scale
    for p in primes_through(limit):
        if p in (2,3,61):
            continue
        points, factor = good_prime(p)
        if p <= 137:
            assert points == direct_count(p), (p,points,direct_count(p))
        num, den = factor.numerator, factor.denominator
        lo = lo*num // den
        hi = (hi*num + den-1) // den
    error = Fraction(54,limit)
    low = Fraction(lo,scale)*(1-error)
    high = Fraction(hi,scale)/(1-error)
    print('bad densities:', Fraction(3,4), Fraction(2,9), bad_61)
    print('good correction product through',limit, 'on grid',scale,':',lo,hi)
    # The endpoints are exact rationals; round outwards for display.
    digits = 10**8
    print('infinite correction bounds (units of 1e-8):',
          (low*digits).__floor__(), (high*digits).__ceil__())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('limit', nargs='?', type=int, default=10000)
    compute(parser.parse_args().limit)
