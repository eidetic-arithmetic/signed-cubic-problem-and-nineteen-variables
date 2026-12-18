"""Certified constant for all-modulus counts of roots of 6t^3+t^2+1.

Counts both signs together. For each individual sign, divide the limit
constant by two. Run in the same directory as check_third_local_weights.py.
"""
from fractions import Fraction

from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from check_third_local_weights import primes_through


def correction(p):
    x = Fraction(1, p)
    if p == 2:
        return (1+x+2*x**2+2*x**3)*(1-x)**2
    if p == 3:
        return (1-x)*(1-x**2)
    if p == 61:
        return (1+2*x+x**2/(1-x))*(1-x)**2
    roots = sum(((6*t+1)*t*t+1) % p == 0 for t in range(p))
    return {0: 1-x**3, 1: 1-x**2, 3: (1+2*x)*(1-x)**2}[roots]


def compute(limit=10000):
    # Each good correction is in [1-3/p^2,1]. The infinite product
    # beyond the cutoff therefore lies between 1-3/limit and 1.
    grid = 10**18
    lo = hi = grid
    for p in primes_through(limit):
        factor = correction(p)
        a, b = factor.as_integer_ratio()
        lo = lo*a//b
        hi = (hi*a+b-1)//b
    lower = Fraction(lo,grid)*(1-Fraction(3,limit))
    upper = Fraction(hi,grid)
    # Bracket the real unit in its monotonicity interval [27,28].
    a, b = Decimal('27.1852761980'), Decimal('27.1852761981')
    def minpoly(z):
        return (z-27)*z*z-5*z-1
    assert minpoly(a)<0<minpoly(b)
    with localcontext() as ctx:
        ctx.prec = 50
        # Decimal ln/sqrt use correct nearest rounding. The 1e-40 slack
        # encloses it, and the quoted rational pi bracket is classical.
        slack = Decimal('1e-40')
        sqrt244 = Decimal(244).sqrt()
        lower_residue = 2*Decimal('3.1415926535')*(a.ln()-slack)/(sqrt244+slack)
        upper_residue = 2*Decimal('3.1415926536')*(b.ln()+slack)/(sqrt244-slack)
        result_lo = lower_residue*lower.numerator/lower.denominator - slack
        result_hi = upper_residue*upper.numerator/upper.denominator + slack
        print('All-modulus root count constant, outward bounds:',
              result_lo.quantize(Decimal('0.00000001'), rounding=ROUND_FLOOR),
              result_hi.quantize(Decimal('0.00000001'), rounding=ROUND_CEILING))
    # Exact bad-prime root counts and discriminant of the boundary residue.
    for p, powers, expected in ((2,4,[1,2,2,0]), (3,2,[0,0]), (61,2,[2,1])):
        counts = []
        for k in range(1,powers+1):
            m=p**k
            counts.append(sum(((6*t+1)*t*t+1)%m==0 for t in range(m)))
        assert counts == expected


if __name__ == '__main__':
    compute()
