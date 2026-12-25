"""Finite identity and rounding checks for Section 10. No inference of density."""
from fractions import Fraction
from math import prod
from sympy import Matrix, symbols, expand, factorint, Poly, simplify

def radical(n):
    return prod(factorint(abs(n)))

# Project a finite list of weights onto the constant character.
weights = [0, -7, -2, 1, 3, 11]
vandermonde = Matrix([[w**i for w in weights] for i in range(len(weights))])
coeffs = Matrix([[1]+[0]*(len(weights)-1)]) * vandermonde.inv()
assert list(coeffs * vandermonde) == [1,0,0,0,0,0]

n,t = symbols("n t")
for d in range(2,13):
    a,b = symbols("a b")
    p = a*n**d + b*n**(d-1) + 3*n**(d-2)
    c = b/(d*a)
    assert Poly(expand(p-a*(n+c)**d),n).degree() <= d-2
    F = 1-t/p
    assert simplify(-F.diff(t)/(1-F)-1/t) == 0

# Integer centers when naive rounding at the leading power need not work.
# Binary search in Z for the two neighbors, with no floating point roots.
def critical_examples(a, b, d, q):
    assert abs(a)%q
    c = Fraction(b,d*a)
    count = 0
    for i in range(5,120):
        for j in range(4,80):
            M = 2**i * 3**j
            T = q*M**d
            lo, hi = 0, q*M+abs(b)+1
            def left(n):
                return abs(a)*(n*c.denominator+c.numerator)**d <= T*c.denominator**d
            while hi-lo>1:
                mid=(hi+lo)//2
                if left(mid):
                    lo=mid
                else:
                    hi=mid
            for m in [lo,hi]:
                x=a*m**d+b*m**(d-1)+17
                center=T if a>0 else -T
                if abs(x-center)**d <= abs(x)**(d-1):
                    assert radical(center) <= 6*q
                    count+=1
                    break
            if count==8:
                return count
    raise AssertionError((a,b,d))

print("Weight projection and centered expansions through degree 12 passed.")
print(sum(critical_examples(*args) for args in
          [(1009,1,2,5),(-113,7,3,7),(37,-13,5,11),(3,2,8,5)]),
      "critical interval examples verified with integer arithmetic.")
