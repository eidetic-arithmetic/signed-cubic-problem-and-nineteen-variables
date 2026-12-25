"""Check the geometric input to Section 9 over the algebraic closure by exact ideals."""
from sympy import QQ, Poly, discriminant, diff, expand, groebner, hessian, symbols

a, x, y, z, w = symbols("a x y z w")
ordinary = [
    y*z*(y+z)-6*x**3-x**2*w-w**3,
    (3*x-w)*y**2+x*z**2-x**3+2*w**3,
]

for cubic in ordinary:
    plane = expand(cubic.subs(y, a*w-2*z))
    boundary = plane.subs(w,0)
    assert boundary.subs({x:1,z:0}) != 0
    assert discriminant(boundary.subs(z,1),x) != 0
    affine = plane.subs(w,1)
    fx,fz = diff(affine,x),diff(affine,z)
    singular = [affine,fx,fz]
    basis = groebner(singular,x,z,a,domain=QQ,order="grevlex")
    assert basis.is_zero_dimensional
    # This rules out even a single degenerate critical point, including a lost vertex.
    for extra in (hessian(affine,(x,z)).det(),diff(affine,a)):
        assert list(groebner(singular+[extra],x,z,a,domain=QQ,order="grevlex")) == [1]
    print("Three transverse marks and only nondegenerate affine critical points:",boundary)

B=x*(3*x-1)
C=(13*x-4)*(x**3-2)
assert expand(discriminant(affine,z)-4*(C-a**2*B)) == 0
assert Poly(C,x).gcd(Poly(B,x)).degree()==0
g=expand(diff(C,x)*B-C*diff(B,x))
assert g==78*x**5-51*x**4+8*x**3+78*x**2-48*x+8
assert discriminant(g,x)==1127193343801344
print("Critical numerator and discriminant verified.")

# Replay the digit conversion and count canonical binary words by their runs of ones.
from itertools import product
from math import comb
from fractions import Fraction

def expression_value(radix, pieces, counts):
    value = 0
    for piece,n in zip(pieces,counts,strict=True):
        q = radix**len(piece)
        value = value*q**n + int(piece,radix)*Fraction(q**n-1,q-1)
    return value

tested=0
for radix,pieces in [(2,["10","1","01","00"]), (3,["2","01","12","0"]),
                     (10,["95","020","4","11"])]:
    for counts in product(range(5),repeat=4):
        digits=''.join(s*n for s,n in zip(pieces,counts))
        assert expression_value(radix,pieces,counts)==int(digits or '0',radix)
        tested+=1
for length in range(1,14):
    counts=[0]*(length+1)
    for digit in range(2**(length-1),2**length):
        counts[1+format(digit,"b").count("01")]+=1
    assert counts[1:]==[comb(length,2*i-1) for i in range(1,length+1)]
print(tested,"block expressions verified, binary run counts checked through length 13.")
