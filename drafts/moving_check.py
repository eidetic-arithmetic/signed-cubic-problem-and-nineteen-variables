"""Exact identities and local data used for the punctured fifth cubic (SymPy)."""
from fractions import Fraction as Fr
from math import comb
from sympy import Poly, discriminant, resultant, symbols

x, y, z, s, v = symbols("x y z s v")
a, target = 3*x-1, x**3-2
relation = s**2+x*a
norm = (a*y+s*z)*(a*y-s*z)-a*(a*y*y+x*z*z)
assert Poly(norm, s).rem(Poly(relation, s)).is_zero
y_split = (v+a*target/v)/(2*a)
z_split = (v-a*target/v)/(2*s)
assert (a*y_split+s*z_split-v).cancel() == 0
assert ((v**2/(a*target)).subs(v,a*target/v) - a*target/v**2).cancel() == 0
assert resultant(target, a, x) == 53 and discriminant(target, x) == -108

# Derive the column Weierstrass equation from the quartic at its rational point.
coeff = [807, -1334, -489, 840, 325]
origin, e = Fr(-31,30), Fr(5989,180)
def shifted(j):
    return sum(c*comb(i,j)*origin**(i-j) for i,c in enumerate(coeff) if i >= j)
assert shifted(0) == e*e
p = shifted(1)/(2*e)
q = (shifted(2)-p*p)/(2*e)
A, B = shifted(3)-2*p*q, shifted(4)-q*q
a2 = 4*p*p-16*e*q
a4 = 8*e*(4*p*A-8*e*B)
a6 = (8*e*A)**2
G = (Fr(0), -8*e*A)
def double(point):
    X,Y = point
    m = (3*X*X+2*a2*X+a4)/(2*Y)
    X2 = m*m-a2-2*X
    return X2, m*(X-X2)-Y
def ord5(r):
    if not r:
        raise ValueError("the valuation of zero is infinite")
    def count(n):
        h = 0
        while n%5 == 0:
            n //= 5
            h += 1
        return h
    return count(r.numerator) - count(r.denominator)
def residue(r, ell):
    return r.numerator*pow(r.denominator, -1, ell)%ell
twice = double(G)
four = double(twice)
assert [residue(n,5) for n in (a2,a4,a6,*twice)] == [0,3,4,4,0]
X,Y = twice
u = (Y-2*p*X-8*e*A)/(4*e*X)
assert residue(5*(origin+1/u),5) == 2
assert [ord5(n) for n in four] == [-2,-3]
assert not any(sum(c*r**i for i,c in enumerate(coeff))%23 == 0 for r in range(23))
assert coeff[-1]%23 != 0
delta = 16*discriminant(x**3+a2*x*x+a4*x+a6,x)
assert ord5(Fr(delta)) == 2 and ord5(16*(a2*a2-3*a4)) == 0
assert all((r**3+3*r+4-(r-3)**2*(r-4))%5==0 for r in range(5))
assert pow(2,2,5) == 4
for ell in (7,11):
    squares = [j*j%ell for j in range(ell)]
    affine = sum(squares.count(sum(c*r**i for i,c in enumerate(coeff))%ell) for r in range(ell))
    infinity = squares.count(coeff[-1]%ell)
    assert affine+infinity == {7:9,11:11}[ell]
print("Fifth cubic: norm and descent identities, quartic branch test, split I2 data and local disks passed.")

# Exclude global three-divisibility using every rational residue point at seven.
def add_mod7(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1,y1 = P
    x2,y2 = Q
    if x1 == x2 and (y1+y2)%7 == 0:
        return None
    if P == Q:
        slope = (3*x1*x1+5)*pow(2*y1,-1,7)
    else:
        slope = (y2-y1)*pow(x2-x1,-1,7)
    x3 = (slope*slope-x1-x2)%7
    return x3, (slope*(x1-x3)-y1)%7
assert [residue(c,7) for c in (a2,a4,a6,*G)] == [0,5,2,0,3]
points7 = [None]+[(i,j) for i in range(7) for j in range(7) if (j*j-i**3-5*i-2)%7 == 0]
assert {add_mod7(add_mod7(P,P),P) for P in points7} == {None,(3,3),(3,4)}
minimal_a, minimal_b = -2249367, 1298468726
delta_min = -16*(4*minimal_a**3+27*minimal_b**2)
assert delta_min%512 == 256 and (-48*minimal_a)%32 == 16
print("The seed is primitive at 3; the minimal model at 2 has additive reduction.")
