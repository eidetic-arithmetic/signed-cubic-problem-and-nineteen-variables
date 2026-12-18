"""Exact unit, field, boundary and tangent-plane calculations (SymPy)."""
from itertools import product
from math import gcd, isqrt
import sympy as S

b,x,t,k,d=S.symbols('b x t k d')
g=b**3-2*b*b-3*b-2
xi=2+2*b-b*b
norm=lambda a:S.resultant(g,a,b)
assert S.rem(xi**3+xi+6,g,b)==0 and S.rem(xi**2-xi+2-2*b,g,b)==0
assert S.discriminant(g,b)==-244 and norm(1-t*xi)==6*t**3+t*t+1
assert [norm(a) for a in (b,1+b,1+b+b*b,1+2*b+2*b*b)]==[2,2,3,1]
for a,j in product(range(-2,9),range(-9,10)):
    D=a*a*j*j-4*j**3-4*a**3-27+18*a*j
    assert D>=0 or D%244 or isqrt((-D)//244)**2!=(-D)//244
classes=[]
for a in range(1,10):
    for j in range(-a,a+1):
        h=244+j*j
        if h%(4*a):continue
        c=h//(4*a)
        if a<=c and not (j<0 and (a==abs(j) or a==c)) and gcd(a,gcd(j,c))==1:
            classes.append((a,j,c))
assert len(classes)==6
u=-3*(d+1)+8*k
v=2*(d+1)-5*k
B=u*u+6*u*v+2*v*v
C=u*v*(u+v)-1
assert S.expand((2*t+u)*(t+v)*(3*t+u+v)-6*t**3-t*t-1-(d*t*t+B*t+C))==0
assert S.resultant(B.subs(d,0),C.subs(d,0),k)==-2008614
assert all(2008614 % int(B.subs({d:0,k:j})) for j in range(-130,131))
D=S.Poly(B**2-4*d*C,k)
h=-126
m=S.factor(D.nth(3)/(2*h))
n=S.factor((D.nth(2)-m**2)/(2*h))
R=D-S.Poly((h*k*k+m*k+n)**2,k)
assert R.degree()==1
assert S.factor(R.nth(1)+40*d*(2287*d*d-3087)/583443)==0
assert S.factor(R.nth(0)-d*(44964737*d**3+47066460*d*d-55235691*d+3030402942)/771895089)==0
print('Field, reduced forms, norm, unit bound and exact tangent identities passed.')

# The tangent in every nonflex rational boundary direction has quadratic contact.
a,b=S.symbols('a b')
p,q=a*(a+2*b),-b*(2*a+b)
assert S.expand(b*p*p+2*(a+b)*p*q+a*q*q+3*a*b*(a+b)*(a*a+a*b+b*b))==0
P=6*t**3+t*t+1
assert S.factor(S.diff(P,t))==2*t*(9*t+1)
assert P.subs(t,-S.Rational(1,9))==S.Rational(244,243)
# The four-variable Vieta example has a common everywhere-local base t=0.
assert all(gcd(i,j)==1 for i,j in [(501,503),(501,505),(503,505)])
assert (2-503*4-505)*pow(501,-1,8)%8 == 1
# Directional shears can have rational intermediate coordinates.
from fractions import Fraction as Fr
f=lambda z: 2*z**3-z+5
def shear(l,h,z,d):
    assert l*h==f(z) and l
    y=z+l*d
    return (l,Fr(f(y),l),y)
l0,z0=1,3
l1,b1,z1=shear(l0,f(z0),z0,-Fr(2,3))
kvar=S.symbols("kvar")
d0=S.Rational(2,3)
z2p=z1+kvar*b1*d0
l2p=S.cancel(f(z2p)/b1)
z3p=S.expand(z2p+l2p*d0)
b3p=S.cancel(f(z3p)/l2p)
from math import lcm
denominator=lcm(*(int(c.q) for e in (l2p,z3p,b3p) for c in S.Poly(e,kvar).all_coeffs()))
for k in [0, 7*denominator, -7*denominator]:
    b2,l2,z2=shear(b1,l1,z1,Fr(2*k,3))
    l3,b3,z3=shear(l2,b2,z2,Fr(2,3))
    assert all((x-y)%7==0 for x,y in zip((l3,b3,z3),(l0,f(z0),z0)))
print('General tangent, flex, local ternary fibre, and divisor-shear checks passed.')
