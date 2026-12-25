"""Finite checks for SIMULTANEOUS.md. Run with assertions enabled."""
from itertools import product
import sympy as S

a,b,m,r,c,x,w,n,s=S.symbols("a b m r c x w n s")
A=r*x*x+c*x+2
B=(1-3*r)*x*x+(r-3*c)*x+c-6
assert S.expand((3*x-1)*A+x*B-x**3+2)==0
assert S.expand(S.discriminant(B,x)-(3*c+r-S.Rational(2,3))**2
                -S.Rational(212,9)*(1-3*r))==0
F=9*m**3+(6*a-4)*m**2+(a*a+24)*m+8*a
f=3*a**5-a**4-396*a**3+204*a**2+9376*a+30528
assert S.expand(S.discriminant(F,m)+16*f)==0
assert all(f.subs(a,j)%5 for j in range(5))
sq={0,1,4}
for i,j,k in product(range(8),repeat=3):
    U,V,W=i*i+4*j*k,2*i*j+2*k*k,j*j+2*i*k
    h,g,l=(2*W-U)%8,(U-V)%8,(V-W)%8
    if not g and l in sq and (h%2 or l%2):
        assert (h**3+4*l*l*l)%8 not in sq
for p,count in [(5,6),(7,3)]:
    assert 1+sum((j*j-i**3-4)%p==0 for i,j in product(range(p),repeat=2))==count
U=w*w+53
P=S.expand((U+n)*((1-s*s)*U+2*n+2*s*n*w-n*n)+54*n*n)
c=1-s*s
l=s*n/c
b=(P.coeff(w,2)/c-l*l)/2
R=S.expand(P-c*(w*w+l*w+b)**2)
assert S.cancel(R.coeff(w,1)-n*n*s*(n+s**4-1)/c**2)==0
assert S.cancel(R.subs(s,0)+n*n*(n*n-2*n-215)/4)==0
assert S.cancel(R.subs(n,1-s**4)-(s*s-1)*(s*s+1)**2*(s**6-54))==0
assert S.degree(P.subs(s,1),w)==S.degree(P.subs(s,-1),w)==3
# Pell update through the original counterexample. Return modulo 16*19.
x,y,m=1286914,222766,38561
C=8*m-x
z,t=2*x+C,4*y
for j in range(1,10000):
    z,t=3*z+4*t,2*z+3*t
    if (z-2*x-C)%(16*19)==0 and (t-4*y)%(16*19)==0:
        break
else:
    raise AssertionError
xx,yy=(z-C)//2,t//4
mm=(xx+C)//8
assert xx> x and xx*mm==yy**2-2 and (xx**2-3*yy**2+mm)%19==12
print("Pell return",j,"steps. Descent and polynomial checks passed.")

