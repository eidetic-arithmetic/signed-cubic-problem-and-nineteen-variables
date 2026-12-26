"""Exact arithmetic checks for three-curves.md. Run with leancap-run python3 -B."""
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt

def f(x):
    return (6*x+1)*x*x + 1

for x,t,b in product(range(9),repeat=3):
    if (t*b*(t+b)-f(x)) % 9 == 0:
        assert x in (5,7) and b%3 == t%3 == (-b-t)%3 == 1
assert all(f(x) % 7 for x in range(7))
for x,t,b in product(range(32), repeat=3):
    if (t*b*(t+b)-f(x)) % 32:
        continue
    c = -b-t
    assert x%2 and f(x)%16 in (8,12)
    if t%2:
        assert (b-c)%2
    else:
        assert (b-c)%4 == 2 and t%16 in (4,8,12)
        if t%16 == 8:
            assert (2*x*(9*x+1)) % 4 == 0
for t in range(1,7):
    n = 1 + sum((v*v-u**3-t*u*u-9*t**3*(t**3+4))%7==0
                for u,v in product(range(7),repeat=2))
    assert n == (5 if t in (1,2,4) else 6)
print("residue and reduction tests passed")

# Check the archimedean bounds by rational comparisons. Use pi>3.14.
assert sum(F(2*9*314, 1000)**i/factorial(i) for i in range(16)) > 280
assert 1-F(240,280)-F(240*16,280**2)/(1-F(6,280)) > F(9,100)
assert F(1,280)/(1-F(24,279)) < F(4,1000)
for a in range(1,164):
    for b in range(1,164//a+1):
        if a*b > 163:
            continue
        assert a==b or 12*max(a,b)>=13*min(a,b)
        assert (a-b)%2 or not 3*a<b<F(324,100)*a
print("degree and period bounds passed")

for r,m in product([-9,-2,-1,1,2,3,5,61],range(1,13)):
    t = r*m*m
    f1,g = t**3+4,243*t**3+976
    a,b = r,9*r**3*f1
    delta = -16*b*(4*a**3+27*b)
    assert delta==-144*r**6*f1*g
    assert F((16*a*a)**3,delta)==F(-256,9*f1*g)
    assert f1*g>=2199
    assert ((-t**3)**243*g-4**244)%(f1*f1)==0
    for x,L in product(range(-7,8), repeat=2):
        U,V = 6*r*x,3*m*r*r*L
        assert V*V-(U**3+r*U*U+b)==9*r**3*(t*L*L-t**3-4*f(x))
        assert (3*U*U+2*r*U)*m*L == 4*x*(9*x+1)*V
print("elliptic model, duplication slope and radical identities passed")

for p,count in [(5,36),(7,63),(13,147)]:
    n=1+sum((y*y-x**3-9)%p==0 for x,y in product(range(p),repeat=2))
    assert n*(2*p+2-n)==count
assert F(6,5)*F(1,4)*F(22,17)<F(1,2)
assert 9*100>5**4
for t in range(-16,17):
    if t in (0,-1):
        continue
    s=F(1,t)
    C=1+4*s**3
    assert F(1,2)<=C<=5
    for x in range(-14,15):
        u=6*x
        xi=F(u,t)
        eta2=xi**3+s*xi**2+9*C
        assert t**4*eta2==t*(u**3+u**2+9*(t**3+4))
        if eta2<0:
            continue
        psi3=xi**3*(3*xi+4*s)+36*C*(3*xi+s)
        assert 100*abs(psi3)>=abs(s)*(1+abs(xi))**4
        # psi_3 = 4 eta^2 (xi - X(2Q)).
        assert psi3==4*eta2*(3*xi+s)-(3*xi**2+2*s*xi)**2
print("tripling and boundary tests passed")
