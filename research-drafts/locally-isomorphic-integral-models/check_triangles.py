"""Finite calculations for Sections 12--14 of the descent paper."""
from fractions import Fraction
from itertools import product
from math import gcd
from sympy import Matrix, symbols, expand, Poly, QQ

x,y,z,Q,h=symbols("x y z Q h")
def f(x,y,z):
    return x*x+y*y+z*z-4*x*y*z-1

def model(x,y,z,Q,h):
    return (2*x + Q*(x*x+y*y+z*z) -4*Q*(1+Q*x)*y*z
            + 2*h*y + h*h//Q - 4*h*(1+Q*x)*z)

for a in (0,h):
    # Clear Q first for the symbolic comparison.
    r=Q*(2*x+Q*(x*x+y*y+z*z)-4*Q*(1+Q*x)*y*z+2*a*y-4*a*(1+Q*x)*z)+a*a
    assert expand(r-f(1+Q*x,a+Q*y,Q*z))==0

assert int(80*78*72*54*2)%17!=0
for l in (-4,Fraction(-976,243)):
    assert Poly(x**3-l,x,domain=QQ).is_irreducible
assert Poly(6*x**3+x**2+1,x,domain=QQ).is_irreducible
assert expand((6*x**3+x**2+1).subs(x,Fraction(-1,9)))==Fraction(244,243)

# General exchange and determinant of the conic with x fixed.
a,b,c,d,u,v,w,k=symbols('a b c d u v w k')
F=a*x*x+b*y*y+c*z*z+d*x*y*z+u*x+v*y+w*z+k
assert expand(F.subs(x,-x-(d*y*z+u)/a)-F)==0
G=Matrix([[b,d*x/2,v/2],[d*x/2,c,w/2],[v/2,w/2,a*x*x+u*x+k]])
assert Poly(G.det(),x).LC()==-d*d*a/4
assert expand((Matrix([[y,z,1]])*G*Matrix([y,z,1]))[0]-F)==0

# In a larger lattice an exchange can leave prescribed residues.
# Markoff x^2+y^2+z^2=3xyz. Starting at (1,1,1), reach (2,5,29).
p=(1,1,1)
def flip(p,i):
    x=list(p)
    x[i]=3*x[(i+1)%3]*x[(i+2)%3]-x[i]
    return tuple(x)
for i in range(3):
    p=flip(p,i)
    assert sum(z*z for z in p)==3*p[0]*p[1]*p[2]
assert p==(2,5,29)
mod=11
def red(p):
    return tuple(t%mod for t in p)
start=red(p)
seen={start}
todo=[start]
while todo:
    p=todo.pop()
    for i in range(3):
        q=red(flip(p,i))
        if q not in seen:
            todo.append(q)
            seen.add(q)
assert (1,1,1) in seen
print("Degree, conic and exchange identities verified. Residue orbit size",len(seen))

# Value-preserving bijections at 17 and away, including fixed labels.
N=0
for M in (1,6,17,34,17**2*5):
    m,r=M,0
    while not m%17:
        r+=1
        m//=17
    q=17**(r+2)
    H=m*q//17
    assert H%q and H**2%q==0 and (H**2//q)%M==0
    for n in (2,3,4,5,7,9,17,17**2):
        if n%17:
            shift=-m*pow(17,-1,n)
            for X,Y,Z in product(range(n),repeat=3):
                assert (model(X,Y,Z,q,0)-model(X,Y+shift,Z,q,H))%n==0
                assert shift%gcd(M,n)==0
                N+=1
        else:
            for Y,Z in product(range(min(n,17)),repeat=2):
                inv={model(X,Y,Z,q,H)%n:X for X in range(n)}
                assert len(inv)==n
                for X in range(n):
                    U=inv[model(X,Y,Z,q,0)%n]
                    assert (U-X)%gcd(M,n)==0
                    N+=1
    root=1
    for j in range(1,33):
        root=next(root+i*17**j for i in range(17)
                  if ((root+i*17**j)**2+H*H-1)%17**(j+1)==0)
    assert (root-1)%(q*17**r)==0
print(N,"local comparisons and 5 square roots lifted through 33 digits.")

# Exact endpoint example T=s^3, X=s^3+s. At s=2^j the
# interior block has 2j-1 zeros; its fraction tends to 2/3 from below.
for j in range(2,100):
    S=2**j
    X=S**3+S
    assert X.bit_length()==3*j+1
    assert max(map(len,bin(X)[2:].split('1')))==2*j-1
for L in range(1,25):
    A=Matrix(L,L,lambda i,j:1 if i+j+1>=L else 0)
    assert abs(A.det())==1
print("98 critical lengths and 24 full rank step matrices verified.")
