"""Finite and polynomial identities for section 7 of PARITY.md."""
from itertools import product
import sympy as s

def mul(x,y):
    a,b,c = x
    d,e,f = y
    return a*d+2*(b*f+c*e), a*e+b*d+2*c*f, a*f+b*e+c*d

unit = mul((-1,3,0),(-1,1,0))
for r in product(range(8),repeat=3):
    A,Bneg,C = mul(unit,mul(r,r))
    if C%8==0 and (A%2 or Bneg%2):
        assert (3*A+Bneg)%8 not in {53*h*h%8 for h in range(8)}
assert pow(3,26,53)==52 and pow((-2*pow(3,-1,53))%53,26,53)==1
X,w,T,a,b,N = s.symbols('X w T a b N')
E = X**3+9*X**2-27*53*X+27*53**2
assert s.expand(E.subs(X,-159*w)-27*53**2*((1+w)**3-54*w**3))==0
assert s.discriminant(E,X) == -2**2*3**15*53**2
for p,order in [(5,2),(7,7)]:
    assert 1+p+sum(s.legendre_symbol(E.subs(X,j),p) for j in range(p)) == order
A,B,theta = s.symbols("A B theta")
assert s.cancel(-159*B/(3*A-B)+159/(3*theta-1)
                -477*(A-B*theta)/((3*A-B)*(3*theta-1)))==0
c = b**2-3*a*a
Z = T*T-2*b*b
Q = b*b*Z*Z-3*(a*Z-N*T)**2+N*(a*a*Z-2*a*N*T+N*N)
V = Z+3*a*N*T/c+N*(a*a*c-3*b*b*N)/(2*c*c)
L = a*N**2*(9*b*b*N-2*c*c-3*a*a*c)/(c*c)
R = N**3-6*b**4*N*N/c-N*N*(a*a*c-3*b*b*N)**2/(4*c**3)
assert s.cancel(Q-c*V**2-L*T-R)==0
assert s.cancel((R/N**2).subs(N,c*(2*c+3*a*a)/(9*b*b))
                -(54*b**6-c**3)/(-9*b*b*c))==0
assert s.cancel((R/N**2).subs(a,0) - (N-6*b*b-9*N*N/(4*b*b)))==0
print("Branch descent, elliptic reduction and quartic remainder checks passed.")
