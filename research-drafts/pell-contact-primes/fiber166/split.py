"""Exact polynomial remainders and parity for moving split directions."""
from sympy import symbols, expand, rem, Poly

a,b,c,N,T = symbols('a b c N T')
X=T*T-2*b*b
F=b*b*X**2-3*(a*X-N*T)**2+N*(a*a*X-2*a*N*T+N*N)
E=N*(a*a*c*c-3*b*b*N)/(2*c**3)
W=c*X+3*a*N*T/c+E
L=a*N*N*(9*b*b*N-2*c**4-3*a*a*c*c)/c**4
J=N**3-6*b**4*N**2/c**2-E**2
R=expand(4*c**6*(F-W**2-L*T-J))
assert rem(R,b*b-3*a*a-c*c,b)==0
x,y,M=symbols('x y M')
P=expand((2*c**3*W).subs(T,a*x-b*y))
Z=2*c**4*x+6*a*c*c*(a*x-b*y)+a*a*c*c-3*b*b*N
assert expand(P-N*Z-2*c**4*((a*x-b*y)**2-2*b*b-N*x))==0
for i in range(8):
    for j in range(8):
        if not (i%2 or j%2):
            continue
        if (j*j-3*i*i)%8 not in (0,1,4):
            continue
        assert (j*j-3*i*i)%8==1
        n=(i*i*2+j*j)%4
        assert (i*i-3*j*j*n)%2==1
print('quartic remainder, division by the level and parity passed')
