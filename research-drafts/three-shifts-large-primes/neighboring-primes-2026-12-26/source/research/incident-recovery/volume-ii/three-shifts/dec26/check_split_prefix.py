"""Integer enclosures for Split-Prefix.tex. No floating point in the checks."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial

# Verify the pointwise inequality and optimality examples.
for a,b in product(range(3),repeat=2):
    for s,t in product(range(max(0,a-1),a+1),range(max(0,b-1),b+1)):
        assert 1-a-b+a*b-s*t <= int(a+b==0)

# Upper sum for removal through .35 at level .4999.
def cube(n):
    lo,hi=0,1
    while hi**3<=n:
        hi*=2
    while hi-lo>1:
        x=(lo+hi)//2
        if x**3<=n: lo=x
        else: hi=x
    return lo

D=10**12
cost=0
for i in range(2500,3500):
    r=cube(D**3*2500**2//(4999-i-1)**2)+1
    cost+=(192*r+100*i-1)//(100*i)
assert cost<754*D//1000
print('Removal upper bound',F(cost,D))

# Six passes in the dimension 2/3 sieve. C(2/3)>0.75 by the
# Weierstrass product. Bound exp(-x) from below by the odd partial sum.
def ceil(a,b): return (a+b-1)//b
def c_lower():
    v=D
    for n in range(1,10001):
        den=3*n
        a,b=1,1
        for k in range(13,0,-1):
            a,b=k*den*b-2*a,k*den*b
        v=v*a*(den+2)//(den*b)
    return v*(9*10000-2)//(9*10000)
h=1600
N=16*h
C=c_lower()
m=F(2,3)*(sum(F(3**k,k*factorial(k)) for k in range(1,31))
            +2*F(3**31,31*factorial(31)))
assert sum(m**k/factorial(k) for k in range(50))+2*m**50/factorial(50)<300
assert sum(F(1,factorial(k)) for k in range(9))>F(271,100)
p=[cube(D**3*i*i//(h*h)) for i in range(N+1)]
U,L=[D]*(N+1),[D]*(N+1)
for i in range(1,N+1):
    v=cube(D**3*min(i,2*h)**2//(2*h)**2)
    U[i]=ceil(D**3,C*v)-D
    if i>=8*h:
        j=3*i//(2*h)
        U[i]=min(U[i],ceil(300*D*100**j,271**j-300*100**j))
def improve(out,source,start):
    z=ceil(10**5*D*D*100**24,271**24)
    for i in range(N-1,start-1,-1):
        z+=(p[i+1]+1-p[i])*source[i-h]
        out[i]=min(out[i],ceil(z,p[i]))
for _ in range(6):
    improve(L,U,h+1)
    improve(U,L,h)
    for i in range(1,h):
        U[i]=min(U[i],ceil((D+U[h])*D,p[i])-D)
print('C, lower at 1.99, upper at 1',C,D-L[3184],D+U[h], 'in units of 10^-12')
assert D-L[3184]>813*D//1000 and D+U[h]<192*D//100

# Enclose J_A on each cell [i/n,(i+1)/n] by convolution.
n=2000
P,Q,G=n//4,7*n//20,n//2
roots=[cube(D**3*i*i//(n*n)) for i in range(n+1)]
@lru_cache(None)
def cells(A):
    if not A: # integrals rather than function values
        return [(3*(v-u-1)//2,ceil(3*(v-u+1),2)) for u,v in zip(roots,roots[1:])]
    a,*rest=A
    I=cells(tuple(rest))
    step=n if not rest else 1
    out=[(0,0)]*n
    for i in range(sum(A),n):
        lo=hi=0
        for j in range(sum(rest),i-a+1):
            l,u=I[j]
            if j<i-a: lo+=l*step//(i+1-j)
            hi+=ceil(u*step,max(a,i-j-1))
        out[i]=(lo,hi)
    return out

def J(*A):
    return tuple(F(t,D) for t in cells(tuple(A))[-1])
def bounds(*terms):
    return tuple(sum(c*j[k if c>=0 else 1-k] for c,j in terms) for k in (0,1))
z=bounds((1,(1,1)),(-F(1,6),J(P)),(F(1,72),J(P,P)),(-F(1,1296),J(P,P,P)))
o=bounds((F(1,2),J(Q)),(-F(1,12),J(Q,P)),(F(1,144),J(Q,P,P)))
d=bounds((F(1,8),J(Q,Q)),(-F(1,48),J(Q,Q,P)))
g=bounds((F(1,2),J(G)),(-F(1,12),J(G,P)),(F(1,4),J(G,Q)))
for label,pair in zip(['zero','one','two','giant'],[z,o,d,g]):
    print(label,[float(x) for x in pair])
mass=z[0]+o[0]+d[0]
mu=(o[1]+2*d[1])/mass
sm=(o[1]+2*d[1]-g[0])/mass
print('upper means and loss',float(mu),float(sm),float(2*mu-mu*mu+sm*sm))
assert mu<F(60,100) and sm<F(19,100)
assert D+U[3199]<121*D//100
assert F(978,1000)-F(121,100)*F(3,2)*F(382712+2*52427+3*949,10**6)>F(87,1000)
assert 2*mu-mu*mu+sm*sm<F(87,100)
assert z[1]<o[0]+d[0]
