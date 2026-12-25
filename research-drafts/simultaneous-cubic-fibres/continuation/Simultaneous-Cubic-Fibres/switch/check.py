"""Run with Python 3.10+. No packages needed. Optional argument is X."""
from fractions import Fraction as F
from math import isqrt
import sys

cap = 3*F(3,2)*F('.397656')*F('1.180161')
B = F('2.112')
assert cap < B
a = F('.027')
e = F('.0001')
assert B*F(2,3)**11 < a-11*e/3
assert 2*a*(B-a)/(a-e)**2 < 156
assert F('2')*F('.997625')-3*F('1.180161')*F('.555366') > F('.028')
print('cap =',cap,'; rank <= 10, count <= 155')

X=int(sys.argv[1]) if len(sys.argv)>1 else 10**6
assert X>=100
N=2*X
spf=list(range(N+1))
for p in range(2,isqrt(N)+1):
    if spf[p]==p:
        for j in range(p*p,N+1,p):
            if spf[j]==j: spf[j]=p
def factors(n):
    while n>1:
        p=spf[n]
        yield p
        n//=p
def inert(p):
    return p%3==1 and pow(2,(p-1)//3,p)!=1
def clean(n):
    return not any(map(inert,factors(n)))
C=S=T=Z=K=0
for t in range(X+1+(3-X-1)%108,2*X+1,108):
    ns=[t,t-1,t-2]
    bad=[p for n in ns for p in factors(n) if inert(p)]
    ok=int(not bad)
    one=int(len(bad)==1 and bad[0]**5>X)
    marks=trace=0
    for i,n in enumerate(ns):
        if not all(clean(m) for j,m in enumerate(ns) if i!=j):continue
        for p in set(factors(n)):
            if p**5<=X or p%3!=1 or not clean(n//p):continue
            marks+=1
            # Euler's criterion for cubes, directly checked on small primes
            roots=3*int(pow(2,(p-1)//3,p)==1)
            if p<1000:assert roots==sum(pow(x,3,p)==2 for x in range(p))
            trace+=roots-1
    assert 2*ok+one+trace == (2+2*marks)*ok
    assert marks+trace == 3*marks*ok
    C+=ok;S+=one;T+=marks;Z+=trace;K+=marks*ok
assert T==S+K and Z==2*K-S and 32*C>=2*C+S+Z
print('X, strict clean, one exception, marks, signed trace, clean marks')
print(X,C,S,T,Z,K)
