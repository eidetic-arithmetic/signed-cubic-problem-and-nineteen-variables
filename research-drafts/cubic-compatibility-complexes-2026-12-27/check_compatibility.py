"""Finite sanity check of the one-cubic-per-item construction, not a proof of the asymptotic size bound."""
from math import gcd,prod
from functools import lru_cache
from itertools import combinations
def D(x): return 27*x*(x+1)+7
@lru_cache(None)
def factors(n):
    out=[]
    p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:out.append(n)
    return tuple(out)
tests=0;obstructions={}
for x in range(-1000,1001):
    ps=[p for p in factors(D(x)) if p%3==1 and pow(2,(p-1)//3,p)!=1]
    assert ps
    obstructions[x]=ps[0]
facets=[];witnesses=0; checks=0
for bits in range(1,1<<16):
    masks=[m for m in range(16) if ((bits>>m)&1)]
    if any(a!=b and a&b==a for a,b in combinations(masks,2)):continue
    f=len(masks); xs=[];moduli=[]
    for x in range(1,10000):
        if all(gcd(D(x),d)==1 for d in moduli):
            xs.append(x);moduli.append(D(x))
        if len(xs)==f:break
    assert len(xs)==f
    mi=[q*prod(d for m,d in zip(masks,moduli) if m&(1<<i)) for i,q in enumerate((2,5,11,17))]
    assert len(set(mi))==4
    for m,x,d in zip(masks,xs,moduli):
        assert all((2*mi[i]**3)%d==0 for i in range(4) if m>>i&1)
        witnesses+=1
    for x,p in obstructions.items():
        hit=sum(1<<i for i,m in enumerate(mi) if m%p==0)
        assert any(hit&m==hit for m in masks)
        checks+=1
    tests+=1
print(tests,"nonempty antichains on 4 items,",witnesses,"maximal-face witnesses,",len(obstructions),"integer denominator obstructions,",checks,"necessary-support checks")
