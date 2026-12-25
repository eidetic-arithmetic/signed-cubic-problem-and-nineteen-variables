"""Exact regression checks. Run python3 -B check.py with no dependencies."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
from collections import Counter

def residues():
    t = [1, 2, 4, 8, 16]
    V = range(5)
    edges = list(combinations(V, 2))
    tested = 0
    for a,b in product(range(-4,5), repeat=2):
        if a==b==0: continue
        def c(i,j): return a if (i-j)%5 in (1,4) else b
        def B(i,j): return Q(c(i,j), t[i]-t[j]) if i!=j else 0
        def pf(i,j,k,l):
            return B(i,j)*B(k,l)-B(i,k)*B(j,l)+B(i,l)*B(j,k)
        v = [(-1)**i*pf(*(j for j in V if i!=j)) for i in V]
        if not all(v): continue
        assert all(sum(B(i,j)*v[j] for j in V)==0 for i in V)
        for u in range(5):
            x = [(u-t[i])/v[i] for i in V]
            assert sum(c(i,j)*prod(x[k] for k in V if k not in (i,j))
                       for i,j in edges)==0
        tested += 1
    assert tested>=65
    print(tested, 'alternating kernels and cubic identities')

def shear(p):
    # D=(0,1), K0=(1,0); compare direct phase histogram with
    # p times the conic histogram, up to a constant vector.
    pairs = list(product(range(p), repeat=2))
    regular = 0
    for a,b,c,d in product(range(p), repeat=4):
        def f(x,y): return a*x*x+b*x*(2*y+1)+c*y*(y+1)
        def g(x,y): return b*x*x+c*x*(2*y+1)+d*y*(y+1)
        counts = Counter((f(x,y)+s*g(x,y))%p for x,y in pairs for s in range(p))
        conic = Counter(f(x,y)%p for x,y in pairs if g(x,y)%p==0)
        assert all(counts[i]-p*conic[i]==p*p-sum(conic.values()) for i in range(p))
        if ((a*d-b*c)**2-4*(a*c-b*b)*(b*d-c*c))%p:
            assert max(conic.values(),default=0)<=4
            regular += 1
        if (a,b,c,d)==(0,0,0,1):
            assert conic=={0:2*p}
    assert regular==p**4-p**3-p**2+p
    print(p**4,'tensors mod',p,regular,'regular')

def depth(p):
    # For a unit first pivot the second column after shear
    # has depth exactly min(v(gamma),v(delta)) in the new basis.
    q = p*p
    hist = Counter()
    for b,c,d in product(range(q),repeat=3):
        minors = (c-b*b,d-b*c,b*d-c*c)
        shifted = (c-b*b,d-3*b*c+2*b**3)
        def valuation(xs):
            return sum(all(x%m==0 for x in xs) for m in (p,q))
        s = valuation(minors)
        assert s==valuation(shifted)
        hist[s]+=1
    assert hist[2]==q
    print('depth mod',q,sorted(hist.items()))

def rank(rows,p):
    pivots={}
    for row in rows:
        v=[a%p for a in row]
        for j in range(len(v)):
            if not v[j]: continue
            if j not in pivots:
                pivots[j]=[a*pow(v[j],-1,p)%p for a in v]
                break
            v=[(a-v[j]*b)%p for a,b in zip(v,pivots[j])]
    return len(pivots)

def normals(p):
    from random import Random
    rng=Random(37)
    forms=[]
    F=lambda x:sum(t**3 for t in x)-1
    while len(forms)<60:
        x,y=[[rng.randrange(p) for _ in range(8)] for _ in range(2)]
        if F(x)%p or F(y)%p: continue
        v=[b-a for a,b in zip(x,y)]
        h=(F(v)+1)%p
        if not h: continue
        d=pow(h,-1,p)
        j=(1+3*d*sum(a*b*b for a,b in zip(x,v)))%p
        if j in [0,p-1]: continue
        u=[(a-j*b)%p for a,b in zip(x,v)]
        w=[d*b%p for b in v]
        if any(F([a+t*b for a,b in zip(u,w)])%p!=t*(d*t-j)*(d*t-j-1)%p for t in range(p)):
            raise AssertionError('coefficient chart')
        g=[[3*a*a for a in u],[6*a*b for a,b in zip(u,w)],[3*b*b for b in w]]
        if rank(g,p)!=3: continue
        zero=[0]*8
        J=[g[0]+zero+[0,0],g[1]+g[0]+[0,-2*j-1],
           g[2]+g[1]+[2*j+1,2*d],zero+g[2]+[-2*d,0]]
        assert rank(J,p)==4
        for t in range(p):
            row=[sum(t**i*a for i,a in enumerate(col))%p for col in zip(*J)]
            assert row[:8]==[3*(a+t*b)**2%p for a,b in zip(u,w)]
            assert row[8:16]==[a*t%p for a in row[:8]]
            assert row[16:]==[(-t*t*(2*d*t-2*j-1))%p,(t*(2*d*t-2*j-1))%p]
        forms.append(J)
    hist=Counter(8-rank(J+K,p) for J,K in combinations(forms,2))
    print('normal intersections mod',p,sorted(hist.items()))

if __name__=='__main__':
    residues()
    for p in [5,7]:
        shear(p)
        depth(p)
        normals(p)

def continuation_test():
    # F=sum x_i^3-1, p=5.  Sample prefixes, compare all ordered pairs.
    from random import Random
    rng=Random(593)
    p=5
    n=2
    h=p**n
    m=h**3
    F=lambda x:sum(a**3 for a in x)-1
    def lift(x,target):
        x=list(x)
        d=h
        while d<target:
            assert F(x)%d==0
            x[-1]+=d*((-F(x)//d)*pow(3*x[-1]**2,-1,p)%p)
            d*=p
        assert F(x)%target==0
        return x
    prefixes=[]
    while len(prefixes)<50:
        x=[rng.randrange(1,h) for _ in range(8)]
        if all(a%p for a in x) and F(x)%h==0 and x not in prefixes:
            prefixes.append(x)
    probes=[()]+[(i,) for i in range(7)]+[(i,j) for i in range(7) for j in range(i,7)]
    assert len(probes)==36
    for x in prefixes:
        tests=[]
        for u in probes:
            y=x.copy()
            for i in u: y[i]+=h
            z=lift(y,m)
            tests.append([b-a for a,b in zip(x,z)])
        for other in prefixes:
            accepted=all(F([a+b for a,b in zip(other,t)])%m==0 for t in tests)
            assert accepted==(other==x)
    print('36 continuations each, 2450 ordered prefix separations mod',m)

if __name__=='__main__':
    continuation_test()

def divisor_group():
    primes=[p for p in range(2,1000) if all(p%d for d in range(2,int(p**0.5)+1))]
    for p in primes:
        roots=[y for y in range(p) if (y**3+y*y-2*y-1)%p==0]
        assert bool(roots)==(p==7 or p%7 in (1,6))
        t=next(t for t in range(p) if (7*t+2)%p)
        s=pow(7*t+2,-1,p)
        assert (s*(7*t+2)-1)%p==0
    assert {x*y%7 for x in (1,6) for y in (1,6)}=={1,6}
    print(len(primes),'primes checked for the cyclic obstruction')

if __name__=='__main__':
    divisor_group()
