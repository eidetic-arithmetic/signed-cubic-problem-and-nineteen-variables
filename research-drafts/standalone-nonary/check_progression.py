"""Exact branch certificate for sections 5 and 6. Run with Python 3."""
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def subsets(n):
    return [set(c) for r in range(n+1) for c in combinations(range(1,n+1),r)]

def flag():
    b = (None,0,1,2,4,5,7)
    rho = (0,3,5,6,8)
    count = pivots = 0
    for J, r in enumerate(rho):
        for live in subsets(9-r):
            t = 9-len(live)
            h = min(F(t),F(13,2))
            # Minimum paid by each prime of Q0, allowing arbitrary pivot columns.
            for pivot in combinations(range(1,10),3):
                assert h/3+len(live.intersection(pivot)) >= 1
                pivots+=1
            if J:
                assert h/3-F(J,2) >= F(1,6)
            # At J=0 residual squares already pay 1/2.
            for i,e in product(range(J+1,7),(1,2)):
                # Number of actual paying coordinates, without assuming a prefix.
                m = sum(a>9-b[i] for a in live) if b[i]>r else 0
                assert m >= max(0,b[i]-t)
                saving = h/3+F(m,e)-(F(i,2)-1)
                assert saving >= F(1,6), (J,live,i,e,saving)
                count+=1
    return count,pivots

def short():
    def cost(e,bad=False):
        s=F(0) if bad else (F(4,7)*(e==5)-F(3,2)*(e%3==1))
        a=int(not bad)-F(e,2)
        return (a+2*s,a+F(2,3)*(e//2-e%2)+F(4,3)*s,
                a+int(e>=5 and e%2==1)+s/2)
    for bad in [False,True]:
        for e in range(3,12):
            assert max(cost(e,bad))<=(-F(1,14) if e==5 and not bad else 0)
            if e>=6:
                assert tuple(y-x for x,y in zip(cost(e,bad),cost(e+6,bad)))==(-3,-1,-3)
            assert -F(9,20)*e+int(e>=5 and e%2==1)<-1
    assert F(1,14)/F(4,7)==F(1,8)
    assert F(1,2)/F(4,7)==F(7,8)
    assert F(7,8)*F(3,2)<=2
    assert F(1,6)>=F(1,8)

def mass():
    # Independent nonnegative logs log(P-/P5), log P5, log(Q+/Q0), log Q0.
    # Price one power per prime in the good part.
    for row in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]:
        u,p,w,q=row
        minus=u+p
        plus=w+q
        m=F(p,2)-3*plus+q
        x=minus-plus
        assert m-F(5,6)*x<=0
        assert m-3*x-q<=0
        assert m-2*x<=0
    theta=F(1,20)
    eta=F(1,10000)
    kappa=F(1,500)
    assert theta/20-(1-theta)*eta>=kappa
    assert (1-theta)/8-2*theta>=kappa
    assert kappa/20-2*F(1,40000)>=F(1,20000)
    assert F(1,40)+F(1,100)<=F(1,20)
    assert F(1,4)-F(1,20)==F(1,5)
    assert 9*(F(1,3)-F(1,4))>=F(1,20000)

if __name__=="__main__":
    n,m=flag()
    short()
    mass()
    print(n,"level comparisons and",m,"pivot comparisons passed. Mixed bounds passed.")
