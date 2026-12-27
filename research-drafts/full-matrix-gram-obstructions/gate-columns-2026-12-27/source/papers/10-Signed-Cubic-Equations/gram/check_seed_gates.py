"""Finite tests for seed-gates.md. Python 3.10+, with check_gate_columns.py."""
from random import Random
from check_gate_columns import comp, norm, dot, add
from math import gcd

rng=Random(2549)
def vec(k):
    return [rng.randint(-7,7) for _ in range(k)]

def short(x,w):
    k=len(w)
    if len(x)==8:
        return comp(x,w+[0]*(8-k))
    if len(x)==9 and k<=8:
        return short(x[:8],w)+[x[8]*u for u in w]
    if len(x)==10 and k<=16:
        return short(x[:9],w)+[x[9]*u for u in w]
    length=2**(len(x)-5)
    return comp(x,w+[0]*(length-k))

def table(x,w,labels,r):
    w=[a*b for a,b in zip(w,r,strict=True)]
    T=[x[i]*q for i,q in zip(labels,w,strict=True)]
    for i in sorted(set(labels)):
        group=[q for q,j in zip(w,labels,strict=True) if j==i]
        block=2**(len(x)-6)
        for j in range(0,len(group),block):
            T+=short(x[:i]+x[i+1:],group[j:j+block])
    assert norm(T)==norm(x)*norm(w)
    return T

def blocks():
    n=0
    for m in (9,10,11):
        for k in range(1,2**(m-6)+1):
            for _ in range(13):
                X,W=vec(m-1),vec(k)
                a=short(X,W)
                assert norm(a)==norm(X)*norm(W)
                assert len(a)<=k+{9:7,10:8,11:16}[m]
                if m==10:
                    assert len(a)==k+min(8,(-k)%16)
                n+=1
    print('Short blocks:',n)

def guard():
    for m in (9,10):
        for _ in range(250):
            X=vec(m)
            y,t,n=vec(3)
            s=norm(X)
            Q=y*t-s
            labels=[1,2,3]
            Z=vec(len(table(X,[0,0,0],labels,[1,1,1])))
            w=[X[0],Z[0]+y,Z[1]+X[4]]
            T=table(X,w,labels,[1,1,1])
            L=Z[2]+y-X[5]
            F=y**3+2*y*(Q+norm(Z)+L*L)+2*t*norm(w)-4*dot(Z,T)
            guard=Q-(X[0]-n*y)**2
            assert y*F==y**4+2*(guard+(X[0]-n*y)**2)*(y*y+norm(w))+2*norm(add([y*i for i in Z],T,-1))+2*y*y*L*L
            # True seed at one. Polynomial ((X0 X1+1) X2 + X4) X3+1-X5.
            w=[X[0],X[0]*X[1]+1,(X[0]*X[1]+1)*X[2]+X[4]]
            T=table(X,w,labels,[1,1,1])
            assert T[2]+1-X[5]==((X[0]*X[1]+1)*X[2]+X[4])*X[3]+1-X[5]
    print('Scale and deleted seed identities: 500')

def fills():
    n=0
    for m in (10,11):
        for _ in range(200):
            u,y,delta=rng.randint(-300,300),rng.randrange(2),rng.randrange(1,22)
            X=[u]+[0]*(m-1)
            r=[2,4,1,1,1]
            labels=[1,0,0,0,2]
            coeff=vec(6)
            def evaluate(a,q):
                w=[a,q,a+u*q,u*(a+u*q)-q,a]
                T=table(X,w,labels,r)
                Z=[q,u*q,u*(a+u*q),u*(u*(a+u*q)-q),0]
                R=[a*b for a,b in zip(Z,r,strict=True)]+T[len(Z):]
                assert Z[4]==X[2]
                L=dot(coeff,[a]+Z)
                G=(u*u-delta)*norm([a*b for a,b in zip(w,r,strict=True)])-2*dot(R,T)+norm(R)+(a-y)**2
                assert G<=4*q*q+(a-y)**2-4*a*a-16*q*q
                assert norm(add(R,T,-1))==4*q*q
                return L,G
            A,B=evaluate(1,0)[0],evaluate(0,1)[0]
            d=gcd(A,B)
            a,q=(B//d,-A//d) if d else (1,0)
            for j in [-1000,-7,3,200]:
                L,G=evaluate(j*a,j*q)
                assert L==0 and G<0
                n+=1
    print('One-error kernel lifts:',n)

if __name__=='__main__':
    blocks()
    guard()
    fills()
