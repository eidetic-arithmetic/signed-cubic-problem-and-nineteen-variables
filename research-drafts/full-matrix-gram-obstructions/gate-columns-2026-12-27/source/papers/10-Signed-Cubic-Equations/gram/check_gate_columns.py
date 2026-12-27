"""Finite exact tests for gate-columns.md. Python 3.10 or later."""
from itertools import product
from random import Random

rng = Random(82012)

def norm(x):
    return sum(i*i for i in x)

def dot(x, y):
    return sum(a*b for a,b in zip(x, y, strict=True))

def add(x, y, s=1):
    return [a+s*b for a,b in zip(x, y, strict=True)]

def conj(x):
    return x[:1]+[-a for a in x[1:]]

def cd(x, y):
    if len(x) == 1:
        return [x[0]*y[0]]
    n = len(x)//2
    a,b,c,d = x[:n],x[n:],y[:n],y[n:]
    return add(cd(a,c),cd(conj(d),b),-1)+add(cd(d,a),cd(b,conj(c)))

def comp(x,w,transpose=False):
    if len(x)==8:
        return cd(conj(x) if transpose else x,w)
    n=len(w)//2
    a,b=w[:n],w[n:]
    sign=-1 if transpose else 1
    return (add([x[0]*v for v in a],comp(x[1:],b),sign)
            +add([x[0]*v for v in b],comp(x[1:],a,True),-sign))

def vector(n):
    return [rng.randint(-5,5) for i in range(n)]

def table(x,w,labels):
    b=2**(len(x)-6)
    z=[x[i]*a for i,a in zip(labels,w,strict=True)]
    for i in range(len(x)):
        row=[a for a,j in zip(w,labels,strict=True) if i==j]
        for h in range(0,len(row),b):
            block=row[h:h+b]
            z+=comp(x[:i]+x[i+1:],block+[0]*(b-len(block)))
    assert norm(z)==norm(x)*norm(w)
    return z

def gate_test():
    for n in (9,10,11):
        b=2**(n-6)
        for _ in range(120):
            x=vector(n)
            u=x[0]
            a,y,t=vector(3)
            w=[a,x[0]*a,(x[0]*x[1]+2)*a,2*x[1]]
            labels=[0,1,2,0]
            truth=table(x,w,labels)
            assert truth[2]==a*(x[0]*x[1]+2)*x[2]
            z=vector(len(truth))
            slots=[a,z[0],z[1]+2*a,2*x[1]]
            T=table(x,slots,labels)
            J=t*norm(slots)-2*dot(T,z)
            assert J+norm(z)==norm(add(z,T,-1))+(t-norm(x))*norm(slots)
            assert y*(y*norm(z)+J)==norm(add([y*v for v in z],T,-1))+(y*t-norm(x))*norm(slots)
            delta=rng.randrange(1,10)
            selector=[0,0,0,2*x[1]]
            Z=table(x,selector,labels)
            p=vector(4)
            report=Z[:]
            report[-4:]=add(report[-4:],p)
            value=(norm(x)-delta)*norm(selector)-2*dot(report,Z)+norm(report)+y*y
            assert value==y*y-4*delta*x[1]**2+norm(p)
            assert len(Z)==len(slots)+3*b
    print("Gate, scale, and four-error identities: 360 each")

def dense_test():
    for m in range(2,6):
        for d in range(1,5):
            for _ in range(12):
                x=vector(m)
                a=vector(1)[0]
                z={e:vector(1)[0] for e in product(range(d+1),repeat=m) if sum(e)<=d}
                z[(0,)*m]=a
                square=0
                expanded=0
                for e,w in z.items():
                    if sum(e)==d:
                        continue
                    expanded+=norm(x)*w*w
                    for i in range(m):
                        j=list(e)
                        j[i]+=1
                        out=z[tuple(j)]
                        square+=(out-x[i]*w)**2
                        expanded+=out**2-2*x[i]*out*w
                assert square==expanded
    print("Dense index identifications: 192")

if __name__=="__main__":
    gate_test()
    dense_test()
