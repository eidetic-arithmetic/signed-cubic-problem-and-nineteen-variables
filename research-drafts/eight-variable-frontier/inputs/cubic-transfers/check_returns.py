"""An integral word on a width-six surface, with no division in its iteration."""
from itertools import product

def P(a,x):
    return sum(c*x**i for i,c in enumerate(a))

def step(v,a,m):
    x,y,w=v
    def S(i,z):
        return sum(z**j for j in range(i))
    X=(w**4*y-x*S(4,w*x)-sum(a[i]*w**(4-i)*S(i,w*x) for i in range(1,5)))%m
    N=x*w-1+sum(a[i]*w**(5-i)*S(i,w*X) for i in range(1,6))
    Y=(X**5*N-S(5,w*X)*(P(a,X)+w))%m
    return X,w%m,Y

def seed(a,t):
    return 0,t,-t-a[0]

def chart(a,x,y,m):
    return (x,y,(P(a,x)+y)*pow(x*y-1,-1,m)%m)

def run(v,a,m,n):
    for _ in range(n):
        v=step(v,a,m)
    return v

def points(a,p):
    return {(x,y,w) for x,y,w in product(range(p),repeat=3)
            if ((x*y-1)*w-P(a,x)-y)%p==0}

if __name__=='__main__':
    a=(2,0,1,0,0,1)
    print([run(chart(a,0,0,27),a,27,i) for i in range(8)])
    print([run(chart(a,x,y,27),a,27,7) for x,y in [(0,0),(3,0),(0,3)]])
    print(run(chart(a,0,0,27),a,27,21))

    # The two simultaneous coefficient classes, low coefficient first.
    a=(-79,81,1,0,81,1)
    assert [i%27 for i in a]==[2,0,1,0,0,1]
    assert [i%16 for i in a]==[1,1,1,0,1,1]
    for p,r in ((2,5),(3,7)):
        m=16 if p==2 else 27
        assert {run(chart(a,0,0,p),a,p,i) for i in range(r)}==points(a,p)
        for x,y in product(range(0,m,p),repeat=2):
            v=chart(a,x,y,m)
            rows=[run(v,a,m,r*p**j) for j in range(3 if p==2 else 2)]
            for j,row in enumerate(rows):
                expected={2:[(1,0),(1,0),(1,0)],3:[(2,0),(2,0)]}[p][j]
                assert all((row[l]-v[l]-p**(j+1)*expected[l])%p**(j+2)==0 for l in range(2))
        for depth in range(1,5):
            mod=p**depth
            R=r*p**(depth-1)
            seen=set()
            for t in range(0,mod,p):
                v=chart(a,0,t,mod)
                for i in range(R):
                    x,y,w=v
                    assert ((x*y-1)*w-P(a,x)-y)%mod==0
                    u=y*w-(x**4+a[4]*x**3+a[3]*x**2+a[2]*x+a[1])
                    B=x**3+a[4]*x**2+a[3]*x+a[2]
                    h=y*u-B
                    assert ((x*y-1)*h-B-a[1]*y-a[0]*y**2-y**3)%mod==0
                    assert (x*h-y*y-a[0]*y-a[1]-u)%mod==0 and (x*u-y-a[0]-w)%mod==0
                    seen.add(v)
                    v=step(v,a,mod)
                assert v==chart(a,0,t,mod)
            assert len(seen)==r*p**(2*depth-2)
            print(p,depth,len(seen),"distinct solutions")
