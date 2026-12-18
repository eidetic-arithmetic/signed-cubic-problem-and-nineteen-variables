"""Exact scans around the tangent planes at the second through sixth multiples."""
from fractions import Fraction as F
from math import gcd, isqrt, lcm


def directions():
    x0, y0 = F(-8), F(8)
    x,y=x0,y0
    for n in range(1,7):
        s,d=-24/x,-y/x
        a,b=(s+d)/2,(s-d)/2
        c=lcm(a.denominator,b.denominator)
        yield n,int(a*c),int(b*c),c
        slope=3*x*x/(2*y) if n==1 else (y-y0)/(x-x0)
        next_x=slope*slope-x-x0
        x,y=next_x,slope*(x-next_x)-y


def gauss_basis(a,b,c):
    g=gcd(b,c)
    m=c//g
    U=(m,0)
    V=((a*pow(b//g,-1,m)) % m if m>1 else 0,g)
    dot=lambda x,y: x[0]*y[0]+x[1]*y[1]
    while True:
        if dot(V,V)<dot(U,U):
            U,V=V,U
        q=round(F(dot(U,V),dot(U,U)))
        if not q:break
        V=tuple(y-q*x for x,y in zip(U,V))
    assert abs(U[0]*V[1]-U[1]*V[0])==c
    return U,V


def scan(a,b,c,radius):
    U,V=gauss_basis(a,b,c)
    A1,A2=b*(2*a+b),a*(a+2*b)
    # Choose the nearest real point on A1*u+A2*v=c^3 to (0,0).
    den=A1*A1+A2*A2
    x,y=F(c**3*A1,den),F(c**3*A2,den)
    det=U[0]*V[1]-V[0]*U[1]
    i0,j0=round((x*V[1]-y*V[0])/det),round((U[0]*y-U[1]*x)/det)
    tested=squares=0; hits=[]
    for i in range(i0-radius,i0+radius+1):
        for j in range(j0-radius,j0+radius+1):
            u,v=i*U[0]+j*V[0],i*U[1]+j*V[1]
            A=A1*u+A2*v-c**3
            B=b*u*u+2*(a+b)*u*v+a*v*v
            C=u*v*(u+v)-c**3
            tested+=1
            if A:
                D=B*B-4*A*C
                if D<0 or D%16 not in (0,1,4,9): continue
                h=isqrt(D)
                if h*h!=D:continue
                squares+=1
                ratios=[(-B+h,2*A),(-B-h,2*A)]
            elif B:
                ratios=[(-C,B)]
            else:
                assert C!=0
                ratios=[]
            for num,denom in ratios:
                t,r=divmod(num,denom)
                if r or (a*t+u)%c or (b*t+v)%c: continue
                py,pz=(a*t+u)//c,(b*t+v)//c
                assert py*pz*(py+pz)==6*t**3+t*t+1
                hits.append((t,py,pz))
    return tested,squares,hits


if __name__=='__main__':
    for n,a,b,c in directions():
        assert a*b*(a+b)==6*c**3
        if n>1:
            print(n,a,b,c,scan(a,b,c,300), flush=True)
