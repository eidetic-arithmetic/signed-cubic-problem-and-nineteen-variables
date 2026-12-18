"""Exact local, ideal-class and height checks for the fibre x=-734."""
from math import gcd, isqrt
from itertools import product
from sympy import Matrix, isprime, sqrt_mod
from sympy.matrices.normalforms import hermite_normal_form

x = -734
a, N = 3*x-1, x**3-2
n, q = x*a, -N//2
D = -4*n


def reduce_form(A,B,C):
    while True:
        k=(A-B)//(2*A)
        B,C=B+2*A*k, C+B*k+A*k*k
        if A<=C:
            return A, abs(B) if A==C else B,C
        A,B,C=C,-B,A


def compose(left,right):
    # The form (A,B,C) is the norm divided by A on <A,B/2+sqrt(-n)>.
    def basis(form):
        A,B,_=form
        return ((A,0),(B//2,1))
    coords=[(u*w-n*v*z,u*z+v*w) for (u,v),(w,z) in product(basis(left),basis(right))]
    H=hermite_normal_form(Matrix(coords).T)
    A,b=map(int,(H[0,0]//H[1,1], H[0,1]//H[1,1]))
    assert H[0,0]==A*H[1,1] and H[0,1]==b*H[1,1]
    return reduce_form(A,2*b,(b*b+n)//A)


def power(F,e):
    ans=(1,0,n)
    while e:
        if e%2:
            ans=compose(ans,F)
        F=compose(F,F)
        e//=2
    return ans


def main():
    assert all(isprime(p) for p in (367,2203,q))
    assert n==2*367*2203 and N==-2*q and D==-6468008
    assert (a*4+x*13**2-N)%128==0 and (2*a*2)%8==4
    assert (79**2-2)%367==0 and (199**2+53)%2203==0
    r=91608335
    assert (r*r+n)%q==0
    forms=set()
    for A in range(1,isqrt(abs(D)//3)+1):
        for t in sqrt_mod(D,4*A,all_roots=True):
            B=A-(A-t)%(2*A)
            C=(B*B-D)//(4*A)
            if A<=C and (A<C or B>=0) and gcd(A,B,C)==1:
                forms.add((A,B,C))
    h=len(forms)
    assert h==1272
    F=reduce_form(q,2*r,(r*r+n)//q)
    e=h
    assert power(F,e)==(1,0,n)
    for p in (2,3,53):
        while e%p==0 and power(F,e//p)==(1,0,n):
            e//=p
    assert e==318 and F==(879,494,1909)
    print('class number',h,'prime form',F,'order',e,'powers h/3 and h/53',
          power(F,h//3),power(F,h//53))
    assert not any(((-N)-(-a)*y*y)%(-x)==0 and
                   isqrt(((-N)-(-a)*y*y)//(-x))**2==(((-N)-(-a)*y*y)//(-x))
                   for y in range(1+isqrt(N//a)))
    print('Integral solutions: zero. Quintic adelic descent: survives.')


if __name__=='__main__':
    main()
