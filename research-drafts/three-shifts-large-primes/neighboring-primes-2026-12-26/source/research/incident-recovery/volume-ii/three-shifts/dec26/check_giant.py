"""Outward integer bounds for the two alternating sieves in giant.md."""
from fractions import Fraction as F
from math import factorial

D = 10**12
h = 1600
N = 16*h


def up(a,b):
    return -(-a//b)


def cube(n):
    if n==0: return 0
    x=1<<((n.bit_length()+2)//3)
    while True:
        y=(2*x+n//(x*x))//3
        if y>=x:
            return x
        x=y


def constants(a):
    # Lower bound C_0(a/3) by the product (1+x)exp(-x), x=a/(3n).
    t=50000
    ans=D
    for n in range(1,t+1):
        x=3*n
        k=24 if n<=10 else 10 if n<=100 else 6
        num=den=1
        for j in range(k,0,-1):
            num,den=j*x*den-a*num,j*x*den
        num=num*(k+1)*x-8*abs(a)**(k+1)
        den*= (k+1)*x
        ans=ans*num*(x+a)//(den*x)
    return ans*(9*t-a*a)//(9*t)


def sieve(a):
    p=[cube(D**3*i**a//h**a) for i in range(N+1)]
    upper=[D]*(N+1)
    lower=[D]*(N+1)
    c=constants(a)
    # At s>=2 use monotonicity until the exponential tail is better.
    for i in range(1,N+1):
        upper[i]=up(D*D,c*cube(D**3*min(i,2*h)**a//(2*h)**a)//D)-D
        if i>=8*h:
            j=3*i//(2*h)
            upper[i]=min(upper[i],up(300*D*100**j,271**j-300*100**j))

    def apply(dst,src,first):
        # s>=16 tails are dominated by 600 exp(-1.5 s), propagated below.
        z=10**5*D*D*100**24//271**24+1
        for i in range(N-1,first-1,-1):
            z+=(p[i+1]+1-p[i])*src[i-h]
            dst[i]=min(dst[i],up(z,p[i]))
    for _ in range(6):
        apply(lower,upper,h+1)
        apply(upper,lower,h)
        for i in range(1,h):
            upper[i]=min(upper[i],up((D+upper[h])*D,p[i])-D)
    return (D+upper[7*h//4], D+upper[7*h//2],D-lower[7*h//2])


if __name__=='__main__':
    logmgf=F(2,3)*(sum(F(3**j,j*factorial(j)) for j in range(1,31))+F(2*3**31,31*factorial(31)))
    assert 0<logmgf<6
    assert sum(logmgf**j/factorial(j) for j in range(48))+2*logmgf**48/factorial(48)<300
    assert sum(F(1,factorial(j)) for j in range(8))>F(271,100)
    a,b,_=sieve(1)
    _,_,c=sieve(2)
    d=constants(-1)*cube(2*D**3//7)//D
    x=F(49,100)
    e=F(cube(D**3*49**2//100**2),D)*sum(2*x**j/(3*j+2) for j in range(32))
    print([float(i/D) for i in (a,b,c,d)],float(e))
    print(float(F(c,D)-F(a,D)*(2*F(b,D)-F(d,D)*(1+e))))
    assert F(a,D)<F('1.05993') and F(b,D)<F('1.00011')
    assert F(c,D)>F('.99525') and F(d,D)>F('.58958') and e>F('.80265')
    assert F('.99525')-F('1.05993')*(2*F('1.00011')-F('.58958')*(1+F('.80265')))>F('.00165')
    print('All margins passed.')
