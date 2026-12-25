"""Upper sums for the large prime costs. Python 3.10+, integer arithmetic only."""
from array import array
from fractions import Fraction as Q
from functools import lru_cache
D=10**15
J=20000
def up(a,b): return -(-a//b)
def root(n):
    if not n:return 0
    x=1<<((n.bit_length()+2)//3)
    while True:
        y=(2*x+n//(x*x))//3
        if y>=x:return x
        x=y

def constant(a,upper):
    # C(a/3) = exp(-gamma*a/3)/Gamma(1+a/3)
    # product (1+x) exp(-x), x=a/(3*n), with final tail lower bound
    L=100000
    P=D
    for n in range(1,L+1):
        b=3*n
        k=24 if n<10 else (12 if n<100 else 6)
        # Taylor through k. Add an absolute bound on its remainder.
        # e^2 < 8 and |x| <= 2
        v=1; w=1
        for i in range(k,0,-1):
            v=i*b*w-a*v
            w*=i*b
        num=(k+1)*b*v
        err=8*abs(a)**(k+1)
        num=(num+err if upper else num-err)*(b+a)
        den=(k+1)*b*w*b
        P=up(P*num,den) if upper else P*num//den
    # 0 >= log(1+x)-x >= -x^2 for |x|<=1/2
    return P if upper else P*(9*L-a*a)//(9*L)

@lru_cache(None)
def distribution(a):
    # Lower bound F_{a/3}(i/J) scaled by D
    C=constant(a,False)
    P=array('q',[0])
    for i in range(1,J+1):
        P.append(root(C**3 * i**a // J**a))
    total=sum(P);old=P[0]
    for i in range(J+1,20*J+1):
        v=((3+a)*total-a*old)//(3*i)
        P.append(v)
        total+=v;old+=P[i-J]
    return P
def upper(a,s):
    # U_{a/3}(s/2)
    return up(D*D,distribution(a)[s*J//4])
def lower(a,s):
    # Buchstab with upper Selberg bound. Use (y/s)^(k-1) <= 1 or y/s.
    P=distribution(a)
    loss=0
    for i in range(J*s,J*41,2):
        p=P[(i-J)//2]
        if a<=3:loss+=up(2*a*(D-p)*D,3*J*s*p)
        elif a<=6:loss+=up(2*a*(i+2)*(D-p)*D,3*(J*s)**2*p)
        else:raise ValueError()
    return D-loss-up(D,10000)

def lin():
    # f(5) = (2 exp(gamma)/5) h(5) >= (3.56/5) h(5)
    h,H=[0],[D]
    for i in range(1,5*J+1):
        j=i-J
        h.append(h[-1]+(H[j-1]//j if i>2*J else 0))
        H.append(H[-1]+(h[j-1]//j if i>3*J else 0))
    return 356*h[-1]//500

def mass(a,s):
    # b_j(s) = C(-a/3)*s^(-a/3)*h_j(s), h_0=1
    # Integrate t^(a/3-1)*(t-1)^(-a/3)*h_{j-1}(t-1)
    N=s*J
    r=array('q',(root(D**3*i**(3-a)//J**(3-a)) for i in range(N+1)))
    h=array('q',[D])*(N+1)
    base=up(D*constant(-a,True),root(D**3*s**a))
    out=[base]
    for k in range(1,s):
        H=array('q',[0])*(N+1)
        for i in range(k*J+1,N+1):
            t=i-J
            H[i]=H[i-1]+up(a*h[t]*(r[t]+1-r[t-1]),(3-a)*r[i-1])
        h=H
        out.append(up(base*h[-1],D))
    return out

def show(x):return f"{x//D}.{x%D:015d}"
if __name__=='__main__':
    for a,b,s,threshold in [(1,2,4,1),(1,3,5,2),(2,3,10,5)]:
        m=mass(a,s)
        u=upper(a*(b-1),s)
        l=lin() if a*b==3 else lower(a*b,s)
        if a==1:
            price=sum(min(j,threshold)*v for j,v in enumerate(m))
        else:
            price=sum(up(j*(2**j+2*(-1)**j)*v,2**j) for j,v in enumerate(m))
        gap=threshold*l-up(b*u*price,D)
        print('a,b,s =',a,b,s)
        print('upper b_j:',*(show(v) for v in m))
        print('lower sieve',show(l),'upper sieve',show(u),'cost',show(price),'gap >=',show(gap))
        if gap<=0:raise ArithmeticError("no certified margin")

def richert(a,s,b100):
    # step 2/(s*J) makes every distribution argument a mesh point
    f=distribution(a)
    stop=s*J*b100//100
    total=0
    for i in range(J,stop,2):
        total+=up(2*a*(stop-i)*D**2,3*stop*i*f[(J*s-i-2)//2])
    return total
if __name__=='__main__':
    for a,s,b100,r,h,u in [(1,6,99,3,1,2),(2,8,95,4,1,8),(4,8,90,5,2,5)]:
        main=Q(r)-Q(300,b100)
        l=lower(a,s) if main>=0 else up(D**2,distribution(a)[s*J//2])
        good=Q(3*h-a,3)*Q(100,b100)*Q(s-u,s)*lower(a,u)
        price=richert(a,s,b100)
        gap=main*l+good-price
        print('non-split parameters',a,s,b100,r,h,u)
        print('main sieve',show(l),'good gain',show(int(good)),'cost',show(price),'gap >=',show(int(gap)))
        if gap<=0:raise ArithmeticError("no certified margin")
