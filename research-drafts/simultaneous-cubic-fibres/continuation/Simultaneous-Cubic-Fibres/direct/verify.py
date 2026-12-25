from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'advance'))
from certificate import distribution,D,J,up,root,show,mass,constant
from array import array
from fractions import Fraction as Q
B=mass(1,5)[1]
F=distribution(2)
h=J//4
N=32*h
p=array('q',(root((D**3*i*i)//(h*h)) for i in range(N+1)))
U=array('q',[D])*(N+1)
L=array('q',[D])*(N+1)
# U is excess, L is deficit, only use s >=1.
for i in range(1,N+1):
    U[i]=up(D*D,F[i*(J//(2*h))])-D
    if i>=10*h:
        # 1-F(i/2h) <= 300 exp(-1.5 i/h)
        r=3*i//(2*h)
        num=300*100**r
        U[i]=min(U[i],up(D*num,271**r-num))
def update(a,b,low):
    total=0
    for i in range(N-1,h-1,-1):
        if i>h or not low:
            total+=(p[i+1]+1-p[i])*b[i-h]
            a[i]=min(a[i],up(total,p[i])+100000)
for _ in range(6):
    update(L,U,True)
    update(U,L,False)
    for i in range(1,h):
        U[i]=min(U[i],up((D+U[h])*D,p[i])-D)
def total(v):
    # integrate gap from 1/(2v) to 8 in s
    t=0
    for i in range(int(h/(2*v)),8*h):
        t+=(p[i+1]+1-p[i])*(L[i-h]+U[i-h])
    return up(3*B*t,D*root(25*D**3//4))
for v in [Q(1,10),Q(1,8),Q(7,50),Q(3,20),Q(4,25),Q(17,100),Q(9,50),Q(1,5)]:
 print(v, show(total(v)))
print('short',show(up(3*B*(L[8*h]+U[8*h])*(p[8*h]+1),D*root(25*D**3//4))))
print('U(2.5)',show(U[5*h//2]+D))
print('margin',float(2*Q(997625,1000000)-3*Q(555366,1000000)*Q(D+U[5*h//2],D)))
# Assertions use only rational numbers
from math import factorial
def exp_upper(x,n):
    return sum(x**j/factorial(j) for j in range(n))+x**n/factorial(n)/(1-x/(n+1))
logmgf=Q(2,3)*(sum(Q(3**j,j*factorial(j)) for j in range(1,31))+Q(2*3**31,31*factorial(31)))
assert exp_upper(logmgf,48)<300
assert sum(Q(1,factorial(j)) for j in range(8))>Q(271,100)
assert 1200*Q(100,271)**48 < Q(1,10**10)
assert total(Q(7,50))<D*Q(23608,10**6)
assert total(Q(1,8))<D*Q(6786,10**6)
assert total(Q(1,10))<D*Q(340,10**6)
assert up(3*B*(L[8*h]+U[8*h])*(p[8*h]+1),D*root(25*D**3//4))<D*Q(12,10**9)
assert D+U[5*h//2]<Q(1160384,10**6)*D
from certificate import lin
assert lin()>D*Q(997625,10**6)
assert sum(min(j,2)*a for j,a in enumerate(mass(1,5)))<D*Q(555366,10**6)
assert 2*Q(997625,10**6)-3*Q(555366,10**6)*Q(1160384,10**6)>Q(619,10000)
assert mass(1,5)[0]<D*Q(524,1000)
eps=Q(1,10**7)
assert Q(216,10**7)**3>eps**2
edge=60*Q(1161,1000)*Q(524,1000)*Q(216,10**7)/(2*(1-eps))
assert edge<Q(4,10000)
print('endpoint upper',edge)
print('all comparisons passed')
for i in [h, h*3//2,2*h,5*h//2,3*h,4*h]:
 print(i/h,U[i]/D,L[i]/D)
def band(v,w):
    # round lower endpoint down, upper endpoint up
    t=0
    for i in range(int(h/(2*w)), -(-h//(2*v))):
        t+=(p[i+1]+1-p[i])*(L[i-h]+U[i-h])
    return up(3*B*t,D*root(25*D**3//4))
for b in [Q(4,25),Q(33,200),Q(1,5),Q(21,100),Q(43,200)]:
 print(b,'band',show(band(Q(7,50),b)),'total',show(total(b)))
assert total(Q(7,50)) < Q(10995,10**6)*D
assert band(Q(7,50),Q(33,200)) < Q(33119,10**6)*D
assert total(Q(43,200)) < Q(210726,10**6)*D
assert U[5*h//2]+D < Q(1060178,10**6)*D
margin=2*Q(997625,10**6)-3*Q(555366,10**6)*Q(1060178,10**6)
assert margin > Q(22888,10**5)
assert margin-Q(10995,10**6)-Q(12,10**9)-Q(4,10000)>Q(21748,10**5)
assert margin-Q(210726,10**6)-Q(12,10**9)-Q(4,10000)>Q(1775,10**5)
print('Stronger bounds verified')
m=mass(1,5)
v=Q(1039203,10**6)
assert (1+Q(U[2*h],D))**3*Q(4,5)**2<v**3
u=Q(1060178,10**6)
M=2*Q(997625,10**6)-3*(u*sum(m[1:])+v*sum(m[2:]))/D
print('new margin',float(M))
for k in range(1,5):
 price=6*v*m[k+1]/D/2**(k+1) if k<4 else 0
 margin=M-Q(10995,10**6)-Q(12,10**9)-Q(4,10000)-price
 print(2+6*k,float(price),float(margin),float((margin-Q(37,1000))/(2+6*k)))
 assert margin > {1:Q(10526,100000),2:Q(21961,100000),3:Q(22245,100000),4:Q(22245,100000)}[k]
assert M>Q(23385,100000)
print('All direct comparisons passed')
