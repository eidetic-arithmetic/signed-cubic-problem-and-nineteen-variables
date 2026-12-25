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
for i in range(h,N+1):
    U[i]=up(D*D,F[i*(J//(2*h))])-D
    if i>=10*h:
        # 1-F(i/2h) <= 300 exp(-1.5 i/h)
        r=3*i//(2*h)
        num=300*100**r
        U[i]=min(U[i],up(D*num,271**r-num))
def update(a,b,low):
    total=0
    for i in range(N-1,h-1,-1):
        if i>=2*h or not low:
            total+=(p[i+1]+1-p[i])*b[i-h]
            a[i]=min(a[i],up(total,p[i])+100000)
for _ in range(6):
    update(L,U,True)
    update(U,L,False)
def total(v):
    # integrate gap from 1/(2v) to 8 in s
    t=0
    for i in range(int(h/(2*v)),8*h):
        t+=(p[i+1]+1-p[i])*(L[i-h]+U[i-h])
    return up(3*B*t,D*root(25*D**3//4))
for v in [Q(1,10),Q(1,8),Q(7,50)]:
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
