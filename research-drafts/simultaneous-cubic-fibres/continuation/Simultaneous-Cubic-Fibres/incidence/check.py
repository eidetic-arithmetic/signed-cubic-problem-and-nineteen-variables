"""Run after direct/verify.py. No third-party modules."""
from pathlib import Path
from fractions import Fraction as Q
from csv import DictReader
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'advance'))
from certificate import mass,D,constant
u=Q(1060178,10**6)
b=Q(mass(1,5)[0],D)
assert b<Q(523498,10**6)
assert Q(constant(-1,False),D)**3>5*Q(523,1000)**3
e=Q(10995,10**6)+Q(12,10**9)+Q(4,10**4)
assert 3*b*u/2<Q(832502,10**6)
assert 3*b*u/2+e<Q(843897,10**6)
def rows(path):
 with path.open() as f:return list(DictReader(f))
a=rows(here/'counts.csv')
l=rows(here.parent/'line2/components.csv')
m={int(r['X']):int(r['net']) for r in rows(here.parent/'middle/refined.csv') if r['range']=='M' and r['fail_count']=='0'}
assert len(a)==len(l)==len(m)==7
for row,r in zip(a,l):
 x,F,P,C,K,S,D1,R=map(int,row.values())
 assert x==int(r['X']) and C==int(r['C'])
 assert S==sum(int(r['S1_'+str(i)]) for i in range(3))
 assert K==sum(int(r['K_'+str(i)]) for i in range(3))
 assert P==3*C+S+R and F==3*C+2*S+2*R+D1
 assert 2*P-F==3*C-D1
 delta=m[x]+2*K-S
 assert 2*m[x]+4*K+3*C+2*R+D1==F+2*delta
 print(x,2*P-F,delta)
