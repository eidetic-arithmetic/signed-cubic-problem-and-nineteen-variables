import csv,itertools
from collections import Counter
from pathlib import Path
tables={}
for x,a,b,c,n in csv.reader(open(Path(__file__).with_name('cells.csv'))):
 if x=='X':continue
 tables.setdefault(int(x),Counter())[tuple(map(int,(a,b,c)))]=int(n)
def score(t):
 B=sum(a in (6,7) for a in t)
 return (2*sum(a for a in t if a<6)-t.count(8)-(B>=2)*t.count(6)) if B else 0
def total(T):return sum(n*score(t) for t,n in T.items())
def proj(T,f):
 out=Counter()
 for t,n in T.items():out[f(t)]+=n
 return out
for x,T in tables.items():
 A=T.copy();moves=0
 for i in range(3):
  for g in range(5,0,-1):
   for b,c in itertools.product([6,7],repeat=2):
    def cell(u,v,w):
     a=[v,w];a.insert(i,u);return tuple(a)
    sub=[cell(g,0,0),cell(g,b,c),cell(0,b,0),cell(0,0,c)]
    add=[cell(0,0,0),cell(0,b,c),cell(g,b,0),cell(g,0,c)]
    n=min(A[t] for t in sub)
    if not n:continue
    for t in sub:A[t]-=n
    for t in add:A[t]+=n
    moves+=2*g*n
 for i in range(3):
  f=lambda t:t[:i]+t[i+1:]
  assert proj(T,f)==proj(A,f)
 f=lambda t:tuple(max(5,v) for v in t)
 assert proj(T,f)==proj(A,f)
 assert total(A)==total(T)+moves and min(A.values())>=0
 print(x,total(T),moves,total(A))
from fractions import Fraction
for x,T in tables.items():
 R=0
 for i in range(3):
  D=[((t[i],int(t[i-2] in (6,7)),int(t[i-1] in (6,7))),n) for t,n in T.items() if t[i]<6]
  N=sum(n for t,n in D)
  m=[Fraction(sum(n*t[h] for t,n in D),N) for h in range(3)]
  R+=2*sum(n*(g-m[0])*(b-m[1])*(c-m[2]) for (g,b,c),n in D)
 print(x,'K',float(total(T)+R),'R',float(R))
