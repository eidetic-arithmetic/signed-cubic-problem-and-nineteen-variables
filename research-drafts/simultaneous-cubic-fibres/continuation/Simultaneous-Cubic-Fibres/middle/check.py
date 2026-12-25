from pathlib import Path
import csv
from fractions import Fraction as F
from math import isqrt
base=Path(__file__).resolve().parent
old={(int(r["X"]),int(r["region"]=="R")): r for r in csv.DictReader(open(base.parent/"tail"/"tail.csv")) if r["region"]=="R"}
rows={}
for r in csv.DictReader(open(base/"refined.csv")):
    x=int(r["X"])
    lo,hi=int(r["lo"]),int(r["hi"])
    assert lo**50<=x**7<(lo+1)**50
    # Bound log x with the atanh series after binary reduction
    def logs(n):
        k=n.bit_length()-1
        def pair(a,b):
            s=F(a-b,a+b)
            y=2*sum(s**i/i for i in range(1,81,2))
            return y,y+2*s**81/(81*(1-s*s))
        l,u=pair(2,1)
        h,v=pair(n,2**k)
        return k*l+h,k*u+v
    if x not in rows:
        l,u=logs(x)
        assert logs(hi)[1]<F(9999999,10000000)*l<=F(9999999,10000000)*u<logs(hi+1)[0]
        rows[x]={}
    pa=int(r["positive"]);na=int(r["negative_abs"])
    assert int(r["net"])==pa-na
    rows[x][r["range"],int(r["fail_count"])]=(pa,na)
for x,T in rows.items():
    for c in "ABCDMLRH":
        for k in range(2):
            assert T[c,0][k]==sum(T[c,i][k] for i in range(1,4))
    for i in range(4):
        for k in range(2):
            assert T["M",i][k]==sum(T[c,i][k] for c in "ABC")==sum(T[c,i][k] for c in "LR")
            assert T["H",i][k]<=T["R",i][k]
            if i==0:assert T["M",0][k]+T["D",0][k]==int(old[x,1][("positive","negative_abs")[k]])
print("All interval cutoffs and counts agree.")
def direct(n,x):
    pp=[];bad=[]
    p=2
    while n>1:
        if p*p>n:p=n
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            if p%3==1:
                if pow(2,(p-1)//3,p)!=1:bad.extend([p]*e)
                if p**5>x:pp.append(p)
        p+=1 if p==2 else 2
    return bad,pp
for x in (10000,100000,1000000,10000000):
    table={c:[0,0] for c in "MH"}
    for t in range(x+1+(2-x)%108,2*x+1,108):
        states=[direct(t-j,x) for j in range(3)]
        for i,(bad,marks) in enumerate(states):
            q=min(states[i-1][0]+states[i-2][0],default=2*x+1)
            if q**50<=x**7 or q>{10000:9999,100000:99999,1000000:999998,10000000:9999983}[x]:continue
            for p in marks:
                if bad and bad!=[p]:continue
                idx=int(bool(bad));weight=2-idx
                table['M'][idx]+=weight
                if min(p,q)>isqrt(2*x):table['H'][idx]+=weight
    for c in table:assert tuple(table[c])==rows[x][c,0]
    print(x,table)
