import csv
from fractions import Fraction as Q
from pathlib import Path
d=Path(__file__).resolve().parent
old={int(r["X"]):r for r in csv.DictReader(open(d.parent/"line2"/"components.csv"))}
rows=list(csv.DictReader(open(d/"tail.csv")))
for a in rows:
    x=int(a["X"])
    w=int(a["h16"]);b=int(a["h14pct"])
    assert w**16<=x<(w+1)**16 and b**50<=x**7<(b+1)**50
    assert a["z2"]==old[x]["Z2"] and a["z16"]==old[x]["Z16"]
    for col,prefix in [('positive','split'),('negative_abs','inert')]:
        assert int(a[col])==sum(int(a[prefix+'_hits_'+s]) for s in ('one','two'))
    assert int(a["net"])==int(a["positive"])-int(a["negative_abs"])
    if a['region']=='T':
        assert int(a['net'])==int(a['z16'])-int(a['z2'])
        for key in ['positive','negative_abs']:
            assert int(a[key])==sum(int(b[key]) for b in rows if b['X']==a['X'] and b['region']!='T')
        H=Q(x,108)
        for p in range(7,int(old[x]['z'])+1,3):
            if all(p%q for q in range(2,p)) and pow(2,(p-1)//3,p)!=1:
                H*=Q(p-3,p)
        assert int(a['pass_if_total'])==int(int(a['net'])*40<=H)
print("Checked regions, threshold powers, previous counts and exact comparisons.")
# Independent direct test of the counterexample by trial division
x=10**7
def value(n):
    p=2;pos=neg=0;least=2*x+1
    while n>1:
        if p*p>n:p=n
        if n%p==0:
            e=0
            while n%p==0:
                n//=p;e+=1
            if p%3==1:
                if pow(2,(p-1)//3,p)!=1:
                    least=min(least,p);neg+=e
                elif p**5>x:pos+=2
        p+=1 if p==2 else 2
    return (pos if not neg else -int(neg==1 and least**5>x)),least
P=N=0
for t in range(x+1+(2-x)%108,2*x+1,108):
    data=[value(t-j) for j in range(3)]
    for i,(v,_) in enumerate(data):
        q=min(data[i-1][1],data[i-2][1])
        if q<=2*x and q**16>x:
            P+=max(0,v);N+=max(0,-v)
assert (P,N)==(76024,74594)
print('Independent check at 10^7',P,N,P-N)
