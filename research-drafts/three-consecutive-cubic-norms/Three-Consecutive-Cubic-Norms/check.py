"""Compare I, check all identities, and refactor small samples by trial division."""
import csv
from pathlib import Path
root=Path(__file__).resolve().parent
def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))
rows=read(root/'counts.csv')
ref={int(r['X']):r for r in read(root.parent/'Simultaneous-Cubic-Fibres/incidence/counts.csv')}
def factor(n):
    p=2
    bad,fail,mult=[],[],1
    while n>1:
        if p*p>n:p=n
        e=0
        while n%p==0:e+=1;n//=p
        if e and p>3:
            if p%3==2:mult*=1+e//2
            elif pow(2,(p-1)//3,p)==1:mult*=(e+1)*(e+2)//2
            else:
                bad.append(p)
                if e%3:fail.append(p)
        p+=1
    return min(bad,default=10**20),min(fail,default=10**20),mult
assert len(rows)==56
for X in (10**i for i in range(4,11)):
    block=[r for r in rows if int(r['X'])==X]
    assert {(r['mode'],int(r['s'])) for r in block}=={(m,s) for m in ('strict','full') for s in range(2,6)}
    if X<=10**6:
        triples=[[factor(t-i) for i in range(3)] for t in range(X+1+(2-X)%108,2*X+1,108)]
    for r in block:
        mode=int(r['mode']=='full')
        s,z,n,f,p,c,d,h,m=(int(r[k]) for k in 's z N F P C D1 score ideal_triples'.split())
        assert z**s<=X<(z+1)**s and h==2*p-f==3*c-d and m>=c
        if not mode and s==5:
            for k in ['F','P','C','D1']:assert r[k]==ref[X]['D' if k=='D1' else k].strip()
        if X<=10**6:
            counts=[0]*4
            mass=0
            for triple in triples:
                if min(v[mode] for v in triple)<=z:continue
                a=sum(v[mode]>2*X for v in triple)
                counts[a]+=1
                if a==3:mass+=triple[0][2]*triple[1][2]*triple[2][2]
            assert (n,f,p,c,d,m)==(sum(counts),sum(i*w for i,w in enumerate(counts)),counts[2]+3*counts[3],counts[3],counts[1],mass)
    print(X,'passed')
