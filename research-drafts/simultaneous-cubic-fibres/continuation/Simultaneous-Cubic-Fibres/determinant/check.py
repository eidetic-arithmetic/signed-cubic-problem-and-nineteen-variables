import csv
from pathlib import Path
from math import isqrt,prod
from itertools import permutations,combinations
from collections import Counter
d=Path(__file__).resolve().parent
rows={(int(r['X']),r['component']):int(r['net']) for r in csv.DictReader(open(d/'counts.csv'))}
for r in csv.DictReader(open(d.parent/'middle/refined.csv')):
 if r['fail_count']!='0' or r['range']!='M':continue
 x=int(r['X']); net=int(r['net'])
 a=lambda c:rows[x,c]
 assert a('L')+a('R')+a('H2')+a('repeated')==net
 assert a('grouped')==a('H2')==a('b1')+a('b2plus')
 assert a('b2plus')<=0
 for c in 'LR':assert a(c)==a('C'+c)+a('short'+c)+a('strip'+c)
 if x>10**6:continue
 z=int(r['h5']);U=int(r['lo']);V=int(r['hi']);S=isqrt(2*x)
 def factor(n):
    p=2;bad=set();marks=[]
    while n>1:
        if p*p>n:p=n
        e=0
        while n%p==0:e+=1;n//=p
        if e and p%3==1:
            inert=pow(2,(p-1)//3,p)!=1
            if inert:bad.add(p)
            if e==1 and p>z:marks.append((p,-1 if inert else 2))
        p+=1 if p==2 else 2
    return bad,marks
 cnt=Counter()
 for t in range(x+1+(2-x)%108,2*x+1,108):
    ns=[t-i for i in range(3)]
    f=[factor(n) for n in ns]
    for i,j,k in permutations(range(3)):
        for p,chi in f[i][1]:
            for q in f[j][0]:
                if not U<q<=V:continue
                assert ns[i]//p*p-ns[j]//q*q==j-i
                extra={r for r in f[k][0] if r<q}
                if q<=S:
                    if f[i][0]-{p}:continue
                    w=q;c='L';extra|={r for r in f[j][0] if r<q}
                else:
                    if f[j][0]-{q}:continue
                    extra|=f[i][0]-{p}
                    if p>S:
                        if not extra:cnt['H2']+=chi
                        continue
                    w=p;c='R'
                if not extra:cnt[c]+=chi
                for n in range(len(extra)+1):
                    for subset in combinations(extra,n):
                        name='short' if (w*prod(subset))**200<=x**99 else 'strip' if (w*prod(extra))**200<=x**101 else 'C'
                        cnt[name+c]+=(-1)**n*chi
 for c in ('L','R','H2','CL','CR','shortL','shortR','stripL','stripR'):assert cnt[c]==a(c),(x,c,cnt[c],a(c))
 print(x,'trial division and explicit subsets verified')
print('All seven middle totals and decompositions verified')
