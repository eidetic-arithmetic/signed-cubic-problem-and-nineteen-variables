"""Independent checks. Run after building ./enumerate and generating counts.csv."""
from csv import DictReader
from functools import lru_cache
from io import StringIO
from math import isqrt, prod
from subprocess import check_output
from fractions import Fraction

def check(cond, *info):
    if not cond:
        raise ArithmeticError(info)

def split(n,p):
    e=0
    while n%p==0:
        n//=p
        e+=1
    return e,n

def local(a,p,precision=None):
    if not a: return True
    e,u=split(a,p)
    if e%3==2: return False
    if p==2 or e%3==1: return True
    return precision==e+1 or u%9 in (1,2,7,8)

for p,last in [(2,12),(3,8)]:
    for k in range(1,last+1):
        q=p**k
        cubes={pow(i,3,q) for i in range(q)}
        image={(a-2*b)%q for a in cubes for b in cubes}
        check(image=={a for a in range(q) if local(a,p,k)},p,k)
    print('Verified all images for',p,'through modulus',q,'(last image size',len(image),')')

@lru_cache(None)
def noncube(p):
    # Direct search, independent of the Euler criterion in the C++ code.
    return all(i*i*i%p!=2 for i in range(1,p))

@lru_cache(None)
def bad(m):
    inert=[]
    for p in range(2,isqrt(m)+1):
        if p*p>m: break
        if m%p: continue
        e,m=split(m,p)
        if p>=5 and noncube(p): inert.append((p,e))
    if m>=5 and noncube(m): inert.append((m,1))
    return inert

def reference(n):
    a=-(n**3-n)//6
    s=int(local(a,2))+2*int(local(a,3))
    if not a: return (s,[],False)
    factors=bad(n-1)+bad(n)+bad(n+1)
    return s,[p for p,e in factors if e%3],not factors

def run(*args):
    return check_output(['./enumerate',*map(str,args)],text=True)

# Include an asymmetric bound and all decimal checkpoints through 10^5.
X=100003
rows=list(DictReader(StringIO(run(X))))
z=sorted({int(r['z']) for r in rows})
dump=run(X,'dump').splitlines()
check(len(dump)==X)
for i,line in enumerate(dump,2):
    n,s,c,h,k=map(int,line.split())
    b,ps,clean=reference(i)
    expect=next((a for a in z if ps and a>=min(ps)),0)
    check((n,s,c,h,k)==(i,b,expect,clean,len(ps)),i,line)
print('Pointwise comparison passed for',X,'nonzero magnitudes')
# Recount the entire signed interval for all cuts through 10000.
for r in rows:
    B,c=int(r['X']),int(r['z'])
    if B>10000: continue
    v=[0]*10
    for t in range(-B,B+1):
        s,ps,clean=reference(abs(t-1))
        v[0]+=s&1
        v[1]+=s>>1
        if s!=3: continue
        v[2]+=1
        v[5]+=clean
        if ps and min(ps)<=c: continue
        v[3]+=1
        v[5+min(3,len(ps)) if ps else 4]+=1
        v[9]+=len(ps)
    check(v==list(map(int,list(r.values())[2:-1])),r,v)
print('Direct signed counts and tail bins passed')
for a,allowed in [(2,(1,4,5,8)),(4,(1,2,7,8))]:
    for u in range(-500,501):
        n=a*u**3
        A=-(n**3-n)//6
        check((local(A,2) and local(A,3))==(u==0 or u%9 in allowed),a,u)
print('Cubic families passed')
mu31=Fraction(9,14)*Fraction(9,13)*prod(Fraction(p*p-2*p-2,p*p+p+1)
    for p in range(5,32) if all(p%d for d in range(2,isqrt(p)+1)) and noncube(p))
print('Fixed cutoff 31 density',mu31,float(mu31))
with open('counts.csv') as f:
    saved=list(DictReader(f))
bykey={(int(r['X']),int(r['z'])):r for r in saved}
for r in rows:
    if int(r['X'])<=100000:
        other=bykey[int(r['X']),int(r['z'])]
        check(list(r.values())[:-1]==list(other.values())[:-1],r)
for B,full,tr in [(100,32,40),(1000,135,319),(10000,1007,3372)]:
    r=bykey[B,31]
    check((int(r['full']),int(r['accepted']))==(full,tr),B)
for r in saved:
    B,c,a,b,ab,t,f,g,u,v,w,S=map(int,list(r.values())[:-1])
    check(f+u+v+w==t and S>=u+2*v+3*w and g+3<=f<=t<=ab<=min(a,b)<=2*B+1,r)
    if c==B+2:
        check(any(x==B and y**9<=B**4<(y+1)**9 for x,y in bykey),B)
    if c==B+2: check(t==f and S==0,r)
    if c==31: check(abs(float(r['haar'])-float(mu31))<1e-14,r)
print('Saved counts, six reference totals and consistency checks passed')
