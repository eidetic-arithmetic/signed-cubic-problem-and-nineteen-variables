"""Finite checks for Section 11, including the closed carry endpoint."""
from itertools import groupby

def runs(x, p):
    ds = []
    x = abs(x)
    while x:
        x, digit = divmod(x, p)
        ds.append(digit)
    return len(ds), max((len(list(g)) for d, g in groupby(ds)
                         if d in (0, p-1)), default=0)

def passes(x, p, L, g):
    for m in range(g, L+1):
        unit, bound = p**m, p**(m-g)
        for q in (x//unit, x//unit+1):
            t = q*unit
            if t*x>0 and -bound <= abs(x)-abs(t) < bound:
                return True
    return False

cases=0
for p in (2,3,5,7):
    for x in range(-8192,8193):
        if abs(x)<2:
            continue
        L, r = runs(x,p)
        for g in range(1,L+1):
            assert passes(x,p,L,g) == (r>=g), (p,x,L,g,r)
            cases+=1
    for j in range(1,32):
        assert passes(p**j-1,p,j,j)
        assert not passes(p**j,p,j+1,j+1)
print(cases, "signed digit tests agree, including both ends of each block.")

# T(s)=(s^2-2)^4 has a 7-adic root of multiplicity four.
# X=T+s has D=8 and e=1. Check the predicted slope 3/8 with slack.
p=7
root=3
for j in range(1,65):
    s=p**j+root
    t=(s*s-2)**4
    assert t % (p**(4*j)) == 0
    L,r=runs(t+s,p)
    assert r>=3*j-1
    assert 8*j<=L<=8*j+4
    root=next(root+i*p**j for i in range(p)
              if ((root+i*p**j)**2-2)%p**(j+1)==0)
print("64 lifts of a nonrational 7-adic root verified at slope 3/8.")

# Uniqueness in the proof uses descent. These small boxes check the
# congruence selection, the sign of the mixed term and digit normalization.
from itertools import product
for L in range(2,65):
    a = int(("10"*L)[:L], 2)
    assert runs(a,2)==(L,1)
    hits=[]
    for i,j,k in product(range(-3,4),repeat=3):
        x,y,z=a+i,a+j,a+k
        u,v,w=1+3*(x-a),3*(y-a),3*(z-a)
        if u*u+v*v+w*w-4*u*v*w==1:
            hits.append((x,y,z))
    assert hits==[(a,a,a)]
print("63 translated singleton boxes and alternating expansions checked.")
