"""Certify that the marked point Q of the fixed nonic is not in 3J(Q_5).

Run beside verify_nonic_positive_rank.py. All jets are Hasse expansions
in two local parameters. No formal differentiation divides by 5.
"""
from collections import Counter
from itertools import combinations, product

import numpy as np
import sympy as sp

from verify_nonic_positive_rank import (
    B, N, e, f, u, z, equations, etale, eval_polys, ideal_rows, jet_block,
    matrix, mons, poly_coefficients, rr_mod, variables,
)


def marked_system(fs,p):
    pts=[]
    for i in range(6):
     pts.extend([[0]*i+[1]+list(v) for v in product(range(p), repeat=5-i)])
    P=np.array(pts)
    for g in fs:
     P=P[eval_polys([(m,int(c)%p) for m,c in g.terms()],P,p)==0]
    assert len(P)==51 and sum(P[:,0]==0)==8
    assert all(eval_polys([(m,int(c)%p) for m,c in matrix.det().as_poly(*variables).terms()],P,p))
    mul,pt=etale(p);cols=mons(5,8)
    eq=poly_coefficients(fs,cols,p)
    ideal=ideal_rows(fs,cols,p); _,piv=rr_mod(ideal,p);pivset=set(piv);free=np.array([i for i in range(len(cols)) if i not in pivset])
    assert len(free)==594
    vals={};one=np.eye(9,dtype=np.int64)[0]
    for m in sorted(cols,key=sum):
     ix=next((k for k,x in enumerate(m) if x),None)
     if ix is None:vals[m]=one
     else:
      a=list(m);a[ix]-=1;vals[m]=vals[tuple(a)]@(pt[ix]@mul)%p
    marks=jet_block(mons(5,4),cols,np.array([vals[m] for m in cols]),mul,eq,2,p)[:,free]
    R, piv=rr_mod(marks,p); assert len(piv)==558
    pivset=set(piv);rem=np.array([i for i in range(len(free)) if i not in pivset])
    O=np.zeros((len(cols),len(rem)),dtype=np.int64);O[free[rem]]=np.eye(len(rem),dtype=np.int64);O[free[piv]]=-R[:,rem]%p
    return P,O


def center_rank(fs, O, pts, p):
    powers=sorted(mons(2,7),key=lambda m:(sum(m),m))
    ind={m:i for i,m in enumerate(powers)}
    pairs=[(a,b,ind[(i+k,j+l)]) for a,(i,j) in enumerate(powers) for b,(k,l) in enumerate(powers) if i+j+k+l<=7]
    i1,i2,oo=np.array(pairs).T
    def mul(a,b):
        return np.bincount(oo,weights=(a[i1]*b[i2])%p,minlength=36).astype(np.int64)%p
    one=np.zeros(36,dtype=np.int64);one[0]=1
    fmons=sorted({m for g in fs for m,c in g.terms()})
    coeff=np.array([[int(g.coeff_monomial(m))%p for m in fmons] for g in fs])
    homogeneous=[(8-sum(m),*m) for m in mons(5,8)]
    def monomials(coords, degrees):
        cache={(0,)*6:one}
        def val(m):
            if m not in cache:
                i=next(j for j,a in enumerate(m) if a)
                prev=list(m);prev[i]-=1
                cache[m]=mul(val(tuple(prev)),coords[i])
            return cache[m]
        return np.array([val(m) for m in degrees])
    jacforms=[[(m,int(c)%p) for m,c in g.diff(v).terms()] for g in fs for v in variables]
    Js=np.array([eval_polys(terms,pts,p) for terms in jacforms]).T.reshape(-1,3,6)
    ranks=[]
    for P,J in zip(pts,Js):
        fixed=next(i for i,n in enumerate(P) if n)
        cand=[i for i in range(6) if i!=fixed]
        piv=next(ids for ids in combinations(cand,3) if int(sp.Matrix(J[:,ids]).det())%p)
        inv=np.array(sp.Matrix(J[:,piv]).inv_mod(p)).astype(int)
        free=[i for i in cand if i not in piv]
        coords=np.array([v*one for v in P])
        coords[free[0],ind[(1,0)]]=1
        coords[free[1],ind[(0,1)]]=1
        for deg in range(1,8):
            idx=[i for i,m in enumerate(powers) if sum(m)==deg]
            errors=coeff@monomials(coords,fmons)[:,idx]%p
            coords[np.ix_(piv,idx)]=-inv@errors%p
        assert not np.any(coeff@monomials(coords,fmons)%p)
        jet=monomials(coords,homogeneous).T@O%p
        ranks.append(len(rr_mod(jet,p)[1]))
    return ranks


def counts(p):
    from verify_nonic_prym import SEXTIC
    nonsq=next(a for a in range(1,p) if pow(a,(p-1)//2,p)==p-1)
    square={a*a%p for a in range(1,p)}
    char=np.array([0]+[1 if a in square else -1 for a in range(1,p)])
    a=np.repeat(np.arange(p),p);b=np.tile(np.arange(p),p)
    r=np.zeros(p*p,dtype=int);s=r.copy()
    for c in SEXTIC:
        r,s=(a*r+nonsq*b*s+c%p)%p,(a*s+b*r)%p
    return p+1+sum(char[r[::p]])+char[SEXTIC[0]%p],p*p+2+sum(char[(r*r-nonsq*s*s)%p])


def check_three_adic_inputs():
    from math import comb
    from verify_nonic_prym import SEXTIC
    x=sp.Symbol("x")
    for p,target in [(7,(12,64)), (31,(42,978))]:
        sextic=sp.Poly.from_list(SEXTIC,x,modulus=p)
        assert sextic.degree()==6 and sextic.is_sqf
        n1,n2=counts(p)
        assert (n1,n2)==target
        a=int(n1-p-1)
        b=int((a*a+n2-p*p-1)//2)
        poly=sp.Poly(x**4+a*x**3+b*x*x+p*a*x+p*p,x,modulus=3)
        if p==7:
            assert poly==sp.Poly((x+1)**4,x,modulus=3)
        else:
            assert poly==sp.Poly(sum(x**k for k in range(5)),x,modulus=3) and poly.is_irreducible
    mark=sp.Poly(B.subs({u:1,e:z,f:2*(N-1)-(N-2)*z**3}),z,modulus=31)
    assert sorted((g.degree(),e0) for g,e0 in mark.factor_list()[1])==[(1,1),(1,1),(1,1),(6,1)]
    assert int(sp.prod(3**4-3**i for i in range(4))) % 7
    assert min(comb(9,i) for i in range(1,9))==9
    a,b=counts(43)
    assert (a,b)==(46,1800) and 1+43**2+44*(a-44)+((a-44)**2+b-43**2-1)//2==1915
    assert [pow(t,14,43) for t in (1,13,31)]==[1,6,36]
    assert 3**4==81 and 9*3**8==59049
    print('Frobenius at 7 supplies central -I; at 31 it has order five on J[3] and odd mark sign.')


if __name__ == "__main__":
    check_three_adic_inputs()
    p=5
    mark=sp.Poly(B.subs({u:1,e:z,f:2*(N-1)-(N-2)*z**3}),z,modulus=p)
    assert mark.is_irreducible and mark.degree()==9
    fs=equations()
    centers,octics=marked_system(fs,p)
    ranks=Counter(center_rank(fs,octics,centers,p))
    assert ranks=={35:51}
    print('At 5 all 51 projective centers are ordinary. Marked octic space dimension 36.')
    print('All 51 central jet ranks are 35. No 6-division center lifts, so Q is not in 3J(Q_5).')
