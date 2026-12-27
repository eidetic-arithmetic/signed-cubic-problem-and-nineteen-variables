"""Recover two translated Kummer maps from local octic jets. Run beside the nonic verifiers."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, lcm, prod
from itertools import product
from fractions import Fraction
from verify_nonic_ninth_descent import counts
from verify_nonic_prym import SEXTIC

import numpy as np
import sympy as sp

from verify_nonic_positive_rank import (
    enumerate_points, equations, etale, eval_polys, ideal_rows, jet_block, matrix,
    mons, poly_coefficients, rr_mod, variables,
)

def kernel(a,p):
    red,piv=rr_mod(a,p)
    free=[i for i in range(a.shape[1]) if i not in set(piv)]
    out=np.zeros((a.shape[1],len(free)),dtype=np.int64)
    out[free]=np.eye(len(free),dtype=np.int64)
    out[piv]=-red[:,free]%p
    assert not np.any(a@out%p)
    return out

def octics(fs,p):
    cols=mons(5,8)
    eq=poly_coefficients(fs,cols,p)
    _,piv=rr_mod(ideal_rows(fs,cols,p),p)
    pivset=set(piv)
    free=[i for i in range(len(cols)) if i not in pivset]
    assert len(free)==594
    mul,pt=etale(p)
    vals={}
    for m in sorted(cols,key=sum):
        j=next((i for i,v in enumerate(m) if v),None)
        if j is None:
            vals[m]=np.eye(9,dtype=np.int64)[0]
        else:
            prev=list(m);prev[j]-=1
            vals[m]=vals[tuple(prev)]@(pt[j]@mul)%p
    marked=jet_block(mons(5,4),cols,np.array([vals[m] for m in cols]),mul,eq,2,p)[:,free]
    ker=kernel(marked,p)
    assert ker.shape==(594,36)
    out=np.zeros((len(cols),36),dtype=np.int64)
    out[free]=ker
    return out,[(8-sum(m),*m) for m in cols]

def formal_matrix(fs,center,homogeneous,degree,p):
    powers=[(k-j,j) for k in range(degree+1) for j in range(k+1)]
    index={m:i for i,m in enumerate(powers)}
    a,b,c=np.array([(a,b,index[(i+k,j+l)]) for a,(i,j) in enumerate(powers)
                    for b,(k,l) in enumerate(powers) if i+j+k+l<=degree]).T
    dim=len(powers)
    def mul(x,y):
        return np.bincount(c,weights=x[a]*y[b]%p,minlength=dim).astype(np.int64)%p
    one=np.zeros(dim,dtype=np.int64);one[0]=1
    def mons_at(coords, exps):
        cache={(0,)*6:one}
        def val(m):
            if m not in cache:
                j=next(i for i,e in enumerate(m) if e)
                prev=list(m);prev[j]-=1
                cache[m]=mul(val(tuple(prev)),coords[j])
            return cache[m]
        return np.array([val(m) for m in exps])
    smons=sorted(set(m for f in fs for m,_ in f.terms()))
    coeff=np.array([[int(f.coeff_monomial(m))%p for m in smons] for f in fs])
    c0=next(i for i,x in enumerate(center) if x)
    at=dict(zip(variables,map(int,center)))
    jac=sp.Matrix([[f.as_expr().diff(x).subs(at)%p for x in variables] for f in fs])
    deps=next(c for c in combinations([i for i in range(6) if i!=c0],3) if int(jac[:,c].det())%p)
    free=[i for i in range(6) if i not in deps and i!=c0]
    inv=np.array(jac[:,deps].inv_mod(p)).astype(int)
    coords=np.array([v*one for v in center])
    coords[free[0],1]=coords[free[1],2]=1
    for n in range(1,degree+1):
        sl=slice(n*(n+1)//2,(n+1)*(n+2)//2)
        err=coeff@mons_at(coords,smons)[:,sl]%p
        coords[np.ix_(deps,range(sl.start,sl.stop))]=-inv@err%p
    assert not np.any(coeff@mons_at(coords,smons)%p)
    return mons_at(coords,homogeneous).T

def homogeneous_piece(v,d):
    return v[d*(d+1)//2:(d+1)*(d+2)//2]

def binary_product(a,b):
    return np.convolve(a,b)

def component_jet(s,p):
    """Factor the order-eight initial term, then lift its sextic factor two orders."""
    x=sp.Symbol('t')
    piece=homogeneous_piece(s,8)
    poly=sp.Poly.from_list(list(map(int,piece[::-1])),x,modulus=p)
    factors=poly.factor_list()[1]
    assert all(e==1 for _,e in factors)
    sextic=next(f for f,_ in factors if f.degree()==6)
    c=np.array([int(sextic.nth(i))%p for i in range(7)])
    rest=poly.exquo(sextic)
    b=np.array([int(rest.nth(i))%p for i in range(3)])
    assert np.array_equal(np.convolve(c,b)%p,piece)
    assert poly.degree()>=7   # at most a simple root at infinity
    C=[c];B=[b]
    for n in (1,2):
        target=homogeneous_piece(s,8+n).copy()
        for i in range(1,n):
            target-=np.convolve(C[i],B[n-i])
        basis=np.vstack([*[np.convolve(b,e) for e in np.eye(7+n,dtype=int)],
                         *[np.convolve(c,e) for e in np.eye(3+n,dtype=int)]]).T%p
        augmented,piv=rr_mod(np.column_stack([basis,target%p]),p)
        assert len(piv)==9+n and basis.shape[1] not in piv
        sol=np.zeros(basis.shape[1],dtype=int);sol[piv]=augmented[:,-1]
        assert not np.any((basis@sol-target)%p)
        C.append(sol[:7+n]);B.append(sol[7+n:])
    return C

def kummer_system(fs,center,hom,O,p):
    jet=formal_matrix(fs,center,hom,10,p)@O%p
    S=kernel(jet[:36],p)
    assert S.shape==(36,1)
    C=component_jet((jet@S)[:,0]%p,p)
    multiples=np.zeros((45,6),dtype=int)
    for c,(i,j) in enumerate(( (d-k,k) for d in range(3) for k in range(d+1))):
        for n in range(3-i-j):
            q=6+n+i+j
            start=q*(q+1)//2+j
            multiples[start:start+7+n,c]=C[n]
    ker=kernel(np.column_stack([jet[:45],-multiples]),p)
    assert ker.shape==(42,4) and len(rr_mod(ker[:36].T,p)[1])==4
    return O@ker[:36]%p

def values(coeff,hom,points,p):
    # Separate the six coordinate power tables, and keep all products reduced.
    out=[]
    for start in range(0,len(points),160):
        pts=points[start:start+160]
        powers=[np.array([np.ones(len(pts),dtype=np.int64)]*9) for _ in range(6)]
        exps=np.array(hom).T
        V=np.ones((len(hom),len(pts)),dtype=np.int64)
        for j in range(6):
            for n in range(1,9):
                powers[j][n]=powers[j][n-1]*pts[:,j]%p
            V=V*powers[j][exps[j]]%p
        out.append(V.T@coeff%p)
    return np.vstack(out)

def normalize(row,p):
    v=next(int(x) for x in row if x)
    return tuple(int(x)*pow(v,-1,p)%p for x in row)

def kummer_values(fs,center,hom,coeff,points,p):
    vals=values(coeff,hom,points,p)
    base=np.flatnonzero(~vals.any(axis=1))
    # At a smooth base branch every ambient derivative is the section value
    # multiplied by the same conormal, after restriction to surface tangents.
    # Batched gradients also include the cubic surface tangent equations.
    grads=np.zeros((len(base),4,6),dtype=np.int64)
    for j in range(6):
        use=np.array([i for i,m in enumerate(hom) if m[j]],dtype=int)
        exps=[]
        for i in use:
            m=list(hom[i]);m[j]-=1;exps.append(tuple(m))
        grads[:,:,j]=values(coeff[use]*np.array([hom[i][j] for i in use])[:,None]%p,
                            exps,points[base],p)
    js=np.array([eval_polys([(m,int(c)%p) for m,c in g.diff(v).terms()],points[base],p)
                 for g in fs for v in variables]).T.reshape(-1,3,6)
    for n,i in enumerate(base):
        if tuple(points[i])==tuple(center):
            lead=formal_matrix(fs,center,hom,6,p)[-7:]@coeff%p
        else:
            tangents=kernel(js[n],p)
            lead=tangents.T@grads[n].T%p
        rr,piv=rr_mod(lead,p)
        assert len(piv)==1,(p,tuple(points[i]),len(piv))
        vals[i]=rr[0]
    groups=defaultdict(list)
    for j,row in enumerate(vals):
        groups[normalize(row,p)].append(j)
    counts=Counter(map(len,groups.values()))
    print(p,'Kummer fibers',sorted(counts.items()),'base values',len(base),flush=True)
    assert counts[1]==1 and all(k in (1,2) for k in counts)
    assert len(base)==curve_counts(p)[0]+1
    dual=np.empty(len(points),dtype=int)
    for group in groups.values():
        dual[group]=group[::-1]
    return dual

def curve_counts(p):
    z=sp.Symbol("z")
    sextic=sp.Poly.from_list(SEXTIC,z,modulus=p)
    assert sextic.degree()==6 and sextic.is_irreducible
    from verify_nonic_positive_rank import B,N,e,f,u
    marks=sp.Poly(B.subs({u:1,e:z,f:2*(N-1)-(N-2)*z**3}),z,modulus=p)
    assert marks.degree()==9 and marks.is_sqf
    assert sorted(g.degree() for g,_ in marks.factor_list()[1])==([9] if p==43 else [4,5])
    return tuple(map(int,counts(p)))

def rational_model(fs,pts,p):
    n1,n2=curve_counts(p)
    assert len(pts)==(n1*n1+n2)//2-p
    assert len(set(map(tuple,pts)))==len(pts)
    def val(g,P):
        return eval_polys([(m,int(c)%p) for m,c in g.terms()],P,p)
    assert all(not np.any(val(g,pts)) for g in fs)
    assert all(val(matrix.det().as_poly(*variables),pts))
    js=np.array([val(g.diff(v),pts) for g in fs for v in variables]).T.reshape(-1,3,6)
    smooth=np.zeros(len(pts),dtype=bool)
    for a,b,c in combinations(range(6),3):
        u,v,w=js[:,:,a],js[:,:,b],js[:,:,c]
        smooth|=np.sum(u*np.cross(v,w),axis=1)%p!=0
    assert np.all(smooth)

def run(p):
    fs=equations(); O,hom=octics(fs,p)
    points=enumerate_points(fs,p)
    rational_model(fs,points,p)
    look={tuple(row):i for i,row in enumerate(points)}
    zero=(1,1,1,0,0,0)
    known={43:(1,18,11,35,8,41),163:(1,134,128,55,92,137),349:(1,317,334,259,171,227)}
    Q=known[p]
    mirrors=[]
    for center in (zero,Q):
        co=kummer_system(fs,center,hom,O,p)
        mirrors.append(kummer_values(fs,center,hom,co,points,p))
    first,second=mirrors
    assert first[look[zero]]==look[Q]
    # The mirrors are x -> Q-x and x -> -3Q-x in original coordinates.
    move=first[second]
    idx=look[zero];cycle=[]
    while not cycle or idx!=cycle[0]:
        cycle.append(idx);idx=move[idx]
        assert len(cycle)<=len(points)
    m=len(cycle);assert m%2 and cycle[pow(4,-1,m)]==look[Q]
    assert m=={43:1915,163:25505,349:26429}[p]
    idxs=np.array([cycle[n*pow(4,-1,m)%m] for n in range(m)])
    det=eval_polys([(m,int(a)%p) for m,a in matrix.det().as_poly(*variables).terms()],points[idxs],p)
    assert all(det)
    char=[pow(int(d),(p-1)//3,p) for d in det]
    half=pow(2,-1,m)
    assert int(det[half])=={43:37,163:148,349:191}[p]
    old={43:((1,20,27,34,23,6),(1,18,31,30,3,3)),163:((1,147,135,118,1,89),(1,49,95,35,109,102))}
    if p in old:
        assert tuple(points[idxs[-4]])==old[p][0] and tuple(points[idxs[21]])==old[p][1]
    print(p,'order',m,'char counts',Counter(char),'half',points[idxs[half]].tolist(),int(det[half]),char[half],flush=True)
    remaining=set(range(len(points)))
    cosets=[]
    current=look[zero]
    step=pow(8,-1,m)  # translation step is 4Q = 8b
    while remaining:
        orbit=[current]
        for _ in range(m-1):
            orbit.append(int(move[orbit[-1]]))
        assert move[orbit[-1]]==current and len(set(orbit))==m
        assert remaining.issuperset(orbit)
        remaining.difference_update(orbit)
        cosets.append(np.array(orbit)[np.arange(m)*step%m])
        if remaining:
            current=min(remaining)
    return points,cosets

def local_tests(p):
    allpoints,cosets=run(p)
    # A primitive off-diagonal direction can specialize to the diagonal
    # solution only along the image of the matrix surface tangent space.
    fs=equations(); at=dict(zip(variables,[1,1,1,0,0,0]))
    jac=sp.Matrix([[g.as_expr().diff(v).subs(at) for v in variables[1:]] for g in fs])
    a=np.array(jac).astype(object)
    linear=np.array([int(sp.Matrix(a[:,[0,1,j]]).det())%p for j in (2,3,4)])
    assert any(linear)
    def direction(row):
        return normalize(row[-3:],p) if any(row[-3:]) else None
    detpoly=matrix.det().as_poly(*variables)
    dets=eval_polys([(m,int(c)%p) for m,c in detpoly.terms()],allpoints,p)
    allowed={direction(v) for v,d in zip(allpoints,dets) if pow(int(d),(p-1)//3,p)==1}
    assert sum(not any(v[-3:]) for v in allpoints)==1
    chars=np.array([pow(int(d),(p-1)//3,p) for d in dets])
    dirs=[direction(v) for v in allpoints]
    resolved=np.array([d is not None and linear@d%p!=0 and d not in allowed for d in dirs])
    assert not np.any((chars==1)&resolved)
    result=[]
    for indices in cosets:
        candidate=chars[indices]==1
        complete=resolved[indices]
        result.append((candidate,~complete))
        print(p,'coset start',allpoints[indices[0]].tolist(),'passes',sum(candidate),
              'whole slices',sum(complete),'next',bool(candidate[1]),bool(complete[1]),flush=True)
    expected={43:[(675,836)],163:[(8563,12263)],349:[(8765,12335),(8777,12236),(8809,12257),(8834,12196),(8866,12152)]}
    assert sorted((int(sum(a)),int(sum(~b))) for a,b in result)==expected[p]
    return result

def combined(tables):
    lens=[len(a) for a in tables]
    h=lcm(*(gcd(a,b) for a,b in combinations(lens,2)))
    shared=[gcd(h,m) for m in lens]
    groups=[[int(sum(a[j::k])) for j in range(k)] for a,k in zip(tables,shared)]
    period=lcm(*lens)
    shifts=list(product(*(range(k) for k in shared[1:])))
    totals=[sum(prod(c[(r+d)%len(c)] for c,d in zip(groups,(0,*s))) for r in range(h)) for s in shifts]
    assert h*prod(m//k for m,k in zip(lens,shared))==period
    print('period',period,'counts by common residue',groups,'pass',totals[0],
          'range over translates',min(totals),max(totals),'density',float(Fraction(totals[0],period)),flush=True)
    return totals[0],period

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('p',nargs='*',type=int,default=[])
    primes=ap.parse_args().p or [43,163]
    assert all(p in (43,163,349) for p in primes)
    tables=[local_tests(p) for p in primes]
    if primes==[43,163,349]:
        primary=[a[0][0] for a in tables]
        assert [n for n in range(-26,93) if all(a[n%len(a)] for a in primary)]==[-26,-8,0,92]
    if len(tables)>1:
        for choice in product(*tables):
            for column in zip(*choice):
                combined(column)
