"""Test divisibility of marked section differences on a smooth angular curve."""
from itertools import combinations, product
from math import comb

import numpy as np
import sympy as sp

from verify_nonic_kummer_translations import kernel, normalize
from verify_nonic_positive_rank import B,N,e,f,u,z, equations, variables, rr_mod

def homogeneous(n,d):
    if n==1:
        yield (d,)
    else:
        for j in range(d+1):
            for rest in homogeneous(n-1,d-j):
                yield (j,*rest)

def angular(p, anchor_index=0):
    parameter=2*(N-1)-(N-2)*z**3
    m=sp.Poly(B.subs({u:1,e:z,f:parameter}),z,modulus=p)
    roots=[a for a in range(p) if int(m.eval(a))%p==0]
    assert len(roots)>=3 and m.is_sqf
    def mark(a):
        b=int(parameter.subs(z,a))%p
        return np.array([1,a*a%p,b*b%p,a,b,a*b%p],dtype=np.int64)
    roots=roots[anchor_index:]+roots[:anchor_index]
    anchor=roots[0];r=mark(anchor)
    vs=sp.symbols("v0:5");t=sp.Symbol("t")
    at=dict(zip(variables,[1,*[int(r[i+1])+t*v for i,v in enumerate(vs)]]))
    quadrics=[sp.Poly(sp.Poly(g.as_expr().subs(at),t).nth(2),*vs,modulus=p) for g in equations()]
    pairs=list(combinations(range(5),2))+[(i,i) for i in range(5)]
    coeff=np.array([[int(g.coeff_monomial(vs[i]*vs[j]))%p for i,j in pairs] for g in quadrics])
    pts=np.array([[0]*c+[1]+list(row) for c in range(5) for row in product(range(p),repeat=4-c)],dtype=np.int64)
    pts=pts[np.all(np.array([pts[:,i]*pts[:,j]%p for i,j in pairs]).T@coeff.T%p==0,axis=1)]
    a,b=map(int,r[3:5])
    def proj(V):
        y,z,h,j,k=V
        return normalize(np.array([y-2*a*h,z-2*b*j,k-a*j-b*h])%p,p)
    def pair(v):
        l=normalize((mark(v)-r)[1:]%p,p)
        mates=[tuple(row) for row in pts if proj(row)==proj(l) and tuple(row)!=l]
        assert len(mates)==1
        return l,mates[0]
    li,qi=pair(roots[1]);lj,qj=pair(roots[2])
    return vs,quadrics,coeff,pairs,(li,qj),(lj,qi),pts

def smooth_angular(vs,quad,p):
    # On the affine cone a singular projective point would annihilate
    # the quadrics and all ten maximal Jacobian minors.
    J=sp.Matrix([[q.as_expr().diff(v) for v in vs] for q in quad])
    polys=quad+[sp.Poly(J[:,a].det(),*vs,modulus=p) for a in combinations(range(5),3)]
    for degree in range(3,9):
        mons=list(homogeneous(5,degree)); idx={m:i for i,m in enumerate(mons)}
        rows=[]
        for q in polys:
            if q.is_zero or q.total_degree()>degree:continue
            for shift in homogeneous(5,degree-q.total_degree()):
                row=np.zeros(len(mons),dtype=np.int64)
                for exp,c in q.terms():
                    row[idx[tuple(a+b for a,b in zip(exp,shift))]]=int(c)%p
                rows.append(row)
        if len(rows)>=len(mons) and len(rr_mod(np.array(rows),p)[1])==len(mons):
            return degree
    raise ValueError("Smoothness was not certified")

def canonical_monomials(vs,quad,d,p):
    # Find two coordinate parameters with a zero-dimensional complete
    # intersection after quotient; their Artinian quotient gives free generators.
    for active in combinations(range(5),3):
        pars=[i for i in range(5) if i not in active]
        gens=[vs[i] for i in active]
        basis=[]
        for deg in range(5):
            mons=list(homogeneous(3,deg));idx={m:i for i,m in enumerate(mons)}
            rows=[]
            for q in quad:
                for shift in homogeneous(3,deg-2) if deg>=2 else []:
                    row=np.zeros(len(mons),dtype=int)
                    for m,c in q.terms():
                        if any(m[i] for i in pars):continue
                        key=tuple(m[i]+shift[j] for j,i in enumerate(active))
                        row[idx[key]]=int(c)%p
                    rows.append(row)
            piv=rr_mod(np.array(rows),p)[1] if rows else []
            basis.extend((deg,tuple(m)) for i,m in enumerate(mons) if i not in piv)
        if len(basis)!=8:continue
        degrees=[]
        for deg,m in basis:
            for j in range(d-deg+1):
                coord=[0]*5
                coord[pars[0]],coord[pars[1]]=j,d-deg-j
                for i,k in zip(active,m):coord[i]=k
                degrees.append(tuple(coord))
        assert len(degrees)==8*d-4
        return degrees
    raise ValueError('No coordinate Noether normalization')

def series_at(P,coeff,pairs,mons,length,p):
    P=np.array(P,dtype=np.int64);fixed=next(i for i,v in enumerate(P) if v)
    J=np.zeros((3,5),dtype=np.int64)
    for w,(i,j) in zip(coeff.T,pairs):
        J[:,i]+=w*P[j];J[:,j]+=w*P[i]
    dep=next(c for c in combinations([i for i in range(5) if i!=fixed],3) if int(sp.Matrix(J[:,c]).det())%p)
    free=next(i for i in range(5) if i not in dep and i!=fixed)
    inv=np.array(sp.Matrix(J[:,dep]).inv_mod(p)).astype(int)
    A=np.zeros((5,length),dtype=np.int64);A[:,0]=P;A[free,1]=1
    for n in range(1,length):
        # Set unknown coefficients at degree n to zero before lifting.
        vals=[A[i,:n+1]@A[j,n::-1] for i,j in pairs]
        A[list(dep),n]=-inv@(coeff@vals%p)%p
    full=np.array([np.convolve(A[i],A[j])[:length] for i,j in pairs])
    assert not np.any(coeff@full%p)
    cache={(0,)*5:np.eye(1,length,dtype=np.int64)[0]}
    def val(m):
        if m not in cache:
            i=next(j for j,n in enumerate(m) if n)
            prev=list(m);prev[i]-=1
            cache[m]=np.convolve(val(tuple(prev)),A[i])[:length]%p
        return cache[m]
    return np.array([val(m) for m in mons]).T

def check(p=19,order=109,anchor_index=0):
    vs,quad,coeff,pairs,plus,minus,pts=angular(p,anchor_index)
    deg=smooth_angular(vs,quad,p)
    d=(2*order+10+7)//8
    mons=canonical_monomials(vs,quad,d,p)
    spaces=[]
    for points in (plus,minus):
        jets=np.vstack([series_at(P,coeff,pairs,mons,order,p) for P in points])
        spaces.append(kernel(jets,p))
    A,G=spaces
    assert A.shape[1]==G.shape[1]==8*d-2*order-4
    test=next(tuple(a) for a in pts if tuple(a) not in (*plus,*minus))
    E=series_at(test,coeff,pairs,mons,16*d+1,p)
    assert len(rr_mod(E,p)[1])==len(mons)
    A=E@A%p;G=E@G%p
    def times(f,S):
        return np.array([np.convolve(f,g)[:len(E)]%p for g in S.T]).T
    H=times(A[:,0],E)
    # The annihilator is computed over the prime field in the jet space
    # which is faithful for all sections of 2d times the canonical class.
    annihilator=kernel(H.T,p).T
    constraints=np.vstack([annihilator@times(f,G)%p for f in A.T])
    dim=kernel(constraints,p).shape[1]
    print(p,'angular smoothness degree',deg,'signed pairs',plus,minus,'order tested',order,'kernel',dim,flush=True)
    return dim

def column_basis(M,p):
    return M[:,rr_mod(M,p)[1]]

def jets_product(a,b,p):
    return np.array([np.convolve(a,col)[:len(a)]%p for col in b.T]).T

def restrict_space(W,by,target_dim,p):
    for condition in by:
        W=W@kernel(condition(W),p)%p
        if W.shape[1]==target_dim:
            break
    assert W.shape[1]==target_dim,(W.shape,target_dim)
    return W

def addflip(A,B,V,p):
    # W_D=H^0(3D0-D), D0=2K. Work in a common field of truncated
    # local series, long enough for degrees through 9D0.
    W=column_basis(np.column_stack([jets_product(f,B,p) for f in A.T]),p)
    assert W.shape[1]==60  # RR for 6D0-D-E, by normal multiplication
    perp=kernel(W.T,p).T
    def condition(u):
        return lambda X:perp@jets_product(u,X,p)%p
    space=restrict_space(V[3],(condition(u) for u in V[3].T),12,p)
    f=space[:,0]; H=jets_product(f,V[6],p)
    perp=kernel(H.T,p).T
    return restrict_space(V[3],(condition(u) for u in W.T),28,p)

def norm_pair_test(p,order):
    # Label z=a+bt in F_p[t]/(t^2-s), encoded by pair (a,b).
    s=next(j for j in range(2,p) if pow(j,(p-1)//2,p)==p-1)
    def num(a,b=0):return np.array([a%p,b%p],dtype=int)
    def mul(x,y):
        a,b=x;c,d=y
        return num(a*c+s*b*d,a*d+b*c)
    def power(x,n):
        result=num(1)
        while n:
            if n%2:result=mul(result,x)
            x=mul(x,x);n//=2
        return result
    parameter=2*(N-1)-(N-2)*z**3
    label=sp.Poly(B.subs({u:1,e:z,f:parameter}),z,modulus=p)
    fac=label.factor_list()[1]
    assert label.degree()==9 and label.is_sqf
    def ext_root(g):
        for c,d in product(range(p),range(p)):
            a=num(c,d);out=num(0)
            for coef in g.all_coeffs():out=(mul(out,a)+num(int(coef)))%p
            if not any(out):return a
    fixed=[int(ext_root(g)[0]) for g,_ in fac if g.degree()==1]
    alpha=fixed[0];beta=int(parameter.subs(z,alpha))%p
    r=np.array([1,alpha**2,beta**2,alpha,beta,alpha*beta])%p
    vs=sp.symbols('v0:5');tau=sp.Symbol('t')
    at=dict(zip(variables,[1,*[int(r[i+1])+tau*v for i,v in enumerate(vs)]]))
    qs=[sp.Poly(sp.Poly(g.as_expr().subs(at),tau).nth(2),*vs,modulus=p) for g in equations()]
    pairs=list(combinations(range(5),2))+[(i,i) for i in range(5)]
    coeff=np.array([[int(g.coeff_monomial(vs[i]*vs[j]))%p for i,j in pairs] for g in qs])
    smooth=smooth_angular(vs,qs,p)
    from verify_nonic_identity_directions import A, B as pencil_B
    atmark={u:1,e:alpha,f:beta}
    L=sp.Matrix([[q.diff(v).subs(atmark)/3 for v in (e,f)] for q in (A,pencil_B)])
    M=sp.Matrix([[q.diff(e,2).subs(atmark)/6,q.diff(f,2).subs(atmark)/6,
                  q.diff(e,f).subs(atmark)/3] for q in (A,pencil_B)])
    def modrat(x):
        numer,denom=sp.fraction(x)
        return int(numer)*pow(int(denom),-1,p)%p
    flip=np.array((L.inv()*M).applyfunc(modrat)).astype(int)
    def angular_pair(a):
        b=(num(2*(N-1))-(N-2)*power(a,3))%p
        line=(np.array([power(a,2),power(b,2),a,b,mul(a,b)])-np.array([num(v) for v in r[1:]]))%p
        y0,z0,h,j,k=line
        U=np.array([y0-2*alpha*h,z0-2*beta*j,k-alpha*j-beta*h])%p
        h1,j1=(-np.array([h,j])-flip@U)%p
        mate=np.array([U[0]+2*alpha*h1,U[1]+2*beta*j1,h1,j1,U[2]+alpha*j1+beta*h1])%p
        for P in (line,mate):
            assert not np.any(coeff@np.array([mul(P[i],P[j]) for i,j in pairs])%p)
        return line,mate
    quads=[ext_root(g) for g,_ in fac if g.degree()==2]
    if len(quads)>=2:
        xi,eta=quads[:2]
        wi,wj=1,1
    else:
        xi,eta=quads[0],num(fixed[1]);wi,wj=1,2
    li,qi=angular_pair(xi);lj,qj=angular_pair(eta)
    # 2 * rational-site contributions need a length-two jet.
    plus=[(li,wi),(qj,wj)];minus=[(qi,wi),(lj,wj)]
    def rational(P):
        i=next(j for j,x in enumerate(P) if any(x))
        T=np.array([mul(x,power(P[i],p*p-2)) for x in P])
        assert not any(T[:,1])
        return tuple(map(int,T[:,0]))
    forbidden={rational(P) for P,_ in plus+minus if all(not any(x[1:]) for x in P)}
    # Supply one rational padding/evaluation point, outside the tested divisors.
    R=None
    for a0 in range(p):
        trial=np.array([[1,a0,*q] for q in product(range(p),repeat=3)],dtype=int)
        ok=trial[~np.any(np.array([trial[:,i]*trial[:,j]%p for i,j in pairs]).T@coeff.T%p,axis=1)]
        R=next((tuple(row) for row in ok if tuple(row) not in forbidden),None)
        if R is not None:break
    assert R is not None and R[0]==1
    V={}
    for n in (2,3,6):
        mon=canonical_monomials(vs,qs,2*n,p)
        V[n]=series_at(R,coeff,pairs,mon,145,p)
    mon=canonical_monomials(vs,qs,6,p)
    def init(sites):
        rows=[V[3][:12]]
        for P,mult in sites:
            if mult==2:
                rows.append(series_at(rational(P),coeff,pairs,mon,2,p))
            else:
                vals=[]
                for exps in mon:
                    a=num(1)
                    for x,k in zip(P,exps):a=mul(a,power(x,k))
                    vals.append(a)
                rows.append(np.array(vals).T)
        W=V[3]@kernel(np.vstack(rows),p)%p
        assert W.shape[1]==28
        return W
    W1,W2=init(plus),init(minus)
    def scale(W):
        R0=V[2]
        Wneg=addflip(W,V[2],V,p)
        for bit in bin(order)[2:]:
            R0=addflip(R0,R0,V,p)
            if bit=='1':R0=addflip(R0,Wneg,V,p)
            else:R0=addflip(R0,V[2],V,p)
        return R0
    lhs,rhs=scale(W1),scale(W2)
    union=len(rr_mod(np.column_stack([lhs,rhs]),p)[1])
    # Different effective representatives may be linearly equivalent.
    # With h in W_D, this kernel computes H^0(D-E) (degree zero).
    H=jets_product(lhs[:,0],V[3],p)
    left=kernel(H.T,p).T
    constraints=np.vstack([left@jets_product(f,rhs,p)%p for f in lhs.T])
    final=kernel(constraints,p).shape[1]
    print(p,'angular smoothness',smooth,'rational and quadratic labels',fixed,quads,
          'tested multiple',order,'union rank',union,'class kernel',final,flush=True)
    assert final in (0,1)
    return final==0

if __name__=='__main__':
    from verify_nonic_ninth_descent import counts
    from verify_nonic_prym import SEXTIC
    for prime,expected in ((19,327),(29,654),(47,2184)):
        sextic=sp.Poly.from_list(SEXTIC,z,modulus=prime)
        assert sextic.degree()==6 and sextic.is_sqf
        c1,c2=map(int,counts(prime))
        assert (c1*c1+c2)//2-prime==expected
    assert all(check(anchor_index=i)==1 for i in range(3))
    for p,order in ((29,218),(47,728)):
        assert norm_pair_test(p,order)
        assert not norm_pair_test(p,3*order)
