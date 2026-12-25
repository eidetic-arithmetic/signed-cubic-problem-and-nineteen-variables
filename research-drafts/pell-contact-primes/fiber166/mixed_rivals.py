"""Construct incompatible determinant records at any prescribed modulus."""
from math import gcd
from sympy import factorint, sqrt_mod, gcdex, Matrix, symbols, cancel, expand
from sympy.ntheory.modular import crt

def local(p, e):
    # Preserve e digits of the columns after division by 138D.
    prec=e+10
    M=p**prec
    if p==2:
        x,y,z=2,2,int(sqrt_mod(-7,M))
        v=(2,-1)
        W=(int(sqrt_mod(-207,M)),2)
    else:
        x=4 if p==53 else 1
        v=(2 if p==53 else 1,0)
        i=next(i for i in range(p) if (x**3-2-(3*x-1)*i*i)%p and
               sqrt_mod((x**3-2-(3*x-1)*i*i)*pow(x,-1,p),p) is not None) if p!=3 else None
        if p==3:
            y,z=int(sqrt_mod(-pow(2,-1,M),M)),0
        else:
            y=i
            z=int(sqrt_mod((x**3-2-(3*x-1)*i*i)*pow(x,-1,M),M))
        j=next((j for j in range(p) if (3*x-1-53*j*j)%p and
               sqrt_mod(3*x-1-53*j*j,p) is not None),None)
        if j is None:
            W=(0,int(sqrt_mod((3*x-1)*pow(53,-1,M),M)))
        else:
            W=(int(sqrt_mod(3*x-1-53*j*j,M)),j)
    a=v[1]
    n=5*a-v[0]
    for sign in [1,-1]:
        i,j=sign*W[0],sign*W[1]
        m=-j
        c=i+4*j
        D=69*a-15*n-69*m-4*c
        if D%p**5:
            break
    assert D%p**5 and (3*x-1-i*i-53*j*j)%M==0
    v=0
    while (138*D)%p**(v+1)==0:
        v+=1
    return (p**(e+v), D,n,c), (p**e,y,3*z)

def combine(rows):
    return [int(crt([r[0] for r in rows], col)[0]) for col in list(zip(*rows))[1:]]

def family(N):
    assert N>=1
    N=12*int(N)
    records=[local(int(p),int(e)) for p,e in factorint(2*3*5*23*53*N).items()]
    rows=[r for r,_ in records]
    D,n,c=combine(rows)
    assert D
    for p,e in factorint(D).items():
        p,e=int(p),int(e)
        if (138*53*5*N)%p==0:
            continue
        j,i=next((j,int(i)) for j in range(1,p) for i in
                 sqrt_mod((-69-53*j*j)*pow(18,-1,p**e),p**e,all_roots=True) if i%p)
        rows.append((p**e,D,i,j))
    _,n,c=combine(rows)
    modulus=1
    for row in rows:
        modulus*=row[0]
    c=c or modulus
    # Protect primitivity at any remaining prime dividing c or the constant term.
    def away(a,b):
        while gcd(a,b)>1:
            a//=gcd(a,b)
        return a
    rest=away(c*(D*D+53*c*c+69),modulus)
    bad=away(rest,87-D*D)
    other=rest//bad
    n=int(crt([modulus,bad,other],[n,1,2])[0])
    modulus*=rest
    yy,zz=combine([r for _,r in records])
    t=symbols('t')
    n=n+modulus*t
    E=(18*n*n+53*c*c+69)/D
    a=cancel((E+D+30*n)/138)
    m=cancel((E-D-8*c)/138)
    def frame(v,H,target):
        # Bezout in Q[t], shift to an integral completion at 0,
        # then refine to an arithmetic progression.
        f,g,h=gcdex(v[0],v[1],t)
        assert h==1
        b=Matrix([-g,f])
        x,y=map(int,v.subs(t,0))
        assert gcd(x,y)==1
        S=pow(x,-1,abs(y)) if abs(y)>1 else 0
        T=(x*S-1)//y
        lam=(T-b[0].subs(t,0))/x if x else (S-b[1].subs(t,0))/y
        b=(b+lam*v).applyfunc(expand)
        norm=int((v.T*H*v)[0].subs(t,0))
        off=int((v.T*H*b)[0].subs(t,0))
        diff=target-off
        l=gcd(norm,N)
        assert diff%l==0
        shift=diff//l*pow(norm//l,-1,N)%N
        return Matrix.hstack(v,b+shift*v)
    A=Matrix.diag(1,-2)
    B=Matrix.diag(1,53)
    g=frame(Matrix([5*a-n,a]),A,yy)
    h=frame(Matrix([4*m+c,-m]),B,zz)
    scale=N
    for item in [*g,*h]:
        for coeff in item.as_poly(t).all_coeffs():
            scale*=int(coeff.q)
    g,h=[F.subs(t,scale*t).applyfunc(expand) for F in (g,h)]
    assert all(e.as_poly(t).domain.is_ZZ for e in [*g,*h])
    assert expand(g.det())==expand(h.det())==1
    J=(h.T*B*h).applyfunc(expand)
    for shift in [0,1,2]:
        G=g*Matrix([[1,N*shift],[0,1]])
        I=(G.T*A*G).applyfunc(expand)
        gap=expand(J[1,1]-3*I[0,0]-1+9*I[1,1])
        if gap.coeff(t,4):
            break
    assert gap.coeff(t,4)
    assert expand(J[0,0]-3*I[0,0]+1)==0
    assert all(x%N==0 for x in gap.as_poly(t).all_coeffs())
    assert all(x%3==0 for x in J[0,1].as_poly(t).all_coeffs())
    return G,h,gap

if __name__=='__main__':
    for modulus in [1,8,9,25,7*11*53,2**6*3**4*5*23]:
        g,h,gap=family(modulus)
        print("N =",modulus,"two unimodular frames, exact first diagonal, defect degree",gap.as_poly().degree())
