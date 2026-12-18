"""Exact coefficient checks and a rational-scale CM torsion recipe for odd characters."""
import argparse
import json
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

import mpmath as mp
import sympy as sp


def torsion_recipe(table, order, scale):
    """Exponent table entries give powers of zeta_order, None on nonunits."""
    N = len(table)
    if N < 3 or order < 2 or scale <= 0:
        raise ValueError("positive scale, N >= 3 and character order >= 2 required")
    if any((j is None) != (gcd(i,N)!=1) or
           (j is not None and (type(j) is not int or not 0 <= j < order))
           for i,j in enumerate(table)):
        raise ValueError("invalid residue table")
    units = [j for j in range(N) if table[j] is not None]
    if any((table[a]+table[b]-table[a*b%N])%order for a in units for b in units):
        raise ValueError("table is not multiplicative")
    if order%2 or table[-1]!=order//2:
        raise ValueError("weight-three pairing requires odd parity")
    h, ell = scale.numerator, scale.denominator
    M = lcm(N, h*N//gcd(h*N,2*ell))
    terms = [(table[j],ell*(2*a+1),h*(j+b*N))
             for j in range(1,(N+1)//2) if table[j] is not None
             for a in range(M) for b in range(2*M*ell//(h*N))]
    return {'curve':'y^2=x^3-x','real_torsion_order':2*M*ell,'M':M,
            'root_of_unity_order':order,'terms':terms}


def exact_rows(p,table):
    """Use exact field multiplication; verify every lifted inverse over Q."""
    from math import isqrt
    from functools import lru_cache
    X=p.gens[0]
    P=p.set_domain(sp.ZZ)
    one=sp.Poly(1,X,domain=sp.QQ)
    u=sp.Poly(X,X,domain=sp.QQ)
    f=u**3-u
    def mul(a,b):
        return (a*b).rem(p)

    def reconstruct(x,m):
        r,s=m,x%m
        t,h=0,1
        bound=isqrt(m//2)
        while s>bound:
            q=r//s
            r,s=s,r-q*s
            t,h=h,t-q*h
        if h and abs(h)<=bound and gcd(s,h)==1:
            return sp.Rational(s,h)

    @lru_cache(None)
    def inverse(a):
        den,A=a.clear_denoms(convert=True)
        prime=65537
        while True:
            try:
                approx=A.set_modulus(prime).invert(P.set_modulus(prime)).set_domain(sp.ZZ)
                break
            except sp.polys.polyerrors.NotInvertible:
                prime=int(sp.nextprime(prime))
        modulus=prime
        while True:
            vals=[reconstruct(int(e),modulus) for e in approx.all_coeffs()]
            if None not in vals:
                test=sp.Poly.from_list(vals,X,domain=sp.QQ).mul_ground(den)
                if mul(a,test)==one:
                    return test
            modulus*=modulus
            approx=(approx*(2-(A*approx).rem(P))).rem(P).trunc(modulus)

    pts={1:(u,one)}
    for j in range(2,12):
        x,v=pts[j-1]
        slope=(mul(3*u*u-1,inverse(2*f)) if j==2 else mul(v-one,inverse(x-u)))
        b=mul(f,mul(slope,slope))-x-u
        pts[j]=(b,mul(slope,u-b)-one)
    assert pts[11]==(one,0*one)

    def point(j):
        if j<=11:
            return pts[j]
        x,v=pts[22-j]
        return x,-v

    for scale in (1,2):
        recipe=torsion_recipe(table,2,Fraction(scale))
        total=one*0
        for sign,j,k in recipe['terms']:
            x,w=point(j)
            b,v=point(k)
            recip=inverse(x+b)
            ratio=mul(b-2*x,recip)+mul(mul(f,3*mul(w,w)-mul(v,v)),mul(recip,mul(recip,recip)))
            total+=(-1)**sign*mul(v,ratio)
        yield total


def check_packet(path):
    data = json.loads(path.read_text())
    X=sp.Symbol('X')
    poly=lambda low:sp.Poly.from_list([sp.Rational(a) for a in reversed(low)],X,domain=sp.QQ)
    p=poly(data['minpoly_low']).monic()
    assert p.degree()==60 and p.is_irreducible
    N=data['N']
    assert N==11 and data['table']==[None]+[int(sp.legendre_symbol(j,11)==-1) for j in range(1,11)]
    # An algebraic certificate for the positive real 22-division abscissa:
    # psi_11 transformed by translation by the real half period (x+1)/(x-1).
    f=sp.Poly(X**3-X,X)
    psi={1:sp.Poly(1,X),2:sp.Poly(1,X),3:sp.Poly(3*X**4-6*X**2-1,X),
         4:sp.Poly(2*(X**6-5*X**4-5*X**2+1),X)}
    for n in range(5,12):
        k=n//2
        if n%2:
            a,b=psi[k+2]*psi[k]**3,psi[k-1]*psi[k+1]**3
            psi[n]=a-16*f*f*b if k%2 else 16*f*f*a-b
        else:
            psi[n]=psi[k]*(psi[k+2]*psi[k-1]**2-psi[k-2]*psi[k+1]**2)
    A,B=sp.Poly(X+1,X),sp.Poly(X-1,X)
    v,den=sp.Poly(0,X),sp.Poly(1,X)
    for c in psi[11].all_coeffs():
        v=v*A+c*den
        den*=B
    assert v.monic()==p
    computed=exact_rows(p,data['table'])
    for scale,row in ((1,data['coefficient_rows_low'][0]),(2,data['scale2_row'])):
        coeff=poly(row)
        assert next(computed)==coeff
        v=((f*coeff**2).rem(p)).mul_ground(sp.Rational(1,128*N**6))
        minimal=poly(data[f'scale{scale}_squared_minpoly_low'])
        rem=poly([0])
        for c in minimal.all_coeffs():
            rem=(rem*v+poly([c])).rem(p)
        assert rem.is_zero and minimal.is_irreducible
        numerical_check(data,scale,row)
        print('scale',scale,'exact degree of squared ratio',minimal.degree())


def numerical_check(data,scale,row):
    mp.mp.dps=420
    N=data['N']
    omega=mp.gamma(mp.mpf(1)/4)**2/(2*mp.sqrt(2*mp.pi))
    u=-1+2/mp.ellipfun('sn',mp.sqrt(2)*omega/(2*N),mp.mpf(1)/2)**2
    def real(q):
        r=Fraction(q)
        return mp.mpf(r.numerator)/r.denominator
    R=mp.sqrt(u**3-u)*mp.polyval([real(c) for c in reversed(row)],u)/(8*mp.sqrt(2)*N**3)
    q=mp.exp(-mp.pi*scale)
    kappa=mp.gamma(mp.mpf(1)/4)**6/(8*mp.pi**mp.mpf('4.5'))
    direct=sum((-1)**k*k*k*sum((-1)**e*q**(j*k) for j,e in enumerate(data['table'])
               if e is not None)/(1-q**(N*k)) for k in range(1,241))/kappa
    # For q<1/20 the absolute tail is at most sum_{k>240} k^2 q^k/(1-q).
    assert abs(R-direct)<mp.mpf('1e-150')
    # Re-run the independent elliptic additions from the general recipe.
    recipe=torsion_recipe(data['table'],2,Fraction(scale))
    H=recipe['real_torsion_order']
    def point(k):
        k%=H
        if k==0:
            raise ArithmeticError('unexpected identity at an individual translate')
        if k>H//2:
            x,y=point(H-k)
            return x,-y
        if 2*k==H:
            return mp.mpf(1),mp.mpf(0)
        x=-1+2/mp.ellipfun('sn',mp.sqrt(2)*omega*k/H,mp.mpf(1)/2)**2
        return x,-mp.sqrt(x**3-x)
    total=0
    for e,j,k in recipe['terms']:
        x,y=point(j); b,v=point(k)
        slope=(y-1j*v)/(x+b)
        new_x=slope*slope-x+b
        total+=(-1)**e*(slope*(x-new_x)-y)
    torsion=1j*total/(8*mp.sqrt(2)*recipe['M']**3)
    assert abs(R-torsion)<mp.mpf('1e-150')
    print('R',mp.nstr(R,30),'series residual',mp.nstr(abs(R-direct),4))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--table',help='JSON list of exponents, null on nonunits')
    parser.add_argument('--order',type=int,default=2)
    parser.add_argument('--scale',type=Fraction,default=Fraction(1))
    args=parser.parse_args()
    if args.table:
        print(json.dumps(torsion_recipe(json.loads(args.table),args.order,args.scale)))
    else:
        check_packet(Path(__file__).with_name('quadratic-character-11.json'))
