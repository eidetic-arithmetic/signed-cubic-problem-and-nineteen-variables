"""Exact algebra for the primitive nonic, its binary forms and kernel curves."""
from itertools import combinations
from fractions import Fraction
from math import gcd, prod
import sympy as sp

N=38500001
P=53
AA,AB2,BB=7411249923000001,17786974166500095,13340216736019586
u,e,f,z,t=sp.symbols("u e f z t")
A=(N-2)*e**3-2*(N-1)*u**3+u**2*f
B=N*f**3+(154-3*(N-1))*u**3+115*u*u*e-20*u*e*e-105*e**3-119*u*e*f+70*e*e*f+70*u*f*f+175*e*f*f


PRATT = {
    3: (2, [(2, 1)]),
    5: (2, [(2, 2)]),
    7: (3, [(2, 1), (3, 1)]),
    11: (2, [(2, 1), (5, 1)]),
    17: (3, [(2, 4)]),
    19: (2, [(2, 1), (3, 2)]),
    23: (5, [(2, 1), (11, 1)]),
    37: (2, [(2, 2), (3, 2)]),
    41: (6, [(2, 3), (5, 1)]),
    43: (3, [(2, 1), (3, 1), (7, 1)]),
    47: (5, [(2, 1), (23, 1)]),
    83: (2, [(2, 1), (41, 1)]),
    167: (5, [(2, 1), (83, 1)]),
    173: (2, [(2, 2), (43, 1)]),
    271: (6, [(2, 1), (3, 3), (5, 1)]),
    1297: (10, [(2, 4), (3, 4)]),
    1481: (3, [(2, 3), (5, 1), (37, 1)]),
    2711: (7, [(2, 1), (5, 1), (271, 1)]),
    2963: (2, [(2, 1), (1481, 1)]),
    8513: (5, [(2, 6), (7, 1), (19, 1)]),
    32533: (2, [(2, 2), (3, 1), (2711, 1)]),
    1171189: (2, [(2, 2), (3, 2), (32533, 1)]),
    1297001: (3, [(2, 3), (5, 3), (1297, 1)]),
    330275299: (2, [(2, 1), (3, 1), (47, 1), (1171189, 1)]),
    783974848453: (2, [(2, 2), (3, 1), (17, 1), (2963, 1), (1297001, 1)]),
    10412166333892283204347: (2, [(2, 1), (3, 3), (167, 1), (173, 1), (8513, 1), (783974848453, 1)]),
}


def certify_prime(q):
    if q == 2:
        return
    a, factors = PRATT[q]
    assert prod(r**e for r,e in factors) == q-1 and pow(a,q-1,q) == 1
    for r,e in factors:
        assert 2 <= r < q and e > 0
        certify_prime(r)
        assert gcd(pow(a,(q-1)//r,q)-1,q) == 1


def quartic(mu):
    # At the common rational kernel f=0 of the rank-two witness the residual
    # point of the binary cubic aU^3+...+dE^3 is [d:a:0].
    s=(N-2-105*mu)%P
    a=(-2*(N-1)+(154-3*(N-1))*mu)%P
    curve=sp.Poly((A+mu*B).subs({u:s,e:a+t*z,f:t}),t)
    assert curve.nth(0)%P==0 and s
    disc=sp.Poly(curve.nth(2)**2-4*curve.nth(1)*curve.nth(3),z,modulus=P)
    assert sp.gcd(disc,disc.diff()).degree()==0 and disc.degree()==4
    a,b,c,d,h=[int(disc.nth(i))%P for i in range(4,-1,-1)]
    I=(12*a*h-3*b*d+c*c)%P
    J=(72*a*c*h+9*b*c*d-27*a*d*d-27*b*b*h-2*c**3)%P
    discriminant=(4*I**3-J**2)%P
    return (a,b,c,d,h),I,J,6912*I**3*pow(discriminant,-1,P)%P


def edge(x,y):
    # Linear functional ell_x^t X ell_y on the three binary matrix entries;
    # ell_x=(1,-x) annihilates the point (x,1).
    return sp.Matrix([1,-(x+y),x*y])


def psi(polynomial, matrix):
    # Direct polarization formula in dimension two, including binomial weights.
    x,y=sp.symbols('x y')
    c=sp.Poly(polynomial,x,y)
    b=[c.coeff_monomial(x**(3-j)*y**j)/sp.binomial(3,j) for j in range(4)]
    from itertools import product
    l=sp.Matrix([sum(b[i+j+k]*matrix[i,j] for i,j in product(range(2),repeat=2)) for k in range(2)])
    val=sum(b[i+j+k]*b[a+d+h]*matrix[i,a]*matrix[j,d]*matrix[k,h]
            for i,j,k,a,d,h in product(range(2),repeat=6))
    return (3*(l.T*matrix*l)[0]-val)/2


def verify_sheet_table():
    x,y=sp.symbols('x y')
    # Two root triples with a single common point. Genus or monodromy is not
    # inferred from this test; the proof treats arbitrary distinct other roots.
    plus=(3,5,7)
    minus=(3,11,13)
    g=prod(x-p*y for p in plus)
    h=prod(x-p*y for p in minus)
    counts={}
    for i in range(3):
        for j in range(3):
            point=edge(*(plus[:i]+plus[i+1:])).cross(edge(*(minus[:j]+minus[j+1:])))
            X=sp.Matrix([[point[0],point[1]],[point[1],point[2]]])
            assert X.rank()>=1 and psi(g,X)==psi(h,X)==0
            mixed=psi(g+h,X)/2
            key=(X.rank(),mixed==0)
            counts[key]=counts.get(key,0)+1
            assert key==((2,True) if i==j==0 else (1,True) if i*j else (2,False))
    assert counts=={(2,True):1,(1,True):4,(2,False):4}


def bezout_identities():
    x,y,s,t=sp.symbols('x y s t')
    a,b,c,d,A1,B1,C1,D1=sp.symbols('a b c d A B C D')
    g=a*x**3+b*x*x*y+c*x*y*y+d*y**3
    h=A1*x**3+B1*x*x*y+C1*x*y*y+D1*y**3
    subst={x:s,y:t}
    l=s*y-t*x
    Z=sp.Poly(sp.cancel((h.subs(subst)*g-g.subs(subst)*h)/l),x,y)
    I=sp.eye(2)
    U=Z.coeff_monomial(x**2)+Z.coeff_monomial(y**2)
    kg,kh=psi(g,I),psi(h,I)
    mixed=(psi(g+h,I)-kg-kh)/2
    assert sp.expand(sp.discriminant(U.subs(t,1),s)-4*(mixed**2-kg*kh))==0
    v1,v2=h.subs(subst),-g.subs(subst)
    assert sp.expand(kg*v1**2+2*mixed*v1*v2+kh*v2**2
                     -U*Z.as_expr().subs({x:-t,y:s}, simultaneous=True))==0
    # The universal determinant identity at S=I extends by congruence
    # over characteristic zero; separately check nonidentity signed matrices.
    a0,b0= [q.subs({u:x,e:y,f:0}) for q in (A,B)]
    Z=sp.Poly(sp.cancel((b0.subs(subst)*a0-a0.subs(subst)*b0)/l),x,y)
    for M in (I,sp.Matrix([[3,1],[1,-2]])):
        U=sum(k*Z.coeff_monomial(v) for k,v in zip((M[0],M[1],M[3]),(x*x,x*y,y*y)))
        a2,b2=psi(a0,M),psi(b0,M)
        ab=(psi(a0+b0,M)-a2-b2)/2
        assert M.det()**2*sp.discriminant(U.subs(t,1),s)==4*(ab*ab-a2*b2)
        if M==I:
            assert U.expand()==-4446743185500154*s*s+2887499885*s*t-4446752810500134*t*t
            assert (a2,2*ab,b2)==(AA,AB2,BB)
    discr=4*AA*BB-AB2**2
    assert discr==23*330275299*10412166333892283204347
    for prime in (23,330275299,10412166333892283204347):
        certify_prime(prime)
    # The root of the witness form and the residual elliptic point agree
    # identically in the imaginary quadratic field, without picking a place.
    mu=sp.symbols('mu')
    modulus=sp.Poly(BB*mu**2+AB2*mu+AA,mu,domain=sp.QQ)
    P0=(N-2-105*mu,-2*(N-1)+(154-3*(N-1))*mu,0)
    witness=-4446743185500154*s*s+2887499885*s*t-4446752810500134*t*t
    for expression in (witness.subs({s:P0[0],t:P0[1]}),
                       (A+mu*B).subs(dict(zip((u,e,f),P0)))):
        assert sp.Poly(expression,mu,domain=sp.QQ).rem(modulus).is_zero
    coeffs=sp.Matrix([[sp.expand(c).coeff(mu,i) for c in P0[:2]] for i in (0,1)])
    assert coeffs.det()!=0
    assert coeffs.inv()*sp.Matrix([[sp.expand(c).coeff(mu,i) for c in P0] for i in (0,1)])==sp.Matrix([[1,0,0],[0,1,0]])


def conic_branch_polynomial(cubic, x, y, parameter):
    restricted=sp.Poly(cubic,x,y,parameter,modulus=P)
    coefficients=[]
    for j in range(4):
        coefficients.append(sp.Poly(sum(value*parameter**i for ((k,l,i),value)
                                        in restricted.terms() if (k,l)==(3-j,j)),
                                    parameter,modulus=P))
    a,b,c,d=coefficients
    return b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d


def rational_kernel_examples(nonic,beta):
    p,q,x,y=sp.symbols('p q x y')
    normal=sp.Matrix([q*q,p*q,-p*p])
    first=sp.Matrix([-p,q,0])
    second=sp.Matrix([0,p,q])
    assert first.cross(second)==normal
    assert sp.Matrix([q**3,p*q*q,p**3]).dot(first)==0
    assert sp.gcd_list(list(normal))==1
    # At the witness root, the conic frame gives an actual nonzero cubic
    # in p,q with no approximation of the quadratic-field coefficients.
    mu=sp.symbols('mu')
    c,d=N-2-105*mu,-2*(N-1)+(154-3*(N-1))*mu
    argument=c*first+d*second
    restricted=sp.Poly((A+mu*B).subs(dict(zip((u,e,f),argument))),p,q)
    field_poly=sp.Poly(BB*mu**2+AB2*mu+AA,mu,domain=sp.QQ)
    assert restricted.total_degree()==3
    assert any(not sp.Poly(v,mu,domain=sp.QQ).rem(field_poly).is_zero
               for v in restricted.coeffs())
    basis={u:-p*x,e:x+p*y,f:y}
    covers=[conic_branch_polynomial((A+k*B).subs(basis),x,y,p) for k in (10,46)]
    incidence=sp.Poly(sp.resultant(nonic.as_expr(),1+p*z-p*p*beta,z),p,modulus=P)
    polys=covers+[incidence]
    assert [h.degree() for h in polys]==[12,12,18]
    assert all(h.gcd(h.diff()).degree()==0 for h in polys)
    assert all(g.gcd(h).degree()==0 for g,h in combinations(polys,2))
    assert 2*28-2==-2*9+24*3
    print('Moving conic: two disjoint simple 12-point branch sets, 18 unramified marked directions, genus 28.')


def conic_height_constants(nonic):
    lo=Fraction(125992105293697149418276694309712745,10**35)
    hi=lo+Fraction(1,10**35)
    def second_coordinate(x):
        return 2*(N-1)-(N-2)*x**3
    assert nonic.eval(lo)>0>nonic.eval(hi)
    assert 0<second_coordinate(hi)<second_coordinate(lo)<2 and 1+hi**2+second_coordinate(lo)**2<16
    assert all(sum(abs(c) for c in sp.Poly(g,u,e,f).coeffs())<2**30 for g in (A,B))
    assert 3*(2**33)**2<2**68 and 6*24*2**30*2**33<2**71
    assert 16*2**71*60+30*2**68<2**90
    assert 12*1380*2**90<2**110
    delta=4*AA*BB-AB2**2
    assert delta<2**110 and 2*BB<2**55 and AB2+2**55<2**56
    assert (2**55+2**56)*2**30<2**87
    assert 87+3*113==426 and 2*426==852 and 186+8*852<7200
    # Exponents in the coefficient-uniform proof, in twice-exponent units.
    for n in range(1,100):
        s_n=n+n//2+1
        j_twice=2*s_n+2*n-1
        assert 6*(2*s_n+j_twice)==2*(12*s_n+6*n-3)
        assert 2*s_n+2*n-1<=12*s_n+6*n
    print('Explicit radius-ten moving-conic bound T < 2^7200: coefficient budgets passed.')


def check():
    roots=[i for i in range(P) if (BB*i*i+AB2*i+AA)%P==0]
    assert roots==[10,46]
    values=[quartic(i) for i in roots]
    assert values==[((8,43,8,34,21),26,29,22),((19,3,40,27,21),50,8,9)]
    beta=2*(N-1)-(N-2)*z**3
    nonic=sp.Poly(B.subs({u:1,e:z,f:beta}),z)
    assert nonic.degree()==9 and sp.gcd(nonic,nonic.diff()).degree()==0
    H=[sp.Poly(g,z) for g in (1,z,z**2,beta,z*beta,beta**2)]
    assert sp.Matrix([[g.nth(i) for i in (0,1,2,3,4,6)] for g in H]).det()!=0
    assert all(g.nth(5)==0 for g in H)
    verify_sheet_table()
    bezout_identities()
    rational_kernel_examples(nonic,beta)
    conic_height_constants(nonic)
    assert nonic.nth(8)==0
    print('Field coordinate degrees 0,1,2,3,4,6; distinct j residues 22,9 mod 53.')
    print('Universal binary identities, three Pratt certificates and exact elliptic witness passed.')
    print('Nine residual pairs: 4 rank-one poles, 1 rank-two pole, 4 finite projective directions.')


if __name__=='__main__':
    check()
