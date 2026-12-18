"""Coefficient certificates for the two highest one-witness section degrees."""
from sympy import Matrix, Poly, Symbol, expand, symbols

T=Symbol('T')
r=Symbol('r')
p=symbols('p0:9')
s=symbols('s0:6')
Bweights={i+4*j for i in range(3) for j in range(3-i)}
Cweights={i+4*j for i in range(4) for j in range(4-i)}
assert {3,6,7}.isdisjoint(Bweights) and {7,10,11}.isdisjoint(Cweights)


def coeff(poly,j):
    return expand(poly).coeff(T,j)


def high_degrees():
    P=sum(p[i]*T**i for i in range(9))
    S=sum(s[i]*T**i for i in range(5))
    product=expand(P*S).subs({p[7]:0,p[6]:0})
    assert coeff(product,11)==p[8]*s[3]
    assert coeff(product,10)==p[8]*s[2]
    P=sum(p[i]*T**i for i in range(8))
    S=sum(s[i]*T**i for i in range(6))
    for j in (7,6,3):
        assert coeff((T-r)*P,j)==p[j-1]-r*p[j]
    product=expand(P*S).subs({p[6]:r*p[7],p[5]:r*r*p[7]})
    assert expand(coeff(product,11)-p[7]*(s[4]+r*s[5]))==0
    assert expand(coeff(product,10).subs(s[4],-r*s[5])-p[7]*s[3])==0
    remaining={s[4]:-r*s[5],s[3]:0,p[2]:r*p[3]}
    assert expand(coeff(product,7).subs(remaining)-p[7]*(s[0]+r*s[1]+r*r*s[2]))==0
    remaining[s[0]]=-r*s[1]-r*r*s[2]
    assert expand(S.subs(remaining)-(T-r)*(s[5]*T**4+s[2]*T+s[1]+r*s[2]))==0


def evaluation_space(d):
    P=sum((j*j+1)*T**j for j in range(2,d+1) if j!=4)
    monomials=[Poly(T**(i+4*j)*P**k,T) for i in range(4)
               for j in range(4-i) for k in range(4-i-j)]
    matrix=Matrix([[p.nth(i) for p in monomials] for i in range(3*max(4,d)+1)])
    return len(monomials)-matrix.rank()


if __name__=='__main__':
    high_degrees()
    # Mixed degree-seven section, l = 3u+1. Construct a false output by
    # the reciprocal divisor, verifying the identities before choosing C.
    for a,b,Q in [(3,1,lambda x:x*x+2),(2,2,lambda x:1-x),
                  (1,0,lambda x:x),(5,5,lambda x:2*x*x-3)]:
        from fractions import Fraction
        for k in (a,2*a,-3*a):
            h=1+b*k
            D=h**4-a**4*k**5*Q(Fraction(-h,a*k))
            assert D.denominator==1 and (D-h)%(a*k)==0
            D=int(D)
            U=(D-h)//(a*k)
            val=(a*U+b)*U**4+Q(U)
            if D not in (0,1,-1) and val:
                assert val%D==0
                other=U**4-k*(val//D)
                assert (a*U+b)*other+Q(U)==val//D and other!=U**4
    print('Degree 8 and degree 7 Vieta identities verified symbolically.')
    print('Sample cubic relation-space dimensions at degrees 2,3,5,6,7,8:',
          [evaluation_space(d) for d in (2,3,5,6,7,8)])
