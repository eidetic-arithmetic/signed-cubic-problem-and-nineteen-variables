"""Verify the universal cubic-order cotangent identities and scaled-order inclusions."""
from itertools import combinations
from math import gcd, prod
from sympy import Matrix, eye, factor, symbols, zeros, ZZ, Poly
from sympy.matrices.normalforms import smith_normal_form

a,b,c,d = symbols('a b c d')
I = eye(3)
W = Matrix([[0,-a*c,-a*d],[1,b,0],[0,-a,0]])
T = Matrix([[0,-a*d,-b*d],[0,0,d],[1,0,-c]])
J = (2*W-b*I).row_join(T).row_join(-d*I).col_join(
    (a*I).row_join(W).row_join(2*T+c*I))
S = T.row_join(d*I).col_join((b*I-W).row_join(-T-c*I)).col_join((-a*I).row_join(W))
disc = b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d


def universal():
    assert J*S == zeros(6,6)
    quotients = set()
    for cols in combinations(range(9),6):
        numerator = Poly(J[:,cols].det(method='domain-ge'), a,b,c,d)
        q = numerator.exquo(Poly(disc,a,b,c,d))
        assert q.TC() == 0
        quotients.add(q.as_expr())
    assert all(v in quotients or -v in quotients for v in (a,b,c,d))
    # Two unit pivots; rank drops to two at the zero form. The remaining
    # elementary divisors follow from four specific three-row minors.
    assert S[(2,5),(0,3)].det() == -1
    assert S.subs({a:0,b:0,c:0,d:0}).rank() == 2
    assert S.rank() == 3
    for rows,v in [((1,2,5),d),((2,4,5),c),((2,5,7),b),((2,5,8),-a)]:
        assert S[rows,(0,2,3)].det() == v


def torsion(M):
    diag = smith_normal_form(M,domain=ZZ).diagonal()
    return tuple(abs(int(x)) for x in diag if abs(x)>1)


def scaled_inclusion(coeff,f):
    sub=dict(zip((a,b,c,d),coeff))
    jac,syz=J.subs(sub),S.subs(sub)
    # Cone in degrees two and one, using the normalized cubic-order bases.
    boundary = syz.row_join(f*f*eye(9)).col_join(zeros(6,6).row_join(-f*jac))
    rel_h1 = torsion(boundary)
    scaled=dict(zip((a,b,c,d),[f*x for x in coeff]))
    omega=torsion(J.subs(scaled))
    assert prod(omega)==abs(disc.subs(scaled))*f*gcd(*coeff)
    return omega,rel_h1


if __name__=='__main__':
    universal()
    for f in range(1,8):
        omega,h1=scaled_inclusion((1,0,0,2),f)
        print('Z +', f, 'Z[cuberoot(2)]: Omega',omega,'relative H1',h1)
        if f==2:
            assert prod(omega)==3456 and prod(h1)==256
