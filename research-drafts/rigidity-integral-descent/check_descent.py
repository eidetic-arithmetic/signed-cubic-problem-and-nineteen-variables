"""Exact line and period checks for descent.tex. Requires Python 3 and SymPy."""
from itertools import combinations
import sympy as S

x, y, z, m, w, u, v, p, q = S.symbols("x y z m w u v p q")


def check_smooth(forms, coords):
    """Jacobian criterion in every standard projective chart over Qbar."""
    mat = S.Matrix(forms).jacobian(coords)
    minors = [mat[:, list(cols)].det() for cols in combinations(range(len(coords)), len(forms))]
    for t in coords:
        G = S.groebner(forms + minors + [t-1], *coords, domain=S.QQ, order="grevlex")
        assert list(G) == [1]


def quartic():
    forms = [x*m-y**2+2*w**2, 3*y**2+z**2-x**2-m*w]
    check_smooth(forms, (x,y,z,m,w))
    subs = {w:1, y:u*x+v, z:p*x+q, m:u**2*x+2*u*v}
    assert S.expand(forms[0].subs(subs)) == 2-v**2
    assert S.expand(forms[1].subs(subs) - ((3*u**2+p**2-1)*x**2+
           (6*u*v+2*p*q-u**2)*x+3*v**2+q**2-2*u*v)) == 0
    R = S.rem((u**2-6*u*v)**2-4*(1-3*u**2)*(2*u*v-6), v**2-2, v)
    assert S.expand(R-u**4-12*u**3*v+8*u*v-24) == 0
    assert S.discriminant(u**4+12*u**3*v-8*u*v+24,u).subs(v,S.sqrt(2)).simplify() != 0
    print("Smooth quartic, line equations and non-torsion test polynomial verified.")


def cubic():
    F = y*z*(y+z)-6*x**3-x**2*w-w**3
    check_smooth([F], (x,y,z,w))
    D = F.subs(w,0)
    check_smooth([D], (x,y,z))
    assert S.factor(S.hessian(D,(x,y,z)).det()) == 144*x*(y**2+y*z+z**2)
    counts = []
    for l in (31,211):
        roots = [a for a in range(l) if (6*a**3+a*a+1)%l == 0]
        assert len(roots) == 3
        a,b,c = roots
        r = (c-a)*pow(b-c,-1,l)%l
        scales = [s for s in range(l) if (s**3*r*(1+r)-6)%l == 0]
        assert len(scales) == 3 and (1+r+r*r)%l
        for s in scales:
            expr = F.subs({y:s*(x-a*w),z:s*r*(x-b*w)})
            assert S.Poly(expr,x,w,modulus=l).is_zero
        count = 3+sum((i*j*(i+j)-6)%l == 0 for i in range(l) for j in range(l))
        counts.append(count)
        print(l, roots, r, scales, count)
    assert counts == [39,183] and S.gcd(*counts)==3
    assert counts[0]%211 and counts[1]%31


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    quartic()
    cubic()
