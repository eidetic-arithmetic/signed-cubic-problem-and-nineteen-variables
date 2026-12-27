"""Exact certificates for Abelian Fibers and a Rational Prym Model on the Primitive Nonic.

Run beside verify_nonic_kernel_pencils.py with Python, NumPy and SymPy.
Coefficient lists are in descending order unless otherwise specified.
"""
from itertools import permutations, product
from math import gcd

import numpy as np
import sympy as sp

from verify_nonic_kernel_pencils import A, B, N, u, e, f

x, z = sp.symbols("x z")
GRAM = (
    sp.Rational(7411249923000001, N**2),
    sp.Rational(53360926657499833, 6*N**2),
    sp.Rational(177869537076205483, 12*N**2),
)
SEXTIC = (
    -13026297048447604222384657507776157061850400820588,
    -46894728086752577092809486065473636949250947363696,
    -76604593701490850719613811933439752165113554518807,
    -70459514803083894769134385135343374532105343452498,
    -38258431688457051031107610801760399949146406198595,
    -11723742522571543800381988883657261467890197998636,
    -1628299793693110742665118227878160082999076000004,
)


def identity_lift(cubic):
    variables = (u, e, f)
    tensor = {(i, j, k): sp.diff(cubic, variables[i], variables[j], variables[k])/6
              for i, j, k in product(range(3), repeat=3)}
    traced = [sum(tensor[i, i, k] for i in range(3)) for k in range(3)]
    return (3*sum(v*v for v in traced) - sum(v*v for v in tensor.values()))/2


def exact_sextic():
    assert (identity_lift(A/N), identity_lift(B/N)) == (GRAM[0], GRAM[2])
    assert identity_lift((A+B)/N) == GRAM[0] + 2*GRAM[1] + GRAM[2]
    beta = 2*(N-1) - (N-2)*z**3
    at = {u: 1, e: z, f: beta}
    assert A.subs(at).expand() == 0
    modulus = sp.Poly(B.subs(at), z, domain=sp.QQ).monic()
    assert modulus.degree() == 9 and modulus.is_irreducible

    def reduce_mod(poly):
        return sp.Poly(poly, z, domain=sp.QQ).rem(modulus).as_expr()

    Z, W, V = sp.symbols("Z W V")
    coords = (Z, W, V)
    U = sp.Matrix([[Z, W], [W, V]])
    vals = []
    for t in range(7):
        cubic = (A + t*B)/N
        L = sp.Matrix([reduce_mod(sp.diff(cubic,v).subs(at)/3) for v in (e, f)])
        M = sp.Matrix(2, 2, lambda i,j: reduce_mod(sp.diff(cubic,(e,f)[i],(e,f)[j]).subs(at)/6))
        n = sp.Matrix([sum(sp.diff(cubic,(e,f)[i],(e,f)[j],v)*U[i,j]/6
                           for i,j in product(range(2), repeat=2)) for v in (e,f)])
        H = 3*(L.T*U*n)[0] - sp.Rational(9,4)*sp.trace(M*U)**2 + 3*M.det()*U.det()
        level = GRAM[0] + 2*t*GRAM[1] + t*t*GRAM[2]
        matrix = (sp.hessian(level*U.det()-H, coords)/2).applyfunc(reduce_mod)
        det = 0
        for p in permutations(range(3)):
            inversions = sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
            term = reduce_mod(matrix[0,p[0]]*matrix[1,p[1]])*matrix[2,p[2]]
            det += (-1)**inversions * reduce_mod(term)
        assert not det.has(z)
        vals.append((t,-det))
    derived = sp.Poly(16*N**6*sp.interpolate(vals,x), x)
    assert tuple(derived.all_coeffs()) == SEXTIC
    assert derived.count_roots(-sp.oo, sp.oo) == 0
    print("Identity Gram and all seven rational sextic coefficients recovered in the nonic field.")


def field_tables(p, modulus):
    """Dense tables only for the small fields needed below; modulus is monic."""
    n = len(modulus)
    T = sp.symbols("T")
    assert sp.Poly(T**n+sum(c*T**i for i,c in enumerate(modulus)), T, modulus=p).is_irreducible
    q = p**n
    digits = np.array([[a//(p**i) % p for i in range(n)] for a in range(q)])
    powers = p**np.arange(n)
    add = ((digits[:,None,:]+digits[None,:,:]) % p) @ powers
    neg = ((-digits) % p) @ powers
    coeff = np.zeros((2*n-1,q,q), dtype=np.int64)
    for i,j in product(range(n),repeat=2):
        coeff[i+j] += digits[:,None,i]*digits[None,:,j]
    for j in reversed(range(n,len(coeff))):
        for i,c in enumerate(modulus):
            coeff[j-n+i] -= c*coeff[j]
    mul = np.einsum('ijk,i->jk',coeff[:n] % p,powers)
    return q,add,mul,neg


def quartic_at_seven():
    Z,W,V = sp.symbols("Z W V")
    D = Z*V-W**2
    forms = (D+Z*W, 6*D-4*V**2-2*Z**2, D-3*V*W-5*Z**2)
    quartic = forms[0]*forms[2] - forms[1]**2
    coords = (Z,W,V)
    for chart in coords:
        partials = [sp.diff(quartic,s).subs(chart,1) for s in coords]
        basis = sp.groebner(partials,*(s for s in coords if s!=chart),modulus=7)
        assert list(basis)==[1]
    matrices = [sp.hessian(form,coords)/2 for form in forms]
    f7 = -(matrices[0] + 2*x*matrices[1] + x*x*matrices[2]).det()
    # Half-integral matrices: invert denominator before reduction.
    check = sp.Poly(16*N**6*f7,x)
    for value, expected in zip(check.all_coeffs(),SEXTIC,strict=True):
        assert (int(value.p)-expected*int(value.q)) % 7 == 0
    counts = []
    for modulus in ([0], [1,0], [-2,0,0]):
        q,add,mul,neg = field_tables(7,modulus)
        def equation(z0,w,v):
            det = add[mul[z0,v],neg[mul[w,w]]]
            q1 = add[det,mul[z0,w]]
            q2 = add[add[mul[6,det],mul[3,mul[v,v]]],mul[5,mul[z0,z0]]]
            q3 = add[add[det,mul[4,mul[v,w]]],mul[2,mul[z0,z0]]]
            return add[mul[q1,q3],neg[mul[q2,q2]]]
        pts = np.arange(q)
        total = (equation(1,pts[:,None],pts[None,:])==0).sum()
        total += (equation(0,1,pts)==0).sum()+int(equation(0,0,1)==0)
        counts.append(int(total))
    assert counts == [10,70,328]
    sums = [7**i+1-count for i,count in enumerate(counts,1)]
    a = -sums[0]
    b = -(sums[1]+a*sums[0])//2
    c = -(sums[2]+a*sums[1]+b*sums[0])//3
    assert (a,b,c)==(2,12,16)
    frob = x**6+a*x**5+b*x**4+c*x**3+7*b*x*x+49*a*x+343
    assert sp.Poly(frob,x).is_irreducible
    y = sp.symbols("y")
    ratios = sp.Poly(sp.resultant(frob,frob.subs(x,x*y),x), y)
    factors = ratios.factor_list()[1]
    assert [(h.degree(),power) for h,power in factors]==[(1,6),(6,1),(12,2)]
    for h,_ in factors:
        if h.degree() == 1:
            assert h.as_expr()==y-1
        else:
            assert h.LC()==343 and h.content()==1 and not h.is_cyclotomic
    print("Smooth plane quartic at 7; point counts 10, 70, 328; absolute simplicity certificate passed.")


def genus_two():
    sextic = sp.Poly.from_list(SEXTIC,x,domain=sp.ZZ)
    for p,pattern in ((3,[1,5]),(7,[6]),(107,[1,1,1,1,2])):
        pol = sp.Poly(sextic,x,modulus=p)
        assert pol.degree()==6 and pol.gcd(pol.diff()).degree()==0
        assert sorted(f.degree() for f,_ in pol.factor_list()[1])==pattern
    for p,expected,order in ((5,[9,31],51),(7,[12,64],97)):
        pol = sp.Poly(sextic,x,modulus=p)
        assert pol.degree()==6 and pol.gcd(pol.diff()).degree()==0
        counts = []
        nonsquare = next(c for c in range(1,p) if pow((-c)%p,(p-1)//2,p)==p-1)
        for modulus in ([0],[nonsquare,0]):
            q,add,mul,_=field_tables(p,modulus)
            elements=np.arange(q)
            roots=np.bincount(mul[elements,elements],minlength=q)
            value=0
            for coefficient in SEXTIC:
                value=add[mul[value,elements],coefficient%p]
            counts.append(int(roots[value].sum()+roots[SEXTIC[0]%p]))
        assert counts==expected
        trace=counts[0]-p-1
        c2=(trace**2+counts[1]-p*p-1)//2
        assert 1+p*p+(p+1)*trace+c2==order
    assert gcd(51,97)==1 and 97%5 and 51%7
    print("S6 Frobenius patterns at 3, 7, 107; Jacobian orders 51 and 97 at 5 and 7.")


def elliptic_pencil():
    s0, a, b = sp.symbols("s a b")
    matrix = sp.Matrix([[b,a/2,s0/2],[a/2,-s0,sp.Rational(1,2)],[s0/2,sp.Rational(1,2),0]])
    assert sp.expand(4*matrix.det() - (s0**3+a*s0-b)) == 0


def pencils_at_nineteen():
    p = 19
    t = sp.symbols("h")
    g = sp.Poly.from_list(SEXTIC, x, modulus=p)
    assert g.degree()==6 and g.gcd(g.diff()).degree()==0
    square = {i*i % p for i in range(p)}
    points = [(1,a,b) for a,b in product(range(p),repeat=2)]
    points += [(0,1,a) for a in range(p)]+[(0,0,1)]
    admissible = []
    for a,b,c in points:
        u0 = sp.Poly(a*x*x + b*x + c, x, modulus=p)
        # At a root at infinity the binary resultant gains a leading coefficient.
        value = int(u0.resultant(g))*int(g.LC())**(2-u0.degree()) % p
        if value in square:
            admissible.append((a,b,c))
    empty = [line for line in points
             if all(sum(i*j for i,j in zip(line,pt))%p for pt in admissible)]
    assert len(points)==381 and len(admissible)==173
    assert empty==[(1,2,13),(1,6,9),(1,7,8)]
    specs = [(3,[-3,3]),(14,[-1,-7]),(2,[9,-5])]
    for (_,j,k),(unit,(b,c)) in zip(empty,specs,strict=True):
        poly = sp.Poly(sp.resultant((-j*t-k)*x**2+t*x+1,g.as_expr(),x),t,modulus=p)
        cubic = sp.Poly(t**3+6*t**2+b*t+c,t,modulus=p)
        assert poly==unit*cubic**2 and cubic.is_irreducible and unit not in square
    print("At 19: 173/381 admissible quadratic directions, three whole pencils excluded.")


def kernel_cover():
    p=sp.Matrix(sp.symbols("a:3"))
    q=sp.Matrix(sp.symbols("b:3"))
    l=p.row_join(q)
    a,b,c=sp.symbols("i j k")
    y=l*sp.Matrix([[a,b],[b,c]])*l.T
    n=p.cross(q)
    assert (y.adjugate()-(a*c-b**2)*n*n.T).applyfunc(sp.expand)==sp.zeros(3)
    k,disc,t,sign=sp.symbols("k disc t sign",nonzero=True)
    for sigma in (-1,1):
        z0=-sigma*k*disc*t**2
        R=-sigma*k**2*disc**3*t**6
        assert sp.cancel(z0**3-k*R)==0
        assert sp.cancel(-k*disc/z0-sigma/t**2)==0
    print("Both signed sextic covers and the adjugate identity verified.")


if __name__ == "__main__":
    exact_sextic()
    quartic_at_seven()
    genus_two()
    elliptic_pencil()
    pencils_at_nineteen()
    kernel_cover()
