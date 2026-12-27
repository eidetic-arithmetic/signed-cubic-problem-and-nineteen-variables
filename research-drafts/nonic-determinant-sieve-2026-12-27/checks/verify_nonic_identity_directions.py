"""Certificates for the off-diagonal projection of the full-rank nonic identity level.

Run beside verify_nonic_kernel_pencils.py and verify_nonic_prym.py with SymPy and NumPy.
Default: all symbolic checks and the projective sieve through primitive direction height 64.
"""
from itertools import product
from math import gcd
import numpy as np
import sympy as sp

from verify_nonic_kernel_pencils import A, B, N, u, e, f
from verify_nonic_prym import GRAM, SEXTIC

x, y, z, h, j, k = variables = sp.symbols("x y z h j k")
matrix = sp.Matrix([[x,h,j], [h,y,k], [j,k,z]])
identity = dict(zip(variables, (1,1,1,0,0,0)))


def tensor(cubic):
    entries = {}
    for indices in product(range(3), repeat=3):
        entry = sp.diff(cubic, *((u,e,f)[idx] for idx in indices)) / 6
        if entry:
            entries[indices] = entry
    return entries


def observation(first, second):
    def trace(coeffs):
        return sp.Matrix([sum(value*matrix[a,b] for (a,b,c),value in coeffs.items() if c==d)
                          for d in range(3)])
    contraction = sum(v*w*matrix[a,l]*matrix[b,m]*matrix[c,n]
                      for (a,b,c),v in first.items() for (l,m,n),w in second.items())
    return ((3*(trace(first).T*matrix*trace(second))[0] - contraction)/2).expand()


def equations():
    aa, bb = tensor(A), tensor(B)
    observations = [observation(aa,aa), observation(aa,bb), observation(bb,bb)]
    assert tuple(q.subs(identity)/N**2 for q in observations) == GRAM
    return [sp.Poly(12*(q-q.subs(identity)*matrix.det()), *variables).primitive()[1]
            for q in observations]


def diagonal_and_tangent(forms):
    diagonal = [q.as_expr().subs({h:0,j:0,k:0}) for q in forms]
    assert diagonal[0].subs(x,0) == 1482249923000001*y**3
    assert diagonal[0].subs(y,0) == 5929000000000000*x**3
    assert diagonal[2].subs({x:0,y:0}) == 1482250077000001*z**3
    chart = [q.subs(x,1) for q in diagonal]
    a,b = sp.Poly(chart[0],z).all_coeffs()
    residual = [sp.cancel(q.subs(z,-b/a)).as_numer_denom()[0] for q in chart[1:]]
    assert sp.Poly(sp.gcd(*residual),y).monic().as_expr() == y-1

    affine = (y,z,h,j,k)
    gradients = sp.Matrix([[q.as_expr().diff(v).subs(identity) for v in affine] for q in forms])
    mod5 = gradients.applyfunc(lambda n:n%5)
    assert mod5 == sp.Matrix([[2,4,0,0,4],[4,1,3,2,2],[3,1,1,2,4]])
    tangent = (-mod5[:,:3].inv_mod(5)*mod5[:,3:]).applyfunc(lambda n:n%5)
    v,w,t = sp.symbols("v w t")
    delta = [*(tangent*sp.Matrix([v,w])),v,w]
    at = {x:1, **{ss:identity[ss]+t*ds for ss,ds in zip(affine,delta)}}
    quadrics = [sp.Poly(sp.Poly(q.as_expr().subs(at),t).nth(2),v,w,modulus=5) for q in forms]
    assert [q.as_expr() for q in quadrics] == [v*v+2*v*w-w*w,v*v+2*w*w,-v*v+2*v*w]
    assert sp.gcd(sp.gcd(*quadrics[:2]),quadrics[2]).total_degree() == 0
    return gradients


def specialization(forms):
    # In the chart (h,j,k)=(1,2,3), the first equation is l*z+c.
    polys = [sp.Poly(q.as_expr().subs({h:1,j:2,k:3}),z) for q in forms]
    l,c = (sp.Poly(v,x,y) for v in polys[0].all_coeffs())
    assert polys[2].degree()==3 and polys[2].LC()==1482250077000001
    cleared = []
    for q in polys[1:]:
        d = q.degree()
        numerator = sum((sp.Poly(a,x,y)*(-c)**(d-i)*l**i for i,a in enumerate(q.all_coeffs())),
                        sp.Poly(0,x,y))
        cleared.append(numerator.primitive()[1])
    resultant = cleared[0].resultant(cleared[1]).primitive()[1]
    base = l.resultant(c).primitive()[1]
    residual = resultant.exquo(base**6).primitive()[1]
    assert (resultant.degree(),base.degree(),residual.degree()) == (62,6,26)
    assert residual.is_sqf and residual.gcd(base).degree() == 0
    leading = [sp.Poly(q.as_expr(),x).LC() for q in cleared]
    assert sp.gcd(sp.gcd(*leading),residual.as_expr()) == 1
    for p,expected in [(37,[26]), (41,[1,2,23])]:
        reduced = sp.Poly(residual,y,modulus=p)
        assert reduced.degree()==26 and reduced.is_sqf
        assert sorted(f.degree() for f,_ in reduced.factor_list()[1])==expected
    print("Specialization (1,2,3): degree 26, squarefree, Frobenius (26) and (1,2,23).")


def dyadic_factors():
    def evaluate(coeffs, t):
        v=0
        for a in coeffs:
            v=v*t+a
        return v
    assert sp.Poly.from_list(SEXTIC,x,modulus=2).as_expr()==x**4+x**2
    for coeffs in (SEXTIC,SEXTIC[::-1]):
        assert all(evaluate(coeffs,t)%16 for t in range(16))
    print("The dyadic branch algebra has exactly three quadratic factors.")


def primitive_directions(height):
    return [(a,b,c) for a in range(height+1) for b in range(-height,height+1)
            for c in range(-height,height+1) if (a,b,c)>(0,0,0) and gcd(a,gcd(b,c))==1]


class LocalFiber:
    """Check the full affine off-diagonal chart and the single possible diagonal reduction."""
    def __init__(self, forms, gradients, prime):
        self.p = p = prime
        self.dir_terms = [(a,b,c) for a in range(4) for b in range(4-a) for c in range(4-a-b)]
        xy_terms = [(a,b) for a in range(4) for b in range(4-a)]
        self.coeffs = np.zeros((3,4,len(xy_terms),len(self.dir_terms)),dtype=np.int64)
        for index,poly in enumerate(forms):
            for (a,b,c,r,s,t),coeff in poly.terms():
                self.coeffs[index,c,xy_terms.index((a,b)),self.dir_terms.index((r,s,t))]=int(coeff)%p
        self.tangent = [int(gradients[:,[0,1,2+i]].det())%p for i in range(3)]
        self.inverse = np.array([0]+[pow(i,-1,p) for i in range(1,p)],dtype=np.int64)
        xx,yy = np.repeat(np.arange(p),p),np.tile(np.arange(p),p)
        self.xy = np.array([xx**a*yy**b%p for a,b in xy_terms])
        # Three disjoint projective charts of the diagonal plane.
        a = np.ones(p*p+p+1,dtype=np.int64)
        b,c = np.zeros_like(a),np.zeros_like(a)
        a[p*p:]=0
        b[:p*p],c[:p*p]=xx,yy
        b[p*p:-1],c[p*p:-1],c[-1]=1,np.arange(p),1
        keep=np.ones_like(a,dtype=bool)
        for poly in forms:
            val=sum(int(w)%p*a**i*b**j*c**k for (i,j,k,r,s,t),w in poly.terms() if r+s+t==0)
            keep &= val%p==0
        self.good = np.count_nonzero(keep)==1 and any(self.tangent)

    def possible(self,direction):
        p=self.p
        if sum(a*b for a,b in zip(self.tangent,direction))%p==0:
            return True
        values=np.array([direction[0]**a*direction[1]**b*direction[2]**c%p
                         for a,b,c in self.dir_terms])
        coeff=(self.coeffs @ values)%p
        const,linear=coeff[0,:2] @ self.xy % p
        rows=np.flatnonzero(linear)
        zz=-const[rows]*self.inverse[linear[rows]]%p
        free=np.flatnonzero((linear==0)&(const==0))
        if len(free):
            rows=np.concatenate((rows,np.repeat(free,p)))
            zz=np.concatenate((zz,np.tile(np.arange(p),len(free))))
        for pol in coeff[1:]:
            q=pol @ self.xy[:,rows]
            # p <= 250 in this run. The dot products and Horner values fit in int64.
            keep=(((q[3]*zz+q[2])*zz+q[1])*zz+q[0])%p==0
            rows,zz=rows[keep],zz[keep]
            if not len(zz):
                return False
        return True


def verify_directions(forms, gradients, height):
    remaining=primitive_directions(height)
    total=len(remaining)
    for p in sp.primerange(3,251):
        test=LocalFiber(forms,gradients,p)
        if not test.good:
            continue
        cache={}
        survivors=[]
        for direction in remaining:
            residue=tuple(v%p for v in direction)
            inv=pow(next(v for v in residue if v),-1,p)
            key=tuple(v*inv%p for v in residue)
            if key not in cache:
                cache[key]=test.possible(key)
            if cache[key]:
                survivors.append(direction)
        remaining=survivors
        if not remaining:
            break
    assert not remaining
    print(f"Height {height}: excluded all {total} primitive off-diagonal directions through prime {p}.")


if __name__=="__main__":
    cubics=equations()
    jacobian=diagonal_and_tangent(cubics)
    specialization(cubics)
    dyadic_factors()
    verify_directions(cubics,jacobian,64)
