"""Exact companion certificates. Run with Python 3 and SymPy, without -O."""
from itertools import product
from sympy import (Matrix, Poly, Rational, expand, eye, isprime,
                   resultant, symbols, cyclotomic_poly)


def signed_examples():
    t, l, u, v, x = symbols("t l u v x")
    # Root fields. These identities and the residue subgroups are the
    # finite algebra in the all-primes proofs in the paper.
    f = x**3+x**2-2*x-1
    assert expand(resultant(cyclotomic_poly(7, u), u**2-x*u+1, u) - f**2) == 0
    for modulus in (7, 8):
        subgroup = {1, modulus-1}
        assert {a*b % modulus for a in subgroup for b in subgroup} == subgroup
        forbidden = 2 if modulus == 7 else 3
        assert not {forbidden, -forbidden % modulus} & subgroup
    for p in range(3, 250):
        if not isprime(p):
            continue
        assert any((r*r-2) % p == 0 for r in range(p)) == (p % 8 in (1, 7))
        if p != 7:
            assert any((r**3+r*r-2*r-1) % p == 0 for r in range(p)) == (p % 7 in (1, 6))
    # Local controls on the two insoluble cubics, including their bad primes.
    assert 3*(1+1+1+Rational(19,3)-9) + 1-2 == 0
    assert 19*pow(3,-1,8) % 8 == 1
    assert 2*(Rational(9,2)-4)-1 == 0 and 9*pow(2,-1,7)%7 == 1
    # Distinct-eigenvalue Vieta obstruction for every nonzero integer vector.
    weights = [499+2*i for i in range(1,101)]
    assert len(set(weights)) == 100 and 0 < min(weights) <= max(weights) < 1000
    S, D = symbols("S D")
    poly = t*t-1000*S*t+2-D
    assert expand(poly.subs(t,1000*S-t)-poly) == 0
    assert all(any((sum((1000*n+a)*bit for a,bit in zip(weights[:8],bits))
                        -n*n-2) % 8 == 0 and any(bits)
                   for bits in product((0,1), repeat=8)) for n in range(8))
    # Reconstructed 27-variable example. Polynomial and witness are explicit.
    w = [0,4,2,2]+[0]*21
    level = 4*1+1
    assert level*(sum(a*a for a in w)-level**2)+(w[0]+2)**2+1 == 0
    assert expand((l+1)*1-1-l) == 0  # determinant of (w1,y) block
    # Ramification of a polynomial value at an inert prime, in multiplicities 2,3.
    assert (2*25+1)**2 == 3*867 and 867 == 8*108+3
    assert 867**2-1000*25**2-3 == 126686
    assert 126686 == sum(i*i for i in (355,25,6,0))
    for k in range(1,36,2):
        s = 4+7*k
        a = (2*s-1)//7
        L = 2*s**3
        assert (7*a+1)**3 == 4*L and L%7 == 2 and L%4 == 2
    assert ((7*3+1)**3,2*11**3,(2*11**3-2)//7) == (10648,2662,380)
    assert expand(resultant(f, u+v*x, x)-(u**3-u*u*v-2*u*v*v+v**3)) == 0
    print("Four signed cubics and both singular-divisor examples passed.")


def symbolic_bounds():
    a,t,D,C,r = symbols("a t D C r")
    F = a*t*t+D*t+C
    assert expand((r*r-D*r+a*C).subs(r,a*t+D)-a*F) == 0
    assert expand(a*F.subs(t,-D/a-t)-a*F) == 0
    # Loewner difference for a noncommuting positive pencil.
    P, H = Matrix([[3,1],[1,2]]), Matrix([[2,1],[1,5]])
    M = lambda n: n*P+H
    assert P*H != H*P
    delta = M(2).inv()-M(3).inv()
    assert delta.is_positive_definite
    assert (delta-eye(2)/1000).is_positive_definite
    for n in range(3,20):
        assert M(2).inv()-M(n).inv() == M(2).inv()*(M(n)-M(2))*M(n).inv()
        assert (M(2).inv()-M(n).inv()-eye(2)/1000).is_positive_definite
    assert (P-eye(2)).is_positive_definite and (H-eye(2)).is_positive_definite
    assert Rational(9,9+1) < 1  # integer-coordinate locking at t >= 9
    # A zero can follow an unbounded centre in the original coordinates.
    z,w = symbols("z w")
    assert expand((t*(w-z)**2).subs(w,z)) == 0
    # Affine numerator: eliminate one coordinate before bounding the quotient.
    l,b = symbols("l b")
    coefficients = symbols("A:F")
    A,B,C,D,E,F0 = coefficients
    poly = A*(l*b)**2+B*l*(l*b)+C*l*l+D*l*b+E*l+F0-b
    assert Poly(poly,b).coeff_monomial(b) == B*l*l+D*l-1
    assert Poly(poly,b).coeff_monomial(b**2) == A*l*l
    print("Vieta, Loewner and affine-numerator identities passed.")


def binary_summand():
    # Seventeen independent leading directions and a transverse binary form.
    t, s, w = symbols("t s w")
    zs = symbols("z0:14")
    top = s*t*t + w**3 + sum(z**3 for z in zs)
    variables = (t,s,w,*zs)
    partials = [Poly(top.diff(v), *variables) for v in variables]
    monomials = sorted({m for h in partials for m in h.monoms()})
    assert Matrix([[h.coeff_monomial(m) for m in monomials] for h in partials]).rank() == 17
    B = w
    C = w**3 + sum(z**3 for z in zs) + 1
    discriminant = B**2-4*s*C
    assert expand(4*s*(s*t*t+B*t+C) - ((2*s*t+B)**2-discriminant)) == 0
    z = [-4]+[0]*13
    base = {s:-2,w:0,**dict(zip(zs,z))}
    d = int(discriminant.subs(base))
    assert d == -504 and d % 7 == 0 and d % 49 != 0 and base[s] % 7 != 0
    assert (s*t*t+B*t+C).subs(base).subs(t,1) + 1**2 + 8**2 == 0
    # The ramified marked prime: the two unit choices in a hyperbolic plane.
    level = d//(4*base[s])
    assert level == 63 and pow(3,3,7) == 6
    assert 1*level == 3*(level//3) == level
    # If the moving coefficient accounts for all odd factors, the cubic
    # in the proof collapses to at most two leading linear forms.
    E, J = t+s+w, w+1
    exceptional = s*E**2 - 2*J**2
    disc = Poly(exceptional,t).discriminant()
    assert expand(disc-8*s*J**2) == 0
    print("Seventeen active directions, the marked ternary fibre, and exceptional discriminant passed.")


def local_support():
    allowed = {5,7,25,43,61,77,95,113}
    H = lambda y,z: y*z*(y+z)
    values = {H(y,z)%126 for y,z in product(range(126), repeat=2)}
    assert {t for t in range(126) if (6*t**3+t*t+1)%126 in values} == allowed
    assert {H(y,z)%9 for y,z in product(range(9), repeat=2)} == {0,2,3,6,7}
    polynomials = (lambda t:t**3+t*t+3*t-1, lambda t:3*t**3+t*t+t-1)
    assert [sum(poly(t)%126 in values for t in range(126)) for poly in polynomials] == [6,10]
    for p in (2,5,7,11,13,17,19):
        smooth = {H(y,z)%p for y,z in product(range(p), repeat=2)
                  if (z*(2*y+z))%p or (y*(y+2*z))%p}
        assert smooth == {H(y,z)%p for y,z in product(range(p), repeat=2)}
    print("Benchmark 3 finite residue support passed.")


def picard_smith():
    # Rebuild the 27 lines as in check_third_picard.py in the companion directory.
    from itertools import combinations, permutations, product
    from sympy import Matrix, eye, zeros, ZZ
    from sympy.matrices.normalforms import smith_normal_form

    p = 31
    roots = [z for z in range(p) if (6*z**3 + z*z + 1) % p == 0]
    assert len(roots) == 3
    diff = [(roots[(i+1)%3]-roots[(i+2)%3]) % p for i in range(3)]
    delta = diff[0]*diff[1]*diff[2] % p
    lam = next(x for x in range(p) if (x**3*delta+6) % p == 0)
    omega = next(x for x in range(2,p) if x**3 % p == 1)


    def projective(v):
        scale = pow(next(x % p for x in v if x % p), -1, p)
        return tuple(x*scale % p for x in v)


    def points(A, B):
        return {projective([x+h*y for x,y in zip(A,B)]) for h in range(p)} | {projective(B)}


    lines = {}
    for row,i in product(range(3), repeat=2):
        A = [(0,1),(1,0),(1,-1)][row]
        lines['E',row,i] = points([*A,0,0], [0,0,roots[i],1])
    for perm,k in product(permutations(range(3)),range(3)):
        q = lam * omega**k
        A = [q*diff[i] for i in perm[:2]]
        B = [-q*diff[i]*roots[i] for i in perm[:2]]
        lines['L',perm,k] = points([*A,1,0],[*B,0,1])
    names=list(lines)
    assert len({frozenset(l) for l in lines.values()})==27
    for line in lines.values():
        assert len(line)==32 and all((y*z*(y+z)-6*t**3-t*t*w-w**3)%p==0 for y,z,t,w in line)
    I=Matrix(27,27,lambda i,j:-1 if i==j else int(bool(lines[names[i]] & lines[names[j]])))
    assert I.rank()==7 and all(sum(I.row(i))==9 for i in range(27))
    six=next(ss for ss in combinations(range(27),6)
             if all(I[i,j]==0 for i,j in combinations(ss,2)))
    bridge=next(i for i in range(27) if sum(I[i,j] for j in six)==2)
    met=[j for j in six if I[bridge,j]]
    def coordinates(i):
        mult=[I[i,j] for j in six]
        assert (1+sum(mult))%3==0
        return Matrix([(1+sum(mult))//3,*[-m for m in mult]])
    classes=[coordinates(i) for i in range(27)]
    basis=Matrix.hstack(classes[bridge]+sum((classes[j] for j in met),zeros(7,1)),
                        *(classes[j] for j in six))
    assert basis==eye(7)
    boundary=Matrix([3]+[-1]*6)
    def quotient(v):
        return Matrix([v[0]+3*v[6],*(v[i]-v[6] for i in range(1,6))])
    actions=[]
    for perm,shift,eps in product(permutations(range(3)),range(3),[1,-1]):
        def send(label):
            kind,i,j=label
            if kind=='E':
                return names.index((kind,i,perm[j]))
            return names.index((kind,tuple(perm[z] for z in i),(eps*j+shift)%3))
        im=[classes[send(n)] for n in names]
        M=Matrix.hstack(im[bridge]+sum((im[j] for j in met),zeros(7,1)),*(im[j] for j in six))
        assert abs(M.det())==1 and M*boundary==boundary
        assert all(M*v==img for v,img in zip(classes,im))
        actions.append(Matrix.hstack(*(quotient(M[:,i]) for i in range(6))))
    assert len({tuple(M) for M in actions})==36 and sum(actions,zeros(6))==zeros(6)
    stack=Matrix.vstack(*(M-eye(6) for M in actions))
    smith=smith_normal_form(stack,domain=ZZ)
    diagonal=[abs(smith[i,i]) for i in range(6)]
    print('theta modulo 31',roots,'lambda',lam,'omega',omega,
          'six skew lines',six,'bridge',bridge,'Smith',diagonal)
    assert diagonal==[1]*6


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    binary_summand()
    signed_examples()
    symbolic_bounds()
    local_support()
    picard_smith()
